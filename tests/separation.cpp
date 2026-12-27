#include <eonwave/separation.hpp>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <numbers>
#include <random>
#include <stdexcept>

using namespace eon::wave;
namespace {
constexpr double pi=std::numbers::pi,area=1.1e-5,c=5.8,rho=1050.,mu=.004,tau=.006;
const Station site{"probe",{},0.,{area,c,"test"},{}};
const LinearModel model{rho,mu,9,0.,0.,{{"probe",tau}}};

void require(bool condition) {
    if (!condition) throw std::runtime_error("dispersive separation invariant failed");
}
void near(Complex x,Complex y,double tol) {
    if (!(std::abs(x-y)<=tol)) {
        std::cerr<<x<<" vs "<<y<<" tol "<<tol<<'\n';
        throw std::runtime_error("dispersive separation mismatch");
    }
}
void reject(auto test) {
    try { test(); } catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("accepted invalid separation input");
}
Complex exact(double hz) {
    const Complex s{0.,2*pi*hz};
    const auto drag=22*pi*mu/(area*area);
    return std::sqrt((s*rho/area+drag)*(1.+s*tau)*(rho*c*c/area)/s);
}

void waves(std::size_t n,unsigned bins) {
    constexpr double period=.8,p0=15600.,q0=1.1e-6;
    const double dt=period/n;
    Series t(n),p(n),q(n);
    const Complex a{400.,-300.},b{-88.,35.};
    const auto z=exact(1./period),v=exact(3./period);
    // First harmonic is forward only. A reflection is present on h=3.
    // Nyquist must remain unseparated, even with the full positive band.
    for (std::size_t j=0;j<n;++j) {
        t[j]=1.+dt*j;
        auto w=std::polar(1.,2*pi*j/n);
        p[j]=p0+2.*(a*w+(a+b)*w*w*w).real();
        q[j]=q0+2.*(a/z*w+(a-b)/v*w*w*w).real();
        if (n%2==0) {
            p[j]+=(j%2?-5.:5.);
            q[j]+=(j%2?-1.:1.)*3.e-8;
        }
    }
    const auto base=analyze(t,p,q,site.vessel,{rho,bins,1.e-8,false,.001});
    const auto ac=separate_dispersive(base,site,model);
    require(ac.modes.size()==bins && ac.pf.size()==n);
    near(ac.mean_pa,p0,3.e-10);
    near(ac.mean_m3_s,q0,1.e-16);
    near(ac.pressure_residual_rms_pa,n%2?0.:5.,1.e-9);
    near(ac.flow_residual_rms_m3_s,n%2?0.:3.e-8,1.e-16);
    near(ac.omitted_w,n%2?0.:1.5e-7,1.e-14);
    near(ac.parseval_error_w,0.,1.e-14);
    near(ac.modes[0].propagation.zc,z,1.e-5);
    near(ac.modes[0].pf,a,1.e-10);
    near(ac.modes[0].pb,0.,1.e-10);
    near(ac.modes[2].pf,a,1.e-10);
    near(ac.modes[2].pb,b,1.e-10);
    near(ac.modes[2].reflection.value(),b/a,1.e-12);
    require(!ac.modes[1].reflection && !ac.modes[1].min_reflection);
    near(ac.pb_rms_pa,std::numbers::sqrt2*std::abs(b),1.e-10);
    near(ac.pf_rms_pa,2.*std::abs(a),1.e-10);
    const auto& work=ac.work;
    require(work.forward_w>0 && work.backward_w<0 && std::abs(work.interaction_w)>1.e-8);
    near(work.net_w,work.forward_w+work.backward_w+work.interaction_w,1.e-15);
    double net=0.;
    for (std::size_t j=0;j<n;++j) {
        const auto w=std::polar(1.,2*pi*j/n);
        near(ac.pf[j],2.*(a*(w+w*w*w)).real(),1.e-8);
        near(ac.pb[j],2.*(b*w*w*w).real(),1.e-8);
        near(ac.qf[j],2.*(a/z*w+a/v*w*w*w).real(),1.e-16);
        near(ac.qb[j],-2.*(b/v*w*w*w).real(),1.e-16);
        net+=(p[j]-p0)*(q[j]-q0)/n;
    }
    near(work.net_w+ac.omitted_w,net,1.e-15);

    const auto fixed=separate_dispersive(base,site,{rho});
    near(fixed.work.interaction_w,0.,1.e-15);
    near(ac.fixed_pb_rms_pa,fixed.pb_rms_pa,1.e-10);
    near(ac.fixed_pf_rms_pa,fixed.pf_rms_pa,1.e-10);
    near(ac.work.net_w,fixed.work.net_w,1.e-16);
    for (std::size_t h=1;h<=bins;++h) {
        near(fixed.modes[h-1].pf,base.bins[h].pf,1.e-10);
        near(fixed.modes[h-1].pb,base.bins[h].pb,1.e-10);
    }
}

void common_clock() {
    // F^2=2+cos(x)-cos(x)^2, B^2=3-F^2. At x=pi/3 both
    // modes are mixed. Their two individual minima cannot coincide.
    Series t(32),p(32),q(32);
    const auto z1=exact(1.),z2=exact(2.);
    for (std::size_t i=0;i<t.size();++i) {
        t[i]=double(i)/t.size();
        const auto a=std::polar(1.,2*pi*t[i]),b=a*a/std::numbers::sqrt2;
        p[i]=2.*(a+b).real();
        q[i]=2.*(a/z1-b/z2).real();
    }
    auto record=[&](Scalar width) { return analyze(t,p,q,site.vessel,{rho,2,1.e-8,false,width}); };
    auto clock=[&](Scalar width) { return separate_dispersive(record(width),site,model).clock; };
    require(!clock({}));
    const auto fixed=clock(0.).value();
    near(fixed.min_pf_rms_pa,std::numbers::sqrt2,1.e-14);
    near(fixed.max_pb_rms_pa,1.,1.e-14);
    require(fixed.gap_fraction==0.);
    for (double width:{.09,1./6,.25,.36,.4,.5,.74,2.}) {
        const auto r=clock(width).value();
        const double y=std::cos(2*pi*std::min(width,.5));
        const double top=width<1./6 ? 2.+y-y*y : 2.25;
        const double low=std::min(2.,2.+y-y*y);
        auto check=[&](double rms,double exact_ms,int sign) {
            const double slack=sign*(rms*rms-exact_ms);
            require(slack>=-1.e-14 && slack<=3*r.gap_fraction+1.e-13);
        };
        check(r.min_pf_rms_pa,low,-1);
        check(r.max_pf_rms_pa,top,1);
        check(r.min_pb_rms_pa,3.-top,-1);
        check(r.max_pb_rms_pa,3.-low,1);
        require(r.gap_fraction<=1.1e-12);
    }
    auto a=record(.1);
    a.bins[2].timing_phase_bound_rad=.01;
    reject([&]{separate_dispersive(a,site,model);});
    a.bins[2].timing_phase_bound_rad.reset();
    reject([&]{separate_dispersive(a,site,model);});
}

void loads() {
    const Complex z=exact(1.);
    const double ref=rho*c/area;
    auto mode=[&](Complex ph,Complex zh,Scalar width) {
        Series t{0.,.25,.5,.75},p(4),q(4);
        for (int j=0;j<4;++j) {
            const auto w=std::polar(2.,pi*j/2);
            p[j]=(ph*w).real();
            q[j]=(zh/z*w).real();
        }
        auto a=analyze(t,p,q,site.vessel,{rho,1,1.e-9,false,width});
        return separate_dispersive(a,site,model).modes[0];
    };
    const auto matched=mode(1.,1.,{});
    const auto pure=estimate_load(matched,.1,ref);
    near(*pure.impedance,z,1.e-6);
    near(*pure.reflection,0.,1.e-12);
    require(!pure.min_reflection && !pure.min_resistance);
    for (double d:{1000.,1.e6}) {
        auto opaque=estimate_load(matched,d,ref);
        require(!opaque.impedance && !opaque.reflection && !opaque.reference_reflection);
    }
    const auto closed=estimate_load(mode(1.,0.,.02),0.,ref);
    require(!closed.impedance && !closed.min_resistance);
    near(*closed.reflection,1.,1.e-12);
    near(*closed.reference_reflection,1.,1.e-12);
    const auto shorted=estimate_load(mode(0.,1.,.02),0.,ref);
    near(*shorted.impedance,0.,1.e-7);
    near(*shorted.reference_reflection,-1.,1.e-12);
    const auto round=estimate_load(mode(2.,1.,.5),0.,ref);
    for (auto x:{round.min_resistance,round.min_reactance}) near(*x,-2*std::abs(z),3.e-6);
    for (auto x:{round.max_resistance,round.max_reactance}) near(*x,2*std::abs(z),3.e-6);
    const auto reverse=estimate_load(mode(1.,-1.,0.),0.,ref);
    require(!reverse.reflection && !reverse.impedance);
    // The outlet closes for one time shift in the allowed range.
    const auto k=matched.propagation.gamma;
    const double length=.1;
    const auto u=std::tanh(k*length)*std::polar(1.,.01);
    const auto pole=estimate_load(mode(1.,u,.01),length,ref);
    require(pole.impedance && !pole.min_resistance && pole.min_reflection);
    const auto zero=estimate_load(mode(1.,u,0.),length,ref);
    near(*zero.min_reactance,*zero.max_reactance,0.);
    near(*zero.min_resistance,zero.impedance->real(),0.);
    // Lossless quarter round-trip phase. The load is
    // i(1+r exp(ix))/(1-r exp(ix)). The two resistance extrema are
    // only O(1-r) apart. A uniform timing grid can miss both of them.
    for (double r:{.999,.999999,1.-1.e-9}) {
        WaveMode narrow{};
        narrow.hz=1.;
        narrow.propagation={{0.,pi/4},1.,0.};
        narrow.pf=.5*Complex{1.,r};
        narrow.pb=std::conj(narrow.pf);
        narrow.forward_floor_pa=1.e-13;
        narrow.timing_phase_bound_rad=pi;
        auto peak=estimate_load(narrow,1.,1.);
        const double expected=2*r/((1.-r)*(1.+r));
        near(peak.max_resistance.value()/expected,1.,1.e-6);
        near(peak.min_resistance.value()/expected,-1.,1.e-6);
    }
    reject([&]{estimate_load(matched,-.1,ref);});
    reject([&]{estimate_load(matched,0.,0.);});
    reject([&]{estimate_load(matched,0.,std::numeric_limits<double>::infinity());});

    // Independent transfer matrix, sample the whole skew arc. The real
    // and imaginary extrema of the load need not occur at the endpoints.
    std::mt19937 rng(510);
    std::uniform_real_distribution<double> uniform(-1.,1.);
    for (int trial=0;trial<100;++trial) {
        const auto p=std::polar(.3,pi*uniform(rng)),v=std::polar(1.,pi*uniform(rng));
        const double x=.4*(1.+uniform(rng)),angle=pi*(1.+uniform(rng));
        const auto r=estimate_load(mode(p,v,angle/(2*pi)),x,ref);
        require(r.min_resistance && r.min_reflection);
        const auto a=std::cosh(k*x),b=std::sinh(k*x);
        double lo_r=1.e30,hi_r=-1.e30,lo_x=1.e30,hi_x=-1.e30;
        for (int j=-4096;j<=4096;++j) {
            const auto shifted=v*std::polar(1.,angle*j/4096);
            const auto value=z*((a*p-b*shifted)/(a*shifted-b*p));
            if (j==0) {
                near(*r.impedance/ref,value/ref,1.e-12);
                near(*r.reference_reflection,(value-ref)/(value+ref),1.e-10);
                near(*r.reflection,(value-z)/(value+z),1.e-12);
            }
            lo_r=std::min(lo_r,value.real()); hi_r=std::max(hi_r,value.real());
            lo_x=std::min(lo_x,value.imag()); hi_x=std::max(hi_x,value.imag());
        }
        for (auto err:{lo_r-*r.min_resistance,*r.max_resistance-hi_r,
                       lo_x-*r.min_reactance,*r.max_reactance-hi_x})
            require(err>=-1.e-12*ref && err<5.e-5*ref);
    }
}

void bounds() {
    Series t{0.,.25,.5,.75},p(4),q(4);
    const auto z=exact(1.);
    auto split=[&](Complex ph,Complex zh,Scalar width) {
        for (int j=0;j<4;++j) {
            const auto w=std::polar(2.,pi*j/2);
            p[j]=(ph*w).real();
            q[j]=(zh/z*w).real();
        }
        const auto a=analyze(t,p,q,site.vessel,{rho,1,1.e-10,false,width});
        return separate_dispersive(a,site,model).modes.front();
    };
    const auto no_clock=split(1.,1.,{});
    require(no_clock.reflection && !no_clock.min_reflection && !no_clock.max_reflection);
    const auto reverse=split(1.,-1.,0.);
    require(!reverse.reflection && !reverse.max_reflection);
    const auto cancellation=split(1.,Complex{0.,1.},.26);
    require(cancellation.reflection && !cancellation.min_reflection && !cancellation.max_reflection);
    const auto zero=split(0.,0.,.1);
    require(!zero.reflection);
    for (int k=0;k<2;++k) {
        const auto r=split(k,1-k,.5);
        near(*r.min_reflection,1.,1.e-12);
        near(*r.max_reflection,1.,1.e-12);
    }
    // A positive real load component allows positive net work even
    // with |Pb|>|Pf| when the reactances have opposite signs.
    const Complex load{.01*z.real(),-z.imag()};
    const auto passive=split(load,z,.0);
    require(std::abs(*passive.reflection)>1. && passive.work.net_w>0.);
    near(*passive.min_reflection,*passive.max_reflection,1.e-14);
    std::mt19937 rng(552);
    std::uniform_real_distribution<double> uniform(0.,1.);
    for (int trial=0;trial<300;++trial) {
        const auto ph=std::polar(1.+uniform(rng),2*pi*uniform(rng));
        const auto zh=std::polar(.2+.65*uniform(rng),2*pi*uniform(rng));
        const auto radius=uniform(rng)*4*pi;
        const auto m=split(ph,zh,radius/(2*pi));
        require(m.reflection && m.min_reflection && m.max_reflection);
        double lo=1.e50,hi=0.;
        auto observe=[&](double offset) {
            if (std::abs(offset)>radius) return;
            auto w=zh*std::polar(1.,offset);
            const double ratio=std::abs((ph-w)/(ph+w));
            lo=std::min(lo,ratio); hi=std::max(hi,ratio);
        };
        observe(-radius); observe(radius);
        for (int i=-7;i<=7;++i) observe(std::arg(ph)-std::arg(zh)+i*pi);
        near(*m.min_reflection,lo,1.e-12);
        near(*m.max_reflection,hi,1.e-12);
    }
    auto a=analyze(t,p,q,site.vessel,{rho,1,1.e-8,false,{}});
    reject([&]{separate_dispersive(a,site,model,0.);});
    reject([&]{separate_dispersive(a,site,{1060.});});
    reject([&]{separate_dispersive(a,site,{rho,-1.});});
    reject([&]{separate_dispersive(a,site,{rho,0.,9.,0.,-.1});});
    a.bins[1].hz+=.001;
    reject([&]{separate_dispersive(a,site,model);});
    a.bins.resize(1);
    reject([&]{separate_dispersive(a,site,model);});
    a.samples.clear();
    reject([&]{separate_dispersive(a,site,model);});
}
} // namespace

int main() {
    waves(9,3);
    waves(112,55);
    waves(521,260);
    waves(1024,511);
    bounds();
    common_clock();
    loads();
}
