#include <eonwave/second_order.hpp>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>

using namespace eon::wave;
namespace {
constexpr double pi=std::numbers::pi,rho=1040.,area=1.3e-4,c=5.,length=.413;
constexpr double z=rho*c/area,d=rho*c*c,scale=area*c;
const Vessel vessel{area,c,"test"};
const std::vector<Station> single{{"root",{},0,vessel,{}},{"tube",0,length,vessel,z}};

void require(bool ok,const char* why) {
    if (!ok) throw std::runtime_error(why);
}
void near(Complex v,Complex ref,double tol) {
    if (!(std::abs(v-ref)<=tol)) {
        std::cerr<<v<<" vs "<<ref<<" tolerance "<<tol<<'\n';
        throw std::runtime_error("second-order mismatch");
    }
}

void uniform(unsigned tone,unsigned high,unsigned count) {
    // Purely forward first harmonic in a lossless tube, R=Zc. The
    // second harmonic satisfies Q2(0)=0 and P2(L)=Zc Q2(L).
    const double eps=.024,k=2*pi*tone/c;
    Series q(count);
    for (unsigned j=0;j<count;++j) q[j]=scale*eps*std::cos(2*pi*tone*j/count);
    const auto sol=solve_second_order(single,{},q,1./count,high,{rho});
    require(sol.product_samples>3*high,"quadratic aliasing");
    const auto& dc=sol.bins[0].fields[1];
    near(dc.mid_p,0.,2.e-10);
    near(dc.total,d*eps*eps/4,2.e-10);
    near(dc.q,0.,2.e-18);
    near(dc.mid_area,area*(1+eps*eps/8),2.e-18);
    auto first=[&](double x){return .5*eps*std::exp(Complex{0.,-k*x});};
    auto b=[&](double x){
        return eps*eps/64.*std::exp(Complex{0.,2*k*x})*
            (7.*std::exp(Complex{0.,-4*k*length})-3.*std::exp(Complex{0.,-4*k*x}));
    };
    auto f=[&](double x){
        return std::exp(Complex{0.,-2*k*x})*(b(0.)+Complex{0.,5*eps*eps*k*x/16});
    };
    for (unsigned h=1;h<=high;++h) {
        const auto& a=sol.bins[h].fields[1];
        for (int j=0;j<3;++j) {
            const double x=.5*length*j;
            const auto p=j==0?a.start_p:j==1?a.mid_p:a.p;
            const auto flow=j==0?a.start_q:j==1?a.mid_q:a.q;
            Complex pe{},qe{},ae{};
            if (h==tone) pe=qe=ae=first(x);
            if (h==2*tone) {
                pe=f(x)+b(x)-.5*first(x)*first(x);
                qe=f(x)-b(x);
                ae=pe+.25*first(x)*first(x);
            }
            near(p/d,pe,5.e-14);
            near(flow/scale,qe,5.e-14);
            if (j==1) near(a.mid_area/area,ae,5.e-14);
        }
    }
    const auto [p,m]=sol.signals(1,false);
    const auto ends=sol.endpoints(1,true);
    const auto inlet=sol.midpoint_area(0);
    auto a=sol.midpoint_area(1);
    for (std::size_t j=0;j<count;++j) {
        near(p[j],z*m[j],1.e-9);
        near(ends.end.flow_m3_s[j],m[j],1.e-16);
        near(ends.start.area_m2[j],inlet[j],1.e-17);
        near(ends.start.flow_m3_s[j],q[j],1.e-16);
        require(a[j]>0 && std::isfinite(a[j]),"area synthesis");
    }
}

void steady() {
    // Expanding the static Poiseuille gradient around the tangent at
    // the midpoint gives a parabolic pressure correction, zero at ends.
    constexpr double q=3.1e-5,mu=.004,pout=710.;
    const double loss=8*pi*mu/(area*area)*length*q;
    const auto sol=solve_second_order(single,{},Series(4,q),.1,0,{rho,mu,2,pout});
    const auto& e=sol.bins[0].fields[1];
    near(e.p,pout+q*z,1.e-11);
    near(e.start_p,pout+q*z+loss,1.e-11);
    near(e.mid_p,pout+q*z+loss/2+loss*loss/(4*d),1.e-11);
    near(e.mid_area,area*(1+loss*loss/(4*d*d)),1.e-18);
    near(sol.bins[0].fields[0].mid_area,area*std::pow(1+loss/(4*d),2),1.e-18);
    near(e.area,area*std::pow(1-loss/(4*d),2),1.e-18);
    auto linear=sol.linear.endpoints(1,true);
    near(linear.start.area_m2[0],area*(1+loss/(2*d)),1.e-18);
    near(linear.end.area_m2[0],area*(1-loss/(2*d)),1.e-18);
}

void branches() {
    const std::vector<Station> tree{{"root",{},0,vessel,{}},{"trunk",0,.12,vessel,{}},
        {"a",1,.23,{.4*area,4.5,"test"},{}},{"b",1,.14,{.8*area,5.6,"test"},1.8*z}};
    const RCR terminal{"a",.71*z,4*z,1.5e-9};
    const std::vector<RCR> loads{terminal};
    auto solve=[&](double amplitude,double pout) {
        Series q(41);
        for (int j=0;j<41;++j) q[j]=amplitude*(1.+1.7*std::cos(4*pi*j/41)+.9*std::sin(18*pi*j/41));
        return solve_second_order(tree,loads,q,1./41,20,{rho,.004,2,pout});
    };
    const auto sol=solve(1.2e-5,100.),twice=solve(2.4e-5,100.),shifted=solve(1.2e-5,1600.);
    for (std::size_t h=0;h<sol.bins.size();++h) {
        auto& x=sol.bins[h].fields;
        const double base=h?0:100.;
        near(x[0].q,sol.linear.bins[h].fields[0].q,1.e-19);
        near(x[1].start_q,x[0].q,2.e-18);
        near(x[1].q,x[2].start_q+x[3].start_q,2.e-18);
        near(x[1].total,x[2].start_total,1.e-10);
        near(x[1].total,x[3].start_total,1.e-10);
        near(x[2].p,base+terminal.impedance(sol.bins[h].hz)*x[2].q,1.e-10);
        near(x[3].p,base+1.8*z*x[3].q,1.e-10);
        for (std::size_t i=0;i<tree.size();++i) {
            const auto& a=sol.linear.bins[h].fields[i];
            const auto& b=twice.linear.bins[h].fields[i];
            const auto& big=twice.bins[h].fields[i];
            const auto& y=shifted.bins[h].fields[i];
            near(big.mid_p-b.mid_p,4.*(x[i].mid_p-a.mid_p),2.e-10);
            near(big.mid_q-b.mid_q,4.*(x[i].mid_q-a.mid_q),1.e-17);
            near(y.mid_p-x[i].mid_p,h?0.:1500.,2.e-10);
            near(y.mid_area,x[i].mid_area,1.e-18);
            near(y.mid_q,x[i].mid_q,1.e-18);
        }
    }
    require(std::abs(sol.bins[0].fields[2].start_p-sol.bins[0].fields[3].start_p)>.1,"missing Bernoulli jump");
    const auto trunk=sol.endpoints(1),a=sol.endpoints(2),b=sol.endpoints(3);
    require(a.end.area_m2.empty(),"unexpected endpoint areas");
    const auto inlet=sol.linear.endpoints(1),left=sol.linear.endpoints(2),right=sol.linear.endpoints(3);
    require(left.end.total_pa.empty(),"linear total pressure");
    for (std::size_t j=0;j<sol.linear.samples;++j) {
        near(trunk.end.total_pa[j],a.start.total_pa[j],1.e-10);
        near(trunk.end.flow_m3_s[j],a.start.flow_m3_s[j]+b.start.flow_m3_s[j],1.e-17);
        near(inlet.end.flow_m3_s[j],left.start.flow_m3_s[j]+right.start.flow_m3_s[j],1.e-17);
    }
}

void viscoelastic() {
    constexpr unsigned n=113;
    LinearModel model{rho,.004,2,400.,.001};
    model.wall_overrides_s["tube"]=.007;
    model.friction=Friction::womersley;
    Series drive(n);
    for (unsigned j=0;j<n;++j) drive[j]=.01*scale*(1.+std::sin(6*pi*j/n));
    const auto sol=solve_periodic(single,{},drive,1./n,10,model);
    const auto ends=sol.endpoints(1,true);
    const auto& wave=*sol.bins[3].fields[1].propagation;
    const auto zc=wave.zc;
    const auto x=wave.gamma*length;
    const auto flow=Complex{0.,-.005*scale}/(std::cosh(x)+z/zc*std::sinh(x));
    const auto gain=(area/d)/Complex{1.,.007*6*pi};
    const auto loss=8*pi*model.viscosity*length/(area*area)*.01*scale;
    for (unsigned j=0;j<n;++j) {
        const auto w=std::polar(2.,6*pi*j/n);
        near(ends.start.flow_m3_s[j],drive[j],1.e-17);
        near(ends.end.flow_m3_s[j],.01*scale+(w*flow).real(),1.e-17);
        near(ends.end.area_m2[j],area-area/d*loss/2+(w*z*flow*gain).real(),1.e-17);
    }
    try { sol.endpoints(0); }
    catch (const std::out_of_range&) { return; }
    throw std::runtime_error("root is not a vessel");
}

void reject() {
    auto invalid=[](LinearModel model) {
        try { solve_second_order(single,{},Series(8),.1,1,model); }
        catch (const std::invalid_argument&) { return; }
        throw std::runtime_error("missing validation");
    };
    LinearModel model;
    model.friction=Friction::womersley;
    invalid(model);
    model.friction=Friction::fixed_profile;
    model.wall_overrides_s["tube"]=-.001;
    invalid(model);
    try { solve_second_order(single,{},Series{0.,-.1,0.,.1},.25,1,{rho}); }
    catch (const std::domain_error&) { return; }
    throw std::runtime_error("unphysical radius");
}
} // namespace

int main() {
    uniform(1,2,5);
    uniform(9,18,39);
    uniform(13,13,27); // no folded 26th harmonic
    uniform(33,66,135);
    uniform(5,256,517);
    steady();
    branches();
    viscoelastic();
    reject();
}
