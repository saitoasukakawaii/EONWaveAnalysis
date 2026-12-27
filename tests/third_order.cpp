#include <eonwave/third_order.hpp>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>

using namespace eon::wave;
namespace {
constexpr double pi=std::numbers::pi,rho=1060.,a=1.1e-4,c=4.5,L=.33;
constexpr double z=rho*c/a,D=rho*c*c;
const Vessel tube{a,c,"known"};
const std::vector<Station> single{{"root",{},0.,tube,{}},{"tube",0,L,tube,z}};

void near(Complex x,Complex y,double tolerance) {
    if (!(std::abs(x-y)<=tolerance)) {
        std::cerr<<x<<" vs "<<y<<" error "<<std::abs(x-y)<<" tolerance "<<tolerance<<'\n';
        throw std::runtime_error("third-order mismatch");
    }
}

// Integrate the exact steady equation in pressure and expand its inverse.
// 2D/5 [(1+d/2)^5] - 4K [log(1+d/2)] = R Q (L-x), brackets relative to x=L.
void steady(double q) {
    constexpr double mu=.009,pout=4000.;
    const auto sol=solve_third_order(single,{},Series(5,q),.2,0,{rho,mu,9,pout});
    const double K=.5*rho*(q/a)*(q/a),loss=22*pi*mu*L*q/(a*a);
    const double mean=pout+z*q+loss/2,b=-loss/(2*D);
    const auto& f=sol.bins[0].fields[1];
    for (int i=0;i<=2;++i) {
        const double x=(i-1)*b,y=b*b-x*x;
        const double w=-2*x*y-.5*(x*x*x-b*b*b)+2*K/D*(x-b);
        const double p=mean+D*(x+y+w);
        near(i==0?f.start_p:i==1?f.mid_p:f.p,p,3.e-11);
        near(i==0?f.start_area:i==1?f.mid_area:f.area,a*(1+x+y+w+.25*x*x+.5*x*y),1.e-18);
        if (i!=1) near(i?f.total:f.start_total,p+K*(1-2*x),3.e-11);
    }
    near(sol.signals(0).second[2],q,1.e-19);
    near(sol.midpoint_area(0)[1],f.start_area,1.e-18);
    near(sol.endpoints(1,true).end.flow_m3_s[2],q,1.e-19);
}

void alias() {
    // The quadratic 2h mode is above Nyquist on the short input grid.
    // Its mixing with -h must still appear at h, without aliasing 3h.
    constexpr unsigned h=8;
    auto solve=[](unsigned n,unsigned high) {
        Series q(n);
        for (unsigned j=0;j<n;++j) q[j]=1.7e-5*std::cos(2*pi*h*j/n+.23);
        return solve_third_order(single,{},q,1./n,high,{rho});
    };
    const auto short_run=solve(2*h+1,h),full=solve(101,3*h);
    if (short_run.second.product_samples<=4*h || short_run.bins.size()!=h+1 ||
        short_run.second.bins.size()!=h+1 || short_run.second.linear.bins.size()!=h+1)
        throw std::runtime_error("wrong output or internal bandwidth");
    const auto& low=short_run.bins[h].fields[1];
    const auto& high=full.bins[h].fields[1];
    near(low.mid_p,high.mid_p,1.e-7);
    near(low.q,high.q,1.e-14);
    near(low.mid_area,high.mid_area,1.e-15);
    if (!(std::abs(low.mid_p-short_run.second.bins[h].fields[1].mid_p)>.01 &&
          std::abs(full.bins[3*h].fields[1].mid_p)>.01))
        throw std::runtime_error("missing cubic mixing");
    for (std::size_t j=0;j<h;++j) {
        near(short_run.bins[j].fields[1].p,0.,1.e-9);
        near(short_run.bins[j].fields[1].q,0.,1.e-17);
    }
    for (const auto& bin:full.bins)
        near(bin.fields[1].p,z*bin.fields[1].q,1.e-9);
}

void junction() {
    const std::vector<Station> tree{{"root",{},0,tube,{}},{"trunk",0,.15,tube,{}},
        {"a",1,.21,{.4*a,5.2,"test"},{}},{"b",1,.17,{.8*a,5.6,"test"},1.8*z}};
    const RCR terminal{"a",.73*z,4.1*z,1.1e-9};
    auto run=[&](double amp,double pout) {
        Series q(37);
        for (int j=0;j<37;++j) q[j]=amp*(1.+std::cos(4*pi*j/37)+.8*std::sin(18*pi*j/37));
        return solve_third_order(tree,std::span(&terminal,1),q,1./37,16,{rho,.004,2,pout});
    };
    const auto sol=run(1.2e-5,400.),twice=run(2.4e-5,400.),shifted=run(1.2e-5,1900.);
    for (std::size_t h=0;h<sol.bins.size();++h) {
        const auto& f=sol.bins[h].fields;
        near(f[0].q,sol.second.linear.bins[h].fields[0].q,1.e-19);
        near(f[1].start_q,f[0].q,2.e-18);
        near(f[1].q,f[2].start_q+f[3].start_q,2.e-18);
        near(f[1].total,f[2].start_total,1.e-10);
        near(f[1].total,f[3].start_total,1.e-10);
        near(f[2].p,(h?0.:400.)+terminal.impedance(sol.bins[h].hz)*f[2].q,1.e-10);
        near(f[3].p,(h?0.:400.)+1.8*z*f[3].q,1.e-10);
        for (std::size_t i=0;i<f.size();++i) {
            const auto& u=sol.second.bins[h].fields[i];
            const auto& v=twice.second.bins[h].fields[i];
            const auto& big=twice.bins[h].fields[i];
            const auto& y=shifted.bins[h].fields[i];
            near(big.mid_p-v.mid_p,8.*(f[i].mid_p-u.mid_p),1.e-10);
            near(big.mid_q-v.mid_q,8.*(f[i].mid_q-u.mid_q),2.e-18);
            near(big.mid_area-v.mid_area,8.*(f[i].mid_area-u.mid_area),2.e-18);
            near(y.mid_p-f[i].mid_p,h?0.:1500.,2.e-10);
            near(y.mid_area,f[i].mid_area,1.e-18);
        }
    }
    if (!sol.endpoints(1).start.area_m2.empty()) throw std::runtime_error("unexpected area");
}

// The Voigt inverse acts before squaring the radius. Evaluate its
// convolution explicitly at each midpoint, including both signs of h.
void mixed_walls() {
    const std::vector<Station> tree{{"root",{},0,tube,{}},{"a",0,.17,tube,{}},
        {"b",1,.23,tube,{}},{"c",2,.11,tube,1.3*z}};
    LinearModel model{rho,.004,9,435.,.003};
    model.wall_overrides_s={{"a",0.},{"b",.017}};
    constexpr int high=18;
    Series q(43);
    for (unsigned j=0;j<q.size();++j)
        q[j]=2.e-5*(1+.73*std::cos(2*pi*j/q.size())+.6*std::sin(12*pi*j/q.size()));
    const auto sol=solve_third_order(tree,{},q,1./q.size(),high,model);
    const auto second=solve_second_order(tree,{},q,1./q.size(),high,model);
    const double tau[]{0.,0.,.017,.003};
    for (std::size_t i=1;i<tree.size();++i) {
        auto d=[&](int order,int h) {
            const auto k=std::abs(h);
            if (k>high) return Complex{};
            const auto p=order==1?sol.second.linear.bins[k].fields[i].mid_p:
                         order==2?sol.second.bins[k].fields[i].mid_p:sol.bins[k].fields[i].mid_p;
            const auto prev=order==1?(k?Complex{}:sol.second.linear.bins[0].fields[i].mid_p):
                            order==2?sol.second.linear.bins[k].fields[i].mid_p:sol.second.bins[k].fields[i].mid_p;
            const auto response=(p-prev)/(D*Complex{1.,2*pi*k*tau[i]});
            return h<0?std::conj(response):response;
        };
        for (int h=0;h<=high;++h) {
            Complex a2=(h?0.:1.)+d(1,h)+d(2,h),a3=d(3,h);
            for (int j=-high;j<=high;++j) {
                a2+=.25*d(1,j)*d(1,h-j);
                a3+=.5*d(1,j)*d(2,h-j);
            }
            near(sol.second.bins[h].fields[i].mid_area/a,a2,1.e-13);
            near(sol.bins[h].fields[i].mid_area/a,a2+a3,1.e-13);
            near(second.bins[h].fields[i].mid_area/a,a2,1.e-12);
            if (i>1) {
                const auto& left=sol.bins[h].fields[i-1];
                const auto& right=sol.bins[h].fields[i];
                near(left.total,right.start_total,1.e-9);
                near(left.q,right.start_q,1.e-18);
            }
        }
    }
}

void invalid() {
    LinearModel wom;
    wom.friction=Friction::womersley;
    for (auto model:{wom,LinearModel{rho,0,9,0,-.002}}) {
        try { solve_third_order(single,{},Series(8),.1,1,model); }
        catch (const std::invalid_argument&) { continue; }
        throw std::runtime_error("invalid cubic model accepted");
    }
}
} // namespace

int main() {
    steady(3.1e-5);
    steady(-2.e-5);
    steady(0.);
    alias();
    junction();
    mixed_walls();
    invalid();
}
