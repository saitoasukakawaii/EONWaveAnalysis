#include <eonwave/harmonic_balance.hpp>
#include <eonwave/third_order.hpp>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>

using namespace eon::wave;
namespace {
constexpr double pi=std::numbers::pi,rho=1060.,area=1.e-4,c=5.,length=.32;
constexpr double D=rho*c*c,z=rho*c/area,flux=area*c;
const Vessel tube{area,c,"test"};
const std::vector<Station> single{{"root",{},0,tube,{}},{"tube",0,length,tube,z}};

void require(bool ok,const char* message) {
    if (!ok) throw std::runtime_error(message);
}
void near(Complex value,Complex expected,double tol) {
    if (!(std::abs(value-expected)<=tol)) {
        std::cerr<<value<<" vs "<<expected<<" tolerance "<<tol<<'\n';
        throw std::runtime_error("harmonic balance mismatch");
    }
}

void steady(double q) {
    constexpr double mu=.008,pout=1200.;
    const auto sol=solve_harmonic_balance(single,{},Series(8,q),.125,0,{rho,mu,9,pout},
                                          {.tolerance=1.e-12});
    const double drop=22*pi*mu*length*q/(area*area),pL=pout+z*q,p0=pL+drop/2;
    const double k=.5*rho*std::pow(q/area,2),rL=1-drop/(4*D);
    const auto& f=sol.bins.at(0).fields.at(1);
    near(f.p,pL,1.e-9);
    for (int i=0;i<3;++i) {
        const auto p=i==0?f.start_p:i==1?f.mid_p:f.p;
        const auto a=i==0?f.start_area:i==1?f.mid_area:f.area;
        const double r=1+(p.real()-p0)/(2*D);
        // Integrate the unexpanded steady momentum equation from here
        // to the load, with constant flow and radius ratio r.
        near(2*D/5*(std::pow(r,5)-std::pow(rL,5))-4*k*std::log(r/rL),drop*(1-.5*i),1.e-8);
        near(a,area*r*r,1.e-16);
        if (i!=1) near(i?f.total:f.start_total,p+k/std::pow(r,4),1.e-8);
    }
    near(sol.midpoint_area(0).at(0),f.start_area,1.e-16);
    near(sol.endpoints(1,true).end.flow_m3_s.at(0),q,1.e-17);
}

void small_signal() {
    // At weak amplitude the leading second and third harmonics agree
    // with the independently truncated perturbation hierarchy.
    constexpr unsigned n=37;
    Series q(n);
    for (unsigned j=0;j<n;++j) q[j]=.005*flux*std::sin(2*pi*j/n);
    const LinearModel model{rho,.004,2,0,.005};
    const auto sol=solve_harmonic_balance(single,{},q,1./n,12,model,{.tolerance=1.e-12});
    const auto cubic=solve_third_order(single,{},q,1./n,12,model);
    for (unsigned h:{1u,2u,3u}) {
        const auto ref=cubic.bins[h].fields[1].q;
        require(std::abs(ref)>1.e-15,"expected nonlinear outlet harmonic");
        near(sol.bins[h].fields[1].q/ref,1.,.001);
    }
    require(std::abs(sol.bins[4].fields[1].q)>1.e-16,"missing higher-order harmonic");
}

void junction() {
    const std::vector<Station> tree{{"root",{},0,tube,{}},{"trunk",0,.12,tube,{}},
        {"a",1,.17,{.5*area,5.4,"test"},{}},{"b",1,.11,{.8*area,4.7,"test"},1.7*z}};
    const std::vector<RCR> loads{{"a",.8*z,3.5*z,1.e-9}};
    LinearModel model{rho,.004,2,450.,.005};
    model.wall_overrides_s={{"a",0.},{"b",.009}};
    Series q(43);
    for (unsigned j=0;j<q.size();++j)
        q[j]=1.4e-5*(1+.9*std::cos(2*pi*j/q.size())+.5*std::sin(6*pi*j/q.size()));
    const auto run=[&](BalanceSettings settings) {
        return solve_harmonic_balance(tree,loads,q,1./q.size(),12,model,settings);
    };
    const auto sol=run({}),fine=run({.history=0,.refinement=2,.oversampling=2});
    require(sol.trace.size()>1 && sol.trace.back().relative_residual<=1.e-9 &&
            sol.verification.relative_residual<=1.e-9 && sol.verification.min_radius_ratio>0 &&
            sol.verification.max_speed_ratio<1,"unverified fixed point");
    require(fine.panels==2*sol.panels && fine.product_samples==2*sol.product_samples,"refinement");
    for (std::size_t h=0;h<sol.bins.size();++h) {
        const auto& f=sol.bins[h].fields;
        const double offset=h?0.:model.outflow_pa;
        near(f[1].start_q,f[0].q,1.e-17);
        near(f[1].q,f[2].start_q+f[3].start_q,1.e-17);
        near(f[1].total,f[2].start_total,1.e-9);
        near(f[1].total,f[3].start_total,1.e-9);
        near(f[2].p,offset+loads.front().impedance(sol.bins[h].hz)*f[2].q,1.e-9);
        near(f[3].p,offset+1.7*z*f[3].q,1.e-9);
        for (std::size_t i=1;i<tree.size();++i) {
            const auto& b=fine.bins[h].fields[i];
            near(f[i].mid_p,b.mid_p,1.e-5);
            near(f[i].mid_q,b.mid_q,1.e-13);
            near(f[i].mid_area,b.mid_area,1.e-13);
        }
    }
    const auto inlet=sol.signals(0).second;
    for (std::size_t j=0;j<q.size();++j) near(inlet.at(j),q[j],1.e-17);
    try { (void)run({.iterations=1}); }
    catch (const std::runtime_error&) { return; }
    throw std::runtime_error("accepted unconverged solution");
}
} // namespace

int main() {
    steady(0.);
    steady(5.e-5);
    steady(-3.e-5);
    small_signal();
    junction();
}
