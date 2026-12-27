#include <eonwave/transient.hpp>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>
using namespace eon::wave;
namespace {
constexpr double rho=1000,area=1e-4,c=5.,length=.25,pout=600,z=rho*c/area;
constexpr double rd=2*z,compliance=8e-10;
const Vessel vessel{area,c,"reference"};
const std::vector<Station> tube{{"root",{},0,vessel,{}},{"tube",0,length,vessel,{}}};
const std::vector<RCR> rcr{{"tube",z,rd,compliance}};

void check(bool valid,const char* message) {
    if (!valid) throw std::runtime_error(message);
}
void close(double value,double expected,double tol) {
    if (!(std::abs(value-expected)<=tol)) {
        std::cerr<<value<<" vs "<<expected<<" tolerance "<<tol<<'\n';
        throw std::runtime_error("operating point or terminal mismatch");
    }
}
void equilibrium(Friction friction) {
    LinearModel model{rho,.004,9,pout};
    model.friction=friction;
    constexpr double q=4.e-5,ref=300.;
    const double friction_drop=(friction==Friction::fixed_profile?22:8)*std::numbers::pi*
                               model.viscosity*length*q/(2*area*area);
    auto target=[&](double s) {
        return 1+(pout-ref+(z+rd)*q+friction_drop/std::pow(s,4))/(2*rho*c*c);
    };
    // Independent scalar bisection. Resistance is proportional to r^(-4).
    double lo=1,hi=2;
    for (int i=0;i<60;++i) {
        const double s=(lo+hi)/2;
        if (s>target(s)) hi=s;
        else lo=s;
    }
    for (auto mode:{WallUpdate::single,WallUpdate::equilibrated}) {
        auto tree=tube;
        const auto result=linearize_mean_wall(tree,rcr,Series{0,q,2*q},.001,model,ref,mode);
        const bool single=mode==WallUpdate::single;
        const double ratio=single?target(1.):lo;
        check(single?result.updates==1:result.relative_residual<=1.e-11,"wall convergence");
        close(result.radius_ratio.at(1),ratio,2e-11);
        close(result.target_ratio.at(1),target(ratio),2e-11);
        close(result.relative_residual,std::abs(target(ratio)/ratio-1),2e-11);
        close(result.mean_pressure_pa.at(1),ref+2*rho*c*c*(target(ratio)-1),1e-6);
        for (auto& s:tree) {
            close(s.vessel.area_m2,area*ratio*ratio,5e-15);
            close(s.vessel.speed_m_s,c*std::sqrt(ratio),1e-10);
        }
    }
    auto tree=tube;
    // A rejected update must leave the input intact.
    bool rejected=false;
    try { linearize_mean_wall(tree,rcr,Series{0,q,q},.001,model,1.e6); }
    catch (const std::domain_error&) {rejected=true;}
    check(rejected && tree[1].vessel.speed_source=="reference","nonphysical wall update");
    const auto rest=linearize_mean_wall(tree,rcr,Series(5),.01,model,pout);
    check(rest.updates==0 && tree[1].vessel.area_m2==area,"unperturbed reference");
}

void first_return(const std::vector<RCR>& load) {
    // A linear ramp before any repeated reflection. Check both the
    // instantaneous reflection and the exponential capacitor relaxation.
    constexpr double dt=.001,delay=length/c,slope=1.e-4;
    const double rp=load[0].proximal,tau=compliance/(1/rd+1/(z+rp));
    auto flow=[&](double t) {
        if (t<=0) return 0.;
        const double pc=2*z*slope*rd/(rd+rp+z)*(t+tau*std::expm1(-t/tau));
        return (2*z*slope*t-pc)/(rp+z);
    };
    CharacteristicTree tree(tube,load,dt,rho,pout);
    for (int j=0;j<=100;++j) {
        const double t=j*dt,arrived=t-1.5*delay;
        tree.step(slope*t);
        const auto state=tree.sample();
        close(state.terminal_flow[1],flow(t-delay),2e-17);
        const double f=z*slope*std::max(0.,t-.5*delay);
        const double b=z*(slope*std::max(0.,arrived)-flow(arrived));
        close(state.pressure[1],pout+f+b,1e-9);
        close(state.flow[1],(f-b)/z,2e-17);
    }
}

double transient(const std::vector<RCR>& load,unsigned n) {
    // One exactly representable delay. Compare the late periodic state to
    // an independent continuous-frequency transfer at the true terminal.
    const double dt=1./n;
    constexpr double q0=3e-5;
    Series q(n);
    for (unsigned j=0;j<n;++j) q[j]=q0*(1.-std::cos(2*std::numbers::pi*j/n));
    const auto full=solve_periodic(tube,load,q,dt,1,{rho,0,9,pout});
    const auto [p,mid]=full.signals(1);
    const auto out=full.signals(1,false).second;
    CharacteristicTree t(tube,load,dt,rho,pout);
    double e=0;
    for (unsigned beat=0;beat<24;++beat) for (unsigned j=0;j<n;++j) {
        // At Rp=0, high frequencies reflect almost completely. Avoid
        // contaminating the mesh study with a sharp startup transient.
        const double ramp=beat>=2?1.:.5*(1-std::cos(std::numbers::pi*(beat+double(j)/n)/2));
        t.step(ramp*q[j]);
        if (beat!=23) continue;
        auto state=t.sample();
        e=std::max({e,std::abs(state.pressure[1]-p[j])/z,std::abs(state.flow[1]-mid[j]),
                    std::abs(state.terminal_flow[1]-out[j])});
    }
    return e/q0;
}

void coupled(const std::vector<RCR>& load) {
    // Check mass closure at every time step, including a fractional delay.
    constexpr double dt=.003,cv=1.e-8;
    CharacteristicTree tree(tube,load,dt,rho,pout);
    double pv=pout,volume=0;
    for (int i=0;i<1000;++i) {
        const auto ports=tree.ports(pv,cv);
        const double qin=3.e-5*(1-std::cos(i*.019)),qreturn=2.e-5*(1-std::cos(i*.012));
        pv=ports.venous_intercept-ports.venous_resistance*qreturn;
        tree.step_coupled(qin,pv);
        volume+=(qin-qreturn)*dt;
        close(tree.sample().pressure[0],ports.intercept+ports.z0*qin,2e-9);
        close(tree.stored_volume_change()+cv*(pv-pout),volume,2e-16);
    }
}
}

int main() {
    equilibrium(Friction::fixed_profile);
    equilibrium(Friction::womersley);
    for (double factor:{0.,.4,1.,4.}) {
        const std::vector<RCR> load{{"tube",factor*z,rd,compliance}};
        first_return(load);
        const double coarse=transient(load,200),fine=transient(load,800);
        std::cout<<"Rp/Zc "<<factor<<" errors "<<coarse<<" -> "<<fine<<'\n';
        check(fine<.07*coarse && fine<2.e-5,"terminal convergence");
        coupled(load);
    }
}
