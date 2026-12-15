#include <eonwave/heart.hpp>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace eon::wave {
namespace {
void positive(double value) {
    if (!(value>0) || !std::isfinite(value)) throw std::invalid_argument("invalid heart parameter");
}
double interval(const HeartModel& m,unsigned steps) {
    if (steps<3) throw std::invalid_argument("need at least three steps per beat");
    for (double x:{m.period_s,m.rho,m.return_resistance,m.venous_compliance,
                   m.initial_atrial_m3,m.initial_ventricular_m3}) positive(x);
    if (!std::isfinite(m.initial_venous_pa) || !std::isfinite(m.initial_arterial_pa))
        throw std::invalid_argument("nonfinite initial pressure");
    for (const auto& v:{m.avv,m.aortic})
        for (double x:{v.length_m,v.annulus_m2,v.open_per_pa_s,v.close_per_pa_s}) positive(x);
    return m.period_s/steps;
}

// Double-Hill activation with a periodic shift. Normalize on the continuous
// phase interval so that changing the timestep does not change the amplitude.
double hill(const Chamber& c,double x) {
    return 1/(1+std::pow(c.tau1_fraction/x,c.m1))/(1+std::pow(x/c.tau2_fraction,c.m2));
}
double scale(const Chamber& c) {
    for (double x:{c.emin,c.emax,c.tau1_fraction,c.tau2_fraction,c.m1,c.m2}) positive(x);
    if (c.emax<c.emin || !(c.onset_fraction>=0 && c.onset_fraction<1) ||
        !(c.source_s_m3>=0 && std::isfinite(c.source_s_m3)) || !std::isfinite(c.v0))
        throw std::invalid_argument("invalid chamber parameter");
    double lo=0,hi=1;
    for (int i=0;i<64;++i) {
        const double x=(lo+hi)/2;
        const double rise=c.m1/(1+std::pow(x/c.tau1_fraction,c.m1));
        const double fall=c.m2/(1+std::pow(c.tau2_fraction/x,c.m2));
        if (rise>fall) lo=x;
        else hi=x;
    }
    const double peak=hill(c,hi);
    positive(peak);
    return (c.emax-c.emin)/peak;
}
double elastance(const Chamber& c,double phase,double gain) {
    double x=phase-c.onset_fraction;
    if (x<0) x+=1;
    return x==0?c.emin:c.emin+gain*hill(c,x);
}

struct ValveState { double opening,flow; };
ValveState valve(const DynamicValve& v,double rho,double dt,double dp,double xi,double old_flow) {
    // Exact opening update at constant end-step pressure difference.
    const double gate=dp>=0?xi-(1-xi)*std::expm1(-v.open_per_pa_s*dp*dt)
                           :xi*std::exp(v.close_per_pa_s*dp*dt);
    const double area=gate*v.annulus_m2;
    if (area==0) return {0,0};
    // Implicit Bernoulli loss, rationalized signed quadratic root. No area
    // floor, clipping of reverse flow, or division by a closing orifice.
    const double b=old_flow+dt*area*dp/(rho*v.length_m);
    const double a=std::sqrt(area);
    return {gate,b*(2*a/(a+std::sqrt(area+2*dt*std::abs(b)/v.length_m)))};
}
} // namespace

CardiacLoop::CardiacLoop(std::span<const Station> tree,std::span<const RCR> loads,
                         const HeartModel& m,unsigned steps,std::span<const Stenosis> stenoses)
    :model_(m),dt_(interval(m,steps)),scale_a_(scale(m.atrium)),scale_v_(scale(m.ventricle)),
     steps_(steps),tree_(tree,loads,dt_,m.rho,m.initial_arterial_pa,stenoses) {
    state_.va=m.initial_atrial_m3;
    state_.vv=m.initial_ventricular_m3;
    state_.pven=m.initial_venous_pa;
}

HeartSample CardiacLoop::step() {
    const auto& m=model_;
    const auto port=tree_.ports(state_.pven,m.venous_compliance);
    const double phase=double(index_)/steps_;
    auto s=state_;
    s.phase_s=m.period_s*phase;
    s.ea=elastance(m.atrium,phase,scale_a_);
    s.ev=elastance(m.ventricle,phase,scale_v_);
    // Iterate the three flows at a single time level. The old valve states
    // and arterial delay buffers remain frozen until all residuals converge.
    for (s.iterations=1;s.iterations<=64;++s.iterations) {
        s.va=state_.va+dt_*(s.qreturn-s.qavv);
        s.vv=state_.vv+dt_*(s.qavv-s.qao);
        s.pa=s.ea*(s.va-m.atrium.v0)*(1-m.atrium.source_s_m3*s.qavv);
        s.pv=s.ev*(s.vv-m.ventricle.v0)*(1-m.ventricle.source_s_m3*s.qao);
        s.pao=port.intercept+port.z0*s.qao+port.inlet.drop(s.qao);
        s.pven=port.venous_intercept-port.venous_resistance*s.qreturn;
        const auto a=valve(m.avv,m.rho,dt_,s.pa-s.pv,state_.xi_avv,state_.qavv);
        const auto v=valve(m.aortic,m.rho,dt_,s.pv-s.pao,state_.xi_ao,state_.qao);
        const double ret=(port.venous_intercept-s.pa)/(m.return_resistance+port.venous_resistance);
        if (!std::isfinite(ret) || !std::isfinite(a.flow) || !std::isfinite(v.flow) ||
            !(a.opening>=0 && a.opening<=1 && v.opening>=0 && v.opening<=1))
            throw std::runtime_error("nonfinite cardiac step");
        const double residual=std::max({std::abs(ret-s.qreturn),std::abs(a.flow-s.qavv),
                                        std::abs(v.flow-s.qao)});
        if (residual<1.e-15) {
            if (!(s.va>0 && s.vv>0)) throw std::runtime_error("nonpositive chamber volume");
            s.xi_avv=a.opening;
            s.xi_ao=v.opening;
            tree_.step_coupled(s.qao,s.pven);
            state_=s;
            index_=(index_+1)%steps_;
            return s;
        }
        s.qreturn=ret;
        s.qavv=a.flow;
        s.qao=v.flow;
    }
    throw std::runtime_error("cardiac coupling did not converge, increase steps per beat");
}

double CardiacLoop::volume_error_m3() const {
    return tree_.stored_volume_change()+(state_.va-model_.initial_atrial_m3)
           +(state_.vv-model_.initial_ventricular_m3)
           +model_.venous_compliance*(state_.pven-model_.initial_venous_pa);
}
} // namespace eon::wave
