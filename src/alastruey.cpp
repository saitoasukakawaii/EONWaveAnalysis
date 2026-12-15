#include <eonwave/alastruey.hpp>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace eon::wave {
namespace {
void finite(double x) {
    if (!std::isfinite(x)) throw std::invalid_argument("nonfinite combined wave data or result");
}

Intensity intensity(double dp,double du,double z) {
    const double f=.5*(dp+z*du), b=.5*(dp-z*du);
    Intensity r{dp*du,f*f/z,-b*b/z};
    finite(r.forward-r.backward);
    finite(r.total);
    return r;
}

// Delay the periodic inlet only. Neither history nor cycle pressures are periodic.
double delayed(const std::vector<Sample>& x,std::size_t i,double lag) {
    const auto shift=static_cast<std::size_t>(lag);
    const auto j=(i+x.size()-shift)%x.size();
    return std::lerp(x[j].q,x[j?j-1:x.size()-1].q,lag-shift);
}
} // namespace

Combined decompose(const Analysis& inlet,const Analysis& local,const Vessel& vessel,
                   double rho,double arrival,bool root,std::optional<History> model,
                   const Analysis* matched,double reference,std::span<const double> velocity) {
    const auto n=inlet.samples.size();
    const double period=n*inlet.dt;
    finite(period);
    finite(inlet.start_s);
    finite(reference);
    if (n<3 || !(period>0 && inlet.z>0 && arrival>=0 && arrival<period)
        || (root && arrival!=0) || (!velocity.empty() && velocity.size()!=n))
        throw std::invalid_argument("invalid cycle, velocity or arrival time");
    const double z=vessel.impedance(rho), zu=rho*vessel.speed_m_s;
    auto check=[&](const Analysis& a) {
        if (a.samples.size()!=n || a.start_s!=inlet.start_s || a.dt!=inlet.dt || a.z!=z)
            throw std::invalid_argument("incompatible combined wave grids or impedance");
        for (const auto& s:a.samples) { finite(s.p); finite(s.q); }
    };
    check(local);
    if (matched) check(*matched);
    double sum_p=0,sum_q=0,peak=0;
    for (const auto& s:local.samples) {
        sum_p+=s.p;
        sum_q+=s.q;
        peak=std::max(peak,std::abs(s.q));
    }
    finite(sum_p);
    finite(sum_q);
    if (root && matched) {
        for (std::size_t i=0;i<n;++i)
            if (std::abs(matched->samples[i].q-inlet.samples[i].q)>1e-9*peak)
                throw std::invalid_argument("matched run needs identical inlet flow");
    }
    Combined out;
    out.arrival_s=arrival;
    double excess0=0,conductance=0,decay=0;
    if (model) {
        finite(model->tau_s);
        excess0=inlet.samples.front().p-model->outflow_pa;
        finite(excess0);
        if (model->tau_s<=0 || excess0<0)
            throw std::invalid_argument("history needs tau > 0 and inlet P(0) >= Pout");
        decay=-std::expm1(-period/model->tau_s);
        // Eq. 17 at distal sites. Prescribed aortic inflow has no historical flow.
        if (!root) {
            const double driving=sum_p-n*model->outflow_pa;
            if (!(driving>0 && sum_q>=0))
                throw std::invalid_argument("history needs positive distal mean driving pressure and nonnegative mean flow");
            conductance=sum_q/driving;
            finite(conductance);
        }
    }
    double hp=0,prev=0,cp=0,last_u=0,last_corrected=0;
    for (std::size_t i=0;i<n;++i) {
        const auto& s=local.samples[i];
        const double pe=inlet.z*delayed(inlet.samples,i,arrival/inlet.dt);
        finite(pe);
        finite(s.p-pe);
        out.excess_w3.push_back(pe);
        out.reservoir_w3.push_back(s.p-pe);
        if (model) {
            const double tail=excess0*std::exp(-static_cast<double>(i)*inlet.dt/model->tau_s);
            HistorySample h{};
            h.pressure=model->outflow_pa+tail;
            h.previous=tail*decay;
            h.older=tail-h.previous;
            h.cycle=s.p-h.pressure;
            h.flow=tail*conductance;
            h.cycle_flow=s.q-h.flow;
            const double u=velocity.empty()?s.q/vessel.area_m2:velocity[i];
            const double corrected=u-h.flow/vessel.area_m2;
            finite(corrected);
            finite(h.cycle);
            if (i) {
                h.original=intensity(s.p-local.samples[i-1].p,u-last_u,zu);
                h.corrected=intensity(h.cycle-out.history.back().cycle,corrected-last_corrected,zu);
            }
            last_u=u;
            last_corrected=corrected;
            hp+=h.pressure;
            prev+=h.previous;
            out.history.push_back(h);
        }
        if (matched) {
            const auto& m=matched->samples[i];
            ConduitSample a{};
            a.p=m.p-reference;
            a.q=m.q;
            a.peripheral_p=s.p-a.p;
            a.peripheral_q=s.q-a.q;
            a.forward_p=.5*(a.p+z*a.q);
            a.backward_p=.5*(a.p-z*a.q);
            a.cardiac_p=pe;
            a.cardiac_q=pe/z;
            a.vascular_p=a.p-pe;
            a.vascular_q=a.q-a.cardiac_q;
            if (model) a.cycle_peripheral_p=a.peripheral_p-out.history.back().pressure;
            if (i) a.intensity=intensity(a.p-out.conduit.back().p,
                                         (a.q-out.conduit.back().q)/vessel.area_m2,zu);
            for (double x:{a.forward_p,a.backward_p,a.peripheral_p,a.peripheral_q,
                           a.vascular_p,a.vascular_q,a.cycle_peripheral_p.value_or(0)}) finite(x);
            cp+=a.p;
            out.conduit.push_back(a);
        }
    }
    auto ratio=[&](double sum) -> Scalar {
        if (sum_p==0) return {};
        finite(sum/sum_p);
        return sum/sum_p;
    };
    if (model) { out.history_fraction=ratio(hp); out.previous_fraction=ratio(prev); }
    if (matched) out.conduit_fraction=ratio(cp);
    return out;
}
} // namespace eon::wave
