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

Distributed distributed_reservoir(const Analysis& inlet,double ct,double pout,
                                  std::span<const TerminalTrace> terminals) {
    const auto n=inlet.samples.size();
    if (n<3 || !(ct>0 && inlet.dt>0) || terminals.empty())
        throw std::invalid_argument("invalid distributed reservoir inputs");
    finite(ct);
    finite(pout);
    double dp=0,q=0;
    for (const auto& s:inlet.samples) {
        dp+=s.p-pout;
        q+=s.q;
    }
    finite(dp);
    finite(q);
    if (dp<=0 || q<=0) throw std::invalid_argument("need positive mean driving pressure and inflow");
    const double rt=dp/q,tau=rt*ct,h=inlet.dt/tau;
    finite(rt);
    finite(tau);
    finite(h);
    if (h<=0) throw std::invalid_argument("unresolved relaxation time");
    // Exact exponential convolution for piecewise linear flow. A slope is
    // constant over the interval, so the terminal terms use increments only.
    const double b=-std::expm1(-h);
    const double a=h<1e-4 ? h*(.5-h*(1./6-h/24)) : 1-b/h;
    Series normal(n),stopped(2*n);
    for (const auto& t:terminals) {
        if (t.q.size()!=n || t.stopped.size()!=2*n ||
            !(t.rp>=0 && t.rd>0 && t.compliance>=0))
            throw std::invalid_argument("invalid terminal flow or load");
        finite(t.rp+t.rd);
        finite(t.compliance);
        for (double x:t.q) finite(x);
        for (double x:t.stopped) finite(x);
        if (std::abs(t.q.front()-t.stopped.front())>1e-15+1e-9*std::abs(t.q.front()))
            throw std::invalid_argument("stopped and driven runs need identical initial terminal flow");
        const double factor=(t.compliance/ct)*t.rp*(t.rd/(t.rp+t.rd))*(b/h);
        finite(factor);
        for (std::size_t i=1;i<n;++i) normal[i]+=factor*(t.q[i]-t.q[i-1]);
        for (std::size_t i=1;i<2*n;++i) stopped[i]+=factor*(t.stopped[i]-t.stopped[i-1]);
    }
    Distributed out{rt,ct,{tau,pout,{}},{}};
    auto& hist=out.history.continuation_pa;
    auto& pr=out.reservoir_pa;
    hist.push_back(inlet.samples[0].p);
    pr.push_back(hist.front());
    for (std::size_t i=1;i<2*n;++i) {
        hist.push_back(hist.back()+b*(pout-hist.back())+stopped[i]);
        finite(hist.back());
        if (i<n) {
            const double q0=inlet.samples[i-1].q, q1=inlet.samples[i].q;
            pr.push_back(pr.back()+b*(pout-pr.back())+rt*(b*q0+a*(q1-q0))+normal[i]);
            finite(pr.back());
        }
    }
    return out;
}

Combined decompose(const Analysis& inlet,const Analysis& local,const Vessel& vessel,
                   double rho,double arrival,bool root,const std::optional<History>& model,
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
        if (!model->continuation_pa.empty() && (model->continuation_pa.size()!=2*n ||
            model->continuation_pa.front()!=inlet.samples.front().p))
            throw std::invalid_argument("invalid zero-inflow continuation");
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
            const auto& stopped=model->continuation_pa;
            const double tail=stopped.empty()?excess0*std::exp(-static_cast<double>(i)*inlet.dt/model->tau_s)
                                             :stopped[i]-model->outflow_pa;
            HistorySample h{};
            h.pressure=model->outflow_pa+tail;
            h.older=stopped.empty()?tail*(1-decay):stopped[i+n]-model->outflow_pa;
            h.previous=stopped.empty()?tail*decay:tail-h.older;
            finite(h.previous);
            h.cycle=s.p-h.pressure;
            h.flow=tail*conductance;
            h.previous_flow=h.previous*conductance;
            h.older_flow=h.older*conductance;
            finite(h.previous_flow);
            finite(h.older_flow);
            h.cycle_flow=s.q-h.flow;
            const double u=velocity.empty()?s.q/vessel.area_m2:velocity[i];
            const double corrected=u-h.flow/vessel.area_m2;
            finite(corrected);
            finite(h.cycle);
            finite(h.cycle_flow);
            finite(h.flow);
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
