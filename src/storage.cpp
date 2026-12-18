#include <eonwave/alastruey.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace eon::wave {
double ElasticStorage::compliance(double pressure) const {
    const double c=reference_compliance+slope*(pressure-reference_pa);
    if (!(pressure>minimum_pa && c>0 && std::isfinite(c)))
        throw std::invalid_argument("pressure outside the elastic wall domain");
    return c;
}

ElasticReservoir elastic_reservoir(const Analysis& inlet,std::span<const Station> tree,
                                   std::span<const TerminalTrace> terminals,double rho,
                                   double reference_pa,double pout) {
    if (!(rho>0 && std::isfinite(rho) && std::isfinite(reference_pa)) || tree.empty())
        throw std::invalid_argument("invalid elastic reservoir inputs");
    ElasticStorage law{reference_pa,0.,0.,-std::numeric_limits<double>::infinity()};
    for (const auto& segment:tree) {
        const auto& v=segment.vessel;
        const double k=rho*v.speed_m_s*v.speed_m_s;
        if (!(segment.length_m>=0 && v.area_m2>0 && v.speed_m_s>0 && k>0 && std::isfinite(k)))
            throw std::invalid_argument("invalid elastic segment");
        if (segment.length_m==0) continue;
        // A(P)=A0[1+(P-Pd)/(2 rho c0^2)]^2. Each physical length
        // contributes once, including both halves of a split segment.
        const double c=segment.length_m*v.area_m2/k;
        law.reference_compliance+=c;
        law.slope+=c/(2*k);
        law.minimum_pa=std::max(law.minimum_pa,reference_pa-2*k);
    }
    if (!(law.slope>0 && std::isfinite(law.slope)))
        throw std::invalid_argument("need positive arterial storage");
    for (const auto& t:terminals) {
        if (!(t.rp>=0 && t.rd>0 && t.compliance>=0))
            throw std::invalid_argument("invalid terminal storage");
        law.reference_compliance+=t.compliance*(t.rd/(t.rp+t.rd));
    }
    // Reuse W2's validation, resistance estimate and fixed-C reference.
    auto fixed=distributed_reservoir(inlet,law.reference_compliance,pout,terminals);
    const auto n=inlet.samples.size();
    const auto rt=fixed.resistance;
    const auto dt=inlet.dt;
    const double initial=inlet.samples.front().p;
    law.compliance(initial);
    auto integrate=[&](bool stopped) {
        const auto count=stopped?2*n:n;
        Series p(count,initial);
        Series correction(count,0.);
        for (const auto& t:terminals) {
            const auto& q=stopped?t.stopped:t.q;
            const double alpha=t.compliance*t.rp*(t.rd/(t.rp+t.rd));
            for (std::size_t j=1;j<count;++j)
                correction[j]+=alpha*(q[j]-q[j-1]);
        }
        for (std::size_t j=1;j<count;++j) {
            const double prev=p[j-1];
            const double q=stopped?0.:.5*(inlet.samples[j-1].q+inlet.samples[j].q);
            // Trapezoidal net flux, exact integral of affine C(P).
            // Solve slope*dP^2/2 + b*dP = v on the positive-C branch.
            const double v=dt*(q-(prev-pout)/rt)+correction[j];
            const double b=law.compliance(prev)+.5*dt/rt;
            const double disc=b*b+2*law.slope*v;
            if (!(disc>0 && std::isfinite(disc)))
                throw std::invalid_argument("elastic storage step has no admissible root");
            p[j]=prev+2*v/(b+std::sqrt(disc));
            law.compliance(p[j]);
        }
        return p;
    };
    auto normal=integrate(false);
    auto arrest=integrate(true);
    // tau_s labels the reference exponential only. The full continuation
    // takes precedence throughout decompose().
    Distributed variable{rt,law.reference_compliance,
                         {fixed.history.tau_s,pout,std::move(arrest)},std::move(normal)};
    return {law,std::move(fixed),std::move(variable)};
}

SourceBeat wave_sources(const Analysis& local,const Combined& combined,double pout) {
    const auto n=local.samples.size();
    if (!n || n!=combined.conduit.size() || n!=combined.history.size() ||
        !(local.dt>0 && std::isfinite(local.dt) && std::isfinite(pout)))
        throw std::invalid_argument("wave sources require aligned history and matched data");
    SourceBeat out{};
    out.waves.reserve(n);
    for (std::size_t j=0;j<n;++j) {
        const auto& s=local.samples[j];
        const auto& h=combined.history[j];
        const auto& c=combined.conduit[j];
        if (!c.cycle_peripheral_p) throw std::invalid_argument("missing current peripheral pressure");
        SourceSample a{{pout,h.older,h.previous,*c.cycle_peripheral_p,c.cardiac_p,c.vascular_p},
                       {0.,h.older_flow,h.previous_flow,c.peripheral_q-h.flow,c.cardiac_q,c.vascular_q}};
        double sp=0,sq=0;
        for (std::size_t i=0;i<a.p.size();++i) {
            sp+=a.p[i]; sq+=a.q[i];
            auto& summary=out.summary[i];
            summary.mean_p+=a.p[i]/n;
            summary.mean_q+=a.q[i]/n;
            // Keep the measured local Q common to all pressure terms.
            summary.work_j+=a.p[i]*s.q*local.dt;
            if (!std::isfinite(summary.mean_p) || !std::isfinite(summary.mean_q) ||
                !std::isfinite(summary.work_j))
                throw std::overflow_error("nonfinite wave source");
        }
        out.max_pressure_error=std::max(out.max_pressure_error,std::abs(sp-s.p));
        out.max_flow_error=std::max(out.max_flow_error,std::abs(sq-s.q));
        if (s.p>local.samples[out.peak].p) out.peak=j;
        if (s.p<local.samples[out.trough].p) out.trough=j;
        out.waves.push_back(a);
    }
    for (std::size_t i=0;i<out.summary.size();++i)
        out.summary[i].pulse_pa=out.waves[out.peak].p[i]-out.waves[out.trough].p[i];
    return out;
}
} // namespace eon::wave
