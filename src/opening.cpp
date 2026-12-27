#include <eonwave/opening.hpp>
#include "fft.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace eon::wave {
namespace {
void valid(bool ok,const char* message) {
    if (!ok) throw std::invalid_argument(message);
}

double checked(double value) {
    if (!std::isfinite(value)) throw std::overflow_error("opening balance out of range");
    return value;
}

// Neumaier summation also handles a large term after a small partial sum.
struct Sum {
    double main{},correction{};
    void add(double v) {
        const double x=checked(main+v);
        correction+=std::abs(main)>=std::abs(v)?(main-x)+v:(v-x)+main;
        main=x;
    }
    double value() const { return checked(main+correction); }
};
struct Transport {
    Sum positive,negative,net;
    void add(double x) {
        net.add(x);
        if (x>0) positive.add(x);
        if (x<0) negative.add(-x);
    }
    double gross() const { return checked(positive.value()+negative.value()); }
    PortTransport result(double low,double high) const {
        const auto q=net.value();
        return {positive.value(),negative.value(),q,checked(q-low),checked(q+high)};
    }
};

OpeningPower pressure_work(std::span<const OpeningStep> steps,
                           std::span<const OpeningPressure> pressure,double duration) {
    const auto n=steps.size();
    valid(pressure.size()==n,"missing cut pressures");
    const bool spatial=pressure.front().entry_nonuniform_w.has_value();
    bool uniform=true;
    const double dt=duration/double(n);
    Series p(n),q(n);
    Sum dp,flow,in,out,covariance;
    double rms=0;
    for (std::size_t j=0;j<n;++j) {
        const auto& a=steps[j];
        const auto& b=pressure[j];
        valid(b.entry_nonuniform_w.has_value()==spatial && b.exit_nonuniform_w.has_value()==spatial,
              "incomplete spatial pressure work");
        uniform=uniform && std::abs(a.dt_s-dt)<=1.e-11*dt;
        const double weight=a.dt_s/duration;
        // Right endpoints t = dt, ..., T. The last sample has phase zero.
        const auto k=(j+1)%n;
        p[k]=checked(b.entry_pa-b.exit_pa);
        const double e=checked(a.entry.relative_m3()/a.dt_s),x=checked(a.exit.relative_m3()/a.dt_s);
        q[k]=std::midpoint(e,x);
        rms=std::hypot(rms,std::sqrt(weight)*p[k]);
        dp.add(weight*p[k]);
        flow.add(weight*q[k]);
        in.add(weight*p[k]*e);
        out.add(weight*p[k]*x);
        if (spatial) covariance.add(weight*checked(*b.entry_nonuniform_w-*b.exit_nonuniform_w));
    }
    OpeningPower result{};
    result.mean_drop_pa=dp.value();
    result.rms_drop_pa=checked(rms);
    result.mean_flow_m3_s=flow.value();
    result.entry_uniform_w=in.value();
    result.exit_uniform_w=out.value();
    result.uniform_w=std::midpoint(in.value(),out.value());
    result.dc_w=checked(dp.value()*flow.value());
    Sum ac;
    for (std::size_t j=0;j<n;++j) {
        const auto k=(j+1)%n;
        p[k]=checked(p[k]-result.mean_drop_pa);
        q[k]=checked(q[k]-result.mean_flow_m3_s);
        ac.add(steps[j].dt_s/duration*p[k]*q[k]);
    }
    result.ac_w=ac.value();
    if (spatial) {
        result.nonuniform_w=covariance.value();
        result.total_w=checked(result.uniform_w+covariance.value());
    }
    if (!uniform) return result;
    result.bins.push_back({0.,result.mean_drop_pa,result.mean_flow_m3_s,result.dc_w,0.});
    Sum spectrum;
    spectrum.add(result.dc_w);
    if (n>1) {
        const detail::Transform plan(n);
        auto transform=[&](const Series& data) {
            std::vector<Complex> y(n);
            for (std::size_t i=0;i<n;++i) y[i]=data[i]/double(n);
            plan.transform(y,false);
            if (n%2==0) y[n/2]=y[n/2].real();
            return y;
        };
        const auto a=transform(p),b=transform(q);
        for (std::size_t h=1;h<=n/2;++h) {
            const auto work=(a[h]*std::conj(b[h]))*(2*h==n?1.:2.);
            result.bins.push_back({checked(double(h)/duration),a[h],b[h],checked(work.real()),checked(work.imag())});
            spectrum.add(work.real());
        }
    }
    result.spectral_error_w=checked(spectrum.value()-result.uniform_w);
    return result;
}
} // namespace

OpeningCycle audit_opening(std::span<const OpeningStep> steps,double period,
                           std::size_t entry_interior,std::size_t exit_interior,
                           double absolute,double relative,std::span<const OpeningPressure> pressure) {
    valid(!steps.empty() && period>0 && absolute>=0 && relative>=0 && relative<=1 &&
          std::isfinite(period) && std::isfinite(absolute),"invalid opening period or tolerance");
    OpeningCycle out{};
    out.period_s=period;
    out.steps.reserve(steps.size());
    Transport entry,exit,defect;
    Sum duration,wall,change,scale,abs_div,abs_geom;
    Sum drift_in,drift_out;
    const bool drift=steps.front().entry_last_change_m3_s.has_value();
    auto previous=steps.front().before_m3;
    for (const auto& step:steps) {
        const auto& [dt,a,b,div,inlet,outlet,boundary,de,dx]=step;
        valid(dt>0 && a>0 && b>0 && std::isfinite(dt) && std::isfinite(a) &&
              std::isfinite(b) && std::isfinite(div),"invalid duration, volume or divergence");
        valid(de.has_value()==drift && dx.has_value()==drift,"incomplete previous cycle");
        if (drift) {
            drift_in.add(checked(dt*de.value()));
            drift_out.add(checked(dt*dx.value()));
        }
        double size=std::max(a,b),sweep_scale=size;
        for (const auto& f:{inlet,outlet,boundary}) {
            sweep_scale=std::max(sweep_scale,std::abs(f.swept_m3));
            for (double x:{f.spatial_m3,f.mesh_end_m3,f.swept_m3}) {
                valid(std::isfinite(x),"nonfinite surface volume");
                size=std::max(size,std::abs(x));
            }
        }
        const double tol=5.e-11*size;
        valid(std::abs(a-previous)<=5.e-11*std::max(a,previous),"discontinuous opening volume");
        previous=b;
        const double e=checked(inlet.relative_m3()),x=checked(outlet.relative_m3());
        const double w=checked(boundary.relative_m3());
        const double dv=b-a;
        const double balance=checked(dv-e+x+w);
        const double geom=checked(dv+inlet.mesh_end_m3-outlet.mesh_end_m3-boundary.mesh_end_m3);
        const double gcl=checked(dv+inlet.swept_m3-outlet.swept_m3-boundary.swept_m3);
        const double error=checked(balance-geom-div);
        valid(std::abs(gcl)<=5.e-11*sweep_scale,"geometric conservation failed");
        valid(std::abs(error)<=tol,"volume and surface divergence disagree");
        out.steps.push_back({dv,balance,geom,gcl,error});
        out.max_gcl_m3=std::max(out.max_gcl_m3,std::abs(gcl));
        out.max_divergence_error_m3=std::max(out.max_divergence_error_m3,std::abs(error));
        duration.add(dt); scale.add(size);
        entry.add(e); exit.add(x); wall.add(w); change.add(dv);
        abs_div.add(std::abs(div)); abs_geom.add(std::abs(geom)); defect.add(balance);
    }
    valid(std::abs(duration.value()-period)<=1.e-10*period,"expected one complete opening cycle");
    if (!pressure.empty()) out.power=pressure_work(steps,pressure,duration.value());
    // For r=dV-e+x+w, e'=e+lambda*r and x'=x-(1-lambda)*r
    // exhaust the minimum L1 repair for this step, 0<=lambda<=1.
    out.entry=entry.result(defect.negative.value(),defect.positive.value());
    out.exit=exit.result(defect.positive.value(),defect.negative.value());
    out.change_m3=change.value();
    out.wall_m3=wall.value();
    out.signed_defect_m3=defect.net.value();
    out.abs_defect_m3=defect.gross();
    out.gross_m3=std::max(entry.gross(),exit.gross());
    out.abs_geometry_m3=abs_geom.value();
    if (drift) out.last_beat_change_m3=std::max(std::abs(drift_in.value()),std::abs(drift_out.value()));
    out.abs_divergence_m3=abs_div.value();
    out.roundoff_m3=64*std::numeric_limits<double>::epsilon()*scale.value();
    const double fixed=checked(absolute+out.abs_defect_m3+out.roundoff_m3);
    out.threshold_m3=checked(fixed+relative*out.gross_m3);
    const double a=out.entry.net_m3,b=out.exit.net_m3;
    const double smaller=std::max(std::min(a,b),-std::max(a,b));
    const double remaining=checked(smaller-fixed);
    out.margin_m3=checked(remaining-relative*out.gross_m3);
    out.direction="unresolved";
    if (!entry_interior || !exit_interior) {
        out.reason="rim_only";
    } else {
        if (out.gross_m3>0) {
            out.critical_rtol=std::max(0.,remaining)/out.gross_m3;
            // Returning the reported cutoff to the CLI must fail the
            // strict test even if multiplying it back rounds downward.
            if (remaining>0 && relative==*out.critical_rtol) out.margin_m3=0;
        }
        if ((a<0 && b>0) || (b<0 && a>0)) out.reason="opposite_faces";
        else if (out.margin_m3<=0) out.reason="within_tolerance";
        else {
            out.direction=a>0?"forward":"reverse";
            out.reason="both_faces";
        }
    }
    return out;
}

OpeningEnvelope compare_openings(std::span<const OpeningSummary> records) {
    valid(records.size()>=2,"expected at least two opening histories for comparison");
    const auto& first=records.front();
    OpeningEnvelope out{};
    out.minimum_net_m3=out.maximum_net_m3=first.entry.net_m3;
    out.min_margin_m3=std::numeric_limits<double>::max();
    out.maximum_drift_m3=first.last_beat_change_m3;
    bool forward=false,reverse=false,unresolved=false,zero_gross=false;
    for (const auto& r:records) {
        valid(r.period_s>0 && std::isfinite(r.period_s) &&
              std::abs(first.period_s-r.period_s)<=1.e-10*r.period_s,"inconsistent opening periods");
        const double drift=r.last_beat_change_m3.value_or(0.);
        valid(r.last_beat_change_m3.has_value()==out.maximum_drift_m3.has_value() &&
              drift>=0 && std::isfinite(drift),"inconsistent previous cycle data");
        const auto a=r.entry.net_m3,b=r.exit.net_m3;
        valid(std::isfinite(a) && std::isfinite(b) && std::isfinite(r.threshold_m3) &&
              r.threshold_m3>=0 && std::isfinite(r.gross_m3) && r.gross_m3>=0 &&
              (r.direction=="forward" || r.direction=="reverse" || r.direction=="unresolved"),
              "invalid opening summary");
        valid((r.direction!="forward" || (a>0 && b>0 && r.margin_m3>0)) &&
              (r.direction!="reverse" || (a<0 && b<0 && r.margin_m3>0)),
              "inconsistent opening signs");
        const double remaining=checked(r.margin_m3-drift);
        if (out.maximum_drift_m3) out.maximum_drift_m3=std::max(*out.maximum_drift_m3,drift);
        out.minimum_net_m3=std::min({out.minimum_net_m3,a,b});
        out.maximum_net_m3=std::max({out.maximum_net_m3,a,b});
        out.max_threshold_m3=std::max(out.max_threshold_m3,r.threshold_m3);
        out.min_margin_m3=std::min(out.min_margin_m3,remaining);
        if (r.gross_m3>0) {
            const auto fraction=checked(remaining/r.gross_m3);
            out.min_margin_fraction=std::min(out.min_margin_fraction.value_or(fraction),fraction);
        } else zero_gross=true;
        forward|=r.direction=="forward";
        reverse|=r.direction=="reverse";
        unresolved|=r.direction=="unresolved";
    }
    if (zero_gross) out.min_margin_fraction.reset();
    out.direction="unresolved";
    if (forward && reverse) out.reason="changed_direction";
    else if (unresolved || zero_gross) out.reason="unresolved_member";
    else if (out.min_margin_m3<=0) out.reason="beat_drift";
    else {
        out.direction=forward?"forward":"reverse";
        out.reason="consistent";
    }
    return out;
}
} // namespace eon::wave
