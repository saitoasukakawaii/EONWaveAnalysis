#include <eonwave/lesion.hpp>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace eon::wave {
namespace {
double checked(double x) {
    if (!std::isfinite(x)) throw std::invalid_argument("nonfinite lesion signal or result");
    return x;
}
void valid(std::span<const double> x,std::size_t n) {
    if (n<3 || x.size()!=n) throw std::invalid_argument("invalid waveform length");
    for (double v:x) checked(v);
}
} // namespace

WaveformErrors waveform_errors(std::span<const double> model,std::span<const double> ref,
                               Quantity kind) {
    valid(model,ref.size());
    valid(ref,ref.size());
    const auto [lo,hi]=std::minmax_element(ref.begin(),ref.end());
    const auto [a,b]=std::minmax_element(model.begin(),model.end());
    const bool pressure=kind==Quantity::pressure;
    if (*hi<=0 || (pressure && *lo<=0))
        throw std::invalid_argument("relative errors require positive reference pressure or peak flow");
    double sum=0,peak=0;
    for (std::size_t i=0;i<ref.size();++i) {
        const double e=(model[i]-ref[i])/(pressure?ref[i]:*hi);
        sum+=e*e;
        peak=std::max(peak,std::abs(e));
    }
    return {checked(std::sqrt(sum/ref.size())),peak,checked((*b-*hi)/(*hi)),
            checked((*a-*lo)/(pressure?*lo:*hi))};
}

LesionBalance lesion_balance(std::span<const double> pp,std::span<const double> qp,
                             std::span<const double> pd,std::span<const double> qd,
                             double area,double rho) {
    const auto n=pp.size();
    for (auto x:{pp,qp,pd,qd}) valid(x,n);
    if (!(checked(area)>0 && checked(rho)>0)) throw std::invalid_argument("invalid area or density");
    auto power=[&](double p,double q) {
        const double u=q/area;
        return checked(q*(p+.5*rho*u*u));
    };
    LesionBalance s{};
    for (std::size_t i=0;i<n;++i) {
        const double a=power(pp[i],qp[i]),b=power(pd[i],qd[i]);
        s.proximal_w.push_back(a);
        s.distal_w.push_back(b);
        s.mean_drop_pa+=(pp[i]-pd[i])/n;
        s.mean_proximal_w+=a/n;
        s.mean_distal_w+=b/n;
        s.mean_loss_w+=(a-b)/n;
    }
    for (auto x:{s.mean_drop_pa,s.mean_proximal_w,s.mean_distal_w,s.mean_loss_w}) checked(x);
    return s;
}

std::vector<LesionBin> lesion_spectrum(const Analysis& p,const Analysis& d,bool symmetric,double floor) {
    if (p.z!=d.z || !(p.z>0) || p.start_s!=d.start_s || p.dt!=d.dt ||
        p.samples.size()!=d.samples.size() || p.bins.size()!=d.bins.size() || p.bins.size()<2 ||
        !(floor>=1.e-13 && floor<1))
        throw std::invalid_argument("need aligned traces with equal Z0, positive harmonics and valid floor");
    double drive=0,scale=0;
    for (std::size_t i=0;i<p.bins.size();++i) {
        const auto& l=p.bins[i];
        const auto& r=d.bins[i];
        if (l.hz!=r.hz) throw std::invalid_argument("harmonic mismatch");
        drive=std::max({drive,checked(std::abs(l.pf)),checked(std::abs(r.pb))});
        scale=std::max({scale,checked(std::abs(l.p)),checked(std::abs(r.p)),
                        checked(p.z*std::abs(l.q)),checked(p.z*std::abs(r.q))});
    }
    const double cutoff=std::max(floor*drive,1.e-13*scale);
    std::vector<LesionBin> out;
    for (std::size_t i=1;i<p.bins.size();++i) {
        const auto& l=p.bins[i];
        const auto& r=d.bins[i];
        LesionBin b{};
        b.hz=l.hz;
        b.timing_phase_bound_rad=l.timing_phase_bound_rad;
        if (std::abs(l.pf)>cutoff) {
            b.loaded_r=l.pb/l.pf;
            b.loaded_t=r.pf/l.pf;
        }
        if (symmetric) {
            // Even and odd excitation modes of [R T; T R]. A missing mode
            // leaves infinitely many solutions, even with large inlet flow.
            const Complex plus=l.pf+r.pb,minus=l.pf-r.pb;
            const auto low=std::min(std::abs(plus),std::abs(minus));
            const auto high=std::max(std::abs(plus),std::abs(minus));
            if (low>cutoff && low>high*floor) {
                const Complex even=(l.pb+r.pf)/plus,odd=(l.pb-r.pf)/minus;
                b.symmetric_r=.5*(even+odd);
                b.symmetric_t=.5*(even-odd);
                b.condition=high/low;
                b.passivity_gain=std::max(std::abs(even),std::abs(odd));
            }
        }
        out.push_back(b);
    }
    return out;
}
} // namespace eon::wave
