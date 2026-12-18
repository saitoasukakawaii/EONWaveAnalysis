#include <eonwave/inverse.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <set>
#include <stdexcept>
#include <unordered_map>

namespace eon::wave {
namespace {
constexpr double two_pi=2*std::numbers::pi;
void require(bool test,const char* message) {
    if (!test) throw std::invalid_argument(message);
}
void check(double x) {
    if (!std::isfinite(x)) throw std::overflow_error("nonfinite inverse response");
}
Complex coefficient(std::span<const double> x,unsigned k) {
    Complex sum{};
    for (std::size_t j=0;j<x.size();++j)
        sum+=x[j]*std::polar(1./x.size(),-two_pi*k*j/x.size());
    check(std::abs(sum));
    return sum;
}
Complex value(const PeriodicBin& bin,const Measurement& m) {
    const auto& x=bin.fields[m.station];
    return m.flow?x.mid_q:x.mid_p;
}
struct Observation {
    Complex measured,drive,after_flow;
    double weight;
};
// For one terminal impedance change u = Znew/Zbase - 1, all channels
// have the same denominator. The numerators include the changed inflow.
struct Record {
    double omega;
    Complex baseline_z,feedback;
    std::vector<Complex> gains;
};
struct Point { double r=0,c=0; };
struct Normal {
    double loss=0, gr=0,gc=0,rr=0,rc=0,cc=0;
};
struct Problem {
    const InverseOptions& options;
    const RCR& load;
    const std::vector<Observation>& observations;
    std::vector<Record> records;
    Normal evaluate(Point x) const {
        const double rd=load.distal*std::exp(x.r),cap=load.compliance*std::exp(x.c);
        Normal out;
        std::size_t j=0;
        for (const auto& h:records) {
            const Complex s{0.,h.omega*rd*cap},q=1.+s;
            const auto u=(load.proximal+rd/q-h.baseline_z)/h.baseline_z;
            const auto den=1.+h.feedback*u;
            const auto v=u/den;
            const auto dr=rd/(q*q*h.baseline_z*den*den);
            for (const auto& gain:h.gains) {
                const auto& o=observations[j++];
                const auto residual=o.weight*(gain*v-(o.measured-o.drive));
                const auto a=options.fit==FitParameter::compliance?Complex{}:o.weight*gain*dr;
                const auto b=options.fit==FitParameter::distal?Complex{}:-s*o.weight*gain*dr;
                out.loss+=std::norm(residual);
                out.gr+=std::real(std::conj(a)*residual);
                out.gc+=std::real(std::conj(b)*residual);
                out.rr+=std::norm(a);
                out.rc+=std::real(std::conj(a)*b);
                out.cc+=std::norm(b);
            }
        }
        check(out.loss+out.rr+out.cc);
        return out;
    }

    OutletFit optimize(double signal) const {
        const double low=std::log(options.lower),high=std::log(options.upper);
        const bool fit_r=options.fit!=FitParameter::compliance,fit_c=options.fit!=FitParameter::distal;
        // Logarithmic coarse search including the unperturbed endpoint.
        std::vector<double> grid{0};
        for (int i=0;i<=8;++i) grid.push_back(std::lerp(low,high,i/8.));
        Point best{};
        auto score=evaluate(best);
        for (double r:grid) for (double c:grid) {
            if ((!fit_r && r!=0) || (!fit_c && c!=0)) continue;
            auto trial=evaluate({r,c});
            if (trial.loss<score.loss) { score=trial; best={r,c}; }
        }
        // For real Rd and C the two complex derivatives are in quadrature.
        // Keep the cross term to retain the full real least-squares system.
        double damping=1e-4;
        for (int i=0;i<60;++i) {
            const double scale=std::max(score.rr,score.cc);
            if (!scale) break;
            const double a=score.rr/scale+damping,b=score.rc/scale,d=score.cc/scale+damping;
            const double det=a*d-b*b;
            const auto r=(b*score.gc-d*score.gr)/scale/det;
            const auto c=(b*score.gr-a*score.gc)/scale/det;
            Point next{std::clamp(best.r+r,low,high),std::clamp(best.c+c,low,high)};
            if (std::hypot(next.r-best.r,next.c-best.c)<1e-11) break;
            const auto trial=evaluate(next);
            if (trial.loss<score.loss) {
                best=next; score=trial; damping=std::max(1e-12,.25*damping);
            } else damping*=10;
        }
        const double large=.5*(score.rr+score.cc+std::hypot(score.rr-score.cc,2*score.rc));
        const double small=fit_r && fit_c && large>0 ?
            std::max(0.,score.rr/large*score.cc-score.rc/large*score.rc):large;
        auto at_bound=[&](double x){return x-low<1e-7 || high-x<1e-7;};
        return {load.id,std::exp(best.r),std::exp(best.c),std::sqrt(score.loss)/signal,
                std::sqrt(score.loss),std::sqrt(small),std::sqrt(large),
                (fit_r && at_bound(best.r)) || (fit_c && at_bound(best.c)),false};
    }
};
} // namespace

InverseResult infer_outlet(std::span<const Station> tree,std::span<const RCR> baseline,
                           std::span<const double> before,std::span<const double> after,
                           std::span<const Measurement> channels,double dt,const InverseOptions& o) {
    const auto n=before.size();
    require(n>=3 && after.size()==n && dt>0 && std::isfinite(n*dt) &&
            o.harmonics>0 && o.harmonics<=(n-1)/2,"invalid beat or harmonic count");
    require(o.lower>0 && o.lower<1 && o.upper>1 && o.min_signal>0 && o.tie>=0 && o.max_error>0 &&
            o.max_error<1 && std::isfinite(o.upper+o.min_signal+o.tie),"invalid inverse bounds or tolerances");
    require(!channels.empty() && !baseline.empty(),"need observations and RCR terminals");
    std::set<std::pair<std::size_t,bool>> seen;
    for (const auto& m:channels) {
        require(m.before.size()==n && m.after.size()==n && m.station<tree.size() &&
                !(m.station==0 && m.flow) && m.scale>0 && std::isfinite(m.scale) &&
                seen.emplace(m.station,m.flow).second,"invalid or duplicate observation channel");
    }
    std::unordered_map<std::string,std::size_t> ids;
    for (std::size_t i=0;i<tree.size();++i) ids.emplace(tree[i].id,i);
    // Unit-response reference with flat nonzero spectrum, independent of
    // zeros or near-zeros in either measured drive. DC offsets cancel.
    auto model=o.model;
    model.outflow_pa=0;
    const double amplitude=1.e-6;
    Series impulse(2*std::size_t(o.harmonics)+1);
    impulse[0]=amplitude*impulse.size();
    const auto unit=[&](std::span<const RCR> r){
        return solve_periodic(tree,r,impulse,n*dt/impulse.size(),o.harmonics,model);
    };
    const auto ref=unit(baseline);
    const unsigned start=o.include_mean?0:1;
    std::vector<Observation> data;
    double energy=0;
    for (unsigned k=start;k<=o.harmonics;++k) {
        auto q1=coefficient(before,k),q2=coefficient(after,k);
        for (const auto& m:channels) {
            const auto observed=coefficient(m.after,k)-coefficient(m.before,k);
            const auto drive=value(ref.bins[k],m)*((q2-q1)/amplitude);
            const double w=std::sqrt((k?2.:1.)/channels.size())/m.scale;
            data.push_back({observed,drive,q2,w});
            energy+=std::norm(w*(observed-drive));
        }
    }
    check(energy);
    InverseResult result{};
    result.signal_rms=std::sqrt(energy);
    if (result.signal_rms<o.min_signal) { result.status="no_signal"; return result; }

    std::vector<RCR> trial(baseline.begin(),baseline.end());
    for (std::size_t j=0;j<baseline.size();++j) {
        const auto& r=baseline[j];
        const auto index=ids.at(r.id);
        // Doubling Rp and Rd while halving C gives exactly 2Z at every
        // frequency. A single extra linear solve per site suffices.
        trial[j]={r.id,2*r.proximal,2*r.distal,.5*r.compliance};
        const auto doubled=unit(trial);
        trial[j]=r;
        Problem problem{o,r,data,{}};
        for (unsigned k=start;k<=o.harmonics;++k) {
            const auto& a=ref.bins[k];
            const auto& b=doubled.bins[k];
            const auto q=b.fields[index].q;
            require(std::abs(q)>0,"unresolved terminal transfer, reduce bandwidth");
            const auto ratio=a.fields[index].q/q;
            check(std::abs(ratio));
            Record h{two_pi*a.hz,r.impedance(a.hz),ratio-1.,{}};
            for (const auto& m:channels) {
                const auto& obs=data[problem.records.size()*channels.size()+h.gains.size()];
                h.gains.push_back((value(b,m)-value(a,m))*ratio*(obs.after_flow/amplitude));
            }
            problem.records.push_back(std::move(h));
        }
        result.ranking.push_back(problem.optimize(result.signal_rms));
    }
    std::sort(result.ranking.begin(),result.ranking.end(),[](const auto& a,const auto& b){
        return a.relative_error==b.relative_error?a.id<b.id:a.relative_error<b.relative_error;
    });
    const auto& best=result.ranking.front();
    std::size_t count=0;
    for (auto& fit:result.ranking) {
        fit.competitive=fit.relative_error<=best.relative_error+o.tie;
        count+=fit.competitive;
    }
    if (best.relative_error>o.max_error) result.status="poor_fit";
    else if (count>1) result.status="ambiguous";
    else if (best.sensitivity_min<=1e-6*std::max(best.sensitivity_max,result.signal_rms))
        result.status="ill_conditioned";
    else if (best.bound) result.status="boundary";
    else result.status="resolved";

    // Independent full solve at the optimum, also used for waveform export.
    for (auto& r:trial) if (r.id==best.id) {
        r.distal*=best.rd_factor;
        r.compliance*=best.c_factor;
    }
    const auto fitted=unit(trial);
    result.waves.resize(channels.size());
    double replay=0;
    for (std::size_t j=0;j<channels.size();++j) {
        auto& series=result.waves[j];
        series={Series(n),Series(n),Series(n)};
        for (unsigned k=start;k<=o.harmonics;++k) {
            const auto& a=data[(k-start)*channels.size()+j];
            const auto predicted=a.drive+(value(fitted.bins[k],channels[j])-value(ref.bins[k],channels[j]))*
                                 (a.after_flow/amplitude);
            replay+=std::norm(a.weight*(predicted-a.measured));
            for (std::size_t i=0;i<n;++i) {
                const auto e=std::polar(k?2.:1.,two_pi*k*i/n);
                series.measured[i]+=std::real(e*a.measured);
                series.drive_only[i]+=std::real(e*a.drive);
                series.predicted[i]+=std::real(e*predicted);
            }
        }
    }
    check(replay);
    require(std::abs(std::sqrt(replay)-best.weighted_rms)<1.e-7*std::max(result.signal_rms,1.),
            "terminal update failed full forward check");
    if (result.status=="resolved") result.estimated=std::move(trial);
    return result;
}
} // namespace eon::wave
