#include "inverse_network.hpp"
#include <algorithm>
#include <array>
#include <set>
#include <unordered_map>

namespace eon::wave {
namespace {
using namespace inverse_detail;
struct Problem : LeastSquares<4> {
    const Network& net;
    std::size_t i,j;
    Vector active;
    Normal evaluate(const Vector& x) const {
        Normal out;
        const double r1=std::exp(x[0]),c1=std::exp(x[1]),r2=std::exp(x[2]),c2=std::exp(x[3]);
        for (const auto& f:net.bins) {
            const auto p=change(net.baseline[i],f,i,r1,c1),q=change(net.baseline[j],f,j,r2,c2);
            const auto& d=f.feedback;
            const auto a=1.-p.u*d[i][i], b=-p.u*d[i][j], c=-q.u*d[j][i], e=1.-q.u*d[j][j];
            const auto inv=1./(a*e-b*c);
            // Solve (I - diag(u) D) w = diag(u) Q, w = diag(u) Q'.
            const auto w1=(e*p.u*f.flow[i]-b*q.u*f.flow[j])*inv;
            const auto w2=(a*q.u*f.flow[j]-c*p.u*f.flow[i])*inv;
            const auto t1=f.flow[i]+d[i][i]*w1+d[i][j]*w2;
            const auto t2=f.flow[j]+d[j][i]*w1+d[j][j]*w2;
            for (std::size_t k=0;k<net.sensors.size();++k) {
                const auto g=f.transfer[k][i],h=f.transfer[k][j];
                const auto error=(g*w1+h*w2+f.drive[k]-f.observed[k])*f.weight[k];
                const auto left=(g*e-h*c)*inv*t1*f.weight[k];
                const auto right=(h*a-g*b)*inv*t2*f.weight[k];
                const Complex jac[]={left*p.dr,left*p.dc,right*q.dr,right*q.dc};
                out.loss+=std::norm(error);
                for (int l=0;l<4;++l) if (active[l]) {
                    out.g[l]+=std::real(std::conj(jac[l])*error);
                    for (int m=0;m<=l;++m) if (active[m])
                        out.h[l][m]+=std::real(std::conj(jac[l])*jac[m]);
                }
            }
        }
        check(out.loss);
        for (int l=0;l<4;++l) {
            check(out.h[l][l]);
            for (int m=0;m<l;++m) out.h[m][l]=out.h[l][m];
        }
        return out;
    }
    PairFit fit(Vector warm,double signal) const {
        const auto& o=net.options;
        const auto lo=std::log(o.lower),hi=std::log(o.upper);
        Vector best{};
        auto score=evaluate(best);
        // Equal starts alone can trap the iteration on a symmetric fork.
        // Include both orientations so load order does not break symmetry.
        const double a=std::min(hi,.3), b=std::max(lo,-.3);
        const Vector starts[]={{},warm,{a,b,b,a},{b,a,a,b},{a,a,b,b},{b,b,a,a}};
        const int count=active[0] && active[1]?6:4;
        for (int start=0;start<count;++start) {
            Vector x=starts[start];
            for (int k=0;k<4;++k) if (!active[k]) x[k]=0;
            auto s=evaluate(x);
            double damping=1.e-4;
            for (int n=0;n<90;++n) {
                auto step=direction(s,x,active,lo,hi,damping);
                Vector next{};
                double delta=0;
                for (int k=0;k<4;++k) {
                    next[k]=std::clamp(x[k]+step[k],lo,hi);
                    delta=std::max(delta,std::abs(next[k]-x[k]));
                }
                if (delta<1e-9) break;
                auto y=evaluate(next);
                if (y.loss<s.loss) {
                    x=next; s=y; damping=std::max(1.e-11,damping*.3);
                } else damping*=10;
            }
            if (s.loss<score.loss) { best=x; score=s; }
        }
        const auto [low,high]=sensitivities(score.h,active);
        const auto error=std::sqrt(score.loss)/signal;
        const bool bound=std::any_of(best.begin(),best.end(),[&](double x){return x-lo<1e-7 || hi-x<1e-7;});
        const bool distinct=std::hypot(best[0]-best[2],best[1]-best[3])>1e-4;
        const bool exchange=distinct &&
            std::sqrt(evaluate({best[2],best[3],best[0],best[1]}).loss)/signal<=error+o.tie;
        return {{net.baseline[i].id,std::exp(best[0]),std::exp(best[1])},
                {net.baseline[j].id,std::exp(best[2]),std::exp(best[3])},
                error,std::sqrt(score.loss),low,high,bound,false,exchange};
    }
};

// Verify the winning model and separate the part that cannot be
// represented by adding two isolated interventions.
void replay(const Network& net,PairResult& out,std::span<const double> after) {
    const auto& best=out.ranking.front();
    auto modified=[&](bool first,bool second) {
        std::vector<RCR> trial(net.baseline.begin(),net.baseline.end());
        for (auto& r:trial) {
            for (const auto* fit:{&best.first,&best.second}) {
                if (r.id==fit->id && (fit==&best.first?first:second)) {
                    r.distal*=fit->rd_factor;
                    r.compliance*=fit->c_factor;
                }
            }
        }
        return trial;
    };
    auto trial=modified(true,true);
    const auto full=net.unit(trial),base=net.unit(net.baseline);
    const auto one=net.unit(modified(true,false)),two=net.unit(modified(false,true));
    const auto count=after.size();
    double loss=0;
    const unsigned start=net.options.include_mean?0:1;
    for (std::size_t c=0;c<net.sensors.size();++c) {
        const auto& ch=net.sensors[c];
        PairWave v{{Series(count),Series(count),Series(count)},Series(count),Series(count),Series(count)};
        for (unsigned k=start;k<=net.options.harmonics;++k) {
            const auto& f=net.bins[k-start];
            const auto q=coefficient(after,k)/amplitude;
            const auto ref=value(base.bins[k],ch);
            const auto joint=(value(full.bins[k],ch)-ref)*q;
            const auto left=(value(one.bins[k],ch)-ref)*q;
            const auto right=(value(two.bins[k],ch)-ref)*q;
            const auto prediction=f.drive[c]+joint;
            loss+=std::norm(f.weight[c]*(prediction-f.observed[c]));
            for (std::size_t m=0;m<count;++m) {
                const auto e=std::polar(k?2.:1.,two_pi*k*m/count);
                v.joint.measured[m]+=std::real(e*f.observed[c]);
                v.joint.drive_only[m]+=std::real(e*f.drive[c]);
                v.joint.predicted[m]+=std::real(e*prediction);
                v.first[m]+=std::real(e*left);
                v.second[m]+=std::real(e*right);
                v.interaction[m]+=std::real(e*(joint-left-right));
            }
        }
        out.waves.push_back(std::move(v));
    }
    require(std::abs(std::sqrt(loss)-best.weighted_rms)<1e-7*std::max(1.,out.signal_rms),
            "joint fit failed full forward replay");
    if (out.status=="resolved") out.estimated=std::move(trial);
}
} // namespace

PairResult infer_pair(std::span<const Station> tree,std::span<const RCR> baseline,
                      std::span<const double> before,std::span<const double> after,
                      std::span<const Measurement> channels,double dt,
                      const InverseOptions& o,double min_improvement) {
    require(baseline.size()>=2 && min_improvement>=0 && min_improvement<1,
            "need at least two RCRs and a valid improvement threshold");
    const auto single=infer_outlet(tree,baseline,before,after,channels,dt,o);
    PairResult result{};
    result.signal_rms=single.signal_rms;
    if (single.ranking.empty()) { result.status="no_signal"; return result; }
    result.single_error=single.ranking.front().relative_error;
    std::unordered_map<std::string,OutletFit> fits;
    for (const auto& fit:single.ranking) fits.emplace(fit.id,fit);
    const Network network(tree,baseline,o,channels,after,dt,before);
    const double r=o.fit==FitParameter::compliance?0.:1.,c=o.fit==FitParameter::distal?0.:1.;
    for (std::size_t i=0;i<baseline.size();++i) for (std::size_t j=i+1;j<baseline.size();++j) {
        const auto& a=fits.at(baseline[i].id);
        const auto& b=fits.at(baseline[j].id);
        Problem problem{{},network,i,j,{r,c,r,c}};
        result.ranking.push_back(problem.fit({std::log(a.rd_factor),std::log(a.c_factor),
                                              std::log(b.rd_factor),std::log(b.c_factor)},result.signal_rms));
    }
    std::stable_sort(result.ranking.begin(),result.ranking.end(),
                     [](const auto& a,const auto& b){return a.relative_error<b.relative_error;});
    const auto& best=result.ranking.front();
    std::size_t tied=0;
    for (auto& row:result.ranking) {
        row.competitive=row.relative_error<=best.relative_error+o.tie;
        tied+=row.competitive;
    }
    if (best.relative_error>o.max_error) result.status="poor_fit";
    else if (result.single_error-best.relative_error<=min_improvement) result.status="single_sufficient";
    else if (tied>1 || best.exchangeable) result.status="ambiguous";
    else if (best.sensitivity_min<=1.e-6*std::max(best.sensitivity_max,result.signal_rms))
        result.status="ill_conditioned";
    else if (best.bound) result.status="boundary";
    else result.status="resolved";
    replay(network,result,after);
    return result;
}

// Greedy D-optimal design in log parameters. Real and imaginary parts of
// independent harmonics both contribute to the information matrix.
std::vector<SensorChoice> design_sensors(std::span<const Station> tree,
    std::span<const RCR> baseline,std::span<const double> inflow,double dt,
    std::span<const Measurement> pool,std::size_t budget,std::span<const std::size_t> fixed,
    const InverseOptions& o) {
    require(budget>0 && budget<=pool.size() && fixed.size()<=budget,"invalid sensor budget");
    std::set<std::pair<std::size_t,bool>> seen;
    for (const auto& ch:pool)
        require(ch.station<tree.size() && !(ch.station==0 && ch.flow) && ch.scale>0 &&
                std::isfinite(ch.scale) && seen.emplace(ch.station,ch.flow).second,"invalid sensor pool");
    std::set<std::size_t> pinned;
    for (auto i:fixed) require(i<pool.size() && pinned.insert(i).second,"invalid fixed sensor");
    const Network network(tree,baseline,o,pool,inflow,dt);
    const auto n=baseline.size()*(o.fit==FitParameter::both?2:1);
    std::vector<Series> info(pool.size(),Series(n*n));
    for (const auto& f:network.bins) for (std::size_t c=0;c<pool.size();++c) {
        Spectrum row;
        for (std::size_t j=0;j<baseline.size();++j) {
            const auto p=change(baseline[j],f,j,1,1);
            const auto v=f.weight[c]*f.transfer[c][j]*f.flow[j];
            if (o.fit!=FitParameter::compliance) row.push_back(v*p.dr);
            if (o.fit!=FitParameter::distal) row.push_back(v*p.dc);
        }
        for (std::size_t i=0;i<n;++i) for (std::size_t j=0;j<=i;++j)
            info[c][n*i+j]+=std::real(std::conj(row[i])*row[j]);
    }
    Series state(n*n);
    for (std::size_t i=0;i<n;++i) state[n*i+i]=1.;
    auto score=[&](const Series& trial) {
        auto l=state;
        double result=0;
        for (std::size_t i=0;i<n;++i) for (std::size_t j=0;j<=i;++j) {
            double a=l[n*i+j]+trial[n*i+j];
            for (std::size_t k=0;k<j;++k) a-=l[n*i+k]*l[n*j+k];
            if (i==j) {
                require(a>0 && std::isfinite(a),"ill-scaled sensor information");
                result+=std::log(a);
                l[n*i+j]=std::sqrt(a);
            } else l[n*i+j]=a/l[n*j+j];
        }
        return result;
    };
    std::vector<SensorChoice> result;
    std::vector<bool> used(pool.size());
    double current=0;
    for (std::size_t step=0;step<budget;++step) {
        const bool given=step<fixed.size();
        auto chosen=pool.size();
        double best=0.;
        for (std::size_t i=0;i<pool.size();++i) if (!used[i] && (!given || i==fixed[step])) {
            const double value=score(info[i]);
            if (chosen==pool.size() || value>best+1.e-10) { chosen=i; best=value; }
        }
        used[chosen]=true;
        for (std::size_t k=0;k<state.size();++k) state[k]+=info[chosen][k];
        result.push_back({chosen,given,best-current,best});
        current=best;
    }
    require(current>1.e-12,"no observable excitation for sensor design");
    return result;
}
} // namespace eon::wave
