#include "inverse_detail.hpp"
#include <algorithm>
#include <array>
#include <set>
#include <unordered_map>

namespace eon::wave {
namespace {
using namespace inverse_detail;
using Spectrum=std::vector<Complex>;
constexpr double amplitude=1.e-6;

struct Frequency {
    double omega;
    Spectrum z,flow;
    std::vector<Spectrum> feedback,transfer; // [receiving port or channel][excited port]
    Spectrum observed,drive;
    Series weight;
};

// An added series pressure u_j Z_j Q'_j produces linear changes in every
// port current and channel. Calibrate a column with a doubled impedance,
// then solve the two coupled feedback equations for arbitrary new loads.
struct Network {
    std::span<const Station> tree;
    std::span<const RCR> baseline;
    const InverseOptions& options;
    std::span<const Measurement> sensors;
    double period;
    std::vector<Frequency> bins;

    PeriodicSolution unit(std::span<const RCR> loads) const {
        Series impulse(2*std::size_t(options.harmonics)+1);
        impulse[0]=amplitude*impulse.size();
        auto model=options.model;
        model.outflow_pa=0;
        return solve_periodic(tree,loads,impulse,period/impulse.size(),options.harmonics,model);
    }
    Network(std::span<const Station> t,std::span<const RCR> loads,const InverseOptions& o,
            std::span<const Measurement> channels,std::span<const double> inflow,
            double dt,std::span<const double> before={})
        :tree(t),baseline(loads),options(o),sensors(channels),period(inflow.size()*dt) {
        require(inflow.size()>=3 && dt>0 && std::isfinite(period) && o.harmonics>0 &&
                o.harmonics<=(inflow.size()-1)/2 && !baseline.empty(),"invalid design grid or loads");
        const auto n=loads.size(),m=channels.size();
        std::unordered_map<std::string,std::size_t> ids;
        for (std::size_t i=0;i<t.size();++i) ids.emplace(t[i].id,i);
        const auto ref=unit(loads);
        std::vector<std::size_t> stations;
        for (const auto& r:loads) stations.push_back(ids.at(r.id));
        const unsigned start=o.include_mean?0:1;
        for (unsigned k=start;k<=o.harmonics;++k) {
            const auto& a=ref.bins[k];
            const auto q=coefficient(inflow,k)/amplitude;
            const auto dq=before.empty()?Complex{}:q-coefficient(before,k)/amplitude;
            Frequency f{};
            f.omega=two_pi*a.hz;
            for (std::size_t i=0;i<n;++i) {
                f.z.push_back(loads[i].impedance(a.hz));
                f.flow.push_back(a.fields[stations[i]].q*q);
            }
            for (const auto& ch:channels) {
                if (!before.empty()) {
                    f.observed.push_back(coefficient(ch.after,k)-coefficient(ch.before,k));
                    f.drive.push_back(value(a,ch)*dq);
                }
                const double divisor=before.empty()?1.:double(m);
                f.weight.push_back(std::sqrt((k?2.:1.)/divisor)/ch.scale);
            }
            f.feedback.assign(n,Spectrum(n));
            f.transfer.assign(m,Spectrum(n));
            bins.push_back(std::move(f));
        }
        std::vector<RCR> trial(loads.begin(),loads.end());
        for (std::size_t j=0;j<n;++j) {
            const auto& r=loads[j];
            trial[j]={r.id,2*r.proximal,2*r.distal,.5*r.compliance};
            const auto doubled=unit(trial);
            trial[j]=r;
            for (unsigned k=start;k<=o.harmonics;++k) {
                const auto& a=ref.bins[k];
                const auto& b=doubled.bins[k];
                auto& f=bins[k-start];
                const auto port=b.fields[stations[j]].q;
                require(std::abs(port)>0,"unresolved terminal transfer, reduce bandwidth");
                for (std::size_t i=0;i<n;++i) {
                    const auto p=stations[i];
                    f.feedback[i][j]=(b.fields[p].q-a.fields[p].q)/port;
                    check(std::abs(f.feedback[i][j]));
                }
                for (std::size_t c=0;c<m;++c) {
                    f.transfer[c][j]=(value(b,channels[c])-value(a,channels[c]))/port;
                    check(std::abs(f.transfer[c][j]));
                }
            }
        }
    }
};
struct Port {
    Complex u,dr,dc;
};
Port change(const RCR& r,const Frequency& f,std::size_t j,double rd_factor,double c_factor) {
    const double rd=r.distal*rd_factor;
    const Complex s{0,f.omega*rd*r.compliance*c_factor},v=1.+s;
    const auto dr=rd/(f.z[j]*v*v);
    return {(r.proximal+rd/v-f.z[j])/f.z[j],dr,-s*dr};
}

using Vector=std::array<double,4>;
using Matrix=std::array<Vector,4>;
struct Normal {
    double loss=0;
    Vector g{};
    Matrix h{};
};

// Damped positive definite normal equations, with variables pinned at
// a box face only when the negative gradient points out of the box.
Vector direction(const Normal& s,const Vector& x,const Vector& active,double lo,double hi,double damping) {
    Matrix a=s.h;
    Vector b=s.g;
    double scale=0;
    for (int i=0;i<4;++i) scale=std::max(scale,a[i][i]);
    if (!scale) return {};
    for (int i=0;i<4;++i) {
        a[i][i]+=scale*damping;
        b[i]=-b[i];
        if (!active[i] || (x[i]<=lo && b[i]<0) || (x[i]>=hi && b[i]>0)) {
            for (int j=0;j<4;++j) a[i][j]=a[j][i]=0;
            a[i][i]=1;
            b[i]=0;
        }
    }
    for (int i=0;i<4;++i) {
        for (int j=i+1;j<4;++j) {
            const auto t=a[j][i]/a[i][i];
            b[j]-=t*b[i];
            for (int k=i;k<4;++k) a[j][k]-=t*a[i][k];
        }
    }
    for (int i=3;i>=0;--i) {
        for (int k=i+1;k<4;++k) b[i]-=a[i][k]*b[k];
        b[i]/=a[i][i];
    }
    return b;
}

// Jacobi rotations on the active 2x2 or 4x4 Gram matrix.
std::pair<double,double> sensitivities(Matrix h,const Vector& active) {
    for (int sweep=0;sweep<20;++sweep) {
        bool done=true;
        for (int i=0;i<4;++i) for (int j=i+1;j<4;++j) {
            if (!active[i] || !active[j] || std::abs(h[i][j])<=1.e-15*(h[i][i]+h[j][j])) continue;
            done=false;
            const auto angle=.5*std::atan2(2*h[i][j],h[j][j]-h[i][i]);
            const auto c=std::cos(angle),s=std::sin(angle);
            for (int k=0;k<4;++k) {
                const auto u=h[i][k],v=h[j][k];
                h[i][k]=c*u-s*v; h[j][k]=s*u+c*v;
            }
            for (int k=0;k<4;++k) {
                const auto u=h[k][i],v=h[k][j];
                h[k][i]=c*u-s*v; h[k][j]=s*u+c*v;
            }
            h[i][j]=h[j][i]=0;
        }
        if (done) break;
    }
    double low=INFINITY,high=0;
    for (int i=0;i<4;++i) if (active[i]) {
        low=std::min(low,h[i][i]); high=std::max(high,h[i][i]);
    }
    return {std::sqrt(std::max(0.,low)),std::sqrt(high)};
}

struct Problem {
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
        Problem problem{network,i,j,{r,c,r,c}};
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
