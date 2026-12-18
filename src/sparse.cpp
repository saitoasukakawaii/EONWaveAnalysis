#include "inverse_network.hpp"
#include <bit>
#include <numeric>

namespace eon::wave {
namespace {
using namespace inverse_detail;
using LS=LeastSquares<6>;
using Vector=LS::Vector;
using Normal=LS::Normal;
using Sites=std::vector<std::size_t>;
using Block=std::array<std::array<Complex,3>,3>;

Block inverse(Block a,std::size_t n) {
    Block b{};
    for (std::size_t j=0;j<n;++j) b[j][j]=1.;
    for (std::size_t j=0;j<n;++j) {
        auto p=j;
        for (auto i=j+1;i<n;++i) if (std::norm(a[i][j])>std::norm(a[p][j])) p=i;
        std::swap(a[j],a[p]); std::swap(b[j],b[p]);
        require(std::abs(a[j][j])>1.e-14,"singular terminal feedback");
        const auto v=1./a[j][j];
        for (std::size_t k=0;k<n;++k) {
            a[j][k]*=v;
            b[j][k]*=v;
        }
        for (std::size_t i=0;i<n;++i) if (i!=j) {
            const auto t=a[i][j];
            for (std::size_t k=0;k<n;++k) {
                a[i][k]-=t*a[j][k];
                b[i][k]-=t*b[j][k];
            }
        }
    }
    return b;
}

struct Candidate {
    Sites sites;
    Vector x{};
    double loss{},score{};
};

struct Search {
    const Network& net;
    double precision,observations;
    Vector active(std::size_t n) const {
        Vector mask{};
        for (std::size_t j=0;j<n;++j) {
            mask[2*j]=net.options.fit!=FitParameter::compliance;
            mask[2*j+1]=net.options.fit!=FitParameter::distal;
        }
        return mask;
    }
    // Profile a common variance multiplier >=1. Include a penalty for
    // choosing an unordered subset as well as fitting continuous variables.
    double score(double loss,std::size_t n) const {
        const auto chi=loss*precision;
        const auto b=observations;
        const auto dev=chi<=b?chi:b*(1.+std::log(chi/b));
        double choose=0;
        for (std::size_t i=0;i<n;++i)
            choose+=std::log(double(net.baseline.size()-i)/(i+1));
        const auto p=n*(net.options.fit==FitParameter::both?2:1);
        return dev+p*std::log(b)+2.*choose;
    }
    Normal evaluate(const Sites& ids,const Vector& x) const {
        Normal out;
        const auto n=ids.size();
        const auto mask=active(n);
        Vector factors{};
        for (std::size_t i=0;i<2*n;++i) factors[i]=std::exp(x[i]);
        for (const auto& f:net.bins) {
            std::array<Port,3> port{};
            Block a{};
            for (std::size_t i=0;i<n;++i) {
                const auto j=ids[i];
                port[i]=change(net.baseline[j],f,j,factors[2*i],factors[2*i+1]);
                for (std::size_t l=0;l<n;++l)
                    a[i][l]=(i==l?1.:0.)-port[i].u*f.feedback[j][ids[l]];
            }
            // w = (I-U D)^(-1) U q,  dw = (I-U D)^(-1) dU (q+D w).
            const auto inv=inverse(a,n);
            std::array<Complex,3> w{},flow{};
            for (std::size_t i=0;i<n;++i) for (std::size_t j=0;j<n;++j)
                w[i]+=inv[i][j]*port[j].u*f.flow[ids[j]];
            for (std::size_t i=0;i<n;++i) {
                flow[i]=f.flow[ids[i]];
                for (std::size_t j=0;j<n;++j) flow[i]+=f.feedback[ids[i]][ids[j]]*w[j];
            }
            for (std::size_t c=0;c<net.sensors.size();++c) {
                auto e=f.drive[c]-f.observed[c];
                std::array<Complex,6> jac{};
                for (std::size_t j=0;j<n;++j) {
                    e+=f.transfer[c][ids[j]]*w[j];
                    Complex g{};
                    for (std::size_t i=0;i<n;++i) g+=f.transfer[c][ids[i]]*inv[i][j];
                    g*=flow[j]*f.weight[c];
                    jac[2*j]=g*port[j].dr;
                    jac[2*j+1]=g*port[j].dc;
                }
                e*=f.weight[c];
                out.loss+=std::norm(e);
                for (std::size_t i=0;i<2*n;++i) if (mask[i]) {
                    out.g[i]+=std::real(std::conj(jac[i])*e);
                    for (std::size_t j=0;j<=i;++j) if (mask[j])
                        out.h[i][j]+=std::real(std::conj(jac[i])*jac[j]);
                }
            }
        }
        check(out.loss);
        for (std::size_t i=0;i<2*n;++i) {
            check(out.h[i][i]);
            for (std::size_t j=0;j<i;++j) out.h[j][i]=out.h[i][j];
        }
        return out;
    }

    Candidate optimize(const Sites& ids,Vector x={}) const {
        const auto lo=std::log(net.options.lower),hi=std::log(net.options.upper);
        const auto mask=active(ids.size());
        auto current=evaluate(ids,x);
        double lambda=1.e-4;
        for (int it=0;it<60;++it) {
            auto step=LS::direction(current,x,mask,lo,hi,lambda);
            Vector y{};
            double delta=0;
            for (std::size_t j=0;j<2*ids.size();++j) {
                y[j]=std::clamp(x[j]+step[j],lo,hi);
                delta=std::max(delta,std::abs(y[j]-x[j]));
            }
            if (delta<1.e-9) break;
            auto trial=evaluate(ids,y);
            if (trial.loss<current.loss) {
                x=y; current=trial; lambda=std::max(1.e-11,.3*lambda);
            } else lambda*=10;
        }
        return {ids,x,current.loss,score(current.loss,ids.size())};
    }

    void enumerate(Sites& ids,std::size_t next,std::size_t count,std::vector<Candidate>& list) const {
        if (ids.size()==count) {
            list.push_back(optimize(ids));
            return;
        }
        for (auto j=next;j<net.baseline.size();++j) {
            ids.push_back(j);
            enumerate(ids,j+1,count,list);
            ids.pop_back();
        }
    }

    // Additional starts for the closest subsets of each order. Split
    // symmetric parameter pairs in both the Rd and C directions.
    void refine(Candidate& fit) const {
        const auto mask=active(fit.sites.size());
        for (std::size_t pivot=0;pivot<fit.sites.size();++pivot) {
            for (int sign:{-1,1}) {
                Vector start{};
                for (std::size_t j=0;j<fit.sites.size();++j) {
                    const double v=pivot==j?.35:-.35;
                    auto bounded=[&](double z) {
                        return std::clamp(z,std::log(net.options.lower),std::log(net.options.upper));
                    };
                    start[2*j]=mask[2*j]*bounded(v);
                    start[2*j+1]=mask[2*j+1]*bounded(sign*v);
                }
                auto trial=optimize(fit.sites,start);
                if (trial.loss<fit.loss) fit=std::move(trial);
            }
        }
    }

    bool exchangeable(const Candidate& fit,double gap) const {
        auto order=fit.sites;
        while (std::next_permutation(order.begin(),order.end())) {
            Vector x{};
            double difference=0;
            for (std::size_t i=0;i<order.size();++i) {
                const auto j=std::find(fit.sites.begin(),fit.sites.end(),order[i])-fit.sites.begin();
                for (int k=0;k<2;++k) {
                    x[2*i+k]=fit.x[2*j+k];
                    difference+=std::abs(x[2*i+k]-fit.x[2*i+k]);
                }
            }
            if (difference>1.e-4 &&
                score(evaluate(fit.sites,x).loss,order.size())<=fit.score+gap) return true;
        }
        return false;
    }
};

// Conditional log-parameter errors from diagonal entries of (J^T J)^-1.
// The caller checks singular values before requesting these solves.
Series errors(const Normal& fit,const Vector& mask,double inflation,double precision) {
    Series se;
    for (int j=0;j<6;++j) if (mask[j]) {
        Normal column{};
        column.h=fit.h;
        column.g[j]=-1;
        const auto x=LS::direction(column,{},mask,-1,1,0);
        require(x[j]>0 && std::isfinite(x[j]),"invalid covariance");
        se.push_back(inflation*std::sqrt(x[j]/precision));
    }
    return se;
}

// Exact Shapley decomposition under the fitted terminal model. Each
// counterfactual subset is evaluated by a fresh full periodic network solve.
void replay(const Network& net,const Candidate& best,std::span<const double> after,SparseResult& out) {
    const auto n=best.sites.size(),count=after.size();
    const unsigned all=(1u<<n)-1;
    std::vector<PeriodicSolution> states;
    for (unsigned subset=0;subset<=all;++subset) {
        std::vector<RCR> trial(net.baseline.begin(),net.baseline.end());
        for (std::size_t i=0;i<n;++i) if (subset&(1u<<i)) {
            auto& r=trial[best.sites[i]];
            r.distal*=std::exp(best.x[2*i]);
            r.compliance*=std::exp(best.x[2*i+1]);
        }
        states.push_back(net.unit(trial));
        if (subset==all && out.status=="resolved") out.estimated=std::move(trial);
    }
    double loss=0;
    constexpr double factorial[]={1.,1.,2.,6.};
    const unsigned start=net.options.include_mean?0:1;
    for (std::size_t c=0;c<net.sensors.size();++c) {
        SparseWave w{{Series(count),Series(count),Series(count)},std::vector<Series>(n,Series(count))};
        for (unsigned k=start;k<=net.options.harmonics;++k) {
            const auto& f=net.bins[k-start];
            const auto q=coefficient(after,k)/amplitude;
            auto response=[&](unsigned subset){return value(states[subset].bins[k],net.sensors[c]);};
            const auto predicted=f.drive[c]+q*(response(all)-response(0));
            loss+=std::norm(f.weight[c]*(predicted-f.observed[c]));
            Spectrum phi(n);
            for (std::size_t j=0;j<n;++j) {
                const auto bit=1u<<j;
                for (unsigned s=0;s<=all;++s) if (!(s&bit)) {
                    const auto size=std::popcount(s);
                    const double weight=factorial[size]*factorial[n-size-1]/factorial[n];
                    phi[j]+=weight*q*(response(s|bit)-response(s));
                }
            }
            for (std::size_t m=0;m<count;++m) {
                const auto e=std::polar(k?2.:1.,two_pi*k*m/count);
                w.joint.measured[m]+=std::real(e*f.observed[c]);
                w.joint.drive_only[m]+=std::real(e*f.drive[c]);
                w.joint.predicted[m]+=std::real(e*predicted);
                for (std::size_t j=0;j<n;++j) w.contributions[j][m]+=std::real(e*phi[j]);
            }
        }
        out.waves.push_back(std::move(w));
    }
    require(std::abs(std::sqrt(loss)-std::sqrt(best.loss))<1.e-7*std::max(1.,out.signal_rms),
            "sparse solution failed full forward replay");
}
} // namespace

SparseResult infer_sparse(std::span<const Station> tree,std::span<const RCR> baseline,
                          std::span<const double> before,std::span<const double> after,
                          std::span<const Measurement> channels,double dt,unsigned max_sites,
                          const InverseOptions& o,double gap) {
    validate(tree,baseline,before,after,channels,dt,o);
    require(max_sites>=1 && max_sites<=3 && max_sites<=baseline.size(),"invalid sparse limit");
    require(gap>=0 && std::isfinite(gap),"invalid score gap");
    const Network network(tree,baseline,o,channels,after,dt,before);
    const Search search{network,.5*after.size()*channels.size(),
                        double(channels.size())*(2.*o.harmonics+o.include_mean)};
    SparseResult result;
    const auto null=search.evaluate({},{});
    result.signal_rms=std::sqrt(null.loss);
    if (result.signal_rms<o.min_signal) {
        result.status="no_signal";
        return result;
    }
    std::vector<Candidate> list{{{},{},null.loss,search.score(null.loss,0)}};
    auto compare=[](const auto& a,const auto& b){return a.score<b.score;};
    Sites ids;
    for (unsigned n=1;n<=max_sites;++n) {
        const auto first=list.size();
        search.enumerate(ids,0,n,list);
        std::stable_sort(list.begin()+first,list.end(),compare);
        for (auto i=first;i<std::min(first+12,list.size());++i) search.refine(list[i]);
    }
    std::stable_sort(list.begin(),list.end(),compare);
    const auto& best=list.front();
    std::size_t tied=0;
    for (const auto& item:list) {
        SparseFit row;
        row.score=item.score;
        row.weighted_rms=std::sqrt(item.loss);
        row.relative_error=row.weighted_rms/result.signal_rms;
        // A nested model with the same changes plus exactly unchanged
        // outlets is not a distinct explanation (common on clean data).
        bool duplicate=item.sites.size()>best.sites.size();
        std::size_t matched=0;
        for (std::size_t j=0;duplicate && j<item.sites.size();++j) {
            const bool shared=matched<best.sites.size() && item.sites[j]==best.sites[matched];
            for (int k=0;k<2;++k) {
                const double expected=shared?best.x[2*matched+k]:0.;
                if (std::abs(item.x[2*j+k]-expected)>1.e-7) duplicate=false;
            }
            matched+=shared;
        }
        row.competitive=item.score<=best.score+gap && !(duplicate && matched==best.sites.size());
        tied+=row.competitive;
        for (std::size_t i=0;i<item.sites.size();++i) {
            row.sites.push_back({baseline[item.sites[i]].id,std::exp(item.x[2*i]),std::exp(item.x[2*i+1])});
            for (auto k:{2*i,2*i+1}) if (search.active(item.sites.size())[k])
                row.bound|=item.x[k]-std::log(o.lower)<1.e-7 || std::log(o.upper)-item.x[k]<1.e-7;
        }
        result.ranking.push_back(std::move(row));
    }
    result.noise_inflation=std::sqrt(std::max(1.,best.loss*search.precision/search.observations));
    if (best.sites.empty()) {
        result.status=tied>1?"ambiguous":"null_preferred";
        return result;
    }
    const auto fit=search.evaluate(best.sites,best.x);
    const auto mask=search.active(best.sites.size());
    const auto [low,high]=LS::sensitivities(fit.h,mask);
    const bool singular=low<=1.e-6*std::max(high,result.signal_rms);
    const auto& top=result.ranking.front();
    // A well-separated subset can still fit structured modelling errors.
    // Report this before exposing conditional errors or replacement loads.
    if (result.noise_inflation>2.) result.status="model_mismatch";
    else if (top.relative_error>o.max_error) result.status="poor_fit";
    else if (tied>1 || search.exchangeable(best,gap)) result.status="ambiguous";
    else if (singular) result.status="ill_conditioned";
    else if (top.bound) result.status="boundary";
    else result.status="resolved";
    if (result.status=="resolved") result.log_se=errors(fit,mask,result.noise_inflation,search.precision);
    replay(network,best,after,result);
    return result;
}
} // namespace eon::wave
