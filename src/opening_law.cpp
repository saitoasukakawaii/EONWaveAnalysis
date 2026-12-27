#include <eonwave/opening_law.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace eon::wave {
namespace {
using Triple = std::array<double,3>;
using Design = std::array<Series,3>;

double finite(double x) {
    if (!std::isfinite(x)) throw std::overflow_error("opening law outside numerical range");
    return x;
}

double dot(const Series& a,const Series& b) {
    double sum=0.,correction=0.;
    for (std::size_t i=0;i<a.size();++i) {
        const auto v=a[i]*b[i];
        const double t=sum+v;
        correction+=std::abs(sum)>=std::abs(v)?(sum-t)+v:(v-t)+sum;
        sum=t;
    }
    return finite(sum+correction);
}

double norm(const Series& a) { return std::sqrt(dot(a,a)); }

void add(Series& a,const Series& x,double scale) {
    for (std::size_t i=0;i<a.size();++i) a[i]+=scale*x[i];
}

// There are only three generators. Test every face, including the
// origin. Two passes of modified Gram-Schmidt avoid the normal equations.
struct Fit {
    std::size_t rank{};
    Triple beta{};
    double optimality{};
    Series residual;
};

Fit project(const Design& matrix,const Series& target) {
    Fit answer;
    double best=std::numeric_limits<double>::infinity();
    for (unsigned mask=0;mask<8;++mask) {
        Design orth;
        std::array<Triple,3> r{};
        std::array<std::size_t,3> columns{};
        std::size_t count=0;
        bool valid=true;
        for (std::size_t i=0;i<3;++i) {
            if (!(mask & (1u<<i))) continue;
            Series& v=orth[count];
            v=matrix[i];
            for (int pass=0;pass<2;++pass)
                for (std::size_t k=0;k<count;++k) {
                    const double coef=dot(orth[k],v);
                    r[k][count]+=coef;
                    add(v,orth[k],-coef);
                }
            const double scale=norm(v);
            if (scale<1.e-10) { valid=false; break; }
            for (auto& x:v) x/=scale;
            r[count][count]=scale;
            columns[count++]=i;
        }
        if (!valid) continue;
        answer.rank=std::max(answer.rank,count);
        Triple beta{};
        for (std::size_t j=count;j-->0;) {
            double v=dot(orth[j],target);
            for (std::size_t k=j+1;k<count;++k) v-=r[j][k]*beta[columns[k]];
            beta[columns[j]]=v/r[j][j];
            if (beta[columns[j]]<0.) valid=false;
        }
        if (!valid) continue;
        auto residual=target;
        for (std::size_t i=0;i<3;++i) add(residual,matrix[i],-beta[i]);
        const double error=norm(residual);
        // Use stationarity to break roundoff ties on almost inactive faces.
        double violation=0.;
        for (std::size_t j=0;j<3;++j) {
            const double dual=dot(matrix[j],residual);
            violation=std::max(violation,beta[j]>0?std::abs(dual):std::max(0.,dual));
        }
        if (error<best || (error==best && violation<answer.optimality)) {
            best=error;
            answer.beta=beta;
            answer.optimality=violation;
            answer.residual=std::move(residual);
        }
    }
    if (answer.optimality>5.e-9)
        throw std::runtime_error("cannot certify nonnegative opening projection");
    return answer;
}

// In time-weighted coordinates the constant test is sqrt(weight).
// A passive BE inertance has zero mean drop and nonnegative work.
// The other two rays give a mean/work ratio. Any mixture lies between
// the extreme ratios, independently of the particular coefficients.
double moments(OpeningLaw& result,const Series& one,const Design& x,const Series& p,
               double pscale,bool varying) {
    const auto& q=x[0];
    const double q2=dot(q,q),mean=dot(one,p),power=dot(q,p);
    if (q2==0) {
        result.minimum_mean_pa=result.maximum_mean_pa=0.;
        return result.observed_rms_pa;
    }
    const double a=dot(one,q)/q2,b=dot(one,x[2])/dot(q,x[2]);
    double low=std::min(a,b),high=std::max(a,b);
    if (varying) {
        low=std::min(low,0.);
        high=std::max(high,0.);
    }
    if (power>=0.) {
        result.minimum_mean_pa=finite(pscale*(low*power));
        result.maximum_mean_pa=finite(pscale*(high*power));
    }
    double bound=std::max(0.,-power/std::sqrt(q2));
    // Distance to each necessary half-space in the weighted RMS norm.
    for (int i:{-1,1}) {
        const double s=i<0?low:high;
        auto normal=one;
        add(normal,q,-s);
        const double length=norm(normal);
        const double guard=64*std::numeric_limits<double>::epsilon()*(1.+std::abs(s)*std::sqrt(q2));
        if (length>guard)
            bound=std::max(bound,(i*(mean-s*power)-guard)/length);
    }
    return finite(pscale*bound);
}
} // namespace

OpeningLaw fit_opening_law(std::span<const double> dt,std::span<const double> dp,
                           std::span<const double> flow) {
    const auto n=dt.size();
    if (!n || n!=dp.size() || n!=flow.size())
        throw std::invalid_argument("expected complete aligned pressure and flow histories");
    double pscale=0.,qscale=0.,shortest=dt.front(),longest=0.;
    for (std::size_t j=0;j<n;++j) {
        if (!(dt[j]>0.) || !std::isfinite(dt[j]) || !std::isfinite(flow[j]) || !std::isfinite(dp[j]))
            throw std::invalid_argument("invalid opening law inputs");
        pscale=std::max(pscale,std::abs(dp[j]));
        qscale=std::max(qscale,std::abs(flow[j]));
        shortest=std::min(shortest,dt[j]);
        longest=std::max(longest,dt[j]);
    }
    if (!pscale) pscale=1.;
    if (!qscale) qscale=1.;
    Series one(n),observed(n);
    Design x{Series(n),Series(n),Series(n)};
    double duration=0.;
    for (const auto h:dt) duration+=h/longest;
    bool varying=false;
    for (std::size_t j=0;j<n;++j) {
        const double root=std::sqrt((dt[j]/longest)/duration);
        if (!(root>0 && shortest/dt[j]>0))
            throw std::invalid_argument("time scales too far apart");
        const auto old=j?j-1:n-1;
        const double u=flow[j]/qscale;
        varying|=flow[old]!=flow[j];
        one[j]=root;
        observed[j]=root*(dp[j]/pscale);
        x[0][j]=root*u;
        x[1][j]=root*(u-flow[old]/qscale)*(shortest/dt[j]);
        x[2][j]=root*u*std::abs(u);
    }
    OpeningLaw result{};
    result.observed_mean_pa=finite(pscale*dot(one,observed));
    result.observed_rms_pa=finite(pscale*norm(observed));
    result.observed_work_w=finite((dot(x[0],observed)*qscale)*pscale);
    result.moment_bound_pa=moments(result,one,x,observed,pscale,varying);
    Triple scales{};
    for (std::size_t j=0;j<3;++j) {
        scales[j]=norm(x[j]);
        if (scales[j]) for (auto& v:x[j]) v/=scales[j];
    }
    const auto fit=project(x,observed);
    result.rank=fit.rank;
    result.optimality_error=fit.optimality;
    result.error_rms_pa=finite(pscale*norm(fit.residual));
    Series fitted(n);
    for (std::size_t j=0;j<3;++j) add(fitted,x[j],fit.beta[j]);
    result.fitted_mean_pa=finite(pscale*dot(one,fitted));
    result.fitted_work_w=finite((dot(x[0],fitted)*scales[0]*qscale)*pscale);
    for (std::size_t i=0;i<n;++i) result.fitted_pa.push_back(finite(pscale*(fitted[i]/one[i])));
    if (fit.rank==3) {
        result.resistance_pa_s_m3=finite((fit.beta[0]/scales[0])*pscale/qscale);
        result.inertance_pa_s2_m3=finite((fit.beta[1]/scales[1])*pscale/qscale*shortest);
        result.quadratic_pa_s2_m6=finite((fit.beta[2]/scales[2])*pscale/qscale/qscale);
    }
    return result;
}
} // namespace eon::wave
