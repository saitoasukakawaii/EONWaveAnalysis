#include <eonwave/pressure_pair.hpp>
#include <algorithm>
#include <cmath>
#include <deque>
#include <limits>
#include <stdexcept>

namespace eon::wave {
namespace {
double checked(double x) {
    if (!std::isfinite(x)) throw std::overflow_error("non-finite pressure statistic");
    return x;
}

PressureEnsemble ensemble(std::span<const double> data,std::size_t n,double dt) {
    PressureEnsemble result;
    auto& y=result.pressure_pa;
    const auto cycles=data.size()/n;
    y.resize(n);
    for (std::size_t j=0;j<n;++j) {
        long double sum=0;
        for (std::size_t i=j;i<data.size();i+=n) {
            if (!std::isfinite(data[i])) throw std::invalid_argument("non-finite pressure sample");
            sum+=data[i];
        }
        y[j]=checked(sum/cycles);
    }
    double residual=0;
    for (std::size_t i=0;i<data.size();++i) residual=std::hypot(residual,data[i]-y[i%n]);
    result.residual_rms_pa=checked(residual/std::sqrt(double(data.size())));
    result.pulse=analyze_pressure(y,dt);
    return result;
}

struct Limits { Series lo,hi; };

// Continuous min and max on each circular window. Monotone deques retain
// the interior knots. A fractional final step contributes two endpoints.
Limits windows(const Series& y,double width) {
    const auto n=y.size(),m=static_cast<std::size_t>(width);
    const double f=width-m;
    const auto value=[&](std::size_t j) { return y[(j+n-m)%n]; };
    Limits limits{Series(n),Series(n)};
    std::deque<std::size_t> lo,hi;
    for (std::size_t k=0;k<n+2*m;++k) {
        while (!lo.empty() && lo.front()+2*m<k) lo.pop_front();
        while (!hi.empty() && hi.front()+2*m<k) hi.pop_front();
        while (!lo.empty() && value(lo.back())>=value(k)) lo.pop_back();
        while (!hi.empty() && value(hi.back())<=value(k)) hi.pop_back();
        lo.push_back(k);
        hi.push_back(k);
        if (k<2*m) continue;
        const auto j=k-2*m;
        const double left=std::lerp(value(j),value(j+n-1),f);
        const double right=std::lerp(value(k),value(k+1),f);
        limits.lo[j]=std::min({left,right,value(lo.front())});
        limits.hi[j]=std::max({left,right,value(hi.front())});
    }
    return limits;
}

Scalar critical_shift(const Series& a,const Series& b,double dt,double offset) {
    // Put the higher trace first. For a continuous periodic difference
    // that changes sign, contact is already possible at zero shift.
    const auto& x=a.front()>=b.front()?a:b;
    const auto& y=a.front()>=b.front()?b:a;
    const auto n=x.size();
    for (std::size_t j=0;j<n;++j) if (x[j]-y[j]<=offset) return 0.;
    if (*std::min_element(x.begin(),x.end())-*std::max_element(y.begin(),y.end())>offset)
        return std::nullopt;

    // At an integer window radius both traces have aligned knots on
    // the boundary. A single sliding maximum therefore suffices to
    // locate the first integer radius with contact in O(n log n).
    std::size_t lo=0,hi=n/2;
    while (lo+1<hi) {
        const auto mid=lo+(hi-lo)/2;
        auto peaks=windows(y,double(mid)).hi;
        bool contact=false;
        for (std::size_t j=0;j<n && !contact;++j) contact=x[j]-peaks[j]<=offset;
        if (contact) hi=mid;
        else lo=mid;
    }
    double fraction=1.;
    const auto gap=[&](std::size_t i,std::size_t j) {
        return checked(checked(x[i]-y[j])-offset);
    };
    const auto test=[&](std::size_t i,std::size_t j,std::size_t next,std::size_t prev) {
        const double after=gap(i,j);
        if (after>=0.) return;
        // With either knot held fixed the gap is affine over the final
        // subinterval. For the same negative end gap use the smaller
        // positive starting gap to get the earlier crossing.
        const double before=std::min(gap(i,prev),gap(next,j));
        fraction=std::min(fraction,before>=-after ? 1./(1.-after/before) :
                                                 (before/-after)/(1.+before/-after));
    };
    for (std::size_t i=0;i<n;++i) {
        test(i,(i+hi)%n,(i+1)%n,(i+lo)%n);
        test(i,(i+n-hi)%n,(i+n-1)%n,(i+n-lo)%n);
    }
    return checked(dt*(lo+fraction));
}
} // namespace

PressurePair analyze_pressure_pair(std::span<const double> time,
                                   std::span<const double> a,std::span<const double> b,
                                   double period,double timing,double offset) {
    if (time.size()<16 || a.size()!=time.size() || b.size()!=time.size() ||
        !(period>0 && std::isfinite(period) && timing>=0 && timing<=period/2 &&
          offset>=0 && std::isfinite(offset)))
        throw std::invalid_argument("invalid pressure pair, period or uncertainty bounds");
    if (!(time[1]>time[0])) throw std::invalid_argument("expected increasing timestamps");
    const double count=std::round(period/(time[1]-time[0]));
    if (!(count>=16 && count<=time.size()))
        throw std::invalid_argument("expected at least 16 samples per cycle");
    const auto n=static_cast<std::size_t>(count);
    const double dt=period/count;
    if (time.size()%n || !(dt>0)) throw std::invalid_argument("incomplete pressure cycle");
    constexpr auto eps=std::numeric_limits<double>::epsilon();
    for (std::size_t j=0;j<time.size();++j) {
        const double expected=time.front()+j*dt;
        const double tol=std::min(.01*dt,1.e-7*dt+16*eps*std::abs(expected));
        if (!(std::isfinite(time[j]) && std::abs(time[j]-expected)<=tol &&
              (!j || time[j]>time[j-1])))
            throw std::invalid_argument("expected uniform pressure timestamps and complete cycles");
    }
    PressurePair result;
    result.origin_s=time.front();
    result.dt_s=dt;
    result.cycles=time.size()/n;
    result.a=ensemble(a,n,dt);
    result.b=ensemble(b,n,dt);
    const auto& x=result.a.pressure_pa;
    const auto& y=result.b.pressure_pa;
    const auto first=windows(x,timing/dt),second=windows(y,timing/dt);
    result.lower_bound_pa=std::numeric_limits<double>::infinity();
    result.upper_bound_pa=-result.lower_bound_pa;
    long double sum=0;
    double scale=offset;
    double lowest_upper=result.lower_bound_pa,highest_lower=result.upper_bound_pa;
    for (std::size_t j=0;j<n;++j) {
        const double d=checked(x[j]-y[j]);
        const double lower=checked(x[j]-second.hi[j]-offset);
        const double upper=checked(x[j]-second.lo[j]+offset);
        result.difference_pa.push_back(d);
        result.lower_pa.push_back(lower);
        result.upper_pa.push_back(upper);
        // A(t)-B(u) is affine on each knot rectangle. Intersect it with
        // |u-t|<=timing. Every vertex is on a knot of A or a knot of B.
        const double lower_b=checked(first.lo[j]-y[j]-offset);
        const double upper_b=checked(first.hi[j]-y[j]+offset);
        result.lower_bound_pa=std::min({result.lower_bound_pa,lower,lower_b});
        result.upper_bound_pa=std::max({result.upper_bound_pa,upper,upper_b});
        lowest_upper=std::min({lowest_upper,upper,upper_b});
        highest_lower=std::max({highest_lower,lower,lower_b});
        if (!j || d<result.minimum_pa) { result.minimum_pa=d; result.minimum_index=j; }
        if (!j || d>result.maximum_pa) { result.maximum_pa=d; result.maximum_index=j; }
        scale=std::max({scale,std::abs(x[j]),std::abs(y[j])});
        sum+=d;
    }
    result.mean_pa=checked(sum/n);
    result.roundoff_pa=64*eps*scale;
    // Either channel's fixed knots may certify strict opposite signs.
    // This sufficient condition need not detect every crossing.
    const bool positive=highest_lower>result.roundoff_pa, negative=lowest_upper< -result.roundoff_pa;
    result.direction=result.lower_bound_pa>result.roundoff_pa?"positive":
                     result.upper_bound_pa< -result.roundoff_pa?"negative":
                     positive && negative?"changes_sign":"unresolved";
    result.critical_shift_s=critical_shift(x,y,dt,offset);
    return result;
}
} // namespace eon::wave
