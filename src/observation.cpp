#include <eonwave/observation.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>
#include <stdexcept>

namespace eon::wave {
namespace {
constexpr double turn=2*std::numbers::pi,eps=std::numeric_limits<double>::epsilon();
using Columns=std::vector<Series>;
using Modes=std::span<const Complex>;

double checked(double x) {
    if (!std::isfinite(x)) throw std::overflow_error("observation calculation outside numerical range");
    return x;
}
struct Sum {
    double main{},tail{};
    void add(double x) {
        const double next=main+x;
        tail+=std::abs(main)>=std::abs(x)?(main-next)+x:(x-next)+main;
        main=next;
    }
    double value() const {return checked(main+tail);}
};

Series phases(std::span<const double> t,std::span<const double> y,double period) {
    if (!(period>0 && std::isfinite(period)) || t.empty() || t.size()!=y.size())
        throw std::invalid_argument("invalid observation times or period");
    Series x(t.size());
    for (std::size_t j=0;j<x.size();++j) {
        if (!std::isfinite(y[j]) || !std::isfinite(t[j]) || (j && !(t[j]>t[j-1])))
            throw std::invalid_argument("expected finite observations at increasing times");
        x[j]=turn*(std::remainder(t[j],period)/period);
    }
    return x;
}

void check_modes(Modes v) {
    if (v.empty() || v[0].imag()!=0.) throw std::invalid_argument("observations require real DC");
    for (auto z:v) if (!std::isfinite(std::abs(z))) throw std::invalid_argument("invalid observation mode");
}

double sample(Modes v,double phase) {
    Sum sum;
    sum.add(v[0].real());
    for (std::size_t h=1;h<v.size();++h)
        sum.add(2.*std::real(v[h]*std::polar(1.,h*phase)));
    return sum.value();
}

// Upper triangular matrix stored by column, with the diagonal last.
void solve(const Columns& r,Series& rhs) {
    for (auto j=rhs.size();j-- > 0;) {
        rhs[j]=checked(rhs[j]/r[j][j]);
        for (std::size_t i=0;i<j;++i) rhs[i]-=rhs[j]*r[j][i];
    }
}

double norm_bound(const Columns& r) {
    double one=0;
    Series row(r.size());
    for (const auto& column:r) {
        double total=0;
        for (std::size_t i=0;i<column.size();++i) {
            total+=std::abs(column[i]);
            row[i]+=std::abs(column[i]);
        }
        one=std::max(one,total);
    }
    return std::sqrt(one)*std::sqrt(*std::max_element(row.begin(),row.end()));
}

// Householder QR. Apply each reflector directly to the data column.
// Forming normal equations would square the condition number on gapped clocks.
double least_squares(Columns& design,Series& data) {
    const auto n=data.size(),m=design.size();
    const double floor=eps*std::max(n,m)*std::sqrt(double(n));
    for (std::size_t j=0;j<m;++j) {
        auto& v=design[j];
        double norm=0;
        for (auto i=j;i<n;++i) norm=std::hypot(norm,v[i]);
        if (!(norm>floor)) throw std::domain_error("rank deficient observation fit");
        const double diagonal=-std::copysign(norm,v[j]);
        v[j]-=diagonal;
        const double beta=-1./(diagonal*v[j]);
        auto reflect=[&](Series& a) {
            Sum dot;
            for (auto i=j;i<n;++i) dot.add(v[i]*a[i]);
            const double weight=beta*dot.value();
            for (auto i=j;i<n;++i) a[i]-=weight*v[i];
        };
        reflect(data);
        for (auto k=j+1;k<m;++k) reflect(design[k]);
        v[j]=diagonal;
        v.resize(j+1);
    }
    data.resize(m);
    solve(design,data);
    Columns inverse(m);
    for (std::size_t j=0;j<m;++j) {
        inverse[j].resize(j+1);
        inverse[j][j]=1;
        solve(design,inverse[j]);
    }
    // ||A||2 = ||R||2; bound both factors by sqrt(||.||1 ||.||inf).
    const double condition=std::max(1.,checked(norm_bound(design)*norm_bound(inverse)));
    if (condition*eps*std::max(n,m)>=1)
        throw std::domain_error("ill-conditioned observation fit");
    return condition;
}

struct Moment {
    Sum re,im;
    void add(Complex z) {re.add(z.real()); im.add(z.imag());}
    Complex value() const {return {re.value(),im.value()};}
};

// Expand the weighted sum of squared residuals once, on the actual
// observation clock. This includes leakage between different frequencies.
std::vector<Complex> clock_modes(Modes model,const Series& phase,std::span<const double> y,
                                 const Series& denominator) {
    const auto high=model.size()-1,n=phase.size();
    std::vector<Complex> result(2*high);
    if (!high) return result;
    const auto dc=model[0].real();
    double scale=0;
    for (auto value:y) scale=std::max(scale,std::abs(dc-value));
    for (std::size_t h=1;h<=high;++h) scale=std::max(scale,std::abs(model[h]));
    if (!scale) return result;
    checked(scale);
    std::vector<Complex> ac(2*high+1);
    for (std::size_t h=1;h<=high;++h) {
        ac[high+h]=model[h]/scale;
        ac[high-h]=std::conj(ac[high+h]);
    }
    std::vector<Moment> weights(2*high+1),cross(high+1);
    for (std::size_t i=0;i<n;++i) {
        const double w=(scale/denominator[i])*100;
        const double offset=2*((dc-y[i])/scale);
        for (std::size_t h=1;h<=2*high;++h) {
            const auto mode=std::polar(w*w/n,h*phase[i]);
            weights[h].add(mode);
            if (h<=high) cross[h].add(offset*mode);
        }
    }
    for (std::size_t h=1;h<=2*high;++h) {
        Moment square;
        for (auto k=h;k<=2*high;++k) square.add(ac[k]*ac[2*high-(k-h)]);
        auto& value=result[h-1];
        value=square.value()*weights[h].value();
        if (h<=high) value+=ac[high+h]*cross[h].value();
        checked(std::abs(value));
    }
    return result;
}
} // namespace

struct ObservationClock::Data {
    double period,rms;
    std::vector<Complex> square,model;
    Series phase,observed,denominator;
};
ObservationClock::ObservationClock(double period,Modes model,double rms,const Series& phase,
                                   std::span<const double> y,const Series& denominator)
    :data(std::make_shared<Data>(Data{period,rms,clock_modes(model,phase,y,denominator),
          {model.begin(),model.end()},phase,{y.begin(),y.end()},denominator})) {}

double ObservationClock::period_s() const {return data->period;}
double ObservationClock::rms_pct() const {return data->rms;}
Modes ObservationClock::squared_modes() const {return data->square;}
double ObservationClock::rms_at(double shift) const {
    if (!std::isfinite(shift)) throw std::invalid_argument("invalid observation shift");
    const double phase=turn*(std::remainder(shift,data->period)/data->period);
    if (!phase) return data->rms;
    double norm=0;
    for (std::size_t j=0;j<data->phase.size();++j) {
        const double diff=sample(data->model,data->phase[j]+phase)-data->observed[j];
        norm=std::hypot(norm,diff/data->denominator[j]);
    }
    return checked(100*(norm/std::sqrt(double(data->phase.size()))));
}

ObservationFit fit_observations(std::span<const double> t,std::span<const double> y,
                                double period,unsigned harmonics) {
    auto x=phases(t,y,period);
    const auto n=x.size();
    if (harmonics>(n-1)/2) throw std::invalid_argument("insufficient samples for observation fit");
    Columns design(2*std::size_t(harmonics)+1,Series(n,1.));
    for (std::size_t h=1;h<=harmonics;++h)
        for (std::size_t i=0;i<n;++i) {
            design[2*h-1][i]=std::cos(h*x[i]);
            design[2*h][i]=std::sin(h*x[i]);
        }
    const auto [lo,hi]=std::minmax_element(y.begin(),y.end());
    const auto offset=std::midpoint(*lo,*hi);
    Series rhs(n);
    for (std::size_t i=0;i<n;++i) rhs[i]=y[i]-offset;
    const double condition=least_squares(design,rhs);
    ObservationFit fit{period,0.,condition,0.,checked(64*eps*condition*std::max(std::abs(*lo),std::abs(*hi))),
                       {checked(rhs[0]+offset)}};
    for (std::size_t h=1;h<=harmonics;++h)
        fit.modes.emplace_back(.5*rhs[2*h-1],-.5*rhs[2*h]);
    double norm=0;
    for (std::size_t i=0;i<n;++i) norm=std::hypot(norm,sample(fit.modes,x[i])-y[i]);
    fit.residual_rms=checked(norm/std::sqrt(double(n)));
    std::sort(x.begin(),x.end());
    double gap=turn-(x.back()-x.front());
    for (std::size_t i=1;i<n;++i) gap=std::max(gap,x[i]-x[i-1]);
    fit.largest_gap_s=period*(gap/turn);
    return fit;
}

std::optional<BandError> compare_band(const ObservationFit& fit,Modes model,unsigned first,unsigned last) {
    check_modes(model);
    check_modes(fit.modes);
    if (!first || last<first || last>=fit.modes.size() || last>=model.size() ||
        !(fit.fundamental_floor>=0 && std::isfinite(fit.fundamental_floor)))
        throw std::invalid_argument("invalid observation band");
    const double ref=std::abs(fit.modes[1]);
    if (ref<=fit.fundamental_floor) return {};
    Sum absolute;
    double magnitude=0,phase=0,total=0;
    for (std::size_t h=first;h<=last;++h) {
        const auto a=fit.modes[h]/ref,b=model[h]/ref;
        const double delta=std::abs(a)-std::abs(b);
        const double angular=2*std::sqrt(std::abs(a))*std::sqrt(std::abs(b))*std::sin(.5*(std::arg(a)-std::arg(b)));
        absolute.add(std::abs(delta));
        magnitude=std::hypot(magnitude,delta);
        phase=std::hypot(phase,angular);
        total=std::hypot(total,std::abs(a-b));
    }
    const double count=last-first+1,scale=100/std::sqrt(count);
    return BandError{checked(100*absolute.value()/count),checked(scale*magnitude),
                     checked(scale*phase),checked(scale*total)};
}

ObservationScore compare_observations(std::span<const double> t,std::span<const double> y,double period,
                                      Modes model,ObservedField field,bool clock) {
    const auto x=phases(t,y,period);
    check_modes(model);
    if (field!=ObservedField::pressure && field!=ObservedField::flow)
        throw std::invalid_argument("invalid observation field");
    const auto [lo,hi]=std::minmax_element(y.begin(),y.end());
    const bool pressure=field==ObservedField::pressure;
    const bool relative=(pressure?*lo:*hi)>0;
    ObservationScore result{};
    const auto n=t.size();
    const double root_n=std::sqrt(double(n));
    result.predicted.resize(n);
    Series denominator(n);
    Sum mean,bias;
    double norm=0,rel=0;
    for (std::size_t i=0;i<n;++i) {
        result.predicted[i]=sample(model,x[i]);
        const double delta=checked(result.predicted[i]-y[i]);
        mean.add(y[i]/n);
        bias.add(delta/n);
        norm=std::hypot(norm,delta);
        denominator[i]=pressure?y[i]:*hi;
        if (relative) rel=std::hypot(rel,delta/denominator[i]);
    }
    result.bias=bias.value();
    result.rmse=checked(norm/root_n);
    if (relative) {
        result.relative_rms_pct=checked(100*(rel/root_n));
        if (clock) result.clock=ObservationClock(period,model,*result.relative_rms_pct,x,y,denominator);
    }
    if (*hi>*lo) {
        double ac=0,error=0;
        const double avg=mean.value();
        for (std::size_t i=0;i<n;++i) {
            ac=std::hypot(ac,y[i]-avg);
            error=std::hypot(error,(result.predicted[i]-y[i])-result.bias);
        }
        if (ac>0) result.ac_l2_pct=checked(100*(error/checked(ac)));
    }
    return result;
}

std::vector<ObservationChange> observation_changes(std::span<const double> t,std::span<const double> y,
        double period,Modes model,Modes reference,ObservedField field) {
    const auto a=compare_observations(t,y,period,model,field);
    const auto b=compare_observations(t,y,period,reference,field);
    const auto x=phases(t,y,period);
    const double peak=*std::max_element(y.begin(),y.end());
    const auto count=std::max(model.size(),reference.size());
    // ||a|| - ||b|| = <a-b,a+b>/(||a||+||b||). Split only the
    // difference into modes. In particular, do not assume sampled
    // sinusoids are orthogonal or fit a spectrum to the measurements.
    const double scale=std::midpoint(a.rmse,b.rmse);
    const bool relative=a.relative_rms_pct.has_value();
    const double rel=relative?std::midpoint(*a.relative_rms_pct,*b.relative_rms_pct):0.;
    Series raw(x.size()),weighted(x.size()),denom(x.size());
    for (std::size_t i=0;i<x.size();++i) {
        const auto mean=std::midpoint(a.predicted[i]-y[i],b.predicted[i]-y[i]);
        if (scale) raw[i]=(mean/scale)/x.size();
        if (rel) {
            denom[i]=field==ObservedField::pressure?y[i]:peak;
            weighted[i]=(100.*(mean/denom[i])/rel)/x.size();
        }
    }
    std::vector<ObservationChange> result(count);
    for (std::size_t h=0;h<count;++h) {
        const auto delta=(h<model.size()?model[h]:Complex{})-(h<reference.size()?reference[h]:Complex{});
        Sum absolute,normalized;
        for (std::size_t i=0;i<x.size();++i) {
            const double dy=h?2.*std::real(delta*std::polar(1.,h*x[i])):delta.real();
            absolute.add(dy*raw[i]);
            if (rel) normalized.add(100.*(dy/denom[i])*weighted[i]);
        }
        result[h].rmse=absolute.value();
        if (relative) result[h].relative_rms_pp=normalized.value();
    }
    return result;
}
} // namespace eon::wave
