#include <eonwave/pulse.hpp>
#include "signal.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace eon::wave {
namespace {
double wrap(double x, double period) {
    return x-period*std::floor(x/period);
}

// Restrict the PU fit to the contiguous ascending limb containing the
// maximum slope. Neither channel is shifted to improve the fit.
void fit_loop(Pulse& r, const Series& p, const Series& u, double rho, std::size_t slope) {
    const auto n=p.size();
    auto start=slope+n, end=start;
    while (start>slope+n-n/4 && p[(start-1)%n]<p[start%n]) --start;
    while (end<slope+n+n/4 && p[(end+1)%n]>p[end%n]) ++end;
    double xbar=0, ybar=0, xx=0, yy=0, xy=0;
    for (auto k=start; k<=end; ++k) {
        auto i=k%n;
        const double fraction=(p[i]-r.dbp)/r.pp;
        if (fraction<.1 || fraction>.5) continue;
        double dx=u[i]-xbar, dy=p[i]-ybar;
        ++r.pu_points;
        xbar+=dx/r.pu_points;
        ybar+=dy/r.pu_points;
        xx+=dx*(u[i]-xbar);
        yy+=dy*(p[i]-ybar);
        xy+=dx*(p[i]-ybar);
    }
    if (r.pu_points<4 || xx<=0 || yy<=0) return;
    r.pu_r2=std::clamp(xy/xx*(xy/yy),0.,1.);
    if (xy>0 && *r.pu_r2>=.98) r.c_pu=xy/xx/rho;
}

// Explicit local extrema only. An unresolved shoulder must not turn
// into an invented second peak or an augmentation of zero.
void landmarks(Pulse& r, const Series& p, std::size_t& slope, double dt) {
    const auto n=p.size();
    auto at=[&](std::size_t k){return p[k%n];};
    const auto peak=std::max_element(p.begin(),p.end())-p.begin();
    r.peak_s=peak*dt;
    double foot=slope*dt-(p[slope]-r.dbp)/r.max_dp_dt;
    double peak_age=wrap(*r.peak_s-foot,r.period_s)/r.period_s;
    r.foot_method="max_slope";
    // A sharp late feature can put the global tangent at the peak itself.
    // Retain the global derivative statistic, but retry the tangent only on
    // the initial rise from the minimum toward 70% of the pulse pressure.
    if (peak_age<.025 || peak_age>.50) {
        const auto low=std::size_t(std::min_element(p.begin(),p.end())-p.begin());
        double best=0;
        for (std::size_t k=low+n; k<low+2*n; ++k) {
            if (at(k+1)>r.dbp+.70*r.pp) break;
            double gradient=(at(k+1)-at(k-1))/(2*dt);
            if (gradient>best) {
                best=gradient;
                slope=k%n;
            }
        }
        if (best>0) {
            foot=slope*dt-(p[slope]-r.dbp)/best;
            peak_age=wrap(*r.peak_s-foot,r.period_s)/r.period_s;
            r.foot_method="initial_rise";
        }
    }
    r.foot_s=wrap(foot,r.period_s);
    r.morphology="unresolved_notch";
    if (peak_age<.025 || peak_age>.50) {
        r.foot_method="unresolved";
        r.morphology="inconsistent_upstroke";
        r.foot_s.reset();
        return;
    }
    std::vector<std::size_t> peaks, troughs;
    for (auto k=slope+n; k<slope+n+n*3/4; ++k) {
        if (at(k)>at(k-1) && at(k)>=at(k+1)) peaks.push_back(k);
        if (at(k)<at(k-1) && at(k)<=at(k+1)) troughs.push_back(k);
    }
    std::vector<std::size_t> notches;
    for (auto k:troughs) {
        const double age=((k-n)*dt-foot)/r.period_s;
        if (age<std::max(.20,peak_age) || age>.55) continue;
        auto next=std::upper_bound(peaks.begin(),peaks.end(),k);
        if (next==peaks.end() || (*next-k)*dt>.18*r.period_s) continue;
        if (at(*next)-at(k)>=.02*r.pp && at(*next)<r.sbp-.05*r.pp)
            notches.push_back(k);
    }
    if (notches.size()!=1) {
        if (notches.size()>1) r.morphology="ambiguous_notch";
        return;
    }
    auto notch=notches.front();
    r.notch_s=(notch%n)*dt;
    r.morphology="unresolved_systolic_pair";
    if (std::lower_bound(peaks.begin(),peaks.end(),notch)-peaks.begin()!=2) return;
    auto a=peaks[0], b=peaks[1];
    double dip=at(a);
    for (auto k=a+1; k<b; ++k) dip=std::min(dip,at(k));
    if (std::min(at(a),at(b))-dip<.02*r.pp || (b-a)*dt<.035*r.period_s) return;
    r.p1=at(a);
    r.p2=at(b);
    r.p1_s=(a%n)*dt;
    r.p2_s=(b%n)*dt;
    r.augmentation_pa=*r.p2-*r.p1;
    r.aix=*r.augmentation_pa/r.pp;
    r.morphology="two_peaks";
}

// Orthogonal projection on {1, j, j² - mean(j²)}. The sign of the
// quadratic coefficient gives the sign of the fitted second derivative.
void augmentation(Pulse& r, const Series& p, double dt, double window) {
    auto& c=r.candidate;
    const auto n=p.size();
    if (!std::isfinite(window) || window<0 || window>r.period_s/4)
        throw std::invalid_argument("shoulder window must not exceed a quarter cycle");
    if (window==0) return;
    const auto h=std::size_t(std::round(window/(2*dt)));
    if (h<2 || 2*h+1>n/4)
        throw std::invalid_argument("shoulder window needs 5 samples to a quarter cycle");
    c.window_samples=2*h+1;
    c.method="unresolved";
    if (!r.foot_s || !r.peak_s) return;
    auto assign=[&](std::size_t a,std::size_t b,const char* method) {
        c.method=method;
        c.p1_s=(a%n)*dt;
        c.p2_s=(b%n)*dt;
        c.p1_pa=p[a%n];
        c.p2_pa=p[b%n];
        c.ap_pa=*c.p2_pa-*c.p1_pa;
        c.aix=*c.ap_pa/r.pp;
    };
    if (r.aix) {
        assign(std::lround(*r.p1_s/dt),std::lround(*r.p2_s/dt),"two_peaks");
        return;
    }
    const double m2=double(h)*(h+1)/3;
    double denominator=0;
    for (std::size_t j=0; j<=2*h; ++j) {
        const double x=double(j)-h;
        denominator+=std::pow(x*x-m2,2);
    }
    Series curvature(n), fit(n);
    for (std::size_t i=0; i<n; ++i) {
        double sum=0, dot=0;
        for (std::size_t j=0; j<=2*h; ++j) {
            double y=p[(i+n+j-h)%n]-r.dbp;
            double x=double(j)-h;
            sum+=y;
            dot+=y*(x*x-m2);
        }
        curvature[i]=dot/denominator;
        fit[i]=sum/c.window_samples-m2*curvature[i];
    }
    const double foot=*r.foot_s/dt;
    const auto peak=std::size_t(std::lround(foot+wrap(*r.peak_s-*r.foot_s,r.period_s)/dt));
    auto limit=foot+.35*n;
    if (r.notch_s) limit=std::min(limit,foot+wrap(*r.notch_s-*r.foot_s,r.period_s)/dt-h);
    if (peak>limit) return;
    auto value=[&](std::size_t i){return fit[i%n];};
    // Resolve a distinct local maximum first. Otherwise allow one pre-peak
    // shoulder only if a flattening is followed by a renewed pressure rise.
    std::vector<std::size_t> maxima, shoulders;
    for (auto k=std::size_t(std::ceil(foot+.055*n)); k<limit; ++k) {
        if (value(k)<.55*r.pp || std::abs(double(k)-peak)<std::max(.04*n,2.*h)) continue;
        if (value(k)>value(k-1) && value(k)>=value(k+1)) {
            double dip=value(k);
            for (auto j=std::min(peak,k); j<=std::max(peak,k); ++j)
                dip=std::min(dip,value(j));
            if (value(k)-dip>=.01*r.pp) maxima.push_back(k);
        }
        if (k>=peak || curvature[(k-1)%n]>=0 || curvature[k%n]<0) continue;
        double slope=value(k+1)-value(k-1);
        if (slope<0 || slope>.7*dt*r.max_dp_dt || value(peak)-value(k)<.02*r.pp) continue;
        double recovery=0;
        for (auto j=k+1; j<peak; ++j)
            recovery=std::max(recovery,value(j+1)-value(j-1)-slope);
        if (recovery>.12*dt*r.max_dp_dt) shoulders.push_back(k);
    }
    if (maxima.size()==1) {
        auto k=maxima.front();
        assign(std::min(k,peak),std::max(k,peak),"sg_pair");
    } else if (maxima.empty() && shoulders.size()==1) {
        assign(shoulders.front(),peak,"sg_early_shoulder");
    } else if (!maxima.empty() || !shoulders.empty()) {
        c.method="ambiguous";
    }
}

std::size_t extract(Pulse& r, const Series& p, double dt, double window) {
    const auto n=p.size();
    r.period_s=dt*n;
    auto [lo,hi]=std::minmax_element(p.begin(),p.end());
    r.sbp=*hi;
    r.dbp=*lo;
    r.pp=*hi-*lo;
    r.map=std::accumulate(p.begin(),p.end(),0.)/n;
    std::size_t slope=0;
    for (std::size_t i=0; i<n; ++i) {
        double derivative=(p[(i+1)%n]-p[i?i-1:n-1])/(2*dt);
        if (derivative>r.max_dp_dt) {
            r.max_dp_dt=derivative;
            slope=i;
        }
    }
    if (!std::isfinite(r.pp+r.max_dp_dt) || !std::isfinite(r.map))
        throw std::overflow_error("pressure calculation overflow");
    if (r.pp<=1e-13*std::max(std::abs(*lo),std::abs(*hi)) || r.max_dp_dt<=0)
        r.morphology="flat_or_unresolved";
    else
        landmarks(r,p,slope,dt);
    augmentation(r,p,dt,window);
    return slope;
}

// Equal-duration bins for long cycles, including fractional edge samples.
// Bound the direct cyclic correlation cost without changing the period.
Series centered(const Series& p, std::size_t count) {
    Series x(count);
    const double scale=double(p.size())/count;
    double mean=std::accumulate(p.begin(),p.end(),0.)/p.size();
    for (std::size_t j=0; j<count; ++j) {
        double left=j*scale, right=(j+1)*scale;
        for (auto k=std::size_t(left); k<right && k<p.size(); ++k)
            x[j]+=(p[k]-mean)*(std::min(right,k+1.)-std::max(left,double(k)));
    }
    return x;
}
} // namespace

Pulse analyze_pressure(std::span<const double> pressure, double dt, bool smooth,
                       double shoulder_window_s) {
    if (pressure.size()<16 || !(dt>0) || !std::isfinite(dt*pressure.size()))
        throw std::invalid_argument("pressure cycle needs at least 16 samples and positive dt");
    Pulse pulse;
    extract(pulse,detail::prepare(pressure,smooth),dt,shoulder_window_s);
    return pulse;
}

Beat analyze_beat(std::span<const double> pressure, std::span<const double> velocity,
                  double dt, double rho, double speed, bool smooth, double shoulder_window_s) {
    const auto n=pressure.size();
    if (n<16 || velocity.size()!=n || !(dt>0 && rho>0 && speed>0)
        || !std::isfinite(dt*n) || !std::isfinite(rho*speed) || rho*speed==0)
        throw std::invalid_argument("beat needs at least 16 paired samples and positive dt, rho, c");
    Beat result{};
    result.dt=dt;
    auto& r=result.pulse;
    auto& p=result.pressure;
    p=detail::prepare(pressure,smooth);
    const auto u=detail::prepare(velocity,smooth);
    const auto slope=extract(r,p,dt,shoulder_window_s);
    result.waves.reserve(n);
    const double z=rho*speed;
    double sum_p=0, sum_u=0;
    for (std::size_t i=0; i<n; ++i) {
        auto prev=i?i-1:n-1;
        double dp=p[i]-p[prev], du=u[i]-u[prev];
        sum_p+=dp*dp;
        sum_u+=du*du;
        double df=.5*(dp+z*du), db=.5*(dp-z*du);
        result.waves.push_back({u[i],df,db,dp*du,df*df/z,-db*db/z});
        if (!std::isfinite(result.waves.back().forward-result.waves.back().backward))
            throw std::overflow_error("velocity wave overflow");
    }
    if (!std::isfinite(sum_p+sum_u)) throw std::overflow_error("pulse calculation overflow");
    if (r.morphology=="flat_or_unresolved") return result;
    if (sum_u>0) r.c_sos=std::sqrt(sum_p)/std::sqrt(sum_u)/rho;
    if (r.foot_s) fit_loop(r,p,u,rho,slope);
    return result;
}

Transit transit(const Beat& up, const Beat& down, double distance, Scalar timing) {
    auto n=up.pressure.size();
    if (n<16 || down.pressure.size()!=n || !(up.dt>0) || up.dt!=down.dt ||
        !std::isfinite(distance) || distance<=0 ||
        (timing && (!std::isfinite(*timing) || *timing<0)))
        throw std::invalid_argument("transit requires synchronized beats and positive path length");
    Transit t;
    auto& a=up.pulse;
    auto& b=down.pulse;
    const double period=n*up.dt;
    auto speed=[&](double lag,double step)->Scalar {
        if (lag<step*(1-1e-10) || lag<=timing.value_or(0) || lag>=period/2) return {};
        return distance/lag;
    };
    if (a.pp>0) t.pp_ratio=b.pp/a.pp;
    if (a.foot_s && b.foot_s) {
        t.foot_delay_s=std::remainder(*b.foot_s-*a.foot_s,period);
        t.foot_pwv=speed(*t.foot_delay_s,up.dt);
    }
    if (a.pp<=0 || b.pp<=0) return t;
    const auto count=std::min<std::size_t>(n,2048);
    t.correlation_dt=period/count;
    auto x=centered(up.pressure,count), y=centered(down.pressure,count);
    double norm=std::sqrt(std::inner_product(x.begin(),x.end(),x.begin(),0.))*
                std::sqrt(std::inner_product(y.begin(),y.end(),y.begin(),0.));
    if (!(norm>0)) return t;
    Series corr(count);
    for (std::size_t j=0; j<count; ++j) {
        double dot=0;
        for (std::size_t i=0; i<count; ++i) dot+=x[i]*y[(i+j)%count];
        corr[j]=std::clamp(dot/norm,-1.,1.);
    }
    const std::size_t k=std::max_element(corr.begin(),corr.end())-corr.begin();
    t.correlation=corr[k];
    for (std::size_t i=0; i<count; ++i) {
        auto d=(i+count-k)%count;
        if (d>1 && d<count-1 && corr[i]>=corr[k]-1e-10) {
            t.ambiguous=true;
            return t;
        }
    }
    double location=double(k), center=corr[k];
    double left=corr[(k+count-1)%count], right=corr[(k+1)%count];
    if (n>count) {
        // The coarse peak only chooses the neighborhood. Refine on the
        // original samples, halving the search stride down to one sample.
        auto full_x=centered(up.pressure,n), full_y=centered(down.pressure,n);
        double denominator=std::sqrt(std::inner_product(full_x.begin(),full_x.end(),full_x.begin(),0.))*
                           std::sqrt(std::inner_product(full_y.begin(),full_y.end(),full_y.begin(),0.));
        auto score=[&](std::size_t lag) {
            double sum=0;
            for (std::size_t i=0; i<n; ++i) sum+=full_x[i]*full_y[(i+lag)%n];
            return std::clamp(sum/denominator,-1.,1.);
        };
        auto index=std::size_t(std::round(double(k)*n/count))%n;
        center=score(index);
        for (std::size_t step=(n+count-1)/count; step; step/=2) {
            auto a=(index+n-step)%n, b=(index+step)%n;
            double ca=score(a), cb=score(b);
            if (ca>center && ca>=cb) { index=a; center=ca; }
            else if (cb>center) { index=b; center=cb; }
        }
        left=score((index+n-1)%n);
        right=score((index+1)%n);
        location=double(index);
        t.correlation=center;
        t.correlation_dt=up.dt;
    }
    double curvature=2*center-left-right;
    if (curvature<=0 || center<left || center<right) { t.ambiguous=true; return t; }
    double offset=.5*(right-left)/curvature;
    t.correlation_delay_s=std::remainder((location+offset)*t.correlation_dt,period);
    t.correlation_pwv=speed(*t.correlation_delay_s,t.correlation_dt);
    return t;
}
} // namespace eon::wave
