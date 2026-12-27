#include <eonwave/pulse.hpp>
#include "signal.hpp"
#include "fft.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace eon::wave {
namespace {
double wrap(double x, double period) {
    return x-period*std::floor(x/period);
}

// Centered least squares with intercept. Keep the quality metric even
// when the slope is unsuitable for a physical speed.
struct Line {
    std::size_t count{};
    double xbar{}, ybar{}, xx{}, yy{}, xy{};

    void add(double x, double y) {
        double dx=x-xbar, dy=y-ybar;
        ++count;
        xbar+=dx/count;
        ybar+=dy/count;
        xx+=dx*(x-xbar);
        yy+=dy*(y-ybar);
        xy+=dx*(y-ybar);
    }
    Scalar slope(Scalar& r2) const {
        if (count<4 || xx<=0 || yy<=0) return {};
        if (!std::isfinite(xx+yy) || !std::isfinite(xy))
            throw std::overflow_error("loop fit overflow");
        const double corr=xy/std::sqrt(xx)/std::sqrt(yy);
        r2=std::clamp(corr*corr,0.,1.);
        if (xy<=0 || *r2<.98) return {};
        return xy/xx;
    }
};

// Restrict the PU fit to the contiguous ascending limb containing the
// maximum slope. Neither channel is shifted to improve the fit.
void fit_loop(Pulse& r, const Series& p, const Series& u, double rho, std::size_t slope) {
    const auto n=p.size();
    auto start=slope+n, end=start;
    while (start>slope+n-n/4 && p[(start-1)%n]<p[start%n]) --start;
    while (end<slope+n+n/4 && p[(end+1)%n]>p[end%n]) ++end;
    Line pu;
    for (auto k=start; k<=end; ++k) {
        auto i=k%n;
        const double fraction=(p[i]-r.dbp)/r.pp;
        if (fraction<.1 || fraction>.5) continue;
        if (!pu.count) r.pu_start=i;
        pu.add(u[i],p[i]);
    }
    r.pu_points=pu.count;
    if (auto m=pu.slope(r.pu_r2)) r.c_pu=*m/rho;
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

} // namespace

// Project on {1, j, j² - mean(j²)}. Keep direct summation for short
// stencils, including 32 ms at 500 Hz.
detail::QuadraticFit detail::periodic_quadratic(std::span<const double> p,double baseline,
                                              std::size_t h) {
    const auto n=p.size();
    if (n==0 || h<2 || h>(n-1)/2) throw std::invalid_argument("invalid quadratic window");
    QuadraticFit result{Series(n),Series(n)};
    const auto width=2*h+1;
    if (h<=32) {
        const double m2=double(h)*(h+1)/3;
        double denominator=0;
        for (std::size_t j=0;j<width;++j) {
            const double x=double(j)-h;
            denominator+=std::pow(x*x-m2,2);
        }
        for (std::size_t i=0;i<n;++i) {
            double sum=0,dot=0;
            for (std::size_t j=0;j<width;++j) {
                const double y=p[(i+n+j-h)%n]-baseline,x=double(j)-h;
                sum+=y;
                dot+=y*(x*x-m2);
            }
            result.quadratic[i]=dot/denominator;
            result.value[i]=sum/width-m2*result.quadratic[i];
        }
        return result;
    }

    // Advancing the center maps j to j-1 for every retained sample.
    // Rebuild the moments every h shifts to bound drift while keeping
    // the total work linear, including when h grows with sample rate.
    const long double half=h,m2=half*(half+1)/3;
    const long double denominator=width*half*(half+1)*(4*half*(half+1)-3)/45;
    long double s0=0,s1=0,s2=0;
    for (std::size_t i=0;i<n;++i) {
        if (i%h==0) {
            s0=s1=s2=0;
            for (std::size_t j=0;j<width;++j) {
                const long double x=static_cast<long double>(j)-half,y=p[(i+n+j-h)%n]-baseline;
                s0+=y;
                s1+=x*y;
                s2+=x*x*y;
            }
        } else {
            const long double left=p[(i+n-h-1)%n]-baseline,right=p[(i+h)%n]-baseline;
            s0-=left;
            s1+=half*left;
            s2+=s0-2*s1+half*half*(right-left);
            s1+=half*right-s0;
            s0+=right;
        }
        const auto q=(s2-m2*s0)/denominator;
        result.quadratic[i]=static_cast<double>(q);
        result.value[i]=static_cast<double>(s0/width-m2*q);
    }
    return result;
}

namespace {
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
    const double foot=*r.foot_s/dt;
    const auto peak=std::size_t(std::lround(foot+wrap(*r.peak_s-*r.foot_s,r.period_s)/dt));
    auto limit=foot+.35*n;
    if (r.notch_s) limit=std::min(limit,foot+wrap(*r.notch_s-*r.foot_s,r.period_s)/dt-h);
    if (peak>limit) return;
    const auto [fit,curvature]=detail::periodic_quadratic(p,r.dbp,h);
    auto value=[&](std::size_t i){return fit[i%n];};
    // Resolve a distinct local maximum first. Otherwise allow one pre-peak
    // shoulder only if a flattening is followed by a renewed pressure rise.
    std::size_t maxima=0,shoulders=0,other=0,shoulder=0;
    const auto begin=std::size_t(std::ceil(foot+.055*n));
    double dip=value(peak),recovery=0;
    auto consider=[&](std::size_t k) {
        dip=std::min(dip,value(k));
        if (k<begin || value(k)<.55*r.pp || std::abs(double(k)-peak)<std::max(.04*n,2.*h)) return;
        if (value(k)>value(k-1) && value(k)>=value(k+1) && value(k)-dip>=.01*r.pp) {
            ++maxima;
            other=k;
        }
        if (k>=peak || curvature[(k-1)%n]>=0 || curvature[k%n]<0) return;
        const double slope=value(k+1)-value(k-1);
        if (slope<0 || slope>.7*dt*r.max_dp_dt || value(peak)-value(k)<.02*r.pp) return;
        if (recovery-slope>.12*dt*r.max_dp_dt) {
            ++shoulders;
            shoulder=k;
        }
    };
    // Both the running minimum and the steepest subsequent rise are
    // shared by all candidates on the same side of the pressure peak.
    for (auto k=peak;k>begin;) {
        --k;
        consider(k);
        recovery=std::max(recovery,value(k+1)-value(k-1));
    }
    dip=value(peak);
    for (auto k=peak+1;k<limit;++k) consider(k);
    if (maxima==1) {
        assign(std::min(other,peak),std::max(other,peak),"sg_pair");
    } else if (!maxima && shoulders==1) {
        assign(shoulder,peak,"sg_early_shoulder");
    } else if (maxima || shoulders) {
        c.method="ambiguous";
    }
}

} // namespace

// Compare two circular readings. After an equal prefix of length k,
// the losing start and the next k starts all lose to the corresponding
// offsets on the winning side. Each start is discarded at most once.
// A full tie between distinct rotations means no unique beat origin.
std::optional<std::size_t> detail::pulse_origin(std::span<const double> p) {
    const auto n=p.size();
    std::size_t a=0,b=1,k=0;
    while (a<n && b<n) {
        const auto x=p[(a+k)%n],y=p[(b+k)%n];
        if (x==y) {
            if (++k==n) return {};
            continue;
        }
        auto& loser=x>y?a:b;
        loser+=k+1;
        if (a==b) ++loser;
        k=0;
    }
    return std::min(a,b);
}

namespace {
std::size_t extract(Pulse& r, Series& p, double dt, double window) {
    const auto n=p.size();
    r.period_s=dt*n;
    auto [lo,hi]=std::minmax_element(p.begin(),p.end());
    r.sbp=*hi;
    r.dbp=*lo;
    r.pp=*hi-*lo;
    r.map=std::accumulate(p.begin(),p.end(),0.)/n;
    const auto flat=r.pp<=1e-13*std::max(std::abs(r.dbp),std::abs(r.sbp));
    const auto origin=flat?std::optional<std::size_t>{}:detail::pulse_origin(p);
    const auto start=origin.value_or(0);
    // Evaluate all tie-breaks and time-window comparisons from the same
    // trough. Restore the supplied phase before using any velocity or area.
    if (start) std::rotate(p.begin(),p.begin()+start,p.end());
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
    if (!flat && !origin)
        r.morphology="repeated_cycle";
    else if (flat || r.max_dp_dt<=0)
        r.morphology="flat_or_unresolved";
    else
        landmarks(r,p,slope,dt);
    augmentation(r,p,dt,window);
    if (start) {
        std::rotate(p.begin(),p.end()-start,p.end());
        auto restore=[&](Scalar& t) {
            if (t) *t=((std::size_t(std::round(*t/dt))+start)%n)*dt;
        };
        restore(r.peak_s);
        restore(r.notch_s);
        restore(r.p1_s);
        restore(r.p2_s);
        restore(r.candidate.p1_s);
        restore(r.candidate.p2_s);
        if (r.foot_s) {
            const double end=(n-start)*dt;
            auto& foot=*r.foot_s;
            foot=foot>=end?foot-end:foot+start*dt;
            if (foot>=r.period_s) foot=0.;
        }
    }
    return (slope+start)%n;
}

// The argmax and the ambiguity test must use the same full-resolution
// circular correlation. Averaging a beat into a different number of bins
// can break exact ties when the repeat length is not a whole coarse bin.
Series correlation(const Series& up,const Series& down) {
    const auto n=up.size();
    const auto length=std::has_single_bit(n)?n:std::bit_ceil(2*n-1);
    const detail::Radix2 fft(length);
    auto transform=[&](const Series& p) {
        const auto [lo,hi]=std::minmax_element(p.begin(),p.end());
        const double range=*hi-*lo;
        if (!(range>0 && std::isfinite(range))) throw std::invalid_argument("invalid pressure range");
        std::vector<Complex> values(length);
        // Scale before accumulating the mean and energy to avoid overflow
        // and preserve small pulsations riding on a large pressure offset.
        double mean=0,energy=0;
        for (std::size_t i=0;i<n;++i) {
            values[i]=(p[i]-*lo)/range;
            mean+=values[i].real()/n;
        }
        for (std::size_t i=0;i<n;++i) {
            values[i]-=mean;
            energy+=std::norm(values[i]);
        }
        const double norm=std::sqrt(energy);
        for (std::size_t i=0;i<n;++i) values[i]/=norm;
        fft.transform(values,false);
        return values;
    };
    auto x=transform(up), y=transform(down);
    for (std::size_t j=0;j<length;++j) x[j]=std::conj(x[j])*y[j];
    fft.transform(x,true);
    Series result(n);
    for (std::size_t lag=0;lag<n;++lag) {
        // For a padded linear correlation, fold the negative-lag tail
        // onto the original period, not the padded FFT length.
        double dot=x[lag].real();
        if (length!=n && lag) dot+=x[length-n+lag].real();
        result[lag]=std::clamp(dot/length,-1.,1.);
    }
    return result;
}
// Three-point parabolic offset at k. Subtracting nearly equal FFT
// coefficients can corrupt a delay exactly on a timing bound. Instead
// evaluate C(k+1)-C(k-1) and 2C(k)-C(k-1)-C(k+1) using differences.
// For a circular shift, sum y[j]*(y[j+1]-y[j-1]) vanishes identically.
Scalar peak_offset(const Beat& up,const Beat& down,std::size_t k) {
    const auto& x=up.pressure;
    const auto& y=down.pressure;
    const auto n=x.size();
    double slope=0,curvature=0;
    for (std::size_t i=0,j=k;i<n;++i,j=(j+1)%n) {
        const auto next=(j+1)%n,prev=j?j-1:n-1;
        const auto a=(x[i]-x.front())/up.pulse.pp;
        const auto b=(y[j]-y[k])/down.pulse.pp;
        slope+=(a-b)*((y[next]-y[prev])/down.pulse.pp);
        curvature+=((x[(i+1)%n]-x[i])/up.pulse.pp)*((y[next]-y[j])/down.pulse.pp);
    }
    if (!(curvature>0) || !std::isfinite(slope+curvature)) return {};
    return std::clamp(.5*slope/curvature,-.5,.5);
}
} // namespace

Pulse analyze_pressure(std::span<const double> pressure, double dt, bool smooth,
                       double shoulder_window_s) {
    if (pressure.size()<16 || !(dt>0) || !std::isfinite(dt*pressure.size()))
        throw std::invalid_argument("pressure cycle needs at least 16 samples and positive dt");
    Pulse pulse;
    auto p=detail::prepare(pressure,smooth);
    extract(pulse,p,dt,shoulder_window_s);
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
    if (r.pu_points>=4) {
        double forward=0,backward=0;
        // Count intervals with both endpoints inside the early window.
        for (std::size_t k=1;k<r.pu_points;++k) {
            const auto& v=result.waves[(r.pu_start+k)%n];
            forward+=v.forward;
            backward-=v.backward;
        }
        if (std::isfinite(forward+backward) && forward>1e-13*(forward+backward))
            r.early_wi_ratio=backward/forward;
    }
    return result;
}

Beat analyze_flow_beat(std::span<const double> pressure, std::span<const double> flow,
                       std::span<const double> area, double dt, double rho,
                       double speed, bool smooth, double shoulder_window_s) {
    const auto n=pressure.size();
    if (flow.size()!=n || area.size()!=n)
        throw std::invalid_argument("P, Q and A must share a sample grid");
    Series u(n);
    for (std::size_t i=0; i<n; ++i) {
        if (!(area[i]>0 && std::isfinite(area[i])))
            throw std::invalid_argument("expected finite positive instantaneous area");
        u[i]=flow[i]/area[i];
    }
    auto beat=analyze_beat(pressure,u,dt,rho,speed,smooth,shoulder_window_s);
    const auto& p=beat.pressure;
    const auto& r=beat.pulse;
    auto& loops=beat.area_loops.emplace();
    const auto a=detail::prepare(area,smooth), q=detail::prepare(flow,smooth);
    auto [lo,hi]=std::minmax_element(a.begin(),a.end());
    if (*hi-*lo<=1e-13*(*hi)) return beat;

    // Alastruey (2011), Eqs. 6-7. ln D = 0.5 ln A + constant.
    Line ln_du,qa;
    for (std::size_t k=0;k<r.pu_points;++k) {
        const auto i=(r.pu_start+k)%n;
        ln_du.add(beat.waves[i].u,.5*std::log(a[i]));
        qa.add(a[i],q[i]);
    }
    if (auto m=ln_du.slope(loops.ln_du.r2)) {
        loops.ln_du.speed_m_s=.5/m.value();
        if (r.c_pu) loops.mean_pu_ln_du=std::midpoint(*r.c_pu,*loops.ln_du.speed_m_s);
    }
    loops.qa.speed_m_s=qa.slope(loops.qa.r2);

    // Eq. 9. Regress A on P, so the geometric factor 4/pi cancels.
    // Approximate D0 by mean(D), not the diameter of the mean area.
    double mean_sqrt_area=0;
    Line cycle;
    for (std::size_t i=0;i<n;++i) {
        mean_sqrt_area+=std::sqrt(a[i])/n;
        cycle.add(p[i],a[i]);
    }
    auto d2p=[&](const Line& line,LoopFit& fit) {
        if (auto m=line.slope(fit.r2))
            fit.speed_m_s=mean_sqrt_area/std::sqrt(rho*m.value());
    };
    if (r.morphology!="flat_or_unresolved") d2p(cycle,loops.d2p_cycle);
    if (r.foot_s) {
        // The tangent intercept can lie on the upstroke. End the window
        // at the pressure minimum near that foot.
        const auto foot=std::size_t(std::round(*r.foot_s/dt))+n;
        auto end=foot-n/10;
        for (auto j=end+1;j<=foot+n/10;++j)
            if (p[j%n]<p[end%n]) end=j;
        loops.late_points=3*n/20;
        loops.late_start=(end+1-loops.late_points)%n;
        Line late;
        for (std::size_t k=0;k<loops.late_points;++k) {
            const auto i=(loops.late_start+k)%n;
            late.add(p[i],a[i]);
        }
        if (p[loops.late_start]-p[end%n]>1e-6*r.pp) d2p(late,loops.d2p);
    }
    for (const auto& c:{loops.ln_du.speed_m_s,loops.qa.speed_m_s,loops.d2p.speed_m_s,
                        loops.d2p_cycle.speed_m_s,loops.mean_pu_ln_du})
        if (c && !(*c>0 && std::isfinite(*c))) throw std::overflow_error("invalid loop speed");
    return beat;
}

namespace {
double clock_roundoff(double period) {
    return 32*std::numeric_limits<double>::epsilon()*period;
}

// Also used by the simultaneous-beat API. A lag on the half-period
// boundary has no uniquely determined direction.
const char* unresolved(double lag,double step,double period,double bound) {
    const auto eps=clock_roundoff(period);
    if (std::abs(lag)>=period/2-eps) return "half_period";
    if (lag<=0) return "nonpositive";
    if (lag<step*(1-1e-10)) return "subsample";
    if (lag<=bound+eps) return "timing_bound";
    return nullptr;
}

double path_speed(double distance,double lag) {
    const double value=distance/lag;
    if (!std::isfinite(value) || value<=0)
        throw std::overflow_error("path speed outside finite positive range");
    return value;
}

void check_clock(const FootClock& c) {
    if (!(std::isfinite(c.period_s) && c.sample_s>0 && c.period_s>2*c.sample_s &&
          std::abs(c.onset_s)<=c.period_s &&
          (!c.foot_s || (*c.foot_s>=0 && *c.foot_s<c.period_s))))
        throw std::invalid_argument("invalid local foot clock");
}
} // namespace

FootTransit foot_transit(const FootClock& up,const FootClock& down,double distance,
                         double period,Scalar timing) {
    check_clock(up);
    check_clock(down);
    const double step=std::max(up.sample_s,down.sample_s);
    if (!(distance>0 && std::isfinite(distance) && period>2*step && std::isfinite(period)) ||
        (timing && (!std::isfinite(*timing) || *timing<0)))
        throw std::invalid_argument("invalid path length, reference period or relative timing bound");
    FootTransit r;
    r.range_status=timing?"unresolved":"not_requested";
    if (!up.foot_s || !down.foot_s) {
        r.status="missing";
        return r;
    }
    const auto a=std::remainder(*up.foot_s,up.period_s);
    const auto b=std::remainder(*down.foot_s,down.period_s);
    // When the periods coincide the two local branches differ by exactly
    // one reference period, and hence give the same observable delay.
    const auto ambiguous=[period](double offset,double local) {
        return local!=period && std::abs(offset)>=local/2-clock_roundoff(local);
    };
    if (ambiguous(a,up.period_s) || ambiguous(b,down.period_s)) {
        r.status="local_half_period";
        return r;
    }
    const double difference=(down.onset_s-up.onset_s)+b-a;
    if (!std::isfinite(difference)) throw std::overflow_error("nonfinite foot time difference");
    const double lag=std::remainder(difference,period);
    if (std::abs(lag)<period/2-clock_roundoff(period)) r.delay_s=lag;
    if (auto why=unresolved(lag,step,period,timing.value_or(0))) {
        r.status=why;
        return r;
    }
    r.status="resolved";
    r.speed_m_s=path_speed(distance,lag);
    if (timing) {
        const double early=lag-*timing,late=lag+*timing;
        auto why=unresolved(early,step,period,0);
        if (!why) why=unresolved(late,step,period,0);
        if (why) r.range_status=why;
        else {
            r.range_status="resolved";
            r.min_speed_m_s=path_speed(distance,late);
            r.max_speed_m_s=path_speed(distance,early);
        }
    }
    return r;
}

Transit transit(const Beat& up, const Beat& down, double distance, Scalar timing) {
    auto n=up.pressure.size();
    if (n<16 || down.pressure.size()!=n || !(up.dt>0) || !std::isfinite(n*up.dt) || up.dt!=down.dt ||
        !std::isfinite(distance) || distance<=0 ||
        (timing && (!std::isfinite(*timing) || *timing<0)))
        throw std::invalid_argument("transit requires synchronized beats and positive path length");
    Transit t;
    auto& a=up.pulse;
    auto& b=down.pulse;
    const double period=n*up.dt;
    auto speed=[&](double lag,double step)->Scalar {
        if (unresolved(lag,step,period,timing.value_or(0))) return {};
        return path_speed(distance,lag);
    };
    if (a.pp>0) t.pp_ratio=b.pp/a.pp;
    if (a.foot_s && b.foot_s) {
        t.foot_delay_s=std::remainder(*b.foot_s-*a.foot_s,period);
        t.foot_pwv=speed(*t.foot_delay_s,up.dt);
    }
    if (a.pp<=0 || b.pp<=0) return t;
    t.correlation_dt=up.dt;
    const auto corr=correlation(up.pressure,down.pressure);
    const std::size_t k=std::max_element(corr.begin(),corr.end())-corr.begin();
    const double center=corr[k];
    t.correlation=center;
    for (std::size_t i=0;i<n;++i) {
        const auto d=(i+n-k)%n;
        if (d>1 && d<n-1 && corr[i]>=center-1e-10 &&
            corr[i]>=corr[(i+n-1)%n] && corr[i]>=corr[(i+1)%n]) {
            t.ambiguous=true;
            return t;
        }
    }
    const auto offset=peak_offset(up,down,k);
    if (!offset) { t.ambiguous=true; return t; }
    t.correlation_delay_s=std::remainder((k+*offset)*t.correlation_dt,period);
    t.correlation_pwv=speed(*t.correlation_delay_s,t.correlation_dt);
    return t;
}
} // namespace eon::wave
