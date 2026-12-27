#include <eonwave/observation.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <queue>
#include <stdexcept>

namespace eon::wave {
namespace {
constexpr double pi=std::numbers::pi;

double finite_value(double x) {
    if (!std::isfinite(x)) throw std::overflow_error("invalid observation clock range");
    return x;
}

struct Curve {
    const ObservationClock& data;
    double weight;
    double curvature{},scale{};
    Curve(const ObservationClock& v,double w):data(v),weight(w),scale(v.rms_pct()*v.rms_pct()) {
        const auto modes=v.squared_modes();
        for (std::size_t h=1;h<=modes.size();++h) {
            const double a=std::abs(modes[h-1]);
            curvature+=2*a*h*h;
            scale+=4*a;
        }
        finite_value(curvature);
        finite_value(scale);
    }

    double value(double x) const {
        if (!x) return data.rms_pct();
        double y=data.rms_pct()*data.rms_pct(),tail=0;
        const auto modes=data.squared_modes();
        for (std::size_t h=1;h<=modes.size();++h) {
            const auto z=modes[h-1];
            const double s=std::sin(.5*h*x);
            const double change=-2*(z.real()*(2*s*s)+z.imag()*std::sin(h*x));
            const double next=y+change;
            tail+=std::abs(y)>=std::abs(change)?(y-next)+change:(change-next)+y;
            y=next;
        }
        const double result=finite_value(y+tail);
        // At near-perfect alignment the uncertainty of a difference of
        // squares can exceed the residual. Use the measured samples then.
        if (scale>0 && result<=std::sqrt(std::numeric_limits<double>::epsilon())*scale)
            return data.rms_at((x/(2*pi))*data.period_s());
        return std::sqrt(result);
    }

    // Enclose deviation of RMS from the line between endpoint RMS values.
    // 1. Squared RMS deviates from its chord by at most curvature*w^2/8.
    // 2. sqrt of that chord differs from the RMS chord by at most
    //    (a-b)^2/(4(a+b)), attained when sqrt(chord)=(a+b)/2.
    // Near zero use the global Holder bound for sqrt.
    double deviation(double a,double b,double width) const {
        const double d=finite_value(curvature*(width*width/8)),low=std::min(a,b);
        const double l=low*low;
        const double root=l>d?d/(low+std::sqrt(l-d)):std::sqrt(d);
        const double chord=a+b>0?.25*(a-b)*((a-b)/(a+b)):0.;
        return std::abs(weight)*(root+chord);
    }
};
struct Point {
    double x,score;
    Series values;
};
struct Interval {
    Point a,b;
    double lower;
    bool operator<(const Interval& other) const {return lower>other.lower;}
};
} // namespace

ObservationRange observation_range(std::span<const ObservationClock> scores,double bound_s,
                                    std::span<const ObservationClock> reference) {
    if (scores.empty() || (!reference.empty() && scores.size()!=reference.size()) ||
        !(bound_s>=0 && std::isfinite(bound_s)))
        throw std::invalid_argument("invalid observation clock interval or comparison");
    const auto period=scores.front().period_s();
    if (!(period>0 && std::isfinite(period))) throw std::invalid_argument("invalid observation period");
    const double radius=bound_s>=.5*period && bound_s>0?pi:2*pi*(bound_s/period);
    std::vector<Curve> curves;
    constexpr std::size_t work_limit=4000000,min_steps=16,max_steps=8192;
    // Beyond this charge the subdivision budget is already at its floor.
    // Cap before summing, even when clocks share a large spectrum.
    constexpr auto max_cost=work_limit/min_steps;
    std::size_t cost=0;
    auto add=[&](const ObservationClock& v,double sign) {
        if (v.period_s()!=period || !(v.rms_pct()>=0 && std::isfinite(v.rms_pct())))
            throw std::invalid_argument("inconsistent observation clock");
        curves.emplace_back(v,sign/scores.size());
        cost+=std::min(1+v.squared_modes().size(),max_cost-cost);
    };
    for (const auto& v:scores) add(v,1.);
    for (const auto& v:reference) add(v,-1.);
    auto sample=[&](double x) {
        Point p{x,0,{}};
        p.values.reserve(curves.size());
        for (const auto& c:curves) {
            const auto v=c.value(x);
            p.values.push_back(v);
            p.score+=c.weight*v;
        }
        finite_value(p.score);
        return p;
    };
    const auto zero=sample(0.);
    if (!radius) return {zero.score,zero.score,0.,0.};
    const auto left=sample(-radius),right=sample(radius);
    const auto budget=cost<=work_limit/max_steps?max_steps:work_limit/cost;
    auto minimum=[&](double sign) {
        std::priority_queue<Interval> work;
        double best=sign*zero.score;
        auto push=[&](const Point& a,const Point& b) {
            double error=0;
            for (std::size_t j=0;j<curves.size();++j)
                error+=curves[j].deviation(a.values[j],b.values[j],b.x-a.x);
            const double endpoint=std::min(sign*a.score,sign*b.score);
            best=std::min(best,endpoint);
            work.push({a,b,finite_value(endpoint-error)});
        };
        push(left,zero);
        push(zero,right);
        for (std::size_t i=0;i<budget && best-work.top().lower>1.e-9*std::max(1.,std::abs(best));++i) {
            const auto interval=work.top();
            work.pop();
            const auto middle=sample(.5*(interval.a.x+interval.b.x));
            push(interval.a,middle);
            push(middle,interval.b);
        }
        const double lower=std::min(best,work.top().lower);
        const double bound=reference.empty() && sign>0?std::max(0.,lower):lower;
        return std::pair{bound,best-bound};
    };
    const auto [lo,gap_lo]=minimum(1.);
    const auto [neg_hi,gap_hi]=minimum(-1.);
    return {lo,-neg_hi,gap_lo,gap_hi};
}
} // namespace eon::wave
