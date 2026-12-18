#pragma once
#include <eonwave/inverse.hpp>
#include <cmath>
#include <numbers>
#include <set>
#include <stdexcept>

namespace eon::wave::inverse_detail {
inline constexpr double two_pi=2*std::numbers::pi;
inline void require(bool test,const char* message) {
    if (!test) throw std::invalid_argument(message);
}
inline void check(double x) {
    if (!std::isfinite(x)) throw std::overflow_error("nonfinite inverse response");
}
inline Complex coefficient(std::span<const double> x,unsigned k) {
    Complex sum{};
    for (std::size_t j=0;j<x.size();++j)
        sum+=x[j]*std::polar(1./x.size(),-two_pi*k*j/x.size());
    check(std::abs(sum));
    return sum;
}
inline Complex value(const PeriodicBin& bin,const Measurement& m) {
    const auto& x=bin.fields[m.station];
    return m.flow?x.mid_q:x.mid_p;
}
inline void validate(std::span<const Station> tree,std::span<const RCR> baseline,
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
}
} // namespace eon::wave::inverse_detail
