#pragma once
#include <eonwave/inverse.hpp>
#include <cmath>
#include <numbers>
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
} // namespace eon::wave::inverse_detail
