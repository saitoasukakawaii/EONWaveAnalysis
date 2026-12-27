#pragma once
#include <eonwave/pulse.hpp>

namespace eon::wave {
// Phase averages on a half-open cycle. Residual RMS measures departure of
// individual beats from the channel's own average, without pairing beats.
struct PressureEnsemble {
    Series pressure_pa;
    Pulse pulse;
    double residual_rms_pa{};
};

struct PressurePair {
    double origin_s{},dt_s{};
    std::size_t cycles{};
    PressureEnsemble a,b;
    Series difference_pa,lower_pa,upper_pa; // at the fixed phases of A
    double mean_pa{},minimum_pa{},maximum_pa{};
    std::size_t minimum_index{},maximum_index{};
    // Global extrema over continuous phase, including both sets of knots.
    double lower_bound_pa{},upper_bound_pa{},roundoff_pa{};
    std::string direction; // positive, negative, changes_sign, unresolved
    // Smallest absolute shift admitting zero at some phase under the
    // offset bound. Independent of the requested timing bound. Missing
    // if the pressure ranges are separated even at half a cycle.
    Scalar critical_shift_s;
};

// Equal-length uniform records of one or more complete cycles, starting
// at a common phase. Times in s, pressures in Pa. The uncertainty set is
// A(t) - B(t+delta) + bias, with independent bounds on |delta| and |bias|.
// Interpolation is periodic piecewise linear on the averaged samples.
PressurePair analyze_pressure_pair(std::span<const double> time,
                                   std::span<const double> a,std::span<const double> b,
                                   double period_s,double timing_bound_s=0,
                                   double offset_bound_pa=0);
} // namespace eon::wave
