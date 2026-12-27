#pragma once
#include <eonwave/wave.hpp>

namespace eon::wave {
// Local test of dp = R*q + L*dq/dt + K*abs(q)*q. Nonnegative parameters,
// periodic backward difference, time-weighted residuals. No offset fitted.
struct OpeningLaw {
    std::size_t rank; // independent directions after column scaling
    Scalar resistance_pa_s_m3,inertance_pa_s2_m3,quadratic_pa_s2_m6;
    double observed_mean_pa,observed_rms_pa,observed_work_w;
    double fitted_mean_pa,fitted_work_w,error_rms_pa;
    // Attainable mean pressure interval *if* observed work must match.
    // A negative observed work has no feasible interval.
    Scalar minimum_mean_pa,maximum_mean_pa;
    double moment_bound_pa; // necessary lower bound on the pressure RMS error
    double optimality_error; // dimensionless nonnegative least squares KKT check
    Series fitted_pa; // same accepted step endpoints as the input
};

// All arguments are aligned at the step ends. For a deficient design
// the fitted waveform remains defined but coefficients are omitted.
OpeningLaw fit_opening_law(std::span<const double> dt_s,
                           std::span<const double> drop_pa,
                           std::span<const double> flow_m3_s);
} // namespace eon::wave
