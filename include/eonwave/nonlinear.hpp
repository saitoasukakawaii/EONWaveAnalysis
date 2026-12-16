#pragma once
#include <eonwave/pulse.hpp>

namespace eon::wave {
// Point values and the interval ending at this point. SI units throughout.
struct ElasticSample {
    double area, c, interval_c, wall_error_pa;
    double du_forward, du_backward, dq_forward, dq_backward;
    double pf, pb, uf, ub, qf, qb; // accumulated changes relative to sample zero
};

struct ElasticBeat {
    double dt{};
    std::vector<VelocityWave> waves;
    std::vector<ElasticSample> samples;
    double min_c{}, max_c{}, max_mach{}, max_wall_error_pa{};
    double pf_cycle_pa{}; // includes the closing interval, no detrending
    Scalar wi_ratio, fixed_wi_ratio; // sums of absolute backward / forward intensity
};

// Square-root elastic tube. Supply a synchronous P-U beat and the corresponding
// instantaneous areas, with the same preprocessing. Vessel specifies A0 and c0.
// A constant pressure offset is immaterial. Requires |U| < c at every sample.
ElasticBeat separate_elastic(const Beat& beat, std::span<const double> area,
                             const Vessel& reference, double rho);
} // namespace eon::wave
