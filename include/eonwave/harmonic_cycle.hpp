#pragma once
#include <eonwave/wave.hpp>

namespace eon::wave {
// The two directional volumes are non-negative. The bound is for either
// direction relative to the supplied band-limited waveform, in exact
// arithmetic. It does not include missing harmonics or measurement error.
struct FlowCycle {
    Series samples; // m^3/s, t_j = jT/N
    double forward_m3, reverse_m3, net_m3, split_bound_m3;
};

enum class CycleSampling { continuous, step_values };

// Normalized two-sided coefficients, ascending frequencies starting at
// DC. Omitted integer multiples of 1/T are zero. Only step_values allows
// a real Nyquist bin. In this mode split volumes are exact finite sums
// of endpoint values, with no bound on time discretization error.
class HarmonicCycle {
public:
    HarmonicCycle(double period_s,std::size_t samples,std::span<const double> frequencies_hz,
                  CycleSampling sampling=CycleSampling::continuous);
    Series synthesize(std::span<const Complex> coefficients) const;
    FlowCycle flow(std::span<const Complex> coefficients) const;
    double period_s() const { return period_; }
    std::size_t size() const { return samples_; }
    std::span<const std::size_t> harmonics() const { return harmonics_; }
private:
    double period_;
    std::size_t samples_;
    CycleSampling sampling_;
    std::vector<std::size_t> harmonics_;
};
} // namespace eon::wave
