#pragma once
#include <eonwave/periodic.hpp>

namespace eon::wave {
// One complete, uniformly sampled beat per state. The same physical site
// and channel scale must be used before and after the intervention.
struct Measurement {
    std::size_t station; // 0 = root, otherwise midpoint
    bool flow;
    double scale; // positive resolution in Pa or m^3/s
    Series before,after;
};

enum class FitParameter { distal, compliance, both };
struct InverseOptions {
    LinearModel model;
    FitParameter fit=FitParameter::both;
    unsigned harmonics=12;
    bool include_mean=true;
    double lower=.25,upper=4; // multipliers of baseline Rd and/or C
    double min_signal=1, max_error=.2, tie=.01;
};

struct OutletFit {
    std::string id;
    double rd_factor,c_factor,relative_error,weighted_rms;
    double sensitivity_min,sensitivity_max; // log-parameter Jacobian singular values
    bool bound,competitive;
};
struct FitWave {
    Series measured,drive_only,predicted; // band-limited differences
};
struct InverseResult {
    std::string status;
    double signal_rms{};
    std::vector<OutletFit> ranking;
    std::vector<FitWave> waves; // best numerical candidate, even if tied
    std::vector<RCR> estimated; // populated only for resolved fits
};

// Search for one changed RCR outlet at fixed proximal resistance. Correct
// paired observations for changes of prescribed flow. Both sampled periods
// must have the same length, time step and phase convention.
InverseResult infer_outlet(std::span<const Station> tree,std::span<const RCR> baseline,
                           std::span<const double> before,std::span<const double> after,
                           std::span<const Measurement> channels,double dt,
                           const InverseOptions& options={});
} // namespace eon::wave
