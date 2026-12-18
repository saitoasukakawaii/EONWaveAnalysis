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

// Each unordered pair is fitted jointly. Factors are relative to the
// corresponding baseline distal resistance and compliance.
struct OutletChange {
    std::string id;
    double rd_factor,c_factor;
};
struct PairFit {
    OutletChange first,second;
    double relative_error,weighted_rms,sensitivity_min,sensitivity_max;
    bool bound,competitive,exchangeable;
};
struct PairWave {
    FitWave joint;
    Series first,second,interaction; // load-only changes at the second inflow
};
struct PairResult {
    std::string status;
    double signal_rms{},single_error{};
    std::vector<PairFit> ranking;
    std::vector<PairWave> waves;
    std::vector<RCR> estimated; // only when resolved
};
PairResult infer_pair(std::span<const Station> tree,std::span<const RCR> baseline,
                      std::span<const double> before,std::span<const double> after,
                      std::span<const Measurement> channels,double dt,
                      const InverseOptions& options={},double min_improvement=.05);

// Compare all subsets of zero to three changed RCRs. Channel scales
// are per-sample standard deviations in each of the two independent beats.
struct SparseFit {
    std::vector<OutletChange> sites;
    double score{},weighted_rms{},relative_error{};
    bool competitive{},bound{};
};
struct SparseWave {
    FitWave joint;
    std::vector<Series> contributions; // average marginal effects in sites order
};
struct SparseResult {
    std::string status;
    double signal_rms{},noise_inflation{};
    std::vector<SparseFit> ranking;
    std::vector<SparseWave> waves;
    // Log-scale standard errors conditional on the leading subset.
    // Each site contributes the active parameters in Rd, C order.
    Series log_se;
    std::vector<RCR> estimated;
};
SparseResult infer_sparse(std::span<const Station> tree,std::span<const RCR> baseline,
                          std::span<const double> before,std::span<const double> after,
                          std::span<const Measurement> channels,double dt,unsigned max_sites,
                          const InverseOptions& options={},double score_gap=6);

struct SensorChoice {
    std::size_t index;
    bool fixed;
    double gain,log_determinant;
};
// Greedy regularized D-optimal selection at the baseline. Candidate
// measurements supply station, flow and scale only. Budget includes fixed.
std::vector<SensorChoice> design_sensors(std::span<const Station> tree,
    std::span<const RCR> baseline,std::span<const double> inflow,double dt,
    std::span<const Measurement> pool,std::size_t budget,std::span<const std::size_t> fixed,
    const InverseOptions& options={});
} // namespace eon::wave
