#pragma once
#include <eonwave/second_order.hpp>

namespace eon::wave {
struct BalanceSettings {
    double tolerance=1.e-9;             // normalized fixed-point defect
    unsigned iterations=80;            // maximum evaluations on the product grid
    unsigned history=4;                // previous residuals for Anderson mixing, 0 for Picard
    unsigned refinement=1;             // multiply the spatial panels per half
    unsigned oversampling=1;           // multiply the default product grid before rounding up
};

struct BalanceStep {
    double relative_residual{};
    double min_radius_ratio{};
    double max_speed_ratio{};          // max |U| / local elastic wave speed
};

struct BalanceSolution {
    PeriodicSolution linear;
    // As for the perturbative expansions: static P, Q, area, and port total P.
    std::vector<SecondOrderBin> bins;
    std::size_t product_samples{},panels{};
    std::vector<BalanceStep> trace;
    BalanceStep verification;          // defect on a doubled product grid
    std::pair<Series,Series> signals(std::size_t station,bool midpoint=true) const;
    Series midpoint_area(std::size_t station) const;
    SegmentEnds endpoints(std::size_t station,bool area=false) const;
};

// Periodic nonlinear square-root wall with optional Voigt viscosity.
// One prescribed inflow, fixed-profile drag, static-pressure R or RCR loads.
// Uses the linear DC midpoint as each segment's reference state. A converged
// residual does not certify spatial or harmonic truncation error.
BalanceSolution solve_harmonic_balance(std::span<const Station> tree,std::span<const RCR> loads,
                                       std::span<const double> inflow,double dt,unsigned harmonics,
                                       const LinearModel& model={},const BalanceSettings& settings={});
} // namespace eon::wave
