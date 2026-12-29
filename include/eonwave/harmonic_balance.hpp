#pragma once
#include <eonwave/second_order.hpp>
#include <limits>

namespace eon::wave {
struct BalanceSettings {
    double tolerance=1.e-9;             // normalized fixed-point defect
    unsigned iterations=80;            // maximum evaluations on the product grid
    unsigned history=4;                // previous residuals for Anderson mixing, 0 for Picard
    unsigned refinement=1;             // multiply the spatial panels per half
    unsigned oversampling=1;           // multiply the default product grid before rounding up
    unsigned max_doublings=2;          // retry on a denser product grid, 0 for a fixed grid
    double shift=0.;                   // optional residual preconditioner, 0 <= shift <= 1
    std::size_t max_workspace_mib=4096; // guard on estimated work arrays, 0 disables the guard
    bool probe_tail=false;             // one forced solve for omitted H+1,...,2H
};

// Location of the largest unshifted component RMS. dominant_h is the
// harmonic contributing most squared magnitude at that location.
struct BalancePeak {
    std::size_t station{};
    double distance_m{};               // measured from the segment inlet
    bool flow{};                       // false for normalized radius change d
    std::size_t dominant_h{};           // DC is zero
    double energy_fraction{};
};

struct BalanceStep {
    double relative_residual{};
    double min_radius_ratio{};
    double max_speed_ratio{};          // max |U| / local elastic wave speed
    std::size_t product_samples{};
    std::optional<double> doubled_residual{}; // trial output on the verification grid, if tested
    std::optional<BalancePeak> peak{};  // empty for an exactly zero defect
};

// Integral checks on the verified state, in SI. Mean powers are signed
// inlet minus outlet and nonnegative wall/drag losses. projection_w is
// signed transfer from omitted kinetic-pressure / area harmonics.
struct BalanceBudget {
    std::size_t station{};
    double port_drop_w{},drag_w{},wall_w{},projection_w{};
    double mass_rms_m3_s{},momentum_rms_pa{};
    // Bounds over continuous phase at the discrete spatial nodes.
    double radius_lower=std::numeric_limits<double>::infinity(),speed_upper{};
    std::size_t phase_bisections{};
    double residual_w() const {return port_drop_w-drag_w-wall_w-projection_w;}
};

// Signed downstream power relative to the common outflow pressure.
// A pure resistor contributes only to series_w. For an RCR the two
// dissipations are separate, and stored_j is the mean capacitor energy.
struct BalancePort {
    std::size_t station{};              // 0 for the inlet, otherwise a leaf
    double mean_flow_m3_s{},static_w{},static_ac_w{},kinetic_w{};
    bool rcr{};
    double series_w{},distal_w{},stored_j{},load_rms_pa{}; // unused at inlet
    double total_w() const {return static_w+kinetic_w;}
};

struct BalanceSolution {
    PeriodicSolution linear;
    // As for the perturbative expansions: static P, Q, area, and port total P.
    std::vector<SecondOrderBin> bins;
    std::size_t product_samples{},panels{};
    std::vector<BalanceStep> trace;
    BalanceStep verification;          // defect on a doubled product grid
    std::vector<BalanceBudget> budgets; // one per vessel, excluding root
    double workspace_mib{};            // estimate, not measured resident memory
    // Response to the frozen nonlinear terms, with zero inlet flow in
    // the omitted band. No feedback into bins or the convergence check.
    std::vector<SecondOrderBin> tail;
    std::vector<BalancePort> port_powers; // inlet followed by all terminal loads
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
