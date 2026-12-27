#pragma once
#include <eonwave/periodic.hpp>

namespace eon::wave {
// Static pressures and flows including the correction. Total pressures
// retain the kinetic term to quadratic order, not the square of corrected U.
struct SecondOrderField {
    Complex start_p, start_q, mid_p, mid_q, p, q, mid_area;
    Complex start_total, total;
    Complex start_area, area;
};

struct SecondOrderBin {
    double hz;
    std::vector<SecondOrderField> fields;
};

struct ExpansionScale {
    // Maxima over product samples at the ends, middle and quadrature points.
    double max_pressure_ratio, max_velocity_ratio; // |P1-P*|/(rho c^2), |Q1|/(A c)
    std::size_t panels_per_half;
};

struct SecondOrderSolution {
    PeriodicSolution linear;
    std::size_t product_samples;
    std::vector<SecondOrderBin> bins;
    std::vector<ExpansionScale> scales;
    std::pair<Series,Series> signals(std::size_t station,bool midpoint=true) const;
    Series midpoint_area(std::size_t station) const;
    SegmentEnds endpoints(std::size_t station,bool area=false) const;
};

// One weakly nonlinear correction with prescribed flow, elastic or Voigt
// square-root walls and fixed-profile drag. Tangents are set at the linear
// DC midpoint pressures. Use linearize_mean_wall first for diastolic geometry.
// One inlet, no local junction loss. Products projected back to [0,harmonics].
SecondOrderSolution solve_second_order(std::span<const Station> tree,std::span<const RCR> loads,
                                       std::span<const double> inflow,double dt,unsigned harmonics,
                                       const LinearModel& model={});
} // namespace eon::wave
