#pragma once
#include <eonwave/impedance.hpp>
#include <map>
#include <utility>

namespace eon::wave {
// Each positive-length segment ends at the corresponding station. Root is
// the zero-length prescribed inflow. Loads and geometry must be in SI.
struct LinearModel {
    double rho=1060, viscosity=0, profile=9, outflow_pa=0;
    double wall_time_s=0; // Kelvin-Voigt phi/E, zero for an elastic wall
    std::map<std::string,double> wall_overrides_s{};
};
struct Propagation {
    Complex gamma, zc; // exp(-gamma x + i omega t), pressure / flow
    double wall_time_s;
};
struct HarmonicField {
    Complex p, q, mid_p, mid_q; // distal and midpoint phasors
    std::optional<Propagation> propagation{}; // positive frequencies on segments only
    // Mean area at DC, otherwise linearized wall response at the midpoint.
    // The inlet requires a single outgoing segment.
    std::optional<Complex> mid_area{};
};
struct PeriodicBin {
    double hz;
    Complex inlet_z;
    std::vector<HarmonicField> fields;
};
struct PeriodicSolution {
    double dt;
    std::size_t samples;
    std::vector<PeriodicBin> bins;
    // Synthesize one station. The root returns the prescribed, band-limited flow.
    std::pair<Series,Series> signals(std::size_t station,bool midpoint=true) const;
    Series midpoint_area(std::size_t station) const;
};

// Solve the steady periodic linear 1D system with terminal resistors or RCRs.
// Half-open period, harmonics excludes DC and must be below Nyquist.
PeriodicSolution solve_periodic(std::span<const Station> tree,std::span<const RCR> loads,
                                std::span<const double> inflow,double dt,unsigned harmonics,
                                const LinearModel& model={});
} // namespace eon::wave
