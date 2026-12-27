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
    Friction friction=Friction::fixed_profile;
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
struct PortSignals {
    Series pressure_pa,flow_m3_s;
    Series area_m2; // empty if area was not requested
    Series total_pa; // retained for nonlinear corrections
};
struct SegmentEnds {
    PortSignals start,end; // flow positive downstream at both ports
};
struct PeriodicSolution {
    double dt;
    std::size_t samples;
    std::vector<PeriodicBin> bins;
    struct Segment {
        std::size_t parent;
        double length_m,area_per_pa,steady_half_resistance;
    };
    std::vector<Segment> segments{}; // same indexing as fields, root unused
    // Synthesize one station. The root returns the prescribed, band-limited flow.
    std::pair<Series,Series> signals(std::size_t station,bool midpoint=true) const;
    Series midpoint_area(std::size_t station) const;
    // Values on the vessel side of a junction, including its own inflow.
    // Area is linearized at the segment midpoint mean, including DC slope.
    SegmentEnds endpoints(std::size_t station,bool area=false) const;
};

// Matching changes only positive frequencies. The supplied loads still
// determine the DC solution, where viscous tubes have no finite wave Zc.
enum class HarmonicLoads { prescribed, matched };

// Solve the steady periodic linear 1D system with terminal resistors or RCRs.
// Half-open period, harmonics excludes DC and must be below Nyquist.
PeriodicSolution solve_periodic(std::span<const Station> tree,std::span<const RCR> loads,
                                std::span<const double> inflow,double dt,unsigned harmonics,
                                const LinearModel& model={},
                                HarmonicLoads harmonic_loads=HarmonicLoads::prescribed);

enum class WallUpdate { single, equilibrated };
struct MeanWallResult {
    unsigned updates;
    double relative_residual;
    // Indexed like tree. The root inherits the first segment's radius.
    Series mean_pressure_pa, radius_ratio, target_ratio;
};
// Adjust reference areas and tangent speeds using the square-root pressure
// law at steady midpoint pressures. Keep the actual loads and wall times
// fixed. Changes the input geometry only on success. Requires one inlet.
MeanWallResult linearize_mean_wall(std::span<Station> tree,std::span<const RCR> loads,
                                   std::span<const double> inflow,double dt,const LinearModel& model,
                                   double reference_pa,WallUpdate mode=WallUpdate::equilibrated);
} // namespace eon::wave
