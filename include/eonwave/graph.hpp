#pragma once
#include <eonwave/impedance.hpp>

namespace eon::wave {
// Linear area, linear radius or exponential radius with linearly interpolated speed. The power-law
// option uses linear radius and c proportional to a power of radius,
// fixed by the two endpoint speeds (Eh proportional to r^alpha).
enum class TaperProfile { linear_area, linear_radius, power_law_wall, exponential_radius };

// SI units. Flow at both ends is positive in the start -> end direction.
struct Taper {
    std::string id, start, end;
    double length_m;
    Vessel inlet, outlet;
    unsigned slices = 1;
    double wall_time_s = 0;
    TaperProfile profile = TaperProfile::linear_area;
    // Positive values select fully developed rectangular impedance in
    // place of the graph-wide circular profile. Aspect is held fixed.
    double rectangular_aspect = 0;
};

// A hydraulic communication (series R and L) and/or a shared moving
// septum (parallel C). A compliance transfers volume but no fluid.
struct Link {
    std::string id, start, end;
    double resistance = 0;     // Pa s/m^3, zero disables hydraulic exchange
    double inertance = 0;      // Pa s^2/m^3
    double compliance = 0;     // m^3/Pa, volume gained by start per Pa
};

struct Graph {
    std::vector<std::string> nodes;
    std::vector<Taper> segments;
    std::vector<Link> links;
    std::vector<RCR> loads;    // id is the terminal node, zero reference pressure
    double rho = 1060, viscosity = 0, profile = 9;
    Friction friction = Friction::fixed_profile;
};

struct EndFlows { Complex start, end; };
struct LinkFlows { Complex exchange, storage; };
// Mean active power for normalized, two-sided Fourier coefficients.
// Conjugate partners are included once. DC and a discrete Nyquist
// bin have no partner and are counted just once.
struct GraphPower {
    Series source_w;     // signed input, in node order
    Series segment_w;    // power entering minus power exiting
    Series link_w;       // resistor, quadratic term and any step loss
    Series terminal_w;
    double residual_w;   // total input minus all losses
    double link_step_w{}; // included numerical dissipation from link L and C
    double terminal_step_w{}; // included numerical dissipation from RCR C
};
struct GraphResponse {
    std::vector<Complex> pressure;    // Pa, in node order
    std::vector<EndFlows> flow;      // m^3/s, in segment order
    std::vector<LinkFlows> links;     // m^3/s, in link order
    std::vector<Complex> terminal;    // m^3/s, positive outward, in RCR order
    double scaled_residual;
    double max_imbalance_m3_s;
    GraphPower power;
};
struct GraphBin {
    double hz;
    std::vector<Complex> source;
    GraphResponse response;
};

// Extra pressure drop K |q|q on the hydraulic part of a link only,
// K = rho / (2 (area * discharge_coefficient)^2).
struct Orifice {
    std::string id;
    double area_m2;
    double discharge_coefficient;
};
struct OrificeResult {
    std::string id;
    std::vector<Complex> pressure_drop_pa;
    double mean_power_w; // quadratic contribution only
    double projected_error_pa, omitted_rms_pa;
};
struct GraphCycleResult {
    std::vector<GraphBin> bins;
    std::vector<OrificeResult> openings;
    unsigned iterations{};
    std::size_t quadrature_samples{};
    double relative_flow_residual{};
};

enum class TimeSymbol { continuous, backward_euler, bdf2 };
struct GraphTimeGrid {
    TimeSymbol symbol=TimeSymbol::continuous;
    std::size_t samples{}; // required only for a sampled differentiation rule
};

// One Fourier bin with exp(+i omega t). Injection is positive into a node.
// Bounded scattering formulation for small networks with cycles or re-entry.
// The reference impedance is a numerical scale and has no physical effect.
GraphResponse solve_graph(const Graph&, double hz, std::span<const Complex> injection,
                          double reference_impedance = 1e8);
// Includes DC and every positive harmonic up to H. Supply zero rows for
// undriven harmonics. Each row is in node order. For nonlinear links the
// per-bin power may change sign, while its sum is the dissipated power.
// A discrete time symbol uses all bins 0..floor(N/2), including one real
// Nyquist bin when N is even. Nonlinear loss then acts on those N samples.
GraphCycleResult solve_graph_cycle(const Graph&,double period_s,
                                  std::span<const std::vector<Complex>> injection,
                                  std::span<const Orifice> openings,
                                  double reference_impedance=1e8,GraphTimeGrid time={});
} // namespace eon::wave
