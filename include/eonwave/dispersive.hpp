#pragma once
#include <eonwave/periodic.hpp>
#include <eonwave/tracking.hpp>

namespace eon::wave {
// A single-inlet, parent-first tree as in solve_periodic(). The first
// positive-length segment begins at the prescribed flow or pressure drive.
struct DispersiveSettings {
    LinearModel model;
    std::string probe; // edge id, fraction measured from its proximal end
    double fraction=.5;
    bool prescribed_flow=true;
    double inlet_reflection=0; // pressure drive only, Pf = drive + r Pb
    std::size_t substeps=1;
    bool reflections=false; // separate the last peripheral return by outlet
    bool shifted_cq=false; // extract whole travel steps on elastic segments
};
struct DispersiveOutlet {
    std::size_t station;
    Reconstructed last;
};
struct DispersiveTrace {
    std::size_t fft_size;
    Series incident; // injected forward pressure, including dynamic Zc * Q for flow drive
    Reconstructed total,conduit,single,repeated;
    std::vector<DispersiveOutlet> terminals;
};

// Resting initial state, perturbations relative to constant downstream
// pressure. Input in m^3/s or Pa. A leaf takes a pure resistor or an RCR.
// The reconstructed fields are pf, pb and q. via_p is unused.
DispersiveTrace track_dispersive(std::span<const Station> tree,std::span<const RCR> loads,
                                 std::span<const double> drive,double dt,const DispersiveSettings& options);
} // namespace eon::wave
