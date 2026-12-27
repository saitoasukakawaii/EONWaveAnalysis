#pragma once
#include <eonwave/wave.hpp>

namespace eon::wave {
struct ShearSummary {
    double mean_pa{}, tawss_pa{}, min_pa{}, max_pa{};
    Scalar osi; // undefined at zero TAWSS
};

struct ShearBeat {
    std::size_t harmonics{}; // retained positive bins, excluding Nyquist
    Series velocity, radius_m; // band-limited mean velocity and local radius
    Series womersley_pa, poiseuille_pa;
    ShearSummary womersley, poiseuille;
    Scalar velocity_relative_l2_error; // undefined for identically zero input
};

// One uniformly sampled, half-open cycle of section-mean velocity (m/s).
// The reference radius sets the diffusion time. If supplied, instantaneous
// area sets only the gradient length scale in both shear estimates.
ShearBeat wall_shear(std::span<const double> velocity, double dt, double reference_area_m2,
                     double rho, double viscosity, unsigned harmonics,
                     std::span<const double> area_m2={});
} // namespace eon::wave
