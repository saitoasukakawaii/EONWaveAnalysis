#pragma once
#include <eonwave/wave.hpp>

namespace eon::wave {
// The incident characteristic at the inlet travels upstream. Use a fixed
// pressure datum rather than the first-sample fluctuations in Sample::pf,pb.
struct ValveSample {
    double pf, pb, qf, qb;
    Scalar rv;
};
struct ValveReflection {
    double incident_floor_pa;
    std::vector<ValveSample> samples;
};
// Alastruey et al. (2009), Eqs. 26-29, with a real reference impedance.
ValveReflection valve_reflection(const Analysis& root, double reference_pa,
                                 double relative_floor=1e-8);
} // namespace eon::wave
