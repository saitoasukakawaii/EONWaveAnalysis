#pragma once
#include <string>

namespace eon::wave {
// Memoryless series loss, SI. Normal area at both ports. The length sets
// the viscous loss only and does not add a second propagation delay.
struct StenosisLoss {
    double linear{},quadratic{};
    double drop(double q) const;
    double slope(double q) const;
    double flow(double head,double impedance) const;
};
struct Stenosis {
    std::string id;
    double length_m,area_loss,mu_pa_s=.004,kt=1.52;
    StenosisLoss coefficients(double area_m2,double rho) const;
};
struct StenosisSample {
    double upstream_pa,downstream_pa,q_m3_s,drop_pa,power_w,slope,reflection;
};
} // namespace eon::wave
