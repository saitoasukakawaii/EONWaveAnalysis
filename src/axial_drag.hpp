#pragma once
#include <eonwave/impedance.hpp>

namespace eon::wave::detail {
// Longitudinal impedance without s*rho/A. Keep the drag separate for
// cancellation-free evaluation of the propagation constant minus s/c.
Complex axial_drag(Complex s,double area,double rho,double mu,Friction friction,double profile);
}
