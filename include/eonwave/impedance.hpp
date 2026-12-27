#pragma once
#include <eonwave/wave.hpp>

namespace eon::wave {
enum class Friction { fixed_profile, womersley };

// Signed fluid-on-wall shear / cross-section mean velocity (Pa s/m).
// Circular Newtonian tube at the supplied reference area. Re(s) >= 0.
Complex womersley_shear_gain(Complex s, double area_m2, double rho, double viscosity);

// Axial pressure drop per length divided by flow (Pa s/m^4), including
// inertia. Use s = i*2*pi*Hz for harmonics, Re(s) >= 0 for Laplace data.
// Only fixed_profile uses the velocity profile exponent.
Complex longitudinal_impedance(Complex s, double area_m2, double rho, double viscosity,
                               Friction friction, double profile=9);

// Fully developed rectangular duct, same units and Laplace convention.
// Aspect ratio is the longer side divided by the shorter side, >= 1.
Complex rectangular_impedance(Complex s,double area_m2,double aspect_ratio,double rho,double viscosity);

struct RCR {
    std::string id;
    double proximal, distal, compliance;
    Complex impedance(double hz) const;
    Complex impedance_at(Complex s) const; // Laplace variable, Re(s) >= 0
};

// All station quantities are evaluated at the distal end of the incoming
// segment. Pressure gains are normalized to incident pressure at the root.
struct NetworkResponse {
    Complex impedance, reflection, pressure_gain;
    Complex first_return; // this site's single reflection, transported to root
    Complex sensitivity;  // derivative of root reflection w.r.t. local effective reflection
};

struct NetworkBin {
    double hz;
    std::vector<NetworkResponse> stations;
    Complex first_sum, higher_orders;
};

// Each leaf needs exactly one positive resistor or RCR. Interior nodes
// enforce pressure continuity and flow balance. Input order is preserved.
std::vector<NetworkBin> network_spectrum(std::span<const Station> tree,
                                         std::span<const double> frequencies,
                                         std::span<const RCR> loads={},
                                         double rho=1060);
} // namespace eon::wave
