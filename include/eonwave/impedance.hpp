#pragma once
#include <eonwave/wave.hpp>

namespace eon::wave {
struct RCR {
    std::string id;
    double proximal, distal, compliance;
    Complex impedance(double hz) const;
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
