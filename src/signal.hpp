#pragma once
#include <eonwave/wave.hpp>

namespace eon::wave::detail {
Series prepare(std::span<const double> x, bool smooth);
std::optional<std::size_t> pulse_origin(std::span<const double> p);
struct QuadraticFit { Series value,quadratic; };
// Constant and quadratic coefficients about each sample on the cycle.
QuadraticFit periodic_quadratic(std::span<const double> x,double baseline,std::size_t half);
}
