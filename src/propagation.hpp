#pragma once
#include <eonwave/periodic.hpp>
#include <cmath>
#include <stdexcept>

namespace eon::wave::detail {
// Positive harmonics, exp(i omega t - gamma x). Use the same branch
// and wall compliance for forward simulation and local separation.
inline Propagation harmonic_propagation(Complex jw,double compliance,double tau,Complex series) {
    const auto shunt=jw*compliance/(1.+jw*tau);
    const auto k=std::sqrt(series*shunt);
    const auto z=k/shunt;
    if (!(k.real()>=0 && k.imag()>0 && z.real()>0) || !std::isfinite(std::abs(k)) ||
        !std::isfinite(std::abs(z)) || !std::isfinite(std::abs(shunt)))
        throw std::overflow_error("invalid harmonic propagation");
    return {k,z,tau};
}
} // namespace eon::wave::detail
