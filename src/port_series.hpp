#pragma once
#include <eonwave/periodic.hpp>
#include "fft.hpp"
#include <cmath>
#include <stdexcept>

namespace eon::wave::detail {
struct PortSpectrum {
    std::vector<Complex> p,q,a,total;
    PortSignals synthesize(const Transform& plan) const {
        auto field=[&](const std::vector<Complex>& coefficients,bool positive=false) {
            if (coefficients.empty()) return Series{};
            auto x=plan.reconstruct(coefficients);
            for (auto v:x)
                if (!std::isfinite(v) || (positive && v<=0))
                    throw std::domain_error("invalid endpoint signal or nonpositive area");
            return x;
        };
        return {field(p),field(q),field(a,true),field(total)};
    }
};
} // namespace eon::wave::detail
