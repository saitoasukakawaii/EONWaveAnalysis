#pragma once
#include <eonwave/graph.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace eon::wave::detail {
struct Symbol {
    Complex s;
    double weight; // number of represented DFT bins
};
inline Symbol continuous(double hz) {
    return {{0,2*std::numbers::pi*hz},hz>0?2.:1.};
}
GraphResponse graph_with_drops(const Graph&,Symbol,std::span<const Complex> injection,
                               double reference_impedance,std::span<const Complex> series_pa,
                               std::span<const std::size_t> ports={},std::span<Complex> transfer={});

// Small dense reference solve with row equilibration, partial pivoting and
// an independently computed normwise backward error for each right-hand
// side. Series pressure sources all use the same coefficient matrix.
template<class T>
std::vector<std::vector<T>> dense_solve_many(const std::vector<std::vector<T>>& a,
        const std::vector<std::vector<T>>& rhs,double& residual) {
    constexpr double eps=std::numeric_limits<double>::epsilon();
    auto checked=[](T value) {
        if (!std::isfinite(std::abs(value))) throw std::overflow_error("non-finite graph system");
        return value;
    };
    auto m = a;
    auto solutions = rhs;
    const auto n = a.size();
    for (std::size_t i=0; i<n; ++i) {
        double scale = 0;
        for (const auto value : m[i]) scale = std::max(scale, std::abs(checked(value)));
        if (!(scale>0)) throw std::invalid_argument("unconstrained graph node");
        for (auto& value : m[i]) value /= scale;
        for (auto& x:solutions) x[i] /= scale;
    }
    for (std::size_t k=0; k<n; ++k) {
        auto p = k;
        for (auto i=k+1; i<n; ++i)
            if (std::abs(m[i][k]) > std::abs(m[p][k])) p = i;
        if (std::abs(m[p][k]) <= 32*eps*n) throw std::domain_error("singular or poorly scaled graph");
        std::swap(m[k],m[p]);
        for (auto& x:solutions) std::swap(x[k],x[p]);
        for (auto i=k+1; i<n; ++i) {
            if (m[i][k] == T{}) continue;
            const auto t = m[i][k]/m[k][k];
            for (auto j=k+1; j<n; ++j) m[i][j] -= t*m[k][j];
            for (auto& x:solutions) x[i] -= t*x[k];
        }
    }
    residual=0;
    for (std::size_t k=0;k<solutions.size();++k) {
        auto& x=solutions[k];
        const auto& b=rhs[k];
        for (auto i=n; i-- > 0;) {
            for (auto j=i+1; j<n; ++j) x[i] -= m[i][j]*x[j];
            x[i] = checked(x[i]/m[i][i]);
        }
        double r = 0, scale = 0;
        for (std::size_t i=0; i<n; ++i) {
            auto error = -b[i];
            double magnitude = std::abs(b[i]);
            for (std::size_t j=0; j<n; ++j) {
                if (a[i][j]==T{}) continue;
                const auto term = a[i][j]*x[j];
                error += term;
                magnitude += std::abs(term);
            }
            scale = std::max(scale,magnitude);
            r = std::max(r,std::abs(checked(error)));
        }
        const double error = scale == 0 ? 0 : r/scale;
        if (!std::isfinite(scale) || !(error <= 64*eps*n))
            throw std::runtime_error("large graph solve residual");
        residual=std::max(residual,error);
    }
    return solutions;
}
template<class T>
std::vector<T> dense_solve(const std::vector<std::vector<T>>& a,const std::vector<T>& b,double& residual) {
    auto solutions=dense_solve_many<T>(a,{b},residual);
    return std::move(solutions.front());
}
} // namespace eon::wave::detail
