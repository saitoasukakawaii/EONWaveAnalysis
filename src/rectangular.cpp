#include <eonwave/impedance.hpp>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace eon::wave {
namespace {
constexpr auto pi=std::numbers::pi;

// Mean velocity divided by the forcing for a unit half-gap. The
// continued fraction avoids subtracting almost equal numbers near DC.
Complex slot(Complex x) {
    if (std::abs(x)<=1.) {
        Complex tail{};
        for (int k=12;k>=2;--k) tail=x/(2.*k+1.+tail);
        return 1./(3.+tail+x);
    }
    const auto z=std::sqrt(x);
    return (1.-(z.real()>20.?Complex{1.}:std::tanh(z))/z)/x;
}

// Midpoint Euler-Maclaurin tail of 1/(p^2 (p^2+x)^(3/2)) for
// p=(n+1/2) pi, n >= N. Here tanh(aspect * sqrt(p^2+x)) rounds
// to 1. The integral from P=N*pi is 1/(P^4 r (1+r)^2).
constexpr int N=24;
Complex tail_sum(Complex x) {
    constexpr double p=pi*N;
    const auto r=std::sqrt(1.+x/(p*p)), w=1./(r*r);
    // B_{2k}(1/2)/(2k). Expand the integrand at P(1+t) relative
    // to its value at P. b = (1+2wt+wt^2)^(-3/2), a=b/(1+t)^2.
    constexpr std::array<double,4> coeff={-1./24,7./960,-31./8064,127./30720};
    Complex a=1.,a_prev{},b=1.,b_prev{},sum{};
    double scale=1.;
    for (int j=1;j<=7;++j) {
        const auto next=-w*((2.*j+1)*b+(j+1.)*b_prev)/double(j);
        b_prev=b;
        b=next;
        const auto term=b-2.*a-a_prev;
        a_prev=a;
        a=term;
        if (j%2) {
            scale/=N*N;
            sum+=coeff[j/2]*scale*a;
        }
    }
    return (1./((1.+r)*(1.+r))-sum*w)/r/(pi*p*p*p*p);
}
} // namespace

Complex rectangular_impedance(Complex s,double area,double aspect,double rho,double mu) {
    if (!(s.real()>=0 && area>0 && aspect>=1 && rho>0 && mu>=0 &&
          std::isfinite(std::abs(s)) && std::isfinite(area+aspect+rho+mu)))
        throw std::invalid_argument("invalid frequency, rectangular aspect ratio, area or fluid");
    const auto valid=[](Complex z) {
        if (!std::isfinite(std::abs(z))) throw std::overflow_error("non-finite rectangular impedance");
        return z;
    };
    if (!mu) return valid(s*(rho/area));
    // 2a by 2b, b/a=aspect. Expand the constant forcing in even
    // Dirichlet modes across the short side and solve each transverse
    // ODE. Sum its infinite-slot contribution in closed form.
    const double a2=.25*area/aspect;
    const auto x=valid(s*(rho*a2/mu));
    auto correction=tail_sum(x);
    for (int n=N-1;n>=0;--n) {
        const double p=pi*(n+.5);
        const auto z=std::sqrt(p*p+x);
        const auto t=z.real()*aspect>20.?Complex{1.}:std::tanh(aspect*z);
        correction+=t/(p*p)/z/z/z;
    }
    return valid((mu/a2/area)/(slot(x)-(2./aspect)*correction));
}
} // namespace eon::wave
