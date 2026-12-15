#include <eonwave/stenosis.hpp>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace eon::wave {
StenosisLoss Stenosis::coefficients(double area,double rho) const {
    if (!(area>0 && rho>0 && length_m>0 && area_loss>=0 && area_loss<1 &&
          mu_pa_s>0 && kt>=0 && std::isfinite(area+rho+length_m+mu_pa_s+kt)))
        throw std::invalid_argument("invalid stenosis parameters");
    // Quasi-steady reduction using Jin & Alastruey (2021), Eqs. 2.6-2.7.
    // Cancel Re before evaluation. The signed extension is regular at Q=0.
    const double throat=area*(1-area_loss);
    const double a=8*std::numbers::pi*mu_pa_s*length_m/(throat*throat);
    const double b=.5*rho*kt*std::pow(area_loss/throat,2);
    if (!(a>0 && std::isfinite(a+b))) throw std::invalid_argument("invalid stenosis resistance");
    return {a,b};
}
double StenosisLoss::drop(double q) const {
    return q*(linear+quadratic*std::abs(q));
}
double StenosisLoss::slope(double q) const {
    return linear+2*quadratic*std::abs(q);
}
double StenosisLoss::flow(double head,double impedance) const {
    const double r=impedance+linear;
    if (!(impedance>0 && linear>=0 && quadratic>=0 && std::isfinite(r) &&
          std::isfinite(head) && std::isfinite(quadratic)))
        throw std::invalid_argument("invalid series impedance or driving pressure");
    if (!quadratic) return head/r;
    // Rationalized root of (Z+a)Q + b Q|Q| = head.
    return head/(.5*r+std::hypot(.5*r,std::sqrt(quadratic)*std::sqrt(std::abs(head))));
}
} // namespace eon::wave
