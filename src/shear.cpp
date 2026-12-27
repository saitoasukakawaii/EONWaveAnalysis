#include <eonwave/shear.hpp>
#include <eonwave/impedance.hpp>
#include "fft.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace eon::wave {
namespace {
constexpr double pi=std::numbers::pi;

ShearSummary summarize(const Series& tau) {
    ShearSummary out{};
    out.min_pa=out.max_pa=tau.front();
    for (double value:tau) {
        if (!std::isfinite(value)) throw std::overflow_error("nonfinite wall shear");
        out.min_pa=std::min(out.min_pa,value);
        out.max_pa=std::max(out.max_pa,value);
        out.mean_pa+=value/tau.size();
        out.tawss_pa+=std::abs(value)/tau.size();
    }
    if (out.tawss_pa>0)
        out.osi=.5*(1-std::min(1.,std::abs(out.mean_pa)/out.tawss_pa));
    return out;
}
} // namespace

ShearBeat wall_shear(std::span<const double> u,double dt,double a0,double rho,double mu,
                     unsigned harmonics,std::span<const double> area) {
    const auto n=u.size();
    const auto period=n*dt;
    if (n<3 || (!area.empty() && area.size()!=n) ||
        !(period>0 && a0>0 && rho>0 && mu>0 && std::isfinite(period+a0+rho+mu)))
        throw std::invalid_argument("wall shear needs aligned samples and positive dt, area, rho and viscosity");
    ShearBeat out{};
    out.harmonics=std::min<std::size_t>(harmonics,(n-1)/2);
    out.radius_m.resize(n);
    out.velocity.resize(n);
    out.womersley_pa.resize(n);
    out.poiseuille_pa.resize(n);
    const double r0=std::sqrt(a0/pi);
    double scale=0;
    const bool wide=out.harmonics>=detail::fft_band;
    std::vector<Complex> roots(wide?0:n);
    for (std::size_t j=0;j<n;++j) {
        const double a=area.empty()?a0:area[j];
        if (!(a>0 && std::isfinite(a) && std::isfinite(u[j])))
            throw std::invalid_argument("invalid area or velocity in shear beat");
        out.radius_m[j]=std::sqrt(a/pi);
        scale=std::max(scale,std::abs(u[j]));
        if (!wide) roots[j]=std::polar(1.,2*pi*j/n);
    }
    if (wide && scale>0) {
        const detail::Transform plan(n);
        for (std::size_t j=0;j<n;++j) out.velocity[j]=u[j]/scale;
        auto band=plan.coefficients(out.velocity,out.harmonics);
        std::vector<Complex> shear(band.size());
        for (std::size_t k=0;k<band.size();++k) {
            if (std::abs(band[k])<=1.e-13) band[k]=0.;
            else shear[k]=band[k]*womersley_shear_gain({0,2*pi*k/period},a0,rho,mu);
        }
        out.velocity=plan.reconstruct(band);
        out.womersley_pa=plan.reconstruct(shear);
    }
    // Project once. Both models see the same band, including the mean.
    // Use integer phase indices to avoid large-angle errors at high orders.
    for (std::size_t k=0;!wide && scale>0 && k<=out.harmonics;++k) {
        Complex coefficient{};
        for (std::size_t j=0;j<n;++j)
            coefficient+=(u[j]/scale)*std::conj(roots[(j*k)%n]);
        coefficient/=double(n);
        if (std::abs(coefficient)<=1.e-13) continue;
        coefficient*=k?2.:1.;
        const auto shear=coefficient*womersley_shear_gain({0,2*pi*k/period},a0,rho,mu);
        for (std::size_t j=0;j<n;++j) {
            const auto phase=roots[(j*k)%n];
            out.velocity[j]+=std::real(coefficient*phase);
            out.womersley_pa[j]+=std::real(shear*phase);
        }
    }
    double error=0,energy=0;
    for (std::size_t j=0;j<n;++j) {
        if (scale>0) {
            const double value=u[j]/scale,delta=value-out.velocity[j];
            error+=delta*delta;
            energy+=value*value;
        }
        out.velocity[j]*=scale;
        out.womersley_pa[j]*=scale*(r0/out.radius_m[j]);
        out.poiseuille_pa[j]=4*mu*out.velocity[j]/out.radius_m[j];
    }
    if (energy>0) out.velocity_relative_l2_error=std::sqrt(error/energy);
    out.womersley=summarize(out.womersley_pa);
    out.poiseuille=summarize(out.poiseuille_pa);
    return out;
}
} // namespace eon::wave
