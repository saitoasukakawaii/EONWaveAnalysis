#include <eonwave/nonlinear.hpp>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace eon::wave {
namespace {
struct Intensity {
    double f{}, b{};
    void add(double dp, double du, double z) {
        f+=std::pow(.5*(dp+z*du),2)/z;
        b+=std::pow(.5*(dp-z*du),2)/z;
    }
    Scalar ratio() const {
        if (!std::isfinite(f+b)) throw std::overflow_error("wave intensity sum overflow");
        if (f<=1e-13*(f+b)) return {};
        return b/f;
    }
};
}

ElasticBeat separate_elastic(const Beat& beat, std::span<const double> area,
                             const Vessel& ref, double rho) {
    const auto& p=beat.pressure;
    const auto n=p.size();
    if (n<16 || area.size()!=n || beat.waves.size()!=n ||
        !(beat.dt>0 && std::isfinite(beat.dt*n)))
        throw std::invalid_argument("elastic separation requires a paired P-U-A beat");
    ref.impedance(rho);
    const double c0=ref.speed_m_s, a0=ref.area_m2;
    const double stiffness=2*rho*c0*c0;
    if (!(stiffness>0 && std::isfinite(stiffness))) throw std::invalid_argument("invalid stiffness");
    ElasticBeat out;
    out.dt=beat.dt;
    out.samples.resize(n);
    out.waves.reserve(n);
    for (std::size_t i=0;i<n;++i) {
        auto& s=out.samples[i];
        const double u=beat.waves[i].u;
        if (!(std::isfinite(p[i]) && std::isfinite(u) && area[i]>0 && std::isfinite(area[i])))
            throw std::invalid_argument("invalid pressure, velocity or instantaneous area");
        // Willemet & Alastruey (2015), Eqs. 2 and 4.
        s.area=area[i];
        s.c=c0*std::sqrt(std::sqrt(s.area/a0));
        if (!std::isfinite(s.c) || !(std::abs(u)<s.c))
            throw std::invalid_argument("elastic separation needs subcritical flow at every sample");
        s.wall_error_pa=(p[i]-p[0])-stiffness*(std::sqrt(area[i]/a0)-std::sqrt(area[0]/a0));
        if (!std::isfinite(s.wall_error_pa)) throw std::overflow_error("wall pressure overflow");
        if (!i || s.c<out.min_c) out.min_c=s.c;
        out.max_c=std::max(out.max_c,s.c);
        out.max_mach=std::max(out.max_mach,std::abs(u)/s.c);
        out.max_wall_error_pa=std::max(out.max_wall_error_pa,std::abs(s.wall_error_pa));
    }

    Intensity variable,fixed;
    for (std::size_t i=0;i<n;++i) {
        const auto j=i?i-1:n-1;
        const auto& prev=out.samples[j];
        auto& s=out.samples[i];
        const double u=beat.waves[i].u, u0=beat.waves[j].u;
        const double dp=p[i]-p[j], du=u-u0;
        // P-P0 = 2 rho (c^2-c0^2), hence dP/(rho*c_bar) = 4 dc exactly.
        s.interval_c=std::midpoint(prev.c,s.c);
        const double z=rho*s.interval_c;
        const double pf=.5*(dp+z*du),pb=.5*(dp-z*du);
        s.du_forward=pf/z;
        s.du_backward=-pb/z;
        out.waves.push_back({u,pf,pb,dp*du,pf*s.du_forward,pb*s.du_backward});
        variable.add(dp,du,z);
        fixed.add(dp,du,rho*c0);

        // Secant dA/dP, rationalized for equal areas. Split dA independently
        // of measured dP to preserve the discrete product rule for Q = AU.
        const double compliance=a0*(std::sqrt(area[i]/a0)+std::sqrt(area[j]/a0))/stiffness;
        const double da=area[i]-area[j], abar=std::midpoint(area[i],area[j]);
        const double ubar=std::midpoint(u,u0);
        s.dq_forward=abar*s.du_forward+ubar*.5*(da+compliance*z*du);
        s.dq_backward=abar*s.du_backward+ubar*.5*(da-compliance*z*du);
        if (i) {
            s.pf=prev.pf+pf; s.pb=prev.pb+pb;
            s.uf=prev.uf+s.du_forward; s.ub=prev.ub+s.du_backward;
            s.qf=prev.qf+s.dq_forward; s.qb=prev.qb+s.dq_backward;
        }
        out.pf_cycle_pa+=pf;
        for (double x:{s.du_forward,s.du_backward,s.dq_forward,s.dq_backward,
                       s.pf,s.pb,s.uf,s.ub,s.qf,s.qb,out.pf_cycle_pa,out.waves.back().intensity})
            if (!std::isfinite(x)) throw std::overflow_error("elastic separation overflow");
    }
    out.wi_ratio=variable.ratio();
    out.fixed_wi_ratio=fixed.ratio();
    return out;
}
} // namespace eon::wave
