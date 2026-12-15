#include <eonwave/valve.hpp>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace eon::wave {
ValveReflection valve_reflection(const Analysis& root,double reference_pa,double relative_floor) {
    if (root.samples.empty() || !std::isfinite(reference_pa) || !(root.z>0) ||
        !std::isfinite(root.z) || !(relative_floor>=1e-13 && relative_floor<1))
        throw std::invalid_argument("invalid valve signal, impedance, pressure datum or floor");
    ValveReflection out{};
    out.samples.reserve(root.samples.size());
    double peak=0, scale=0;
    for (const auto& s:root.samples) {
        const double p=s.p-reference_pa, zq=root.z*s.q;
        const double pf=.5*p+.5*zq, pb=.5*p-.5*zq;
        if (!std::isfinite(pf/root.z) || !std::isfinite(pb/root.z))
            throw std::overflow_error("invalid valve characteristic");
        out.samples.push_back({pf,pb,pf/root.z,-pb/root.z,{}});
        peak=std::max(peak,std::abs(pb));
        scale=std::max({scale,std::abs(s.p),std::abs(reference_pa),std::abs(zq)});
    }
    // Avoid creating a reflected wave from cancellation noise when P ~ ZQ.
    out.incident_floor_pa=std::max(relative_floor*peak,1.e-13*scale);
    for (auto& x:out.samples)
        if (std::abs(x.pb)>out.incident_floor_pa) x.rv=x.pf/x.pb;
    return out;
}
} // namespace eon::wave
