#include <eonwave/separation.hpp>
#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace eon::wave {
namespace {
constexpr double pi=std::numbers::pi;
using C=Complex;

double finite(double x) {
    if (!std::isfinite(x)) throw std::overflow_error("load estimate outside numerical range");
    return x;
}
C finite(C z) {
    finite(std::abs(z));
    return z;
}

// Min |a + b exp(ix)| on the symmetric arc, including the point opposite a.
double minimum(C a,C b,double radius) {
    const double u=std::abs(a),v=std::abs(b);
    if (u==0 || v==0) return u+v;
    const auto theta=std::abs(std::remainder(std::arg(a)-std::arg(b),2*pi));
    const auto angle=std::max(0.,pi-theta-radius);
    return std::hypot(u-v,2*std::sqrt(u)*std::sqrt(v)*std::sin(.5*angle));
}

// For R=(a+bw)/(c+dw), w=exp(ix), each coordinate of
// R'(x)*|c+dw|^4 is a constant plus a single sinusoid. The denominator
// must already be separated from zero throughout the allowed arc.
void range(LoadEstimate& out,C a,C b,C c,C d,double radius) {
    out.min_resistance=out.max_resistance=out.impedance->real();
    out.min_reactance=out.max_reactance=out.impedance->imag();
    if (radius==0) return;
    auto sample=[&](double x) {
        const C w=std::polar(1.,x);
        const auto z=finite((a+b*w)/(c+d*w));
        *out.min_resistance=std::min(*out.min_resistance,z.real());
        *out.max_resistance=std::max(*out.max_resistance,z.real());
        *out.min_reactance=std::min(*out.min_reactance,z.imag());
        *out.max_reactance=std::max(*out.max_reactance,z.imag());
    };
    sample(radius);
    sample(-radius);
    const auto k=C{0.,1.}*(b*c-a*d);
    const C offset=k*std::conj(2.*c*d),cosine=k*std::conj(c*c+d*d);
    const C sine=C{0.,1.}*k*std::conj(c*c-d*d);
    // For either coordinate, u^2+v^2-mean^2 = |k|^2 (|c|^2-|d|^2)^2.
    // Avoid acos near +/-1, where distinct extrema can coalesce in
    // floating point even when the flow stays above its floor.
    const double xabs=std::abs(c),yabs=std::abs(d);
    const double root=std::abs(k)*std::abs(xabs-yabs)*(xabs+yabs);
    auto extrema=[&](double mean,double u,double v) {
        if (!u && !v) return;
        const double alpha=std::atan2(v,u);
        const double delta=std::atan2(root,-mean);
        for (auto x:{alpha-delta,alpha+delta}) {
            x=std::remainder(x,2*pi);
            if (std::abs(x)<radius) sample(x);
        }
    };
    extrema(offset.real(),cosine.real(),sine.real());
    extrema(offset.imag(),cosine.imag(),sine.imag());
}
} // namespace

LoadEstimate estimate_load(const WaveMode& mode,double length,double reference) {
    const auto z=mode.propagation.zc,k=mode.propagation.gamma;
    const double af=std::abs(mode.pf),ab=std::abs(mode.pb),eta=mode.forward_floor_pa;
    const auto phase=mode.timing_phase_bound_rad;
    if (!(length>=0 && std::isfinite(length) && reference>0 && std::isfinite(reference) &&
          mode.hz>0 && std::isfinite(mode.hz) && eta>=0 && std::isfinite(eta) &&
          k.real()>=0 && k.imag()>0 && z.real()>0 && std::isfinite(std::abs(k)) &&
          std::isfinite(std::abs(z)) && std::isfinite(af) && std::isfinite(ab)) ||
          (phase && !(*phase>=0 && std::isfinite(*phase))))
        throw std::invalid_argument("invalid load plane, reference or harmonic");

    // Multiply both load waves by exp(-gamma*length). Never exponentiate
    // positive attenuation, even for a numerically opaque segment.
    LoadEstimate out{};
    out.hz=mode.hz;
    out.distance_m=length;
    const double decay=std::exp(-2.*(k.real()*length));
    out.round_trip_magnitude=decay;
    out.scaled_forward_pa=decay*af;
    out.forward_floor_pa=eta;
    out.flow_floor_pa=finite((1.+decay)*eta);
    const auto e=decay?std::polar(decay,finite(-2.*(k.imag()*length))):C{};
    const auto f=e*mode.pf,b=mode.pb;
    out.scaled_flow_pa=finite(std::abs(f-b));
    if (!(out.scaled_forward_pa>eta)) return out;
    out.reflection=finite(b/f);
    if (out.scaled_flow_pa>out.flow_floor_pa)
        out.impedance=finite(z*((f+b)/(f-b)));

    // Use the real-reference ratio directly, including a closed load
    // (zero flow), for which impedance is undefined but this ratio is 1.
    const double scale=std::max(af,ab),unit=std::max(reference,std::abs(z));
    const auto plus=z/unit+reference/unit,minus=z/unit-reference/unit;
    const auto denominator=plus*(f/scale)+minus*(b/scale);
    if (std::abs(denominator)>(std::abs(plus)*decay+std::abs(minus))*(eta/scale))
        out.reference_reflection=finite((minus*(f/scale)+plus*(b/scale))/denominator);
    if (!phase) return out;
    const double radius=std::min(*phase,pi);
    const auto p=.5*(mode.pf/scale+mode.pb/scale),v=.5*(mode.pf/scale-mode.pb/scale);
    if (decay*minimum(p,v,radius)<=eta/scale) return out;
    if (mode.min_reflection && mode.max_reflection) {
        out.min_reflection=finite(*mode.min_reflection/decay);
        out.max_reflection=finite(*mode.max_reflection/decay);
    }
    const auto c=(e-1.)*p,d=(e+1.)*v;
    if (out.impedance && minimum(c,d,radius)>out.flow_floor_pa/scale)
        range(out,finite(z*((e+1.)*p)),finite(z*((e-1.)*v)),c,d,radius);
    return out;
}
} // namespace eon::wave
