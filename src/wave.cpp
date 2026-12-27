#include "signal.hpp"
#include "fft.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace eon::wave {
namespace {
constexpr double tau = 2 * std::numbers::pi;
void positive(double x) {
    if (!std::isfinite(x) || x <= 0)
        throw std::invalid_argument("expected finite positive physical parameter");
}
void floor_check(double x) {
    if (!(x >= 1e-13 && x < 1))
        throw std::invalid_argument("relative floor must be in [1e-13,1)");
}

} // namespace

Series detail::prepare(std::span<const double> x, bool smooth) {
    Series out(x.begin(), x.end());
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (!std::isfinite(x[i])) throw std::invalid_argument("nonfinite signal");
        if (smooth)
            out[i] = .25*x[i ? i-1 : x.size()-1] + .5*x[i] + .25*x[(i+1)%x.size()];
    }
    return out;
}

namespace {
double norm_inf(std::span<const double> x) {
    double m = 0;
    for (double v : x) m = std::max(m, std::abs(v));
    return m;
}

double amplitude(const Series& x) {
    auto [lo, hi] = std::minmax_element(x.begin(), x.end());
    return *hi - *lo;
}

// Exact RC step for a linear ramp. Evaluate 1-(1-exp(-h))/h by
// series at small h to retain the slope contribution.
double advance(const Reservoir& r, double last, double q0, double q1, double dt) {
    double h = dt/(r.resistance*r.compliance);
    double b = -std::expm1(-h);
    double a = h < 1e-4 ? h*(.5-h*(1./6-h/24)) : 1-b/h;
    return last + b*(r.asymptote_pa-last) + r.resistance*(b*q0+a*(q1-q0));
}

// Remove DC before nonzero bins. A constant pressure offset must not
// leak into weak harmonics or the reflected wave.
void spectrum(Analysis& out, const Series& p, const Series& q, const Settings& cfg) {
    const std::size_t n = p.size();
    const auto kmax = std::min<std::size_t>(cfg.harmonics, (n-1)/2);
    const double pscale = norm_inf(p), qscale = norm_inf(q);
    const double amplitude_q = amplitude(q);
    const double scale = std::max(amplitude(p), out.z*amplitude(q));
    const double noise = 1e-13*(pscale + out.z*qscale);
    std::vector<Complex> pressure,flow;
    if (kmax>=detail::fft_band) {
        const detail::Transform plan(n);
        pressure=plan.coefficients(p,kmax);
        flow=plan.coefficients(q,kmax);
    }
    for (std::size_t k = 0; k <= kmax; ++k) {
        Bin b{};
        b.hz = k/(out.dt*n);
        if (cfg.timing_bound_s) b.timing_phase_bound_rad = tau*b.hz * *cfg.timing_bound_s;
        if (!pressure.empty()) {
            b.p=pressure[k];
            b.q=flow[k];
        } else for (std::size_t j = 0; j < n; ++j) {
            const auto w = std::polar(1./n, -tau*k*j/n);
            b.p += (k ? p[j]-p.front() : p[j])*w;
            b.q += (k ? q[j]-q.front() : q[j])*w;
        }
        if (std::abs(b.q) > std::max(1e-13*qscale,cfg.relative_floor*(k ? amplitude_q : qscale)))
            b.zin = std::abs(b.p)<=1e-13*pscale ? Complex{} : b.p/b.q;
        if (k) {
            b.pf = .5*(b.p+out.z*b.q);
            b.pb = .5*(b.p-out.z*b.q);
            if (std::abs(b.pf) > std::max(noise,cfg.relative_floor*scale))
                b.reflection = std::abs(b.pb)<=noise ? Complex{} : b.pb/b.pf;
        }
        out.bins.push_back(b);
    }
}
} // namespace

double Vessel::impedance(double rho) const {
    positive(area_m2);
    positive(speed_m_s);
    positive(rho);
    if (speed_source.find_first_not_of(" \t\r\n") == std::string::npos)
        throw std::invalid_argument("missing wave speed source");
    const double z = rho*speed_m_s/area_m2;
    positive(z);
    return z;
}

Analysis analyze(std::span<const double> time, std::span<const double> pressure,
                 std::span<const double> flow, const Vessel& vessel,
                 const Settings& cfg, std::optional<Reservoir> rc) {
    const auto n = time.size();
    if (n < 3 || pressure.size()!=n || flow.size()!=n)
        throw std::invalid_argument("need at least three simultaneous P,Q samples");
    floor_check(cfg.relative_floor);
    if (cfg.timing_bound_s && (!std::isfinite(*cfg.timing_bound_s) || *cfg.timing_bound_s<0))
        throw std::invalid_argument("invalid relative timing bound");
    if (rc) {
        positive(rc->resistance);
        positive(rc->compliance);
        positive(rc->resistance*rc->compliance);
        if (!std::isfinite(rc->initial_pa) || !std::isfinite(rc->asymptote_pa))
            throw std::invalid_argument("invalid reservoir pressure");
    }
    Analysis out{};
    out.start_s = time.front();
    const double z = out.z = vessel.impedance(cfg.rho);
    const double dt = out.dt = (time.back()-time.front())/(n-1);
    positive(dt);
    auto p = detail::prepare(pressure, cfg.smooth), q = detail::prepare(flow, cfg.smooth);
    Series f(n), b(n);
    double forward = 0, backward = 0;
    double pr = rc ? rc->initial_pa : 0;
    out.samples.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        if (!std::isfinite(time[i]) || (i && std::abs(time[i]-time[i-1]-dt)>1e-6*dt))
            throw std::invalid_argument("time must increase uniformly, resample before analysis");
        Sample s{};
        s.p = p[i];
        s.q = q[i];
        s.pf = f[i] = .5*((p[i]-p[0])+z*(q[i]-q[0]));
        s.pb = b[i] = .5*((p[i]-p[0])-z*(q[i]-q[0]));
        s.qf = s.pf/z;
        s.qb = -s.pb/z;
        s.hydraulic = p[i]*q[i];
        if (i) {
            double dp = p[i]-p[i-1], dq = q[i]-q[i-1];
            s.dpf = .5*(dp+z*dq);
            s.dpb = .5*(dp-z*dq);
            s.wp = dp*dq;
            s.wpf = s.dpf*s.dpf/z;
            s.wpb = -s.dpb*s.dpb/z;
            double factor = 1/(vessel.area_m2*dt*dt);
            s.wi = s.wp*factor;
            s.wif = s.wpf*factor;
            s.wib = s.wpb*factor;
            forward += s.wpf;
            backward -= s.wpb;
            if (rc) pr = advance(*rc,pr,q[i-1],q[i],dt);
        }
        if (rc) {
            s.reservoir = pr;
            s.excess = s.p-pr;
        }
        if (!std::isfinite(s.wi+s.wif-s.wib) || !std::isfinite(s.hydraulic)
            || !std::isfinite(pr) || !std::isfinite(s.pf+s.pb))
            throw std::overflow_error("wave calculation overflow");
        out.samples.push_back(s);
    }
    if (amplitude(f)>1e-13*(norm_inf(p)+z*norm_inf(q))) {
        out.reflection_magnitude = amplitude(b)/amplitude(f);
        if (forward>0) out.reflected_power_ratio = backward/forward;
    }
    spectrum(out,p,q,cfg);
    return out;
}

std::vector<Transfer> transfer(const Analysis& up, const Analysis& down, double length,
                               double expected, double floor) {
    positive(length);
    positive(expected);
    floor_check(floor);
    if (up.start_s!=down.start_s || up.dt!=down.dt || up.samples.size()!=down.samples.size() ||
        up.bins.size()!=down.bins.size() || up.bins.empty())
        throw std::invalid_argument("transfer needs a shared sampling grid");
    auto threshold = [floor](const Analysis& a) {
        double peak = 0, noise = 0;
        for (const auto& s : a.samples) {
            peak = std::max(peak, std::abs(s.pf));
            noise = std::max(noise, std::abs(s.p)+a.z*std::abs(s.q));
        }
        return std::max(floor*peak,1e-13*noise);
    };
    double umin = threshold(up), dmin = threshold(down);
    std::vector<Transfer> result;
    for (std::size_t k=1; k<up.bins.size(); ++k) {
        const auto& u = up.bins[k];
        const auto& d = down.bins[k];
        Transfer t{};
        t.hz = u.hz;
        if (std::abs(u.pf)>umin && std::abs(d.pf)>dmin) {
            t.gain = d.pf/u.pf;
            t.attenuation_np_m = -std::log(std::abs(*t.gain))/length;
            const double omega = tau*t.hz;
            t.phase_residual_rad = std::remainder(std::arg(*t.gain)+omega*expected,tau);
            t.delay_s = expected - *t.phase_residual_rad/omega;
            if (*t.delay_s > 1e-12*up.dt) t.phase_speed_m_s = length / *t.delay_s;
        }
        result.push_back(t);
    }
    return result;
}
} // namespace eon::wave
