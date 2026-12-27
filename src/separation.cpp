#include <eonwave/separation.hpp>
#include "fft.hpp"
#include "propagation.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <queue>
#include <stdexcept>

namespace eon::wave {
namespace {
using Spectrum=std::vector<Complex>;
constexpr double pi=std::numbers::pi;

double checked(double x) {
    if (!std::isfinite(x)) throw std::overflow_error("wave separation outside numerical range");
    return x;
}

struct Sum {
    double high{},low{};
    void add(double v) {
        const double next=high+v;
        low+=std::abs(high)>=std::abs(v)?(high-next)+v:(v-next)+high;
        high=next;
    }
    double value() const { return checked(high+low); }
};

// The modulus of (P-ZQ)/(P+ZQ) increases with the absolute wrapped
// phase difference on [0,pi]. The denominator is smallest at the
// upper endpoint. Use half angles to retain weak reflections.
void timing(WaveMode& m,Complex pressure,Complex scaled_flow,double width) {
    if (!(width>=0 && std::isfinite(width))) throw std::invalid_argument("invalid phase uncertainty");
    if (!m.reflection) return;
    const double mag=std::abs(*m.reflection);
    const double a=std::abs(pressure),b=std::abs(scaled_flow);
    if (!width || !a || !b) {
        m.min_reflection=m.max_reflection=mag;
        return;
    }
    const double theta=std::abs(std::remainder(std::arg(pressure)-std::arg(scaled_flow),2*pi));
    const double lo=std::max(0.,theta-width),hi=std::min(pi,theta+width);
    const double delta=.5*std::abs(a-b),common=std::sqrt(a)*std::sqrt(b);
    auto forward=[&](double x) {return std::hypot(delta,common*std::sin(.5*(pi-x)));};
    auto backward=[&](double x) {return std::hypot(delta,common*std::sin(.5*x));};
    if (!(forward(hi)>m.forward_floor_pa)) return;
    m.min_reflection=std::min(mag,checked(backward(lo)/forward(lo)));
    m.max_reflection=std::max(mag,checked(backward(hi)/forward(hi)));
}

struct Range {
    double lo{},hi{};
    explicit Range(double v):lo(v),hi(v) {}
    void add(double v) {
        if (!std::isfinite(v)) throw std::invalid_argument("invalid wave sample");
        lo=std::min(lo,v);
        hi=std::max(hi,v);
    }
    double peak() const { return std::max(std::abs(lo),std::abs(hi)); }
    double span() const { return hi-lo; }
};

// At common shift x=2*pi*dt/T, F^2+B^2=S=sum(|P|^2+|ZQ|^2)
// is constant, so two minima also give the maxima. Bound the error
// of linear interpolation on every interval by max|f''|*width^2/8.
// Refine the smallest lower bound first. On very wide bands report
// the remaining uncertainty rather than silently trusting a grid.
WaveClockRange clock_range(const Analysis& record,const DispersiveWaves& waves,double radius) {
    const double f=waves.pf_rms_pa,b=waves.pb_rms_pa,scale=checked(std::hypot(f,b));
    if (!radius || !scale) return {f,f,b,b,0.};
    radius=std::min(radius,pi);
    struct Term { Complex p,zq; double h; };
    std::vector<Term> terms;
    Sum curvature;
    for (std::size_t h=1;h<record.bins.size();++h) {
        const auto& v=record.bins[h];
        const Complex p=v.p/scale,zq=(waves.modes[h-1].propagation.zc*v.q)/scale;
        terms.push_back({p,zq,double(h)});
        curvature.add(std::abs(p)*std::abs(zq)*h*h);
    }
    const double bound=curvature.value()/8;
    if (!bound) return {f,f,b,b,0.};
    struct Span {
        double lo,hi,left,right,lower;
        bool operator<(const Span& other) const { return lower>other.lower; }
    };
    const auto budget=std::min<std::size_t>(8192,4000000/terms.size());
    double gap=0.;
    auto minimum=[&](double sign,double initial) {
        std::priority_queue<Span> heap;
        double best=initial;
        auto value=[&](double x) {
            Sum s;
            for (const auto& t:terms)
                s.add(.5*std::norm(t.p+sign*t.zq*std::polar(1.,t.h*x)));
            const auto v=s.value();
            best=std::min(best,v);
            return v;
        };
        auto push=[&](double lo,double hi,double left,double right) {
            const auto lower=std::min(left,right)-bound*(hi-lo)*(hi-lo);
            heap.push({lo,hi,left,right,lower});
        };
        push(-radius,0.,value(-radius),initial);
        push(0.,radius,initial,value(radius));
        for (std::size_t i=0;i<budget && best-std::max(0.,heap.top().lower)>1.e-12;++i) {
            const auto interval=heap.top();
            heap.pop();
            const double mid=.5*(interval.lo+interval.hi),sample=value(mid);
            push(interval.lo,mid,interval.left,sample);
            push(mid,interval.hi,sample,interval.right);
        }
        constexpr auto pad=64*std::numeric_limits<double>::epsilon();
        const double lower=std::clamp(std::min(best,heap.top().lower)-pad,0.,1.);
        gap=std::max(gap,best-lower);
        return lower;
    };
    const double low_f=minimum(1.,(f/scale)*(f/scale)),low_b=minimum(-1.,(b/scale)*(b/scale));
    return {std::min(f,scale*std::sqrt(low_f)),std::max(f,scale*std::sqrt(1.-low_b)),
            std::min(b,scale*std::sqrt(low_b)),std::max(b,scale*std::sqrt(1.-low_f)),gap};
}
} // namespace

DispersiveWaves separate_dispersive(const Analysis& record,const Station& site,
                                    const LinearModel& model,double relative_floor) {
    const auto n=record.samples.size(),count=record.bins.size();
    const double period=n*record.dt;
    const auto& vessel=site.vessel;
    const auto z0=vessel.impedance(model.rho);
    auto wall=model.wall_overrides_s.find(site.id);
    const auto tau=wall==model.wall_overrides_s.end()?model.wall_time_s:wall->second;
    if (n<3 || count<2 || count-1>(n-1)/2 || !(period>0 && std::isfinite(period)) ||
        !(relative_floor>=1.e-13 && relative_floor<1.) ||
        !(std::abs(record.z-z0)<=1.e-12*z0) || !(tau>=0 && std::isfinite(tau)) ||
        !(model.wall_time_s>=0 && std::isfinite(model.wall_time_s)) ||
        !(model.profile>=0 && std::isfinite(model.profile)))
        throw std::invalid_argument("invalid wave record, impedance, wall time or relative floor");

    const auto& dc=record.bins.front();
    const auto phase=record.bins[1].timing_phase_bound_rad;
    if (dc.hz!=0 || dc.p.imag()!=0 || dc.q.imag()!=0)
        throw std::invalid_argument("expected real DC pressure and flow");
    DispersiveWaves result{};
    result.mean_pa=checked(dc.p.real());
    result.mean_m3_s=checked(dc.q.real());
    result.modes.reserve(count-1);
    Range pressure(record.samples[0].p),flow(record.samples[0].q);
    for (const auto& s:record.samples) {
        pressure.add(s.p);
        flow.add(s.q);
    }
    const auto ca=1/((model.rho/vessel.area_m2)*vessel.speed_m_s*vessel.speed_m_s);
    Spectrum pf(count),pb(count),qf(count),qb(count);
    Sum forward,backward,cross,net;
    const auto power=[](Complex p,Complex q) {return checked(2.*(p*std::conj(q)).real());};
    auto rms=[](double& value,Complex mode) {
        value=checked(std::hypot(value,std::numbers::sqrt2*std::abs(mode)));
    };
    for (std::size_t h=1;h<count;++h) {
        const auto& v=record.bins[h];
        const double hz=h/period;
        if (!(v.hz>0 && std::abs(v.hz-hz)<=1.e-12*hz) ||
            !std::isfinite(std::abs(v.p)) || !std::isfinite(std::abs(v.q)))
            throw std::invalid_argument("inconsistent harmonic in measured record");
        const Complex jw{0,2*pi*hz};
        const auto series=longitudinal_impedance(jw,vessel.area_m2,model.rho,model.viscosity,
                                                 model.friction,model.profile);
        auto& mode=result.modes.emplace_back();
        mode.hz=hz;
        mode.propagation=detail::harmonic_propagation(jw,ca,tau,series);
        const auto z=mode.propagation.zc,zq=z*v.q;
        mode.pf=pf[h]=.5*(v.p+zq);
        mode.pb=pb[h]=.5*(v.p-zq);
        mode.qf=qf[h]=pf[h]/z;
        mode.qb=qb[h]=-pb[h]/z;
        const double noise=1.e-13*(pressure.peak()+std::abs(z)*flow.peak());
        mode.forward_floor_pa=checked(std::max(noise,relative_floor*std::max(pressure.span(),std::abs(z)*flow.span())));
        if (std::abs(pf[h])>mode.forward_floor_pa) {
            mode.reflection=pb[h]/pf[h];
            checked(std::abs(*mode.reflection));
        }
        if (v.timing_phase_bound_rad.has_value()!=phase.has_value() ||
            (phase && !(std::abs(*v.timing_phase_bound_rad-h*(*phase))<=1.e-12*h*(*phase))))
            throw std::invalid_argument("inconsistent timing bounds for one clock");
        mode.timing_phase_bound_rad=v.timing_phase_bound_rad;
        if (phase) timing(mode,v.p,zq,*v.timing_phase_bound_rad);
        mode.work={power(pf[h],qf[h]),power(pb[h],qb[h]),
                   checked(power(pf[h],qb[h])+power(pb[h],qf[h])),power(v.p,v.q)};
        forward.add(mode.work.forward_w);
        backward.add(mode.work.backward_w);
        cross.add(mode.work.interaction_w);
        net.add(mode.work.net_w);
        rms(result.pf_rms_pa,pf[h]);
        rms(result.pb_rms_pa,pb[h]);
        rms(result.fixed_pf_rms_pa,.5*(v.p+z0*v.q));
        rms(result.fixed_pb_rms_pa,.5*(v.p-z0*v.q));
    }
    result.work={forward.value(),backward.value(),cross.value(),net.value()};
    if (phase) result.clock=clock_range(record,result,*phase);
    const detail::Transform plan(n);
    result.pf=plan.reconstruct(pf);
    result.pb=plan.reconstruct(pb);
    result.qf=plan.reconstruct(qf);
    result.qb=plan.reconstruct(qb);
    Sum sampled,raw;
    double dp=0.,dq=0.;
    for (std::size_t j=0;j<n;++j) {
        const double p=record.samples[j].p-result.mean_pa,q=record.samples[j].q-result.mean_m3_s;
        const double ph=result.pf[j]+result.pb[j],qh=result.qf[j]+result.qb[j];
        dp=std::hypot(dp,p-ph);
        dq=std::hypot(dq,q-qh);
        sampled.add(ph*qh/n);
        raw.add(p*q/n);
    }
    result.pressure_residual_rms_pa=checked(dp/std::sqrt(double(n)));
    result.flow_residual_rms_m3_s=checked(dq/std::sqrt(double(n)));
    result.omitted_w=checked(raw.value()-result.work.net_w);
    result.parseval_error_w=checked(sampled.value()-result.work.net_w);
    return result;
}
} // namespace eon::wave
