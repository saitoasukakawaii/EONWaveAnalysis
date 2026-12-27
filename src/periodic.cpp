#include <eonwave/periodic.hpp>
#include "fft.hpp"
#include "port_series.hpp"
#include "propagation.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <unordered_map>

namespace eon::wave {
namespace {
constexpr double pi=std::numbers::pi;
Complex finite(Complex v) {
    if (!std::isfinite(std::abs(v))) throw std::overflow_error("invalid periodic solution");
    return v;
}
// Map distal impedance to the proximal end and record the voltage divider.
// Use a decaying exponential instead of cosh for highly attenuating segments.
struct Half {
    Complex zin, gain;
};
Half upstream(double length,double r,const std::optional<Propagation>& wave,Complex load) {
    if (!wave) {
        const Complex z=finite(load+length*r);
        return {z,finite(load/z)};
    }
    const Complex z=wave->zc,phase=std::exp(-length*wave->gamma);
    const Complex g=(load-z)/(load+z),h=g*phase*phase;
    return {finite(z*(1.+h)/(1.-h)),finite(phase*(1.+g)/(1.+h))};
}
} // namespace

PeriodicSolution solve_periodic(std::span<const Station> tree,std::span<const RCR> loads,
                                std::span<const double> inflow,double dt,unsigned harmonics,
                                const LinearModel& model,HarmonicLoads harmonic_loads) {
    const auto n=tree.size(),count=inflow.size();
    if (n<2 || count<3 || harmonics>(count-1)/2 || !(dt>0) || !std::isfinite(count*dt)
        || !(model.viscosity>=0 && model.profile>=0) || !std::isfinite(model.viscosity+model.profile)
        || !std::isfinite(model.outflow_pa)
        || (harmonic_loads!=HarmonicLoads::prescribed && harmonic_loads!=HarmonicLoads::matched))
        throw std::invalid_argument("invalid periodic model, harmonics or sample grid");
    scatter(tree,model.rho);
    std::unordered_map<std::string,std::size_t> ids;
    std::vector<const RCR*> terminals(n,nullptr);
    std::vector<bool> branch(n,false);
    for (std::size_t i=0;i<n;++i) {
        ids.emplace(tree[i].id,i);
        if (i) branch[*tree[i].parent]=true;
    }
    auto valid_time=[](double t){return t>=0 && std::isfinite(t);};
    if (!valid_time(model.wall_time_s)) throw std::invalid_argument("invalid wall time");
    Series tau(n,model.wall_time_s);
    for (const auto& [id,t]:model.wall_overrides_s) {
        if (!ids.contains(id) || !ids.at(id) || !valid_time(t))
            throw std::invalid_argument("invalid wall time or segment "+id);
        tau[ids.at(id)]=t;
    }
    for (const auto& load:loads) {
        if (!ids.contains(load.id)) throw std::invalid_argument("unknown RCR terminal");
        auto i=ids.at(load.id);
        if (terminals[i] || branch[i] || tree[i].load)
            throw std::invalid_argument("duplicate or misplaced RCR");
        terminals[i]=&load;
    }
    for (std::size_t i=1;i<n;++i)
        if (!branch[i] && !terminals[i] && !(tree[i].load.value_or(0)>0))
            throw std::invalid_argument("missing terminal resistance");
    const bool single_inlet=std::count_if(tree.begin()+1,tree.end(),
        [](const Station& s){return s.parent==0;})==1;
    PeriodicSolution out{dt,count,{}};
    out.segments.resize(n);
    std::vector<Complex> drive;
    if (harmonics>=detail::fft_band) drive=detail::Transform(count).coefficients(inflow,harmonics);
    for (std::size_t h=0;h<=harmonics;++h) {
        const double hz=h/(count*dt),w=2*pi*hz;
        Complex q0{};
        // Keep DC identical to a stand-alone steady solve.
        if (h && !drive.empty()) q0=drive[h];
        else for (std::size_t j=0;j<count;++j)
            q0+=inflow[j]*std::polar(1./count,-2*pi*h*j/count);
        finite(q0);
        PeriodicBin bin{hz,{},std::vector<HarmonicField>(n)};
        auto& f=bin.fields;
        std::vector<Complex> y(n),dist(n);
        std::vector<Half> a(n),b(n);
        for (std::size_t i=n;i-- > 1;) {
            const auto& s=tree[i];
            const auto& v=s.vessel;
            const double l=model.rho/v.area_m2,c=1/(l*v.speed_m_s*v.speed_m_s);
            const Complex jw{0,w};
            const auto series=longitudinal_impedance(jw,v.area_m2,model.rho,model.viscosity,
                                                     model.friction,model.profile);
            if (!h) out.segments[i]={*s.parent,s.length_m,c,s.length_m*.5*series.real()};
            dist[i]=branch[i]?finite(1./y[i]):terminals[i]?terminals[i]->impedance(hz):Complex{*s.load};
            auto& wave=f[i].propagation;
            if (h) {
                wave=detail::harmonic_propagation(jw,c,tau[i],series);
                if (!branch[i] && harmonic_loads==HarmonicLoads::matched) dist[i]=wave->zc;
            }
            b[i]=upstream(s.length_m/2,series.real(),wave,dist[i]);
            a[i]=upstream(s.length_m/2,series.real(),wave,b[i].zin);
            y[*s.parent]+=finite(1./a[i].zin);
        }
        const auto z=finite(1./y.front());
        bin.inlet_z=z;
        f.front()={finite(z*q0),q0,z*q0,q0};
        for (std::size_t i=1;i<n;++i) {
            auto& x=f[i];
            x.mid_p=finite(f[*tree[i].parent].p*a[i].gain);
            x.mid_q=finite(x.mid_p/b[i].zin);
            x.p=finite(x.mid_p*b[i].gain);
            x.q=finite(x.p/dist[i]);
            // Linearized wall around the local cycle mean. The inlet
            // inherits the first segment's wall, including its override.
            const auto& v=tree[i].vessel;
            auto area=[&](Complex pressure) {
                if (!h) return Complex{v.area_m2};
                const double ca=v.area_m2/(model.rho*v.speed_m_s*v.speed_m_s);
                return finite(ca*pressure/Complex{1.,w*tau[i]});
            };
            x.mid_area=area(x.mid_p);
            if (i==1 && single_inlet) f.front().mid_area=area(f.front().p);
        }
        if (!h) for (auto& x:f) {
            x.p=finite(x.p+model.outflow_pa);
            x.mid_p=finite(x.mid_p+model.outflow_pa);
        }
        out.bins.push_back(std::move(bin));
    }
    return out;
}

MeanWallResult linearize_mean_wall(std::span<Station> tree,std::span<const RCR> loads,
                                   std::span<const double> inflow,double dt,const LinearModel& model,
                                   double reference_pa,WallUpdate mode) {
    if (!std::isfinite(reference_pa) || (mode!=WallUpdate::single && mode!=WallUpdate::equilibrated) ||
        tree.size()<2 || std::count_if(tree.begin()+1,tree.end(),
            [](const Station& s){return s.parent==0;})!=1)
        throw std::invalid_argument("invalid wall reference, update mode or inlet");
    const auto n=tree.size();
    std::vector<Station> trial(tree.begin(),tree.end());
    MeanWallResult state{0,0,Series(n),Series(n,1.),Series(n)};
    double relaxation=1.,previous=std::numeric_limits<double>::infinity();
    for (;;) {
        const auto dc=solve_periodic(trial,loads,inflow,dt,0,model);
        state.relative_residual=0;
        for (std::size_t i=0;i<n;++i) {
            state.mean_pressure_pa[i]=dc.bins[0].fields[i].mid_p.real();
            if (!i) continue;
            // Always refer to the unloaded input, never compound stretches.
            const double c=tree[i].vessel.speed_m_s;
            const double target=1+(state.mean_pressure_pa[i]-reference_pa)/(2*model.rho*c*c);
            if (!(target>0 && std::isfinite(target)))
                throw std::domain_error("invalid mean wall radius at "+tree[i].id);
            state.target_ratio[i]=target;
            state.relative_residual=std::max(state.relative_residual,
                                             std::abs(target-state.radius_ratio[i])/state.radius_ratio[i]);
        }
        state.target_ratio[0]=state.target_ratio[1];
        if (mode==WallUpdate::single ? state.updates==1 : state.relative_residual<=1e-11) break;
        if (state.updates>=128) throw std::runtime_error("mean wall iteration did not converge");
        if (state.relative_residual>previous) relaxation=std::max(relaxation*.5,.125);
        previous=state.relative_residual;
        for (std::size_t i=1;i<n;++i) {
            const double s=std::lerp(state.radius_ratio[i],state.target_ratio[i],relaxation);
            auto& v=trial[i].vessel;
            v.area_m2=tree[i].vessel.area_m2*(s*s);
            v.speed_m_s=tree[i].vessel.speed_m_s*std::sqrt(s);
            v.speed_source="mean-wall";
            state.radius_ratio[i]=s;
        }
        state.radius_ratio[0]=state.radius_ratio[1];
        trial.front().vessel=trial[1].vessel;
        ++state.updates;
    }
    for (std::size_t i=0;i<n;++i) tree[i].vessel=std::move(trial[i].vessel);
    return state;
}

std::pair<Series,Series> PeriodicSolution::signals(std::size_t station,bool midpoint) const {
    Series p,q;
    if (bins.size()>detail::fft_band) {
        std::vector<Complex> bp,bq;
        bp.reserve(bins.size());
        bq.reserve(bins.size());
        for (const auto& bin:bins) {
            const auto& x=bin.fields.at(station);
            bp.push_back(midpoint?x.mid_p:x.p);
            bq.push_back(midpoint?x.mid_q:x.q);
        }
        const detail::Transform plan(samples);
        p=plan.reconstruct(bp);
        q=plan.reconstruct(bq);
    } else {
        p.resize(samples);
        q.resize(samples);
        for (std::size_t h=0;h<bins.size();++h) {
            const auto& x=bins[h].fields.at(station);
            for (std::size_t j=0;j<samples;++j) {
                const auto factor=std::polar(h?2.:1.,2*pi*h*j/samples);
                p[j]+=std::real((midpoint?x.mid_p:x.p)*factor);
                q[j]+=std::real((midpoint?x.mid_q:x.q)*factor);
            }
        }
    }
    for (std::size_t j=0;j<samples;++j) finite({p[j],q[j]});
    return {std::move(p),std::move(q)};
}

SegmentEnds PeriodicSolution::endpoints(std::size_t station,bool area) const {
    if (station==0 || station>=segments.size()) throw std::out_of_range("expected a vessel for endpoints");
    const auto& s=segments[station];
    detail::PortSpectrum start,end;
    for (std::size_t h=0;h<bins.size();++h) {
        const auto& bin=bins[h];
        const auto& f=bin.fields.at(station);
        const auto p=bin.fields.at(s.parent).p;
        start.p.push_back(p);
        end.p.push_back(f.p);
        end.q.push_back(f.q);
        if (!h) {
            start.q.push_back(f.q);
            if (area) {
                const auto increment=s.area_per_pa*s.steady_half_resistance*f.q;
                start.a.push_back(f.mid_area.value()+increment);
                end.a.push_back(f.mid_area.value()-increment);
            }
        } else {
            const auto& wave=f.propagation.value();
            // Propagate only the returning pressure from the distal end.
            // The parent pressure is continuous but parent flow can split.
            start.q.push_back((p-std::exp(-wave.gamma*s.length_m)*(f.p-wave.zc*f.q))/wave.zc);
            if (area) {
                const auto gain=s.area_per_pa/Complex{1.,2*pi*bin.hz*wave.wall_time_s};
                start.a.push_back(gain*p);
                end.a.push_back(gain*f.p);
            }
        }
    }
    const detail::Transform plan(samples);
    return {start.synthesize(plan),end.synthesize(plan)};
}

Series PeriodicSolution::midpoint_area(std::size_t station) const {
    Series a(bins.size()>detail::fft_band?0:samples);
    std::vector<Complex> coefficients;
    if (bins.size()>detail::fft_band) coefficients.reserve(bins.size());
    for (std::size_t h=0;h<bins.size();++h) {
        const auto& value=bins[h].fields.at(station).mid_area;
        if (!value) throw std::invalid_argument("area requires a unique inlet segment");
        if (bins.size()>detail::fft_band) coefficients.push_back(*value);
        else for (std::size_t j=0;j<samples;++j)
            a[j]+=std::real(*value*std::polar(h?2.:1.,2*pi*h*j/samples));
    }
    if (!coefficients.empty()) a=detail::Transform(samples).reconstruct(coefficients);
    for (double v:a) if (!(v>0 && std::isfinite(v)))
        throw std::domain_error("invalid area from linear wall model");
    return a;
}
} // namespace eon::wave
