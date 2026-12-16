#include <eonwave/periodic.hpp>
#include <algorithm>
#include <cmath>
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
                                const LinearModel& model) {
    const auto n=tree.size(),count=inflow.size();
    if (n<2 || count<3 || harmonics>(count-1)/2 || !(dt>0) || !std::isfinite(count*dt)
        || !(model.viscosity>=0 && model.profile>=0) || !std::isfinite(model.viscosity+model.profile)
        || !std::isfinite(model.outflow_pa))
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
    for (std::size_t h=0;h<=harmonics;++h) {
        const double hz=h/(count*dt),w=2*pi*hz;
        Complex q0{};
        for (std::size_t j=0;j<count;++j)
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
            const double r=2*pi*(model.profile+2)*model.viscosity/(v.area_m2*v.area_m2);
            dist[i]=branch[i]?finite(1./y[i]):terminals[i]?terminals[i]->impedance(hz):Complex{*s.load};
            auto& wave=f[i].propagation;
            if (h) {
                // Linearized Voigt wall. The passive branch decays downstream.
                const Complex jw{0,w};
                const auto shunt=finite(jw*c/(1.+jw*tau[i]));
                const auto k=finite(std::sqrt((r+jw*l)*shunt));
                if (k.real()<0 || !(k.imag()>0)) throw std::overflow_error("invalid propagation constant");
                wave=Propagation{k,finite(k/shunt),tau[i]};
            }
            b[i]=upstream(s.length_m/2,r,wave,dist[i]);
            a[i]=upstream(s.length_m/2,r,wave,b[i].zin);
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

std::pair<Series,Series> PeriodicSolution::signals(std::size_t station,bool midpoint) const {
    Series p(samples),q(samples);
    for (std::size_t h=0;h<bins.size();++h) {
        const auto& x=bins[h].fields.at(station);
        for (std::size_t j=0;j<samples;++j) {
            const auto factor=std::polar(h?2.:1.,2*pi*h*j/samples);
            p[j]+=std::real((midpoint?x.mid_p:x.p)*factor);
            q[j]+=std::real((midpoint?x.mid_q:x.q)*factor);
        }
    }
    for (std::size_t j=0;j<samples;++j) finite({p[j],q[j]});
    return {std::move(p),std::move(q)};
}

Series PeriodicSolution::midpoint_area(std::size_t station) const {
    Series a(samples);
    for (std::size_t h=0;h<bins.size();++h) {
        const auto& value=bins[h].fields.at(station).mid_area;
        if (!value) throw std::invalid_argument("area requires a unique inlet segment");
        for (std::size_t j=0;j<samples;++j)
            a[j]+=std::real(*value*std::polar(h?2.:1.,2*pi*h*j/samples));
    }
    for (double v:a) if (!(v>0 && std::isfinite(v)))
        throw std::domain_error("invalid area from linear wall model");
    return a;
}
} // namespace eon::wave
