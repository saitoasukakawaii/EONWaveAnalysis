#include "graph_linear.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

namespace eon::wave {
namespace {
using Row = std::vector<Complex>;
using Matrix = std::vector<Row>;

void require(bool ok, const char* why) {
    if (!ok) throw std::invalid_argument(why);
}
bool positive(double x) { return x > 0 && std::isfinite(x); }
bool valid(Complex x) { return std::isfinite(std::abs(x)); }
Complex checked(Complex x) {
    if (!valid(x)) throw std::overflow_error("non-finite graph coefficient or field");
    return x;
}

// Left reflection, transmission (reciprocal), right reflection. Concatenation
// eliminates the two internal waves without growing exp(+gamma * length).
struct Scattering {
    Complex left = 0, through = 1, right = 0;
};
Scattering cascade(const Scattering& a, const Scattering& b) {
    const auto f = checked(1. / (1. - a.right*b.left));
    return {checked(a.left + a.through*a.through*b.left*f),
            checked(a.through*b.through*f),
            checked(b.right + b.through*b.through*a.right*f)};
}
Scattering segment(const Taper& tube, const Graph& g, Complex s, double z) {
    require(positive(tube.length_m) && tube.slices > 0 && tube.slices <= 65536 &&
            tube.wall_time_s >= 0 && std::isfinite(tube.wall_time_s), "invalid segment length, slices or wall time");
    for (const auto* v : {&tube.inlet, &tube.outlet})
        require(positive(v->area_m2) && positive(v->speed_m_s), "invalid area or wave speed");
    const auto profile = tube.profile;
    require(profile==TaperProfile::linear_area || profile==TaperProfile::linear_radius ||
            profile==TaperProfile::power_law_wall || profile==TaperProfile::exponential_radius,
            "invalid taper profile");
    // sqrt(A) is proportional to radius. Interpolate log(c) in log(r)
    // for an Eh power law, measuring both distances from the smaller end.
    const double a0=tube.inlet.area_m2, a1=tube.outlet.area_m2;
    const double r0=std::sqrt(a0), r1=std::sqrt(a1);
    const double v0=tube.inlet.speed_m_s, v1=tube.outlet.speed_m_s;
    const bool power=profile==TaperProfile::power_law_wall && v0!=v1;
    require(!power || r0!=r1, "power-law wall requires equal speeds at equal radii");
    const double dr=power?std::abs(r1-r0)/std::min(r0,r1):0.;
    const double log_ratio=power?std::log1p(dr):0.;
    const double log_v0=power?std::log(v0):0., log_v1=power?std::log(v1):0.;
    const auto dx = tube.length_m/tube.slices;
    double dc = 0;
    Scattering result;
    for (unsigned i = 0; i < tube.slices; ++i) {
        const double xi = (i+.5)/tube.slices;
        double a=std::lerp(a0,a1,xi), v=std::lerp(v0,v1,xi);
        if (profile==TaperProfile::exponential_radius && a0!=a1) {
            a=std::exp(std::lerp(std::log(a0),std::log(a1),xi));
        } else if (profile!=TaperProfile::linear_area && a0!=a1) {
            const double r=std::lerp(r0,r1,xi);
            a=r*r;
            if (power) {
                const double f=std::log1p(dr*(r0<r1?xi:1-xi))/log_ratio;
                v=std::exp(r0<r1?std::lerp(log_v0,log_v1,f):std::lerp(log_v1,log_v0,f));
            }
        }
        const auto series = tube.rectangular_aspect!=0 ?
            rectangular_impedance(s,a,tube.rectangular_aspect,g.rho,g.viscosity) :
            longitudinal_impedance(s,a,g.rho,g.viscosity,g.friction,g.profile);
        if (s == Complex{}) {
            dc += series.real()*dx/z;
            continue;
        }
        const double l = g.rho/a;
        const auto shunt = s / ((1. + s*tube.wall_time_s)*(l*v*v));
        const auto gamma = checked(std::sqrt(series*shunt));
        const auto eta = checked(gamma/(shunt*z));
        const auto x = gamma*dx;
        const auto d = checked(std::exp(-x));
        // cosh(x) and sinh(x) times exp(-x). Keep the small-x difference.
        const auto ch = (1. + d*d)*.5;
        const auto sh = std::abs(x)<1.e-3 ? d*std::sinh(x) : (1. - d*d)*.5;
        const auto b = eta*sh;
        const auto c = sh/eta;
        const auto inv = checked(1./(2.*ch + b + c));
        const auto reflection = (b - c)*inv;
        result = cascade(result,{reflection, 2.*d*inv, reflection});
    }
    if (s != Complex{}) return result;
    const auto reflection = checked(dc/(2+dc));
    return {reflection, 2./(2+dc), reflection};
}

} // namespace

GraphResponse solve_graph(const Graph& g, double hz, std::span<const Complex> injection, double z) {
    return detail::graph_with_drops(g,detail::continuous(hz),injection,z,{});
}

GraphResponse detail::graph_with_drops(const Graph& g,Symbol symbol,std::span<const Complex> injection,
                                        double z,std::span<const Complex> drops,
                                        std::span<const std::size_t> ports,std::span<Complex> transfer) {
    require(drops.empty() || drops.size()==g.links.size(), "expected a pressure drop for each graph link");
    const auto [s,weight]=symbol;
    require(s.real()>=0 && s.imag()>=0 && valid(s) && positive(z) && positive(g.rho) && g.viscosity>=0 &&
            g.profile>=0 && std::isfinite(g.profile+g.viscosity), "invalid frequency, scale or fluid");
    const auto n = g.nodes.size(), size = n+2*g.segments.size();
    require(n>0 && n==injection.size() && size<=1024 && !g.loads.empty(),
            "expected one source per node, a load and at most 1024 unknowns");
    std::unordered_map<std::string, std::size_t> nodes;
    std::unordered_set<std::string> edges, terminals;
    for (std::size_t i=0; i<n; ++i)
        require(valid(injection[i]) && !g.nodes[i].empty() && nodes.emplace(g.nodes[i],i).second,
                "invalid node id or source");
    const auto id = [&](const std::string& name) {
        require(nodes.contains(name), "unknown graph node");
        return nodes.at(name);
    };
    const auto ends = [&](const auto& e) {
        require(!e.id.empty() && edges.insert(e.id).second && e.start != e.end, "invalid edge endpoints or id");
        return std::pair{id(e.start), id(e.end)};
    };

    // Unknowns are pressure in Pa and z times the two oriented segment flows.
    Matrix m(size, Row(size));
    Matrix rhs(1+ports.size(),Row(size));
    auto& b=rhs.front();
    for (std::size_t i=0; i<n; ++i) b[i] = checked(z*injection[i]);
    for (std::size_t i=0; i<g.segments.size(); ++i) {
        const auto& tube = g.segments[i];
        const auto [u,v] = ends(tube);
        const auto [l,t,r] = segment(tube,g,s,z);
        const auto a = n+2*i, d = a+1;
        m[u][a] += 1.;
        m[v][d] -= 1.;
        m[a][u] = 1.-l; m[a][v] = -t;   m[a][a] = -1.-l; m[a][d] = t;
        m[d][u] = -t;   m[d][v] = 1.-r; m[d][a] = -t;    m[d][d] = 1.+r;
    }
    for (std::size_t i=0;i<g.links.size();++i) {
        const auto& l=g.links[i];
        const auto [u,v] = ends(l);
        require(l.resistance>=0 && l.inertance>=0 && l.compliance>=0 &&
                std::isfinite(l.resistance+l.inertance+l.compliance) &&
                (l.resistance>0 || (l.compliance>0 && !l.inertance)), "invalid passive link");
        const auto y = z*(s*l.compliance + (l.resistance>0 ? 1./(l.resistance + s*l.inertance) : Complex{}));
        m[u][u]+=y; m[u][v]-=y; m[v][v]+=y; m[v][u]-=y;
        if (!drops.empty() && drops[i]!=Complex{}) {
            require(l.resistance>0, "a closed link cannot carry an orifice");
            const auto extra=checked(z*drops[i]/(l.resistance+s*l.inertance));
            b[u]+=extra;
            b[v]-=extra;
        }
    }
    for (const auto& l : g.loads) {
        require(terminals.insert(l.id).second, "duplicate RCR load");
        const auto i = id(l.id);
        m[i][i] += z/l.impedance_at(s);
    }
    // Unit pressure sources in series with the nonlinear links. Their
    // currents form the reduced response matrix for harmonic balance.
    require(transfer.size()==ports.size()*ports.size(),"invalid pressure transfer matrix");
    for (std::size_t j=0;j<ports.size();++j) {
        const auto& l=g.links.at(ports[j]);
        require(l.resistance>0, "a closed link cannot carry an orifice");
        const auto extra=checked(z/(l.resistance+s*l.inertance));
        rhs[j+1][id(l.start)]=extra;
        rhs[j+1][id(l.end)]=-extra;
    }
    GraphResponse out{};
    const auto solutions = dense_solve_many(m,rhs,out.scaled_residual);
    const auto& x=solutions.front();
    for (std::size_t i=0;i<ports.size();++i) {
        const auto& l=g.links[ports[i]];
        const auto u=id(l.start),v=id(l.end);
        for (std::size_t j=0;j<ports.size();++j) {
            const auto& column=solutions[j+1];
            const auto dp=column[u]-column[v]-(i==j?1.:0.);
            transfer[i*ports.size()+j]=checked(dp/(l.resistance+s*l.inertance));
        }
    }
    out.pressure.assign(x.begin(),x.begin()+n);
    const auto active=[weight](Complex p,Complex q) { return weight*std::real(p*std::conj(q)); };
    auto& power=out.power;
    for (std::size_t i=0;i<n;++i) {
        power.source_w.push_back(active(x[i],injection[i]));
        power.residual_w+=power.source_w.back();
    }
    Row balance(injection.begin(),injection.end());
    for (std::size_t i=0; i<g.segments.size(); ++i) {
        const auto& tube = g.segments[i];
        EndFlows f{x[n+2*i]/z, x[n+2*i+1]/z};
        out.flow.push_back(f);
        const auto u=id(tube.start), v=id(tube.end);
        balance[u] -= f.start;
        balance[v] += f.end;
        power.segment_w.push_back(active(x[u],f.start)-active(x[v],f.end));
        power.residual_w-=power.segment_w.back();
    }
    for (std::size_t i=0;i<g.links.size();++i) {
        const auto& l=g.links[i];
        const auto u=id(l.start), v=id(l.end);
        const auto dp = x[u]-x[v];
        const auto drop=drops.empty()?Complex{}:drops[i];
        LinkFlows f{l.resistance>0 ? (dp-drop)/(l.resistance+s*l.inertance) : Complex{}, dp*s*l.compliance};
        out.links.push_back(f);
        balance[u] -= checked(f.exchange+f.storage);
        balance[v] += f.exchange+f.storage;
        const double numerical=s.real()>0 ?
            weight*s.real()*(l.inertance*std::norm(f.exchange)+l.compliance*std::norm(dp)):0.;
        power.link_step_w+=numerical;
        power.link_w.push_back(weight*l.resistance*std::norm(f.exchange)+active(drop,f.exchange)+numerical);
        power.residual_w-=power.link_w.back();
    }
    for (const auto& l : g.loads) {
        const auto i = id(l.id);
        const auto load=l.impedance_at(s);
        out.terminal.push_back(checked(x[i]/load));
        balance[i] -= out.terminal.back();
        if (s.real()>0) {
            const auto capacitor_p=out.terminal.back()*(l.distal/(1.+s*l.distal*l.compliance));
            power.terminal_step_w+=weight*s.real()*l.compliance*std::norm(capacitor_p);
        }
        power.terminal_w.push_back(weight*load.real()*std::norm(out.terminal.back()));
        power.residual_w-=power.terminal_w.back();
    }
    if (!std::isfinite(power.residual_w) || !std::isfinite(power.link_step_w+power.terminal_step_w))
        throw std::overflow_error("non-finite graph power");
    for (const auto f : balance)
        out.max_imbalance_m3_s = std::max(out.max_imbalance_m3_s, std::abs(checked(f)));
    return out;
}
} // namespace eon::wave
