#include <eonwave/third_order.hpp>
#include <eonwave/harmonic_balance.hpp>
#include "forced_tree.hpp"
#include "propagation.hpp"
#include "port_series.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <unordered_map>

namespace eon::wave {
namespace {
using namespace detail::perturbation;
struct Node {
    Complex admittance, source; // Q2 = admittance * H2 + source
};
Complex check(Complex x) {
    if (!std::isfinite(std::abs(x))) throw std::overflow_error("nonfinite perturbation solution");
    return x;
}

// Eliminate the end node. For DC the pair stored in reflection and
// offset directly maps H_start to Q_start without a characteristic Z.
Node upstream(Edge& e,const Node& end,const HarmonicField& field,double length,double r) {
    const auto [y,j]=end;
    if (!field.propagation) {
        const auto den=1.+r*length*y;
        e.reflection=check(y/den);
        e.offset=check((j+y*(e.left.forward+e.right.forward))/den);
        return {e.reflection,e.offset};
    }
    const auto& wave=*field.propagation;
    const auto z=wave.zc,g=std::exp(-wave.gamma*(length/2));
    const auto reflection=(1.-z*y)/(1.+z*y);
    const auto f=g*e.left.forward+e.right.forward;
    const auto b=g*e.right.backward+e.left.backward;
    e.reflection=g*g*g*g*reflection;
    e.offset=g*g*(reflection*f-z*j/(1.+z*y))+b;
    const auto scale=z*(1.+e.reflection);
    return {check((1.-e.reflection)/scale),check(-2.*e.offset/scale)};
}

Complex downstream(SecondOrderField& out,const Edge& e,const Node& end,const HarmonicField& field,
                   const HarmonicField& parent,Complex h0,double length,double r,double compliance,
                   Waves* incident,const SecondOrderField* previous,double hz) {
    Complex q0,hm,qm,h1,q1;
    if (!field.propagation) {
        q0=e.reflection*h0+e.offset;
        hm=h0-r*length*.5*q0+e.left.forward;
        h1=hm-r*length*.5*q0+e.right.forward;
        qm=q1=q0;
        if (incident) *incident={h0,q0};
        out.start_q=field.q+q0;
    } else {
        const auto& wave=*field.propagation;
        const auto z=wave.zc,g=std::exp(-wave.gamma*(length/2));
        const auto f0=(h0-e.offset)/(1.+e.reflection);
        const auto fm=g*f0+e.left.forward;
        const auto f1=g*fm+e.right.forward;
        h1=(2.*f1-z*end.source)/(1.+z*end.admittance);
        if (incident) *incident={f0,h1-f1};
        const auto bm=g*(h1-f1)+e.right.backward;
        hm=fm+bm;
        qm=(fm-bm)/z;
        q1=end.admittance*h1+end.source;
        q0=(2.*f0-h0)/z;
        out.start_q=(parent.p-g*g*(field.p-z*field.q))/z+q0;
    }
    const auto elastic=[&](Complex p) {return elastic_part(p,hz,field);};
    if (previous) {
        const auto& b=*previous;
        out.start_total=check(b.start_total+h0);
        out.total=check(b.total+h1);
        out.start_p=check(b.start_p+h0-e.k_start);
        out.mid_p=check(b.mid_p+hm-e.k_mid);
        out.p=check(b.p+h1-e.k_end);
        out.start_q=check(b.start_q+q0);
        out.mid_q=check(b.mid_q+qm);
        out.q=check(b.q+q1);
        out.start_area=check(b.start_area+compliance*(elastic(h0-e.k_start)+e.wall_start));
        out.mid_area=check(b.mid_area+compliance*(elastic(hm-e.k_mid)+e.wall_mid));
        out.area=check(b.area+compliance*(elastic(h1-e.k_end)+e.wall_end));
        return h1;
    }
    out.start_total=check(parent.p+h0);
    out.total=check(field.p+h1);
    out.start_p=check(out.start_total-e.k_start);
    out.mid_p=check(field.mid_p+hm-e.k_mid);
    out.p=check(out.total-e.k_end);
    check(out.start_q);
    out.mid_q=check(field.mid_q+qm);
    out.q=check(field.q+q1);
    out.mid_area=check(*field.mid_area+compliance*(elastic(hm-e.k_mid)+e.wall_mid));
    const auto slope=field.propagation?Complex{}:r*length*.5*field.q;
    const auto reference=field.propagation?Complex{}:*field.mid_area;
    out.start_area=check(reference+compliance*(elastic(slope+h0-e.k_start)+e.wall_start));
    out.area=check(reference+compliance*(elastic(-slope+h1-e.k_end)+e.wall_end));
    if (field.propagation) {
        out.start_area=check(out.start_area+compliance*elastic(parent.p));
        out.area=check(out.area+compliance*elastic(field.p));
    }
    return h1;
}

} // namespace

void detail::perturbation::ForcedTree::solve(const PeriodicSolution& base,std::span<const Station> tree,
        std::span<const RCR> loads,std::vector<SecondOrderBin>& bins,std::size_t retained,
        Incident* incident,const std::vector<SecondOrderBin>* previous) {
    const auto n=tree.size(),count=edges.front().size();
    std::vector<std::vector<Node>> nodes(n,std::vector<Node>(count));
    std::unordered_map<std::string,const RCR*> terminals;
    for (const auto& a:loads) terminals.emplace(a.id,&a);
    for (std::size_t i=n;i-- > 1;) {
        const auto& segment=tree[i];
        const auto it=terminals.find(segment.id);
        for (std::size_t h=0;h<count;++h) {
            auto& edge=edges[i][h];
            auto& end=nodes[i][h];
            if (segment.load || it!=terminals.end()) {
                const auto z=segment.load?Complex{*segment.load}:it->second->impedance(base.bins[h].hz);
                end={1./z,-edge.k_end/z}; // RCR sees static pressure
            }
            const auto first=upstream(edge,end,base.bins[h].fields[i],segment.length_m,resistance[i]);
            auto& parent=nodes[*segment.parent][h];
            parent.admittance+=first.admittance;
            parent.source+=first.source;
        }
    }
    bins.clear();
    bins.reserve(retained);
    Spectrum correction(n);
    for (std::size_t h=0;h<count;++h) {
        const auto& bin=base.bins[h];
        const auto& fields=bin.fields;
        // Above H only the two incident waves are used by the next order.
        // Still propagate each branch and check it, without saving its 11 fields.
        if (h<retained) bins.push_back({bin.hz,std::vector<SecondOrderField>(n)});
        SecondOrderField discarded;
        correction[0]=check(-nodes[0][h].source/nodes[0][h].admittance);
        for (std::size_t i=1;i<n;++i) {
            const auto parent=*tree[i].parent;
            auto& value=h<retained?bins.back().fields[i]:discarded;
            correction[i]=downstream(value,edges[i][h],nodes[i][h],fields[i],fields[parent],
                                     correction[parent],tree[i].length_m,resistance[i],compliance[i],
                                     incident?&(*incident)[i][h]:nullptr,
                                     previous?&(*previous)[h].fields[i]:nullptr,bin.hz);
        }
        if (h>=retained) continue;
        auto& values=bins.back().fields;
        const auto& first=values[1];
        auto& root=values[0];
        root.start_total=root.total=first.start_total;
        root.start_p=root.mid_p=root.p=first.start_p;
        root.start_q=root.mid_q=root.q=fields[0].q;
        root.start_area=root.mid_area=root.area=first.start_area;
    }
}

namespace {
void correct(SecondOrderSolution& result,const detail::Transform& grid,std::span<const Station> tree,
             std::span<const RCR> loads,const LinearModel& model,Incident& waves,std::size_t retained,
             std::vector<SecondOrderBin>* third=nullptr) {
    const auto n=tree.size();
    auto& bins=third?*third:result.bins;
    const auto count=third?retained:result.linear.bins.size();
    const auto& base=result.linear;
    ForcedTree system(n,count);
    for (std::size_t i=n;i-- > 1;) {
        Tube tube(base,grid,tree,model,i);
        system.resistance[i]=tube.resistance;
        system.compliance[i]=tube.area/tube.stiffness;
        if (third) tube.cubic(system.edges[i],waves[i]);
        else {
            tube.integrate(system.edges[i]);
            result.scales[i]=tube.scales;
            if (!waves.empty()) waves[i].resize(count);
        }
    }
    result.scales[0]=result.scales[1];
    system.solve(base,tree,loads,bins,retained,third || waves.empty()?nullptr:&waves,
                 third?&result.bins:nullptr);
}

ThirdOrderSolution expansion(std::span<const Station> tree,std::span<const RCR> loads,
                             std::span<const double> inflow,double dt,unsigned harmonics,
                             const LinearModel& model,bool cubic) {
    if (model.friction!=Friction::fixed_profile)
        throw std::invalid_argument("perturbation requires fixed-profile friction");
    auto linear=solve_periodic(tree,loads,inflow,dt,harmonics,model);
    if (std::count_if(tree.begin()+1,tree.end(),[](const auto& x){return x.parent==0;})!=1)
        throw std::invalid_argument("perturbation requires one inlet");
    const auto n=tree.size(),count=linear.bins.size();
    if (count>std::numeric_limits<std::size_t>::max()/32)
        throw std::invalid_argument("excessive perturbation spectrum");
    // H+H -> 2H, 2H-H -> H. Zero-extend the first order without reading
    // extra input harmonics. The quadratic solve needs these propagators
    // even when the corresponding harmonics exceed the input Nyquist.
    if (cubic) for (std::size_t h=count;h<=2*(count-1);++h) {
        const auto hz=h/(linear.samples*dt);
        const Complex s{0.,2*std::numbers::pi*hz};
        PeriodicBin bin{hz,{},std::vector<HarmonicField>(n)};
        for (std::size_t i=0;i<n;++i) {
            auto& f=bin.fields[i];
            f.mid_area=Complex{};
            if (!i) continue;
            const auto z=longitudinal_impedance(s,tree[i].vessel.area_m2,model.rho,model.viscosity,
                                                model.friction,model.profile);
            const double tau=linear.bins[1].fields[i].propagation->wall_time_s;
            f.propagation=detail::harmonic_propagation(s,linear.segments[i].area_per_pa,tau,z);
        }
        linear.bins.push_back(std::move(bin));
    }
    // Strictly more than 3H (quadratic) or 4H (cubic) samples prevent
    // circular aliases in the retained band, including the band edges.
    const auto size=std::bit_ceil(std::max<std::size_t>(2,(cubic?4:3)*(count-1)+1));
    const detail::Transform grid(size);
    ThirdOrderSolution result{{std::move(linear),size,{},std::vector<ExpansionScale>(n)},{}};
    Incident waves(cubic?n:0);
    correct(result.second,grid,tree,loads,model,waves,count);
    if (cubic) {
        correct(result.second,grid,tree,loads,model,waves,count,&result.bins);
        result.second.linear.bins.resize(count);
    }
    return result;
}

std::pair<Series,Series> synthesize(const std::vector<SecondOrderBin>& bins,const PeriodicSolution& linear,
                                     std::size_t station,bool midpoint) {
    Spectrum p,q;
    for (const auto& bin:bins) {
        const auto& f=bin.fields.at(station);
        p.push_back(midpoint?f.mid_p:f.p);
        q.push_back(midpoint?f.mid_q:f.q);
    }
    const detail::Transform plan(linear.samples);
    auto pressure=plan.reconstruct(p),flow=plan.reconstruct(q);
    for (std::size_t j=0;j<pressure.size();++j) check({pressure[j],flow[j]});
    return {std::move(pressure),std::move(flow)};
}

SegmentEnds ports(const std::vector<SecondOrderBin>& bins,const PeriodicSolution& linear,
                  std::size_t station,bool area) {
    if (!station || station>=linear.segments.size()) throw std::out_of_range("expected a vessel for endpoints");
    detail::PortSpectrum start,end;
    for (const auto& bin:bins) {
        const auto& f=bin.fields.at(station);
        start.p.push_back(f.start_p);
        start.q.push_back(f.start_q);
        start.total.push_back(f.start_total);
        end.p.push_back(f.p);
        end.q.push_back(f.q);
        end.total.push_back(f.total);
        if (area) {
            start.a.push_back(f.start_area);
            end.a.push_back(f.area);
        }
    }
    const detail::Transform plan(linear.samples);
    return {start.synthesize(plan),end.synthesize(plan)};
}

Series areas(const std::vector<SecondOrderBin>& bins,const PeriodicSolution& linear,std::size_t station) {
    Spectrum coefficients;
    for (const auto& bin:bins) coefficients.push_back(bin.fields.at(station).mid_area);
    auto area=detail::Transform(linear.samples).reconstruct(coefficients);
    for (auto value:area) if (!(value>0 && std::isfinite(value)))
        throw std::domain_error("invalid area from nonlinear wall");
    return area;
}
} // namespace
SecondOrderSolution solve_second_order(std::span<const Station> tree,std::span<const RCR> loads,
                                       std::span<const double> inflow,double dt,unsigned harmonics,
                                       const LinearModel& model) {
    return expansion(tree,loads,inflow,dt,harmonics,model,false).second;
}
std::pair<Series,Series> SecondOrderSolution::signals(std::size_t station,bool midpoint) const {
    return synthesize(bins,linear,station,midpoint);
}
SegmentEnds SecondOrderSolution::endpoints(std::size_t station,bool area) const {
    return ports(bins,linear,station,area);
}
Series SecondOrderSolution::midpoint_area(std::size_t station) const {
    return areas(bins,linear,station);
}

ThirdOrderSolution solve_third_order(std::span<const Station> tree,std::span<const RCR> loads,
                                     std::span<const double> inflow,double dt,unsigned harmonics,
                                     const LinearModel& model) {
    return expansion(tree,loads,inflow,dt,harmonics,model,true);
}
std::pair<Series,Series> ThirdOrderSolution::signals(std::size_t station,bool midpoint) const {
    return synthesize(bins,second.linear,station,midpoint);
}
SegmentEnds ThirdOrderSolution::endpoints(std::size_t station,bool area) const {
    return ports(bins,second.linear,station,area);
}
Series ThirdOrderSolution::midpoint_area(std::size_t station) const {
    return areas(bins,second.linear,station);
}
std::pair<Series,Series> BalanceSolution::signals(std::size_t station,bool midpoint) const {
    return synthesize(bins,linear,station,midpoint);
}
SegmentEnds BalanceSolution::endpoints(std::size_t station,bool area) const {
    return ports(bins,linear,station,area);
}
Series BalanceSolution::midpoint_area(std::size_t station) const {
    return areas(bins,linear,station);
}
} // namespace eon::wave
