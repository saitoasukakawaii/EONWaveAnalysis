#include <eonwave/tracking.hpp>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>

namespace eon::wave {
namespace {
struct Node {
    std::vector<int> exits;
    double y{};
    Scalar reflection;
    double to_probe=-1;
};
struct Link {
    Node* from;
    Node* to;
    double y,seconds;
};
struct Frame {
    int arc;
    double start,gain;
    bool via;
    std::size_t order=0;
    int incident=0;
    std::size_t next=0;
};
void require(bool ok,const char* message) {
    if (!ok) throw std::invalid_argument(message);
}
void checked(double x) {
    if (!std::isfinite(x)) throw std::overflow_error("wave tracking overflow");
}
void accumulate(Arrival& b,const Frame& f,double time) {
    const bool forward=f.arc>0;
    b.delay_s=time;
    (forward?b.forward:b.backward)+=f.gain;
    ++(forward?b.forward_count:b.backward_count);
    if (f.via) {
        (forward?b.via_forward:b.via_backward)+=f.gain;
        ++b.via_count;
    }
    checked(std::abs(b.forward)+std::abs(b.backward)+std::abs(b.via_forward)+std::abs(b.via_backward));
}
} // namespace

Trace trace_waves(std::span<const TrackEdge> graph,const TrackSettings& o,bool retain) {
    require(o.horizon_s>0 && o.horizon_s<=1.e6 && o.fraction>=0 && o.fraction<=1 &&
            o.floor>=0 && o.floor<1 && o.max_paths>0,"invalid tracking bounds");
    require(!graph.empty() && graph.size()<std::numeric_limits<int>::max(),"invalid graph size");
    std::map<std::string,Node> nodes;
    std::set<std::string> ids;
    std::vector<Link> links;
    int source=0,probe=0;
    for (const auto& e:graph) {
        require(!e.id.empty() && ids.insert(e.id).second,"missing or duplicate edge id");
        require(!e.from.empty() && !e.to.empty() && e.from!=e.to,"invalid node pair");
        const auto index=static_cast<int>(links.size()+1);
        const double y=1/e.vessel.impedance(o.rho),t=e.length_m/e.vessel.speed_m_s;
        require(std::isfinite(t) && t>=1.e-12 && y>0 && std::isfinite(y),"invalid edge travel time or admittance");
        auto attach=[&](const std::string& name,int arc,Scalar r) {
            Node& n=nodes[name];
            if (r) {
                require(std::abs(*r)<=1,"invalid boundary reflection");
                n.reflection=r;
            }
            n.exits.push_back(arc);
            n.y+=y;
            checked(n.y);
            return &n;
        };
        links.push_back({attach(e.from,index,e.from_reflection),attach(e.to,-index,e.to_reflection),y,t});
        if (e.id==o.source) source=index;
        if (e.id==o.probe) probe=index;
    }
    require(source && probe,"unknown source or probe edge");
    for (const auto& pair:nodes)
        require((pair.second.exits.size()==1)==pair.second.reflection.has_value(),
                "reflection required only at external nodes");
    auto link=[&](int arc)->const Link& { return links[std::abs(arc)-1]; };
    auto end=[&](int arc) { return arc>0?link(arc).to:link(arc).from; };
    auto* origin=link(source).from;
    require(origin->exits.size()==1,"source edge must start at an external node");
    require(!o.via || nodes.contains(*o.via),"unknown via node");
    const Node* via=o.via?&nodes.at(*o.via):nullptr;
    std::set<Node*> reached{origin};
    std::vector<Node*> queue{origin};
    int downstream=0;
    for (std::size_t i=0;i<queue.size();++i)
        for (int arc:queue[i]->exits)
            if (reached.insert(end(arc)).second) {
                if (std::abs(arc)==probe) downstream=arc;
                queue.push_back(end(arc));
            }
    require(reached.size()==nodes.size(),"disconnected network");

    Trace result;
    result.probe_z=1/link(probe).y;
    auto transmission=[&](int arc,const Node* node) { return 2*(link(arc).y/node->y); };
    auto reflection=[&](int arc) {
        auto* node=end(arc);
        return node->reflection.value_or(transmission(arc,node)-1);
    };
    // On a tree every downstream site has exactly one direct route. Walk
    // it independently of the time window and pruning of the path search.
    if (o.reflections && nodes.size()==links.size()+1) {
        // Unique shortest transit times to an interior probe on a tree.
        // No distant excursion needs expanding once even the direct route
        // would be late. Keep a margin for floating-point time addition.
        queue={link(probe).from,link(probe).to};
        queue[0]->to_probe=link(probe).seconds*o.fraction;
        queue[1]->to_probe=link(probe).seconds*(1-o.fraction);
        for (std::size_t i=0;i<queue.size();++i) {
            for (int arc:queue[i]->exits) if (end(arc)->to_probe<0) {
                end(arc)->to_probe=queue[i]->to_probe+link(arc).seconds;
                queue.push_back(end(arc));
            }
        }
        const double part=downstream>0?1-o.fraction:o.fraction;
        result.returns.push_back({downstream,part*graph[probe-1].length_m,
            2*part*link(probe).seconds,1,1,reflection(downstream)});
        for (std::size_t i=0;i<result.returns.size();++i) {
            const auto site=result.returns[i];
            const auto* node=end(site.incident);
            checked(site.distance_m+site.delay_s+site.outward+site.inward+site.sensitivity());
            for (int out:node->exits) if (out!=-site.incident) {
                result.returns.push_back({out,site.distance_m+graph[std::abs(out)-1].length_m,
                    site.delay_s+2*link(out).seconds,site.outward*transmission(site.incident,node),
                    site.inward*transmission(out,node),reflection(out)});
            }
        }
    }
    using Bins=std::map<std::int64_t,Arrival>;
    Bins bins;
    std::map<std::pair<std::size_t,int>,Bins> groups;
    const double padded=o.horizon_s*(1+4*std::numeric_limits<double>::epsilon()*(1+links.size()));
    std::vector<Frame> stack{{source,0,1,origin==via}};
    // Depth first, no recursion. A return along the incoming edge is
    // distinct from transmission into every other incident edge.
    while (!stack.empty()) {
        auto& f=stack.back();
        const Link& e=link(f.arc);
        const bool forward=f.arc>0;
        if (!f.next) {
            if (++result.launched>o.max_paths)
                throw std::length_error("path budget exceeded, shorten horizon or increase floor");
            result.depth=std::max(result.depth,stack.size());
            if (std::abs(f.arc)==probe) {
                const double t=f.start+(forward?o.fraction:1-o.fraction)*e.seconds;
                if (t<=o.horizon_s) {
                    // Quantize only the final crossing, never propagation.
                    const auto tick=std::llround(t*1.e12);
                    auto [bin,first]=bins.try_emplace(tick);
                    // Use the very same delay for all groups in this bin,
                    // including at an interpolation sample boundary.
                    const auto time=first?t:bin->second.delay_s;
                    accumulate(bin->second,f,time);
                    if (o.reflections) accumulate(groups[{f.order,f.incident}][tick],f,time);
                    if (retain) {
                        Path path{t,f.gain,forward,f.via,{}};
                        path.edges.reserve(stack.size());
                        for (auto& w:stack) path.edges.push_back(w.arc);
                        result.paths.push_back(std::move(path));
                    }
                }
            }
        }
        const auto* node=end(f.arc);
        const double arrival=f.start+e.seconds;
        if (arrival>o.horizon_s || f.next==node->exits.size()) {
            stack.pop_back();
            continue;
        }
        const int out=node->exits[f.next++];
        const bool bounce=out==-f.arc;
        const double factor=bounce?reflection(f.arc):transmission(f.arc,node);
        const double gain=f.gain*factor;
        checked(gain);
        if (std::abs(gain)<=o.floor) { ++result.pruned; continue; }
        if (!result.returns.empty() && std::abs(out)!=probe &&
            arrival+link(out).seconds+end(out)->to_probe>padded) {
            ++result.outside_window;
            continue;
        }
        if (arrival<=f.start) throw std::overflow_error("unresolved edge travel time");
        stack.push_back({out,arrival,gain,f.via || node==via,f.order+bounce,bounce?f.arc:f.incident});
    }
    for (const auto& [tick,b]:bins) result.arrivals.push_back(b);
    for (const auto& [key,arrivals]:groups) {
        auto& group=result.groups.emplace_back(ReflectionGroup{key.first,key.second,{}});
        group.arrivals.reserve(arrivals.size());
        for (const auto& [tick,b]:arrivals) group.arrivals.push_back(b);
    }
    return result;
}

Reconstructed convolve(const Trace& trace,std::span<const double> input,double dt) {
    return convolve(trace.arrivals,trace.probe_z,input,dt);
}

Reconstructed convolve(std::span<const Arrival> arrivals,double probe_z,
                       std::span<const double> input,double dt) {
    const auto n=input.size();
    require(n && dt>0 && std::isfinite(n*dt) && probe_z>0 && std::isfinite(probe_z),
            "invalid drive or probe impedance");
    for (double x:input) checked(x);
    Reconstructed y{Series(n),Series(n),Series(n),Series(n)};
    for (const auto& a:arrivals) {
        require(a.delay_s>=0 && std::isfinite(a.delay_s),"invalid arrival delay");
        double lag=a.delay_s/dt;
        if (lag>=n) continue;
        if (std::abs(lag-std::round(lag))<1.e-10) lag=std::round(lag);
        for (auto i=static_cast<std::size_t>(std::ceil(lag));i<n;++i) {
            const double pos=i-lag;
            const auto j=static_cast<std::size_t>(pos);
            const double p=std::lerp(input[j],input[std::min(j+1,n-1)],pos-j);
            y.pf[i]+=p*a.forward;
            y.pb[i]+=p*a.backward;
            y.via_p[i]+=p*(a.via_forward+a.via_backward);
        }
    }
    for (std::size_t i=0;i<n;++i) {
        y.q[i]=(y.pf[i]-y.pb[i])/probe_z;
        checked(std::abs(y.q[i])+std::abs(y.pf[i])+std::abs(y.pb[i])+std::abs(y.via_p[i]));
    }
    return y;
}
} // namespace eon::wave
