#pragma once
#include <eonwave/tracking.hpp>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>

namespace eon::wave::tracking_detail {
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
inline void require(bool ok,const char* message) {
    if (!ok) throw std::invalid_argument(message);
}
inline void checked(double x) {
    if (!std::isfinite(x)) throw std::overflow_error("wave tracking overflow");
}

// Arc numbers are signed, one-based indices into the original input.
struct Graph {
    std::map<std::string,Node> nodes;
    std::vector<Link> links;
    int source=0,probe=0,downstream=0;
    Node* origin=nullptr;
    const Link& link(int arc) const { return links[std::abs(arc)-1]; }
    Node* end(int arc) const { return arc>0?link(arc).to:link(arc).from; }
    Graph(const Graph&)=delete;
    Graph& operator=(const Graph&)=delete;
    Graph(std::span<const TrackEdge> graph,const TrackSettings& o) {
        require(o.horizon_s>0 && o.horizon_s<=1.e6 && o.fraction>=0 && o.fraction<=1 &&
                o.floor>=0 && o.floor<1 && o.max_paths>0,"invalid tracking bounds");
        require(!graph.empty() && graph.size()<std::numeric_limits<int>::max(),"invalid graph size");
        std::set<std::string> ids;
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
        origin=link(source).from;
        require(origin->exits.size()==1,"source edge must start at an external node");
        require(!o.via || nodes.contains(*o.via),"unknown via node");
        std::set<Node*> reached{origin};
        std::vector<Node*> queue{origin};
        for (std::size_t i=0;i<queue.size();++i)
            for (int arc:queue[i]->exits)
                if (reached.insert(end(arc)).second) {
                    if (std::abs(arc)==probe) downstream=arc;
                    queue.push_back(end(arc));
                }
        require(reached.size()==nodes.size(),"disconnected network");
    }
};
} // namespace eon::wave::tracking_detail
