#include "tracking_graph.hpp"
#include <algorithm>
#include <array>

namespace eon::wave {
namespace {
using namespace tracking_detail;

// Each directed delay line stores pressure launched from one end.
// Reading at the probe never feeds back into the propagation delays.
struct Line {
    Series history;
    double lag,arrival=0;
    double read(std::size_t k,double delay) const {
        const auto whole=static_cast<std::size_t>(delay);
        if (whole>k) return 0;
        const auto j=(k-whole)%history.size();
        const auto prior=j?j-1:history.size()-1;
        return std::lerp(history[j],whole==k?0.:history[prior],delay-whole);
    }
    void put(std::size_t k,double value) {
        checked(value);
        history[k%history.size()]=value;
    }
};

// G(s) = G_high + (G_dc - G_high)/(1 + s tau). The state is low-pass filtered
// incident pressure. Integrate exactly between linearly varying samples.
struct Filter {
    double prompt,slow,b,a,previous=0,state=0;
    double step(double incoming) {
        state+=b*(previous-state)+a*(incoming-previous);
        previous=incoming;
        return prompt*incoming+slow*state;
    }
};
struct Outlet {
    int incident;
    Filter filter;
    Series emission;
};
enum class Run { matched, once, full, replay };

Reconstructed zeros(std::size_t n) { return {Series(n),Series(n),Series(n),{}}; }
} // namespace

RcrTrace track_rcr(std::span<const TrackEdge> edges,const TrackSettings& o,
                   std::span<const RCR> loads,std::span<const double> input,
                   double dt,std::size_t substeps) {
    using namespace tracking_detail;
    const Graph graph(edges,o);
    require(!o.via,"RCR tracking does not support via");
    const auto n=input.size();
    require(n>=2 && dt>0 && (n-1)*dt<=o.horizon_s*(1+1e-12),"invalid RCR drive duration");
    require(substeps>0 && substeps<=(std::numeric_limits<std::size_t>::max()-1)/(n-1),
            "invalid substeps");
    for (double x:input) checked(x);
    const auto steps=(n-1)*substeps+1;
    const double h=dt/substeps;
    require(h>0,"substep underflow");
    std::vector<std::array<Line,2>> tubes(edges.size());
    auto wave=[&](int arc)->Line& { return tubes[std::abs(arc)-1][arc<0]; };
    for (std::size_t i=0;i<tubes.size();++i) {
        const double lag=graph.links[i].seconds/h;
        require(lag>=1-1e-12 && lag<1.e12,
                "need at least one substep per vessel transit, increase --substeps or check units");
        const auto capacity=std::min(steps,static_cast<std::size_t>(lag)+2);
        for (auto& line:tubes[i]) line={Series(capacity),std::max(1.,lag)};
    }
    RcrTrace result{};
    result.probe_z=1/graph.link(graph.probe).y;
    std::map<std::string,RCR> sites;
    for (const auto& load:loads) {
        load.impedance(0);
        require(sites.emplace(load.id,load).second,"duplicate RCR id");
    }
    std::vector<const Node*> junctions;
    std::vector<Outlet> outlets;
    for (const auto& [name,node]:graph.nodes) {
        if (&node==graph.origin) continue;
        if (!node.reflection) { junctions.push_back(&node); continue; }
        require(*node.reflection==0,"set outlet coefficients to zero when supplying RCR loads");
        const int arc=-node.exits.front();
        const auto& edge=edges[std::abs(arc)-1];
        auto it=sites.find(edge.id);
        require(it!=sites.end(),"missing RCR for outlet edge");
        const auto& r=it->second;
        const double z=edge.vessel.impedance(o.rho), sum=r.proximal+z;
        const double hi=(r.proximal-z)/sum, dc=(r.proximal+r.distal-z)/(sum+r.distal);
        const double tau=r.compliance/(1/sum+1/r.distal),x=h/tau;
        require(x>0 && std::isfinite(x) && std::isfinite(sum+r.distal),"invalid RCR time constant");
        const double b=-std::expm1(-x),a=x<1e-4?x*(.5-x*(1./6-x/24)):1-b/x;
        result.terminals.push_back({r,arc,z,hi,dc,tau,{}});
        outlets.push_back({arc,{hi,dc-hi,b,a},Series(steps)});
        sites.erase(it);
    }
    require(sites.empty() && !outlets.empty(),"RCR requires one load per outlet edge");

    // The matched run records the first emission without launching it.
    // Replaying emissions into the matched network keeps every junction
    // and inlet reflection while excluding later peripheral reflections.
    auto march=[&](Run run,int selected=0) {
        const bool driven=run==Run::full || run==Run::matched;
        for (auto& port:outlets) port.filter.previous=port.filter.state=0;
        auto y=zeros(n);
        for (std::size_t k=0;k<steps;++k) {
            // read() treats negative times as zero, so prior runs' buffer
            // contents cannot enter this run.
            for (auto& pair:tubes) for (auto& line:pair)
                line.arrival=line.read(k,line.lag);
            const auto j=k/substeps;
            const auto drive=driven?std::lerp(input[j],input[std::min(j+1,n-1)],
                                              double(k%substeps)/substeps):0.;
            wave(graph.source).put(k,drive+*graph.origin->reflection*wave(-graph.source).arrival);
            for (auto* node:junctions) {
                double p=0;
                for (int out:node->exits)
                    p+=2*(graph.link(out).y/node->y)*wave(-out).arrival;
                for (int out:node->exits)
                    wave(out).put(k,p-wave(-out).arrival);
            }
            for (auto& port:outlets) {
                if (driven) port.emission[k]=port.filter.step(wave(port.incident).arrival);
                const bool emit=run==Run::full || run==Run::once || port.incident==selected;
                wave(-port.incident).put(k,emit?port.emission[k]:0.);
            }
            if (k%substeps) continue;
            const double lag=wave(graph.probe).lag;
            y.pf[j]=wave(graph.probe).read(k,o.fraction*lag);
            y.pb[j]=wave(-graph.probe).read(k,(1-o.fraction)*lag);
            y.q[j]=(y.pf[j]-y.pb[j])/result.probe_z;
            checked(std::abs(y.pf[j])+std::abs(y.pb[j])+std::abs(y.q[j]));
        }
        return y;
    };
    result.conduit=march(Run::matched);
    result.single=march(Run::once);
    result.total=march(Run::full);
    result.repeated=zeros(n);
    for (auto member:{&Reconstructed::pf,&Reconstructed::pb,&Reconstructed::q}) {
        for (std::size_t i=0;i<n;++i) {
            auto& value=(result.repeated.*member)[i];
            value=(result.total.*member)[i]-(result.conduit.*member)[i]-(result.single.*member)[i];
            checked(value);
        }
    }
    if (o.reflections) for (auto& site:result.terminals) site.last=march(Run::replay,site.incident);
    return result;
}
} // namespace eon::wave
