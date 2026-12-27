#pragma once
#include <eonwave/graph.hpp>
#include <eonwave/harmonic_cycle.hpp>
#include "csv.hpp"
#include <limits>
#include <map>

namespace eon::wave::csv {
struct CycleOptions {
    double period{},atol{},rtol{};
    std::size_t samples{};
    TimeSymbol symbol=TimeSymbol::continuous;
    bool stepped() const { return symbol!=TimeSymbol::continuous; }
    HarmonicCycle grid(std::span<const GraphBin> bins) const {
        if (atol<0 || rtol<0 || rtol>1)
            throw std::invalid_argument("need nonnegative net tolerance and a relative tolerance in [0,1]");
        Series hz;
        for (const auto& b:bins) hz.push_back(b.hz);
        return HarmonicCycle(period,samples,hz,stepped()?CycleSampling::step_values:CycleSampling::continuous);
    }
};

inline void cycle_tables(const std::filesystem::path& dir,const Graph& graph,
                         const std::map<std::string,std::size_t>& ids,std::span<const GraphBin> bins,
                         const CycleOptions& options,const HarmonicCycle& grid,std::ostream& report) {
    auto nodes=output(dir/"node_cycle.csv"),edges=output(dir/"segment_cycle.csv");
    auto links=output(dir/"link_cycle.csv"),volumes=output(dir/"volumes.csv");
    nodes<<"node,t,p_pa,q_source_m3_s,q_terminal_m3_s\n";
    edges<<"id,t,q_start_m3_s,q_end_m3_s\n";
    links<<"id,t,delta_p_pa,exchange_m3_s,storage_m3_s,displacement_m3\n";
    volumes<<"kind,id,from,to,forward_m3,reverse_m3,net_m3,split_bound_m3,threshold_m3,direction\n";
    const auto coefficients=[&](auto extract) {
        std::vector<Complex> v;
        v.reserve(bins.size());
        for (const auto& b:bins) v.push_back(extract(b));
        return v;
    };
    const auto time=[&](std::size_t j){return grid.period_s()*(double(j)/grid.size());};
    double scale=0;
    for (std::size_t h=0;h<bins.size();++h) {
        const auto weight=!h || 2*grid.harmonics()[h]==grid.size()?1:2;
        for (auto value:bins[h].source) scale+=std::abs(value)*weight;
    }
    const double guard=grid.period_s()*(bins.front().response.max_imbalance_m3_s+
                                       64*std::numeric_limits<double>::epsilon()*scale);
    auto record=[&](const char* kind,const std::string& id,const std::string& from,const std::string& to,
                    const FlowCycle& v,bool closed=false) {
        const double threshold=guard+options.atol+
            options.rtol*(v.forward_m3+v.reverse_m3+2*v.split_bound_m3);
        if (!std::isfinite(threshold)) throw std::overflow_error("invalid net volume threshold");
        const char* label=closed?"closed":std::abs(v.net_m3)<=threshold?"unresolved":
                          v.net_m3>0?"forward":"reverse";
        volumes<<kind<<','<<id<<','<<from<<','<<to<<','<<v.forward_m3<<','<<v.reverse_m3<<','
               <<v.net_m3<<','<<v.split_bound_m3<<','<<threshold<<','<<label<<'\n';
    };
    std::map<std::string,std::size_t> loads;
    for (std::size_t j=0;j<graph.loads.size();++j) loads.emplace(graph.loads[j].id,j);
    for (std::size_t i=0;i<graph.nodes.size();++i) {
        const auto& id=graph.nodes[i];
        const auto p=grid.synthesize(coefficients([&](const auto& b){return b.response.pressure[i];}));
        const auto source=coefficients([&](const auto& b){return b.source[i];});
        const auto injected=grid.flow(source);
        if (std::any_of(source.begin(),source.end(),[](Complex z){return z!=Complex{};}))
            record("source",id,"",id,injected);
        Series terminal(grid.size());
        if (loads.contains(id)) {
            const auto j=loads.at(id);
            auto q=grid.flow(coefficients([&](const auto& b){return b.response.terminal[j];}));
            record("terminal",id,id,"",q);
            terminal=std::move(q.samples);
        }
        for (std::size_t j=0;j<grid.size();++j)
            nodes<<id<<','<<time(j)<<','<<p[j]<<','<<injected.samples[j]<<','<<terminal[j]<<'\n';
    }
    for (std::size_t i=0;i<graph.segments.size();++i) {
        const auto& s=graph.segments[i];
        const auto a=grid.flow(coefficients([&](const auto& b){return b.response.flow[i].start;}));
        const auto b=grid.flow(coefficients([&](const auto& x){return x.response.flow[i].end;}));
        record("segment_start",s.id,s.start,s.end,a);
        record("segment_end",s.id,s.start,s.end,b);
        for (std::size_t j=0;j<grid.size();++j)
            edges<<s.id<<','<<time(j)<<','<<a.samples[j]<<','<<b.samples[j]<<'\n';
    }
    for (std::size_t i=0;i<graph.links.size();++i) {
        const auto& s=graph.links[i];
        const auto a=ids.at(s.start),b=ids.at(s.end);
        const auto dp=grid.synthesize(coefficients([&](const auto& x){
            return x.response.pressure[a]-x.response.pressure[b];
        }));
        const auto q=grid.flow(coefficients([&](const auto& x){return x.response.links[i].exchange;}));
        const auto storage=grid.synthesize(coefficients([&](const auto& x){return x.response.links[i].storage;}));
        record("exchange",s.id,s.start,s.end,q,!s.resistance);
        for (std::size_t j=0;j<grid.size();++j) {
            const double volume=dp[j]*s.compliance;
            if (!std::isfinite(volume)) throw std::overflow_error("invalid displacement");
            links<<s.id<<','<<time(j)<<','<<dp[j]<<','<<q.samples[j]<<','<<storage[j]<<','<<volume<<'\n';
        }
    }
    nodes.close();
    edges.close();
    links.close();
    volumes.close();
    report<<"\nHalf-open cycle of "<<grid.period_s()<<" s, "<<grid.size()<<" samples. ";
    if (options.stepped()) {
        auto step=output(dir/"step_power.csv");
        step<<"hz,weight,link_step_w,terminal_step_w\n";
        for (std::size_t h=0;h<bins.size();++h) {
            const auto& p=bins[h].response.power;
            step<<bins[h].hz<<','<<(!h || 2*h==grid.size()?1:2)<<','
                <<p.link_step_w<<','<<p.terminal_step_w<<'\n';
        }
        step.close();
        report<<"Periodic "<<(options.symbol==TimeSymbol::backward_euler?"backward Euler":"BDF2")
              <<" on the sample grid. Forward and reverse volumes sum the positive and negative "
                "parts at step endpoints times dt. The zero split bound refers to this discrete sum only. "
                "step_power.csv separates numerical dissipation already included in link and RCR powers. "
                "Segment losses still include time discretization. ";
    } else {
        report<<"Unlisted harmonics are zero. Forward and reverse volumes in m^3 are nonnegative "
                "integrals of the periodic linear interpolant, including zero crossings. "
                "The split bound covers interpolation of the retained harmonics only. ";
    }
    report<<"Net volume comes directly from DC. Exchange excludes storage. "
          "Displacement is the volume gained by the starting side relative to equal pressures. "
          "Unresolved direction uses absolute tolerance "<<options.atol<<" m^3 plus "
          <<options.rtol<<" times an upper bound on gross volume and numerical guard "<<guard
          <<" m^3. This guard does not quantify physical uncertainty.\n";
}
} // namespace eon::wave::csv
