#pragma once
#include <eonwave/inverse.hpp>
#include "arterial_csv.hpp"
#include <set>

namespace eon::wave::layout {
using namespace csv;
struct Sensors {
    Row names;
    std::vector<Measurement> channels;
};

inline Sensors read(const char* path,const std::vector<Station>& tree) {
    Csv file(path);
    if (file.header!=Row{"channel","scale"}) throw std::invalid_argument("expected channel,scale");
    Sensors sensors;
    std::set<std::string> unique;
    Row row;
    while (file.read(row)) {
        const bool flow=row[0].ends_with("_mid_q");
        std::size_t i=0;
        for (;i<tree.size();++i) {
            const auto id=i?"m"+tree[i].id:"root";
            if (row[0]==id+(flow?"_mid_q":"_mid_p")) break;
        }
        if (i==tree.size() || (i==0 && flow))
            throw std::invalid_argument("expected an independent pressure or flow channel: "+row[0]);
        const double scale=number(row[1]);
        if (!(scale>0) || !unique.insert(row[0]).second)
            throw std::invalid_argument("invalid or duplicate observation channel");
        sensors.channels.push_back({i,flow,scale,{},{}});
        sensors.names.push_back(row[0]);
    }
    if (sensors.names.empty()) throw std::invalid_argument("empty sensor pool");
    return sensors;
}

// One linearization about estimated baseline mean pressure, at fixed
// baseline RCRs. Reference pressure and outlet pressure are independent.
inline void mean_wall(std::vector<Station>& tree,const std::vector<RCR>& loads,
                      const Series& q,double dt,const LinearModel& model,double reference) {
    const auto mean=solve_periodic(tree,loads,q,dt,0,model);
    for (std::size_t i=1;i<tree.size();++i) {
        auto& v=tree[i].vessel;
        const double s=1+(mean.bins.front().fields[i].mid_p.real()-reference)/
                         (2*model.rho*v.speed_m_s*v.speed_m_s);
        if (!(s>0 && std::isfinite(s))) throw std::invalid_argument("invalid wall reference pressure");
        v.area_m2*=s*s;
        v.speed_m_s*=std::sqrt(s);
    }
    tree[0].vessel=tree[1].vessel;
}

inline void write_geometry(const std::filesystem::path& dir,const std::vector<Station>& tree,
                           double reference,const std::vector<RCR>& loads,const char* source) {
    auto file=output(dir/"operating.csv");
    file<<"id,area_m2,c_m_s,reference_pa\n";
    for (std::size_t i=1;i<tree.size();++i)
        file<<tree[i].id<<','<<tree[i].vessel.area_m2<<','<<tree[i].vessel.speed_m_s<<','<<reference<<'\n';
    file.close();
    // Keep node names and the original proximal resistance when replaying.
    Csv graph(source);
    Row row;
    auto edges=output(dir/"operating-tree.csv");
    edges<<"id,from,to,length_m,area_m2,c_m_s,c_source,r_from,r_to\n";
    for (std::size_t i=1;i<tree.size();++i) {
        if (!graph.read(row) || row[0]!=tree[i].id) throw std::runtime_error("graph changed during inference");
        edges<<row[0]<<','<<row[1]<<','<<row[2]<<','<<row[3]<<','<<tree[i].vessel.area_m2<<','
             <<tree[i].vessel.speed_m_s<<",mean-wall,"<<row[7]<<','<<row[8]<<'\n';
    }
    edges.close();
    auto baseline=output(dir/"baseline.csv");
    baseline<<"id,rp_pa_s_m3,rd_pa_s_m3,c_m3_pa\n";
    for (const auto& r:loads) baseline<<r.id<<','<<r.proximal<<','<<r.distal<<','<<r.compliance<<'\n';
    baseline.close();
}

// Predict the separation of the first two fitted hypotheses at unused
// channels. This function never reads any unselected observation.
inline void suggest(const std::filesystem::path& dir,const PairResult& result,const Sensors& pool,
                    const Sensors& used,const std::vector<Station>& tree,const std::vector<RCR>& loads,
                    const Series& q,double dt,const InverseOptions& o) {
    if (result.ranking.empty()) return;
    auto alternative=result.ranking.front();
    if (alternative.exchangeable) {
        std::swap(alternative.first.rd_factor,alternative.second.rd_factor);
        std::swap(alternative.first.c_factor,alternative.second.c_factor);
    } else if (result.ranking.size()>1) alternative=result.ranking[1];
    else return;
    auto solve=[&](const PairFit& pair) {
        auto trial=loads;
        for (auto& r:trial) for (const auto* fit:{&pair.first,&pair.second}) if (r.id==fit->id) {
            r.distal*=fit->rd_factor;
            r.compliance*=fit->c_factor;
        }
        return solve_periodic(tree,trial,q,dt,o.harmonics,o.model);
    };
    const auto first=solve(result.ranking[0]),second=solve(alternative);
    std::vector<std::pair<double,std::size_t>> scores;
    for (std::size_t j=0;j<pool.names.size();++j) {
        if (std::find(used.names.begin(),used.names.end(),pool.names[j])!=used.names.end()) continue;
        const auto& ch=pool.channels[j];
        double energy=0;
        for (std::size_t h=o.include_mean?0:1;h<first.bins.size();++h) {
            const auto& a=first.bins[h].fields[ch.station];
            const auto& b=second.bins[h].fields[ch.station];
            energy+=(h?2.:1.)*std::norm((ch.flow?a.mid_q-b.mid_q:a.mid_p-b.mid_p)/ch.scale);
        }
        if (!std::isfinite(energy)) throw std::overflow_error("invalid separation");
        scores.emplace_back(std::sqrt(energy),j);
    }
    std::stable_sort(scores.begin(),scores.end(),[](auto a,auto b){return a.first>b.first;});
    auto file=output(dir/"suggestions.csv");
    file<<"channel,scale,separation_rms\n";
    for (auto [score,j]:scores) file<<pool.names[j]<<','<<pool.channels[j].scale<<','<<score<<'\n';
    file.close();
    if (scores.empty() || scores.front().first<1.) return;
    auto next=output(dir/"augmented.csv");
    next<<"channel,scale\n";
    for (std::size_t i=0;i<used.names.size();++i) next<<used.names[i]<<','<<used.channels[i].scale<<'\n';
    const auto j=scores.front().second;
    next<<pool.names[j]<<','<<pool.channels[j].scale<<'\n';
    next.close();
}
} // namespace eon::wave::layout
