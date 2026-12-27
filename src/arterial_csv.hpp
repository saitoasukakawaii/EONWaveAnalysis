#pragma once
#include "csv.hpp"
#include <eonwave/periodic.hpp>
#include <map>

namespace eon::wave::csv {
inline void set_profile(auto& model,const std::string& value) {
    if (value=="womersley") model.friction=Friction::womersley;
    else {
        model.profile=number(value);
        model.friction=Friction::fixed_profile;
    }
}

inline std::ostream& write_profile(std::ostream& out,const auto& model) {
    if (model.friction==Friction::womersley) return out<<"womersley";
    return out<<model.profile;
}

inline void walls(const char* path,LinearModel& model) {
    Csv csv(path);
    if (csv.header!=Row{"id","wall_time_s"}) throw std::invalid_argument("invalid wall header");
    Row row;
    while (csv.read(row))
        if (!model.wall_overrides_s.emplace(row[0],number(row[1])).second)
            throw std::invalid_argument("duplicate wall segment");
}

struct TreeLabels {
    double inlet_reflection=0;
    std::vector<std::string> nodes;
};
template<class Path>
inline std::vector<Station> geometry(const Path& path,TreeLabels* labels=nullptr) {
    Csv csv(path);
    if (csv.header!=Row{"id","from","to","length_m","area_m2","c_m_s","c_source","r_from","r_to"})
        throw std::invalid_argument("invalid graph header");
    Row row;
    std::vector<Station> tree;
    std::map<std::string,std::size_t> nodes;
    while (csv.read(row)) {
        if (row[0].empty() || row[0]=="root" || row[1].empty() || row[2].empty() ||
            row[0].find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-")!=std::string::npos)
            throw std::invalid_argument("invalid edge or node id");
        Vessel v{number(row[4]),number(row[5]),row[6]};
        if (tree.empty()) {
            tree.push_back({"root",{},0,v,{}});
            nodes.emplace(row[1],0);
            if (labels) {
                labels->nodes={row[1]};
                labels->inlet_reflection=row[7].empty()?0:number(row[7]);
                row[7].clear();
            }
        }
        if (!nodes.contains(row[1]) || nodes.contains(row[2]) ||
            (tree.size()>1 && !nodes.at(row[1])))
            throw std::invalid_argument("expected a parent-first tree with a single inlet");
        if ((!row[7].empty() && number(row[7])!=0) || (!row[8].empty() && number(row[8])!=0))
            throw std::invalid_argument("remove nonzero tracking boundary coefficients");
        nodes.emplace(row[2],tree.size());
        if (labels) labels->nodes.push_back(row[2]);
        tree.push_back({row[0],nodes.at(row[1]),number(row[3]),v,{}});
    }
    if (tree.size()<2) throw std::invalid_argument("missing arteries");
    return tree;
}

template<class Edge,class Path>
inline std::vector<RCR> terminals(const Path& path,std::vector<Edge>& tree,const std::string& mode,double rho) {
    Csv csv(path);
    Row header{"id","r_pa_s_m3"};
    if (mode=="explicit") header={"id","rp_pa_s_m3","rd_pa_s_m3","c_m3_pa"};
    else if (mode!="pure") header.push_back("c_m3_pa");
    if (csv.header!=header) throw std::invalid_argument("invalid load header");
    std::vector<RCR> loads;
    Row row;
    while (csv.read(row)) {
        auto it=std::find_if(tree.begin(),tree.end(),[&](const auto& s){return s.id==row[0];});
        if (it==tree.end()) throw std::invalid_argument("unknown load id");
        if (mode=="pure") {
            if constexpr (requires { it->load; }) {
                if (it->load) throw std::invalid_argument("duplicate terminal");
                it->load=number(row[1]);
                continue;
            } else throw std::invalid_argument("pure load unsupported here");
        }
        if (mode=="explicit") {
            loads.push_back({row[0],number(row[1]),number(row[2]),number(row[3])});
            continue;
        }
        const double z=it->vessel.impedance(rho);
        const double rd=number(row[1])-(mode=="total"?z:0);
        loads.push_back({row[0],z,rd,number(row[2])});
    }
    return loads;
}

// The same prescribed-load baseline is used by both periodic controls
// and both states of an inverse fit.
struct OperatingWall {
    Scalar reference;
    WallUpdate mode=WallUpdate::equilibrated;
    MeanWallResult state{};
    void set(const std::string& flag,const char* value) {
        if (reference) throw std::invalid_argument("supply only one wall reference");
        reference=number(value);
        mode=flag=="--mean-wall"?WallUpdate::equilibrated:WallUpdate::single;
    }
    void apply(std::vector<Station>& tree,const std::vector<RCR>& loads,
               const Series& q,double dt,const LinearModel& model) {
        if (reference) state=linearize_mean_wall(tree,loads,q,dt,model,*reference,mode);
    }
    void write(const std::filesystem::path& dir,const std::vector<Station>& tree,
               const std::vector<RCR>& loads,const char* source) const {
        if (!reference) return;
        auto file=output(dir/"operating.csv");
        file<<"id,area_m2,c_m_s,reference_pa\n";
        for (std::size_t i=1;i<tree.size();++i)
            file<<tree[i].id<<','<<tree[i].vessel.area_m2<<','<<tree[i].vessel.speed_m_s<<','<<*reference<<'\n';
        file.close();
        // Keep node names and the original proximal resistance when replaying.
        Csv graph(source);
        Row row;
        auto edges=output(dir/"operating-tree.csv");
        edges<<"id,from,to,length_m,area_m2,c_m_s,c_source,r_from,r_to\n";
        for (std::size_t i=1;i<tree.size();++i) {
            if (!graph.read(row) || row[0]!=tree[i].id) throw std::runtime_error("graph changed during calculation");
            edges<<row[0]<<','<<row[1]<<','<<row[2]<<','<<row[3]<<','<<tree[i].vessel.area_m2<<','
                 <<tree[i].vessel.speed_m_s<<",mean-wall,"<<row[7]<<','<<row[8]<<'\n';
        }
        edges.close();
        auto baseline=output(dir/"baseline.csv");
        if (loads.empty()) {
            baseline<<"id,r_pa_s_m3\n";
            for (const auto& s:tree) if (s.load) baseline<<s.id<<','<<*s.load<<'\n';
        } else {
            baseline<<"id,rp_pa_s_m3,rd_pa_s_m3,c_m3_pa\n";
            for (const auto& r:loads)
                baseline<<r.id<<','<<r.proximal<<','<<r.distal<<','<<r.compliance<<'\n';
        }
        baseline.close();
        auto check=output(dir/"equilibrium.csv");
        check<<"id,method,updates,mean_mid_pa,radius_ratio,target_ratio,max_relative_residual\n";
        for (std::size_t i=1;i<tree.size();++i)
            check<<tree[i].id<<','<<(mode==WallUpdate::single?"single":"equilibrated")<<','
                 <<state.updates<<','<<state.mean_pressure_pa[i]<<','<<state.radius_ratio[i]<<','
                 <<state.target_ratio[i]<<','<<state.relative_residual<<'\n';
        check.close();
    }
    void report(std::ostream& out) const {
        if (reference)
            out<<"\nSquare-root wall at baseline mean pressure, reference "<<*reference
               <<" Pa. "<<state.updates<<" updates, maximum relative radius residual "
               <<state.relative_residual<<". Geometry and proximal loads held fixed thereafter. "
                 "Replay operating-tree.csv with baseline.csv or the estimated loads using "
                 "the same physical parameters and no further wall update. See equilibrium.csv.\n";
    }
};

inline void topology(const std::filesystem::path& dir,const std::vector<Station>& tree) {
    // Split each segment at the true measurement site. Keep unmeasured
    // bifurcations in the exported topology to preserve lengths and delays.
    auto t=output(dir/"tree.csv");
    t<<"id,parent,length_m,area_m2,c_m_s,c_source,load_pa_s_m3\n";
    for (std::size_t i=0;i<tree.size();++i) {
        auto& s=tree[i];
        auto write=[&](std::string id,std::string parent,Scalar load={}) {
            t<<id<<','<<parent<<','<<s.length_m/2<<','<<s.vessel.area_m2<<','
             <<s.vessel.speed_m_s<<','<<s.vessel.speed_source<<',';
            if (load) t<<*load;
            t<<'\n';
        };
        if (!i) write("root","");
        else {
            write("m"+s.id,*s.parent?"d"+tree[*s.parent].id:"root");
            write("d"+s.id,"m"+s.id,s.load);
        }
    }
    t.close();
}

} // namespace eon::wave::csv
