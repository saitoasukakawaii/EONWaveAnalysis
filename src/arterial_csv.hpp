#pragma once
#include "csv.hpp"
#include <eonwave/periodic.hpp>
#include <map>

namespace eon::wave::csv {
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
