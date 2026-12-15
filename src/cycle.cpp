#include <eonwave/periodic.hpp>
#include "csv.hpp"
#include <iostream>
#include <map>
#include <string_view>

namespace fs=std::filesystem;
using namespace eon::wave;
using namespace eon::wave::csv;
namespace {
constexpr auto usage="eon-periodic GRAPH.csv LOADS.csv INFLOW.csv NEW_DIR --resistance total|distal\n"
    "  [--rho KG_M3] [--mu PA_S] [--profile GAMMA] [--pout PA] [--bins N]\n";

std::vector<Station> geometry(const char* path) {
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
        }
        if (!nodes.contains(row[1]) || nodes.contains(row[2]) ||
            (tree.size()>1 && !nodes.at(row[1])))
            throw std::invalid_argument("expected a parent-first tree with a single inlet");
        if ((!row[7].empty() && number(row[7])!=0) || (!row[8].empty() && number(row[8])!=0))
            throw std::invalid_argument("remove nonzero tracking boundary coefficients");
        nodes.emplace(row[2],tree.size());
        tree.push_back({row[0],nodes.at(row[1]),number(row[3]),v,{}});
    }
    if (tree.size()<2) throw std::invalid_argument("missing arteries");
    return tree;
}

std::vector<RCR> terminals(const char* path,const std::vector<Station>& tree,bool total,double rho) {
    Csv csv(path);
    if (csv.header!=Row{"id","r_pa_s_m3","c_m3_pa"}) throw std::invalid_argument("invalid load header");
    std::vector<RCR> loads;
    Row row;
    while (csv.read(row)) {
        auto it=std::find_if(tree.begin(),tree.end(),[&](const auto& s){return s.id==row[0];});
        if (it==tree.end()) throw std::invalid_argument("unknown load id");
        const double z=it->vessel.impedance(rho);
        const double rd=number(row[1])-(total?z:0);
        loads.push_back({row[0],z,rd,number(row[2])});
    }
    return loads;
}

void topology(const fs::path& dir,const std::vector<Station>& tree) {
    // Split each segment at the true measurement site. Keep unmeasured
    // bifurcations in the exported topology to preserve lengths and delays.
    auto t=output(dir/"tree.csv");
    t<<"id,parent,length_m,area_m2,c_m_s,c_source,load_pa_s_m3\n";
    for (std::size_t i=0;i<tree.size();++i) {
        auto& s=tree[i];
        auto write=[&](std::string id,std::string parent) {
            t<<id<<','<<parent<<','<<s.length_m/2<<','<<s.vessel.area_m2<<','
             <<s.vessel.speed_m_s<<','<<s.vessel.speed_source<<",\n";
        };
        if (!i) write("root","");
        else {
            write("m"+s.id,*s.parent?"d"+tree[*s.parent].id:"root");
            write("d"+s.id,"m"+s.id);
        }
    }
    t.close();
}

void signals(const fs::path& path,const PeriodicSolution& sol,const std::vector<Station>& tree,
             const Series& t) {
    auto stream=output(path);
    stream<<"t";
    std::vector<std::pair<Series,Series>> fields;
    for (std::size_t i=0;i<tree.size();++i) {
        auto id=i?"m"+tree[i].id:"root";
        stream<<','<<id<<"_mid_p,"<<id<<"_mid_q";
        fields.push_back(sol.signals(i));
    }
    stream<<'\n';
    for (std::size_t j=0;j<t.size();++j) {
        stream<<t[j];
        for (const auto& x:fields) stream<<','<<x.first[j]<<','<<x.second[j];
        stream<<'\n';
    }
    stream.close();
}
} // namespace

int main(int argc,char** argv) try {
    if (argc==2 && std::string_view(argv[1])=="--help") {std::cout<<usage;return 0;}
    if (argc<5) {std::cerr<<usage;return 2;}
    LinearModel model;
    unsigned bins=64;
    std::string mode;
    for (int i=5;i<argc;i+=2) {
        std::string arg=argv[i];
        if (i+1==argc) throw std::invalid_argument("missing option value");
        if (arg=="--rho") model.rho=number(argv[i+1]);
        else if (arg=="--mu") model.viscosity=number(argv[i+1]);
        else if (arg=="--profile") model.profile=number(argv[i+1]);
        else if (arg=="--pout") model.outflow_pa=number(argv[i+1]);
        else if (arg=="--bins") bins=number<unsigned>(argv[i+1]);
        else if (arg=="--resistance") mode=argv[i+1];
        else throw std::invalid_argument("unknown option "+arg);
    }
    if (mode!="total" && mode!="distal")
        throw std::invalid_argument("specify --resistance total or distal");
    fs::path dir=argv[4];
    if (fs::exists(dir)) throw std::runtime_error("output directory exists");
    auto tree=geometry(argv[1]);
    auto loads=terminals(argv[2],tree,mode=="total",model.rho);
    Csv input(argv[3]);
    if (input.header!=Row{"t","q_m3_s"}) throw std::invalid_argument("expected t,q_m3_s");
    Series times,q;
    Row row;
    while (input.read(row)) {
        times.push_back(number(row[0]));
        q.push_back(number(row[1]));
    }
    if (times.size()<3) throw std::invalid_argument("short cycle");
    const double dt=(times.back()-times.front())/(times.size()-1);
    for (std::size_t i=1;i<times.size();++i)
        if (std::abs(times[i]-times[i-1]-dt)>1.e-6*dt) throw std::invalid_argument("nonuniform cycle");
    const auto full=solve_periodic(tree,loads,q,dt,bins,model);
    auto control=tree;
    double y=0,cc=0,cp=0;
    for (auto& s:control) {
        const double z=s.vessel.impedance(model.rho);
        cc+=s.length_m/(z*s.vessel.speed_m_s);
        for (auto& a:loads) if (a.id==s.id) {
            s.load=z;
            y+=1/(a.proximal+a.distal);
            cp+=a.compliance*a.distal/(a.proximal+a.distal);
        }
    }
    const auto matched=solve_periodic(control,{},q,dt,bins,model);
    if (!fs::create_directories(dir)) throw std::runtime_error("output directory exists");
    topology(dir,tree);
    signals(dir/"full.csv",full,tree,times);
    signals(dir/"matched.csv",matched,tree,times);
    auto spectrum=output(dir/"harmonics.csv");
    spectrum<<"hz,id,p_mid_re,p_mid_im,q_mid_re,q_mid_im,p_end_re,p_end_im,q_end_re,q_end_im,zin_re,zin_im\n";
    for (auto& b:full.bins) for (std::size_t i=0;i<tree.size();++i) {
        const auto& x=b.fields[i];
        spectrum<<b.hz<<','<<tree[i].id;
        for (Complex v:{x.mid_p,x.mid_q,x.p,x.q,b.inlet_z}) spectrum<<','<<v.real()<<','<<v.imag();
        spectrum<<'\n';
    }
    spectrum.close();
    auto params=output(dir/"parameters.csv");
    params<<"rho,mu,profile,pout_pa,mode,fs_hz,bins,mean_q_m3_s,mean_root_pa,rt,cc,cp,ct,tau_s\n"
          <<model.rho<<','<<model.viscosity<<','<<model.profile<<','<<model.outflow_pa<<','<<mode
          <<','<<1/dt<<','<<bins<<','<<full.bins[0].fields[0].q.real()<<','<<full.bins[0].fields[0].p.real()
          <<','<<1/y<<','<<cc<<','<<cp<<','<<cc+cp<<','<<(cc+cp)/y<<'\n';
    params.close();
    auto rcr=output(dir/"rcr.csv");
    rcr<<"id,rp,rd,c\n";
    for (auto& a:loads) rcr<<"d"<<a.id<<','<<a.proximal<<','<<a.distal<<','<<a.compliance<<'\n';
    rcr.close();
    std::cout<<"Solved "<<tree.size()-1<<" segments, "<<loads.size()<<" outlets, "<<bins<<" harmonics\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr<<"eon-periodic: "<<e.what()<<'\n';
    return 1;
}
