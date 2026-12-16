// Finite-volume counterpart to the periodic 55-artery benchmark.
#include <eoncardio1d/LoadedNetwork.hpp>
#include <yaml-cpp/yaml.h>
#include "../src/arterial_csv.hpp"
#include <iostream>
#include <numbers>

namespace fs=std::filesystem;
using namespace eon::cardio1d;
using namespace eon::wave::csv;

int main(int argc,char** argv) try {
    if (argc!=7) throw std::invalid_argument("eon-wave-55 GRAPH LOADS INFLOW NEW_DIR BEATS REFINEMENT");
    const auto beats=number<unsigned>(argv[5]),refine=number<unsigned>(argv[6]);
    if (beats<2 || beats>100 || (refine!=1 && refine!=2))
        throw std::invalid_argument("expected 2..100 beats and refinement 1 or 2");
    constexpr double rho=1050,pd=10000;
    constexpr unsigned samples=1000;
    const unsigned stride=20*refine;
    const double dx=.004/refine,dt=.001/stride;
    auto tree=geometry(argv[1]);
    const auto rcr=terminals(argv[2],tree,"total",rho);
    if (tree.size()!=56 || rcr.size()!=28) throw std::invalid_argument("need 55 segments and 28 RCRs");
    eon::wave::scatter(tree,rho);
    Csv input(argv[3]);
    if (input.header!=Row{"t","q_m3_s"}) throw std::invalid_argument("expected t,q_m3_s");
    Row row;
    std::vector<double> drive;
    while (input.read(row)) {
        if (std::abs(number(row[0])-.001*drive.size())>1e-10)
            throw std::invalid_argument("inlet must start at 0 and use 1 ms spacing");
        drive.push_back(number(row[1]));
    }
    if (drive.size()!=samples) throw std::invalid_argument("need exactly 1000 samples");

    auto cfg=YAML::Load(R"(
blood: {rho: 1050, mu: 0.004, sigma: 0.5}
solver: {Period: 1, Ccfl: 0.5, couplingConservativeJunctions: true}
network: []
)");
    std::map<std::size_t,TerminalLoad> laws;
    std::vector<bool> branch(tree.size());
    for (std::size_t i=1;i<tree.size();++i) branch[*tree[i].parent]=true;
    unsigned cells=0;
    for (std::size_t i=1;i<tree.size();++i) {
        const auto& s=tree[i];
        const auto c=s.vessel.speed_m_s, radius=std::sqrt(s.vessel.area_m2/std::numbers::pi);
        // Odd cell counts put an actual cell centre at each midpoint.
        if (s.length_m/dx>100000) throw std::invalid_argument("check geometry length units");
        const auto count=static_cast<unsigned>(std::ceil(s.length_m/dx))|1u;
        cells+=count;
        YAML::Node v;
        v["label"]="m"+s.id;
        v["sn"]=*s.parent+1; v["tn"]=i+1;
        v["L"]=s.length_m; v["M"]=count; v["R0"]=radius; v["Pd"]=pd;
        v["h0"]=.1*radius; v["E"]=2*rho*c*c*.75/.1;
        if (i==1) v["inlet"]="external";
        for (const auto& r:rcr) if (r.id==s.id) {
            v["outletType"]="external";
            TerminalLoad load{r.proximal,r.distal,r.compliance,0};
            load.validate();
            if (branch[i] || !laws.emplace(i+1,load).second)
                throw std::invalid_argument("misplaced or duplicate terminal");
        }
        if (!branch[i] && !laws.contains(i+1)) throw std::invalid_argument("missing terminal");
        cfg["network"].push_back(v);
    }
    CoupledNetwork network(cfg);
    std::vector<Outlet> loads;
    std::size_t inlet=network.ports().size();
    for (const auto& port:network.ports()) {
        if (port.end==End::inlet) inlet=&port-network.ports().data();
        else loads.push_back({laws.at(port.node),pd,0});
    }
    if (inlet==network.ports().size() || loads.size()!=laws.size())
        throw std::runtime_error("unexpected ports");
    fs::path dir=argv[4];
    if (!fs::create_directories(dir)) throw std::invalid_argument("need new directory");
    topology(dir,tree);
    auto signals=output(dir/"full.csv"),history=output(dir/"beats.csv");
    signals<<"t";
    for (std::size_t i=0;i<tree.size();++i) {
        auto id=i?"m"+tree[i].id:"root";
        signals<<','<<id<<"_mid_p,"<<id<<"_mid_q,"<<id<<"_mid_area";
    }
    signals<<'\n';
    history<<"beat,cells,dt_s,root_min_pa,root_max_pa,root_mean_pa,root_change_pa,max_volume_residual_m3\n";
    std::vector<double> previous(samples);
    for (unsigned beat=1;beat<=beats;++beat) {
        double low=0,high=0,mean=0,change=0,residual=0;
        for (unsigned k=0;k<samples*stride;++k) {
            const unsigned j=k/stride;
            const double q=std::lerp(drive[j],drive[(j+1)%samples],double(k%stride)/stride);
            const auto x=advanceLoadedNetworkDirect(network,loads,dt,q);
            residual=std::max(residual,std::abs(x.step.volumeResidual));
            if (k%stride) continue;
            const auto& face=x.step.ports.at(inlet).fluxState;
            if (!j) low=high=face.pressure;
            low=std::min(low,face.pressure); high=std::max(high,face.pressure);
            mean+=face.pressure/samples;
            change=std::max(change,std::abs(face.pressure-previous[j]));
            previous[j]=face.pressure;
            if (beat!=beats) continue;
            signals<<.001*j<<','<<face.pressure<<','<<-face.outflow<<','<<face.area;
            const auto fields=network.committedFields();
            if (fields.size()+1!=tree.size()) throw std::runtime_error("missing artery");
            for (std::size_t i=1;i<tree.size();++i) {
                const auto& f=fields[i-1];
                const auto m=f.area.size()/2;
                if (f.label!="m"+tree[i].id || std::abs(f.positionM.at(m)-tree[i].length_m/2)>1e-9)
                    throw std::runtime_error("incorrect midpoint");
                signals<<','<<f.staticPressurePa.at(m)<<','<<f.flow.at(m)<<','<<f.area.at(m);
            }
            signals<<'\n';
        }
        history<<beat<<','<<cells<<','<<dt<<','<<low<<','<<high<<','<<mean<<',';
        if (beat>1) history<<change;
        history<<','<<residual<<std::endl;
        std::cout<<"beat "<<beat<<" mean root Pa "<<mean<<" change Pa "<<change<<std::endl;
    }
    signals.close();
    history.close();
    return 0;
} catch (const std::exception& e) {
    std::cerr<<"eon-wave-55: "<<e.what()<<'\n';
    return 1;
}
