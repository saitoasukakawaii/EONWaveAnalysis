// Independent finite-volume check of the 55-vessel conduit impulse response.
// Read the published geometry, not any transfer coefficients from the tracker.
#include <eoncardio1d/LoadedNetwork.hpp>
#include <yaml-cpp/yaml.h>
#include "../src/csv.hpp"
#include <iostream>
#include <numbers>
#include <map>

using namespace eon::cardio1d;
using namespace eon::wave::csv;
namespace fs=std::filesystem;

int main(int argc,char** argv) try {
    if (argc!=4 && argc!=5) throw std::invalid_argument("arteries GRAPH RESOLUTION NEW_DIR [matched|TOTAL_RCR.csv]");
    const int refinement=number<int>(argv[2]);
    if (refinement!=1 && refinement!=2) throw std::invalid_argument("expected 1 or 2");
    constexpr double rho=1050,pd=10000;
    const double dx=.002/refinement,dt=.000025/refinement;
    auto cfg=YAML::Load(R"(
blood: {rho: 1050, mu: 0, sigma: 0.5}
solver: {Period: 0.8, Ccfl: 0.5, couplingConservativeJunctions: true}
network: []
)");
    Csv data(argv[1]);
    Row r;
    std::map<std::size_t,TerminalLoad> terminal;
    // The extended half-second comparison uses all-matched outlets or
    // published total resistances. Read these independently of the tracker.
    std::map<std::string,std::pair<double,double>> parameters;
    const bool rcr=argc==5 && std::string(argv[4])!="matched";
    if (rcr) {
        Csv file(argv[4]);
        if (file.header!=Row{"id","r_pa_s_m3","c_m3_pa"}) throw std::invalid_argument("need total R and C");
        while (file.read(r))
            if (!parameters.emplace(r[0],std::pair{number(r[1]),number(r[2])}).second)
                throw std::invalid_argument("duplicate terminal");
    }
    double z0=0;
    int cells=0;
    while (data.read(r)) {
        if (r.size()!=9) throw std::invalid_argument("geometry width");
        const int id=number<int>(r[0]);
        const auto length=number(r[3]),area=number(r[4]),c=number(r[5]);
        const double radius=std::sqrt(area/std::numbers::pi);
        int m=static_cast<int>(std::ceil(length/dx));
        if (m%2==0) ++m;
        cells+=m;
        YAML::Node v;
        v["label"]="a"+r[0];
        v["sn"]=1+number<int>(r[1]);
        v["tn"]=1+number<int>(r[2]);
        v["L"]=length; v["M"]=m; v["R0"]=radius; v["Pd"]=pd;
        // c^2 = E h / (2 rho (1 - sigma^2) r)
        v["h0"]=.1*radius;
        v["E"]=2*rho*c*c*.75/.1;
        if (id==1) { v["inlet"]="external"; z0=rho*c/area; }
        if (!r[8].empty()) {
            // A real pressure reflection coefficient is a pure 0D load at
            // the reference state. Use finite positive resistances only.
            const auto gamma=number(r[8]);
            if (std::abs(gamma)>=1) throw std::invalid_argument("outlet reflection must be in (-1,1)");
            v["outletType"]="external";
            const auto z=rho*c/area;
            TerminalLoad law{0,z*((1+gamma)/(1-gamma)),0,pd};
            if (argc==5 && gamma!=0) throw std::invalid_argument("clear outlet coefficients for paired runs");
            if (rcr) {
                const auto [total,cap]=parameters.at(r[0]);
                law={z,total-z,cap,pd};
                parameters.erase(r[0]);
            }
            law.validate();
            terminal.emplace(v["tn"].as<int>(),law);
        }
        cfg["network"].push_back(v);
    }
    if (terminal.size()!=28 || cfg["network"].size()!=55 || !parameters.empty())
        throw std::invalid_argument("expected 55-vessel benchmark with 28 terminals");
    CoupledNetwork network(cfg);
    std::vector<Outlet> loads;
    std::size_t inlet=0;
    for (const auto& port:network.ports()) {
        if (port.end==End::inlet) inlet=&port-network.ports().data();
        else loads.push_back({terminal.at(port.node),pd,0});
    }
    fs::path dir=argv[3];
    if (!fs::create_directories(dir)) throw std::runtime_error("output exists");
    auto input=output(dir/"incident.csv"),probe=output(dir/"probe.csv");
    auto root=output(dir/"root.csv");
    root<<"t,pb_pa\n";
    input<<"t,pf_pa\n";
    probe<<"t,p_pa,q_m3_s\n";
    std::cout<<"cells="<<cells<<" step_s="<<dt<<" cfl_limit_s="<<network.maxDt()<<std::endl;
    // A small pulse keeps the wall law near the linear reference state.
    // The monitored forward characteristic includes any inlet re-reflections.
    const int steps=(argc==5?20000:8000)*refinement;
    for (int k=0;k<steps;++k) {
        double t=k*dt;
        const double q=t<.04 ? 5.e-7*(1-std::cos(2*std::numbers::pi*t/.04)) : 0;
        auto trial=advanceLoadedNetworkDirect(network,loads,dt,q);
        if (k%(10*refinement)) continue;
        const auto& face=trial.step.ports.at(inlet).fluxState;
        input<<t<<','<<.5*(face.pressure-pd-z0*face.outflow)<<'\n';
        root<<t<<','<<.5*(face.pressure-pd+z0*face.outflow)<<'\n';
        const auto fields=network.committedFields();
        const auto& f=fields.at(26);
        auto m=f.area.size()/2;
        if (f.label!="a27" || std::abs(f.positionM.at(m)-.052)>1e-9)
            throw std::runtime_error("incorrect probe position");
        probe<<t<<','<<f.staticPressurePa.at(m)-pd<<','<<f.flow.at(m)<<'\n';
    }
    input.close();
    root.close();
    probe.close();
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
