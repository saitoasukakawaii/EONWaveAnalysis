// Two counterfactual 1D runs and an independent zero-inflow 0D decay.
// All files use SI. Only the EONCardio0D interface uses mmHg, mL, s.
#include <eoncardio1d/LoadedNetwork.hpp>
#include <eoncardio0d/cardio.hpp>
#include <yaml-cpp/yaml.h>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>

namespace {
using namespace eon::cardio1d;
namespace fs = std::filesystem;
constexpr double rho=1060, pd=10000, dt=.000125;
constexpr int steps=6400, stride=16;
constexpr double radii[]={.003,.0025,.002}, lengths[]={.08,.10,.09};
const double c=std::sqrt(700000*.1/(2*rho*(1-.5*.5)));
double area(int i) { return std::numbers::pi*radii[i]*radii[i]; }
double z(int i) { return rho*c/area(i); }
double capacitance(int i) { return .24/(2*z(i)); }

std::ofstream file(const fs::path& path) {
    std::ofstream out;
    out.exceptions(std::ios::failbit|std::ios::badbit);
    out.open(path);
    out<<std::setprecision(17);
    return out;
}

struct Traces {
    std::vector<double> q[3],stopped[3];
};

double run(const fs::path& path, Traces& data, bool matched, bool stop=false) {
    auto cfg=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 0.8, Ccfl: 0.5, couplingConservativeJunctions: true}
network:
  - {label: aorta, sn: 1, tn: 2, M: 20, inlet: external}
  - {label: left, sn: 2, tn: 3, M: 25, outletType: external}
  - {label: right, sn: 2, tn: 4, M: 23, outletType: external}
)");
    for(int i=0;i<3;++i) {
        auto v=cfg["network"][i];
        v["R0"]=radii[i]; v["L"]=lengths[i]; v["h0"]=.1*radii[i];
        v["Pd"]=pd; v["E"]=700000;
    }
    CoupledNetwork net(cfg);
    std::vector<Outlet> loads;
    std::vector<int> order;
    for(auto& port:net.ports()) if(port.end==End::outlet) {
        const int i=port.node==3 ? 1 : 2;
        if(port.node!=3 && port.node!=4) throw std::runtime_error("unexpected outlet");
        const auto law=matched ? TerminalLoad{0,z(i),0,pd}
                               : TerminalLoad{z(i),2*z(i),capacitance(i),pd};
        order.push_back(i);
        loads.push_back({law,pd,0});
    }
    auto out=file(path);
    if (stop) out<<"t,inlet_pa\n";
    else out<<"t,root_mid_p,root_mid_q,root_mid_area,left_mid_p,left_mid_q,left_mid_area,"
          "right_mid_p,right_mid_q,right_mid_area\n";
    double start=0, previous=0;
    const int cycles=matched ? 1 : 10;
    for(int beat=0;beat<cycles+int(stop);++beat) {
        for(int k=0;k<steps;++k) {
            const double t=k*dt;
            const bool arrested=stop && beat>=cycles-1;
            const double q=!arrested && t<.26 ? 1.e-6*(1-std::cos(2*std::numbers::pi*t/.26)) : 0;
            auto x=advanceLoadedNetworkDirect(net,loads,dt,q);
            if(k%stride) continue;
            std::size_t j=0;
            while(net.ports().at(j).end!=End::inlet) ++j;
            const auto& inlet=x.step.ports.at(j).fluxState;
            if(!k && beat<cycles) { previous=start; start=inlet.pressure; }
            if(beat<cycles-1) continue;
            if(!matched) for(std::size_t m=0;m<loads.size();++m) {
                const int i=order.at(m);
                (stop?data.stopped[i]:data.q[i]).push_back(loads[m].q);
            }
            if(stop) {
                out<<(beat-cycles+1)*steps*dt+t<<','<<inlet.pressure<<'\n';
                continue;
            }
            out<<t<<','<<inlet.pressure<<','<<-inlet.outflow<<','<<inlet.area;
            auto fields=net.committedFields();
            for(int i:{1,2}) {
                const auto& f=fields.at(i);
                if(f.label!=(i==1?"left":"right")) throw std::runtime_error("vessel order");
                const auto m=f.area.size()/2;
                out<<','<<f.staticPressurePa.at(m)<<','<<f.flow.at(m)<<','<<f.area.at(m);
            }
            out<<'\n';
        }
    }
    out.close();
    std::cout<<path<<" start_pa="<<start;
    if(!matched) std::cout<<" last_cycle_start_change_pa="<<start-previous;
    std::cout<<'\n';
    if(!matched && std::abs(start-previous)>.01) throw std::runtime_error("unsettled inlet");
    return start;
}

void decay(const fs::path& dir,double initial) {
    // Willemet & Alastruey (2015), Eqs. 12-13, evaluated at reference geometry.
    double compliance=0;
    for(int i=0;i<3;++i) compliance+=area(i)*lengths[i]/(rho*c*c);
    for(int i:{1,2}) compliance+=2*capacitance(i)/3;
    const double resistance=1/(1/(3*z(1))+1/(3*z(2)));
    auto params=file(dir/"history.txt");
    params<<resistance*compliance<<' '<<pd<<'\n';
    params.close();
    auto ct=file(dir/"compliance.txt");
    ct<<compliance<<'\n';
    ct.close();
    namespace zero=eon::cardio;
    zero::Config cfg;
    cfg.rk4=true;
    zero::Node a,b;
    a.name="arteries"; b.name="sink";
    a.pext=b.pext=pd/pascalsPerMmHg;
    a.ep=1e-6/(compliance*pascalsPerMmHg);
    a.vinit=(initial-pd)*compliance*1e6;
    b.activation=zero::Activation::pressure;
    cfg.nodes={a,b};
    cfg.branches.push_back({"out","arteries","sink",resistance*1e-6/pascalsPerMmHg});
    zero::Network circuit(cfg);
    auto state=circuit.initial();
    auto out=file(dir/"zero.csv");
    out<<"t,p_pa\n";
    for(int k=0;k<steps;k+=stride) {
        out<<k*dt<<','<<state.p.at(0)*pascalsPerMmHg<<'\n';
        state=circuit.step((k+stride)*dt,stride*dt,state);
    }
    out.close();
}
}

int main(int argc,char** argv) try {
    if(argc!=2 || !fs::create_directories(argv[1])) throw std::invalid_argument("need new directory");
    fs::path dir(argv[1]);
    auto tree=file(dir/"tree.csv");
    tree<<"id,parent,length_m,area_m2,c_m_s,c_source,load_pa_s_m3\n"
        <<"root,,0,"<<area(0)<<','<<c<<",elastic-reference,\n"
        <<"fork,root,"<<lengths[0]<<','<<area(0)<<','<<c<<",elastic-reference,\n";
    for(int i:{1,2}) tree<<(i==1?"left":"right")<<",fork,"<<lengths[i]/2<<','<<area(i)
                          <<','<<c<<",elastic-reference,\n";
    tree.close();
    Traces traces;
    const double initial=run(dir/"full.csv",traces,false);
    run(dir/"matched.csv",traces,true);
    // Replay the same nine warm-up beats, then suppress two ejections.
    if(run(dir/"arrest.csv",traces,false,true)!=initial)
        throw std::runtime_error("different initial state");
    auto table=file(dir/"terminal.csv");
    table<<"t,id,rp,rd,c,q,zero_q,zero_next_q\n";
    constexpr int n=steps/stride;
    for(int i:{1,2}) for(int k=0;k<n;++k)
        table<<k*stride*dt<<','<<(i==1?"left":"right")<<','<<z(i)<<','<<2*z(i)<<','
             <<capacitance(i)<<','<<traces.q[i].at(k)<<','<<traces.stopped[i].at(k)<<','
             <<traces.stopped[i].at(n+k)<<'\n';
    table.close();
    decay(dir,initial);
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
