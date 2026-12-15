#include <eonwave/transient.hpp>
#include "csv.hpp"
#include <iostream>
#include <map>
#include <numbers>
#include <string_view>

namespace fs=std::filesystem;
using namespace eon::wave;
using namespace eon::wave::csv;
namespace {
constexpr auto usage="eon-periodic GRAPH.csv LOADS.csv INFLOW.csv NEW_DIR --resistance total|distal|pure\n"
    "  [--wall-time S] [--walls FILE.csv] [--rho KG_M3] [--mu PA_S] [--profile GAMMA] [--pout PA] [--bins N] [--cycles N --substeps K]\n";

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

std::vector<RCR> terminals(const char* path,std::vector<Station>& tree,const std::string& mode,double rho) {
    Csv csv(path);
    Row header{"id","r_pa_s_m3"};
    if (mode!="pure") header.push_back("c_m3_pa");
    if (csv.header!=header) throw std::invalid_argument("invalid load header");
    std::vector<RCR> loads;
    Row row;
    while (csv.read(row)) {
        auto it=std::find_if(tree.begin(),tree.end(),[&](const auto& s){return s.id==row[0];});
        if (it==tree.end()) throw std::invalid_argument("unknown load id");
        if (mode=="pure") {
            if (it->load) throw std::invalid_argument("duplicate terminal");
            it->load=number(row[1]);
            continue;
        }
        const double z=it->vessel.impedance(rho);
        const double rd=number(row[1])-(mode=="total"?z:0);
        loads.push_back({row[0],z,rd,number(row[2])});
    }
    return loads;
}

void walls(const char* path,LinearModel& model) {
    Csv csv(path);
    if (csv.header!=Row{"id","wall_time_s"}) throw std::invalid_argument("invalid wall header");
    Row row;
    while (csv.read(row))
        if (!model.wall_overrides_s.emplace(row[0],number(row[1])).second)
            throw std::invalid_argument("duplicate wall segment");
}

void propagation(const fs::path& dir,const PeriodicSolution& sol,const std::vector<Station>& tree) {
    auto out=output(dir/"propagation.csv");
    out<<"hz,id,wall_time_s,alpha_np_m,beta_rad_m,phase_speed_m_s,gain,phase_rad,phase_vs_elastic_rad,"
         "zc_re,zc_im,pf_mid_re,pf_mid_im,pb_mid_re,pb_mid_im\n";
    for (const auto& bin:sol.bins) for (std::size_t i=1;i<tree.size();++i) {
        const auto& field=bin.fields[i];
        if (!field.propagation) continue;
        const auto& [k,z,tau]=*field.propagation;
        const auto& s=tree[i];
        const auto w=2*std::numbers::pi*bin.hz;
        const auto phase=-k.imag()*s.length_m;
        const auto zq=z*field.mid_q;
        out<<bin.hz<<','<<s.id<<','<<tau<<','<<k.real()<<','<<k.imag()<<','<<w/k.imag()
           <<','<<std::exp(-k.real()*s.length_m)<<','<<phase<<','<<phase+w*s.length_m/s.vessel.speed_m_s;
        for (Complex v:{z,.5*(field.mid_p+zq),.5*(field.mid_p-zq)})
            out<<','<<v.real()<<','<<v.imag();
        out<<'\n';
    }
    out.close();
}

void topology(const fs::path& dir,const std::vector<Station>& tree) {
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
void replay(const fs::path& dir,CharacteristicTree state,unsigned beats,unsigned steps,
            const std::vector<Station>& tree,const std::vector<RCR>& loads,
            const Series& t,const Series& q) {
    const auto n=t.size();
    auto advance=[&](CharacteristicTree& network,std::size_t i,bool stop) {
        // Emit at the sample time, then advance to just before the next one.
        network.step(stop?0:q[i]);
        auto s=network.sample();
        for (unsigned j=1;j<steps;++j)
            network.step(stop?0:std::lerp(q[i],q[(i+1)%n],double(j)/steps));
        return s;
    };
    auto startup=output(dir/"startup.csv");
    startup<<"beat,id,mean_pa,end_pa,mean_q_m3_s\n";
    for (unsigned k=0;k<beats;++k) {
        Series p(tree.size()),flow(tree.size());
        for (std::size_t i=0;i<n;++i) {
            auto s=advance(state,i,false);
            for (std::size_t j=0;j<tree.size();++j) {
                p[j]+=s.pressure[j]/n;
                flow[j]+=s.flow[j]/n;
                if (i+1==n) startup<<k+1<<','<<tree[j].id<<','<<p[j]<<','<<s.pressure[j]<<','<<flow[j]<<'\n';
            }
        }
    }
    startup.close();
    auto stop=state;
    auto driven=output(dir/"driven.csv"),rest=output(dir/"arrest.csv");
    for (auto* file:{&driven,&rest}) {
        *file<<"t";
        for (std::size_t j=0;j<tree.size();++j) {
            auto name=j?"m"+tree[j].id:"root";
            *file<<','<<name<<"_mid_p,"<<name<<"_mid_q";
        }
        *file<<'\n';
    }
    auto record=[&](std::ostream& file,double time,const TransientSample& s) {
        file<<time;
        for (std::size_t j=0;j<tree.size();++j) file<<','<<s.pressure[j]<<','<<s.flow[j];
        file<<'\n';
    };
    std::vector<Series> normal(n),stopped(2*n);
    const double period=(t.back()-t.front())*n/(n-1);
    for (std::size_t i=0;i<2*n;++i) {
        if (i<n) {
            auto x=advance(state,i,false);
            record(driven,t[i],x);
            normal[i]=std::move(x.terminal_flow);
        }
        auto y=advance(stop,i%n,true);
        record(rest,t[i%n]+(i>=n?period:0),y);
        stopped[i]=std::move(y.terminal_flow);
    }
    driven.close();
    rest.close();
    auto table=output(dir/"terminal.csv");
    table<<"t,id,rp,rd,c,q,zero_q,zero_next_q\n";
    for (auto& a:loads) {
        auto j=std::find_if(tree.begin(),tree.end(),[&](const auto& v){return v.id==a.id;})-tree.begin();
        for (std::size_t i=0;i<n;++i)
            table<<t[i]<<",d"<<a.id<<','<<a.proximal<<','<<a.distal<<','<<a.compliance
                 <<','<<normal[i][j]<<','<<stopped[i][j]<<','<<stopped[i+n][j]<<'\n';
    }
    table.close();
}
} // namespace

int main(int argc,char** argv) try {
    if (argc==2 && std::string_view(argv[1])=="--help") {std::cout<<usage;return 0;}
    if (argc<5) {std::cerr<<usage;return 2;}
    LinearModel model;
    unsigned bins=64,beats=0,steps=16;
    std::string mode;
    for (int i=5;i<argc;i+=2) {
        std::string arg=argv[i];
        if (i+1==argc) throw std::invalid_argument("missing option value");
        if (arg=="--rho") model.rho=number(argv[i+1]);
        else if (arg=="--wall-time") model.wall_time_s=number(argv[i+1]);
        else if (arg=="--walls") walls(argv[i+1],model);
        else if (arg=="--mu") model.viscosity=number(argv[i+1]);
        else if (arg=="--profile") model.profile=number(argv[i+1]);
        else if (arg=="--pout") model.outflow_pa=number(argv[i+1]);
        else if (arg=="--cycles") beats=number<unsigned>(argv[i+1]);
        else if (arg=="--substeps") steps=number<unsigned>(argv[i+1]);
        else if (arg=="--bins") bins=number<unsigned>(argv[i+1]);
        else if (arg=="--resistance") mode=argv[i+1];
        else throw std::invalid_argument("unknown option "+arg);
    }
    if (mode!="total" && mode!="distal" && mode!="pure")
        throw std::invalid_argument("specify --resistance total, distal or pure");
    fs::path dir=argv[4];
    if (fs::exists(dir)) throw std::runtime_error("output directory exists");
    auto tree=geometry(argv[1]);
    auto loads=terminals(argv[2],tree,mode,model.rho);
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
    if (!steps || (beats && (model.viscosity!=0 || q.front()!=0)))
        throw std::invalid_argument("transient replay needs positive substeps, zero viscosity and zero initial flow");
    if (beats && (mode=="pure" || model.wall_time_s!=0 ||
                  std::any_of(model.wall_overrides_s.begin(),model.wall_overrides_s.end(),
                              [](const auto& a){return a.second!=0;})))
        throw std::invalid_argument("transient replay requires elastic walls and RCR loads");
    const auto full=solve_periodic(tree,loads,q,dt,bins,model);
    auto control=tree;
    double y=0,cc=0,cp=0;
    auto outlets=loads.size();
    for (auto& s:control) {
        const double z=s.vessel.impedance(model.rho);
        cc+=s.length_m/(z*s.vessel.speed_m_s);
        if (s.load) {
            y+=1/s.load.value();
            s.load=z;
            ++outlets;
        }
        for (auto& a:loads) if (a.id==s.id) {
            s.load=z;
            y+=1/(a.proximal+a.distal);
            cp+=a.compliance*a.distal/(a.proximal+a.distal);
        }
    }
    const auto matched=solve_periodic(control,{},q,dt,bins,model);
    std::optional<CharacteristicTree> transient;
    if (beats) transient.emplace(tree,loads,dt/steps,model.rho,model.outflow_pa);
    if (!fs::create_directories(dir)) throw std::runtime_error("output directory exists");
    if (transient) replay(dir,std::move(*transient),beats,steps,tree,loads,times,q);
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
    propagation(dir,full,tree);
    auto params=output(dir/"parameters.csv");
    params<<"rho,mu,profile,pout_pa,mode,fs_hz,bins,mean_q_m3_s,mean_root_pa,rt,cc,cp,ct,tau_s,cycles,substeps\n"
          <<model.rho<<','<<model.viscosity<<','<<model.profile<<','<<model.outflow_pa<<','<<mode
          <<','<<1/dt<<','<<bins<<','<<full.bins[0].fields[0].q.real()<<','<<full.bins[0].fields[0].p.real()
          <<','<<1/y<<','<<cc<<','<<cp<<','<<cc+cp<<','<<(cc+cp)/y<<','<<beats<<','<<steps<<'\n';
    params.close();
    auto rcr=output(dir/"rcr.csv");
    rcr<<"id,rp,rd,c\n";
    for (auto& a:loads) rcr<<"d"<<a.id<<','<<a.proximal<<','<<a.distal<<','<<a.compliance<<'\n';
    rcr.close();
    if (mode=="pure") {
        auto resistors=output(dir/"resistors.csv");
        resistors<<"id,r_pa_s_m3\n";
        for (const auto& s:tree) if (s.load) resistors<<"d"<<s.id<<','<<*s.load<<'\n';
        resistors.close();
    }
    auto report=output(dir/"report.md");
    report<<"# Periodic linear arterial network\n\n"
          <<"Prescribed inlet flow, real Zc at every RCR proximal port. Terminal R means "
          <<mode<<" resistance. See "<<(mode=="pure"?"resistors.csv":"rcr.csv")
          <<" for the loads and tree.csv for "
            "the reference areas and speed sources. Piecewise uniform tubes, continuous "
            "junction pressure and conserved flow. No local junction losses.\n\n"
          <<"Density "<<model.rho<<" kg/m^3, dynamic viscosity "<<model.viscosity
          <<" Pa s, profile exponent "<<model.profile<<", downstream pressure "
          <<model.outflow_pa<<" Pa. The control replaces each terminal by a pure Zc "
            "resistor. With fluid or wall losses this does not absorb every frequency exactly. "
            "RT, CT and tau in parameters.csv use the inviscid reduction.\n\n"
          <<"Kelvin-Voigt wall time (phi/E) "<<model.wall_time_s<<" s by default, "
          <<model.wall_overrides_s.size()<<" overrides. propagation.csv gives positive-frequency "
            "complex Zc and midpoint pressure waves. Gain and unwrapped phase refer to one "
            "forward traversal. Phase residual is relative to the lossless elastic tube. "
            "tree.csv retains elastic speeds for reference.\n\n"
          <<"Half-open period "<<times.size()*dt<<" s, "<<1/dt<<" Hz. Rectangular DFT "
            "retains DC and "<<bins<<" positive harmonics. No added phase on retained "
            "harmonics. Truncation can cause ringing. No acquisition timing bound supplied.\n";
    if (beats) report<<"\nStarted at rest for "<<beats<<" beats. Then repeated one driven beat "
                      "or paused two ejections from the same state. Time step "<<dt/steps
                    <<" s. Time-domain input uses the original samples, with linear interpolation. "
                      "Fractional delays introduce numerical attenuation and phase errors. "
                      "Convergence must be assessed from startup.csv.\n";
    report.close();
    std::cout<<"Solved "<<tree.size()-1<<" segments, "<<outlets<<" outlets, "<<bins<<" harmonics\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr<<"eon-periodic: "<<e.what()<<'\n';
    return 1;
}
