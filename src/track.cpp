#include <eonwave/dispersive.hpp>
#include "arterial_csv.hpp"
#include <iostream>
#include <string_view>

namespace fs=std::filesystem;
using namespace eon::wave;
using namespace eon::wave::csv;
namespace {
constexpr auto usage=
    "eon-track graph.csv SOURCE_EDGE PROBE_EDGE FRACTION HORIZON_S NEW_DIR\n"
    "  [--rho DENSITY] [--reflections] [--drive incident.csv]\n"
    "  [--floor REL] [--limit N] [--via NODE] [--paths]\n"
    "  or --rcr loads.csv --resistance total|distal|explicit (--drive incident.csv | --inflow flow.csv) [--substeps N]\n"
    "  or --loads loads.csv --resistance total|distal|explicit|pure (--drive incident.csv | --inflow flow.csv)\n"
    "     [--wall-time S] [--walls walls.csv] [--mu PA_S] [--profile M|womersley] [--substeps N] [--beats N] [--shifted-cq]\n";

std::vector<TrackEdge> graph(const char* path) {
    Csv csv(path);
    if (csv.header!=Row{"id","from","to","length_m","area_m2","c_m_s","c_source","r_from","r_to"})
        throw std::invalid_argument("invalid tracking header");
    std::vector<TrackEdge> edges;
    Row r;
    auto reflection=[](const std::string& s)->Scalar {
        if (s.empty()) return {};
        return number(s);
    };
    while (csv.read(r)) {
        for (int i:{0,1,2,6})
            if (r[i].find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_.-")!=std::string::npos)
                throw std::invalid_argument("invalid label");
        edges.push_back({r[0],r[1],r[2],number(r[3]),{number(r[4]),number(r[5]),r[6]},
                         reflection(r[7]),reflection(r[8])});
    }
    return edges;
}

struct Drive { Series times,p; double dt; bool flow; };
Drive read_drive(const char* path,double horizon,bool flow=false) {
    Csv csv(path);
    if (csv.header!=Row{"t",flow?"q_m3_s":"pf_pa"})
        throw std::invalid_argument(flow?"expected t,q_m3_s":"expected t,pf_pa");
    Drive d{};
    d.flow=flow;
    Row r;
    while (csv.read(r)) {
        d.times.push_back(number(r[0]));
        d.p.push_back(number(r[1]));
    }
    if (d.p.size()<2) throw std::invalid_argument("short drive");
    d.dt=(d.times.back()-d.times.front())/(d.times.size()-1);
    if (!(d.dt>0 && d.times.back()-d.times.front()<=horizon*(1+1.e-12)))
        throw std::invalid_argument("invalid drive duration or short horizon");
    for (std::size_t i=1;i<d.p.size();++i)
        if (std::abs(d.times[i]-d.times[i-1]-d.dt)>d.dt*1.e-6)
            throw std::invalid_argument("nonuniform drive");
    return d;
}

void values(std::ostream& stream,double pf,double pb,double q) {
    stream<<','<<pf<<','<<pb<<','<<pf+pb<<','<<q;
}
template<class Result>
void write_waves(const fs::path& dir,const Result& trace,const Drive& drive) {
    if (!fs::create_directories(dir)) throw std::runtime_error("output directory exists");
    auto signal=output(dir/"response.csv");
    signal<<"t,incident_pa,pf_pa,pb_pa,p_pa,q_m3_s\n";
    auto parts=output(dir/"peripheral.csv");
    parts<<"t";
    for (auto* name:{"conduit","single","repeated","peripheral"})
        for (auto* key:{"pf_pa","pb_pa","p_pa","q_m3_s"}) parts<<','<<name<<'_'<<key;
    parts<<'\n';
    const auto n=drive.p.size();
    const auto& total=trace.total;
    const auto& base=trace.conduit;
    for (std::size_t i=0;i<n;++i) {
        signal<<drive.times[i]<<','<<drive.p[i];
        values(signal,total.pf[i],total.pb[i],total.q[i]);
        signal<<'\n';
        parts<<drive.times[i];
        for (auto* y:{&base,&trace.single,&trace.repeated}) values(parts,y->pf[i],y->pb[i],y->q[i]);
        values(parts,total.pf[i]-base.pf[i],total.pb[i]-base.pb[i],total.q[i]-base.q[i]);
        parts<<'\n';
    }
    signal.close();
    parts.close();
}

void write_rcr(const fs::path& dir,const RcrTrace& trace,const std::vector<TrackEdge>& edges,
               const TrackSettings& o,const Drive& drive,std::size_t substeps,const std::string& mode) {
    write_waves(dir,trace,drive);
    const auto n=drive.p.size();
    const auto& total=trace.total;
    const auto& base=trace.conduit;
    auto table=output(dir/"terminals.csv");
    table<<"id,node,zc_pa_s_m3,rp_pa_s_m3,rd_pa_s_m3,c_m3_pa,gamma_high,gamma_dc,tau_s\n";
    std::ofstream components;
    Series f(n),b(n);
    if (o.reflections) {
        components=output(dir/"components.csv");
        components<<"id,node,t,pf_pa,pb_pa,p_pa,q_m3_s\n";
    }
    for (const auto& site:trace.terminals) {
        const auto& r=site.load;
        const auto& edge=edges[std::abs(site.incident)-1];
        const auto& node=site.incident>0?edge.to:edge.from;
        table<<r.id<<','<<node<<','<<site.z<<','<<r.proximal<<','<<r.distal<<','<<r.compliance
             <<','<<site.gamma_high<<','<<site.gamma_dc<<','<<site.tau_s<<'\n';
        if (o.reflections) for (std::size_t i=0;i<n;++i) {
            const auto& y=site.last;
            components<<r.id<<','<<node<<','<<drive.times[i];
            values(components,y.pf[i],y.pb[i],y.q[i]);
            components<<'\n';
            f[i]+=y.pf[i];
            b[i]+=y.pb[i];
        }
    }
    table.close();
    if (components.is_open()) components.close();
    auto report=output(dir/"report.md");
    report<<"# Wave tracking with RCR loads\n\n"
          <<"Linear inviscid 1D tubes, resting 0D loads, constant downstream pressure. "
          <<"Alastruey et al. (2009, doi:10.1007/s10665-009-9275-1) and "
          <<"Alastruey et al. (2014, doi:10.1002/cnm.2602).\n\n"
          <<(drive.flow?"Prescribed flow converted to Zc Q":"Injected forward pressure")
          <<" at edge "<<o.source<<", inlet reflection "
          <<*std::find_if(edges.begin(),edges.end(),[&](const auto& e){return e.id==o.source;})->from_reflection
          <<". Probe at "<<o.fraction<<" of edge "<<o.probe<<", positive flow along CSV orientation. "
          <<"Density "<<o.rho<<" kg/m^3, probe Zc "<<trace.probe_z<<" Pa s/m^3, resistance mode "<<mode<<".\n\n"
          <<"Drive "<<1/drive.dt<<" Hz, duration "<<drive.dt*(n-1)<<" s, substep "<<drive.dt/substeps
          <<" s. Zero prehistory. Linear interpolation of drive and transit delays may smooth fronts. "
          <<"No path pruning. Terminal time constants refer to reflected pressure.\n\n"
          <<"Conduit uses absorbing outlets. Single and repeated count peripheral returns only. "
          <<"Each includes any number of junction and inlet reflections.\n\n";
    if (o.reflections) {
        double residual=0;
        for (std::size_t i=0;i<n;++i)
            residual=std::max({residual,std::abs(total.pf[i]-base.pf[i]-f[i]),
                               std::abs(total.pb[i]-base.pb[i]-b[i])});
        report<<"Components group by last peripheral return. Maximum directional pressure error "
              <<"after summing all sites against the peripheral signal is "<<residual<<" Pa.\n";
    }
    report.close();
}

void run_dispersive(const char* geometry_file,const char* load_file,const std::string& mode,
                    const fs::path& dir,const TrackSettings& o,const LinearModel& model,
                    Drive& drive,std::size_t substeps,std::size_t beats,bool shifted) {
    if (mode!="total" && mode!="distal" && mode!="explicit" && mode!="pure")
        throw std::invalid_argument("expected --resistance total, distal, explicit or pure");
    TreeLabels labels;
    auto tree=geometry(geometry_file,&labels);
    if (tree[1].id!=o.source) throw std::invalid_argument("source must be first edge of tree");
    if (drive.flow && labels.inlet_reflection!=0 && labels.inlet_reflection!=1)
        throw std::invalid_argument("flow control expects an inlet coefficient of 0 or 1");
    auto loads=terminals(load_file,tree,mode,model.rho);
    const auto period=drive.p.size();
    if (!beats || !substeps || beats>((std::size_t{1}<<26)-1)/period/substeps ||
        (period*beats-1)*drive.dt>o.horizon_s*(1+1.e-12))
        throw std::invalid_argument("invalid beat count, substeps or short horizon for repeated drive");
    const auto n=period*beats;
    drive.p.resize(n);
    drive.times.resize(n);
    for (auto i=period;i<n;++i) {
        drive.times[i]=drive.times.front()+i*drive.dt;
        drive.p[i]=drive.p[i%period];
    }
    const DispersiveSettings settings{model,o.probe,o.fraction,drive.flow,
                                      labels.inlet_reflection,substeps,o.reflections,shifted};
    auto trace=track_dispersive(tree,loads,drive.p,drive.dt,settings);
    drive.p=std::move(trace.incident);
    write_waves(dir,trace,drive);
    auto segments=output(dir/"materials.csv");
    segments<<"id,length_m,area_m2,c_m_s,wall_time_s,rp_pa_s_m3,rd_pa_s_m3,c_m3_pa,r_pa_s_m3\n";
    for (std::size_t i=1;i<tree.size();++i) {
        const auto& t=tree[i];
        const auto& overrides=model.wall_overrides_s;
        segments<<t.id<<','<<t.length_m<<','<<t.vessel.area_m2<<','<<t.vessel.speed_m_s<<','
                <<(overrides.contains(t.id)?overrides.at(t.id):model.wall_time_s)<<',';
        auto it=std::find_if(loads.begin(),loads.end(),[&](const auto& r){return r.id==t.id;});
        if (it==loads.end()) segments<<",,,";
        else segments<<it->proximal<<','<<it->distal<<','<<it->compliance<<',';
        if (t.load) segments<<*t.load;
        segments<<'\n';
    }
    segments.close();
    const auto& y=trace.total;
    if (beats>1) {
        // For a repeated input the response to the current beat is a
        // time-shifted copy of the startup beat, with zero prehistory.
        auto history=output(dir/"history.csv");
        history<<"beat,t,phase_s,current_pf_pa,current_pb_pa,current_p_pa,current_q_m3_s,"
                 "past_pf_pa,past_pb_pa,past_p_pa,past_q_m3_s\n";
        for (std::size_t i=0;i<n;++i) {
            const auto j=i%period;
            history<<1+i/period<<','<<drive.times[i]<<','<<j*drive.dt;
            values(history,y.pf[j],y.pb[j],y.q[j]);
            values(history,y.pf[i]-y.pf[j],y.pb[i]-y.pb[j],y.q[i]-y.q[j]);
            history<<'\n';
        }
        history.close();
    }
    double residual=0;
    if (o.reflections) {
        auto detail=output(dir/"components.csv");
        detail<<"id,node,t,pf_pa,pb_pa,p_pa,q_m3_s\n";
        Series f(n),b(n);
        for (const auto& site:trace.terminals) {
            const auto& w=site.last;
            const auto key=tree[site.station].id+","+labels.nodes[site.station]+",";
            for (std::size_t i=0;i<n;++i) {
                detail<<key<<drive.times[i];
                values(detail,w.pf[i],w.pb[i],w.q[i]);
                detail<<'\n';
                f[i]+=w.pf[i]; b[i]+=w.pb[i];
            }
        }
        detail.close();
        for (std::size_t i=0;i<n;++i)
            residual=std::max({residual,std::abs(y.pf[i]-trace.conduit.pf[i]-f[i]),
                               std::abs(y.pb[i]-trace.conduit.pb[i]-b[i])});
    }
    auto report=output(dir/"report.md");
    report<<"# Dispersive wave tracking\n\nLinear 1D Kelvin-Voigt vessels, "<<mode
          <<" terminal loads. Density "<<model.rho<<" kg/m^3, dynamic viscosity "<<model.viscosity
          <<(model.friction==Friction::womersley?" Pa s, velocity profile ":" Pa s, profile exponent ");
    write_profile(report,model)<<". Resting state and constant downstream reference.\n\n"
          <<"Source "<<o.source<<(drive.flow?" prescribed flow":" injected pressure")
          <<", inlet reflection "<<(drive.flow?1:labels.inlet_reflection)<<". Probe at "<<o.fraction
          <<" of edge "<<o.probe<<". Directional pressures use the dynamic characteristic impedance.\n\n"
          <<(shifted?"Shifted BDF2 convolution quadrature on elastic vessels, standard BDF2 on Voigt vessels":
                     "BDF2 convolution quadrature")
          <<", FFT size "<<trace.fft_size<<", sampling rate "<<1/drive.dt
          <<" Hz, substep "<<drive.dt/substeps<<" s. Linear input interpolation. "
            "Refine the time step to check numerical dispersion and front smoothing.\n\n"
          <<"Conduit uses frequency-matched outlets. Single and repeated count only peripheral returns. "
          <<"The input record is applied "<<beats<<" time(s) from rest.\n";
    if (beats>1) report<<"\nHistory uses a half-open period of "<<period*drive.dt
        <<" s. Current is the startup beat at the same phase. Past contains earlier input beats.\n";
    if (o.reflections) report<<"\nMaximum directional pressure residual after summing last-outlet groups "
        <<residual<<" Pa.\n";
    report.close();
    std::cout<<n<<" samples, "<<tree.size()-1<<" segments, FFT size "<<trace.fft_size<<"\n";
}

void write_reflections(const fs::path& dir,const Trace& trace,const std::vector<TrackEdge>& edges,
                       const Drive& drive) {
    auto location=[&](int arc) -> std::string {
        if (!arc) return ",,";
        const auto& edge=edges[std::abs(arc)-1];
        const auto& node=arc>0?edge.to:edge.from;
        return node+","+edge.id+","+(arc>0?"forward":"backward");
    };
    auto impulse=output(dir/"reflections.csv");
    impulse<<"order,node,incident_edge,incident_direction,delay_s,n_forward,n_backward,pf_gain,pb_gain\n";
    std::ofstream signal;
    if (!drive.p.empty()) {
        signal=output(dir/"components.csv");
        signal<<"order,node,incident_edge,incident_direction,t,pf_pa,pb_pa,p_pa,q_m3_s\n";
    }
    for (const auto& group:trace.groups) {
        const auto key=std::to_string(group.order)+","+location(group.incident)+",";
        for (const auto& a:group.arrivals)
            impulse<<key<<a.delay_s<<','<<a.forward_count<<','<<a.backward_count<<','
                   <<a.forward<<','<<a.backward<<'\n';
        if (!drive.p.empty()) {
            const auto y=convolve(group.arrivals,trace.probe_z,drive.p,drive.dt);
            for (std::size_t i=0;i<drive.p.size();++i)
                signal<<key<<drive.times[i]<<','<<y.pf[i]<<','<<y.pb[i]<<','
                      <<y.pf[i]+y.pb[i]<<','<<y.q[i]<<'\n';
        }
    }
    impulse.close();
    if (signal.is_open()) signal.close();
    if (trace.returns.empty()) return;
    auto sites=output(dir/"returns.csv");
    sites<<"node,incident_edge,incident_direction,distance_m,round_trip_s,outward_gain,inward_gain,"
           "sensitivity,local_reflection,return_gain\n";
    for (const auto& s:trace.returns)
        sites<<location(s.incident)<<','<<s.distance_m<<','<<s.delay_s<<','<<s.outward<<','
             <<s.inward<<','<<s.sensitivity()<<','<<s.reflection<<','<<s.gain()<<'\n';
    sites.close();
}
}

int main(int argc,char** argv) try {
    if (argc==2 && std::string_view(argv[1])=="--help") { std::cout<<usage; return 0; }
    if (argc<7) { std::cerr<<usage; return 2; }
    TrackSettings o;
    o.source=argv[2]; o.probe=argv[3]; o.fraction=number(argv[4]); o.horizon_s=number(argv[5]);
    const fs::path dir=argv[6];
    bool paths=false,pruning=false;
    const char *drive=nullptr,*inflow=nullptr,*rcr=nullptr;
    std::string resistance;
    std::optional<std::size_t> substeps;
    bool dispersive=false,shifted=false;
    std::size_t beats=1;
    LinearModel model;
    for (int i=7;i<argc;++i) {
        std::string arg=argv[i];
        if (arg=="--paths") { paths=true; continue; }
        if (arg=="--reflections") { o.reflections=true; continue; }
        if (arg=="--dispersive") { dispersive=true; continue; }
        if (arg=="--shifted-cq") { dispersive=shifted=true; continue; }
        if (++i>=argc) throw std::invalid_argument("missing option value");
        if (arg=="--via") o.via=argv[i];
        else if (arg=="--floor") { o.floor=number(argv[i]); pruning=true; }
        else if (arg=="--limit") { o.max_paths=number<std::size_t>(argv[i]); pruning=true; }
        else if (arg=="--rcr" || arg=="--loads") {
            if (rcr) throw std::invalid_argument("specify one load file");
            rcr=argv[i];
            if (arg=="--loads") dispersive=true;
        }
        else if (arg=="--wall-time") { model.wall_time_s=number(argv[i]); dispersive=true; }
        else if (arg=="--walls") { walls(argv[i],model); dispersive=true; }
        else if (arg=="--mu") { model.viscosity=number(argv[i]); dispersive=true; }
        else if (arg=="--profile") { set_profile(model,argv[i]); dispersive=true; }
        else if (arg=="--beats") { beats=number<std::size_t>(argv[i]); dispersive=true; }
        else if (arg=="--resistance") resistance=argv[i];
        else if (arg=="--substeps") substeps=number<std::size_t>(argv[i]);
        else if (arg=="--rho") o.rho=number(argv[i]);
        else if (arg=="--drive") drive=argv[i];
        else if (arg=="--inflow") inflow=argv[i];
        else throw std::invalid_argument("unknown option "+arg);
    }
    if (fs::exists(dir)) throw std::runtime_error("output directory exists");
    Drive input{};
    if (inflow && (!rcr || drive)) throw std::invalid_argument("--inflow requires loads and excludes --drive");
    if (drive) input=read_drive(drive,o.horizon_s);
    if (dispersive) {
        if (!rcr || (!drive && !inflow) || paths || pruning || o.via)
            throw std::invalid_argument("dispersive mode requires loads and a drive without path options");
        if (inflow) input=read_drive(inflow,o.horizon_s,true);
        model.rho=o.rho;
        run_dispersive(argv[1],rcr,resistance,dir,o,model,input,substeps.value_or(1),beats,shifted);
        return 0;
    }
    auto edges=graph(argv[1]);
    if (rcr) {
        if ((!drive && !inflow) || paths || pruning || o.via)
            throw std::invalid_argument("RCR needs --drive or --inflow and excludes --paths, --limit, --floor and --via");
        if (resistance!="total" && resistance!="distal" && resistance!="explicit")
            throw std::invalid_argument("RCR requires --resistance total, distal or explicit");
        if (inflow) {
            auto src=std::find_if(edges.begin(),edges.end(),[&](const auto& e){return e.id==o.source;});
            if (src==edges.end() || (src->from_reflection!=0 && src->from_reflection!=1))
                throw std::invalid_argument("flow control expects an inlet coefficient of 0 or 1");
            src->from_reflection=1;
            input=read_drive(inflow,o.horizon_s,true);
            const double z=src->vessel.impedance(o.rho);
            for (auto& x:input.p) x*=z;
        }
        const auto loads=terminals(rcr,edges,resistance,o.rho);
        const auto count=substeps.value_or(1);
        if (count>4096) throw std::invalid_argument("maximum 4096 substeps per sample");
        const auto result=track_rcr(edges,o,loads,input.p,input.dt,count);
        write_rcr(dir,result,edges,o,input,count,resistance);
        std::cout<<result.terminals.size()<<" RCR outlets, "<<input.p.size()<<" samples\n";
        return 0;
    }
    if (substeps || !resistance.empty()) throw std::invalid_argument("expected --rcr");
    auto result=trace_waves(edges,o,paths);
    Reconstructed y;
    if (drive) y=convolve(result,input.p,input.dt);
    if (!fs::create_directories(dir)) throw std::runtime_error("output directory exists");
    auto impulse=output(dir/"impulse.csv");
    impulse<<"delay_s,n_forward,n_backward,pf_gain,pb_gain,p_gain,q_per_pa_m3_s,n_via,via_pf_gain,via_pb_gain\n";
    for (auto& a:result.arrivals)
        impulse<<a.delay_s<<','<<a.forward_count<<','<<a.backward_count<<','<<a.forward<<','
               <<a.backward<<','<<a.forward+a.backward<<','<<(a.forward-a.backward)/result.probe_z
               <<','<<a.via_count<<','<<a.via_forward<<','<<a.via_backward<<'\n';
    impulse.close();
    if (o.reflections) write_reflections(dir,result,edges,input);
    if (paths) {
        auto path=output(dir/"paths.csv");
        path<<"delay_s,direction,p_gain,via,edges\n";
        for (const auto& p:result.paths) {
            path<<p.delay_s<<','<<(p.forward?"forward":"backward")<<','<<p.gain<<','<<p.via<<',';
            for (auto i:p.edges) path<<(i>0?">":"<")<<edges[std::abs(i)-1].id;
            path<<'\n';
        }
        path.close();
    }
    if (drive) {
        auto signal=output(dir/"response.csv");
        signal<<"t,incident_pa,pf_pa,pb_pa,p_pa,q_m3_s,via_pa\n";
        for (std::size_t i=0;i<input.p.size();++i)
            signal<<input.times[i]<<','<<input.p[i]<<','<<y.pf[i]<<','<<y.pb[i]<<','
                  <<y.pf[i]+y.pb[i]<<','<<y.q[i]<<','<<y.via_p[i]<<'\n';
        signal.close();
    }
    auto report=output(dir/"report.md");
    report<<"# Wave tracking\n\nAlastruey et al. (2009), doi:10.1007/s10665-009-9275-1. "
          <<"Linear, lossless, uniform vessels with real endpoint reflection coefficients. "
          <<"Input is the injected forward pressure at the start of edge "<<o.source
          <<". Inlet reflections are added to this drive. Probe at "<<o.fraction
          <<" of edge "<<o.probe<<". Density "<<o.rho<<" kg/m^3, probe Zc "<<result.probe_z<<" Pa s/m^3.\n\n"
          <<"Horizon "<<o.horizon_s<<" s, absolute gain threshold "<<o.floor<<", path limit "<<o.max_paths
          <<". Launched "<<result.launched<<", pruned "<<result.pruned<<", maximum depth "<<result.depth
          <<". Arrivals grouped to 1 ps. Cancellation and subsequent amplification mean the path "
            "threshold does not bound total error. Flow is positive along the probe edge.\n\n";
    if (o.via) report<<"Via node "<<*o.via<<" records paths visiting that node before crossing. "
                        "A path can visit several sites. These contributions overlap.\n\n";
    if (o.reflections) {
        report<<result.groups.size()<<" disjoint groups by count and last same-edge reflection. "
                "Order zero includes all-transmission paths. Incident direction is relative to the CSV edge. "
                "This is model attribution. Arrival time alone need not identify a unique site.\n\n";
        if (result.returns.empty()) report<<"Cyclic graph. No unique downstream return map.\n\n";
        else report<<result.outside_window<<" branches excluded by minimum return time. "
                     "Direct round trips start at the probe and travel away from the source. "
                     "They ignore pruning and horizon. Sensitivity is the pressure gain for a unit "
                     "local reflector. It does not measure energy loss.\n\n";
    }
    if (drive) report<<"Drive "<<1/input.dt<<" Hz, zero prehistory, no filter. Fractional delays use "
                       "linear interpolation, with frequency-dependent gain and phase error. "
                       "Input timing uncertainty unknown.\n\n";
    report<<"| Edge | Length (m) | Area (m^2) | Speed (m/s) | Source |\n|---|---:|---:|---:|---|\n";
    for (auto& e:edges) report<<"| "<<e.id<<" | "<<e.length_m<<" | "<<e.vessel.area_m2<<" | "
        <<e.vessel.speed_m_s<<" | "<<e.vessel.speed_source<<" |\n";
    report.close();
    std::cout<<"Launched "<<result.launched<<" paths, "<<result.arrivals.size()<<" arrival times\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr<<"eon-track: "<<e.what()<<'\n';
    return 1;
}
