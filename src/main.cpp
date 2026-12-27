#include "csv.hpp"
#include "signal.hpp"
#include "pressure_pair_csv.hpp"
#include "opening_csv.hpp"
#include "separation_csv.hpp"
#include "wall_csv.hpp"
#include "local_csv.hpp"
#include "history_check.hpp"
#include "source_tables.hpp"
#include <eonwave/nonlinear.hpp>
#include <eonwave/valve.hpp>
#include <eonwave/alastruey.hpp>
#include <eonwave/impedance.hpp>
#include <eonwave/pulse.hpp>
#include <eonwave/shear.hpp>
#include <algorithm>
#include <charconv>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string_view>

namespace fs = std::filesystem;
using namespace eon::wave;
namespace {
constexpr auto usage =
    "eon-wave tree.csv signals.csv NEW_OUTPUT_DIR [--cycle N] [--rho RHO] [--bins K]\n"
    "  [--valve REFERENCE_PA] [--floor REL] [--smooth] [--timing-bound SECONDS] [--rc R C P_INF P_INITIAL]\n"
    "  [--distributed TERMINALS_CSV CT POUT_PA | --elastic-reservoir TERMINALS_CSV PD_PA POUT_PA]\n"
    "  [--arrest FILE]\n"
    "  [--history TAU_S POUT_PA] [--matched FILE REFERENCE_PA] [--w3] [--arrival ID SECONDS] ...\n"
    "  [--network] [--rcr LEAF RP RD C] ...\n"
    "  [--beat [--shoulder-ms WINDOW] [--events FRACTION] [--pair UP DOWN EFFECTIVE_DISTANCE_M]]\n"
    "  [--wss MU_PA_S]  single-cycle Womersley and Poiseuille wall shear, uses --bins\n"
    "  [--wall-fit]  periodic pressure-area fit, needs P,Q,A at each measured site\n"
    "  [--separate-ac MU_PA_S [--profile M|womersley] [--wall-time S] [--site-walls FILE]\n"
    "    [--ac-load ID DISTANCE_M] ...]\n"
    "  [--nonlinear]  square-root elastic wall, requires P,Q,A at every measured site\n"
    "eon-wave --pressure-pairs FILE NEW_OUTPUT_DIR --period SECONDS\n"
    "  [--timing-bound SECONDS] [--offset-bound PA]  columns pair,t,p_a_pa,p_b_pa\n"
    "eon-wave --opening-ledger STEPS.csv NEW_OUTPUT_DIR --period SECONDS\n"
    "  [--net-atol M3] [--net-rtol FRACTION] [--cuts PRESSURES.csv [--fit-law]] [--compare-families]\n";
using namespace eon::wave::csv;
using Indices = std::map<std::string,std::size_t>;
using Results = std::vector<std::optional<Analysis>>;
struct Pair {
    std::string up, down;
    double length;
};
struct BeatData {
    std::optional<Beat> beat;
    std::optional<ElasticBeat> elastic;
    std::optional<ShearBeat> shear;
    std::optional<WallFit> wall;
    std::optional<DispersiveWaves> separation;
    std::vector<LoadEstimate> ac_loads;
    std::string velocity_source;
    Series inflow;
    std::optional<unsigned> cycle;
};
using Beats = std::vector<BeatData>;
struct Options {
    bool beat=false, w3=false, nonlinear=false, wall_fit=false;
    std::optional<History> history;
    struct TerminalFile { std::string path; double ct,pout; };
    std::optional<TerminalFile> distributed;
    Series w2;
    Scalar elastic_reference;
    std::optional<ElasticReservoir> storage;
    std::optional<std::string> arrest;
    std::optional<audit::Arrest> comparison;
    std::optional<std::string> matched;
    double reference=0;
    std::map<std::string,double> arrivals;
    bool network=false;
    std::vector<RCR> loads;
    double shoulder_window_s=0;
    Scalar valve_reference, event_fraction, shear_viscosity;
    std::optional<LinearModel> separation;
    std::map<std::string,double> load_distances;
    std::vector<Pair> pairs;
    Settings cfg;
    std::optional<Reservoir> rc;
    std::optional<unsigned> cycle;
};

Options parse(int argc, char** argv) {
    Options o;
    LinearModel local;
    std::set<std::string> wave_keys;
    for (int i=4; i<argc; ++i) {
        std::string key=argv[i];
        auto next=[&]() -> std::string {
            if (++i==argc) throw std::invalid_argument("missing value for "+key);
            return argv[i];
        };
        if (key=="--rho") o.cfg.rho=number(next());
        else if (key=="--bins") o.cfg.harmonics=number<unsigned>(next());
        else if (key=="--cycle") o.cycle=number<unsigned>(next());
        else if (key=="--valve") o.valve_reference=number(next());
        else if (key=="--floor") o.cfg.relative_floor=number(next());
        else if (key=="--timing-bound") o.cfg.timing_bound_s=number(next());
        else if (key=="--smooth") o.cfg.smooth=true;
        else if (key=="--events") o.event_fraction=number(next());
        else if (key=="--shoulder-ms") o.shoulder_window_s=.001*number(next());
        else if (key=="--beat") o.beat=true;
        else if (key=="--ac-load") {
            const auto id=next();
            const auto length=number(next());
            if (length<0 || !o.load_distances.emplace(id,length).second)
                throw std::invalid_argument("negative or duplicate load distance for "+id);
        }
        else if (key=="--separate-ac" || key=="--profile" || key=="--wall-time" || key=="--site-walls") {
            if (!wave_keys.emplace(key).second) throw std::invalid_argument("duplicate "+key);
            if (key=="--separate-ac") local.viscosity=number(next());
            else if (key=="--profile") set_profile(local,next());
            else if (key=="--wall-time") local.wall_time_s=number(next());
            else walls(next().c_str(),local);
        }
        else if (key=="--wss") {
            o.shear_viscosity=number(next());
            if (*o.shear_viscosity<=0) throw std::invalid_argument("--wss requires positive viscosity in Pa s");
            o.beat=true;
        }
        else if (key=="--nonlinear") o.nonlinear=o.beat=true;
        else if (key=="--wall-fit") {
            if (o.wall_fit) throw std::invalid_argument("duplicate --wall-fit");
            o.wall_fit=o.beat=true;
        }
        else if (key=="--pair") o.pairs.push_back({next(),next(),number(next())});
        else if (key=="--distributed" || key=="--elastic-reservoir") {
            if (o.distributed) throw std::invalid_argument("choose one reservoir compliance model");
            auto path=next();
            const auto value=number(next()),pout=number(next());
            if (key=="--elastic-reservoir") o.elastic_reference=value;
            o.distributed=Options::TerminalFile{path,o.elastic_reference?0.:value,pout};
        }
        else if (key=="--history") o.history=History{number(next()),number(next())};
        else if (key=="--arrest") o.arrest=next();
        else if (key=="--w3") o.w3=true;
        else if (key=="--matched") {
            o.matched=next();
            o.reference=number(next());
        }
        else if (key=="--arrival") {
            auto id=next();
            if (!o.arrivals.emplace(id,number(next())).second)
                throw std::invalid_argument("duplicate arrival");
        }
        else if (key=="--network") o.network=true;
        else if (key=="--rcr") {
            o.network=true;
            o.loads.push_back({next(),number(next()),number(next()),number(next())});
        }
        else if (key=="--rc")
            o.rc=Reservoir{number(next()),number(next()),number(next()),number(next())};
        else throw std::invalid_argument("unknown argument "+key);
    }
    if (o.wall_fit && !o.cfg.harmonics) throw std::invalid_argument("--wall-fit needs positive --bins");
    if (!wave_keys.empty() || !o.load_distances.empty()) {
        if (!wave_keys.contains("--separate-ac"))
            throw std::invalid_argument("local wall, profile and load options require --separate-ac");
        if (!o.cfg.harmonics || local.viscosity<0 || local.profile<0 || local.wall_time_s<0)
            throw std::invalid_argument("expected positive band and nonnegative fluid and wall parameters");
        local.rho=o.cfg.rho;
        o.separation=std::move(local);
    }
    if (o.arrest && !o.distributed) throw std::invalid_argument("--arrest needs --distributed or --elastic-reservoir");
    if (o.distributed && (o.history || o.cfg.smooth))
        throw std::invalid_argument("distributed reservoir excludes --history and periodic smoothing");
    if (o.history || o.matched || o.distributed) o.w3=true;
    if (o.w3) o.beat=true;
    if (!o.w3 && !o.arrivals.empty()) throw std::invalid_argument("--arrival needs W3 analysis");
    if (o.event_fraction && (!o.beat || *o.event_fraction<=0 || *o.event_fraction>1))
        throw std::invalid_argument("--events requires --beat and a fraction in (0,1]");
    if (!o.beat && o.shoulder_window_s!=0) throw std::invalid_argument("--shoulder-ms requires --beat");
    if (!o.beat && !o.pairs.empty()) throw std::invalid_argument("--pair requires --beat");
    return o;
}

std::vector<Station> topology(const char* path) {
    Csv file(path);
    if (file.header!=Row{"id","parent","length_m","area_m2","c_m_s","c_source","load_pa_s_m3"})
        throw std::invalid_argument("invalid tree header");
    std::vector<Station> tree;
    Indices ids;
    Row row;
    while (file.read(row)) {
        if (row[0].find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-")!=std::string::npos)
            throw std::invalid_argument("invalid station identifier");
        Station s{row[0],{},number(row[2]),{number(row[3]),number(row[4]),row[5]},{}};
        if (!row[1].empty()) {
            if (!ids.contains(row[1])) throw std::invalid_argument("unknown parent "+row[1]);
            s.parent=ids.at(row[1]);
        }
        if (!row[6].empty()) s.load=number(row[6]);
        ids.emplace(s.id,tree.size());
        tree.push_back(s);
    }
    return tree;
}

Results calculate(const char* path, const std::vector<Station>& tree, const Options& o, Series& time, Beats& beats) {
    if (o.separation) {
        std::set<std::string> ids;
        for (const auto& s:tree) ids.insert(s.id);
        for (const auto& [id,t]:o.separation->wall_overrides_s)
            if (t<0 || !ids.contains(id)) throw std::invalid_argument("invalid site wall "+id);
    }
    Csv file(path);
    Indices cols;
    for (std::size_t i=0; i<file.header.size(); ++i) cols.emplace(file.header[i],i);
    if (!cols.contains("t") || (o.cycle && !cols.contains("cycle")))
        throw std::invalid_argument("missing t or selected cycle column");
    struct Input {
        std::size_t index, p, q;
        std::optional<std::size_t> area;
        Series pressure, flow, areas;
    };
    std::vector<Input> inputs;
    for (std::size_t i=0; i<tree.size(); ++i) {
        auto p=tree[i].id+"_mid_p", q=tree[i].id+"_mid_q";
        if (cols.contains(p)!=cols.contains(q) || (!i && !cols.contains(p)))
            throw std::invalid_argument("need both "+p+" and "+q);
        if (cols.contains(p)) {
            auto area=tree[i].id+"_mid_area";
            Input input{i,cols.at(p),cols.at(q),{},{},{},{}};
            if (o.beat && cols.contains(area)) input.area=cols.at(area);
            if (o.nonlinear && !input.area)
                throw std::invalid_argument("--nonlinear needs "+area);
            if (o.wall_fit && !input.area)
                throw std::invalid_argument("--wall-fit needs "+area);
            inputs.push_back(input);
        }
    }
    for (const auto& [id,length]:o.load_distances)
        if (std::none_of(inputs.begin(),inputs.end(),[&](const Input& in){return tree[in.index].id==id;}))
            throw std::invalid_argument("unknown or unmeasured load station "+id);
    Row row;
    std::optional<unsigned> selected;
    while (file.read(row)) {
        if ((o.beat || o.separation) && !o.cycle && cols.contains("cycle")) {
            unsigned cycle=number<unsigned>(row[cols.at("cycle")]);
            if (selected && cycle!=*selected)
                throw std::invalid_argument(o.beat?"--beat needs one cycle, use --cycle":
                                                   "--separate-ac needs one cycle, use --cycle");
            selected=cycle;
        }
        if (o.cycle && number<unsigned>(row[cols.at("cycle")])!=*o.cycle) continue;
        time.push_back(number(row[cols.at("t")]));
        for (auto& in: inputs) {
            in.pressure.push_back(number(row[in.p]));
            in.flow.push_back(number(row[in.q]));
            if (in.area) {
                double area=number(row[*in.area]);
                if (area<=0) throw std::invalid_argument("nonpositive beat area");
                in.areas.push_back(area);
            }
        }
    }
    Results results(tree.size());
    for (auto& in: inputs) {
        results[in.index]=analyze(time,in.pressure,in.flow,tree[in.index].vessel,o.cfg,
                                  in.index ? std::nullopt : o.rc);
        if (o.separation) {
            auto& site=tree[in.index];
            auto& entry=beats[in.index];
            entry.separation=separate_dispersive(*results[in.index],site,*o.separation,o.cfg.relative_floor);
            if (auto d=o.load_distances.find(site.id);d!=o.load_distances.end())
                for (const auto& mode:entry.separation->modes)
                    entry.ac_loads.push_back(estimate_load(mode,d->second,results[in.index]->z));
        }
        if (o.beat) {
            auto& entry=beats[in.index];
            if (!in.index && o.matched) {
                entry.inflow=in.flow;
                entry.cycle=o.cycle?o.cycle:selected;
            }
            entry.velocity_source=in.area ? "Q/A(t)" : "Q/Aref";
            const double dt=results[in.index]->dt,c=tree[in.index].vessel.speed_m_s;
            if (in.area) {
                entry.beat=analyze_flow_beat(in.pressure,in.flow,in.areas,dt,
                                             o.cfg.rho,c,o.cfg.smooth,o.shoulder_window_s);
                if ((o.nonlinear || o.shear_viscosity || o.wall_fit) && o.cfg.smooth)
                    in.areas=detail::prepare(in.areas,true);
                if (o.wall_fit)
                    entry.wall=fit_wall(entry.beat->pressure,in.areas,dt,tree[in.index].vessel.area_m2,
                                        o.cfg.rho,o.cfg.harmonics,o.cfg.timing_bound_s);
                if (o.nonlinear)
                    entry.elastic=separate_elastic(*entry.beat,in.areas,tree[in.index].vessel,o.cfg.rho);
            } else {
                Series velocity;
                velocity.reserve(in.flow.size());
                for (double q:in.flow) velocity.push_back(q/tree[in.index].vessel.area_m2);
                entry.beat=analyze_beat(in.pressure,velocity,dt,
                                        o.cfg.rho,c,o.cfg.smooth,o.shoulder_window_s);
            }
            if (o.shear_viscosity) {
                Series velocity;
                velocity.reserve(entry.beat->waves.size());
                for (const auto& w:entry.beat->waves) velocity.push_back(w.u);
                entry.shear=wall_shear(velocity,dt,tree[in.index].vessel.area_m2,o.cfg.rho,
                                       *o.shear_viscosity,o.cfg.harmonics,in.areas);
            }
        }
    }
    for (auto& pair:o.pairs) {
        auto measured=[&](const std::string& id) {
            for (auto& in:inputs) if (tree[in.index].id==id) return true;
            return false;
        };
        if (pair.up==pair.down || !measured(pair.up) || !measured(pair.down) || pair.length<=0)
            throw std::invalid_argument("--pair needs distinct measured stations and positive distance");
    }
    return results;
}

std::ostream& operator<<(std::ostream& out, const Scalar& x) {
    if (x) out<<*x;
    return out;
}
void components(std::ostream& out, const std::optional<Complex>& v) {
    if (v) {
        out<<v->real()<<','<<v->imag()<<','<<std::abs(*v)<<',';
        if (std::abs(*v)>0) out<<std::arg(*v);
    } else out<<",,,";
}

void network_tables(const fs::path& dir, const std::vector<Station>& tree,
                    const Results& results, const std::vector<NetworkBin>& bins) {
    auto out=output(dir/"network.csv"), root=output(dir/"reflections.csv");
    out<<"id,hz,z_re,z_im,z_abs,z_rad,gamma_re,gamma_im,gamma_abs,gamma_rad,"
         "pressure_gain_re,pressure_gain_im,pressure_gain_abs,pressure_gain_rad,"
         "first_re,first_im,first_abs,first_rad,sensitivity_re,sensitivity_im,"
         "sensitivity_abs,sensitivity_rad,z_error_abs,gamma_error_abs,gamma_phase_error_rad\n";
    root<<"hz,total_re,total_im,total_abs,total_rad,first_re,first_im,first_abs,first_rad,"
          "higher_re,higher_im,higher_abs,higher_rad\n";
    for (std::size_t k=0;k<bins.size();++k) {
        const auto& b=bins[k];
        root<<b.hz;
        for (auto value:{b.stations[0].reflection,b.first_sum,b.higher_orders}) {
            root<<',';
            components(root,value);
        }
        root<<'\n';
        for (std::size_t i=0;i<tree.size();++i) {
            auto& v=b.stations[i];
            out<<tree[i].id<<','<<b.hz;
            for (auto value:{v.impedance,v.reflection,v.pressure_gain,v.first_return,v.sensitivity}) {
                out<<',';
                components(out,value);
            }
            Scalar ze,ge,pe;
            if (k && results[i]) {
                auto& measured=results[i]->bins[k];
                if (measured.zin) ze=std::abs(*measured.zin-v.impedance);
                if (measured.reflection) {
                    ge=std::abs(*measured.reflection-v.reflection);
                    if (std::abs(*measured.reflection)>1e-12 && std::abs(v.reflection)>1e-12)
                        pe=std::arg(*measured.reflection*std::conj(v.reflection));
                }
            }
            out<<','<<ze<<','<<ge<<','<<pe<<'\n';
        }
    }
    out.close();
    root.close();
}

void export_tables(const fs::path& dir, const std::vector<Station>& tree,
                   const std::vector<Junction>& net, const Results& results,
                   const Series& time, const Options& o) {
    auto nodes=output(dir/"stations.csv"), wave=output(dir/"waves.csv"),
         freq=output(dir/"spectrum.csv"), path=output(dir/"propagation.csv"),
         echoes=output(dir/"sources.csv");
    nodes<<"id,parent,length_m,distance_m,one_way_s,area_m2,c_m_s,c_source,load_pa_s_m3,"
           "zc_pa_s_m3,R_pressure,T_pressure,reflection_magnitude,reflected_power_ratio,measured,parent_power_fraction\n";
    wave<<"id,t_s,p_pa,q_m3_s,pf_pa,pb_pa,qf_m3_s,qb_m3_s,dpf_pa,dpb_pa,"
          "wi_W_m2_s2,wif_W_m2_s2,wib_W_m2_s2,wp_W,wpf_W,wpb_W,pq_W,reservoir_pa,excess_pa\n";
    freq<<"id,hz,zin_re,zin_im,zin_abs,zin_rad,gamma_re,gamma_im,gamma_abs,gamma_rad,"
          "timing_phase_bound_rad,p_re,p_im,q_re,q_im\n";
    path<<"up,down,hz,T_re,T_im,T_abs,T_rad,attenuation_np_m,delay_s,phase_speed_m_s,"
          "phase_residual_rad,timing_phase_bound_rad,junction_gain,adjusted_attenuation_np_m\n";
    echoes<<"id,round_trip_s,predicted_gain,fitted_gain,signed_match,overlaps,outside_record\n";
    for (std::size_t i=0; i<tree.size(); ++i) {
        auto& s=tree[i];
        auto& j=net[i];
        auto& a=results[i];
        nodes<<s.id<<','<<(i?tree[*s.parent].id:"")<<','<<s.length_m<<','<<j.distance_m<<','
             <<j.one_way_s<<','<<s.vessel.area_m2<<','<<s.vessel.speed_m_s<<','
             <<s.vessel.speed_source<<','<<s.load<<','<<s.vessel.impedance(o.cfg.rho)<<','
             <<j.reflection<<','<<j.transmission<<',';
        if (a) nodes<<a->reflection_magnitude<<','<<a->reflected_power_ratio<<",1,"<<j.incoming_power_fraction<<'\n';
        else { nodes<<",,0,"<<j.incoming_power_fraction<<'\n'; continue; }
        for (std::size_t k=0; k<time.size(); ++k) {
            auto& v=a->samples[k];
            wave<<s.id<<','<<time[k]<<','<<v.p<<','<<v.q<<','<<v.pf<<','<<v.pb<<','
                <<v.qf<<','<<v.qb<<','<<v.dpf<<','<<v.dpb<<','<<v.wi<<','<<v.wif<<','
                <<v.wib<<','<<v.wp<<','<<v.wpf<<','<<v.wpb<<','<<v.hydraulic<<','
                <<v.reservoir<<','<<v.excess<<'\n';
        }
        for (auto& b:a->bins) {
            freq<<s.id<<','<<b.hz<<',';
            components(freq,b.zin);
            freq<<',';
            components(freq,b.reflection);
            freq<<','<<b.timing_phase_bound_rad<<','<<b.p.real()<<','<<b.p.imag()<<','
                <<b.q.real()<<','<<b.q.imag()<<'\n';
        }
        if (!i) continue;
        auto u=*s.parent;
        double junction_gain=*net[u].transmission;
        while (u && !results[u]) {
            u=*tree[u].parent;
            junction_gain *= *net[u].transmission;
        }
        auto bins=transfer(*results[u],*a,j.distance_m-net[u].distance_m,
                           j.one_way_s-net[u].one_way_s,o.cfg.relative_floor);
        for (std::size_t k=0; k<bins.size(); ++k) {
            auto& b=bins[k];
            path<<tree[u].id<<','<<s.id<<','<<b.hz<<',';
            components(path,b.gain);
            path<<','<<b.attenuation_np_m<<','<<b.delay_s<<','<<b.phase_speed_m_s<<','
                <<b.phase_residual_rad<<','<<a->bins[k+1].timing_phase_bound_rad<<','
                <<junction_gain<<',';
            if (b.gain && junction_gain>0)
                path<<-std::log(std::abs(*b.gain)/junction_gain)/(j.distance_m-net[u].distance_m);
            path<<'\n';
        }
    }
    for (auto& e: locate(*results[0],net))
        echoes<<tree[e.station].id<<','<<e.delay_s<<','<<e.predicted_gain<<','<<e.fitted_gain
              <<','<<e.signed_match<<','<<e.overlaps<<','<<e.outside_record<<'\n';
    nodes.close();
    wave.close();
    freq.close();
    path.close();
    echoes.close();
}

// Discrete station rows avoid inventing measurements between branches.
// Each displayed column is the mean over its sample range.
void spacetime(const fs::path& dir, const std::vector<Station>& tree,
               const std::vector<Junction>& net, const Results& results, const Series& time) {
    auto out=output(dir/"spacetime.svg");
    out<<std::setprecision(5);
    std::size_t count=0;
    double peak=0;
    for (const auto& a:results) if (a) {
        ++count;
        for (auto& s:a->samples) peak=std::max({peak,std::abs(s.pf),std::abs(s.pb)});
    }
    const auto h=140+2*(count*34+70);
    const auto cols=std::min<std::size_t>(time.size(),960);
    const double width=960./cols;
    out<<R"(<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1270 )"<<h<<R"svg(" font-family="sans-serif" fill="#162b43">
<rect width="100%" height="100%" fill="#fbfaf6"/>
<text x="26" y="38" font-size="23" font-weight="bold">Pulse propagation</text>
<text x="26" y="66" font-size="15">Station / distance from root (m)   |   Pressure change from first sample (Pa)</text>
<defs><linearGradient id="scale"><stop stop-color="#1952a0"/><stop offset="50%" stop-color="#ffffff"/><stop offset="100%" stop-color="#bd351e"/></linearGradient></defs>
<rect x="935" y="22" width="220" height="14" fill="url(#scale)"/>
<text x="935" y="58" text-anchor="end">)svg"<<-peak<<"</text><text x=\"1045\" y=\"58\">0</text>"
       <<"<text x=\"1155\" y=\"58\">"<<peak<<"</text>\n";
    int y=104;
    for (bool back:{false,true}) {
        out<<"<text x=\"26\" y=\""<<y<<"\" font-size=\"18\" font-weight=\"bold\">"
           <<(back?"Backward":"Forward")<<"</text>\n";
        y+=12;
        for (std::size_t i=0; i<tree.size(); ++i) if (results[i]) {
            out<<"<text x=\"26\" y=\""<<y+21<<"\" font-size=\"14\">"<<tree[i].id
               <<" / "<<net[i].distance_m<<"</text>\n";
            out<<"<g shape-rendering=\"crispEdges\">";
            for (std::size_t k=0; k<cols; ++k) {
                auto first=k*time.size()/cols, last=(k+1)*time.size()/cols;
                double mean=0;
                for (auto m=first; m<last; ++m) {
                    auto& s=results[i]->samples[m];
                    mean+=(back?s.pb:s.pf)/(last-first);
                }
                double t=peak ? std::abs(mean)/peak : 0;
                auto channel=[&](int cold,int warm) {return std::lround(std::lerp(255.,double(mean<0?cold:warm),t));};
                out<<"<rect x=\""<<250+k*width<<"\" y=\""<<y<<"\" width=\""<<width
                   <<"\" height=\"32\" fill=\"rgb("<<channel(25,189)<<','<<channel(82,53)
                   <<','<<channel(160,30)<<")\"/>\n";
            }
            out<<"</g>\n";
            y+=34;
        }
        for (int tick=0; tick<=4; ++tick)
            out<<"<text x=\""<<250+240*tick<<"\" y=\""<<y+20
               <<"\" text-anchor=\"middle\">"<<std::lerp(time.front(),time.back(),tick/4.)
               <<" s</text>\n";
        y+=58;
    }
    out<<"</svg>\n";
    out.close();
}

// Independent scales per station. Plot original sample coordinates and
// interpolation-derived feet separately, with all numeric data in the CSVs.
void pulse_plot(const fs::path& dir, const std::vector<Station>& tree, const Beats& data) {
    auto svg=output(dir/"pulse.svg");
    auto count=std::count_if(data.begin(),data.end(),[](auto& d){return d.beat.has_value();});
    svg<<std::setprecision(7);
    svg<<R"svg(<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1200 )svg"<<100+count*266
       <<R"svg(" font-family="sans-serif" font-size="14" fill="#20384b">
<title>Pulse landmarks and pressure-velocity loops</title>
<rect width="100%" height="100%" fill="#f7f9fa"/>
<text x="30" y="35" font-size="22" font-weight="bold">Pulse landmarks</text>
<text x="30" y="65">Pressure (Pa) vs. cycle time (s)</text>
<text x="864" y="35" font-size="22" font-weight="bold">P–U loops</text>
<text x="864" y="65">Pressure (Pa) vs. velocity (m/s)</text>
<circle cx="330" cy="60" r="5" fill="#037968"/><text x="342" y="65">Foot</text>
<circle cx="415" cy="60" r="5" fill="#b8392d"/><text x="427" y="65">Peak</text>
<circle cx="500" cy="60" r="5" fill="#b67106"/><text x="512" y="65">Notch candidate</text>
<circle cx="662" cy="60" r="5" fill="#6046a3"/><text x="674" y="65">P1 / P2</text>
)svg";
    int y=88;
    for (std::size_t i=0; i<data.size(); ++i) {
        if (!data[i].beat) continue;
        auto& beat=*data[i].beat;
        auto& p=beat.pressure;
        auto& r=beat.pulse;
        auto [umin,umax]=std::minmax_element(beat.waves.begin(),beat.waves.end(),
            [](auto& a,auto& b){return a.u<b.u;});
        auto x=[&](double t){return 110+650*t/r.period_s;};
        auto height=[&](double v){return r.pp ? 205-148*(v-r.dbp)/r.pp : 131.;};
        auto speed=[&](double u) {
            return umax->u==umin->u ? 1010. : 865+290*(u-umin->u)/(umax->u-umin->u);
        };
        auto label=[&](double left,double top,const auto& text,const char* anchor="start") {
            svg<<"<text x=\""<<left<<"\" y=\""<<top<<"\" text-anchor=\""<<anchor<<"\">"
               <<text<<"</text>\n";
        };
        svg<<"<g transform=\"translate(0,"<<y<<")\">\n"
              "<rect x=\"22\" width=\"1156\" height=\"253\" rx=\"8\" fill=\"white\"/>\n";
        label(40,27,tree[i].id);
        label(760,27,r.morphology,"end");
        label(865,27,data[i].velocity_source);
        for (int tick=0; tick<=2; ++tick) {
            const int top=57+74*tick;
            svg<<"<path d=\"M110 "<<top<<"h650 M865 "<<top<<"h290\" stroke=\"#dbe4ea\"/>\n";
            if (r.pp || tick==1) label(98,top+5,r.sbp-tick*.5*r.pp,"end");
        }
        for (int tick=0; tick<=4; ++tick)
            label(x(r.period_s*tick/4),233,r.period_s*tick/4,"middle");
        if (umin->u==umax->u) label(1010,233,umin->u,"middle");
        else {
            label(865,233,umin->u);
            label(1155,233,umax->u,"end");
        }
        for (bool loop:{false,true}) {
            svg<<"<polyline stroke=\""<<(loop?"#327d83":"#1e527e")
               <<"\" stroke-width=\"2\" fill=\"none\" points=\"";
            for (std::size_t k=0; k<=p.size(); ++k) {
                auto j=k%p.size();
                svg<<(loop?speed(beat.waves[j].u):x(k*beat.dt))<<','<<height(p[j])<<' ';
            }
            svg<<"\"/>\n";
        }
        auto mark=[&](Scalar t,const char* color,const char* title,bool ring=false, Scalar level={}) {
            if (!t) return;
            double value=level.value_or(p[std::size_t(std::round(*t/beat.dt))%p.size()]);
            svg<<"<circle cx=\""<<x(*t)<<"\" cy=\""<<height(value)<<"\" r=\""<<(ring?9:5)
               <<"\" stroke=\""<<color<<"\" stroke-width=\"2\" fill=\""<<(ring?"none":color)
               <<"\"><title>"<<title<<" at "<<*t<<" s, "<<value<<" Pa</title></circle>\n";
        };
        mark(r.foot_s,"#037968","Tangent foot",false,r.dbp);
        mark(r.peak_s,"#b8392d","Peak");
        mark(r.notch_s,"#b67106","Notch candidate");
        mark(r.p1_s,"#6046a3","P1",true);
        mark(r.p2_s,"#6046a3","P2",true);
        svg<<"</g>\n";
        y+=266;
    }
    svg<<"</svg>\n";
    svg.close();
}

void local_speeds(const fs::path& dir, const std::vector<Station>& tree,
                  const Beats& data, std::ofstream& report) {
    auto table=output(dir/"local_speed.csv");
    table<<"id,velocity_source,c_declared_m_s"<<local_columns<<'\n';
    report<<"\n### Local wave speed (m/s)\n\n"
             "Alastruey (2011), [Eqs. 4–9](https://doi.org/10.1016/j.jbiomech.2010.12.002). "
             "PU, lnDU and QA share the 10–50% rising pressure window. "
             "D²P uses the last 15% of a period ending at a trough near the foot. "
             "The full-cycle D²P comparison assumes an elastic wall. "
             "See local_speed.csv for windows and R². Blank estimates indicate missing "
             "signals or unresolved fits. High R² does not rule out reflections. "
             "The last column compares backward and forward incremental intensity "
             "magnitudes within the early window, using the declared speed.\n\n"
             "| Site | Declared | PU | Sum of squares | lnDU | QA | PU/lnDU mean | D²P late | D²P cycle | Early WI ratio |\n"
             "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n";
    for (std::size_t i=0;i<data.size();++i) if (data[i].beat) {
        const auto& b=*data[i].beat;
        const auto& r=b.pulse;
        const auto c=tree[i].vessel.speed_m_s;
        const auto a=b.area_loops.value_or(AreaLoops{});
        table<<tree[i].id<<','<<data[i].velocity_source<<','<<c;
        write_local_fields(table,b);
        table<<'\n';
        report<<"| "<<tree[i].id<<" | "<<c<<" | "<<r.c_pu<<" | "<<r.c_sos<<" | "
              <<a.ln_du.speed_m_s<<" | "<<a.qa.speed_m_s<<" | "<<a.mean_pu_ln_du
              <<" | "<<a.d2p.speed_m_s<<" | "<<a.d2p_cycle.speed_m_s<<" | "<<r.early_wi_ratio<<" |\n";
    }
    table.close();
}

void elastic_tables(const fs::path& dir, const std::vector<Station>& tree,
                    const Beats& data, std::ofstream& report) {
    auto table=output(dir/"nonlinear.csv"), summary=output(dir/"nonlinear_sites.csv");
    table<<"id,phase_s,area_m2,u_m_s,c_m_s,lambda_f_m_s,lambda_b_m_s,c_interval_m_s,"
           "wall_error_pa,dpf_pa,dpb_pa,duf_m_s,dub_m_s,dqf_m3_s,dqb_m3_s,"
           "pf_pa,pb_pa,uf_m_s,ub_m_s,qf_m3_s,qb_m3_s,di_W_m2,dif_W_m2,dib_W_m2\n";
    summary<<"id,c0_m_s,c_min_m_s,c_max_m_s,max_abs_u_over_c,wall_max_abs_pa,wall_over_pp,"
             "pf_cycle_pa,fixed_wi_ratio,variable_wi_ratio\n";
    report<<"\n### Nonlinear elastic separation\n\n"
             "[Willemet and Alastruey (2015), Eqs. 2, 4–9](https://doi.org/10.1007/s10439-014-1087-4). "
             "The square-root wall uses c = c0 (A/A0)^(1/4) and interval mean speed. "
             "See nonlinear.csv for increments and cumulative changes relative to the first sample. "
             "The first interval wraps. Flow uses A times U after preprocessing. "
             "Check wall error against pulse pressure before interpreting the split. "
             "An asterisk flags an error above both 1 microPascal and 1% of pulse pressure. "
             "The final columns compare whole-beat backward to forward intensity ratios. "
             "All other wave tables retain the declared speed.\n\n"
             "| Site | Min c (m/s) | Max c (m/s) | Max abs(U/c) | Wall error (Pa) | Forward cycle drift (Pa) | Fixed c | Variable c |\n"
             "|---|---:|---:|---:|---:|---:|---:|---:|\n";
    for (std::size_t i=0;i<data.size();++i) if (data[i].elastic) {
        const auto& id=tree[i].id;
        const auto& b=*data[i].elastic;
        const auto pp=data[i].beat->pulse.pp;
        for (std::size_t j=0;j<b.samples.size();++j) {
            const auto& s=b.samples[j];
            const auto& w=b.waves[j];
            table<<id<<','<<j*b.dt<<','<<s.area<<','<<w.u<<','<<s.c<<','<<w.u+s.c<<','
                 <<w.u-s.c<<','<<s.interval_c<<','<<s.wall_error_pa<<','<<w.dp_forward
                 <<','<<w.dp_backward<<','<<s.du_forward<<','<<s.du_backward<<','<<s.dq_forward
                 <<','<<s.dq_backward<<','<<s.pf<<','<<s.pb<<','<<s.uf<<','<<s.ub<<','
                 <<s.qf<<','<<s.qb<<','<<w.intensity<<','<<w.forward<<','<<w.backward<<'\n';
        }
        summary<<id<<','<<tree[i].vessel.speed_m_s<<','<<b.min_c<<','<<b.max_c<<','
               <<b.max_mach<<','<<b.max_wall_error_pa<<',';
        if (pp>0 && std::isfinite(b.max_wall_error_pa/pp)) summary<<b.max_wall_error_pa/pp;
        summary<<','<<b.pf_cycle_pa<<','<<b.fixed_wi_ratio<<','<<b.wi_ratio<<'\n';
        const bool mismatch=b.max_wall_error_pa>std::max(1e-6,.01*pp);
        if (mismatch) std::cerr<<"Warning: "<<id<<" pressure and area deviate from the elastic wall law by "
                               <<b.max_wall_error_pa<<" Pa\n";
        report<<"| "<<id<<(mismatch?" *":"")<<" | "<<b.min_c<<" | "<<b.max_c<<" | "<<b.max_mach<<" | "
              <<b.max_wall_error_pa<<" | "<<b.pf_cycle_pa<<" | "<<b.fixed_wi_ratio
              <<" | "<<b.wi_ratio<<" |\n";
    }
    table.close();
    summary.close();
}

void shear_tables(const fs::path& dir,const std::vector<Station>& tree,const Beats& data,
                  double mu,std::ostream& report) {
    auto table=output(dir/"shear.csv"),sites=output(dir/"shear_sites.csv");
    table<<"id,phase_s,radius_m,u_band_m_s,womersley_pa,poiseuille_pa\n";
    sites<<"id,velocity_source,reference_area_m2,mu_pa_s,harmonics,u_relative_l2_error,"
           "mean_pa,tawss_pa,min_pa,max_pa,osi,poiseuille_mean_pa,poiseuille_tawss_pa,"
           "poiseuille_min_pa,poiseuille_max_pa,poiseuille_osi\n";
    report<<"\n## Axial wall shear\n\n"
          <<"Fluid on wall, positive downstream. Newtonian viscosity "<<mu<<" Pa s. "
            "Womersley and quasi-steady Poiseuille estimates use the same velocity band "
            "(DC and "<<data.front().shear->harmonics<<" positive harmonics). "
            "The reference radius sets diffusion time. Instantaneous area, when supplied, "
            "sets velocity and the radius for the wall gradient. "
            "Local fully developed circular flow cannot resolve secondary or circumferential flow. "
            "See shear.csv and shear_sites.csv. OSI is blank at zero TAWSS.\n\n"
            "| Site | Womersley TAWSS (Pa) | OSI | Poiseuille TAWSS (Pa) | OSI |\n"
            "|---|---:|---:|---:|---:|\n";
    for (std::size_t i=0;i<data.size();++i) if (data[i].shear) {
        const auto& a=*data[i].shear;
        const auto& id=tree[i].id;
        for (std::size_t j=0;j<a.velocity.size();++j)
            table<<id<<','<<j*data[i].beat->dt<<','<<a.radius_m[j]<<','<<a.velocity[j]
                 <<','<<a.womersley_pa[j]<<','<<a.poiseuille_pa[j]<<'\n';
        sites<<id<<','<<data[i].velocity_source<<','<<tree[i].vessel.area_m2<<','<<mu<<','
             <<a.harmonics<<','<<a.velocity_relative_l2_error;
        for (const auto* s:{&a.womersley,&a.poiseuille})
            sites<<','<<s->mean_pa<<','<<s->tawss_pa<<','<<s->min_pa<<','<<s->max_pa<<','<<s->osi;
        sites<<'\n';
        report<<"| "<<id<<" | "<<a.womersley.tawss_pa<<" | "<<a.womersley.osi
              <<" | "<<a.poiseuille.tawss_pa<<" | "<<a.poiseuille.osi<<" |\n";
    }
    table.close();
    sites.close();
}

void wall_table(const fs::path& dir,const std::vector<Station>& tree,const Beats& data,
                std::ostream& report) {
    auto file=output(dir/"wall_fit.csv");
    file<<"id,c_declared_m_s"<<wall_columns<<'\n';
    report<<"\n## Pressure-area wall fit\n\n"
            "Periodic square-root wall law, free pressure offset and signed loss. "
            "The wave decomposition retains the declared speed and wall time. "
            "See wall_fit.csv for the band-limited loop integral and optional outer "
            "bounds under relative pressure-area timing uncertainty. "
            "A negative loss can indicate mistiming or model mismatch. A reference area "
            "above or below the measured range requires extrapolation.\n\n"
            "| Site | Status | Reference area vs range | Reference pressure (Pa) | Speed (m/s) | "
            "Wall time (s) | Relative RMS residual | Loss under timing bound |\n"
            "|---|---|---|---:|---:|---:|---:|---|\n";
    for (std::size_t i=0;i<data.size();++i) if (data[i].wall) {
        const auto& w=*data[i].wall;
        file<<tree[i].id<<','<<tree[i].vessel.speed_m_s;
        write_wall_fields(file,w);
        file<<'\n';
        report<<"| `"<<tree[i].id<<"` | "<<w.status<<" | "<<w.reference_position<<" | "
              <<w.pressure_at_reference_pa<<" | "<<w.speed_m_s<<" | "<<w.wall_time_s<<" | "
              <<w.relative_residual<<" | "<<w.loss_under_timing<<" |\n";
    }
    file.close();
}

void beat_tables(const fs::path& dir, const Options& o, const std::vector<Station>& tree,
                 const Beats& data, std::ofstream& report) {
    pulse_plot(dir,tree,data);
    auto pulse=output(dir/"pulse.csv"), pu=output(dir/"velocity_waves.csv"),
         times=output(dir/"transit.csv");
    pulse<<"id,period_s,hr_bpm,sbp_pa,dbp_pa,map_pa,pp_pa,max_dp_dt_pa_s,foot_s,peak_s,"
           "notch_s,p1_s,p2_s,p1_pa,p2_pa,ap_pa,aix_ratio,morphology,velocity_source,"
           "c_declared_m_s,c_pu_m_s,pu_r2,pu_points,c_sos_m_s,candidate_method,window_samples,"
           "candidate_p1_s,candidate_p2_s,candidate_p1_pa,candidate_p2_pa,candidate_ap_pa,candidate_aix_ratio,foot_method\n";
    pu<<"id,phase_s,u_m_s,dpf_pa,dpb_pa,di_W_m2,dif_W_m2,dib_W_m2\n";
    times<<"up,down,distance_source,distance_m,pp_ratio,foot_delay_s,foot_pwv_m_s,"
           "xcorr_delay_s,xcorr_pwv_m_s,xcorr,ambiguous,xcorr_dt_s\n";
    report<<"\n## Single-cycle pulse analysis\n\n"
             "Half-open periodic cycle. The P-U table includes the closing interval at phase zero. "
             "Local speed estimates are diagnostics. The declared speed remains in both separations. "
             "Timings in pulse.csv are offsets from the first sample. "
             "AIx requires two resolved systolic peaks and one notch candidate.\n\n"
             "![Pulse landmarks and pressure-velocity loops](pulse.svg)\n\n"
             "| Site | Velocity | PP (Pa) | Morphology | PU speed (m/s) | Sum of squares (m/s) |\n"
             "|---|---|---:|---|---:|---:|\n";
    Indices ids;
    for (std::size_t i=0; i<data.size(); ++i) {
        if (!data[i].beat) continue;
        auto& id=tree[i].id;
        ids.emplace(id,i);
        auto& beat=*data[i].beat;
        auto& r=beat.pulse;
        pulse<<id<<','<<r.period_s<<','<<60/r.period_s<<','<<r.sbp<<','<<r.dbp<<','<<r.map
             <<','<<r.pp<<','<<r.max_dp_dt<<','<<r.foot_s<<','<<r.peak_s<<','<<r.notch_s
             <<','<<r.p1_s<<','<<r.p2_s<<','<<r.p1<<','<<r.p2<<','<<r.augmentation_pa
             <<','<<r.aix<<','<<r.morphology<<','<<data[i].velocity_source<<','
             <<tree[i].vessel.speed_m_s<<','<<r.c_pu<<','<<r.pu_r2<<','<<r.pu_points
             <<','<<r.c_sos<<','<<r.candidate.method<<','<<r.candidate.window_samples
             <<','<<r.candidate.p1_s<<','<<r.candidate.p2_s<<','<<r.candidate.p1_pa
             <<','<<r.candidate.p2_pa<<','<<r.candidate.ap_pa<<','<<r.candidate.aix<<','<<r.foot_method<<'\n';
        report<<"| "<<id<<" | "<<data[i].velocity_source<<" | "<<r.pp<<" | "<<r.morphology
              <<" | "<<r.c_pu<<" | "<<r.c_sos<<" |\n";
        for (std::size_t j=0; j<beat.waves.size(); ++j) {
            auto& v=beat.waves[j];
            pu<<id<<','<<j*beat.dt<<','<<v.u<<','<<v.dp_forward<<','<<v.dp_backward
              <<','<<v.intensity<<','<<v.forward<<','<<v.backward<<'\n';
        }
    }
    local_speeds(dir,tree,data,report);
    if (o.nonlinear) elastic_tables(dir,tree,data,report);
    if (o.shear_viscosity) shear_tables(dir,tree,data,*o.shear_viscosity,report);
    if (o.wall_fit) wall_table(dir,tree,data,report);
    auto event_table=[&](bool nonlinear) {
        const char* filename=nonlinear?"nonlinear_events.csv":"events.csv";
        auto events=output(dir/filename);
        events<<"id,type,intervals,wraps,start_s,end_s,duration_s,peak_s,delta_p_pa,"
                "peak_wi_W_m2_s2,integral_wi_W_m2_s\n";
        report<<"\n### "<<(nonlinear?"Nonlinear directional events":"Directional events")<<"\n\n"
                 "Contiguous same-sign directional pressure increments with at least "
              <<100 * *o.event_fraction
              <<"% of the site's maximum absolute directional intensity. "
                "The closing interval belongs to the same periodic beat. Signed integrals "
                "use derivative-normalized intensity. See "<<filename<<".\n\n"
                "| Site | FCW | FEW | BCW | BEW |\n|---|---:|---:|---:|---:|\n";
        for (std::size_t i=0; i<data.size(); ++i) if (data[i].beat) {
            Indices counts;
            const auto& waves=nonlinear?data[i].elastic->waves:data[i].beat->waves;
            for (auto& e:wave_events(waves,data[i].beat->dt,*o.event_fraction)) {
                ++counts[e.type];
                events<<tree[i].id<<','<<e.type<<','<<e.intervals<<','<<e.wraps<<','
                      <<e.start_s<<','<<e.end_s<<','<<e.duration_s<<','<<e.peak_s<<','
                      <<e.delta_p_pa<<','<<e.peak_wi<<','<<e.integral_wi<<'\n';
            }
            report<<"| "<<tree[i].id;
            for (auto type:{"FCW","FEW","BCW","BEW"}) report<<" | "<<counts[type];
            report<<" |\n";
        }
        events.close();
    };
    if (o.event_fraction) {
        event_table(false);
        if (o.nonlinear) event_table(true);
    }
    if (o.shoulder_window_s>0)
        report<<"\nExploratory landmarks use a centered quadratic Savitzky-Golay fit with "
              <<data.front().beat->pulse.candidate.window_samples
              <<" samples. The symmetric window has no time shift. Candidate columns retain "
                "raw pressures at selected samples. Standard pressure and wave analysis are unchanged.\n";
    report<<"\nPath speeds use signed circular pressure delays. Verify a shared time origin "
             "and delays below half a cycle. Speeds are omitted for unresolved or nonpositive delays. "
             "Explicit pair distances are supplied by the caller.\n\n"
             "| Path | Distance (m) | Foot PWV (m/s) | Correlation PWV (m/s) | Peak correlation |\n"
             "|---|---:|---:|---:|---:|\n";
    auto emit=[&](std::size_t u,std::size_t d,double length,const char* source) {
        auto t=transit(*data[u].beat,*data[d].beat,length,o.cfg.timing_bound_s);
        times<<tree[u].id<<','<<tree[d].id<<','<<source<<','<<length<<','<<t.pp_ratio<<','
             <<t.foot_delay_s<<','<<t.foot_pwv<<','<<t.correlation_delay_s<<','
             <<t.correlation_pwv<<','<<t.correlation<<','<<t.ambiguous<<','<<t.correlation_dt<<'\n';
        report<<"| "<<tree[u].id<<" to "<<tree[d].id<<" | "<<length<<" | "<<t.foot_pwv
              <<" | "<<t.correlation_pwv<<" | "<<t.correlation<<" |\n";
    };
    for (std::size_t i=1; i<data.size(); ++i) if (data[i].beat) {
        auto u=*tree[i].parent;
        double length=tree[i].length_m;
        while (!data[u].beat) {
            length+=tree[u].length_m;
            u=*tree[u].parent;
        }
        emit(u,i,length,"tree");
    }
    for (auto& pair:o.pairs) emit(ids.at(pair.up),ids.at(pair.down),pair.length,"explicit");
    pulse.close();
    times.close();
    pu.close();
}

void load_terminals(Options& o,const Series& time,const Analysis& inlet,
                    const std::vector<Station>& tree) {
    const auto& spec=*o.distributed;
    Csv file(spec.path.c_str());
    if (file.header!=Row{"t","id","rp","rd","c","q","zero_q","zero_next_q"})
        throw std::invalid_argument("invalid terminal CSV header");
    std::vector<bool> leaf(tree.size(),true);
    for (const auto& s:tree) if (s.parent) leaf[*s.parent]=false;
    Indices ids;
    for (std::size_t j=0;j<tree.size();++j) if (leaf[j]) ids.emplace(tree[j].id,ids.size());
    std::vector<TerminalTrace> traces(ids.size());
    Row row;
    while (file.read(row)) {
        if (!ids.contains(row[1])) throw std::invalid_argument("unknown terminal "+row[1]);
        auto& x=traces[ids.at(row[1])];
        const auto i=x.q.size();
        if (i>=time.size() || time[i]!=number(row[0]))
            throw std::invalid_argument("terminal flow time mismatch");
        const double rp=number(row[2]),rd=number(row[3]),c=number(row[4]);
        if (!i) x={rp,rd,c,{},Series(2*time.size())};
        if (x.rp!=rp || x.rd!=rd || x.compliance!=c)
            throw std::invalid_argument("time-dependent terminal parameters");
        x.q.push_back(number(row[5]));
        x.stopped[i]=number(row[6]);
        x.stopped[i+time.size()]=number(row[7]);
    }
    for (const auto& x:traces) if (x.q.size()!=time.size())
        throw std::invalid_argument("incomplete terminal flows");
    if (o.elastic_reference) {
        o.storage=elastic_reservoir(inlet,tree,traces,o.cfg.rho,*o.elastic_reference,spec.pout);
        o.distributed->ct=o.storage->law.reference_compliance;
        o.history=o.storage->variable.history;
        o.w2=o.storage->variable.reservoir_pa;
        return;
    }
    auto result=distributed_reservoir(inlet,spec.ct,spec.pout,traces);
    o.history=std::move(result.history);
    o.w2=std::move(result.reservoir_pa);
}

using CombinedData = std::vector<std::optional<Combined>>;

CombinedData combine(const Options& o,const std::vector<Station>& tree,
                     const std::vector<Junction>& net,const Results& full,
                     const Series& time,const Beats& beats) {
    if (!o.w3) return {};
    Results matched(tree.size());
    if (o.matched) {
        Series t;
        Beats other(tree.size());
        auto paired=o;
        paired.rc.reset();
        paired.shear_viscosity.reset();
        paired.wall_fit=false;
        paired.pairs.clear();
        matched=calculate(o.matched->c_str(),tree,paired,t,other);
        if (time!=t || other.front().cycle!=beats.front().cycle)
            throw std::invalid_argument("matched run needs identical times and cycle");
        if (other.front().inflow!=beats.front().inflow)
            throw std::invalid_argument("matched run needs identical raw inlet flow");
        for (std::size_t i=0;i<tree.size();++i)
            if (bool(matched[i])!=bool(full[i]))
                throw std::invalid_argument("matched run needs identical measured stations");
    }
    CombinedData data(tree.size());
    auto unused=o.arrivals;
    for (std::size_t i=0;i<tree.size();++i) {
        if (!full[i]) continue;
        const auto& id=tree[i].id;
        const double lag=unused.contains(id)?unused.at(id):net[i].one_way_s;
        unused.erase(id);
        Series u;
        for (const auto& w:beats[i].beat->waves) u.push_back(w.u);
        data[i]=decompose(*full.front(),*full[i],tree[i].vessel,o.cfg.rho,lag,i==0,
                          o.history,matched[i]?&*matched[i]:nullptr,o.reference,u);
    }
    if (!unused.empty()) throw std::invalid_argument("unknown or unmeasured arrival station");
    return data;
}

void combined_tables(const fs::path& dir,const Options& o,const std::vector<Station>& tree,
                     const CombinedData& data,double dt,std::ostream& report) {
    auto w=output(dir/"windkessel3.csv");
    w<<"id,phase_s,arrival_s,arrival_source,reservoir_pa,excess_pa\n";
    std::ofstream h,c;
    report<<"\n## Combined analysis (Willemet and Alastruey, 2015)\n\n"
            "One beat starting at aortic ejection. W3 excess uses inlet Zc times inlet Q "
            "delayed by the supplied foot delay or the path sum of L/c. Fractional delays use "
            "periodic linear interpolation, which can alter high-frequency gain and phase. "
            "Timing bounds exclude uncertainty in this model delay. "
            "Fractions are signed sample sums divided by the local pressure sum in this gauge. "
            "Interval intensities use zero at onset, without wrapping.\n\n";
    if (o.history) {
        h=output(dir/"history.csv");
        h<<"id,phase_s,history_pa,previous_pa,older_pa,cycle_pa,history_q_m3_s,cycle_q_m3_s,"
           "di_W_m2,dif_W_m2,dib_W_m2,cycle_di_W_m2,cycle_dif_W_m2,cycle_dib_W_m2,"
           "cycle_wi_W_m2_s2\n";
        if (o.distributed) {
            auto w2=output(dir/"distributed.csv");
            w2<<"id,phase_s,reservoir_pa,excess_pa,history_pa,history_next_pa\n";
            const auto& stopped=o.history->continuation_pa;
            for (std::size_t i=0;i<data.size();++i) if (data[i]) {
                for (std::size_t k=0;k<o.w2.size();++k) {
                    const auto& a=data[i]->history[k];
                    w2<<tree[i].id<<','<<k*dt<<','<<o.w2[k]<<','<<a.cycle+a.pressure-o.w2[k]
                      <<','<<stopped[k]<<','<<stopped[k+o.w2.size()]<<'\n';
                }
            }
            w2.close();
            report<<"Distributed W2 and zero-inflow history (Eqs. 10, 11, 15, 16). "
                    "Terminal RCR terms use piecewise-linear outflows with two stopped beats. "
                    "Check the stopped run starts from the same state. The reduction neglects "
                    "flow inertia and viscous losses along the conduit. Reference CT = "
                  <<o.distributed->ct<<" m³/Pa, RT = "<<o.history->tau_s/o.distributed->ct
                  <<" Pa s/m³. ";
        } else report<<"Monoexponential zero-inflow history. Terminal RCR flow derivative terms are omitted. ";
        report<<"Reference history tau = "
              <<o.history->tau_s<<" s and Pout = "<<o.history->outflow_pa
              <<" Pa. P(0) is the prepared inlet pressure. Previous and older exclude Pout and assume repeated cycles. "
                "Historical velocity is zero at the inlet and Qhis/Aref downstream (Eq. 17).\n\n";
    }
    if (o.matched) {
        c=output(dir/"conduit.csv");
        c<<"id,phase_s,conduit_pa,conduit_q_m3_s,peripheral_pa,peripheral_q_m3_s,"
           "forward_pa,backward_pa,cardiac_pa,vascular_pa,cardiac_q_m3_s,vascular_q_m3_s,"
           "di_W_m2,dif_W_m2,dib_W_m2,cycle_peripheral_pa\n";
        report<<"Matched pressure reference = "<<o.reference<<" Pa. Verify identical geometry "
                "and inlet forcing, diastolic initialization and purely resistive Zc outlets. "
                "The subtraction assumes linear superposition. Conduit WIA uses Qcon/Aref. "
                "Cardiac and vascular terms use the W3 approximation.\n\n";
    }
    report<<"| Station | Delay (s) | Delay source | History / P | Last beat / P | Conduit / P |\n"
            "|---|---:|---|---:|---:|---:|\n";
    auto write=[](std::ostream& out,const Intensity& x) {
        out<<','<<x.total<<','<<x.forward<<','<<x.backward;
    };
    for (std::size_t i=0;i<data.size();++i) {
        if (!data[i]) continue;
        const auto& x=*data[i];
        const auto& id=tree[i].id;
        const auto source=o.arrivals.contains(id)?"provided":"path";
        report<<"| "<<id<<" | "<<x.arrival_s<<" | "<<source<<" | "<<x.history_fraction
              <<" | "<<x.previous_fraction<<" | "<<x.conduit_fraction<<" |\n";
        for (std::size_t k=0;k<x.excess_w3.size();++k) {
            w<<id<<','<<k*dt<<','<<x.arrival_s<<','<<source<<','<<x.reservoir_w3[k]
             <<','<<x.excess_w3[k]<<'\n';
            if (o.history) {
                const auto& a=x.history[k];
                h<<id<<','<<k*dt<<','<<a.pressure<<','<<a.previous<<','<<a.older<<','
                 <<a.cycle<<','<<a.flow<<','<<a.cycle_flow;
                write(h,a.original);
                write(h,a.corrected);
                h<<','<<a.corrected.total/(dt*dt)<<'\n';
            }
            if (o.matched) {
                const auto& a=x.conduit[k];
                c<<id<<','<<k*dt<<','<<a.p<<','<<a.q<<','<<a.peripheral_p<<','<<a.peripheral_q
                 <<','<<a.forward_p<<','<<a.backward_p<<','<<a.cardiac_p<<','<<a.vascular_p
                 <<','<<a.cardiac_q<<','<<a.vascular_q;
                write(c,a.intensity);
                c<<','<<a.cycle_peripheral_p<<'\n';
            }
        }
    }
    w.close();
    if (o.history) h.close();
    if (o.matched) c.close();
}

void report(const fs::path& dir, const Options& o, const Series& time,
            const std::vector<Station>& tree, const Results& results, const Beats& beats,
            const CombinedData& combined) {
    const auto& a=*results.front();
    auto out=output(dir/"report.md");
    out<<std::setprecision(10);
    out<<"# EONWaveAnalysis " EONWAVE_VERSION "\n\n"
       <<"Uniform synchronized SI samples from "<<time.front()<<" to "<<time.back()
       <<" s. N = "<<time.size()<<", fs = "<<1/a.dt<<" Hz, dt = "<<a.dt<<" s. ";
    if (o.cycle) out<<"Selected cycle "<<*o.cycle<<". ";
    out<<"Density = "<<o.cfg.rho<<" kg/m³. See stations.csv for each supplied speed, "
          "its source, reference area, characteristic impedance and topology.\n\n"
          "![Forward and backward pressure changes](spacetime.svg)\n\n"
          "## Stations\n\n"
          "| Station | c (m/s) | Speed source | Zc (Pa s/m³) | Reflection magnitude |\n"
          "|---|---:|---|---:|---:|\n";
    for (std::size_t i=0; i<tree.size(); ++i) {
        const auto& s=tree[i];
        auto source=s.vessel.speed_source;
        std::replace(source.begin(),source.end(),'|','/');
        std::replace(source.begin(),source.end(),'<','(');
        out<<"| "<<s.id<<" | "<<s.vessel.speed_m_s<<" | "<<source<<" | "
           <<s.vessel.impedance(o.cfg.rho)<<" | ";
        if (results[i]) out<<results[i]->reflection_magnitude;
        out<<" |\n";
    }
    out<<"\n## Assumptions and timing\n\n";
    if (o.separation) out<<"The baseline tables and figure use the following conventions. ";
    out<<"Local linear waves, real constant Zc, fixed reference area, dU = dQ/A, "
          "positive flow downstream. Directional traces are changes from sample zero. "
          "Interval increments and derivative products are recorded at the right endpoint "
          "(first row uses zero). Their interval centers precede the timestamps by "
       <<a.dt/2<<" s. Filter is "
       <<(o.cfg.smooth?"circular symmetric FIR [1,2,1]/4 on P and Q, zero phase on retained bins, periodic boundaries"
                       :"none, zero added filter phase")
       <<". Upstream acquisition and preprocessing phase are unknown. ";
    if (o.cfg.timing_bound_s)
        out<<"Declared relative timing uncertainty ≤ "<<*o.cfg.timing_bound_s
           <<" s. Tables give 2πf times that bound in radians for directly paired channels. ";
    else out<<"Relative timing uncertainty unknown. Timing bounds are blank. ";
    out<<"No inferred alignment or phase correction. Timing bounds do not bound nonlinear "
          "errors in separated components.\n\n"
          "Rectangular DFT, negative exponential, "<<a.bins.size()-1<<" positive frequencies, "
          "spacing "<<1/(time.size()*a.dt)<<" Hz. Relative floor "<<o.cfg.relative_floor
       <<". Use whole periods without the repeated endpoint to minimize leakage. "
          "Blank fields indicate unavailable or unresolved quantities. "
          "Phase residual is wrapped measured forward phase minus predicted phase, in radians. "
          "Delay uses the nearest cycle to the supplied travel time. A wrong prior by half "
          "a period can select the wrong branch. Raw attenuation includes junction gains. The adjusted column removes ideal first-pass junction gains.\n\n"
          "## Interpretation\n\n"
          "Space-time rows follow input order with distance labels. Both panels share a "
          "scale and use at most 960 time averages. Parent links are in stations.csv. "
          "Sources use lossless, first-return paths and real loads. Signed matches are "
          "individual correlations, not probabilities or unique localizations. "
          "Neighboring echoes, dispersion, multiple reflections and distributed loads can confound them.\n\n";
    if (o.rc)
        out<<"Root flow drives a two-element reservoir with piecewise-linear inflow. R = "
           <<o.rc->resistance<<" Pa s/m³, C = "<<o.rc->compliance<<" m³/Pa, P∞ = "
           <<o.rc->asymptote_pa<<" Pa, initial reservoir pressure = "<<o.rc->initial_pa<<" Pa.\n";
    else out<<"Reservoir disabled. Supply --rc with independent parameters and root inflow.\n";
    if (o.network) {
        out<<"\n## Frequency-domain network\n\n"
              "Lossless linear segments, real constant wave speeds, continuous pressure and "
              "conserved flow at junctions. Network impedances are incremental and evaluated "
              "at distal stations. DC measurement errors are omitted. Phase error is measured "
              "minus modeled, wrapped in radians. Pressure gains refer to root incident pressure. "
              "See network.csv and reflections.csv for complex single and repeated returns. "
              "Sensitivity describes a local perturbation, not unique source attribution. "
              "The separate sources.csv uses static loads only.\n\n";
        for (auto& load:o.loads)
            out<<"- "<<load.id<<" RCR, Rp = "<<load.proximal<<" Pa s/m³, Rd = "
               <<load.distal<<" Pa s/m³, C = "<<load.compliance<<" m³/Pa\n";
    }
    if (o.valve_reference) {
        const auto valve=valve_reflection(a,*o.valve_reference,o.cfg.relative_floor);
        auto table=output(dir/"valve.csv");
        table<<"t,pf_pa,pb_pa,qf_m3_s,qb_m3_s,rv\n";
        std::size_t masked=0;
        for (std::size_t i=0;i<time.size();++i) {
            const auto& x=valve.samples[i];
            table<<time[i]<<','<<x.pf<<','<<x.pb<<','<<x.qf<<','<<x.qb<<',';
            if (x.rv) table<<*x.rv;
            else ++masked;
            table<<'\n';
        }
        table.close();
        out<<"## Inlet reflection (Alastruey et al. 2009, Eqs. 26-29)\n\n"
              "Root must be at the aortic inlet. Real elastic Z0 = "<<a.z
           <<" Pa s/m^3, pressure datum "<<*o.valve_reference<<" Pa. "
              "valve.csv uses the synchronized time samples after any requested smoothing. "
              "Effective Rv = Pf/Pb includes the prescribed drive and can exceed one. "
              "It depends on the datum and cannot identify leaflet motion or passive energy gain. "
              "Blank for |Pb| <= "<<valve.incident_floor_pa<<" Pa ("<<masked<<" samples).\n\n";
    }
    if (o.w3) combined_tables(dir,o,tree,combined,a.dt,out);
    if (o.comparison) audit::write(dir,*o.comparison,*o.history,*combined.front(),a.dt,out);
    if (o.storage) tables::storage(dir,*o.storage,a.dt,o.comparison?&o.comparison->pressure:nullptr,out);
    if (o.history && o.matched) tables::sources(dir,tree,results,combined,o.history->outflow_pa,out);
    if (o.separation) tables::separated(dir,*o.separation,tree,beats,time,out);
    if (!o.load_distances.empty()) tables::ac_loads(dir,tree,beats,out);
    if (o.beat) beat_tables(dir,o,tree,beats,out);
    out.close();
}
} // namespace

int main(int argc, char** argv) {
    if (argc==2 && std::string_view(argv[1])=="--help") { std::cout<<usage; return 0; }
    if (argc<4) { std::cerr<<usage; return 2; }
    try {
        if (std::string_view(argv[1])=="--opening-ledger") {
            opening_ledger(argc,argv);
            return 0;
        }
        if (std::string_view(argv[1])=="--pressure-pairs") {
            pressure_pairs(argc,argv);
            return 0;
        }
        auto opts=parse(argc,argv);
        auto tree=topology(argv[1]);
        auto net=scatter(tree,opts.cfg.rho);
        Series time;
        Beats beats(tree.size());
        auto results=calculate(argv[2],tree,opts,time,beats);
        if (opts.distributed) load_terminals(opts,time,*results.front(),tree);
        auto combined=combine(opts,tree,net,results,time,beats);
        if (opts.arrest) {
            Series u;
            for (const auto& w:beats.front().beat->waves) u.push_back(w.u);
            opts.comparison=audit::read(*opts.arrest,*results.front(),tree,
                                       opts.cfg.rho,*opts.history,u);
        }
        std::vector<NetworkBin> bins;
        if (opts.network) {
            Series frequencies;
            for (auto& b:results.front()->bins) frequencies.push_back(b.hz);
            bins=network_spectrum(tree,frequencies,opts.loads,opts.cfg.rho);
        }
        fs::path dir=argv[3];
        if (!fs::create_directories(dir)) throw std::runtime_error("output directory exists");
        export_tables(dir,tree,net,results,time,opts);
        if (opts.network) network_tables(dir,tree,results,bins);
        spacetime(dir,tree,net,results,time);
        report(dir,opts,time,tree,results,beats,combined);
        std::cout<<"Analyzed "<<time.size()<<" samples at "<<1/results.front()->dt
                 <<" Hz. Results in "<<dir<<'\n';
    } catch (const std::exception& e) {
        std::cerr<<"eon-wave: "<<e.what()<<'\n';
        return 1;
    }
}
