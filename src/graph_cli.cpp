#include "arterial_csv.hpp"
#include "graph_cycle_csv.hpp"
#include <eonwave/graph.hpp>
#include <iostream>
#include <numeric>
#include <set>
#include <string_view>

using namespace eon::wave;
using namespace eon::wave::csv;
namespace fs=std::filesystem;
namespace {
constexpr auto usage=
    "Usage: eon-graph SEGMENTS.csv LOADS.csv SOURCES.csv OUT\n"
    "  [--links LINKS.csv] [--rho KG_M3] [--mu PA_S] [--profile M|womersley] [--reference PA_S_M3]\n"
    "  [--period SECONDS --samples N [--net-atol M3] [--net-rtol FRACTION]]\n"
    "  [--orifices FILE --harmonics H] (requires --period and --samples)\n"
    "  [--time-symbol be|bdf2 [--orifices FILE]] (all bins, --period and --samples, no --harmonics)\n"
    "Segments: id,from,to,length_m,area_in_m2,c_in_m_s,area_out_m2,c_out_m_s,slices,wall_time_s,geometry\n"
    "Geometry: linear_area, linear_radius, exponential_radius or power_law_wall\n"
    "Optional last column rectangular_aspect: long/short side >= 1 overrides circular friction, 0 keeps it\n"
    "Loads: id,rp_pa_s_m3,rd_pa_s_m3,c_m3_pa (id is the node)\n"
    "Sources: hz,node,q_re,q_im (two-sided Fourier coefficients in m^3/s)\n"
    "Links: id,from,to,r_pa_s_m3,l_pa_s2_m3,c_m3_pa\n"
    "Orifices: id,area_m2,cd (id of a hydraulic link)\n";

TaperProfile shape(const std::string& name) {
    if (name=="linear_area") return TaperProfile::linear_area;
    if (name=="linear_radius") return TaperProfile::linear_radius;
    if (name=="exponential_radius") return TaperProfile::exponential_radius;
    if (name=="power_law_wall") return TaperProfile::power_law_wall;
    throw std::invalid_argument("unknown taper geometry "+name);
}

using Nodes=std::map<std::string,std::size_t>;
Nodes read_graph(Graph& g,const char* segments,const char* loads,const char* links) {
    Nodes ids;
    const auto edge=[&](const Row& row) {
        for (std::size_t i=0;i<3;++i) {
            const auto& name=row[i];
            if (name.empty() ||
                name.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-")!=std::string::npos)
                throw std::invalid_argument("invalid graph identifier");
            if (i && ids.emplace(name,g.nodes.size()).second) g.nodes.push_back(name);
        }
    };
    Csv tubes(segments);
    auto header=tubes.header;
    const bool aspect=header.back()=="rectangular_aspect";
    if (aspect) header.pop_back();
    const bool uniform=header==Row{"id","from","to","length_m","area_m2","c_m_s","c_source","r_from","r_to"};
    if (!uniform && header!=Row{"id","from","to","length_m","area_in_m2","c_in_m_s",
                                "area_out_m2","c_out_m_s","slices","wall_time_s","geometry"})
        throw std::invalid_argument("invalid segment header");
    Row row;
    while (tubes.read(row)) {
        edge(row);
        Vessel first{number(row[4]),number(row[5]),uniform?row[6]:"endpoint"};
        Taper tube{row[0],row[1],row[2],number(row[3]),first,first};
        if (aspect) tube.rectangular_aspect=number(row.back());
        if (uniform) {
            for (auto i:{7,8}) if (!row[i].empty() && number(row[i])!=0.)
                throw std::invalid_argument("remove tracking reflections for graph loads");
        } else {
            tube.outlet={number(row[6]),number(row[7]),"endpoint"};
            tube.slices=number<unsigned>(row[8]);
            tube.wall_time_s=number(row[9]);
            tube.profile=shape(row[10]);
        }
        g.segments.push_back(std::move(tube));
    }
    if (links) {
        Csv connections(links);
        if (connections.header!=Row{"id","from","to","r_pa_s_m3","l_pa_s2_m3","c_m3_pa"})
            throw std::invalid_argument("invalid link header");
        while (connections.read(row)) {
            edge(row);
            g.links.push_back({row[0],row[1],row[2],number(row[3]),number(row[4]),number(row[5])});
        }
    }
    Csv ends(loads);
    if (ends.header!=Row{"id","rp_pa_s_m3","rd_pa_s_m3","c_m3_pa"})
        throw std::invalid_argument("invalid RCR header");
    while (ends.read(row)) {
        if (!ids.contains(row[0])) throw std::invalid_argument("unknown terminal node "+row[0]);
        g.loads.push_back({row[0],number(row[1]),number(row[2]),number(row[3])});
    }
    return ids;
}

std::vector<Orifice> read_orifices(const char* path) {
    Csv file(path);
    if (file.header!=Row{"id","area_m2","cd"}) throw std::invalid_argument("invalid orifice header");
    Row row;
    std::vector<Orifice> holes;
    while (file.read(row)) holes.push_back({row[0],number(row[1]),number(row[2])});
    if (holes.empty()) throw std::invalid_argument("missing orifices");
    return holes;
}

GraphCycleResult solve(const Graph& graph,const Nodes& ids,const char* path,double reference,
                       const CycleOptions& options,const char* orifices,unsigned high) {
    Csv sources(path);
    if (sources.header!=Row{"hz","node","q_re","q_im"})
        throw std::invalid_argument("invalid source header");
    std::map<double,std::map<std::size_t,Complex>> drives;
    Row row;
    while (sources.read(row)) {
        const double hz=number(row[0]);
        if (!ids.contains(row[1])) throw std::invalid_argument("unknown source "+row[1]);
        const Complex amplitude{number(row[2]),number(row[3])};
        if (hz<0 || (hz==0 && amplitude.imag()!=0))
            throw std::invalid_argument("use nonnegative frequencies and real DC");
        if (!drives[hz].emplace(ids.at(row[1]),amplitude).second)
            throw std::invalid_argument("duplicate source node at same frequency");
    }
    if (drives.empty()) throw std::invalid_argument("missing source coefficients");
    GraphCycleResult result;
    auto& bins=result.bins;
    for (const auto& [hz,drive]:drives) {
        auto& bin=bins.emplace_back(GraphBin{hz,std::vector<Complex>(ids.size()),{}});
        for (auto [i,q]:drive) bin.source[i]=q;
        if (!orifices && !options.stepped()) bin.response=solve_graph(graph,hz,bin.source,reference);
    }
    if (!orifices && !options.stepped()) return result;
    const auto grid=options.grid(bins);
    if (options.stepped()) high=static_cast<unsigned>(grid.size()/2);
    else if (high<grid.harmonics().back() || high>(grid.size()-1)/2 || high>511)
        throw std::invalid_argument("retain all inputs, at most 511 harmonics and strictly below Nyquist");
    std::vector<std::vector<Complex>> sources_full(high+1,std::vector<Complex>(ids.size()));
    for (std::size_t j=0;j<bins.size();++j) sources_full[grid.harmonics()[j]]=std::move(bins[j].source);
    const auto holes=orifices?read_orifices(orifices):std::vector<Orifice>{};
    return solve_graph_cycle(graph,grid.period_s(),sources_full,holes,reference,
                             {options.symbol,options.stepped()?grid.size():0});
}

void pair(std::ostream& stream,Complex z) {
    stream<<','<<z.real()<<','<<z.imag();
}
double sum(const Series& v) { return std::accumulate(v.begin(),v.end(),0.); }

void write(const fs::path& dir,const Graph& g,const GraphCycleResult& result,double reference,
           const Nodes& ids,const std::optional<CycleOptions>& cycle) {
    const auto& bins=result.bins;
    std::optional<HarmonicCycle> grid;
    if (cycle) grid=cycle->grid(bins);
    if (!fs::create_directories(dir)) throw std::runtime_error("output directory exists");
    auto nodes=output(dir/"nodes.csv"),tubes=output(dir/"segments.csv"),links=output(dir/"links.csv");
    auto loads=output(dir/"terminals.csv"),audit=output(dir/"balance.csv");
    nodes<<"hz,node,p_re,p_im,q_source_re,q_source_im,input_w\n";
    tubes<<"hz,id,q_start_re,q_start_im,q_end_re,q_end_im,loss_w\n";
    links<<"hz,id,exchange_re,exchange_im,storage_re,storage_im,loss_w\n";
    loads<<"hz,node,q_re,q_im,loss_w\n";
    audit<<"hz,scaled_residual,max_imbalance_m3_s,input_w,segment_w,link_w,terminal_w,residual_w\n";
    for (const auto& [hz,q,r]:bins) {
        const auto& p=r.power;
        for (std::size_t i=0;i<g.nodes.size();++i) {
            nodes<<hz<<','<<g.nodes[i];
            pair(nodes,r.pressure[i]);
            pair(nodes,q[i]);
            nodes<<','<<p.source_w[i]<<'\n';
        }
        for (std::size_t i=0;i<g.segments.size();++i) {
            tubes<<hz<<','<<g.segments[i].id;
            pair(tubes,r.flow[i].start);
            pair(tubes,r.flow[i].end);
            tubes<<','<<p.segment_w[i]<<'\n';
        }
        for (std::size_t i=0;i<g.links.size();++i) {
            links<<hz<<','<<g.links[i].id;
            pair(links,r.links[i].exchange);
            pair(links,r.links[i].storage);
            links<<','<<p.link_w[i]<<'\n';
        }
        for (std::size_t i=0;i<g.loads.size();++i) {
            loads<<hz<<','<<g.loads[i].id;
            pair(loads,r.terminal[i]);
            loads<<','<<p.terminal_w[i]<<'\n';
        }
        audit<<hz<<','<<r.scaled_residual<<','<<r.max_imbalance_m3_s<<','<<sum(p.source_w)
             <<','<<sum(p.segment_w)<<','<<sum(p.link_w)<<','<<sum(p.terminal_w)<<','<<p.residual_w<<'\n';
    }
    nodes.close();
    tubes.close();
    links.close();
    loads.close();
    audit.close();
    auto report=output(dir/"report.md");
    report<<"# Harmonic graph\n\n"<<g.nodes.size()<<" nodes, "<<g.segments.size()<<" vessels, "
          <<g.links.size()<<" links, "<<g.loads.size()<<" RCR loads, "<<bins.size()<<" frequencies. "
          <<"Density "<<g.rho<<" kg/m^3, viscosity "<<g.viscosity<<" Pa s, velocity profile ";
    write_profile(report,g)<<". Numerical reference impedance "<<reference<<" Pa s/m^3.\n\n"
          "Normalized two-sided coefficients with exp(+i omega t). Pressures are relative to "
          "the common outlet reference in Pa. Flows in m^3/s are positive from start to end, "
          "into a source node or out through a terminal. Storage measures the rate of displacement. "
          "Mean active powers use Re(P conj(Q)) at DC and any real Nyquist bin, twice that elsewhere. "
          "The power residual subtracts all losses from the summed input.\n";
    for (const auto& segment:g.segments) if (segment.rectangular_aspect)
        report<<"\nSegment "<<segment.id<<" uses rectangular impedance at aspect ratio "
              <<segment.rectangular_aspect<<". The supplied area and speed set wall compliance.\n";
    if (grid) cycle_tables(dir,g,ids,bins,*cycle,*grid,report);
    if (!result.openings.empty()) {
        auto summary=output(dir/"orifices.csv"),loss=output(dir/"orifice_drop.csv");
        summary<<"id,iterations,quadrature_samples,relative_flow_residual,mean_quadratic_w,"
                 "projected_error_pa,omitted_rms_pa\n";
        loss<<"id,hz,drop_re,drop_im\n";
        for (const auto& opening:result.openings) {
            summary<<opening.id<<','<<result.iterations<<','<<result.quadrature_samples<<','
                   <<result.relative_flow_residual<<','<<opening.mean_power_w<<','
                   <<opening.projected_error_pa<<','<<opening.omitted_rms_pa<<'\n';
            for (std::size_t h=0;h<bins.size();++h) {
                loss<<opening.id<<','<<bins[h].hz;
                pair(loss,opening.pressure_drop_pa[h]);
                loss<<'\n';
            }
        }
        summary.close();
        loss.close();
        if (cycle->stepped())
            report<<"\nQuadratic pressure acts on all step values. Omitted RMS is zero by construction. "
                    "Refine the time step to assess aliasing and numerical dissipation. ";
        else
            report<<"\nQuadratic orifice losses computed by harmonic balance with "<<bins.size()-1
                  <<" positive harmonics. Check the omitted pressure RMS and refine the harmonic band. ";
        report<<"Per-bin link power can be negative due to harmonic transfer. Sum over frequencies "
                "to obtain cycle-mean dissipation. orifice_drop.csv isolates the quadratic term.\n";
    }
    report.close();
}
} // namespace

int main(int argc,char** argv) try {
    if (argc==2 && std::string_view(argv[1])=="--help") { std::cout<<usage; return 0; }
    if (argc<5 || (argc-5)%2) { std::cerr<<usage; return 2; }
    Graph graph;
    CycleOptions options;
    const char* links=nullptr;
    const char* orifices=nullptr;
    unsigned high=0;
    double reference=1.e8;
    std::set<std::string_view> seen;
    for (int i=5;i<argc;i+=2) {
        const std::string_view flag=argv[i];
        if (!seen.insert(flag).second) throw std::invalid_argument("duplicate option");
        if (flag=="--links") links=argv[i+1];
        else if (flag=="--orifices") orifices=argv[i+1];
        else if (flag=="--harmonics") high=number<unsigned>(argv[i+1]);
        else if (flag=="--reference") reference=number(argv[i+1]);
        else if (flag=="--period") options.period=number(argv[i+1]);
        else if (flag=="--samples") options.samples=number<std::size_t>(argv[i+1]);
        else if (flag=="--time-symbol") {
            const std::string_view rule=argv[i+1];
            if (rule=="be") options.symbol=TimeSymbol::backward_euler;
            else if (rule=="bdf2") options.symbol=TimeSymbol::bdf2;
            else throw std::invalid_argument("expected --time-symbol be or bdf2");
        }
        else if (flag=="--net-atol") options.atol=number(argv[i+1]);
        else if (flag=="--net-rtol") options.rtol=number(argv[i+1]);
        else if (flag=="--rho") graph.rho=number(argv[i+1]);
        else if (flag=="--mu") graph.viscosity=number(argv[i+1]);
        else if (flag=="--profile") set_profile(graph,argv[i+1]);
        else throw std::invalid_argument("unknown option "+std::string(flag));
    }
    std::optional<CycleOptions> cycle;
    if (seen.contains("--period") || seen.contains("--samples") || seen.contains("--net-atol") ||
        seen.contains("--net-rtol") || options.stepped()) {
        if (!seen.contains("--period") || !seen.contains("--samples"))
            throw std::invalid_argument("use --period and --samples together");
        cycle=options;
    }
    if (options.stepped()) {
        if (seen.contains("--harmonics") || options.samples>1024)
            throw std::invalid_argument("step symbols use all bins, no --harmonics and at most 1024 steps");
    } else if (seen.contains("--orifices")!=seen.contains("--harmonics") || (orifices && !cycle))
        throw std::invalid_argument("use --orifices with --harmonics, --period and --samples");
    const auto ids=read_graph(graph,argv[1],argv[2],links);
    const auto result=solve(graph,ids,argv[3],reference,options,orifices,high);
    write(argv[4],graph,result,reference,ids,cycle);
    std::cout<<"Solved "<<graph.nodes.size()<<" nodes, "<<result.bins.size()<<" frequencies\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr<<"eon-graph: "<<e.what()<<'\n';
    return 1;
}
