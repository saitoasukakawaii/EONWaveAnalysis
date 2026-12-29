#include <eonwave/transient.hpp>
#include <eonwave/third_order.hpp>
#include "balance_csv.hpp"
#include "arterial_csv.hpp"
#include "observation_csv.hpp"
#include "fft.hpp"
#include <iostream>
#include <limits>
#include <numbers>
#include <set>
#include <string_view>

namespace fs=std::filesystem;
using namespace eon::wave;
using namespace eon::wave::csv;
namespace {
constexpr auto usage="eon-periodic GRAPH.csv LOADS.csv INFLOW.csv NEW_DIR --resistance total|distal|pure|explicit\n"
    "  [--area] [--ends] [--match-ac] [--second-order|--third-order] [--sites FILE.csv] [--wall-reference PA|--mean-wall PA]\n"
    "  [--harmonic-balance [--balance-tol E] [--balance-iterations N] [--balance-history M]\n"
    "                      [--balance-refine N] [--balance-oversample N] [--balance-doublings N]\n"
    "                      [--balance-shift S] [--balance-memory-mib N] [--balance-tail]]\n"
    "  [--wall-time S] [--walls FILE.csv] [--rho KG_M3] [--mu PA_S] [--profile GAMMA|womersley] [--pout PA] [--bins N] [--drive-bins K] [--cycles N --substeps K]\n"
    "  [--observations FILE.csv [--fit-bins K] [--clock-bound S] [--observation-changes]]\n";

using Sites=std::vector<std::size_t>;
Sites select_sites(const char* path,const std::vector<Station>& tree) {
    std::set<std::string> requested;
    if (path) {
        Csv file(path);
        if (file.header!=Row{"id"}) throw std::invalid_argument("sites must have a single id column");
        Row row;
        while (file.read(row)) {
            if (row[0].empty() || !requested.insert(row[0]).second)
                throw std::invalid_argument("empty or duplicate site id");
        }
        if (requested.empty()) throw std::invalid_argument("missing site ids");
        requested.insert("root");
    }
    Sites sites;
    for (std::size_t i=0;i<tree.size();++i)
        if (!path || requested.erase(tree[i].id)) sites.push_back(i);
    if (!requested.empty()) throw std::invalid_argument("unknown site "+*requested.begin());
    return sites;
}

void propagation(const fs::path& dir,const PeriodicSolution& sol,const std::vector<Station>& tree,
                 const Sites& sites) {
    auto out=output(dir/"propagation.csv");
    out<<"hz,id,wall_time_s,alpha_np_m,beta_rad_m,phase_speed_m_s,gain,phase_rad,phase_vs_elastic_rad,"
         "zc_re,zc_im,pf_mid_re,pf_mid_im,pb_mid_re,pb_mid_im\n";
    for (const auto& bin:sol.bins) for (auto i:sites) {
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

void signals(const fs::path& path,const auto& sol,const std::vector<Station>& tree,
             const Series& t,const std::vector<Series>& areas,const Sites& sites) {
    auto stream=output(path);
    stream<<"t";
    std::vector<std::pair<Series,Series>> fields;
    for (auto i:sites) {
        auto id=i?"m"+tree[i].id:"root";
        stream<<','<<id<<"_mid_p,"<<id<<"_mid_q";
        if (!areas.empty()) stream<<','<<id<<"_mid_area";
        fields.push_back(sol.signals(i));
    }
    stream<<'\n';
    for (std::size_t j=0;j<t.size();++j) {
        stream<<t[j];
        for (std::size_t i=0;i<fields.size();++i) {
            stream<<','<<fields[i].first[j]<<','<<fields[i].second[j];
            if (!areas.empty()) stream<<','<<areas[i][j];
        }
        stream<<'\n';
    }
    stream.close();
}
void endpoints(const fs::path& path,const std::vector<SegmentEnds>& ports,const std::vector<Station>& tree,
               const Series& time,const Sites& sites,bool area,bool total) {
    auto out=output(path);
    out<<"id,t,p_start_pa,q_start_m3_s,p_end_pa,q_end_m3_s";
    if (area) out<<",area_start_m2,area_end_m2";
    if (total) out<<",total_start_pa,total_end_pa";
    out<<'\n';
    for (std::size_t k=1;k<sites.size();++k) {
        const auto i=sites[k];
        const auto& [a,b]=ports[k-1];
        for (std::size_t j=0;j<time.size();++j) {
            out<<tree[i].id<<','<<time[j]<<','<<a.pressure_pa[j]<<','<<a.flow_m3_s[j]
               <<','<<b.pressure_pa[j]<<','<<b.flow_m3_s[j];
            if (area) out<<','<<a.area_m2[j]<<','<<b.area_m2[j];
            if (total) out<<','<<a.total_pa[j]<<','<<b.total_pa[j];
            out<<'\n';
        }
    }
    out.close();
}
void nonlinear_harmonics(const fs::path& path,const std::vector<SecondOrderBin>& bins,
                         const std::vector<Station>& tree,const Sites& sites) {
    auto harmonics=output(path);
    harmonics<<"hz,id,p_start_re,p_start_im,q_start_re,q_start_im,p_mid_re,p_mid_im,q_mid_re,q_mid_im,"
               "p_end_re,p_end_im,q_end_re,q_end_im,total_start_re,total_start_im,total_end_re,total_end_im,"
               "area_mid_re,area_mid_im\n";
    for (const auto& b:bins) for (auto i:sites) {
        const auto& x=b.fields[i];
        harmonics<<b.hz<<','<<tree[i].id;
        for (auto v:{x.start_p,x.start_q,x.mid_p,x.mid_q,x.p,x.q,x.start_total,x.total,x.mid_area})
            harmonics<<','<<v.real()<<','<<v.imag();
        harmonics<<'\n';
    }
    harmonics.close();
}
struct Changes { std::size_t pressure{},flow{}; };
Changes correction_tables(const fs::path& dir,const auto& sol,const std::vector<Station>& tree,
                          const Sites& sites,const SecondOrderSolution* previous=nullptr) {
    Changes counts;
    nonlinear_harmonics(dir/(previous?"third_order_harmonics.csv":"second_order_harmonics.csv"),
                         sol.bins,tree,sites);
    if (previous) {
        auto scales=output(dir/"third_order_scale.csv");
        scales<<"id,p_cubic_rms_pa,q_cubic_rms_m3_s,p_quadratic_rms_pa,q_quadratic_rms_m3_s\n";
        for (std::size_t i=0;i<tree.size();++i) {
            double p3=0,q3=0,p2=0,q2=0;
            for (std::size_t h=0;h<sol.bins.size();++h) {
                const auto& a=previous->linear.bins[h].fields[i];
                const auto& b=previous->bins[h].fields[i];
                const auto& c=sol.bins[h].fields[i];
                const double scale=h?std::sqrt(2.):1.;
                p3=std::hypot(p3,scale*std::abs(c.mid_p-b.mid_p));
                q3=std::hypot(q3,scale*std::abs(c.mid_q-b.mid_q));
                p2=std::hypot(p2,scale*std::abs(b.mid_p-a.mid_p));
                q2=std::hypot(q2,scale*std::abs(b.mid_q-a.mid_q));
            }
            if (i && p3>0 && p3>=p2) ++counts.pressure;
            if (i && q3>0 && q3>=q2) ++counts.flow;
            scales<<tree[i].id<<','<<p3<<','<<q3<<','<<p2<<','<<q2<<'\n';
        }
        scales.close();
    }
    return counts;
}

void quadratic_scales(const fs::path& dir,const SecondOrderSolution& sol,const std::vector<Station>& tree) {
    auto changes=output(dir/"second_order_scale.csv");
    changes<<"id,max_pressure_ratio,max_velocity_ratio,panels_per_half,product_samples,"
             "p_change_rms_pa,q_change_rms_m3_s,p_linear_ac_rms_pa,q_linear_ac_rms_m3_s\n";
    // Keep the expansion scales for every edge even when waveforms are filtered.
    for (std::size_t i=0;i<tree.size();++i) {
        const auto& s=sol.scales[i];
        double dp=0,dq=0,p=0,q=0;
        for (std::size_t h=0;h<sol.bins.size();++h) {
            const auto& a=sol.linear.bins[h].fields[i];
            const auto& b=sol.bins[h].fields[i];
            const double scale=h?std::sqrt(2.):1.;
            dp=std::hypot(dp,scale*std::abs(b.mid_p-a.mid_p));
            dq=std::hypot(dq,scale*std::abs(b.mid_q-a.mid_q));
            if (h) {
                p=std::hypot(p,scale*std::abs(a.mid_p));
                q=std::hypot(q,scale*std::abs(a.mid_q));
            }
        }
        changes<<tree[i].id<<','<<s.max_pressure_ratio<<','<<s.max_velocity_ratio<<','
               <<s.panels_per_half<<','<<sol.product_samples<<','<<dp<<','<<dq<<','<<p<<','<<q<<'\n';
    }
    changes.close();
}
void replay(const fs::path& dir,CharacteristicTree state,unsigned beats,unsigned steps,
            const std::vector<Station>& tree,const std::vector<RCR>& loads,
            const Series& t,const Series& q,const Sites& sites) {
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
            for (auto j:sites) {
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
        for (auto j:sites) {
            auto name=j?"m"+tree[j].id:"root";
            *file<<','<<name<<"_mid_p,"<<name<<"_mid_q";
        }
        *file<<'\n';
    }
    auto record=[&](std::ostream& file,double time,const TransientSample& s) {
        file<<time;
        for (auto j:sites) file<<','<<s.pressure[j]<<','<<s.flow[j];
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
    BalanceOptions options;
    OperatingWall wall;
    ObservationOptions comparison;
    unsigned bins=64,beats=0,steps=16;
    std::optional<unsigned> drive_bins;
    bool area=false,match_ac=false,quadratic=false,cubic=false,ends=false;
    const char* selection=nullptr;
    std::string mode;
    for (int i=5;i<argc;++i) {
        std::string arg=argv[i];
        if (arg=="--area") {area=true;continue;}
        if (arg=="--ends") {ends=true;continue;}
        if (arg=="--match-ac") {match_ac=true;continue;}
        if (arg=="--second-order") {quadratic=true;continue;}
        if (arg=="--third-order") {cubic=true;continue;}
        if (arg=="--harmonic-balance") {options.requested=true;continue;}
        if (arg=="--balance-tail") {options.set(arg,nullptr);continue;}
        if (arg=="--observation-changes") {comparison.set(arg,nullptr);continue;}
        if (i+1==argc) throw std::invalid_argument("missing option value");
        if (arg=="--rho") model.rho=number(argv[i+1]);
        else if (arg.starts_with("--balance-")) options.set(arg,argv[i+1]);
        else if (arg=="--observations" || arg=="--fit-bins" || arg=="--clock-bound")
            comparison.set(arg,argv[i+1]);
        else if (arg=="--sites") {
            if (selection) throw std::invalid_argument("duplicate --sites");
            selection=argv[i+1];
        }
        else if (arg=="--wall-reference" || arg=="--mean-wall") wall.set(arg,argv[i+1]);
        else if (arg=="--wall-time") model.wall_time_s=number(argv[i+1]);
        else if (arg=="--walls") walls(argv[i+1],model);
        else if (arg=="--mu") model.viscosity=number(argv[i+1]);
        else if (arg=="--profile") set_profile(model,argv[i+1]);
        else if (arg=="--pout") model.outflow_pa=number(argv[i+1]);
        else if (arg=="--cycles") beats=number<unsigned>(argv[i+1]);
        else if (arg=="--substeps") steps=number<unsigned>(argv[i+1]);
        else if (arg=="--bins") bins=number<unsigned>(argv[i+1]);
        else if (arg=="--drive-bins") {
            if (drive_bins) throw std::invalid_argument("duplicate --drive-bins");
            drive_bins=number<unsigned>(argv[i+1]);
        }
        else if (arg=="--resistance") mode=argv[i+1];
        else throw std::invalid_argument("unknown option "+arg);
        ++i;
    }
    if (match_ac && !bins) throw std::invalid_argument("--match-ac requires positive harmonics");
    options.check();
    comparison.check(bins,quadratic || cubic || options.requested);
    if (drive_bins && *drive_bins>bins) throw std::invalid_argument("--drive-bins must not exceed --bins");
    if (mode!="total" && mode!="distal" && mode!="pure" && mode!="explicit")
        throw std::invalid_argument("specify --resistance total, distal, pure or explicit");
    fs::path dir=argv[4];
    if (fs::exists(dir)) throw std::runtime_error("output directory exists");
    auto tree=geometry(argv[1]);
    const auto sites=select_sites(selection,tree);
    if (ends && sites.size()<2) throw std::invalid_argument("--ends needs at least one non-root site");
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
    if (!(dt>0 && std::isfinite(times.size()*dt))) throw std::invalid_argument("invalid cycle duration");
    for (std::size_t i=1;i<times.size();++i)
        if (std::abs(times[i]-times[i-1]-dt)>1.e-6*dt) throw std::invalid_argument("nonuniform cycle");
    Series original;
    if (drive_bins) {
        original=q;
        const detail::Transform plan(q.size());
        q=plan.reconstruct(plan.coefficients(original,*drive_bins));
        // Preserve an exact rest condition only to the precision of the
        // FFT round trip. Truncation can also introduce a real initial flow.
        if (beats && original.front()==0.) {
            double peak=0;
            for (double value:original) peak=std::max(peak,std::abs(value));
            if (std::abs(q.front())<=128*std::numeric_limits<double>::epsilon()*peak) q.front()=0.;
        }
    }
    if (!steps || (beats && (model.viscosity!=0 || q.front()!=0)))
        throw std::invalid_argument("transient replay needs positive substeps, zero viscosity and zero initial flow");
    const bool wall_memory=model.wall_time_s!=0 ||
        std::any_of(model.wall_overrides_s.begin(),model.wall_overrides_s.end(),
                    [](const auto& a){return a.second!=0;});
    if (beats && (mode=="pure" || wall_memory))
        throw std::invalid_argument("transient replay requires elastic walls and RCR loads");
    wall.apply(tree,loads,q,dt,model);
    std::optional<ThirdOrderSolution> third;
    std::optional<SecondOrderSolution> second_only;
    std::optional<PeriodicSolution> baseline;
    std::optional<BalanceSolution> balance;
    if (options.requested) balance=solve_harmonic_balance(tree,loads,q,dt,bins,model,options.settings);
    if (cubic) third=solve_third_order(tree,loads,q,dt,bins,model);
    else if (quadratic) second_only=solve_second_order(tree,loads,q,dt,bins,model);
    else if (!balance) baseline=solve_periodic(tree,loads,q,dt,bins,model);
    const auto* second=third?&third->second:second_only?&*second_only:nullptr;
    const auto& full=second?second->linear:balance?balance->linear:*baseline;
    ObservationTable observations;
    observations.prepare(comparison,tree,times.front(),full,second,third?&*third:nullptr,
                         balance?&*balance:nullptr);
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
    std::optional<PeriodicSolution> absorbing;
    if (match_ac) absorbing=solve_periodic(control,{},q,dt,bins,model,HarmonicLoads::matched);
    std::vector<Series> full_areas,matched_areas,absorbing_areas,second_areas,third_areas,balance_areas;
    if (area) for (auto i:sites) {
        full_areas.push_back(full.midpoint_area(i));
        matched_areas.push_back(matched.midpoint_area(i));
        if (absorbing) absorbing_areas.push_back(absorbing->midpoint_area(i));
        if (second) second_areas.push_back(second->midpoint_area(i));
        if (third) third_areas.push_back(third->midpoint_area(i));
        if (balance) balance_areas.push_back(balance->midpoint_area(i));
    }
    std::optional<CharacteristicTree> transient;
    if (beats) transient.emplace(tree,loads,dt/steps,model.rho,model.outflow_pa);
    // A steady pressure gradient can give a nonpositive distal area even
    // if every midpoint is admissible. Validate before publishing files.
    std::vector<SegmentEnds> full_ports,second_ports,third_ports,balance_ports;
    if (ends) for (auto i:sites) if (i) {
        full_ports.push_back(full.endpoints(i,area));
        if (second) second_ports.push_back(second->endpoints(i,area));
        if (third) third_ports.push_back(third->endpoints(i,area));
        if (balance) balance_ports.push_back(balance->endpoints(i,area));
    }
    if (!fs::create_directories(dir)) throw std::runtime_error("output directory exists");
    observations.write(dir);
    double removed=0;
    if (drive_bins) {
        auto table=output(dir/"drive.csv");
        table<<"t,q_input_m3_s,q_drive_m3_s,q_removed_m3_s\n";
        for (std::size_t j=0;j<q.size();++j) {
            removed=std::hypot(removed,original[j]-q[j]);
            table<<times[j]<<','<<original[j]<<','<<q[j]<<','<<original[j]-q[j]<<'\n';
        }
        table.close();
    }
    if (transient) replay(dir,std::move(*transient),beats,steps,tree,loads,times,q,sites);
    if (selection) {
        auto index=output(dir/"sites.csv");
        index<<"id\n";
        for (auto i:sites) index<<tree[i].id<<'\n';
        index.close();
    }
    wall.write(dir,tree,loads,argv[1]);
    topology(dir,tree);
    signals(dir/"full.csv",full,tree,times,full_areas,sites);
    signals(dir/"matched.csv",matched,tree,times,matched_areas,sites);
    if (ends) endpoints(dir/"ends.csv",full_ports,tree,times,sites,area,false);
    if (second) {
        signals(dir/"second_order.csv",*second,tree,times,second_areas,sites);
        if (ends) endpoints(dir/"second_order_ends.csv",second_ports,tree,times,sites,area,true);
        correction_tables(dir,*second,tree,sites);
        quadratic_scales(dir,*second,tree);
    }
    Changes counts;
    if (third) {
        signals(dir/"third_order.csv",*third,tree,times,third_areas,sites);
        if (ends) endpoints(dir/"third_order_ends.csv",third_ports,tree,times,sites,area,true);
        counts=correction_tables(dir,*third,tree,sites,second);
    }
    if (balance) {
        signals(dir/"balance.csv",*balance,tree,times,balance_areas,sites);
        if (ends) endpoints(dir/"balance_ends.csv",balance_ports,tree,times,sites,area,true);
        nonlinear_harmonics(dir/"balance_harmonics.csv",balance->bins,tree,sites);
        if (!balance->tail.empty())
            nonlinear_harmonics(dir/"balance_tail_harmonics.csv",balance->tail,tree,sites);
        balance_diagnostics(dir,*balance,tree);
    }
    if (absorbing) {
        signals(dir/"matched_ac.csv",*absorbing,tree,times,absorbing_areas,sites);
        auto residual=output(dir/"terminal_match.csv");
        residual<<"hz,id,zc_re,zc_im,fixed_reflection_re,fixed_reflection_im,"
                  "fixed_pb_end_re,fixed_pb_end_im,matched_ac_pb_end_re,matched_ac_pb_end_im\n";
        for (std::size_t h=1;h<matched.bins.size();++h) {
            for (std::size_t i=1;i<tree.size();++i) if (control[i].load) {
                const auto& fixed=matched.bins[h].fields[i];
                const auto& ac=absorbing->bins[h].fields[i];
                const auto z=fixed.propagation->zc;
                const double r=*control[i].load;
                residual<<matched.bins[h].hz<<','<<tree[i].id;
                for (Complex value:{z,(r-z)/(r+z),.5*(fixed.p-z*fixed.q),.5*(ac.p-z*ac.q)})
                    residual<<','<<value.real()<<','<<value.imag();
                residual<<'\n';
            }
        }
        residual.close();
    }
    auto spectrum=output(dir/"harmonics.csv");
    spectrum<<"hz,id,p_mid_re,p_mid_im,q_mid_re,q_mid_im,p_end_re,p_end_im,q_end_re,q_end_im,zin_re,zin_im\n";
    for (auto& b:full.bins) for (auto i:sites) {
        const auto& x=b.fields[i];
        spectrum<<b.hz<<','<<tree[i].id;
        for (Complex v:{x.mid_p,x.mid_q,x.p,x.q,b.inlet_z}) spectrum<<','<<v.real()<<','<<v.imag();
        spectrum<<'\n';
    }
    spectrum.close();
    propagation(dir,full,tree,sites);
    auto params=output(dir/"parameters.csv");
    params<<"rho,mu,profile,pout_pa,mode,fs_hz,bins,mean_q_m3_s,mean_root_pa,rt,cc,cp,ct,tau_s,cycles,substeps\n"
          <<model.rho<<','<<model.viscosity<<',';
    write_profile(params,model)<<','<<model.outflow_pa<<','<<mode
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
    report<<(balance || second?"# Periodic arterial network\n\n":"# Periodic linear arterial network\n\n")
          <<"Prescribed inlet flow. Terminal resistance mode is "
          <<mode<<". See "<<(mode=="pure"?"resistors.csv":"rcr.csv")
          <<" for the loads and tree.csv for "
            "the reference areas and speed sources. Piecewise uniform tubes, continuous "
            "static pressure in the linear model and conserved flow at junctions. No local junction losses.\n\n"
          <<"Density "<<model.rho<<" kg/m^3, dynamic viscosity "<<model.viscosity
          <<(model.friction==Friction::womersley?" Pa s, velocity profile ":" Pa s, profile exponent ");
    write_profile(report,model)<<", downstream pressure "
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
            "harmonics. Truncation can cause ringing.";
    if (!comparison.clock) report<<" No acquisition timing bound supplied.";
    report<<'\n';
    wall.report(report);
    observations.report(report);
    if (ends)
        report<<"\nends.csv gives both ports of each selected positive-length segment of the prescribed-load "
                "tree. Flow is positive downstream at both ends. Optional area columns include the "
                "steady pressure gradient about the segment midpoint. A second-order run also writes "
                "second_order_ends.csv with static and total pressures.\n";
    if (second)
        report<<"\nsecond_order.csv adds one quadratic correction to full.csv. The correction uses "
                "a square-root wall at the linear midpoint mean, conserves total pressure through "
                "junctions and applies the original loads to static pressure. The harmonic table "
                "includes both pressures at vessel ends. Products use "<<second->product_samples
              <<" samples before projection to the original band. Check second_order_scale.csv for "
                "dimensionless excursions and absolute RMS changes. These are diagnostics for "
                "the small-amplitude assumption. Shocks are unresolved. "
                "Controls, propagation, startup and parameters remain linear.\n";
    if (second && wall_memory)
        report<<"\nIn Voigt segments the wall time acts on the radius. Static pressure includes "
                "the wall viscous stress. Pressure excursions in second_order_scale.csv use the "
                "full pressure, while area increments use its elastic part.\n";
    if (drive_bins)
        report<<"\ndrive.csv retains the original flow and the periodic input through harmonic "
              <<*drive_bins<<". RMS change "<<removed/std::sqrt(q.size())<<" m^3/s. The output "
                "band extends through harmonic "<<bins<<".\n";
    if (third)
        report<<"\nthird_order.csv adds the cubic correction, retaining the generated quadratic "
                "frequencies through twice the requested band internally. Compare incremental RMS "
                "changes in third_order_scale.csv. Out of "<<tree.size()-1<<" segments the nonzero "
                "cubic increment equals or exceeds the quadratic increment at "<<counts.pressure
              <<" midpoints for pressure and "<<counts.flow<<" for flow. Check the input bandwidth "
                "and the size of the individual terms. Shrinking increments alone do not establish accuracy.\n";
    if (third && ends)
        report<<"\nthird_order_ends.csv gives both static and total pressure through order three.\n";
    if (balance) options.describe(report,*balance,ends);
    if (selection)
        report<<"\nWaveform, startup, harmonic and propagation tables select "<<sites.size()
              <<" of "<<tree.size()<<" stations, including root. See sites.csv for ids. "
                "The full tree and every terminal load remain in the solve and topology tables. "
                "A partial waveform table cannot be paired with the full tree for post-processing.\n";
    if (absorbing) report<<"\nmatched_ac.csv uses each terminal's complex Zc at positive frequencies "
                          "and the same DC as matched.csv. Junction reflections remain. "
                          "terminal_match.csv compares the fixed-resistor reflection coefficient and "
                          "the two distal backward pressure coefficients in Pa. This periodic control "
                          "does not define a transient boundary condition.\n";
    if (area) report<<"\nIn the linear periodic signal files, instantaneous area (m^2) is synthesized "
                      "from the linear wall law with reference area as the local mean. "
                      "Speed estimates based on these areas are model consistency checks.\n";
    if (beats) report<<"\nStarted at rest for "<<beats<<" beats. Then repeated one driven beat "
                      "or paused two ejections from the same state. Time step "<<dt/steps
                    <<" s. Time-domain input uses "<<(drive_bins?"the projected":"the original")
                    <<" samples, with linear interpolation. "
                      "Fractional delays introduce numerical attenuation and phase errors. "
                      "Convergence must be assessed from startup.csv.\n";
    report.close();
    std::cout<<"Solved "<<tree.size()-1<<" segments, "<<outlets<<" outlets, "<<bins<<" harmonics\n";
    return 0;
} catch (const std::ios_base::failure& e) {
    std::cerr<<"eon-periodic: output incomplete";
    if (argc>4) std::cerr<<" in "<<argv[4];
    std::cerr<<". Check free space and write permissions. "<<e.what()<<'\n';
    return 1;
} catch (const std::exception& e) {
    std::cerr<<"eon-periodic: "<<e.what()<<'\n';
    return 1;
}
