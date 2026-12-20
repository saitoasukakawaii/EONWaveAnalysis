#include "arterial_csv.hpp"
#include <eonwave/heart.hpp>
#include <iostream>
#include <string_view>

namespace fs=std::filesystem;
using namespace eon::wave;
using namespace eon::wave::csv;
namespace {
constexpr auto usage="eon-heart GRAPH.csv LOADS.csv HEART.csv NEW_DIR --resistance total|distal\n"
                     "  [--beats N] [--steps N_PER_BEAT] [--stride N] [--stenoses FILE.csv]\n";
constexpr double mmhg=133.322387415,ml=1.e-6;
std::vector<Stenosis> read_stenoses(const fs::path& file) {
    Csv csv(file);
    if (csv.header!=Row{"id","length_m","area_loss","mu_pa_s","kt"})
        throw std::invalid_argument("invalid stenoses header");
    std::vector<Stenosis> data;
    Row row;
    while (csv.read(row))
        data.push_back({row[0],number(row[1]),number(row[2]),number(row[3]),number(row[4])});
    if (data.empty()) throw std::invalid_argument("empty stenoses file");
    return data;
}
HeartModel read_heart(const fs::path& file) {
    Csv csv(file);
    if (csv.header!=Row{"parameter","value"}) throw std::invalid_argument("invalid heart header");
    Row row;
    std::map<std::string,double> values;
    while (csv.read(row))
        if (!values.emplace(row[0],number(row[1])).second)
            throw std::invalid_argument("duplicate parameter "+row[0]);
    auto get=[&](const std::string& key) {
        auto value=values.extract(key);
        if (!value) throw std::invalid_argument("missing parameter "+key);
        return value.mapped();
    };
    auto chamber=[&](const std::string& k) {
        return Chamber{get(k+"emin_mmhg_ml")*mmhg/ml,get(k+"emax_mmhg_ml")*mmhg/ml,
                       get(k+"v0_ml")*ml,get(k+"ks_s_ml")/ml,get(k+"m1"),get(k+"m2"),
                       get(k+"tau1_fraction"),get(k+"tau2_fraction"),get(k+"onset_fraction")};
    };
    auto valve=[&](const std::string& k) {
        return DynamicValve{get(k+"length_cm")*.01,get(k+"area_cm2")*1.e-4,
                            get(k+"kopen_per_mmhg_s")/mmhg,get(k+"kclose_per_mmhg_s")/mmhg};
    };
    HeartModel m{get("period_s"),get("rho_kg_m3"),chamber("atrial_"),chamber("ventricular_"),
                 valve("avv_"),valve("aortic_"),get("return_r_mmhg_s_ml")*mmhg/ml,
                 get("venous_c_ml_mmhg")*ml/mmhg,get("initial_atrial_ml")*ml,
                 get("initial_ventricular_ml")*ml,get("initial_venous_mmhg")*mmhg,
                 get("initial_arterial_mmhg")*mmhg};
    if (!values.empty()) throw std::invalid_argument("unknown parameter "+values.begin()->first);
    return m;
}
} // namespace

#ifdef _WIN32
int wmain(int argc,wchar_t** argv) try {
#else
int main(int argc,char** argv) try {
#endif
    // Keep filenames native throughout reading and copying. Only options are ASCII.
    const auto option=[&](int i){return fs::path(argv[i]).string();};
    if (argc==2 && option(1)=="--help") {std::cout<<usage;return 0;}
    if (argc<5) {std::cerr<<usage;return 2;}
    unsigned beats=20,steps=8570,stride=1;
    std::string mode;
    const fs::path::value_type* lesions=nullptr;
    for (int i=5;i<argc;i+=2) {
        const std::string key=option(i);
        if (i+1==argc) throw std::invalid_argument("missing option value");
        if (key=="--resistance") mode=option(i+1);
        else if (key=="--stenoses" && !lesions) lesions=argv[i+1];
        else if (key=="--beats") beats=number<unsigned>(option(i+1));
        else if (key=="--steps") steps=number<unsigned>(option(i+1));
        else if (key=="--stride") stride=number<unsigned>(option(i+1));
        else throw std::invalid_argument("unknown option "+key);
    }
    if (mode!="total" && mode!="distal") throw std::invalid_argument("specify --resistance total or distal");
    if (!beats || !stride || steps%stride || steps/stride<3)
        throw std::invalid_argument("need positive beats, stride dividing steps and at least 3 samples");
    const auto m=read_heart(argv[3]);
    auto tree=geometry(fs::path(argv[1]));
    auto loads=terminals(fs::path(argv[2]),tree,mode,m.rho);
    std::vector<Stenosis> stenoses;
    if (lesions) stenoses=read_stenoses(lesions);
    CardiacLoop loop(tree,loads,m,steps,stenoses);
    fs::path dir=argv[4];
    if (!fs::create_directories(dir)) throw std::runtime_error("output directory exists");
    topology(dir,tree);
    std::ofstream local;
    if (lesions) {
        fs::copy_file(lesions,dir/"stenosis_parameters.csv");
        local=output(dir/"stenoses.csv");
        local<<"t,id,upstream_pa,downstream_pa,q_m3_s,drop_pa,power_w,slope_pa_s_m3,isolated_r,isolated_t\n";
    }
    fs::copy_file(argv[3],dir/"parameters.csv");
    auto rcr=output(dir/"rcr.csv");
    rcr<<"id,rp,rd,c\n";
    for (auto& a:loads) rcr<<"d"<<a.id<<','<<a.proximal<<','<<a.distal<<','<<a.compliance<<'\n';
    rcr.close();
    auto heart=output(dir/"heart.csv"),signals=output(dir/"signals.csv"),summary=output(dir/"beats.csv");
    heart<<"t,ea_pa_m3,ev_pa_m3,va_m3,vv_m3,pa_pa,pv_pa,pven_pa,pao_pa,qreturn_m3_s,qavv_m3_s,qao_m3_s,xi_avv,xi_ao,iterations\n";
    signals<<"t";
    for (std::size_t i=0;i<tree.size();++i) {
        const auto id=i?"m"+tree[i].id:"root";
        signals<<','<<id<<"_mid_p,"<<id<<"_mid_q";
    }
    signals<<'\n';
    summary<<"beat,net_sv_ml,reverse_ml,co_l_min,min_pao_mmhg,max_pao_mmhg,mean_pao_mmhg,"
             "ventricular_work_j,aortic_work_j,forward_j,backward_j,volume_error_ml,max_iterations,"
             "pao_change_mmhg,qao_change_ml_s\n";
    const double dt=m.period_s/steps,z=tree[1].vessel.impedance(m.rho);
    Series last_p(steps),last_q(steps);
    for (unsigned beat=0;beat<beats;++beat) {
        double net=0,reverse=0,pmean=0,pmin=0,pmax=0,work=0,hydraulic=0,fwd=0,bwd=0,dp=0,dq=0;
        unsigned it=0;
        for (unsigned i=0;i<steps;++i) {
            const auto h=loop.step();
            if (!i) pmin=pmax=h.pao;
            net+=h.qao*dt;
            reverse+=std::max(-h.qao,0.)*dt;
            pmean+=h.pao/steps;
            pmin=std::min(pmin,h.pao);
            pmax=std::max(pmax,h.pao);
            work+=h.pv*(h.qao-h.qavv)*dt;
            hydraulic+=h.pao*h.qao*dt;
            const auto pf=.5*(h.pao+z*h.qao),pb=.5*(h.pao-z*h.qao);
            fwd+=dt*pf*pf/z;
            bwd-=dt*pb*pb/z;
            it=std::max(it,h.iterations);
            dp=std::max(dp,std::abs(h.pao-last_p[i]));
            dq=std::max(dq,std::abs(h.qao-last_q[i]));
            last_p[i]=h.pao;
            last_q[i]=h.qao;
            if (beat+1!=beats) continue;
            heart<<h.phase_s<<','<<h.ea<<','<<h.ev<<','<<h.va<<','<<h.vv<<','<<h.pa<<','<<h.pv
                 <<','<<h.pven<<','<<h.pao<<','<<h.qreturn<<','<<h.qavv<<','<<h.qao
                 <<','<<h.xi_avv<<','<<h.xi_ao<<','<<h.iterations<<'\n';
            if (lesions) {
                const auto states=loop.stenosis_samples();
                for (std::size_t k=0;k<states.size();++k) {
                    const auto& x=states[k];
                    local<<h.phase_s<<','<<stenoses[k].id<<','<<x.upstream_pa<<','<<x.downstream_pa
                         <<','<<x.q_m3_s<<','<<x.drop_pa<<','<<x.power_w<<','<<x.slope
                         <<','<<x.reflection<<','<<1-x.reflection<<'\n';
                }
            }
            if (i%stride) continue;
            const auto s=loop.arterial_sample();
            signals<<h.phase_s;
            for (std::size_t j=0;j<tree.size();++j) signals<<','<<s.pressure[j]<<','<<s.flow[j];
            signals<<'\n';
        }
        summary<<beat+1<<','<<net/ml<<','<<reverse/ml<<','<<6.e4*net/m.period_s<<','<<pmin/mmhg
               <<','<<pmax/mmhg<<','<<pmean/mmhg<<','<<work<<','<<hydraulic<<','<<fwd<<','<<bwd
               <<','<<loop.volume_error_m3()/ml<<','<<it<<',';
        if (beat) summary<<dp/mmhg;
        summary<<',';
        if (beat) summary<<dq/ml;
        summary<<'\n';
    }
    if (lesions) local.close();
    summary.close();
    heart.close();
    signals.close();
    auto report=output(dir/"report.md");
    report<<"# Closed heart and arterial waves\n\n"
          <<"Aramburu et al. (2024), Eqs. 1-16, with a reduced venous return. "
            "One atrium and ventricle, dynamic valves, linear elastic inviscid 1D arteries, "
            "matched proximal RCRs and a common venous compliance. Terminal R denotes "<<mode
          <<" resistance. See parameters.csv, rcr.csv and tree.csv for parameters and wave speed sources. "
            "Pressures use a common zero datum. No prescribed aortic inflow.\n\n"
          <<beats<<" beats, "<<steps<<" implicit steps per beat, dt = "<<dt<<" s. "
            "heart.csv retains every step of the last beat. signals.csv samples at "<<1/(stride*dt)
          <<" Hz with stride "<<stride<<". Synchronous sampling without filtering. "
            "Decimation can alias high frequencies. Fractional delays and first-order time integration "
            "introduce attenuation and phase error. Check beat changes and refine dt before interpreting.\n\n"
            "beats.csv reports signed ventricular and aortic work. Forward and backward energy use absolute "
            "pressure waves and sum to aortic work. Individual terms depend on the pressure datum. "
            "Volume error compares delay-line, capacitor, heart and venous storage to initialization.\n";
    if (lesions) report<<"\nstenoses.csv uses "<<1/dt<<" Hz, before decimation. "
        "Signed quasi-steady series losses at proximal tube ends, using Jin & Alastruey (2021) "
        "coefficients, no extra storage, inertia or delay. See stenosis_parameters.csv. "
        "Area loss is a fraction. Zero area loss retains viscous friction for the specified length. "
        "R and T are local differential pressure coefficients between equal impedances, excluding "
        "branching and distal returns. With an inlet loss, root wave energies are equivalent "
        "components upstream using the first tube impedance. tree.csv encodes geometry only.\n";
    report.close();
    std::cout<<"Solved "<<beats<<" beats with "<<tree.size()-1<<" arteries\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr<<"eon-heart: "<<e.what()<<'\n';
    return 1;
}
