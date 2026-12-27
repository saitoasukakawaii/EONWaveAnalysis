#include <eonwave/inverse.hpp>
#include "inverse_layout.hpp"
#include <iostream>
#include <string_view>

using namespace eon::wave;
using namespace eon::wave::csv;
namespace fs=std::filesystem;
namespace {
constexpr auto usage=
    "eon-infer GRAPH LOADS BEFORE AFTER CHANNELS NEW_DIR --resistance total|distal|explicit\n"
    "  [--fit rd|c|both] [--bins K] [--ac] [--lower R] [--upper R] [--min-signal S]\n"
    "  [--max-error E] [--tie E] [--rho RHO] [--mu MU] [--profile M|womersley] [--wall-time S] [--walls CSV]\n"
    "  [--pair [--min-improvement E] [--suggest POOL]] [--wall-reference PA|--mean-wall PA] [--pout PA]\n"
    "  [--sparse K [--score-gap G]]  Compare 0..K outlets (K=1..3), scales are sample SDs.\n"
    "eon-infer --design GRAPH LOADS INFLOW POOL NEW_DIR --budget N [--fixed CHANNEL] --resistance MODE\n"
    "  Supply one aligned beat per state with t,root_mid_q and columns selected by channel,scale.\n";

void report_model(std::ostream& report,const LinearModel& model) {
    report<<"\nDensity "<<model.rho<<" kg/m^3, viscosity "<<model.viscosity<<" Pa s, velocity profile ";
    write_profile(report,model)<<", wall time "<<model.wall_time_s<<" s, "<<model.wall_overrides_s.size()
                               <<" wall overrides, downstream pressure "<<model.outflow_pa<<" Pa.\n\n";
}

struct Signals {
    Series time,flow;
};
Signals read_beat(const char* path,const Row& names,std::vector<Measurement>& channels,bool before) {
    Csv file(path);
    auto column=[&](const std::string& name) {
        auto p=std::find(file.header.begin(),file.header.end(),name);
        if (p==file.header.end()) throw std::invalid_argument("missing signal "+name);
        return std::size_t(p-file.header.begin());
    };
    const auto time=column("t"),flow=column("root_mid_q");
    std::vector<std::size_t> cols;
    for (const auto& name:names) cols.push_back(column(name));
    Signals data;
    Row row;
    while (file.read(row)) {
        data.time.push_back(number(row[time]));
        data.flow.push_back(number(row[flow]));
        for (std::size_t i=0;i<channels.size();++i)
            (before?channels[i].before:channels[i].after).push_back(number(row[cols[i]]));
    }
    return data;
}
void write_estimate(const fs::path& dir,const std::vector<RCR>& estimated,const Row& ids,
                    const std::vector<Station>& tree,const std::vector<RCR>& loads,
                    const Signals& b,double dt,const InverseOptions& o) {
    auto file=output(dir/"estimated.csv");
    file<<"id,rp_pa_s_m3,rd_pa_s_m3,c_m3_pa\n";
    for (const auto& r:estimated) file<<r.id<<','<<r.proximal<<','<<r.distal<<','<<r.compliance<<'\n';
    file.close();
    const auto solution=solve_periodic(tree,estimated,b.flow,dt,o.harmonics,o.model);
    auto spectrum=output(dir/"reflection.csv");
    spectrum<<"id,hz,zc_re,zc_im,before_re,before_im,after_re,after_im,delta_re,delta_im\n";
    for (const auto& id:ids) {
        const auto j=std::find_if(loads.begin(),loads.end(),[&](const auto& r){return r.id==id;})-loads.begin();
        const auto station=std::find_if(tree.begin(),tree.end(),[&](const auto& t){return t.id==id;})-tree.begin();
        for (std::size_t k=1;k<solution.bins.size();++k) {
            const auto& bin=solution.bins[k];
            const auto z=bin.fields[station].propagation->zc;
            auto reflection=[&](const RCR& r){
                const auto load=r.impedance(bin.hz);
                return (load-z)/(load+z);
            };
            const auto old=reflection(loads[j]),now=reflection(estimated[j]);
            spectrum<<id<<','<<bin.hz;
            for (const auto& v:{z,old,now,now-old}) spectrum<<','<<v.real()<<','<<v.imag();
            spectrum<<'\n';
        }
    }
    spectrum.close();
}

void select_sensors(const fs::path& dir,const char* graph,const char* path,const Row& names,const Row& fixed,
                    std::vector<Station>& tree,const std::vector<RCR>& loads,
                    const std::vector<Measurement>& channels,std::size_t budget,const InverseOptions& o,OperatingWall& wall) {
    Csv input(path);
    if (input.header!=Row{"t","q_m3_s"}) throw std::invalid_argument("design expects t,q_m3_s");
    Row row;
    Series times,q;
    while (input.read(row)) {
        times.push_back(number(row[0]));
        q.push_back(number(row[1]));
    }
    if (q.size()<3) throw std::invalid_argument("short design beat");
    const double dt=(times.back()-times.front())/(q.size()-1);
    for (std::size_t i=1;i<q.size();++i)
        if (!(dt>0) || std::abs(times[i]-times[i-1]-dt)>dt*1e-6)
            throw std::invalid_argument("nonuniform design beat");
    std::vector<std::size_t> pinned;
    for (const auto& name:fixed) pinned.push_back(std::find(names.begin(),names.end(),name)-names.begin());
    wall.apply(tree,loads,q,dt,o.model);
    const auto selected=design_sensors(tree,loads,q,dt,channels,budget,pinned,o);
    if (!fs::create_directories(dir)) throw std::invalid_argument("output exists");
    wall.write(dir,tree,loads,graph);
    auto file=output(dir/"channels.csv"),ranking=output(dir/"design.csv");
    file<<"channel,scale\n";
    ranking<<"step,channel,scale,fixed,logdet_gain,logdet\n";
    std::size_t step=0;
    for (const auto& choice:selected) {
        const auto k=choice.index;
        file<<names[k]<<','<<channels[k].scale<<'\n';
        ranking<<++step<<','<<names[k]<<','<<channels[k].scale<<','<<choice.fixed<<','
               <<choice.gain<<','<<choice.log_determinant<<'\n';
    }
    file.close();
    ranking.close();
    auto report=output(dir/"report.md");
    report<<"# Baseline sensor selection\n\nSelected "<<selected.size()<<" of "<<names.size()
          <<" channels, including "<<fixed.size()<<" fixed. Greedy log determinant in log parameters "
          <<"with identity regularization. Local to the baseline network, channel scales and prescribed "
          <<"drive. Global optimality and unique localization are not guaranteed.\n\n"
          <<"Period "<<dt*q.size()<<" s. Harmonics "<<(o.include_mean?0:1)<<" to "<<o.harmonics
          <<". Use channels.csv directly with eon-infer on matching measurements.\n";
    report_model(report,o.model);
    wall.report(report);
    report.close();
    std::cout<<"Selected "<<selected.size()<<" channels\n";
}

void write_pair(const fs::path& dir,const PairResult& result,const Row& names,const Signals& a,
                const Signals& b,const std::vector<Station>& tree,const std::vector<RCR>& loads,
                const InverseOptions& o,double dt,double improvement,const std::string& fit,const OperatingWall& wall) {
    if (!fs::create_directories(dir)) throw std::invalid_argument("output exists");
    auto status=output(dir/"status.csv");
    status<<"status,signal_rms,competitive_count,first_id,second_id,single_error,pair_error,improvement\n";
    const auto count=std::count_if(result.ranking.begin(),result.ranking.end(),[](const auto& x){return x.competitive;});
    status<<result.status<<','<<result.signal_rms<<','<<count<<',';
    if (result.ranking.empty()) status<<",,,,\n";
    else {
        const auto& r=result.ranking.front();
        if (!result.estimated.empty()) {
            status<<r.first.id<<','<<r.second.id;
            write_estimate(dir,result.estimated,{r.first.id,r.second.id},tree,loads,b,dt,o);
        } else status<<',';
        status<<','<<result.single_error<<','<<r.relative_error<<','<<result.single_error-r.relative_error<<'\n';
    }
    status.close();
    auto ranking=output(dir/"ranking.csv");
    ranking<<"rank,first_id,second_id,rd_factor_1,c_factor_1,rd_factor_2,c_factor_2,relative_error,"
              "weighted_rms,sensitivity_min,sensitivity_max,bound,competitive,exchangeable\n";
    std::size_t rank=0;
    for (const auto& r:result.ranking)
        ranking<<++rank<<','<<r.first.id<<','<<r.second.id<<','<<r.first.rd_factor<<','<<r.first.c_factor
               <<','<<r.second.rd_factor<<','<<r.second.c_factor<<','<<r.relative_error<<','<<r.weighted_rms
               <<','<<r.sensitivity_min<<','<<r.sensitivity_max<<','<<r.bound<<','<<r.competitive
               <<','<<r.exchangeable<<'\n';
    ranking.close();
    if (!result.waves.empty()) {
        auto file=output(dir/"fit.csv");
        file<<"t,channel,observed_delta,drive_delta,first_delta,second_delta,interaction_delta,predicted_delta,residual\n";
        for (std::size_t i=0;i<names.size();++i) {
            const auto& w=result.waves[i];
            const auto& y=w.joint;
            for (std::size_t j=0;j<a.time.size();++j)
                file<<a.time[j]<<','<<names[i]<<','<<y.measured[j]<<','<<y.drive_only[j]<<','<<w.first[j]
                    <<','<<w.second[j]<<','<<w.interaction[j]<<','<<y.predicted[j]<<','
                    <<y.measured[j]-y.predicted[j]<<'\n';
        }
        file.close();
    }
    auto report=output(dir/"report.md");
    report<<"# Joint RCR inference\n\nStatus **"<<result.status<<"**. Compared "<<rank
          <<" unordered pairs. Fit "<<fit<<" at fixed Rp. Factor bounds "<<o.lower<<" to "<<o.upper
          <<". Harmonics "<<(o.include_mean?0:1)<<" to "<<o.harmonics<<".\n\n"
          <<"Minimum signal "<<o.min_signal<<", maximum relative error "<<o.max_error
          <<", tie tolerance "<<o.tie<<", minimum improvement over one site "<<improvement
          <<". These decision thresholds are not confidence levels. A unique fit can misidentify outlets "
          <<"when wall state, geometry or other boundary conditions differ from the data. "
          <<"Verify on independent channels before using estimated loads.\n\n";
    if (!result.ranking.empty()) {
        const auto& r=result.ranking.front();
        report<<"Numerical representative in fit.csv: "<<r.first.id<<" and "<<r.second.id
              <<". Each isolated change uses the second inflow. The interaction term is the remainder "
              <<"after subtracting both isolated load effects and the change in drive.\n";
    }
    if (result.estimated.empty()) report<<"\nNo unique accepted pair. No replacement loads were written.\n";
    report_model(report,o.model);
    wall.report(report);
    report.close();
    std::cout<<result.status<<", "<<rank<<" pairs, "<<count<<" competitive\n";
}

std::string label(const SparseFit& row) {
    std::string text;
    for (const auto& r:row.sites) {
        if (!text.empty()) text+='+';
        text+=r.id;
    }
    return text;
}

void write_sparse(const fs::path& dir,const SparseResult& result,const Row& names,const Signals& a,
                  const Signals& b,const std::vector<Station>& tree,const std::vector<RCR>& loads,
                  const InverseOptions& o,double dt,double gap,const OperatingWall& wall) {
    if (!fs::create_directories(dir)) throw std::invalid_argument("output exists");
    const auto& list=result.ranking;
    const auto tied=std::count_if(list.begin(),list.end(),[](const auto& r){return r.competitive;});
    const auto accepted=!result.estimated.empty();
    auto status=output(dir/"status.csv");
    status<<"status,signal_rms,models,competitive_count,resolved_ids,noise_inflation\n"
          <<result.status<<','<<result.signal_rms<<','<<list.size()<<','<<tied<<',';
    if (accepted) status<<label(list.front());
    status<<',';
    if (!list.empty()) status<<result.noise_inflation;
    status<<'\n';
    status.close();
    auto table=output(dir/"ranking.csv");
    table<<"rank,order,ids,score,delta_score,relative_error,weighted_rms,competitive,bound\n";
    auto params=output(dir/"parameters.csv");
    params<<"rank,id,rd_factor,c_factor\n";
    std::size_t rank=0;
    for (const auto& row:list) {
        table<<++rank<<','<<row.sites.size()<<','<<label(row)<<','<<row.score<<','
             <<row.score-list.front().score<<','<<row.relative_error<<','<<row.weighted_rms
             <<','<<row.competitive<<','<<row.bound<<'\n';
        for (const auto& r:row.sites)
            params<<rank<<','<<r.id<<','<<r.rd_factor<<','<<r.c_factor<<'\n';
    }
    table.close();
    params.close();
    if (!result.waves.empty()) {
        Row ids;
        for (const auto& r:list.front().sites) ids.push_back(r.id);
        if (accepted) write_estimate(dir,result.estimated,ids,tree,loads,b,dt,o);
        auto file=output(dir/"fit.csv");
        file<<"t,channel,observed_delta,drive_delta,predicted_delta,residual";
        for (const auto& id:ids) file<<",outlet_"<<id;
        file<<'\n';
        for (std::size_t i=0;i<names.size();++i) {
            const auto& w=result.waves[i];
            const auto& s=w.joint;
            for (std::size_t j=0;j<a.time.size();++j) {
                file<<a.time[j]<<','<<names[i]<<','<<s.measured[j]<<','<<s.drive_only[j]<<','
                    <<s.predicted[j]<<','<<s.measured[j]-s.predicted[j];
                for (const auto& v:w.contributions) file<<','<<v[j];
                file<<'\n';
            }
        }
        file.close();
    }
    if (!result.log_se.empty()) {
        auto file=output(dir/"uncertainty.csv");
        file<<"id,parameter,factor,conditional_log_se\n";
        std::size_t j=0;
        for (const auto& r:list.front().sites) {
            if (o.fit!=FitParameter::compliance)
                file<<r.id<<",rd,"<<r.rd_factor<<','<<result.log_se.at(j++)<<'\n';
            if (o.fit!=FitParameter::distal)
                file<<r.id<<",c,"<<r.c_factor<<','<<result.log_se.at(j++)<<'\n';
        }
        file.close();
    }
    auto report=output(dir/"report.md");
    report<<"# Sparse RCR changes\n\nStatus **"<<result.status<<"**. Tested "<<list.size()
          <<" subsets. Scores within "<<gap<<" of the minimum are competitive. "
          <<"Channel scales represent independent per-sample noise in each beat. "
          <<"An RMS noise multiplier above 2 triggers model_mismatch and blocks load export.\n\n"
          <<"Waveform and uncertainty files refer to the numerical leader only. Outlet columns "
          <<"are average marginal effects over every order of change at the second inflow. "
          <<"Local log standard errors assume fixed sites, geometry and inflow. "
          <<"They exclude uncertainty in the site selection and systematic model mismatch. "
          <<"Check alternative subsets and held-out waves before interpreting the result.\n";
    if (!accepted) report<<"\nNo replacement loads were written.\n";
    report_model(report,o.model);
    wall.report(report);
    report.close();
    std::cout<<result.status<<", "<<list.size()<<" subsets, "<<tied<<" competitive\n";
}
}

int main(int argc,char** argv) try {
    if (argc==2 && std::string_view(argv[1])=="--help") { std::cout<<usage; return 0; }
    if (argc<7) { std::cerr<<usage; return 2; }
    InverseOptions o;
    const bool design=std::string_view(argv[1])=="--design";
    bool pair=false;
    Row fixed;
    std::size_t budget=0;
    Scalar threshold,gap;
    OperatingWall wall;
    std::optional<unsigned> sparse;
    const char* suggest=nullptr;
    std::string mode,fit="both";
    const fs::path dir=argv[6];
    if (fs::exists(dir)) throw std::invalid_argument("output exists");
    for (int i=7;i<argc;++i) {
        std::string flag=argv[i];
        if (flag=="--pair") { pair=true; continue; }
        if (flag=="--ac") { o.include_mean=false; continue; }
        if (++i>=argc) throw std::invalid_argument("missing option value");
        if (flag=="--budget") budget=number<std::size_t>(argv[i]);
        else if (flag=="--sparse") sparse=number<unsigned>(argv[i]);
        else if (flag=="--score-gap") gap=number(argv[i]);
        else if (flag=="--fixed") fixed.push_back(argv[i]);
        else if (flag=="--wall-reference" || flag=="--mean-wall") wall.set(flag,argv[i]);
        else if (flag=="--pout") o.model.outflow_pa=number(argv[i]);
        else if (flag=="--suggest") suggest=argv[i];
        else if (flag=="--min-improvement") threshold=number(argv[i]);
        else if (flag=="--resistance") mode=argv[i];
        else if (flag=="--fit") fit=argv[i];
        else if (flag=="--bins") o.harmonics=number<unsigned>(argv[i]);
        else if (flag=="--lower") o.lower=number(argv[i]);
        else if (flag=="--upper") o.upper=number(argv[i]);
        else if (flag=="--min-signal") o.min_signal=number(argv[i]);
        else if (flag=="--max-error") o.max_error=number(argv[i]);
        else if (flag=="--tie") o.tie=number(argv[i]);
        else if (flag=="--rho") o.model.rho=number(argv[i]);
        else if (flag=="--mu") o.model.viscosity=number(argv[i]);
        else if (flag=="--profile") set_profile(o.model,argv[i]);
        else if (flag=="--wall-time") o.model.wall_time_s=number(argv[i]);
        else if (flag=="--walls") walls(argv[i],o.model);
        else throw std::invalid_argument("unknown option "+flag);
    }
    if (mode!="total" && mode!="distal" && mode!="explicit")
        throw std::invalid_argument("specify --resistance total, distal or explicit");
    if (fit=="rd") o.fit=FitParameter::distal;
    else if (fit=="c") o.fit=FitParameter::compliance;
    else if (fit!="both") throw std::invalid_argument("expected --fit rd, c or both");
    if ((design && (pair || sparse)) || (sparse && pair) || (gap && !sparse) ||
        (!design && (budget || !fixed.empty())) || ((threshold || suggest) && !pair))
        throw std::invalid_argument("incompatible design, pair or sparse flags");
    auto tree=geometry(argv[design?2:1]);
    auto loads=terminals(argv[design?3:2],tree,mode,o.model.rho);
    auto sensors=layout::read(argv[5],tree);
    auto& names=sensors.names;
    auto& channels=sensors.channels;
    if (design) {
        select_sensors(dir,argv[2],argv[4],names,fixed,tree,loads,channels,budget,o,wall);
        return 0;
    }
    const auto a=read_beat(argv[3],names,channels,true),b=read_beat(argv[4],names,channels,false);
    if (a.time.size()!=b.time.size() || a.time.size()<3) throw std::invalid_argument("unequal or short beats");
    const auto dt=(a.time.back()-a.time.front())/(a.time.size()-1);
    for (std::size_t i=0;i<a.time.size();++i)
        if (!(dt>0) || std::abs(a.time[i]-b.time[i])>dt*1e-6 ||
            (i && (std::abs(a.time[i]-a.time[i-1]-dt)>dt*1e-6 ||
                   std::abs(b.time[i]-b.time[i-1]-dt)>dt*1e-6)))
            throw std::invalid_argument("expected aligned uniform time grids");

    wall.apply(tree,loads,a.flow,dt,o.model);
    if (sparse) {
        const double cutoff=gap.value_or(6.);
        const auto result=infer_sparse(tree,loads,a.flow,b.flow,channels,dt,*sparse,o,cutoff);
        write_sparse(dir,result,names,a,b,tree,loads,o,dt,cutoff,wall);
        wall.write(dir,tree,loads,argv[1]);
        return 0;
    }
    if (pair) {
        const auto pool=suggest?layout::read(suggest,tree):layout::Sensors{};
        const auto gain=threshold.value_or(.05);
        const auto joint=infer_pair(tree,loads,a.flow,b.flow,channels,dt,o,gain);
        write_pair(dir,joint,names,a,b,tree,loads,o,dt,gain,fit,wall);
        wall.write(dir,tree,loads,argv[1]);
        if (suggest) layout::suggest(dir,joint,pool,sensors,tree,loads,b.flow,dt,o);
        return 0;
    }
    auto result=infer_outlet(tree,loads,a.flow,b.flow,channels,dt,o);
    if (!fs::create_directories(dir)) throw std::invalid_argument("output exists");
    wall.write(dir,tree,loads,argv[1]);
    const auto competing=std::count_if(result.ranking.begin(),result.ranking.end(),
                                       [](const auto& r){return r.competitive;});
    auto summary=output(dir/"status.csv");
    summary<<"status,signal_rms,competitive_count,resolved_id\n"<<result.status<<','
           <<result.signal_rms<<','<<competing<<',';
    if (!result.estimated.empty()) summary<<result.ranking.front().id;
    summary<<'\n';
    summary.close();
    auto table=output(dir/"ranking.csv");
    table<<"rank,id,rd_factor,c_factor,rd_pa_s_m3,c_m3_pa,relative_error,weighted_rms,"
           "sensitivity_min,sensitivity_max,bound,competitive\n";
    std::size_t rank=0;
    for (const auto& r:result.ranking) {
        const auto& base=*std::find_if(loads.begin(),loads.end(),[&](const RCR& x){return x.id==r.id;});
        table<<++rank<<','<<r.id<<','<<r.rd_factor<<','<<r.c_factor<<','<<base.distal*r.rd_factor<<','
             <<base.compliance*r.c_factor<<','<<r.relative_error<<','<<r.weighted_rms<<','
             <<r.sensitivity_min<<','<<r.sensitivity_max<<','<<r.bound<<','<<r.competitive<<'\n';
    }
    table.close();
    if (!result.estimated.empty())
        write_estimate(dir,result.estimated,{result.ranking.front().id},tree,loads,b,dt,o);
    if (!result.waves.empty()) {
        auto file=output(dir/"fit.csv");
        file<<"t,channel,observed_delta,drive_delta,predicted_delta,residual\n";
        for (std::size_t i=0;i<channels.size();++i) {
            const auto& y=result.waves[i];
            for (std::size_t j=0;j<a.time.size();++j)
                file<<a.time[j]<<','<<names[i]<<','<<y.measured[j]<<','<<y.drive_only[j]<<','
                    <<y.predicted[j]<<','<<y.measured[j]-y.predicted[j]<<'\n';
        }
        file.close();
    }
    auto report=output(dir/"report.md");
    report<<"# Single-outlet RCR inference\n\nStatus **"<<result.status<<"**. Drive-corrected weighted RMS "
          <<result.signal_rms<<". "<<competing<<" competitive candidates.\n\n"
          <<"Two periodic states, "<<a.time.size()<<" samples per beat, dt "<<dt<<" s. Harmonics "
          <<(o.include_mean?0:1)<<" to "<<o.harmonics<<". Fit "<<fit<<" at fixed Rp. Resistance convention "
          <<mode<<". Factor limits "<<o.lower<<" to "<<o.upper<<".\n";
    report_model(report,o.model);
    wall.report(report);
    report<<"Signal threshold "<<o.min_signal<<", maximum relative error "
          <<o.max_error<<", tie tolerance "<<o.tie<<". These are decision rules, not confidence levels.\n\n";
    for (std::size_t j=0;j<channels.size();++j)
        report<<"- "<<names[j]<<" scale "<<channels[j].scale<<(channels[j].flow?" m^3/s":" Pa")<<'\n';
    if (!result.ranking.empty()) {
        const auto& r=result.ranking.front();
        report<<"\nNumerical representative in fit.csv is "<<r.id<<". Relative residual "<<r.relative_error
              <<". Compare all competitive rows in ranking.csv. The search assumes exactly one changed "
                "terminal, fixed geometry and wall law, synchronized channels and known inflow.\n";
    }
    if (!result.estimated.empty()) report<<"\nReplay estimated.csv using --resistance explicit. See reflection.csv for the local pressure reflection spectrum.\n";
    else report<<"\nNo unique accepted estimate. No replacement load file was generated.\n";
    report.close();
    std::cout<<result.status<<", weighted RMS "<<result.signal_rms<<", "<<competing<<" competitive\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr<<"eon-infer: "<<e.what()<<'\n';
    return 1;
}
