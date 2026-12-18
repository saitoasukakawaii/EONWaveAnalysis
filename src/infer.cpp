#include <eonwave/inverse.hpp>
#include "arterial_csv.hpp"
#include <iostream>
#include <string_view>

using namespace eon::wave;
using namespace eon::wave::csv;
namespace fs=std::filesystem;
namespace {
constexpr auto usage=
    "eon-infer GRAPH LOADS BEFORE AFTER CHANNELS NEW_DIR --resistance total|distal|explicit\n"
    "  [--fit rd|c|both] [--bins K] [--ac] [--lower R] [--upper R] [--min-signal S]\n"
    "  [--max-error E] [--tie E] [--rho RHO] [--mu MU] [--profile M] [--wall-time S] [--walls CSV]\n"
    "  Supply one aligned beat per state with t,root_mid_q and columns selected by channel,scale.\n";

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
}

int main(int argc,char** argv) try {
    if (argc==2 && std::string_view(argv[1])=="--help") { std::cout<<usage; return 0; }
    if (argc<7) { std::cerr<<usage; return 2; }
    InverseOptions o;
    std::string mode,fit="both";
    const fs::path dir=argv[6];
    if (fs::exists(dir)) throw std::invalid_argument("output exists");
    for (int i=7;i<argc;++i) {
        std::string flag=argv[i];
        if (flag=="--ac") { o.include_mean=false; continue; }
        if (++i>=argc) throw std::invalid_argument("missing option value");
        if (flag=="--resistance") mode=argv[i];
        else if (flag=="--fit") fit=argv[i];
        else if (flag=="--bins") o.harmonics=number<unsigned>(argv[i]);
        else if (flag=="--lower") o.lower=number(argv[i]);
        else if (flag=="--upper") o.upper=number(argv[i]);
        else if (flag=="--min-signal") o.min_signal=number(argv[i]);
        else if (flag=="--max-error") o.max_error=number(argv[i]);
        else if (flag=="--tie") o.tie=number(argv[i]);
        else if (flag=="--rho") o.model.rho=number(argv[i]);
        else if (flag=="--mu") o.model.viscosity=number(argv[i]);
        else if (flag=="--profile") o.model.profile=number(argv[i]);
        else if (flag=="--wall-time") o.model.wall_time_s=number(argv[i]);
        else if (flag=="--walls") walls(argv[i],o.model);
        else throw std::invalid_argument("unknown option "+flag);
    }
    if (mode!="total" && mode!="distal" && mode!="explicit")
        throw std::invalid_argument("specify --resistance total, distal or explicit");
    if (fit=="rd") o.fit=FitParameter::distal;
    else if (fit=="c") o.fit=FitParameter::compliance;
    else if (fit!="both") throw std::invalid_argument("expected --fit rd, c or both");
    auto tree=geometry(argv[1]);
    auto loads=terminals(argv[2],tree,mode,o.model.rho);
    Csv sensors(argv[5]);
    if (sensors.header!=Row{"channel","scale"}) throw std::invalid_argument("expected channel,scale");
    Row names,row;
    std::vector<Measurement> channels;
    while (sensors.read(row)) {
        const bool flow=row[0].ends_with("_mid_q");
        std::size_t i=0;
        for (;i<tree.size();++i) {
            const auto id=i?"m"+tree[i].id:"root";
            if (row[0]==id+(flow?"_mid_q":"_mid_p")) break;
        }
        if (i==tree.size() || (i==0 && flow))
            throw std::invalid_argument("expected an independent pressure or flow channel: "+row[0]);
        channels.push_back({i,flow,number(row[1]),{},{}});
        names.push_back(row[0]);
    }
    const auto a=read_beat(argv[3],names,channels,true),b=read_beat(argv[4],names,channels,false);
    if (a.time.size()!=b.time.size() || a.time.size()<3) throw std::invalid_argument("unequal or short beats");
    const auto dt=(a.time.back()-a.time.front())/(a.time.size()-1);
    for (std::size_t i=0;i<a.time.size();++i)
        if (!(dt>0) || std::abs(a.time[i]-b.time[i])>dt*1e-6 ||
            (i && (std::abs(a.time[i]-a.time[i-1]-dt)>dt*1e-6 ||
                   std::abs(b.time[i]-b.time[i-1]-dt)>dt*1e-6)))
            throw std::invalid_argument("expected aligned uniform time grids");

    auto result=infer_outlet(tree,loads,a.flow,b.flow,channels,dt,o);
    if (!fs::create_directories(dir)) throw std::invalid_argument("output exists");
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
    if (!result.estimated.empty()) {
        auto file=output(dir/"estimated.csv");
        file<<"id,rp_pa_s_m3,rd_pa_s_m3,c_m3_pa\n";
        for (const auto& r:result.estimated) file<<r.id<<','<<r.proximal<<','<<r.distal<<','<<r.compliance<<'\n';
        file.close();

        // Report the local pressure reflection spectrum using the full
        // vessel impedance, including fluid and wall losses. No DC split.
        const auto& id=result.ranking.front().id;
        const auto j=std::find_if(loads.begin(),loads.end(),[&](const auto& r){return r.id==id;})-loads.begin();
        const auto station=std::find_if(tree.begin(),tree.end(),[&](const auto& t){return t.id==id;})-tree.begin();
        const auto solution=solve_periodic(tree,result.estimated,b.flow,dt,o.harmonics,o.model);
        auto spectrum=output(dir/"reflection.csv");
        spectrum<<"id,hz,zc_re,zc_im,before_re,before_im,after_re,after_im,delta_re,delta_im\n";
        for (std::size_t k=1;k<solution.bins.size();++k) {
            const auto& bin=solution.bins[k];
            const auto z=bin.fields[station].propagation->zc;
            auto reflection=[&](const RCR& r){
                const auto load=r.impedance(bin.hz);
                return (load-z)/(load+z);
            };
            const auto old=reflection(loads[j]),now=reflection(result.estimated[j]);
            spectrum<<id<<','<<bin.hz;
            for (const auto& v:{z,old,now,now-old}) spectrum<<','<<v.real()<<','<<v.imag();
            spectrum<<'\n';
        }
        spectrum.close();
    }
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
          <<mode<<". Factor limits "<<o.lower<<" to "<<o.upper<<".\n\n"
          <<"Density "<<o.model.rho<<" kg/m^3, viscosity "<<o.model.viscosity<<" Pa s, profile "
          <<o.model.profile<<", wall time "<<o.model.wall_time_s<<" s, "<<o.model.wall_overrides_s.size()
          <<" wall overrides.\n\nSignal threshold "<<o.min_signal<<", maximum relative error "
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
