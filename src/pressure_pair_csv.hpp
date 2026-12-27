#pragma once
#include "csv.hpp"
#include <eonwave/pressure_pair.hpp>
#include <map>
#include <set>
#include <string_view>

namespace eon::wave::csv {
inline void pressure_pairs(int argc,char** argv) {
    double period=0,timing=0,offset=0;
    std::set<std::string_view> seen;
    if (argc<6 || argc%2) throw std::invalid_argument("use --pressure-pairs INPUT OUT --period SECONDS");
    for (int i=4;i<argc;i+=2) {
        const std::string_view key=argv[i];
        if (!seen.insert(key).second) throw std::invalid_argument("duplicate option");
        if (key=="--period") period=number(argv[i+1]);
        else if (key=="--timing-bound") timing=number(argv[i+1]);
        else if (key=="--offset-bound") offset=number(argv[i+1]);
        else throw std::invalid_argument("unknown pressure pair option "+std::string(key));
    }
    Csv csv(argv[2]);
    if (csv.header!=Row{"pair","t","p_a_pa","p_b_pa"})
        throw std::invalid_argument("expected pair,t,p_a_pa,p_b_pa");
    struct Record { Series t,a,b; };
    std::map<std::string,Record> records;
    Row row;
    while (csv.read(row)) {
        if (row[0].empty() || row[0].find_first_not_of(
            "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-")!=std::string::npos)
            throw std::invalid_argument("invalid pressure pair id");
        auto& data=records[row[0]];
        data.t.push_back(number(row[1]));
        data.a.push_back(number(row[2]));
        data.b.push_back(number(row[3]));
    }
    if (records.empty()) throw std::invalid_argument("missing pressure pairs");
    std::map<std::string,PressurePair> results;
    for (const auto& [key,v]:records) results.emplace(key,analyze_pressure_pair(v.t,v.a,v.b,period,timing,offset));
    const std::filesystem::path dir=argv[3];
    if (!std::filesystem::create_directories(dir)) throw std::runtime_error("output directory exists");
    auto summary=output(dir/"pressure_pairs.csv"),series=output(dir/"pressure_cycle.csv");
    summary<<"pair,origin_s,period_s,cycles,samples,dt_s,a_min_pa,a_max_pa,a_mean_pa,a_residual_rms_pa,"
             "b_min_pa,b_max_pa,b_mean_pa,b_residual_rms_pa,mean_pa,min_pa,min_phase_s,max_pa,max_phase_s,"
             "timing_bound_s,offset_bound_pa,lower_bound_pa,upper_bound_pa,roundoff_pa,direction,critical_shift_s\n";
    series<<"pair,phase_s,p_a_pa,p_b_pa,difference_pa,lower_pa,upper_pa\n";
    for (const auto& [key,v]:results) {
        const auto n=v.difference_pa.size();
        summary<<key<<','<<v.origin_s<<','<<period<<','<<v.cycles<<','<<n<<','<<v.dt_s;
        for (const auto* group : {&v.a,&v.b})
            summary<<','<<group->pulse.dbp<<','<<group->pulse.sbp<<','<<group->pulse.map
                   <<','<<group->residual_rms_pa;
        summary<<','<<v.mean_pa<<','<<v.minimum_pa<<','<<v.dt_s*v.minimum_index<<','<<v.maximum_pa
               <<','<<v.dt_s*v.maximum_index<<','<<timing<<','<<offset<<','<<v.lower_bound_pa
               <<','<<v.upper_bound_pa<<','<<v.roundoff_pa<<','<<v.direction<<',';
        if (v.critical_shift_s) summary<<*v.critical_shift_s;
        summary<<'\n';
        for (std::size_t j=0;j<n;++j)
            series<<key<<','<<v.dt_s*j<<','<<v.a.pressure_pa[j]<<','<<v.b.pressure_pa[j]
                  <<','<<v.difference_pa[j]<<','<<v.lower_pa[j]<<','<<v.upper_pa[j]<<'\n';
    }
    summary.close();
    series.close();
    auto report=output(dir/"report.md");
    report<<"# Paired pressures\n\n"<<results.size()<<" pair(s). Period "<<period<<" s. "
          "Each channel is averaged at matching phases over complete cycles. Residual RMS is the "
          "departure of its individual beats from that average. Signed difference is A minus B, in Pa. "
          "Times of extrema are the first occurrences relative to the first sample.\n\n"
          "Bounds use periodic linear interpolation, a relative time shift up to "<<timing
          <<" s and an additive differential pressure offset up to "<<offset<<" Pa. "
          "Per-sample bounds keep A fixed. Global bounds include intermediate times. Positive and negative "
          "require a strict sign throughout the averaged cycle for all admitted shifts and offsets. "
          "Two fixed phases with opposite strict signs suffice to certify a change of sign. "
          "critical_shift_s is the smallest absolute shift allowing contact with zero under the "
          "offset bound, searched over a half cycle regardless of the requested timing bound. "
          "Blank means separated ranges at all phases. "
          "This calculation does not establish a flow direction or account for beat variability.\n";
    report.close();
}
} // namespace eon::wave::csv
