// Streaming reader for one PWDB v0.2.0 P file or the synchronized
// P/U/A export produced by tools/pwdb_pua.py.
#include "wall_csv.hpp"
#include "local_csv.hpp"
#include "csv.hpp"
#include <eonwave/pulse.hpp>
#include <eonwave/pwdb.hpp>
#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string_view>
#include <unordered_set>

namespace {
using namespace eon::wave;
constexpr double pa_per_mmhg=133.33;
constexpr double dt=1./500;
using View=std::string_view;

template<class T> T number(View s) {
    T v{};
    auto end=s.data()+s.size();
    auto [p,ec]=std::from_chars(s.data(),end,v);
    if (ec!=std::errc{} || p!=end || !std::isfinite(static_cast<double>(v)))
        throw std::invalid_argument("invalid number: "+std::string(s));
    return v;
}

std::vector<View> split(View line) {
    std::vector<View> fields;
    for (;;) {
        auto pos=line.find(',');
        auto s=line.substr(0,pos);
        auto start=s.find_first_not_of(" \t\r");
        if (start==View::npos) fields.push_back("");
        else fields.push_back(s.substr(start,s.find_last_not_of(" \t\r")-start+1));
        if (pos==View::npos) return fields;
        line.remove_prefix(pos+1);
    }
}

void field(const Scalar& x, double factor=1) {
    std::cout<<',';
    if (x) std::cout<<*x*factor;
}

bool missing(View x) {
    return x.empty() || x=="NaN" || x=="nan";
}

bool site_name(View name) {
    return !name.empty() &&
           name.find_first_not_of("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz")==View::npos;
}

void run_pua(unsigned bins,Scalar timing) {
    if (!bins || (timing && *timing<0))
        throw std::invalid_argument("expected positive band and nonnegative timing bound");
    std::string line;
    if (!std::getline(std::cin,line)) throw std::invalid_argument("missing PUA header");
    if (line.starts_with("\xef\xbb\xbf")) line.erase(0,3);
    const auto header=split(line);
    constexpr std::array<View,6> prefix{"site","subject","onset_s","reference_area_m2",
                                        "density_kg_m3","c_ref_m_s"};
    const auto width=header.size(),start=prefix.size();
    if (width<start+3*16 || (width-start)%3 || !std::equal(prefix.begin(),prefix.end(),header.begin()))
        throw std::invalid_argument("expected pwdb_pua.py columns and at least 16 triples");
    for (std::size_t j=start;j<width;++j) {
        const auto label=std::string(1,"pua"[(j-start)%3])+std::to_string(1+(j-start)/3);
        if (header[j]!=label) throw std::invalid_argument("expected consecutive p1,u1,a1,... triples");
    }
    std::cout<<std::setprecision(17)
             <<"site,subject,n,onset_s,c_ref_m_s,qmin_m3_s,qmax_m3_s,qmean_m3_s,volume_m3,"
               "foot_s,foot_method"<<csv::local_columns<<csv::wall_columns<<'\n';
    std::unordered_set<std::string> ids;
    Series p,q,a;
    while (std::getline(std::cin,line)) {
        auto row=split(line);
        if (row.size()!=width) throw std::invalid_argument("incorrect PUA row width");
        const auto site=row[0];
        const auto id=number<unsigned>(row[1]);
        if (!site_name(site) || !id || !ids.insert(std::string(site)+std::to_string(id)).second)
            throw std::invalid_argument("invalid or duplicate site and subject");
        const auto onset=number<double>(row[2]),a0=number<double>(row[3]);
        const auto rho=number<double>(row[4]),c=number<double>(row[5]);
        while (row.size()>start && missing(row.back())) row.pop_back();
        if (row.size()<start+3*16 || (row.size()-start)%3)
            throw std::invalid_argument("incomplete PUA triples");
        p.clear();
        q.clear();
        a.clear();
        for (std::size_t j=start;j<row.size();j+=3) {
            p.push_back(number<double>(row[j])*pa_per_mmhg);
            a.push_back(number<double>(row[j+2]));
            q.push_back(number<double>(row[j+1])*a.back());
        }
        if (!(onset>=0 && onset<p.size()*dt && a0>0 && rho>0 && c>0))
            throw std::invalid_argument("invalid PUA onset, area, density or speed");
        const auto beat=analyze_flow_beat(p,q,a,dt,rho,c);
        const auto wall=fit_wall(p,a,dt,a0,rho,bins,timing);
        const auto& r=beat.pulse;
        const auto [lo,hi]=std::minmax_element(q.begin(),q.end());
        const double sum=std::accumulate(q.begin(),q.end(),0.);
        if (!std::isfinite(sum)) throw std::overflow_error("nonfinite flow integral");
        std::cout<<site<<','<<id<<','<<p.size()<<','<<onset<<','<<c
                 <<','<<*lo<<','<<*hi<<','<<sum/p.size()<<','<<sum*dt;
        field(r.foot_s);
        std::cout<<','<<r.foot_method;
        csv::write_local_fields(std::cout,beat);
        csv::write_wall_fields(std::cout,wall);
        std::cout<<'\n';
    }
    std::cout.flush();
    if (ids.empty() || std::cin.bad() || !std::cout) throw std::runtime_error("incomplete PUA stream");
}

// Read just the arrival clocks, never the reference speeds or other
// diagnostic columns. The route list independently specifies the length
// and reference clock for each pair. Neither file needs to be sorted.
void run_paths(const char* file,Scalar timing) {
    if (timing && *timing<0) throw std::invalid_argument("negative relative timing bound");
    csv::Csv paths(file);
    if (paths.header.front().starts_with("\xef\xbb\xbf")) paths.header.front().erase(0,3);
    if (paths.header!=csv::Row{"path","subject","upstream","downstream","distance_m","reference_period_s"})
        throw std::invalid_argument("expected a path list from pwdb_paths.py");
    std::string line;
    if (!std::getline(std::cin,line)) throw std::invalid_argument("missing local clock header");
    if (line.starts_with("\xef\xbb\xbf")) line.erase(0,3);
    const auto header=split(line);
    const auto width=header.size();
    if (std::set<View>(header.begin(),header.end()).size()!=width ||
        std::find(header.begin(),header.end(),View{})!=header.end())
        throw std::invalid_argument("duplicate or empty local clock column");
    auto column=[&](View name) {
        const auto it=std::find(header.begin(),header.end(),name);
        if (it==header.end()) throw std::invalid_argument("missing local column "+std::string(name));
        return it-header.begin();
    };
    const auto site=column("site"),subject=column("subject"),samples=column("n");
    const auto onset=column("onset_s"),foot=column("foot_s");
    using Key=std::pair<std::string,unsigned>;
    std::map<Key,FootClock> clocks;
    while (std::getline(std::cin,line)) {
        const auto row=split(line);
        if (row.size()!=width) throw std::invalid_argument("incorrect local clock row width");
        const auto id=number<unsigned>(row[subject]),n=number<unsigned>(row[samples]);
        const FootClock c{number<double>(row[onset]),n/500.,dt,
                          missing(row[foot])?Scalar{}:number<double>(row[foot])};
        if (!id || !site_name(row[site]) || n<16 || std::abs(c.onset_s)>c.period_s ||
            (c.foot_s && (*c.foot_s<0 || *c.foot_s>=c.period_s)) ||
            !clocks.emplace(Key{row[site],id},c).second)
            throw std::invalid_argument("invalid or duplicate local clock");
    }
    if (clocks.empty() || std::cin.bad()) throw std::runtime_error("incomplete local clock stream");
    std::set<Key> seen;
    csv::Row row;
    std::cout<<std::setprecision(17)
             <<"path,subject,upstream,downstream,distance_m,reference_period_s,"
               "timing_bound_s,status,range_status,delay_s,speed_m_s,min_speed_m_s,max_speed_m_s\n";
    while (paths.read(row)) {
        const auto id=number<unsigned>(row[1]);
        const auto length=number<double>(row[4]),period=number<double>(row[5]);
        const auto& label=row[0];
        if (label.empty() || !site_name(View(label).substr(0,1)) ||
            label.find_first_not_of("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_-")!=View::npos ||
            row[2]==row[3] || !id || !seen.emplace(label,id).second)
            throw std::invalid_argument("invalid or duplicate path");
        auto get=[&](const std::string& name)->const FootClock& {
            auto it=clocks.find({name,id});
            if (it==clocks.end()) throw std::invalid_argument("no local clock for "+name+" subject "+row[1]);
            return it->second;
        };
        const auto result=foot_transit(get(row[2]),get(row[3]),length,period,timing);
        std::cout<<label<<','<<id<<','<<row[2]<<','<<row[3]<<','<<length<<','<<period;
        field(timing);
        std::cout<<','<<result.status<<','<<result.range_status;
        field(result.delay_s);
        field(result.speed_m_s);
        field(result.min_speed_m_s);
        field(result.max_speed_m_s);
        std::cout<<'\n';
    }
    std::cout.flush();
    if (seen.empty() || !std::cout) throw std::runtime_error("incomplete path stream");
}

void run(double window,std::optional<PwdbOptions> a3,bool replay) {
    std::string line;
    if (!std::getline(std::cin,line)) throw std::invalid_argument("missing header");
    if (line.starts_with("\xef\xbb\xbf")) line.erase(0,3);
    const auto header=split(line);
    auto width=header.size();
    if (width<17 || header.front()!="Subject Number")
        throw std::invalid_argument("expected Subject Number and at least 16 pressure samples");
    for (std::size_t j=1; j<width; ++j)
        if (header[j]!="pt"+std::to_string(j))
            throw std::invalid_argument("expected consecutive pt1, pt2, ... columns");
    std::unordered_set<unsigned> ids;
    std::cout<<std::setprecision(17)
             <<"subject,n,sbp_mmhg,dbp_mmhg,map_mmhg,pp_mmhg,foot_s,peak_s,notch_s,"
               "morphology,ap_mmhg,aix_ratio,candidate_method,window_samples,"
               "candidate_p1_s,candidate_p2_s,candidate_ap_mmhg,candidate_aix_ratio,foot_method";
    if (a3)
        std::cout<<",a3_status,a3_filter,a3_cutoff_hz,a3_p1_fallback,a3_p1_method,"
                   "a3_origin_s,a3_peak_s,a3_ms_s,a3_a_s,a3_b_s,a3_c_s,"
                   "a3_d_s,a3_e_s,a3_p1in_s,a3_p1pk_s,a3_p2in_s,a3_p2pk_s,a3_ap_mmhg,a3_aix_ratio";
    if (replay)
        std::cout<<",replay_ramp_pa,replay_changed_samples,replay_f_s,replay_dia_s,replay_order,"
                   "replay_change,grid_status,grid_order,grid_p1_method,grid_ms_s,grid_peak_s,"
                   "grid_p1in_s,grid_p1pk_s,grid_p2in_s,grid_p2pk_s,grid_ap_mmhg,grid_aix_ratio,grid_delta_aix_ratio,"
                   "replay_minima";
    std::cout<<'\n';
    Series p,mmhg;
    while (std::getline(std::cin,line)) {
        auto row=split(line);
        if (row.size()!=width) throw std::invalid_argument("incorrect row width");
        auto id=number<unsigned>(row[0]);
        if (!id || !ids.insert(id).second) throw std::invalid_argument("invalid or duplicate ID");
        p.clear();
        mmhg.clear();
        while (row.size()>1 && missing(row.back()))
            row.pop_back();
        for (std::size_t j=1; j<row.size(); ++j) {
            const auto value=number<double>(row[j]);
            p.push_back(value*pa_per_mmhg);
            if (replay) mmhg.push_back(value);
        }
        std::optional<PwdbReplay> record;
        if (replay) record=pwdb_replay(mmhg);
        const auto r=analyze_pressure(p,dt,false,window);
        std::cout<<id<<','<<p.size()<<','<<r.sbp/pa_per_mmhg<<','<<r.dbp/pa_per_mmhg
                 <<','<<r.map/pa_per_mmhg<<','<<r.pp/pa_per_mmhg;
        field(r.foot_s);
        field(r.peak_s);
        field(r.notch_s);
        std::cout<<','<<r.morphology;
        field(r.augmentation_pa,1/pa_per_mmhg);
        field(r.aix);
        const auto& c=r.candidate;
        std::cout<<','<<c.method<<','<<c.window_samples;
        field(c.p1_s);
        field(c.p2_s);
        field(c.ap_pa,1/pa_per_mmhg);
        field(c.aix);
        std::cout<<','<<r.foot_method;
        if (a3) {
            const auto a=record?record->archive.landmarks:pwdb_landmarks(p,*a3);
            std::cout<<','<<a.status<<','<<a.filter;
            field(a.cutoff_hz);
            std::cout<<','<<a.p1_fallback<<','<<a.p1_method;
            for (auto t:{a.origin_s,a.peak_s,a.ms_s,a.a_s,a.b_s,a.c_s,a.d_s,a.e_s,
                         a.p1in_s,a.p1pk_s,a.p2in_s,a.p2pk_s}) field(t);
            field(a.ap_pa,1/pa_per_mmhg);
            field(a.aix);
            if (record) {
                std::cout<<','<<record->ramp_pa<<','<<record->changed;
                field(record->archive.f_s);
                field(record->archive.dia_s);
                const auto& g=record->grid.landmarks;
                std::cout<<','<<record->archive.order<<','<<record->change<<','<<g.status
                         <<','<<record->grid.order<<','<<g.p1_method;
                for (auto t:{g.ms_s,g.peak_s,g.p1in_s,g.p1pk_s,g.p2in_s,g.p2pk_s}) field(t);
                field(g.ap_pa,1/pa_per_mmhg);
                field(g.aix);
                field(g.aix && a.aix?Scalar{*g.aix-*a.aix}:Scalar{});
                std::cout<<','<<record->minima;
            }
        }
        std::cout<<'\n';
    }
    std::cout.flush();
    if (ids.empty() || std::cin.bad() || !std::cout) throw std::runtime_error("incomplete stream");
}
} // namespace

int main(int argc, char** argv) {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    if (argc==2 && View(argv[1])=="--help") {
        std::cout<<"eon-pwdb [--shoulder-ms WINDOW] "
                   "[--a3 | --a3-d4 | --a3-d4-index | --a3-archive | --a3-replay | --a3-kaiser | --a3-butterworth HZ] "
                   "< PWs_SITE_P.csv > metrics.csv\n"
                   "  --a3-replay requires unrounded MAT pressure exported by tools/pwdb_mat.py.\n"
                   "eon-pwdb --pua [--bins K] [--timing-bound S] < synchronized.csv > local.csv\n"
                   "  Use tools/pwdb_pua.py to export P (mmHg), U (m/s), A (m^2) at 500 Hz.\n"
                   "eon-pwdb --paths FILE.csv [--timing-bound S] < local.csv > paths.csv\n"
                   "  Supply distances and periods with tools/pwdb_paths.py. S bounds relative delay.\n";
        return 0;
    }
    try {
        Scalar window,timing;
        bool pua=false,replay=false;
        const char* paths=nullptr;
        std::optional<unsigned> bins;
        std::optional<PwdbOptions> a3;
        for (int i=1;i<argc;++i) {
            const View key=argv[i];
            if (key=="--shoulder-ms" && !window && i+1<argc) window=number<double>(argv[++i])*.001;
            else if (key=="--pua" && !pua) pua=true;
            else if (key=="--paths" && !paths && i+1<argc) paths=argv[++i];
            else if (key=="--bins" && !bins && i+1<argc) bins=number<unsigned>(argv[++i]);
            else if (key=="--timing-bound" && !timing && i+1<argc) timing=number<double>(argv[++i]);
            else if (key=="--a3" && !a3) a3=PwdbOptions{};
            else if (key=="--a3-d4" && !a3) a3=PwdbOptions{.p1_rule=PwdbP1::fourth};
            else if (key=="--a3-d4-index" && !a3) a3=PwdbOptions{.p1_rule=PwdbP1::fourth_indexed};
            else if (key=="--a3-archive" && !a3) a3=PwdbOptions{.p1_rule=PwdbP1::archive};
            else if (key=="--a3-replay" && !a3) {
                replay=true;
                a3=PwdbOptions{.p1_rule=PwdbP1::archive};
            }
            else if (key=="--a3-kaiser" && !a3) a3=PwdbOptions{PwdbFilter::kaiser};
            else if (key=="--a3-butterworth" && !a3 && i+1<argc) {
                a3=PwdbOptions{PwdbFilter::butterworth,number<double>(argv[++i])};
            }
            else throw std::invalid_argument("missing, duplicate or unknown option "+std::string(key));
        }
        if (paths) {
            if (window || a3 || bins || pua) throw std::invalid_argument("--paths only accepts --timing-bound");
            run_paths(paths,timing);
        } else if (pua) {
            if (window || a3) throw std::invalid_argument("--pua excludes pressure-only options");
            run_pua(bins.value_or(32),timing);
        } else {
            if (bins || timing) throw std::invalid_argument("--bins requires --pua and --timing-bound requires --pua or --paths");
            run(window.value_or(0.),a3,replay);
        }
    } catch (const std::exception& e) {
        std::cerr<<"eon-pwdb: "<<e.what()<<'\n';
        return 1;
    }
}
