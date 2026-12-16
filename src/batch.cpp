// Streaming reader for one PWDB v0.2.0 P file. No flow, geometry,
// resampling or intermediate participant files are required.
#include <eonwave/pulse.hpp>
#include <charconv>
#include <cmath>
#include <iomanip>
#include <iostream>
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

void run(double window) {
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
               "candidate_p1_s,candidate_p2_s,candidate_ap_mmhg,candidate_aix_ratio,foot_method\n";
    Series p;
    while (std::getline(std::cin,line)) {
        auto row=split(line);
        if (row.size()!=width) throw std::invalid_argument("incorrect row width");
        auto id=number<unsigned>(row[0]);
        if (!id || !ids.insert(id).second) throw std::invalid_argument("invalid or duplicate ID");
        p.clear();
        while (row.size()>1 && (row.back().empty() || row.back()=="NaN" || row.back()=="nan"))
            row.pop_back();
        for (std::size_t j=1; j<row.size(); ++j) p.push_back(number<double>(row[j])*pa_per_mmhg);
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
        std::cout<<','<<r.foot_method<<'\n';
    }
    std::cout.flush();
    if (ids.empty() || std::cin.bad() || !std::cout) throw std::runtime_error("incomplete stream");
}
} // namespace

int main(int argc, char** argv) {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    if (argc==2 && View(argv[1])=="--help") {
        std::cout<<"eon-pwdb [--shoulder-ms WINDOW] < PWs_SITE_P.csv > metrics.csv\n";
        return 0;
    }
    try {
        double window=0;
        if (argc==3 && View(argv[1])=="--shoulder-ms") window=number<double>(argv[2])*.001;
        else if (argc!=1) throw std::invalid_argument("expected --shoulder-ms WINDOW");
        run(window);
    } catch (const std::exception& e) {
        std::cerr<<"eon-pwdb: "<<e.what()<<'\n';
        return 1;
    }
}
