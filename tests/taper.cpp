// Wu & Zhu (2023), Table 1, Fig. 6, inviscid positive harmonics.
#include "../src/csv.hpp"
#include <eonwave/graph.hpp>
#include <array>
#include <iostream>
#include <numbers>

using namespace eon::wave;
namespace {
constexpr double pi=std::numbers::pi;
constexpr double rho=1060., rin=.004, rout=.002, length=.126, period=1.1;
const std::array<Complex,2> source{Complex{5.e-6,-2.e-6},0.};

void require(bool ok,const char* message) {
    if (!ok) throw std::runtime_error(message);
}

Graph carotid(int alpha) {
    const auto wall=[&](double r) {
        const double eh=237.6*std::pow(r/rin,alpha);
        return Vessel{pi*r*r,std::sqrt(2*eh/(3*rho*r)),"Wu-Zhu Eq.27"};
    };
    return {{"a","b"},{{"carotid","a","b",length,wall(rin),wall(rout),1,0.,
            TaperProfile::power_law_wall}}, {}, {{"b",6.8548e8,1.433e9,1.7529e-10}},rho};
}

struct Target { Complex zin, flow_ratio; };
using Band=std::array<Target,20>;
struct Errors { double zin{}, flow{}; };

Errors compare(const Graph& g,const Band& band) {
    Errors worst;
    for (std::size_t j=0;j<band.size();++j) {
        const auto hz=(j+1)/period;
        const auto r=solve_graph(g,hz,source);
        const auto zin=r.pressure[0]/source[0], ratio=r.terminal[0]/source[0];
        const auto active_in=std::real(r.pressure[0]*std::conj(source[0]));
        const auto active_out=std::real(r.pressure[1]*std::conj(r.terminal[0]));
        require(active_out>0 && std::abs(active_in/active_out-1)<1.e-10,
                "lossless tube failed real power balance");
        require(r.max_imbalance_m3_s<1.e-16 && r.scaled_residual<1.e-12,"node balance");
        worst.zin=std::max(worst.zin,std::abs(zin/band[j].zin-1.));
        worst.flow=std::max(worst.flow,std::abs(ratio/band[j].flow_ratio-1.));
    }
    return worst;
}

void convergence(int alpha,const Band& band) {
    auto g=carotid(alpha);
    auto& tube=g.segments.front();
    Errors previous{1.,1.};
    for (unsigned n : {8,16,32,64,128,256}) {
        tube.slices=n;
        const auto e=compare(g,band);
        std::cout<<alpha<<",power_law_wall,"<<n<<','<<e.zin<<','<<e.flow<<'\n';
        require(e.zin<.27*previous.zin && e.flow<.27*previous.flow,
                "carotid failed second-order refinement");
        previous=e;
    }
    require(previous.zin<1.e-4 && previous.flow<1.e-4,"inaccurate carotid phasors");
    const auto before=solve_graph(g,7/period,source);
    std::swap(tube.start,tube.end);
    std::swap(tube.inlet,tube.outlet);
    const auto reversed=solve_graph(g,7/period,source);
    require(std::abs(reversed.flow[0].start/before.flow[0].end+1.)<1.e-10 &&
            std::abs(reversed.pressure[0]/before.pressure[0]-1.)<1.e-10,
            "reversing the taper changed the physics");
    std::swap(tube.start,tube.end);
    std::swap(tube.inlet,tube.outlet);
    tube.profile=TaperProfile::linear_radius;
    const auto linear=compare(g,band);
    std::cout<<alpha<<",linear_radius,256,"<<linear.zin<<','<<linear.flow<<'\n';
    if (alpha==1)
        require(std::abs(linear.zin-previous.zin)<1.e-10 && std::abs(linear.flow-previous.flow)<1.e-10,
                "constant speed profiles disagree");
    tube.profile=TaperProfile::linear_area;
    const auto legacy=compare(g,band);
    std::cout<<alpha<<",linear_area,256,"<<legacy.zin<<','<<legacy.flow<<'\n';
}

void dc() {
    auto g=carotid(1);
    g.friction=Friction::womersley;
    g.viscosity=.004;
    const double r=8*g.viscosity*length*(rin*rin+rin*rout+rout*rout)/
                   (3*pi*std::pow(rin*rout,3));
    auto& tube=g.segments.front();
    for (const auto profile : {TaperProfile::linear_radius,TaperProfile::power_law_wall}) {
        tube.profile=profile;
        double previous=1.;
        for (unsigned n : {8,16,32,64,128,256}) {
            tube.slices=n;
            const auto result=solve_graph(g,0,source);
            const auto error=std::abs((result.pressure[0]-result.pressure[1])/source[0]/r-1.);
            require(error<.26*previous,"conical DC resistance failed refinement");
            previous=error;
        }
    }
    tube.inlet.area_m2=tube.outlet.area_m2;
    tube.inlet.speed_m_s=2*tube.outlet.speed_m_s;
    try { solve_graph(g,1.,source); }
    catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("ambiguous power law at identical radii");
}
} // namespace

int main(int argc,char** argv) {
    require(argc==2,"expected reference data");
    csv::Csv input(argv[1]);
    require(input.header==csv::Row{"alpha","h","zin_re","zin_im","q_ratio_re","q_ratio_im"},
            "wrong carotid header");
    csv::Row row;
    std::cout<<std::setprecision(12)<<"alpha,profile,slices,max_zin_relative,max_q_ratio_relative\n";
    for (int alpha : {0,1,2}) {
        Band band;
        for (std::size_t i=0;i<band.size();++i) {
            require(input.read(row) && csv::number<int>(row[0])==alpha &&
                    csv::number<unsigned>(row[1])==i+1,"missing reference harmonic");
            band[i]={{csv::number(row[2]),csv::number(row[3])},
                     {csv::number(row[4]),csv::number(row[5])}};
        }
        convergence(alpha,band);
    }
    require(!input.read(row),"unexpected extra reference row");
    dc();
}
