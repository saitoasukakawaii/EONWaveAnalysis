#include <eonwave/graph.hpp>
#include <eonwave/harmonic_cycle.hpp>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>

using namespace eon::wave;
namespace {
constexpr double pi=std::numbers::pi,r1=1.e7,r2=2.e7,rho=1000,area=2.e-5,cd=.8;
constexpr double k=.5*rho/(cd*area*cd*area),amplitude=2.e-5;
const std::vector<Orifice> holes{{"opening",area,cd}};
using Sources=std::vector<std::vector<Complex>>;

void check(bool ok) {
    if (!ok) throw std::runtime_error("orifice check failed");
}
void close(Complex actual,Complex expected,double tolerance) {
    if (!(std::abs(actual-expected)<=tolerance)) {
        std::cerr<<actual<<" vs "<<expected<<" tolerance "<<tolerance<<'\n';
        throw std::runtime_error("orifice mismatch");
    }
}
Graph network(bool parallel) {
    Graph g;
    g.rho=rho;
    g.nodes={"in","out"};
    g.loads={{"out",1e7,9e7,1e-9}};
    g.links={{"opening","in","out",r1,0,0}};
    if (parallel) g.links.push_back({"bypass","in","out",r2,0,0});
    return g;
}
double exact(double total) {
    // R2 (Q-q) = R1 q + K |q|q. Use a cancellation-free root.
    const double b=r1+r2;
    return 2*r2*total/(b+std::sqrt(b*b+4*k*r2*std::abs(total)));
}
void dc() {
    for (double q:{-1.e-3,-1.e-6,0.,1.e-6,1.e-3}) {
        Sources input{{q,0.}};
        auto result=solve_graph_cycle(network(true),1.,input,holes);
        const auto& s=result.bins[0].response;
        const auto expected=exact(q);
        close(s.links[0].exchange,expected,1e-14*std::abs(q)+1e-19);
        close(s.links[1].exchange,q-expected,1e-14*std::abs(q)+1e-19);
        close(result.openings[0].mean_power_w,k*std::pow(std::abs(expected),3),1e-12);
        close(s.power.residual_w,0.,1e-11);
        check(result.relative_flow_residual<1e-9);
    }
}
void cosine() {
    auto g=network(false);
    g.links[0].inertance=1.e5;
    Sources input(16,std::vector<Complex>(2));
    input[1][0]=amplitude/2;
    auto result=solve_graph_cycle(g,1.,input,holes);
    const auto& o=result.openings[0];
    // Exact coefficients of cos(x)|cos(x)|, two-sided normalization.
    close(o.pressure_drop_pa[1],k*amplitude*amplitude*4/(3*pi),2.e-6);
    close(o.pressure_drop_pa[3],k*amplitude*amplitude*4/(15*pi),2.e-6);
    close(o.mean_power_w,k*std::pow(amplitude,3)*4/(3*pi),1e-11);
    check(o.omitted_rms_pa>0 && o.projected_error_pa<1e-8);
    for (std::size_t h=0;h<input.size();++h) {
        const auto& s=result.bins[h].response;
        close(s.links[0].exchange,input[h][0],1.e-17);
        close(s.pressure[0]-s.pressure[1],input[h][0]*Complex{r1,2*pi*h*1.e5}+o.pressure_drop_pa[h],1.e-10);
        close(s.power.residual_w,0.,1.e-14);
    }
}
void parallel_storage() {
    // Manufacture a strictly positive two-tone hydraulic flow. With R2=2R1,
    // L2=2L1, K2=4K1 the reversed bypass must carry exactly -q/2. A
    // parallel compliance draws a separate current computed from the full
    // pressure. Squaring the prescribed series needs at most four harmonics.
    auto g=network(true);
    constexpr double L=2.e5,C=7.e-10,period=.9;
    g.links[0].inertance=L;
    g.links[0].compliance=C;
    g.links[1].inertance=2*L;
    std::swap(g.links[1].start,g.links[1].end);
    const std::vector<Orifice> ports{{"bypass",.5*area,cd},holes[0]};
    const std::vector<Complex> q{amplitude,std::polar(.21*amplitude,.6),{0.,.12*amplitude},0.,0.};
    auto at=[&](int h) {
        if (std::abs(h)>2) return Complex{};
        return h<0?std::conj(q[-h]):q[h];
    };
    Sources input(q.size(),std::vector<Complex>(2));
    std::vector<Complex> dp,loss;
    for (int h=0;h<=4;++h) {
        Complex square{};
        for (int m=-2;m<=2;++m) square+=at(m)*at(h-m);
        const auto s=Complex{0,2*pi*h/period};
        loss.push_back(k*square);
        dp.push_back((r1+s*L)*q[h]+loss.back());
        input[h][0]=1.5*q[h]+s*C*dp.back();
        input[h][1]=-.13*q[h];
    }
    const auto result=solve_graph_cycle(g,period,input,ports);
    check(result.openings.size()==2 && result.openings[0].id=="bypass");
    for (const auto& o:result.openings) check(o.omitted_rms_pa<1e-8 && o.projected_error_pa<1e-8);
    for (std::size_t h=0;h<q.size();++h) {
        const auto& s=result.bins[h].response;
        close(s.links[0].exchange,q[h],1.e-16);
        close(s.links[1].exchange,-.5*q[h],1.e-16);
        close(s.links[0].storage,input[h][0]-1.5*q[h],1.e-16);
        close(s.pressure[0]-s.pressure[1],dp[h],1.e-8);
        close(result.openings[0].pressure_drop_pa[h],-loss[h],1.e-8);
        close(result.openings[1].pressure_drop_pa[h],loss[h],1.e-8);
        close(s.power.residual_w,0.,1.e-13);
    }
    close(result.openings[0].mean_power_w,.5*result.openings[1].mean_power_w,1.e-13);
    const auto linear=solve_graph_cycle(g,period,input,{});
    check(linear.openings.empty() && linear.iterations==0);
    for (const auto& b:linear.bins)
        check(b.response.pressure==solve_graph(g,b.hz,b.source).pressure);
}
double mixed(std::size_t high,double scale) {
    const auto g=network(true);
    Sources input(high+1,std::vector<Complex>(2));
    input[0][0]=.15*amplitude;
    input[1][0]=std::polar(amplitude*.5,.31);
    input[2][0]=Complex{0.,-.17*amplitude};
    auto result=solve_graph_cycle(g,.8,input,holes,scale);
    check(result.iterations>0 && result.relative_flow_residual<1.e-9);
    Series hz;
    std::vector<Complex> flow;
    double loss=0;
    for (const auto& b:result.bins) {
        hz.push_back(b.hz);
        flow.push_back(b.response.links[0].exchange);
        close(b.response.links[0].exchange+b.response.links[1].exchange,b.source[0],1e-17);
        close(b.response.power.residual_w,0.,1.e-13);
        loss+=b.response.power.link_w[0];
    }
    const HarmonicCycle cycle(.8,result.quadrature_samples,hz);
    const auto q=cycle.synthesize(flow);
    double error=0,power=0,quadratic=0;
    for (std::size_t j=0;j<q.size();++j) {
        const double x=2*pi*j/q.size();
        const double total=amplitude*(.15+std::cos(x+.31)+.34*std::sin(2*x));
        error+=std::pow((q[j]-exact(total))/amplitude,2);
        quadratic+=k*std::pow(std::abs(q[j]),3);
        power+=r1*q[j]*q[j];
    }
    close(loss,(quadratic+power)/q.size(),1e-12);
    close(result.openings[0].mean_power_w,quadratic/q.size(),1e-12);
    return std::sqrt(error/q.size());
}
}
int main() {
    dc();
    cosine();
    parallel_storage();
    const auto low=mixed(3,1.e8),mid=mixed(15,1.e8),high=mixed(31,1.e8);
    const auto fine=mixed(63,1.e8),finest=mixed(127,1.e8);
    std::cout<<"Bidirectional parallel orifice RMS: "<<low<<" -> "<<mid<<" -> "<<high
             <<" -> "<<fine<<" -> "<<finest<<'\n';
    check(high<mid*.35 && mid<low*.1 && fine<high*.35 && finest<fine*.35 && finest<.00001);
    close(high,mixed(31,1.e6),1.e-12);
    close(high,mixed(31,1.e10),1.e-12);
}
