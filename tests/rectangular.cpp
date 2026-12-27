#include <eonwave/graph.hpp>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>

using namespace eon::wave;
namespace {
constexpr double pi=std::numbers::pi;
void close(Complex a,Complex b,double tolerance) {
    if (!(std::abs(a-b)<=tolerance)) {
        std::cerr<<a<<" != "<<b<<" within "<<tolerance<<'\n';
        throw std::runtime_error("rectangular response mismatch");
    }
}

// Independent projection on both transverse cosine bases. The two
// omitted strips have total absolute error <= 2(1+aspect^2)/(3 pi^4 (N-1/2)^3)
// because Re(x)>=0 and the weights along either direction sum to one.
Complex modes(Complex x,double aspect,int n) {
    Complex result{};
    for (int i=n-1;i>=0;--i) {
        const double p=pi*(i+.5);
        Complex row{};
        for (int j=n-1;j>=0;--j) {
            const double q=pi*(j+.5);
            row+=(4./(p*p*q*q))/(x+p*p+q*q/(aspect*aspect));
        }
        result+=row;
    }
    return result;
}

Complex dimensionless(Complex x,double aspect) {
    return 4*aspect*rectangular_impedance(x,4*aspect,aspect,1.,1.);
}

void check(Complex x,double aspect) {
    constexpr int n=384;
    const auto z=dimensionless(x,aspect);
    if (!(z.real()>0)) throw std::runtime_error("rectangular passivity");
    close(1./z,modes(x,aspect,n),2*(1+aspect*aspect)/(3*std::pow(pi,4)*std::pow(n-.5,3))+2.e-14);
    close(z,std::conj(dimensionless(std::conj(x),aspect)),1.e-13*std::abs(z));
    // Change all SI parameters and keep rho*a^2*s/mu fixed.
    constexpr double rho=1060.,mu=.0035,a=.003;
    const double area=4*aspect*a*a;
    close(z,rectangular_impedance(x*(mu/(rho*a*a)),area,aspect,rho,mu)*(area*a*a/mu),
          4.e-14*std::abs(z));
}
} // namespace

int main() {
    // Morris & Forster (2004), Table 2, printed to four decimals.
    constexpr std::array<double,7> ratios{1,2,4,8,16,128,1024};
    constexpr std::array<double,7> corner{7.1135,4.3729,3.5611,3.2566,3.1230,3.0148,3.0018};
    for (std::size_t j=0;j<ratios.size();++j) close(dimensionless(0.,ratios[j]),corner[j],5.e-5);
    close(dimensionless(0.,1.),7.11353844239057,2.e-14);
    for (double ratio:{1.,5./3,4.})
        for (auto x:{Complex{},Complex{0.,1.e-12},Complex{0.,1.},Complex{0.,1.+1.e-9},
                     Complex{0.,35.},Complex{45.,0.},Complex{5.,-60.},Complex{2.,3700.}})
            check(x,ratio);
    // Thin boundary layer: Z approaches inertia, with leading correction
    // equal to the normalized wetted perimeter times sqrt(x).
    for (double ratio:{1.,3.,12.}) {
        const Complex x{0.,1.e10};
        close((dimensionless(x,ratio)-x)/std::sqrt(x),1.+1./ratio,4.e-5);
        close(rectangular_impedance(x,7.,ratio,3.,0.),x*(3./7.),0.);
    }
    const Vessel vessel{6.e-5,10.,"test"};
    Graph graph{{"t","o"},{{"tube","t","o",.052,vessel,vessel}}, {},{{"o",1.e7,9.e7,1.e-9}},1060,.0035};
    graph.segments[0].rectangular_aspect=5./3;
    const std::vector<Complex> q{1.e-6,0.};
    const double loss=.052*rectangular_impedance(0.,6.e-5,5./3,1060.,.0035).real();
    auto response=solve_graph(graph,0.,q);
    close(response.pressure[0],(1.e8+loss)*1.e-6,1.e-10);
    close(response.power.segment_w[0],loss*1.e-12,1.e-17);
    for (double ratio:{-.1,.5,std::numeric_limits<double>::infinity()}) {
        graph.segments[0].rectangular_aspect=ratio;
        try { solve_graph(graph,2.,q); }
        catch (const std::invalid_argument&) { continue; }
        throw std::runtime_error("invalid rectangular aspect accepted");
    }
    std::cout<<"PASS rectangular duct table, double series, scaling and power\n";
}
