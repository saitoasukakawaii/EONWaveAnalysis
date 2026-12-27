#include <eonwave/harmonic_cycle.hpp>
#include <eonwave/periodic.hpp>
#include <eonwave/shear.hpp>
#include "../src/fft.hpp"
#include <cmath>
#include <iostream>
#include <numbers>
#include <random>
#include <stdexcept>

using namespace eon::wave;
namespace {
constexpr double tau=2*std::numbers::pi;
const Vessel v{.0004,5.,"test"};
void close(Complex a,Complex b,double tol) {
    if (!(std::abs(a-b)<=tol)) {
        std::cerr<<a<<" != "<<b<<" within "<<tol<<'\n';
        throw std::runtime_error("spectral mismatch");
    }
}

void complex_dft(std::size_t n) {
    std::mt19937 gen(unsigned(n)+203);
    std::uniform_real_distribution<double> value(-1,1);
    std::vector<Complex> input(n);
    for (auto& z:input) z={value(gen),value(gen)};
    const detail::Transform plan(n);
    auto result=input;
    plan.transform(result,false);
    for (std::size_t h=0;h<n;++h) {
        Complex ref{};
        for (std::size_t j=0;j<n;++j)
            ref+=input[j]*std::polar(1.,-tau*((h*j)%n)/n);
        close(result[h],ref,8.e-15*n);
    }
    plan.transform(result,true);
    for (std::size_t j=0;j<n;++j) close(result[j]/double(n),input[j],3.e-14);
}

void single_tone(std::size_t n) {
    Series t(n),p(n),q(n);
    const double z=v.impedance(1060.);
    for (std::size_t j=0;j<n;++j) {
        t[j]=double(j)/n;
        q[j]=1.e-4*(1.+std::cos(tau*j/n));
        p[j]=z*q[j];
    }
    Settings cfg;
    cfg.relative_floor=1.e-13;
    cfg.harmonics=static_cast<unsigned>((n-1)/2);
    const auto a=analyze(t,p,q,v,cfg);
    if (a.bins.size()!=cfg.harmonics+1) throw std::runtime_error("unexpected harmonic band");
    close(a.bins[1].q,5.e-5,1.e-18);
    close(a.bins[1].zin.value(),z,1.e-6);
    double leakage=0;
    for (std::size_t k=2;k<a.bins.size();++k) {
        const auto& bin=a.bins[k];
        if (bin.zin || bin.reflection) throw std::runtime_error("unexcited frequency has a response");
        leakage=std::max(leakage,std::abs(bin.q)/1.e-4);
    }
    if (leakage>1.e-14) throw std::runtime_error("excess spectral leakage");
    const auto solution=solve_periodic(std::vector<Station>{{"i",{},0.,v,{}},{"o",0,.2,v,{}}},
                                       std::vector<RCR>{{"o",1.e7,9.e7,1.e-9}},q,1./n,cfg.harmonics,{});
    const auto [pressure,flow]=solution.signals(0,false);
    const auto area=solution.midpoint_area(0);
    const double p0=solution.bins[0].fields[0].p.real();
    const double c=v.area_m2/(1060.*v.speed_m_s*v.speed_m_s);
    for (std::size_t j=0;j<n;++j) {
        close(flow[j],q[j],1.e-17);
        close(area[j],v.area_m2+c*(pressure[j]-p0),1.e-17);
    }
    std::cout<<"samples="<<n<<" normalized leakage="<<leakage<<'\n';
}

void high_tone(std::size_t n) {
    const std::size_t high=(n-1)/2;
    const double amp=.007,mean=.12,mu=.0035;
    const auto gain=womersley_shear_gain({0.,tau*high},v.area_m2,1060.,mu);
    const double steady=4*mu/std::sqrt(v.area_m2/std::numbers::pi);
    Series hz(high+1),u(n);
    std::vector<Complex> bins(high+1);
    for (std::size_t j=0;j<n;++j) u[j]=mean+amp*std::sin(tau*((j*high)%n)/n);
    for (std::size_t h=0;h<=high;++h) hz[h]=static_cast<double>(h);
    bins[0]=mean;
    bins.back()={0.,-.5*amp};
    const auto y=HarmonicCycle(1.,n,hz).synthesize(bins);
    const auto result=wall_shear(u,1./n,v.area_m2,1060.,mu,static_cast<unsigned>(high));
    for (std::size_t j=0;j<n;++j) {
        const double phase=tau*((j*high)%n)/n;
        close(y[j],u[j],1.e-15);
        close(result.velocity[j],u[j],1.e-15);
        close(result.womersley_pa[j],mean*steady+amp*(gain.real()*std::sin(phase)+gain.imag()*std::cos(phase)),1.e-12);
    }
    if (!(result.velocity_relative_l2_error.value()<1.e-13)) throw std::runtime_error("velocity projection");
}
} // namespace

int main() {
    for (auto n:{2,3,17,255,256,257,258,509,512,601}) complex_dft(n);
    for (auto n:{513,514,1024,4093,16000,16381,32768}) {
        single_tone(n);
        high_tone(n);
    }
}
