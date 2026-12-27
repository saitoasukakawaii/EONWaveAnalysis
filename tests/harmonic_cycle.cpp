#include <eonwave/harmonic_cycle.hpp>
#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

using namespace eon::wave;
namespace {
constexpr double pi=std::numbers::pi;
void check(bool value) {
    if (!value) throw std::runtime_error("invalid periodic volume or reconstruction");
}
template<class F> void invalid(F f) {
    try { f(); }
    catch (const std::invalid_argument&) {return;}
    throw std::runtime_error("invalid harmonic series accepted");
}
}

int main() {
    constexpr double period=.8,amplitude=2.3e-5,phase=.37;
    constexpr int h=7;
    const Series hz{0,1/period,h/period};
    for (unsigned n:{15u,31u,64u,101u,512u,2048u}) {
        const HarmonicCycle cycle(period,n,hz);
        for (double ratio:{-1.1,-1.,-.43,0.,.26,.999,1.,1.1}) {
            // Closed-form positive integral of a shifted cosine with a DC offset.
            const double alpha=std::acos(std::clamp(-ratio,-1.,1.));
            const double forward=period*amplitude*(ratio*alpha+std::sin(alpha))/pi;
            const double net=period*amplitude*ratio;
            const std::vector<Complex> a{amplitude*ratio,0.,std::polar(amplitude/2,phase)};
            const auto v=cycle.flow(a);
            check(v.samples.size()==n && v.forward_m3>=0 && v.reverse_m3>=0);
            for (unsigned j=0;j<n;++j)
                check(std::abs(v.samples[j]-amplitude*(ratio+std::cos(2*pi*h*j/n+phase)))<1.e-18);
            check(std::abs(v.net_m3-net)<1.e-19);
            check(std::abs(v.forward_m3-v.reverse_m3-net)<1.e-19);
            check(std::abs(v.forward_m3-forward)<=v.split_bound_m3+1.e-19);
            check(std::abs(v.reverse_m3-(forward-net))<=v.split_bound_m3+1.e-19);
            const double bound=period*amplitude*std::pow(2*pi*h/n,2)/12;
            check(v.split_bound_m3<=bound+1e-19);
            if (std::abs(ratio)<1) check(std::abs(v.split_bound_m3-bound)<1e-19);
            if (std::abs(ratio)>1) check(v.split_bound_m3==0);
        }
    }
    const HarmonicCycle dc(period,32,Series{0.});
    const auto v=dc.flow(std::vector<Complex>{-amplitude});
    check(v.forward_m3==0 && v.reverse_m3==period*amplitude && v.split_bound_m3==0);
    invalid([&]{dc.flow(std::vector<Complex>{{0.,1.}});});
    invalid([&]{dc.synthesize({});});
    invalid([&]{HarmonicCycle(0,32,hz);});
    invalid([&]{HarmonicCycle(period,14,hz);});
    invalid([&]{HarmonicCycle(period,32,Series{1.25});});
    invalid([&]{HarmonicCycle(period,32,Series{0.,1.25,1.25});});
    invalid([&]{HarmonicCycle(period,32,Series{0.,1.26});});
}
