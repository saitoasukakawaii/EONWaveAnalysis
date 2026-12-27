#include <eonwave/harmonic_cycle.hpp>
#include "fft.hpp"
#include <bit>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace eon::wave {
namespace {
constexpr double pi=std::numbers::pi;
double checked(double value) {
    if (!std::isfinite(value)) throw std::overflow_error("non-finite synthesized cycle");
    return value;
}
// Integrate the positive part of a linear interpolant on [0,1]. If the
// interval contains a zero crossing, only the positive triangle contributes.
double positive(double a,double b) {
    if (a<=0 && b<=0) return 0;
    if (a>=0 && b>=0) return .5*a+.5*b;
    const double high=std::max(a,b),low=std::min(a,b);
    return .5*high/(1-low/high);
}
} // namespace

HarmonicCycle::HarmonicCycle(double period,std::size_t n,std::span<const double> hz,CycleSampling sampling)
    : period_(period),samples_(n),sampling_(sampling) {
    if (!(period>0 && std::isfinite(period) && n>=3 && period/n>0) ||
        hz.empty() || hz.front()!=0)
        throw std::invalid_argument("cycle needs a positive period, at least three samples and explicit DC");
    if (sampling!=CycleSampling::continuous && sampling!=CycleSampling::step_values)
        throw std::invalid_argument("unknown cycle sampling rule");
    const auto high=sampling==CycleSampling::step_values?n/2:(n-1)/2;
    for (double f:hz) {
        const double k=f*period,h=std::round(k);
        if (!(f>=0 && std::isfinite(k) && h<=double(high) &&
              std::abs(h-k)<=1e-9*std::max(1.,h)) ||
            (!harmonics_.empty() && h<=harmonics_.back()))
            throw std::invalid_argument("expected distinct ascending harmonics within the Nyquist limit");
        harmonics_.push_back(static_cast<std::size_t>(h));
    }
}

Series HarmonicCycle::synthesize(std::span<const Complex> values) const {
    if (values.empty() || values.size()!=harmonics_.size() || values.front().imag()!=0)
        throw std::invalid_argument("expected one coefficient per frequency and real DC");
    if (2*harmonics_.back()==samples_ && values.back().imag()!=0)
        throw std::invalid_argument("expected a real Nyquist coefficient");
    for (auto v:values) checked(std::abs(v));
    Series y(samples_,values.front().real());
    if (values.size()==1) return y;
    if (std::has_single_bit(samples_) || values.size()>detail::fft_band) {
        std::vector<Complex> work(samples_);
        const bool radix=std::has_single_bit(samples_);
        if (radix) work[0]=values.front();
        for (std::size_t i=1;i<values.size();++i) {
            const auto h=harmonics_[i];
            work[h]=values[i];
            work[samples_-h]=std::conj(values[i]);
        }
        detail::Transform(samples_).transform(work,true);
        for (std::size_t j=0;j<samples_;++j) y[j]=checked(work[j].real()+(radix?0.:values[0].real()));
    } else {
        // Keep the requested sample times even for non-power-of-two grids.
        for (std::size_t i=1;i<values.size();++i) {
            std::size_t phase=0;
            const auto h=harmonics_[i];
            if (2*h==samples_) {
                for (std::size_t j=0;j<samples_;++j)
                    y[j]=checked(y[j]+(j%2?-1.:1.)*values[i].real());
                continue;
            }
            for (auto& v:y) {
                v=checked(v+2*std::real(values[i]*std::polar(1.,2*pi*phase/samples_)));
                phase=phase>=samples_-h?phase-(samples_-h):phase+h;
            }
        }
    }
    return y;
}

FlowCycle HarmonicCycle::flow(std::span<const Complex> values) const {
    auto y=synthesize(values);
    const double net=checked(period_*values[0].real());
    const double dt=period_/samples_;
    long double forward=0,reverse=0,bound=0;
    if (sampling_==CycleSampling::step_values) {
        for (const double value:y) {
            forward+=std::max(0.,value);
            reverse+=std::max(0.,-value);
        }
        return {std::move(y),checked(dt*forward),checked(dt*reverse),net,0.};
    }
    // If the entire harmonic envelope stays on one side of zero, the
    // directional integral is the DC integral. Avoid repeated rounding.
    long double envelope=0;
    for (auto v:values.subspan(1)) envelope+=2.L*std::abs(v);
    if (envelope<=std::abs(values[0].real()))
        return {std::move(y),std::max(0.,net),std::max(0.,-net),net,0.};
    for (std::size_t j=0;j<samples_;++j) {
        const double a=y[j],b=y[j+1==samples_?0:j+1];
        forward+=positive(a,b);
        reverse+=positive(-a,-b);
    }
    // The positive-part map is 1-Lipschitz. Integrating the interpolation
    // remainder gives T*dt^2*max|Q''|/12, with max|Q''| bounded by the
    // sum of the second-derivative Fourier amplitudes.
    for (std::size_t i=1;i<values.size();++i) {
        const double phase=2*pi*harmonics_[i]/samples_;
        bound+=std::abs(values[i])*phase*phase/6.;
    }
    return {std::move(y),checked(dt*forward),checked(dt*reverse),net,checked(period_*bound)};
}
} // namespace eon::wave
