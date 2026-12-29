#pragma once
#include <eonwave/harmonic_balance.hpp>
#include <algorithm>
#include <cmath>
#include <numbers>
#include <sstream>
#include <stdexcept>

namespace eon::wave::detail::perturbation {
// Enclose the continuous phase of the retained trigonometric state at
// one spatial point. These interpolation bounds assume exact arithmetic.
// Neither spatial interpolation nor unresolved modes are included.
inline void check_phases(BalanceBudget& budget,const std::string& id,double distance,
                         std::span<const Complex> strain,std::span<const Complex> flow,
                         std::span<const double> d,std::span<const double> q) {
    double r1=0.,r2=0.,q2=0.;
    for (std::size_t h=1;h<strain.size();++h) {
        const auto r=h*std::abs(strain[h]); // r = 1+d/2, both signs of h
        r1+=r;
        r2+=h*r;
        q2+=2.*h*h*std::abs(flow[h]);
    }
    const auto power=[](double r) {return r*r*std::sqrt(r);};
    struct Sample {double radius,ratio;};
    const auto reject=[&](const char* reason,double phase) {
        std::ostringstream message;
        message<<reason<<" at "<<id<<" x="<<distance<<" m, phase "<<phase/(2.*std::numbers::pi);
        throw std::domain_error(message.str());
    };
    const auto sample=[&](double radius,double flux,double phase) {
        if (!(radius>0. && std::isfinite(radius)))
            reject("nonpositive balance radius between samples",phase);
        const double ratio=std::abs(flux)/power(radius);
        if (!(ratio<1.))
            reject("non-subcritical balance state between samples",phase);
        return Sample{radius,ratio};
    };
    auto bound=[&](auto& self,Sample a,Sample b,double start,double step,unsigned depth)->void {
        // A function differs from its secant by at most step^2 sup|f''|/8.
        // Apply to r, then to both signs of q - M*r^(5/2), where M is
        // the larger endpoint ratio. Endpoint values are nonpositive.
        const double weight=step*step/8.;
        const double low=std::min(a.radius,b.radius)-weight*r2;
        if (low>0.) {
            const double high=std::max(a.radius,b.radius)+weight*r2;
            const double g2=std::sqrt(high)*(2.5*high*r2+3.75*r1*r1);
            const double m=std::max(a.ratio,b.ratio);
            const double upper=m+weight*(q2+m*g2)/power(low);
            if (upper<1.) {
                budget.radius_lower=std::min(budget.radius_lower,low);
                budget.speed_upper=std::max(budget.speed_upper,upper);
                return;
            }
        }
        // Subdivide only ambiguous intervals. Evaluate the actual Fourier
        // polynomial, including the interval wrapping around phase zero.
        if (depth>=24 || ++budget.phase_bisections>1000000)
            reject("cannot bound subcritical balance state in interval starting",start);
        const double half=.5*step,mid=start+half;
        const auto z=std::polar(1.,mid);
        Complex x{},y{};
        for (std::size_t h=strain.size();h-- > 1;) {
            x=(x+strain[h])*z;
            y=(y+flow[h])*z;
        }
        const auto c=sample(1.+.5*strain.front().real()+x.real(),flow.front().real()+2.*y.real(),mid);
        self(self,a,c,start,half,depth+1);
        self(self,c,b,mid,half,depth+1);
    };
    const auto step=2.*std::numbers::pi/d.size();
    auto left=sample(1.+.5*d.front(),q.front(),0.);
    for (std::size_t i=0;i<d.size();++i) {
        const auto j=(i+1)%d.size();
        auto right=sample(1.+.5*d[j],q[j],j*step);
        bound(bound,left,right,i*step,step,0);
        left=right;
    }
}
} // namespace eon::wave::detail::perturbation
