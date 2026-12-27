#pragma once
#include <eonwave/second_order.hpp>
#include "fft.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace eon::wave::detail::perturbation {
using Spectrum=std::vector<Complex>;
struct Waves {
    Complex forward, backward;
};
struct Edge {
    Waves left, right; // emitted at the ends of each half
    Complex reflection, offset; // b_start = reflection * f_start + offset
    Complex k_start, k_mid, k_end, wall_mid, wall_start, wall_end;
};
struct Products {
    Spectrum kinetic, wall, cross, triple{};
};

// In a Voigt tube (1 + tau*d/dt) acts on sqrt(A). Convert a pressure
// increment into its elastic equivalent before forming products.
inline Complex elastic_part(Complex p,double hz,const HarmonicField& field) {
    if (!field.propagation || field.propagation->wall_time_s==0.) return p;
    return p/Complex{1.,2*std::numbers::pi*hz*field.propagation->wall_time_s};
}

struct Tube {
    const PeriodicSolution& linear;
    const detail::Transform& grid;
    const Station& segment;
    std::size_t i;
    double rho, length, area, speed, stiffness, resistance;
    Spectrum f0, b1;
    ExpansionScale scales{};

    Tube(const PeriodicSolution& base,const detail::Transform& plan,std::span<const Station> tree,
         const LinearModel& model,std::size_t index)
        : linear(base),grid(plan),segment(tree[index]),i(index),rho(model.rho),length(segment.length_m),
          area(segment.vessel.area_m2),speed(segment.vessel.speed_m_s),stiffness(rho*speed*speed),
          resistance(longitudinal_impedance(0.,area,rho,model.viscosity,model.friction,model.profile).real()),
          f0(base.bins.size()),b1(base.bins.size()) {
        for (std::size_t h=1;h<linear.bins.size();++h) {
            const auto& fields=linear.bins[h].fields;
            const auto& [gamma,zc,tau]=*fields[i].propagation;
            b1[h]=.5*(fields[i].p-zc*fields[i].q);
            f0[h]=fields[*segment.parent].p-std::exp(-gamma*length)*b1[h];
        }
    }

    bool voigt() const {
        return linear.bins.size()>1 && linear.bins[1].fields[i].propagation->wall_time_s!=0.;
    }

    // With the elastic part of dP, d=dP_el/(rho c^2), A/A*=(1+d/2)^2. Use both end
    // waves, always propagated in their direction of decay.
    std::pair<Spectrum,Spectrum> modes(double x) const {
        const auto high=linear.bins.size()-1;
        Spectrum d(high+1),q(high+1);
        q[0]=linear.bins[0].fields[i].q;
        d[0]=resistance*q[0]*(.5*length-x)/stiffness;
        for (std::size_t h=1;h<=high;++h) {
            const auto& wave=*linear.bins[h].fields[i].propagation;
            const auto f=std::exp(-wave.gamma*x)*f0[h];
            const auto b=std::exp(-wave.gamma*(length-x))*b1[h];
            d[h]=(f+b)/stiffness;
            q[h]=(f-b)/wave.zc;
        }
        return {std::move(q),std::move(d)};
    }

    std::pair<Series,Series> state(double x,Series* raw=nullptr) const {
        auto [q,d]=modes(x);
        const auto high=linear.bins.size()-1;
        if (voigt()) {
            if (raw) *raw=grid.reconstruct(d);
            for (std::size_t h=1;h<=high;++h)
                d[h]=elastic_part(d[h],linear.bins[h].hz,linear.bins[h].fields[i]);
        }
        return {grid.reconstruct(q),grid.reconstruct(d)};
    }

    Products products(double x) {
        const auto high=linear.bins.size()-1;
        Series raw;
        auto [u,delta]=state(x,&raw);
        Series cross(grid.size);
        for (std::size_t j=0;j<grid.size;++j) {
            const auto ratio=delta[j],v=u[j]/area;
            const double pressure=raw.empty()?ratio:raw[j];
            if (!(ratio>-2 && std::isfinite(ratio) && std::isfinite(v) && std::isfinite(pressure)))
                throw std::domain_error("invalid linear state for square-root expansion at "+segment.id);
            scales.max_pressure_ratio=std::max(scales.max_pressure_ratio,std::abs(pressure));
            scales.max_velocity_ratio=std::max(scales.max_velocity_ratio,std::abs(v)/speed);
            cross[j]=u[j]*ratio;
            u[j]=.5*rho*v*v;
            delta[j]=.25*stiffness*ratio*ratio;
        }
        return {grid.coefficients(u,high),grid.coefficients(delta,high),grid.coefficients(cross,high)};
    }

    void partition() {
        // Each panel spans at most one radian or one attenuation length
        // of the highest mode. Six-point Gauss-Legendre quadrature.
        const auto distance=linear.bins.size()>1?std::abs(linear.bins.back().fields[i].propagation->gamma)*length/2:0.;
        if (!(distance<=1000000.)) throw std::invalid_argument("excessive second-order quadrature at "+segment.id);
        scales.panels_per_half=std::max<std::size_t>(1,static_cast<std::size_t>(std::ceil(distance)));
    }

    // Momentum and mass sources, pressure per metre and flow per metre.
    std::pair<Complex,Complex> source(const Products& a,std::size_t h) const {
        const Complex s{0.,2*std::numbers::pi*linear.bins[h].hz};
        auto fp=(rho/area*s+2*resistance)*a.cross[h];
        if (!a.triple.empty()) fp-=(.75*rho/area*s+2.5*resistance)*a.triple[h];
        const auto k=elastic_part(a.kinetic[h],linear.bins[h].hz,linear.bins[h].fields[i]);
        return {fp,s*(area/stiffness)*(k-a.wall[h])};
    }

    void boundaries(std::vector<Edge>& work,const Products& start,const Products& mid,
                    const Products& end) const {
        for (std::size_t h=0;h<work.size();++h) {
            auto& e=work[h];
            e.k_start=start.kinetic[h];
            e.k_mid=mid.kinetic[h];
            e.k_end=end.kinetic[h];
            e.wall_mid=mid.wall[h];
            e.wall_start=start.wall[h];
            e.wall_end=end.wall[h];
        }
    }

    // Duhamel integral for both characteristics, over the corresponding
    // half only. A zero-frequency pressure increment travels downstream.
    void emit(std::vector<Edge>& work,int half,double x,double weight,const Products& product) const {
        for (std::size_t h=0;h<work.size();++h) {
            auto& w=half?work[h].right:work[h].left;
            const auto [fp,fq]=source(product,h);
            if (!h) {
                w.forward+=weight*fp;
                continue;
            }
            const auto& wave=*linear.bins[h].fields[i].propagation;
            w.forward+=.5*weight*std::exp(-wave.gamma*(length/2-x))*(fp+wave.zc*fq);
            w.backward-=.5*weight*std::exp(-wave.gamma*x)*(fp-wave.zc*fq);
        }
    }

    void integrate(std::vector<Edge>& work) {
        boundaries(work,products(0.),products(length/2),products(length));
        partition();
        constexpr std::array nodes{.23861918608319691,.66120938646626451,.93246951420315203};
        constexpr std::array weights{.46791393457269105,.36076157304813861,.17132449237917035};
        const double dx=length/(2*scales.panels_per_half);
        for (int half=0;half<2;++half)
            for (std::size_t panel=0;panel<scales.panels_per_half;++panel)
                for (std::size_t j=0;j<nodes.size();++j) for (double sign:{-1.,1.}) {
                    const double x=(panel+.5*(1.+sign*nodes[j]))*dx;
                    const double weight=.5*dx*weights[j];
                    const auto product=products(half*length/2+x);
                    emit(work,half,x,weight,product);
                }
    }

    // Incident total-pressure characteristics of the quadratic increment.
    // At DC the two entries are proximal pressure and constant flow.
    void cubic(std::vector<Edge>& work,std::span<const Waves> incoming);
};
} // namespace eon::wave::detail::perturbation
