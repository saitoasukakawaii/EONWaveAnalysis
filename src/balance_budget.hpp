#pragma once
#include <eonwave/harmonic_balance.hpp>
#include "perturbation.hpp"
#include "gauss6.hpp"
#include "balance_phase.hpp"

namespace eon::wave::detail::perturbation {
inline double balance_position(std::size_t panels,double dx,std::size_t point) {
    if (point<6*panels) return (point/6+gauss6::x[point%6])*dx;
    return .5*(point-6*panels)*panels*dx;
}

// Work at an external port, on the same doubled grid as the local balance.
// The linear DC midpoint pressure relative to the outlet is recoverable
// from impedances, avoiding subtraction of absolute pressures. Q is
// band limited, so only the retained modes of kinetic pressure enter.
inline BalancePort port_power(const Tube& t,bool inlet,const RCR* load,
                              std::span<const Complex> strain,std::span<const Complex> flow,
                              std::span<const Complex> kinetic) {
    BalancePort result{inlet?0:t.i};
    const auto& dc=t.linear.bins.front();
    const double half=t.resistance*t.length*.5,base_q=dc.fields[t.i].q.real();
    const double rp=load?load->proximal:t.segment.load.value_or(0.);
    const double rd=load?load->distal:0.,cap=load?load->compliance:0.;
    const double reference=inlet?dc.inlet_z.real()*dc.fields[0].q.real()-half*base_q:
                           (rp+rd+half)*base_q;
    const double tau=t.voigt()?t.linear.bins[1].fields[t.i].propagation->wall_time_s:0.;
    result.rcr=load!=nullptr;
    for (std::size_t h=0;h<strain.size();++h) {
        const Complex s{0.,2.*std::numbers::pi*t.linear.bins[h].hz};
        const auto q=(t.area*t.speed)*flow[h];
        const auto p=t.stiffness*(1.+tau*s)*strain[h]+(h?0.:reference);
        const double weight=h?2.:1.;
        const auto work=weight*(std::conj(q)*p).real();
        result.static_w+=work;
        if (h) result.static_ac_w+=work;
        else result.mean_flow_m3_s=q.real();
        result.kinetic_w+=weight*(std::conj(q)*kinetic[h]).real();
        if (inlet) continue;
        // Capacitor and distal resistor see the same pressure. Recover
        // resistor flow independently of the static pressure solution.
        const auto qd=q/(1.+s*rd*cap),pc=rd*qd;
        result.series_w+=weight*rp*std::norm(q);
        result.distal_w+=weight*rd*std::norm(qd);
        result.stored_j+=.5*weight*cap*std::norm(pc);
        result.load_rms_pa=std::hypot(result.load_rms_pa,std::sqrt(weight)*std::abs(p-rp*q-pc));
    }
    if (!std::isfinite(result.total_w()) || !std::isfinite(result.static_ac_w)
        || !std::isfinite(result.series_w+result.distal_w) || !std::isfinite(result.stored_j)
        || !std::isfinite(result.load_rms_pa))
        throw std::overflow_error("nonfinite harmonic balance port at "+t.segment.id);
    return result;
}

// Integrate the original conservation laws directly on the doubled grid.
// No characteristic amplitudes, forcing terms or iteration residuals are
// used here. The state is ordered as six Gauss points per panel, then
// the inlet, midpoint and outlet, each with strain followed by scaled Q.
inline BalanceBudget budget(const Tube& t,std::size_t panels,std::span<const Complex> state,
                            const RCR* load,std::vector<BalancePort>& ports) {
    const auto& grid=t.grid;
    const auto n=t.linear.bins.size(),high=n-1;
    const auto tau=t.voigt()?t.linear.bins[1].fields[t.i].propagation->wall_time_s:0.;
    const double flux=t.area*t.speed;
    const double omega=2*std::numbers::pi/(t.linear.dt*t.linear.samples);
    const auto rate=[&](std::size_t h) {return Complex{0.,omega*h};};
    BalanceBudget result{t.i};
    Series storage(grid.size),inertia(grid.size),drag(grid.size);
    Spectrum derivative(n),pressure(n),flow(n);
    for (std::size_t j=0;j<6*panels+3;++j) {
        const auto strain=state.subspan(2*j*n,n);
        const auto q=state.subspan((2*j+1)*n,n);
        auto d=grid.reconstruct(strain),u=grid.reconstruct(q);
        check_phases(result,t.segment.id,balance_position(panels,t.length/panels,j),strain,q,d,u);
        for (std::size_t k=0;k<grid.size;++k) {
            const auto radius=1+.5*d[k];
            u[k]*=t.speed/(radius*radius);
        }
        if (j>=6*panels) {
            if (j==6*panels+1) continue;
            const double sign=j==6*panels?1.:-1.;
            for (auto& v:u) v*=.5*t.rho*v;
            const auto kinetic=grid.coefficients(u,high);
            if (sign>0 && t.segment.parent==0)
                ports.push_back(port_power(t,true,nullptr,strain,q,kinetic));
            if (sign<0 && (load || t.segment.load))
                ports.push_back(port_power(t,false,load,strain,q,kinetic));
            for (std::size_t h=0;h<n;++h) {
                // Subtract a common P* before computing fluxes. DC flow is
                // constant and the difference does not depend on that gauge.
                const auto total=t.stiffness*(1.+tau*rate(h))*strain[h]+kinetic[h];
                // Difference first so equal endpoint flows cancel exactly
                // even if the compiler contracts a multiply and an addition.
                flow[h]+=sign*q[h];
                pressure[h]+=sign*total;
                result.port_drop_w+=sign*(h?2.:1.)*flux*(std::conj(q[h])*total).real();
            }
            continue;
        }
        const double dx=t.length/panels*gauss6::weight[j%6];
        if (tau) for (std::size_t h=0;h<n;++h) derivative[h]=rate(h)*strain[h];
        const auto dt=tau?grid.reconstruct(derivative):Series{};
        double wall=0.,viscous=0.;
        for (std::size_t k=0;k<grid.size;++k) {
            const auto radius=1+.5*d[k];
            const auto au=t.area*u[k];
            // Remove A* before transforming the time-derivative term.
            storage[k]+=dx*t.area*d[k]*(1+.25*d[k]);
            inertia[k]+=dx*t.rho*u[k];
            drag[k]+=dx*t.resistance*au/(radius*radius);
            viscous+=t.resistance*au*au;
            if (tau) wall+=t.stiffness*t.area*tau*radius*dt[k]*dt[k];
            d[k]*=.25*t.area*d[k];
            u[k]*=.5*t.rho*u[k];
        }
        result.wall_w+=dx*wall/grid.size;
        result.drag_w+=dx*viscous/grid.size;
        // At finite H the retained continuity equation has no dA/dt
        // above H. Only the quadratic part of A can extend through 2H.
        if (high) {
            const auto a=grid.coefficients(d,2*high),k=grid.coefficients(u,2*high);
            for (std::size_t h=n;h<=2*high;++h)
                result.projection_w-=2*dx*(std::conj(k[h])*rate(h)*a[h]).real();
        }
    }
    const auto a=grid.coefficients(storage,high),m=grid.coefficients(inertia,high),
               f=grid.coefficients(drag,high);
    for (std::size_t h=0;h<n;++h) {
        const double weight=h?std::sqrt(2.):1.;
        result.mass_rms_m3_s=std::hypot(result.mass_rms_m3_s,weight*std::abs(flux*flow[h]-rate(h)*a[h]));
        result.momentum_rms_pa=std::hypot(result.momentum_rms_pa,
                                          weight*std::abs(pressure[h]-rate(h)*m[h]-f[h]));
    }
    if (!std::isfinite(result.mass_rms_m3_s) || !std::isfinite(result.momentum_rms_pa)
        || !std::isfinite(result.residual_w()))
        throw std::overflow_error("nonfinite harmonic balance budget at "+t.segment.id);
    return result;
}
} // namespace eon::wave::detail::perturbation
