#include <eonwave/harmonic_balance.hpp>
#include <eonwave/third_order.hpp>
#include "../src/balance_phase.hpp"
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>

using namespace eon::wave;
namespace {
constexpr double pi=std::numbers::pi,rho=1060.,area=1.e-4,c=5.,length=.32;
constexpr double D=rho*c*c,z=rho*c/area,flux=area*c;
const Vessel tube{area,c,"test"};
const std::vector<Station> single{{"root",{},0,tube,{}},{"tube",0,length,tube,z}};

void require(bool ok,const char* message) {
    if (!ok) throw std::runtime_error(message);
}
void near(Complex value,Complex expected,double tol) {
    if (!(std::abs(value-expected)<=tol)) {
        std::cerr<<value<<" vs "<<expected<<" tolerance "<<tol<<'\n';
        throw std::runtime_error("harmonic balance mismatch");
    }
}

void steady(double q) {
    constexpr double mu=.008,pout=1200.;
    const auto sol=solve_harmonic_balance(single,{},Series(8,q),.125,0,{rho,mu,9,pout},
                                          {.tolerance=1.e-12});
    const double drop=22*pi*mu*length*q/(area*area),pL=pout+z*q,p0=pL+drop/2;
    const double k=.5*rho*std::pow(q/area,2),rL=1-drop/(4*D);
    const auto& f=sol.bins.at(0).fields.at(1);
    const auto& peak=sol.trace.front().peak;
    if (q==0.) require(!peak && !sol.verification.peak,"peak at rest");
    else require(peak && peak->station==1 && peak->distance_m>=0. && peak->distance_m<=length &&
                 peak->dominant_h==0 && peak->energy_fraction==1.,"DC peak location");
    near(f.p,pL,1.e-9);
    for (int i=0;i<3;++i) {
        const auto p=i==0?f.start_p:i==1?f.mid_p:f.p;
        const auto a=i==0?f.start_area:i==1?f.mid_area:f.area;
        const double r=1+(p.real()-p0)/(2*D);
        // Integrate the unexpanded steady momentum equation from here
        // to the load, with constant flow and radius ratio r.
        near(2*D/5*(std::pow(r,5)-std::pow(rL,5))-4*k*std::log(r/rL),drop*(1-.5*i),1.e-8);
        near(a,area*r*r,1.e-16);
        if (i!=1) near(i?f.total:f.start_total,p+k/std::pow(r,4),1.e-8);
    }
    near(sol.midpoint_area(0).at(0),f.start_area,1.e-16);
    near(sol.endpoints(1,true).end.flow_m3_s.at(0),q,1.e-17);
    require(sol.budgets.size()==1 && sol.budgets[0].station==1,"steady budget");
    const auto& b=sol.budgets.front();
    near(b.port_drop_w,(f.start_total-f.total)*q,1.e-13);
    near(b.drag_w,b.port_drop_w,1.e-13);
    near(b.wall_w,0.,0.);
    near(b.projection_w,0.,0.);
    near(b.mass_rms_m3_s,0.,0.);
    near(b.momentum_rms_pa,0.,1.e-8);
    const auto& outlet=sol.port_powers.at(1);
    require(!outlet.rcr && outlet.station==1 && sol.port_powers.front().station==0,"resistor ports");
    near(outlet.static_w,z*q*q,1.e-13);
    near(outlet.series_w,z*q*q,1.e-13);
    near(outlet.kinetic_w,k*q/std::pow(rL,4),1.e-13);
    near(outlet.static_ac_w,0.,0.);
    near(outlet.distal_w,0.,0.);
    near(outlet.stored_j,0.,0.);
    near(outlet.load_rms_pa,0.,1.e-9);
    near(sol.port_powers.front().total_w()-outlet.total_w(),b.port_drop_w,1.e-13);
}

void small_signal() {
    // At weak amplitude the leading second and third harmonics agree
    // with the independently truncated perturbation hierarchy.
    constexpr unsigned n=37;
    Series q(n);
    for (unsigned j=0;j<n;++j) q[j]=.005*flux*std::sin(2*pi*j/n);
    const LinearModel model{rho,.004,2,0,.005};
    const auto sol=solve_harmonic_balance(single,{},q,1./n,12,model,{.tolerance=1.e-12});
    const auto cubic=solve_third_order(single,{},q,1./n,12,model);
    for (unsigned h:{1u,2u,3u}) {
        const auto ref=cubic.bins[h].fields[1].q;
        require(std::abs(ref)>1.e-15,"expected nonlinear outlet harmonic");
        near(sol.bins[h].fields[1].q/ref,1.,.001);
    }
    require(std::abs(sol.bins[4].fields[1].q)>1.e-16,"missing higher-order harmonic");
    const auto one=solve_harmonic_balance(single,{},q,1./n,1,model,
                                         {.tolerance=1.e-12,.probe_tail=true});
    require(sol.tail.empty() && one.bins.size()==2 && one.tail.size()==1,"tail band size");
    near(one.tail[0].hz,2.,1.e-14);
    near(one.tail[0].fields[0].q,0.,0.);
    // One update from the first harmonic captures the leading quadratic
    // response, without adding any forcing at the inlet.
    near(one.tail[0].fields[1].q/sol.bins[2].fields[1].q,1.,.001);
    try {
        (void)solve_harmonic_balance(single,{},q,1./n,0,model,{.probe_tail=true});
    } catch (const std::invalid_argument&) {return;}
    throw std::runtime_error("accepted a tail request with zero bandwidth");
}

void continuous_phase() {
    // The maximum is halfway across the last grid interval. With a 1.01
    // amplitude the 16 sampled values all suggest subcritical flow.
    constexpr unsigned count=16;
    const double shift=pi/count;
    auto run=[&](double amplitude,double dip) {
        const Complex phase=std::polar(1.,shift);
        const std::vector<Complex> d{0.,-dip*phase},q{0.,.5*amplitude*phase};
        Series radius_change(count),flow(count);
        for (unsigned j=0;j<count;++j) {
            const double v=std::cos(2*pi*j/count+shift);
            radius_change[j]=-2.*dip*v;
            flow[j]=amplitude*v;
            require(std::abs(flow[j])<std::pow(1.-dip*v,2.5),"unsafe phase sample in fixture");
        }
        BalanceBudget b;
        detail::perturbation::check_phases(b,"test",.125,d,q,radius_change,flow);
        return b;
    };
    const auto close=run(.999999,0.);
    require(close.phase_bisections>0 && close.speed_upper>=.999999 && close.speed_upper<1.,
            "expected a resolved near-critical crest");
    const auto varying=run(.48,.2);
    require(varying.radius_lower<=.8 && varying.speed_upper>=.48/std::pow(.8,2.5)
            && varying.speed_upper<1.,"invalid varying-radius envelope");
    for (bool collapse:{false,true}) {
        try {
            if (collapse) (void)run(0.,1.01);
            else (void)run(1.01,0.);
        } catch (const std::domain_error& err) {
            const std::string reason=err.what();
            require(reason.find("test x=0.125 m, phase ")!=std::string::npos,
                    "missing between-sample location");
            continue;
        }
        throw std::runtime_error("missed an unsafe phase between samples");
    }
    try {
        (void)solve_harmonic_balance(single,{},Series(31,1.01*flux),.01,4);
    } catch (const std::domain_error& e) {
        const std::string what=e.what();
        require(what.find("at tube x=")!=std::string::npos && what.find("phase ")!=std::string::npos,
                "missing critical-flow location");
        return;
    }
    throw std::runtime_error("accepted supercritical inlet");
}

void pressure_offset() {
    // Deliberately large gauge offset to expose cancellation when the DC
    // pressure gradient is reconstructed by subtracting absolute pressures.
    Series drive(50);
    for (unsigned j=0;j<drive.size();++j)
        drive[j]=.2*area*(1+std::sin(2*pi*j/drive.size()));
    auto solve=[&](double offset) {
        return solve_harmonic_balance(single,{},drive,.02,12,{rho,.004,9,offset,.003},
                                      {.tolerance=1.e-12});
    };
    const auto a=solve(0.),b=solve(1.e15);
    for (std::size_t i=0;i<2;++i) {
        const auto& x=a.port_powers.at(i);
        const auto& y=b.port_powers.at(i);
        near(x.total_w(),y.total_w(),1.e-14);
        near(x.load_rms_pa,y.load_rms_pa,1.e-11);
        near(x.kinetic_w,y.kinetic_w,1.e-14);
    }
    for (std::size_t h=0;h<a.bins.size();++h) {
        const auto& x=a.bins[h].fields[1];
        const auto& y=b.bins[h].fields[1];
        near(x.start_area,y.start_area,1.e-18);
        near(x.mid_area,y.mid_area,1.e-18);
        near(x.area,y.area,1.e-18);
        near(x.q,y.q,1.e-17);
        if (h) near(x.start_p,y.start_p,1.e-9);
        else near(y.start_p-x.start_p,1.e15,.3);
    }
}

void phase_invariance() {
    // Shift by a fraction of both the input and product-grid steps.
    // Powers stay fixed. All complex modes rotate, including the trial
    // band past the input Nyquist limit. The response uses a Voigt wall.
    constexpr unsigned n=47;
    constexpr double phi=.137;
    const LinearModel model{rho,.004,2,3200.,.004};
    auto run=[&](double angle) {
        Series q(n);
        for (unsigned j=0;j<n;++j) {
            const double t=2.*pi*j/n+angle;
            q[j]=flux*(.06+.09*std::cos(t)+.04*std::sin(5*t-.21));
        }
        return solve_harmonic_balance(single,{},q,.74/n,15,model,
                                      {.tolerance=1.e-12,.shift=.07,.probe_tail=true});
    };
    const auto a=run(0.),b=run(phi);
    auto compare=[](const SecondOrderField& x,const SecondOrderField& y,Complex rot) {
        near(x.start_p*rot,y.start_p,2.e-8);
        near(x.mid_q*rot,y.mid_q,2.e-16);
        near(x.area*rot,y.area,1.e-16);
        near(x.total*rot,y.total,2.e-8);
    };
    for (std::size_t h=0;h<a.bins.size();++h)
        compare(a.bins[h].fields[1],b.bins[h].fields[1],std::polar(1.,h*phi));
    for (std::size_t j=0;j<a.tail.size();++j)
        compare(a.tail[j].fields[1],b.tail[j].fields[1],std::polar(1.,(a.bins.size()+j)*phi));
    for (auto term:{&BalanceBudget::drag_w,&BalanceBudget::wall_w,
                   &BalanceBudget::port_drop_w,&BalanceBudget::projection_w})
        near(a.budgets.at(0).*term,b.budgets.at(0).*term,1.e-12);
}

void junction() {
    const std::vector<Station> tree{{"root",{},0,tube,{}},{"trunk",0,.12,tube,{}},
        {"a",1,.17,{.5*area,5.4,"test"},{}},{"b",1,.11,{.8*area,4.7,"test"},1.7*z}};
    const std::vector<RCR> loads{{"a",.8*z,3.5*z,1.e-9}};
    LinearModel model{rho,.004,2,450.,.005};
    model.wall_overrides_s={{"a",0.},{"b",.009}};
    Series q(43);
    for (unsigned j=0;j<q.size();++j)
        q[j]=1.4e-5*(1+.9*std::cos(2*pi*j/q.size())+.5*std::sin(6*pi*j/q.size()));
    const auto run=[&](BalanceSettings settings) {
        return solve_harmonic_balance(tree,loads,q,1./q.size(),12,model,settings);
    };
    const auto sol=run({}),fine=run({.history=0,.refinement=2,.oversampling=2});
    const auto shifted=run({.tolerance=1.e-11,.shift=.09,.probe_tail=true});
    near(sol.trace.front().relative_residual,shifted.trace.front().relative_residual,1.e-14);
    const auto& first=sol.trace.front().peak.value();
    const auto& second=shifted.trace.front().peak.value();
    require(first.station==second.station && first.distance_m==second.distance_m &&
            first.flow==second.flow && first.dominant_h==second.dominant_h &&
            first.energy_fraction==second.energy_fraction,"reported preconditioned residual");
    require(shifted.verification.relative_residual<=1.e-11 && shifted.budgets.size()==3,
            "unverified preconditioned solution");
    for (const auto& b:shifted.budgets) {
        require(b.drag_w>0. && (b.station==2?b.wall_w==0.:b.wall_w>0.),"wall overrides");
        near(b.residual_w(),0.,1.e-12);
        near(b.mass_rms_m3_s,0.,1.e-15);
        near(b.momentum_rms_pa,0.,1.e-7);
    }
    const auto& ports=shifted.port_powers;
    require(ports.size()==3 && !ports[0].station && ports[1].station==2 && ports[1].rcr
            && ports[2].station==3 && !ports[2].rcr,"mixed terminal order");
    double drop=0.;
    for (const auto& b:shifted.budgets) drop+=b.port_drop_w;
    near(ports[0].total_w()-ports[1].total_w()-ports[2].total_w(),drop,1.e-12);
    near(ports[0].mean_flow_m3_s,ports[1].mean_flow_m3_s+ports[2].mean_flow_m3_s,1.e-17);
    for (const auto& p:ports) {
        double mean=0.,power=0.,cap=0.;
        const auto& load=loads.front();
        for (std::size_t h=0;h<shifted.bins.size();++h) {
            const auto& f=shifted.bins[h].fields[p.station];
            const auto v=f.p-(h?0.:model.outflow_pa);
            power+=(h?2.:1.)*(v*std::conj(f.q)).real();
            if (!h) mean=(v*f.q).real();
            if (p.rcr) cap+=(h?1.:.5)*load.compliance*std::norm(v-load.proximal*f.q);
        }
        near(p.static_w,power,1.e-12);
        near(p.static_ac_w,power-mean,1.e-12);
        near(p.stored_j,cap,1.e-12);
        if (p.station) {
            near(p.load_rms_pa,0.,1.e-8);
            near(p.series_w+p.distal_w,power,1.e-12);
        }
        if (p.rcr) near(p.distal_w,2*cap/(load.compliance*load.distal),1.e-12);
    }
    // The trial band can extend past the Nyquist limit of the inflow.
    // A trial is evaluated on the larger internal product grid only.
    require(shifted.tail.size()==12 && shifted.tail.back().hz>21.5,"tail clipped to inlet grid");
    for (const auto& bin:shifted.tail) {
        const auto& f=bin.fields;
        near(f[0].q,0.,0.);
        near(f[1].q,f[2].start_q+f[3].start_q,1.e-17);
        near(f[1].total,f[2].start_total,1.e-9);
        near(f[1].total,f[3].start_total,1.e-9);
        near(f[2].p,loads.front().impedance(bin.hz)*f[2].q,1.e-9);
        near(f[3].p,1.7*z*f[3].q,1.e-9);
    }
    require(sol.trace.size()>1 && sol.trace.back().relative_residual<=1.e-9 &&
            sol.verification.relative_residual<=1.e-9 && sol.verification.min_radius_ratio>0 &&
            sol.verification.max_speed_ratio<1,"unverified fixed point");
    require(fine.panels==2*sol.panels && fine.product_samples==2*sol.product_samples,"refinement");
    for (std::size_t h=0;h<sol.bins.size();++h) {
        const auto& f=sol.bins[h].fields;
        const double offset=h?0.:model.outflow_pa;
        near(f[1].start_q,f[0].q,1.e-17);
        near(f[1].q,f[2].start_q+f[3].start_q,1.e-17);
        near(f[1].total,f[2].start_total,1.e-9);
        near(f[1].total,f[3].start_total,1.e-9);
        near(f[2].p,offset+loads.front().impedance(sol.bins[h].hz)*f[2].q,1.e-9);
        near(f[3].p,offset+1.7*z*f[3].q,1.e-9);
        for (std::size_t i=1;i<tree.size();++i) {
            const auto& b=fine.bins[h].fields[i];
            near(f[i].mid_p,b.mid_p,1.e-5);
            near(f[i].mid_q,b.mid_q,1.e-13);
            near(f[i].mid_area,b.mid_area,1.e-13);
            const auto& cfield=shifted.bins[h].fields[i];
            near(f[i].mid_p,cfield.mid_p,1.e-5);
            near(f[i].mid_q,cfield.mid_q,1.e-13);
            near(f[i].mid_area,cfield.mid_area,1.e-13);
        }
    }
    const auto inlet=sol.signals(0).second;
    for (std::size_t j=0;j<q.size();++j) near(inlet.at(j),q[j],1.e-17);
    try { (void)run({.iterations=1}); }
    catch (const std::runtime_error&) { return; }
    throw std::runtime_error("accepted unconverged solution");
}
} // namespace

int main() {
    steady(0.);
    steady(5.e-5);
    steady(-3.e-5);
    small_signal();
    continuous_phase();
    pressure_offset();
    phase_invariance();
    junction();
}
