#pragma once
#include "csv.hpp"
#include <eonwave/harmonic_balance.hpp>
#include <set>

namespace eon::wave::csv {
struct BalanceOptions {
    BalanceSettings settings;
    std::set<std::string> supplied;
    bool requested=false;

    void set(const std::string& arg,const char* value) {
        if (!supplied.insert(arg).second) throw std::invalid_argument("duplicate "+arg);
        if (arg=="--balance-tail") settings.probe_tail=true;
        else if (arg=="--balance-tol") settings.tolerance=number(value);
        else if (arg=="--balance-iterations") settings.iterations=number<unsigned>(value);
        else if (arg=="--balance-history") settings.history=number<unsigned>(value);
        else if (arg=="--balance-refine") settings.refinement=number<unsigned>(value);
        else if (arg=="--balance-oversample") settings.oversampling=number<unsigned>(value);
        else if (arg=="--balance-doublings") settings.max_doublings=number<unsigned>(value);
        else if (arg=="--balance-shift") settings.shift=number(value);
        else if (arg=="--balance-memory-mib") settings.max_workspace_mib=number<std::size_t>(value);
        else throw std::invalid_argument("unknown option "+arg);
    }

    void check() const {
        if (!requested && !supplied.empty())
            throw std::invalid_argument("balance settings require --harmonic-balance");
    }

    void describe(std::ostream& report,const BalanceSolution& sol,bool ends) const {
        const auto bins=sol.bins.size()-1;
        report<<"\nbalance.csv and balance_harmonics.csv give the nonlinear harmonic balance solution. "
                "The square-root wall uses the linear DC midpoint as its reference. "
                "Junctions conserve flow and total pressure. Loads act on static pressure. "
                "The controls, propagation coefficients, startup and parameters remain linear.\n\n"
                "balance_trace.csv records "<<sol.trace.size()<<" iterations (limit "<<settings.iterations
              <<", history "<<settings.history<<", refinement "<<settings.refinement<<", oversampling "
              <<settings.oversampling<<", allowed grid doublings "<<settings.max_doublings
              <<", residual preconditioner shift "<<settings.shift
              <<"). Estimated solver workspace "<<sol.workspace_mib
              <<" MiB. Relative residual at the returned state on "
              <<2*sol.product_samples<<" product samples is "<<sol.verification.relative_residual
              <<" (tolerance "<<settings.tolerance<<"). This verifies the fixed point only. "
                "Check spatial refinement and harmonic truncation separately. Trace extrema are sampled.\n\n"
                "balance_budget.csv checks all vessels on the doubled grid. The inlet minus outlet "
                "mean total-pressure power equals drag and wall losses plus the signed projection "
                "term and residual. Mass and momentum columns are RMS defects of the integrated "
                "equations within the retained band. The radius lower bound and speed-ratio upper bound "
                "cover continuous phase of the retained state at the spatial nodes, assuming exact arithmetic.\n";
        report<<"\nbalance_ports.csv gives downstream power at the inlet and all terminals. "
                "Static pressure uses the common outflow pressure as zero. Static AC work is included in "
                "static power. Series and distal resistance losses exclude kinetic power. "
                "Stored energy is the cycle mean for the RCR capacitor in joules.\n";
        if (ends) report<<"\nbalance_ends.csv includes static and total pressure at both ends.\n";
        if (!sol.tail.empty())
            report<<"\nbalance_tail.csv compares retained midpoint AC RMS with one unshifted update at harmonics "
                  <<bins+1<<" through "<<2*bins<<". The forcing is frozen at the returned state with zero "
                    "additional inlet flow. balance_tail_harmonics.csv gives those trial coefficients "
                    "for selected sites. Repeat with a wider response band at fixed drive to measure "
                    "the change. The trial does not bound errors or update the waveform.\n";
    }
};

inline void balance_diagnostics(const std::filesystem::path& dir,const BalanceSolution& sol,const std::vector<Station>& tree) {
    auto out=output(dir/"balance_trace.csv");
    out<<"stage,iteration,product_samples,panels,relative_residual,min_radius_ratio,max_speed_ratio,doubled_residual,"
         "peak_id,peak_x_m,peak_field,dominant_h,energy_fraction\n";
    auto row=[&](const char* stage,std::size_t j,const BalanceStep& s) {
        out<<stage<<','<<j<<','<<s.product_samples<<','<<sol.panels<<','<<s.relative_residual<<','
           <<s.min_radius_ratio<<','<<s.max_speed_ratio<<',';
        if (s.doubled_residual) out<<*s.doubled_residual;
        if (s.peak) {
            const auto& p=*s.peak;
            out<<','<<tree[p.station].id<<','<<p.distance_m<<','<<(p.flow?"q":"d")
               <<','<<p.dominant_h<<','<<p.energy_fraction;
        } else out<<",,,,,";
        out<<'\n';
    };
    for (std::size_t i=0;i<sol.trace.size();++i)
        row("iterate",i+1,sol.trace[i]);
    row("verify",sol.trace.size(),sol.verification);
    out.close();
    auto budget=output(dir/"balance_budget.csv");
    budget<<"id,port_drop_w,drag_w,wall_w,projection_w,residual_w,mass_rms_m3_s,momentum_rms_pa,"
            "radius_lower,speed_upper,phase_bisections\n";
    for (const auto& b:sol.budgets)
        budget<<tree[b.station].id<<','<<b.port_drop_w<<','<<b.drag_w<<','<<b.wall_w<<','
              <<b.projection_w<<','<<b.residual_w()<<','<<b.mass_rms_m3_s<<','<<b.momentum_rms_pa<<','
              <<b.radius_lower<<','<<b.speed_upper<<','<<b.phase_bisections<<'\n';
    budget.close();
    auto ports=output(dir/"balance_ports.csv");
    ports<<"id,kind,mean_flow_m3_s,static_w,static_ac_w,kinetic_w,total_w,series_w,distal_w,stored_j,"
           "load_rms_pa,load_residual_w\n";
    for (const auto& p:sol.port_powers) {
        ports<<tree[p.station].id<<','<<(!p.station?"inlet":p.rcr?"rcr":"resistor")<<','
             <<p.mean_flow_m3_s<<','<<p.static_w<<','<<p.static_ac_w<<','<<p.kinetic_w<<','<<p.total_w();
        if (p.station)
            ports<<','<<p.series_w<<','<<p.distal_w<<','<<p.stored_j<<','<<p.load_rms_pa
                 <<','<<p.static_w-p.series_w-p.distal_w;
        else ports<<",,,,,";
        ports<<'\n';
    }
    ports.close();
    if (sol.tail.empty()) return;
    auto tail=output(dir/"balance_tail.csv");
    tail<<"id,first_h,last_h,p_mid_ac_rms_pa,p_tail_rms_pa,p_peak_h,"
          "q_mid_ac_rms_m3_s,q_tail_rms_m3_s,q_peak_h,area_mid_ac_rms_m2,area_tail_rms_m2,area_peak_h\n";
    for (std::size_t i=0;i<tree.size();++i) {
        tail<<tree[i].id<<','<<sol.bins.size()<<','<<sol.bins.size()+sol.tail.size()-1;
        for (auto field:{&SecondOrderField::mid_p,&SecondOrderField::mid_q,&SecondOrderField::mid_area}) {
            double ac=0.,omitted=0.,peak=0.;
            std::size_t mode=0;
            for (std::size_t h=1;h<sol.bins.size();++h)
                ac=std::hypot(ac,std::abs(sol.bins[h].fields[i].*field));
            for (std::size_t j=0;j<sol.tail.size();++j) {
                const auto v=std::abs(sol.tail[j].fields[i].*field);
                omitted=std::hypot(omitted,v);
                if (v>peak) {peak=v; mode=sol.bins.size()+j;}
            }
            tail<<','<<std::sqrt(2.)*ac<<','<<std::sqrt(2.)*omitted<<',';
            if (mode) tail<<mode;
        }
        tail<<'\n';
    }
    tail.close();
}
} // namespace eon::wave::csv
