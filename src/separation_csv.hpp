#pragma once
#include "arterial_csv.hpp"
#include <eonwave/separation.hpp>
#include <algorithm>

namespace eon::wave::tables {
inline void separated(const std::filesystem::path& dir,const LinearModel& model,
                      const std::vector<Station>& tree,const auto& beats,const Series& t,
                      std::ostream& report) {
    auto sites=csv::output(dir/"ac_sites.csv");
    auto signals=csv::output(dir/"ac_waves.csv");
    auto modes=csv::output(dir/"ac_modes.csv");
    sites<<"id,mu_pa_s,profile,wall_time_s,harmonics,mean_pa,mean_m3_s,pf_rms_pa,pb_rms_pa,"
           "fixed_pf_rms_pa,fixed_pb_rms_pa,p_residual_rms_pa,q_residual_rms_m3_s,"
           "forward_w,backward_w,interaction_w,net_w,omitted_w,parseval_error_w,"
           "min_pf_rms_pa,max_pf_rms_pa,min_pb_rms_pa,max_pb_rms_pa,clock_gap_fraction\n";
    signals<<"id,t,pf_pa,pb_pa,qf_m3_s,qb_m3_s\n";
    modes<<"id,h,hz,zc_re,zc_im,alpha_np_m,beta_rad_m,pf_re,pf_im,pb_re,pb_im,qf_re,qf_im,qb_re,qb_im,"
           "forward_w,backward_w,interaction_w,net_w,forward_floor_pa,reflection_re,reflection_im,"
           "reflection_abs,min_reflection,max_reflection\n";
    report<<"\n## Frequency-dependent wave separation\n\n"
            "The following comparison uses the same positive harmonics for both models. "
            "The new directional traces have zero mean. The mean, Nyquist bin and omitted frequencies "
            "are excluded from the separation. The power values use pressure times flow, averaged over "
            "the retained band. A complex impedance can produce a nonzero interaction term. "
            "A pressure ratio alone does not establish the fraction of power returned. "
            "Harmonic ratios use individual timing ranges. A blank range indicates missing timing "
            "information or an unresolved forward wave for some allowed shift. "
            "Site RMS bounds use one common pressure/flow shift. The gap limits the uncertainty "
            "of each squared endpoint as a fraction of total directional mean square.\n\n"
            "| Site | Fixed backward RMS (Pa) | Model backward RMS (Pa) | AC work rate (W) | Interaction (W) |\n"
            "|---|---:|---:|---:|---:|\n";
    auto work=[](std::ostream& out,const WaveWork& w) {
        out<<','<<w.forward_w<<','<<w.backward_w<<','<<w.interaction_w<<','<<w.net_w;
    };
    for (std::size_t i=0;i<tree.size();++i) {
        if (!beats[i].separation) continue;
        const auto& x=*beats[i].separation;
        const auto& id=tree[i].id;
        report<<"| `"<<id<<"` | "<<x.fixed_pb_rms_pa<<" | "<<x.pb_rms_pa<<" | "<<x.work.net_w
              <<" | "<<x.work.interaction_w<<" |\n";
        sites<<id<<','<<model.viscosity<<',';
        csv::write_profile(sites,model)<<','<<x.modes.front().propagation.wall_time_s<<','<<x.modes.size()
            <<','<<x.mean_pa<<','<<x.mean_m3_s<<','<<x.pf_rms_pa<<','<<x.pb_rms_pa
            <<','<<x.fixed_pf_rms_pa<<','<<x.fixed_pb_rms_pa
            <<','<<x.pressure_residual_rms_pa<<','<<x.flow_residual_rms_m3_s;
        work(sites,x.work);
        sites<<','<<x.omitted_w<<','<<x.parseval_error_w<<',';
        if (x.clock) {
            const auto& c=*x.clock;
            sites<<c.min_pf_rms_pa<<','<<c.max_pf_rms_pa<<','<<c.min_pb_rms_pa<<','<<c.max_pb_rms_pa
                 <<','<<c.gap_fraction;
        } else sites<<",,,,";
        sites<<'\n';
        for (std::size_t j=0;j<t.size();++j)
            signals<<id<<','<<t[j]<<','<<x.pf[j]<<','<<x.pb[j]<<','<<x.qf[j]<<','<<x.qb[j]<<'\n';
        for (std::size_t j=0;j<x.modes.size();++j) {
            const auto& a=x.modes[j];
            modes<<id<<','<<j+1<<','<<a.hz;
            for (auto v:{a.propagation.zc,a.propagation.gamma,a.pf,a.pb,a.qf,a.qb})
                modes<<','<<v.real()<<','<<v.imag();
            work(modes,a.work);
            modes<<','<<a.forward_floor_pa<<',';
            if (a.reflection)
                modes<<a.reflection->real()<<','<<a.reflection->imag()<<','<<std::abs(*a.reflection);
            else modes<<",,";
            modes<<',';
            if (a.min_reflection) modes<<*a.min_reflection<<','<<*a.max_reflection;
            else modes<<',';
            modes<<'\n';
        }
    }
    signals.close();
    sites.close();
    modes.close();
    report<<"\n[Sites](ac_sites.csv) | [Harmonics](ac_modes.csv) | [Directional waves](ac_waves.csv)\n";
}

inline void ac_loads(const std::filesystem::path& dir,const std::vector<Station>& tree,
                     const auto& beats,std::ostream& report) {
    auto out=csv::output(dir/"ac_loads.csv");
    out<<"id,h,hz,distance_m,round_trip_magnitude,scaled_forward_pa,forward_floor_pa,"
         "scaled_flow_pa,flow_floor_pa,reflection_re,reflection_im,impedance_re,impedance_im,"
         "reference_reflection_re,reference_reflection_im,min_reflection,max_reflection,"
         "min_resistance,max_resistance,min_reactance,max_reactance\n";
    for (std::size_t i=0;i<tree.size();++i) {
        auto& loads=beats[i].ac_loads;
        for (std::size_t j=0;j<loads.size();++j) {
            const auto& x=loads[j];
            out<<tree[i].id<<','<<j+1<<','<<x.hz<<','<<x.distance_m<<','<<x.round_trip_magnitude
               <<','<<x.scaled_forward_pa<<','<<x.forward_floor_pa<<','<<x.scaled_flow_pa<<','<<x.flow_floor_pa;
            for (const auto& v:{x.reflection,x.impedance,x.reference_reflection}) {
                if (v) out<<','<<v->real()<<','<<v->imag();
                else out<<",,";
            }
            for (auto v:{x.min_reflection,x.max_reflection,x.min_resistance,x.max_resistance,
                         x.min_reactance,x.max_reactance}) {
                out<<',';
                if (v) out<<*v;
            }
            out<<'\n';
        }
    }
    out.close();
    report<<"\n[Downstream loads](ac_loads.csv) assume a uniform, unbranched section of the stated length. "
            "Impedance is in Pa s/m³. The first reflection uses local complex Zc. The reference reflection "
            "uses real rho c/A. Blank quantities include unresolved waves and near-zero denominators. "
            "The ranges cover relative timing only and assume exact geometry and material parameters.\n";
}
} // namespace eon::wave::tables
