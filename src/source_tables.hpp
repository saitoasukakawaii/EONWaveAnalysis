#pragma once
#include "csv.hpp"
#include <eonwave/alastruey.hpp>

namespace eon::wave::tables {
inline void storage(const std::filesystem::path& dir,const ElasticReservoir& model,double dt,
                    const Series* stopped,std::ostream& report) {
    const auto& law=model.law;
    const auto& fixed=model.fixed;
    const auto& elastic=model.variable;
    auto file=csv::output(dir/"storage.csv");
    file<<"t,reservoir_pa,fixed_reservoir_pa,compliance_m3_pa,history_pa,fixed_history_pa,"
          "history_compliance_m3_pa,arrest_pa\n";
    double e2=0,f2=0;
    for (std::size_t k=0;k<elastic.history.continuation_pa.size();++k) {
        file<<dt*k<<',';
        if (k<elastic.reservoir_pa.size()) {
            const auto p=elastic.reservoir_pa[k];
            file<<p<<','<<fixed.reservoir_pa[k]<<','<<law.compliance(p);
        } else file<<",,";
        const auto h=elastic.history.continuation_pa[k],g=fixed.history.continuation_pa[k];
        file<<','<<h<<','<<g<<','<<law.compliance(h)<<',';
        if (stopped) {
            const auto ref=stopped->at(k);
            file<<ref;
            e2+=(h-ref)*(h-ref);
            f2+=(g-ref)*(g-ref);
        }
        file<<'\n';
    }
    file.close();
    report<<"\n### Pressure-dependent arterial storage\n\n"
          <<"The shared reservoir pressure drives the square-root wall law. Reference pressure "
          <<law.reference_pa<<" Pa, total reference compliance "<<law.reference_compliance
          <<" m³/Pa, slope "<<law.slope<<" m³/Pa². Terminal capacitances stay fixed. "
          <<"storage.csv compares the selected pressure-dependent solution to constant compliance. "
          <<"All W2 and history columns in the main analysis use the pressure-dependent solution. "
          <<"The exponential comparison uses the reference time constant. ";
    if (stopped) report<<"Two-beat pressure RMSE is "<<std::sqrt(e2/stopped->size())
                       <<" Pa with variable compliance and "<<std::sqrt(f2/stopped->size())
                       <<" Pa with fixed compliance.";
    report<<"\n";
}

inline void sources(const std::filesystem::path& dir,std::span<const Station> tree,
                    const std::vector<std::optional<Analysis>>& full,
                    const std::vector<std::optional<Combined>>& data,double pout,std::ostream& report) {
    auto waves=csv::output(dir/"source_waves.csv"),summary=csv::output(dir/"source_summary.csv");
    waves<<"id,phase_s,p_pa,q_m3_s";
    for (auto name:source_names) waves<<','<<name<<"_pa,"<<name<<"_q_m3_s";
    waves<<'\n';
    summary<<"id,source,mean_pa,mean_q_m3_s,pulse_pa,work_j,peak_s,trough_s\n";
    double p_error=0,q_error=0;
    for (std::size_t i=0;i<tree.size();++i) if (full[i]) {
        const auto& local=*full[i];
        const auto beat=wave_sources(local,*data.at(i),pout);
        const double dt=local.dt;
        p_error=std::max(p_error,beat.max_pressure_error);
        q_error=std::max(q_error,beat.max_flow_error);
        for (std::size_t k=0;k<beat.waves.size();++k) {
            const auto& x=beat.waves[k];
            waves<<tree[i].id<<','<<k*dt<<','<<local.samples[k].p<<','<<local.samples[k].q;
            for (std::size_t j=0;j<x.p.size();++j) waves<<','<<x.p[j]<<','<<x.q[j];
            waves<<'\n';
        }
        for (std::size_t j=0;j<beat.summary.size();++j) {
            const auto& x=beat.summary[j];
            summary<<tree[i].id<<','<<source_names[j]<<','<<x.mean_p<<','<<x.mean_q<<','
                   <<x.pulse_pa<<','<<x.work_j<<','<<beat.peak*dt<<','<<beat.trough*dt<<'\n';
        }
    }
    waves.close();
    summary.close();
    report<<"\n### Pressure and flow sources\n\n"
          <<"source_waves.csv separates the outflow pressure datum, older beats, previous beat, "
          <<"current peripheral reflections and the cardiac and vascular conduit terms. "
          <<"source_summary.csv evaluates all pulse terms at the peak and trough of total local pressure. "
          <<"Signed work integrates each pressure term against the same local flow. "
          <<"It is gauge-dependent and does not identify energy generated at a reflection site. "
          <<"Maximum reconstruction residuals are "<<p_error<<" Pa and "<<q_error<<" m³/s. "
          <<"The separation assumes linear superposition even for nonlinear simulations.\n";
}
} // namespace eon::wave::tables
