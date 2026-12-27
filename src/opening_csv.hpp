#pragma once
#include "csv.hpp"
#include <eonwave/opening.hpp>
#include <eonwave/opening_law.hpp>
#include <array>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <string_view>

namespace eon::wave::csv {
inline void opening_ledger(int argc,char** argv) {
    double period=0,atol=1.e-15,rtol=0;
    std::optional<std::filesystem::path> cuts;
    bool compare=false,fit=false;
    if (argc<6) throw std::invalid_argument("use --opening-ledger INPUT OUT --period SECONDS");
    std::set<std::string_view> options;
    for (int i=4;i<argc;++i) {
        const std::string_view key=argv[i];
        if (!options.insert(key).second) throw std::invalid_argument("duplicate opening option");
        if (key=="--compare-families") { compare=true; continue; }
        if (key=="--fit-law") { fit=true; continue; }
        if (++i==argc) throw std::invalid_argument("missing opening argument");
        if (key=="--period") period=number(argv[i]);
        else if (key=="--cuts") cuts=argv[i];
        else if (key=="--net-atol") atol=number(argv[i]);
        else if (key=="--net-rtol") rtol=number(argv[i]);
        else throw std::invalid_argument("unknown opening option "+std::string(key));
    }
    if (!(period>0)) throw std::invalid_argument("expected positive --period");
    if (fit && !cuts) throw std::invalid_argument("--fit-law requires --cuts");
    Csv file(argv[2]);
    std::map<std::string,std::size_t> index;
    for (std::size_t i=0;i<file.header.size();++i) index.emplace(file.header[i],i);
    struct History {
        std::size_t first{},last{},cells{},entry{},exit{};
        double phase{};
        Series phases;
        std::vector<OpeningStep> steps;
        std::vector<OpeningPressure> pressures;
        std::map<std::string,OpeningLaw> models;
        OpeningCycle cycle{};
    };
    std::map<std::array<std::string,3>,History> records;
    Row row;
    auto field=[&](const std::string& k)->const std::string& {
        if (!index.contains(k)) throw std::invalid_argument("missing opening column "+k);
        return row[index.at(k)];
    };
    auto value=[&](const std::string& k){return number(field(k));};
    auto count=[&](const std::string& k){return number<std::size_t>(field(k));};
    auto drift=[&](OpeningStep& s) {
        if (index.contains("entry_last_change_m3_s") || index.contains("exit_last_change_m3_s")) {
            const double a=value("entry_last_change_m3_s"),b=value("exit_last_change_m3_s");
            if (s.entry_last_change_m3_s && (s.entry_last_change_m3_s!=a || s.exit_last_change_m3_s!=b))
                throw std::invalid_argument("conflicting previous cycle data");
            s.entry_last_change_m3_s=a;
            s.exit_last_change_m3_s=b;
        }
    };
    auto face=[&](const std::string& s) {
        return FaceVolume{value(s+"_spatial_m3"),value(s+"_mesh_end_m3"),value(s+"_swept_m3")};
    };
    while (file.read(row)) {
        std::array ids{field("family"),field("case"),field("opening")};
        for (const auto& id:ids)
            if (id.empty() || id.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-.")!=std::string::npos)
                throw std::invalid_argument("invalid opening identifier");
        auto& history=records[ids];
        const auto step=count("step"),cells=count("cells"),in=count("entry_interior"),out=count("exit_interior");
        if (history.steps.empty()) {
            history.first=step;
            history.cells=cells; history.entry=in; history.exit=out;
        } else if (history.last==std::numeric_limits<std::size_t>::max() || step!=history.last+1)
            throw std::invalid_argument("expected consecutive opening steps");
        if (!cells || history.cells!=cells || history.entry!=in || history.exit!=out)
            throw std::invalid_argument("changed opening mesh");
        history.last=step;
        const auto t=value("phase_s"),dt=value("dt_s");
        history.phase+=dt;
        if (!(dt>0 && std::isfinite(history.phase) && (history.phases.empty()?t>0:t>history.phases.back()) &&
              std::abs(t-history.phase)<=1.e-10*period))
            throw std::invalid_argument("inconsistent opening phase");
        history.phases.push_back(t);
        auto& sample=history.steps.emplace_back(OpeningStep{dt,value("volume_before_m3"),value("volume_after_m3"),
            value("div_m3"),face("entry"),face("exit"),face("wall")});
        // Optional redundant measurements in a VTU export must agree with
        // the primitive fields. Never trust a stored net or residual alone.
        drift(sample);
        const auto& [duration,a,b,div,e,x,w,de,dx]=sample;
        const double scale=std::max({a,b,std::abs(e.relative_m3()),std::abs(x.relative_m3())});
        auto verify=[&](const std::string& name,double y) {
            if (index.contains(name) && std::abs(value(name)-y)>5.e-11*scale)
                throw std::invalid_argument("inconsistent opening field "+name);
        };
        for (const auto& [name,f]:std::array<std::pair<std::string,FaceVolume>,3>{
                {{"entry",e},{"exit",x},{"wall",w}}}) {
            verify(name+"_m3",f.relative_m3());
            if (index.contains(name+"_max_relative_m_s") && value(name+"_max_relative_m_s")<0)
                throw std::invalid_argument("negative maximum velocity");
        }
        verify("dv_m3",b-a);
        verify("residual_m3",b-a-e.relative_m3()+x.relative_m3()+w.relative_m3());
        verify("geometry_m3",b-a+e.mesh_end_m3-x.mesh_end_m3-w.mesh_end_m3);
        for (auto k:{"gcl_error_m3","divergence_error_m3","section_error_m3"}) verify(k,0.);
    }
    if (records.empty()) throw std::invalid_argument("empty opening ledger");
    using Site=std::array<std::string,2>;
    std::map<Site,std::map<std::string,double>> centers;
    if (cuts) {
        Csv pressure(*cuts);
        index.clear();
        for (std::size_t i=0;i<pressure.header.size();++i) index.emplace(pressure.header[i],i);
        if (index.contains("entry_nonuniform_w")!=index.contains("exit_nonuniform_w"))
            throw std::invalid_argument("expected both spatial moments or neither");
        while (pressure.read(row)) {
            std::array ids{field("family"),field("case"),field("opening")};
            if (!records.contains(ids)) throw std::invalid_argument("unknown cut pressure series");
            auto& h=records.at(ids);
            const auto j=h.pressures.size();
            if (j>=h.steps.size() || count("step")!=h.first+j ||
                std::abs(value("phase_s")-h.phases[j])>1.e-10*period)
                throw std::invalid_argument("unmatched cut pressure step or phase");
            for (auto name:{"entry_area_m2","exit_area_m2"})
                if (index.contains(name) && value(name)<=0) throw std::invalid_argument("invalid cut area");
            // These optional columns are absolute differences against a
            // second integral over the very same field, not a mesh error.
            auto check_error=[&](const std::string& name,double limit) {
                if (!index.contains(name)) return;
                const auto error=value(name);
                if (error<0 || error>=limit) throw std::invalid_argument("failed independent cut check "+name);
            };
            check_error("area_error_m2",1.e-15);
            check_error("pressure_error_pa",1.e-9);
            if (compare) {
                auto& ref=centers[{ids[1],ids[2]}];
                for (auto name:{"entry_ref_x_m","entry_ref_y_m","entry_ref_z_m",
                                "exit_ref_x_m","exit_ref_y_m","exit_ref_z_m"}) {
                    if (!index.contains(name)) continue;
                    const auto x=value(name);
                    if (std::abs(ref.emplace(name,x).first->second-x)>1.e-10)
                        throw std::invalid_argument("opening centers differ between histories");
                }
            }
            drift(h.steps[j]);
            auto& p=h.pressures.emplace_back(OpeningPressure{value("entry_pa"),value("exit_pa")});
            if (index.contains("entry_nonuniform_w")) {
                p.entry_nonuniform_w=value("entry_nonuniform_w");
                p.exit_nonuniform_w=value("exit_nonuniform_w");
            }
        }
    }
    std::map<Site,std::vector<OpeningSummary>> groups;
    std::map<Site,OpeningEnvelope> ranges;
    for (auto& [ids,h]:records) {
        if (cuts && h.pressures.size()!=h.steps.size()) throw std::invalid_argument("missing cut pressure steps");
        h.cycle=audit_opening(h.steps,period,h.entry,h.exit,atol,rtol,h.pressures);
        if (compare) groups[{ids[1],ids[2]}].push_back(h.cycle);
        if (fit && h.entry && h.exit) {
            Series dt,dp,in,out,mid;
            for (std::size_t j=0;j<h.steps.size();++j) {
                const auto& step=h.steps[j];
                dt.push_back(step.dt_s);
                dp.push_back(h.pressures[j].entry_pa-h.pressures[j].exit_pa);
                in.push_back(step.entry.relative_m3()/step.dt_s);
                out.push_back(step.exit.relative_m3()/step.dt_s);
                mid.push_back(std::midpoint(in.back(),out.back()));
            }
            h.models.emplace("entry",fit_opening_law(dt,dp,in));
            h.models.emplace("exit",fit_opening_law(dt,dp,out));
            h.models.emplace("midpoint",fit_opening_law(dt,dp,mid));
        }
    }
    for (const auto& [site,runs]:groups) ranges.emplace(site,compare_openings(runs));
    const std::filesystem::path dir=argv[3];
    if (!std::filesystem::create_directories(dir)) throw std::runtime_error("output directory exists");
    auto summary=output(dir/"openings.csv"),details=output(dir/"opening_steps.csv");
    summary<<"family,case,opening,cells,steps,entry_interior,exit_interior";
    for (auto s:{"entry","exit"})
        summary<<','<<s<<"_forward_m3,"<<s<<"_reverse_m3,"<<s<<"_net_m3,split_"<<s<<"_low_m3,split_"<<s<<"_high_m3";
    summary<<",change_m3,wall_m3,gross_m3,signed_defect_m3,abs_defect_m3,abs_div_m3,abs_geometry_m3,"
             "max_gcl_m3,max_div_check_m3,roundoff_m3,threshold_m3,margin_m3,critical_rtol,last_beat_change_m3,direction,reason\n";
    details<<"family,case,opening,step,phase_s,dt_s,entry_m3,exit_m3,wall_m3,dv_m3,residual_m3,"
             "div_m3,geometry_m3,gcl_error_m3,divergence_error_m3\n";
    for (const auto& [ids,h]:records) {
        const auto prefix=ids[0]+","+ids[1]+","+ids[2]+",";
        const auto& a=h.cycle;
        summary<<prefix<<h.cells<<','<<h.steps.size()<<','<<h.entry<<','<<h.exit;
        for (const auto& f:{a.entry,a.exit})
            summary<<','<<f.forward_m3<<','<<f.reverse_m3<<','<<f.net_m3<<','<<f.split_low_m3<<','<<f.split_high_m3;
        summary<<','<<a.change_m3<<','<<a.wall_m3<<','<<a.gross_m3<<','<<a.signed_defect_m3<<','<<a.abs_defect_m3
               <<','<<a.abs_divergence_m3<<','<<a.abs_geometry_m3<<','<<a.max_gcl_m3<<','<<a.max_divergence_error_m3
               <<','<<a.roundoff_m3<<','<<a.threshold_m3<<','<<a.margin_m3<<',';
        if (a.critical_rtol) summary<<*a.critical_rtol;
        summary<<',';
        if (a.last_beat_change_m3) summary<<*a.last_beat_change_m3;
        summary<<','<<a.direction<<','<<a.reason<<'\n';
        for (std::size_t j=0;j<h.steps.size();++j) {
            const auto& s=h.steps[j];
            const auto& d=a.steps[j];
            details<<prefix<<h.first+j<<','<<h.phases[j]<<','<<s.dt_s<<','<<s.entry.relative_m3()<<','
                   <<s.exit.relative_m3()<<','<<s.wall.relative_m3()<<','<<d.change_m3<<','<<d.residual_m3<<','
                   <<s.divergence_m3<<','<<d.geometry_m3<<','<<d.gcl_error_m3<<','<<d.divergence_error_m3<<'\n';
        }
    }
    summary.close();
    details.close();
    if (fit) {
        auto model=output(dir/"opening_law.csv"),signals=output(dir/"opening_law_steps.csv");
        model<<"family,case,opening,flow,rank,r_pa_s_m3,l_pa_s2_m3,k_pa_s2_m6,observed_mean_pa,observed_rms_pa,"
               "observed_work_w,minimum_mean_pa,maximum_mean_pa,moment_bound_pa,fitted_mean_pa,fitted_work_w,"
               "error_rms_pa,optimality_error\n";
        signals<<"family,case,opening,flow,step,phase_s,observed_pa,fitted_pa,residual_pa\n";
        for (const auto& [ids,h]:records) for (const auto& [name,f]:h.models) {
            const auto prefix=ids[0]+","+ids[1]+","+ids[2]+","+name+",";
            model<<prefix<<f.rank;
            auto field_or_blank=[&](Scalar value_si) { model<<','; if (value_si) model<<*value_si; };
            field_or_blank(f.resistance_pa_s_m3);
            field_or_blank(f.inertance_pa_s2_m3);
            field_or_blank(f.quadratic_pa_s2_m6);
            model<<','<<f.observed_mean_pa<<','<<f.observed_rms_pa<<','<<f.observed_work_w;
            field_or_blank(f.minimum_mean_pa);
            field_or_blank(f.maximum_mean_pa);
            model<<','<<f.moment_bound_pa<<','<<f.fitted_mean_pa<<','<<f.fitted_work_w<<','<<f.error_rms_pa
                 <<','<<f.optimality_error<<'\n';
            for (std::size_t j=0;j<f.fitted_pa.size();++j) {
                const double observed=h.pressures[j].entry_pa-h.pressures[j].exit_pa;
                signals<<prefix<<h.first+j<<','<<h.phases[j]<<','<<observed<<','<<f.fitted_pa[j]
                       <<','<<observed-f.fitted_pa[j]<<'\n';
            }
        }
        model.close();
        signals.close();
    }
    if (compare) {
        auto table=output(dir/"opening_envelope.csv");
        table<<"case,opening,families,minimum_net_m3,maximum_net_m3,max_threshold_m3,maximum_drift_m3,"
               "min_margin_m3,min_margin_fraction,direction,reason\n";
        for (const auto& [site,a]:ranges) {
            table<<site[0]<<','<<site[1]<<','<<groups.at(site).size()<<','<<a.minimum_net_m3<<','
                 <<a.maximum_net_m3<<','<<a.max_threshold_m3<<',';
            if (a.maximum_drift_m3) table<<*a.maximum_drift_m3;
            table<<','<<a.min_margin_m3<<',';
            if (a.min_margin_fraction) table<<*a.min_margin_fraction;
            table<<','<<a.direction<<','<<a.reason<<'\n';
        }
        table.close();
    }
    if (cuts) {
        auto work=output(dir/"opening_power.csv"),bins=output(dir/"opening_spectrum.csv");
        work<<"family,case,opening,mean_drop_pa,rms_drop_pa,mean_flow_m3_s,entry_uniform_w,exit_uniform_w,"
              "dc_w,ac_w,uniform_w,nonuniform_w,total_w,bins,spectral_error_w\n";
        bins<<"family,case,opening,harmonic,hz,dp_re_pa,dp_im_pa,q_re_m3_s,q_im_m3_s,in_phase_w,quadrature_w\n";
        for (const auto& [ids,h]:records) {
            const auto prefix=ids[0]+","+ids[1]+","+ids[2]+",";
            const auto& a=*h.cycle.power;
            work<<prefix<<a.mean_drop_pa<<','<<a.rms_drop_pa<<','<<a.mean_flow_m3_s<<','<<a.entry_uniform_w
                <<','<<a.exit_uniform_w<<','<<a.dc_w<<','<<a.ac_w<<','<<a.uniform_w<<',';
            if (a.nonuniform_w) work<<*a.nonuniform_w;
            work<<',';
            if (a.total_w) work<<*a.total_w;
            work<<','<<a.bins.size()<<',';
            if (a.spectral_error_w) work<<*a.spectral_error_w;
            work<<'\n';
            for (std::size_t j=0;j<a.bins.size();++j) {
                const auto& v=a.bins[j];
                bins<<prefix<<j<<','<<v.hz<<','<<v.dp_pa.real()<<','<<v.dp_pa.imag()<<','
                    <<v.q_m3_s.real()<<','<<v.q_m3_s.imag()<<','<<v.in_phase_w<<','<<v.quadrature_w<<'\n';
            }
        }
        work.close();
        bins.close();
    }
    auto report=output(dir/"report.md");
    const auto undecided=std::count_if(records.begin(),records.end(),[](const auto& item) {
        return item.second.cycle.direction=="unresolved";
    });
    report<<std::setprecision(7)<<"# Moving opening balances\n\n"<<records.size()
          <<" opening histories of "<<period<<" s. "<<undecided<<" unresolved on their own grid. "
          <<"Positive entry and exit point downstream. The wall normal points outward. "
          <<"Volumes are in cubic meters. Backward Euler uses the end mesh flux. "
          <<"Swept volumes check geometry independently.\n";
    if (compare) {
        report<<"\n## Across grids\n\n"
              <<"The envelope assumes the same physical case and opening across families. "
              <<"The margin includes the observed change in net volume from the preceding beat when available. "
              <<"A direction requires agreement and a positive margin on every grid.\n\n"
              <<"| Case | Opening | Grids | Lowest net | Highest net | Minimum margin | Direction | Reason |\n"
              <<"|---|---|---:|---:|---:|---:|---|---|\n";
        for (const auto& [site,a]:ranges)
            report<<"| `"<<site[0]<<"` | `"<<site[1]<<"` | "<<groups.at(site).size()<<" | "
                  <<a.minimum_net_m3<<" | "<<a.maximum_net_m3<<" | "<<a.min_margin_m3<<" | "
                  <<a.direction<<" | `"<<a.reason<<"` |\n";
        report<<"\n[Full comparison](opening_envelope.csv)\n";
    }
    report<<"\n## Individual histories\n\n"
          <<"The two nets must have the same sign. Both magnitudes must exceed the sum of absolute step "
          <<"imbalances plus "<<atol<<" cubic meters, "<<rtol<<" times the larger gross exchange and "
          <<"the arithmetic guard. Rim-only cuts have no independent velocity measurement. "
          <<"`critical_rtol` holds the absolute tolerance fixed. Split ranges describe minimum closure "
          <<"adjustments. Directions use the original fluxes.\n\n"
          <<"| Family | Case | Opening | Entry net | Exit net | Threshold | Direction | Reason |\n"
          <<"|---|---|---|---:|---:|---:|---|---|\n";
    for (const auto& [ids,h]:records) {
        const auto& a=h.cycle;
        report<<"| `"<<ids[0]<<"` | `"<<ids[1]<<"` | `"<<ids[2]<<"` | "<<a.entry.net_m3<<" | "
              <<a.exit.net_m3<<" | "<<a.threshold_m3<<" | "<<a.direction<<" | `"<<a.reason<<"` |\n";
    }
    report<<"\n[Cycle integrals](openings.csv) | [Accepted steps](opening_steps.csv)\n";
    if (cuts) report<<"\nRelative pressure work uses the midpoint pressure as gauge at every step. "
        <<"Spatial covariance and total cut work are blank when the spatial moments are missing. "
        <<"Only uniform steps have a spectrum. Its real parts sum to the uniform pressure work. "
        <<"A positive value alone cannot establish flow direction or viscous dissipation.\n\n"
        <<"[Power](opening_power.csv) | [Spectrum](opening_spectrum.csv)\n";
    if (fit) report<<"\nThe pressure-law fits use each full cycle separately with nonnegative R, L and K, "
        <<"periodic BE differences and no fitted offset. Only cuts with interior nodes are used. "
        <<"Coefficients are blank if the scaled design is rank deficient. The mean interval assumes exact "
        <<"agreement with the measured uniform pressure work. A full-wave fit need not match that work. "
        <<"The fits are descriptive and do not change the reported directions.\n\n"
        <<"[Pressure law](opening_law.csv) | [Fitted waveforms](opening_law_steps.csv)\n";
    report.close();
}
} // namespace eon::wave::csv
