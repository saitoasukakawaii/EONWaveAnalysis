#pragma once
#include "csv.hpp"
#include <eonwave/observation.hpp>
#include <eonwave/third_order.hpp>
#include <eonwave/harmonic_balance.hpp>
#include <map>
#include <set>
#include <string_view>

namespace eon::wave::csv {
struct ObservationOptions {
    const char* file{};
    std::optional<unsigned> fit_bins;
    Scalar clock;
    bool changes=false;
    void set(std::string_view name,const char* value) {
        if (name=="--observation-changes" && !changes) changes=true;
        else if (name=="--observations" && !file) file=value;
        else if (name=="--fit-bins" && !fit_bins) fit_bins=number<unsigned>(value);
        else if (name=="--clock-bound" && !clock) clock=number(value);
        else throw std::invalid_argument("duplicate "+std::string(name));
    }
    void check(unsigned bins,bool multiple) const {
        if (!file && (fit_bins || clock || changes))
            throw std::invalid_argument("observation settings require --observations");
        if (changes && !multiple) throw std::invalid_argument("--observation-changes requires multiple models");
        if (fit_bins && *fit_bins>bins) throw std::invalid_argument("--fit-bins must not exceed --bins");
        if (clock && *clock<0) throw std::invalid_argument("negative --clock-bound");
    }
};

class ObservationTable {
    using Key=std::pair<std::size_t,ObservedField>;
    struct Model {
        std::string name;
        std::vector<Complex> modes;
        ObservationScore score;
        std::map<std::pair<unsigned,unsigned>,std::optional<BandError>> bands;
        std::vector<std::vector<ObservationChange>> changes;
    };
    struct Channel {
        std::string id;
        Series time,measured;
        ObservationFit fit{};
        std::vector<Model> models;
    };
    struct Range {
        std::string id,model,reference;
        ObservedField field;
        std::size_t size;
        double nominal;
        ObservationRange value;
    };
    ObservationOptions settings;
    std::map<Key,Channel> channels;
    std::vector<Range> ranges;

    static const char* label(ObservedField field) {return field==ObservedField::pressure?"p":"q";}

    void add_ranges(const std::string& id,ObservedField field,const std::vector<const Channel*>& group) {
        if (group.empty()) return;
        // A nonpositive normalizer makes the entire group's percentage
        // undefined. Do not quietly drop that station from the comparison.
        for (auto c:group) if (!c->models.front().score.clock) return;
        const auto& models=group.front()->models;
        std::vector<std::vector<ObservationClock>> sets(models.size());
        for (std::size_t j=0;j<models.size();++j) {
            auto& scores=sets[j];
            for (auto c:group) scores.push_back(*c->models[j].score.clock);
            auto range=[&](const std::string& name,std::span<const ObservationClock> other) {
                const auto nominal=observation_range(scores,0.,other).minimum;
                const auto value=observation_range(scores,*settings.clock,other);
                ranges.push_back({id,models[j].name,name,field,group.size(),nominal,value});
            };
            range("",{});
            for (std::size_t k=0;k<j;++k) range(models[k].name,sets[k]);
        }
    }

public:
    void prepare(const ObservationOptions& options,std::span<const Station> tree,double origin,
                 const PeriodicSolution& linear,const SecondOrderSolution* second,const ThirdOrderSolution* third,
                 const BalanceSolution* balance) {
        settings=options;
        if (!settings.file) return;
        Csv input(settings.file);
        if (input.header!=Row{"id","t","p_pa","q_m3_s"})
            throw std::invalid_argument("observations must contain id,t,p_pa,q_m3_s");
        std::map<std::string,std::size_t> indices;
        for (std::size_t i=0;i<tree.size();++i) indices.emplace(tree[i].id,i);
        Row row;
        while (input.read(row)) {
            const auto it=indices.find(row[0]);
            if (it==indices.end()) throw std::invalid_argument("unknown observation site "+row[0]);
            if (row[2].empty() && row[3].empty()) throw std::invalid_argument("empty observation row");
            const auto t=number(row[1]);
            for (int i=2;i<=3;++i) if (!row[i].empty()) {
                auto& c=channels[{it->second,i==2?ObservedField::pressure:ObservedField::flow}];
                c.id=row[0];
                c.time.push_back(t);
                c.measured.push_back(number(row[i]));
            }
        }
        if (channels.empty()) throw std::invalid_argument("no observations");
        const auto high=settings.fit_bins.value_or(0);
        const double period=linear.samples*linear.dt;
        std::map<ObservedField,std::vector<const Channel*>> groups;
        for (auto& [key,c]:channels) {
            const auto [i,field]=key;
            Series t=c.time;
            for (auto& v:t) v-=origin;
            try {
                c.fit=fit_observations(t,c.measured,period,high);
                auto add=[&](const char* name,const auto& sol) {
                    auto& m=c.models.emplace_back();
                    m.name=name;
                    for (const auto& bin:sol.bins) {
                        const auto& value=bin.fields[i];
                        m.modes.push_back(field==ObservedField::pressure?value.mid_p:value.mid_q);
                    }
                    m.score=compare_observations(t,c.measured,period,m.modes,field,settings.clock.has_value());
                    if (settings.changes) {
                        for (std::size_t k=0;k+1<c.models.size();++k)
                            m.changes.push_back(observation_changes(t,c.measured,period,m.modes,
                                                                   c.models[k].modes,field));
                    }
                    auto band=[&](unsigned lo,unsigned hi) {
                        m.bands[{lo,hi}]=compare_band(c.fit,m.modes,lo,hi);
                    };
                    if (high) band(1,high);
                    if (high>5) band(1,5);
                    if (high>=20) band(5,20);
                };
                add("linear",linear);
                if (second) add("second",*second);
                if (third) add("third",*third);
                if (balance) add("balance",*balance);
                if (settings.clock) {
                    add_ranges(c.id,field,{&c});
                    groups[field].push_back(&c);
                }
            } catch (const std::exception& e) {
                throw std::runtime_error("observation "+c.id+" "+label(field)+": "+e.what());
            }
        }
        for (const auto& [field,group]:groups) add_ranges("",field,group);
    }

    void write(const std::filesystem::path& dir) const {
        if (!settings.file) return;
        auto scores=output(dir/"observation_scores.csv"),traces=output(dir/"observation_traces.csv");
        scores<<"id,field,model,samples,period_s,largest_gap_s,fit_bins,condition_bound,fit_rms,"
                "fundamental_floor,bias,rmse,rms_pct,ac_l2_pct\n";
        traces<<"id,field,model,t,measured,simulated,residual\n";
        std::ofstream modes,bands,changes;
        if (settings.changes) {
            changes=output(dir/"observation_changes.csv");
            changes<<"id,field,model,reference,h,hz,rmse_contribution,rms_contribution_pp\n";
        }
        if (settings.fit_bins.value_or(0)) {
            modes=output(dir/"observation_modes.csv");
            modes<<"id,field,model,h,hz,measured_re,measured_im,simulated_re,simulated_im\n";
            bands=output(dir/"observation_bands.csv");
            bands<<"id,field,model,lo,hi,amplitude_mae_pct,magnitude_rms_pct,phase_rms_pct,complex_rms_pct\n";
        }
        for (const auto& [key,c]:channels) for (const auto& m:c.models) {
            const auto prefix=c.id+","+label(key.second)+","+m.name+",";
            const auto& s=m.score;
            const auto& f=c.fit;
            scores<<prefix<<c.time.size()<<','<<f.period_s<<','<<f.largest_gap_s<<','<<f.modes.size()-1
                  <<','<<f.condition_bound<<','<<f.residual_rms<<','<<f.fundamental_floor
                  <<','<<s.bias<<','<<s.rmse<<',';
            if (s.relative_rms_pct) scores<<*s.relative_rms_pct;
            scores<<',';
            if (s.ac_l2_pct) scores<<*s.ac_l2_pct;
            scores<<'\n';
            for (std::size_t j=0;j<c.time.size();++j)
                traces<<prefix<<c.time[j]<<','<<c.measured[j]<<','<<s.predicted[j]
                      <<','<<s.predicted[j]-c.measured[j]<<'\n';
            if (modes.is_open()) for (std::size_t h=0;h<f.modes.size();++h)
                modes<<prefix<<h<<','<<h/f.period_s<<','<<f.modes[h].real()<<','<<f.modes[h].imag()
                     <<','<<m.modes[h].real()<<','<<m.modes[h].imag()<<'\n';
            for (const auto& [band,metric]:m.bands) {
                bands<<prefix<<band.first<<','<<band.second<<',';
                if (metric) bands<<metric->amplitude_mae_pct<<','<<metric->magnitude_rms_pct
                                 <<','<<metric->phase_rms_pct<<','<<metric->complex_rms_pct;
                else bands<<",,,";
                bands<<'\n';
            }
            for (std::size_t k=0;k<m.changes.size();++k) {
                const auto& delta=m.changes[k];
                for (std::size_t h=0;h<delta.size();++h) {
                    changes<<prefix<<c.models[k].name<<','<<h<<','<<h/f.period_s<<','<<delta[h].rmse<<',';
                    if (delta[h].relative_rms_pp) changes<<*delta[h].relative_rms_pp;
                    changes<<'\n';
                }
            }
        }
        scores.close();
        traces.close();
        if (modes.is_open()) {modes.close(); bands.close();}
        if (changes.is_open()) changes.close();
        if (settings.clock) {
            auto file=output(dir/"observation_clock.csv");
            file<<"scope,id,field,sites,model,reference,bound_s,nominal,minimum,maximum,min_gap,max_gap\n";
            for (const auto& r:ranges)
                file<<(r.id.empty()?"mean":"site")<<','<<r.id<<','<<label(r.field)<<','<<r.size
                    <<','<<r.model<<','<<r.reference<<','<<*settings.clock<<','<<r.nominal
                    <<','<<r.value.minimum<<','<<r.value.maximum<<','<<r.value.min_gap<<','<<r.value.max_gap<<'\n';
            file.close();
        }
    }

    void report(std::ostream& out) const {
        if (!settings.file) return;
        out<<"\nobservation_scores.csv scores "<<channels.size()<<" scalar channels in SI at the supplied "
              "times, relative to the first inflow time. observation_traces.csv uses all model harmonics. "
              "Relative RMS uses instantaneous positive P or peak positive Q. Undefined ratios are blank. "
              "The fit uses "<<settings.fit_bins.value_or(0)<<" harmonics and a constant.\n";
        if (settings.fit_bins.value_or(0))
            out<<"observation_modes.csv uses two-sided coefficients. observation_bands.csv normalizes by "
                 "the measured fundamental. Check the phase gap, condition bound and residual first.\n";
        if (settings.changes)
            out<<"observation_changes.csv splits model minus reference RMSE at the supplied times. "
                 "Sum DC and all positive harmonics for each pair. Contributions use the full residuals "
                 "of both models and can have either sign. Relative changes are in percentage points.\n";
        if (settings.clock)
            out<<"observation_clock.csv bounds mean RMS percentages over a shared simulated time shift "
                  "of +/- "<<*settings.clock<<" s. Paired rows subtract the reference at the same shift "
                  "in percentage points. Gaps quantify remaining search error. Groups containing undefined "
                  "percentage scores are omitted.\n";
    }
};
} // namespace eon::wave::csv
