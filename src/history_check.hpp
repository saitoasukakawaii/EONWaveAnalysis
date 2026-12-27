#pragma once
#include "csv.hpp"
#include <eonwave/alastruey.hpp>

namespace eon::wave::audit {
// A separate zero-inflow trajectory is a reference, never an input to W2.
struct Arrest {
    Series pressure;
    Combined reference,exponential;
};

inline Arrest read(const std::string& path,const Analysis& inlet,std::span<const Station> tree,
                   double rho,const History& history,const Series& velocity) {
    csv::Csv f(path.c_str());
    const bool native=f.header==csv::Row{"t","p_pa","q_m3_s"} ||
        f.header==csv::Row{"t","p_pa","q_m3_s","max_volume_residual_m3"};
    if (!native) {
        // eon-periodic uses absolute sample times and supplies every midpoint.
        csv::Row expected{"t","root_mid_p","root_mid_q"};
        for (const auto& station:tree) if (station.id.starts_with('m')) {
            expected.push_back(station.id+"_mid_p");
            expected.push_back(station.id+"_mid_q");
        }
        if (tree.front().id!="root" || expected.size()==3 || f.header!=expected)
            throw std::invalid_argument("invalid arrest header");
    }
    const auto& vessel=tree.front().vessel;
    const double origin=native?0:inlet.start_s;
    const auto n=inlet.samples.size();
    Arrest a;
    csv::Row row;
    while (f.read(row)) {
        const auto k=a.pressure.size();
        if (k>=2*n || std::abs(csv::number(row[0])-origin-k*inlet.dt)>inlet.dt*1.e-6)
            throw std::invalid_argument("arrest time mismatch");
        if (std::abs(csv::number(row[2]))>1.e-14)
            throw std::invalid_argument("arrest requires zero inflow");
        if (native && row.size()==4 && std::abs(csv::number(row[3]))>1.e-14)
            throw std::invalid_argument("arrest volume residual exceeds tolerance");
        if (!native) for (std::size_t j=3;j<row.size();++j) csv::number(row[j]);
        a.pressure.push_back(csv::number(row[1]));
    }
    if (a.pressure.size()!=2*n) throw std::invalid_argument("need two complete arrest beats");
    if (std::abs(a.pressure.front()-inlet.samples.front().p)>1.e-7 ||
        std::abs(inlet.samples.front().q)>1.e-14)
        throw std::invalid_argument("arrest and ejection initial states disagree");
    a.pressure.front()=inlet.samples.front().p;
    History model{history.tau_s,history.outflow_pa};
    a.exponential=decompose(inlet,inlet,vessel,rho,0,true,model,nullptr,0,velocity);
    model.continuation_pa=a.pressure;
    a.reference=decompose(inlet,inlet,vessel,rho,0,true,model,nullptr,0,velocity);
    return a;
}

inline void write(const std::filesystem::path& dir,const Arrest& a,const History& model,
                  const Combined& distributed,double dt,std::ostream& report) {
    auto table=csv::output(dir/"history_check.csv");
    table<<"t,arrest_pa,w2_pa,exponential_pa,w2_error_pa,exponential_error_pa\n";
    const auto p0=a.pressure.front(),pout=model.outflow_pa;
    double e2=0,exp2=0;
    for (std::size_t i=0;i<a.pressure.size();++i) {
        const auto t=dt*i,p=a.pressure[i],w=model.continuation_pa.at(i);
        const auto b=pout+(p0-pout)*std::exp(-t/model.tau_s);
        table<<t<<','<<p<<','<<w<<','<<b<<','<<w-p<<','<<b-p<<'\n';
        e2+=(w-p)*(w-p);
        exp2+=(b-p)*(b-p);
    }
    table.close();
    auto wi=csv::output(dir/"history_intensity.csv");
    wi<<"t,arrest_cycle_pa,w2_cycle_pa,exponential_cycle_pa";
    for (const auto* name:{"raw","arrest","w2","exponential"})
        wi<<','<<name<<"_forward_W_m2_s2,"<<name<<"_backward_W_m2_s2";
    wi<<'\n';
    for (std::size_t i=0;i<distributed.history.size();++i) {
        const auto& ref=a.reference.history.at(i);
        const auto& w=distributed.history[i];
        const auto& b=a.exponential.history.at(i);
        wi<<dt*i<<','<<ref.cycle<<','<<w.cycle<<','<<b.cycle;
        for (const auto& v:{w.original,ref.corrected,w.corrected,b.corrected})
            wi<<','<<v.forward/(dt*dt)<<','<<v.backward/(dt*dt);
        wi<<'\n';
    }
    wi.close();
    report<<"\n### Zero-inflow comparison at the inlet\n\nTwo-beat pressure RMSE relative to the "
          <<"supplied zero-flow run is "<<std::sqrt(e2/a.pressure.size())<<" Pa for distributed W2 and "
          <<std::sqrt(exp2/a.pressure.size())<<" Pa for the single exponential. "
          <<"See history_check.csv and history_intensity.csv. Directional derivatives use the same "
          <<"reference speed and measured inlet velocity in every case. The first interval is zero. "
          <<"Verify that the simulation branches share their complete initial state.\n";
}
} // namespace eon::wave::audit
