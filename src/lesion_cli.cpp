#include "csv.hpp"
#include <eonwave/lesion.hpp>
#include <eonwave/stenosis.hpp>
#include <array>
#include <iostream>
#include <string_view>

namespace fs=std::filesystem;
using namespace eon::wave;
using namespace eon::wave::csv;
namespace {
constexpr auto usage="eon-lesion MODEL.csv NEW_DIR [--reference FILE.csv] [--rho KG_M3]\n"
    "  [--area M2 [--stenosis LENGTH_M AREA_LOSS MU_PA_S KT] [--speed M_S --source NAME [--symmetric] [--floor REL] [--bins N] [--timing-bound S]]]\n";
struct Beat {
    Series t;
    std::array<Series,6> channels;
    double dt{};
    bool flow{};
};
const Row columns{"prox_p","mid_p","dist_p","prox_q","mid_q","dist_q"};
Beat read(const char* path) {
    Csv csv(path);
    Beat b;
    Row header{"t","prox_p","mid_p","dist_p"};
    if (csv.header!=header) {
        header.insert(header.end(),columns.begin()+3,columns.end());
        if (csv.header!=header) throw std::invalid_argument("expected t,prox_p,mid_p,dist_p[,prox_q,mid_q,dist_q]");
        b.flow=true;
    }
    Row row;
    while (csv.read(row)) {
        b.t.push_back(number(row[0]));
        for (std::size_t j=1;j<row.size();++j) b.channels[j-1].push_back(number(row[j]));
    }
    if (b.t.size()<3) throw std::invalid_argument("short cycle");
    b.dt=(b.t.back()-b.t.front())/(b.t.size()-1);
    for (std::size_t i=1;i<b.t.size();++i)
        if (!(b.dt>0 && std::isfinite(b.dt)) || std::abs(b.t[i]-b.t[i-1]-b.dt)>1.e-6*b.dt)
            throw std::invalid_argument("nonuniform time grid");
    return b;
}
double drop(const Beat& b) {
    double x=0;
    for (std::size_t i=0;i<b.t.size();++i) x+=(b.channels[0][i]-b.channels[2][i])/b.t.size();
    return x;
}
void complex_columns(std::ostream& out,const std::optional<Complex>& z) {
    if (z) out<<','<<z->real()<<','<<z->imag();
    else out<<",,";
}
} // namespace

int main(int argc,char** argv) try {
    if (argc==2 && std::string_view(argv[1])=="--help") {std::cout<<usage;return 0;}
    if (argc<3) {std::cerr<<usage;return 2;}
    Settings cfg;
    const char* reference=nullptr;
    Scalar area,speed;
    std::optional<Stenosis> stenosis;
    std::string source;
    bool symmetric=false,spectral=false;
    for (int i=3;i<argc;++i) {
        const std::string key=argv[i];
        if (key=="--symmetric") {symmetric=true;continue;}
        if (++i==argc) throw std::invalid_argument("missing option value");
        if (key=="--reference") reference=argv[i];
        else if (key=="--area") area=number(argv[i]);
        else if (key=="--stenosis") {
            if (stenosis || i+3>=argc) throw std::invalid_argument("expected one stenosis with four parameters");
            stenosis=Stenosis{"",number(argv[i]),number(argv[i+1]),number(argv[i+2]),number(argv[i+3])};
            i+=3;
        }
        else if (key=="--rho") cfg.rho=number(argv[i]);
        else if (key=="--speed") speed=number(argv[i]);
        else if (key=="--source") source=argv[i];
        else if (key=="--bins") {cfg.harmonics=number<unsigned>(argv[i]);spectral=true;}
        else if (key=="--floor") {cfg.relative_floor=number(argv[i]);spectral=true;}
        else if (key=="--timing-bound") {cfg.timing_bound_s=number(argv[i]);spectral=true;}
        else throw std::invalid_argument("unknown option "+key);
    }
    Beat model=read(argv[1]);
    if (cfg.rho<=0 || (area && (!model.flow || *area<=0)) || ((speed || stenosis) && !area) ||
        (!speed && (spectral || symmetric || !source.empty())))
        throw std::invalid_argument("check density, flow channels, area and wave speed");
    std::vector<WaveformErrors> errors;
    std::optional<LesionBalance> power,ref_power;
    auto balance=[&](const Beat& x) {
        const auto& a=x.channels;
        return lesion_balance(a[0],a[3],a[2],a[5],*area,cfg.rho);
    };
    if (area) power=balance(model);
    Scalar ref_drop,dp_error,energy_error;
    if (reference) {
        const auto ref=read(reference);
        if (model.t!=ref.t || model.flow!=ref.flow) throw std::invalid_argument("reference grid or channels differ");
        for (unsigned i=0;i<(model.flow?6u:3u);++i)
            errors.push_back(waveform_errors(model.channels[i],ref.channels[i],
                                             i<3?Quantity::pressure:Quantity::flow));
        ref_drop=drop(ref);
        double mean=0;
        for (double p:ref.channels[0]) mean+=p/ref.t.size();
        dp_error=std::abs(drop(model)-*ref_drop)/mean;
        if (area) {
            ref_power=balance(ref);
            if (ref_power->mean_proximal_w>0)
                energy_error=std::abs(power->mean_loss_w-ref_power->mean_loss_w)/ref_power->mean_proximal_w;
        }
    }
    std::vector<LesionBin> bins;
    if (speed) {
        const Vessel v{*area,*speed,source};
        auto site=[&](unsigned j){return analyze(model.t,model.channels[j],model.channels[j+3],v,cfg);};
        bins=lesion_spectrum(site(0),site(2),symmetric,cfg.relative_floor);
    }
    StenosisLoss loss;
    if (stenosis) loss=stenosis->coefficients(*area,cfg.rho);
    const fs::path dir=argv[2];
    if (!fs::create_directories(dir)) throw std::runtime_error("output directory exists");
    auto summary=output(dir/"summary.csv");
    summary<<"drop_pa,ref_drop_pa,drop_error,prox_w,dist_w,loss_w,ref_loss_w,loss_error\n"<<drop(model);
    if (reference) summary<<','<<*ref_drop<<','<<*dp_error;
    else summary<<",,";
    if (power) summary<<','<<power->mean_proximal_w<<','<<power->mean_distal_w<<','<<power->mean_loss_w;
    else summary<<",,,";
    summary<<',';
    if (ref_power) summary<<ref_power->mean_loss_w;
    summary<<',';
    if (energy_error) summary<<*energy_error;
    summary<<'\n';
    summary.close();
    if (reference) {
        auto out=output(dir/"errors.csv");
        out<<"channel,rms,max_abs,systolic,diastolic\n";
        for (std::size_t j=0;j<errors.size();++j) {
            const auto& e=errors[j];
            out<<columns[j]<<','<<e.rms<<','<<e.maximum<<','<<e.systolic<<','<<e.diastolic<<'\n';
        }
        out.close();
    }
    if (power) {
        auto out=output(dir/"flux.csv");
        out<<"t,prox_w,dist_w,difference_w\n";
        for (std::size_t j=0;j<model.t.size();++j) {
            const auto a=power->proximal_w[j],b=power->distal_w[j];
            out<<model.t[j]<<','<<a<<','<<b<<','<<a-b<<'\n';
        }
        out.close();
    }
    if (speed) {
        auto out=output(dir/"scattering.csv");
        out<<"hz,loaded_r_re,loaded_r_im,loaded_t_re,loaded_t_im,symmetric_r_re,symmetric_r_im,"
             "symmetric_t_re,symmetric_t_im,condition,passivity_gain,channel_phase_bound_rad\n";
        for (const auto& b:bins) {
            out<<b.hz;
            for (auto z:{b.loaded_r,b.loaded_t,b.symmetric_r,b.symmetric_t}) complex_columns(out,z);
            for (auto v:{b.condition,b.passivity_gain,b.timing_phase_bound_rad}) {
                out<<',';
                if (v) out<<*v;
            }
            out<<'\n';
        }
        out.close();
    }
    if (stenosis) {
        auto out=output(dir/"stenosis.csv");
        out<<"t,q_m3_s,viscous_pa,separation_pa,predicted_pa,observed_pa,power_w\n";
        for (std::size_t i=0;i<model.t.size();++i) {
            const double q=model.channels[3][i],dp=loss.drop(q);
            if (!std::isfinite(dp*q) || !std::isfinite(dp)) throw std::overflow_error("stenosis overflow");
            out<<model.t[i]<<','<<q<<','<<loss.linear*q<<','<<loss.quadratic*q*std::abs(q)
               <<','<<dp<<','<<model.channels[0][i]-model.channels[2][i]<<','<<dp*q<<'\n';
        }
        out.close();
    }
    auto report=output(dir/"report.md");
    report<<"# Lesion analysis\n\nOne synchronized beat, "<<model.t.size()<<" samples, "
          <<1/model.dt<<" Hz. No smoothing or alignment. Proximal minus distal mean pressure = "
          <<drop(model)<<" Pa.\n\n";
    if (reference) report<<"Jin & Alastruey (2021), Eqs. 2.8-2.11. Fractions, signed extrema. "
        "Pressure RMS uses instantaneous reference pressure, flow RMS uses peak reference flow.\n\n";
    if (power) report<<"Fixed area at both ports = "<<*area<<" m^2, density "<<cfg.rho
        <<" kg/m^3. Mean flux difference = "<<power->mean_loss_w<<" W. "
        "Instantaneous differences include storage. Interpretation as dissipation requires a periodic "
        "branch-free segment with balanced mean flow.\n\n";
    if (stenosis) report<<"Signed quasi-steady loss from input proximal flow, Jin & Alastruey "
        "(2021) coefficients. Length "<<stenosis->length_m<<" m, area loss fraction "<<stenosis->area_loss
        <<", viscosity "<<stenosis->mu_pa_s<<" Pa s, Kt "<<stenosis->kt<<". "
        "Observed drop uses the input pressure channels. No fit, inertia, storage or propagation delay.\n\n";
    if (speed) {
        report<<"Linear pressure separation, common speed "<<*speed<<" m/s from "<<source
              <<". Rectangular DFT, "<<bins.size()<<" positive bins, relative floor "<<cfg.relative_floor
              <<". Loaded R and T include distal returns. ";
        if (symmetric) report<<"Symmetric estimates require linear reciprocal mirror symmetry. "
              "Passivity gain above one flags inconsistency. Ill-conditioned modes are left blank. ";
        if (cfg.timing_bound_s) report<<"Channel timing bound "<<*cfg.timing_bound_s
              <<" s. Phase bounds apply to individual channels only.";
        else report<<"No timing error bound supplied.";
        report<<'\n';
    }
    report.close();
    return 0;
} catch (const std::exception& e) {
    std::cerr<<"eon-lesion: "<<e.what()<<'\n';
    return 1;
}
