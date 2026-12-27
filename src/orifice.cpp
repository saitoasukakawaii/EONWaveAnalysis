#include "graph_linear.hpp"
#include "fft.hpp"
#include <bit>
#include <set>

namespace eon::wave {
namespace {
using Spectrum=std::vector<Complex>;
using Matrix=std::vector<Series>;

// One real DC value followed by Re, Im pairs and, for an even sampled
// grid, a final real Nyquist value. Use a two-sided norm for convergence.
Complex get(std::span<const double> x,std::size_t h) {
    return h?Complex{x[2*h-1],2*h<x.size()?x[2*h]:0.}:Complex{x[0]};
}
void add(std::span<double> x,std::size_t h,Complex v) {
    if (h) {
        x[2*h-1]+=v.real();
        if (2*h<x.size()) x[2*h]+=v.imag();
    } else x[0]+=v.real();
}
double norm(std::span<const double> x,std::size_t width) {
    double value=0;
    for (std::size_t i=0;i<x.size();++i) {
        const auto k=i%width;
        value=std::hypot(value,x[i]*(!k || (!(width%2) && k==width-1)?1.:std::numbers::sqrt2));
    }
    if (!std::isfinite(value)) throw std::overflow_error("non-finite harmonic balance residual");
    return value;
}

struct Projection {
    Spectrum drop,derivative;
    double mean_power{},omitted{};
};

Projection project(const detail::Transform& fft,std::span<const double> x,double coefficient,bool derivative) {
    const auto n=fft.size,high=x.size()/2;
    Spectrum p(n),d(derivative?n:0);
    p[0]=x[0];
    for (std::size_t h=1;h<=high;++h) {
        p[h]=get(x,h);
        p[n-h]=std::conj(p[h]);
    }
    fft.transform(p,true);
    double mean=0;
    for (std::size_t j=0;j<n;++j) {
        const double q=p[j].real(),r=coefficient*std::abs(q);
        if (derivative) d[j]=2*r/n;
        p[j]=q*r/n;
        mean+=q*p[j].real();
    }
    if (!std::isfinite(mean)) throw std::overflow_error("non-finite orifice power");
    fft.transform(p,false);
    if (derivative) fft.transform(d,false);
    p[0]=p[0].real();
    if (!(n%2)) p[n/2]=p[n/2].real();
    double tail=0;
    for (std::size_t h=high+1;h<n-high;++h) tail+=std::norm(p[h]);
    p.resize(high+1);
    return {std::move(p),std::move(d),mean,std::sqrt(tail)};
}

// Transfer from additional series pressure to actual hydraulic exchange.
// Only the nonlinear link currents are unknowns in the Newton iteration.
struct Balance {
    std::size_t nh,width,count;
    Series base,coefficient;
    detail::Transform fft;
    std::vector<Spectrum> transfer; // [frequency][response * count + driver]

    Balance(std::size_t frequencies,Series k,std::size_t samples)
        :nh(frequencies),width(samples?samples:2*nh-1),count(k.size()),base(width*count),coefficient(std::move(k)),
         fft(samples?samples:std::bit_ceil(std::max<std::size_t>(256,32*nh))),transfer(nh,Spectrum(count*count)) {}

    Series residual(const Series& x,Matrix* jac=nullptr) const {
        Series f=x;
        for (std::size_t i=0;i<x.size();++i) f[i]-=base[i];
        if (jac) {
            jac->assign(x.size(),Series(x.size()));
            for (std::size_t i=0;i<x.size();++i) (*jac)[i][i]=1;
        }
        for (std::size_t j=0;j<count;++j) {
            const auto loss=project(fft,std::span(x).subspan(j*width,width),coefficient[j],jac!=nullptr);
            for (std::size_t i=0;i<count;++i) for (std::size_t h=0;h<nh;++h) {
                const Complex y=transfer[h][i*count+j];
                add(std::span(f).subspan(i*width,width),h,-y*loss.drop[h]);
                if (!jac) continue;
                const auto update=[&](std::size_t col,Complex derivative) {
                    const auto v=y*derivative;
                    (*jac)[i*width+(h?2*h-1:0)][j*width+col]-=v.real();
                    if (h && 2*h<width) (*jac)[i*width+2*h][j*width+col]-=v.imag();
                };
                // A real waveform has conjugate negative frequencies.
                // The derivative of K|q|q is 2K|q|, hence convolution.
                const auto& d=loss.derivative;
                update(0,d[h]);
                for (std::size_t k=1;k<nh;++k) {
                    const auto minus=d[(h+fft.size-k)%fft.size];
                    if (2*k==width) {
                        update(2*k-1,minus);
                        continue;
                    }
                    const auto plus=d[h+k];
                    update(2*k-1,minus+plus);
                    update(2*k,Complex{0,1}*(minus-plus));
                }
            }
        }
        return f;
    }

    Series solve(GraphCycleResult& result) const {
        auto x=base;
        const double scale=norm(base,width);
        if (scale==0) return x;
        for (unsigned iteration=0;iteration<=48;++iteration) {
            Matrix jac;
            auto f=residual(x,&jac);
            const double before=norm(f,width);
            if (before<=5.e-12*scale) {
                result.iterations=iteration;
                result.relative_flow_residual=before/scale;
                return x;
            }
            if (iteration==48) break;
            double error=0;
            const auto step=detail::dense_solve(jac,f,error);
            Series trial(x.size());
            double step_size=1.;
            for (;;) {
                for (std::size_t i=0;i<trial.size();++i) trial[i]=x[i]-step_size*step[i];
                if (norm(residual(trial),width)<before) break;
                step_size*=.5;
                if (step_size<1e-8) throw std::runtime_error("orifice line search failed");
            }
            x.swap(trial);
        }
        throw std::runtime_error("orifice harmonic balance did not converge");
    }
};

detail::Symbol symbol(GraphTimeGrid grid,double period,std::size_t h) {
    if (grid.symbol==TimeSymbol::continuous) return detail::continuous(h/period);
    const auto n=grid.samples;
    const double dt=period/n;
    const bool nyquist=2*h==n;
    const double half=std::numbers::pi*h/n;
    const double real=nyquist?2.:2*std::sin(half)*std::sin(half);
    const double imag=nyquist?0.:std::sin(2*half);
    // Re(BDF2)=(1-cos(theta))^2. Avoid cancellation at small theta.
    const Complex s=grid.symbol==TimeSymbol::backward_euler?Complex{real,imag}:
                    Complex{real*real,imag*(1.+real)};
    return {s/dt,(!h || nyquist)?1.:2.};
}
} // namespace

GraphCycleResult solve_graph_cycle(const Graph& g,double period,std::span<const std::vector<Complex>> input,
                                  std::span<const Orifice> openings,double reference,GraphTimeGrid grid) {
    if (!(period>0 && std::isfinite(period)) || input.empty() ||
        std::any_of(input[0].begin(),input[0].end(),[](Complex v){return v.imag()!=0.;}))
        throw std::invalid_argument("expected a positive period and real DC input");
    const auto nh=input.size(),n=openings.size();
    const auto samples=grid.samples;
    if (grid.symbol==TimeSymbol::continuous) {
        if (samples) throw std::invalid_argument("continuous symbol does not take a step count");
    } else if ((grid.symbol!=TimeSymbol::backward_euler && grid.symbol!=TimeSymbol::bdf2) ||
               samples<3 || nh!=samples/2+1 || !(period/samples>0) ||
               (!(samples%2) && std::any_of(input.back().begin(),input.back().end(),
                                           [](Complex v){return v.imag()!=0.;}))) {
        throw std::invalid_argument("discrete symbols require all bins and a real Nyquist value");
    }
    if (n && (samples?n>1024/samples:(nh>512 || n>1024/(2*nh-1))))
        throw std::invalid_argument("orifice solve supports up to 1024 real flow coefficients");
    std::set<std::string> seen;
    std::vector<std::size_t> index;
    Series k;
    for (const auto& hole:openings) {
        const auto it=std::find_if(g.links.begin(),g.links.end(),[&](const auto& l){return l.id==hole.id;});
        const double area=hole.area_m2*hole.discharge_coefficient;
        if (it==g.links.end() || !(it->resistance>0) || !seen.insert(hole.id).second ||
            !(hole.area_m2>0 && hole.discharge_coefficient>0 && hole.discharge_coefficient<=1. &&
              std::isfinite(area) && area>0))
            throw std::invalid_argument("expected one positive orifice area and 0 < Cd <= 1 per hydraulic link");
        index.push_back(it-g.links.begin());
        k.push_back(.5*g.rho/area/area);
        if (!(k.back()>0 && std::isfinite(k.back()))) throw std::invalid_argument("invalid orifice coefficient");
    }
    GraphCycleResult result;
    if (!n) {
        for (std::size_t h=0;h<nh;++h) {
            const double hz=h/period;
            result.bins.push_back({hz,input[h],detail::graph_with_drops(g,symbol(grid,period,h),input[h],reference,{})});
        }
        return result;
    }
    Balance model(nh,k,samples);
    result.quadrature_samples=model.fft.size;
    Spectrum drops(g.links.size());
    for (std::size_t h=0;h<nh;++h) {
        const double hz=h/period;
        auto base=detail::graph_with_drops(g,symbol(grid,period,h),input[h],reference,{},index,model.transfer[h]);
        const auto& bin=result.bins.emplace_back(GraphBin{hz,input[h],std::move(base)});
        for (std::size_t j=0;j<n;++j)
            add(std::span(model.base).subspan(j*model.width,model.width),h,bin.response.links[index[j]].exchange);
    }
    const auto x=model.solve(result);
    for (std::size_t j=0;j<n;++j) {
        auto loss=project(model.fft,std::span(x).subspan(j*model.width,model.width),k[j],false);
        result.openings.push_back({openings[j].id,std::move(loss.drop),0.,0.,0.});
    }
    // Recover the whole graph with the original injections, including
    // power and mass checks after subtracting the pressure-source currents.
    Series actual(x.size());
    for (std::size_t h=0;h<nh;++h) {
        auto& bin=result.bins[h];
        for (std::size_t j=0;j<n;++j) drops[index[j]]=result.openings[j].pressure_drop_pa[h];
        bin.response=detail::graph_with_drops(g,symbol(grid,period,h),bin.source,reference,drops);
        for (std::size_t j=0;j<n;++j)
            add(std::span(actual).subspan(j*model.width,model.width),h,bin.response.links[index[j]].exchange);
    }
    for (std::size_t j=0;j<n;++j) {
        auto& info=result.openings[j];
        const auto loss=project(model.fft,std::span(actual).subspan(j*model.width,model.width),k[j],false);
        info.mean_power_w=loss.mean_power;
        info.omitted_rms_pa=loss.omitted;
        double e=0;
        for (std::size_t h=0;h<nh;++h)
            e+=symbol(grid,period,h).weight*std::norm(loss.drop[h]-info.pressure_drop_pa[h]);
        info.projected_error_pa=std::sqrt(e);
        if (!std::isfinite(info.projected_error_pa+info.omitted_rms_pa))
            throw std::overflow_error("non-finite orifice residual");
    }
    for (std::size_t i=0;i<actual.size();++i) actual[i]-=x[i];
    const double discrepancy=norm(actual,model.width),scale=norm(model.base,model.width);
    if (discrepancy>1e-8*scale) throw std::runtime_error("inconsistent recovered orifice flow");
    if (scale) result.relative_flow_residual=std::max(result.relative_flow_residual,discrepancy/scale);
    return result;
}
} // namespace eon::wave
