#include <eonwave/dispersive.hpp>
#include <algorithm>
#include <bit>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <unordered_map>

namespace eon::wave {
namespace {
using Spectrum=std::vector<Complex>;
constexpr double pi=std::numbers::pi;
void require(bool valid,const char* message) {
    if (!valid) throw std::invalid_argument(message);
}
void check(double x) {
    if (!std::isfinite(x)) throw std::overflow_error("nonfinite dispersive solution");
}

// Cauchy contour for BDF2 convolution quadrature. The contour is inside
// the unit circle to suppress wrap-around. Store just the real FFT half.
struct Contour {
    std::size_t size, stride;
    Spectrum roots,work;
    double log_radius;
    Contour(std::size_t steps,std::size_t substeps)
        :size(std::bit_ceil(4*steps)),stride(substeps),roots(size/2+1),work(size),
         log_radius(-30./size) {
        for (std::size_t i=0;i<roots.size();++i) roots[i]=std::polar(1.,-2*pi*i/size);
        roots.back()=-1.;
    }
    void transform(bool inverse) {
        for (std::size_t i=1,j=0;i<size;++i) {
            auto bit=size/2;
            for (;j&bit;bit>>=1) j^=bit;
            j^=bit;
            if (i<j) std::swap(work[i],work[j]);
        }
        for (std::size_t half=1;half<size;half*=2) {
            const auto jump=size/(2*half);
            for (std::size_t start=0;start<size;start+=2*half)
                for (std::size_t i=0;i<half;++i) {
                    const auto w=roots[i*jump];
                    const auto a=work[start+i],b=work[start+i+half]*(inverse?std::conj(w):w);
                    work[start+i]=a+b;
                    work[start+i+half]=a-b;
                }
        }
    }
    Spectrum forward(std::span<const double> x) {
        for (std::size_t k=0;k<=(x.size()-1)*stride;++k) {
            const auto j=k/stride;
            work[k]=std::exp(log_radius*k)*std::lerp(x[j],x[std::min(j+1,x.size()-1)],double(k%stride)/stride);
        }
        transform(false);
        return {work.begin(),work.begin()+roots.size()};
    }
    Series inverse(const Spectrum& values,std::size_t count) {
        std::copy(values.begin(),values.end(),work.begin());
        for (std::size_t j=1;j<size/2;++j) work[size-j]=std::conj(values[j]);
        transform(true);
        Series out(count);
        for (std::size_t j=0;j<count;++j) {
            out[j]=work[j*stride].real()*std::exp(-log_radius*(j*stride))/size;
            check(out[j]);
        }
        return out;
    }
};
struct Channels {
    Spectrum f,b,q;
    explicit Channels(std::size_t bins):f(bins),b(bins),q(bins) {}
    void put(std::size_t k,Complex pf,Complex pb,Complex y) {
        f[k]=pf; b[k]=pb; q[k]=(pf-pb)*y;
        check(std::abs(pf)+std::abs(pb)+std::abs(q[k]));
    }
    Reconstructed decode(Contour& grid,std::size_t n) const {
        return {grid.inverse(f,n),grid.inverse(b,n),grid.inverse(q,n),{}};
    }
};
struct Segment {
    std::size_t parent{};
    double length{},inertance{},compliance{},friction{},tau{};
    bool leaf=true;
    const RCR* rcr=nullptr;
    double resistance{};
    Complex y,h,reflection;
};
struct State {
    Complex load{},r{},denom{},forward{},pressure{};
};
struct Probe {
    Complex outward,inward;
};
} // namespace

DispersiveTrace track_dispersive(std::span<const Station> tree,std::span<const RCR> loads,
                                 std::span<const double> drive,double dt,const DispersiveSettings& opt) {
    const auto& model=opt.model;
    const auto n=tree.size(),count=drive.size();
    require(n>=2 && count>=2 && opt.fraction>=0 && opt.fraction<=1 &&
            dt>0 && std::isfinite(count*dt) && std::abs(opt.inlet_reflection)<=1,
            "invalid probe, inlet or time grid");
    require(model.viscosity>=0 && model.profile>=0 && model.wall_time_s>=0 &&
            std::isfinite(model.viscosity+model.profile+model.wall_time_s) && model.outflow_pa==0,
            "expected nonnegative wall time, viscosity and profile, and zero reference pressure");
    require(opt.substeps>0 && opt.substeps<=((std::size_t{1}<<26)-1)/(count-1),
            "invalid substeps or dispersive record too large");
    for (double x:drive) check(x);
    scatter(tree,model.rho);
    std::unordered_map<std::string,std::size_t> ids;
    std::vector<Segment> tubes(n);
    std::vector<std::size_t> outlets;
    for (std::size_t i=1;i<n;++i) {
        const auto& e=tree[i];
        ids.emplace(e.id,i);
        auto& t=tubes[i];
        t.parent=*e.parent;
        require(t.parent || i==1,"expected one inlet edge");
        tubes[t.parent].leaf=false;
        t.length=e.length_m;
        const auto a=e.vessel.area_m2,c=e.vessel.speed_m_s;
        t.inertance=model.rho/a;
        t.compliance=1/(t.inertance*c*c);
        t.friction=2*pi*(model.profile+2)*model.viscosity/(a*a);
        t.tau=model.wall_time_s;
        t.resistance=e.load.value_or(0);
    }
    require(ids.contains(opt.probe),"unknown dispersive probe");
    const auto probe=ids.at(opt.probe);
    for (const auto& [id,tau]:model.wall_overrides_s) {
        require(ids.contains(id) && tau>=0 && std::isfinite(tau),"invalid wall segment or time");
        tubes[ids.at(id)].tau=tau;
    }
    for (const auto& r:loads) {
        r.impedance(0);
        require(ids.contains(r.id),"unknown RCR site");
        auto& t=tubes[ids.at(r.id)];
        require(t.leaf && !t.rcr && !tree[ids.at(r.id)].load,"duplicate or misplaced RCR");
        t.rcr=&r;
    }
    for (std::size_t i=1;i<n;++i) if (tubes[i].leaf) {
        require(tubes[i].rcr || tubes[i].resistance>0,"missing positive terminal load");
        outlets.push_back(i);
    }

    const auto step=dt/opt.substeps;
    Contour grid((count-1)*opt.substeps+1,opt.substeps);
    const auto bins=grid.roots.size();
    auto source=grid.forward(drive);
    Channels total(bins),conduit(bins),single(bins);
    std::vector<Channels> last;
    if (opt.reflections) for (std::size_t j=0;j<outlets.size();++j) last.emplace_back(bins);
    std::vector<State> active(n),absorbing(n);
    std::vector<Probe> weight(n);
    const double inlet=opt.prescribed_flow?1:opt.inlet_reflection;
    const double radius=std::exp(grid.log_radius);
    for (std::size_t k=0;k<bins;++k) {
        const auto u=1.-radius*grid.roots[k];
        const auto s=u*(1.+.5*u)/step;
        Complex prefix,suffix;
        for (std::size_t i=1;i<n;++i) {
            auto& t=tubes[i];
            const auto shunt=s*t.compliance/(1.+s*t.tau);
            const auto gamma=std::sqrt((t.friction+s*t.inertance)*shunt);
            t.y=shunt/gamma;
            t.h=std::exp(-gamma*t.length);
            check(std::abs(t.y)+std::abs(t.h));
            if (i==probe) {
                prefix=std::exp(-gamma*(t.length*opt.fraction));
                suffix=std::exp(-gamma*(t.length*(1-opt.fraction)));
            }
            if (t.leaf) {
                const auto* r=t.rcr;
                const Complex load=r?r->proximal+r->distal/(1.+s*r->distal*r->compliance):Complex{t.resistance};
                t.reflection=(load*t.y-1.)/(load*t.y+1.);
            }
        }
        if (opt.prescribed_flow) source[k]/=tubes[1].y;
        const auto& p=tubes[probe];
        // For a distal reflection r, B_prox = h^2 r F_prox. Eliminate
        // branches upward by their input admittance, then descend for F.
        auto solve=[&](std::vector<State>& v,bool matched,Channels& channel) {
            std::fill(v.begin(),v.end(),State{});
            for (std::size_t i=n;i-- > 1;) {
                auto& a=v[i];
                const auto& t=tubes[i];
                a.r=t.leaf?(matched?Complex{}:t.reflection):(t.y-a.load)/(t.y+a.load);
                const auto back=t.h*t.h*a.r;
                a.denom=1.+back;
                v[t.parent].load+=t.y*(1.-back)/a.denom;
            }
            for (std::size_t i=1;i<n;++i) {
                auto& a=v[i];
                const auto& t=tubes[i];
                a.forward=i==1?source[k]/(1.-inlet*t.h*t.h*a.r):v[t.parent].pressure/a.denom;
                a.pressure=t.h*(1.+a.r)*a.forward;
            }
            const auto& a=v[probe];
            channel.put(k,prefix*a.forward,suffix*a.r*p.h*a.forward,p.y);
        };
        solve(active,false,total);
        solve(absorbing,true,conduit);

        // An outlet emission e adds to distal B = r F + e. Transport
        // sensitivities in the absorbing network, once for all outlets.
        // First differentiate the probe's F_prox back through its ancestors.
        std::fill(weight.begin(),weight.end(),Probe{});
        Probe slope{prefix,suffix*p.h*absorbing[probe].r};
        weight[probe]={0.,suffix};
        for (auto i=probe;i;i=tubes[i].parent) {
            const auto& t=tubes[i];
            const auto& a=absorbing[i];
            const auto factor=i==1?inlet*t.h/(1.-inlet*t.h*t.h*a.r):-t.h/a.denom;
            weight[i].outward+=slope.outward*factor;
            weight[i].inward+=slope.inward*factor;
            if (i==1) break;
            const auto parent=t.parent;
            slope.outward/=a.denom;
            slope.inward/=a.denom;
            weight[parent].outward+=slope.outward;
            weight[parent].inward+=slope.inward;
            const auto gain=tubes[parent].h*(1.+absorbing[parent].r);
            slope.outward*=gain;
            slope.inward*=gain;
        }
        // A daughter emission changes the parent's effective distal
        // emission by 2 Y_d h_d / ((1+h_d^2 r_d)(Y_p+sum Y_in)).
        for (std::size_t i=2;i<n;++i) {
            const auto& t=tubes[i];
            const auto parent=t.parent;
            const auto gain=2.*t.y*t.h/(absorbing[i].denom*(tubes[parent].y+absorbing[parent].load));
            weight[i].outward+=gain*weight[parent].outward;
            weight[i].inward+=gain*weight[parent].inward;
        }
        Complex f{},b{};
        for (std::size_t j=0;j<outlets.size();++j) {
            const auto i=outlets[j];
            const auto gain=tubes[i].reflection*tubes[i].h;
            const auto first=gain*absorbing[i].forward;
            f+=weight[i].outward*first;
            b+=weight[i].inward*first;
            if (opt.reflections) {
                const auto emission=gain*active[i].forward;
                last[j].put(k,weight[i].outward*emission,weight[i].inward*emission,p.y);
            }
        }
        single.put(k,f,b,p.y);
    }
    DispersiveTrace result{grid.size,grid.inverse(source,count),total.decode(grid,count),
                           conduit.decode(grid,count),single.decode(grid,count),{},{}};
    for (auto field:{&Reconstructed::pf,&Reconstructed::pb,&Reconstructed::q}) {
        auto& v=result.repeated.*field;
        v.resize(count);
        for (std::size_t j=0;j<count;++j) {
            v[j]=(result.total.*field)[j]-(result.conduit.*field)[j]-(result.single.*field)[j];
            check(v[j]);
        }
    }
    for (std::size_t i=0;i<last.size();++i)
        result.terminals.push_back({outlets[i],last[i].decode(grid,count)});
    return result;
}
} // namespace eon::wave
