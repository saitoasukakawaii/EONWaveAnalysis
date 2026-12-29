#include <eonwave/harmonic_balance.hpp>
#include "forced_tree.hpp"
#include "balance_budget.hpp"
#include "gauss6.hpp"
#include "propagation.hpp"
#include <algorithm>
#include <bit>
#include <cmath>
#include <deque>
#include <limits>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace eon::wave {
namespace {
using namespace detail::perturbation;
using detail::Transform;
using Modes=std::span<const Complex>;
namespace gauss=detail::gauss6;

// Estimate dominant allocations before building the linear tree, then
// refine the estimate after partitioning and before any grid promotion.
// A retained history stores a residual, its image and one QR column.
double workspace(const BalanceSettings& settings,std::size_t stations,std::size_t count,
                 std::size_t panels,std::size_t samples) {
    const auto m=std::min(settings.history,settings.iterations-1);
    const double points=6.*panels+3.*(stations-1);
    const double state=2.*sizeof(Complex)*count*points;
    const double bytes=(8.+3.*m)*state+(settings.probe_tail?3072.:2048.)*stations*count+512.*samples;
    if (bytes>=static_cast<double>(std::numeric_limits<std::size_t>::max()))
        throw std::invalid_argument("harmonic balance workspace size overflow");
    const double mib=bytes/(1024.*1024.);
    if (settings.max_workspace_mib && mib>settings.max_workspace_mib) {
        std::ostringstream msg;
        msg<<"estimated harmonic balance workspace "<<std::ceil(mib)<<" MiB exceeds "
           <<settings.max_workspace_mib<<" MiB; reduce the band, refinement or history";
        throw std::invalid_argument(msg.str());
    }
    return mib;
}

// State at every Gauss point and each start, middle and end. Store the
// dimensionless spectra d=2(sqrt(A/A*)-1), q=Q/(A*c*) including DC.
struct Section {
    std::size_t offset,panels;
    double dx;
    std::size_t boundary() const {return 6*panels;}
    double position(std::size_t point) const {
        return balance_position(panels,dx,point);
    }
};
struct Layout {
    std::size_t count,panels{};
    std::vector<Section> segments;
    Spectrum initial;

    Layout(const PeriodicSolution& linear,std::span<const Station> tree,const LinearModel& model,
           const Transform& grid,const BalanceSettings& settings):count(linear.bins.size()),segments(tree.size()) {
        const auto refinement=settings.refinement;
        std::size_t size=0;
        for (std::size_t i=1;i<tree.size();++i) {
            Tube t(linear,grid,tree,model,i);
            t.partition();
            if (t.scales.panels_per_half>1000000/refinement)
                throw std::invalid_argument("excessive balance panel count");
            const std::size_t n=2*t.scales.panels_per_half*refinement;
            if (6*n+3>(initial.max_size()-size)/count/2)
                throw std::invalid_argument("harmonic balance mesh size overflow");
            segments[i]={size,n,t.length/n};
            size+=2*count*(6*n+3);
            panels+=n;
        }
        workspace(settings,tree.size(),count,panels,grid.size);
        initial.reserve(size);
        for (std::size_t i=1;i<tree.size();++i) {
            Tube t(linear,grid,tree,model,i);
            const auto& section=segments[i];
            auto point=[&](double x) {
                auto [q,p]=t.modes(x);
                for (std::size_t h=0;h<count;++h)
                    initial.push_back(elastic_part(p[h],linear.bins[h].hz,linear.bins[h].fields[i]));
                for (auto v:q) initial.push_back(v/(t.area*t.speed));
            };
            for (std::size_t m=0;m<section.panels;++m)
                for (auto a:gauss::x) point((m+a)*section.dx);
            point(0.);
            point(t.length/2);
            point(t.length);
        }
    }
};

// Transform two real signals at a time. For Z = FFT(a + i b), the spectra
// are (Z_h + conj Z_-h)/2 and (Z_h - conj Z_-h)/(2i). The paired signals
// have the same units. Keep the real DC of each signal separate.
class ProductsGrid {
    Spectrum pressure,flow;
public:
    explicit ProductsGrid(std::size_t samples):pressure(samples),flow(samples) {}

    static std::pair<Complex,Complex> modes(const Spectrum& z,std::size_t h) {
        if (!h) return {z[0].real(),z[0].imag()};
        const auto mirror=std::conj(z[z.size()-h]);
        return {.5*(z[h]+mirror),Complex{0.,-.5}*(z[h]-mirror)};
    }
    auto boundary(std::size_t h) const {return modes(pressure,h);}
    auto momentum(std::size_t h) const {return modes(flow,h);}

    void evaluate(const Tube& t,Modes state,BalanceStep& report,const Section& section,std::size_t point) {
        const auto n=t.linear.bins.size(),samples=t.grid.size;
        const bool interior=point<section.boundary();
        const auto reject=[&](const char* reason,std::size_t j,double radius,double q) {
            std::ostringstream msg;
            msg<<reason<<" at "<<t.segment.id<<" x="<<section.position(point)
               <<" m, phase "<<j<<'/'<<samples<<", radius ratio "<<radius<<", scaled flow "<<q;
            throw std::domain_error(msg.str());
        };
        std::fill(pressure.begin(),pressure.end(),Complex{});
        for (std::size_t h=1;h<n;++h) {
            const Complex iq{-state[n+h].imag(),state[n+h].real()};
            pressure[h]=state[h]+iq;
            pressure[samples-h]=std::conj(state[h]-iq);
        }
        t.grid.transform(pressure,true);
        const auto k=.5*t.stiffness/samples,w=.25*t.stiffness/samples,scale=t.area*t.speed/samples;
        for (std::size_t j=0;j<samples;++j) {
            const double d=state[0].real()+pressure[j].real();
            const double q=state[n].real()+pressure[j].imag();
            const double radius=1+.5*d;
            if (!(radius>0 && std::isfinite(radius)))
                reject("nonpositive balance radius",j,radius,q);
            const double inverse=1/(radius*radius);
            const double v=q*inverse;
            const double ratio=std::abs(v)/std::sqrt(radius);
            if (!(ratio<1.)) reject("non-subcritical balance state",j,radius,q);
            report.min_radius_ratio=std::min(report.min_radius_ratio,radius);
            report.max_speed_ratio=std::max(report.max_speed_ratio,ratio);
            pressure[j]={k*v*v,w*d*d};
            // Factor the exact rational differences to avoid subtracting
            // nearly equal velocities for small pulses.
            if (interior) {
                const double inertia=scale*v*d*(1+.25*d);
                flow[j]={inertia,inertia*(1+inverse)};
            }
        }
        t.grid.transform(pressure,false);
        if (interior) t.grid.transform(flow,false);
    }
};

// Dimensioned source integrals at one collocation point. The exponential
// integrating factor is local to a panel, in both directions.
struct Forcing {
    Waves emitted;
    Complex kinetic;
};
using Integrals=std::vector<Forcing>;

// Panel factors depend on geometry and frequency, never on the iterate.
// Store only the six decaying factors. Symmetry of the nodes gives
// exp(gamma*x_j) = exp(-gamma*x_(5-j)) / exp(-gamma).
struct Kernel {
    struct Mode {
        std::array<Complex,6> local;
        Complex scale;
    };
    std::vector<Mode> modes;
    Spectrum propagation; // exp(-gamma*k*dx), k = 1,...,panels/2

    void radiate(std::size_t j,std::size_t h,Complex fp,Complex zfq,Waves& emitted,Edge& edge) const {
        const auto half=propagation.size()/modes.size();
        const auto m=j/6,k=j%6;
        const auto& wave=modes[h];
        auto& out=m<half?edge.left:edge.right;
        emitted.forward=wave.scale*wave.local[5-k]*(fp+zfq);
        emitted.backward=-wave.scale*wave.local[k]*(fp-zfq);
        out.forward+=gauss::weight[k]*propagation[(half-1-m%half)*modes.size()+h]*emitted.forward;
        out.backward+=gauss::weight[k]*propagation[(m%half)*modes.size()+h]*emitted.backward;
    }
};

std::vector<Kernel> kernels(const PeriodicSolution& linear,const Layout& mesh) {
    std::vector<Kernel> result(mesh.segments.size());
    const auto count=linear.bins.size();
    for (std::size_t i=1;i<result.size();++i) {
        auto& k=result[i];
        const auto& s=mesh.segments[i];
        k.modes.resize(count);
        k.propagation.resize(count*(s.panels/2));
        for (std::size_t h=0;h<count;++h) {
            if (!linear.bins[h].hz) continue;
            const auto g=linear.bins[h].fields[i].propagation->gamma*s.dx;
            for (std::size_t j=0;j<6;++j) k.modes[h].local[j]=std::exp(-g*gauss::x[j]);
            for (std::size_t m=0;m<s.panels/2;++m)
                k.propagation[m*count+h]=std::exp(-g*double(m+1));
            k.modes[h].scale=.5*s.dx/k.propagation[h];
        }
    }
    return result;
}

// Evaluate the nonlinear terms from the retained state. The target can
// be the original band starting at DC or the next band starting at H+1.
void emit(const Tube& t,const Section& s,const Kernel& kernel,Modes state,std::vector<Edge>& edges,
          Integrals& forces,BalanceStep& report,ProductsGrid& products,const PeriodicSolution& target,
          std::size_t first=0) {
    const auto n=edges.size(),stride=2*t.linear.bins.size();
    auto at=[&](std::size_t j) {return state.subspan(s.offset+stride*j,stride);};
    for (int j=0;j<3;++j) {
        products.evaluate(t,at(s.boundary()+j),report,s,s.boundary()+j);
        for (std::size_t h=0;h<n;++h) {
            auto& e=edges[h];
            const auto [k,w]=products.boundary(first+h);
            if (j==0) {e.k_start=k; e.wall_start=w;}
            if (j==1) {e.k_mid=k; e.wall_mid=w;}
            if (j==2) {e.k_end=k; e.wall_end=w;}
        }
    }
    forces.resize(s.boundary()*n);
    for (std::size_t j=0;j<s.boundary();++j) {
        products.evaluate(t,at(j),report,s,j);
        for (std::size_t h=0;h<n;++h) {
            const auto& bin=target.bins[h];
            const auto& field=bin.fields[t.i];
            const Complex iw{0.,2*std::numbers::pi*bin.hz};
            const auto [inertia,drag]=products.momentum(first+h);
            const auto [kinetic,wall]=products.boundary(first+h);
            const auto fp=(t.rho/t.area)*iw*inertia+t.resistance*drag;
            auto& f=forces[n*j+h];
            f.kinetic=kinetic;
            if (first+h==0) {
                f.emitted.forward=s.dx*fp;
                auto& out=j/6<s.panels/2?edges[h].left:edges[h].right;
                out.forward+=gauss::weight[j%6]*f.emitted.forward;
                continue;
            }
            const auto k=elastic_part(f.kinetic,bin.hz,field);
            const auto fq=iw*(t.area/t.stiffness)*(k-wall);
            const auto& wave=*field.propagation;
            kernel.radiate(j,h,fp,wave.zc*fq,f.emitted,edges[h]);
        }
    }
}

// Reconstruct both incoming increments at the Gauss points. At DC the
// incident pair stores the proximal total pressure and constant flow.
void recover(const Tube& t,const Section& s,const Kernel& kernel,const Integrals& forces,std::span<const Waves> incident,
             const Edge& dc,const std::vector<SecondOrderBin>& bins,Spectrum& next,bool add=false) {
    const auto n=bins.size();
    const double scale=t.area*t.speed;
    for (std::size_t h=add?1:0;h<n;++h) {
        const auto& bin=bins[h];
        const auto& linear=t.linear.bins[h].fields[t.i];
        const auto& v=bin.fields[t.i];
        const auto at=[&](std::size_t j) {return s.offset+2*n*j+h;};
        const auto strain=[&](Complex p) {return elastic_part(p/t.stiffness,bin.hz,linear);};
        auto front=incident[h].forward,back=incident[h].backward;
        const auto end=[&](int j,Complex p,Complex q) {
            const auto k=at(s.boundary()+j);
            if (h && !add) next[k]=strain(p);
            else next[k]+=strain(p); // linear DC gradient already in mesh.initial
            if (add) next[k+n]+=q/scale;
            else next[k+n]=q/scale;
        };
        if (h) {
            end(0,v.start_p,v.start_q);
            end(1,v.mid_p,v.mid_q);
            end(2,v.p,v.q);
        } else {
            // Use local DC increments just as at the Gauss points. Subtracting
            // the absolute midpoint pressure from the reported static pressures
            // would feed the outlet pressure's rounding error into all modes.
            const auto loss=t.resistance*(.5*t.length)*back;
            const auto middle=front-loss+dc.left.forward;
            end(0,front-dc.k_start,v.start_q);
            end(1,middle-dc.k_mid,v.mid_q);
            end(2,middle-loss+dc.right.forward-dc.k_end,v.q);
        }
        const auto g=kernel.propagation[h];
        for (std::size_t m=0;m<s.panels;++m) {
            const auto left=6*m,right=6*(s.panels-m)-1;
            auto upstream=[&](int k) {return forces[(left+k)*n+h].emitted.forward;};
            auto downstream=[&](int k) {return forces[(right-k)*n+h].emitted.backward;};
            for (int j=0;j<6;++j) {
                const auto a=at(left+j),b=at(right-j);
                auto f=front,r=back;
                for (int k=0;k<6;++k) {
                    f+=gauss::partial[j][k]*upstream(k);
                    if (h) r+=gauss::partial[j][k]*downstream(k);
                }
                const auto kinetic=forces[(left+j)*n+h].kinetic;
                if (!h) {
                    next[a]+=strain(f-s.dx*gauss::x[j]*t.resistance*back-kinetic);
                    next[a+n]+=back/scale;
                } else {
                    const auto factor=kernel.modes[h].local[j];
                    const auto impedance=linear.propagation->zc*scale;
                    next[a]+=strain(factor*f-kinetic);
                    next[b]+=strain(factor*r);
                    next[a+n]+=factor*f/impedance;
                    next[b+n]-=factor*r/impedance;
                }
            }
            for (int j=0;j<6;++j) {
                front+=gauss::weight[j]*upstream(j);
                if (h) back+=gauss::weight[j]*downstream(j);
            }
            if (!h) front-=s.dx*t.resistance*back;
            else {front*=g; back*=g;}
        }
    }
}

double peak_norm(Modes v,std::size_t count,std::size_t* where=nullptr) {
    double peak=0.;
    for (std::size_t i=0;i<v.size();i+=count) {
        double sum=std::norm(v[i]);
        for (std::size_t h=1;h<count;++h) sum+=2*std::norm(v[i+h]);
        if (!std::isfinite(sum)) throw std::overflow_error("invalid balance residual");
        if (sum>peak) {
            peak=sum;
            if (where) *where=i;
        }
    }
    return std::sqrt(peak);
}

BalancePeak locate_residual(const Layout& mesh,Modes residual,std::size_t offset) {
    const auto it=std::upper_bound(mesh.segments.begin()+1,mesh.segments.end(),offset,
        [](std::size_t index,const Section& section) {return index<section.offset;});
    const auto i=std::size_t(it-mesh.segments.begin()-1);
    const auto& s=mesh.segments[i];
    const auto channel=(offset-s.offset)/mesh.count,j=channel/2;
    std::size_t dominant=0;
    double largest=0.,total=0.;
    for (std::size_t h=0;h<mesh.count;++h) {
        const double power=(h?2.:1.)*std::norm(residual[offset+h]);
        total+=power;
        if (power>largest) {largest=power; dominant=h;}
    }
    return {i,s.position(j),channel%2!=0,dominant,largest/total};
}

void describe_peak(std::ostream& msg,const BalanceStep& step,std::span<const Station> tree) {
    if (!step.peak) return;
    const auto& p=*step.peak;
    msg<<", largest defect in "<<(p.flow?"q":"d")<<" at "<<tree[p.station].id
       <<" x="<<p.distance_m<<" m, dominant h="<<p.dominant_h
       <<" ("<<100.*p.energy_fraction<<"% of local squared defect)";
}

struct Evaluation {
    Spectrum value,residual;
    BalanceStep info{0.,std::numeric_limits<double>::infinity(),0.};
};

struct Problem {
    std::span<const Station> tree;
    std::span<const RCR> loads;
    const LinearModel& model;
    const PeriodicSolution& linear;
    Layout mesh;
    double scale;
    std::vector<Kernel> physical=kernels(linear,mesh);

    Evaluation evaluate(const Transform& grid,Modes x,std::vector<SecondOrderBin>& bins) const {
        Evaluation result;
        result.info.product_samples=grid.size;
        ProductsGrid products(grid.size);
        const auto n=tree.size(),count=mesh.count;
        ForcedTree system(n,count);
        Incident ports(n,std::vector<Waves>(count));
        std::vector<Integrals> forces(n);
        for (std::size_t i=1;i<n;++i) {
            Tube t(linear,grid,tree,model,i);
            system.resistance[i]=t.resistance;
            system.compliance[i]=t.area/t.stiffness;
            emit(t,mesh.segments[i],physical[i],x,system.edges[i],forces[i],result.info,products,linear);
        }
        system.solve(linear,tree,loads,bins,count,&ports);
        result.value=mesh.initial;
        for (std::size_t i=1;i<n;++i) {
            Tube t(linear,grid,tree,model,i);
            recover(t,mesh.segments[i],physical[i],forces[i],ports[i],system.edges[i][0],bins,result.value);
        }
        result.residual.resize(x.size());
        for (std::size_t j=0;j<x.size();++j) result.residual[j]=result.value[j]-x[j];
        std::size_t offset{};
        const auto peak=peak_norm(result.residual,count,&offset);
        result.info.relative_residual=peak/scale;
        if (peak>0) result.info.peak=locate_residual(mesh,result.residual,offset);
        return result;
    }
};

// First unshifted update of the zero-extended state in H+1,...,2H.
// Keep the original spatial nodes and external drive fixed. The products
// already live on the doubled verification grid, independent of the input
// sampling rate. No extrapolation of the measured inflow is involved.
std::vector<SecondOrderBin> probe_tail(const Problem& problem,const Transform& grid,Modes state) {
    const auto count=problem.mesh.count-1,n=problem.tree.size();
    const auto& linear=problem.linear;
    PeriodicSolution band{linear.dt,linear.samples,{}};
    ForcedTree system(n,count);
    band.bins.reserve(count);
    for (std::size_t j=1;j<=count;++j) {
        const double hz=(count+j)/(linear.dt*linear.samples);
        band.bins.push_back({hz,{},std::vector<HarmonicField>(n)});
    }
    for (std::size_t i=1;i<n;++i) {
        const auto& vessel=problem.tree[i].vessel;
        const double mass=problem.model.rho/vessel.area_m2;
        const double tau=linear.bins[1].fields[i].propagation->wall_time_s;
        system.resistance[i]=longitudinal_impedance(0.,vessel.area_m2,problem.model.rho,
            problem.model.viscosity,problem.model.friction,problem.model.profile).real();
        system.compliance[i]=1./(mass*vessel.speed_m_s*vessel.speed_m_s);
        for (auto& bin:band.bins) {
            const Complex rate{0.,2.*std::numbers::pi*bin.hz};
            auto& f=bin.fields[i];
            f.propagation=detail::harmonic_propagation(rate,system.compliance[i],tau,
                                                        system.resistance[i]+mass*rate);
            f.mid_area=0.;
        }
    }
    const auto next=kernels(band,problem.mesh);
    ProductsGrid products(grid.size);
    BalanceStep scratch{};
    Integrals work;
    for (std::size_t i=1;i<n;++i) {
        const Tube t(linear,grid,problem.tree,problem.model,i);
        emit(t,problem.mesh.segments[i],next[i],state,system.edges[i],work,scratch,products,band,count+1);
    }
    std::vector<SecondOrderBin> bins;
    system.solve(band,problem.tree,problem.loads,bins,count,nullptr);
    return bins;
}

// Apply I - (L + S)^(-1) S to the defect, where S adds positive real
// attenuation to the two travelling waves. Only this homogeneous auxiliary
// tree is shifted. Both residual checks use the original physical map.
class ShiftedTree {
    PeriodicSolution auxiliary;
    double shift;
    std::vector<Kernel> damped;
public:
    ShiftedTree(const Problem& problem,double eta):auxiliary(problem.linear),shift(eta) {
        for (auto& bin:auxiliary.bins) for (auto& field:bin.fields) {
            field.p=field.mid_p=field.q=field.mid_q=0.;
            field.mid_area=Complex{};
            if (field.propagation) {
                auto& gamma=field.propagation->gamma;
                gamma+=shift*std::abs(gamma);
            }
        }
        damped=kernels(auxiliary,problem.mesh);
    }
    void apply(const Problem& problem,const Transform& grid,Modes x,Evaluation& result) const {
        const auto n=problem.tree.size(),count=problem.mesh.count;
        ForcedTree system(n,count);
        Incident ports(n,std::vector<Waves>(count));
        std::vector<Integrals> forces(n);
        for (std::size_t i=1;i<n;++i) {
            const Tube t(auxiliary,grid,problem.tree,problem.model,i);
            const auto& s=problem.mesh.segments[i];
            system.resistance[i]=t.resistance;
            system.compliance[i]=t.area/t.stiffness;
            auto& data=forces[i];
            data.resize(s.boundary()*count);
            for (std::size_t h=1;h<count;++h) {
                const auto& bin=auxiliary.bins[h];
                const auto& wave=*bin.fields[i].propagation;
                const auto a=shift*std::abs(problem.linear.bins[h].fields[i].propagation->gamma);
                const auto zq=-a*wave.zc*(t.area*t.speed);
                const auto dp=-a*t.stiffness*Complex{1.,2*std::numbers::pi*bin.hz*wave.wall_time_s};
                for (std::size_t j=0;j<s.boundary();++j) {
                    const auto k=s.offset+2*j*count+h;
                    damped[i].radiate(j,h,zq*result.residual[k+count],dp*result.residual[k],
                                      data[j*count+h].emitted,system.edges[i][h]);
                }
            }
        }
        std::vector<SecondOrderBin> bins;
        system.solve(auxiliary,problem.tree,problem.loads,bins,count,&ports);
        for (std::size_t i=1;i<n;++i) {
            const Tube t(auxiliary,grid,problem.tree,problem.model,i);
            recover(t,problem.mesh.segments[i],damped[i],forces[i],ports[i],system.edges[i][0],bins,
                    result.residual,true);
        }
        for (std::size_t j=0;j<x.size();++j) result.value[j]=x[j]+result.residual[j];
    }
};

// Anderson mixing in the real vector space of complex spectra. Fit
// residual differences by twice-orthogonalized modified Gram-Schmidt,
// newest first. Drop dependent columns instead of solving normal equations.
double dot(Modes a,Modes b) {
    double sum=0;
    for (std::size_t j=0;j<a.size();++j)
        sum+=a[j].real()*b[j].real()+a[j].imag()*b[j].imag();
    return sum;
}

Spectrum mix(const Evaluation& current,const std::deque<Evaluation>& history) {
    std::vector<const Evaluation*> used;
    std::vector<Spectrum> basis;
    std::vector<Series> triangular;
    Series coefficient;
    const auto n=current.value.size();
    double largest=0.;
    for (const auto& old:history) {
        Spectrum q(n);
        for (std::size_t j=0;j<n;++j) q[j]=current.residual[j]-old.residual[j];
        const auto size=basis.size();
        Series column(size+1);
        largest=std::max(largest,std::sqrt(dot(q,q)));
        for (int pass=0;pass<2;++pass)
            for (std::size_t k=0;k<size;++k) {
                const auto r=dot(q,basis[k]);
                column[k]+=r;
                for (std::size_t j=0;j<n;++j) q[j]-=r*basis[k][j];
            }
        const auto norm=std::sqrt(dot(q,q));
        if (!(norm>1.e-10*largest)) continue;
        column[size]=norm;
        for (auto& z:q) z/=norm;
        coefficient.push_back(dot(q,current.residual));
        triangular.push_back(std::move(column));
        basis.push_back(std::move(q));
        used.push_back(&old);
    }
    auto y=current.value;
    for (std::size_t k=used.size();k-- > 0;) {
        const auto c=coefficient[k]/triangular[k][k];
        // Refuse excessive extrapolation in a nearly dependent history.
        if (!(std::abs(c)<=1.e3)) return current.value;
        for (std::size_t j=0;j<k;++j) coefficient[j]-=c*triangular[k][j];
        for (std::size_t j=0;j<n;++j) y[j]-=c*(current.value[j]-used[k]->value[j]);
    }
    return y;
}
} // namespace

BalanceSolution solve_harmonic_balance(std::span<const Station> tree,std::span<const RCR> loads,
                                       std::span<const double> inflow,double dt,unsigned harmonics,
                                       const LinearModel& model,const BalanceSettings& settings) {
    if (!(settings.tolerance>0 && settings.tolerance<1) || !settings.iterations ||
        !settings.refinement || !settings.oversampling || !(settings.shift>=0. && settings.shift<=1.))
        throw std::invalid_argument("invalid harmonic balance settings");
    if (model.friction!=Friction::fixed_profile)
        throw std::invalid_argument("harmonic balance requires fixed-profile drag");
    if (settings.probe_tail && !harmonics)
        throw std::invalid_argument("balance tail requires positive harmonics");
    if (tree.size()<2 || std::count_if(tree.begin()+1,tree.end(),[](const auto& s){return s.parent==0;})!=1)
        throw std::invalid_argument("harmonic balance requires one inlet");
    if (harmonics>=std::numeric_limits<std::size_t>::max()/128/settings.oversampling)
        throw std::invalid_argument("excessive balance spectrum");
    const auto count=std::size_t(harmonics)+1;
    BalanceSolution output{};
    output.product_samples=std::bit_ceil(std::max<std::size_t>(2,4*(count-1)+1)*settings.oversampling);
    workspace(settings,tree.size(),count,0,output.product_samples);
    output.linear=solve_periodic(tree,loads,inflow,dt,harmonics,model);
    std::optional<Transform> grid(std::in_place,output.product_samples);
    Layout mesh(output.linear,tree,model,*grid,settings);
    const double scale=peak_norm(mesh.initial,count);
    output.panels=mesh.panels;
    output.workspace_mib=workspace(settings,tree.size(),count,mesh.panels,output.product_samples);
    Problem problem{tree,loads,model,output.linear,std::move(mesh),scale>0?scale:1.};
    std::optional<ShiftedTree> shifted;
    if (settings.shift && harmonics) shifted.emplace(problem,settings.shift);
    std::deque<Evaluation> history;
    unsigned doublings=0;
    auto x=problem.mesh.initial;
    for (unsigned j=0;j<settings.iterations;++j) {
        auto result=problem.evaluate(*grid,x,output.bins);
        output.trace.push_back(result.info);
        if (result.info.relative_residual<=settings.tolerance) {
            // Evaluate the actual returned iterate on twice as many time
            // samples. No added spatial or output frequencies in this test.
            std::vector<SecondOrderBin> scratch;
            Transform fine(2*grid->size);
            output.verification=problem.evaluate(fine,result.value,scratch).info;
            output.trace.back().doubled_residual=output.verification.relative_residual;
            if (output.verification.relative_residual<=settings.tolerance) {
                history.clear();
                shifted.reset();
                std::unordered_map<std::string,const RCR*> terminals;
                for (const auto& load:loads) terminals.emplace(load.id,&load);
                for (std::size_t i=1;i<tree.size();++i) {
                    const auto& s=problem.mesh.segments[i];
                    const Tube t(output.linear,fine,tree,model,i);
                    const auto at=terminals.find(tree[i].id);
                    output.budgets.push_back(budget(t,s.panels,Modes(result.value).subspan(s.offset),
                        at==terminals.end()?nullptr:at->second,output.port_powers));
                }
                if (settings.probe_tail) output.tail=probe_tail(problem,fine,result.value);
                return output;
            }
            // Distinguish a failed alias check from a growing fixed-point
            // defect by comparing the very same state on both grids.
            if (problem.evaluate(*grid,result.value,scratch).info.relative_residual<=settings.tolerance) {
                if (doublings==settings.max_doublings) {
                    std::ostringstream msg;
                    msg<<"harmonic balance failed on doubled product grid ("<<fine.size
                       <<" samples, residual "<<output.verification.relative_residual
                       <<", tolerance "<<settings.tolerance;
                    describe_peak(msg,output.verification,tree);
                    msg<<"). Increase oversampling";
                    throw std::runtime_error(msg.str());
                }
                ++doublings;
                output.product_samples=fine.size;
                output.workspace_mib=workspace(settings,tree.size(),count,output.panels,output.product_samples);
                grid.emplace(std::move(fine));
                history.clear(); // residuals for two different maps cannot be mixed
                x=std::move(result.value);
                continue;
            }
        }
        if (shifted) shifted->apply(problem,*grid,x,result);
        if (!settings.history) x=std::move(result.value);
        else {
            x=mix(result,history);
            if (history.size()==settings.history) history.pop_back();
            history.push_front(std::move(result));
        }
    }
    std::ostringstream msg;
    msg<<"harmonic balance iteration limit reached after "<<settings.iterations
       <<" iterations (last physical residual "<<output.trace.back().relative_residual
       <<", tolerance "<<settings.tolerance;
    describe_peak(msg,output.trace.back(),tree);
    msg<<")";
    throw std::runtime_error(msg.str());
}
} // namespace eon::wave
