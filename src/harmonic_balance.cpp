#include <eonwave/harmonic_balance.hpp>
#include "forced_tree.hpp"
#include "gauss6.hpp"
#include <algorithm>
#include <bit>
#include <cmath>
#include <deque>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace eon::wave {
namespace {
using namespace detail::perturbation;
using detail::Transform;
using Modes=std::span<const Complex>;
namespace gauss=detail::gauss6;

// State at every Gauss point and each start, middle and end. Store the
// dimensionless spectra d=2(sqrt(A/A*)-1), q=Q/(A*c*) including DC.
struct Section {
    std::size_t offset,panels;
    double dx;
    std::size_t boundary() const {return 6*panels;}
};
struct Layout {
    std::size_t count,panels{};
    std::vector<Section> segments;
    Spectrum initial;

    Layout(const PeriodicSolution& linear,std::span<const Station> tree,const LinearModel& model,
           const Transform& grid,unsigned refinement):count(linear.bins.size()),segments(tree.size()) {
        for (std::size_t i=1;i<tree.size();++i) {
            Tube t(linear,grid,tree,model,i);
            t.partition();
            if (t.scales.panels_per_half>1000000/refinement)
                throw std::invalid_argument("excessive balance panel count");
            const std::size_t n=2*t.scales.panels_per_half*refinement;
            const double dx=t.length/n;
            segments[i]={initial.size(),n,dx};
            panels+=n;
            auto point=[&](double x) {
                auto [q,p]=t.modes(x);
                for (std::size_t h=0;h<count;++h)
                    initial.push_back(elastic_part(p[h],linear.bins[h].hz,linear.bins[h].fields[i]));
                for (auto v:q) initial.push_back(v/(t.area*t.speed));
            };
            for (std::size_t m=0;m<n;++m)
                for (auto a:gauss::x) point((m+a)*dx);
            point(0.);
            point(t.length/2);
            point(t.length);
        }
    }
};

struct Source {
    Spectrum kinetic,wall,inertia,drag;
};

// Retain the exact rational functions of strain on the padded time grid.
// The differences are factored so small pulses do not subtract two almost
// equal velocities. Forces use physical units.
Source products(const Tube& t,Modes state,BalanceStep& report) {
    const auto n=t.linear.bins.size();
    auto d=t.grid.reconstruct(state.first(n));
    auto q=t.grid.reconstruct(state.subspan(n,n));
    Series kinetic(t.grid.size),wall(t.grid.size);
    for (std::size_t j=0;j<t.grid.size;++j) {
        const double radius=1+.5*d[j];
        if (!(radius>0 && std::isfinite(radius)))
            throw std::domain_error("nonpositive balance radius at "+t.segment.id);
        const double inverse=1/(radius*radius);
        const double v=q[j]*inverse;
        const double ratio=std::abs(v)/std::sqrt(radius);
        if (!(ratio<1.)) throw std::domain_error("non-subcritical balance state at "+t.segment.id);
        report.min_radius_ratio=std::min(report.min_radius_ratio,radius);
        report.max_speed_ratio=std::max(report.max_speed_ratio,ratio);
        kinetic[j]=.5*t.stiffness*v*v;
        wall[j]=.25*t.stiffness*d[j]*d[j];
        const double inertia=t.area*t.speed*v*d[j]*(1+.25*d[j]);
        q[j]=inertia;
        d[j]=inertia*(1+inverse);
    }
    return {t.grid.coefficients(kinetic,n-1),t.grid.coefficients(wall,n-1),
            t.grid.coefficients(q,n-1),t.grid.coefficients(d,n-1)};
}

// Dimensioned source integrals at one collocation point. The exponential
// integrating factor is local to a panel, in both directions.
struct Forcing {
    Waves emitted;
    Complex kinetic;
};
using Integrals=std::vector<Forcing>;

void emit(const Tube& t,const Section& s,Modes state,std::vector<Edge>& edges,
          Integrals& forces,BalanceStep& report) {
    const auto n=edges.size();
    auto at=[&](std::size_t j) {return products(t,state.subspan(s.offset+2*n*j,2*n),report);};
    for (int j=0;j<3;++j) {
        auto values=at(s.boundary()+j);
        for (std::size_t h=0;h<n;++h) {
            auto& e=edges[h];
            const auto k=values.kinetic[h],w=values.wall[h];
            if (j==0) {e.k_start=k; e.wall_start=w;}
            if (j==1) {e.k_mid=k; e.wall_mid=w;}
            if (j==2) {e.k_end=k; e.wall_end=w;}
        }
    }
    forces.resize(s.boundary()*n);
    for (std::size_t j=0;j<s.boundary();++j) {
        const auto a=at(j);
        const auto m=j/6;
        const auto x=gauss::x[j%6];
        const auto half=s.panels/2;
        const auto weight=gauss::weight[j%6];
        for (std::size_t h=0;h<n;++h) {
            const auto& bin=t.linear.bins[h];
            const auto& field=bin.fields[t.i];
            const Complex iw{0.,2*std::numbers::pi*bin.hz};
            const auto fp=(t.rho/t.area)*iw*a.inertia[h]+t.resistance*a.drag[h];
            auto& f=forces[n*j+h];
            auto& out=m<half?edges[h].left:edges[h].right;
            f.kinetic=a.kinetic[h];
            if (!h) {
                f.emitted.forward=s.dx*fp;
                out.forward+=weight*f.emitted.forward;
                continue;
            }
            const auto k=elastic_part(f.kinetic,bin.hz,field);
            const auto fq=iw*(t.area/t.stiffness)*(k-a.wall[h]);
            const auto& wave=*field.propagation;
            const auto gamma=wave.gamma*s.dx;
            f.emitted.forward=.5*s.dx*std::exp(gamma*x)*(fp+wave.zc*fq);
            f.emitted.backward=-.5*s.dx*std::exp(gamma*(1-x))*(fp-wave.zc*fq);
            out.forward+=weight*std::exp(-gamma*double(half-m%half))*f.emitted.forward;
            out.backward+=weight*std::exp(-gamma*double(1+m%half))*f.emitted.backward;
        }
    }
}

// Reconstruct both incoming increments at the Gauss points. At DC the
// incident pair stores the proximal total pressure and constant flow.
void recover(const Tube& t,const Section& s,const Integrals& forces,std::span<const Waves> incident,
             const std::vector<SecondOrderBin>& bins,Spectrum& next) {
    const auto n=bins.size();
    const double scale=t.area*t.speed;
    for (std::size_t h=0;h<n;++h) {
        const auto& bin=bins[h];
        const auto& linear=t.linear.bins[h].fields[t.i];
        const auto& v=bin.fields[t.i];
        const auto at=[&](std::size_t j) {return s.offset+2*n*j+h;};
        const auto strain=[&](Complex p) {return elastic_part(p/t.stiffness,bin.hz,linear);};
        const auto end=[&](int j,Complex p,Complex q) {
            const auto k=at(s.boundary()+j);
            next[k]=strain(h?p:p-linear.mid_p);
            next[k+n]=q/scale;
        };
        end(0,v.start_p,v.start_q);
        end(1,v.mid_p,v.mid_q);
        end(2,v.p,v.q);
        auto front=incident[h].forward,back=incident[h].backward;
        const Complex gamma=h?linear.propagation->gamma*s.dx:Complex{};
        const auto g=std::exp(-gamma);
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
                    const auto factor=std::exp(-gamma*gauss::x[j]);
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

double peak_norm(Modes v,std::size_t count) {
    double peak=0.;
    for (std::size_t i=0;i<v.size();i+=count) {
        double sum=std::norm(v[i]);
        for (std::size_t h=1;h<count;++h) sum+=2*std::norm(v[i+h]);
        if (!std::isfinite(sum)) throw std::overflow_error("invalid balance residual");
        peak=std::max(peak,sum);
    }
    return std::sqrt(peak);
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

    Evaluation evaluate(const Transform& grid,Modes x,std::vector<SecondOrderBin>& bins) const {
        Evaluation result;
        const auto n=tree.size(),count=mesh.count;
        ForcedTree system(n,count);
        Incident ports(n,std::vector<Waves>(count));
        std::vector<Integrals> forces(n);
        for (std::size_t i=1;i<n;++i) {
            Tube t(linear,grid,tree,model,i);
            system.resistance[i]=t.resistance;
            system.compliance[i]=t.area/t.stiffness;
            emit(t,mesh.segments[i],x,system.edges[i],forces[i],result.info);
        }
        system.solve(linear,tree,loads,bins,count,&ports);
        result.value=mesh.initial;
        for (std::size_t i=1;i<n;++i) {
            Tube t(linear,grid,tree,model,i);
            recover(t,mesh.segments[i],forces[i],ports[i],bins,result.value);
        }
        result.residual.resize(x.size());
        for (std::size_t j=0;j<x.size();++j) result.residual[j]=result.value[j]-x[j];
        result.info.relative_residual=peak_norm(result.residual,count)/scale;
        return result;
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
        !settings.refinement || !settings.oversampling)
        throw std::invalid_argument("invalid harmonic balance settings");
    if (model.friction!=Friction::fixed_profile)
        throw std::invalid_argument("harmonic balance requires fixed-profile drag");
    BalanceSolution output{};
    output.linear=solve_periodic(tree,loads,inflow,dt,harmonics,model);
    if (std::count_if(tree.begin()+1,tree.end(),[](const auto& s){return s.parent==0;})!=1)
        throw std::invalid_argument("harmonic balance requires one inlet");
    const auto count=output.linear.bins.size();
    if (count>std::numeric_limits<std::size_t>::max()/128/settings.oversampling)
        throw std::invalid_argument("excessive balance spectrum");
    output.product_samples=std::bit_ceil(std::max<std::size_t>(2,4*(count-1)+1)*settings.oversampling);
    const Transform grid(output.product_samples);
    Layout mesh(output.linear,tree,model,grid,settings.refinement);
    const double scale=peak_norm(mesh.initial,count);
    output.panels=mesh.panels;
    Problem problem{tree,loads,model,output.linear,std::move(mesh),scale>0?scale:1.};
    std::deque<Evaluation> history;
    auto x=problem.mesh.initial;
    for (unsigned j=0;j<settings.iterations;++j) {
        auto result=problem.evaluate(grid,x,output.bins);
        output.trace.push_back(result.info);
        if (result.info.relative_residual<=settings.tolerance) {
            // Evaluate the actual returned iterate on twice as many time
            // samples. No added spatial or output frequencies in this test.
            std::vector<SecondOrderBin> scratch;
            const Transform fine(2*grid.size);
            output.verification=problem.evaluate(fine,result.value,scratch).info;
            if (output.verification.relative_residual<=settings.tolerance) return output;
            if (result.info.relative_residual<=.1*settings.tolerance)
                throw std::runtime_error("harmonic balance failed on doubled product grid; increase oversampling");
        }
        if (!settings.history) x=std::move(result.value);
        else {
            x=mix(result,history);
            if (history.size()==settings.history) history.pop_back();
            history.push_front(std::move(result));
        }
    }
    throw std::runtime_error("harmonic balance iteration limit reached");
}
} // namespace eon::wave
