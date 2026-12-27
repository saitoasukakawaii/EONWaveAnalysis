#include "perturbation.hpp"
#include "gauss6.hpp"

namespace eon::wave::detail::perturbation {
namespace {
using gauss6::x;
using gauss6::weight;
using gauss6::partial;
struct Panel {
    std::array<std::vector<Waves>,6> forcing;
    Spectrum left,right; // incoming forward and backward characteristics
};

// A(P)/A* = (1 + (P-P*)/(2D))^2. For U=Q/A(P) retain the cubic
// coefficient of (1+d/2)^-2. For drag Q/A(P)^2 use (1+d/2)^-4.
Products cubic_products(const Tube& t,double pos,std::size_t high,Spectrum total,Spectrum flow) {
    auto [q,d]=t.state(pos);
    // The quadratic kinetic pressure must be subtracted before applying
    // the Voigt inverse. K2 contains all 2H modes on this product grid.
    const bool voigt=t.voigt();
    if (voigt) {
        Series kinetic(t.grid.size);
        for (std::size_t j=0;j<t.grid.size;++j) {
            const auto v=q[j]/t.area;
            kinetic[j]=.5*t.rho*v*v;
        }
        const auto k=t.grid.coefficients(kinetic,total.size()-1);
        for (std::size_t h=0;h<total.size();++h) {
            const auto& bin=t.linear.bins[h];
            total[h]=elastic_part(total[h]-k[h],bin.hz,bin.fields[t.i]);
        }
    }
    auto h2=t.grid.reconstruct(total),q2=t.grid.reconstruct(flow);
    for (std::size_t j=0;j<t.grid.size;++j) {
        const double v=q[j]/t.area;
        const double d2=(voigt?h2[j]:h2[j]-.5*t.rho*v*v)/t.stiffness;
        const double kinetic=t.rho*v*(q2[j]-q[j]*d[j])/t.area;
        const double wall=.5*t.stiffness*d[j]*d2;
        const double cross=q[j]*d2+q2[j]*d[j];
        const double triple=q[j]*d[j]*d[j];
        h2[j]=kinetic;
        q2[j]=wall;
        q[j]=cross;
        d[j]=triple;
    }
    return {t.grid.coefficients(h2,high),t.grid.coefficients(q2,high),
            t.grid.coefficients(q,high),t.grid.coefficients(d,high)};
}
} // namespace

void Tube::cubic(std::vector<Edge>& work,std::span<const Waves> incoming) {
    partition();
    const auto count=incoming.size(),panels=2*scales.panels_per_half;
    const double dx=length/panels;
    std::vector<Panel> pieces(panels);
    Spectrum phase(count),g(count);
    for (std::size_t h=1;h<count;++h)
        phase[h]=linear.bins[h].fields[i].propagation->gamma*dx;
    for (std::size_t h=0;h<count;++h) g[h]=std::exp(-phase[h]);

    // Reconstruct the order-two fields where order three needs them.
    // In each local integrating factor |gamma|*dx <= 1, even for long tubes.
    for (std::size_t m=0;m<panels;++m) {
        auto& p=pieces[m];
        p.left.resize(count);
        p.right.resize(count);
        for (int j=0;j<6;++j) {
            auto& f=p.forcing[j];
            f.resize(count);
            const auto a=products(dx*(m+x[j]));
            f[0].forward=dx*source(a,0).first;
            for (std::size_t h=1;h<count;++h) {
                const auto [fp,fq]=source(a,h);
                const auto z=linear.bins[h].fields[i].propagation->zc;
                f[h].forward=.5*dx*std::exp(phase[h]*x[j])*(fp+z*fq);
                f[h].backward=-.5*dx*std::exp(phase[h]*x[5-j])*(fp-z*fq);
            }
        }
    }
    Spectrum front(count),back(count);
    for (std::size_t h=0;h<count;++h) {
        front[h]=incoming[h].forward;
        back[h]=incoming[h].backward;
    }
    for (std::size_t m=0;m<panels;++m) {
        auto& a=pieces[m];
        auto& b=pieces[panels-1-m];
        a.left=front;
        b.right=back;
        for (std::size_t h=0;h<count;++h) {
            for (int j=0;j<6;++j) {
                front[h]+=weight[j]*a.forcing[j][h].forward;
                back[h]+=weight[j]*b.forcing[j][h].backward;
            }
            front[h]*=g[h];
            back[h]*=g[h];
        }
    }
    const auto products_at=[&](double pos,Spectrum f,Spectrum b) {
        // At h=0 these are already total pressure and flow.
        for (std::size_t h=1;h<count;++h) {
            const auto q=(f[h]-b[h])/linear.bins[h].fields[i].propagation->zc;
            f[h]+=b[h];
            b[h]=q;
        }
        return cubic_products(*this,pos,work.size()-1,std::move(f),std::move(b));
    };
    const auto mid=panels/2;
    boundaries(work,products_at(0.,pieces.front().left,back),
               products_at(length/2,pieces[mid].left,pieces[mid-1].right),
               products_at(length,front,pieces.back().right));
    for (std::size_t m=0;m<panels;++m) {
        const auto& p=pieces[m];
        for (int j=0;j<6;++j) {
            auto f=p.left,b=p.right;
            for (std::size_t h=0;h<count;++h) {
                for (int k=0;k<6;++k) {
                    f[h]+=partial[j][k]*p.forcing[k][h].forward;
                    b[h]+=partial[5-j][5-k]*p.forcing[k][h].backward;
                }
                f[h]*=std::exp(-phase[h]*x[j]);
                b[h]*=std::exp(-phase[h]*x[5-j]);
            }
            const auto a=products_at(dx*(m+x[j]),std::move(f),std::move(b));
            emit(work,m>=mid,dx*((m%mid)+x[j]),dx*weight[j],a);
        }
    }
}
} // namespace eon::wave::detail::perturbation
