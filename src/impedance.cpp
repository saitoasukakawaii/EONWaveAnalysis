#include <eonwave/impedance.hpp>
#include "axial_drag.hpp"
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <unordered_map>

namespace eon::wave {
namespace {
double omega(double hz) {
    double w=2*std::numbers::pi*hz;
    if (!(w>=0) || !std::isfinite(w)) throw std::invalid_argument("invalid frequency");
    return w;
}

Complex checked(Complex x) {
    if (!std::isfinite(std::abs(x)))
        throw std::overflow_error("network response out of range");
    return x;
}

// I_n(z) without the common exp(z)/sqrt(2*pi*z) factor, |z| >= 64,
// |arg z| <= pi/4. DLMF 10.40.1 and 10.17.1.
template<int n> Complex scaled_bessel(Complex inverse_z) {
    static constexpr auto coefficients=[] {
        std::array<double,13> a{1.};
        for (int k=1;k<=12;++k)
            a[k]=a[k-1]*((2*k-1)*(2*k-1)-4*n*n)/(8.*k);
        return a;
    }();
    Complex sum=coefficients.back();
    for (int k=11;k>=0;--k) sum=coefficients[k]+inverse_z*sum;
    return sum;
}

void check_fluid(Complex s,double area,double rho,double mu) {
    if (!(s.real()>=0 && area>0 && rho>0 && mu>=0) ||
        !std::isfinite(std::abs(s)) || !std::isfinite(area+rho+mu))
        throw std::invalid_argument("invalid frequency, area or fluid");
}

Complex wall_gain(Complex s,double radius,double rho,double mu) {
    if (!mu) return 0.;
    if (s==Complex{}) return checked(4*mu/radius);
    // With z^2 = s*rho*R^2/mu, the wall gain is (mu/R)*z*I1/I2.
    // Avoid cancellation at DC. By DLMF 10.29.1 and 10.33.1,
    // z*I1/I2 = 4 + z*I3/I2, z*I3/I2 = z^2/(6+z^2/(8+...)).
    const double rate=(mu/rho)/radius/radius;
    if (std::abs(s)<64*64*rate) {
        const Complex t=s/rate;
        Complex tail{};
        for (int k=16+int(std::sqrt(std::abs(t)));k>=3;--k)
            tail=t/(2.*k+tail);
        return checked((mu/radius)*(4.+tail));
    }
    const auto root=std::sqrt(s);
    const auto inverse_z=std::sqrt(rate)/root;
    return checked(std::sqrt(mu)*std::sqrt(rho)*root*scaled_bessel<1>(inverse_z)/scaled_bessel<2>(inverse_z));
}
} // namespace

Complex womersley_shear_gain(Complex s,double area,double rho,double mu) {
    check_fluid(s,area,rho,mu);
    return wall_gain(s,std::sqrt(area/std::numbers::pi),rho,mu);
}

Complex detail::axial_drag(Complex s,double area,double rho,double mu,Friction friction,double profile) {
    check_fluid(s,area,rho,mu);
    if (friction==Friction::fixed_profile) {
        if (!(profile>=0 && std::isfinite(profile))) throw std::invalid_argument("invalid profile");
        return checked(2*std::numbers::pi*(profile+2)*mu/(area*area));
    }
    if (friction!=Friction::womersley) throw std::invalid_argument("unknown friction law");
    if (!mu) return {};
    const double radius=std::sqrt(area/std::numbers::pi);
    // Integrate shear over the circumference and use U = Q/A.
    return checked(2.*wall_gain(s,radius,rho,mu)/(area*radius));
}

Complex longitudinal_impedance(Complex s,double area,double rho,double mu,
                               Friction friction,double profile) {
    const auto drag=detail::axial_drag(s,area,rho,mu,friction,profile);
    return checked(s*(rho/area)+drag);
}

Complex RCR::impedance(double hz) const {
    return impedance_at({0.,omega(hz)});
}
Complex RCR::impedance_at(Complex s) const {
    if (!(s.real()>=0 && std::isfinite(std::abs(s))))
        throw std::invalid_argument("invalid RCR Laplace frequency");
    if (!(proximal>=0 && distal>0 && compliance>0) ||
        !std::isfinite(proximal+distal+compliance))
        throw std::invalid_argument("RCR needs Rp >= 0, Rd > 0, C > 0");
    const auto denominator=checked(1.+s*distal*compliance);
    return checked(proximal+distal/denominator);
}

std::vector<NetworkBin> network_spectrum(std::span<const Station> tree,
                                         std::span<const double> frequencies,
                                         std::span<const RCR> loads, double rho) {
    const auto geometry=scatter(tree,rho);
    const auto n=tree.size();
    if (frequencies.empty()) throw std::invalid_argument("no network frequencies");
    std::unordered_map<std::string,std::size_t> ids;
    std::vector<bool> junction(n,false);
    std::vector<const RCR*> rcr(n,nullptr);
    Series z(n);
    for (std::size_t i=0;i<n;++i) {
        ids.emplace(tree[i].id,i);
        z[i]=tree[i].vessel.impedance(rho);
        if (i) junction[*tree[i].parent]=true;
    }
    for (const auto& load:loads) {
        if (!ids.contains(load.id)) throw std::invalid_argument("unknown RCR site "+load.id);
        auto i=ids.at(load.id);
        if (junction[i] || tree[i].load || rcr[i])
            throw std::invalid_argument("RCR requires an unassigned leaf: "+load.id);
        rcr[i]=&load;
    }
    for (std::size_t i=0;i<n;++i)
        if (!junction[i] && !rcr[i] && !(tree[i].load.value_or(0)>0))
            throw std::invalid_argument("missing positive terminal load: "+tree[i].id);

    std::vector<NetworkBin> bins;
    for (double hz:frequencies) {
        const double w=omega(hz);
        NetworkBin b{};
        b.hz=hz;
        b.stations.resize(n);
        std::vector<Complex> admittance(n), incident(n), phase(n), entry_reflection(n);
        // Reverse order eliminates each downstream subtree exactly. Reflection
        // transport avoids tan(kL) poles at odd multiples of a quarter wave.
        for (std::size_t i=n;i-- > 0;) {
            auto& v=b.stations[i];
            const auto& s=tree[i];
            if (junction[i]) v.impedance=checked(1./admittance[i]);
            else v.impedance=rcr[i]?rcr[i]->impedance(hz):Complex{*s.load};
            v.reflection=checked((v.impedance-z[i])/(v.impedance+z[i]));
            if (i) {
                phase[i]=checked(std::polar(1.,-w*(s.length_m/s.vessel.speed_m_s)));
                auto g=entry_reflection[i]=phase[i]*phase[i]*v.reflection;
                admittance[*s.parent]+=checked((1.-g)/(1.+g)/z[i]);
            }
            const auto& j=geometry[i];
            auto local=junction[i]?Complex{*j.reflection}:v.reflection;
            v.first_return=checked(j.path_gain*local*std::polar(1.,-2*w*j.one_way_s));
            b.first_sum+=v.first_return;
        }
        b.higher_orders=checked(b.stations.front().reflection-b.first_sum);
        // Forward substitution gives the incident amplitude at each site.
        // Reciprocity gives the two-way differential response, with complex
        // square (phase retained), not squared magnitude.
        incident[0]=1.;
        for (std::size_t i=0;i<n;++i) {
            auto& v=b.stations[i];
            if (i) {
                auto parent=*tree[i].parent;
                incident[i]=checked(b.stations[parent].pressure_gain*phase[i]/(1.+entry_reflection[i]));
            }
            v.pressure_gain=checked(incident[i]*(1.+v.reflection));
            v.sensitivity=checked(incident[i]*incident[i]*(z[0]/z[i]));
        }
        bins.push_back(std::move(b));
    }
    return bins;
}
} // namespace eon::wave
