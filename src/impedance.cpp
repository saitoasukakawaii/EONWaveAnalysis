#include <eonwave/impedance.hpp>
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
} // namespace

Complex RCR::impedance(double hz) const {
    if (!(proximal>=0 && distal>0 && compliance>0) ||
        !std::isfinite(proximal+distal+compliance))
        throw std::invalid_argument("RCR needs Rp >= 0, Rd > 0, C > 0");
    const auto denominator=checked({1.,omega(hz)*distal*compliance});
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
