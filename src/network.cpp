#include <eonwave/wave.hpp>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <unordered_set>

namespace eon::wave {
std::vector<Junction> scatter(std::span<const Station> tree, double rho) {
    if (tree.empty()) throw std::invalid_argument("empty tree");
    const auto n = tree.size();
    Series y(n), children(n);
    std::unordered_set<std::string> ids;
    for (std::size_t i=0; i<n; ++i) {
        const auto& s = tree[i];
        if (s.id.empty() || !ids.insert(s.id).second)
            throw std::invalid_argument("empty or duplicate station ID");
        if (!std::isfinite(s.length_m) ||
            (i ? (!s.parent || *s.parent>=i || s.length_m<=0) : (s.parent || s.length_m!=0)))
            throw std::invalid_argument("expected zero-length root and parent-first positive edges");
        y[i] = 1/s.vessel.impedance(rho);
        if (i) children[*s.parent] += y[i];
    }
    std::vector<Junction> net(n);
    for (std::size_t i=0; i<n; ++i) {
        const auto& s = tree[i];
        auto& j = net[i];
        j.path_gain = 1;
        if (i) {
            auto a = *s.parent;
            const auto& p = net[a];
            j.distance_m = p.distance_m+s.length_m;
            j.one_way_s = p.one_way_s+s.length_m/s.vessel.speed_m_s;
            // At the return crossing the incident branch is i, not a.
            double returning = 2*y[i]/(y[a]+children[a]);
            j.incoming_power_fraction = *p.transmission * returning;
            j.path_gain = p.path_gain * *j.incoming_power_fraction;
        }
        if (s.load) {
            if (children[i] || !std::isfinite(*s.load) || *s.load<0)
                throw std::invalid_argument("only nonnegative terminal resistances are supported");
            const double z = 1/y[i];
            j.reflection = (*s.load-z)/(*s.load+z);
        } else if (children[i]) {
            j.reflection = (y[i]-children[i])/(y[i]+children[i]);
        }
        if (j.reflection) {
            j.transmission = 1 + *j.reflection;
            j.echo_gain = j.path_gain * *j.reflection;
        }
    }
    return net;
}

std::vector<Echo> locate(const Analysis& root, std::span<const Junction> network) {
    const auto n = root.samples.size();
    if (n<3 || !(root.dt>0)) throw std::invalid_argument("missing root signal");
    double noise=0;
    for (const auto& s:root.samples)
        noise=std::max(noise,1e-13*(std::abs(s.p)+root.z*std::abs(s.q)));
    std::vector<Echo> result;
    for (std::size_t i=0; i<network.size(); ++i) {
        const auto& j = network[i];
        if (!j.echo_gain || std::abs(*j.echo_gain)<1e-13) continue;
        Echo e{};
        e.station = i;
        e.delay_s = 2*j.one_way_s;
        e.predicted_gain = *j.echo_gain;
        const double lag = e.delay_s/root.dt;
        e.outside_record = lag>n-3;
        if (!e.outside_record) {
            const auto start = static_cast<std::size_t>(std::ceil(lag));
            double xx=0, xy=0, yy=0, mx=0, my=0;
            for (std::size_t k=start; k<n; ++k) {
                double index = k-lag;
                auto a = static_cast<std::size_t>(index);
                auto b = std::min(a+1,n-1);
                auto x = std::lerp(root.samples[a].pf, root.samples[b].pf,index-a);
                auto y = root.samples[k].pb;
                // Online centered covariance removes arbitrary pressure offsets.
                double dx=x-mx, dy=y-my;
                mx += dx/(k-start+1);
                my += dy/(k-start+1);
                xx += dx*(x-mx);
                yy += dy*(y-my);
                xy += dx*(y-my);
            }
            const double floor=(n-start)*noise*noise;
            if (xx>floor) e.fitted_gain = yy>floor ? xy/xx : 0.;
            if (xx>floor && yy>floor)
                e.signed_match = std::copysign(1.,e.predicted_gain)*
                    std::clamp(xy/std::sqrt(xx)/std::sqrt(yy),-1.,1.);
        }
        result.push_back(e);
    }
    std::sort(result.begin(),result.end(),[](auto& a,auto& b){return a.delay_s<b.delay_s;});
    for (std::size_t i=1; i<result.size(); ++i)
        if (result[i].delay_s-result[i-1].delay_s<=root.dt*(1+1e-12))
            result[i].overlaps = result[i-1].overlaps = true;
    return result;
}
} // namespace eon::wave
