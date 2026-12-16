#include <eonwave/pulse.hpp>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace eon::wave {
std::vector<WaveEvent> wave_events(const Beat& beat, double fraction) {
    return wave_events(beat.waves,beat.dt,fraction);
}

std::vector<WaveEvent> wave_events(std::span<const VelocityWave> waves, double dt, double fraction) {
    const auto n=waves.size();
    if (n<2 || !std::isfinite(n*dt) || dt<=0 || !(fraction>0 && fraction<=1))
        throw std::invalid_argument("events require a periodic beat and a threshold in (0,1]");
    double maximum=0;
    for (const auto& v:waves) {
        if (!std::isfinite(v.forward-v.backward) || !std::isfinite(v.dp_forward) ||
            !std::isfinite(v.dp_backward) || v.forward<0 || v.backward>0)
            throw std::invalid_argument("invalid directional wave");
        maximum=std::max({maximum,v.forward,-v.backward});
    }
    std::vector<WaveEvent> events;
    if (!maximum) return events;
    for (bool forward:{true,false}) {
        auto pressure=[&](std::size_t j) {
            const auto& v=waves[j];
            return forward?v.dp_forward:v.dp_backward;
        };
        auto intensity=[&](std::size_t j) {
            const auto& v=waves[j];
            return forward?v.forward:v.backward;
        };
        auto sign=[&](std::size_t j) {
            if (std::abs(intensity(j))/maximum<fraction) return 0;
            double dp=pressure(j);
            return (dp>0)-(dp<0);
        };
        // Start a run only at a transition on the cyclic grid. This counts
        // a wave across the closing interval once, even if it peaks at zero.
        for (std::size_t j=0; j<n; ++j) {
            int current=sign(j);
            if (!current || current==sign(j?j-1:n-1)) continue;
            WaveEvent e{};
            e.type=forward ? (current>0?"FCW":"FEW") : (current>0?"BCW":"BEW");
            auto start=j?j-1:n-1;
            e.start_s=start*dt;
            double peak=0, total=0;
            for (std::size_t k=0; k<n; ++k) {
                auto i=(j+k)%n;
                if (sign(i)!=current) break;
                ++e.intervals;
                e.end_s=i*dt;
                e.delta_p_pa+=pressure(i);
                double di=intensity(i);
                total+=di;
                if (std::abs(di)>std::abs(peak)) {
                    peak=di;
                    e.peak_s=i*dt;
                }
            }
            e.wraps=e.end_s<e.start_s;
            e.duration_s=e.intervals*dt;
            e.peak_wi=peak/dt/dt;
            e.integral_wi=total/dt;
            if (!std::isfinite(e.peak_wi) || !std::isfinite(e.integral_wi) || !std::isfinite(e.delta_p_pa))
                throw std::overflow_error("wave event overflow");
            events.push_back(e);
        }
    }
    std::stable_sort(events.begin(),events.end(),[](const WaveEvent& a,const WaveEvent& b){
        return a.start_s<b.start_s;
    });
    return events;
}
} // namespace eon::wave
