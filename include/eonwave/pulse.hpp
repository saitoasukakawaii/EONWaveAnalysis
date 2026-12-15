#pragma once
#include <eonwave/wave.hpp>

namespace eon::wave {
// One uniformly sampled, half-open cardiac cycle. Times are offsets from
// its first sample. Local speed diagnostics never replace the declared c.
struct Augmentation {
    std::string method = "disabled";
    Scalar p1_s, p2_s, p1_pa, p2_pa, ap_pa, aix;
    std::size_t window_samples{};
};

struct Pulse {
    double period_s{}, sbp{}, dbp{}, map{}, pp{}, max_dp_dt{};
    Scalar foot_s, peak_s, notch_s, p1_s, p2_s, p1, p2, augmentation_pa, aix;
    Scalar c_sos, c_pu, pu_r2;
    std::size_t pu_points{};
    std::string morphology;
    std::string foot_method = "unresolved";
    Augmentation candidate; // exploratory, separate from strict two-peak result
};

struct VelocityWave {
    double u, dp_forward, dp_backward;
    double intensity, forward, backward; // interval dP*dU, W/m²
};

struct Beat {
    Pulse pulse;
    Series pressure;
    std::vector<VelocityWave> waves;
    double dt{};
};

// Pressure in Pa, dt in seconds. A positive window enables an additional
// candidate using a centered quadratic Savitzky-Golay fit on the cycle.
Pulse analyze_pressure(std::span<const double> pressure, double dt,
                       bool smooth=false, double shoulder_window_s=0);

// Supply synchronous pressure (Pa) and mean velocity (m/s). The optional
// symmetric three-point filter is applied to each raw channel once.
Beat analyze_beat(std::span<const double> pressure, std::span<const double> velocity,
                  double dt, double rho, double speed_m_s, bool smooth=false,
                  double shoulder_window_s=0);

struct WaveEvent {
    std::string type; // FCW, FEW, BCW or BEW
    std::size_t intervals{};
    bool wraps{};
    double start_s{}, end_s{}, duration_s{}, peak_s{}, delta_p_pa{};
    double peak_wi{}, integral_wi{}; // W/(m² s²), W/(m² s), signed
};

// Fraction of the larger absolute directional peak, common to both directions.
std::vector<WaveEvent> wave_events(const Beat& beat, double fraction);

struct Transit {
    Scalar foot_delay_s, foot_pwv, correlation_delay_s, correlation_pwv, correlation;
    Scalar pp_ratio;
    bool ambiguous{};
    double correlation_dt{};
};

// Signed circular delays in [-period/2,period/2]. Only resolvable positive
// delays produce a speed. The distance is along the measured path.
Transit transit(const Beat& up, const Beat& down, double distance_m, Scalar timing_bound_s={});
} // namespace eon::wave
