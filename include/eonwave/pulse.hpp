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

// PWDB-style landmarks on one half-open, 500 Hz pressure beat.
// Times in seconds relative to the original first sample. The optional
// AP is raw P(p2pk)-P(p1in), not the difference between two peak heights.
enum class PwdbFilter { raw, kaiser, butterworth };
// The last two variants compare one-based sample numbers with the
// 100/180 ms limits. Archive also retains d4 for the final fallback.
// All returned times remain zero-based.
enum class PwdbP1 { table, fourth, fourth_indexed, archive };
struct PwdbOptions {
    PwdbFilter filter=PwdbFilter::raw;
    double butterworth_hz=16.75;
    PwdbP1 p1_rule=PwdbP1::table;
};
struct PwdbLandmarks {
    std::string status,filter,p1_fallback,p1_method;
    Scalar cutoff_hz; // half-power frequency of the composite response, absent for raw
    Scalar origin_s,peak_s,ms_s,a_s,b_s,c_s,d_s,e_s;
    Scalar p1in_s,p1pk_s,p2in_s,p2pk_s,ap_pa,aix;
};

// Independent implementation of the rules in Charlton et al. (2019),
// Table A3. Derivatives use the measured pressure by default. The two
// optional low-pass paths are for sensitivity tests, see docs/pwdb-landmarks.md.
PwdbLandmarks pwdb_landmarks(std::span<const double> pressure_pa,PwdbOptions options={});

struct Pulse {
    double period_s{}, sbp{}, dbp{}, map{}, pp{}, max_dp_dt{};
    Scalar foot_s, peak_s, notch_s, p1_s, p2_s, p1, p2, augmentation_pa, aix;
    Scalar c_sos, c_pu, pu_r2;
    std::size_t pu_points{};
    std::string morphology;
    std::string foot_method = "unresolved";
    Augmentation candidate; // exploratory, separate from strict two-peak result
    std::size_t pu_start{}; // first sample modulo beat length, if pu_points > 0
    Scalar early_wi_ratio; // sum |dI-| / sum dI+ inside the PU window
};

struct VelocityWave {
    double u, dp_forward, dp_backward;
    double intensity, forward, backward; // interval dP*dU, W/m²
};

struct LoopFit {
    Scalar speed_m_s, r2;
};

struct AreaLoops {
    LoopFit ln_du, qa; // same sample window as PU
    LoopFit d2p, d2p_cycle; // late diastole and full-cycle elastic comparison
    Scalar mean_pu_ln_du;
    std::size_t late_start{}, late_points{};
};

struct Beat {
    Pulse pulse;
    Series pressure;
    std::vector<VelocityWave> waves;
    double dt{};
    std::optional<AreaLoops> area_loops{};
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

// Simultaneous P, Q and time-varying A (Pa, m^3/s, m^2). U = Q/A before
// filtering. Loop estimates are diagnostics and do not set the wave impedance.
Beat analyze_flow_beat(std::span<const double> pressure, std::span<const double> flow,
                       std::span<const double> area, double dt, double rho,
                       double speed_m_s, bool smooth=false, double shoulder_window_s=0);

struct WaveEvent {
    std::string type; // FCW, FEW, BCW or BEW
    std::size_t intervals{};
    bool wraps{};
    double start_s{}, end_s{}, duration_s{}, peak_s{}, delta_p_pa{};
    double peak_wi{}, integral_wi{}; // W/(m² s²), W/(m² s), signed
};

// Fraction of the larger absolute directional peak, common to both directions.
std::vector<WaveEvent> wave_events(const Beat& beat, double fraction);
std::vector<WaveEvent> wave_events(std::span<const VelocityWave> waves, double dt, double fraction);

struct Transit {
    Scalar foot_delay_s, foot_pwv, correlation_delay_s, correlation_pwv, correlation;
    Scalar pp_ratio;
    bool ambiguous{};
    double correlation_dt{};
};

// Signed circular delays in [-period/2,period/2]. Only resolvable positive
// delays produce a speed. The distance is along the measured path.
Transit transit(const Beat& up, const Beat& down, double distance_m, Scalar timing_bound_s={});

// One locally cropped cycle. onset_s is its signed starting time relative
// to the common origin (within one local cycle). foot_s is measured from
// that start in [0,period_s). An absent foot is a valid missing observation.
struct FootClock {
    double onset_s{}, period_s{}, sample_s{};
    Scalar foot_s;
};

struct FootTransit {
    Scalar delay_s, speed_m_s, min_speed_m_s, max_speed_m_s;
    std::string status, range_status;
};

// The foot must be close to the crop origin. Unwrap each local offset
// first, then reduce the arrival difference on the common reference clock.
// timing_bound_s bounds the *relative* delay after these choices, in seconds.
// Only report a range when the entire interval resolves positive speeds.
FootTransit foot_transit(const FootClock& up, const FootClock& down,
                         double distance_m, double reference_period_s,
                         Scalar timing_bound_s={});
} // namespace eon::wave
