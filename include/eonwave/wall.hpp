#pragma once
#include <eonwave/wave.hpp>

namespace eon::wave {
// Fit P = constant + K sqrt(A) + D d sqrt(A)/dt on the retained
// harmonics. Coefficients are signed. Negative loss is a diagnostic.
struct WallFit {
    std::string status;
    std::size_t harmonics{};
    double period_s{},reference_area_m2{},density_kg_m3{};
    double min_area_m2{},max_area_m2{};
    std::string reference_position; // below, inside (inclusive), above observed extrema
    Scalar stiffness_pa_m,rate_pa_s_m,beta_n_m,gamma_kg_s;
    Scalar speed_m_s,wall_time_s,operating_speed_m_s;
    Scalar operating_area_m2,pressure_at_reference_pa;
    Scalar pressure_rms_pa,residual_rms_pa,relative_residual;
    Scalar loop_work_n,loop_gamma_kg_s;
    Scalar timing_bound_s,min_stiffness_pa_m,max_stiffness_pa_m;
    Scalar min_gamma_kg_s,max_gamma_kg_s,min_speed_m_s,max_speed_m_s;
    Scalar min_wall_time_s,max_wall_time_s;
    Scalar min_reference_pressure_pa,max_reference_pressure_pa;
    // Direct witnesses for P(t - probe) and P(t + probe) at fixed area.
    Scalar probe_shift_s,gamma_lag_kg_s,gamma_lead_kg_s;
    std::string loss_under_timing; // positive, negative, sign_change, uncertain, or empty
};

// One synchronous, evenly spaced, half-open beat. Exclude DC and
// Nyquist. A supplied timing bound is a relative P/A skew, in seconds.
WallFit fit_wall(std::span<const double> pressure_pa,std::span<const double> area_m2,
                 double dt_s,double reference_area_m2,double density_kg_m3,
                 std::size_t harmonics,Scalar timing_bound_s={});
} // namespace eon::wave
