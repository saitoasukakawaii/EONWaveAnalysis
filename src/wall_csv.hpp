#pragma once
#include <eonwave/wall.hpp>
#include <ostream>

namespace eon::wave::csv {
inline constexpr auto wall_columns=
    ",wall_status,harmonics,period_s,reference_area_m2,density_kg_m3,"
    "stiffness_pa_m,rate_pa_s_m,beta_n_m,gamma_kg_s,c_wall_m_s,wall_time_s,c_operating_m_s,"
    "pressure_rms_pa,residual_rms_pa,relative_residual,loop_work_n,loop_gamma_kg_s,"
    "timing_bound_s,min_stiffness_pa_m,max_stiffness_pa_m,min_gamma_kg_s,max_gamma_kg_s,"
    "min_c_wall_m_s,max_c_wall_m_s,min_wall_time_s,max_wall_time_s,"
    "probe_shift_s,gamma_lag_kg_s,gamma_lead_kg_s,loss_under_timing,"
    "operating_area_m2,pressure_at_reference_pa,min_reference_pressure_pa,max_reference_pressure_pa,"
    "min_area_m2,max_area_m2,reference_position";

inline void write_wall_fields(std::ostream& out,const WallFit& w) {
    out<<','<<w.status<<','<<w.harmonics<<','<<w.period_s
       <<','<<w.reference_area_m2<<','<<w.density_kg_m3;
    for (const auto& x:{w.stiffness_pa_m,w.rate_pa_s_m,w.beta_n_m,w.gamma_kg_s,
                        w.speed_m_s,w.wall_time_s,w.operating_speed_m_s,
                        w.pressure_rms_pa,w.residual_rms_pa,w.relative_residual,
                        w.loop_work_n,w.loop_gamma_kg_s,w.timing_bound_s,
                        w.min_stiffness_pa_m,w.max_stiffness_pa_m,
                        w.min_gamma_kg_s,w.max_gamma_kg_s,w.min_speed_m_s,w.max_speed_m_s,
                        w.min_wall_time_s,w.max_wall_time_s,w.probe_shift_s,
                        w.gamma_lag_kg_s,w.gamma_lead_kg_s}) {
        out<<',';
        if (x) out<<*x;
    }
    out<<','<<w.loss_under_timing;
    for (const auto& x:{w.operating_area_m2,w.pressure_at_reference_pa,
                        w.min_reference_pressure_pa,w.max_reference_pressure_pa}) {
        out<<',';
        if (x) out<<*x;
    }
    out<<','<<w.min_area_m2<<','<<w.max_area_m2<<','<<w.reference_position;
}
} // namespace eon::wave::csv
