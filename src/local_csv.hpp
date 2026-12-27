#pragma once
#include <eonwave/pulse.hpp>
#include <ostream>

namespace eon::wave::csv {
inline constexpr auto local_columns=
    ",c_sos_m_s,early_start_s,early_points,c_pu_m_s,pu_r2,c_lndu_m_s,lndu_r2,"
    "c_qa_m_s,qa_r2,c_pu_lndu_mean_m_s,late_start_s,late_points,c_d2p_m_s,d2p_r2,"
    "c_d2p_cycle_m_s,d2p_cycle_r2,early_wi_ratio";

inline void write_local_fields(std::ostream& out,const Beat& b) {
    const auto& r=b.pulse;
    const auto a=b.area_loops.value_or(AreaLoops{});
    auto field=[&](Scalar x) {
        out<<',';
        if (x) out<<*x;
    };
    field(r.c_sos);
    out<<',';
    if (r.pu_points) out<<r.pu_start*b.dt;
    out<<','<<r.pu_points;
    for (auto x:{r.c_pu,r.pu_r2,a.ln_du.speed_m_s,a.ln_du.r2,a.qa.speed_m_s,a.qa.r2,
                 a.mean_pu_ln_du}) field(x);
    out<<',';
    if (a.late_points) out<<a.late_start*b.dt;
    out<<','<<a.late_points;
    for (auto x:{a.d2p.speed_m_s,a.d2p.r2,a.d2p_cycle.speed_m_s,a.d2p_cycle.r2,
                 r.early_wi_ratio}) field(x);
}
} // namespace eon::wave::csv
