#pragma once
#include <eonwave/wave.hpp>

namespace eon::wave {
// All three quantities are signed volumes over one accepted step, in m^3.
// The first two use the end geometry. swept_m3 uses the whole trajectory.
struct FaceVolume {
    double spatial_m3,mesh_end_m3,swept_m3;
    double relative_m3() const { return spatial_m3-mesh_end_m3; }
};
struct OpeningStep {
    double dt_s,before_m3,after_m3,divergence_m3;
    FaceVolume entry,exit,wall; // both cuts point downstream, wall outward
    // Optional difference in flow from the preceding beat, at matched phases.
    Scalar entry_last_change_m3_s{},exit_last_change_m3_s{};
};
struct PortTransport {
    double forward_m3,reverse_m3,net_m3;
    double split_low_m3,split_high_m3; // if each defect is split between the two cuts
};
struct OpeningDefect {
    double change_m3,residual_m3,geometry_m3,gcl_error_m3,divergence_error_m3;
};
struct OpeningPressure {
    double entry_pa,exit_pa; // area means
    // Integral of (p-mean(p))*(u-w).n over each cut, positive downstream.
    // Provide both spatial moments on every step, or neither throughout.
    Scalar entry_nonuniform_w{},exit_nonuniform_w{};
};
struct OpeningPowerBin {
    double hz;
    Complex dp_pa,q_m3_s; // two-sided coefficients at the physical phase
    double in_phase_w,quadrature_w; // weighted real and imaginary parts of dp*conj(q)
};
struct OpeningPower {
    double mean_drop_pa,rms_drop_pa,mean_flow_m3_s;
    double entry_uniform_w,exit_uniform_w,dc_w,ac_w,uniform_w;
    Scalar nonuniform_w,total_w; // unknown without spatial moments
    Scalar spectral_error_w;
    std::vector<OpeningPowerBin> bins; // uniform steps only, including DC and any Nyquist bin
};
struct OpeningSummary {
    PortTransport entry,exit;
    double period_s;
    double change_m3,wall_m3,gross_m3,signed_defect_m3,abs_defect_m3;
    double abs_divergence_m3,abs_geometry_m3,max_gcl_m3,max_divergence_error_m3;
    double roundoff_m3,threshold_m3,margin_m3;
    Scalar critical_rtol; // equality already fails, absent for zero gross or rim-only cuts
    Scalar last_beat_change_m3;
    std::string direction,reason;
};
struct OpeningCycle: OpeningSummary {
    std::vector<OpeningDefect> steps;
    std::optional<OpeningPower> power;
};
struct OpeningEnvelope {
    double minimum_net_m3,maximum_net_m3,min_margin_m3,max_threshold_m3;
    Scalar maximum_drift_m3,min_margin_fraction;
    std::string direction,reason;
};

// Summaries from audit_opening for the same physical opening and period.
// Allow for the full observed change in last-beat net volume on each
// grid before requiring a common direction.
OpeningEnvelope compare_openings(std::span<const OpeningSummary> records);

// One complete, possibly nonuniform backward-Euler record. The pressure
// and velocity spaces are not assumed to have pointwise mass balance.
// Interior counts refer to P1 velocity nodes off the no-slip rim.
OpeningCycle audit_opening(std::span<const OpeningStep> steps,double period_s,
                           std::size_t entry_interior,std::size_t exit_interior,
                           double absolute_m3=1.e-15,double relative=0.,
                           std::span<const OpeningPressure> pressure={});
} // namespace eon::wave
