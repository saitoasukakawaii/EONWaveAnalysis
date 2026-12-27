#pragma once
#include <eonwave/periodic.hpp>

namespace eon::wave {
// Signed, time-averaged pressure times flow in W. A complex Zc generally
// couples the two directions. The interaction term can have either sign.
struct WaveWork {
    double forward_w{},backward_w{},interaction_w{},net_w{};
};

struct WaveMode {
    double hz;
    Propagation propagation;
    Complex pf,pb,qf,qb;
    WaveWork work;
    double forward_floor_pa;
    std::optional<Complex> reflection;
    // Bounds on |Pb/Pf| for this harmonic only. Blank if timing uncertainty
    // was not supplied or the forward wave could fall below the floor.
    Scalar min_reflection,max_reflection;
    Scalar timing_phase_bound_rad;
};

// Common pressure/flow clock shift over the entire retained band.
// Encloses the two RMS ranges. Each squared endpoint differs from a
// sampled witness by at most gap_fraction*(pf_rms_pa^2+pb_rms_pa^2),
// up to floating-point error. A large gap signals a loose bound.
struct WaveClockRange {
    double min_pf_rms_pa,max_pf_rms_pa,min_pb_rms_pa,max_pb_rms_pa;
    double gap_fraction;
};

struct DispersiveWaves {
    std::vector<WaveMode> modes; // h=1,...,H, two-sided Fourier normalization
    Series pf,pb,qf,qb;         // zero-mean directional waves on the input grid
    double mean_pa,mean_m3_s;
    double pf_rms_pa,pb_rms_pa,fixed_pf_rms_pa,fixed_pb_rms_pa;
    double pressure_residual_rms_pa,flow_residual_rms_m3_s; // omitted spectral content
    WaveWork work;
    double omitted_w,parseval_error_w;
    std::optional<WaveClockRange> clock;
};

// Separate a single periodic record returned by analyze(). Uses its
// preprocessed P,Q, frequency band, phase bounds, and the local vessel.
// The Station id selects a wall override. No DC or Nyquist separation.
// The fixed comparison uses the same band with Z0 = rho*c/A.
DispersiveWaves separate_dispersive(const Analysis& record,const Station& site,
                                    const LinearModel& model={},double relative_floor=1.e-8);

// Uniform section from the measurement plane to the user-specified load.
// Ratios are guarded after scaling both waves by exp(-gamma*distance).
// scaled_flow_pa is |Zc * Qload * exp(-gamma*distance)|.
struct LoadEstimate {
    double hz,distance_m,round_trip_magnitude;
    double scaled_forward_pa,forward_floor_pa,scaled_flow_pa,flow_floor_pa;
    std::optional<Complex> reflection;            // local complex Zc reference
    std::optional<Complex> impedance;             // Pa s/m^3
    std::optional<Complex> reference_reflection;  // real impedance reference
    Scalar min_reflection,max_reflection;        // |reflection| over clock range
    Scalar min_resistance,max_resistance,min_reactance,max_reactance;
};

// The reference impedance is a positive real number, e.g. rho*c/A.
// Assume no intervening taper, change of material, junction or source.
LoadEstimate estimate_load(const WaveMode& mode,double distance_m,double reference_impedance);
} // namespace eon::wave
