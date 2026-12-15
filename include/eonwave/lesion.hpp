#pragma once
#include <eonwave/wave.hpp>

namespace eon::wave {
// Dimensionless, in the order RMS, maximum absolute, signed systolic
// and signed diastolic error. Jin & Alastruey (2021), Eq. 2.8.
struct WaveformErrors {
    double rms, maximum, systolic, diastolic;
};
enum class Quantity { pressure, flow };
WaveformErrors waveform_errors(std::span<const double> model,std::span<const double> reference,
                               Quantity quantity);

struct LesionBalance {
    double mean_drop_pa,mean_proximal_w,mean_distal_w,mean_loss_w;
    Series proximal_w,distal_w;
};
// One complete uniformly sampled beat. Equal reference area on both sides.
// The instantaneous difference can include storage and can be negative.
LesionBalance lesion_balance(std::span<const double> pp,std::span<const double> qp,
                             std::span<const double> pd,std::span<const double> qd,
                             double area_m2,double rho=1060);

struct LesionBin {
    double hz;
    std::optional<Complex> loaded_r,loaded_t; // B1/F1, F2/F1
    std::optional<Complex> symmetric_r,symmetric_t;
    Scalar condition,passivity_gain,timing_phase_bound_rad;
};
// Two equal, real pressure/flow reference impedances. Only infer intrinsic
// coefficients when the caller explicitly assumes a symmetric reciprocal two-port.
std::vector<LesionBin> lesion_spectrum(const Analysis& proximal,const Analysis& distal,
                                     bool symmetric=false,double relative_floor=1.e-8);
} // namespace eon::wave
