#pragma once
#include <eonwave/wave.hpp>
#include <memory>

namespace eon::wave {
// One scalar channel. Times are increasing seconds relative to the
// simulation origin, not necessarily on a grid or within a single beat.
struct ObservationFit {
    double period_s,largest_gap_s,condition_bound,residual_rms,fundamental_floor;
    std::vector<Complex> modes; // DC, then normalized positive frequencies
};

// Joint unweighted least squares. Harmonics=0 fits only a constant.
// condition_bound encloses the 2-norm condition number of the design.
ObservationFit fit_observations(std::span<const double> times,std::span<const double> measured,
                                double period_s,unsigned harmonics);

struct BandError {
    // Percent of the fitted fundamental. The first entry follows
    // Alastruey et al. (2011), Eq. 11. The last three use RMS.
    double amplitude_mae_pct,magnitude_rms_pct,phase_rms_pct,complex_rms_pct;
};

// Both limits inclusive. No normalized score for a weak first harmonic.
std::optional<BandError> compare_band(const ObservationFit& fit,std::span<const Complex> simulated,
                                      unsigned first,unsigned last);

enum class ObservedField { pressure, flow };
struct ObservationScore;

// Normalized squared error for a shift of the simulated waveform.
// F(x) = rms_pct^2 + 2 Re sum_h c[h-1] (exp(i h x) - 1),
// x = 2 pi shift_s / period_s. Coefficients include cross frequencies.
class ObservationClock {
public:
    double period_s() const;
    double rms_pct() const;
    std::span<const Complex> squared_modes() const;
    // Direct evaluation on the original samples, also used by the
    // interval search close to cancellation of the squared polynomial.
    double rms_at(double shift_s) const;
private:
    struct Data;
    std::shared_ptr<const Data> data;
    explicit ObservationClock(double,std::span<const Complex>,double,const Series&,
                              std::span<const double>,const Series&);
    friend ObservationScore compare_observations(std::span<const double>,std::span<const double>,double,
                                                  std::span<const Complex>,ObservedField,bool);
};

struct ObservationScore {
    Series predicted;       // in measurement order, no interpolation
    double bias,rmse;       // simulated minus observed, original units
    Scalar relative_rms_pct,ac_l2_pct;
    std::optional<ObservationClock> clock;
};

// Use all simulated modes at the supplied times. Relative RMS uses
// instantaneous positive pressure or the positive measured flow peak.
ObservationScore compare_observations(std::span<const double> times,std::span<const double> measured,
                                      double period_s,std::span<const Complex> simulated,
                                      ObservedField field,bool clock=false);

// Signed contributions to model minus reference error, at the original
// timestamps. Sum over DC and positive harmonics to recover the RMSE
// change and, when defined, the change in percentage points.
struct ObservationChange {
    double rmse;
    Scalar relative_rms_pp;
};

// Unequal bands are zero-extended. The symmetric split uses both full
// residuals, so cross terms on a nonuniform clock are included.
std::vector<ObservationChange> observation_changes(std::span<const double> times,
        std::span<const double> measured,double period_s,std::span<const Complex> model,
        std::span<const Complex> reference,ObservedField field);

struct ObservationRange {
    double minimum,maximum;  // outer bounds, in % or percentage points
    double min_gap,max_gap;  // distances to sampled witnesses
};

// One shared shift across sites and harmonics. Bound the arithmetic mean
// of the RMS percentages, optionally minus the mean for the same sites
// under a reference model evaluated at exactly the same shift.
ObservationRange observation_range(std::span<const ObservationClock> scores,double bound_s,
                                    std::span<const ObservationClock> reference={});
} // namespace eon::wave
