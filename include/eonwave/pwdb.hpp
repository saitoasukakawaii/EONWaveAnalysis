#pragma once
#include <eonwave/pulse.hpp>

namespace eon::wave {
// Archive audit only. The pressure input is the full-precision 500 Hz
// PWDB v0.2.0 MAT export in mmHg, in its original sample order.
struct PwdbHistory {
    Series pressure_pa; // after the archive's linear continuity correction
    double ramp_pa{};   // additive correction at the final sample
    std::size_t changed{}; // samples differing from direct multiplication by 133.33
};

// Recover a centipascal-grid history, replay the correction and verify
// that every sample exports back to the given binary64 value.
PwdbHistory pwdb_history(std::span<const double> exported_mmhg);

struct PwdbSelection {
    PwdbLandmarks landmarks;
    Scalar f_s,dia_s;
    std::string order; // empty for incomplete landmarks
};

struct PwdbReplay {
    PwdbSelection archive;
    // Compare extrema on the exact rational grid. Both selections use
    // the same corrected Pa samples to evaluate their pressure indices.
    PwdbSelection grid;
    std::string change; // missing, availability, landmark or same
    double ramp_pa{};
    std::size_t changed{};
    std::size_t minima{}; // earliest file minimum wins, unlike the ordinary cyclic tie break
};

// Diagnostic reconstruction, separate from the ordinary pulse estimator.
// Times are relative to the first input sample. An archive_only result
// reports the historical AP/AIx even when peak order is unsuitable.
PwdbReplay pwdb_replay(std::span<const double> exported_mmhg);
} // namespace eon::wave
