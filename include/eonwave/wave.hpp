#pragma once

#include <complex>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace eon::wave {
using Complex = std::complex<double>;
using Series = std::vector<double>;
using Scalar = std::optional<double>;

struct Vessel {
    double area_m2, speed_m_s;
    std::string speed_source;
    double impedance(double rho) const;
};

struct Reservoir {
    double resistance, compliance, asymptote_pa, initial_pa;
};

struct Settings {
    double rho = 1060;
    unsigned harmonics = 32; // excludes DC, capped below Nyquist
    double relative_floor = 1e-8;
    bool smooth = false;
    Scalar timing_bound_s; // max relative skew between any two channels
};

struct Sample {
    double p, q, pf, pb, qf, qb; // separated fluctuations relative to first sample
    double dpf, dpb; // increments over the preceding interval
    double wi, wif, wib; // derivative product, W m^-2 s^-2
    double wp, wpf, wpb, hydraulic; // incremental wave power and P Q, W
    Scalar reservoir, excess;
};

struct Bin {
    double hz;
    Complex p, q, pf, pb;
    std::optional<Complex> zin, reflection;
    Scalar timing_phase_bound_rad;
};

struct Analysis {
    double start_s, dt, z;
    std::vector<Sample> samples;
    std::vector<Bin> bins;
    Scalar reflection_magnitude, reflected_power_ratio;
};

Analysis analyze(std::span<const double> time, std::span<const double> pressure,
                 std::span<const double> flow, const Vessel& vessel,
                 const Settings& options = {}, std::optional<Reservoir> reservoir = {});

struct Transfer {
    double hz;
    std::optional<Complex> gain;
    Scalar attenuation_np_m, delay_s, phase_speed_m_s, phase_residual_rad;
};
// Uses phase branch closest to the path's expected delay.
std::vector<Transfer> transfer(const Analysis& up, const Analysis& down,
                               double distance_m, double expected_delay_s,
                               double relative_floor = 1e-8);

// Root station sits at x=0. Other stations terminate their incoming segment.
// Parents must precede children. A missing leaf load means unknown.
struct Station {
    std::string id;
    std::optional<std::size_t> parent;
    double length_m;
    Vessel vessel;
    Scalar load;
};

struct Junction {
    double distance_m, one_way_s;
    Scalar reflection, transmission, echo_gain;
    double path_gain; // outward and return transmissions through ancestors
    Scalar incoming_power_fraction; // at parent, relative to incident power there
};

std::vector<Junction> scatter(std::span<const Station> tree, double rho = 1060);

struct Echo {
    std::size_t station;
    double delay_s, predicted_gain;
    Scalar fitted_gain, signed_match;
    bool overlaps, outside_record;
};
// Single-bounce predictions and independent projections on the root trace.
std::vector<Echo> locate(const Analysis& root, std::span<const Junction> network);
} // namespace eon::wave
