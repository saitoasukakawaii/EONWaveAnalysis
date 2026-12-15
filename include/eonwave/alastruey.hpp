#pragma once
#include <eonwave/wave.hpp>

namespace eon::wave {
// Use the same preprocessing on both runs. A half-open, uniform beat starts
// at ejection. All pressures are in Pa in a common gauge, flows in m^3/s.
struct History {
    double tau_s, outflow_pa;
    Series continuation_pa{}; // optional 2N zero-inflow samples from Eq. 15
};

struct TerminalTrace {
    double rp, rd, compliance;
    Series q, stopped; // N outflow samples and 2N after suspending ejection
};

struct Distributed {
    double resistance, compliance;
    History history;
    Series reservoir_pa;
};

// Eqs. 10, 11 and 15. Total compliance includes conduit and peripheral terms.
Distributed distributed_reservoir(const Analysis& inlet,double total_compliance,
                                  double outflow_pa,std::span<const TerminalTrace> terminals);

struct Intensity {
    double total, forward, backward; // dP dU, W/m^2, zero at sample zero
};

struct HistorySample {
    double pressure, previous, older, cycle; // pressure = Pout + previous + older
    double flow, cycle_flow;
    Intensity original, corrected;
};

struct ConduitSample {
    double p, q, peripheral_p, peripheral_q;
    double forward_p, backward_p;
    double cardiac_p, vascular_p, cardiac_q, vascular_q;
    Intensity intensity;
    Scalar cycle_peripheral_p;
};

struct Combined {
    Series excess_w3, reservoir_w3;
    std::vector<HistorySample> history;
    std::vector<ConduitSample> conduit;
    double arrival_s{};
    Scalar history_fraction, previous_fraction, conduit_fraction;
};

// Eq. 14 uses inlet flow delayed to the station. The root must be the actual
// inlet. Use a null matched pointer to omit the paired simulation.
// Velocity, when supplied, is synchronous filtered Q/A(t) for this station.
Combined decompose(const Analysis& inlet, const Analysis& local, const Vessel& vessel,
                   double rho, double arrival_s, bool is_inlet,
                   const std::optional<History>& history, const Analysis* matched=nullptr,
                   double matched_reference_pa=0, std::span<const double> velocity={});
} // namespace eon::wave
