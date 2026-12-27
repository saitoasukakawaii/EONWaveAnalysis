#pragma once
#include <eonwave/periodic.hpp>
#include <eonwave/stenosis.hpp>

namespace eon::wave {
// Inviscid uniform tubes, single flow-controlled inlet, RCR loads (Rp >= 0).
// Pressure is stored relative to the common terminal outflow.
struct TransientSample {
    Series pressure, flow, terminal_flow; // root and midpoints, by station
};
// The next incoming wave and the implicit venous load reduced to two ports.
// Pao = intercept + Z0 Qao + inlet.drop(Qao), Pv = venous_intercept - Rv Qreturn.
struct CirculationPorts {
    double intercept, z0, venous_intercept, venous_resistance;
    StenosisLoss inlet{};
};
class CharacteristicTree {
public:
    CharacteristicTree(std::span<const Station> tree,std::span<const RCR> loads,
                       double dt,double rho=1060,double pout=0,
                       std::span<const Stenosis> stenoses={});
    // Call once per time point starting at t=0. Copy before advancing to
    // branch the exact same state into driven and zero-inflow continuations.
    void step(double inflow);
    TransientSample sample() const;
    // Last step, in input order. Invalidated by the next step.
    std::span<const StenosisSample> stenosis_samples() const;
    CirculationPorts ports(double venous_pa,double venous_compliance) const;
    // Use the venous end pressure from ports() for this same step.
    void step_coupled(double inflow,double venous_end_pa);
    // Stored volume relative to the initial state, recomputed from delay
    // buffers and RCR capacitors. Excludes heart and venous compartment.
    double stored_volume_change() const;
private:
    struct Tube {
        std::size_t parent{},cursor{};
        double z{},delay{},b{},a{},ratio{},pc{},last_incident{};
        double compliance{},distal{},weight{},slope{},half_sum{},incident_gain{};
        Series forward,backward;
        std::vector<std::size_t> children;
        std::optional<std::size_t> lesion;
        StenosisLoss loss{};
        bool nonlinear=false;
        double read(const Series& buffer,double lag) const;
    };
    double junction_pressure(std::size_t i) const;
    std::vector<StenosisSample> samples_;
    void advance(double inflow,Scalar venous_end_pa);
    std::vector<Tube> tubes_;
    Series conductance_, pressure_,incoming_,returning_;
    double flow_{},pout_{},dt_{};
    bool started_=false;
};
} // namespace eon::wave
