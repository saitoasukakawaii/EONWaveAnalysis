#pragma once
#include <eonwave/periodic.hpp>

namespace eon::wave {
// Inviscid uniform tubes, single flow-controlled inlet, matched proximal
// resistors. Pressure is stored relative to the common terminal outflow.
struct TransientSample {
    Series pressure, flow, terminal_flow; // root and midpoints, by station
};
// The next incoming wave and the implicit venous load reduced to two ports.
// Pao = intercept + Z0 Qao, Pv = venous_intercept - Rv Qreturn.
struct CirculationPorts {
    double intercept, z0, venous_intercept, venous_resistance;
};
class CharacteristicTree {
public:
    CharacteristicTree(std::span<const Station> tree,std::span<const RCR> loads,
                       double dt,double rho=1060,double pout=0);
    // Call once per time point starting at t=0. Copy before advancing to
    // branch the exact same state into driven and zero-inflow continuations.
    void step(double inflow);
    TransientSample sample() const;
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
        double compliance{},distal{},weight{},slope{};
        Series forward,backward;
        double read(const Series& buffer,double lag) const;
    };
    void advance(double inflow,Scalar venous_end_pa);
    std::vector<Tube> tubes_;
    Series conductance_, pressure_,incoming_,returning_;
    double flow_{},pout_{},dt_{};
    bool started_=false;
};
} // namespace eon::wave
