#pragma once
#include <eonwave/periodic.hpp>

namespace eon::wave {
// Inviscid uniform tubes, single flow-controlled inlet, matched proximal
// resistors. Pressure is stored relative to the common terminal outflow.
struct TransientSample {
    Series pressure, flow, terminal_flow; // root and midpoints, by station
};
class CharacteristicTree {
public:
    CharacteristicTree(std::span<const Station> tree,std::span<const RCR> loads,
                       double dt,double rho=1060,double pout=0);
    // Call once per time point starting at t=0. Copy before advancing to
    // branch the exact same state into driven and zero-inflow continuations.
    void step(double inflow);
    TransientSample sample() const;
private:
    struct Tube {
        std::size_t parent{},cursor{};
        double z{},delay{},b{},a{},ratio{},pc{},last_incident{};
        Series forward,backward;
        double read(const Series& buffer,double lag) const;
    };
    std::vector<Tube> tubes_;
    Series conductance_, pressure_,incoming_,returning_;
    double flow_{},pout_{};
    bool started_=false;
};
} // namespace eon::wave
