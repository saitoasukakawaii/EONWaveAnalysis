#pragma once
#include <eonwave/impedance.hpp>

namespace eon::wave {
// Both ends of an edge are traversable. Only degree-one nodes use explicit
// pressure reflection coefficients, including the launch node.
struct TrackEdge {
    std::string id, from, to;
    double length_m;
    Vessel vessel;
    Scalar from_reflection, to_reflection;
};
struct TrackSettings {
    std::string source, probe; // edge IDs, launch from source.from
    double fraction=.5, horizon_s=1, floor=.001, rho=1060;
    std::optional<std::string> via; // node visited before crossing the probe
    std::size_t max_paths=5000000;
    bool reflections=false; // disjoint groups and (on trees) probe-relative return map
};
struct Path {
    double delay_s, gain;
    bool forward, via;
    // Signed 1-based edge indices in traversal order.
    std::vector<int> edges;
};
struct Arrival {
    double delay_s{}, forward{}, backward{}, via_forward{}, via_backward{};
    std::size_t forward_count{}, backward_count{}, via_count{};
};
// Count only returns along the same edge. Signed incident arc at the
// last such event, or zero for all-transmission paths (including loops).
struct ReflectionGroup {
    std::size_t order;
    int incident;
    std::vector<Arrival> arrivals;
};
// Direct out-and-back path from the probe into its downstream subtree.
// These pressure gains exclude upstream propagation and subsequent echoes.
struct ReturnSite {
    int incident;
    double distance_m,delay_s,outward,inward,reflection;
    double sensitivity() const { return outward*inward; }
    double gain() const { return sensitivity()*reflection; }
};
struct Trace {
    double probe_z{};
    std::size_t launched{}, pruned{}, depth{};
    std::vector<Arrival> arrivals;
    std::vector<Path> paths; // retained only on request
    std::vector<ReflectionGroup> groups;
    std::vector<ReturnSite> returns; // empty for cyclic graphs
    std::size_t outside_window{}; // branches unable to reach the probe by the horizon
};
Trace trace_waves(std::span<const TrackEdge> graph,const TrackSettings& settings,
                  bool retain_paths=false);

struct Reconstructed {
    Series pf,pb,q,via_p;
};
// Causal response to uniformly sampled forward pressure at the source.
// Linear interpolation, zero before sample zero. Returns as many points as input.
Reconstructed convolve(const Trace& trace, std::span<const double> input, double dt);
Reconstructed convolve(std::span<const Arrival> arrivals,double probe_z,
                       std::span<const double> input,double dt);

struct TerminalReturn {
    RCR load;
    int incident; // signed arc pointing out of the network
    double z, gamma_high, gamma_dc, tau_s;
    Reconstructed last; // all paths whose last peripheral return was here
};
struct RcrTrace {
    double probe_z;
    Reconstructed total,conduit,single,repeated;
    std::vector<TerminalReturn> terminals;
};
// Causal characteristic propagation with resting loads. One RCR per outlet
// edge. The source coefficient acts in addition to the injected pressure.
// "single" counts one peripheral return, allowing any junction/inlet echoes.
// reflections=true also resolves each last outlet. No via or path pruning.
RcrTrace track_rcr(std::span<const TrackEdge> graph,const TrackSettings& settings,
                   std::span<const RCR> loads,std::span<const double> input,
                   double dt,std::size_t substeps=1);
} // namespace eon::wave
