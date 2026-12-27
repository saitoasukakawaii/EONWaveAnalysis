// Compare the periodic graph with a time-marching characteristic calculation.
// Measurements are at the actual vessel midpoints, plus the inlet and all RCRs.
#include "../src/arterial_csv.hpp"
#include <eonwave/graph.hpp>
#include <eonwave/transient.hpp>
#include <array>
#include <iostream>
#include <numbers>

using namespace eon::wave;

namespace {
constexpr double period = .8;
constexpr std::array<unsigned,4> harmonics{0, 1, 3, 7};
constexpr std::array<Complex,4> amplitudes{
    Complex{12.e-6,0}, {3.e-6,-8.e-6}, {-2.e-6,3.e-6}, {1.5e-6,2.e-6}
};

Graph at_midpoints(const std::vector<Station>& tree, const std::vector<RCR>& loads, double rho) {
    Graph g;
    g.rho = rho;
    g.loads = loads;
    for (const auto& s : tree) g.nodes.push_back(s.id);
    for (std::size_t i=1; i<tree.size(); ++i) {
        const auto& s = tree[i];
        const std::string mid = "mid_" + s.id;
        g.nodes.push_back(mid);
        g.segments.push_back({"in_"+s.id, tree.at(s.parent.value()).id, mid,
                              s.length_m/2, s.vessel, s.vessel});
        g.segments.push_back({"out_"+s.id, mid, s.id, s.length_m/2, s.vessel, s.vessel});
    }
    return g;
}

struct Norm {
    double sum = 0, reference = 0;
    void add(double a, double b) {
        sum += (a-b)*(a-b);
        reference += b*b;
    }
    double relative() const {
        if (!(reference>0 && std::isfinite(reference+sum)))
            throw std::runtime_error("zero or nonfinite comparison norm");
        return std::sqrt(sum/reference);
    }
};
struct Error {
    double pressure, flow, terminal, drift;
    double maximum() const { return std::max({pressure,flow,terminal}); }
};

Error march(const std::vector<Station>& tree, const Graph& g, unsigned steps) {
    const auto n = tree.size();
    std::vector<GraphResponse> bins;
    for (unsigned b=0; b<harmonics.size(); ++b) {
        std::vector<Complex> input(g.nodes.size());
        input[0] = amplitudes[b];
        bins.push_back(solve_graph(g, harmonics[b]/period, input));
        if (!(bins.back().max_imbalance_m3_s<1.e-16 && bins.back().scaled_residual<1.e-12))
            throw std::runtime_error("frequency-domain imbalance");
    }
    std::vector<std::size_t> terminal_nodes;
    for (const auto& load : g.loads) {
        auto it = std::find_if(tree.begin(),tree.end(),[&](const Station& s){ return s.id==load.id; });
        if (it==tree.end()) throw std::runtime_error("missing terminal");
        terminal_nodes.push_back(static_cast<std::size_t>(it-tree.begin()));
    }
    using Phase = std::array<Complex,harmonics.size()>;
    std::vector<Phase> phasors(steps);
    std::vector<double> inlet(steps);
    for (unsigned k=0; k<steps; ++k) {
        for (unsigned b=0; b<harmonics.size(); ++b) {
            phasors[k][b] = std::polar(1.,2*std::numbers::pi*harmonics[b]*k/steps);
            inlet[k] += (phasors[k][b]*amplitudes[b]).real();
        }
    }
    CharacteristicTree solver(tree,g.loads,period/steps,g.rho);
    // Smooth startup suppresses delay-line transients. A full additional
    // beat is retained to bound remaining drift independently of agreement.
    constexpr unsigned warmup=46;
    for (unsigned beat=0; beat<warmup; ++beat)
        for (unsigned k=0; k<steps; ++k) {
            const double u=std::min(1.,(beat+double(k)/steps)/4);
            solver.step(inlet[k]*(.5-.5*std::cos(std::numbers::pi*u)));
        }
    std::vector<TransientSample> previous;
    previous.reserve(steps);
    for (double q : inlet) {
        solver.step(q);
        previous.push_back(solver.sample());
    }
    Norm p, q, outlet, dp, dq, dout;
    for (unsigned k=0; k<steps; ++k) {
        solver.step(inlet[k]);
        const auto a = solver.sample();
        const auto& prior = previous[k];
        for (std::size_t i=0; i<n; ++i) {
            double reference_p=0, reference_q=0;
            for (std::size_t b=0; b<bins.size(); ++b) {
                const Complex w = phasors[k][b];
                reference_p += (w*bins[b].pressure[i ? n+i-1 : 0]).real();
                reference_q += (w*(i ? bins[b].flow[2*i-2].end : amplitudes[b])).real();
            }
            p.add(a.pressure[i], reference_p);
            if (i) q.add(a.flow[i], reference_q); // exclude prescribed inlet Q
            dp.add(a.pressure[i], prior.pressure[i]);
            if (i) dq.add(a.flow[i], prior.flow[i]);
        }
        for (std::size_t j=0; j<terminal_nodes.size(); ++j) {
            const auto i=terminal_nodes[j];
            double reference=0;
            for (std::size_t b=0; b<bins.size(); ++b)
                reference += (phasors[k][b]*bins[b].terminal[j]).real();
            outlet.add(a.terminal_flow[i], reference);
            dout.add(a.terminal_flow[i], prior.terminal_flow[i]);
        }
    }
    return {p.relative(), q.relative(), outlet.relative(),
            std::max({dp.relative(),dq.relative(),dout.relative()})};
}
} // namespace

int main(int argc, char** argv) try {
    if (argc!=3) throw std::invalid_argument("expected data directory and number of vessels");
    const auto count=csv::number<unsigned>(argv[2]);
    const double rho=count==9 ? 1060. : 1050.;
    const std::filesystem::path folder(argv[1]);
    auto tree=csv::geometry(folder/"arteries.csv");
    const auto loads=csv::terminals(folder/"loads.csv",tree,"total",rho);
    if (tree.size()!=count+1 || loads.size()!=(count==9 ? 5 : 28))
        throw std::runtime_error("unexpected reference network");
    const auto g=at_midpoints(tree,loads,rho);
    std::cout << "segments,steps_per_beat,dt_s,pressure_l2,mid_flow_l2,outlet_l2,cycle_drift_l2\n";
    double previous=1;
    for (const auto steps : {1600u,3200u,6400u}) {
        const auto r=march(tree,g,steps);
        std::cout << std::setprecision(10) << count << ',' << steps << ',' << period/steps << ','
                  << r.pressure << ',' << r.flow << ',' << r.terminal << ',' << r.drift << '\n';
        if (!(r.drift<1.e-7 && r.maximum()<.6*previous))
            throw std::runtime_error("time refinement or periodicity failure");
        previous=r.maximum();
    }
    if (!(previous<1.e-4)) throw std::runtime_error("time and graph solutions disagree");
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
