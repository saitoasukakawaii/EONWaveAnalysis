#pragma once
#include "perturbation.hpp"

namespace eon::wave::detail::perturbation {
using Incident=std::vector<std::vector<Waves>>;

// Solve for total-pressure and flow increments driven by distributed
// emissions and kinetic end corrections. The inlet flux increment is zero.
struct ForcedTree {
    std::vector<std::vector<Edge>> edges;
    Series resistance,compliance;
    ForcedTree(std::size_t n,std::size_t count)
        :edges(n,std::vector<Edge>(count)),resistance(n),compliance(n) {}

    // With no previous expansion, add the increments to the linear state.
    // Incident characteristics, if requested, include any unretained bins.
    void solve(const PeriodicSolution& base,std::span<const Station> tree,std::span<const RCR> loads,
               std::vector<SecondOrderBin>& bins,std::size_t retained,Incident* incident,
               const std::vector<SecondOrderBin>* previous=nullptr);
};
} // namespace eon::wave::detail::perturbation
