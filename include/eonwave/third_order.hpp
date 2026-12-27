#pragma once
#include <eonwave/second_order.hpp>

namespace eon::wave {
// The second-order response is solved through 2H internally. Both public
// spectra contain 0..H, on the same clock as the original linear solution.
struct ThirdOrderSolution {
    SecondOrderSolution second;
    // Same station layout, including static and total pressure, now through order three.
    std::vector<SecondOrderBin> bins;
    std::pair<Series,Series> signals(std::size_t station,bool midpoint=true) const;
    Series midpoint_area(std::size_t station) const;
    SegmentEnds endpoints(std::size_t station,bool area=false) const;
};

// Elastic or Voigt tree, prescribed flow and fixed-profile drag. Quadratic
// modes above the input Nyquist can mix back into the requested band.
ThirdOrderSolution solve_third_order(std::span<const Station> tree,std::span<const RCR> loads,
                                     std::span<const double> inflow,double dt,unsigned harmonics,
                                     const LinearModel& model={});
} // namespace eon::wave
