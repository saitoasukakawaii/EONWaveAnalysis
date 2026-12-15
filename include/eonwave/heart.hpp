#pragma once
#include <eonwave/transient.hpp>

namespace eon::wave {
// SI except for dimensionless Hill exponents and fractions of a period.
struct Chamber {
    double emin, emax, v0, source_s_m3;
    double m1, m2, tau1_fraction, tau2_fraction, onset_fraction;
};
struct DynamicValve {
    double length_m, annulus_m2, open_per_pa_s, close_per_pa_s;
};
struct HeartModel {
    double period_s, rho;
    Chamber atrium, ventricle;
    DynamicValve avv, aortic;
    double return_resistance, venous_compliance;
    double initial_atrial_m3, initial_ventricular_m3, initial_venous_pa, initial_arterial_pa;
};
struct HeartSample {
    double phase_s, ea, ev, va, vv, pa, pv, pven, pao;
    double qreturn, qavv, qao, xi_avv, xi_ao;
    unsigned iterations;
};

// Single atrium and ventricle, two dynamic valves, one compliant venous
// reservoir and the linear 1-D tree with RCR outlets. First step is phase 0.
class CardiacLoop {
public:
    CardiacLoop(std::span<const Station> tree,std::span<const RCR> loads,
                const HeartModel& model,unsigned steps_per_beat,
                std::span<const Stenosis> stenoses={});
    HeartSample step();
    TransientSample arterial_sample() const { return tree_.sample(); }
    std::span<const StenosisSample> stenosis_samples() const { return tree_.stenosis_samples(); }
    double volume_error_m3() const;
private:
    HeartModel model_;
    double dt_,scale_a_,scale_v_;
    unsigned steps_,index_=0;
    CharacteristicTree tree_;
    HeartSample state_{};
};
} // namespace eon::wave
