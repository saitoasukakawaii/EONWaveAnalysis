"""Alastruey 2011 Eq. 11 on the eight public B5 traces, with a separate phase audit."""
import argparse
from collections import defaultdict
from itertools import product
import math
from pathlib import Path
from statistics import mean
import sys
import tempfile

try:
    import numpy as np
except ImportError:
    if __name__ == "__main__" and "--check" in sys.argv:
        print("B5 harmonic comparison requires NumPy")
        sys.exit(77)
    raise

import validate_boileau37 as b
import validate_voigt37 as v
import observation_b5
from validate_graph9 import dump, project, rows
from validate_separation import projection

n, high = 27, 60
bands = ((1, 5), (5, 20))  # harmonic five belongs to both bands in Table 3
widths = (20, 30, 40, 60)
shifts = (-5, -1, 0, 1, 5)


def score(ref, sim, lo, hi):
    """The paper averages absolute differences of amplitudes. RMS is supplementary."""
    scale = abs(ref[0])
    if not (scale > 1e-12*np.linalg.norm(ref)):
        raise ValueError("missing reference fundamental")
    x, y = [a[lo-1:hi]/scale for a in (ref, sim)]
    if len(x) != hi-lo+1 or x.shape != y.shape:
        raise ValueError("incomplete harmonic band")
    delta = np.abs(x)-np.abs(y)
    # Half angles avoid cancellation near zero. A vanishing phasor has zero phase penalty.
    phase = 2*np.sqrt(np.abs(x)*np.abs(y))*np.sin(.5*(np.angle(x)-np.angle(y)))
    squared = np.abs(x-y)**2
    np.testing.assert_allclose(delta**2+phase**2, squared, rtol=2e-12, atol=1e-25)
    return dict(amplitude_mae_pct=100*np.mean(np.abs(delta)), magnitude_rms_pct=100*np.sqrt(np.mean(delta**2)),
                phase_rms_pct=100*np.sqrt(np.mean(phase**2)), complex_rms_pct=100*np.sqrt(np.mean(squared)))


def candidates(exe, dest):
    q0 = b.drive(b.examples/"boileau2015", dest)
    vessels = b.geometry()
    folder, middle, loads = v.mesh(dest, n, vessels)
    children = defaultdict(list)
    for r in vessels:
        children[r["parent"]].append(r["id"])
    simulations = {}
    options = observation_b5.options(folder, n)
    for wall in ("elastic", "voigt"):
        path = v.solve(exe, folder, wall, "9", high, options)
        for order in v.orders:
            values, _ = v.signals(path, order, high, n, middle, loads, children, q0)
            simulations[wall, order] = values
    return simulations


def contrast_bounds(elastic, voigt, lo, hi, center, radius):
    """Enclose Voigt minus elastic MAE for all phasors in the given disks."""
    low, high = np.maximum(0., abs(center)-radius), abs(center)+radius
    if low[0] <= 0:
        raise ValueError("unbounded normalization")
    band = slice(lo-1, hi)

    def delta(amplitude):
        return abs(abs(voigt[band])-amplitude[band])-abs(abs(elastic[band])-amplitude[band])

    # The difference of the two distances is monotone in the unknown
    # amplitude, even if its interval contains both predicted amplitudes.
    a, z = delta(low), delta(high)
    bounds = [100*x/d for x in (np.mean(np.minimum(a, z)), np.mean(np.maximum(a, z)))
              for d in (low[0], high[0])]
    return min(bounds), max(bounds)


def windows(t, y, elastic, voigt, lo, hi):
    """Two clock conventions and bounds on a completed millisecond grid."""
    count = round(b.period*1000)
    offsets = np.asarray(t)*1000
    j = np.rint(offsets).astype(int)
    if (np.max(abs(offsets-j)) > .00101 or np.any(np.diff(j) % count != 1)
            or y[-1] != y[0]):
        raise ValueError("unexpected B5 clock or endpoint")
    # Magnitudes are invariant to the starting phase. Keep the first
    # occurrence at overlapped times, with no interpolation.
    take = np.asarray(y[:count])
    gap = count-len(take)
    midpoint = .5*(max(take)+min(take))
    radius = .5*gap*np.ptp(take)/count
    center = np.fft.rfft(np.pad(take, (0, gap), constant_values=midpoint))[1:hi+1]/count
    lower, upper = contrast_bounds(elastic, voigt, lo, hi, center, radius)
    # In a second convention the final repeated sample closes the local
    # beat. Compare harmonic number only, not the physical frequency.
    local = np.fft.rfft(y[:-1])[1:hi+1]/(len(y)-1)

    def error(ref, pred):
        return score(ref, pred, lo, hi)["amplitude_mae_pct"]
    return dict(local_ms=len(y)-1, missing=gap, overlap=len(y)-len(take),
                local_elastic_pct=error(local, elastic), local_voigt_pct=error(local, voigt),
                fundamental_min=2*(abs(center[0])-radius), fundamental_max=2*(abs(center[0])+radius),
                min_delta_pp=lower, max_delta_pp=upper)


def controls():
    reference = np.array([4j, -1+0j, 1j, 0., .5])
    sim = np.array([4j, -2+0j, -1j, .75, 0.])
    errors = score(reference, sim, 1, 5)
    np.testing.assert_allclose([errors["amplitude_mae_pct"], errors["phase_rms_pct"]], [11.25, 50/math.sqrt(5)])
    # Enumerate three possible values at each of five missing times on a real trace.
    t, y, _ = b.measured(b.examples/"boileau2015")["10", "AorticArchII", "q"]
    lo, hi = min(y), max(y)
    gaps = np.asarray(list(product([lo, (lo+hi)/2, hi], repeat=5)))
    full = np.column_stack([np.tile(y, (len(gaps), 1)), gaps])
    m = np.abs(np.fft.rfft(full)[:, 1:21])/full.shape[1]
    a, z = m.mean(axis=0), 1.05*m[0]
    for i, j in bands:
        limits = windows(t, y, a, z, i, j)
        distance = abs(z-m)-abs(a-m)
        change = 100*distance[:, i-1:j].mean(axis=1)/m[:, 0]
        if min(change) < limits["min_delta_pp"]-1e-10 or max(change) > limits["max_delta_pp"]+1e-10:
            raise ValueError("gap bounds exclude feasible completions")


def compare(simulations):
    report, sensitivity, clocks = [], [], []
    hs = np.arange(1, high+1)
    angles = 2j*np.pi*hs/b.period
    for (i, site, field), (t, y, _) in b.measured(b.examples/"boileau2015").items():
        coeffs = np.array([s[i, field] for s in simulations.values()]).T
        predictions = coeffs[0].real+2*(np.exp(np.outer(t, angles))@coeffs[1:]).real
        observations = np.column_stack([y, predictions])
        for lo, hi in bands:
            a, z = [np.asarray(simulations[wall, "third"][i, field][1:]) for wall in ("elastic", "voigt")]
            clocks.append(dict(id=i, site=site, field=field, lo=lo, hi=hi, **windows(t, y, a, z, lo, hi)))
        for count in widths:
            modes, _, residual, condition = projection(t, observations, count)
            observed = modes[:, 0]
            if count == high:
                np.testing.assert_allclose(modes[:, 1:], coeffs[1:], rtol=1e-10, atol=5e-11)
                if max(residual[1:]) > 1e-11:
                    raise ValueError("full-band model replay failed")
            for col, (wall, model) in enumerate(simulations):
                sim = coeffs[1:, col]
                for lo, hi in bands:
                    errors = score(observed, sim, lo, hi)
                    sampled = score(observed, modes[:, col+1], lo, hi)
                    record = dict(id=i, site=site, field=field, wall=wall, model=model, lo=lo, hi=hi)
                    sensitivity.append(dict(**record, fit_bins=count, condition=condition,
                                            residual_ac_pct=100*residual[0], fundamental=2*abs(observed[0]),
                                            direct_pct=errors["amplitude_mae_pct"],
                                            refitted_pct=sampled["amplitude_mae_pct"]))
                    if count == b.bins:
                        shifted = {f"complex_{'plus' if dt>0 else 'minus'}{abs(dt)}ms_pct":
                                   score(observed, sim*np.exp(.001*dt*angles), lo, hi)["complex_rms_pct"]
                                   for dt in shifts if dt}
                        report.append(dict(**record, **errors, **shifted))
    return report, sensitivity, clocks


def summarize(report):
    result = []
    for lo, hi in bands:
        for field in ("p", "q"):
            for wall in ("elastic", "voigt"):
                for model in v.orders:
                    group = [r for r in report if (r["lo"], r["field"], r["wall"], r["model"]) ==
                             (lo, field, wall, model)]
                    if len(group) != 8 or len({r["id"] for r in group}) != 8:
                        raise ValueError("incomplete site comparison")
                    scores = {k: mean(float(r[k]) for r in group) for k in group[0] if k.endswith("_pct")}
                    result.append(dict(field=field, lo=lo, hi=hi, wall=wall, model=model, **scores))
    return result


def validate(exe, dest, check):
    controls()
    dest.mkdir(parents=True, exist_ok=True)
    simulations = candidates(exe, dest)
    report, sensitivity, clocks = compare(simulations)
    result = summarize(report)
    timing, fits = observation_b5.audit(dest, n, simulations, report)
    for name, data in (("voigt37-spectra", result), ("voigt37-bands", report),
                       ("voigt37-clock", timing), ("voigt37-observations", fits),
                       ("voigt37-fit", sensitivity), ("voigt37-window", clocks)):
        if check:
            control = rows(project/"validation"/(name+".csv"))
            if len(data) != len(control):
                raise ValueError("unexpected number of rows in "+name)
            for a, r in zip(data, control):
                for k, item in a.items():
                    if isinstance(item, str):
                        ok = item == r[k]
                    else:
                        ok = math.isclose(item, float(r[k]), rel_tol=3e-8, abs_tol=1e-8)
                    if not ok:
                        raise ValueError(f"{name}: {k} changed in {a}")
        else:
            dump(dest/(name+".csv"), data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("output", nargs="?", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not args.output and not args.check:
        parser.error("specify an output directory or --check")
    with tempfile.TemporaryDirectory() as tmp:
        validate(args.solver.resolve(), args.output or Path(tmp), args.check)
