"""Independent time-domain checks of eon-periodic observation output."""
from collections import defaultdict
import math

import numpy as np

import validate_boileau37 as b
from validate_graph9 import rows, dump

width = .005
grid = np.linspace(-width, width, 41)


def options(folder, n):
    inputs = b.examples/"boileau2015"
    starts = {r["id"]: float(r["tini_s"]) for r in rows(inputs/"sites.csv")}
    path = folder/"observations.csv"
    dump(path, [dict(id=f"{r['id']}_{n//2+1}", t=starts[r["id"]]+float(r["local_s"]),
                     p_pa=1000*float(r["p_kpa"]), q_m3_s=1e-6*float(r["q_ml_s"]))
                for r in rows(inputs/"measured.csv")])
    return ("--observations", path, "--fit-bins", str(b.bins), "--clock-bound", str(width))


class Direct:
    """Synthesize and differentiate at each raw timestamp, without a squared-error polynomial."""
    def __init__(self, t, y, modes, field):
        self.omega = 2j*np.pi*np.arange(len(modes))/b.period
        self.operator = np.exp(np.outer(t, self.omega))*modes
        self.operator[:, 1:] *= 2
        self.y = np.asarray(y)
        self.factor = 100/(self.y if field == "p" else max(self.y))
        self.predicted = self.operator.real.sum(axis=1)
        self.scan = self.evaluate(grid)

    def evaluate(self, shifts):
        phasors = np.exp(np.outer(self.omega, shifts))
        pred = (self.operator@phasors).real
        slope = (self.operator@(self.omega[:, None]*phasors)).real
        residual = (pred.T-self.y)*self.factor
        rms = np.sqrt(np.mean(residual**2, axis=1))
        derivative = np.mean(residual*slope.T*self.factor, axis=1)/rms
        return np.array([rms, derivative])


def extrema(group):
    """Find additional witnesses by bisecting sign changes of the raw RMS derivative."""
    y, slope = sum(weight*sample.scan for weight, sample in group)
    changes = np.flatnonzero(slope[1:]*slope[:-1] < 0)
    if len(changes):
        left, right = grid[changes], grid[changes+1]
        for _ in range(32):
            mid = (left+right)/2
            values, d = sum(w*s.evaluate(mid) for w, s in group)
            mask = d*slope[changes] >= 0
            left = np.where(mask, mid, left)
            right = np.where(mask, right, mid)
        y = np.concatenate([y, values])
    return min(y), max(y), len(changes)


def close(x, y, tol=2.e-9):
    if not math.isclose(float(x), float(y), rel_tol=1e-10, abs_tol=tol):
        raise ValueError(f"B5 observation mismatch: {x} vs {y}")


def audit(dest, n, simulations, reference):
    results, diagnostics = [], []
    for wall in ("elastic", "voigt"):
        path = dest/str(n)/f"{wall}-9-60"
        probes = {}
        scores, modes, traces, bands, clocks = [rows(path/("observation_"+k+".csv"))
                                                for k in ("scores", "modes", "traces", "bands", "clock")]
        if [len(table) for table in (scores, modes, traces, bands, clocks)] != [48, 1008, 39336, 144, 108]:
            raise ValueError("incomplete observation outputs")
        measured = b.measured(b.examples/"boileau2015")
        lookup = {(i, field): (name, t, x) for (i, name, field), (t, x, _) in measured.items()}

        def key(row):
            return row["id"].split("_")[0], row["field"], row["model"]

        by_mode, by_trace = defaultdict(list), defaultdict(list)
        for r in modes:
            by_mode[key(r)].append(r)
        for r in traces:
            by_trace[key(r)].append(r)
        for row in scores:
            i, field, model = key(row)
            name, t, x = lookup[i, field]
            unit = .001 if field == "p" else 1e6
            sim = simulations[wall, model][i, field]
            probe = Direct(t, x, sim, field)
            probes[i, field, model] = probe
            metrics = b.metrics(field, probe.predicted, x)
            for metric in ("rms_pct", "ac_l2_pct", "rmse", "bias"):
                close(float(row[metric])*(unit if metric in ("bias", "rmse") else 1), metrics[metric])
            ix = i, field, model
            table = by_trace[ix]
            for k, expected in (("measured", x), ("simulated", probe.predicted),
                                ("residual", probe.predicted-x)):
                np.testing.assert_allclose([unit*float(r[k]) for r in table], expected, rtol=1e-10, atol=1e-10)
            # Independent SVD-based least squares on the original phases.
            angle = 2*np.pi/b.period*np.outer(t, np.arange(1, b.bins+1))
            design = np.column_stack([np.ones(len(t)), np.cos(angle), np.sin(angle)])
            coeff, _, rank, singular = np.linalg.lstsq(design, x, rcond=None)
            condition = singular[0]/singular[-1]
            if rank != 2*b.bins+1 or condition > float(row["condition_bound"])*(1+1e-11):
                raise ValueError("invalid observation condition bound")
            close(float(row["fit_rms"])*unit, b.rms(design@coeff-x))
            measured_modes = np.r_[coeff[0], .5*(coeff[1:b.bins+1]-1j*coeff[b.bins+1:])]
            for prefix, expected in (("measured", measured_modes), ("simulated", sim[:b.bins+1])):
                data = [unit*complex(float(r[prefix+"_re"]), float(r[prefix+"_im"])) for r in by_mode[ix]]
                np.testing.assert_allclose(data, expected, rtol=1e-10, atol=1e-10)
            if wall == "voigt" and model == "linear":
                diagnostics.append(dict(id=i, site=name, field=field, samples=len(t),
                                        max_gap_s=float(row["largest_gap_s"]), condition_2=condition,
                                        condition_bound=float(row["condition_bound"]), fit_rms_si=float(row["fit_rms"])))
        archived = {(r["id"], r["field"], r["model"], r["lo"], r["hi"]): r
                    for r in reference if r["wall"] == wall}
        for row in bands:
            if (row["lo"], row["hi"]) == ("1", "20"):
                continue
            ref = archived.pop((*key(row), int(row["lo"]), int(row["hi"])))
            for k in ("amplitude_mae_pct", "magnitude_rms_pct", "phase_rms_pct", "complex_rms_pct"):
                close(row[k], ref[k])
        if archived:
            raise ValueError("missing frequency band")
        for row in clocks:
            i, field, model = key(row)
            ref = row["reference"]
            sites = [i] if i else [j for j, f in lookup if f == field]
            group = [(1/len(sites), probes[j, field, model]) for j in sites]
            if ref:
                group += [(-1/len(sites), probes[j, field, ref]) for j in sites]
            close(row["bound_s"], width)
            close(row["nominal"], sum(w*s.scan[0, len(grid)//2] for w, s in group))
            low, high, roots = extrema(group)
            # A witness must lie inside the enclosure. On these small bands
            # the independent scan also reaches both bounds to their gaps.
            a, z, ga, gz = [float(row[k]) for k in ("minimum", "maximum", "min_gap", "max_gap")]
            if not (a-2e-9 <= low <= a+ga+2e-9 and z-gz-2e-9 <= high <= z+2e-9):
                raise ValueError(f"clock mismatch {row} vs {low} {high}")
            results.append(dict(wall=wall, scope=row["scope"], id=i, site=lookup[i, field][0] if i else "",
                                field=field, sites=int(row["sites"]), model=model, reference=ref, bound_s=width,
                                nominal=float(row["nominal"]), minimum=a, maximum=z, min_gap=ga, max_gap=gz,
                                independent_min=low, independent_max=high, derivative_sign_changes=roots))
    return results, diagnostics
