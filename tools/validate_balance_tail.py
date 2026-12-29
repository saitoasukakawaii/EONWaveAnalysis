"""Check a frozen-forcing trial against actual expansion from H to 2H at fixed inlet."""
import argparse
from pathlib import Path
import math
import sys
from tempfile import TemporaryDirectory

try:
    import numpy as np
except ImportError:
    if __name__ == "__main__" and "--check" in sys.argv:
        sys.exit(77)
    raise

import adan56
from validate_balance56 import SHIFT
from validate_graph9 import dump, project, rows
import validate_voigt37 as b5
import validate_voigt_tube as tube

FIELDS = (("p", "pa"), ("q", "m3_s"), ("area", "m2"))


def spectrum(file, names, first, last, period):
    selected = {key: [] for key in names}
    for row in rows(file):
        if row["id"] in selected:
            values = selected[row["id"]]
            if abs(float(row["hz"])*period-first-len(values)) > 1.e-10:
                raise ValueError("unexpected frequency")
            values.append([b5.phasor(row, field+"_mid") for field, _ in FIELDS])
    z = np.array(list(selected.values())).transpose(2, 0, 1)
    if z.shape != (len(FIELDS), len(names), last-first+1) or not np.isfinite(z).all():
        raise ValueError("unexpected band")
    return z


def read(out, names, h, period):
    actual = spectrum(out/"balance_harmonics.csv", names, 0, h, period)
    probe = spectrum(out/"balance_tail_harmonics.csv", names, h+1, 2*h, period)
    reports = {r["id"]: r for r in rows(out/"balance_tail.csv")}
    for j, key in enumerate(names):
        r = reports[key]
        if int(r["first_h"]) != h+1 or int(r["last_h"]) != 2*h:
            raise ValueError("incorrect tail label")
        for k, (field, unit) in enumerate(FIELDS):
            for name, values in (("mid_ac", actual[k, j, 1:]), ("tail", probe[k, j])):
                expected = math.sqrt(2.)*np.linalg.norm(values)
                if not math.isclose(float(r[f"{field}_{name}_rms_{unit}"]), expected,
                                    rel_tol=1.e-12, abs_tol=1.e-30):
                    raise ValueError("inconsistent tail RMS")
            if int(r[field+"_peak_h"]) != h+1+np.argmax(abs(probe[k, j])):
                raise ValueError("inconsistent peak")
    return actual, probe


def response(exe, model, drive, high):
    with TemporaryDirectory() as temp:
        dest = Path(temp)
        options = ("--harmonic-balance", "--balance-tol", "1e-12", "--balance-tail")
        if model.startswith("tube"):
            amp, tau = {"tube+": (.6, .005), "tube-": (-.6, .005), "tube-elastic": (.3, 0.)}[model]
            out = tube.solve(exe, dest/"pipe", amp, tau, high, options)
            ids, period = ["t0", "t1", "t2"], tube.PERIOD
        elif model.startswith("B5"):
            b5.b.drive(b5.b.examples/"boileau2015", dest)
            folder, middle, _ = b5.mesh(dest, 9, b5.b.geometry())
            out = b5.solve(exe, folder, model.split("-")[1], "9", high, options)
            ids, period = list(middle), b5.b.period
        elif model == "ADAN56":
            adan56.solve(exe, dest/"network", 9, high, True, drive_bins=drive,
                         balance_shift=SHIFT, balance_tail=True)
            out, ids, period = dest/"network"/"out", adan56.sites, 1.
        else:
            raise ValueError(model)
        return ids, *read(out, ids, high, period)


def compare(case, names, narrow, trial, wide):
    h = case["harmonics"]
    # All columns use the same reference AC norm. DC changes enter the
    # retained difference only once, positive harmonics have both signs.
    new = wide[..., h+1:]
    gap = narrow-wide[..., :h+1]
    gap[..., 0] /= math.sqrt(2)
    for j, (field, _) in enumerate(FIELDS):
        for idx, name in [(slice(None), "all"), *enumerate(names)]:
            scaling = 100/np.linalg.norm(wide[j, idx, 1:])
            pred, ref = trial[j, idx], new[j, idx]
            p, r = scaling*np.linalg.norm(pred), scaling*np.linalg.norm(ref)
            diff = scaling*np.linalg.norm(pred-ref)
            low = scaling*np.linalg.norm(gap[j, idx])
            angle = np.vdot(pred, ref).real/(np.linalg.norm(pred)*np.linalg.norm(ref))
            if not np.isfinite([p, r, diff, low, angle]).all() or abs(angle) > 1.+1.e-10:
                raise ValueError("invalid trial norm or angle")
            yield dict(**case, field=field, site=name, trial_pct=p, expanded_high_pct=r,
                       trial_error_pct=diff, cosine=angle, retained_change_pct=low,
                       total_change_pct=math.hypot(low, r))


def run(exe, check):
    tube_orders = (4, 12) if check else (4, 5, 6, 7, 8, 9, 12, 16, 20, 24)
    records, sites = [], []
    for model in ("tube+", "tube-", "tube-elastic", "B5-voigt", "B5-elastic", "ADAN56"):
        if check and model not in ("tube+", "B5-voigt"):
            continue
        if model.startswith("tube"):
            pairs = [(4, h) for h in tube_orders]
        elif model.startswith("B5"):
            pairs = [(20, 20)] if check else [(20, 20), (20, 30)]
        else:
            pairs = [(16, 16), (32, 32), (48, 48)]
        cache = {}
        for k, h in pairs:
            for band in (h, 2*h):
                if (k, band) not in cache:
                    cache[k, band] = response(exe, model, k, band)
            names, narrow, trial = cache[k, h]
            ids, wide, _ = cache[k, 2*h]
            if names != ids:
                raise ValueError("misaligned stations")
            case = dict(network=model, drive_bins=k, harmonics=h, stations=len(names))
            for row in compare(case, names, narrow, trial, wide):
                if row["site"] == "all":
                    records.append(row)
                    if row["field"] == "q":
                        print(model, k, h, row["trial_pct"], row["expanded_high_pct"], row["cosine"], flush=True)
                elif not model.startswith("tube"):
                    sites.append(row)
    return records, sites


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("solver", type=Path)
    p.add_argument("output", type=Path, nargs="?")
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    if bool(args.output) == args.check:
        p.error("provide a new output directory or --check")
    results, details = run(args.solver.resolve(), args.check)
    if args.check:
        targets = {(r["network"], int(r["harmonics"]), r["field"]): r
                   for r in rows(project/"validation"/"balance-tail.csv")}
        if len(results) != 9:
            raise ValueError("missing tail comparisons")
        for result in results:
            ref = targets[result["network"], result["harmonics"], result["field"]]
            for key in ("trial_pct", "expanded_high_pct", "trial_error_pct", "cosine",
                        "retained_change_pct", "total_change_pct"):
                if not math.isclose(result[key], float(ref[key]), rel_tol=2.e-7, abs_tol=1.e-8):
                    raise ValueError((key, result, ref))
    else:
        args.output.mkdir(parents=True)
        dump(args.output/"balance-tail.csv", results)
        dump(args.output/"balance-tail-sites.csv", details)
