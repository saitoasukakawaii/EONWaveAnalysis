"""Separate band truncation, nonlinear solution error and reference resolution."""
import argparse
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

try:
    import numpy as np
except ImportError:
    if __name__ == "__main__" and "--check" in sys.argv:
        sys.exit(77)
    raise

from balance_checks import check_balance
from validate_graph9 import dump, project, rows
from validate_voigt_tube import energy, read, solve, spectra
from voigt_tube import ARCHIVE, E, FIELDS, GRID_CELLS, GRID_STEPS, INTERIOR, MESHES, PERIOD, PHI, TOP, params

SCAN = (4, 5, 6, 7, 8, 9, 12, 16, 20, 24, 32, 48)


def compare(prediction, record, elastic):
    high = prediction.shape[1]-1
    ref = record.spectrum
    full = energy(ref)+np.sum(record.tail**2, axis=-1)
    # The archived tail is already an RMS of the unrepresented harmonics.
    # Count both signs only for the additional omitted positive modes.
    omitted = 2*np.sum(abs(ref[:, high+1:])**2, axis=(1, 2))+np.sum(record.tail**2, axis=-1)
    inside = energy(prediction-ref[:, :high+1])
    result = {}
    for name, val in (("", inside+omitted), ("_band", inside), ("_tail", omitted)):
        for field, e in zip(FIELDS, 100*np.sqrt(val/full)):
            result[field+name+"_pct"] = float(e)
    rate = 2j*np.pi*np.arange(1, high+1)/PERIOD
    work = 2*PERIOD*np.sum((np.conj(prediction[0, 1:])*rate[:, None]*prediction[2, 1:]).real, axis=0)
    if not elastic:
        if not np.all(work > 0):
            raise ValueError("nonpositive wall work")
        result["work_pct"] = float(100*np.linalg.norm(work-record.work)/np.linalg.norm(record.work))
    else:
        result["work_pct"] = ""
    return result


def diagnostics(out):
    state = check_balance(out, 3, 1.e-12)
    if (state["max_abs_residual_w"] >= 1.e-12 or state["max_mass_rms_m3_s"] >= 1.e-15
            or state["max_momentum_rms_pa"] >= 1.e-7):
        raise ValueError("inconsistent integrated equations")
    return state


def report(folder, name, records, check):
    dump(folder/name, records)
    if not check:
        return
    expected = rows(project/"validation"/name)
    if len(records) != len(expected):
        raise ValueError("case count changed")
    for x, y in zip(records, expected):
        if x.keys() != y.keys():
            raise ValueError("score schema changed")
        for k, v in x.items():
            if k in {"iterations", "residual", "residual_w", "max_abs_residual_w",
                     "max_mass_rms_m3_s", "max_momentum_rms_pa"}:
                continue  # tested by bounds, not by identical roundoff histories
            if (k.endswith("_pct") or k == "cos_time_remaining") and v != "":
                good = math.isclose(v, float(y[k]), rel_tol=1.e-7, abs_tol=1.e-7)
            elif k.endswith("_w") or k in ("min_radius_ratio", "max_speed_ratio", "radius_lower", "speed_upper"):
                good = math.isclose(float(v), float(y[k]), rel_tol=1.e-7, abs_tol=1.e-12)
            else:
                good = str(v) == y[k]
            if not good:
                raise ValueError(f"{name} at {k}: {v} vs {y[k]}")


def refinement(records, prediction):
    # At a fixed spatial mesh, compare the change to the finest time grid
    # and the discrepancy remaining there. Keep all retained complex phases.
    data = {(n, round(n*ratio)): item for (_, n, ratio, _), item in records.items()}
    scale = energy(prediction)
    records_out = []
    for n in GRID_CELLS:
        for steps in GRID_STEPS:
            ref = data[n, steps]
            current = ref.spectrum
            baseline = data[n, GRID_STEPS[-1]].spectrum
            space = current-data[GRID_CELLS[-1], steps].spectrum
            time = current-baseline
            remaining = baseline-prediction
            denom = 2*np.sqrt(energy(time)*energy(remaining))
            cross = energy(current-prediction)-energy(time)-energy(remaining)
            full = compare(prediction, ref, False)
            for j, field in enumerate(FIELDS):
                row = dict(cells=n, steps=steps, field=field, full_pct=full[field+"_pct"])
                for k, v in (("band", current-prediction), ("space", space), ("time", time),
                             ("remaining", remaining)):
                    row[k+"_pct"] = float(100*np.sqrt(energy(v)[j]/scale[j]))
                row["cos_time_remaining"] = float(cross[j]/denom[j]) if denom[j] else ""
                records_out.append(row)
    return records_out


def validate(exe, folder, source, grid_source, check):
    records = read(source, ARCHIVE)
    cache = {}

    def predict(elastic, amplitude, high):
        key = elastic, amplitude, high
        if key not in cache:
            options = ["--harmonic-balance", "--balance-tol", "1e-12"]
            files = ["balance"]
            if high == TOP:
                options.append("--third-order")
                files += ["full", "second_order", "third_order"]
            name = ("elastic" if elastic else "voigt")+f"-{amplitude}-{high}"
            out = solve(exe, folder/name, amplitude, 0. if elastic else PHI/E, high, options)
            cache[key] = spectra(out, files, high), diagnostics(out)
        return cache[key]

    scores, sensitivity = [], []
    for key, ref in records.items():
        boundary, cells, _, amp = key
        elastic = boundary == "elastic"
        narrow, _ = predict(elastic, amp, TOP)
        wide, _ = predict(elastic, amp, ARCHIVE)
        row = params(key)
        for name, pred in zip(("linear", "second", "third", "hb12", "hb48"),
                              (*narrow[1:], narrow[0], wide[0])):
            values = compare(pred, ref, elastic)
            for k in (*FIELDS, "work"):
                row[name+"_"+k+"_pct"] = values[k+"_pct"]
        scores.append(row)
        if (cells == MESHES[-1] and ((boundary == INTERIOR and amp in (-.6, .6, .3)) or elastic)):
            for high in SCAN:
                (pred, *_), info = predict(elastic, amp, high)
                sensitivity.append(dict(**params(key), harmonics=high, **compare(pred, ref, elastic), **info))
    report(folder, "balance-tube.csv", scores, check)
    report(folder, "balance-band.csv", sensitivity, check)
    grid = read(grid_source, ARCHIVE, grid=True)
    old = records[INTERIOR, 1281, 32, .6]
    repeated = grid[INTERIOR, 1281, 32, .6]
    if not np.allclose(old.spectrum, repeated.spectrum, atol=1.e-15, rtol=1.e-8):
        raise ValueError("shared reference grid did not reproduce the original spectrum")
    table = refinement(grid, predict(False, .60, ARCHIVE)[0][0])
    report(folder, "balance-grid.csv", table, check)
    print(len(scores), "reference cases,", len(sensitivity), "band checks,", len(grid), "grid cases")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("output", type=Path, nargs="?")
    parser.add_argument("--source", type=Path, default=project/"validation")
    parser.add_argument("--grid-source", type=Path, default=project/"validation")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if bool(args.output) == args.check:
        parser.error("supply a new directory or --check")
    with TemporaryDirectory() as tmp:
        validate(args.solver.resolve(), args.output or Path(tmp), args.source, args.grid_source, args.check)
