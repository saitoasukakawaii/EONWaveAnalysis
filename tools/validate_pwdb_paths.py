"""Validate local-foot path speeds and compare PWDB time origin conventions.

The native estimator uses the published onset clocks. The other conventions
are sensitivity tests. Keep all joint possibilities for pre-export starts.
"""
import argparse
import csv
from pathlib import Path
import subprocess

import numpy as np

from audit_pwdb import output
from pwdb_origins import Beat, assignments
from pwdb_paths import PAIRS, ROUTES, write_paths
from pwdb_pua import FS, SUBJECTS, load_dataset
from validate_pwdb_speed import BOUND, observations, routes, velocity, wrap

METHODS = ("export", "signed", "sample", "configured")
EXAMPLES = (50, 82, 4357)
TOL = 1.e-12


def origins(d, clocks):
    starts = {s: np.empty((2, SUBJECTS), dtype=int) for s in ROUTES}
    counts = np.empty(SUBJECTS, dtype=int)
    for i in range(SUBJECTS):
        waves = {s: Beat(int(clocks[s]["n"][i]), float(clocks[s]["onset"][i]),
                         float(getattr(d.waves.onset_times, "PPG_"+s)[i])) for s in ROUTES}
        _, feasible = assignments(waves, PAIRS)
        if len(feasible) > 2:
            raise ValueError("more than two joint assignments in this PWDB release")
        counts[i] = len(feasible)
        for site in starts:
            starts[site][:, i] = feasible[0][site], feasible[-1][site]
    return starts, counts


def write_signed(path, clocks, starts, choice):
    """All sites in one file use the same joint assignment per subject."""
    with path.open("w", newline="") as stream:
        f = csv.writer(stream, lineterminator="\n")
        f.writerow(("site", "subject", "n", "onset_s", "foot_s"))
        for site in ROUTES:
            c = clocks[site]
            for i, t in enumerate(starts[site][choice]):
                f.writerow((site, i+1, c["n"][i], t/FS, c["raw"][i]))


def compute(exe, paths, measurements, path):
    with measurements.open("rb") as source, path.open("wb") as out:
        subprocess.run([exe, "--paths", paths, "--timing-bound", str(BOUND)],
                       stdin=source, stdout=out, check=True)
    with path.open() as f:
        reader = csv.DictReader(f)
        result = {}
        for name, (u, v) in PAIRS.items():
            rows = [next(reader) for _ in range(SUBJECTS)]
            if not all(r["path"] == name and r["upstream"] == u and r["downstream"] == v
                       and int(r["subject"]) == i+1 and float(r["timing_bound_s"]) == BOUND
                       and r["status"] == r["range_status"] == "resolved" for i, r in enumerate(rows)):
                raise ValueError(f"unexpected native result for {name}")
            result[name] = {key: np.array([float(r[key]) for r in rows]) for key in
                            ("distance_m", "reference_period_s", "delay_s", "speed_m_s",
                             "min_speed_m_s", "max_speed_m_s")}
        if next(reader, None) is not None:
            raise ValueError("extra native paths")
        return result


def verify(row, length, period, lag):
    """Check actual decoded numbers, not only aggregate relative errors."""
    predicted = [length, period, lag, velocity(length, lag, period, BOUND),
                 velocity(length, lag+BOUND, period), velocity(length, lag-BOUND, period)]
    for key, expected in zip(row, predicted):
        if (not np.isfinite(expected).all() or
                not np.allclose(row[key], expected, rtol=1.e-12, atol=1.e-14)):
            raise ValueError(f"unexpected {key}")


def compare(clocks, starts, u, v, period, configured):
    a, b = clocks[u], clocks[v]
    base = wrap((b["onset"]-a["onset"])+b["foot"]-a["foot"], period)
    delta = (starts[v]-starts[u])/FS
    signed = wrap(delta+b["foot"]-a["foot"], period)
    sample = delta+b["raw"]-a["raw"]
    # The first two contrasts can only change by an integer number of
    # 500 Hz samples. Verify the actual branch counts independently.
    n = clocks["AorticRoot"]["n"]
    changes = ((starts[u] < 0)*(a["n"]-n)-(starts[v] < 0)*(b["n"]-n))
    shifts = ((b["raw"] > .5*b["n"]/FS)*(b["n"]-n) -
              (a["raw"] > .5*a["n"]/FS)*(a["n"]-n))
    if (np.max(abs(signed-base-changes/FS)) > TOL or
            np.max(abs(wrap(sample, period)-signed-shifts/FS)) > TOL):
        raise ValueError("unexpected half-cycle branch")
    return dict(export=np.broadcast_to(base, signed.shape), signed=signed,
                sample=wrap(sample, period), configured=wrap(sample, configured))


def statistics(key, method, reference, length, base, times):
    """Retain both ends even if just one looks close to the model label."""
    delta = np.abs(times-base)
    diff = np.max(delta, axis=0)
    speed = length/times
    error = np.abs(speed-reference)
    sensitivity = np.max(abs(base/times-1), axis=0)
    return dict(site=key, method=method, n=len(length), ambiguous=np.sum(np.ptp(times, axis=0) > TOL),
                changed_any=np.sum(diff > TOL), changed_all=np.sum(delta.min(axis=0) > TOL),
                beyond_ms=np.sum(diff > .001+TOL), max_ms=1.e3*diff.max(),
                max_change_pct=100*sensitivity.max(), over_10pct=np.sum(sensitivity > .1+TOL),
                worst_subject=int(np.argmax(sensitivity))+1 if method != "export" else 0,
                mae_lower_m_s=np.mean(np.min(error, axis=0)), mae_upper_m_s=np.mean(np.max(error, axis=0)))


def combined(method, counts, lags, baseline, errors):
    """The same pre-export clock must serve every route of one subject."""
    n_paths = len(PAIRS)
    lag = np.stack(lags)
    changed = np.abs(lag-baseline) > TOL
    span = np.ptp(lag, axis=1)
    # Average the eleven errors before taking extrema over the clocks.
    score = np.mean(errors, axis=0)
    if lag.shape != (n_paths, 2, SUBJECTS) or score.shape != (2, SUBJECTS):
        raise ValueError("incomplete clock groups")
    return dict(site=method, subjects=SUBJECTS, pairs=n_paths*SUBJECTS, two_assignments=np.sum(counts == 2),
                ambiguous_subjects=np.sum(np.any(span > TOL, axis=0)), ambiguous_pairs=np.sum(span > TOL),
                changed_subjects=np.sum(np.any(changed, axis=(0, 1))),
                changed_any=np.sum(np.any(changed, axis=1)), changed_all=np.sum(np.all(changed, axis=1)),
                over_1ms=np.sum(np.max(abs(lag-baseline), axis=1) > .001+TOL),
                over_2ms=np.sum(np.max(abs(lag-baseline), axis=1) > .002+TOL),
                over_10pct=np.sum(np.max(abs(baseline/lag-1), axis=1) > .1+TOL),
                mae_lower_m_s=np.min(score, axis=0).mean(), mae_upper_m_s=np.max(score, axis=0).mean())


def run(exe, source, measurements, dest, check):
    d = load_dataset(source/"pwdb_data.mat")
    clocks = observations(d, measurements)
    starts, counts = origins(d, clocks)
    print("Joint assignments:", np.unique(counts, return_counts=True))
    dest.mkdir(parents=True)
    paths = dest/"paths.csv"
    with paths.open("w", newline="") as out:
        write_paths(d, out)
    with (dest/"example-paths.csv").open("w", newline="") as out:
        write_paths(d, out, ids=[1, SUBJECTS])
    output(dest/"path-clock-cases.csv",
           [dict(site=s, subject=j, n=clocks[s]["n"][j-1], onset_s=clocks[s]["onset"][j-1],
                 foot_s=clocks[s]["raw"][j-1], ppg_s=float(getattr(d.waves.onset_times, "PPG_"+s)[j-1]),
                 hr_bpm=d.config.hr[j-1]) for j in EXAMPLES for s in ROUTES], False)
    standard = compute(exe, paths, measurements, dest/"export.csv")
    signed = []
    for i in range(2):
        local = dest/f"local-{i}.csv"
        write_signed(local, clocks, starts, i)
        signed.append(compute(exe, paths, local, dest/f"signed-{i}.csv"))
    geometry = routes(d, 16)
    period = clocks["AorticRoot"]["n"]/FS
    configured = 60/d.config.hr
    if not np.allclose(60/np.array([r.HR for r in d.haemods]), period, atol=TOL, rtol=0.):
        raise ValueError("unexpected PWDB reference heart rate")
    rows, details = [], []
    predictions = {m: [] for m in METHODS}
    errors = {m: [] for m in METHODS}
    for name, (u, v) in PAIRS.items():
        length = geometry[v][0]-geometry[u][0]
        lags = compare(clocks, starts, u, v, period, configured)
        base = lags["export"][0]
        verify(standard[name], length, period, base)
        for i, table in enumerate(signed):
            verify(table[name], length, period, lags["signed"][i])
        # Only after setting all branches, score against the model.
        reference = np.array([getattr(r, "PWVt_"+name) for r in d.haemods])
        for method, times in lags.items():
            scale = configured if method == "configured" else period
            if not np.isfinite(velocity(length, times, scale, BOUND)).all():
                raise ValueError("invalid comparison time")
            predictions[method].append(times)
            errors[method].append(abs(length/times-reference))
            rows.append(statistics(name, method, reference, length, base, times))
        for i in range(SUBJECTS):
            record = dict(path=name, subject=i+1, choices=counts[i], reference_period_s=period[i],
                          configured_period_s=configured[i], distance_m=length[i], export_s=base[i])
            for j in range(2):
                record[f"up_start_{j}"] = starts[u][j, i]
                record[f"down_start_{j}"] = starts[v][j, i]
                for method in METHODS[1:]:
                    record[f"{method}_{j}_s"] = lags[method][j, i]
            details.append(record)
    output(dest/"clock-choices.csv", details, False)
    output(dest/"pwdb-path-clocks.csv", rows, check)
    baseline = np.stack(predictions["export"])
    totals = [combined(m, counts, predictions[m], baseline, errors[m]) for m in METHODS]
    output(dest/"pwdb-path-groups.csv", totals, check)
    for row in totals:
        print(row)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("source", type=Path, help="directory containing pwdb_data.mat")
    parser.add_argument("measurements", type=Path, help="measurements.csv from validate_pwdb_wall.py")
    parser.add_argument("dest", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    run(args.executable.resolve(), args.source, args.measurements, args.dest, args.check)
