"""Audit PWDB pressure transit labels and the ambiguity of the archived beat clocks."""
import argparse
from collections import defaultdict
import csv
from pathlib import Path

import numpy as np

from audit_pwdb import output
from pwdb_history import reconstruct
from pwdb_origins import Beat, CHECKS, resolve, restrict
from pwdb_pua import FS, SUBJECTS, load_dataset
from pwdb_transit import SCALE, TOL, candidates, replay
from validate_pwdb_speed import PAIRS, ROUTES, contrast, routes

EXAMPLES = (1, 6, 20, 117, 520, 914, 1246, 2261)
CLOCK_EXAMPLES = sorted((*EXAMPLES, 212, 498, 1123))
CAUSES = ("endpoint", "boundary", "tied_slope", "wrapped")
METHODS = ("inclusive", "paired", "nominal", "clocked_paired", "clocked", "history_paired", "history")


def recover_origins(dest, waves, origins, onset_times):
    """Determine rotations for every pair before opening any reference fields."""
    clocks = []
    short = []
    for j in range(SUBJECTS):
        beats = {s: Beat(len(waves[s][j]), float(origins[s][j]), float(getattr(onset_times, "PPG_"+s)[j]))
                 for s in ROUTES}
        clocks.append(resolve(beats, PAIRS))
        if j+1 in CLOCK_EXAMPLES:
            short.extend(dict(site=s, subject=j+1, samples=b.n, onset_s=b.pressure_s, ppg_s=b.ppg_s)
                         for s, b in beats.items())
    output(dest/"transit-clocks.csv", short, False)
    return clocks


def resolutions(key, data):
    different = [r for r in data if r["n_up"] != r["n_down"]]
    result = []
    for field in CHECKS:
        values = [r[field+"_origin"] for r in different]
        result.append(dict(site=key, clocks=field, different=len(values),
                           direct=values.count(0), added_cycle=values.count(1), ambiguous=values.count(-1),
                           incompatible=sum((v == 0 and not r["possible_unwrapped"])
                                            or (v == 1 and not r["possible_wrapped"])
                                            for r, v in zip(different, values))))
    return result


def compare(records, ref, prior):
    """Only this stage sees the label. A match is a membership check, not a prediction."""
    baseline = records[0]
    same = [z.signed_s for z in records]
    times = [z.archive_s for z in records]
    matches = [z for z in records if abs(z.archive_s-ref) <= TOL]
    possible = {z.wrapped for z in matches}
    # Fixed landmarks, +1 mmHg on the upstream channel only. Each
    # same-channel intersection is invariant. Take the derivative of
    # the crossed difference before the optional final absolute value.
    offset_ms = (1000*SCALE/FS*(1/baseline.up.rise+1/baseline.down.rise)
                 if baseline.swapped else 0.)
    return dict(inclusive_s=prior, paired_s=same[0], nominal_s=times[0],
                nominal_swap=int(baseline.swapped), min_lag_samples=baseline.trough_difference,
                upstream_offset_ms_per_mmhg=offset_ms,
                candidates=len(records), candidate_min_s=min(times), candidate_max_s=max(times),
                paired_span_ms=1000*(max(same)-min(same)), span_ms=1000*(max(times)-min(times)),
                swap_ambiguous=int(len({z.swapped for z in records}) > 1),
                matches=len(matches), min_distance_s=min(abs(t-ref) for t in times),
                same_covered=int(any(abs(abs(t)-ref) <= TOL for t in same)),
                matched_swap=int(bool(matches) and all(z.swapped for z in matches)),
                **{key+"_needed": int(bool(matches) and all(getattr(z, key) for z in matches)) for key in CAUSES},
                possible_unwrapped=int(False in possible), possible_wrapped=int(True in possible))


def summary(key, data):
    def count(field):
        return sum(r[field] for r in data)
    old = [r for r in data if abs(r["inclusive_s"]-r["published_s"]) > .010]
    result = dict(site=key, n=len(data), candidates=count("candidates"),
                  max_candidates=max(r["candidates"] for r in data),
                  single=sum(r["candidates"] == 1 for r in data),
                  covered=sum(r["matches"] > 0 for r in data),
                  single_match=sum(r["matches"] == 1 for r in data),
                  max_nearest_s=max(r["min_distance_s"] for r in data),
                  same_covered=count("same_covered"), matched_swap=count("matched_swap"),
                  nominal_swap=count("nominal_swap"), prior_outliers=len(old),
                  prior_outliers_with_swap=sum(r["matched_swap"] for r in old),
                  **{k+"_needed": count(k+"_needed") for k in CAUSES},
                  span_above_1ms=sum(r["span_ms"] > 1 for r in data),
                  span_above_10ms=sum(r["span_ms"] > 10 for r in data),
                  max_span_ms=max(r["span_ms"] for r in data),
                  max_paired_span_ms=max(r["paired_span_ms"] for r in data),
                  swap_ambiguous=count("swap_ambiguous"))
    return result


def sensitivity(key, data):
    """Stratify by the nominal landmark order, independently of the target labels."""
    group = [r for r in data if r["nominal_swap"]]
    if not group:
        return []
    shift = [r["upstream_offset_ms_per_mmhg"] for r in group]
    delta = [1000*(r["nominal_s"]-r["paired_s"]) for r in group]
    return [dict(site=key, n=len(group), min_delta_ms=min(delta), median_delta_ms=np.median(delta),
                 max_delta_ms=max(delta), median_ms_per_mmhg=np.median(shift),
                 p95_ms_per_mmhg=np.percentile(shift, 95), max_ms_per_mmhg=max(shift),
                 **{k+"_vs_theory_mae_m_s": np.mean([abs(r["distance_m"]/r[k+"_s"]-r["theory_m_s"])
                                                       for r in group]) for k in ("paired", "nominal")})]


def scores(key, data, methods=("inclusive", "paired", "nominal")):
    result = []
    for method in methods:
        values = np.array([r[method+"_s"] for r in data])
        error = values-np.array([r["published_s"] for r in data])
        lengths = np.array([r["distance_m"] for r in data])
        theory = np.array([r["theory_m_s"] for r in data])
        if not np.all(values >= 1/FS):
            raise ValueError("inadmissible transit for speed comparison")
        result.append(dict(site=key, method=method, n=len(data), within_us=int(np.sum(abs(error) <= TOL)),
                           above_1ms=int(np.sum(abs(error) > .001)), above_10ms=int(np.sum(abs(error) > .01)),
                           bias_ms=1000*error.mean(), mae_ms=1000*abs(error).mean(),
                           max_ms=1000*max(abs(error)), vs_theory_mae_m_s=np.mean(abs(lengths/values-theory))))
    return result


def check_origins(data):
    """Test shared upstream wrap choices across pairs after the label-free enumeration."""
    groups = defaultdict(lambda: defaultdict(list))
    for r in data:
        if r["n_up"] == r["n_down"]:
            continue
        possible = set()
        if r["possible_unwrapped"]:
            possible.add(False)
        if r["possible_wrapped"]:
            possible.add(True)
        groups[PAIRS[r["path"]][0]][r["subject"]].append(possible)
    result = []
    for site, subjects in groups.items():
        common = [set.intersection(*options) for options in subjects.values()]
        repeated = [options for options in subjects.values() if len(options) > 1]
        result.append(dict(site=site, subjects=len(common), multiple_paths=len(repeated),
                           comparisons=sum(map(len, subjects.values())),
                           unwrapped=common.count({False}), wrapped=common.count({True}),
                           ambiguous=common.count({False, True}), incompatible=common.count(set())))
    return result


def write_examples(dest, waves, origins, rows):
    """Full-precision regression subset. Inputs and labels are in separate files."""
    chosen = [r for r in rows if r["subject"] in EXAMPLES]
    width = max(len(waves[site][i-1]) for i in EXAMPLES for site in ROUTES)
    with (dest/"transit-pressures.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["site", "subject", "onset_s", "samples"]+[f"p{j}" for j in range(width)])
        for site in ROUTES:
            for i in EXAMPLES:
                x = waves[site][i-1]
                writer.writerow([site, i, float(origins[site][i-1]), len(x)]+x.tolist()+[""]*(width-len(x)))
    fields = ["path", "subject", "distance_m", "published_m_s", "theory_m_s"]
    output(dest/"transit-reference.csv", [{k: r[k] for k in fields} for r in chosen], False)


def save_candidates(writer, path, subject, records, filtered):
    for j, z in enumerate(records):
        writer.writerow([path, subject, j, int(z in filtered), z.rotated, int(z.wrapped), int(z.endpoint),
                         int(z.boundary), int(z.tied_slope), z.up.slope_at, z.up.trough,
                         z.down.slope_at, z.down.trough, z.trough_difference, int(z.swapped),
                         z.signed_s, z.archive_s])


def run(source, dest, check, tolerance_factor):
    from pwdb_repeated import recheck

    d = load_dataset(source/"pwdb_data.mat")
    lengths = routes(d, 16)
    waves = {k: getattr(d.waves, "P_"+k) for k in ROUTES}
    origins = {k: np.asarray(getattr(d.waves.onset_times, "P_"+k), dtype=float) for k in ROUTES}
    dest.mkdir(parents=True)
    clocks = recover_origins(dest, waves, origins, d.waves.onset_times)
    histories = {s: [reconstruct(v).pressure_pa for v in series] for s, series in waves.items()}
    summary_rows, score_rows, all_rows, repeated, effects = [], [], [], [], []
    resolved_rows, restricted_rows, by_clock = [], [], []
    history_rows, restored = [], []
    with (dest/"candidates.csv").open("w", newline="") as f, (dest/"history.csv").open("w", newline="") as g:
        writer = csv.writer(f, lineterminator="\n")
        history_writer = csv.writer(g, lineterminator="\n")
        for w in (writer, history_writer):
            w.writerow(["path", "subject", "index", "retained", "shift", "wrapped", "endpoint", "boundary",
                        "tied_slope", "up_rise", "up_min", "down_rise", "down_min", "trough_difference",
                        "swapped", "signed_s", "archive_s"])
        for key, (u, v) in PAIRS.items():
            block = []
            tests = []
            length = lengths[v][0]-lengths[u][0]
            for j in range(SUBJECTS):
                x, y = waves[u][j], waves[v][j]
                a, b = origins[u][j], origins[v][j]
                options = candidates(x, y, a, b, upstream_is_root=u == "AorticRoot",
                                     tolerance_factor=tolerance_factor)
                flags = clocks[j][key]
                filtered = restrict(options, flags["p_ppg_network"], len(x) == len(y))
                save_candidates(writer, key, j+1, options, filtered)
                px, py = histories[u][j], histories[v][j]
                exact = replay(px, py, filtered[0], tolerance_factor)
                save_candidates(history_writer, key, j+1, exact, exact)
                tests.append(recheck(px, py, a, b, exact))
                prior = contrast(x, y, b-a, 1)
                value = getattr(d.haemods[j], "PWV_"+key)
                theoretical = getattr(d.haemods[j], "PWVt_"+key)
                ref = length[j]/value
                params = dict(path=key, subject=j+1, n_up=len(x), n_down=len(y),
                              distance_m=length[j], published_m_s=value, theory_m_s=theoretical,
                              published_s=ref)
                resolved = compare(filtered, ref, prior)
                saved = compare(exact, ref, prior)
                restricted_rows.append(dict(**params, **resolved))
                restored.append(dict(**params, **saved))
                block.append(dict(**params, **compare(options, ref, prior),
                                  **{tag+"_origin": int(next(iter(f))) if len(f) == 1 else -1
                                     for tag, f in flags.items()},
                                  clocked_s=resolved["nominal_s"], clocked_paired_s=resolved["paired_s"],
                                  retained=len(filtered), retained_span_ms=resolved["span_ms"],
                                  history_s=saved["nominal_s"], history_paired_s=saved["paired_s"],
                                  history_swap=saved["nominal_swap"], history_candidates=len(exact),
                                  history_span_ms=saved["span_ms"]))
            summary_rows.append(summary(key, block))
            resolved_rows.append(summary(key, restricted_rows[-SUBJECTS:]))
            history_rows.append(summary(key, restored[-SUBJECTS:]))
            by_clock.extend(resolutions(key, block))
            fractions, differences = np.asarray(tests).T
            repeated.append(dict(site=key, n=len(tests), max_pair_fraction=max(fractions),
                                 above_quarter=int(np.sum(fractions > .25)), max_nearest_s=max(differences)))
            score_rows.extend(scores(key, block, METHODS))
            effects.extend(sensitivity(key, restored[-SUBJECTS:]))
            all_rows.extend(block)
            print(key, "covered", summary_rows[-1]["covered"], "of", len(block), flush=True)
    summary_rows.append(summary("all", all_rows))
    resolved_rows.append(summary("all", restricted_rows))
    history_rows.append(summary("all", restored))
    by_clock.extend(resolutions("all", all_rows))
    score_rows.extend(scores("all", all_rows, METHODS))
    effects.extend(sensitivity("all", restored))
    origin_rows = check_origins(all_rows)
    output(dest/"records.csv", all_rows, False)
    output(dest/"pwdb-transit.csv", summary_rows, check)
    output(dest/"pwdb-transit-clocked.csv", resolved_rows, check)
    output(dest/"pwdb-transit-history.csv", history_rows, check)
    output(dest/"pwdb-transit-resolution.csv", by_clock, check)
    output(dest/"pwdb-transit-methods.csv", score_rows, check)
    output(dest/"pwdb-transit-origins.csv", origin_rows, check)
    output(dest/"pwdb-transit-repeat.csv", repeated, check)
    output(dest/"pwdb-transit-sensitivity.csv", effects, check)
    write_examples(dest, waves, origins, all_rows)
    print(history_rows[-1])
    for row in score_rows[-len(METHODS):]:
        print(row)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="folder containing the unmodified pwdb_data.mat")
    parser.add_argument("dest", type=Path, help="new directory for summaries, candidates and regression subset")
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--slope-tolerance", type=float, default=128., help="factor in eps * peak pressure")
    args = parser.parse_args()
    run(args.source, args.dest, args.check, args.slope_tolerance)
