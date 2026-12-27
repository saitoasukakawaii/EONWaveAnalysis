"""Check PWDB v0.2.0 pressure replay, six timing labels and two AP clocks."""
import argparse
from collections import Counter
import csv
import io
from pathlib import Path

import numpy as np

from audit_pwdb import analyze, files, output
from pwdb_cohort import SITES, read_table, reference
from pwdb_extrema import NAMES, numerators, rotation, select
from pwdb_history import SCALE, reconstruct
from pwdb_mat import write_pressure
from pwdb_pua import FS, SUBJECTS, load_dataset, verify

POINTS = {"ms": "Pms", "peak": "Psys", "p1in": "P1in", "p1pk": "P1pk", "p2in": "P2in", "p2pk": "P2pk"}
HEMODYNAMICS = {"AorticRoot": "a", "Carotid": "c", "Brachial": "b", "Radial": "r", "Digital": "d"}
MISSING = ("no_b", "no_c", "no_dia")
EDGE_CASES = (("Femoral", 561), ("Femoral", 93), ("AntTibial", 2009), ("Femoral", 596),
              ("AntTibial", 3391))


def near(x, y, error=1.e-10):
    if not (abs(x-y) <= error):
        raise ValueError(f"disagreement {x} vs {y} (tolerance {error})")


def index(row, field, n, prefix="a3_"):
    j = float(row[prefix+field+"_s"])*FS
    near(round(j), j)
    if not 0 <= j < n:
        raise ValueError("point outside beat")
    return round(j)


def check_grid(row, history):
    """The C++ exact-double stencils must agree with independent int64 stencils."""
    grid = select(numerators(history))
    signal = history.pressure_pa
    n = len(signal)
    valid = bool(row["a3_aix_ratio"])
    if not grid.indices:
        change = "availability" if valid else "missing"
        if (row["grid_status"] != grid.status or row["grid_aix_ratio"] or row["grid_ap_mmhg"]
                or row["grid_delta_aix_ratio"] or row["replay_change"] != change):
            raise ValueError("inconsistent missing integer result")
        return
    if row["grid_status"] not in ("resolved", "archive_only") or row["grid_p1_method"] != grid.p1_rule:
        raise ValueError("unexpected integer status")
    expected = [(j+grid.origin) % n for j in grid.indices]
    if expected != [index(row, name, n, "grid_") for name in NAMES]:
        raise ValueError("integer extrema disagree")
    delta = signal[expected[5]]-signal[expected[2]]
    near(delta/SCALE, float(row["grid_ap_mmhg"]))
    near(delta/np.ptp(signal), float(row["grid_aix_ratio"]))
    if valid:
        near(delta/np.ptp(signal)-float(row["a3_aix_ratio"]), float(row["grid_delta_aix_ratio"]))
        change = "same" if expected == [index(row, name, n) for name in NAMES] else "landmark"
    else:
        change = "availability"
        if row["grid_delta_aix_ratio"]:
            raise ValueError("difference without archive measurement")
    if row["replay_change"] != change:
        raise ValueError("incorrect integer contrast flag")


def audit(x, row, site, ref, haemods):
    h = reconstruct(x)
    check_grid(row, h)
    y = h.pressure_pa
    n = len(y)
    changed = int(np.count_nonzero(y != SCALE*x))
    near(h.ramp_pa, float(row["replay_ramp_pa"]), 0)
    if (changed != int(row["replay_changed_samples"]) or row["a3_filter"] != "history"
            or row["a3_p1_fallback"] != "archive"):
        raise ValueError("C++ and NumPy histories disagree")
    before = h.samples_pa
    alternate = before+np.arange(n)*(h.ramp_pa/(n-1))
    state = row["a3_status"]
    origin = index(row, "origin", n)
    if origin != np.argmin(y) or int(row["replay_minima"]) != np.count_nonzero(y == y[origin]):
        raise ValueError("inconsistent pressure minimum")
    info = dict(site=site, subject=int(row["subject"]), samples=n, status=state,
                order=row["replay_order"], origin=origin, minima=int(row["replay_minima"]), ramp_pa=h.ramp_pa,
                grid_status=row["grid_status"], change=row["replay_change"],
                delta_pp=100*float(row["grid_delta_aix_ratio"]) if row["grid_delta_aix_ratio"] else "",
                changed_samples=changed, reordered_export_changes=int(np.count_nonzero(alternate/SCALE != x)))
    label = lambda key: reference(ref, site, key)
    ap, ai, pp = label("AP"), label("AI"), label("PP")
    times = {f: label(k+"_T") for f, k in POINTS.items()}
    valid = np.isfinite(ap)
    if (valid != (state in ("resolved", "archive_only")) or (not valid and state not in MISSING)
            or not all(np.isfinite(v) == valid for v in (*times.values(), ai))):
        raise ValueError(f"inconsistent reference availability {site} {row['subject']}")
    if not valid:
        if row["replay_order"] or row["a3_aix_ratio"] or row["a3_ap_mmhg"]:
            raise ValueError("estimate present despite incomplete landmarks")
        return info, None
    if (state == "resolved") != (row["replay_order"] == "ordered"):
        raise ValueError("invalid order classification")
    # The code returns original sample coordinates. Translate to the
    # minimum-aligned coordinate before comparing with the archived times.
    k = {f: (index(row, f, n)-origin) % n for f in POINTS}
    for f, t in times.items():
        near(k[f], t*FS)
    aligned = np.roll(y, -origin)
    delta = aligned[k["p2pk"]]-aligned[k["p1in"]]
    pulse = np.ptp(y)
    pred_ap, pred_ai = delta/SCALE, 100*delta/pulse
    cxx_ap = float(row["a3_ap_mmhg"])
    cxx_ai = 100*float(row["a3_aix_ratio"])
    near(pred_ap, cxx_ap)
    near(pred_ai, cxx_ai)
    near(pred_ap, ap, .0005)
    near(pred_ai, ai, .0005)
    info.update(k, ap_mmhg=pred_ap, ap_label_mmhg=ap, aix_pct=pred_ai, ai_label_pct=ai,
                cxx_ap_mmhg=cxx_ap, cxx_aix_pct=cxx_ai,
                ap_difference_mmhg=pred_ap-ap, ai_difference_pp=pred_ai-ai,
                ap_pp_difference_pp=pred_ai-100*ap/pp)
    if site not in HEMODYNAMICS:
        return info, None
    # pwdb_pwa.m also generated a distinct full-precision AP and AI
    # from unchanged *indices* in the unshifted pressure array.
    suffix = HEMODYNAMICS[site]
    ap2, ai2 = (float(getattr(haemods, key+"_"+suffix)) for key in ("AP", "AI"))
    direct = y[k["p2pk"]]-y[k["p1in"]]
    near(direct/SCALE, ap2)
    near(100*direct/pulse, ai2)
    return info, dict(site=site, subject=info["subject"], origin=origin,
                      aligned_mmhg=pred_ap, original_mmhg=ap2, aligned_pct=pred_ai, original_pct=ai2,
                      original_ap_error_mmhg=direct/SCALE-ap2, original_ai_error_pp=100*direct/pulse-ai2)


def summarize(site, rows):
    status = Counter(r["status"] for r in rows)
    changes = Counter(r["change"] for r in rows)
    valid = [r for r in rows if "ap_mmhg" in r]
    def errors(k):
        return np.abs([r[k] for r in valid])

    return dict(site=site, n=len(rows), samples=sum(r["samples"] for r in rows),
                changed_samples=sum(r["changed_samples"] for r in rows),
                reordered_export_changes=sum(r["reordered_export_changes"] for r in rows),
                **{s: status[s] for s in ("resolved", "archive_only", *MISSING)},
                grid_availability=changes["availability"], grid_landmark=changes["landmark"],
                multiple_minima=sum(r["minima"] > 1 for r in rows),
                matched_six=len(valid),
                max_cxx_ap_mmhg=max(abs(r["cxx_ap_mmhg"]-r["ap_mmhg"]) for r in valid),
                max_cxx_ai_pp=max(abs(r["cxx_aix_pct"]-r["aix_pct"]) for r in valid),
                max_ap_mmhg=max(errors("ap_difference_mmhg")),
                max_ai_pp=max(errors("ai_difference_pp")),
                ai_mae_pp=errors("ai_difference_pp").mean(),
                ap_pp_mae_pp=errors("ap_pp_difference_pp").mean(),
                max_ap_pp_pp=max(errors("ap_pp_difference_pp")))


def outlier(record, old, x):
    """Audit the original --a3-archive tail without feeding it back to the detector."""
    if not old["a3_aix_ratio"] or "aix_pct" not in record:
        return None
    previous = 100*float(old["a3_aix_ratio"])
    target = record["aix_pct"]-record["ap_pp_difference_pp"]
    if abs(previous-target) <= 10:
        return None
    h = reconstruct(x)
    p = h.pressure_pa
    grid = select(numerators(h))
    cyclic = select(p, start=rotation(p))

    def estimate(choice):
        if not choice.indices:
            return np.nan
        selected = np.roll(p, -choice.origin)
        return 100*(selected[choice.indices[5]]-selected[choice.indices[2]])/np.ptp(p)

    ai_grid, ai_cyclic = estimate(grid), estimate(cyclic)
    return dict(site=record["site"], subject=record["subject"], reference_pct=target,
                previous_pct=previous, replay_pct=record["aix_pct"], integer_pct=ai_grid, cyclic_pct=ai_cyclic,
                previous_origin=index(old, "origin", len(p)), replay_origin=record["origin"],
                previous_p1in=index(old, "p1in", len(p)), replay_p1in=(record["p1in"]+record["origin"]) % len(p),
                previous_p2pk=index(old, "p2pk", len(p)), replay_p2pk=(record["p2pk"]+record["origin"]) % len(p),
                integer_matches_previous=int(abs(ai_grid-previous) < 1e-9),
                cyclic_matches_previous=int(abs(ai_cyclic-previous) < 1e-9))


def clocks(site, rows):
    delta = [abs(r["aligned_mmhg"]-r["original_mmhg"]) for r in rows]
    return dict(site=site, n=len(rows), shifted=sum(r["origin"] != 0 for r in rows),
                above_0p011_mmhg=sum(d > .011 for d in delta),
                opposite_sign=sum(r["aligned_mmhg"]*r["original_mmhg"] < 0 for r in rows),
                max_between_mmhg=max(delta),
                max_direct_ap_mmhg=max(abs(r["original_ap_error_mmhg"]) for r in rows),
                max_direct_ai_pp=max(abs(r["original_ai_error_pp"]) for r in rows))


def run(exe, source, dest, check):
    verify(source/"pwdb_pw_indices.csv", files["pwdb_pw_indices.csv"])
    refs = read_table(source/"pwdb_pw_indices.csv")
    d = load_dataset(source/"pwdb_data.mat")
    ids = list(range(1, SUBJECTS+1))
    if sorted(refs) != ids:
        raise ValueError("unexpected PWDB subject numbers")
    dest.mkdir(parents=True)
    all_rows, two, stats, clock_rows, tail = [], [], [], [], []
    for site in SITES:
        waves = getattr(d.waves, "P_"+site)
        stream = io.StringIO()
        write_pressure(waves, stream)
        buffer = stream.getvalue().encode("ascii")
        lengths = list(map(len, waves))
        rows = analyze(exe, buffer, ids, lengths, "--a3-replay")
        previous = analyze(exe, buffer, ids, lengths, "--a3-archive")
        segment, pairs = [], []
        for subject, x, row, haemods in zip(ids, waves, rows, d.haemods):
            r, pair = audit(x, row, site, refs[subject], haemods)
            issue = outlier(r, previous[subject-1], x)
            if issue is not None:
                tail.append(issue)
            segment.append(r)
            if pair:
                pairs.append(pair)
        all_rows.extend(segment)
        stats.append(summarize(site, segment))
        if pairs:
            two.extend(pairs)
            clock_rows.append(clocks(site, pairs))
        print(site, stats[-1]["matched_six"], "with six exact times", flush=True)
    stats.append(summarize("All", all_rows))
    clock_rows.append(clocks("All", two))
    with (dest/"records.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=max(all_rows, key=len), lineterminator="\n")
        writer.writeheader()
        writer.writerows(all_rows)
    output(dest/"clocks.csv", two, False)
    output(dest/"pwdb-replay.csv", stats, check)
    output(dest/"pwdb-replay-clocks.csv", clock_rows, check)
    output(dest/"pwdb-replay-outliers.csv", tail, check)
    with (dest/"replay-boundaries.csv").open("w", newline="") as f:
        write_pressure([getattr(d.waves, "P_"+s)[j-1] for s, j in EDGE_CASES], f)
    print(stats[-1], clock_rows[-1])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("source", type=Path)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    run(args.executable.resolve(), args.source, args.dest, args.check)
