"""Audit all PWDB v0.2.0 pressure waves with the installed eon-pwdb executable."""
import argparse
from collections import Counter
import csv
import io
import json
import math
from pathlib import Path
import subprocess
from zipfile import ZipFile

SITES = ("AorticRoot", "ThorAorta", "AbdAorta", "IliacBif", "Carotid", "SupTemporal",
         "SupMidCerebral", "Brachial", "Radial", "Digital", "CommonIliac", "Femoral", "AntTibial")
METRICS = {"SBP": "sbp_mmhg", "DBP": "dbp_mmhg", "MBP": "map_mmhg", "PP": "pp_mmhg"}
LIMIT = .05


def read_table(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        table = {}
        for row in csv.DictReader(f, skipinitialspace=True):
            subject = int(row["Subject Number"])
            if subject in table:
                raise ValueError(f"{path}: duplicate subject {subject}")
            table[subject] = row
        return table


def reference(row, site, label):
    key = site+"_"+label
    value = row[key] if key in row else row[key+"_V"]
    return float(value) if value else math.nan


def stats(errors):
    if not errors:
        return {"count": 0}
    absolute = sorted(map(abs, errors))
    n = len(errors)
    return {"count": n, "bias": math.fsum(errors)/n, "mae": math.fsum(absolute)/n,
            "p95_abs": absolute[math.ceil(.95*n)-1], "max_abs": absolute[-1]}


def optional(value):
    return float(value) if value else None


def audit(executable, directory, output, window_ms=32, *, sites=SITES, subjects=4374):
    """The public CLI always requires the entire cohort. Tests can use a small fixture."""
    refs = read_table(directory/"pwdb_pw_indices.csv")
    offsets = read_table(directory/"pwdb_onset_times.csv")
    expected = set(range(1, subjects+1))
    if set(refs) != expected or set(offsets) != expected:
        raise ValueError("incomplete or unexpected subject IDs in reference files")
    ages = Counter(int(r["Age"]) for r in refs.values())
    if subjects == 4374 and ages != {age: 729 for age in range(25, 76, 10)}:
        raise ValueError(f"unexpected age distribution: {ages}")
    summary = {"dataset": "10.5281/zenodo.3275625", "ages": dict(ages),
               "subjects": subjects, "pressure_limit_mmhg": LIMIT,
               "requested_shoulder_ms": window_ms, "sites": {}}
    pressure_errors, violations = [], []
    root_foot = {}
    output.mkdir(parents=True, exist_ok=False)
    with ZipFile(directory/"PWs_csv.zip") as z, (output/"measurements.csv").open(
            "w", newline="", encoding="utf8") as out:
        writer = csv.writer(out)
        for site in sites:
            files = [m for m in z.namelist() if Path(m).name == f"PWs_{site}_P.csv"]
            if len(files) != 1:
                raise ValueError(f"missing or duplicate pressure file for {site}")
            # Process one compressed member per invocation, no per-subject extraction.
            process = subprocess.run([executable, "--shoulder-ms", str(window_ms)],
                                     input=z.read(files[0]), stdout=subprocess.PIPE, check=True)
            data = csv.DictReader(io.StringIO(process.stdout.decode("ascii")))
            if site == sites[0]:
                writer.writerow(["site", "age", *data.fieldnames, "ref_ap_mmhg",
                                 "ref_ap_over_pp", "ref_ptt_s", "restored_foot_lag_s"])
            seen, methods, feet = set(), Counter(), Counter()
            errors = {k: [] for k in METRICS}
            ai_valid = 0
            strict, candidate, common, timing, onset_error = [], [], [], [], []
            for r in data:
                sid = int(r["subject"])
                if sid in seen or sid not in expected:
                    raise ValueError(f"{site} unexpected or duplicate ID {sid}")
                seen.add(sid)
                ref = refs[sid]
                for key, column in METRICS.items():
                    error = float(r[column])-reference(ref, site, key)
                    if not math.isfinite(error):
                        raise ValueError((site, sid, key, "nonfinite pressure comparison"))
                    if abs(error) > LIMIT:
                        violations.append([site, sid, key, error])
                    errors[key].append(error)
                    pressure_errors.append(error)
                methods[r["candidate_method"]] += 1
                ap = reference(ref, site, "AP")
                pp = reference(ref, site, "PP")
                ratio = ap/pp if pp > 0 and math.isfinite(ap) else None
                if ratio is not None:
                    ai_valid += 1
                    if r["aix_ratio"]:
                        strict.append(100*(float(r["aix_ratio"])-ratio))
                    if r["candidate_aix_ratio"]:
                        e = 100*(float(r["candidate_aix_ratio"])-ratio)
                        candidate.append(e)
                        if not r["aix_ratio"]:
                            common.append(e)
                feet[r["foot_method"]] += 1
                foot = optional(r["foot_s"])
                offset = float(offsets[sid][site+"_P"])-float(offsets[sid]["AorticRoot_P"])
                ptt = reference(ref, site, "PTT")
                restored = None
                if site == "AorticRoot":
                    root_foot[sid] = (foot, int(r["n"])/500.)
                else:
                    base, period = root_foot[sid]
                    # Onset times and published PTT share a source. Quantify the
                    # time-origin convention only. This is not PWV validation.
                    if math.isfinite(ptt) and math.isfinite(offset):
                        onset_error.append(1000*math.remainder(offset-ptt, period))
                        if foot is not None and base is not None:
                            restored = math.remainder(offset+foot-base, period)
                            timing.append(1000*math.remainder(restored-ptt, period))
                writer.writerow([site, ref["Age"], *r.values(), ap if math.isfinite(ap) else None,
                                 ratio, ptt if math.isfinite(ptt) else None, restored])
            if seen != expected:
                raise ValueError(f"{site}: missing subjects")
            result = {"pressure_mmhg": {k: stats(v) for k, v in errors.items()},
                      "methods": dict(methods), "foot_methods": dict(feet), "ap_reference_count": ai_valid,
                      "strict_aix_error_pp": stats(strict), "candidate_aix_error_pp": stats(candidate),
                      "additional_aix_error_pp": stats(common), "onset_vs_ptt_ms": stats(onset_error),
                      "restored_foot_vs_ptt_ms": stats(timing)}
            summary["sites"][site] = result
            print(f"{site}: n={len(seen)} reference_AP={ai_valid} strict={len(strict)} "
                  f"feet={dict(feet)} candidate={len(candidate)} AIx_pp={stats(candidate)} foot_ms={stats(timing)}",
                  flush=True)
    summary["pressure_mmhg"] = stats(pressure_errors)
    summary["violations"] = len(violations)
    summary["pressure_passed"] = not violations
    with (output/"violations.csv").open("w", newline="", encoding="utf8") as out:
        csv.writer(out).writerows([["site", "subject", "measure", "signed_error_mmhg"], *violations])
    (output/"summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False), encoding="utf8")
    print("PWDB pressure comparisons", summary["pressure_mmhg"], "violations", len(violations))
    if violations:
        raise ValueError(f"pressure discrepancies, first examples: {violations[:3]}")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--window-ms", type=float, default=32)
    args = parser.parse_args()
    audit(args.executable.resolve(), args.directory, args.output, args.window_ms)
