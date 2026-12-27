"""Check quadratic and cubic predictions against the elastic Boileau benchmarks."""
import argparse
import math
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory

import adan56 as adan
import validate_elastic as elastic
from validate_adan56 import evaluate
from validate_graph9 import dump, project, rows

orders = ("mean", "second", "third")


def score(id_fields, wave, estimates):
    # Report absolute changes in native output units, even at sites
    # where the quadratic correction is close to zero.
    row = dict(**id_fields)
    for key in orders:
        metrics = estimates[key]
        row[key+"_pct"] = metrics["rms_pct"]
        row[key+"_ac_pct"] = metrics["ac_l2_pct"]
    for k, prev in zip(orders[1:], orders):
        row[k+"_change"] = elastic.rms([x-y for x, y in zip(wave[k], wave[prev])])
    return row


def benchmarks(exe, dest, n):
    results = []
    for b in (2, 3, 4):
        refs = elastic.measurements(b)
        sol = {k: y for k, y, _ in elastic.solve(exe, dest/f"b{b}-{n}", b, n, "cubic")}
        for method in ("3D", *elastic.methods):
            for site, field in sol["mean"]:
                y = {k: sol[k][site, field] for k in orders}
                ref = refs[method, site, field]
                info = dict(benchmark=b, site=site, field=field, reference=method, slices=n)
                estimates = {k: elastic.evaluate(b, y[k], ref, site, field, k, method, n) for k in orders}
                results.append(score(info, y, estimates))
    return results


def adan56(exe, dest, n, h):
    folder = dest/f"adan56-{n}-{h}"
    data = adan.solve(exe, folder, n, h, True, third=True)
    result = []
    for method in adan.methods:
        reference = adan.reference(method)
        values = {k: list(evaluate(k, data[k], method, reference)) for k in orders}
        for j, r in enumerate(values["mean"]):
            key = r["id"], r["field"]
            wave = {k: data[k][key] for k in orders}
            info = {k: r[k] for k in ("id", "site", "field", "unit", "reference")}
            result.append(score(info, wave, {k: values[k][j] for k in orders}))
    path = folder/"out"
    scales = rows(path/"second_order_scale.csv")
    changes = rows(path/"third_order_scale.csv")
    if ([r["id"] for r in scales] != [r["id"] for r in changes] or len(scales) != 77*n+1
            or any(int(r["product_samples"]) <= 4*h for r in scales)):
        raise ValueError("missing scales or possible temporal aliasing")
    info = dict(slices=n, harmonics=h, segments=len(scales)-1,
                max_velocity_ratio=max(float(r["max_velocity_ratio"]) for r in scales),
                max_pressure_ratio=max(float(r["max_pressure_ratio"]) for r in scales))
    for f, unit in (("p", "pa"), ("q", "m3_s")):
        info[f+"_nondecreasing"] = sum(
            float(r[f+"_cubic_rms_"+unit]) >= float(r[f+"_quadratic_rms_"+unit]) > 0
            for r in changes if r["id"] != "root")
        for order in orders:
            info[order+"_"+f+"_pct"] = mean(r[order+"_pct"] for r in result
                                            if r["reference"] == "FVM" and r["field"] == f)
    print(n, h, "FVM, third order P/Q RMS %", info["third_p_pct"], info["third_q_pct"], flush=True)
    return info, result, data


def check(path, actual, select):
    expected = [r for r in rows(project/"validation"/path) if select(r)]
    if len(actual) != len(expected):
        raise ValueError("incomplete replay of "+path)
    for a, b in zip(actual, expected):
        if a.keys() != b.keys():
            raise ValueError("column mismatch in "+path)
        for k, v in a.items():
            if not (str(v) == b[k] or (not isinstance(v, str) and math.isclose(
                    v, float(b[k]), rel_tol=2e-8, abs_tol=1e-9))):
                raise ValueError(f"{path} {k}: {v} vs {b[k]}")


def validate(exe, dest, quick):
    detail = benchmarks(exe, dest, 9)
    grid = []
    baseline = None
    cases = [(9, 64)] if quick else [(27, 64), (1, 64), (3, 64), (9, 64), (81, 64),
                                    (27, 16), (27, 32), (27, 128), (27, 256), (27, 499)]
    for n, h in cases:
        record, sites, data = adan56(exe, dest, n, h)
        if baseline is None:
            baseline = data
        for f in ("p", "q"):
            def delta(k):
                a = data["third"][k, f]
                b = baseline["third"][k, f]
                return 100*elastic.rms([x-y for x, y in zip(a, b)])/elastic.rms(b)
            record[f+"_change_pct"] = mean(delta(k) for k in adan.sites)
        grid.append(record)
        if n == 27 and h == 64:
            dump(dest/"cubic-adan56.csv", sites)
    if quick:
        check("cubic-elastic.csv", detail, lambda r: r["slices"] == "9")
        for f in ("p", "q"):
            del grid[0][f+"_change_pct"]
        expected = next(r for r in rows(project/"validation"/"cubic-grid.csv")
                        if (r["slices"], r["harmonics"]) == ("9", "64"))
        if any(not math.isclose(v, float(expected[k]), rel_tol=2.e-8, abs_tol=1.e-9)
               for k, v in grid[0].items()):
            raise ValueError("ADAN56 cubic result changed")
    else:
        detail.extend(benchmarks(exe, dest, 27))
        dump(dest/"cubic-elastic.csv", detail)
        dump(dest/"cubic-grid.csv", grid)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("exe", type=Path)
    ap.add_argument("dest", nargs="?", type=Path)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    if not args.dest and not args.check:
        ap.error("specify output directory or --check")
    with TemporaryDirectory() as tmp:
        validate(args.exe.resolve(), args.dest or Path(tmp), args.check)
