"""Uncalibrated 77-piece ADAN56 comparisons, with convergence and cross-method controls."""
import argparse
import math
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory

from adan56 import (coefficients, drive, fields, fixture, geometry, methods, names, read,
                    reference, resistance, samples, sites, solve, write)
from validate_boileau37 import metrics


def evaluate(label, pred, target, ref):
    for k, name in zip(sites, names):
        for f, unit, _ in fields:
            s = metrics(f, pred[k, f], ref[k, f])
            yield dict(model=label, reference=target, id=k, site=name, field=f, unit=unit,
                       rms_pct=s["rms_pct"], maximum_pct=s["max_pct"], bias=s["bias"], rmse=s["rmse"],
                       ac_l2_pct=s["ac_l2_pct"],
                       systolic_pct=100*(s["predicted_max"]/s["measured_max"]-1),
                       diastolic_pct=100*(s["predicted_min"]-s["measured_min"]) /
                       s["measured_min" if f == "p" else "measured_max"])


def summary(rows):
    for f in ("p", "q"):
        subset = [r for r in rows if r["field"] == f]
        worst = max(subset, key=lambda x: x["rms_pct"])
        yield dict(model=worst["model"], reference=worst["reference"], field=f,
                   mean_rms_pct=mean(r["rms_pct"] for r in subset), worst_rms_pct=worst["rms_pct"],
                   worst_id=worst["id"], mean_ac_l2_pct=mean(r["ac_l2_pct"] for r in subset))


def waveforms(folder, label, data):
    write(folder/(label+".csv"), [dict(t=i/samples, **{f"{k}_{unit}": data[k, f][i]
          for k in sites for f, unit, _ in fields}) for i in range(samples)])


def test_drive():
    # The integral of a symmetric, piecewise-linear hat is its area, with
    # coefficients zero at even harmonics and 2/(pi*h)^2 at odd harmonics.
    spec = coefficients([(0., 1.), (.4, 0.), (.8, 1.)], 60)
    if spec[0] != .5 or any(abs(v-(2/(math.pi*h)**2 if h % 2 else 0)) > 1.e-14
                            for h, v in enumerate(spec[1:], 1)):
        raise ValueError("unexpected Fourier coefficients for triangle")
    if abs(coefficients(drive(), 0)[0]-112.4011195813e-6) > 1.e-17:
        raise ValueError("inlet volume in m^3 per beat")


def run(exe, dest, quick):
    test_drive()
    refs = {method: reference(method) for method in methods}
    drift = read(fixture/"drift.csv")
    if (len(drift) != 288 or max(float(r["relative_l2"]) for r in drift if r["beat"] == "10") > .003):
        raise ValueError("invalid settling data")
    exact = resistance(*geometry())
    if not math.isclose(exact, 124454116.69899371, rel_tol=5.e-14):
        raise ValueError("unexpected theoretical steady resistance")
    results, checks, aggregates, details, models, scales = {}, [], [], [], [], []

    def trial(label, n, h, mean_wall, second=None, **opts):
        values, z, corrected = solve(exe, dest/label, n, h, mean_wall, second=bool(second), **opts)
        results[label] = values
        if not quick:
            waveforms(dest, label, values)
        if second:
            results[second] = corrected
            if not quick:
                waveforms(dest, second, corrected)
            data = read(dest/label/"out"/"second_order_scale.csv")
            if (len(data) != 77*n+1 or any(int(r["product_samples"]) <= 3*h for r in data)
                    or {r["id"] for r in data if r["id"] in sites} != set(sites)):
                raise ValueError("incomplete expansion diagnostics")
            scales.append(dict(model=second, panels=max(int(r["panels_per_half"]) for r in data),
                               product_samples=data[0]["product_samples"],
                               max_pressure_ratio=max(float(r["max_pressure_ratio"]) for r in data),
                               max_velocity_ratio=max(float(r["max_velocity_ratio"]) for r in data)))
        models.append(dict(model=label, second=second or "", slices=n, bins=h, mean_wall=int(mean_wall),
                           profile=opts.get("profile", "2"), shape=opts.get("shape", "linear"),
                           drive="sampled" if opts.get("sampled") else "integrated",
                           root_resistance=z, dc_relative_error="" if mean_wall else z/exact-1))
        return z

    def compare(label, pred, target, ref, keep=True):
        rows = list(evaluate(label, pred, target, ref))
        if keep:
            details.extend(rows)
        result = list(summary(rows))
        aggregates.extend(result)
        return result

    sizes = (1, 3, 9) if quick else (1, 3, 9, 27, 81)
    errors = [abs(trial(f"fixed{n}", n, 64, False)/exact-1) for n in sizes]
    if errors[-1] > .00023/sizes[-1]**2 or any(a/b < 7 for a, b in zip(errors, errors[1:])):
        raise ValueError("DC taper refinement failed")
    for n in sizes:
        trial(f"mean{n}", n, 64, True, second=f"second{n}")
    for label in ("fixed9", "mean9", "second9"):
        rows = list(summary(list(evaluate(label, results[label], "FVM", refs["FVM"]))))
        checks.append(tuple(r["mean_rms_pct"] for r in rows))
        print(label, "vs FVM, 12-site P / Q RMS %", *checks[-1])
    for actual, target in zip(checks, [(3.078774, 6.551142), (1.569605, 4.089472), (.6438, 1.7924)]):
        if any(abs(a-b) > .0001 for a, b in zip(actual, target)):
            raise ValueError("unexpected ADAN56 replay error")
    if not quick:
        for h in (16, 32, 128, 256, 499):
            trial(f"h{h}", 27, h, True, second=f"second_h{h}")
        trial("exponential", 27, 64, True, second="second_exp", shape="exponential")
        trial("sampled", 27, 64, True, second="second_sampled", sampled=True)
        trial("womersley", 27, 64, True, profile="womersley")
        for mode in ("fixed", "mean", "second"):
            for n, fine in zip(sizes, sizes[1:]):
                left, right = f"{mode}{n}", f"{mode}{fine}"
                compare(left, results[left], right, results[right], False)
        for left in ("h16", "h32", "mean27", "h128", "h256"):
            compare(left, results[left], "h499", results["h499"], False)
            candidate = "second27" if left == "mean27" else "second_"+left
            compare(candidate, results[candidate], "second_h499", results["second_h499"], False)
        for left in ("sampled", "exponential", "womersley"):
            compare(left, results[left], "mean27", results["mean27"], False)
        for left in ("second_exp", "second_sampled"):
            compare(left, results[left], "second27", results["second27"], False)
    for label, pred in results.items():
        for method, ref in refs.items():
            if method == "FVM" or label in ("fixed27", "mean27", "second27", "womersley"):
                compare(label, pred, method, ref)
    for method in methods[1:]:
        compare(method, refs[method], "FVM", refs["FVM"])
    write(dest/"models.csv", models)
    write(dest/"scales.csv", scales)
    write(dest/"summary.csv", aggregates)
    write(dest/"sites.csv", details)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("periodic", type=Path)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--check", action="store_true", help="fast regression on 1, 3 and 9 slices")
    group.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.check:
        with TemporaryDirectory() as tmp:
            run(args.periodic, Path(tmp), True)
    else:
        args.out.mkdir(parents=True)
        run(args.periodic, args.out, False)
