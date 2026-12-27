"""Separate input harmonics from generated harmonics in the ADAN56 cubic solution."""
import argparse
from pathlib import Path
from statistics import mean

import adan56 as adan
from validate_adan56 import evaluate
from validate_boileau37 import rms
from validate_cubic import orders
from validate_graph9 import dump


def relative(a, b):
    return 100*rms([u-v for u, v in zip(a, b)])/rms(b)


def trial(exe, dest, n, k, h, sigma, previous):
    folder = dest/f"in{k}-out{h}-sigma{sigma}"
    pred = adan.solve(exe, folder, n, h, True, third=True, drive_bins=k, sigma=sigma)
    actual = ([float(r["q_drive_m3_s"]) for r in adan.read(folder/"out"/"drive.csv")] if k < h
              else [float(r["q_m3_s"]) for r in adan.read(folder/"flow.csv")])
    baseline = adan.signal(adan.drive(), adan.samples)
    out = dict(slices=n, drive_bins=k, output_bins=h, sigma_ms=1000*sigma,
               drive_change_pct=relative(actual, baseline))
    ref = adan.reference("FVM")
    for model in orders:
        scores = list(evaluate(model, pred[model], "FVM", ref))
        for field in ("p", "q"):
            out[f"{model}_{field}_pct"] = mean(r["rms_pct"] for r in scores if r["field"] == field)
            key = f"{model}_{field}_vs_previous_pct"
            out[key] = "" if not previous else mean(relative(pred[model][s, field], previous[model][s, field])
                                                   for s in adan.sites)
    print(k, h, sigma, out["third_p_pct"], out["third_q_pct"], flush=True)
    return out, pred


def run(exe, dest):
    result = []
    # 3k contains the entire cubic polynomial for this input. A larger
    # output band tests the numerical implementation and spatial quadrature.
    for k in (16, 32, 64, 128):
        previous = None
        for h in (k, 2*k, 3*k, min(4*k, 499)):
            info, previous = trial(exe, dest, 9, k, h, 0, previous)
            if h > 3*k and max(info["third_"+f+"_vs_previous_pct"] for f in ("p", "q")) > .0001:
                raise ValueError("change above the cubic band")
            result.append(info)
    for h in (256, 499):
        info, _ = trial(exe, dest, 9, h, h, 0, None)
        result.append(info)
    for sigma in (.005, .010):
        previous = None
        for h in (32, 64, 128, 256, 499):
            info, previous = trial(exe, dest, 9, h, h, sigma, previous)
            result.append(info)
    dump(dest/"cubic-bandwidth.csv", result)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("exe", type=Path)
    ap.add_argument("dest", type=Path)
    args = ap.parse_args()
    run(args.exe.resolve(), args.dest)
