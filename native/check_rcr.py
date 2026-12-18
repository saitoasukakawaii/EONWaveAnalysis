"""Independent 55-artery pulse runs with absorbing and three-element loads."""
import argparse
import csv
import math
from pathlib import Path
import subprocess

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("native", type=Path)
parser.add_argument("tracker", type=Path)
parser.add_argument("directory", type=Path)
parser.add_argument("--reuse-native", action="store_true", help="read precomputed matched1..rcr2 folders")
args = parser.parse_args()
root = args.directory
example = Path(__file__).resolve().parents[1]/"examples"/"alastruey2009"
graph, loads = example/"arteries.csv", example/"loads.csv"
times = [i/4000 for i in range(2000)]


def save(path, rows):
    with path.open("w", newline="") as stream:
        out = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def waveform(path):
    data = read(path)
    assert len(data) == len(times) and all(abs(float(r["t"])-t)<1e-12 for r, t in zip(data, times))
    return {key: [float(r[key]) for r in data] for key in data[0]}


def diff(a, b):
    assert len(a) == len(b)
    return [x-y for x, y in zip(a, b)]


def norm(a):
    return math.sqrt(math.fsum(x*x for x in a))


def error(predicted, reference):
    return norm(diff(predicted, reference))/norm(reference)


root.mkdir(parents=True, exist_ok=args.reuse_native)
# No measured pressure, fitted drive or fitted time shift.
save(root/"inflow.csv", [dict(t=t, q_m3_s=5e-7*(1-math.cos(2*math.pi*t/.04)) if t<.04 else 0)
                        for t in times])
if not args.reuse_native:
    for mesh in (1, 2):
        for name, law in [("matched", "matched"), ("rcr", loads)]:
            subprocess.run([args.native.resolve(), graph, str(mesh), root/f"{name}{mesh}", law], check=True)

metrics = []
for site, edge, fraction, keys in [("root", "1", "0", ["pb_pa"]), ("probe", "27", ".5", ["p_pa", "q_m3_s"])]:
    def solve(steps, detail=False):
        out = root/f"{site}-{steps}"
        subprocess.run([args.tracker.resolve(), graph, "1", edge, fraction, ".5", out,
                        "--rho", "1050", "--inflow", root/"inflow.csv", "--rcr", loads,
                        "--resistance", "total", "--substeps", str(steps),
                        *(["--reflections"] if detail else [])], check=True)
        return waveform(out/"peripheral.csv"), waveform(out/"response.csv")

    approximate, _ = solve(4)
    components, total = solve(8, True)
    sums = {key: [0.]*len(times) for key in keys}
    with (root/f"{site}-8"/"components.csv").open() as stream:
        for row in csv.DictReader(stream):
            j = round(4000*float(row["t"]))
            for key in keys:
                sums[key][j] += float(row[key])
    traces = [dict(t=t) for t in times]
    for key in keys:
        delta = components["peripheral_"+key]
        single = components["single_"+key]
        repeated = components["repeated_"+key]
        closure = error(sums[key], delta)
        refinement = error(approximate["peripheral_"+key], delta)
        scores = []
        for mesh in (1, 2):
            active = waveform(root/f"rcr{mesh}"/(site+".csv"))[key]
            matched = waveform(root/f"matched{mesh}"/(site+".csv"))[key]
            observed = diff(active, matched)
            score = error(delta, observed)
            scores.append(score)
            for row, value in zip(traces, observed):
                row[f"native{mesh}_"+key] = value
            metrics.append(dict(site=site, field=key, mesh=mesh, total_L2=error(total[key], active),
                                peripheral_L2=score, single_only_L2=error(single, observed),
                                substeps_L2=refinement, site_sum_L2=closure,
                                native_delta_peak=max(map(abs, observed)),
                                predicted_delta_peak=max(map(abs, delta))))
            print(metrics[-1], flush=True)
        for j, row in enumerate(traces):
            row["single_"+key] = single[j]
            row["repeated_"+key] = repeated[j]
            row["peripheral_"+key] = delta[j]
        assert closure < 1e-10 and refinement < .001
        assert scores[1] < scores[0] < .02 and scores[1] < .005
        assert metrics[-1]["total_L2"] < .02 and scores[1] < metrics[-1]["single_only_L2"]
    save(root/f"rcr-{site}.csv", traces)
save(root/"rcr-check.csv", metrics)
