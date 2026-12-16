"""Paired 0D terminal perturbation and 1D propagation, no fitted time shift.

Called by compare.py after it has produced the two matched native runs.
The tracker receives only the prescribed inlet flow and geometry.
"""
import csv
import math
import subprocess
import tempfile
from pathlib import Path


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def save(path, records):
    with path.open("w", newline="") as stream:
        out = csv.DictWriter(stream, fieldnames=records[0], lineterminator="\n")
        out.writeheader()
        out.writerows(records)


def subtract(a, b):
    assert len(a) == len(b) == 800
    return [x-y for x, y in zip(a, b)]


def relative(prediction, reference):
    return math.sqrt(math.fsum(x*x for x in subtract(prediction, reference)) /
                     math.fsum(x*x for x in reference))


def verify(native, tracker, source, dest):
    edges = read(source)
    root, target = edges[0], edges[25]
    assert root["id"] == "1" and target["to"] == "26" and target["r_to"] == "0"
    z = 1050 * float(root["c_m_s"]) / float(root["area_m2"])
    times = [k/4000 for k in range(800)]
    drive = dest/"forcing.csv"
    save(drive, [dict(t=t, pf_pa=z*5e-7*(1-math.cos(2*math.pi*t/.04)) if t < .04 else 0.)
                 for t in times])
    # Prescribed flow: Pf = Zc Q + Pb. Never feed a measured characteristic
    # from the native simulation back into this comparison.
    root["r_from"] = "1"
    base, loaded = dest/"base.csv", dest/"load26.csv"
    save(base, edges)
    target["r_to"] = "0.5"  # R = 3 Zc
    save(loaded, edges)

    def signal(path):
        rows = read(path)
        assert len(rows) == len(times) and all(abs(float(r["t"])-t) < 1e-12 for r,t in zip(rows,times))
        return [float(r["pb_pa"]) for r in rows]

    def track(graph, floor, folder):
        out = folder/(graph.stem+"-"+floor)
        subprocess.run([tracker, graph, "1", "1", "0", ".2", out, "--rho", "1050",
                        "--limit", "30000000", "--floor", floor, "--drive", drive,
                        "--reflections"], check=True)
        return signal(out/"response.csv")

    def paired(floor, folder):
        return subtract(track(loaded, floor, folder), track(base, floor, folder))

    with tempfile.TemporaryDirectory() as tmp:
        coarse = paired("1e-7", Path(tmp))
    prediction = paired("1e-8", dest)
    sensitivity = relative(coarse, prediction)
    assert sensitivity < .002, sensitivity
    detailed = dest/"load26-1e-8"
    site = next(r for r in read(detailed/"returns.csv") if r["node"] == "26")
    delay = 2*sum(float(edges[i-1]["length_m"])/float(edges[i-1]["c_m_s"]) for i in (1, 2, 14, 18, 26))
    assert abs(float(site["round_trip_s"])-delay) < 1e-12
    first = []
    combined = [0.]*len(times)
    with (detailed/"components.csv").open() as stream:
        for row in csv.DictReader(stream):
            k = round(float(row["t"])*4000)
            combined[k] += float(row["pb_pa"])
            if row["node"] == "26" and row["order"] == "1":
                first.append(float(row["pb_pa"]))
    assert len(first) == len(times) and abs(max(first)-z*1e-6*float(site["return_gain"])) < 1e-5
    closure = max(map(abs, subtract(combined, signal(detailed/"response.csv"))))
    assert closure < 1e-10
    metrics, observed = [], []
    for ref in (1, 2):
        out = dest/f"changed{ref}"
        subprocess.run([native, loaded, str(ref), out], check=True)
        delta = subtract(signal(out/"root.csv"), signal(dest/f"mesh{ref}"/"root.csv"))
        observed.append(delta)
        peak = max(delta)
        error = relative(prediction, delta)
        print(f"mesh={ref} paired reflection L2={error:.7g} peak={peak:.7g} Pa "
              f"floor change={sensitivity:.7g} closure={closure:.4g} Pa")
        metrics.append(dict(refinement=ref, dt_s=25e-6/ref, terminal=26, reflection=.5, floor=1e-8, coarse_floor=1e-7,
                            delay_s=delay, return_gain=site["return_gain"], native_peak_pa=peak,
                            predicted_peak_pa=max(prediction), native_peak_s=times[delta.index(peak)],
                            predicted_peak_s=times[prediction.index(max(prediction))],
                            relative_L2=error, first_only_relative_L2=relative(first, delta),
                            floor_relative_L2=sensitivity, closure_pa=closure))
    save(dest/"returns-check.csv", metrics)
    save(dest/"paired.csv", [dict(t=t, first_pa=f, all_pa=a, coarse_pa=c, fine_pa=b)
                              for t, f, a, c, b in zip(times, first, prediction, *observed)])
    assert metrics[1]["relative_L2"] < metrics[0]["relative_L2"] < .08
    assert metrics[1]["relative_L2"] < .03
    assert all(r["relative_L2"] < r["first_only_relative_L2"] for r in metrics)
