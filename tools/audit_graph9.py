"""Check graph9 against the raw native last beat by time integration, without a DFT."""
import argparse
import csv
import math
from pathlib import Path
import re

import numpy as np
from scipy.integrate import trapezoid

period = .8


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def verify_loads(folder, expected):
    # The native solver log writes six significant digits.
    loads = re.findall(r"Calculate R1: ([^,]+), Calculate R2: ([^,]+), C: (.+)\.",
                       (folder/"solver.log").read_text())
    if len(loads) != len(expected):
        raise ValueError("missing native RCR")
    for actual, wanted in zip(loads, expected):
        for value, k in zip(actual, ("rp_pa_s_m3", "rd_pa_s_m3", "c_m3_pa")):
            if not math.isclose(float(value), float(wanted[k]), rel_tol=5.1e-6):
                raise ValueError("different native load at "+wanted["id"])


def integrate(folder, graph, field, factor, cycles):
    file, label, key = ("nodes", "node", "p") if field == "p" else ("segments", "id", "q_end")
    harmonics = {}
    for r in rows(graph/(file+".csv")):
        if r[label].endswith("_8"):
            name = r[label][:-2]
            harmonic = factor*complex(float(r[key+"_re"]), float(r[key+"_im"]))
            harmonics.setdefault(name, []).append((float(r["hz"]), harmonic))
    if len(harmonics) != 9 or any(len(values) != 4 for values in harmonics.values()):
        raise ValueError("expected four frequencies at nine midpoints")
    energies = np.zeros(4)
    for name, terms in harmonics.items():
        # Use the actual native time steps and a linear interpolation only at
        # the beginning of the final beat. No resampling onto the stored grid.
        def raw(symbol):
            return np.loadtxt(folder/"results"/f"{name}_{symbol}.dat", usecols=(0, 2)).T
        t, y = raw("P" if field == "p" else "A")
        if field == "q":
            other, u = raw("U")
            if not np.array_equal(t, other):
                raise ValueError("asynchronous A and U")
            y *= u
        begin = (cycles-1)*period
        if not t[0] < begin or abs(t[-1]-cycles*period) > 1e-9 or np.min(np.diff(t)) <= 0:
            raise ValueError("truncated native beat")
        keep = t > begin
        y = np.r_[np.interp(begin, t, y), y[keep]]
        t = np.r_[0., t[keep]-begin]
        t[-1] = period
        sim = sum((1 if hz == 0 else 2)*np.real(v*np.exp(2j*np.pi*t*hz)) for hz, v in terms)
        diff = sim-y
        for j, v in enumerate((diff, y)):
            energies[j] += trapezoid(v*v, x=t)
            energies[j+2] += trapezoid((v-trapezoid(v, x=t)/period)**2, x=t)
    return {field+"_l2": math.sqrt(energies[0]/energies[1]),
            field+"_ac_l2": math.sqrt(energies[2]/energies[3])}


def audit(native, comparison, output):
    graph = comparison/"taper16"
    loads = rows(graph/"loads.csv")
    results = []
    for r in rows(comparison/"summary.csv"):
        if r["geometry"] != "taper" or r["parts"] != "16":
            continue
        model, factor, dx = r["profile"], r["factor"], r["dx_m"]
        folder = native/f"{model}-{factor}-{dx}"
        verify_loads(folder, loads)
        entry = dict(profile=model, factor=factor, dx_m=dx)
        deviations = []
        for field in ("p", "q"):
            errors = integrate(folder, graph/model, field, float(factor), 20 if model == "9" else 32)
            entry.update(errors)
            deviations.extend(abs(value-float(r[k])) for k, value in errors.items())
        entry["max_abs_difference"] = max(deviations)
        if not max(deviations) < 1.e-6:
            raise ValueError(f"check native phases, harmonics or norms: {entry}")
        results.append(entry)
    if len(results) != 18:
        raise ValueError("expected all 18 cases")
    with output.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=results[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    print("Largest absolute difference from spectral scores", max(r["max_abs_difference"] for r in results))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("native", type=Path)
    p.add_argument("comparison", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    audit(args.native, args.comparison, args.output)
