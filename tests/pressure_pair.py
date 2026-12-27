"""Continuous skew envelope by independent exhaustive sub-sample interpolation."""
import csv
import math
from pathlib import Path
import random
import subprocess
import sys
import tempfile


def run(records, *args, bad=False):
    path = root/"pairs.csv"
    path.write_text("pair,t,p_a_pa,p_b_pa\n"+"\n".join(records)+"\n")
    out = root/str(len(list(root.iterdir())))
    # Use a fresh name even after a deliberately failed call.
    result = subprocess.run([sys.argv[1], "--pressure-pairs", path, out, "--period", ".75", *args],
                            text=True, capture_output=True)
    if bad:
        assert result.returncode and not out.exists(), result
        return
    assert result.returncode == 0, result.stderr

    def read(name):
        with (out/(name+".csv")).open() as f:
            return list(csv.DictReader(f))
    return {r["pair"]: r for r in read("pressure_pairs")}, read("pressure_cycle")


def close(x, y, tol=1e-9):
    assert abs(float(x)-y) <= tol, (x, y)


def check(n, radius, offset):
    rng = random.Random(439+n)
    # 8 subintervals resolve every vertex for these shifts, independently
    # of which channel has a knot there.
    a = [10000+rng.uniform(-12, 13) for _ in range(n)]
    b = [10000+rng.uniform(-70, 80) for _ in range(n)]
    dt = .75/n
    records = []
    for i in range(3*n):
        j = i % n
        t = 7+i*dt
        p, q = a[j]+(i//n-1)*3, b[j]
        records.extend([f"ab,{t},{p},{q}", f"ba,{t},{q},{p}", f"plus,{t},{q+500},{q}",
                        f"flat,{t},67,67"])
    results, samples = run(records, "--timing-bound", str(radius*dt/8), "--offset-bound", str(offset))
    assert results["flat"]["direction"] == "unresolved"
    assert results["flat"]["critical_shift_s"] == "0"
    assert results["plus"]["direction"] == "positive"
    assert results["plus"]["critical_shift_s"] == ""
    assert results["ab"]["direction"] == results["ba"]["direction"]
    if not radius:
        assert results["ab"]["direction"] == results["ba"]["direction"] == "changes_sign"
    assert results["ab"]["cycles"] == "3"
    close(results["ab"]["a_residual_rms_pa"], math.sqrt(6))
    close(results["ab"]["b_residual_rms_pa"], 0.)
    close(results["ab"]["mean_pa"], (sum(a)-sum(b))/n)

    def interp(y, j):
        k, fraction = divmod(j, 8)
        return ((8-fraction)*y[k % n]+fraction*y[(k+1) % n])/8

    limits = []
    phases = [r for r in samples if r["pair"] == "ab"]
    assert len(phases) == n
    for j in range(8*n):
        values = [interp(a, j)-interp(b, j+k) for k in range(-radius, radius+1)]
        limits.append((min(values)-offset, max(values)+offset))
        if not j % 8:
            row = phases[j//8]
            close(row["lower_pa"], limits[-1][0])
            close(row["upper_pa"], limits[-1][1])
            close(row["difference_pa"], a[j//8]-b[j//8])
            close(row["phase_s"], dt*(j//8))
    lo, hi = min(x[0] for x in limits), max(x[1] for x in limits)
    close(results["ab"]["lower_bound_pa"], lo)
    close(results["ab"]["upper_bound_pa"], hi)
    close(results["ba"]["lower_bound_pa"], -hi)
    close(results["ba"]["upper_bound_pa"], -lo)
    return records


def contacts():
    # Enumerate the intersection of each knot with every segment of
    # the opposite trace, including the closing segment. Count both
    # possible orders and measure distance on a circular time axis.
    def brute(x, y, bias):
        n = len(x)
        if min(a-b for a, b in zip(x, y)) <= bias:
            return 0.
        best = math.inf
        for fixed, moving, shift in ((x, y, -bias), (y, x, bias)):
            for i, v in enumerate(fixed):
                for j, a in enumerate(moving):
                    b = moving[(j+1) % n]
                    if a != b and min(a, b) <= v+shift <= max(a, b):
                        d = abs(i-(j+(v+shift-a)/(b-a)))
                        best = min(best, d, n-d)
        return .75*best/n if math.isfinite(best) else None

    rng = random.Random(123)
    for offset in (0., .75):
        cases = {}
        for n in (16, 17, 21, 62):
            # A single contact half a cycle away or at a noninteger lag.
            for peak in (10., 12., 17.):
                a = [10.]+[19.]*(n-1)
                b = [0.]*n
                b[n//2] = peak
                cases[len(cases)] = a, b
            for _ in range(9):
                b = [rng.uniform(-5., 9.) for _ in range(n)]
                a = [v+rng.uniform(.6, 25.) for v in b]
                cases[len(cases)] = a, b
        raw = []
        for key, (a, b) in cases.items():
            for j, (x, y) in enumerate(zip(a, b)):
                t = j*.75/len(a)
                raw += [f"a{key},{t},{x},{y}", f"b{key},{t},{y},{x}"]
        values, _ = run(raw, "--offset-bound", str(offset))
        for key, (a, b) in cases.items():
            expected = brute(a, b, offset)
            for direction in ("a", "b"):
                value = values[direction+str(key)]["critical_shift_s"]
                if expected is None:
                    assert not value
                else:
                    close(value, expected, 1.e-13)


with tempfile.TemporaryDirectory() as directory:
    root = Path(directory)
    contacts()
    for n in (16, 17, 43):
        for radius in [0, 3, 8, 13, 4*n]:
            records = check(n, radius, .6 if radius else 0.)
    run(records[:-1], bad=True)
    run([records[0], *records], bad=True)
    run([records[0].replace("7.0,", "7.001,"), *records[1:]], bad=True)
    run(records, "--timing-bound", ".376", bad=True)
    run(records, "--offset-bound", "-1", bad=True)
    run(records, "--period", ".75", bad=True)
    run(records, "--smooth", "1", bad=True)
    run(["bad,0,nan,10"], bad=True)
    run([], bad=True)
