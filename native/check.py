"""Independent checks of the two native simulations and the public CLI."""
import csv
import math
from pathlib import Path
import subprocess
import sys

directory = Path(sys.argv[2])
out = directory / "analysis"
tau, pout = (directory / "history.txt").read_text().split()
subprocess.run([sys.argv[1], directory / "tree.csv", directory / "full.csv", out,
                "--history", tau, pout, "--matched", directory / "matched.csv", pout,
                "--timing-bound", "0.000125"], check=True)


def read(file, station=None):
    with file.open() as f:
        return [r for r in csv.DictReader(f) if station is None or r["id"] == station]


full = read(directory / "full.csv")
matched = read(directory / "matched.csv")
zero = read(directory / "zero.csv")
history = read(out / "history.csv", "root")
assert len(full) == len(matched) == len(zero) == len(history) == 400
error = max(abs(float(h["history_pa"])-float(z["p_pa"])) for h, z in zip(history, zero))
print(f"0D_RK4_vs_history_max_abs_pa={error:.10g}, tau_s={tau}")
assert error < 1e-6
for site in ("root", "left", "right"):
    p, q = site + "_mid_p", site + "_mid_q"
    result = read(out / "conduit.csv", site)
    h = read(out / "history.csv", site)
    assert len(result) == len(h) == len(full)
    residual = reflection = forward = peripheral = 0
    for a, b, r, s in zip(full, matched, result, h):
        assert all(math.isfinite(float(v)) for k, v in r.items() if k != "id")
        assert abs(float(a["t"])-float(r["phase_s"])) < 1e-12
        assert abs(float(b[p])-float(pout)-float(r["conduit_pa"])) < 1e-9
        assert abs(float(b[q])+float(r["peripheral_q_m3_s"])-float(a[q])) < 1e-16
        pressure = sum(float(r[k]) for k in ("cardiac_pa", "vascular_pa", "cycle_peripheral_pa"))
        residual = max(residual, abs(float(a[p])-pressure-float(s["history_pa"])))
        reflection = max(reflection, abs(float(r["backward_pa"])))
        forward = max(forward, abs(float(r["forward_pa"])))
        peripheral = max(peripheral, abs(float(a[p])-float(b[p])))
    print(f"{site} closure_pa={residual:.6g} peak_conduit_fwd_pa={forward:.6g} "
          f"peak_conduit_bwd_pa={reflection:.6g} peak_load_change_pa={peripheral:.6g}")
    assert residual < 1e-8 and forward > 100 and peripheral > 10
    # The matched outlets still permit junction reflections and friction.
    assert reflection < .25*forward

ct = float((directory / "compliance.txt").read_text())
reduced = directory / "distributed"
subprocess.run([sys.argv[1], directory / "tree.csv", directory / "full.csv", reduced,
                "--distributed", directory / "terminal.csv", str(ct), pout,
                "--matched", directory / "matched.csv", pout, "--timing-bound", "0.000125"], check=True)
w2 = read(reduced / "distributed.csv", "root")
arrest = read(directory / "arrest.csv")
terminals = read(directory / "terminal.csv")
assert len(w2) == 400 and len(arrest) == len(terminals) == 800
for row in terminals:
    if float(row["t"]) == 0:
        assert row["zero_q"] == row["q"]
# Independently integrate the ODE with RK4 substeps, including the second
# stopped beat. Each substep uses interpolated inflow and constant outlet slopes.
pout = float(pout)
rt = sum(float(r["root_mid_p"])-pout for r in full)/sum(float(r["root_mid_q"]) for r in full)
loads = []
for side in ("left", "right"):
    rows = [r for r in terminals if r["id"] == side]
    rp, rd, c = (float(rows[0][k]) for k in ("rp", "rd", "c"))
    loads.append((c/(1/rp+1/rd), [float(r["q"]) for r in rows],
                  [float(r[k]) for k in ("zero_q", "zero_next_q") for r in rows]))
for stop in (False, True):
    x = float(full[0]["root_mid_p"])
    y = [float(r["history_pa" if stop else "reservoir_pa"]) for r in w2]
    if stop:
        y.extend(float(r["history_next_pa"]) for r in w2)
    qin = [0.]*800 if stop else [float(r["root_mid_q"]) for r in full]
    err = abs(y[0]-x)
    for i in range(1, len(y)):
        forcing = sum(load[0]*(load[1+stop][i]-load[1+stop][i-1])/.002 for load in loads)

        def rate(p, f):
            q = (1-f)*qin[i-1]+f*qin[i]
            return (q+forcing-(p-pout)/rt)/ct

        h = .002/4
        for j in range(4):
            a = h*rate(x, j/4)
            b = h*rate(x+a/2, (j+.5)/4)
            c = h*rate(x+b/2, (j+.5)/4)
            d = h*rate(x+c, (j+1)/4)
            x += (a+2*b+2*c+d)/6
        err = max(err, abs(y[i]-x))
    print(f"distributed stopped={stop} RK4_max_abs_pa={err:.8g}")
    assert err < 1e-6
    if stop:
        residual = max(abs(v-float(r["inlet_pa"])) for v, r in zip(y, arrest))
        print(f"reduced_history_vs_arrested_1D_max_abs_pa={residual:.8g}")
        assert math.isfinite(residual)
