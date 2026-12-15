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
