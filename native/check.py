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
                "--nonlinear", "--events", ".01",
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

# Compare against the nonlinear tube law at the mean area (Alastruey
# 2011, Eq. 2). This differs slightly from the zero-strain tree speed.
geometry = {r["id"]: r for r in read(directory / "tree.csv")}
speeds = read(out / "local_speed.csv")
elastic = read(out / "nonlinear_sites.csv")
assert [r["id"] for r in elastic] == ["root", "left", "right"]
assert all(float(r["wall_max_abs_pa"]) < 1e-6 and 0 < float(r["max_abs_u_over_c"]) < 1
           for r in elastic)
assert {"FCW", "FEW"} <= {r["type"] for r in read(out / "nonlinear_events.csv", "root")}
assert [r["id"] for r in speeds] == ["root", "left", "right"]
for r in speeds:
    site = r["id"]
    a0 = float(geometry[site]["area_m2"])
    c0 = float(geometry[site]["c_m_s"])
    a = [float(x[site+"_mid_area"]) for x in full]
    c = c0*(math.fsum(a)/(len(a)*a0))**.25
    r["c_mean_area_m_s"] = c
    for x, area in zip(full, a):
        p = float(pout)+2*1060*c0*c0*(math.sqrt(area/a0)-1)
        assert abs(p-float(x[site+"_mid_p"])) < 1e-6
    for method in ("pu", "sos", "lndu", "qa", "pu_lndu_mean", "d2p", "d2p_cycle"):
        assert 0 < float(r["c_"+method+"_m_s"]) < math.inf
    assert abs(float(r["c_d2p_m_s"])-c) < .02
    assert abs(float(r["c_d2p_cycle_m_s"])-c) < .02
    first = round(float(r["early_start_s"])/.002)
    last = first + int(r["early_points"])
    intervals = [i % len(a) for i in range(first+1, last)]
    pressure = [float(x[site+"_mid_p"]) for x in full]
    velocity = [float(x[site+"_mid_q"])/area for x, area in zip(full, a)]
    def intensity(sign):
        return math.fsum((pressure[i]-pressure[i-1]+sign*1060*c0*(velocity[i]-velocity[i-1]))**2
                         for i in intervals)
    assert math.isclose(float(r["early_wi_ratio"]), intensity(-1)/intensity(1), rel_tol=1e-9)
    print(f"{site} c(mean A)={c:.6g} late D2P={float(r['c_d2p_m_s']):.6g} m/s")
with (directory / "native-speed.csv").open("w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=speeds[0].keys(), lineterminator="\n")
    writer.writeheader()
    writer.writerows(speeds)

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
