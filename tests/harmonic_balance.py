"""Exercise nonlinear periodic CSVs, a failed alias check and grid promotion."""
import cmath
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
area, speed = math.pi*.003**2, math.sqrt(40000/1060)
period, n = .5, 127
phase = [math.tau*j/n for j in range(n)]
drive = [.6*area*(math.sin(t)+.5*math.sin(4*t)) for t in phase]
rp, rd, cap = 1.4e8, 3.5e8, 4.e-10


def rows(directory, name):
    with (directory/(name+".csv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def z(row, name):
    return complex(float(row[name+"_re"]), float(row[name+"_im"]))


def near(a, b, tol):
    assert abs(a-b) <= tol, (a, b, tol)


with tempfile.TemporaryDirectory() as tmp:
    d = Path(tmp)
    tree, loads, inlet = d/"tree.csv", d/"loads.csv", d/"inlet.csv"
    tree.write_text("id,from,to,length_m,area_m2,c_m_s,c_source,r_from,r_to\n"+"".join(
        f"t{i},{i},{i+1},.08,{area},{speed},test,,\n" for i in range(3)), encoding="utf-8")
    loads.write_text(f"id,rp_pa_s_m3,rd_pa_s_m3,c_m3_pa\nt2,{rp},{rd},{cap}\n", encoding="utf-8")
    inlet.write_text("t,q_m3_s\n"+"".join(
        f"{.125+j*period/n},{v}\n" for j, v in enumerate(drive)), encoding="utf-8")
    (d/"sites.csv").write_text("id\nt1\n", encoding="utf-8")
    (d/"obs.csv").write_text("id,t,p_pa,q_m3_s\n"+"".join(
        f"t2,{.125+j*period/n},,{q}\n" for j, q in enumerate(drive)), encoding="utf-8")

    def run(name, *args, balance=True, fail=""):
        out = d/name
        cmd = [exe, tree, loads, inlet, out, "--resistance", "explicit", "--profile", "2",
               "--mu", ".004", "--wall-time", ".005", "--drive-bins", "4", "--bins", "6"]
        if balance:
            cmd += ["--harmonic-balance"]
        p = subprocess.run([*cmd, *args], text=True, capture_output=True)
        if fail:
            assert p.returncode == 1 and fail in p.stderr and not out.exists(), p
            if fail in ("iteration limit", "doubled"):
                assert "largest defect" in p.stderr and "dominant h=" in p.stderr, p
        else:
            assert p.returncode == 0, p.stderr
        return out

    common = ("--area", "--ends", "--third-order")
    control = run("base", *common, balance=False)
    assert not list(control.glob("balance*"))
    options = (*common, "--balance-tol", "1e-12", "--observations", d/"obs.csv",
               "--fit-bins", "4", "--clock-bound", ".001")
    full = run("full", *options)
    report = (full/"report.md").read_text(encoding="utf-8")
    assert report.startswith("# Periodic arterial network") and "balance_trace.csv" in report
    assert "No acquisition timing bound" not in report and "+/- 0.001 s" in report
    filtered = run("selected", *options, "--sites", d/"sites.csv")
    probe = run("probe", *options, "--balance-tail")
    trial = run("trial", *options, "--sites", d/"sites.csv", "--balance-tail")
    assert not list(full.glob("balance_tail*"))
    for name in ("balance", "balance_ends", "balance_harmonics", "balance_budget", "balance_ports",
                 "balance_trace", "observation_scores"):
        assert rows(probe, name) == rows(full, name)
    indicators = rows(probe, "balance_tail")
    assert indicators == rows(trial, "balance_tail")
    assert float(indicators[0]["q_tail_rms_m3_s"]) == 0 and not indicators[0]["q_peak_h"]
    assert all(r["first_h"] == "7" and r["last_h"] == "12" for r in indicators)
    new = rows(probe, "balance_tail_harmonics")
    assert len(new) == 4*6
    assert rows(trial, "balance_tail_harmonics") == [r for r in new if r["id"] in ("root", "t1")]
    for record in indicators[1:]:
        amps = [abs(z(r, "q_mid")) for r in new if r["id"] == record["id"]]
        assert int(record["q_peak_h"]) == 7+amps.index(max(amps))
        near(math.sqrt(2.)*math.hypot(*amps), float(record["q_tail_rms_m3_s"]), 1.e-18)
    for name in ("full", "matched", "second_order", "third_order", "third_order_harmonics"):
        assert rows(control, name) == rows(full, name)
    for name in ("balance_ends", "balance_harmonics"):
        assert rows(filtered, name) == [r for r in rows(full, name) if r["id"] in ("root", "t1")]
    for name in ("balance_budget", "balance_ports", "balance_trace", "observation_scores", "observation_clock"):
        assert rows(filtered, name) == rows(full, name)
    scores = rows(filtered, "observation_scores")
    assert [s["model"] for s in scores] == ["linear", "second", "third", "balance"]
    assert all(s["id"] == "t2" for s in scores)
    ranges = rows(filtered, "observation_clock")
    assert any(x["model"] == "balance" and x["reference"] == "third" for x in ranges)
    waves = rows(full, "balance")
    assert len(waves) == n
    measured = [r for r in rows(full, "observation_traces") if r["model"] == "balance"]
    assert len(measured) == n
    for r, obs, v in zip(waves, measured, drive):
        near(float(r["root_mid_q"]), v, 1.e-17)
        near(float(r["mt2_mid_q"]), float(obs["simulated"]), 1.e-17)
    trace = rows(full, "balance_trace")
    assert trace[-1]["stage"] == "verify" and trace[-1]["product_samples"] == "128"
    assert {r["product_samples"] for r in trace[:-1]} == {"32", "64"}
    assert any(float(r["doubled_residual"] or 0) > 1.e-12 for r in trace)
    assert trace[-1]["relative_residual"] == trace[-2]["doubled_residual"]
    assert float(trace[-1]["relative_residual"]) <= 1.e-12
    for state in trace:
        assert state["peak_id"] in ("t0", "t1", "t2") and state["peak_field"] in ("q", "d")
        assert 0 <= float(state["peak_x_m"]) <= .08+1.e-15 and 0 <= int(state["dominant_h"]) <= 6
        assert 1/7-1.e-15 <= float(state["energy_fraction"]) <= 1.
    assert 0.9 < float(trace[-1]["min_radius_ratio"]) < 1.
    assert .1 < float(trace[-1]["max_speed_ratio"]) < .2
    budget = rows(full, "balance_budget")
    assert [b["id"] for b in budget] == ["t0", "t1", "t2"]
    lower = min(float(b["radius_lower"]) for b in budget)
    upper = max(float(b["speed_upper"]) for b in budget)
    assert 0 < lower <= float(trace[-1]["min_radius_ratio"])+1.e-14
    assert float(trace[-1]["max_speed_ratio"])-1.e-14 <= upper < 1
    ports = rows(full, "balance_ends")
    for b in budget:
        ends = [r for r in ports if r["id"] == b["id"]]
        assert len(ends) == n
        def power(r, where):
            return float(r[f"q_{where}_m3_s"])*float(r[f"total_{where}_pa"])
        port_drop = math.fsum(power(r, "start")-power(r, "end") for r in ends)/n
        near(port_drop, float(b["port_drop_w"]), 5.e-14)
        assert float(b["drag_w"]) > 0 and float(b["wall_w"]) > 0
        assert float(b["mass_rms_m3_s"]) < 1.e-16 and float(b["momentum_rms_pa"]) < 1.e-7
        near(port_drop, sum(float(b[k]) for k in ("drag_w", "wall_w", "projection_w")), 5.e-14)
        assert abs(float(b["residual_w"])) < 5.e-14
    assert abs(sum(float(b["projection_w"]) for b in budget)) > 1.e-7
    source, outlet = rows(full, "balance_ports")
    assert (source["id"], source["kind"], outlet["id"], outlet["kind"]) == ("root", "inlet", "t2", "rcr")
    assert not source["load_rms_pa"] and not source["series_w"]
    near(float(source["total_w"])-float(outlet["total_w"]),
         math.fsum(float(b["port_drop_w"]) for b in budget), 5.e-14)
    # Compute resistor losses and stored energy independently from the
    # end waveforms. No time derivatives or RCR phasors enter this test.
    leaf = [r for r in ports if r["id"] == "t2"]
    q = [float(r["q_end_m3_s"]) for r in leaf]
    pc = [float(r["p_end_pa"])-rp*v for r, v in zip(leaf, q)]
    near(float(outlet["series_w"]), rp*math.fsum(v*v for v in q)/n, 5.e-14)
    near(float(outlet["distal_w"]), math.fsum(v*v for v in pc)/rd/n, 5.e-14)
    near(float(outlet["stored_j"]), .5*cap*math.fsum(v*v for v in pc)/n, 5.e-14)
    near(float(outlet["kinetic_w"]), math.fsum(v*(float(r["total_end_pa"])-float(r["p_end_pa"]))
         for v, r in zip(q, leaf))/n, 5.e-14)
    near(float(outlet["load_rms_pa"]), 0., 1.e-8)
    near(float(outlet["load_residual_w"]), 0., 1.e-13)
    fine = run("fine", "--balance-tol", "1e-12", "--balance-doublings", "0",
               "--balance-refine", "2", "--balance-oversample", "2", "--balance-history", "0")
    assert not (fine/"balance_ends.csv").exists()
    assert int(rows(fine, "balance_trace")[-1]["panels"]) == 2*int(trace[-1]["panels"])
    modes = rows(full, "balance_harmonics")
    assert len(modes) == 4*7
    for a, b in zip(modes, rows(fine, "balance_harmonics")):
        for field, scale in (("p_mid", 40000), ("q_mid", area*speed), ("area_mid", area)):
            near(z(a, field), z(b, field), 1e-10*scale)
        if a["id"] == "t2":
            impedance = rp+rd/(1+1j*math.tau*float(a["hz"])*rd*cap)
            near(z(a, "p_end"), impedance*z(a, "q_end"), 1e-9)
        if a["id"] == "t1":
            s = sum(float(x["mt1_mid_p"])*cmath.exp(-1j*round(float(a["hz"])*period)*t)
                    for x, t in zip(waves, phase))/n
            near(z(a, "p_mid"), s, 1e-8)
    run("alias", "--balance-tol", "1e-12", "--balance-doublings", "0", fail="doubled")
    run("iterations", "--balance-iterations", "1", fail="iteration limit")
    run("shift", "--balance-shift", "-.03", fail="settings")
    run("huge", "--balance-oversample", "4294967295", fail="workspace")
    run("budget", "--balance-memory-mib", "1", "--balance-refine", "100", fail="workspace")
    run("tolerance", "--balance-tol", "0", fail="settings")
    run("orphan", "--balance-history", "3", balance=False, fail="require")
    run("orphan-tail", "--balance-tail", balance=False, fail="require")
    run("duplicate-tail", "--balance-tail", "--balance-tail", fail="duplicate")
    run("twice", "--balance-history", "1", "--balance-history", "1", fail="duplicate")
    run("unsupported", "--profile", "womersley", fail="fixed-profile")

    script = Path(__file__).resolve().parents[1]/"tools"/"balance_sweep.py"
    def sweep(name, *bands, extra=(), check=True, source=inlet, driven=4):
        dest = d/name
        args = [sys.executable, script, exe, tree, loads, source, dest, "--drive-bins", str(driven),
                "--bands", *map(str, bands), "--", "--resistance", "explicit", "--mu", ".004",
                "--profile", "2", "--wall-time", ".005", "--area", "--sites", d/"sites.csv", *extra]
        status = subprocess.run(args, text=True, capture_output=True)
        if check:
            assert status.returncode == 0, status.stderr
        else:
            assert status.returncode != 0 and not dest.exists()
        return dest

    study = sweep("sweep", 4, 6, 12, 24)
    assert [r["harmonics"] for r in rows(study, "balance-sweep")] == ["4", "6", "12", "24"]
    changes = rows(study, "balance-changes")
    assert len(changes) == 5*2*3
    for step in changes:
        lo, hi = step["low_h"], step["high_h"]
        column = ("root" if step["id"] == "root" else "mt1")+"_mid_"+step["field"]
        a, b = ([float(r[column]) for r in rows(study/("h"+h), "balance")] for h in (lo, hi))
        diff = [v-u for u, v in zip(a, b)]
        scale = max(map(abs, b))
        near(math.fsum(diff)/n, float(step["dc_change"]), 1.e-12*scale)
        near(math.hypot(*diff)/math.sqrt(n), float(step["total_change_rms"]), 1.e-12*scale)
        near(100*math.hypot(*diff)/math.hypot(*b), float(step["change_pct"]), 1.e-9)
        near(math.hypot(float(step["retained_change_rms"]), float(step["new_band_rms"])),
             float(step["total_change_rms"]), 1.e-12*scale)
    sweep("unsorted", 6, 4, check=False)
    sweep("short", 3, 8, check=False)
    sweep("overwrite", 4, 8, extra=("--bins", "32"), check=False)
    # Both input and response can be at rest. A nonzero constant flow
    # also has no resolvable AC denominator, even after an FFT round trip.
    for name, level in (("rest", 0.), ("steady", 1.e-6)):
        constant = d/(name+".csv")
        constant.write_text("t,q_m3_s\n"+"".join(f"{j/64},{level}\n" for j in range(64)), encoding="utf-8")
        result = sweep(name, 4, 8, source=constant, driven=0)
        for r in rows(result, "balance-changes"):
            assert not r["ac_change_pct"]
            if not level and r["field"] != "area":
                assert not r["change_pct"] and float(r["total_change_rms"]) == 0.
            else:
                assert abs(float(r["change_pct"])) < 1.e-9
