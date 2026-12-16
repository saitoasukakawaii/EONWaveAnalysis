"""Test finite-amplitude Riemann waves, signed intensities and legacy compatibility."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1])
rho, c0, a0, n = 1050., 5., 3e-4, 160


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def close(x, y, tol=1e-10):
    assert math.isclose(float(x), y, rel_tol=2e-10, abs_tol=tol), (x, y)


def run(name, *options, fail=None):
    out = base/name
    proc = subprocess.run([exe, tree, data, out, "--rho", str(rho), *options],
                          capture_output=True, text=True)
    if fail:
        assert proc.returncode != 0 and fail in proc.stderr and not out.exists(), proc
    else:
        assert proc.returncode == 0, proc.stderr
    return out


with tempfile.TemporaryDirectory() as tmp:
    base = Path(tmp)
    tree, data = base/"tree.csv", base/"signals.csv"
    tree.write_text("id,parent,length_m,area_m2,c_m_s,c_source,load_pa_s_m3\n"
                    f"a,,0,{a0},{c0},reference,\n")
    phase = [2*math.pi*i/n for i in range(n)]
    c = [c0+.4*math.sin(x) for x in phase]
    a = [a0*(v/c0)**4 for v in c]
    p = [12000+2*rho*(v*v-c0*c0) for v in c]

    def emit(u, pressures=p, areas=a):
        with data.open("w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["t", "a_mid_p", "a_mid_q", "a_mid_area"])
            w.writerows((3+i/n, pressures[i], u[i]*a[i], areas[i]) for i in range(n))

    for direction in [1, -1, 0]:
        u = [.15+direction*4*(v-c0) if direction else .5*math.cos(x) for v, x in zip(c, phase)]
        q = [x*y for x, y in zip(a, u)]
        emit(u)
        dest = run(str(direction), "--nonlinear", "--events", ".01")
        rows = read(dest/"nonlinear.csv")
        summary, = read(dest/"nonlinear_sites.csv")
        assert len(rows) == n
        close(summary["c_min_m_s"], 4.6)
        close(summary["c_max_m_s"], 5.4)
        close(summary["wall_max_abs_pa"], 0.)
        for i, r in enumerate(rows):
            close(r["phase_s"], i/n)
            close(r["c_m_s"], c[i])
            close(r["lambda_f_m_s"], u[i]+c[i])
            close(r["lambda_b_m_s"], u[i]-c[i])
            close(r["c_interval_m_s"], .5*(c[i]+c[i-1]))
            for key, unit, series, tol in [("p", "pa", p, 2e-9), ("u", "m_s", u, 1e-11),
                                            ("q", "m3_s", q, 1e-14)]:
                for d, delta in [("d", series[i]-series[i-1]), ("", series[i]-series[0])]:
                    f, b = (float(r[d+key+s+"_"+unit]) for s in "fb")
                    close(f+b, delta, tol)
                    if direction:
                        close(b if direction > 0 else f, 0., tol)
            di = (p[i]-p[i-1])*(u[i]-u[i-1])
            close(r["di_W_m2"], di)
            close(float(r["dif_W_m2"])+float(r["dib_W_m2"]), di)
        events = read(dest/"nonlinear_events.csv")
        if direction:
            expected = {"FCW", "FEW"} if direction > 0 else {"BCW", "BEW"}
            assert {e["type"] for e in events} == expected
            assert any(int(e["wraps"]) for e in events)
            close(summary["pf_cycle_pa"], 0., 1e-8)
            if direction > 0:
                assert float(summary["fixed_wi_ratio"]) > .0001
                assert float(summary["variable_wi_ratio"]) < 1e-24
            else:
                assert not summary["variable_wi_ratio"]
        else:
            # Independent discrete integral of rho*c*dU/2 around the loop.
            drift = .25*rho*math.fsum((c[i]+c[i-1])*(u[i]-u[i-1]) for i in range(n))
            assert abs(drift)>100
            close(summary["pf_cycle_pa"], drift)
            old = run("legacy", "--beat", "--events", ".01")
            assert not (old/"nonlinear.csv").exists()
            for file in ("pulse.csv", "waves.csv", "events.csv", "velocity_waves.csv", "local_speed.csv"):
                assert (old/file).read_bytes() == (dest/file).read_bytes()
            emit(u, [v+50000 for v in p])
            shifted, = read(run("shifted", "--nonlinear")/"nonlinear_sites.csv")
            close(shifted["variable_wi_ratio"], float(summary["variable_wi_ratio"]))
    emit([0.]*n, [1e4]*n, [a0]*n)
    flat, = read(run("flat", "--nonlinear")/"nonlinear_sites.csv")
    assert not flat["fixed_wi_ratio"] and not flat["variable_wi_ratio"] and not flat["wall_over_pp"]
    emit([0.]*n, [v+300*math.sin(x) for v, x in zip(p, phase)])
    mismatch = run("mismatch", "--nonlinear")
    bad, = read(mismatch/"nonlinear_sites.csv")
    close(bad["wall_max_abs_pa"], 300.)
    assert "| a * |" in (mismatch/"report.md").read_text(encoding="utf-8")
    smooth = read(run("smooth", "--smooth", "--nonlinear")/"nonlinear.csv")
    for i, row in enumerate(smooth):
        expected = (a[i-1]+2*a[i]+a[(i+1)%n])/4
        close(row["area_m2"], expected, 1e-16)
        close(row["c_m_s"], c0*(expected/a0)**.25)
    emit([5.5]*n)
    run("critical", "--nonlinear", fail="subcritical")
    emit([0.]*n, areas=[-a0]*n)
    run("negative", "--nonlinear", fail="nonpositive")
    data.write_text("t,a_mid_p,a_mid_q\n")
    run("missing", "--nonlinear", fail="a_mid_area")
