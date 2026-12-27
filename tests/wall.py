"""Check both wall commands against exact sinusoids and direct P/U/A DFTs."""
import cmath
import csv
import io
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

wave, batch = sys.argv[1:]
fixture = Path(__file__).resolve().parents[1]/"examples"/"pwdb"/"PUA.csv"


def near(v, expected, tol=2.e-10):
    assert math.isclose(float(v), float(expected), rel_tol=tol, abs_tol=tol), (v, expected)


def metric(path):
    with path.open() as f:
        row, = csv.DictReader(f)
        assert None not in row and None not in row.values()
        return row


def pwdb(text, *args, fail=False):
    run = subprocess.run([batch, *args], input=text, text=True, capture_output=True)
    if fail:
        assert run.returncode != 0 and "eon-pwdb:" in run.stderr
        return
    assert run.returncode == 0, run.stderr
    reader = csv.DictReader(io.StringIO(run.stdout))
    rows = list(reader)
    assert len(reader.fieldnames) == len(set(reader.fieldnames))
    assert all(None not in r and None not in r.values() for r in rows)
    return rows


def project(values, h):
    return sum((x-values[0])*cmath.exp(-2j*math.pi*h*i/len(values))
               for i, x in enumerate(values))/len(values)


def dft(p, area, a0, dt, bins, shift=0.):
    x = [math.sqrt(a) for a in area]
    xx = dx = k = rate = 0.
    for h in range(1, bins+1):
        w = 2*math.pi*h/(dt*len(p))
        u = project(x, h)
        y = project(p, h)*cmath.exp(1j*w*shift)
        z = y*u.conjugate()
        xx += abs(u)**2
        dx += abs(u*w)**2
        k += z.real
        rate += z.imag*w
    return k/xx, .5*a0*rate/dx


def apply(name, *args, fail=False):
    out = tmp/name
    proc = subprocess.run([wave, tree, signal, out, *args], capture_output=True, text=True)
    if fail:
        assert proc.returncode != 0 and not out.exists(), proc
    else:
        assert proc.returncode == 0, proc.stderr
        return out


def write(a0, speed, p, u, area, dt):
    tree.write_text("id,parent,length_m,area_m2,c_m_s,c_source,load_pa_s_m3\n"
                    f"root,,0,{a0},{speed},test,\n")
    with signal.open("w", newline="") as f:
        out = csv.writer(f)
        out.writerow(["t", "root_mid_p", "root_mid_q", "root_mid_area"])
        out.writerows([j*dt, y, v*a, a] for j, (y, v, a) in enumerate(zip(p, u, area)))


with TemporaryDirectory() as folder:
    tmp = Path(folder)
    tree, signal = tmp/"tree.csv", tmp/"signals.csv"
    a0, rho, c, tau, n, dt = .00015, 1045., 6., -.0023, 193, .005
    w = 2*math.pi/(dt*n)
    phase = [i*dt*w for i in range(n)]
    k = 2*rho*c*c/math.sqrt(a0)
    p = [12345+800*(math.sin(x)+w*tau*math.cos(x))+180*math.cos(27*x) for x in phase]
    u = [.3+.15*math.sin(x) for x in phase]
    area = [(math.sqrt(a0)+800*math.sin(x)/k)**2 for x in phase]
    write(a0, 4.1, p, u, area, dt)
    flags = ["--beat", "--nonlinear", "--wss", ".004", "--bins", "12",
             "--rho", str(rho), "--timing-bound", ".001", "--separate-ac", ".004"]
    first = apply("original", *flags)
    second = apply("wall", *flags, "--wall-fit")
    assert not (first/"wall_fit.csv").exists()
    for f in first.glob("*.csv"):
        assert (second/f.name).read_bytes() == f.read_bytes(), f
    r = metric(second/"wall_fit.csv")
    assert r["wall_status"] == "negative_loss" and r["loss_under_timing"] == "negative"
    near(r["c_declared_m_s"], 4.1)
    near(r["c_wall_m_s"], c)
    near(r["wall_time_s"], tau)
    near(r["pressure_at_reference_pa"], 12345.)
    assert r["reference_position"] == "inside"
    near(r["min_area_m2"], min(area), 1.e-15)
    near(r["max_area_m2"], max(area), 1.e-15)
    near(r["operating_area_m2"], a0)
    near(r["gamma_kg_s"], .5*k*tau*a0)
    near(r["relative_residual"], 0.)
    assert float(r["loop_work_n"]) < 0
    out = apply("smooth", "--wall-fit", "--bins", "32", "--smooth")
    def smooth(x):
        return [(x[i-1]+2*x[i]+x[(i+1) % n])/4 for i in range(n)]
    smoothed = metric(out/"wall_fit.csv")
    a, b = dft(smooth(p), smooth(area), a0, dt, 32)
    near(smoothed["stiffness_pa_m"], a)
    near(smoothed["gamma_kg_s"], b)
    assert not smoothed["min_gamma_kg_s"] and not smoothed["loss_under_timing"]
    assert float(smoothed["relative_residual"]) > .1
    apply("zero", "--wall-fit", "--bins", "0", fail=True)
    apply("dup", "--wall-fit", "--wall-fit", fail=True)
    signal.write_text("t,root_mid_p,root_mid_q\n0,12000,.001\n")
    apply("missing", "--wall-fit", fail=True)

    # All 13 sites, first and last simulated subject. Check both commands
    # on identical unfiltered records without importing third-party modules.
    data = fixture.read_text()
    rows = pwdb(data, "--pua", "--bins", "20", "--timing-bound", ".001")
    assert len(rows) == 26 and len({r["site"] for r in rows}) == 13
    for i, (r, line) in enumerate(zip(rows, list(csv.reader(io.StringIO(data)))[1:])):
        n = int(r["n"])
        values = list(map(float, line[6:6+3*n]))
        assert all(x == "NaN" for x in line[6+3*n:])
        p = [y*133.33 for y in values[::3]]
        u, area = values[1::3], values[2::3]
        a0, rho, c = map(float, line[3:6])
        assert (r["site"], r["subject"]) == tuple(line[:2])
        near(r["volume_m3"], math.fsum(v*a for v, a in zip(u, area))/500, 1.e-15)
        near(r["c_wall_m_s"], c, .002)
        for t, key in ((0., "gamma_kg_s"), (-.001, "gamma_lag_kg_s"), (.001, "gamma_lead_kg_s")):
            stiffness, gamma = dft(p, area, a0, .002, 20, t)
            near(r[key], gamma)
            if not t:
                near(r["stiffness_pa_m"], stiffness)
        if r["site"] in ("IliacBif", "AorticRoot"):
            assert r["loss_under_timing"] == "sign_change"
        if r["site"] == "Radial":
            assert r["loss_under_timing"] == "positive"
        if r["subject"] == "1":
            write(a0, c, p, u, area, .002)
            out = apply(f"pwdb{i}", "--wall-fit", "--bins", "20", "--rho", str(rho),
                        "--timing-bound", ".001")
            for table in ("wall_fit.csv", "local_speed.csv", "pulse.csv"):
                for key, v in metric(out/table).items():
                    if key in r and v != r[key]:
                        near(r[key], v)
    header, row, *_ = data.splitlines()
    short = header+"\n"+row+"\n"
    for flags in (["--pua", "--a3"], ["--pua", "--bins", "0"], ["--bins", "3"],
                  ["--pua", "--pua"], ["--pua", "--timing-bound", "-1"]):
        pwdb(short, *flags, fail=True)
    for invalid in (header, short+row, short.replace(",u1,", ",a1,"), row):
        pwdb(invalid, "--pua", fail=True)
    for j, v in ((0, "=X"), (1, "0"), (2, "2"), (3, "0"), (4, "NaN"), (5, "-1"),
                 (6, "NaN"), (7, ""), (8, "-1"), (6+3*412-1, "")):
        bad = row.split(",")
        bad[j] = v
        pwdb(header+"\n"+",".join(bad), "--pua", fail=True)
