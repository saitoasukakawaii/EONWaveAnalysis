"""Check periodic pressure/flow phasors with a direct single-tube ABCD solution."""
import cmath
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

solver, analysis = map(Path, sys.argv[1:3])
n, rho, speed, area, length = 128, 1050., 6., 2.e-4, .3
z = rho*speed/area
rd, compliance = 2*z, 1.e-9
omega = 2*math.pi
inertance, capacitance = rho/area, area/(rho*speed**2)
q0, q1 = 5e-5, -2.5e-5


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def close(a, b):
    assert abs(a-b) < 1e-16+1e-10*abs(b), (a, b)


def pair(row, key):
    return complex(float(row[key+"_re"]), float(row[key+"_im"]))


def run(name, *options, error=None):
    dest = d/name
    result = subprocess.run([solver, graph, loads, inflow, dest, "--rho", "1050",
                             "--pout", "1200", *options], text=True, capture_output=True)
    if error:
        assert result.returncode and error in result.stderr and not dest.exists(), result
    else:
        assert not result.returncode, result.stderr
    return dest


with tempfile.TemporaryDirectory() as tmp:
    d = Path(tmp)
    graph, loads, inflow = d/"geometry", d/"rcr", d/"inlet"
    graph.write_text("id,from,to,length_m,area_m2,c_m_s,c_source,r_from,r_to\n"
                     "1,a,b,.3,.0002,6,reference,0,0\n")
    loads.write_text(f"id,r_pa_s_m3,c_m3_pa\n1,{rd},{compliance}\n")
    inflow.write_text("t,q_m3_s\n"+"".join(
        f"{i/n},{q0*(1-math.cos(omega*i/n))}\n" for i in range(n)))
    args = ["--resistance", "distal", "--bins", "1"]
    for mu in (0, .004):
        case = run(f"loss{mu}", *args, "--mu", str(mu))
        resistance = 22*math.pi*mu/area**2
        target = z+rd/(1+1j*omega*compliance*rd)
        k = cmath.sqrt((resistance+1j*omega*inertance)*1j*omega*capacitance)
        zw = (resistance+1j*omega*inertance)/k

        def state(x):
            ch, sh = cmath.cosh(k*x), cmath.sinh(k*x)
            return ch*target+sh*zw, sh*target/zw+ch

        p0, current = state(length)
        outflow = q1/current
        dc, mid, ac, tube = rows(case/"harmonics.csv")
        close(pair(dc, "p_mid"), 1200+q0*(z+rd+resistance*length))
        close(pair(mid, "q_mid"), q0)
        close(pair(mid, "p_mid"), 1200+q0*(z+rd+resistance*length/2))
        close(pair(ac, "zin"), p0/current)
        close(pair(ac, "p_mid"), outflow*p0)
        close(pair(tube, "p_end"), outflow*target)
        close(pair(tube, "q_end"), outflow)
        close(pair(tube, "p_mid"), outflow*state(length/2)[0])
        close(pair(tube, "q_mid"), outflow*state(length/2)[1])
        if mu == 0:
            for i, r in enumerate(rows(case/"matched.csv")):
                delayed = q0*(1-math.cos(omega*(i/n-length/2/speed)))
                close(float(r["m1_mid_p"]), 1200+z*delayed)
                close(float(r["m1_mid_q"]), delayed)
    case = run("area", *args, "--area")
    assert "root_mid_area" not in rows(d/"loss0"/"full.csv")[0]
    for name in ["full", "matched"]:
        fields = rows(case/(name+".csv"))
        for site in ["root", "m1"]:
            avg = math.fsum(float(r[site+"_mid_p"]) for r in fields)/n
            for row in fields:
                close(float(row[site+"_mid_area"]), area+capacitance*(float(row[site+"_mid_p"])-avg))
        subprocess.run([analysis, case/"tree.csv", case/(name+".csv"), case/name,
                        "--beat", "--rho", "1050"], check=True)
        speeds = rows(case/name/"local_speed.csv")
        assert len(speeds) == 2
        for row in speeds:
            assert row["velocity_source"] == "Q/A(t)"
            close(float(row["c_declared_m_s"]), speed)
            close(float(row["d2p_cycle_r2"]), 1.)
            if name == "matched":
                close(float(row["c_qa_m_s"]), speed)
    # eon-periodic keeps the input time origin in both branches.
    inflow.write_text("t,q_m3_s\n"+"".join(
        f"{5.25+i/n},{q0*(1-math.cos(omega*i/n))}\n" for i in range(n)))
    dest = run("transient", *args, "--cycles", "5", "--substeps", "5")
    restored = run("restored", *args, "--cycles", "5", "--substeps", "5", "--drive-bins", "1")
    assert float(rows(restored/"drive.csv")[0]["q_drive_m3_s"]) == 0.
    for a, b in zip(rows(restored/"driven.csv"), rows(dest/"driven.csv")):
        close(float(a["m1_mid_p"]), float(b["m1_mid_p"]))
    run("lost-rest", *args, "--cycles", "1", "--drive-bins", "0", error="zero initial flow")
    assert len(rows(dest/"arrest.csv")) == 2*n
    for r in rows(dest/"arrest.csv"):
        assert float(r["root_mid_q"]) == 0
    for r, s in zip(rows(dest/"driven.csv"), rows(dest/"full.csv")):
        assert abs(float(r["m1_mid_p"])-float(s["m1_mid_p"])) < 2.
    ct = rows(dest/"parameters.csv")[0]["ct"]
    audit = [analysis, dest/"tree.csv", dest/"driven.csv", dest/"combined",
             "--rho", "1050", "--distributed", dest/"terminal.csv", ct, "1200", "--arrest"]
    subprocess.run([*audit, dest/"arrest.csv"], check=True)
    reference = rows(dest/"combined"/"history_check.csv")
    assert len(reference) == 2*n
    for i, (r, a) in enumerate(zip(reference, rows(dest/"arrest.csv"))):
        close(float(r["t"]), i/n)
        close(float(r["arrest_pa"]), float(a["root_mid_p"]))
    for index, value, message in [(0, "0", "time mismatch"), (1, "0", "initial states"),
                                  (2, "0.0001", "zero inflow"), (3, "nan", "invalid number"),
                                  (4, "m2_mid_q", "invalid arrest header")]:
        with (dest/"arrest.csv").open() as file:
            data = list(csv.reader(file))
        data[0 if index == 4 else 1][index] = value
        with (d/"bad.csv").open("w", newline="") as file:
            csv.writer(file).writerows(data)
        invalid = audit.copy()
        invalid[3] = d/"invalid"
        proc = subprocess.run([*invalid, d/"bad.csv"], text=True, capture_output=True)
        assert proc.returncode and message in proc.stderr and not invalid[3].exists(), proc
    assert len(rows(dest/"combined"/"history.csv")) == 2*n
    for row in rows(dest/"combined"/"local_speed.csv"):
        assert row["velocity_source"] == "Q/Aref"
        assert not any(row[key] for key in ("c_lndu_m_s", "c_qa_m_s", "c_d2p_m_s", "c_d2p_cycle_m_s"))
    run("sampling", *args, "--cycles", "1", "--substeps", "0", error="substeps")
    run("viscous", *args, "--mu", ".004", "--cycles", "1", error="zero viscosity")
    run("wall", *args, "--wall-time", ".0025", "--cycles", "1", error="elastic walls")
    run("nyquist", *args, "--bins", "64", error="harmonics")
    run("mode", error="resistance")
    run("backwards", *args, "--mu", "-.004", error="invalid periodic")
    loads.write_text("id,r_pa_s_m3,c_m3_pa\n1,1e6,1e-9\n")
    run("negative", "--bins", "1", "--resistance", "total", error="RCR")
    inflow.write_text("t,q_m3_s\n"+"".join(
        f"{i/n},{.003*math.cos(omega*i/n)}\n" for i in range(n)))
    run("collapse", *args, "--area", error="invalid area")
