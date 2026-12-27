"""Replay the frozen mean wall in forward and inverse calculations."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

periodic, infer = map(Path, sys.argv[1:3])
rho, speed, area, n = 1050., 5., 1.e-4, 128
z, rd, cap = rho*speed/area, 2e8, 8e-10
q0, ref, pout = 4e-5, 600., 1200.


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def close(a, b, tol=1e-10):
    assert math.isclose(float(a), b, abs_tol=1e-18, rel_tol=tol), (a, b)


def run(*args, error=None):
    result = subprocess.run([*args, "--rho", str(rho), "--bins", "1"], capture_output=True, text=True)
    if error:
        assert result.returncode and error in result.stderr, result
    else:
        assert not result.returncode, result.stderr


with tempfile.TemporaryDirectory() as tmp:
    d = Path(tmp)
    graph, loads, inflow = d/"geometry", d/"rcr", d/"inflow"
    graph.write_text("id,from,to,length_m,area_m2,c_m_s,c_source,r_from,r_to\n"
                     "A,root,b,.3,.0001,5,original,0,0\n")
    loads.write_text(f"id,r_pa_s_m3,c_m3_pa\nA,{z+rd},{cap}\n")
    inflow.write_text("t,q_m3_s\n"+"".join(f"{i/n},{q0*(1-math.cos(2*math.pi*i/n))}\n" for i in range(n)))
    fixed = ["--pout", str(pout)]
    wall = ["--mean-wall", str(ref), *fixed]
    base = ["--resistance", "total"]
    dest = d/"solve"
    run(periodic, graph, loads, inflow, dest, *base, *wall, "--area", "--match-ac",
        "--cycles", "18", "--substeps", "32")
    x, = rows(dest/"equilibrium.csv")
    ratio = 1+(pout+q0*(z+rd)-ref)/(2*rho*speed**2)
    assert x["method"] == "equilibrated" and x["updates"] == "1"
    close(x["radius_ratio"], ratio)
    op, = rows(dest/"operating.csv")
    close(op["area_m2"], area*ratio**2)
    close(op["c_m_s"], speed*math.sqrt(ratio))
    r, = rows(dest/"baseline.csv")
    close(r["rp_pa_s_m3"], z)
    close(r["rd_pa_s_m3"], rd)
    for name in ("full", "matched", "matched_ac"):
        wave = rows(dest/(name+".csv"))
        close(math.fsum(float(a["mA_mid_area"]) for a in wave)/n, area*ratio**2)
    for row, driven in zip(rows(dest/"full.csv"), rows(dest/"driven.csv")):
        for key, scale in (("root_mid_p", z*q0), ("mA_mid_q", q0)):
            assert abs(float(row[key])-float(driven[key])) < .001*scale
    replay = d/"replay"
    explicit = ["--resistance", "explicit"]
    run(periodic, dest/"operating-tree.csv", dest/"baseline.csv", inflow, replay, *explicit, *fixed,
        "--area", "--match-ac")
    for name in ("full", "matched", "matched_ac", "harmonics", "propagation"):
        assert (replay/(name+".csv")).read_bytes() == (dest/(name+".csv")).read_bytes()

    # Same transmural pressure with another common pressure datum.
    pure = d/"pure"
    pure.write_text(f"id,r_pa_s_m3\nA,{z+rd}\n")
    damped = ["--resistance", "pure", "--mu", ".004", "--profile", "womersley", "--wall-time", ".002"]
    run(periodic, graph, pure, inflow, d/"a", *damped, *wall)
    run(periodic, graph, pure, inflow, d/"b", *damped, "--pout", "2200", "--mean-wall", "1600")
    run(periodic, d/"a"/"operating-tree.csv", d/"a"/"baseline.csv", inflow, d/"c", *damped, *fixed)
    assert (d/"a"/"harmonics.csv").read_bytes() == (d/"c"/"harmonics.csv").read_bytes()
    for key in ("area_m2", "c_m_s"):
        close(rows(d/"a"/"operating.csv")[0][key], float(rows(d/"b"/"operating.csv")[0][key]))
    run(periodic, graph, pure, inflow, d/"once", *damped, "--wall-reference", str(ref), *fixed)
    assert float(rows(d/"once"/"equilibrium.csv")[0]["max_relative_residual"]) > 1e-7
    assert float(rows(d/"a"/"equilibrium.csv")[0]["max_relative_residual"]) <= 1e-11
    for flags, msg in [(["--mean-wall", "1e6"], "radius"), ([*wall, "--wall-reference", "0"], "only one")]:
        run(periodic, graph, loads, inflow, d/"rejected", *base, *flags, error=msg)
        assert not (d/"rejected").exists()

    # Change an outlet at the SAME operating geometry, as assumed by the inverse model.
    alternate, sensors, fit = d/"alternate", d/"sensors", d/"fit"
    alternate.write_text(f"id,rp_pa_s_m3,rd_pa_s_m3,c_m3_pa\nA,{z},{rd*1.25},{cap*.8}\n")
    sensors.write_text("channel,scale\nroot_mid_p,1\nmA_mid_q,1e-9\n")
    run(periodic, dest/"operating-tree.csv", alternate, inflow, d/"after", *explicit, *fixed)
    run(infer, graph, loads, dest/"full.csv", d/"after"/"full.csv", sensors, fit, *base, *wall)
    estimate, = rows(fit/"estimated.csv")
    close(estimate["rp_pa_s_m3"], z)
    close(estimate["rd_pa_s_m3"], rd*1.25, 1e-7)
    close(estimate["c_m3_pa"], cap*.8, 1e-7)
    run(infer, "--design", graph, loads, inflow, sensors, d/"design", "--budget", "1", *base, *wall)
    for folder in (d/"design", fit):
        close(rows(folder/"operating.csv")[0]["area_m2"], area*ratio**2)
