"""Independent characteristic identities and a two-material ABCD cascade."""
import cmath
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

solver, wave = map(Path, sys.argv[1:3])


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def read(row, key):
    return complex(float(row[key+"_re"]), float(row[key+"_im"]))


def close(a, b):
    assert abs(a-b) < 1e-16+1e-10*abs(b), (a, b)


with tempfile.TemporaryDirectory() as tmp:
    d = Path(tmp)
    tree, inlet = d/"tree", d/"signals"
    tree.write_text("id,parent,length_m,area_m2,c_m_s,c_source,load_pa_s_m3\n"
                    "a,,0,0.0005,5,test,\n")
    z0 = 1e7
    pairs = [(3000, 2000), (2500, 2500), (1900, 3000), (1000, 0),
             (2000, -1e-4), (0, 0), (0, 3000), (3000, -2000)]
    inlet.write_text("t,a_mid_p,a_mid_q\n"+"".join(
        f"{j/100},{pf+pb+500},{(pf-pb)/z0}\n" for j,(pf,pb) in enumerate(pairs)))
    subprocess.run([wave, tree, inlet, d/"v", "--valve", "500", "--rho", "1000",
                    "--floor", "1e-6"], check=True)
    samples = rows(d/"v"/"valve.csv")
    assert len(samples) == len(pairs)
    for s, (pf, pb) in zip(samples, pairs):
        assert abs(float(s["pf_pa"])-pf) < 1e-10
        assert abs(float(s["pb_pa"])-pb) < 1e-10
        close(float(s["qf_m3_s"]), pf/z0)
        close(float(s["qb_m3_s"]), -pb/z0)
        if abs(pb) < .003:
            assert not s["rv"]
        else:
            close(float(s["rv"]), pf/pb)

    geometry, loads, walls = d/"geom", d/"load", d/"walls"
    geometry.write_text("id,from,to,length_m,area_m2,c_m_s,c_source,r_from,r_to\n"
                        "a,0,1,.12,.0002,6,source,,\nb,1,2,.2,.0001,8,source,,\n")
    loads.write_text("id,r_pa_s_m3\nb,130000000\n")
    walls.write_text("id,wall_time_s\nb,0.004\n")
    inlet.write_text("t,q_m3_s\n"+"".join(
        f"{i/128},{5e-5+3e-5*math.cos(2*math.pi*17*i/128)}\n" for i in range(128)))

    def run(name, *extra, error=None):
        folder = d/name
        result = subprocess.run([solver, geometry, loads, inlet, folder, "--rho", "1050",
                                 "--bins", "17", "--resistance", "pure", *extra],
                                capture_output=True, text=True)
        if error:
            assert result.returncode and error in result.stderr and not folder.exists(), result
        else:
            assert not result.returncode, result.stderr
        return folder

    for mu in [0., .0025]:
        dest = run("kv"+str(mu), "--area", "--mu", str(mu), "--wall-time", ".0025", "--walls", walls)
        f = rows(dest/"harmonics.csv")
        modes = rows(dest/"propagation.csv")
        assert len(modes) == 34
        w = 2*math.pi*17
        p, q, dc = 130e6, 1., 130e6
        reference = {}
        for name, length, area, speed, tau in [("b", .2, .0001, 8, .004), ("a", .12, .0002, 6, .0025)]:
            r = 22*math.pi*mu/area**2
            dc += length*r
            c = area/(1050*speed**2)
            series = r+1j*w*1050/area
            z = cmath.sqrt(series*(1+1j*w*tau)/(1j*w*c))
            k = series/z
            ch, sh = cmath.cosh(length*k/2), cmath.sinh(length*k/2)
            p, q = ch*p+z*sh*q, sh*p/z+ch*q
            reference[name] = (p, q, z, k, length, speed)
            p, q = ch*p+z*sh*q, sh*p/z+ch*q
        close(read(f[0], "zin"), dc)
        close(read(f[-3], "zin"), p/q)
        # Independent complex pressure phasors, including the first tube at the inlet.
        for i, row in enumerate(rows(dest/"full.csv")):
            for site, pressure, area, speed, tau in [
                ("root", p, .0002, 6, .0025), ("ma", reference["a"][0], .0002, 6, .0025),
                ("mb", reference["b"][0], .0001, 8, .004)
            ]:
                amplitude = pressure*3e-5/q*area/(1050*speed**2*(1+1j*w*tau))
                close(float(row[site+"_mid_area"]), area+(amplitude*cmath.exp(1j*w*i/128)).real)
        for field, mode in zip(f[-2:], modes[-2:]):
            pm, qm, z, k, length, speed = reference[field["id"]]
            close(read(field, "p_mid"), pm*1.5e-5/q)
            close(read(field, "q_mid"), qm*1.5e-5/q)
            close(read(mode, "zc"), z)
            close(float(mode["alpha_np_m"]), k.real)
            close(float(mode["beta_rad_m"]), k.imag)
            close(float(mode["gain"]), math.exp(-length*k.real))
            close(float(mode["phase_speed_m_s"]), w/k.imag)
            close(float(mode["phase_vs_elastic_rad"]), length*(w/speed-k.imag))
            close(read(mode, "pf_mid"), (pm+z*qm)*.75e-5/q)
            close(read(mode, "pb_mid"), (pm-z*qm)*.75e-5/q)
    assert (run("default")/"harmonics.csv").read_bytes() == (run("zero", "--wall-time", "0")/"harmonics.csv").read_bytes()
    run("negative", "--wall-time", "-.001", error="wall time")
    for i, data in enumerate(["root,0", "absent,0", "b,-1", "b,0\nb,1"]):
        walls.write_text("id,wall_time_s\n"+data+"\n")
        run("bad"+str(i), "--walls", walls, error="wall")
