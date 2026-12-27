"""Known signed wall response, same-band comparison and original signal handling."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1])
radius, n = .004, 128
area = math.pi*radius**2
phase = [2*math.pi*i/n for i in range(n)]


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def close(actual, expected):
    assert math.isclose(float(actual), expected, abs_tol=1e-12, rel_tol=1e-11), (actual, expected)


def write(velocity, areas=None):
    with data.open("w") as stream:
        print("t,a_mid_p,a_mid_q"+(",a_mid_area" if areas else ""), file=stream)
        for i, u in enumerate(velocity):
            a = areas[i] if areas else area
            p = 1e4+2*1060*25*(math.sqrt(a/area)-1)
            print(3+i/n, p, a*u, *([a] if areas else []), sep=",", file=stream)


def run(name, *args, error=None):
    out = tmp/name
    proc = subprocess.run([exe, tree, data, out, *args], capture_output=True, text=True)
    if error:
        assert proc.returncode and error in proc.stderr and not out.exists(), proc
    else:
        assert not proc.returncode, proc.stderr
    return out


with tempfile.TemporaryDirectory() as work:
    tmp = Path(work)
    tree, data = tmp/"tree", tmp/"data"
    tree.write_text("id,parent,length_m,area_m2,c_m_s,c_source,load_pa_s_m3\n"
                    f"a,,0,{area},5,test,\n")
    args = ("--wss", ".004")
    write([0.]*n)
    assert not (run("plain", "--beat")/"shear.csv").exists()
    run("negative", "--wss", "-.01", error="viscosity")
    zero, = read(run("zero", *args)/"shear_sites.csv")
    assert not zero["osi"] and not zero["poiseuille_osi"] and not zero["u_relative_l2_error"]
    close(zero["tawss_pa"], 0.)
    write([-.2]*n)
    steady, = read(run("dc", *args, "--bins", "200")/"shear_sites.csv")
    assert steady["velocity_source"] == "Q/Aref" and int(steady["harmonics"]) == 63
    for prefix in ("", "poiseuille_"):
        close(steady[prefix+"osi"], 0.)
        close(steady[prefix+"mean_pa"], -.8)
        close(steady[prefix+"tawss_pa"], .8)

    # For a positive mean flow and small positive minimum, the wall stress
    # can still reverse. G from z*I1(z)/I2(z), z^2 = i*2*pi*rho*R^2/mu.
    g = complex(5.3952994793661055, 3.306461041116759)
    write([.22+.2*math.sin(x)+.01*math.cos(3*x) for x in phase])
    out = run("band", *args, "--bins", "1")
    table = read(out/"shear.csv")
    site, = read(out/"shear_sites.csv")
    assert len(table) == n and float(site["osi"]) > 0 and float(site["min_pa"]) < 0
    close(site["poiseuille_osi"], 0.)
    close(site["mean_pa"], .88)
    close(site["u_relative_l2_error"], .01/math.sqrt(2*.22**2+.2**2+.01**2))
    expected = []
    for i, (x, row) in enumerate(zip(phase, table)):
        u = .22+.2*math.sin(x)
        expected.append(.88+.2*(g.real*math.sin(x)+g.imag*math.cos(x)))
        close(row["phase_s"], i/n)
        close(row["u_band_m_s"], u)
        close(row["womersley_pa"], expected[-1])
        close(row["poiseuille_pa"], 4*u)
    tawss = math.fsum(map(abs, expected))/n
    close(site["tawss_pa"], tawss)
    close(site["osi"], .5*(1-.88/tawss))
    close(site["max_pa"], max(expected))

    # With area data, smooth U and A once and independently. The current
    # radius scales both estimates. The diffusion radius remains fixed.
    write([.2*math.sin(x) for x in phase], [area*(1+.12*math.cos(x)) for x in phase])
    out = run("variable", *args, "--smooth", "--nonlinear")
    baseline = run("elastic", "--smooth", "--nonlinear")
    for name in ("nonlinear.csv", "velocity_waves.csv", "waves.csv"):
        assert (out/name).read_bytes() == (baseline/name).read_bytes()
    gain = math.cos(math.pi/n)**2
    for x, row in zip(phase, read(out/"shear.csv")):
        scale = math.sqrt(1+.12*gain*math.cos(x))
        close(row["radius_m"], radius*scale)
        close(row["womersley_pa"], .2*gain*(g.real*math.sin(x)+g.imag*math.cos(x))/scale)
        close(row["poiseuille_pa"], .8*gain*math.sin(x)/scale)
