"""Harmonic transfer, transient convergence and RCR recovery in one tube."""
import cmath
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

periodic, track, infer = map(Path, sys.argv[1:4])
rho, mu, radius, length, speed, tau = 1050., .004, .0015, .15, 5., .002
area = math.pi*radius**2
rp, rd, cap = 5.5e8, 8e8, 1e-10
options = ["--mu", str(mu), "--rho", str(rho), "--wall-time", str(tau),
           "--resistance", "explicit", "--profile", "womersley"]


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def phasor(row, key):
    return complex(float(row[key+"_re"]), float(row[key+"_im"]))


def close(actual, expected, tolerance=1e-10):
    assert abs(actual/expected-1) < tolerance, (actual, expected)


def bessel_j(order, z):
    # Independent Taylor series for J0 and J1, used only for alpha < 6.
    term = total = (z/2)**order
    for k in range(1, 32):
        term *= -z*z/(4*k*(k+order))
        total += term
    return total


def transfer(h):
    s = 6j*math.pi*h
    z = 1j*radius*cmath.sqrt(s*rho/mu)
    f10 = 2*bessel_j(1, z)/(z*bessel_j(0, z))
    series = s*rho/area/(1-f10)
    shunt = s*area/(rho*speed**2*(1+s*tau))
    gamma = cmath.sqrt(series*shunt)
    zc = series/gamma
    load = rp+rd/(1+s*rd*cap)

    def state(x):
        ch, sh = cmath.cosh(gamma*x), cmath.sinh(gamma*x)
        return load*ch+sh*zc, ch+load*sh/zc

    p, q = state(length)
    pm, qm = state(length/2)
    return p/q, pm/q, qm/q, zc, gamma


def run(*args):
    subprocess.run([*args, *options], check=True, stdout=subprocess.DEVNULL)


def rel_error(x, ref):
    return math.sqrt(math.fsum((a-b)**2 for a, b in zip(x, ref))/math.fsum(b*b for b in ref))


with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    graph, loads, drive = root/"graph", root/"rcr", root/"inflow"
    graph.write_text("id,from,to,length_m,area_m2,c_m_s,c_source,r_from,r_to\n"
                     f"1,a,b,{length},{area},{speed},test,,\n")
    header = "id,rp_pa_s_m3,rd_pa_s_m3,c_m3_pa\n"
    loads.write_text(header+f"1,{rp},{rd},{cap}\n")
    errors = []
    for n in (128, 256, 512):
        with drive.open("w") as stream:
            print("t,q_m3_s", file=stream)
            for i in range(n):
                x = 2*math.pi*i/n
                print(i/(3*n), 5e-6*(1-.65*math.cos(x)-.35*math.cos(3*x)), sep=",", file=stream)
        freq, time = root/f"f{n}", root/f"t{n}"
        run(periodic, graph, loads, drive, freq, "--bins", "3", "--match-ac", "--area")
        assert rows(freq/"parameters.csv")[0]["profile"] == "womersley"
        fields = rows(freq/"harmonics.csv")
        modes = rows(freq/"propagation.csv")
        fixed, matched = (rows(freq/name) for name in ("matched.csv", "matched_ac.csv"))
        residual = rows(freq/"terminal_match.csv")
        for key in ("root_mid_p", "m1_mid_p", "m1_mid_q", "m1_mid_area"):
            close(math.fsum(float(x[key]) for x in matched), math.fsum(float(x[key]) for x in fixed))
        for row in residual:
            assert abs(phasor(row, "matched_ac_pb_end")) < 1e-11
        close(phasor(fields[0], "zin"), rp+rd+8*mu*length/(math.pi*radius**4))
        for h, amplitude in ((1, -.65), (3, -.35)):
            zin, pm, qm, zc, gamma = transfer(h)
            q = 5e-6*amplitude/2
            close(phasor(fields[2*h], "zin"), zin)
            close(phasor(fields[2*h+1], "p_mid"), pm*q)
            close(phasor(fields[2*h+1], "q_mid"), qm*q)
            close(phasor(modes[h-1], "zc"), zc)
            close(float(modes[h-1]["alpha_np_m"]), gamma.real)
            close(float(modes[h-1]["beta_rad_m"]), gamma.imag)
            # A single perfectly matched tube sees Zc and a pure downstream wave.
            def coefficient(key):
                return sum(float(r[key])*cmath.exp(-2j*math.pi*h*j/n)
                           for j, r in enumerate(matched))/n
            close(coefficient("root_mid_p"), q*zc)
            close(coefficient("m1_mid_q"), q*cmath.exp(-gamma*length/2))
            close(coefficient("m1_mid_p"), zc*coefficient("m1_mid_q"))
            z0 = rho*speed/area
            close(phasor(residual[h-1], "fixed_reflection"), (z0-zc)/(z0+zc))
            assert abs(phasor(residual[h-1], "fixed_pb_end")) > 1.
        run(track, graph, "1", "1", ".5", "3", time, "--loads", loads,
            "--inflow", drive, "--beats", "8")
        steady, transient = rows(freq/"full.csv"), rows(time/"response.csv")
        assert len(transient) == 8*n and len(steady) == n
        errors.append([rel_error([float(r[key]) for r in transient[-n:]],
                                 [float(r[site]) for r in steady])
                       for key, site in (("p_pa", "m1_mid_p"), ("q_m3_s", "m1_mid_q"))])
    print("BDF2 last beat vs harmonic solution (pressure, flow)", errors)
    for a, b, c in zip(*errors):
        assert c < .30*b < .09*a and c < .0002, errors

    changed, sensors, fit = root/"changed", root/"sensors", root/"fit"
    changed.write_text(header+f"1,{rp},{1.3*rd},{.75*cap}\n")
    sensors.write_text("channel,scale\nroot_mid_p,1\nm1_mid_q,1e-9\n")
    run(periodic, graph, changed, drive, root/"after", "--bins", "3")
    assert not (root/"after"/"matched_ac.csv").exists()
    run(infer, graph, loads, freq/"full.csv", root/"after"/"full.csv", sensors, fit, "--bins", "3")
    assert rows(fit/"status.csv")[0]["status"] == "resolved"
    result, = rows(fit/"estimated.csv")
    close(float(result["rd_pa_s_m3"]), 1.3*rd, 1e-7)
    close(float(result["c_m3_pa"]), .75*cap, 1e-7)
    close(phasor(rows(fit/"reflection.csv")[0], "zc"), transfer(1)[3])
    for folder in (freq, time, fit):
        assert "womersley" in (folder/"report.md").read_text()
