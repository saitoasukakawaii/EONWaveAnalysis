"""Independent Bessel waves, cycle selection and a periodic solver round trip."""
import cmath
import csv
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

wave, periodic = map(Path, sys.argv[1:])
rho, mu, c, radius, tau = 1050., .004, 5., .0015, .002
area = math.pi*radius**2
frequency, n = 3., 131
settings = ["--separate-ac", str(mu), "--profile", "womersley", "--rho", str(rho), "--bins", "8"]
fixed = rho*c/area


def read(path):
    with path.open() as stream:
        data = list(csv.DictReader(stream))
    assert all(None not in r and None not in r.values() for r in data)
    return data


def run(tree, path, dest, *args, success=True):
    result = subprocess.run([wave, tree, path, dest, *args], capture_output=True, text=True)
    if not success:
        assert result.returncode > 0 and not dest.exists(), (args, result.stderr)
        return
    if result.returncode:
        raise RuntimeError(result.stderr)
    return read(dest/"ac_modes.csv"), read(dest/"ac_waves.csv"), read(dest/"ac_sites.csv")


def bessel(order, z):
    term = total = (z/2)**order
    for k in range(1, 40):
        term *= -z*z/(4*k*(k+order))
        total += term
    return total


def match(h, wall):
    s = 2j*math.pi*frequency*h
    z = 1j*radius*cmath.sqrt(s*rho/mu)
    ratio = 2*bessel(1, z)/(z*bessel(0, z))
    return fixed*cmath.sqrt((1+s*wall)/(1-ratio))


def complex_at(row, key):
    return complex(float(row[key+"_re"]), float(row[key+"_im"]))


def near(x, y, floor=1.e-9):
    assert abs(x-y) < floor+1.e-10*abs(y), (x, y)


with TemporaryDirectory() as folder:
    root = Path(folder)
    tree, signal, overrides = (root/(k+".csv") for k in ("tree", "measured", "walls"))
    tree.write_text("id,parent,length_m,area_m2,c_m_s,c_source,load_pa_s_m3\n"
                    f"input,,0,{area},{c},test,\nprobe,input,.2,{area},{c},test,\n")
    overrides.write_text(f"id,wall_time_s\nprobe,{tau}\n")
    # First site has a pure incident wave. Second has known complex reflections.
    forward = {1: 530-71j, 3: 174+30j}
    reflected = {1: -15-41j, 3: 21-4j}
    with signal.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["cycle", "t", "input_mid_p", "input_mid_q", "probe_mid_p", "probe_mid_q"])
        for cycle in (4, 5):
            for j in range(n):
                row = [cycle, (cycle+j/n)/frequency]
                for key in ("input", "probe"):
                    p, q = 9310., 1.3e-6
                    for h, pf in forward.items():
                        z = match(h, tau if key=="probe" else 0.)
                        b = reflected[h] if key=="probe" else 0j
                        w = cmath.rect(2., 2*math.pi*h*j/n)
                        p += ((pf+b)*w).real
                        q += ((pf-b)*w/z).real
                    row += [p, q]
                writer.writerow(row)
    flags = [*settings, "--cycle", "5", "--site-walls", overrides, "--timing-bound", ".001"]
    modes, series, sites = run(tree, signal, root/"ok", *flags)
    assert [r["id"] for r in sites] == ["input", "probe"]
    assert len(modes) == 16 and len(series) == 2*n
    assert float(sites[0]["pb_rms_pa"]) < 1.e-10 and float(sites[0]["fixed_pb_rms_pa"]) > 30.
    for row in modes:
        h, key = int(row["h"]), row["id"]
        if h not in forward:
            assert not any(row[k] for k in ("reflection_abs", "min_reflection", "max_reflection"))
            continue
        z = match(h, tau if key=="probe" else 0.)
        b = reflected[h] if key=="probe" else 0j
        near(complex_at(row, "zc"), z)
        near(complex_at(row, "pf"), forward[h])
        near(complex_at(row, "pb"), b)
        near(complex_at(row, "qb"), -b/z, 1.e-17)
        near(complex_at(row, "qf"), forward[h]/z, 1.e-17)
        near(complex_at(row, "reflection"), b/forward[h], 1.e-12)
        assert float(row["min_reflection"]) <= float(row["reflection_abs"]) <= float(row["max_reflection"])
        if key=="input":
            near(float(row["max_reflection"]), math.tan(math.pi*h*frequency*.001), 1.e-12)
    for row in sites:
        assert abs(float(row["parseval_error_w"])) < 1.e-14
        assert abs(float(row["omitted_w"])) < 1.e-14
        near(sum(float(row[k+"_w"]) for k in ("forward","backward","interaction")), float(row["net_w"]), 1.e-14)
    assert abs(float(sites[1]["interaction_w"])) > 1.e-8
    near(float(series[0]["t"]), 5/frequency)
    smoothed, _, _ = run(tree, signal, root/"smooth", *flags, "--smooth")
    near(complex_at(smoothed[0],"pf"), forward[1]*math.cos(math.pi/n)**2)
    assert not (root/"smooth"/"ac_loads.csv").exists()
    overrides.write_text("id,wall_time_s\nunknown,.1\n")
    for options in (settings, flags, [*settings, "--cycle", "5", "--wall-time", "-1"],
                    ["--bins","0","--separate-ac","0","--cycle","4"],
                    ["--profile", "2"], ["--separate-ac","-1"],
                    ["--ac-load","input","0"], [*settings,"--cycle","5","--ac-load","unknown",".2"],
                    [*settings,"--cycle","5","--ac-load","probe","-.1"],
                    [*settings,"--cycle","5","--ac-load","probe","0","--ac-load","probe",".1"],
                    ["--separate-ac","0","--separate-ac","0","--cycle","5"]):
        run(tree, signal, root/"invalid", *options, success=False)

    # The observation step can also take the periodic solver's output at
    # the actual measurement station, with no reference to the terminal load.
    graph, loads, drive = (root/(k+".csv") for k in ("tube","loads","inlet"))
    graph.write_text("id,from,to,length_m,area_m2,c_m_s,c_source,r_from,r_to\n"
                     f"1,in,out,.15,{area},{c},test,0,0\n")
    loads.write_text(f"id,r_pa_s_m3\n1,{fixed}\n")
    drive.write_text("t,q_m3_s\n"+"".join(
        f"{j/(frequency*n)},{1.e-6+8.e-7*math.sin(2*math.pi*j/n)+2.e-7*math.cos(6*math.pi*j/n)}\n"
        for j in range(n)))
    out = root/"periodic"
    subprocess.run([periodic,graph,loads,drive,out,"--resistance","pure","--match-ac",
                    "--mu",str(mu),"--profile","womersley","--rho",str(rho),
                    "--wall-time",str(tau),"--bins","8"],check=True)
    for name in ("full","matched_ac"):
        result, _, values = run(out/"tree.csv", out/(name+".csv"), root/name,
                                *settings, "--wall-time",str(tau))
        if name=="matched_ac":
            assert all(float(r["pb_rms_pa"])<1.e-10 and float(r["fixed_pb_rms_pa"])>5. for r in values)
        else:
            for r, s in zip(result[8:], read(out/"propagation.csv")):
                for key in ("pf","pb"):
                    near(complex_at(r,key),complex_at(s,key+"_mid"))
            assert all(not r["min_reflection"] for r in result)
        assert all(not v["clock_gap_fraction"] and not v["min_pb_rms_pa"] for v in values)

    # An RCR termination must agree from inlet and midpoint and stay
    # complex. Its real reference coefficient differs from the wave ratio.
    rp, rd, cap = .65*fixed, 2.1*fixed, .03/fixed
    loads.write_text("id,rp_pa_s_m3,rd_pa_s_m3,c_m3_pa\n"+f"1,{rp},{rd},{cap}\n")
    out = root/"rcr"
    subprocess.run([periodic,graph,loads,drive,out,"--resistance","explicit","--mu",str(mu),"--profile","womersley",
                    "--rho",str(rho),"--wall-time",str(tau),"--bins","8"],check=True)
    run(out/"tree.csv",out/"full.csv",root/"recover",*settings,"--wall-time",str(tau),
        "--timing-bound",".001","--ac-load","root",".15","--ac-load","m1",".075")
    recovered = read(root/"recover"/"ac_loads.csv")
    assert len(recovered)==16 and {r["id"] for r in recovered}=={"root","m1"}
    for r in recovered:
        h = int(r["h"])
        if h not in forward:
            assert not any(r[k] for k in ("impedance_re","min_resistance","reflection_re","min_reflection"))
            continue
        zl = rp+rd/(1+2j*math.pi*h*frequency*rd*cap)
        zc = match(h,tau)
        reflection = (zl-zc)/(zl+zc)
        near(complex_at(r,"impedance"),zl)
        near(complex_at(r,"reflection"),reflection)
        near(complex_at(r,"reference_reflection"),(zl-fixed)/(zl+fixed))
        for k,v in (("resistance",zl.real),("reactance",zl.imag),("reflection",abs(reflection))):
            assert float(r["min_"+k])<v<float(r["max_"+k])
    print("Forward-only RMS with reference and actual Zc (Pa)",
          sites[0]["fixed_pb_rms_pa"],sites[0]["pb_rms_pa"])
