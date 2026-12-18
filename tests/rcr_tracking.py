"""Analytic RCR transients, independent harmonic response and peripheral attribution."""
import cmath
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
example = Path(__file__).resolve().parents[1]/"examples"/"alastruey2009"
header = (example/"arteries.csv").read_text().splitlines()[0]+"\n"
explicit = "id,rp_pa_s_m3,rd_pa_s_m3,c_m3_pa\n"
compact = "id,r_pa_s_m3,c_m3_pa\n"
tube = "1,a,b,.05,.001,5,test,0,0\n"  # transit 10 ms, Zc = 5e6
z = 5e6


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def close(x, expected, tol=2e-12):
    assert math.isclose(float(x), expected, abs_tol=tol, rel_tol=tol), (x, expected)


def run(name, edges, loads, signal, *args, mode="explicit", probe="1", fraction="0", flow=False,
        step=.001, error=None):
    graph, params, drive, dest = work/"g.csv", work/"r.csv", work/"d.csv", work/name
    graph.write_text(header+edges)
    params.write_text(loads)
    drive.write_text(("t,q_m3_s\n" if flow else "t,pf_pa\n")+
                     "".join(f"{step*i},{x}\n" for i,x in enumerate(signal)))
    result = subprocess.run([exe, graph, "1", probe, fraction, str(step*(len(signal)-1)), dest,
                             "--rho", "1000", "--rcr", params, "--resistance", mode,
                             "--inflow" if flow else "--drive", drive, *args],
                            capture_output=True, text=True)
    if error:
        assert result.returncode and error in result.stderr and not dest.exists(), result
    else:
        assert not result.returncode, result.stderr
    return dest


with tempfile.TemporaryDirectory() as tmp:
    work = Path(tmp)
    # Analytic 10-ms ramp followed by a hold, including a negative prompt return.
    signal = [min(i/10, 1.) for i in range(301)]
    for rp in (0., .5*z, z, 2*z):
        rd, c = 3*z, 2e-9
        out = run(f"r{rp}", tube, explicit+f"1,{rp},{rd},{c}\n", signal, "--reflections")
        gamma = (rp-z)/(rp+z)
        dc = (rp+rd-z)/(rp+rd+z)
        tau = (rp+z)*rd*c/(rp+z+rd)
        site, = read(out/"terminals.csv")
        close(site["gamma_high"], gamma)
        close(site["gamma_dc"], dc)
        close(site["tau_s"], tau)
        rows = read(out/"response.csv")
        comp = read(out/"components.csv")
        parts = read(out/"peripheral.csv")
        assert len(rows) == len(comp) == len(parts) == len(signal)
        for i, (r, a, p) in enumerate(zip(rows, comp, parts)):
            t = max(0., (i-20)*.001)
            ramp = min(t, .01)
            low = (ramp-tau*(-math.expm1(-ramp/tau))*math.exp(-(t-ramp)/tau))/.01
            back = gamma*ramp/.01+(dc-gamma)*low
            close(r["pf_pa"], signal[i])
            close(r["pb_pa"], back)
            close(r["q_m3_s"], (signal[i]-back)/z, 1e-17)
            close(a["pb_pa"], back)
            close(p["single_pb_pa"], back)
            close(p["repeated_pb_pa"], 0)

    # Matched proximal resistance. Equivalent flow and pressure drives with
    # unit inlet reflection. Gamma(s)^2 contribution starts at round trip 2.
    rp_matched = compact+"1,20000000,2e-9\n"
    active = run("flow", tube, rp_matched, [v/z for v in signal], "--reflections", mode="total", flow=True)
    pressure = run("pressure", tube.replace(",0,0", ",1,0"), compact+"1,15000000,2e-9\n",
                   signal, mode="distal")
    assert not (pressure/"components.csv").exists()
    parts = read(active/"peripheral.csv")
    for i,(v,row) in enumerate(zip(read(active/"response.csv"),read(pressure/"response.csv"))):
        close(v["q_m3_s"], signal[i]/z, 1e-17)
        close(v["pb_pa"], float(row["pb_pa"]))
        if i <= 40:
            close(parts[i]["repeated_pb_pa"], 0)
    assert float(parts[60]["repeated_pb_pa"]) > 0
    assert float(parts[-1]["single_pb_pa"]) < float(parts[-1]["peripheral_pb_pa"])

    # Integer delays, asymmetric Y and one reversed edge. The complex
    # reflection at the junction follows from the two input admittances.
    fork = ("1,a,j,.05,.001,5,test,0,\n2,j,l,.1,.0006,5,test,,0\n"
            "3,r,j,.15,.0004,5,test,0,\n")
    laws = explicit+"3,7e6,12e6,1e-9\n2,2e6,9e6,3e-9\n"
    freq = 10
    data = [math.sin(2*math.pi*freq*i*.001) for i in range(1001)]
    fork_out = run("fork", fork, laws, data, "--reflections", "--substeps", "4")
    omega = 2j*math.pi*freq
    admittance = 0j
    for weight, delay, rp, rd, c in [(.6, .02, 2e6, 9e6, 3e-9), (.4, .03, 7e6, 12e6, 1e-9)]:
        load = rp+rd/(1+omega*rd*c)
        g = (load-z/weight)/(load+z/weight)*cmath.exp(-2*omega*delay)
        admittance += weight*(1-g)/(1+g)
    expected = (1-admittance)/(1+admittance)*cmath.exp(-2*omega*.01)
    def phasor(out):
        rows = [r for r in read(out/"response.csv") if .8<=float(r["t"])<1.]
        def coefficient(key):
            return sum(float(r[key])*cmath.exp(-omega*float(r["t"])) for r in rows)
        return coefficient("pb_pa")/coefficient("pf_pa")
    # Substeps refine transport but cannot recover the sinusoid between
    # measured samples. Refine the input too, at fixed internal step.
    fine = run("fine", fork, laws, [math.sin(2*math.pi*freq*i/4000) for i in range(4001)],
               step=.00025)
    fine_error, coarse_error = abs(phasor(fine)-expected), abs(phasor(fork_out)-expected)
    assert fine_error < 2e-5 and fine_error < coarse_error < .0002
    # Earliest return via edge 2 at 60 ms. Edge 3 is reversed in the graph
    # and cannot contribute to this probe until 80 ms.
    by_id = {"2": [], "3": []}
    for r in read(fork_out/"components.csv"):
        assert r["node"] == {"2": "l", "3": "r"}[r["id"]]
        by_id[r["id"]].append(float(r["pb_pa"]))
    assert max(map(abs, by_id["2"][:61])) < 1e-13 and by_id["2"][61] < -.01
    assert max(map(abs, by_id["3"][:81])) < 1e-13 and by_id["3"][81] < -.001

    # In the vanishing-compliance limit the complete driven response
    # approaches the path enumerator with constant load (Rp+Rd = 3 Zc).
    source = tube.replace(",0,0", ",1,0")
    stiff = run("stiff", source, explicit+"1,5000000,10000000,1e-22\n", data[:121])
    (work/"g.csv").write_text(header+source.replace(",1,0\n", ",1,.5\n"))
    subprocess.run([exe, work/"g.csv", "1", "1", "0", ".12", work/"static",
                    "--rho", "1000", "--floor", "0", "--drive", work/"d.csv"], check=True)
    static = read(work/"static"/"response.csv")
    assert len(static) == 121
    for row, ref in zip(read(stiff/"response.csv"), static):
        for key in ("pf_pa", "pb_pa"):
            close(row[key], float(ref[key]), 1e-11)
    # Every signed sample must be recovered by adding sites and the conduit.
    for net in ("fork", "loop"):
        if net == "loop":
            loop = (example/"loop.csv").read_text().split("\n",1)[1].replace(",,0.5", ",,0")
            run(net, loop, compact+"4,1e9,2e-9\n7,1e9,1e-9\n8,1e9,3e-9\n",
                data, "--reflections", mode="distal", probe="5", fraction=".37")
        out = work/net
        parts = read(out/"peripheral.csv")
        groups = {}
        for r in read(out/"components.csv"):
            groups.setdefault(r["t"], []).append(r)
        assert len(groups) == len(parts) == len(data)
        assert max(abs(float(r["peripheral_pb_pa"])) for r in parts) > .001
        for r, full in zip(parts, read(out/"response.csv")):
            for col in ("pf_pa","pb_pa","p_pa","q_m3_s"):
                tol = 1e-17 if col == "q_m3_s" else 1e-12
                delta = float(r["peripheral_"+col])
                close(delta, sum(float(v[col]) for v in groups[r["t"]]), tol)
                close(delta, float(r["single_"+col])+float(r["repeated_"+col]), tol)
                close(full[col], delta+float(r["conduit_"+col]), tol)

    # A short line needs subcycling, and a long one must not return early.
    short = tube.replace(".05,", ".0025,")
    run("short", short, rp_matched, signal, mode="total", error="substep")
    good = run("good", short, rp_matched, signal, "--substeps","2", mode="total")
    assert float(read(good/"response.csv")[2]["pb_pa"]) > 0
    long = run("long", tube.replace(".05,", "20,"), rp_matched, signal, mode="total")
    assert all(float(r["pb_pa"])==0 for r in read(long/"response.csv"))
    run("bad", tube, compact+"1,1e6,2e-9\n", signal, mode="total", error="Rd")
    run("missing", fork, explicit+"2,0,1e7,1e-9\n", signal, error="missing")
    run("duplicate", tube, rp_matched+"1,2e7,1e-9\n", signal, mode="total", error="duplicate")
    run("internal", fork, laws+"1,0,1e7,1e-9\n", signal, error="per outlet")
    run("conflict", tube.replace(",0,0", ",0,.4"), rp_matched, signal, mode="total", error="coefficients")
    run("mode", tube, rp_matched, signal, mode="pure", error="resistance")
    run("paths", tube, rp_matched, signal, "--paths", mode="total", error="excludes")
