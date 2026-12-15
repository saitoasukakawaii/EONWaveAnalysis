"""Frequency sweep of the 2011 silicone network. Synthetic drive, no fitted traces."""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

solver, dest = map(Path, sys.argv[1:3])
source = Path(__file__).resolve().parents[1]/"examples"/"alastruey2011"/"table2.csv"
rho, mu = 1050., .0025
dest.mkdir(parents=True)


def rows(file):
    with file.open() as f:
        yield from csv.DictReader(f)


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def phasor(r, key):
    return complex(float(r[key+"_re"]), float(r[key+"_im"]))


def norm(v):
    return math.sqrt(math.fsum(abs(x)**2 for x in v))


vessels = list(rows(source))
terminals = [v for v in vessels if v["r_gpa_s_m3"]]
check(len(vessels)==37 and len(terminals)==16, "unexpected network")
# Equal amplitudes permit direct comparison of transfer functions across bins.
with (dest/"inflow.csv").open("w") as f:
    print("t,q_m3_s", file=f)
    for j in range(128):
        x = sum(math.cos(2*math.pi*k*j/128) for k in range(1, 21))
        print(j/128, (50+x)*1e-6, sep=",", file=f)


def mesh(n):
    folder = dest/str(n)
    folder.mkdir()
    ends, midpoints = {"0":"in"}, {}
    with (folder/"graph.csv").open("w") as g, (folder/"walls.csv").open("w") as w, (folder/"r.csv").open("w") as r:
        print("id,from,to,length_m,area_m2,c_m_s,c_source,r_from,r_to", file=g)
        print("id,wall_time_s", file=w)
        print("id,r_pa_s_m3", file=r)
        for v in vessels:
            i, parent = v["id"], ends[v["parent"]]
            rin, rout = float(v["r_in_mm"])*.001, float(v["r_out_mm"])*.001
            count = n if rin!=rout else 1
            for j in range(count):
                name = f"{i}_{j+1}"
                fraction = (j+.5)/count
                radius = rin+fraction*(rout-rin)
                # Interpolate c0^2*r (constant in an ideal tube of uniform thickness).
                a = rin*float(v["c_in_m_s"])**2
                b = rout*float(v["c_out_m_s"])**2
                c2 = (a+fraction*(b-a))/radius
                area = math.pi*radius**2
                tau = float(v["gamma_pa_s_m"])/(rho*c2*math.sqrt(area))
                check(.0022<tau<.0028, "check Gamma, c and radius units for "+i)
                print(name, parent, name, .001*float(v["length_mm"])/count, area,
                      math.sqrt(c2), "Alastruey2011-Table2", "", "", sep=",", file=g)
                print(name, tau, sep=",", file=w)
                if j==count//2:
                    midpoints[name] = i
                parent = name
            ends[i] = parent
            if v["r_gpa_s_m3"]:
                print(parent, 1e9*float(v["r_gpa_s_m3"]), sep=",", file=r)
    return folder, midpoints, {ends[v["id"]]:1e9*float(v["r_gpa_s_m3"]) for v in terminals}


def solve(folder, midpoints, leaves, mode):
    out = folder/mode
    extra = ["--walls", folder/"walls.csv"] if mode=="voigt" else []
    subprocess.run([solver, folder/"graph.csv", folder/"r.csv", dest/"inflow.csv", out,
                    "--bins", "20", "--mu", str(mu), "--rho", str(rho),
                    "--resistance", "pure", *extra], check=True)
    z, gains, balance = [], {}, 0.
    children, parents = {}, {}
    for e in rows(folder/"graph.csv"):
        parents[e["id"]] = e["from"]
        children.setdefault(e["from"], []).append(e["id"])
    # Reconstruct proximal flow from midpoint waves, check every junction and
    # passive power balance in every cell, including abrupt material changes.
    waves = iter(rows(out/"propagation.csv"))
    length = {e["id"]:float(e["length_m"]) for e in rows(folder/"graph.csv")}
    data = iter(rows(out/"harmonics.csv"))
    for h in range(21):
        root = next(data)
        qin = phasor(root,"q_mid")
        check(root["id"]=="root" and abs(float(root["hz"])-h)<1e-10, "frequency grid")
        check(abs(qin-(50e-6 if not h else .5e-6))<1e-18, "drive amplitude")
        z.append(phasor(root,"zin"))
        pressures = {"in":phasor(root, "p_end")}
        distal, proximal = {"in":qin}, {}
        for name in length:
            s = next(data)
            check(s["id"]==name, "unexpected segment order")
            distal[name] = phasor(s,"q_end")
            pressure = pressures[name] = phasor(s,"p_end")
            if name in leaves:
                check(abs(pressure-leaves[name]*distal[name])<1e-9, "resistive outlet")
            if name in midpoints:
                gains.setdefault(midpoints[name], []).append(phasor(s,"q_mid")/qin)
            if not h:
                proximal[name] = distal[name]
                continue
            m = next(waves)
            check(m["id"]==name and abs(float(m["hz"])-h)<1e-10, "mode order")
            step = math.sqrt(float(m["gain"]))*complex(math.cos(float(m["phase_rad"])/2),
                                                       math.sin(float(m["phase_rad"])/2))
            f, b = phasor(m,"pf_mid")/step, phasor(m,"pb_mid")*step
            check(abs(f+b-pressures[parents[name]])<1e-9, "junction pressure")
            proximal[name] = (f-b)/phasor(m,"zc")
            dissipation = ((f+b)*proximal[name].conjugate()-pressure*distal[name].conjugate()).real
            check(dissipation>=-1e-14, "active tube "+name)
        for parent, edges in children.items():
            balance = max(balance, abs(distal[parent]-sum(proximal[i] for i in edges))/abs(qin))
        if not h:
            check(abs(sum(distal[i] for i in leaves)-qin)<1e-15, "mean volume balance")
    check(balance<1e-10, "junction flow balance")
    return z, gains, balance


coarse, _, _ = solve(*mesh(3), "voigt")
main = mesh(9)
ze, ge, be = solve(*main, "elastic")
zv, gv, bv = solve(*main, "voigt")
fine, _, _ = solve(*mesh(27), "voigt")


def delta(x):
    return norm([a-b for a,b in zip(x[1:],fine[1:])])/norm(fine[1:])


check(abs(ze[0]-zv[0])<1e-6, "wall viscosity must not change DC")
check(delta(zv)<delta(coarse) and delta(zv)<.01, "taper refinement")
with (dest/"sweep.csv").open("w") as f:
    print("id,hz,elastic_gain,voigt_gain,elastic_zin_abs,voigt_zin_abs", file=f)
    for i in ge:
        for h in range(1,21):
            print(i,h,abs(ge[i][h]),abs(gv[i][h]),abs(ze[h]),abs(zv[h]),sep=",",file=f)


def ratio(i, start, end):
    return norm(gv[i][start:end+1])/norm(ge[i][start:end+1])


attenuated = sum(ratio(i,5,20)<1 for i in ge)
check(attenuated>len(ge)//2, "expected aggregate high-frequency attenuation")
report = dict(input="synthetic 1-20 Hz, 1 mL/s per tone, 50 mL/s mean, 128 Hz sampling",
              model="2011 Table 2 linearized, pure resistance, 9 cells per taper",
              outlets=len(terminals), dc_z_pa_s_m3=zv[0].real,
              max_flow_residual_over_inflow=max(be,bv), reduced_5_20_hz_sites=attenuated,
              zin_relative_l2_vs_27_cells={"3":delta(coarse),"9":delta(zv)},
              voigt_over_elastic_midpoint_flow_l2={
                  i: {"1-4 Hz":ratio(i,1,4),"5-20 Hz":ratio(i,5,20)} for i in ("15","24","30","3")})
summary = json.dumps(report, indent=2, allow_nan=False)
print(summary)
(dest/"summary.json").write_text(summary+"\n")
