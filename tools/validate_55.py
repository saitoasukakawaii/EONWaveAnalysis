"""Reproduce the 2009 benchmark and record both interpretations of Table 2."""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

solver, wave, dest = map(Path, sys.argv[1:4])
source = Path(__file__).resolve().parents[1]/"examples"/"alastruey2009"
dest.mkdir(parents=True)
drive = dest/"inflow.csv"
with drive.open("wb") as f:
    subprocess.run([sys.executable, source/"inflow.py"], stdout=f, check=True)


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def values(table, key):
    return [float(r[key]) for r in table]


def norm(v):
    return math.sqrt(math.fsum(x*x for x in v))


def check(test, reason):
    if not test:
        raise ValueError(reason)


# Independent DC and volume ledger using only the two source tables.
vessels = {r["id"]: r for r in rows(source/"arteries.csv")}
loads = rows(source/"loads.csv")
check(len(vessels) == 55 and len(loads) == 28, "network size")
cc = sum(float(v["length_m"])*float(v["area_m2"])/(1050*float(v["c_m_s"])**2) for v in vessels.values())
rt = 1/sum(1/float(v["r_pa_s_m3"]) for v in loads)
cp = 0.
for load in loads:
    v = vessels[load["id"]]
    rp = 1050*float(v["c_m_s"])/float(v["area_m2"])
    cp += float(load["c_m3_pa"])*(1-rp/float(load["r_pa_s_m3"]))

report = {"input": "Fig. 1 analytic approximation, 1 s, 1000 Hz, 93 mL/s mean",
          "reference": {"mean_pa": 12500, "tau_s": 1.3},
          "harmonics": 120, "warmup_beats": 10, "substeps": 16}
for name, mode, mu in [("baseline", "total", 0), ("alternative", "distal", 0), ("viscous", "total", .004)]:
    case = dest/name
    options = ["--cycles", "10", "--substeps", "16"] if name=="baseline" else []
    subprocess.run([solver, source/"arteries.csv", source/"loads.csv", drive, case, "--bins", "120",
                    "--rho", "1050", "--resistance", mode, "--mu", str(mu), *options], check=True)
    params = rows(case/"parameters.csv")[0]
    full = rows(case/"full.csv")
    control = rows(case/"matched.csv")
    p, q = values(full, "m27_mid_p"), values(full, "m27_mid_q")
    pf, qf = values(control, "m27_mid_p"), values(control, "m27_mid_q")
    peak = lambda x: x.index(max(x))/len(x)
    result = report[name] = dict(mode=mode, viscosity=mu, tau_s=float(params["tau_s"]),
        mean_inlet_pa=float(params["mean_root_pa"]), mean_27_pa=math.fsum(p)/len(p),
        max_27_pa=max(p), min_27_pa=min(p), peak_p_s=peak(p), max_27_ml_s=max(q)*1e6,
        min_27_ml_s=min(q)*1e6, peak_q_s=peak(q), max_conduit_pa=max(pf),
        max_conduit_ml_s=max(qf)*1e6, min_peripheral_ml_s=min(x-y for x,y in zip(q,qf))*1e6)
    check(all(math.isfinite(v) for k,v in result.items() if k!="mode"), "nonfinite metric")
    end = rows(case/"harmonics.csv")
    distal_mean = sum(float(r["q_end_re"]) for r in end[:56] if r["id"] in {l["id"] for l in loads})
    check(abs(distal_mean-93e-6)<1e-15, "mean flow balance")
    if name!="baseline":
        continue
    check(abs(rt*93e-6-result["mean_inlet_pa"])<1e-7 and
          abs(rt*(cc+cp)-result["tau_s"])<1e-10, "independent DC or relaxation mismatch")
    check(abs(result["mean_27_pa"]/12500-1)<.02 and abs(result["tau_s"]/1.3-1)<.03,
          "outside approximate published pressure or relaxation interval")
    check(16500<max(p)<18000 and 265<max(q)*1e6<295 and -50<min(q)*1e6<-20, "Fig. 3 landmarks")
    driven = rows(case/"driven.csv")
    stations = ["root"]+["m"+i for i in vessels]
    check(len(full)==len(control)==len(driven)==1000, "cycle sample count")
    for var in ("p", "q"):
        errors = {}
        for station in stations:
            key = station+"_mid_"+var
            ref, series = values(full, key), values(driven, key)
            errors[station] = norm([x-y for x,y in zip(series,ref)])/norm(ref)
        worst = max(errors,key=errors.get)
        result[var+"_relative_l2"] = errors["m27"]
        result[var+"_worst_site"] = worst
        result[var+"_max_relative_l2"] = errors[worst]
        check(errors["m27"]<.002 and errors[worst]<.005, "time versus frequency response")
    beat_means = [float(r["mean_pa"]) for r in rows(case/"startup.csv") if r["id"]=="27"]
    check(len(beat_means)==10 and all(x<y for x,y in zip(beat_means,beat_means[1:])),
          "startup trend at segment 27")
    result["startup_27_mean_pa"] = beat_means
    subprocess.run([wave, case/"tree.csv", case/"full.csv", dest/"paired", "--rho", "1050",
                    "--matched", case/"matched.csv", "0", "--history", params["tau_s"], "0"], check=True)
    subprocess.run([wave, case/"tree.csv", case/"driven.csv", dest/"distributed", "--rho", "1050",
                    "--valve", "0", "--distributed", case/"terminal.csv", params["ct"], "0",
                    "--arrest", case/"arrest.csv"], check=True)
    valve = rows(dest/"distributed"/"valve.csv")
    rv = values(valve, "rv")
    root = next(iter(vessels.values()))
    z0 = 1050*float(root["c_m_s"])/float(root["area_m2"])
    check(len(rv)==len(driven), "valve output length")
    for r, a, b in zip(rv, driven, valve):
        # Reconstruct the incident flow via Eq. 27 and check the pressure boundary (29).
        p0, q0 = float(a["root_mid_p"]), float(a["root_mid_q"])
        pb = (p0-z0*q0)/2
        check(abs(r-(1+q0*z0/pb))<1e-12 and abs(r-(p0/pb-1))<1e-12, "valve ratio")
        check(abs(float(b["qf_m3_s"])+r*float(b["qb_m3_s"]))<1e-16, "Eq. 28")
        check((r>1 if q0>1e-15 else r<1 if q0< -1e-15 else abs(r-1)<1e-10), "flow sign")
    check(min(rv)<1<max(rv) and all(r==1 for r in rv[350:]), "Fig. 7 trend")
    result["root_valve"] = dict(reference_pa=0, minimum=min(rv), maximum=max(rv),
                                time_min_s=rv.index(min(rv))/1000, time_max_s=peak(rv))
    arrested = rows(case/"arrest.csv")
    with (dest/"distributed"/"distributed.csv").open() as file:
        w2 = [r for r in csv.DictReader(file) if r["id"] == "root"]
    history = values(w2, "history_pa")+values(w2, "history_next_pa")
    check(len(history)==len(arrested)==2000, "stopped beat length")
    audit = rows(dest/"distributed"/"history_check.csv")
    check(values(audit, "arrest_pa")==values(arrested, "root_mid_p") and
          values(audit, "w2_pa")==history, "inconsistent stop-flow audit")
    result["history_vs_arrest_max_pa"] = max(abs(x-y) for x,y in zip(history,values(arrested,"root_mid_p")))
    result["arrest_end_pa"] = float(arrested[-1]["root_mid_p"])
    check(1500<result["arrest_end_pa"]<2000 and result["history_vs_arrest_max_pa"]<150,
          "decay comparison")
summary = json.dumps(report, indent=2, allow_nan=False)
print(summary)
(dest/"summary.json").write_text(summary+"\n")
