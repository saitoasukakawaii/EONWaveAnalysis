"""Closed-loop sensitivity and time refinement on the 55-segment tree."""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

solver, wave, dest = map(Path, sys.argv[1:4])
examples = Path(__file__).resolve().parents[1]/"examples"
tree = examples/"alastruey2009"
params = examples/"aramburu2024"/"heart.csv"
dest.mkdir(parents=True)
mmhg = 133.322387415


def rows(file):
    with file.open() as f:
        return list(csv.DictReader(f))


def check(test, message):
    if not test:
        raise ValueError(message)


def norm(x):
    return math.sqrt(math.fsum(v*v for v in x))


def series(r, key):
    return [float(s[key]) for s in r]


# Only Rd changes. Keep Z0, all wall properties, C and the initial state fixed.
vessels = {r["id"]:r for r in rows(tree/"arteries.csv")}
with (dest/"higher_rd.csv").open("w") as out:
    print("id,r_pa_s_m3,c_m3_pa",file=out)
    for r in rows(tree/"loads.csv"):
        s = vessels[r["id"]]
        z = 1060*float(s["c_m_s"])/float(s["area_m2"])
        print(r["id"],z+1.3*(float(r["r_pa_s_m3"])-z),r["c_m3_pa"],sep=",",file=out)
with (dest/"lower_emax.csv").open("w") as out:
    print("parameter,value",file=out)
    for r in rows(params):
        value = float(r["value"])
        if r["parameter"]=="ventricular_emax_mmhg_ml":
            value *= .75
        print(r["parameter"],value,sep=",",file=out)


def run(name, stride, loads=tree/"loads.csv", heart=params, analyze=True):
    folder = dest/name
    steps = 857*stride
    subprocess.run([solver,tree/"arteries.csv",loads,heart,folder,"--resistance","total",
                    "--steps",str(steps),"--beats","20","--stride",str(stride)],check=True)
    beats = rows(folder/"beats.csv")
    signals = rows(folder/"signals.csv")
    data = rows(folder/"heart.csv")
    check(len(data)==steps and len(beats)==20 and len(signals)==857,"record length")
    final = {k:float(v) for k,v in beats[-1].items()}
    check(final["pao_change_mmhg"]<.001 and final["qao_change_ml_s"]<.01,"not periodic")
    check(max(map(abs,series(beats,"volume_error_ml")))<1.e-5,"storage balance")
    check(max(abs(float(r["pao_pa"])-float(s["root_mid_p"])) for r,s in zip(data[::stride],signals))<1.e-8,
          "root timing or coupling")
    check(abs(final["aortic_work_j"]-final["forward_j"]-final["backward_j"])<1.e-11,"energy split")
    # Independently integrate the closed PV polygon on the final beat.
    p,v = series(data,"pv_pa"),series(data,"vv_m3")
    work = sum((p[i]+p[i-1])*(v[i-1]-v[i])/2 for i in range(steps))
    check(abs(final["ventricular_work_j"]-work)<.002,"PV work")
    for gate in ("xi_ao","xi_avv"):
        values = series(data,gate)
        check(0<=min(values)<.01 and .8<max(values)<=1,"valve movement")
    result = dict(dt_us=1000/stride,**final)
    if analyze:
        subprocess.run([wave,folder/"tree.csv",folder/"signals.csv",folder/"waves",
                        "--rho","1060","--valve","0","--beat","--events","0.02"],check=True)
        events = [r for r in rows(folder/"waves"/"events.csv") if r["id"]=="root"]
        for kind in ("FCW","BCW","FEW"):
            evt = max((r for r in events if r["type"]==kind),key=lambda r:abs(float(r["peak_wi_W_m2_s2"])))
            result[kind] = {k:float(evt[k]) for k in ("peak_s","peak_wi_W_m2_s2","integral_wi_W_m2_s")}
        check(result["FCW"]["peak_s"]<result["BCW"]["peak_s"],"wave arrival order")
    return result,signals


base, reference = run("baseline",10)
high, _ = run("higher_rd",10,loads=dest/"higher_rd.csv")
low, _ = run("lower_emax",10,heart=dest/"lower_emax.csv")
check(high["mean_pao_mmhg"]>base["mean_pao_mmhg"] and high["net_sv_ml"]<base["net_sv_ml"],
      "afterload feedback")
check(low["net_sv_ml"]<base["net_sv_ml"] and low["FCW"]["peak_wi_W_m2_s2"]<base["FCW"]["peak_wi_W_m2_s2"],
      "contractility feedback")
coarse, a = run("coarse",5,analyze=False)
fine, b = run("fine",20,analyze=False)
errors = {}
for key in ("root_mid_p","root_mid_q","m27_mid_p","m27_mid_q"):
    target = series(b,key)
    def error(source):
        return norm([x-y for x,y in zip(series(source,key),target)])/norm(target)
    errors[key] = {"200_us":error(a),"100_us":error(reference)}
    check(error(reference)<error(a) and error(reference)<.01,"time refinement "+key)
report = dict(model="Aramburu 2024 cardiac equations + 55 arteries + common venous reservoir",
              baseline=base,rd_x1_30=high,ventricular_emax_x0_75=low,
              relative_l2_vs_50_us=errors)
summary = json.dumps(report,indent=2,allow_nan=False)
(dest/"summary.json").write_text(summary+"\n")
print(summary)
