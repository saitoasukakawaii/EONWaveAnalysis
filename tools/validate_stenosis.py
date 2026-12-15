"""Test the local law on published flow, then solve independent closed loops."""
import cmath
import csv
import math
from pathlib import Path
import re
from statistics import fmean
import subprocess
import sys

lesion, heart, wave, replay, dest = map(Path, sys.argv[1:])
examples = Path(__file__).resolve().parents[1]/"examples"
tree = examples/"alastruey2009"
dest.mkdir(parents=True)
mmhg = 133.322387415


def check(ok, why):
    if not ok:
        raise ValueError(why)


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def save(path, table):
    with path.open("w", newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(table[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(table)


def run(*args):
    subprocess.run(list(map(str, args)), check=True)


def column(table, name):
    return [float(r[name]) for r in table]


def formula(q, length, fraction, area):
    # Independent dimensionless evaluation for both signs of Q.
    if not q:
        return 0.
    d = math.sqrt(4*area/math.pi)
    u = q/area
    re0 = 1060*abs(u)*d/.004
    kv = 32*length/d/(1-fraction)**2
    return 1060*u*abs(u)*(kv/re0+.76*(1/(1-fraction)-1)**2)


def compare(case):
    match = re.fullmatch(r"Stenosis_(\d+)%_Ls(\d+)(?:_Re\d+)?", case.name)
    fraction, length = int(match[1])/100, int(match[2])/1000
    area = math.pi*.003**2
    result = {"case": case.name}
    for label, src in [("3d", "with/reference.csv"), ("1d_unmodified", "without/model.csv")]:
        out = dest/case.name/label
        run(lesion, case/src, out, "--area", area, "--stenosis", length, fraction, .004, 1.52)
        data = rows(out/"stenosis.csv")
        check(len(data)==110, "unexpected sample count")
        predicted = column(data, "predicted_pa")
        if label=="3d":
            observed = column(data, "observed_pa")
            result["ref_3d_mmhg"] = fmean(observed)/mmhg
        for q, dp in zip(column(data, "q_m3_s"), predicted):
            check(abs(formula(q, length, fraction, area)-dp)<1e-8 and q*dp>=0, "loss formula")
        result[label+"_drive_mmhg"] = fmean(predicted)/mmhg
        result[label+"_rmse_mmhg"] = math.sqrt(fmean((a-b)**2 for a,b in zip(predicted, observed)))/mmhg
    return result


def closed(name, pct, stride=10):
    out = dest/name
    args = []
    if pct is not None:
        config = dest/(name+".csv")
        config.write_text("id,length_m,area_loss,mu_pa_s,kt\n5,0.048,"+str(pct/100)+",0.004,1.52\n")
        args = ["--stenoses",config]
    run(heart, tree/"arteries.csv", tree/"loads.csv", examples/"aramburu2024/heart.csv", out,
        "--resistance", "total", "--steps", 857*stride, "--beats", 20, "--stride", stride, *args)
    beats = rows(out/"beats.csv")
    check(float(beats[-1]["pao_change_mmhg"])<.001 and float(beats[-1]["qao_change_ml_s"])<.01,
          "cycle drift")
    err = max(map(abs, column(beats, "volume_error_ml")))
    check(err<1e-5, "storage imbalance")
    run(wave, out/"tree.csv", out/"signals.csv", out/"waves", "--rho", 1060,
        "--beat", "--events", .02, "--valve", 0)
    events = rows(out/"waves"/"events.csv")
    peak = min(float(r["peak_wi_W_m2_s2"]) for r in events if r["type"]=="BCW" and r["id"]=="m3")
    signal = column(rows(out/"signals.csv"), "m5_mid_q")
    flow = fmean(signal)*1e6
    fundamental = sum(q*cmath.exp(-2j*math.pi*i/len(signal)) for i,q in enumerate(signal))
    phase = math.degrees(cmath.phase(fundamental))
    result = dict(case=name, dt_us=1000/stride, m5_mean_ml_s=flow, m5_phase_deg=phase, m3_bcw_w_m2_s2=peak,
                  max_volume_error_ml=err, mean_drop_mmhg=0., energy_mj=0., reverse_ml=None,
                  min_r=0., max_r=0.)
    if pct is None:
        return result
    area = next(float(r["area_m2"]) for r in rows(tree/"arteries.csv") if r["id"]=="5")
    data = rows(out/"stenoses.csv")
    check(len(data)==857*stride, "missing steps")
    for r in data:
        q = float(r["q_m3_s"])
        dp = float(r["upstream_pa"])-float(r["downstream_pa"])
        check(abs(dp-formula(q,.048,pct/100,area))<1e-8, "characteristic mismatch")
        power = float(r["power_w"])
        check(power>=0 and abs(power-dp*q)<1e-12, "local power")
        check(0<float(r["isolated_r"])<1 and
              abs(float(r["isolated_r"])+float(r["isolated_t"])-1)<1e-14, "local scattering")
    check(abs(fmean(column(data,"q_m3_s"))*1e6-flow)<.001, "mean transport")
    result.update(mean_drop_mmhg=fmean(column(data,"drop_pa"))/mmhg,
                  energy_mj=857*fmean(column(data,"power_w")),
                  reverse_ml=857000*fmean(max(-q,0.) for q in column(data,"q_m3_s")),
                  min_r=min(column(data,"isolated_r")),max_r=max(column(data,"isolated_r")))
    return result


comparisons = [compare(p.parent) for p in sorted((replay/"cca").glob("Stenosis_*/with"))]
check(len(comparisons)==11, "expected eleven paired CCA cases")
save(dest/"stenosis-drive.csv", comparisons)
runs = [closed("inviscid", None)]+[closed("area"+str(p), p) for p in (0,50,75,80)]
check(all(a["m5_mean_ml_s"]>b["m5_mean_ml_s"] for a,b in zip(runs,runs[1:])), "mean flow order")
fine = closed("area75_fine",75,20)
for key in ("m5_mean_ml_s", "mean_drop_mmhg", "energy_mj"):
    check(abs(runs[3][key]/fine[key]-1)<.005, "refinement "+key)
phase_change = math.remainder(runs[3]["m5_phase_deg"]-fine["m5_phase_deg"],360)
check(abs(phase_change)<.5, "first harmonic phase drift")
save(dest/"stenosis-loop.csv", runs+[fine])
