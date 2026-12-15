"""Replay Jin & Alastruey's time-matched 1D, 3D and in-vitro signals."""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

import openpyxl
from jin_data import ARTICLES, fetch

exe, source, dest = map(Path,sys.argv[1:4])
dest.mkdir(parents=True)
mmhg = 133.322387415
columns = ["prox_p","mid_p","dist_p","prox_q","mid_q","dist_q"]
results = []
excluded = []
# Fixed port assumptions for the flux term only. The split uses Table 2 R1.
radius = {"cca":.003,"aaa":.012}
r1 = {"cca":1.8658,"aaa":.0881}


def require(ok, why):
    if not ok:
        raise ValueError(why)


def vector(rows, time, indices):
    series = {}
    for row in rows:
        if row[time] is None:
            require(all(row[i] is None for i in indices),"unpaired signal")
            continue
        ms = round(row[time]*1000)
        require(abs(row[time]*1000-ms)<1e-6 and ms not in series,"invalid time")
        series[ms] = [row[j]*(mmhg if k<3 else 1.e-6) for k,j in enumerate(indices)]
    return series


def write(path, series, times):
    with path.open("w",newline="") as file:
        w = csv.writer(file)
        w.writerow(["t"]+columns[:len(series[times[0]])])
        for ms in times:
            w.writerow([ms*.001]+series[ms])


def read(path):
    with path.open() as file:
        return list(csv.DictReader(file))


def trial(group, sheet, variant, ref, model):
    folder = dest/group/sheet/variant
    folder.mkdir(parents=True)
    times = sorted(ref)
    if group=="rig":
        require(times==sorted(model)==list(range(1,1001)), "rig grid")
    else:
        require(times==list(range(10,1101,10)) and sorted(model)==list(range(1,1101)), "3D/1D grid")
    # Only compare at exact common timestamps. No fitted phase or amplitude adjustment.
    write(folder/"reference.csv",ref,times)
    write(folder/"model.csv",model,times)
    out = folder/"analysis"
    args = []
    if group in radius:
        area = math.pi*radius[group]**2
        speed = r1[group]*mmhg*1e6*area/1060.
        args = ["--area",area,"--speed",speed,"--source","Jin2021-Table2-R1-equivalent",
                "--bins",20,"--floor",1e-4]
    subprocess.run([exe,folder/"model.csv",out,"--reference",folder/"reference.csv",*map(str,args)],check=True)
    metrics = read(out/"errors.csv")
    summary = read(out/"summary.csv")[0]
    stats = {"group":group,"sheet":sheet,"variant":variant,"samples":len(times),
             "model_drop_mmhg":float(summary["drop_pa"])/mmhg,
             "ref_drop_mmhg":float(summary["ref_drop_pa"])/mmhg,
             "drop_error_pct":100*float(summary["drop_error"])}
    for field in ("loss_w","ref_loss_w"):
        if summary[field]:
            stats[field.replace("_w","_mw")] = float(summary[field])*1000
    for i,r in enumerate(metrics):
        # Directly from workbook cells, independent of the C++ normalization.
        a = [ref[t][i] for t in times]
        b = [model[t][i] for t in times]
        scale = max(a)
        diff = [(p-q)/(q if i<3 else scale) for p,q in zip(b,a)]
        target = [math.sqrt(math.fsum(x*x for x in diff)/len(diff)),max(map(abs,diff)),
                  (max(b)-scale)/scale,(min(b)-min(a))/(min(a) if i<3 else scale)]
        for key,value in zip(("rms","max_abs","systolic","diastolic"),target):
            require(r["channel"]==columns[i] and abs(float(r[key])-value)<1e-12,"waveform error")
        stats[columns[i]+"_rms_pct"] = 100*float(r["rms"])
    if args:
        for label,dataset in (("model",model),("ref",ref)):
            stats[label+"_mean_flow_imbalance_ml_s"] = 1e6*math.fsum(
                dataset[t][3]-dataset[t][5] for t in times)/len(times)
        h = read(out/"scattering.csv")[0]
        for k in ("loaded_r","loaded_t"):
            stats[k+"_fundamental"] = math.hypot(float(h[k+"_re"]),float(h[k+"_im"]))
    results.append(stats)


for group in ARTICLES:
    fetch(source,group)
    book = openpyxl.load_workbook(source/(group+".xlsx"),read_only=True,data_only=True)
    for sheet in book:
        it = sheet.values
        header = next(it)
        rows = list(it)
        name = sheet.title
        if name.startswith("Other size"):
            nt = sum(r[1] is not None for r in rows)
            nv = sum(r[3] is not None for r in rows)
            require((nt,nv)==(110,1100),"recheck extra sheets")
            excluded.append(f"{group}/{name} ({nt} times, {nv} values, no 3D reference)")
        elif group=="rig":
            require("In vitro" in header[1] and header[15]=="1-D model","rig layout")
            trial(group,name,"mean_pressure",vector(rows,0,[5,6,7]),vector(rows,0,[16,17,18]))
        elif group=="bifurcation":
            for j,segment in enumerate(("parent","daughter1","daughter2")):
                idx = [2+j*3+i for i in (0,1,2,9,10,11)]
                trial(group,name,segment,vector(rows,1,idx),vector(rows,22,[i+21 for i in idx]))
        else:
            require(header[0]=="3-D model" and header[9].startswith("1-D model"),"model order")
            ref = vector(rows,1,range(2,8))
            if group=="cca" and name!="Stenosis_Baseline":
                require("without" in header[9] and "with stenosis" in header[18],"loss variants")
                trial(group,name,"without",ref,vector(rows,10,range(11,17)))
                trial(group,name,"with",ref,vector(rows,19,range(20,26)))
            else:
                trial(group,name,"standard",ref,vector(rows,10,range(11,17)))
    book.close()

require(len(results)==45 and len(excluded)==8,"supplement coverage")
with (dest/"metrics.csv").open("w",newline="") as f:
    w = csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in results for k in r)),lineterminator="\n")
    w.writeheader()
    w.writerows(results)
cca = [r for r in results if r["group"]=="cca" and r["variant"]=="with"]
pairs = [(r,next(t for t in results if t["variant"]=="without" and t["sheet"]==r["sheet"])) for r in cca]
corrected,raw = next(pair for pair in pairs if pair[0]["sheet"]=="Stenosis_75%_Ls48")
require(abs(raw["prox_p_rms_pct"]-5.2)<.06 and abs(corrected["prox_p_rms_pct"]-1.3)<.06,"Figure 4")
summary = {"source":"Jin & Alastruey, J R Soc Interface (2021), doi:10.1098/rsif.2020.0881",
           "comparisons":len(results),"channels":sum(3 if r["group"]=="rig" else 6 for r in results),
           "cca_lower_drop_error":sum(r["drop_error_pct"]<t["drop_error_pct"] for r,t in pairs),
           "cca_lower_prox_p_rms":sum(r["prox_p_rms_pct"]<t["prox_p_rms_pct"] for r,t in pairs),
           "cca_pairs":len(cca),"excluded":excluded}
text = json.dumps(summary,indent=2)
(dest/"summary.json").write_text(text+"\n")
print(text)
