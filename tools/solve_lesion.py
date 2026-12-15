"""Controlled symmetric 1D tests driven by published baseline flow, with 0D loads."""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

solver, lesion, replay = map(Path,sys.argv[1:4])
dest = replay/"symmetric"
dest.mkdir()
mmhg = 133.322387415


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def pair(r,k):
    return complex(float(r[k+"_re"]),float(r[k+"_im"]))


def run(group, sheet, radius, length, ratio, r1, r2, compliance, count):
    folder = dest/f"{group}_{ratio}_{count}"
    folder.mkdir()
    area = math.pi*radius**2
    c0 = r1*mmhg*1.e6*area/1060
    q = read(replay/group/sheet/"standard"/"model.csv")
    with (folder/"inlet.csv").open("w") as out:
        print("t,q_m3_s",file=out)
        for row in q:
            print(row["t"],row["prox_q"],sep=",",file=out)
    with (folder/"rcr_input.csv").open("w") as out:
        print("id,rp_pa_s_m3,rd_pa_s_m3,c_m3_pa",file=out)
        print("post",r1*mmhg*1.e6,r2*mmhg*1.e6,compliance*1.e-6/mmhg,sep=",",file=out)
    # Equal 5 mm sensor offsets. Scalar impedance is a port reference
    # even when the viscous propagation impedance is complex.
    with (folder/"geometry.csv").open("w") as out:
        print("id,from,to,length_m,area_m2,c_m_s,c_source,r_from,r_to",file=out)
        print("pre",0,1,.01,area,c0,"R1-reference","","",sep=",",file=out)
        for j in range(count):
            f = math.sin(math.pi*(j+.5)/count)**2
            r = 1+(math.sqrt(ratio)-1)*f
            print(j+1,j+1,j+2,length/count,area*r*r,c0/math.sqrt(r),"fixed-Eh","","",sep=",",file=out)
        print("post",count+1,count+2,.01,area,c0,"R1-reference","","",sep=",",file=out)
    solution = folder/"solution"
    subprocess.run([solver,folder/"geometry.csv",folder/"rcr_input.csv",folder/"inlet.csv",
                    solution,"--resistance","explicit","--mu",".004","--profile","2","--bins","20"],check=True)
    sensors = ["mpre",f"m{1+count//2}","mpost"]
    spectra = []
    for load in ["full","matched"]:
        with (folder/(load+".csv")).open("w") as out:
            print("t,prox_p,mid_p,dist_p,prox_q,mid_q,dist_q",file=out)
            for row in read(solution/(load+".csv")):
                print(row["t"],*(row[s+"_mid_"+x] for x in "pq" for s in sensors),sep=",",file=out)
        subprocess.run([lesion,folder/(load+".csv"),folder/load,"--area",str(area),"--speed",str(c0),
                        "--source","Table2-R1-equivalent","--symmetric","--floor","1e-6","--bins","20"],check=True)
        spectra.append(read(folder/load/"scattering.csv"))
    full,control = spectra
    # The lesion is unchanged by replacing the terminal. Loaded and
    # isolated coefficients are generally different in both experiments.
    difference = max(abs(pair(a,k)-pair(b,k)) for a,b in zip(full,control)
                     for k in ("symmetric_r","symmetric_t"))
    gain = max(float(s["passivity_gain"]) for s in full)
    if difference>1.e-8 or gain>1+1.e-9 or abs(pair(full[0],"loaded_r")-pair(control[0],"loaded_r"))<.01:
        raise ValueError("load invariance, passivity or load sensitivity failed")
    return dict(area_ratio=ratio,cells=count,load_invariance_max=difference,passivity_max=gain,
                loaded_r1_abs=abs(pair(full[0],"loaded_r")),r1_abs=abs(pair(full[0],"symmetric_r")),
                r10_abs=abs(pair(full[9],"symmetric_r")),t10_abs=abs(pair(full[9],"symmetric_t")))


report = {}
for group, sheet, radius, length, ratios, terminal in [
    ("cca","Stenosis_Baseline",.003,.048,[1.,.75,.50,.25,.20],(1.8658,14.0239,.0234)),
    ("aaa","Baseline",.012,.08,[1.,2.,3.,4.],(.0881,.8376,1.3550))]:
    cases = [run(group,sheet,radius,length,r,*terminal,41) for r in ratios]
    fine = run(group,sheet,radius,length,ratios[-1],*terminal,81)
    if abs(fine["r10_abs"]-cases[-1]["r10_abs"])>.001:
        raise ValueError("refine symmetric lesion")
    report[group] = cases+[fine]
(dest/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
