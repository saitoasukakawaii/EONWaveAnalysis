"""Render the data replay separately from the symmetric 1D sensitivity study."""
import csv
import json
from pathlib import Path
import sys

import matplotlib as mpl
from matplotlib import pyplot as plt

base, output = map(Path,sys.argv[1:3])
navy, teal, orange, gray = "#1C476F","#007F73","#BB5021","#4A6177"
mpl.rcParams.update({"svg.fonttype":"none","svg.hashsalt":"lesion","font.size":10,
                     "text.color":"#162F47","axes.labelcolor":"#344C65",
                     "xtick.color":"#344C65","ytick.color":"#344C65"})


def read(path):
    with (base/path).open() as f:
        return list(csv.DictReader(f))


fig, ((p,drop),(r,t)) = plt.subplots(2,2,figsize=(12.6,8.6))
fig.subplots_adjust(left=.083,right=.964,bottom=.117,top=.841,hspace=.96,wspace=.27)
fig.text(.04,.94,"Published waveforms   /   Carotid stenosis",fontsize=18,weight="bold")
fig.text(.04,.893,"Jin & Alastruey (2021)     •     48 mm lesion     •     Common timestamps at 100 Hz     •     No time shift",color=gray)
fig.text(.04,.47,"Simulated scattering   /   Symmetric segments",fontsize=18,weight="bold")
fig.text(.04,.423,"Separate 1D sensitivity experiment     •     41 cells     •     Two terminal loads     •     10th harmonic at 9.09 Hz",color=gray)
for ax in (p,drop,r,t):
    ax.spines[["top","right"]].set_visible(False)
    ax.spines[["left","bottom"]].set_color("#B5C3D0")
    ax.grid(axis="y",color="#E0E7ED")
    ax.set_axisbelow(True)
metrics = read("metrics.csv")
folder = Path("cca/Stenosis_75%_Ls48")
for key,label,color,ls in [("ref","3D reference",navy,"-"),("without","1D, no correction",orange,"--"),
                           ("with","1D, corrected",teal,"-.")]:
    values = read(folder/("with/reference.csv" if key=="ref" else key+"/model.csv"))
    p.plot([float(s["t"]) for s in values],[float(s["prox_p"])/133.322387415 for s in values],
           label=label,color=color,ls=ls,lw=2.1)
    x = [25,50,75,80]
    y = [next(float(row["ref_drop_mmhg" if key=="ref" else "model_drop_mmhg"])
              for row in metrics if row["sheet"]==f"Stenosis_{i}%_Ls48" and
              row["variant"]==("with" if key=="ref" else key)) for i in x]
    drop.plot(x,y,label=label,color=color,ls=ls,lw=2,marker="o",ms=4)
p.set(xlabel="Time (s)   ·   75% area reduction",ylabel="Proximal pressure (mmHg)",xlim=(0,1.1))
drop.set(xlabel="Area reduction (%)",ylabel="Mean pressure drop (mmHg)",xticks=x)
drop.legend(loc="upper left",frameon=False)
data = json.loads((base/"symmetric/summary.json").read_text())
for ax,k in [(r,"cca"),(t,"aaa")]:
    rows = [s for s in data[k] if s["cells"]==41]
    x = [round(100*(1-s["area_ratio"] if k=="cca" else s["area_ratio"])) for s in rows]
    for key,label,color in [("r10_abs","Reflection |R|",orange),("t10_abs","Transmission |T|",navy)]:
        ax.plot(x,[s[key] for s in rows],color=color,label=label,lw=2.1,marker="o",ms=5)
    ax.set(ylim=(-.04,1.07),ylabel="Pressure amplitude ratio",xticks=x,
           xlabel="Stenosis   ·   Area reduction (%)" if k=="cca" else "Aneurysm   ·   Maximum area / baseline (%)")
r.legend(loc="center left",frameon=False)
fig.text(.04,.03,"Upper panels use the authors’ archived data. Lower panels use idealized geometry and independent RCR and resistive terminations.",color=gray,fontsize=9)
fig.savefig(output,metadata={"Date":None})
if output.suffix==".svg":
    output.write_text("\n".join(line.rstrip() for line in output.read_text(encoding="utf-8").splitlines())+"\n",encoding="utf-8")
