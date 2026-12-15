"""Plot validate_55.py and validate_37.py results together, with distinct inputs."""
import csv
from pathlib import Path
import sys

import matplotlib as mpl
from matplotlib import pyplot as plt

base, output = map(Path, sys.argv[1:3])


def load(path):
    with (base/path).open() as f:
        return list(csv.DictReader(f))


def values(rows, key, scale=1.):
    return [scale*float(x[key]) for x in rows]


mpl.rcParams.update({"svg.fonttype":"none", "svg.hashsalt":"reflection-wall", "font.size":10,
                     "text.color":"#162F47", "axes.labelcolor":"#344C65",
                     "xtick.color":"#344C65", "ytick.color":"#344C65"})
blue, teal, orange, gray = "#214F7B", "#008076", "#C45425", "#526880"
fig, ((p,rv),(z,q)) = plt.subplots(2,2,figsize=(12,8))
fig.subplots_adjust(left=.088,right=.963,bottom=.115,top=.824,hspace=.94,wspace=.28)
fig.text(.045,.94,"Aortic inlet   /   55 arteries",fontsize=18,weight="bold")
fig.text(.045,.895,"Prescribed inflow after 10 beats    •    1,000 Hz    •    0 Pa datum    •    Elastic wall, inviscid fluid",color=gray)
fig.text(.045,.468,"Wall damping   /   37 silicone vessels",fontsize=18,weight="bold")
fig.text(.045,.425,"Equal-amplitude frequency sweep    •    16 resistive outlets    •    Fluid viscosity 2.5 mPa s    •    9 cells per taper",color=gray)
for ax in (p,rv,z,q):
    ax.spines[["top","right"]].set_visible(False)
    ax.spines[["left","bottom"]].set_color("#BCCAD9")
    ax.grid(axis="y",color="#E2E9EE")
    ax.set_axisbelow(True)
v = load("distributed/valve.csv")
t = values(v,"t")
for ax in (p,rv):
    ax.set(xlim=(0,1),xlabel="Time (s)")
    ax.axvspan(.3,.35,color="#FBEADD",zorder=-5)
p.set_ylabel("Pressure (kPa)")
pf, pb = values(v,"pf_pa",.001), values(v,"pb_pa",.001)
p.plot(t,[a+b for a,b in zip(pf,pb)],label="Total",color=blue,lw=2.2)
p.plot(t,pf,label="Forward",color=teal,lw=2)
p.plot(t,pb,label="Backward",color=orange,lw=2)
p.legend(frameon=False,loc="upper right")
r = values(v,"rv")
rv.axhline(1,ls="--",color=gray,lw=1)
rv.plot(t,r,color=blue,lw=2)
rv.set(ylim=(.78,1.73),ylabel="Effective reflection  Pf / Pb")
for value,offset in [(max(r),(.07,-.025)),(min(r),(.10,-.02))]:
    t0 = t[r.index(value)]
    rv.scatter(t0,value,color=orange,zorder=3)
    rv.annotate(f"{value:.3f} at {t0:.3f} s",(t0,value),xytext=(t0+offset[0],value+offset[1]),
                arrowprops=dict(arrowstyle="-",color=gray))
rv.text(.50,1.10,"Zero inflow",color=gray)
data = [s for s in load("silicone37/sweep.csv") if s["id"]=="30"]
hz = values(data,"hz")
for ax in (z,q):
    ax.set(xlabel="Frequency (Hz)",xlim=(.8,20.2),xticks=[1,5,10,15,20])
    for key,color,label in [("elastic",blue,"Elastic"),("voigt",orange,"Kelvin–Voigt")]:
        y = values(data,key+"_zin_abs",1.e-6) if ax==z else values(data,key+"_gain")
        ax.plot(hz,y,label=label,color=color,lw=2,marker="o",ms=3.4)
    ax.legend(frameon=False,loc="upper center" if ax==z else "upper right")
    ax.set_ylim(bottom=0,top=ax.get_ylim()[1]*1.14)
z.set_ylabel("Input |Z| (MPa s / m³)")
q.set_ylabel("Segment 30  |Qmid / Qin|")
fig.text(.045,.026,"Alastruey et al. (2009, 2011)    /    Two linear model studies with synthetic inputs. Shading marks reverse inlet flow.",color=gray,fontsize=9)
fig.savefig(output,metadata={"Date":None})
if output.suffix==".svg":
    output.write_text("\n".join(line.rstrip() for line in output.read_text(encoding="utf-8").splitlines())+"\n",encoding="utf-8")
