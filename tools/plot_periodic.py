"""Render the periodic benchmark results after validate_55.py (Matplotlib)."""
import csv
from pathlib import Path
import sys

import matplotlib as mpl
from matplotlib import pyplot as plt

base = Path(sys.argv[1])
dest = Path(sys.argv[2])


def load(name, station=None):
    with (base/name).open() as f:
        return [r for r in csv.DictReader(f) if station is None or r["id"]==station]


def series(rows,key,scale=1.):
    return [float(r[key])*scale for r in rows]


mpl.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "periodic55", "font.size": 10,
                     "text.color": "#182C45", "axes.labelcolor": "#324963",
                     "xtick.color": "#324963", "ytick.color": "#324963"})
blue, teal, orange, gray = "#154D7E", "#00867B", "#C55C23", "#687890"
full = load("baseline/full.csv")
paired = load("paired/conduit.csv","m27")
startup = load("baseline/startup.csv","27")
stopped = load("baseline/arrest.csv")
w2 = load("distributed/distributed.csv","root")
fig, ((p,q),(cold,stop)) = plt.subplots(2,2,figsize=(12,7.6))
fig.subplots_adjust(left=.087, right=.966, top=.785, bottom=.128, hspace=.65, wspace=.26)
fig.text(.045,.935,"55-artery model  /  One cardiac cycle and two transients",fontsize=19,weight="bold")
fig.text(.045,.884,"1 s period    •    93 mL/s mean inflow    •    28 RCR terminals    •    Inviscid linear model    •    Table 2 taken as total resistance")
for axis in [p,q,cold,stop]:
    axis.spines[:].set_visible(False)
    axis.grid(axis="y",color="#DFE6ED")
    axis.tick_params(length=0,pad=6)
for axis,kind,unit,field,scale in [(p,"A   Pressure","kPa","pa",.001),(q,"B   Flow","mL/s","q_m3_s",1e6)]:
    axis.set_title(kind+" at the thoracic midpoint (27)",loc="left",fontweight="bold",pad=10)
    axis.set_xlim(0,1)
    axis.set_xlabel("Cycle time (s)")
    axis.set_ylabel(unit)
    axis.axhline(0,color="#ADBDCC",lw=.8)
    t = series(full,"t")
    axis.plot(t,series(full,"m27_mid_p" if axis==p else "m27_mid_q",scale),
              color=blue,lw=2.3,label="Total")
    axis.plot(t,series(paired,"conduit_"+field,scale),color=teal,lw=1.9,label="Conduit")
    axis.plot(t,series(paired,"peripheral_"+field,scale),color=orange,lw=1.7,ls="--",label="Peripheral")
    axis.legend(loc="upper right",frameon=False)
    axis.set_ylim((-1,19) if axis==p else (-140,340))
cold.set_title("C   Pressure buildup from rest (27)",loc="left",fontweight="bold",pad=10)
cold.set_ylabel("Cycle mean (kPa)")
cold.plot(range(1,11),series(startup,"mean_pa",.001),color=blue,lw=2,marker="o",ms=4,label="Characteristics")
mean=sum(series(full,"m27_mid_p",.001))/len(full)
cold.axhline(mean,color=teal,ls="--",lw=1.5,label=f"Periodic solution  {mean:.2f} kPa")
cold.set_xticks(range(1,11))
cold.set_xlabel("Beat")
cold.set_ylim(5.8,13)
cold.legend(loc="lower right",frameon=False)
stop.set_title("D   Two beats without ejection",loc="left",fontweight="bold",pad=10)
t = series(stopped,"t")
actual = series(stopped,"root_mid_p",.001)
reduced = series(w2,"history_pa",.001)+series(w2,"history_next_pa",.001)
stop.set_xlabel("Time after stopping inflow (s)")
stop.set_ylabel("Pressure (kPa)")
stop.plot(t,actual,color=blue,lw=2.5,label="1D inlet")
stop.plot(t,reduced,color=orange,lw=1.7,ls="--",label="Reduced history")
stop.legend(loc="upper right",frameon=False)
stop.set_xlim(0,2)
stop.set_ylim(1,9.5)
stop.text(.05,.07,f"Max. difference  {1000*max(abs(x-y) for x,y in zip(actual,reduced)):.1f} Pa",
          transform=stop.transAxes,color=gray)
fig.text(.045,.035,"Alastruey et al. (2009)   /   Reconstructed inflow   /   120 harmonics   /   1,000 Hz output   /   62.5 μs characteristic step",color=gray,fontsize=9)
fig.savefig(dest,metadata={"Date": None})
if dest.suffix == ".svg":
    dest.write_text("\n".join(line.rstrip() for line in dest.read_text(encoding="utf-8").splitlines())+"\n",encoding="utf-8")
