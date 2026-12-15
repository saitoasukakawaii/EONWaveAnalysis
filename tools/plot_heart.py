"""Plot the last beat of the three closed-loop runs in validate_heart.py."""
import csv
import json
from pathlib import Path
import sys

import matplotlib as mpl
from matplotlib import pyplot as plt

base, output = map(Path, sys.argv[1:3])
stats = json.loads((base/"summary.json").read_text())["baseline"]
mmhg = 133.322387415
navy, jade, copper, gray = "#194B77","#008277","#B85222","#526680"
mpl.rcParams.update({"svg.fonttype":"none","svg.hashsalt":"heart55","font.size":10,
                      "text.color":"#182F45","axes.labelcolor":"#344C65",
                      "xtick.color":"#344C65","ytick.color":"#344C65"})


def read(path, site=False):
    with (base/path).open() as f:
        return [row for row in csv.DictReader(f) if not site or row["id"]=="root"]


def col(rows, key, factor=1.):
    return [float(row[key])*factor for row in rows]


fig, ((pv,flow),(valves,wi)) = plt.subplots(2,2,figsize=(12.8,8.4))
fig.subplots_adjust(left=.088,right=.966,bottom=.127,top=.775,hspace=.57,wspace=.245)
fig.text(.044,.933,"Ventricular ejection and returning waves",weight="bold",fontsize=20)
fig.text(.044,.885,"One atrium and ventricle    /    55 elastic arteries    /    28 RCR outlets    /    Shared venous reservoir    /    Beat 20",color=gray,fontsize=11)
for ax, title in zip((pv,flow,valves,wi),("Ventricular pressure–volume loop","Aortic inlet flow",
                                         "Valve opening fractions  ·  baseline","Directional wave intensity  ·  baseline")):
    ax.set_title(title,loc="left",weight="bold",fontsize=12,pad=11)
    ax.spines[["top","right"]].set_visible(False)
    ax.spines[["left","bottom"]].set_color("#B5C3D0")
    ax.grid(axis="y",color="#E0E7ED")
    ax.set_axisbelow(True)
    if ax!=pv:
        ax.set(xlabel="Time (ms)",xlim=(0,857),xticks=[0,200,400,600,800])
for case,color,label,style in [("baseline",navy,"Baseline","-"),("higher_rd",copper,"Distal R +30%","--"),
                               ("lower_emax",jade,"Ventricular Emax −25%","-.")]:
    data = read(case+"/heart.csv")
    # Thin only the displayed paths. The solver writes every time step.
    data = data[::10]
    t = col(data,"t",1000)
    pv.plot(col(data,"vv_m3",1.e6),col(data,"pv_pa",1/mmhg),color=color,lw=2,ls=style,label=label)
    flow.plot(t,col(data,"qao_m3_s",1.e6),color=color,lw=2,ls=style,label=label)
    if case=="baseline":
        valves.plot(t,col(data,"xi_ao"),color=navy,lw=2.3,label="Aortic")
        valves.plot(t,col(data,"xi_avv"),color=copper,lw=2.3,ls="--",label="Atrioventricular")
pv.set(xlabel="Volume (mL)",ylabel="Pressure (mmHg)")
flow.set(ylabel="Flow (mL/s)")
flow.legend(frameon=False,loc="upper right")
valves.set(ylabel="Open fraction",ylim=(-.05,1.14))
valves.text(145,.65,"Aortic",color=navy,weight="bold")
valves.text(485,.38,"Atrioventricular",color=copper,weight="bold")
signals = read("baseline/waves/velocity_waves.csv",True)
phase = col(signals,"phase_s",1.e3)
for key,color in [("dif_W_m2",navy),("dib_W_m2",copper)]:
    y = col(signals,key,1.e3)  # dI/dt^2 in kW m^-2 s^-2, dt = 1 ms
    wi.fill_between(phase[::4],y[::4],color=color,alpha=.13)
    wi.plot(phase,y,color=color,lw=1.8)
wi.set(ylabel="Intensity (kW m⁻² s⁻²)",ylim=(-210,755))
for name,offset in zip(("FCW","BCW","FEW"),[(75,-25),(95,-35),(75,160)]):
    x = stats[name]["peak_s"]*1.e3
    y = stats[name]["peak_wi_W_m2_s2"]*.001
    wi.annotate(f"{name}  {x:.0f} ms",(x,y),xytext=(x+offset[0],y+offset[1]),
                arrowprops=dict(arrowstyle="-",color=gray),color=gray)
fig.text(.044,.034,"Aramburu et al. (2024) cardiac parameters and Alastruey et al. (2009) arterial tree   •   Reduced circulation model with synthetic initial conditions",color=gray,fontsize=9)
fig.savefig(output,metadata={"Date":None})
if output.suffix==".svg":
    output.write_text("\n".join(line.rstrip() for line in output.read_text(encoding="utf-8").splitlines())+"\n",encoding="utf-8")
