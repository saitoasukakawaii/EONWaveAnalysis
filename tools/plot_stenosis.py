"""Plot flow-driven CCA replay separately from the 55-artery experiment."""
import csv
from pathlib import Path
import sys

import matplotlib as mpl
from matplotlib import pyplot as plt

base, output = map(Path, sys.argv[1:])
ink, teal, rust, gray = "#173453", "#00796F", "#BE4F24", "#496076"
mpl.rcParams.update({"svg.fonttype":"none", "svg.hashsalt":"stenosis", "font.size":10,
                     "text.color":ink, "axes.labelcolor":gray, "xtick.color":gray,
                     "ytick.color":gray, "lines.linewidth":2})


def read(path, station=None):
    with (base/path).open() as f:
        return [r for r in csv.DictReader(f) if station is None or r["id"]==station]


def values(data, key, scale=1):
    return [float(r[key])*scale for r in data]


fig = plt.figure(figsize=(11.8,7.65))
grid = fig.add_gridspec(2,1)
top = grid[0].subgridspec(1,2,wspace=.23)
bottom = grid[1].subgridspec(1,3,wspace=.36)
axes = [fig.add_subplot(cell) for cell in (top[0],top[1],bottom[0],bottom[1],bottom[2])]
fig.subplots_adjust(left=.085, right=.97, top=.855, bottom=.12, hspace=.85, wspace=.23)
fig.text(.025,.945,"01    Published carotid flow as input", weight="bold", size=15)
fig.text(.025,.486,"02    Closed heart and 55 arteries", weight="bold", size=15)
for ax, title in zip(axes, ("Pressure drop at 75% area loss, 48 mm",
                                 "Mean pressure drop across 11 cases",
                                 "Inlet loss in artery 5",
                                 "Isolated reflection in artery 5",
                                 "Backward waves in parent 3")):
    ax.set_title(title,loc="left",color=ink,weight="bold",size=11,pad=12)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=5)
    ax.grid(axis="y",color="#DDE6ED")
    ax.set_axisbelow(True)

a,b,c,e,d = axes
sample = read("Stenosis_75%_Ls48/3d/stenosis.csv")
for key,label,color in [("observed_pa","3D reference",ink),("predicted_pa","Local model",rust)]:
    a.plot(values(sample,"t"), values(sample,key,1/133.322387415), label=label, color=color)
a.set(xlim=(0,1.1), ylabel="Pressure drop (mmHg)", xlabel="Time (s)")
a.legend(frameon=False)
cases = read("stenosis-drive.csv")
b.plot([0,25],[0,25],ls="--",color=gray,lw=1.2,label="Equality")
for length,color,shape in [("48",teal,"o"),("72",rust,"s")]:
    group = [r for r in cases if "Ls"+length in r["case"]]
    b.scatter(values(group,"ref_3d_mmhg"),values(group,"3d_drive_mmhg"),color=color,s=38,
              marker=shape,label=length+" mm",zorder=3)
b.set(xlim=(0,25),ylim=(0,25),xlabel="3D reference (mmHg)",ylabel="Local model (mmHg)")
b.legend(frameon=False,loc="upper left")
for pct,color in [(0,ink),(50,teal),(75,rust)]:
    local = read(f"area{pct}/stenoses.csv")[::10]
    data = read(f"area{pct}/waves/waves.csv","m3")
    c.plot(values(local,"t"),values(local,"drop_pa",1/133.322387415),color=color,label=f"{pct}%")
    e.plot(values(local,"t"),values(local,"isolated_r"),color=color)
    d.plot(values(data,"t_s"),values(data,"wib_W_m2_s2",.001),color=color)
e.set_ylabel("Differential pressure coefficient")
for ax in (c,e,d):
    ax.set(xlim=(0,.857),xlabel="Time in last beat (s)")
    ax.set_xticks([0,.2,.4,.6,.8])
    ax.axhline(0,color=gray,lw=.7)
c.set_ylabel("Pressure drop (mmHg)")
c.legend(frameon=False,title="Area loss",loc="upper right")
d.set_ylabel("WI− (kW m⁻² s⁻²)")
fig.text(.025,.023,"Top  ·  Jin & Alastruey (2021), CC BY 4.0, recomputed from proximal flow.     "
         "Bottom  ·  Independent EON simulations, 0% retains viscous loss.",size=9,color=gray)
fig.savefig(output,metadata={"Date":None} if output.suffix==".svg" else {})
if output.suffix==".svg":
    output.write_text("\n".join(line.rstrip() for line in output.read_text(encoding="utf8").splitlines())+"\n",
                      encoding="utf8")
