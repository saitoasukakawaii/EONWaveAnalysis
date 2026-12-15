"""Rebuild the 55-artery illustration. Matplotlib is optional for analysis."""
import csv
import math
from math import pi, cos
from pathlib import Path
import subprocess
import sys
import tempfile

import matplotlib as mpl
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
mpl.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "alastruey", "font.size": 10,
                     "text.color": "#182C45", "axes.labelcolor": "#324963",
                     "xtick.color": "#324963", "ytick.color": "#324963"})
blue, teal, orange = "#1B568A", "#068578", "#BF5029"


def table(path):
    with path.open() as f:
        return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]


with tempfile.TemporaryDirectory() as temp:
    d = Path(temp)
    with (d/"source.csv").open("w") as f:
        f.write("t,pf_pa\n")
        for i in range(1001):
            f.write(f"{i/2000},{.5*(1-cos(2*pi*i/80)) if i<80 else 0.}"+ "\n")
    subprocess.run([sys.argv[1], root/"examples/alastruey2009/arteries.csv", "1", "27", ".5",
                    ".5", d/"out", "--rho", "1050", "--via", "5", "--drive", d/"source.csv"], check=True)
    impulses = table(d/"out"/"impulse.csv")
    response = table(d/"out"/"response.csv")

fig, (a, b) = plt.subplots(2, 1, figsize=(11, 6.5), sharex=True)
fig.subplots_adjust(left=.095, right=.97, top=.815, bottom=.15, hspace=.54)
fig.text(.047, .938, "Thoracic aorta  /  55-artery model", fontsize=19, weight="bold")
fig.text(.047, .888, "Ascending aorta to the midpoint of segment 27     •     Matched boundaries     •     ρ = 1050 kg/m³")
for ax in (a, b):
    ax.spines[:].set_visible(False)
    ax.grid(axis="y", color="#E2EAF2")
    ax.axhline(0, color="#91A3B4", lw=.8)
    ax.tick_params(length=0, pad=6)
    ax.set_xlim(0, 300)
    ax.set_xticks(range(0, 301, 50))
a.set_title("A    Response to a 40 ms, 1 Pa incident pulse", loc="left", fontsize=12, weight="bold")
a.set_ylabel("Pressure (Pa)")
a.set_ylim(-.68, 1.95)
for label, key, color, style in [("Incident", "incident_pa", "#71869B", "--"),
                                 ("Total", "p_pa", blue, "-"), ("Via node 5", "via_pa", orange, "-")]:
    a.plot([r["t"]*1000 for r in response], [r[key] for r in response], style,
           color=color, label=label, lw=2)
a.legend(ncol=3, frameon=False, loc="upper right")
a.annotate(f"First arrival   {1000*impulses[0]['delay_s']:.2f} ms", (45.73, 0), (6, 1.53),
           arrowprops={"arrowstyle": "->", "color": blue, "connectionstyle": "arc3,rad=-.23"})
b.set_title("B    Subsequent impulses after the direct arrival", loc="left", fontsize=12, weight="bold")
b.set_ylim(-.27, .24)
b.set_ylabel("Pressure gain")
b.set_xlabel("Time from launch (ms)")
for key, color in [("p_gain", teal), ("via", orange)]:
    points = []
    for r in impulses[1:]:
        x = r["delay_s"]*1000
        y = r[key] if key != "via" else r["via_pf_gain"]+r["via_pb_gain"]
        if x <= 300 and abs(y) >= .002:
            points.append((x,y))
    xs = [a for x, _ in points for a in (x, x, math.nan)]
    ys = [a for _, y in points for a in (0, y, math.nan)]
    b.plot(xs, ys, lw=1.3, color=color, solid_capstyle="butt")
via = next(r for r in impulses if r["n_via"])
b.annotate(f"Right carotid route   {via['delay_s']*1000:.2f} ms",
           (via["delay_s"]*1000, via["via_pf_gain"]), (152, .175), color=orange,
           arrowprops={"arrowstyle": "->", "color": orange})
fig.text(.047, .028, "Alastruey et al. (2009), Table 1   •   Synthetic input   •   Path cutoff 0.001   •   Panel B displays |gain| ≥ 0.002", fontsize=9)
dest = Path(sys.argv[2])
fig.savefig(dest, metadata={"Date": None})
if dest.suffix == ".svg":
    dest.write_text("\n".join(line.rstrip() for line in dest.read_text(encoding="utf-8").splitlines())+"\n",
                    encoding="utf-8")
