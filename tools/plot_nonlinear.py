"""Draw the native nonlinear 55-vessel benchmark. Requires Matplotlib."""
import csv
from pathlib import Path
import sys

import matplotlib as mpl
from matplotlib import pyplot as plt

case, output = map(Path, sys.argv[1:3])
navy, jade, amber, grey = "#174E75", "#007D71", "#B14F22", "#536A7C"
mpl.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "nonlinear55",
                     "font.size": 10, "text.color": "#153247", "axes.labelcolor": grey,
                     "xtick.color": grey, "ytick.color": grey})
with (case/"analysis"/"nonlinear.csv").open() as f:
    rows = [r for r in csv.DictReader(f) if r["id"] == "m27"]
with (case/"analysis"/"nonlinear_sites.csv").open() as f:
    sites = {r["id"]: r for r in csv.DictReader(f)}
with (case/"analysis"/"velocity_waves.csv").open() as f:
    fixed = [r for r in csv.DictReader(f) if r["id"] == "m27"]
with (case/"beats.csv").open() as f:
    mesh = list(csv.DictReader(f))[-1]


def col(table, name, scale=1.):
    return [float(r[name])*scale for r in table]


fig, ((pressure, speed), (wi, ratio)) = plt.subplots(2, 2, figsize=(13, 8.3))
fig.subplots_adjust(left=.085, right=.965, top=.787, bottom=.139, hspace=.59, wspace=.25)
fig.text(.04, .928, "Nonlinear pulse waves in the 55-artery tree", weight="bold", fontsize=20)
fig.text(.04, .88, f"Finite-volume 1D arteries   /   28 RCR outlets   /   {mesh['cells']} cells   /   Beat {mesh['beat']}   /   1 kHz output",
         color=grey, fontsize=11)
for ax, title in zip((pressure, speed, wi, ratio),
                     ["Thoracic aorta (27)   ·   Pressure changes", "Segment 27   ·   Local wave speed",
                      "Thoracic aorta (27)   ·   Directional intensity", "Whole-beat intensity ratio"]):
    ax.set_title(title, loc="left", weight="bold", fontsize=12, pad=12)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#B9C9D3")
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#E1E9ED")
    if ax != ratio:
        ax.set(xlim=(0, 1000), xlabel="Time (ms)")

t = col(rows, "phase_s", 1000)
pf, pb = col(rows, "pf_pa", .001), col(rows, "pb_pa", .001)
pressure.plot(t, [x+y for x, y in zip(pf, pb)], color=navy, label="Total", lw=2)
pressure.plot(t, pf, color=jade, label="Forward")
pressure.plot(t, pb, color=amber, label="Backward")
pressure.set_ylabel("Change from first sample (kPa)")
pressure.legend(frameon=False, loc="upper right")
speed.plot(t, col(rows, "c_m_s"), color=navy, label="Instantaneous")
speed.axhline(float(sites["m27"]["c0_m_s"]), color=amber, ls="--", label="Reference")
speed.set_ylabel("Speed (m/s)")
speed.legend(frameon=False, loc="upper right")
scale = .001/(float(rows[1]["phase_s"])**2)
for k, label, color in [("dif_W_m2", "Forward", jade), ("dib_W_m2", "Backward", amber)]:
    wi.plot(t, col(rows, k, scale), color=color, label=label, lw=1.9)
    wi.plot(t, col(fixed, k, scale), color=grey, label="Fixed c" if color == jade else "", ls="--", lw=1.)
wi.set_ylabel("Wave intensity (kW m⁻² s⁻²)")
wi.legend(frameon=False, loc="upper right")
names = ["root", "m10", "m27", "m55"]
for method, label, color, shift in [("fixed", "Fixed c", navy, -.18), ("variable", "Variable c", jade, .18)]:
    values = [float(sites[name][method+"_wi_ratio"])*100 for name in names]
    bars = ratio.bar([i+shift for i in range(4)], values, width=.35, color=color, label=label)
    ratio.bar_label(bars, fmt="%.1f", padding=3, fontsize=8.5)
ratio.set(xticks=range(4), xticklabels=["Inlet", "10", "27", "55"], ylabel="Backward / forward (%)",
          xlabel="Station", ylim=(0, 55))
ratio.legend(frameon=False, loc="upper right")
fig.text(.043, .038, "Willemet & Alastruey (2015), Eqs. 2, 4–9    /    Square-root elastic wall    /    Simulated waveforms, 2009 geometry and approximate inflow",
         color=grey, fontsize=9.5)
fig.savefig(output, metadata={"Date": None})
if output.suffix == ".svg":
    text = output.read_text(encoding="utf-8")
    output.write_text("\n".join(line.rstrip() for line in text.splitlines())+"\n", encoding="utf-8")
