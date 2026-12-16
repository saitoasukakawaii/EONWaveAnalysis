"""Plot the archived speed tables. Optional dependency: matplotlib."""
import csv
from pathlib import Path
import sys

import matplotlib as mpl
from matplotlib import pyplot as plt

base, output = map(Path, sys.argv[1:3])
navy, jade, amber, grey = "#174E75", "#007D71", "#B14F22", "#536A7C"
mpl.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "local-speed",
                     "font.size": 10, "text.color": "#153247", "axes.labelcolor": grey,
                     "xtick.color": grey, "ytick.color": grey})


def read(name):
    with (base/name).open() as f:
        return list(csv.DictReader(f))


def speeds(row, names):
    return [float(row["c_"+key+"_m_s"]) for key in names]


sites = {r["case"]: r for r in read("speed-sites.csv") if r["id"] == "m10"}
native = read("native-speed.csv")
summary = read("speed55.csv")
fig, ((est, wi), (err, replay)) = plt.subplots(2, 2, figsize=(13, 8.5))
fig.subplots_adjust(left=.078, right=.966, top=.785, bottom=.133, hspace=.69, wspace=.26)
fig.text(.043, .929, "Local pulse wave speed and early reflections", weight="bold", fontsize=20)
fig.text(.043, .885, "55 linear arteries with 28 terminal loads    /    Independent nonlinear bifurcation replay    /    Simulated data",
         color=grey, fontsize=11)
for ax, title in zip((est, wi, err, replay),
                     ["Segment 10   ·   Speed estimates", "Segment 10   ·   Early wave intensity",
                      "Elastic tree   ·   Error on shared sites", "Nonlinear bifurcation   ·   Local speed"]):
    ax.set_title(title, loc="left", weight="bold", fontsize=12, pad=13)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#B9C9D3")
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#E1E9ED")

methods = ["pu", "sos", "lndu", "qa", "pu_lndu_mean", "d2p"]
labels = ["PU", "Σ²", "lnDU", "QA", "Mean¹", "D²P"]
for label, key, color, dx in [("RCR", "elastic", navy, -.19), ("Terminal Zc", "terminal_zc", jade, .19)]:
    est.bar([x+dx for x in range(6)], speeds(sites[key], methods), .36, label=label, color=color)
est.axhline(float(sites["elastic"]["c_declared_m_s"]), color=amber, ls="--", label="Model 14.3")
est.set(xticks=range(6), xticklabels=labels, ylabel="Speed (m/s)", ylim=(0, 52))
est.legend(frameon=False, loc="upper right", ncol=2, fontsize=9)
cases = ["elastic", "terminal_zc", "voigt", "junctions"]
ratios = [100*float(sites[k]["early_wi_ratio"]) for k in cases]
bars = wi.bar(range(4), ratios, .58, color=[navy, jade, "#607E9D", "#607E9D"])
wi.bar_label(bars, fmt="%.2f%%", padding=4)
wi.set(xticks=range(4), xticklabels=["RCR", "Terminal Zc", "Voigt", "Junctions²"],
       ylabel="Backward / forward (%)", ylim=(0, 85))
data = {r["method"]: r for r in summary if r["case"] == "elastic"}
values = [float(data[m]["common_rmse_m_s"]) for m in methods]
bars = err.bar(range(6), values, .6, color=navy)
err.bar_label(bars, labels=[f"{x:.2f}" if x>.01 else f"{x:.3f}" for x in values], padding=4)
err.set(xticks=range(6), xticklabels=labels, ylabel="RMSE (m/s)", ylim=(0, 11))
err.text(.98, .94, data["pu"]["common_sites"]+" of 56 sites", ha="right",
         va="top", transform=err.transAxes, color=grey)
for i, row in enumerate(native):
    replay.hlines(float(row["c_mean_area_m_s"]), i-.36, i+.36, ls="--", color=grey,
                  label="Model" if not i else "")
for key, label, color, dx, marker in [("pu", "PU", navy, -.21, "o"), ("lndu", "lnDU", amber, -.07, "s"),
                                       ("pu_lndu_mean", "Mean¹", "#82639C", .07, "D"), ("d2p", "D²P", jade, .21, "^")]:
    replay.scatter([i+dx for i in range(3)], [speeds(r, [key])[0] for r in native],
                   label=label, color=color, marker=marker, s=48, zorder=3)
replay.set(xticks=range(3), xticklabels=["Inlet", "Left", "Right"], ylabel="Speed (m/s)", ylim=(4.8, 9.5))
replay.legend(frameon=False, ncol=5, fontsize=8.5, loc="upper center", columnspacing=1.25, handlelength=1.45)
fig.text(.043, .056, "¹ Arithmetic mean of PU and lnDU.    ² Daughter areas adjusted for forward matching.    D²P uses late diastole.",
         color=grey, fontsize=9)
fig.text(.043, .028, "The linear tree derives area from the pressure solution and wall law. Its D²P error measures internal consistency.",
         color=grey, fontsize=9)
fig.savefig(output, metadata={"Date": None})
if output.suffix == ".svg":
    text = output.read_text(encoding="utf-8")
    output.write_text("\n".join(line.rstrip() for line in text.splitlines())+"\n", encoding="utf-8")
