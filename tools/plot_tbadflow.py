"""Plot derived pressure ranges and shift thresholds, without distributing the raw recordings."""
import csv
from pathlib import Path
import sys

import matplotlib as mpl
from validation_plot import chinese_font, save_plot
import matplotlib.pyplot as plt


with (Path(__file__).resolve().parents[1]/"validation"/"tbadflow-sites.csv").open() as f:
    rows = list(csv.DictReader(f))
dest = Path(sys.argv[1])
font = chinese_font()
ink, grey, grid = "#142E43", "#445F73", "#DCE6EC"
mpl.rcParams.update({"font.family": [font, "DejaVu Sans", "sans-serif"], "font.size": 10,
                     "axes.unicode_minus": False, "text.color": ink, "axes.labelcolor": grey,
                     "xtick.color": grey, "ytick.color": grey, "svg.fonttype": "none",
                     "svg.hashsalt": "tbad-pressure"})
colors = {"OR": "#24688E", "EN": "#007366", "EX": "#AE4B26"}
names = {"OR": "原体模", "EN": "缩小入口", "EX": "缩小出口"}
fig = plt.figure(figsize=(12.2, 7.35))
fig.text(.053, .921, "TBADFlow   三个夹层体模的导管压差", fontsize=21, weight="bold")
fig.text(.054, .865, "每处记录按相位平均五拍。左图按数据原始时钟相减，右图逐渐增大允许的相对时差，检验整拍压差能否保持同号。", fontsize=10.5, color=grey)
a = fig.add_axes((.180, .194, .418, .56))
b = fig.add_axes((.687, .194, .255, .56))
y = [j+1.05*(j//5) for j in range(15)]
for ax, title in [(a, "真腔减假腔的压差 (mmHg)"), (b, "压差首次可能触零的时差 (ms)")]:
    ax.set_title(title, loc="left", fontsize=12.5, weight="bold", pad=18)
    ax.set_ylim(17.85, -.75)
    ax.set_yticks(y)
    ax.tick_params(length=0, pad=6)
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=grid, lw=.8)
    for j in (5.02, 11.08):
        ax.axhline(j, color=grid, lw=.8)
a.set(xlim=(-15.7, 15.7), xticks=range(-15, 16, 5), yticklabels=[r["pair"].replace("_", "  ") for r in rows])
b.set(xlim=(0, 9.4), xticks=(0, 2.5, 5, 7.5), yticklabels=[])
a.axvline(0, color=grey, lw=1.3)
b.axvline(2.5, color=grey, ls="--", lw=1.05)
for j, r in enumerate(rows):
    model = r["pair"][:2]
    color = colors[model]
    if j % 5 == 2:
        a.text(-.302, y[j], names[model], transform=a.get_yaxis_transform(), va="center", color=color,
               fontsize=11, weight="bold")
    lo, hi, v, limit = (float(r[k]) for k in ("min_mmhg", "max_mmhg", "mean_mmhg", "critical_ms"))
    a.plot([lo, hi], [y[j]]*2, color=color, lw=3.2, solid_capstyle="round", alpha=.7)
    a.scatter(v, y[j], color=color, edgecolor="white", s=47, lw=.75, zorder=3)
    b.hlines(y[j], 0, limit, color=color, lw=1.2, alpha=.6)
    b.scatter(limit, y[j], color=color, s=26, zorder=3)
    b.text(max(limit+.27, 2.78), y[j], f"{limit:.2f}", va="center", color=color, fontsize=9.25,
           bbox=dict(boxstyle="square,pad=.08", fc="white", ec="none"))
fig.text(.053, .095, "线段为一个平均周期内的最小值至最大值，圆点为周期均值。右图假设差分零点误差为零，虚线为一个采样间隔 (2.5 ms)。", color=grey, fontsize=9.5)
fig.text(.053, .047, "体外记录    Zimmermann & Baeumler (2023)   ·   Stanford Digital Repository   ·   DOI 10.25740/tz375fg1985   ·   CC BY-NC 4.0", fontsize=9, color=grey)
save_plot(fig, dest, 135)
