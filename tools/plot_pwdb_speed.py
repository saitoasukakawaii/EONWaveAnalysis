"""PWDB path conditioning and non-additive transit times from the archived tables."""
import csv
from pathlib import Path
import sys

import matplotlib as mpl
from matplotlib import pyplot as plt
import numpy as np

from validation_plot import chinese_font, save_plot

folder, dest = map(Path, sys.argv[1:])


def table(name):
    with (folder/("pwdb-"+name+".csv")).open() as f:
        return list(csv.DictReader(f))


paths = {r["site"]: r for r in table("paths")}
metrics = {(r["site"], r["method"]): r for r in table("speed")}
triangles = [r for r in table("closure") if r["method"] == "published"]
names = dict(a="主动脉根至髂分叉", cf="颈至股", cr="颈至桡", ca="颈至踝", cb="颈至肱",
             bf="肱至股", br="肱至桡", ba="肱至踝", rf="桡至股", ra="桡至踝", fa="股至踝")
keys = sorted(paths, key=lambda s: float(paths[s]["median_foot_ms"]))
y = np.arange(len(keys))
ink, muted, grid, green, orange = "#142E43", "#466073", "#D9E4E9", "#007568", "#BC5423"
mpl.rcParams.update({"font.family": [chinese_font(), "DejaVu Sans", "sans-serif"],
                     "font.size": 10, "axes.unicode_minus": False, "text.color": ink,
                     "axes.labelcolor": muted, "xtick.color": muted, "ytick.color": muted,
                     "svg.fonttype": "none", "svg.hashsalt": "eon-pwdb-speed"})
fig = plt.figure(figsize=(14.1, 9.5), facecolor="white")
fig.text(.048, .935, "PWDB    /    传播时间、时差与波速", size=21, weight="bold")
fig.text(.049, .892, "4,374 名虚拟受试者    ·    11 条路径按波足时差中位数排列    ·    距离取两个根部路径之差",
         size=11, color=muted)


def panel(x, z, w, h, title, note, top=True):
    fig.text(x, z+h+.060, title, size=13, weight="bold")
    fig.text(x, z+h+.025, note, color=muted, size=9.6)
    ax = fig.add_axes([x, z, w, h])
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, pad=6)
    if top:
        ax.set_ylim(len(keys)-.5, -.5)
        ax.set_yticks(y, labels=[])
        ax.axhspan(-.5, .5, color="#FCF0E8")
        ax.grid(axis="x", color=grid, lw=.7)
    return ax


def vector(key):
    return np.array([float(paths[k][key]) for k in keys])


a = panel(.165, .459, .233, .304, "传播时间  ·  ms", "圆点为中位数，左端为最小值")
a.set_yticks(y, labels=[f"{names[k]}   {100*float(paths[k]['median_distance_m']):.2f} cm" for k in keys])
a.set_xlim(0, 168)
a.set_xticks([0, 50, 100, 150])
for j, (lo, mid) in enumerate(zip(vector("min_foot_ms"), vector("median_foot_ms"))):
    a.plot([lo, mid], [j, j], lw=3.5, color="#9BBBBC", solid_capstyle="round")
    a.scatter(mid, j, color=green, s=31, zorder=3)
    a.text(mid+5, j, f"{mid:.1f}", va="center", size=9)
b = panel(.445, .459, .225, .304, "±1 ms 下最大相对变化  ·  %", "圆点为人群中位数，右端为最大值")
b.set_xlim(0, 21.7)
b.set_xticks([0, 5, 10, 15, 20])
for j, (mid, hi) in enumerate(zip(vector("median_max_change_pct"), vector("max_change_pct"))):
    b.plot([mid, hi], [j, j], lw=3.5, color="#E6BC9F", solid_capstyle="round")
    b.scatter(mid, j, color=orange, s=31, zorder=3)
    b.text(hi+.58, j, f"{hi:.1f}", va="center", size=9)
c = panel(.723, .459, .225, .304, "相对理论波速的 MAE  ·  m/s", "绿圆为本项目波足，橙方为发布的波足波速")
c.set_xlim(0, 2.85)
c.set_xticks([0, .5, 1, 1.5, 2, 2.5])
for j, k in enumerate(keys):
    v, w = [float(metrics[k, m]["mae_m_s"]) for m in ("foot", "published")]
    c.plot([v, w], [j, j], color=grid, lw=2)
    c.scatter(w, j, color=orange, marker="s", s=29, zorder=2)
    c.scatter(v, j, color=green, edgecolor="white", linewidth=.6, s=40, zorder=3)

d = panel(.068, .134, .44, .176, "三测点传播时间能否相加",
          "发布的波足波速反推的时间，按 Δt₁₂ + Δt₂₃ − Δt₁₃ 计算", False)
d.set_ylim(-.22, 2.5)
d.set_yticks([0, 1, 2], labels=["0 ms", "1 ms", "2 ms"])
d.set_xticks(range(len(triangles)), labels=[s["site"].upper() for s in triangles])
d.axhline(0., color=grid)
d.axhline(1000/500, color=orange, ls=(0, (3, 3)), lw=1.25)
d.scatter(range(len(triangles)), [float(s["median_ms"]) for s in triangles], color=orange, s=31)
d.text(.045, .53, "十组中位数均接近一个采样间隔", transform=d.transAxes, color=orange, weight="bold")
d.text(.045, .27, "理论时间的闭合差小于 10⁻¹⁰ ms", transform=d.transAxes, color=green)
e = panel(.57, .134, .378, .176, "下游多移一格后的剩余时差",
          "与发布值相差超过 10 ms 的记录数，分母均为 4,374", False)
count = [int(metrics[k, "inclusive"]["over_10ms"]) for k in keys]
e.bar(np.arange(len(keys)), count, color=[orange if n else grid for n in count], width=.59)
e.set_xticks(range(len(keys)), labels=[k.upper() for k in keys])
e.set_ylim(0, max(count)*1.2)
e.set_yticks([0, 150, 300])
e.grid(axis="y", color=grid, lw=.7)
for j, n in enumerate(count):
    e.text(j, n+10, str(n), ha="center", size=9)
fig.text(.049, .048, "A 单独表示主动脉路径。组合中 C 为颈、B 为肱、R 为桡、F 为股、A 为踝。"
         "移位试验只检查时间约定，保留原始数据与波速。", size=10.3, color=muted)
save_plot(fig, dest, 112)
