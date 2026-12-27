"""Show two different sign reversals in the released simulations."""
import csv
from pathlib import Path
import sys

import matplotlib as mpl
from matplotlib import pyplot as plt
import numpy as np

from pwdb_extrema import numerators, select, slope
from pwdb_history import reconstruct
from validation_plot import chinese_font, save_plot

base, dest = map(Path, sys.argv[1:])
root = Path(__file__).resolve().parents[1]/"examples"/"pwdb"
with (root/"PWs_precise_P.csv").open() as f:
    _, *pulses = csv.reader(f)
with (root/"cases.csv").open() as f:
    cases = list(csv.DictReader(f))


def beat(site, subject):
    r, = (row for row in cases if (row["site"], int(row["subject"])) == (site, subject))
    x = np.array(pulses[int(r["id"])-1][1:int(r["n"])+1], dtype=float)
    h = reconstruct(x)
    a = select(h.pressure_pa)
    b = select(numerators(h))
    assert abs(100*(x[(a.indices[5]+a.origin)%len(x)]-x[(a.indices[2]+a.origin)%len(x)])/np.ptp(x)
               -float(r["AI"])) < .0005
    return x, h, a, b


ink, sub, grid = "#102F47", "#3D5871", "#D9E5ED"
green, rust, blue = "#006D62", "#AF3B10", "#366C95"
mpl.rcParams.update({"font.family": [chinese_font(), "DejaVu Sans", "sans-serif"],
                     "font.size": 11.3, "axes.unicode_minus": False, "text.color": ink,
                     "axes.labelcolor": sub, "xtick.color": sub, "ytick.color": sub,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
                     "axes.spines.bottom": False, "svg.hashsalt": "pwdb-replay"})
fig = plt.figure(figsize=(14, 7.1))
fig.text(.047, .917, "同一条压力波，增强压为何会变号", fontsize=20.5, weight="bold")
fig.text(.047, .858, "PWDB v0.2.0   /   500 Hz 模拟压力    ·    箭头从早期拐点 P1in 指向第二峰 P2pk    ·    增强压为终点减起点", color=sub)


def axes(left, title, note, x, window, yrange, xticks, yticks):
    fig.text(left, .767, title, fontsize=13.7, weight="bold")
    fig.text(left, .719, note, color=sub)
    a = fig.add_axes([left+.040, .347, .375, .303])
    a.set(xlim=window, ylim=yrange, ylabel="压力 (mmHg)", xticks=xticks, yticks=yticks,
          xlabel="从文件首样本起算的时间 (ms)")
    a.tick_params(length=0, pad=5)
    a.grid(axis="y", color=grid)
    a.plot(np.arange(len(x))*2, x, color=blue, lw=2.5, zorder=2)
    return a


def pair(ax, x, left, row, title, start, end, color, dy):
    a, b = x[start], x[end]
    mid = .5*(a+b)+dy
    edge = dict(arrowstyle="-|>", mutation_scale=15, lw=1.6, color=color,
                shrinkA=6, shrinkB=5, connectionstyle=f"arc3,rad={.17 if dy<0 else -.45}")
    ax.annotate("", (2*end, b), (2*start, a), arrowprops=edge, zorder=3)
    label = f"{b-a:+.2f}".replace("-", "−")+" mmHg"
    ax.text(start+end, mid, label, va="center", ha="center", color=color, weight="bold",
            bbox=dict(fc="white", ec="none", pad=.9))
    ax.scatter([2*start, 2*end], [a, b], color=color, marker="o" if color==green else "D",
               edgecolors="white", s=61, zorder=4, lw=1)
    y = .197-.055*row
    fig.text(left, y, title, color=color, weight="bold")
    fig.text(left+.136, y, f"第 {start} 点至第 {end} 点", color=sub)
    txt = f"增强指数   {100*(b-a)/np.ptp(x):+.2f}%".replace("-", "−")
    fig.text(left+.418, y, txt, color=color, ha="right", weight="bold")


x, h, a, b = beat("AbdAorta", 2389)
assert a.origin == b.origin == 0
z = slope(numerators(h))
assert z[29]==z[30] and a.indices[2]==30 and b.indices[2]==71
panel = axes(.047, "A   腹主动脉 2389 号   /   斜率极值", "第 29、30 点的斜率在整数计算中相同，浮点运算分出了先后。",
             x, (-6, 340), (65, 135), [0, 80, 160, 240, 320], [70, 90, 110, 130])
pair(panel, x, .047, 0, "归档浮点运算", a.indices[2], a.indices[5], green, -16)
pair(panel, x, .047, 1, "整数判定极值", b.indices[2], b.indices[5], rust, -15)

x, h, a, b = beat("Carotid", 455)
panel = axes(.528, "B   颈动脉 455 号   /   时间起点", "同一套编号，按压力最低点与文件首点分别起算，相差 20 ms。",
             x, (34, 345), (106, 176), [40, 110, 180, 250, 320], [110, 130, 150, 170])
pair(panel, x, .528, 0, "按最低点起算", (a.indices[2]+a.origin)%len(x), (a.indices[5]+a.origin)%len(x), green, -16)
pair(panel, x, .528, 1, "按文件首点起算", a.indices[2], a.indices[5], rust, 25)
with (base/"pwdb-roundoff.csv").open() as stream:
    result, = (r for r in csv.DictReader(stream) if r["site"] == "All" and r["method"] == "integer")
fig.text(.047, .046, f"全库中，两种极值判定可共同计算 {int(result['common']):,} 条，增强指数相差超过 10 个百分点的有 {result['above_10pp']} 条。图中编号从 0 开始。", color=sub)
save_plot(fig, dest, 108)
