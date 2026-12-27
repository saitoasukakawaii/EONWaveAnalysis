"""Summarize start-time sensitivity without selecting by a reference velocity."""
import csv
import math
from pathlib import Path
import sys

import matplotlib as mpl
from matplotlib import pyplot as plt
import numpy as np

from pwdb_origins import Beat, assignments
from pwdb_paths import PAIRS
from validation_plot import chinese_font, save_plot

folder, dest = map(Path, sys.argv[1:])
with (folder/"pwdb-path-clocks.csv").open() as f:
    signed = {r["site"]: r for r in csv.DictReader(f) if r["method"] == "signed"}
with (folder/"pwdb-path-groups.csv").open() as f:
    total = next(r for r in csv.DictReader(f) if r["site"] == "signed")
with (folder.parent/"examples"/"pwdb"/"path-clock-cases.csv").open() as f:
    example = {r["site"]: r for r in csv.DictReader(f) if r["subject"] == "4357"}
beats = {s: Beat(int(r["n"]), float(r["onset_s"]), float(r["ppg_s"])) for s, r in example.items()}
_, [starts] = assignments(beats, PAIRS)


def difference(restore):
    def time(s):
        t = starts[s]/500 if restore else beats[s].pressure_s
        return t+math.remainder(float(example[s]["foot_s"]), beats[s].n/500)
    return math.remainder(time("Femoral")-time("Radial"), beats["AorticRoot"].n/500)


ink, muted, grid = "#102F44", "#466073", "#D6E3EA"
green, amber = "#00776E", "#B74819"
mpl.rcParams.update({"font.family": [chinese_font(), "DejaVu Sans", "sans-serif"],
                     "font.size": 10, "text.color": ink, "axes.unicode_minus": False,
                     "xtick.color": muted, "ytick.color": muted, "svg.hashsalt": "local-clocks"})
fig = plt.figure(figsize=(12, 6.4))
fig.text(.048, .904, "同一个波足，换一个周期起点", fontsize=21, weight="bold")
fig.text(.049, .842, "按各站拍长把负起点移到正半轴，或保留有符号起点。两次均按主动脉根部周期折返，并使用同一组局部波足。",
         fontsize=11.5, color=muted)
fig.text(.048, .748, "各路径波速的最大相对变化", fontsize=13.2, weight="bold")
fig.text(.048, .698, "以导出起点为基准，计入所有可行的起点组合", color=muted)
fig.text(.569, .748, "第 4357 号  ·  桡至股  ·  有效距离 7.75 cm", fontsize=13.2, weight="bold")
fig.text(.569, .698, "桡动脉的拍长为 808 ms，股动脉和根部均为 806 ms", color=muted)


def panel(x, y, w, h):
    a = fig.add_axes([x, y, w, h])
    for sp in a.spines.values():
        sp.set_visible(False)
    a.set_axisbelow(True)
    a.grid(axis="x", color=grid, linewidth=.8)
    a.tick_params(length=0, pad=7)
    return a


names = dict(a="主动脉根至髂分叉", cf="颈至股", cr="颈至桡", ca="颈至踝", cb="颈至肱", bf="肱至股",
             br="肱至桡", ba="肱至踝", rf="桡至股", ra="桡至踝", fa="股至踝")
keys = sorted(signed, key=lambda s: -float(signed[s]["max_change_pct"]))
y = np.arange(len(keys))
a = panel(.154, .201, .35, .455)
a.set_xlim(0, 28)
a.set_ylim(len(keys)-.5, -.5)
a.set_yticks(y, labels=[names[k] for k in keys])
a.set_xticks([0, 5, 10, 15, 20, 25], labels=["0", "5%", "10%", "15%", "20%", "25%"])
for j, k in enumerate(keys):
    value = float(signed[k]["max_change_pct"])
    color = amber if value > 10 else green
    a.barh(j, value, height=.5, color=color)
    a.text(value+.43, j, f"{value:.1f}%", va="center", color=color)
r = panel(.678, .38, .255, .239)
r.set_xlim(7.5, 15.3)
r.set_xticks([8, 10, 12, 14], labels=["8", "10", "12", "14 m/s"])
r.set_ylim(-.62, 1.58)
r.set_yticks([1, 0], labels=[f"导出起点\n{1000*difference(False):.3f} ms",
                            f"有符号起点\n{1000*difference(True):.3f} ms"])
for j, c in [(1, amber), (0, green)]:
    lag = difference(j == 0)
    lo, center, hi = [.0775/(lag+s) for s in (.001, 0, -.001)]
    r.plot([lo, hi], [j, j], lw=4.5, solid_capstyle="round", color=c, alpha=.47)
    r.scatter(center, j, s=67, facecolor=c, edgecolor="white", zorder=3)
    r.text(center, j+.24, f"{center:.2f} m/s", ha="center", color=c, weight="bold")
fig.text(.569, .266, "横线为另加 ±1 ms 相对时差后的范围。", color=muted)
gap = 1000*(difference(True)-difference(False))
change = 100*(1-difference(False)/difference(True))
fig.text(.569, .216, f"仅改起点就让时差增加 {gap:.0f} ms，波速降低 {change:.2f}%。", color=ink, size=11)
fig.text(.048, .067, f"PWDB v0.2.0  ·  {int(total['subjects']):,} 个模拟个体，各含 11 条路径。"
         f"至少一种可行起点使 {int(total['changed_any']):,} 组时差改变，其中 {int(total['over_10pct']):,} 组波速变化超过 10%。",
         color=muted, size=10.4)
save_plot(fig, dest, 112)
