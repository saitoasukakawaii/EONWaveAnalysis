"""Plot matched ADAN56 records. Input is the full validate_adan56.py run."""
from pathlib import Path
import sys

import matplotlib as mpl
from validation_plot import chinese_font, save_plot
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
import numpy as np

from adan56 import fixture, methods, read, sites

run, dest = map(Path, sys.argv[1:])
navy, muted, grid = "#132F43", "#415C70", "#DBE4EC"
font = chinese_font()
mpl.rcParams.update({"font.family": [font, "DejaVu Sans", "sans-serif"], "font.size": 10,
                     "axes.unicode_minus": False, "text.color": navy, "axes.labelcolor": muted,
                     "xtick.color": muted, "ytick.color": muted, "svg.fonttype": "none",
                     "svg.hashsalt": "eon-adan56"})
models = (("fixed27", "参考截面", "#AD5629", "--", "s"),
          ("mean27", "平均压力下的截面", "#6256AC", "-.", "^"),
          ("second27", "平均压力与二阶修正", "#007668", "-", "o"))
traces = {k: read(run/(k+".csv")) for k, *_ in models}
traces["FVM"] = read(fixture/"FVM.csv")
errors = {(r["model"], r["id"], r["field"]): float(r["rms_pct"])
          for r in read(run/"sites.csv") if r["reference"] == "FVM"}
avg = {(r["model"], r["reference"], r["field"]): float(r["mean_rms_pct"]) for r in read(run/"summary.csv")}
labels = ("主动脉弓 I", "胸主动脉 III", "腹主动脉 V", "右颈总动脉", "右肾动脉", "右髂总动脉",
          "右颈内动脉", "右桡动脉", "右髂内动脉", "右骨间后动脉", "右股动脉 II", "右胫前动脉")
fig = plt.figure(figsize=(12., 11.6))
fig.text(.065, .95, "ADAN56 管网的二阶修正与远端误差", fontsize=21, weight="bold")
fig.text(.065, .916, "同一条入口波形、31 个 RCR 负载和 64 次谐波。每个原始子段分为 27 片，逐点比较第 10 拍。", fontsize=11, color=muted)
handles = [Line2D([], [], label="公开 FVM", color=navy, lw=2.)]
handles += [Line2D([], [], label=label, color=color, ls=style, marker=marker, ms=5, lw=1.7)
            for _, label, color, style, marker in models]
fig.legend(handles=handles, loc="center left", bbox_to_anchor=(.056, .882), ncol=4, frameon=False,
           handlelength=3.7, columnspacing=2.2)


def axes(x, y, height, direction="y"):
    a = fig.add_axes((x, y, .355, height))
    a.grid(axis=direction, lw=.8, color=grid)
    a.set_axisbelow(True)
    a.spines[["left", "top", "right"]].set_visible(False)
    a.spines["bottom"].set_color(grid)
    a.tick_params(length=0, pad=5)
    return a


for j, (f, name, field, unit) in enumerate((("p", "压力", "54_kpa", "kPa"), ("q", "流量", "54_ml_s", "mL/s"))):
    x = .145+.453*j
    ax = axes(x, .667, .155)
    ax.set_title("右胫前动脉"+name+" ("+unit+")", loc="left", fontsize=12, weight="bold", pad=10)
    for key, _, color, style, _ in (("FVM", "", navy, "-", ""), *models):
        rows = traces[key]
        ax.plot([1000*float(r["t"]) for r in rows], [float(r[field]) for r in rows],
                ls=style, lw=2.2 if key == "FVM" else 1.5, color=color)
    ax.set(xlim=(0, 1000), xticks=range(0, 1001, 200), xlabel="周期内时间 (ms)")
    ax = axes(x, .318, .24, "x")
    ax.set_title(name+"相对 FVM 的 RMS 误差 (%)", loc="left", fontsize=12, weight="bold", pad=12)
    y = np.arange(len(labels))
    for index in range(1, len(labels), 2):
        ax.axhspan(index-.5, index+.5, color="#F2F6F8", zorder=-1)
    for i, (key, _, color, _, marker) in enumerate(models):
        ax.scatter([errors[key, k, f] for k in sites], y+.20*(i-1), marker=marker, s=35, color=color,
                   edgecolors="white", lw=.6)
    ax.set(yticks=y, yticklabels=labels if not j else [], ylim=(11.5, -.5), xlim=(0, 15 if j else 9))
    ax.set_xticks(range(0, 16, 3) if j else range(10))
    ax = axes(x, .113, .117)
    ax.set_title("采用不同参照时的十二点平均"+name+"误差 (%)", loc="left", fontsize=12, weight="bold", pad=12)
    y = np.arange(len(methods))
    for i, (key, _, color, _, marker) in enumerate(models):
        ax.scatter(y+.17*(i-1), [avg[key, method, f] for method in methods],
                   marker=marker, s=40, color=color, edgecolors="white", lw=.6)
    ax.set(xticks=y, xticklabels=methods, ylim=(0, 7.1 if j else 3.6))
fig.text(.065, .054, "各算法为独立的数值参照。二阶修正在五组对照中降低了平均误差，与 STM 对照时两项平均误差均略升。", color=muted)
fig.text(.065, .028, "数据来源   Boileau 等 (2015)   /   Benchmark 6   /   Figshare 1586944 v1", fontsize=9, color=muted)
save_plot(fig, dest, 135)
