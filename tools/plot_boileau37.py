"""Plot the eight-site B5 comparison using output from validate_boileau37.py."""
import csv
from pathlib import Path
import sys

import matplotlib as mpl
from validation_plot import chinese_font, save_plot
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
import numpy as np

run, dest = map(Path, sys.argv[1:3])


def rows(name):
    with (run/(name+".csv")).open() as stream:
        return list(csv.DictReader(stream))


names = {"10": "主动脉弓 II", "17": "胸主动脉 II", "11": "左锁骨下动脉 I", "29": "右髂股动脉 II",
         "14": "左尺动脉", "34": "右胫前动脉", "7": "右尺动脉", "20": "脾动脉"}
models = [("elastic_9", "参考几何 · 弹性壁 · m = 9", "#B55324", "--", "s"),
          ("mean_voigt_9", "平均压力 · Voigt 壁 · m = 9", "#007668", "-", "o"),
          ("mean_voigt_womersley", "平均压力 · Voigt 壁 · Womersley", "#6651AE", "-.", "^")]
ink, grey, grid = "#132F43", "#405B70", "#DBE4EC"
font = chinese_font()
mpl.rcParams.update({"font.family": [font, "DejaVu Sans", "sans-serif"], "font.size": 10,
                     "axes.unicode_minus": False, "text.color": ink, "axes.labelcolor": grey,
                     "xtick.color": grey, "ytick.color": grey, "svg.fonttype": "none",
                     "svg.hashsalt": "eon-boileau37"})
traces = rows("traces")
scores = {(r["model"], r["field"], r["id"]): float(r["rms_pct"]) for r in rows("scores") if r["slices"] == "27"}
fig = plt.figure(figsize=(12.5, 9.15))
fig.text(.064, .945, "37 段硅胶管网的实测对照", fontsize=21, weight="bold")
fig.text(.064, .903, "采用公开入口流量与各测点的起始时刻。每条管段分为 27 片，所有模型使用相同的末端电阻。", fontsize=11, color=grey)
handles = [Line2D([], [], label="实验测量", linestyle="none", marker=".", markersize=8, color=ink)]
handles.extend(Line2D([], [], label=label, linestyle=style, lw=1.75, marker=marker, ms=5, color=color)
               for _, label, color, style, marker in models)
fig.legend(handles=handles, loc="center left", bbox_to_anchor=(.057, .857), ncol=4, frameon=False,
           handlelength=3.8, columnspacing=2., fontsize=10)


def style_axes(ax, direction="y"):
    ax.grid(axis=direction, color=grid, lw=.75)
    ax.set_axisbelow(True)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color(grid)
    ax.tick_params(length=0, pad=6)


for j, (field, title, unit) in enumerate((("p", "压力", "kPa"), ("q", "流量", "mL/s"))):
    x0 = .132+.46*j
    ax = fig.add_axes((x0, .565, .365, .217))
    style_axes(ax)
    ax.set_title("胸主动脉 II   "+title+" ("+unit+")", fontsize=12, loc="left", pad=10, weight="bold")
    data = sorted((r for r in traces if r["id"] == "17" and r["field"] == field),
                  key=lambda r: float(r["phase_s"]))
    t = np.array([float(r["phase_s"])*1000 for r in data])
    ax.scatter(t, [float(r["measured"]) for r in data], s=4., color=ink, alpha=.6, edgecolors="none", zorder=3)
    for model, _, color, style, _ in models:
        ax.plot(t, [float(r[model]) for r in data], color=color, ls=style, lw=1.65)
    ax.set(xticks=range(0, 801, 200), xlim=(0, 827), xlabel="入口周期内的时间 (ms)")
    ax = fig.add_axes((x0, .146, .365, .258))
    style_axes(ax, "x")
    ax.set_title(title+"相对均方根误差 (%)", loc="left", pad=12, fontsize=12, weight="bold")
    y = np.arange(8)
    for index in (1, 3, 5, 7):
        ax.axhspan(index-.5, index+.5, color="#F1F6F9", zorder=-1)
    for k, (model, _, color, _, marker) in enumerate(models):
        values = [scores[model, field, key] for key in names]
        ax.scatter(values, y+(k-1)*.205, color=color, marker=marker, s=36, edgecolors="white", lw=.6)
    ax.set(yticks=y, yticklabels=list(names.values()) if j == 0 else [], ylim=(7.5, -.5),
           xticks=range(8) if j == 0 else range(0, 31, 5), xlim=(0, 7 if j == 0 else 30))
    if not j:
        for tick in ax.get_yticklabels():
            tick.set_fontsize(9.5)

fig.text(.064, .070, "压力按每个时刻的实测压力归一化，流量按当地实测峰值归一化。各点保留原始样本，未拟合时间偏移。", color=grey)
fig.text(.064, .035, "数据来源   Matthys 等 (2007)   /   Boileau 等 (2015) Benchmark 5   /   Figshare 1586944 v1", fontsize=9, color=grey)
save_plot(fig, dest, 150)
