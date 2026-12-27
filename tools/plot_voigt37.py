"""Keep wall choice separate from order and from the clock used for B5."""
from pathlib import Path
from statistics import mean
import sys

import matplotlib as mpl
from matplotlib import pyplot as plt
import numpy as np

from validate_graph9 import rows
from validation_plot import chinese_font, save_plot

base, dest = map(Path, sys.argv[1:])
clock = [r for r in rows(base/"voigt37-window.csv") if r["field"] == "q" and r["lo"] == "5"]
spec = [r for r in rows(base/"voigt37-bands.csv") if r["field"] == "q" and r["lo"] == "5"
        and r["model"] == "third"]
time = [r for r in rows(base/"voigt37-sites.csv") if r["slices"] == "27" and r["field"] == "q"
        and r["wall"] == "voigt" and r["profile"] == "9" and r["harmonics"] == "60" and r["shift_ms"] == "0"]
names = {"10": "主动脉弓 II", "17": "胸主动脉 II", "11": "左锁骨下动脉 I", "29": "右髂股动脉 II",
         "14": "左尺动脉", "34": "右胫前动脉", "7": "右尺动脉", "20": "脾动脉"}
ids = list(names)
ink, sub, grid, pine, rust, blue = "#142E43", "#405972", "#D8E5EB", "#007468", "#AC481B", "#386491"
mpl.rcParams.update({"font.family": [chinese_font(), "DejaVu Sans", "sans-serif"],
                     "font.size": 10.5, "axes.unicode_minus": False, "text.color": ink,
                     "axes.labelcolor": sub, "xtick.color": sub, "ytick.color": sub,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
                     "axes.spines.bottom": False, "svg.hashsalt": "voigt37"})
fig = plt.figure(figsize=(13.9, 7.1))
fig.text(.036, .911, "37 段硅胶管网   /   八处流量与实验的差异", fontsize=19, weight="bold")
fig.text(.037, .86, "每段 27 片，入口保留 20 次谐波，响应保留 60 次。各站按原始时钟比较，未调整相位。", color=sub)
fig.text(.037, .785, "A    整拍 RMS 误差 (%)", fontsize=13, weight="bold")
fig.text(.383, .785, "B    高频幅值误差 (%)", fontsize=13, weight="bold")
fig.text(.695, .785, "C    高频误差改变量（百分点）", fontsize=13, weight="bold")
fig.text(.037, .742, "Voigt 管壁，按实测流量峰值归一化", color=sub)
fig.text(.383, .742, "三阶，第 5–20 次，按实测基频幅值归一化", color=sub)
fig.text(.695, .742, "三阶，Voigt 减弹性。负值表示误差下降。", color=sub)


def series(data, field, by=None, value=None):
    d = {r["id"]: float(r[field]) for r in data if not by or r[by] == value}
    v = [d[i] for i in ids]
    return np.array(v+[mean(v)])


y = np.arange(len(names)+1)
a, b, c = [fig.add_axes([left, .226, width, .437]) for left, width in ((.143, .194), (.383, .253), (.695, .257))]
for ax in (a, b, c):
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=grid)
    ax.set_ylim(8.55, -.55)
    ax.tick_params(length=0)
    ax.set_yticks(y, labels=list(names.values())+["八处均值"] if ax is a else [])
    ax.axhspan(7.54, 8.5, color="#ECF5F5", zorder=0)
    for j in y[:7]:
        ax.axhline(j+.5, color="#E9EFF2", lw=.8)
lin, cubic = [series(time, "rms_pct", "model", m) for m in ("linear", "third")]
elastic, voigt = [series(spec, "amplitude_mae_pct", "wall", w) for w in ("elastic", "voigt")]
a.set(xlim=(0, 26), xticks=[0, 5, 10, 15, 20, 25])
a.barh(y-.16, lin, height=.26, color=blue, label="线性")
a.barh(y+.16, cubic, height=.26, color=pine, label="三阶")
b.set(xlim=(0, 15), xticks=[0, 3, 6, 9, 12, 15])
b.hlines(y, elastic, voigt, color="#ABC2CC", lw=2)
b.scatter(elastic, y, s=40, color=rust, marker="s", label="弹性", zorder=3)
b.scatter(voigt, y, s=40, color=pine, marker="o", label="Voigt", zorder=3)
c.set(xlim=(-12.5, 4.5), xticks=[-12, -8, -4, 0, 4])
c.axvline(0, lw=1.4, color=sub)
low, high = [series(clock, k+"_delta_pp") for k in ("min", "max")]
c.hlines(y, low, high, lw=4, color="#9BB9CA", label="缺测影响范围")
c.scatter(voigt-elastic, y, color=ink, marker="D", s=35, zorder=3, label="原时钟拟合")
for ax in (a, b, c):
    ax.legend(loc="center", bbox_to_anchor=(.5, 1.09), ncol=2, frameon=False, handlelength=1.4,
              columnspacing=1.35, handletextpad=.55)
fig.text(.037, .119, "C 的横线按 827 个毫秒相位计算。允许未覆盖相位的值在该站实测范围内任意变化，重叠处取首次观测。", color=sub)
fig.text(.037, .068, "菱形来自原时间戳上的 20 阶最小二乘。两种算法使用的时钟不同，横线不表示置信区间。", color=sub)
save_plot(fig, dest, 102)
