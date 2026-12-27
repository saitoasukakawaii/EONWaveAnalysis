"""Plot convergence and station-specific errors for the archived nine-artery network."""
from pathlib import Path
import sys

import matplotlib as mpl
from matplotlib import pyplot as plt
from matplotlib.ticker import NullFormatter
import numpy as np

from validate_graph9 import rows
from validation_plot import chinese_font, save_plot

base, dest = map(Path, sys.argv[1:])
beats = rows(base/"jcj9-beats.csv")
sites = rows(base/"jcj9-sites.csv")
ink, sub, grid, blue, pine, rust = "#142E43", "#425970", "#D8E5EB", "#38679B", "#007468", "#B65022"
mpl.rcParams.update({"font.family": [chinese_font(), "DejaVu Sans", "sans-serif"],
                     "font.size": 10.5, "axes.unicode_minus": False, "text.color": ink,
                     "axes.labelcolor": sub, "xtick.color": sub, "ytick.color": sub,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
                     "axes.spines.bottom": False, "svg.hashsalt": "jcj9"})
fig = plt.figure(figsize=(13, 6.6))
fig.text(.048, .919, "九段动脉的周期收敛与流量误差", fontsize=19, weight="bold")
fig.text(.049, .862, "原始入口波形与归档 RCR 负载    /    1 s 周期    /    外压 7,332.71 Pa    /    各段中点同步比较", color=sub)
a = fig.add_axes([.095, .222, .337, .459])
b = fig.add_axes([.64, .222, .317, .459])
fig.text(.05, .778, "A    冷启动后，压力相差多少", fontsize=13, weight="bold")
fig.text(.513, .778, "B    九处流量相对误差", fontsize=13, weight="bold")
for k, label, color, yshift in (("last_p", "与第 68 拍比", rust, 1.15), ("previous_p", "与上一拍比", blue, .71)):
    t = np.array([int(r["beat"]) for r in beats[1:40]])
    err = np.array([float(r[k])*100 for r in beats[1:40]])
    a.plot(t, err, color=color, lw=2.35, label=label)
    a.scatter([10], [err[8]], color=color, s=34, zorder=4)
    a.text(11 if k == "last_p" else 9.5, err[8]*yshift, f"{err[8]:.2f}%", color=color,
           ha="left" if k == "last_p" else "right")
a.legend(frameon=False, loc="upper left", bbox_to_anchor=(-.01, 1.12), ncol=2, borderaxespad=0)
a.axhline(1, color=sub, lw=.9, ls="--")
for i, c in ((14, blue), (20, rust)):
    a.plot([i, i], [.006, 1], color=c, lw=1, ls=":")
    a.text(i, .003, str(i), ha="center", color=c)
a.set(xlim=(1, 40.5), yscale="log", ylim=(.002, 100), xlabel="心动周期序号", ylabel="九点合并压力相对 L² 误差 (%)")
a.set_yticks([.01, .1, 1, 10, 100], labels=["0.01", "0.1", "1", "10", "100"])
a.set_xticks([2, 5, 10, 15, 20, 25, 30, 35, 40])
a.grid(axis="y", color=grid)
a.tick_params(which="both", length=0)
labels = dict(AscendingAorta="升主动脉", AorticArchA="主动脉弓 A", Brachiocephalic="头臂干",
              AorticArchB="主动脉弓 B", LeftCommonCarotid="左颈总动脉", ThoracicAortaA="胸主动脉 A",
              ThoracicAortaB="胸主动脉 B", Intercostals="肋间动脉", LeftSubclavian="左锁骨下动脉")
names = list(labels)
data = {key: np.array([100*float(next(r["q"] for r in sites if r["model"] == key and r["id"] == s))
                        for s in names]) for key in ("mean", "quadratic", "cubic")}
y = np.arange(len(names))
b.set(xscale="log", ylim=(8.7, -.8), xlim=(.012, 8), xlabel="整拍流量相对 L² 误差 (%)")
b.set_xticks([.02, .05, .1, .2, .5, 1, 2, 5], labels=["0.02", "0.05", "0.1", "0.2", "0.5", "1", "2", "5"])
b.xaxis.set_minor_formatter(NullFormatter())
b.set_yticks(y, labels=list(labels.values()))
b.tick_params(which="both", length=0)
b.grid(axis="x", color=grid)
b.set_axisbelow(True)
b.hlines(y, data["cubic"], data["mean"], color="#B9CCD3", lw=1.8)
for key, color, marker, label in (("mean", rust, "o", "平均压力线性解"),
                                   ("quadratic", blue, "s", "二阶"), ("cubic", pine, "D", "三阶")):
    b.scatter(data[key], y, label=label, c=color, marker=marker, s=35, zorder=3)
b.legend(frameon=False, loc="upper left", bbox_to_anchor=(-.03, 1.12), ncol=3, handletextpad=.2,
         borderaxespad=0, columnspacing=1.1)
fig.text(.05, .068, "A    原网格共 606 个单元。首次低于 1% 分别在第 14 和 20 拍。", color=sub, fontsize=9.6)
fig.text(.513, .068, "B    129 片 / 段，保留 96 阶。参照为 815 个单元的非线性时域解。", color=sub, fontsize=9.6)
save_plot(fig, dest, 110)
