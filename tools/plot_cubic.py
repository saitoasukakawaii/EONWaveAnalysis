"""Compare retained orders, reference choices and drive bandwidth."""
from pathlib import Path
from statistics import mean
import sys

import matplotlib as mpl
from matplotlib.patches import Rectangle
from matplotlib import pyplot as plt
import numpy as np

from validate_graph9 import rows
from validation_plot import chinese_font, save_plot

base, dest = map(Path, sys.argv[1:])
elastic = [r for r in rows(base/"cubic-elastic.csv") if int(r["slices"]) == 27]
adan = [r for r in rows(base/"cubic-adan56.csv") if r["field"] == "q"]
bands = [r for r in rows(base/"cubic-bandwidth.csv") if r["drive_bins"] == r["output_bins"]]
ink, sub, grid, pine, rust, blue = "#142E43", "#425970", "#D8E5EB", "#007468", "#AA461A", "#396592"
mpl.rcParams.update({"font.family": [chinese_font(), "DejaVu Sans", "sans-serif"],
                     "font.size": 10.5, "axes.unicode_minus": False, "text.color": ink,
                     "axes.labelcolor": sub, "xtick.color": sub, "ytick.color": sub,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
                     "axes.spines.bottom": False, "svg.hashsalt": "cubic"})
fig = plt.figure(figsize=(12.9, 8.5))
fig.text(.048, .928, "三阶修正对公开基准误差的影响", fontsize=19, weight="bold")
fig.text(.049, .88, "Boileau 等（2015）  /  参考解、测点和入口频带分别比较  /  RMS 按论文分母归一化", color=sub)
fig.text(.049, .816, "A    三阶减二阶的 RMS 误差（百分点）", fontsize=13, weight="bold")
fig.text(.049, .778, "负值表示误差下降", color=pine)
fig.text(.19, .778, "正值表示误差上升", color=rust)
a = fig.add_axes([.048, .096, .384, .649])
a.set_axis_off()
a.set(xlim=(0, 4.5), ylim=(17.5, -1.2))
labels = ("颈总动脉", "胸主动脉", "主动脉中点", "分叉母段末端", "髂动脉中点")
names = dict(p_kpa="压力", q_ml_s="流量", dr_mm="半径增量", dp_kpa="压降")
for left, title in zip((0, 1.27, 2.9, 3.96), ("位置", "指标", "FVM", "三维解")):
    a.text(left, -.98, title, ha="left" if left < 2 else "center", va="center", weight="bold")
for j, ref in enumerate(("FVM", "3D")):
    data = [r for r in elastic if r["reference"] == ref]
    seq = [(r["benchmark"], r["site"]) for r in data]
    for i, r in enumerate(data):
        if not j:
            if not i or seq[i] != seq[i-1]:
                a.axhline(i-.5, color=grid, lw=1)
                a.text(0, i, labels[list(dict.fromkeys(seq)).index(seq[i])], va="center", weight="bold")
            a.text(1.27, i, names[r["field"]], va="center", color=sub)
        diff = float(r["third_pct"])-float(r["second_pct"])
        tone = pine if diff < 0 else rust
        xpos = 2.9+1.06*j
        a.add_patch(Rectangle((xpos-.516, i-.46), 1.032, .92, color=tone, ec="none",
                              alpha=.045+.14*min(1., abs(diff)/.1)))
        a.text(xpos, i, f"{diff:+.4f}", color=tone, va="center", ha="center")
a.axhline(16.5, color=grid, lw=1)

fig.text(.508, .816, "B    ADAN56 的 12 处流量平均 RMS 误差 (%)", fontsize=13, weight="bold")
b = fig.add_axes([.567, .517, .376, .225])
refs = list(dict.fromkeys(r["reference"] for r in adan))
y = np.arange(len(refs))
two, three = [[mean(float(r[k+"_pct"]) for r in adan if r["reference"] == ref)
               for ref in refs] for k in ("second", "third")]
b.hlines(y, two, three, color="#BACBD2", lw=1.8)
b.scatter(two, y, marker="s", s=35, color=blue, label="二阶", zorder=3)
b.scatter(three, y, marker="D", s=35, color=rust, label="三阶", zorder=3)
b.set(xlim=(1.5, 4.6), ylim=(5.6, -.6))
b.set_yticks(y, labels=refs)
b.legend(loc="upper left", bbox_to_anchor=(-.03, 1.22), frameon=False, ncol=2, handletextpad=.2)
b.tick_params(length=0)
b.grid(axis="x", color=grid)
b.set_axisbelow(True)
fig.text(.508, .415, "C    ADAN56 流量与 FVM 的平均 RMS 误差 (%)", fontsize=13, weight="bold")
d = fig.add_axes([.546, .177, .407, .187])
for key, sigma, color, marker, label in (("second", 0, blue, "s", "二阶"),
                                       ("third", 0, rust, "D", "三阶"),
                                       ("third", 5, pine, "o", "三阶，入口平滑 5 ms")):
    group = [r for r in bands if float(r["sigma_ms"]) == sigma and int(r["drive_bins"]) >= 32]
    d.plot([int(r["drive_bins"]) for r in group], [float(r[key+"_q_pct"]) for r in group],
           color=color, marker=marker, lw=2, ms=5.5, label=label)
d.set(xscale="log", xlim=(30, 530), ylim=(0, 7), xlabel="入口与输出共同保留的最高谐波次数")
d.set_xticks([32, 64, 128, 256, 499], labels=["32", "64", "128", "256", "499"])
d.set_yticks([0, 2, 4, 6])
d.tick_params(which="both", length=0)
d.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
d.grid(axis="y", color=grid)
d.legend(frameon=False, loc="upper left", handlelength=1.5, ncol=1, fontsize=9.3)
fig.text(.049, .057, "A、B 每段 27 片，B 保留 64 阶。C 每段 9 片，平滑只用于敏感性分析，未改动公开参照。", color=sub)
save_plot(fig, dest, 110)
