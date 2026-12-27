"""Illustrate a change of baseline at fixed pressure-wave landmarks."""
from pathlib import Path
import sys

import matplotlib as mpl
from matplotlib import pyplot as plt
import numpy as np

from pwdb_history import SCALE, reconstruct
from pwdb_transit import candidates, intercept, ramp, replay
from validate_graph9 import rows, project
from validation_plot import chinese_font, save_plot

base, dest = map(Path, sys.argv[1:])
cases = {r["site"]: r for r in rows(project/"examples/pwdb/transit-pressures.csv") if r["subject"] == "117"}
effects = rows(base/"pwdb-transit-sensitivity.csv")
stats = {r["site"]: r for r in effects}
source, target = [cases[k] for k in ("Carotid", "Femoral")]
x, y = [np.array([float(r[f"p{j}"]) for j in range(int(r["samples"]))]) for r in (source, target)]
rotation = candidates(x, y, float(source["onset_s"]), float(target["onset_s"]))[0]
x, y = (reconstruct(v).pressure_pa for v in (x, y))
case = replay(x, y, rotation)[0]
if not case.swapped:
    raise ValueError("expected a change of baseline")
n = min(len(x), len(y))
p, q = ramp(x[:n]), ramp(np.roll(y, case.rotated)[:n])
ink, sub, grid, pine, rust, blue = "#112F42", "#425970", "#DFE8EF", "#007468", "#B34317", "#33638C"
mpl.rcParams.update({"font.family": [chinese_font(), "DejaVu Sans", "sans-serif"],
                     "font.size": 10.5, "axes.unicode_minus": False, "text.color": ink,
                     "axes.labelcolor": sub, "xtick.color": sub, "ytick.color": sub,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
                     "axes.spines.bottom": False, "svg.hashsalt": "pwdb-transit"})
fig = plt.figure(figsize=(14, 7.3))
fig.text(.042, .924, "波足计时对压力基线的敏感性", fontsize=20, weight="bold")
fig.text(.043, .873, "PWDB v0.2.0   /   4,374 个模拟个体，11 条路径   /   固定波形、上升切线和标志点，比较两种水平基线", color=sub)
fig.text(.043, .791, "A    第 117 号个体的颈动脉与股动脉压力", fontsize=13.6, weight="bold")
fig.text(.043, .747, "虚线为上升切线。圆点用各自通道的基线，菱形用另一通道同一时刻附近的均值。", color=sub)
a = fig.add_axes([.087, .277, .47, .421])
a.set(xlim=(-31, 202), ylim=(55, 106), ylabel="对齐、去趋势后的压力 (mmHg)")
a.set_xticks([0, 40, 80, 120, 160, 200])
a.set_yticks([60, 70, 80, 90, 100])
a.tick_params(length=0)
a.grid(axis="y", color=grid)
j = np.arange(-16, 103)
times = [[], []]
for v, other, mark, color, name, label in ((p, q, case.up, blue, "颈动脉", (43, 92)),
                                           (q, p, case.down, pine, "股动脉", (83, 58.3))):
    a.plot(2*j, v[j]/SCALE, lw=2.6, color=color)
    a.text(*label, name, color=color, weight="bold")
    window = np.array([-20, 9])
    a.plot(2*(mark.slope_at+window), (mark.mean+window*mark.rise)/SCALE,
           ls=(0, (3, 2)), color=ink, lw=1.25)
    for index, level in enumerate((v, other)):
        t = 2*(mark.slope_at+intercept(mark, level))
        h = np.mean(level[(mark.trough+np.arange(-1, 2)) % n])/SCALE
        left = -28 if mark is case.up else 82
        a.hlines(h, left, t, color=ink if not index else rust, lw=1.1, alpha=.67)
        a.scatter(t, h, marker="D" if index else "o", facecolor=rust if index else ink,
                  edgecolor="white", lw=.8, s=55, zorder=4)
        times[index].append(t)
a.set_xlabel("相对上游周期起点的时间 (ms)", labelpad=6)
b = fig.add_axes([.087, .104, .47, .098])
b.set(xlim=a.get_xlim(), ylim=(-.46, 1.5))
b.set_axis_off()
for y0, row, caption, color in ((1, times[0], "同通道", ink), (0, times[1], "交叉基线", rust)):
    b.hlines(y0, *row, color=color, lw=1.5)
    b.scatter(row, [y0]*2, color=color, s=24, marker="D" if y0 == 0 else "o")
    b.text(np.mean(row), y0, f"  {caption}    {row[1]-row[0]:.2f} ms  ", va="center",
           ha="center", color=color, bbox=dict(fc="white", ec="none", pad=0))

fig.text(.611, .791, "B    上游压力单独增加 1 mmHg", fontsize=13.6, weight="bold")
fig.text(.611, .747, "仅统计固定规则下交换标志点的记录，单位 ms", color=sub)
c = fig.add_axes([.618, .282, .344, .404])
c.set_axis_off()
c.set(xlim=(0, 11), ylim=(7.68, -1.3))
for pos, label in [(0, "路径"), (3.49, "组数"), (4.33, "交叉基线的时差变化中位数")]:
    c.text(pos, -1.05, label, weight="bold", ha="right" if "组" in label else "left", va="center")
labels = dict(cf="颈–股", ca="颈–踝", bf="肱–股", ba="肱–踝", rf="桡–股", ra="桡–踝", fa="股–踝", all="合计")
for k, (key, name) in enumerate(labels.items()):
    r = stats[key]
    d = float(r["median_ms_per_mmhg"])
    if key == "all":
        c.axhspan(k-.47, k+.47, color="#EAF4F4")
    c.axhline(k-.5, lw=1, color=grid)
    c.text(0, k, name, va="center")
    c.text(3.49, k, f"{int(r['n']):,}", ha="right", va="center", color=sub)
    c.hlines(k, 4.33, 4.33+d, lw=4, color=rust)
    c.text(4.61+d, k, f"{d:.2f}", va="center", color=rust)
fig.text(.617, .207, "同通道算法的时差变化为 0。", color=pine, weight="bold", fontsize=11.6)
fig.text(.617, .154, "两处压力同时增加相同常数，两种算法都保持原时差。", color=sub)
fig.text(.043, .044, "归档对照用于追溯公开数值。上述压力偏移是控制试验，未修改原始数据，也未用于校准波速。", color=sub)
save_plot(fig, dest, 108)
