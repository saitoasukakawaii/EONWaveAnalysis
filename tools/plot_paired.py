"""Plot coarse and refined compatibility sets from the paired validation tables."""
import csv
from pathlib import Path
import sys

import matplotlib as mpl
from validation_plot import chinese_font, save_plot
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt

source = Path(__file__).resolve().parents[1]/"validation"
dest = Path(sys.argv[1])


def data(name):
    with (source/f"paired-{name}.csv").open() as stream:
        return list(csv.DictReader(stream))


font = chinese_font()
ink, grey, grid = "#142E43", "#445F73", "#D9E4EA"
teal, orange, light = "#007C72", "#BC5125", "#F2F6F9"
mpl.rcParams.update({"font.family": [font, "DejaVu Sans", "sans-serif"], "font.size": 10,
                     "axes.unicode_minus": False, "text.color": ink, "axes.labelcolor": grey,
                     "xtick.color": grey, "ytick.color": grey, "svg.fonttype": "none",
                     "svg.hashsalt": "paired-grid"})
fig = plt.figure(figsize=(12.4, 7.6))
fig.text(.055, .93, "双腔破口能定位到多细？", fontsize=21, weight="bold")
fig.text(.055, .882, "非线性时域模型生成整拍观测。固定每个通道的误差限，比较不同阻力、膜片顺应性和孔口压降假设。", fontsize=11, color=grey)


def styles(ax):
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, pad=6)


coarse = {(r["case"], r["family"], r["layout"]): r for r in data("selection")
          if r["refinement"] == "4" and float(r["tolerance"]) == 1}
fig.text(.055, .792, "A   哪些粗网格位置能解释同一组波形？", weight="bold", fontsize=12)
fig.text(.055, .747, "真值 198 mm。灰点为排除项，橙色表示唯一候选落在错误位置。", color=grey, fontsize=9)
ax = fig.add_axes((.19, .47, .245, .25))
styles(ax)
labels = ("线性 · 双通道", "两种压降 · 单通道", "两种压降 · 双通道", "两种压降 · 四通道", "两种压降 · 五通道")
positions = ("12", "14", "16", "18", "absent")
for i, (family, layout) in enumerate([("linear", "paired"), ("combined", "inlet"),
                                      ("combined", "paired"), ("combined", "extended"),
                                      ("combined", "augmented")]):
    row = coarse["orifice", family, layout]
    for j, site in enumerate(positions):
        ax.scatter(j, i, s=59, facecolors=grid, edgecolors="none")
        if site in row["compatible_sites"].split("|"):
            color = orange if row["accepted_site"] and site != "16" else teal
            ax.scatter(j, i, s=91, color=color, zorder=3)
ax.set(xticks=range(5), xticklabels=["150", "174", "198", "222", "无"],
       yticks=range(5), yticklabels=labels, ylim=(4.5, -.5), xlim=(-.5, 4.5))
fig.text(.055, .353, "B   近端净交换体积对破口离散方式敏感", weight="bold", fontsize=12)
rows = [r for r in data("coupling") if int(r["cells"]) in (80, 100) and float(r["amplitude"]) == .01]
values = [float(rows[0]["point_limit_m3"])*1.e6]
for coupling, order in [("node", "2"), ("cell", "2"), ("cell", "1")]:
    values.append(next(float(r["scaled_volume_m3"])*1.e6 for r in rows if r["coupling"] == coupling
                       and r["order"] == order))
ax = fig.add_axes((.18, .145, .255, .177))
styles(ax)
ax.set(yticks=range(4), yticklabels=["点连接解析值", "节点 · 二阶", "单元源项 · 二阶", "单元源项 · 一阶"],
       xticks=[], xlim=(0, .59), ylim=(3.55, -.55))
ax.barh(range(4), values, height=.53, color=[ink, teal, "#7699B1", "#7699B1"])
for j, v in enumerate(values):
    ax.text(v+.014, j, f"{v:.4f}", va="center", fontsize=9)
fig.text(.53, .792, "C   十组新增算例在 2.4 mm 网格上的候选范围", weight="bold", fontsize=12)
handles = [Line2D([], [], marker="o", ls="none", color=teal, label="加密后仍相容", ms=5),
           Line2D([], [], marker="D", ls="none", markerfacecolor="white", color=orange,
                  markeredgewidth=1.5, label="粗网格唯一候选", ms=6),
           Line2D([], [], marker="|", ls="none", color=ink, label="真实位置", ms=13, markeredgewidth=2)]
fig.legend(handles=handles, loc="center left", bbox_to_anchor=(.515, .738), ncol=3, frameon=False,
           handletextpad=.35, columnspacing=1.35, fontsize=9.5)
fine = {r["case"]: r for r in data("challenge-fine") if float(r["tolerance"]) == 1}
truth = {r["case"]: int(r["position_mm"]) for r in data("challenge-truth") if float(r["rd_factor"]) == 1}
ax = fig.add_axes((.562, .18, .392, .515))
styles(ax)
for j, (case, x) in enumerate(truth.items()):
    if not j % 2:
        ax.axhspan(j-.5, j+.5, color=light, zorder=-2)
    values = list(map(float, fine[case]["positions_mm"].split("|")))
    winner = 12*int(coarse[case, "combined", "augmented"]["accepted_site"])+6
    ax.scatter(values, [j]*len(values), s=18, color=teal, edgecolors="none", zorder=3)
    ax.scatter(winner, j, marker="D", facecolors="white", edgecolors=orange, linewidths=1.6, s=52, zorder=4)
    ax.scatter(x, j, marker="|", color=ink, linewidths=2., s=195, zorder=5)
ax.set(yticks=range(len(truth)), yticklabels=[f"{j+1:02}" for j in range(len(truth))],
       xticks=range(138, 235, 12), ylim=(9.5, -.5), xlim=(134, 235), xlabel="远端开口距入口的距离 (mm)")
ax.grid(axis="x", color=grid, lw=.8)
fig.text(.055, .078, "A、C 采用每腔 80 个单元的节点模型。另两组改变下游负载的算例均未通过误差限，未在 C 中绘出。", color=grey, fontsize=9.5)
fig.text(.055, .042, "B 的单位为 mL。入口流量取原振幅的 1%，再将每拍净体积除以 0.01。所有位置与流量均来自合成算例。", color=grey, fontsize=9.5)
save_plot(fig, dest, 138)
