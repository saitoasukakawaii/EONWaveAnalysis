"""Recreate the harmonic balance convergence and reference comparison figure."""
from pathlib import Path
import sys

import matplotlib as mpl
from matplotlib import pyplot as plt
import numpy as np

from validate_graph9 import rows
from validation_plot import chinese_font, save_plot

source, dest = map(Path, sys.argv[1:])
bands = [x for x in rows(source/"balance-band.csv") if x["amplitude_m_s"] == "0.6"]
steps = [x for x in rows(source/"balance-grid.csv") if x["field"] == "q"]
adan = [x for x in rows(source/"balance56-scores.csv") if x["slices"] == "27" and x["field"] == "q"]
silicone = [x for x in rows(source/"balance37-changes.csv") if x["slices"] == "27"
            and x["wall"] == "voigt" and x["harmonics"] == "60" and x["field"] == "q"]
ink, sub, grid = "#142E43", "#425970", "#D8E5EB"
green, blue, rust = "#007468", "#396592", "#AB471B"
mpl.rcParams.update({"font.family": [chinese_font(), "DejaVu Sans", "sans-serif"],
                     "font.size": 10.2, "axes.unicode_minus": False, "text.color": ink,
                     "axes.labelcolor": sub, "xtick.color": sub, "ytick.color": sub,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
                     "axes.spines.bottom": False, "svg.hashsalt": "wave-balance"})
fig = plt.figure(figsize=(13.1, 9.8))
fig.text(.047, .945, "谐波平衡解的流量误差", fontsize=20, weight="bold")
fig.text(.048, .903, "A、B 对照非线性时域直管解，C 对照六种独立数值解，D 对照八站实测。各面板的归一化方法见图注。", color=sub)
for x, y, label, note in (
        (.048, .844, "A    保留更多谐波后，整拍误差趋于稳定", "1,281 个单元，每拍 40,992 步。误差按三处参考流量的总能量归一化。"),
        (.535, .844, "B    固定空间网格，减小时间步未必减小差异", "频域保留 48 次谐波。三条曲线分别固定时域计算每拍的步数。"),
        (.048, .426, "C    ADAN56 各算法参照下的平均 RMS 误差 (%)", "12 个动脉中点，每段 27 片。入口与响应均保留 64 次谐波。"),
        (.535, .426, "D    硅胶管网各站 RMS 误差的变化（百分点）", "谐波平衡减线性。两者均采用 Voigt 壁、20 阶入口和 60 阶响应。")):
    fig.text(x, y, label, fontsize=12.6, weight="bold")
    fig.text(x, y-.033, note, color=sub, fontsize=9.5)
a = fig.add_axes([.098, .555, .375, .188])
h = [int(r["harmonics"]) for r in bands]
for name, color, marker, label in (("q_pct", green, "o", "整拍"), ("q_band_pct", blue, "s", "带内"),
                                    ("q_tail_pct", rust, "^", "未保留频率")):
    a.plot(h, [float(r[name]) for r in bands], color=color, marker=marker, ms=4.4, label=label,
           lw=2.2 if name == "q_pct" else 1.5, ls="-" if name == "q_pct" else "--")
a.set(xscale="log", yscale="log", ylim=(3e-7, 14), xlabel="最高谐波次数", ylabel="相对二范数 (%)")
a.set_xticks([4, 6, 8, 12, 16, 24, 32, 48], labels="4 6 8 12 16 24 32 48".split())
a.set_yticks([1., .01, .0001, 1e-6], labels=["1", "0.01", "0.0001", "0.000001"])
b = fig.add_axes([.594, .555, .36, .188])
for n, color, marker in ((40992, green, "o"), (81984, blue, "s"), (163968, rust, "^")):
    selected = [r for r in steps if int(r["steps"]) == n]
    cells = [int(r["cells"]) for r in selected]
    b.plot(cells, [float(r["full_pct"]) for r in selected], color=color, marker=marker,
           ms=5, lw=1.7, label=f"{n:,} 步")
b.set(xscale="log", yscale="log", ylim=(.0025, .15), xlabel="时域网格单元数", ylabel="整拍相对二范数 (%)")
b.set_xticks(cells, labels=[str(c) for c in cells])
b.set_yticks([.003, .01, .03, .1], labels=["0.003", "0.01", "0.03", "0.1"])
for panel in (a, b):
    panel.legend(frameon=False, loc="lower left", bbox_to_anchor=(-.025, 1.005), ncol=3,
                 fontsize=9.5, columnspacing=1.4, handlelength=1.8)
    panel.grid(axis="y", color=grid)
    panel.minorticks_off()
c = fig.add_axes([.102, .128, .37, .194])
methods = list(dict.fromkeys(r["reference"] for r in adan))
for j, (name, color, marker, label) in enumerate((("second", blue, "s", "二阶"),
                                                 ("third", rust, "D", "三阶"),
                                                 ("balance", green, "o", "谐波平衡"))):
    vals = [float(r["mean_rms_pct"]) for r in adan if r["model"] == name]
    c.scatter(vals, np.arange(len(methods))+(j-1)*.16, color=color, marker=marker, s=31, label=label)
c.set_yticks(range(len(methods)), labels=methods)
c.set(xlim=(0, np.ceil(max(float(r["mean_rms_pct"]) for r in adan))), ylim=(5.6, -.6))
c.legend(frameon=False, loc="lower left", bbox_to_anchor=(-.035, 1.005), ncol=3,
         fontsize=9.5, columnspacing=1.4, handletextpad=.35)
c.grid(axis="x", color=grid)
d = fig.add_axes([.658, .128, .292, .194])
labels = {"AorticArchII": "主动脉弓 II", "ThoracicAortaII": "胸主动脉 II",
          "LSubclavianI": "左锁骨下动脉 I", "RIliacFemoralII": "右髂股动脉 II",
          "LUlnar": "左尺动脉", "RAnteriorTibial": "右胫前动脉", "RUlnar": "右尺动脉",
          "Splenic": "脾动脉"}
differences = sorted(((float(r["rms_change_pp"]), float(r["h1_pp"])+float(r["h2_4_pp"]),
                       labels[r["site"]]) for r in silicone), reverse=True)
for i, (diff, low, name) in enumerate(differences):
    d.barh(i, diff, height=.5, color="#E3A37C", label="整拍误差变化" if not i else None)
    d.scatter(low, i, color=ink, marker="D", edgecolor="white", linewidth=.7, zorder=3,
              s=31, label="第 1–4 次谐波的贡献" if not i else None)
    d.text(max(diff, low)+.026, i, f"{diff:+.3f}", va="center", fontsize=9.4)
d.legend(frameon=False, loc="lower left", bbox_to_anchor=(-.175, 1.005), ncol=2,
         fontsize=9.5, columnspacing=1.4, handletextpad=.45)
d.set_yticks(range(len(labels)), labels=[name for _, _, name in differences])
d.set(xlim=(0, .96), ylim=(7.6, -.6))
d.grid(axis="x", color=grid)
for panel in (a, b, c, d):
    panel.tick_params(which="both", length=0, pad=6)
    panel.set_axisbelow(True)
fig.text(.048, .054, "A、B 采用 +0.60 m/s 双频激励。C、D 按各站参照流量峰值归一化并保留原始时钟，D 中正值表示误差增大。", color=sub)
save_plot(fig, dest, 120)
