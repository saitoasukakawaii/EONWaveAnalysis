"""Plot the B5 observation study from three archived separation tables."""
import csv
from pathlib import Path
import sys

import matplotlib as mpl
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
import numpy as np

from validation_plot import chinese_font, save_plot

folder, dest = map(Path, sys.argv[1:])


def rows(name):
    with (folder/("separation-"+name+".csv")).open() as stream:
        return list(csv.DictReader(stream))


names = {"10": "主动脉弓 II", "17": "胸主动脉 II", "11": "左锁骨下动脉 I", "29": "右髂股动脉 II",
         "14": "左尺动脉", "34": "右胫前动脉", "7": "右尺动脉", "20": "脾动脉"}
ink, grey, grid, teal, rust, violet = "#142E43", "#425D72", "#DCE5EC", "#087968", "#B55324", "#6557AA"
mpl.rcParams.update({"font.family": [chinese_font(),"DejaVu Sans","sans-serif"], "font.size": 10,
                     "axes.unicode_minus": False, "text.color": ink, "axes.labelcolor": grey,
                     "xtick.color": grey, "ytick.color": grey, "svg.fonttype": "none",
                     "svg.hashsalt": "eon-separation"})
data = {(r["id"],r["model"]): r for r in rows("scores") if r["bound_ms"]=="5" and r["harmonics"]=="20"}


def values(field, model="voigt9"):
    return np.array([float(data[i,model][field]) for i in names])


def axes(box, title, axis="x"):
    ax = fig.add_axes(box)
    ax.set_title(title, pad=12, loc="left", weight="bold", fontsize=12)
    ax.grid(axis=axis, color=grid, lw=.7)
    ax.set_axisbelow(True)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color(grid)
    ax.tick_params(length=0, pad=6)
    return ax


fig = plt.figure(figsize=(12,9.75))
fig.text(.057,.94,"同一组压力和流量，分波结果有多敏感？", fontsize=21, weight="bold")
fig.text(.057,.899,"37 段硅胶管网实验  ·  8 个测点  ·  6,556 对样本  ·  上图各模型沿用同一平均压力下的截面和波速，保留 20 阶谐波。", color=grey, fontsize=11)
ax = axes((.157,.486,.395,.29),"A   反向压力 RMS（Pa）")
y = np.arange(len(names))[::-1]
for offset,model,color,marker,label in ((.22,"constant",rust,"s","实常数阻抗"),
                                        (0,"voigtW",violet,"^","Womersley + Voigt"),
                                        (-.22,"voigt9",teal,"o","九次剖面 + Voigt （横线为 ±5 ms 共同相对时差范围）")):
    v = values("pb_rms_pa",model)
    if model=="voigt9":
        ax.hlines(y+offset, values("min_pb_rms_pa"),values("max_pb_rms_pa"),lw=2,color=color)
    ax.plot(v, y+offset, ls="none", marker=marker, color=color, ms=5, label=label)
ax.set(yticks=y, yticklabels=list(names.values()), xticks=range(650,951,50), xlim=(623,962),ylim=(-.55,7.55))
fig.legend(*ax.get_legend_handles_labels(), loc="center left", bbox_to_anchor=(.048,.852), ncol=3, frameon=False)
ax = axes((.64,.486,.302,.29),"B   相互作用功率 / 净交流功率（%）")
v = 100*values("interaction_w")/values("net_w")
ax.axvline(0,color=grey,lw=1)
ax.barh(y,v,color=teal,height=.5)
for i,a in zip(y,v):
    ax.text(a+(-2 if a<0 else 2),i,f"{a:+.1f}",ha="right" if a<0 else "left",va="center",fontsize=9)
ax.set(xlim=(-77,31),ylim=(-.55,7.55),yticks=[],xticks=range(-60,21,20))
fig.text(.058,.408,"缺测检验",weight="bold",fontsize=15)
fig.text(.058,.373,"在两个完整周期中各移除连续 30 个样本，遍历 827 个起点。下图给出九次剖面和 Voigt 管壁下各项误差的第 95 百分位。",color=grey,fontsize=10.5)
gaps = {(r["id"],int(r["harmonics"])):r for r in rows("gaps")}
h = (10,20,40)
for x, title, key in ((.109,"C   反向压力 RMS 相对变化绝对值（%）","p95_change_pct"),
                      (.598,"D   缺口内流量 RMSE / 全拍流量标准差（%）","p95_gap_q_pct")):
    ax = axes((x,.116,.346,.165),title,"y")
    for i,c,m in (("17", ink,"o"),("34",violet,"^")):
        a = [float(gaps[i,k][key]) for k in h]
        ax.plot(h,a,color=c,marker=m,lw=1.65,ms=6)
    ax.set(xticks=h, xlim=(7,43), xlabel="保留的正谐波数",ylim=(0, .4 if key=="p95_change_pct" else 40))
fig.legend(handles=[Line2D([],[],color=c,label=names[i],marker=m) for i,c,m in (("17", ink,"o"),("34",violet,"^"))],
           loc="center left",bbox_to_anchor=(.35,.022),ncol=2, frameon=False)
save_plot(fig,dest,130)
