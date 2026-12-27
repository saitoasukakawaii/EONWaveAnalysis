"""Matched inlet phase, pressure drops and the numerical-reference sensitivity for B2–B4."""
from pathlib import Path
import sys

import matplotlib as mpl
from validation_plot import chinese_font, save_plot
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
import numpy as np

from validate_boileau37 import read

root, dest = map(Path,sys.argv[1:])
navy, muted, grid = "#132F43","#415C70","#DBE4EC"
orange, violet, green = "#B15427","#6656A8","#007669"
font = chinese_font()
mpl.rcParams.update({"font.family":[font,"DejaVu Sans","sans-serif"],"font.size":10,
                     "axes.unicode_minus":False,"text.color":navy,"axes.labelcolor":muted,
                     "xtick.color":muted,"ytick.color":muted,"svg.fonttype":"none","svg.hashsalt":"eon-b234"})
fig = plt.figure(figsize=(12.,11.7))
fig.text(.072,.947,"从直管压降到分叉流量",weight="bold",fontsize=21)
fig.text(.072,.915,"三个弹性算例使用公开入口与原始 RCR 参数。各模型按同一入口相位取完整一拍，以下均为数值参照。",fontsize=11,color=muted)
models = (("3D","公开三维",navy,"-",2.2),("FVM","公开一维 FVM",violet,":",2.8),
          ("mean","平均压力线性解",orange,"--",1.5),("second","二阶修正",green,"-",1.5))
handles = [Line2D([],[],label=label,color=color,ls=ls,lw=lw) for _,label,color,ls,lw in models]
fig.legend(handles=handles,loc="center left",bbox_to_anchor=(.064,.883),ncol=4,frameon=False,
           handlelength=3.,columnspacing=2.2)


def panel(x,y,title):
    ax = fig.add_axes((x,y,.38,.177))
    ax.set_title(title,loc="left",fontsize=12.5,weight="bold",pad=11)
    ax.spines[["top","right","left"]].set_visible(False)
    ax.spines["bottom"].set_color(grid)
    ax.tick_params(length=0,pad=6)
    ax.grid(axis="y",color=grid,lw=.8)
    ax.set_axisbelow(True)
    return ax


def trace(x,y,key,field,title):
    ax = panel(x,y,title)
    rows = read(root/f"{key}.csv")
    t = [float(r["t"]) for r in rows]
    for name,_,color,ls,lw in models:
        p = [float(r[name+"_"+field]) for r in rows]
        ax.plot(t,p,color=color,ls=ls,lw=lw)
    ax.set(xlim=(0,t[-1]),xlabel="入口相位 (s)")
    if field=="dp_kpa":
        ax.axhline(0,lw=.6,color=muted)


trace(.074,.638,"b2-mid","dp_kpa","B2  颈总动脉全段压降  (kPa)")
trace(.558,.638,"b3-mid","dp_kpa","B3  胸主动脉全段压降  (kPa)")
trace(.074,.368,"b4-Junction","q_ml_s","B4  分叉前母段流量  (mL/s)")
trace(.558,.368,"b4-Junction","dr_mm","B4  分叉前母段半径变化  (mm)")

ax = panel(.074,.111,"B3  参照不同，压降 RMS 误差也不同  (%)")
scores = read(root/"scores.csv")
for k,(model,label,color,*_) in enumerate(models[2:]):
    group = [r for r in scores if r["benchmark"]=="3" and r["slices"]=="27"
             and r["model"]==model and r["field"]=="dp_kpa"]
    values = [next(float(r["rms_pct"]) for r in group if r["reference"]==name) for name in ("FVM","3D")]
    bars = ax.bar(np.arange(2)+(k-.5)*.29,values,width=.27,label=label,color=color)
    ax.bar_label(bars,fmt="%.2f",padding=3,fontsize=9)
ax.set(xticks=[0,1],xticklabels=["对照公开一维 FVM","对照公开三维"],ylim=(0,9.4))
ax.legend(frameon=False,loc="upper left",fontsize=9,ncol=2)
ax = panel(.558,.111,"FVM 对三维的流量与压降 RMS 差异  (%)")
authors = read(root/"authors.csv")
ch = [("2","q_ml_s"),("2","dp_kpa"),("3","q_ml_s"),("3","dp_kpa")]
for j,(tag,label,color) in enumerate((("3D_raw","按文件首行",muted),("3D","按入口相位",violet))):
    values = [next(float(r["rms_pct"]) for r in authors if r["reference"]==tag and r["model"]=="FVM"
                   and r["benchmark"]==b and r["field"]==field) for b,field in ch]
    bars = ax.bar(np.arange(4)+(j-.5)*.34,values,width=.32,label=label,color=color)
    ax.bar_label(bars,fmt="%.2f",padding=3,fontsize=9)
ax.set(xticks=range(4),xticklabels=["B2 流量","B2 压降","B3 流量","B3 压降"],ylim=(0,37))
ax.legend(frameon=False,loc="upper left",fontsize=9,ncol=2)
fig.text(.072,.052,"每根血管 27 个子段。压降取近端减远端的静压，半径变化以舒张期为基准。误差按各参照量的正峰值归一化。",color=muted)
fig.text(.072,.028,"数据来源   Boileau 等 (2015)   /   Benchmarks 2–4   /   Figshare 1586944 v1",fontsize=9,color=muted)
save_plot(fig, dest, 123)
