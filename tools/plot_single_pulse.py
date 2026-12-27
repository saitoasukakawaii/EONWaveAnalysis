"""B1 propagation test. Supply the output directory of validate_single_pulse.py and a figure path."""
from pathlib import Path
import sys

import matplotlib as mpl
from validation_plot import chinese_font, save_plot
import matplotlib.pyplot as plt
import numpy as np

from validate_boileau37 import read

run, dest = map(Path,sys.argv[1:])
navy, muted, grid, orange, green = "#132F43","#415C70","#DBE4EC","#B45024","#007668"
font = chinese_font()
mpl.rcParams.update({"font.family":[font,"DejaVu Sans","sans-serif"],"font.size":10,
                     "axes.unicode_minus":False,"text.color":navy,"axes.labelcolor":muted,
                     "xtick.color":muted,"ytick.color":muted,"svg.fonttype":"none","svg.hashsalt":"eon-b1"})
traces = [r for r in read(run/"waveforms.csv") if float(r["mu_pa_s"])]
scores = [r for r in read(run/"scores.csv") if float(r["mu_pa_s"]) and float(r["x_m"])==9.]
archive = read(Path(__file__).resolve().parents[1]/"validation"/"single-archive.csv")
fig = plt.figure(figsize=(12.,8.5))
fig.text(.07,.936,"窄脉冲沿 10 米弹性管的传播",fontsize=21,weight="bold")
fig.text(.07,.896,"上排检验黏性线性解，测点距入口 9 米。下排按六种数值方法各自的原始网格比较压力场。",fontsize=11,color=muted)


def panel(x,y,title):
    ax = fig.add_axes((x,y,.382,.248))
    ax.set_title(title,loc="left",fontsize=13,weight="bold",pad=13)
    ax.spines[["top","right","left"]].set_visible(False)
    ax.spines["bottom"].set_color(grid)
    ax.tick_params(length=0,pad=6)
    ax.grid(axis="y",color=grid,lw=.8)
    ax.set_axisbelow(True)
    return ax


ax = panel(.074,.563,"1 毫秒步长的压力波形  (Pa)")
for key,label,color,style,width in (("ref","独立时域解",navy,"-",3.2),("bdf2","常规 BDF2",orange,"-",1.8),
                                    ("shifted","提取整步时延",green,"--",1.9)):
    ax.plot([float(r["t"]) for r in traces],[float(r[f"p_{key}_pa"]) for r in traces],
            lw=width,ls=style,color=color,label=label)
ax.set(xlim=(1.45,1.57),xlabel="时间 (s)",xticks=np.arange(1.45,1.575,.02))
ax.legend(loc="upper right",frameon=False,fontsize=9,handlelength=2.)
ax = panel(.558,.563,"压力相对 L² 误差  (%)")
for method,label,color,marker in (("bdf2","常规",orange,"o"),("shifted","提取时延",green,"s")):
    data = [r for r in scores if r["method"]==method and r["field"]=="p_pa"]
    t = [1000/int(r["hz"]) for r in data]
    p = [float(r["rel_l2_pct"]) for r in data]
    ax.loglog(t,p,marker=marker,color=color,lw=1.8,ms=5)
    ax.text(.26,p[-1]*1.85,label,color=color)
    ax.annotate(f"{p[1]:.2f}%" if method=="bdf2" else f"{p[1]:.4f}%",xy=(1,p[1]),
                xytext=(4,-17 if method=="bdf2" else 8),textcoords="offset points",color=color)
ax.set(xlabel="步长 (ms)",xticks=[.25,.5,1,2],xticklabels=["0.25","0.5","1","2"],ylim=(.0007,180),
       yticks=[.001,.01,.1,1,10,100],yticklabels=["0.001","0.01","0.1","1","10","100"])
ax.minorticks_off()
methods = ["DCG","FEM","FVM","LCG","McC","STM"]
ax = panel(.074,.16,"无黏性，1.5 秒时的相对 L² 差异  (%)")
for dx,key,label,color in ((-.16,"rel_l2_pct","线性解",muted),(.16,"simple_wave_l2_pct","非线性特征线解",green)):
    last = [next(r for r in archive if r["method"]==m and float(r["time_s"])==1.5 and not float(r["mu_pa_s"]))
            for m in methods]
    ax.bar(np.arange(6)+dx,[float(r[key]) for r in last],width=.3,label=label,color=color)
ax.set(xticks=range(6),xticklabels=methods,ylim=(0,9.9))
ax.legend(ncol=2,frameon=False,loc="upper center",fontsize=9)
ax = panel(.558,.16,"黏性，采样峰压与理论衰减包络的偏差  (%)")
ax.axhline(0,color=muted,lw=.8)
for m,color,marker in zip(methods,[navy,"#8553AA",orange,"#0069A3",green,"#985032"],"os^DvP"):
    data = [r for r in archive if r["method"]==m and float(r["mu_pa_s"])]
    ax.plot([float(r["time_s"]) for r in data],[float(r["vs_envelope_pct"]) for r in data],
            label=m,color=color,marker=marker,ms=4,lw=1.2)
ax.set(xlabel="时间 (s)",xticks=np.arange(.1,1.6,.2),ylim=(-1.15,.65))
ax.legend(ncol=3,frameon=False,loc="lower center",fontsize=9,columnspacing=1.5)
fig.text(.07,.055,"衰减包络取式 (15) 在各自峰值位置的预测。非线性特征线只用于无黏性组，全部比较保留原始时钟。",color=muted)
fig.text(.07,.023,"数据来源   Boileau 等 (2015)   /   Benchmark 1   /   Figshare 1586944 v1",fontsize=9,color=muted)
save_plot(fig, dest, 125)
