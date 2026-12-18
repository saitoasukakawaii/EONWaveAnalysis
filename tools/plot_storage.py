"""Plot the pressure storage and wave sources from validate_storage.py output."""
import csv
from pathlib import Path
import sys
import matplotlib as mpl
from matplotlib.font_manager import get_font_names
import matplotlib.pyplot as plt

data = Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).resolve().parents[1]/"validation"


def read(name):
    with (data/(name+".csv")).open() as f:
        return list(csv.DictReader(f))


history = read("storage-decay")
audit = read("storage-check")
local = [r for r in read("storage-m27") if r["case"]=="grid2"]
summary = {r["source"]:r for r in read("storage-sources") if r["id"]=="m27" and r["case"]=="grid2"}
blue,teal,rust = "#225482","#00796B","#BF4C29"
ink,muted,grid = "#0B2C42","#466279","#DDE6EE"
font = next(f for f in ("Microsoft YaHei","Noto Sans CJK SC","PingFang SC","SimHei") if f in get_font_names())
mpl.rcParams.update({"font.family":font,"font.size":10,"axes.unicode_minus":False,
                     "text.color":ink,"axes.labelcolor":muted,"xtick.color":muted,"ytick.color":muted,
                     "svg.fonttype":"none","svg.hashsalt":"eon-storage21"})
fig = plt.figure(figsize=(12.8,9.25))
gold = "#B37713"
fig.text(.049,.942,"压力依赖顺应性如何影响既往心搏的压力估计？",size=20,weight="bold")
fig.text(.05,.895,"55 段动脉   /   28 个 RCR 末端   /   从第 14 拍射血前的同一状态出发，比较连续两拍停流后的压力",
         size=11,color=muted)
a = fig.add_axes([.108,.608,.346,.174])
b = fig.add_axes([.624,.608,.317,.174])
c = fig.add_axes([.108,.152,.346,.177])
d = fig.add_axes([.644,.152,.301,.177])
for ax in (a,b,c,d):
    ax.set_axisbelow(True)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6)
    ax.grid(axis="x" if ax is d else "y",color=grid,lw=.9)
fig.text(.05,.823,"A    历史压力相对非线性停流解的偏差",size=13,weight="bold")
fig.text(.54,.823,"B    两拍历史压力的均方根误差",size=13,weight="bold")
t = [float(r["t"]) for r in history]
for label,field,color in [("单指数","exponential_pa",muted),("固定顺应性","fixed_history_pa",rust),
                          ("压力依赖顺应性","history_pa",teal)]:
    values = [float(r[field])-float(r["arrest_pa"]) for r in history]
    a.plot(t,values,lw=2.5,color=color,label=label)
a.set_ylabel("压力差 (Pa)",labelpad=6)
a.set_xlim(0,2)
a.set_xticks([0,.5,1,1.5,2],["0","0.5","1.0","1.5","2 s"])
a.legend(frameon=False,ncol=3,loc="upper center",bbox_to_anchor=(.5,-.18),fontsize=9.5,columnspacing=1.25)
for col,side,label,color in [("fixed",-.18,"固定顺应性",rust),("elastic",.18,"压力依赖顺应性",teal)]:
    for i,r in enumerate(audit):
        value = float(r[col+"_rmse_pa"])
        b.bar(i+side,value,width=.33,color=color,label=label if not i else None)
        b.text(i+side,value+9,f"{value:.1f}",ha="center",color=color,fontsize=9.2)
b.set_ylim(0,345)
b.set_xticks([0,1,2],["基线粗网格","基线细网格","三出口扰动"])
b.set_ylabel("均方根误差 (Pa)",labelpad=6)
b.legend(frameon=False,ncol=2,loc="upper center",bbox_to_anchor=(.5,-.18),fontsize=9.5)
fig.add_artist(plt.Line2D([.05,.95],[.485,.485],color=grid,lw=1,transform=fig.transFigure))
fig.text(.05,.44,"胸主动脉第 27 段中点   /   基线细网格，所有分量使用总压力的峰值和谷值时刻",size=11,color=muted)
fig.text(.05,.375,"C    本拍的压力波形",size=13,weight="bold")
fig.text(.54,.375,"D    各来源对脉压的有符号贡献",size=13,weight="bold")
time = [float(r["phase_s"]) for r in local]
parts = [("cardiac","心源",teal),("vascular","血管反射",blue),
         ("peripheral","本拍外周",gold),("previous","上一拍",rust),("older","更早心搏",muted)]
cycle = [0.]*len(local)
for i,(key,name,color) in enumerate(parts):
    if i<3:
        y = [float(r[key+"_pa"])/1000 for r in local]
        cycle = [v+w for v,w in zip(cycle,y)]
        c.plot(time,y,lw=2.1,color=color,label=name)
    v = float(summary[key]["pulse_pa"])/1000
    d.barh(4-i,v,height=.55,color=color)
    d.text(v+(.13 if v>=0 else -.13),4-i,f"{v:+.2f}",color=color,
           ha="right" if v<0 else "left",va="center",fontsize=9.7)
c.plot(time,cycle,color=ink,lw=2.1,ls="--",label="本拍合计")
c.set_xlim(0,1)
c.set_xticks([0,.25,.5,.75,1],["0","0.25","0.50","0.75","1 s"])
c.set_ylabel("压力 (kPa)",labelpad=6)
c.legend(frameon=False,ncol=4,loc="upper center",bbox_to_anchor=(.5,-.19),fontsize=9.2,columnspacing=1.)
d.set_yticks([4,3,2,1,0],[name for key,name,color in parts])
d.set_xlim(-2.25,5.85)
d.set_xticks([-2,0,2,4])
d.axvline(0,color=muted,lw=1)
pp = sum(float(r["pulse_pa"])/1000 for r in summary.values())
d.set_xlabel(f"脉压贡献 (kPa)     合计   {pp:.2f} kPa",labelpad=10)
fig.text(.05,.032,"本拍外周分量已扣除历史压力。负值表示该来源在峰值时刻的压力低于谷值时刻。",size=9.6,color=muted)
out = Path(sys.argv[1])
if out.suffix==".svg":
    fig.savefig(out,metadata={"Date":None})
    out.write_text("\n".join(s.rstrip() for s in out.read_text(encoding="utf8").splitlines())+"\n",
                   encoding="utf8",newline="\n")
else:
    fig.savefig(out,dpi=120)
