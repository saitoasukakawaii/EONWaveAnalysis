"""Visual checks of opening transport, grid dependence, work and reduced predictions."""
from pathlib import Path
import sys

import matplotlib as mpl
from validation_plot import chinese_font, save_plot
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

from ale_ledger import read

root,dest = map(Path,sys.argv[1:])
base = Path(__file__).resolve().parents[1]
navy,gray,grid,pale = "#132F43","#415C70","#DCE6EA","#E5EDF1"
teal,red,purple,blue = "#00796D","#BB5226","#6656A8","#1B678A"
font = chinese_font()
mpl.rcParams.update({"font.family":[font,"DejaVu Sans","sans-serif"],"font.size":10,"axes.unicode_minus":False,
                     "text.color":navy,"axes.labelcolor":gray,"xtick.color":gray,"ytick.color":gray,
                     "svg.fonttype":"none","svg.hashsalt":"eon-ale"})
fig = plt.figure(figsize=(12.6,9.6))
fig.text(.071,.935,"同一个破口，两侧净输送的符号可能相反",weight="bold",fontsize=21)
fig.text(.071,.895,"合成双腔的三维计算  /  第五拍 0.8 s  /  真腔指向假腔为正  /  1 µL = 0.001 mL",fontsize=11,color=gray)


def axes(x,y,title,width=.388,height=.209):
    a = fig.add_axes((x,y,width,height))
    a.set_title(title,loc="left",fontsize=12.5,weight="bold",pad=14)
    a.spines[["top","right","left"]].set_visible(False)
    a.spines["bottom"].set_color(grid)
    a.tick_params(length=0,pad=6)
    a.grid(axis="y",color=grid,lw=.8)
    a.set_axisbelow(True)
    return a


def note(x,y,lines):
    fig.text(x,y,lines,color=gray,fontsize=10,linespacing=1.65,va="top")


def item(table):
    return [v for v in table if v["case"]=="true_branch" and v["opening"]=="distal"]


keys = [("entry","真腔侧",teal,"o"),("exit","假腔侧",red,"D")]
handles = [Line2D([],[],marker=m,label=t,color=c,markersize=5) for _,t,c,m in keys]
handles.append(Patch(facecolor=pale,edgecolor=grid,label="判向误差带（含跨拍漂移）"))
fig.legend(handles=handles,loc="center left",bbox_to_anchor=(.064,.855),ncol=3,frameon=False,
           columnspacing=2.5,handlelength=2.5)
a = axes(.071,.568,"A   改变末端负载后，远端的累计输送  (µL)")
steps = [r for r in item(read(base/"examples"/"ale"/"extra-steps.csv")) if r["family"]=="tbad-yz-check"]
t = np.r_[0,[float(r["phase_s"]) for r in steps]]
a.axhline(0,color=gray,lw=.85)
for k,_,c,m in keys:
    q = np.r_[0,np.cumsum([1.e9*float(r[k+"_m3"]) for r in steps])]
    a.plot(t,q,color=c,marker=m,lw=1.9,ms=3.6)
    a.annotate(f"{q[-1]:+.2f}",(t[-1],q[-1]),xytext=(6,2 if k=="entry" else -6),
               textcoords="offset points",color=c,va="center",weight="bold")
a.set(xlim=(-.008,.9),ylim=(-23,5),xticks=np.arange(0,.81,.2),xlabel="拍内时间 (s)")
note(.071,.496,"开口厚度方向 1 层，每步 40 ms。先回流，后转为正向。\n两侧到拍末仍未取得相同符号，保留未定。")

a = axes(.548,.568,"B   同一远端的两侧拍末净量  (µL)")
refine = sorted(item(read(root/"ale-refinement.csv")),key=lambda r:(int(r["thickness_cells"]),int(r["steps"])))
x = np.arange(len(refine))
limits = 1000*np.array([float(r["limit_ml"])+float(r["last_beat_change_ml"]) for r in refine])
a.bar(x,2*limits,bottom=-limits,width=.78,color=pale,zorder=1)
a.axhline(0,color=gray,lw=.85)
low,high = -max(limits),max(limits)
for k,_,c,m in keys:
    y = [1000*float(r[k+"_ml"]) for r in refine]
    low,high = min(low,min(y)),max(high,max(y))
    a.scatter(x+(-.085 if k=="entry" else .085),y,color=c,s=39,marker=m,zorder=3)
a.set_xticks(x,[f"{r['thickness_cells']} 层\n{float(r['dt_ms']):.0f} ms" for r in refine])
bottom,top = np.floor(low-.28),np.ceil(high+.28)
a.set(ylim=(bottom,top),yticks=np.arange(bottom,top+1))
note(.548,.496,"横轴为开口厚度方向层数与时间步长。两点均在灰带上方时\n判为正向，均在下方时判为反向。其他情况保留未定。")

a = axes(.071,.159,"C   侧支接真腔时，远端的相对压力功  (nW)")
work, = [r for r in read(root/"ale-spectrum.csv") if
         r["case"]=="side_true" and r["family"]=="tbad-branch" and r["opening"]=="distal"]
labels = ["直流","1.25 Hz","2.5 Hz","更高频","面内修正","合计"]
v = [float(work[k+"_nw"]) for k in ("dc","h1","h2","higher","nonuniform","total")]
positions = np.arange(len(v))
a.axhline(0,color=gray,lw=.85)
bars = a.bar(positions,v,color=[red,teal,teal,teal,purple,navy],width=.65)
a.bar_label(bars,labels=[f"{value:.3f}" for value in v],padding=4,fontsize=9)
a.set_xticks(positions,labels,fontsize=9.3)
a.set(ylim=(-.85,5.4),yticks=[0,1,2,3,4,5])
note(.071,.093,"平均压差为负，两侧净量均为正。脉动做功主要来自前两阶。\n这里只统计移动切面上的相对压力功，未将它等同于黏性耗散。")

a = axes(.548,.159,"D   图模型与三维结果的差异",width=.388)
scores = [r for r in read(root/"ale-graph-summary.csv") if r["rule"]=="be" and
          r["graph_steps"]=="20" and r["cd"]=="0.76"]
for name,profile,tint,mark,dy in (("抛物线","2",blue,"o",8),("矩形管","rectangular",purple,"D",8)):
    rows = {r["correction"]:r for r in scores if r["profile"]==profile}
    def point(variant):
        r = rows[variant]
        return float(r["dp_pa"]),1.e3*float(r["net_ml"])
    start,end = point("tube"),point("both_short")
    a.annotate("",xy=end,xytext=start,arrowprops=dict(arrowstyle="->",color=tint,lw=1.5,shrinkA=5,shrinkB=6))
    a.scatter(*start,marker=mark,color="white",edgecolor=tint,s=50,zorder=3,lw=1.6)
    a.scatter(*end,marker=mark,color=tint,s=50,zorder=3)
    a.annotate(name,start,xytext=(-6,dy),textcoords="offset points",color=tint,ha="right",weight="bold")
a.set(xlim=(.16,.40),ylim=(13,31.5),yticks=[15,20,25,30],xlabel="腔间压差 RMS 误差 (Pa)",
      ylabel="净量绝对差 (µL)")
note(.548,.093,"20 步后向欧拉，二次孔口系数 0.76。箭头表示加入端部阻力\n和附加惯性。压差按 8 组平均，净量按 15 个开口的两侧平均。")

save_plot(fig, dest, 140)
