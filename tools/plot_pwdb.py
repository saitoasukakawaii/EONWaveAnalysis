"""Plot the eight-way comparison and two traceable PWDB v0.2.0 counterexamples."""
import csv
from pathlib import Path
import sys

import matplotlib as mpl
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
import numpy as np

from validation_plot import chinese_font, save_plot

folder,dest = map(Path,sys.argv[1:])
example = Path(__file__).resolve().parents[1]/"examples"/"pwdb"


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


rules = {(r["format"],r["method"]):r for r in read(folder/"pwdb-rules.csv") if r["site"]=="All"}
total, = {int(r["common"]) for r in rules.values()}
full, = [r for r in read(folder/"pwdb-mat.csv") if r["site"]=="All" and r["method"]=="archive"]
worst, = [r for r in read(folder/"pwdb-extremes.csv") if r["site"]=="AbdAorta" and
          r["method"]=="archive" and r["worst"]=="mat"]
cases = read(example/"cases.csv")
p = read(example/"PWs_precise_P.csv")


def wave(site,subject):
    c, = [r for r in cases if r["site"]==site and int(r["subject"])==int(subject)]
    line = p[int(c["id"])-1]
    x = np.array([float(line[f"pt{j+1}"]) for j in range(int(c["n"]))])
    return x,np.array([round(float(c[k])*500) for k in ("P1in_T","P2pk_T")])


ink,muted,grid,csv_color,mat_color = "#142E43","#455E70","#D9E4E9","#B05420","#007267"
mpl.rcParams.update({"font.family":[chinese_font(),"DejaVu Sans","sans-serif"],
                     "font.size":10,"axes.unicode_minus":False,"text.color":ink,
                     "axes.labelcolor":muted,"xtick.color":muted,"ytick.color":muted,
                     "svg.fonttype":"none","svg.hashsalt":"eon-pwdb"})
fig = plt.figure(figsize=(13.1,8.6),facecolor="white")
fig.text(.053,.943,"PWDB    /    增强指数、导数阶次与输入精度",size=21,weight="bold")
fig.text(.054,.899,f"4,374 名虚拟受试者  ·  13 处动脉  ·  上图统一比较八种设置均可计算的 {total:,} 条记录",
         color=muted,size=11)


def heading(x,y,text):
    fig.text(x,y,text,size=13,weight="bold")


def clean(ax):
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6)
    ax.set_axisbelow(True)


def markers(a,b):
    return [Line2D([],[],label=a,color=csv_color,marker="o",markersize=7,lw=0),
            Line2D([],[],label=b,color=mat_color,marker="D",markersize=6,lw=0)]


fig.legend(handles=markers("CSV","MAT 双精度"),frameon=False,loc="upper right",
           bbox_to_anchor=(.951,.939),ncols=2,handlelength=1,columnspacing=1.4,fontsize=11)
heading(.054,.825,"A   平均绝对差（百分点）")
heading(.548,.825,"B   绝对差超过 10 个百分点的记录数")
methods = ("raw","d4","indexed","archive")
for left,field,limit in ((.169,"mae_pp",2.44),(.618,"over_10pp",2500)):
    ax = fig.add_axes([left,.570,.332,.225])
    clean(ax)
    ax.set_ylim(3.45,-.45)
    ax.set_xlim(0,limit)
    ax.set_yticks(range(4),["表 A3 三阶","改用四阶","调整编号边界","归档回退"])
    ax.grid(axis="x",color=grid,lw=.65)
    for j,method in enumerate(methods):
        x,y = (float(rules[fmt,method][field]) for fmt in ("csv","mat"))
        ax.plot([x,y],[j,j],lw=2,color="#BACDD4")
        for k,(value,col,marker) in enumerate(((x,csv_color,"o"),(y,mat_color,"D"))):
            ax.scatter(value,j,s=40,c=col,marker=marker,zorder=4,clip_on=False)
            xpos = value+(.033 if not k or value<limit*.18 else -.033)*limit
            txt = f"{value:.3f}" if field=="mae_pp" else f"{value:,.0f}"
            ax.text(xpos,j,txt,ha="left" if xpos>value else "right",va="center",color=col,
                    size=10,weight="bold",bbox=dict(facecolor="white",edgecolor="none",pad=.6))
    if field=="over_10pp":
        ax.set_xticks([0,500,1000,1500,2000])

heading(.054,.464,"C   颈动脉 455  /  两个标志点共同前移 20 ms")
heading(.548,.464,f"D   腹主动脉 {worst['subject']}  /  增强压异号")
x,c = wave("Carotid",455)
v,ref = wave("AbdAorta",worst["subject"])
matched = (c+x.argmin())%len(x)
found = np.array([int(worst[k]) for k in ("mat_p1in","mat_p2pk")])


def plot_trace(left,y,first,second,labels):
    ax = fig.add_axes([left,.176,.383,.219])
    clean(ax)
    ax.plot(2*np.arange(len(y)),y,lw=1.9,color=ink)
    ax.set_xlim(0,340)
    ax.set_xticks(range(0,341,50))
    ax.set_xlabel("输入时钟（ms）",labelpad=6)
    ax.set_ylabel("压力（mmHg）",labelpad=7)
    ax.grid(axis="y",color=grid,lw=.7)
    ax.set_ylim(min(y[:171])-.05*np.ptp(y),max(y[:171])+.085*np.ptp(y))
    for pair,col,sym in ((first,csv_color,"o"),(second,mat_color,"D")):
        ax.scatter(2*pair,y[pair],c=col,marker=sym,s=53,edgecolors="white",linewidths=.8,zorder=4)
        ax.plot(2*pair,y[pair],color=col,ls="--",lw=1.35)
    ax.legend(handles=markers(*labels),loc="lower center",bbox_to_anchor=(.5,1.008),
              frameon=False,handlelength=1,ncols=2,columnspacing=1.1,fontsize=9.6,borderaxespad=0)


plot_trace(.109,x,c,matched,[f"直接读取 {x[c[1]]-x[c[0]]:+.3f} mmHg",
                              f"最低压起算 {x[matched[1]]-x[matched[0]]:+.3f} mmHg"])
plot_trace(.568,v,ref,found,[f"作者参考 {float(worst['target_pct']):+.2f}%",
                             f"归档回退 {float(worst['mat_pct']):+.2f}%"])
fig.add_artist(Line2D([.054,.948],[.09,.09],transform=fig.transFigure,color=grid,lw=1))
fig.text(.054,.047,f"双精度归档回退覆盖 {int(full['compared']):,} / {int(full['valid']):,} 条有效参考。"
         "下图虚线连接 P1in 与 P2pk，时钟换算只用于核查原始标签。",fontsize=10,color=muted)
fig.text(.946,.047,"PWDB v0.2.0   ·   Charlton 等（2019）",ha="right",size=9.7,color=muted)
save_plot(fig,dest,150)
