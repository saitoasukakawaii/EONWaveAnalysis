"""Midpoint reflection error as the input shrinks and the mesh is refined."""
import csv
from pathlib import Path
import sys

import matplotlib as mpl
from matplotlib.lines import Line2D
from matplotlib.ticker import NullFormatter
import matplotlib.pyplot as plt

from validation_plot import chinese_font, save_plot

data, dest = map(Path,sys.argv[1:])
with (data/"ac-boundary.csv").open() as f:
    errors = {(float(r["rt"]),int(r["cells"]),float(r["scale"]),r["kind"],int(r["h"])):
              float(r["complex_error"]) for r in csv.DictReader(f)}
ink, grey, grid, teal, rust = "#102F43", "#425D72", "#DCE5EC", "#087968", "#B55324"
mpl.rcParams.update({"font.family": [chinese_font(),"DejaVu Sans","sans-serif"], "font.size": 10,
                     "axes.unicode_minus": False,"text.color": ink,"axes.labelcolor": grey,
                     "xtick.color": grey,"ytick.color": grey,"svg.fonttype": "none",
                     "svg.hashsalt":"eon-ac-boundary"})
fig = plt.figure(figsize=(11.8,5.8))
fig.text(.055,.9,"直管出口条件与中点反射",fontsize=20,weight="bold")
fig.text(.055,.834,"80 次时域模拟  ·  纵轴为中点复反射系数与线性传输线预测之差的模，越小越接近。两轴均采用对数刻度。",color=grey,fontsize=11)
curves = ((0.,teal),(.35,rust))
fig.legend(handles=[Line2D([],[],color=c,lw=3,label=f"出口 RT = {r:g}") for r,c in curves],
           loc="center left",bbox_to_anchor=(.05,.764),frameon=False,ncol=2)
gains = (1.,.25,.0625,.015625)
cells = (21,41,81,161,321)
for index,title in enumerate(("A    321 单元，第二阶谐波","B    正负配对，输入幅值为 1/64")):
    ax = fig.add_axes((.11+.48*index,.232,.348,.415))
    ax.set_title(title,loc="left",pad=12,fontsize=12,weight="bold")
    ax.set(xscale="log",yscale="log",ylabel="复反射系数绝对误差")
    for rt,color in curves:
        for kind,h,style,marker in ([("positive",2,"--","s"),("odd",2,"-","o")] if index==0
                                    else [("odd",1,"--","s"),("odd",2,"-","o")]):
            if index==0:
                x = gains
                y = [errors[rt,321,a,kind,h] for a in x]
            else:
                x = cells
                y = [errors[rt,n,min(gains),kind,h] for n in x]
            ax.plot(x,y,color=color,ls=style,marker=marker,ms=5,lw=1.7)
    ax.set_axisbelow(True)
    ax.grid(axis="y",color=grid)
    ax.spines[["top","right","left"]].set_visible(False)
    ax.spines["bottom"].set_color(grid)
    ax.tick_params(which="both",length=0,pad=6)
    ax.xaxis.set_minor_formatter(NullFormatter())
    if index==0:
        ax.set(xlim=(1.32,.0118),ylim=(3.e-7,.1),xlabel="相对输入幅值")
        ax.set_xticks(gains,["1","1/4","1/16","1/64"])
        labels = ("单次原极性激励","正负激励配对")
    else:
        ax.set(xlim=(17,398),ylim=(1.e-7,.001),xlabel="直管单元数")
        ax.set_xticks(cells,list(map(str,cells)))
        labels = ("第一阶，3.125 Hz","第二阶，6.25 Hz")
    ax.legend(handles=[Line2D([],[],color=ink,label=label,ls=style,marker=marker,ms=5)
                       for label,style,marker in zip(labels,("--","-"),("s","o"))],
              frameon=False, loc="center",bbox_to_anchor=(.5,-.405),ncol=2,handlelength=3)
save_plot(fig,dest,130)
