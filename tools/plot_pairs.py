"""Plot the joint inference benchmark from validate_pairs.py output."""
import csv
from pathlib import Path
import sys
import matplotlib as mpl
from matplotlib.font_manager import get_font_names
import matplotlib.pyplot as plt

data = Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).resolve().parents[1]/"validation"


def read(name):
    with (data/("pair-"+name+".csv")).open() as f:
        return list(csv.DictReader(f))


fits = {r["setup"]:r for r in read("native") if r["mesh"]=="2"}
sweep, traces = read("sweep"),read("held")
scores = read("replay")[0]
blue,teal,rust = "#225482","#00796B","#BF4C29"
ink,muted,grid = "#0B2C42","#466279","#DDE6EE"
font = next(f for f in ("Microsoft YaHei","Noto Sans CJK SC","PingFang SC","SimHei") if f in get_font_names())
mpl.rcParams.update({"font.family":font,"font.size":10,"axes.unicode_minus":False,
                     "text.color":ink,"axes.labelcolor":muted,"xtick.color":muted,"ytick.color":muted,
                     "svg.fonttype":"none","svg.hashsalt":"eon-pairs18"})
fig = plt.figure(figsize=(12.6,9))
fig.text(.05,.942,"两个出口同时变化，在哪里补测流量？",size=21,weight="bold")
fig.text(.05,.893,"55 段动脉模型    /    28 个 RCR 出口    /    搜索全部 378 个组合    /    第 11 号降低远端电阻，第 47 号增加远端电阻",
         size=11,color=muted)
a = fig.add_axes([.145,.595,.302,.19])
b = fig.add_axes([.626,.595,.305,.19])
c = fig.add_axes([.111,.132,.34,.211])
d = fig.add_axes([.60,.132,.34,.211])
for ax in (a,b,c,d):
    ax.set_axisbelow(True)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6)
    ax.grid(axis="x" if ax in (a,b) else "y",color=grid,lw=.9)
fig.text(.05,.823,"A    细网格上前两名的相对残差",size=13,weight="bold")
fig.text(.532,.823,"B    14 组模拟中，正确且唯一定位的组数",size=13,weight="bold")
for i,(name,colour,label) in enumerate([("error",teal,"第一名"),("next_error",blue,"第二名")]):
    for j,key in enumerate(("design","adaptive")):
        r = fits[key]
        y = 1-j+.15-.30*i
        v = 100*float(r[name])
        a.barh(y,v,height=.245,color=colour,label=label if j==0 else None)
        a.text(v+.65,y,f"{v:.2f}%",color=colour,va="center",size=9.5)
a.set_yticks([1,0],["自动选 11 路","补测第 9 段"])
a.set_ylim(-.49,1.49)
a.set_xlim(0,38)
a.set_xticks([0,10,20,30],["0","10%","20%","30%"])
a.legend(ncol=2,loc="upper center",bbox_to_anchor=(.47,-.15),frameon=False)
for i,(case,colour,label) in enumerate([("clean",blue,"无噪声"),("noise",rust,"加噪声")]):
    for j,key in enumerate(("distributed","design","adaptive")):
        group = [r for r in sweep if r["case"]==case and r["setup"]==key]
        count = sum(r["target"]==r["resolved"] for r in group)
        y = 2-j+.16-.32*i
        b.barh(y,len(group),height=.255,color="#EDF2F7")
        b.barh(y,count,height=.255,color=colour,label=label if j==0 else None)
        b.text(count+.35,y,f"{count} / {len(group)}",color=colour,va="center",weight="bold",size=9.2)
b.set_yticks([2,1,0],["固定 11 路","自动选 11 路","最多补测 1 路"])
b.set_xlim(0,14)
b.set_xticks([0,3,6,9,12,14])
b.legend(ncol=2,loc="upper center",bbox_to_anchor=(.48,-.15),frameon=False)
fig.add_artist(plt.Line2D([.05,.95],[.487,.487],color=grid,lw=1,transform=fig.transFigure))
fig.text(.05,.446,"独立验证    /    粗网格第 14 拍，两个出口的流量均未参与选点或拟合",color=muted,size=11)
for ax,site,x,letter in [(c,11,.05,"C"),(d,47,.54,"D")]:
    key = f"m{site}_mid_q"
    fig.text(x,.385,f"{letter}    第 {site} 段中点流量变化",size=13,weight="bold")
    for kind,colour,style,label in [("measured",blue,"-","设定负载"),("predicted",rust,"--","线性预测"),
                                     ("replay",teal,(0,(1,1.5)),"非线性复算")]:
        ax.plot([float(r["t"]) for r in traces],[1e6*float(r[key+"_"+kind]) for r in traces],
                lw=2 if kind!="measured" else 2.8,ls=style,color=colour,label=label)
    ax.set_xlim(0,1)
    ax.set_xticks([0,.25,.5,.75,1])
    ax.set_xlabel("时间 (s)",labelpad=6)
    ax.set_ylabel("流量差 (mL/s)",labelpad=8)
    ax.text(0,-.445,f'相对 L² 误差     线性 {float(scores[key+"_L2"]):.2%}     非线性 {float(scores[key+"_native_L2"]):.2%}',
            transform=ax.transAxes,color=ink)
d.legend(loc="upper right",bbox_to_anchor=(1.06,1.62),ncol=3,frameon=False,fontsize=9.6)
out = Path(sys.argv[1])
if out.suffix==".svg":
    fig.savefig(out,metadata={"Date":None})
    out.write_text("\n".join(s.rstrip() for s in out.read_text(encoding="utf8").splitlines())+"\n",
                   encoding="utf8",newline="\n")
else:
    fig.savefig(out,dpi=120)
