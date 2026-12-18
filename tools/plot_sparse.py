"""Plot the sparse support benchmark from validate_sparse.py output."""
import csv
from pathlib import Path
import sys
import matplotlib as mpl
from matplotlib.font_manager import get_font_names
import matplotlib.pyplot as plt

data = Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).resolve().parents[1]/"validation"


def read(name):
    with (data/("sparse-"+name+".csv")).open() as f:
        return list(csv.DictReader(f))


scores = {int(r["linear_rank"]):r for r in read("replay")}
held,pressure = read("held"), read("pressure")
trials = [r for r in read("sweep") if r["case"]=="noise"]
blue,teal,rust = "#225482","#00796B","#BF4C29"
ink,muted,grid = "#0B2C42","#466279","#DDE6EE"
font = next(f for f in ("Microsoft YaHei","Noto Sans CJK SC","PingFang SC","SimHei") if f in get_font_names())
mpl.rcParams.update({"font.family":font,"font.size":10,"axes.unicode_minus":False,
                     "text.color":ink,"axes.labelcolor":muted,"xtick.color":muted,"ytick.color":muted,
                     "svg.fonttype":"none","svg.hashsalt":"eon-sparse19"})
fig = plt.figure(figsize=(12.8,9.1))
fig.text(.05,.94,"三处末端同时变化，如何区分相近的反射源？",size=20,weight="bold")
fig.text(.05,.894,"55 段动脉   /   28 个 RCR 末端   /   12 路压力与流量   /   设定变化位于第 11、26、47 号出口",size=11,color=muted)
a = fig.add_axes([.112,.592,.342,.191])
b = fig.add_axes([.617,.592,.329,.191])
c = fig.add_axes([.112,.14,.342,.19])
d = fig.add_axes([.617,.14,.329,.19])
for ax in (a,b,c,d):
    ax.set_axisbelow(True)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6)
    ax.grid(axis="x" if ax in (b,d) else "y",color=grid,lw=.9)
fig.text(.05,.826,"A    周期模型中各出口对入口压力变化的贡献",size=12.8,weight="bold")
fig.text(.538,.826,"B    粗网格复算改变了两组候选的排序",size=12.8,weight="bold")
def curve(ax,data,key,colour,label,style="-",scale=1.):
    ax.plot([float(r["t"]) for r in data],[scale*float(r[key]) for r in data],
            lw=2.2,ls=style,color=colour,label=label)

for site,colour in [(11,rust),(26,teal),(47,blue)]:
    curve(a,pressure,f"outlet_{site}",colour,f"{site} 号")
curve(a,pressure,"predicted_delta",ink,"合计","--")
a.set_ylabel("压力差 (Pa)",labelpad=7)
a.legend(loc="upper center",bbox_to_anchor=(.5,-.185),ncol=4,frameon=False,fontsize=9.2,columnspacing=1.3)
for i,(method,name) in enumerate([("linear_L2","线性反演"),("native_L2","非线性复算")]):
    for j,colour in [(1,rust),(2,teal)]:
        r = scores[j]
        y = 1-i+(.15 if j==1 else -.15)
        v = float(r[method])*100
        b.barh(y,v,height=.25,color=colour,label=r["ids"].replace("+","、") if not i else None)
        b.text(v+.45,y,f"{v:.2f}%",color=colour,va="center",size=9.4)
b.set_yticks([1,0],["线性反演","非线性复算"])
b.set_ylim(-.48,1.48)
b.set_xticks([0,5,10,15,20],["0","5%","10%","15%","20%"])
b.set_xlim(0,24)
b.legend(ncol=2,loc="upper center",bbox_to_anchor=(.5,-.185),frameon=False,fontsize=9.4)
fig.add_artist(plt.Line2D([.05,.95],[.476,.476],color=grid,lw=1,transform=fig.transFigure))
fig.text(.05,.412,"C    第 26 段中点流量变化",size=12.8,weight="bold")
fig.text(.05,.37,"独立测点，未用于拟合或复算排名",size=10.5,color=muted)
fig.text(.538,.412,"D    两处变化的加噪试验",size=12.8,weight="bold")
fig.text(.538,.37,"14 组出口组合，每组 5 次独立加噪，固定 11 路测量",size=10.5,color=muted)
curve(c,held,"m26_mid_q_observed",ink,"设定负载",scale=1.e6)
curve(c,held,"m26_mid_q_rank1",rust,"含 31 号","--",1.e6)
curve(c,held,"m26_mid_q_rank2",teal,"含 26 号",(0,(1.4,1.4)),1.e6)
c.set_ylabel("流量差 (mL/s)",labelpad=6)
c.legend(loc="upper center",bbox_to_anchor=(.5,-.19),ncol=3,frameon=False,fontsize=9.4,columnspacing=1.4)
for ax in (a,c):
    ax.set_xlim(0,1)
    ax.set_xticks([0,.25,.5,.75,1],["0","0.25","0.50","0.75","1 s"])
ok = sum(r["resolved"]==r["target"] for r in trials)
unresolved = sum(not r["resolved"] for r in trials)
for i,(count,colour) in enumerate([(ok,teal),(unresolved,blue),(len(trials)-ok-unresolved,rust)]):
    d.barh(2-i,count,height=.43,color=colour)
    d.text(count+1,2-i,f"{count} / {len(trials)}",va="center",color=colour,weight="bold")
d.set_xlim(0,len(trials))
d.set_xticks([0,10,20,30,40,50,60,70])
d.set_yticks([2,1,0],["正确定位","未确定","误定位"])
fig.text(.554,.062,"未通过判定的试验不导出替换负载。",size=10.3,color=muted)
out = Path(sys.argv[1])
if out.suffix==".svg":
    fig.savefig(out,metadata={"Date":None})
    out.write_text("\n".join(s.rstrip() for s in out.read_text(encoding="utf8").splitlines())+"\n",
                   encoding="utf8",newline="\n")
else:
    fig.savefig(out,dpi=120)
