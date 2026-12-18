"""Render the paired inverse results from the archive or validate_inverse.py output."""
import csv
from pathlib import Path
import sys
import matplotlib as mpl
from matplotlib.font_manager import get_font_names
import matplotlib.pyplot as plt

data = Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).resolve().parents[1]/"validation"


def read(name):
    with (data/name).open() as stream:
        return list(csv.DictReader(stream))


fits = read("inverse-ranking.csv")
sweep = read("inverse-sweep.csv")
held = read("inverse-held.csv")
scores = read("inverse-replay.csv")
blue,teal,rust = "#1B5483","#007D71","#BC472F"
ink,muted,grid = "#102C42","#466279","#DDE6EE"
font = next(f for f in ("Microsoft YaHei","Noto Sans CJK SC","PingFang SC","SimHei") if f in get_font_names())
mpl.rcParams.update({"font.family":font,"font.size":10,"axes.unicode_minus":False,
                     "text.color":ink,"axes.labelcolor":muted,"xtick.color":muted,"ytick.color":muted,
                     "svg.fonttype":"none","svg.hashsalt":"eon-inverse17"})
fig = plt.figure(figsize=(12,8.9))
fig.text(.048,.94,"多测点能否区分对称出口的反射？",size=21,weight="bold")
fig.text(.05,.894,"55 段动脉模型   /   28 个 RCR 末端   /   设定第 47 号出口的远端电阻增加 60%，顺应性下降 30%",size=11,color=muted)
a = fig.add_axes([.112,.592,.35,.186])
b = fig.add_axes([.625,.592,.322,.186])
c = fig.add_axes([.105,.134,.365,.222])
d = fig.add_axes([.59,.134,.365,.222])
for ax in (a,b,c,d):
    ax.set_axisbelow(True)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6)
    ax.grid(axis="x" if ax in (a,b) else "y",color=grid,lw=.9)
fig.text(.05,.814,"A    四个候选出口的拟合残差",size=13,weight="bold")
fig.text(.533,.814,"B    逐一改变 28 个出口，能正确定位多少个？",size=12.5,weight="bold")
for setup,offset,color,label in [("root",.14,blue,"仅入口压力"),("branches",-.14,teal,"再加两路流量")]:
    err = {r["id"]:float(r["relative_error"]) for r in fits if r["mesh"]=="2" and r["setup"]==setup}
    for j,i in enumerate(["47","53","45","25"]):
        v=100*err[i]
        a.barh(3-j+offset,v,color=color,height=.24,label=label if not j else None)
        a.text(v+1.3,3-j+offset,f"{v:.1f}%",color=color,va="center",fontsize=9.5)
a.set_yticks([3,2,1,0],["47（设定）","53（对称）","45","25"])
a.set_xlim(0,98)
a.set_xticks([0,20,40,60,80],["0","20%","40%","60%","80%"])
a.legend(loc="upper center",bbox_to_anchor=(.47,-.14),ncol=2,frameon=False)
for lab,offset,color,label in [("clean",.16,blue,"无噪声"),("noise",-.16,teal,"加噪声")]:
    for j,setup in enumerate(["branches","distributed"]):
        rows = [r for r in sweep if r["case"]==lab and r["setup"]==setup]
        count = sum(r["resolved"]==r["target"] for r in rows)
        b.barh(1-j+offset,28,color="#EAF0F4",height=.26)
        b.barh(1-j+offset,count,color=color,height=.26,label=label if not j else None)
        b.text(count+.7,1-j+offset,f"{count} / 28",color=color,va="center",weight="bold")
b.set_xlim(0,28)
b.set_xticks([0,7,14,21,28])
b.set_ylim(-.5,1.5)
b.set_yticks([1,0],["入口压 + 2 路流量","入口压 + 10 路流量"])
b.legend(loc="upper center",bbox_to_anchor=(.5,-.14),ncol=2,frameon=False)
fig.add_artist(plt.Line2D([.05,.955],[.486,.486],color=grid,lw=1,transform=fig.transFigure))
fig.text(.05,.443,"独立验证   /   粗网格，第 14 拍，下列两个测量通道均未参与参数拟合",color=muted,fontsize=11)
fig.text(.05,.387,"C    第 44 段中点流量变化",size=13,weight="bold")
fig.text(.535,.387,"D    第 47 段中点压力变化",size=13,weight="bold")
t=[float(r["t"]) for r in held]
for ax,key,scale,unit,score in [(c,"m44_mid_q",1e6,"流量差 (mL/s)",scores[0]),
                                (d,"m47_mid_p",1,"压力差 (Pa)",scores[1])]:
    for suffix,color,ls,width,label in [("native",blue,"-",3.2,"原生参考"),
                                        ("predicted",rust,"--",1.8,"线性预测"),
                                        ("replay",teal,"-.",2.1,"非线性复算")]:
        ax.plot(t,[float(r[key+"_"+suffix])*scale for r in held],ls=ls,color=color,lw=width,label=label)
    ax.set_xlim(0,1)
    ax.set_xticks([0,.25,.5,.75,1])
    ax.set_xlabel("时间 (s)",labelpad=6)
    ax.set_ylabel(unit,labelpad=9)
    ax.text(0,-.44,f'相对 L² 误差     线性 {float(score["linear_L2"]):.2%}     非线性 {float(score["replay_L2"]):.2%}',
            transform=ax.transAxes,fontsize=10,color=ink)
c.legend(ncol=3,loc="upper right",bbox_to_anchor=(2.36,1.43),frameon=False,fontsize=10)
out = Path(sys.argv[1])
if out.suffix==".svg":
    fig.savefig(out,metadata={"Date":None})
    out.write_text("\n".join(s.rstrip() for s in out.read_text(encoding="utf8").splitlines())+"\n",
                   encoding="utf8",newline="\n")
else:
    fig.savefig(out,dpi=120)
