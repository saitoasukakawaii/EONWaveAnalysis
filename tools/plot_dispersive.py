"""Plot startup, outlet effects and wall attenuation from validate_dispersive.py."""
import csv
from pathlib import Path
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.font_manager import get_font_names
from matplotlib.ticker import PercentFormatter

data = Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).resolve().parents[1]/"validation"


def read(name):
    with (data/name).open() as stream:
        return [{k: v if k in ("mode","field") else float(v) for k,v in r.items()}
                for r in csv.DictReader(stream)]


history = read("cq55-history.csv")
cycles = read("cq55.csv")
gains = read("cq37.csv")
summary = read("cq37-check.csv")
ink, muted, grid = "#142F46", "#405E74", "#D8E3EB"
blue, teal, orange = "#205984", "#007E74", "#BB512C"
font = next(f for f in ("Microsoft YaHei","Noto Sans CJK SC","PingFang SC","SimHei") if f in get_font_names())
mpl.rcParams.update({"font.family":font,"font.size":10,"axes.unicode_minus":False,"text.color":ink,
                     "axes.labelcolor":muted,"xtick.color":muted,"ytick.color":muted,
                     "svg.fonttype":"none","svg.hashsalt":"eon-cq16"})
fig = plt.figure(figsize=(11.7,8.7))
fig.text(.052,.938,"管壁黏弹性与跨心拍波形",size=21,weight="bold")
fig.text(.054,.894,"37 段硅胶管模型     /     第 16 周期的流量频率响应，16 个纯电阻出口",size=11,color=muted)
a = fig.add_axes([.094,.585,.392,.214])
b = fig.add_axes([.612,.585,.32,.214])
c = fig.add_axes([.094,.135,.42,.214])
d = fig.add_axes([.628,.135,.302,.214])
for ax in [a,b,c,d]:
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6)
    ax.set_axisbelow(True)
    ax.grid(axis="x" if ax is b else "y",color=grid,lw=.9)
fig.text(.053,.829,"A    左肾动脉中点的流量增益",weight="bold",size=13)
for model,color,label in [("elastic",orange,"弹性壁"),("voigt",teal,"黏弹性壁")]:
    selected = [r for r in gains if r["mode"]==model and r["id"]==24]
    a.plot([r["hz"] for r in selected],[r["gain"] for r in selected],lw=2,ms=4,
           marker="o",color=color,label=label)
a.set_xlim(.5,20.5)
a.set_xticks([1,5,10,15,20])
a.set_ylim(0,.16)
a.set_yticks([0,.04,.08,.12,.16])
a.set_xlabel("频率 (Hz)")
a.set_ylabel("局部 / 入口流量幅值")
a.legend(loc="upper left",frameon=False)
fig.text(.556,.829,"B    黏弹性壁与弹性壁的带内流量幅值比",weight="bold",size=12.5)
for j,(key,color,label) in enumerate([("gain_1_4",blue,"1–4 Hz"),("gain_5_20",teal,"5–20 Hz")]):
    ratios = [v[key]/e[key] for v,e in zip(summary[3:],summary[:3])]
    ypos = [2-i+.16-.32*j for i in range(3)]
    b.barh(ypos,ratios,height=.26,color=color,label=label)
    for y,v in zip(ypos,ratios):
        b.text(v+.02,y,f"{v:.1%}",va="center",fontsize=9,color=color)
b.set_yticks([0,1,2],["髂股动脉","左肾动脉","胸主动脉"])
b.set_xticks([0,.5,1])
b.xaxis.set_major_formatter(PercentFormatter(1,0))
b.set_xlim(0,1.22)
b.legend(ncol=2,frameon=False,loc="upper center",bbox_to_anchor=(.48,-.115))
fig.add_artist(plt.Line2D([.055,.95],[.487,.487],color=grid,lw=1,transform=fig.transFigure))
fig.text(.054,.438,"55 段动脉模型     /     第 27 段中点，28 个 RCR 末端，壁时间常数 2.5 ms",size=11,color=muted)
fig.text(.053,.38,"C    第 18 拍压力的来源",weight="bold",size=13)
x = [r["t"] for r in history]
past = [r["past_p_pa"]/1000 for r in history]
total = [r["total_p_pa"]/1000 for r in history]
c.fill_between(x,0,past,color="#BBD9EB",label="前 17 拍")
c.fill_between(x,past,total,color="#93D9C9",label="本拍")
c.plot(x,total,color=ink,lw=1.9,label="合计")
c.set_xlim(0,1)
c.set_xticks([0,.25,.5,.75,1])
c.set_ylabel("压力 (kPa)")
c.set_ylim(0,22)
c.set_xlabel("本拍时间 (s)")
c.legend(ncol=3,frameon=False,loc="upper right",fontsize=9,columnspacing=1,handlelength=1.3)
fig.text(.555,.38,"D    各拍与周期稳态解的相对 L² 差",weight="bold",size=13)
for field,color,label in [("p_pa",blue,"压力"),("q_m3_s",orange,"流量")]:
    samples = [r for r in cycles if r["field"]==field and r["substeps"]==2]
    d.semilogy([r["beat"] for r in samples],[100*r["relative_L2"] for r in samples],
               color=color,marker="o",lw=2,ms=3.5,label=label)
d.set_yticks([.001,.01,.1,1,10,100],["0.001%","0.01%","0.1%","1%","10%","100%"])
d.minorticks_off()
d.set_ylim(.00085,125)
d.set_xlim(.5,18.5)
d.set_xticks([1,5,10,15,18])
d.set_xlabel("心拍序号")
d.legend(loc="upper right",frameon=False,fontsize=9)
fig.text(.054,.025,f"第 18 拍的平均压力中，前 17 拍贡献了 {sum(past)/sum(total):.2%}。两组结果均为模型计算，采用不同驱动与末端条件。",size=10,color=muted)
out = Path(sys.argv[1])
if out.suffix==".svg":
    fig.savefig(out,metadata={"Date":None})
    out.write_text("\n".join(s.rstrip() for s in out.read_text(encoding="utf8").splitlines())+"\n",
                   encoding="utf8",newline="\n")
else:
    fig.savefig(out,dpi=120)
