"""Rebuild the RCR comparison. Requires Matplotlib and a Chinese font."""
import csv
import math
from pathlib import Path
import sys
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.font_manager import get_font_names

replay = len(sys.argv)>2
data = Path(sys.argv[2]) if replay else Path(__file__).resolve().parents[1]/"validation"


def table(name):
    with (data/name).open() as f:
        return [{k:float(v) if k not in ("site","field") else v for k,v in row.items()}
                for row in csv.DictReader(f)]


root, probe = table("rcr-root.csv"), table("rcr-probe.csv")
laws = {int(r["id"]):r for r in table("root-8/terminals.csv" if replay else "rcr-terminals.csv")}
scores = [r for r in table("rcr-check.csv") if r["mesh"]==2]
font = next(f for f in ("Microsoft YaHei", "Noto Sans CJK SC", "PingFang SC", "SimHei") if f in get_font_names())
ink, muted, grid = "#132F45", "#42617A", "#D5E2EA"
blue, teal, red, gold = "#19598B", "#009685", "#BA4829", "#94651B"
mpl.rcParams.update({"font.family":font, "font.size":10, "svg.fonttype":"none",
                     "svg.hashsalt":"rcr", "text.color":ink, "axes.labelcolor":muted,
                     "xtick.color":muted, "ytick.color":muted, "axes.unicode_minus":False})
fig = plt.figure(figsize=(11.3,8.35))
fig.text(.06,.94,"外周反射如何改变主动脉波形？",size=21,weight="bold")
fig.text(.062,.892,"55 段动脉  /  28 个 RCR 末端  /  40 ms 流量脉冲     ·     外周分量取 RCR 结果与吸收末端结果之差",size=11,color=muted)
a=fig.add_axes([.097,.551,.852,.229])
b=fig.add_axes([.097,.15,.389,.228])
c=fig.add_axes([.572,.15,.377,.228])
for ax in (a,b,c):
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6)
    ax.grid(axis="y",color=grid,lw=.8)
    ax.set_axisbelow(True)
    ax.axhline(0,color="#89A3B3",lw=.9)
for ax in (a,b):
    ax.set_xlim(0,500)
    ax.set_xlabel("时间 (ms)", labelpad=4)


def curves(ax, records, field, factor=1):
    t=[1000*r["t"] for r in records]
    for key,color,style,label,width in [("single",gold,"--","仅一次外周反射",1.7),
                                       ("repeated",red,"-","两次及以上",1.7),
                                       ("native2",teal,"-","1D 细网格",3.7),
                                       ("peripheral",ink,(0,(4,2)),"全部外周反射",1.5)]:
        ax.plot(t,[factor*r[key+"_"+field] for r in records],color=color,ls=style,label=label,lw=width)


fig.text(.06,.826,"A    升主动脉入口后向压力的外周分量",size=13,weight="bold")
curves(a,root,"pb_pa")
a.set_ylim(-.21,1.10)
a.set_ylabel("压力 (Pa)")
a.set_xticks(range(0,501,50))
a.legend(loc="upper left",frameon=False,ncol=2,fontsize=9.5)
fig.text(.535,.826,"多次反射先抵消部分回波，随后增强回波",color=red,size=11)
fig.text(.06,.418,"B    第 27 段中点流量的外周分量",size=12.5,weight="bold")
curves(b,probe,"q_m3_s",1e9)
b.set_ylim(-54,31)
b.set_ylabel("流量 (μL/s)")
fig.text(.535,.418,"C    局部压力反射系数随频率变化",size=12.5,weight="bold")
freq=[i/20 for i in range(401)]
for node,color in [(10,blue),(34,teal),(26,red)]:
    r=laws[node]
    gain=[abs(r["gamma_high"]+(r["gamma_dc"]-r["gamma_high"])/(1+2j*math.pi*f*r["tau_s"])) for f in freq]
    c.plot(freq,gain,color=color,lw=2,label=f"末端 {node}")
c.set_ylim(0,1)
c.set_xlim(0,20)
c.set_ylabel("反射系数幅值")
c.set_xlabel("频率 (Hz)",labelpad=4)
c.legend(frameon=False,loc="upper right")
fig.text(.06,.037,"外周分量相对 L² 误差     "+ "      /      ".join(
    f'{label}   {r["peripheral_L2"]:.3%}' for label,r in zip(["入口后向压","第 27 段压力","第 27 段流量"],scores)),
    weight="bold",size=11)
out=Path(sys.argv[1])
if out.suffix==".svg":
    fig.savefig(out,metadata={"Date":None})
    out.write_text("\n".join(s.rstrip() for s in out.read_text(encoding="utf8").splitlines())+"\n",
                   encoding="utf8",newline="\n")
else:
    fig.savefig(out,dpi=120)
