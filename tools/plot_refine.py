"""Plot the nonlinear update and zero-flow benchmark from validate_refine.py output."""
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


fits = read("refine-iterations")
held = read("refine-traces")
history = read("arrest-pressure")
audit = read("arrest-summary")[0]
blue,teal,rust = "#225482","#00796B","#BF4C29"
ink,muted,grid = "#0B2C42","#466279","#DDE6EE"
font = next(f for f in ("Microsoft YaHei","Noto Sans CJK SC","PingFang SC","SimHei") if f in get_font_names())
mpl.rcParams.update({"font.family":font,"font.size":10,"axes.unicode_minus":False,
                     "text.color":ink,"axes.labelcolor":muted,"xtick.color":muted,"ytick.color":muted,
                     "svg.fonttype":"none","svg.hashsalt":"eon-refine20"})
fig = plt.figure(figsize=(12.8,9.2))
fig.text(.05,.941,"非线性复算能否区分第 26 和 31 号出口？",size=20,weight="bold")
fig.text(.05,.897,"55 段动脉   /   28 个 RCR 末端   /   12 路测量   /   两组候选各更新两次，设定变化位于第 11、26、47 号出口",
         size=10.8,color=muted)
a = fig.add_axes([.11,.594,.343,.19])
b = fig.add_axes([.608,.594,.337,.19])
c = fig.add_axes([.11,.14,.343,.194])
d = fig.add_axes([.649,.14,.295,.194])
for ax in (a,b,c,d):
    ax.set_axisbelow(True)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6)
    ax.grid(axis="x" if ax is d else "y",color=grid,lw=.9)
fig.text(.05,.823,"A    每次完整求解后的相对误差",size=13,weight="bold")
fig.text(.533,.823,"B    未参与拟合的第 26 段流量变化",size=13,weight="bold")
a.set_yscale("log")
a.minorticks_off()
a.set_ylim(.047,60)
a.set_yticks([.1,1,10],["0.1%","1%","10%"])
a.set_xlim(-.22,2.36)
a.set_xticks([0,1,2],["初次复算","第 1 次更新","第 2 次更新"])
for rank,color,name in [(1,rust,"11、31、47"),(2,teal,"11、26、47")]:
    y = [100*float(r["native_L2"]) for r in fits if int(r["rank"])==rank]
    a.plot(range(len(y)),y,color=color,lw=2.2,marker="o",label=name)
    for i,v in enumerate(y):
        a.annotate(f"{v:.2f}%" if v>1 else f"{v:.3f}%",(i,v),xytext=(0,8 if rank==1 or i==2 else -17),
                   textcoords="offset points",ha="center",color=color,size=9.3)
a.legend(frameon=False,ncol=2,loc="upper center",bbox_to_anchor=(.5,-.19))
for col,color,style,label in [("observed",ink,"-","设定负载"),("rank1",rust,"--","含 31 号"),
                               ("rank2",teal,(0,(1.2,1.5)),"含 26 号")]:
    b.plot([float(r["t"]) for r in held],[1e6*float(r["m26_mid_q_"+col]) for r in held],
           lw=3.4 if col=="observed" else 2.4,ls=style,color=color,label=label)
b.set_ylabel("流量差 (mL/s)",labelpad=6)
b.set_xlim(0,1)
b.set_xticks([0,.25,.5,.75,1],["0","0.25","0.50","0.75","1 s"])
b.legend(frameon=False,ncol=3,loc="upper center",bbox_to_anchor=(.5,-.19),fontsize=9.5,columnspacing=1.4)
fig.add_artist(plt.Line2D([.05,.95],[.474,.474],color=grid,lw=1,transform=fig.transFigure))
fig.text(.05,.428,"历史压力验证    /    从第 14 拍射血前的同一状态出发，入口流量连续两拍置零",size=11,color=muted)
fig.text(.05,.373,"C    相对非线性停流解的压力偏差",size=13,weight="bold")
fig.text(.533,.373,"D    入口后向与前向波强绝对积分之比",size=12.5,weight="bold")
for name,color,label in [("exponential",rust,"单指数"),("w2",teal,"分布式 W2")]:
    c.plot([float(r["t"]) for r in history],[float(r[name+"_error_pa"]) for r in history],lw=2.2,
           color=color,label=label+f'   {float(audit[name+"_rmse_pa"]):.1f} Pa')
c.set_xlim(0,2)
c.set_xticks([0,.5,1,1.5,2],["0","0.5","1.0","1.5","2 s"])
c.set_ylabel("压力差 (Pa)",labelpad=6)
c.legend(frameon=False,ncol=2,loc="upper center",bbox_to_anchor=(.48,-.18),fontsize=9.3)
for i,(key,label,color) in enumerate([("raw","未扣除历史",muted),("exponential","单指数",rust),
                             ("w2","分布式 W2",teal),("arrest","非线性停流",blue)]):
    v = float(audit[key+"_wi_ratio"])*100
    d.barh(3-i,v,color=color,height=.48)
    d.text(v+.7,3-i,f"{v:.2f}%",color=color,va="center",weight="bold",size=9.6)
d.set_yticks([3,2,1,0],["未扣除历史","单指数","分布式 W2","非线性停流"])
d.set_xlim(0,44)
d.set_xticks([0,10,20,30,40],["0","10%","20%","30%","40%"])
fig.text(.052,.025,"图 C 图例中的数值为两拍均方根误差。图 D 统一采用参考波速和相同的入口速度。",size=9.5,color=muted)
out = Path(sys.argv[1])
if out.suffix==".svg":
    fig.savefig(out,metadata={"Date":None})
    out.write_text("\n".join(s.rstrip() for s in out.read_text(encoding="utf8").splitlines())+"\n",
                   encoding="utf8",newline="\n")
else:
    fig.savefig(out,dpi=120)
