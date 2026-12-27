"""Show local wall fits, timing sign changes and common-case errors."""
import csv
from pathlib import Path
import sys

import matplotlib as mpl
from matplotlib import pyplot as plt
import numpy as np

from validation_plot import chinese_font, save_plot

base, dest = map(Path, sys.argv[1:])
example = Path(__file__).resolve().parents[1]/"examples"/"pwdb"/"PUA.csv"


def read(name):
    with (base/("pwdb-"+name+".csv")).open() as f:
        return list(csv.DictReader(f))


wall = {r["site"]: r for r in read("wall") if r["harmonics"] == "20"}
methods = {r["method"]: r for r in read("local") if r["site"] == "all"}
labels = dict(AorticRoot="主动脉根部", ThorAorta="胸主动脉", AbdAorta="腹主动脉", IliacBif="髂分叉",
              Carotid="颈动脉", SupTemporal="颞浅动脉", SupMidCerebral="大脑中动脉分支",
              Brachial="肱动脉", Radial="桡动脉", Digital="指动脉", CommonIliac="髂动脉测点",
              Femoral="股动脉", AntTibial="胫前动脉")
y = np.arange(len(labels))
ink, grey, grid, pine, rust, navy = "#142E43", "#435C70", "#D9E4E9", "#007468", "#B65022", "#2D5983"
mpl.rcParams.update({"font.family": [chinese_font(), "DejaVu Sans", "sans-serif"],
                     "font.size": 10, "axes.unicode_minus": False, "text.color": ink,
                     "axes.labelcolor": grey, "xtick.color": grey, "ytick.color": grey,
                     "svg.fonttype": "none", "svg.hashsalt": "eon-pwdb-wall"})
fig = plt.figure(figsize=(14.1, 9.9), facecolor="white")
fig.text(.048, .94, "PWDB    /    局部波速与管壁黏弹时间", size=21, weight="bold")
flips = sum(int(r["sign_change"]) for r in wall.values())
fig.text(.049, .899, f"4,374 名虚拟受试者    ·    20 阶回归    ·    56,862 条记录中有 {flips:,} 条在 ±1 ms 移位试验中出现黏性项变号",
         size=11, color=grey)


def panel(x, z, w, h, title, note, top=True):
    fig.text(x, z+h+.061, title, size=13, weight="bold")
    fig.text(x, z+h+.027, note, color=grey, size=9.5)
    ax = fig.add_axes([x, z, w, h])
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=6)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=grid, lw=.7)
    if top:
        ax.set_ylim(len(labels)-.5, -.5)
        ax.set_yticks(y, labels=[])
        ax.axhspan(2.5, 3.5, color="#FFF1E8")
    return ax


def field(name):
    return np.array([float(wall[k][name]) for k in labels])


a = panel(.155, .451, .241, .33, "黏弹时间中位数  ·  ms", "空心为脚本设定，实心为拟合，叉号为短段未置零")
a.set_yticks(y, labels=labels.values())
a.set_xlim(-.22, 8.16)
a.set_xticks([0, 2, 4, 6, 8])
for j, (u, v, raw) in enumerate(zip(field("median_script_ms"), field("median_fit_ms"), field("median_law_ms"))):
    a.plot([u, v], [j, j], color="#A1B4BF", linewidth=2)
    a.scatter(u, j, edgecolor=navy, facecolor="white", lw=1.5, s=73, zorder=3)
    a.scatter(v, j, color=pine, s=27, zorder=4)
    if raw != u:
        a.scatter(raw, j, marker="x", color=rust, lw=1.6, s=48, zorder=4)
    a.text(max(u, v, raw)+.29, j, f"{v:.3f}" if raw != u else f"{v:.2f}", size=9, va="center")
b = panel(.446, .451, .206, .33, "相对压力残差  ·  %", "圆点为中位数，右端为第 95 百分位")
b.set_xscale("log")
b.set_xlim(.001, 1.2)
b.set_xticks([.001, .01, .1, 1], labels=["0.001", "0.01", "0.1", "1"])
b.minorticks_off()
b.hlines(y, field("median_residual_pct"), field("p95_residual_pct"), color="#A0C5C2", lw=3)
b.scatter(field("median_residual_pct"), y, color=pine, s=30, zorder=3)
c = panel(.707, .451, .23, .33, "±1 ms 内变号的比例", "比较同一波形的压力超前、同步与滞后结果")
sign = 100*field("sign_change")/field("n")
c.set_xlim(0, 126)
c.set_xticks([0, 50, 100], labels=["0%", "50%", "100%"])
c.barh(y, sign, height=.52, color=rust)
for j, v in enumerate(sign):
    c.text(v+2.7, j, f"{v:.1f}%" if 0 < v < 100 else f"{v:.0f}%", va="center", size=9.3, color=ink)

d = panel(.128, .111, .342, .208, "共同样本相对设定波速的 MAE  ·  m/s",
          "44,762 条均可计算的记录，横轴用对数尺度", False)
display = dict(pu="PU", sos="平方和", lndu="lnDU", qa="QA", pu_lndu_mean="PU、lnDU 均值",
               d2p="舒张 D²P", d2p_cycle="全拍 D²P", wall="参考面积 P–A")
order = sorted(display, key=lambda k: float(methods[k]["common_mae_m_s"]))
values = [float(methods[k]["common_mae_m_s"]) for k in order]
d.set_xscale("log")
d.set_xticks([.001, .01, .1, 1], labels=["0.001", "0.01", "0.1", "1"])
d.minorticks_off()
d.set_yticks(range(len(order)), labels=[display[k] for k in order])
d.set_xlim(.001, 7.4)
d.set_ylim(len(values)-.5, -.5)
for i, v in enumerate(values):
    d.hlines(i, .001, v, lw=2.3, color=grid)
    d.scatter(v, i, color=pine if i == 0 else navy, s=30, zorder=3)
    d.text(v*1.21, i, f"{v:.4f}" if v < .01 else f"{v:.3f}", va="center", size=9.4)
e = panel(.57, .111, .375, .208, "同一受试者，改变 P 相对 A 的时差",
          "第 1 号，正值表示压力超前，纵轴为拟合的黏弹时间（ms）", False)
e.set_xlim(-1, 1.65)
e.set_ylim(-1.4, 4.15)
e.set_yticks([-1, 0, 1, 2, 3, 4])
e.set_xticks([-1, -.5, 0, .5, 1], labels=["-1", "-0.5", "0", "0.5", "1 ms"])
e.axhline(0., color=ink, lw=.9)
shift = np.linspace(-1, 1, 201)
colors = {"AorticRoot": pine, "IliacBif": rust, "Carotid": navy}
with example.open() as stream:
    for row in csv.DictReader(stream):
        site = row["site"]
        if site not in colors or row["subject"] != "1":
            continue
        data = np.array([[float(row[f"{k}{i}"]) for i in range(1, (len(row)-6)//3+1)] for k in "pa"])
        p, a0 = data[:, np.isfinite(data[0])]
        x = np.fft.rfft(np.sqrt(a0))[1:21]
        w = np.arange(1, 21)*2*np.pi*500/len(p)
        cross = np.fft.rfft(p)[1:21]*np.conj(x)*np.exp(1j*np.outer(shift*.001, w))
        k = np.sum(cross.real, axis=1)/np.sum(abs(x)**2)
        tau = 1000*np.sum(w*cross.imag, axis=1)/np.sum(abs(x*w)**2)/k
        e.plot(shift, tau, color=colors[site], lw=2)
        e.scatter([0.], [tau[100]], color=colors[site], s=24, zorder=4)
        e.text(1.05, tau[-1], labels[site], va="center", color=colors[site])
fig.text(.049, .033, "波速换算使用已知参考面积和密度。拟合与模拟共享壁面方程，时差仅用于敏感性分析。", color=grey)
save_plot(fig, dest, 110)
