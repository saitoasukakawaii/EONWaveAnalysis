"""Plot a validate_shear.py run and the stored three-grid comparison."""
import csv
from pathlib import Path
import sys

import matplotlib as mpl
from validation_plot import chinese_font, save_plot
import matplotlib.pyplot as plt
import numpy as np

project = Path(__file__).resolve().parents[1]
run, dest = map(Path, sys.argv[1:3])


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def column(data, key):
    return np.array([float(r[key]) for r in data])


table = rows(run/"41"/"bins256"/"shear.csv")
source = run/"41"/"tube.csv"
native = rows(source if source.exists() else project/"examples"/"womersley"/"tube41.csv")
summary = rows(run/"summary.csv")
if len(summary) == 4:
    summary = rows(project/"validation"/"womersley-shear.csv")
t = column(table, "phase_s")*1000
u, tau, steady = (column(table, k) for k in ("u_band_m_s", "womersley_pa", "poiseuille_pa"))
reference = column(native, "native_wss_pa")
if len(summary) != 12 or len(t) != 1024 or not np.allclose(t, column(native, "t")*1000):
    raise ValueError("expected the complete three-grid summary and mid-tube cycle")

font = chinese_font()
blue, teal, rust = "#25578B", "#00766A", "#B44524"
ink, muted, grid, highlight = "#0B2C42", "#466279", "#DCE5ED", "#FBE9CD"
mpl.rcParams.update({"font.family": [font, "DejaVu Sans", "sans-serif"], "font.size": 10,
                     "axes.unicode_minus": False,
                     "text.color": ink, "axes.labelcolor": muted, "xtick.color": muted,
                     "ytick.color": muted, "svg.fonttype": "none", "svg.hashsalt": "eon-womersley"})
fig = plt.figure(figsize=(12.4, 9))
fig.text(.055, .942, "平均流速与壁面剪切何时反向？", size=20, weight="bold")
fig.text(.055, .902, "弹性直管中点    /    周期 320 ms    /    参考半径 4 mm    /    动力黏度 4 mPa·s",
         size=11, color=muted)
a = fig.add_axes([.103, .553, .841, .236])
b = fig.add_axes([.103, .135, .345, .238])
c = fig.add_axes([.595, .135, .349, .238])
for ax in (a, b, c):
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=grid, lw=.85)
    ax.tick_params(length=0, pad=5)
for ax in (a, b):
    ax.axhline(0, color=muted, lw=.9)
    ax.set_ylabel("轴向壁面剪切应力 (Pa)")

fig.text(.055, .842, "A    一拍的有符号剪切应力", size=13, weight="bold")
mask = (column(native, "tube_mid_q")*reference < 0)
edges = np.flatnonzero(np.diff(np.r_[False, mask, False]))
for first, last in edges.reshape(-1, 2):
    a.axvspan(first*t[1], last*t[1], color=highlight, lw=0, zorder=0)
fig.text(.55, .842, f"浅橙色区间内，流速和剪切方向相反，占全拍 {100*mask.mean():.1f}%",
         size=10, color=rust)
a.plot(t, tau, color=teal, lw=2.3, label="Womersley 频域重建")
a.plot(t[::26], reference[::26], "o", mfc="white", mec=blue, ms=4.8, mew=1.1,
       label="1D 时域参考（抽样）")
a.plot(t, steady, "--", color=rust, lw=1.8, label="Poiseuille 准稳态")
a.set(xlim=(0, 320), xticks=range(0, 321, 40), xlabel="周期内时间 (ms)")
a.legend(frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(.5, .97))

fig.text(.055, .426, "B    同一流速可对应不同的剪切", size=13, weight="bold")
b.axvline(0, color=muted, lw=.9)
b.plot(u, tau, color=teal, lw=2.2)
b.plot(u, steady, "--", color=rust, lw=1.8)
for i in (95, 380, 650, 893):
    b.annotate("", xy=(u[i+5], tau[i+5]), xytext=(u[i-5], tau[i-5]),
               arrowprops=dict(arrowstyle="-|>", color=teal, mutation_scale=14))
b.set(xlabel="截面平均流速 (m/s)", xlim=(-.37, .37), xticks=np.arange(-3, 4)/10)

fig.text(.535, .426, "C    重建与各自时域参考的相对差异", size=13, weight="bold")
for cells, color, marker in [(21, blue, "s"), (41, teal, "o"), (81, rust, "^")]:
    grid_rows = [r for r in summary if int(r["cells"]) == cells]
    c.plot(range(4), column(grid_rows, "wss_l2")*100, color=color, lw=1.7, marker=marker,
           ms=5, label=f"{cells} 单元")
c.set_yscale("log")
c.set(ylim=(.005, 5), xticks=range(4), xticklabels=["2", "16", "64", "256"],
      xlabel="保留的正频率数", ylabel="剪切应力相对 L2 误差 (%)")
c.set_yticks([.01, .03, .1, .3, 1, 3], ["0.01", "0.03", "0.1", "0.3", "1", "3"])
c.yaxis.set_minor_locator(mpl.ticker.NullLocator())
c.legend(frameon=False, loc="upper right", ncol=3, fontsize=9, columnspacing=1)
fig.text(.055, .028, "A、B 使用 41 单元的流速和面积，保留 256 个正频率。两种 Womersley 实现共用局部圆管假设。",
         size=10, color=muted)
save_plot(fig, dest, 125)
