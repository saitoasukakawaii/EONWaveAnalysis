"""Render the paired 55-vessel terminal experiment from saved validation tables."""
import csv
from pathlib import Path
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt

replay = len(sys.argv) == 3
data = Path(sys.argv[2]) if replay else Path(__file__).resolve().parents[1]/"validation"


def read(name):
    with (data/name).open() as stream:
        return list(csv.DictReader(stream))


site = {int(r["node"]): r for r in read("base-1e-8/returns.csv" if replay else "returns55.csv")}
paired = read("paired.csv" if replay else "returns-paired.csv")
_, fine = read("returns-check.csv")
ink, muted, faint = "#102E43", "#426078", "#D9E3EC"
blue, teal, orange = "#215B99", "#008476", "#C45221"
mpl.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "eon-returns-55",
                     "font.size": 10, "text.color": ink, "axes.labelcolor": muted,
                     "xtick.color": muted, "ytick.color": muted})
fig = plt.figure(figsize=(11.8, 8.3))
fig.text(.065, .934, "Which reflections reach the aortic root?", fontsize=21, weight="bold")
fig.text(.066, .896, "55-artery model    /    Pressure waves    /    40 ms inflow pulse    /    One terminal resistance changed", color=muted)
a = fig.add_axes([.10, .575, .48, .205])
b = fig.add_axes([.10, .135, .855, .251])
for ax in (a, b):
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=7)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=faint, lw=.9)


def points(ids):
    return [[float(site[i][k]) for i in ids] for k in ("distance_m", "sensitivity")]


fig.text(.066, .826, "A    Direct return from a unit local reflector", fontsize=13, weight="bold")
a.set_yscale("log")
a.set_xlim(0, 1.5)
a.set_ylim(.0035, 1.4)
a.set_xticks([0, .3, .6, .9, 1.2, 1.5])
a.set_yticks([.005, .01, .03, .1, .3, 1], ["0.5%", "1%", "3%", "10%", "30%", "100%"])
a.minorticks_off()
a.set_xlabel("Path length from root (m)", labelpad=6)
a.scatter(*points(site), color="#90A8BD", s=22, alpha=.85)
route = [1, 2, 14, 18, 27, 28, 35, 37, 39, 41, 43, 44, 46, 49]
a.plot(*points(route), color=blue, lw=1.65, marker="o", ms=4)
for i, color, offset in [(26, orange, (-29, -4)), (27, blue, (7, 5)), (49, blue, (-41, -15))]:
    x, y = points([i])
    a.scatter(x, y, s=57, color=color, zorder=4, edgecolor="white")
    a.annotate(str(i) if i != 49 else "49 / 55", (x[0], y[0]), xytext=offset,
               textcoords="offset points", color=color, weight="bold")
fig.text(.636, .773, "Two branches at node 18", weight="bold", fontsize=12)
for i, x, color in [(26, .636, orange), (27, .798, blue)]:
    fig.text(x, .716, f"Node {i}", color=color, weight="bold")
    fig.text(x, .667, f'{float(site[i]["sensitivity"]):.2%}', fontsize=21, weight="bold", color=color)
    fig.text(x, .633, f'{100*float(site[i]["distance_m"]):.1f} cm from root', color=muted)
fig.text(.636, .551, "Similar travel distances can give very different\nreturns. The smaller branch transmits less of\nthe backward wave to the parent vessel.",
         linespacing=1.45, color=muted)
fig.text(.066, .437, "B    Root response when terminal 26 changes from Zc to 3 Zc", fontsize=13, weight="bold")
b.axhline(0, color="#8AA0B1", lw=.9)
b.set_xlim(80, 200)
b.set_ylim(-.04, .113)
b.set_xticks(range(80, 201, 20))
b.set_yticks([-.03, 0, .03, .06, .09])
b.set_xlabel("Time after flow onset (ms)", labelpad=6)
b.set_ylabel("Change in backward pressure (Pa)", fontsize=9, labelpad=10)
t = [1000*float(r["t"]) for r in paired]
for k, color, style, label, width in [
        ("first_pa", orange, "--", "First return only", 1.9),
        ("fine_pa", teal, "-", "1D finite volume", 3.5),
        ("all_pa", ink, (0, (4, 2)), "Multiple reflections", 1.65)]:
    b.plot(t, [float(r[k]) for r in paired], linestyle=style, color=color, lw=width, label=label)
b.legend(loc="upper right", ncol=1, frameon=False, bbox_to_anchor=(.86, 1.05))
time = 1000*float(fine["delay_s"])
b.annotate(f"First return\n{time:.2f} ms", (time, 0), (82, .034), color=muted,
           arrowprops={"arrowstyle": "->", "color": muted})
fig.text(.066, .033, f'Full 200 ms record   /   Relative L² error against fine mesh     '
         f'First return {float(fine["first_only_relative_L2"]):.2%}     •     Multiple reflections {float(fine["relative_L2"]):.2%}',
         color=ink, weight="bold", fontsize=10)
out = Path(sys.argv[1])
if out.suffix == ".svg":
    fig.savefig(out, metadata={"Date": None})
    out.write_text("\n".join(line.rstrip() for line in out.read_text(encoding="utf8").splitlines())+"\n",
                   encoding="utf8", newline="\n")
else:
    fig.savefig(out, dpi=120)
