"""Synthetic single beat with two systolic peaks and a delayed distal copy."""
import csv
from math import cos, exp, pi
import sys


def pressure(t):
    points = [(0, 0), (.04, 0), (.15, 3200), (.19, 2900), (.24, 4000),
              (.36, 1600), (.42, 1900), (1, 0)]
    for (a, pa), (b, pb) in zip(points, points[1:]):
        if t <= b:
            return pa+(pb-pa)*(.5-.5*cos(pi*(t-a)/(b-a)))
    raise ValueError(t)


def station(index, area, scale):
    t = (index % 500)/500
    dp = scale*pressure(t)
    # A late backward component bends the loop after the early linear rise.
    backward = scale*1200*exp(-((t-.27)/.052)**2)
    velocity = .035+(dp-2*backward)/5300
    a = area*(1+dp/40000)
    return 10000+dp, velocity*a, a


if __name__ == "__main__":
    rows = csv.writer(sys.stdout, lineterminator="\n")
    rows.writerow(["cycle", "t"]+[s+"_mid_"+k for s in ("root", "left") for k in ("p", "q", "area")])
    for i in range(500):
        rows.writerow([1, i/500, *station(i, .0004, 1), *station(i-50, .0002, 1.1)])
