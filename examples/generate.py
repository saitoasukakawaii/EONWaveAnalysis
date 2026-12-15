"""One synthetic periodic second, sampled on a half-open 500 Hz grid."""
import csv
from math import cos, pi, sin
import sys

Z = 13_250_000


def incident(t):
    a = 2 * pi * t
    return 600 * sin(a) + 250 * cos(2*a) + 100 * sin(5*a) + 50 * cos(9*a)


def generate(stream):
    rows = csv.writer(stream, lineterminator="\n")
    ids = ["root", "fork", "left", "right"]
    rows.writerow(["cycle", "t"] + [s+"_mid_"+k for s in ids for k in ("p", "q")])
    for k in range(500):
        t = k / 500
        # First returns only. A left echo of 0.5 crosses the fork with
        # pressure transmission 0.5 upstream and into the right branch.
        signals = [
            (incident(t), .25*incident(t-.2), Z, .0001),
            (incident(t-.05), .25*incident(t-.15), Z, .0001),
            (incident(t-.1), .5*incident(t-.1), 2*Z, .00005),
            (incident(t-.125)+.25*incident(t-.225), 0, 2*Z, .00005),
        ]
        row = [1, t]
        for f, b, z, q in signals:
            row.extend((10000+f+b, q+(f-b)/z))
        rows.writerow(row)


if __name__ == "__main__":
    generate(sys.stdout)
