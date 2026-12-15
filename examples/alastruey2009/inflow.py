"""Analytic approximation of Fig. 1b, normalized to the reported mean of 93 mL/s."""
import math
import sys


def pulse(t):
    # The 500 mL/s half-sine continues into a brief reversal, then a
    # linear return from -100 mL/s to zero at 0.35 s.
    low = .3*(1+math.asin(.2)/math.pi)
    if t <= low:
        return 500*math.sin(math.pi*t/.3)
    return -100*max(.35-t, 0)/(.35-low)


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) == 2 else 1000
    if n < 100:
        raise SystemExit("use at least 100 samples per beat")
    flow = [pulse(i/n) for i in range(n)]
    scale = 93e-6*n/math.fsum(flow)
    print("t,q_m3_s")
    for i, q in enumerate(flow):
        print(i/n, q*scale, sep=",")
