"""Parameters of a zero-mean, two-tone tube test with a static-pressure RCR."""
from math import pi, sqrt

RHO, MU = 1060., .004
R, H, E = .003, .0003, 600000.
A0, L, PERIOD = pi*R**2, .24, .5
C0 = sqrt(2*E*H/(3*RHO*R))
MODULUS = RHO*C0**2
RP, RD, CAP = 1.4e8, 3.5e8, 4.e-10
PHI = 3000.
SITES = (1/6, 1/2, 5/6)
CYCLES, TOP, ARCHIVE = 10, 12, 48
LEVELS = (.075, .15, .30, .60)
MESHES = (81, 159, 321, 639, 1281)
GRID_CELLS = (159, 321, 639, 1281)
GRID_STEPS = (40992, 81984, 163968)
FIELDS = ("p", "q", "a")
INTERIOR = "interior_gradient"
KEYS = ("boundary", "cells", "steps_per_cell", "amplitude_m_s")


def cases():
    for n in MESHES:
        for a in LEVELS:
            for sign in (1, -1):
                yield INTERIOR, n, 32, sign*a
        for boundary in ("zero_gradient", "elastic"):
            yield boundary, n, 32, .30
    for a in LEVELS:
        for sign in (1, -1):
            yield INTERIOR, 639, 64, sign*a


def params(key):
    return dict(zip(KEYS, key))


def grid_cases():
    # Vary the spatial and temporal axes separately. Every mesh has cell
    # centres at x/L = 1/6, 1/2 and 5/6, including the two intermediate meshes.
    for steps in GRID_STEPS:
        for n in GRID_CELLS:
            yield INTERIOR, n, steps/n, .60
