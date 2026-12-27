"""Synthetic two-lumen study. Sites and candidate set fixed before fitting."""
import math

# Dyadic period keeps every prescribed knot and cycle end exactly
# representable in the native adaptive clock, including repeated cycles.
length, cells, period = .24, 20, .8125
rho, viscosity, profile, datum = 1060., .0035, 9, 8000.
area = {"T": 2.1e-4, "F": 1.4e-4}
beta = {"T": 70000., "F": 55000.}
rp, rd, cap = 3.e7, 7.e7, 1.2e-9
flap, entry_r, distal_r = 4.e-9, 8.e6, 1.1e7
entry = 1
# Zero-based cell centers fixed in physical space on odd refinements.
distal_sites = (12, 14, 16, 18)
resistance_factors = (.5, 1., 2.)
compliance_factors = (.5, 1., 2.)
layouts = {"inlet": ("p_T0",), "paired": ("p_T0", "q_F7"),
         "extended": ("p_T0", "q_F7", "q_F13", "q_F17")}
held = ("p_F9", "q_T19")
channels = layouts["extended"]+held
# Per-channel waveform RMS discrepancy budgets, not instrument specifications.
budget = {"p": 20., "q": .2e-6}
drive = {0: 12e-6, 1: -4e-6, 3: -1.5e-6, 7: -.5e-6}
samples = 256


def flow(t):
    return math.fsum(v if k == 0 else 2*v*math.cos(2*math.pi*k*t/period) for k, v in drive.items())


def cell(i, refinement):
    if refinement < 1 or not refinement % 2:
        raise ValueError("require odd refinement to preserve the centers")
    return i*refinement+refinement//2


def position(i):
    return length*(i+.5)/cells
