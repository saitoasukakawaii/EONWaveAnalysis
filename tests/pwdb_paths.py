"""Offline checks of PWDB units, partial segments, variable cycles and signed clocks."""
import csv
import math
from pathlib import Path
import sys
from types import SimpleNamespace

try:
    import numpy as np
except ImportError:
    sys.exit(77)

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"tools"))
from pwdb_pua import FS, SENSORS, local
from pwdb_origins import Beat, assignments
from pwdb_paths import PAIRS
from validate_pwdb_paths import compare
from validate_pwdb_speed import ROUTES, contrast, routes, tangent, velocity, wrap


def close(x, y):
    assert np.allclose(x, y, rtol=1.e-11, atol=1.e-13, equal_nan=True), (x, y)


def repeat(x):
    return np.full(2, x)


rho, radius, c = 1060., .006, 6.
stiffness = 1.5*rho*c*c
constants = SimpleNamespace(rho=repeat(rho), k=np.tile([0., -13.5, 10*stiffness], (2, 1)),
                            gamma_b0=repeat(600.), gamma_b1=repeat(150.))
# Two subjects, second network twice as long. Keep single routes
# connected and split the upper and lower limb branches explicitly.
links = np.tile(np.arange(100, 216), (2, 1))
g = SimpleNamespace(inlet_radius=np.full((2, 116), radius), outlet_radius=np.full((2, 116), radius),
                    length=np.repeat(np.array([[.1], [.2]]), 116, axis=1),
                    inlet_node=links.copy(), outlet_node=links+300)
for site, trunk in ROUTES.items():
    for u, v in zip(trunk, trunk[1:]+(SENSORS[site][0],)):
        g.inlet_node[:, v-1] = g.outlet_node[:, u-1]
d = SimpleNamespace(config=SimpleNamespace(network=g, constants=constants))
params = local(d, "Brachial")
close(params["gamma"], .6+.0015/(2*radius))
close(params["speed"], c)
close(params["area"], np.pi*radius**2)
close(params["tau"], params["gamma"]/(rho*c*c*radius*np.sqrt(np.pi)))
g.length[:, 40] = (.011, np.nextafter(.011, np.inf))
iliac = local(d, "IliacBif")
assert iliac["gamma"][0] == iliac["tau"][0] == 0 < iliac["law_gamma"][0]
assert iliac["gamma"][1] == iliac["law_gamma"][1] > 0
close(iliac["speed"], c)
g.length[:, 40] = (.1, .2)
network = routes(d, 16)
for site, count in (("AorticRoot", 0), ("Carotid", 2.5), ("IliacBif", 10),
                    ("Femoral", 12.5), ("AntTibial", 14), ("Brachial", 4.75), ("Radial", 6)):
    distance = count*np.array([.1, .2])
    close(network[site][0], distance)
    close(network[site][1], distance/c)
constants.k[:, 0] = 3.e6
g.outlet_radius[:, 20] = .001
g.inlet_radius[:, 20] = .008
def inv_speed(r):
    return np.sqrt(1.5*rho/(3.e5*np.exp(-1350*r)+stiffness))


# Closed form for integral dt / c(r(t)), where r(t) = .008-.007*t.
def primitive(t):
    y = math.sqrt(stiffness/3.e5)*math.exp(675*(.008-.007*t))
    return -math.asinh(y)/(675*.007*c)


pred = 4*inv_speed(radius)+primitive(.75)-primitive(0.)
close(routes(d, 16)["Brachial"][1], pred*np.array([.1, .2]))
g.inlet_node[0, 20] = -1
try:
    routes(d, 16)
    raise AssertionError("accepted disconnected route")
except ValueError:
    pass

n = 407
grid = np.arange(n)
p = np.exp(-((grid-65)/25)**2)
for shift in (3, -4, 116, -110, 351):
    delta = tangent(np.roll(p, shift))-tangent(p)
    close(wrap(delta-shift/FS, n/FS), 0.)
# Ramp removal depends on the cut. Moving the Gaussian away from the
# seam suppresses this effect, leaving just the single-sample shift.
assert abs(contrast(p, p, .05, 0)-.05) > 1.e-5
centered = np.roll(p, 120)
close(contrast(centered, centered, .05, 0), .05)
close(contrast(centered, centered, .05, 1), .052)
close(wrap(.806, .81), -.004)
close(wrap(.806, .814), -.008)
# The original first sample may be one or two steps from a wrapped foot.
close(wrap(.10+wrap(.806, .81)-wrap(.806, .814), .814), .104)
delay = np.array([-.3, 0., .001, .002, .1, .4, .5])
close(velocity(.5, delay, .8), [np.nan, np.nan, np.nan, 250, 5, np.nan, np.nan])
close(velocity(.5, delay, .8, .002), [np.nan, np.nan, np.nan, np.nan, 5, np.nan, np.nan])


def checks(subject, key, expected_shifts, expected_choices):
    # The full joint assignments are required, including the sites
    # outside the target pair. No speed label is stored with these clocks.
    cases = Path(__file__).resolve().parents[1]/"examples"/"pwdb"/"path-clock-cases.csv"
    with cases.open() as f:
        rows = {r["site"]: r for r in csv.DictReader(f) if int(r["subject"]) == subject}
    assert set(rows) == set(ROUTES)
    beats = {s: Beat(int(r["n"]), float(r["onset_s"]), float(r["ppg_s"])) for s, r in rows.items()}
    _, viable = assignments(beats, PAIRS)
    assert len(viable) == expected_choices
    starts = {s: np.array([[v[s]] for v in viable]) for s in beats}
    clocks = {}
    for s, r in rows.items():
        f = np.array([float(r["foot_s"])])
        size = np.array([beats[s].n])
        clocks[s] = dict(n=size, onset=np.array([beats[s].pressure_s]), raw=f, foot=wrap(f, size/FS))
    period = beats["AorticRoot"].n/FS
    configured = 60/float(rows["AorticRoot"]["hr_bpm"])
    u, v = PAIRS[key]
    lag = compare(clocks, starts, u, v, period, configured)
    close((lag["signed"]-lag["export"]).ravel(), expected_shifts)
    for j, raw in enumerate(viable):
        value = (raw[v]-raw[u])/FS+float(rows[v]["foot_s"])-float(rows[u]["foot_s"])
        close(lag["configured"][j], math.remainder(value, configured))
        close(lag["sample"][j], math.remainder(value, period))
    return lag


checks(50, "ca", [0., -.002], 2)
checks(82, "fa", [-.004], 1)
result = checks(4357, "rf", [.002], 1)
close(.0775/result["export"], 12.00510956328619)
close(.0775/result["signed"], 9.165540170833198)
