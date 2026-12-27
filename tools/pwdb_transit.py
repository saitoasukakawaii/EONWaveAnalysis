"""PWDB 0.2.0 pressure transit audit. Never select a candidate from the published PWV.

The starting point is the periodic pair, not a general multibeat detector.
All discrete alternatives have observable causes. The archive convention
is isolated from the signed, channel-preserving time estimate.
"""
from dataclasses import dataclass
from itertools import product
import math

import numpy as np

from pwdb_history import SCALE
from pwdb_pua import FS

WINDOW = np.arange(-7, 8)
WEIGHTS = WINDOW/(WINDOW@WINDOW)
TOL = 1e-6  # seconds, only used in scoring and reporting


@dataclass(frozen=True)
class Landmark:
    slope_at: int
    trough: int
    mean: float
    rise: float  # Pa per sample
    endpoint: bool  # a different Pa rounding preimage changed the trough
    boundary: bool  # exactly half a cycle before the peak
    tied_slope: bool  # another maximizer at floating-point precision


@dataclass(frozen=True)
class Candidate:
    signed_s: float
    archive_s: float
    rotated: int
    wrapped: bool
    swapped: bool
    trough_difference: int
    up: Landmark
    down: Landmark

    @property
    def endpoint(self):
        return self.up.endpoint or self.down.endpoint

    @property
    def boundary(self):
        return self.up.boundary or self.down.boundary

    @property
    def tied_slope(self):
        return self.up.tied_slope or self.down.tied_slope


def preimages(mmhg):
    """Nearby binary64 Pa numbers yielding this exact exported pressure."""
    pa = float(mmhg)*SCALE
    if not (0 < pa < math.inf and pa/SCALE == mmhg):
        raise ValueError("expected positive unrounded PWDB pressure in mmHg")
    return [pa]+[value for value in (math.nextafter(pa, 0.), math.nextafter(pa, math.inf))
                 if value/SCALE == mmhg]


def ramp(pa):
    # Grouping matters: the endpoints can differ by one ulp.
    return (pa+pa[0])-np.linspace(pa[0], pa[-1], len(pa))


def locations(y, tolerance_factor):
    """One periodic crest, 15-point LS rises and preceding minima."""
    n = len(y)
    peak = int(np.argmax(y))
    start = peak-(n-1)//2  # strict t_peak-t < half a beat
    before = np.arange(start, peak)
    trough = int(before[np.argmin(y[before])])
    minima = [(trough, False)]
    # The original strict comparison uses a subtraction of two absolute
    # floating-point times. Retain both outcomes on an exact grid tie.
    if not n % 2 and y[start-1] <= y[trough]:
        minima.append((start-1, True))
    slopes = np.correlate(np.r_[y[-7:], y, y[:7]], WEIGHTS, mode="valid")[before]
    tolerance = tolerance_factor*np.finfo(float).eps*max(abs(y.min()), abs(y.max()))
    highest = slopes.max()
    if not (highest > tolerance and math.isfinite(highest)):
        raise ValueError("unresolved systolic rise")
    # Earlier samples first, including when consecutive windows give
    # indistinguishable slopes. This order is independent of BLAS reductions.
    rising = np.flatnonzero(slopes >= highest-tolerance)
    points = []
    for rank, k in enumerate(rising):
        j = int(before[k])
        mean = float(np.mean(y[(j+WINDOW) % n]))
        for index, boundary in minima:
            points.append(Landmark(j, index, mean, float(slopes[k]), False, boundary, rank > 0))
    return points


def landmarks(raw, tolerance_factor):
    """Use the nominal trace first. Vary only reversible endpoint roundings."""
    pa = raw*SCALE
    y = ramp(pa)
    primary = locations(y, tolerance_factor)
    choices = [(y, point) for point in primary]
    if primary[0].trough % len(y) not in (0, len(y)-1):
        return choices
    seen = {(point.trough, point.slope_at) for point in primary}
    for left, right in product(preimages(raw[0]), preimages(raw[-1])):
        if (left, right) == (pa[0], pa[-1]):
            continue
        # Examine another endpoint encoding only when it changes which
        # of the first and last samples is the earlier minimum.
        if (((left+right)-right > left) == (y[-1] > y[0])):
            continue
        alternative = pa.copy()
        alternative[0], alternative[-1] = left, right
        trial = ramp(alternative)
        for point in locations(trial, tolerance_factor):
            key = point.trough, point.slope_at
            if key in seen:
                continue
            choices.append((trial, Landmark(point.slope_at, point.trough, point.mean, point.rise,
                                             True, point.boundary, point.tied_slope)))
            seen.add(key)
    return choices


def intercept(point, baseline):
    """Subsample offset from the center of the rising tangent."""
    j, n = point.trough, len(baseline)
    level = (baseline[(j-1) % n]+baseline[j]+baseline[(j+1) % n])/3
    return (level-point.mean)/point.rise


def compare(x, a, y, b, rotated, wrapped):
    n = len(x)
    diff = b.slope_at-a.slope_at
    lag = diff-n*round(diff/n)
    offset = lag+(b.trough-b.slope_at)-(a.trough-a.slope_at)
    # Reorder only the landmarks to audit the published implementation.
    # Always keep the ordinary signed time using each pressure's own baseline.
    same = lag+intercept(b, y)-intercept(a, x)
    cross = lag+intercept(b, x)-intercept(a, y) if offset <= 0 else same
    return Candidate(same/FS, abs(cross)/FS, rotated, wrapped, offset <= 0, offset, a, b)


def replay(up_pa, down_pa, rotation, tolerance_factor=128.):
    """Full-precision reconstructed histories, with rotation fixed by the onset clocks."""
    n = min(len(up_pa), len(down_pa))
    x = ramp(up_pa[:n])
    y = ramp(np.roll(down_pa, rotation.rotated)[:n])
    return [compare(x, a, y, b, rotation.rotated, rotation.wrapped)
            for a, b in product(locations(x, tolerance_factor), locations(y, tolerance_factor))]


def candidates(up, down, onset_up, onset_down, *, upstream_is_root=False, tolerance_factor=128.):
    """Pressure in mmHg at 500 Hz, times in seconds. No reference or distance input.

    This reduction is restricted to the PWDB periodic, single-upstroke
    comparison; see the separate checks of the multibeat assumptions.
    """
    up, down = (np.asarray(v, dtype=float) for v in (up, down))
    onset_up, onset_down = float(onset_up), float(onset_down)
    if any(v.ndim != 1 or len(v) < 30 or not np.all(np.isfinite(v) & (v > 0))
           for v in (up, down)) or abs(len(up)-len(down)) > 2:
        raise ValueError("invalid PWDB pressure pair")
    if upstream_is_root and onset_up != 0:
        raise ValueError("aortic root must define time zero")
    if not 0 < tolerance_factor < math.inf:
        raise ValueError("invalid slope tolerance")
    for origin, wave in ((onset_up, up), (onset_down, down)):
        if not (0 <= origin < len(wave)/FS and abs(origin*FS-round(origin*FS)) < 1.e-8):
            raise ValueError("unexpected PWDB onset grid")
    n = min(len(up), len(down))
    first = landmarks(up[:n], tolerance_factor)
    # The exported origins are relative to the aortic-root sample. The
    # downstream wrap vanishes modulo its cycle. An upstream wrap can
    # change the rotation by N_up - N_down if local beat lengths differ.
    steps = round((onset_down-onset_up)*FS)
    shifts = [steps+1]
    if len(up) != len(down) and not upstream_is_root:
        shifts.append(steps+1+len(up)-len(down))
    result = []
    for k, shift in enumerate(shifts):
        second = landmarks(np.roll(down, shift)[:n], tolerance_factor)
        for (x, a), (y, b) in product(first, second):
            result.append(compare(x, a, y, b, shift, bool(k)))
    return result
