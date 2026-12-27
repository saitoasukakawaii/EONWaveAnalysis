"""Independent five-beat checks of the periodic PWDB transit reduction.

Use prominence on a repeated signal, then refit the selected upstroke
in absolute seconds. No PWV or other outcome enters this comparison.
"""
from dataclasses import dataclass

import numpy as np
from scipy.signal import find_peaks

from pwdb_pua import FS


@dataclass(frozen=True)
class Rise:
    clock: int
    trough: int
    slope: float
    intercept: float
    wave: np.ndarray

    def foot(self, baseline):
        level = np.mean(baseline[self.trough-1:self.trough+2])
        return (level-self.intercept)/self.slope


def repeated(pressure):
    n = len(pressure)
    corrected = pressure+pressure[0]-np.linspace(pressure[0], pressure[-1], n)
    y = np.tile(corrected, 5)
    # Check that the interior beats have just one prominent crest each.
    peaks = find_peaks(y, prominence=2.5*np.std(y, ddof=1))[0]
    middle = peaks[(peaks >= n) & (peaks < 4*n)]
    if len(middle) != 3 or not np.all(np.diff(middle) == n):
        raise ValueError("not a sequence of repeated single-crest beats")
    t = np.arange(len(y))*(1/FS)
    edge = middle[1]
    start = np.searchsorted(t, t[edge]-.5*n/FS, side="right")
    width = 15
    gradient = np.correlate(y-y.mean(), np.arange(-7., 8.), mode="same")
    j = start+int(np.argmax(gradient[start:edge]))
    k = start+int(np.argmin(y[start:edge]))
    window = slice(j-7, j+8)
    design = np.column_stack((t[window], np.ones(width)))
    (slope, intercept), _, rank, _ = np.linalg.lstsq(design, y[window], rcond=None)
    if rank != 2 or slope <= 0:
        raise ValueError("unresolved repeated rise")
    return Rise(j, k, slope, intercept, y)


def recheck(x, y, onset_up, onset_down, choices):
    """x and y are the two corrected Pa histories before pair alignment."""
    n = min(len(x), len(y))
    wrapped = choices[0].wrapped
    raw_start = round(onset_up*FS)-len(x)*wrapped
    shift = (round(onset_down*FS)-raw_start) % len(y)+1
    u, v = repeated(x[:n]), repeated(np.roll(y, shift)[:n])
    delta = min((-n, 0, n), key=lambda offset: abs(v.clock+offset-u.clock))
    fraction = abs(v.clock+delta-u.clock)/n
    if fraction > .35:
        raise ValueError("second matching window insufficient")
    reverse = v.trough+delta <= u.trough
    du = u.foot(v.wave if reverse else u.wave)
    dv = v.foot(u.wave if reverse else v.wave)
    result = abs(dv-du+delta/FS)
    difference = min(abs(result-z.archive_s) for z in choices if z.wrapped == wrapped)
    if difference > 1.e-10:
        raise ValueError(f"repeated detector disagrees by {difference} s")
    perturb(u.wave, v.wave, choices[0])
    return fraction, difference


def perturb(upstream, downstream, z):
    """Refit both fixed windows after relative and common changes of zero.

    Check the signed expression too, before folding the archive delay.
    Work in mmHg, with an independent fit using absolute sample times.
    """
    n = len(upstream)//5
    first = 2*n+z.up.slope_at
    second = 2*n+z.down.slope_at
    second += n*round((first-second)/n)

    def clock(y, center, mark):
        i = center+mark.trough-mark.slope_at
        j = np.arange(center-7, center+8)
        design = np.column_stack((j/FS, np.ones(15)))
        levels = y[i-1:i+2]/133.33
        observed = y[j]/133.33
        fits = np.linalg.lstsq(design, np.column_stack((observed, observed+1., observed-1.)), rcond=None)[0]
        return i, levels.mean(), fits

    i, lu, (su, bu) = clock(upstream, first, z.up)
    j, lv, (sv, bv) = clock(downstream, second, z.down)
    shifts = np.array([0., 1., -1.])
    same = (lv-bv[0])/sv[0]-(lu+shifts-bu)/su
    common = (lv+shifts-bv)/sv-(lu+shifts-bu)/su
    if max(abs(same-z.signed_s)) > 1.e-10 or max(abs(common-z.signed_s)) > 1.e-10:
        raise ValueError("same-channel offset changed transit")
    if z.swapped:
        bx = np.mean(downstream[i-1:i+2])/133.33
        by = np.mean(upstream[j-1:j+2])/133.33
        crossed = (by+shifts-bv[0])/sv[0]-(bx-bu)/su
        both = (by+shifts-bv)/sv-(bx+shifts-bu)/su
        expected = z.archive_s+shifts*133.33/FS*(1/z.up.rise+1/z.down.rise)
        if (min(crossed) <= 0 or max(abs(crossed-expected)) > 1.e-10
                or max(abs(both-z.archive_s)) > 1.e-10):
            raise ValueError("crossed offset sensitivity or transit sign changed")
