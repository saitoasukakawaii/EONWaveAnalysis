"""Independent extrema check for the PWDB single-beat archive.

Use binary64 arithmetic in time order or exact integers on the inferred
centipascal history. The latter omits positive derivative scale factors.
Only the order of samples within the same derivative is ever compared.
"""
from dataclasses import dataclass

import numpy as np

from pwdb_pua import FS

NAMES = ("ms", "peak", "p1in", "p1pk", "p2in", "p2pk")


@dataclass(frozen=True)
class Selection:
    status: str
    origin: int
    indices: tuple = ()
    p1_rule: str = ""


def numerators(history):
    """Return y_i in units of 1/(100*m) Pa with m = N-1."""
    m = len(history.samples_pa)-1
    q = np.rint(100*history.samples_pa)
    # |q0 - 2*qm + q_(m-1)| <= 4*max|q|. The four derivative
    # stencils have coefficient 1-norms 6, 6, 6 and 20.
    bound = 5*m*6**3*20*int(max(abs(q)))
    if bound > np.iinfo(np.int64).max:
        raise ValueError("integer PWDB stencil would overflow")
    q = q.astype(np.int64)
    return m*q+np.arange(m+1, dtype=np.int64)*(q[0]-2*q[m]+q[m-1])


def slope(x):
    """Consecutive five-sample dot products with a periodic extension."""
    extended = np.concatenate((x[-2:], x, x[:2]))
    v = -2*extended[:-4]-extended[1:-3]+extended[3:-1]+2*extended[4:]
    return v if x.dtype == np.int64 else v/10*FS


def fourth(d):
    # Pad with the first/last valid fit on the finite beat. Preserve
    # summation order for the floating-point contrast.
    if d.dtype == np.int64:
        v = np.correlate(d, np.arange(-4, 5, dtype=np.int64), "valid")
    else:
        v = sum(j*d[4+j:len(d)-4+j] for j in range(-4, 5))/60
    return np.pad(v, 4, mode="edge")


def peaks(x):
    """First sample of a strict peak or a two-sample flat top."""
    up = x[1:-1] > x[:-2]
    down = x[1:-1] > x[2:]
    top = up & down
    top[:-1] |= up[:-1] & (x[1:-2] == x[2:-1]) & down[1:]
    return np.flatnonzero(top)+1


def rotation(signal):
    """Independent lexicographically earliest rotation of one PWDB beat."""
    minima = np.flatnonzero(signal == signal.min())
    if len(minima) == 1:
        return int(minima[0])
    return int(min(minima, key=lambda k: tuple(np.roll(signal, -k))))


def select(signal, *, close=True, start=None):
    """Return aligned zero-based indices, preserving even reversed archive pairs."""
    origin = int(np.argmin(signal)) if start is None else start
    x = np.roll(signal, -origin)
    if close:
        x = np.append(x, x[0])
    n = len(x)
    s = int(np.argmax(x))
    v = slope(x)
    acc = slope(v)
    third = slope(acc)
    ms = int(np.argmax(v))
    p, q = peaks(acc), peaks(-acc)
    aa = p[(p >= 2) & (p < ms)]
    if not len(aa):
        aa = p[p < 2]
    if not len(aa):
        return Selection("no_a", origin)
    a = aa[np.argmax(acc[aa])]
    bb = q[(q > a) & (4*(q+1) < n) & (acc[q] < 0)]
    if not len(bb):
        return Selection("no_b", origin)
    b = bb[np.argmin(acc[bb])]

    lows = peaks(-v)
    by_time = lows[lows >= 50]
    after_b = lows[lows > b][:2]
    if not len(by_time):
        return Selection("no_p1in", origin)
    p1 = min(by_time[0], after_b[-1]) if len(after_b) else by_time[0]
    rule = "d1"
    if p1 >= 90:
        trough = peaks(-fourth(third))
        high = trough[trough >= 50]
        if not len(high):
            return Selection("no_p1in", origin)
        p1, rule = high[0], "d4"
        if p1 >= 90:
            before = trough[trough < 50]
            if not len(before):
                return Selection("no_p1in", origin)
            p1, rule = before[-1], "last_d4"

    ee = p[(p >= ms) & (5*(p+1) <= 3*n)]
    if not len(ee):
        return Selection("no_e", origin)
    e = ee[np.argmax(acc[ee])]
    r = peaks(-third)
    if e == ee[0] and not np.any((r > b) & (r < e)):
        later = p[p > e]
        if not len(later):
            return Selection("no_e", origin)
        e = later[0]
    cc = p[(p > b) & (p < e)]
    if len(cc):
        c = cc[np.argmax(acc[cc])]
    else:
        cc = r[(r > b) & (r < e)]
        if not len(cc):
            return Selection("no_c", origin)
        c = cc[np.argmin(third[cc])]
    dd = q[(q > c) & (q < e)]
    d = dd[np.argmin(acc[dd])] if len(dd) else c
    if not np.any(q > e):
        return Selection("no_f", origin)
    crest = peaks(x)

    def after_e(points):
        return np.any((points > e) & (points+1 < 4*n//5))

    if not (after_e(crest) or after_e(peaks(v))):
        return Selection("no_dia", origin)
    rr = r[r < d]
    if not len(rr):
        return Selection("no_p2in", origin)
    p2 = rr[-1] if rr[-1] >= p1 else r[r < e][-1]
    between = crest[(crest > p2) & (crest < e)]
    if len(between) in (1, 2):
        p2 = between[-1]

    left, right = (s, p2) if abs(s-p1) <= abs(s-p2) else (p1, s)
    high = crest[(2*crest > left+right) & (crest < e) & (x[crest] > x[right])]
    if len(high):
        right = high[np.argmax(x[high])]
    early = crest[(2*crest < left+right) & (crest > ms) & (x[crest] > x[left])]
    if len(early):
        left = early[np.argmax(x[early])]
    return Selection("available", origin, tuple(map(int, (ms, s, p1, left, p2, right))), rule)
