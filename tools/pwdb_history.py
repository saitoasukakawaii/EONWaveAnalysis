"""Reconstruct the pressure history behind a full-precision PWDB v0.2.0 export.

Only for the original 500 Hz MAT series in the original sample order.
Validate every pressure by applying the forward operation. A rounded
decimal waveform is not a substitute for this input.
"""
from dataclasses import dataclass

import numpy as np

SCALE = 133.33


@dataclass(frozen=True)
class History:
    samples_pa: np.ndarray  # before the continuity correction
    pressure_pa: np.ndarray  # corrected, as used in the archive
    ramp_pa: float


def reconstruct(exported_mmhg):
    """Use y=x+d*i/m and d=x[0]-(2*x[m]-x[m-1]), with m=N-1."""
    raw = np.asarray(exported_mmhg, dtype=np.float64)
    if raw.ndim != 1 or len(raw) < 16 or not np.all((raw > 0) & (raw < 2**52/(100*SCALE))):
        raise ValueError("expected a positive full-precision PWDB beat")
    y = raw*SCALE
    m = len(y)-1
    # This inversion may lose a few low bits to cancellation. Resolve
    # on the centipascal lattice, then recompute d from the end samples.
    d = np.rint(100*m*((y[-1]-y[-2])+(y[-1]-y[0])))/100
    t = np.arange(m+1, dtype=float)
    x = np.rint(100*(y-t*(d/m)))/100
    ramp = x[0]-(x[-1]+(x[-1]-x[-2]))
    correction = (t*ramp)/m
    correction[-1] = ramp
    pressure = x+correction
    if not np.array_equal(pressure/SCALE, raw):
        raise ValueError("pressure history failed exact PWDB round trip")
    return History(x, pressure, float(ramp))
