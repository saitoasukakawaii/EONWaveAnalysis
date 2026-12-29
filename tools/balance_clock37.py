"""Sensitivity of the B5 flow comparison to one shared clock and omission of one site."""
import numpy as np


def quotient(lower, upper, den_min, den_max):
    """Allow signed contributions. Ratios need an interval strictly above zero."""
    if np.any(den_min <= 0) or np.any(den_min > den_max):
        raise ValueError("cannot resolve the flow comparison denominator")
    return np.minimum(lower/den_min, lower/den_max), np.maximum(upper/den_min, upper/den_max)


def check_interiors(model, reference, shifts, bounds):
    """Check interior points directly, without the squared-error Fourier series."""
    idx = np.linspace(0, len(shifts)-2, min(17, len(shifts)-1), dtype=int)
    t = shifts[idx]+np.diff(shifts)[idx]*np.linspace(.15, .85, len(idx))
    z = np.exp(np.outer(model.omega, t))
    a, b = [((p.operator@z).real-p.y[:, None])*p.factor for p in (model, reference)]
    delta = ((model.operator[:, 1:5]-reference.operator[:, 1:5])@z[1:5]).real*model.factor

    def mse(x):
        return np.mean(x*x, axis=0)

    ra, rb = np.sqrt(mse(a)), np.sqrt(mse(b))
    low = .5*((mse(b+delta)-mse(b))+(mse(a)-mse(a-delta)))/(ra+rb)
    values = np.stack((low, ra-rb))
    lo, hi = bounds[:, :, idx]
    if not np.all((lo-1.e-10 <= values) & (values <= hi+1.e-10)):
        raise ValueError("interior flow witness outside shift interval")


def enclose(model, reference, shifts):
    """Enclose the h=1..4 contribution and total RMS change on each interval.

    Both waveforms are evaluated at the original, potentially irregular
    measurement times. The polynomials here are in the common shift alone.
    """
    h = len(model.omega)-1
    if (h < 4 or not np.array_equal(model.omega, reference.omega)
            or not np.array_equal(model.y, reference.y) or model.factor != reference.factor):
        raise ValueError("incompatible flow records")
    rate = model.omega[1].imag
    # Each product has degree <= 2H. Sample a full period at 4H+1 points
    # to obtain its exact Fourier coefficients up to roundoff.
    n = 4*h+1
    z = np.exp(2j*np.pi/n*np.outer(np.arange(h+1), np.arange(n)))
    a = ((model.operator@z).real-model.y[:, None])*model.factor
    b = ((reference.operator@z).real-model.y[:, None])*model.factor
    low = ((model.operator[:, 1:5]-reference.operator[:, 1:5])@z[1:5]).real*model.factor
    values = np.stack([np.mean(v, axis=0) for v in (a*a, b*b, low*(a+b), (a-b)*(a+b))])
    coef = np.fft.rfft(values)/n
    w = rate*np.arange(1, 2*h+1)
    edges = coef[:, :1].real+2*(coef[:, 1:]@np.exp(1j*np.outer(w, shifts))).real
    # The linear interpolation error is bounded by dt^2 sup|f''| / 8.
    curvature = 2*np.sum(abs(coef[:, 1:])*w**2, axis=1, keepdims=True)
    slack = curvature*np.diff(shifts)**2/8
    left = np.minimum(edges[:, :-1], edges[:, 1:])-slack
    right = np.maximum(edges[:, :-1], edges[:, 1:])+slack
    if not (np.isfinite(edges).all() and np.all(left[:2] > 0.)):
        raise ValueError("unresolved squared error")
    den_min = np.sqrt(left[:2]).sum(axis=0)
    den_max = np.sqrt(right[:2]).sum(axis=0)
    bounds = np.array(quotient(left[2:], right[2:], den_min, den_max))
    check_interiors(model, reference, shifts, bounds)
    points = edges[2:]/np.sqrt(edges[:2]).sum(axis=0)
    return bounds, points


def sensitivity(probes, changes, width, intervals=1024):
    """Leave one site out of the arithmetic mean, keeping all simulations fixed."""
    if not np.isfinite(width) or width <= 0 or intervals < 2 or intervals % 2:
        raise ValueError("expected a positive shift bound and an even number of intervals")
    shifts = np.linspace(-width, width, intervals+1)
    estimates = {}
    for r in changes:
        if r["field"] != "q":
            continue
        pair = [probes[r["id"], "q", m] for m in ("balance", "linear")]
        bounds, points = enclose(*pair, shifts)
        # Check an original-clock witness against the independent C++ split.
        np.testing.assert_allclose(points[:, intervals//2],
                                   [r["h1_pp"]+r["h2_4_pp"], r["rms_change_pp"]], atol=1.e-10, rtol=1.e-9)
        estimates[r["site"]] = bounds, points
    if len(estimates) != 8:
        raise ValueError("B5 requires all eight flow records")
    for omitted in ("", *estimates):
        boxes, points = zip(*(v for k, v in estimates.items() if k != omitted))
        # Average within each shift interval first. Optimizing each site
        # separately would silently allow different clocks.
        (lo, total_lo), (hi, total_hi) = np.mean(boxes, axis=0)
        low, total = np.mean(points, axis=0)
        share_lo, share_hi = quotient(lo, hi, total_lo, total_hi)
        result = dict(omitted=omitted, sites=len(boxes), bound_s=width, intervals=intervals)
        for key, a, b, samples in (("h1_4_pp", lo, hi, low), ("total_pp", total_lo, total_hi, total),
                                   ("share_pct", 100*share_lo, 100*share_hi, 100*low/total)):
            if np.any(a > np.minimum(samples[:-1], samples[1:])+1.e-10) or np.any(
                    b < np.maximum(samples[:-1], samples[1:])-1.e-10):
                raise ValueError("shift witness outside interval")
            result[key] = float(samples[intervals//2])
            result[key+"_min"] = float(a.min())
            result[key+"_max"] = float(b.max())
            result[key+"_gap"] = float(max(samples.min()-a.min(), b.max()-samples.max(), 0.))
        yield result
