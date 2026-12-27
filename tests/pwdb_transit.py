"""Offline PWDB pair audit, including end rounding, row order and cycle origin ambiguity."""
import csv
from dataclasses import replace
import math
from pathlib import Path
import sys

try:
    import numpy as np
except ImportError:
    sys.exit(77)

project = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(project/"tools"))
from pwdb_transit import FS, SCALE, candidates, compare as paired_clock, preimages, ramp
from pwdb_origins import Beat, raw_offsets, resolve, restrict
from pwdb_history import reconstruct
from pwdb_transit import replay as replay_history
from validate_pwdb_speed import PAIRS, ROUTES, contrast
from validate_pwdb_transit import CLOCK_EXAMPLES, EXAMPLES, check_origins, compare, scores, summary


def records(name):
    with (project/"examples"/"pwdb"/("transit-"+name+".csv")).open() as stream:
        return list(csv.DictReader(stream))


def reject(action):
    try:
        action()
    except ValueError:
        return
    raise AssertionError("unsupported archive inputs accepted")


def load():
    data = {}
    for row in records("pressures"):
        n = int(row["samples"])
        key = row["site"], int(row["subject"])
        assert key not in data
        x = np.array([float(row[f"p{j}"]) for j in range(n)])
        assert not any(row[f"p{j}"] for j in range(n, len(row)-4))
        data[key] = x, float(row["onset_s"])
    assert set(data) == {(site, i) for site in ROUTES for i in EXAMPLES}
    return data


def origins(data):
    beats = {j: {} for j in CLOCK_EXAMPLES}
    for r in records("clocks"):
        i, s = int(r["subject"]), r["site"]
        assert s not in beats[i]
        b = Beat(int(r["samples"]), float(r["onset_s"]), float(r["ppg_s"]))
        if i in EXAMPLES:
            x, t = data[s, i]
            assert (len(x), t) == (b.n, b.pressure_s)
        beats[i][s] = b
    assert all(set(rec) == set(ROUTES) for rec in beats.values())
    flags = {j: resolve(rec, PAIRS) for j, rec in beats.items()}
    for i in (212, 1123):
        assert flags[i]["fa"]["p_network"] == {False, True}
        assert flags[i]["fa"]["p_ppg"] == {False}
    assert flags[498]["fa"]["p_ppg_pair"] == {False, True}
    assert flags[498]["fa"]["p_ppg_network"] == {True}
    assert raw_offsets(.09399999999999997, 357) == [-310]
    assert raw_offsets(.094, 357) == [47]
    assert raw_offsets(.81, 391) == [405]  # PPG onset can exceed N/FS
    reject(lambda: raw_offsets(.12345, 391))
    reject(lambda: raw_offsets(math.inf, 391))
    reject(lambda: Beat(391, .13, .98).starts(False, True))
    reject(lambda: Beat(391, .13, .81).starts(True, False))
    reject(lambda: resolve({"x": Beat(357, .09399999999999997, .11199999999999999),
                            "y": Beat(357, .15, .16)}, {"xy": ("x", "y")}))
    return flags


def replay():
    data = load()
    clocks = origins(data)
    # Generate the alternatives before loading a single reference value.
    pairs = {}
    for path, (u, v) in PAIRS.items():
        for i in EXAMPLES:
            x, a = data[u, i]
            y, b = data[v, i]
            choices = candidates(x, y, a, b, upstream_is_root=u == "AorticRoot")
            assert choices == candidates(x, y, a, b, upstream_is_root=u == "AorticRoot", tolerance_factor=32.)
            assert choices == candidates(x, y, a, b, upstream_is_root=u == "AorticRoot", tolerance_factor=512.)
            if u == "AorticRoot":
                assert not any(z.wrapped for z in choices)
            # Offset only the upstream pressure without re-detecting the
            # landmarks. A channel-preserving transit time must not move.
            z = choices[0]
            n = min(len(x), len(y))
            xx = ramp(x[:n]*SCALE)
            yy = ramp(np.roll(y, z.rotated)[:n]*SCALE)
            shifted = paired_clock(xx+SCALE, replace(z.up, mean=z.up.mean+SCALE),
                                   yy, z.down, z.rotated, False)
            assert abs(shifted.signed_s-z.signed_s) < 1e-12
            sensitivity = SCALE/FS*(1/z.up.rise+1/z.down.rise) if z.swapped else 0.
            assert abs(shifted.archive_s-z.archive_s-sensitivity) < 1e-12
            common = paired_clock(xx+SCALE, replace(z.up, mean=z.up.mean+SCALE),
                                  yy+SCALE, replace(z.down, mean=z.down.mean+SCALE), z.rotated, False)
            assert abs(common.archive_s-z.archive_s) < 1e-12
            allowed = clocks[i][path]["p_ppg_network"]
            assert len(x) == len(y) or len(allowed) == 1
            filtered = restrict(choices, allowed, len(x) == len(y))
            px, py = (reconstruct(v).pressure_pa for v in (x, y))
            history = replay_history(px, py, filtered[0])
            if "--scipy" in sys.argv:
                from pwdb_repeated import recheck
                recheck(px, py, a, b, history)
            pairs[path, i] = choices, filtered, history
    result = []
    for r in records("reference"):
        path, i = r["path"], int(r["subject"])
        u, v = PAIRS[path]
        x, a = data[u, i]
        y, b = data[v, i]
        ref = float(r["distance_m"])/float(r["published_m_s"])
        choices, filtered, history = pairs.pop((path, i))
        assert min(abs(z.archive_s-ref) for z in filtered) < 1.e-10
        assert min(abs(z.archive_s-ref) for z in history) < 1.e-10
        assert abs(history[0].archive_s-ref) < .0003
        if (path, i) == ("ca", 520):
            assert len(history) == 1 and history[0].swapped
            assert abs(history[0].archive_s-ref) < 1.e-10
        diagnostics = compare(choices, ref, contrast(x, y, b-a, 1))
        result.append(dict(path=path, subject=i, n_up=len(x), n_down=len(y), published_s=ref,
                           distance_m=float(r["distance_m"]), theory_m_s=float(r["theory_m_s"]),
                           **diagnostics))
    assert not pairs
    sums = summary("sample", result)
    expected = dict(n=88, candidates=138, covered=88, single_match=88, single=46, matched_swap=13,
                    nominal_swap=12, prior_outliers=13, prior_outliers_with_swap=13, same_covered=75,
                    endpoint_needed=6, boundary_needed=1, tied_slope_needed=7, wrapped_needed=6,
                    span_above_1ms=23, span_above_10ms=1, swap_ambiguous=1)
    for key, value in expected.items():
        assert sums[key] == value, (key, sums)
    assert scores("sample", result)[-1]["within_us"] == 69
    assert not any(r["incompatible"] for r in check_origins(result))
    assert sums["max_nearest_s"] < 1.e-10
    case = next(r for r in result if r["path"] == "ca" and r["subject"] == 520)
    assert math.isclose(case["span_ms"], 45.07966042969) and case["paired_span_ms"] < .04
    # Two Pa representations of the same exported sample alter which end is lower.
    x, a = data["Carotid", 520]
    y, b = data["AntTibial", 520]
    last = np.roll(y, round((b-a)*500)+1)[len(x)-1]
    options = preimages(last)
    assert len(options) == 2 and options[0] != options[1] and all(z/SCALE == last for z in options)
    reject(lambda: candidates(x, y, a+.0001, b))
    reject(lambda: candidates(x, y, a, b, upstream_is_root=True))
    reject(lambda: candidates(x[:-4], y, a, b))
    reject(lambda: candidates(0*x, y, a, b))
    reject(lambda: candidates(np.full_like(x, np.nan), y, a, b))
    reject(lambda: candidates(np.ones_like(x), y, a, b))
    reject(lambda: candidates(x, y, a, b, tolerance_factor=-1.))
    # A reversed delay must remain negative for the channel-preserving calculation.
    pulse = np.r_[np.linspace(90, 120, 40), np.linspace(120, 90, 181)[1:]]
    backward = candidates(pulse, np.roll(pulse, -9), 0., 0.)[0]
    assert backward.signed_s < 0 and backward.archive_s >= 0


if __name__ == "__main__":
    replay()
