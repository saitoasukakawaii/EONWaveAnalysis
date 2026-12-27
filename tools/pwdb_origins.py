"""Disambiguate PWDB v0.2.0 local clocks from exported binary64 times.

The two possible histories differ by a *local* cycle. A sample index or
a rounded CSV timestamp alone cannot determine whether the exporter added
that cycle. Replaying the exact sequence of floating-point operations can
rule out a history. Do this before comparing any transit times or speeds.
"""
from dataclasses import dataclass
from itertools import product
import math

from pwdb_pua import FS

CHECKS = ("p", "p_pair", "p_network", "p_ppg", "p_ppg_pair", "p_ppg_network")


def raw_offsets(onset, n):
    """Invert both branches of export_pwdb.m, allowing a late PPG onset."""
    t = float(onset)
    if not (n > 0 and 0 <= t < 2*n/FS and math.isfinite(t)):
        raise ValueError("invalid PWDB onset")
    k = round(FS*t)
    offsets = []
    if k/FS == t:
        offsets.append(k)
    if k < n and (k-n)/FS+n/FS == t:
        offsets.append(k-n)
    if not offsets:
        raise ValueError("inconsistent full-precision PWDB onset")
    return offsets


@dataclass(frozen=True)
class Beat:
    n: int
    pressure_s: float
    ppg_s: float

    def starts(self, root, with_ppg):
        offsets = [s for s in raw_offsets(self.pressure_s, self.n) if s < self.n and (not root or s == 0)]
        if with_ppg:
            # PPG was rotated to its first minimum. Its unexported start
            # must be 0 to n-1 samples AFTER this same pressure start.
            ppg = raw_offsets(self.ppg_s, self.n)
            offsets = [s for s in offsets if any(0 <= g-s < self.n for g in ppg)]
        if not offsets:
            raise ValueError("incompatible pressure and PPG clocks or root origin")
        return offsets


def possible(a, b, n):
    # pwdb_pwa.m adds N_v once for a negative raw difference.
    # A valid end-delay:end slice requires 0 <= delay < N_v.
    return -n <= b-a < n


def assignments(beats, pairs, with_ppg=True):
    """Retain joint start indices; separate pairwise choices can conflict."""
    choices = {s: beat.starts(s == "AorticRoot", with_ppg) for s, beat in beats.items()}
    feasible = []
    for offsets in product(*choices.values()):
        selected = dict(zip(choices, offsets))
        if all(possible(selected[u], selected[v], beats[v].n) for u, v in pairs.values()):
            feasible.append(selected)
    if not feasible:
        raise ValueError("no consistent PWDB clock assignment across paths")
    return choices, feasible


def resolve(beats, pairs):
    """Return the admissible upstream wrap flags, per pair and set of checks.

    Designed for the seven sites in the 11 PWDB paths. With two branches
    per site and a known root, at most 64 assignments need be checked.
    No waveform landmarks, pressure values, path lengths or labels enter.
    """
    result = {name: {} for name in pairs}
    for with_ppg, key in ((False, "p"), (True, "p_ppg")):
        choices, feasible = assignments(beats, pairs, with_ppg)
        for name, (u, v) in pairs.items():
            result[name][key] = {a < 0 for a in choices[u]}
            result[name][key+"_pair"] = {a < 0 for a, b in product(choices[u], choices[v])
                                         if possible(a, b, beats[v].n)}
            result[name][key+"_network"] = {selected[u] < 0 for selected in feasible}
    return result


def restrict(records, flags, equal_length):
    """At equal lengths the upstream wrap has no effect on the rotation."""
    group = [z for z in records if equal_length or z.wrapped in flags]
    if not group:
        raise ValueError("rotation incompatible with exported clocks")
    return group
