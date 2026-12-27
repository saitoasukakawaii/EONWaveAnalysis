"""Separate pressure recovery, endpoint and arithmetic effects on PWDB extrema."""
import argparse
import csv
from pathlib import Path

import numpy as np

from audit_pwdb import output
from pwdb_cohort import SITES
from pwdb_extrema import NAMES, numerators, rotation, select
from pwdb_history import SCALE, reconstruct
from pwdb_pua import SUBJECTS, load_dataset


def change(method, base, other, pressure):
    common = bool(base.indices and other.indices)
    delta = None
    points = {k: 0 for k in NAMES}
    if common:
        ref = (np.asarray(base.indices)+base.origin) % len(pressure)
        alt = (np.asarray(other.indices)+other.origin) % len(pressure)
        points = dict(zip(NAMES, map(int, ref != alt)))
        # Score on the very same waveform to isolate the choice of points.
        delta = 100*((pressure[alt[5]]-pressure[alt[2]])-(pressure[ref[5]]-pressure[ref[2]]))/np.ptp(pressure)
    return dict(method=method, base=base.status, alternative=other.status,
                origin_change=int(base.origin != other.origin),
                present_change=int(bool(base.indices) != bool(other.indices)),
                method_change=int(common and base.p1_rule != other.p1_rule),
                point_change=int(any(points.values())), **points, difference_pp=delta)


def summarize(site, method, records):
    rows = [r for r in records if r["method"] == method]
    errors = np.abs([r["difference_pp"] for r in rows if r["difference_pp"] is not None])
    changed = errors[errors > 1.e-9]
    counts = {k: sum(r[k] for r in rows) for k in
              ("origin_change", "present_change", "method_change", "point_change", *NAMES)}
    return dict(site=site, method=method, n=len(rows), common=len(errors), **counts,
                aix_changed=len(changed), above_1pp=sum(changed > 1.), above_10pp=sum(changed > 10.),
                mae_pp=np.mean(errors), max_pp=max(errors))


def check_reference(base, row, site, subject):
    if (site, subject, base.origin) != (row["site"], int(row["subject"]), int(row["origin"])):
        raise ValueError("unexpected replay order or pressure origin")
    if base.indices:
        if (row["status"] not in ("resolved", "archive_only")
                or tuple(int(row[k]) for k in NAMES) != base.indices):
            raise ValueError(f"independent detector mismatch {site} {subject}")
    elif row["status"] != base.status:
        raise ValueError(f"unexpected availability {site} {subject}")


def run(source, reference, dest, check):
    d = load_dataset(source/"pwdb_data.mat")
    dest.mkdir(parents=True)
    methods = ("multiply", "half_open", "cyclic", "integer")
    stats, records = [], []
    with reference.open() as stream:
        refs = csv.DictReader(stream)
        for site in SITES:
            block = []
            for j, v in enumerate(getattr(d.waves, "P_"+site), 1):
                h = reconstruct(v)
                base = select(h.pressure_pa)
                check_reference(base, next(refs), site, j)
                k = rotation(h.pressure_pa)
                cyclic = base if k == base.origin else select(h.pressure_pa, start=k)
                contrasts = (select(v*SCALE), select(h.pressure_pa, close=False), cyclic, select(numerators(h)))
                for method, other in zip(methods, contrasts):
                    row = change(method, base, other, h.pressure_pa)
                    block.append(dict(site=site, subject=j, **row))
            if len(block) != SUBJECTS*len(methods):
                raise ValueError("unexpected site size")
            stats.extend(summarize(site, name, block) for name in methods)
            records.extend(block)
            print(site, stats[-1]["point_change"], "integer differences", flush=True)
        if next(refs, None) is not None:
            raise ValueError("trailing comparison data")
    stats.extend(summarize("All", name, records) for name in methods)
    output(dest/"pwdb-roundoff.csv", stats, check)
    output(dest/"records.csv", records, False)
    for item in stats[-len(methods):]:
        print(item)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("reference", type=Path, help="records.csv from validate_pwdb_replay.py")
    parser.add_argument("dest", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    run(args.source, args.reference, args.dest, args.check)
