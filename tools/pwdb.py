"""Convert PWDB v0.2.0 P/U/A rows to one synchronized SI beat for eon-wave."""
import argparse
import csv
import io
import math
from pathlib import Path
import re
from zipfile import ZipFile

FS = 500
PA_PER_MMHG = 133.33  # inverse of the database export conversion


def subject_row(stream, subject):
    rows = csv.reader(stream, skipinitialspace=True)
    fields = [v.strip() for v in next(rows, [])]
    if not fields or fields[0].lower() != "subject number":
        raise ValueError("expected PWDB Subject Number column")
    for row in rows:
        if row and int(row[0]) == subject:
            if len(row) != len(fields):
                raise ValueError("incomplete subject row")
            return fields[1:], row[1:]
    raise ValueError(f"missing subject {subject}")


def wave(stream, subject):
    header, values = subject_row(stream, subject)
    if any(name.lower() != f"pt{i}" for i, name in enumerate(header, 1)):
        raise ValueError("expected consecutive pt1, pt2, ... columns")
    while values and values[-1].strip().lower() in ("nan", ""):
        values.pop()
    x = [float(v) for v in values]
    if len(x) < 16 or not all(map(math.isfinite, x)):
        raise ValueError("short or nonfinite PWDB pulse")
    return x


def convert(archive, subject, sites, output, onsets=None):
    if not sites or len(set(sites)) != len(sites) or any(
            not re.fullmatch("[A-Za-z0-9_]+", site) for site in sites):
        raise ValueError("expected unique PWDB site names")
    if len(sites) > 1 and not onsets:
        raise ValueError("multiple sites require pwdb_onset_times.csv")
    offsets = {}
    if onsets:
        with open(onsets, encoding="utf-8-sig", newline="") as f:
            names, values = subject_row(f, subject)
            offsets = dict(zip(names, values))
    signals = {}
    count = None
    with ZipFile(archive) as z:
        members = z.namelist()
        for site in sites:
            series = {}
            for channel in "PUA":
                name = f"PWs_{site}_{channel}.csv"
                matches = [m for m in members if Path(m).name == name]
                if len(matches) != 1:
                    raise ValueError(f"expected exactly one {name}")
                with z.open(matches[0]) as raw, io.TextIOWrapper(raw, encoding="utf-8-sig") as f:
                    x = wave(f, subject)
                if count is None:
                    count = len(x)
                if len(x) != count:
                    raise ValueError("cycle lengths differ, cannot assume a common period")
                # Restore original common time origin, without interpolation.
                if onsets:
                    offset = float(offsets[f"{site}_{channel}"]) * FS
                    if not math.isfinite(offset) or not 0 <= offset < count or abs(offset-round(offset)) > .01:
                        raise ValueError("invalid onset or onset off the sampling grid")
                    shift = round(offset)
                    x = x[-shift:] + x[:-shift]
                series[channel] = x
            if min(series["A"]) <= 0:
                raise ValueError("nonpositive PWDB area")
            signals[site+"_mid_p"] = [p * PA_PER_MMHG for p in series["P"]]
            signals[site+"_mid_q"] = [u*a for u, a in zip(series["U"], series["A"])]
            signals[site+"_mid_area"] = series["A"]
    with open(output, "x", newline="", encoding="utf8") as f:
        rows = csv.writer(f, lineterminator="\n")
        rows.writerow(["cycle", "t", *signals])
        for i, values in enumerate(zip(*signals.values())):
            rows.writerow([1, i/FS, *values])
    return count


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="PWs_csv.zip")
    parser.add_argument("subject", type=int)
    parser.add_argument("output", type=Path)
    parser.add_argument("sites", nargs="+")
    parser.add_argument("--onsets", type=Path, help="pwdb_onset_times.csv")
    args = parser.parse_args()
    try:
        n = convert(**vars(args))
    except (KeyError, OSError, ValueError) as exc:
        parser.error(str(exc))
    print(f"Subject {args.subject}, {n} samples at {FS} Hz, sites {args.sites}")
