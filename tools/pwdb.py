"""Convert PWDB v0.2.0 P/U/A rows to one synchronized SI beat for eon-wave."""
import argparse
import csv
import io
import json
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


def periodic_resample(x, count):
    """Periodic linear interpolation at phases i/count."""
    if len(x) == count:
        return x
    result = []
    for i in range(count):
        j, remainder = divmod(i*len(x), count)
        result.append(x[j]+(x[(j+1) % len(x)]-x[j])*(remainder/count))
    return result


def convert(archive, subject, sites, output, onsets=None, resample_sites=False):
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
    record = {"subject": subject, "fs_hz": FS, "reference_site": sites[0],
              "pressure_pa_per_mmhg": PA_PER_MMHG, "sites": {}}
    count = None
    with ZipFile(archive) as z:
        members = z.namelist()
        for site in sites:
            series = {}
            shifts = {}
            local_n = None
            for channel in "PUA":
                name = f"PWs_{site}_{channel}.csv"
                matches = [m for m in members if Path(m).name == name]
                if len(matches) != 1:
                    raise ValueError(f"expected exactly one {name}")
                with z.open(matches[0]) as raw, io.TextIOWrapper(raw, encoding="utf-8-sig") as f:
                    x = wave(f, subject)
                if count is None:
                    count = len(x)
                if local_n is None:
                    local_n = len(x)
                if len(x) != local_n:
                    raise ValueError(f"{site}: unequal P/U/A lengths {local_n} and {len(x)}")
                if local_n != count and not resample_sites:
                    raise ValueError(f"{site}: {local_n} vs {count} samples. Check periods before --resample-sites")
                x = periodic_resample(x, count)
                # Onsets are physical seconds, applied on the common grid.
                if onsets:
                    offset = float(offsets[f"{site}_{channel}"]) * FS
                    if not math.isfinite(offset) or not 0 <= offset < count or abs(offset-round(offset)) > .01:
                        raise ValueError("invalid onset or onset off the sampling grid")
                    shift = round(offset)
                    shifts[channel] = shift
                    x = x[-shift:] + x[:-shift]
                series[channel] = x
            if min(series["A"]) <= 0:
                raise ValueError("nonpositive PWDB area")
            record["sites"][site] = {
                "original_samples": local_n, "output_samples": count,
                "phase_interpolation": "periodic_linear" if local_n != count else "none",
                "onset_shift_samples": shifts,
            }
            signals[site+"_mid_p"] = [p * PA_PER_MMHG for p in series["P"]]
            signals[site+"_mid_q"] = [u*a for u, a in zip(series["U"], series["A"])]
            signals[site+"_mid_area"] = series["A"]
    metadata = Path(str(output)+".json")
    if metadata.exists():
        raise FileExistsError(metadata)
    with open(output, "x", newline="", encoding="utf8") as f:
        rows = csv.writer(f, lineterminator="\n")
        rows.writerow(["cycle", "t", *signals])
        for i, values in enumerate(zip(*signals.values())):
            rows.writerow([1, i/FS, *values])
    with metadata.open("x", encoding="utf8") as f:
        json.dump(record, f, indent=2, allow_nan=False)
    return count


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="PWs_csv.zip")
    parser.add_argument("subject", type=int)
    parser.add_argument("output", type=Path)
    parser.add_argument("sites", nargs="+")
    parser.add_argument("--onsets", type=Path, help="pwdb_onset_times.csv")
    parser.add_argument("--resample-sites", action="store_true",
                        help="map unequal site cycles to the first site's phases before applying onsets")
    args = parser.parse_args()
    try:
        n = convert(**vars(args))
    except (KeyError, OSError, ValueError) as exc:
        parser.error(str(exc))
    print(f"Subject {args.subject}, {n} samples at {FS} Hz, sites {args.sites}")
