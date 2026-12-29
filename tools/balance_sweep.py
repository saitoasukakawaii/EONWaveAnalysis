"""Solve at fixed inlet bandwidth, then separate newly generated and retained mode changes."""
import argparse
from collections import defaultdict
import csv
import math
from pathlib import Path
import subprocess
import sys

from balance_checks import check_balance
from validate_graph9 import dump, rows

FIELDS = {"p": "Pa", "q": "m3/s", "area": "m2"}


def spectrum(out, high):
    waves = defaultdict(list)
    frequencies = []
    with (out/"balance_harmonics.csv").open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            name, hz = r["id"], float(r["hz"])
            if name == "root":
                frequencies.append(hz)
            for field in FIELDS:
                data = waves[name, field]
                if len(data) >= len(frequencies) or hz != frequencies[len(data)]:
                    raise ValueError("inconsistent station clocks")
                value = complex(float(r[field+"_mid_re"]), float(r[field+"_mid_im"]))
                if not math.isfinite(abs(value)) or (not data and value.imag):
                    raise ValueError("invalid Fourier coefficient")
                data.append(value)
    if (len(frequencies) != high+1 or frequencies[0] != 0
            or any(len(z) != high+1 for z in waves.values())):
        raise ValueError("missing station or harmonic")
    return frequencies, waves


def rms_positive(z):
    return math.sqrt(2.)*math.hypot(*(abs(v) for v in z))


def changes(low, high):
    f, original = low
    g, expanded = high
    count = len(f)
    if f != g[:count] or len(g) <= count or original.keys() != expanded.keys():
        raise ValueError("incompatible spectra")
    for key, a in original.items():
        b = expanded[key]
        dc = b[0].real-a[0].real
        old_ac = rms_positive([v-u for u, v in zip(a[1:], b[1:count])])
        previous = math.hypot(dc, old_ac)
        new = rms_positive(b[count:])
        total = math.hypot(previous, new)
        ac = rms_positive(b[1:])
        full = math.hypot(b[0].real, ac)
        if key == ("root", "q") and total > 1.e-10*full:
            raise ValueError("the prescribed inflow changed between solves")
        name, field = key
        yield dict(id=name, field=field, unit=FIELDS[field], low_h=count-1, high_h=len(g)-1,
                   dc_change=dc, retained_ac_change_rms=old_ac, retained_change_rms=previous,
                   new_band_rms=new, total_change_rms=total, reference_rms=full, reference_ac_rms=ac,
                   change_pct=100*(total/full) if full else "",
                   ac_change_pct=100*(math.hypot(old_ac, new)/ac) if ac > 1.e-12*full else "")


def sweep(args, options):
    dest = args.output
    dest.mkdir(parents=True)
    summary, comparisons = [], []
    previous = None
    for h in args.bands:
        folder = dest/f"h{h}"
        subprocess.run([args.solver.resolve(), args.graph, args.loads, args.inlet, folder,
                        "--harmonic-balance", "--bins", str(h), "--drive-bins", str(args.drive_bins),
                        "--balance-tol", str(args.tolerance), *options], check=True)
        count = (len(rows(folder/"tree.csv"))-1)//2
        state = check_balance(folder, count, args.tolerance)
        summary.append(dict(drive_bins=args.drive_bins, harmonics=h, **state))
        current = spectrum(folder, h)
        if previous is not None:
            # Keep each adjacent pair and also compare to the widest band.
            comparisons.extend(changes(previous, current))
        previous = current
    for h in args.bands[:-2]:
        comparisons.extend(changes(spectrum(dest/f"h{h}", h), previous))
    dump(dest/"balance-sweep.csv", summary)
    dump(dest/"balance-changes.csv", comparisons)


def main():
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False,
                                epilog="Append -- followed by eon-periodic options, including --resistance.")
    for name in ("solver", "graph", "loads", "inlet", "output"):
        p.add_argument(name, type=Path)
    p.add_argument("--bands", type=int, nargs="+", required=True, help="strictly increasing response orders")
    p.add_argument("--drive-bins", type=int, required=True, help="common inlet order, including zero")
    p.add_argument("--tolerance", type=float, default=1.e-9, help="physical iteration threshold")
    argv = sys.argv[1:]
    cut = argv.index("--") if "--" in argv else len(argv)
    args, extra = p.parse_args(argv[:cut]), argv[cut+1:]
    if (len(args.bands) < 2 or args.bands != sorted(set(args.bands))
            or args.bands[0] < 1 or not 0 <= args.drive_bins <= args.bands[0]):
        p.error("provide two or more increasing positive bands, all >= drive-bins >= 0")
    if not 0 < args.tolerance < 1:
        p.error("tolerance must lie between 0 and 1")
    if args.output.exists():
        p.error("output directory exists")
    if "--resistance" not in extra or set(extra) & {"--harmonic-balance", "--balance-tol", "--bins", "--drive-bins"}:
        p.error("after -- supply --resistance and leave band, tolerance and solve selection to this script")
    try:
        sweep(args, extra)
    except (OSError, subprocess.CalledProcessError, ValueError) as exc:
        p.exit(1, f"incomplete band sweep in {args.output}: {exc}\n")


if __name__ == "__main__":
    main()
