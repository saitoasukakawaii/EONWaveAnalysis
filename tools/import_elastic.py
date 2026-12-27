"""Extract prescribed drives and author cycles for Boileau 2015 B2 to B4, Figshare v1."""
import argparse
import csv
from hashlib import sha256
import math
from pathlib import Path
import re
from zipfile import ZipFile

from import_adan56 import methods

hashes = {2: "976c9f8575ca68ce68f3edf8c8fbfd2ea2db19158d87f43a12a731905f0c30c1",
          3: "a7017509e77f6f744a9b6bc74ad8e0ec1f5b0944692050daaabc570ea2647c1c",
          4: "31ee70091c8985089945e54ca9b31528ec4b35a1fde96188b008cdb1ba8f9699"}
samples = {2: 1100, 3: 955, 4: 1100}
# Keep native records unchanged. Window starts and offsets are in milliseconds.
first = {2: 8800, 3: 19045, 4: 28600}
offset = {2: 55, 3: 55, 4: 0}
stations = {2: ("mid",), 3: ("mid",), 4: ("AortaMid", "Junction", "IliacMid")}
fields = ("p_kpa", "q_ml_s", "dr_mm", "dp_kpa")
number = r"\d+(?:\.\d+)?(?:e[-+]?\d+)?"
term = re.compile(r"([-+]"+number+r")\*sin\((\d+)\*PI\*t/T([-+]"+number+r")\)")


def write(file, columns, rows):
    with file.open("x", newline="") as stream:
        table = csv.writer(stream, lineterminator="\n")
        table.writerow(columns)
        table.writerows(rows)


def drive(text, b):
    # The files contain elementary sums. Recognize only their coefficients.
    line, = [x.removeprefix("inflow=") for x in text.splitlines() if x.startswith("inflow=")]
    head = re.match(r"(?:("+number+r")\*)?\(("+number+r")", line)
    if not head or not line.endswith(")"):
        raise ValueError("expected a Fourier sum")
    scale = float(head.group(1) or "1")
    result = [[0, scale*float(head.group(2)), 0.]]
    pos = head.end()
    while pos < len(line)-1:
        part = term.match(line, pos)
        if not part or int(part.group(2)) != 2*len(result):
            raise ValueError(f"unexpected Fourier term at {pos}")
        result.append([len(result), scale*float(part.group(1)), float(part.group(3))])
        pos = part.end()
    if pos != len(line)-1 or len(result) != {2: 27, 3: 41, 4: 23}[b]:
        raise ValueError("incomplete inlet")
    return result


def series(raw, b, method):
    start = 0 if method == "3D" else first[b]
    cols = 4 if b == 4 else 5
    rows = []
    for line in raw.splitlines():
        if not line.strip():
            continue
        values = line.split()
        t = float(values[0])*1000
        if not start-1.e-7 <= t < start+samples[b]-1.e-7:
            continue
        if (abs(t-start-len(rows)) > 1.e-7 or len(values) != cols or
                not all(math.isfinite(float(x)) for x in values)):
            raise ValueError("non-consecutive or invalid sample")
        rows.append(values[1:])
    if len(rows) != samples[b]:
        raise ValueError("incomplete original cycle")
    return rows


def extract(folder, dest):
    dest.mkdir(parents=True)
    for b, digest in hashes.items():
        path, = folder.glob(f"Benchmark{b}_*.zip")
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError("expected original Figshare v1 archive "+path.name)
        with ZipFile(path) as archive:
            def text(name):
                return archive.read(path.stem+"/"+name).decode("ascii")
            write(dest/f"b{b}-inlet.csv", ("h", "coefficient_ml_s", "phase_rad"), drive(text("inflow.txt"), b))
            for site in stations[b]:
                suffix = "" if b != 4 else "_"+site
                columns = ["local_ms"]
                rows = [[i] for i in range(samples[b])]
                for method in ("3D", *methods):
                    data = series(text(f"NumData/{method}{suffix}.txt"), b, method)
                    columns.extend(method+"_"+k for k in fields[:len(data[0])])
                    for record, part in zip(rows, data):
                        record.extend(part)
                write(dest/f"b{b}-{site}.csv", columns, rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive_folder", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    extract(args.archive_folder, args.output)
