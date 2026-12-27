"""Rebuild the CC0 B5 experimental fixture from Figshare 1586944 v1, file 2386683."""
import csv
import hashlib
import math
from pathlib import Path
import re
import sys
from zipfile import ZipFile

sha256 = "164da61d81a290b0f70f35505053bf5208d064ab492a894c17db50e4294120ce"
sites = {"AorticArchII": 10, "ThoracicAortaII": 17, "LSubclavianI": 11,
         "RIliacFemoralII": 29, "LUlnar": 14, "RAnteriorTibial": 34, "RUlnar": 7, "Splenic": 20}
period = .827


def generate(archive, dest):
    if hashlib.sha256(archive.read_bytes()).hexdigest() != sha256:
        raise ValueError("expected the unmodified Benchmark5_37ArteryNetwork.zip, Figshare v1")
    tables = {}
    with ZipFile(archive) as z:
        def read(name, encoding="ascii"):
            return z.read("Benchmark5_37ArteryNetwork/"+name).decode(encoding)

        def numeric(name):
            return [line.split() for line in read(name).splitlines() if line.strip()]

        path = Path(__file__).resolve().parents[1]/"examples"/"alastruey2011"/"table2.csv"
        with path.open() as f:
            table = list(csv.DictReader(f))
        mesh = numeric("mesh.txt")
        if len(table) != 37 or len(mesh) != 37:
            raise ValueError("expected 37 vessels")
        for v, row in zip(table, mesh):
            i, start, end, length, a, b, h, c, d, resistance = map(float, row)
            expected = [float(v[k] or -1) for k in ("id", "parent", "id", "length_mm", "r_in_mm",
                        "r_out_mm", "h_mm", "c_in_m_s", "c_out_m_s", "r_gpa_s_m3")]
            actual = [i, start, end, length*1000, a*1000, b*1000, h*1000, c, d, resistance]
            if any(abs(x-y) > 1e-10 for x, y in zip(expected, actual)):
                raise ValueError(f"mesh mismatch at {i}")

        # This version supplies an analytic expression in L/min before
        # conversion. Parse just the signed coefficients, never evaluate code.
        text = read("inflow.txt").split("inflow=")[1].strip()
        coeff = re.findall(r"([+-][\d.]+)\*sin\((\d+)\*PI\*t/T([+-][\d.]+)\)", text)
        if not (text.startswith("1e6*(3.1199+") and text.endswith(")/1000/60")
                and [int(c[1]) for c in coeff] == list(range(2, 41, 2))):
            raise ValueError("unexpected inflow")
        tables["drive.csv"] = [["h", "coefficient_l_min", "phase_rad"], [0, 3.1199, 0]]
        for amplitude, k, phase in coeff:
            tables["drive.csv"].append([int(k)//2, float(amplitude), float(phase)])

        shifts = read("time_shifts.txt", "utf-16")
        tables["sites.csv"] = [["id", "site", "tini_s", "samples"]]
        tables["measured.csv"] = [["id", "local_s", "p_kpa", "q_ml_s"]]
        for site, segment in sites.items():
            start = float(re.search(site+r"\s+tini\s*=\s*([\d.]+)", shifts)[1])
            p, q = (numeric(f"ExpData/{site}_{k}.txt") for k in ("P", "Q"))
            if len(p) != len(q) or any(float(x[0]) != float(y[0]) for x, y in zip(p, q)):
                raise ValueError("unaligned measurements")
            tables["sites.csv"].append([segment, site, start, len(p)])
            tables["measured.csv"].extend([segment, x[0], x[1], y[1]] for x, y in zip(p, q))

        # Last complete [kT,(k+1)T) in the supplied FVM trajectories.
        p, q = (numeric(f"NumData/FVM_{k}.txt") for k in ("P", "Q"))
        start = (math.floor(float(p[-1][0])/period)-1)*period
        if len(p) != len(q) or len(p[0]) != 9 or len(q[0]) != 9:
            raise ValueError("incomplete published solution")
        tables["fvm.csv"] = [["phase_s"]+[f"{key}{i}" for key in ("p_kpa_", "q_ml_s_") for i in sites.values()]]
        for x, y in zip(p, q):
            t = float(x[0])
            if t != float(y[0]):
                raise ValueError("unaligned FVM channels")
            if start-1.e-10 <= t < start+period-1.e-10:
                tables["fvm.csv"].append([round(t-start, 9)]+[float(v) for v in x[1:]+y[1:]])
        if len(tables["fvm.csv"]) != 828:
            raise ValueError("expected 827 FVM samples")

    dest.mkdir(parents=True)
    for name, rows in tables.items():
        with (dest/name).open("w", newline="") as stream:
            csv.writer(stream, lineterminator="\n").writerows(rows)


if __name__ == "__main__":
    generate(Path(sys.argv[1]), Path(sys.argv[2]))
