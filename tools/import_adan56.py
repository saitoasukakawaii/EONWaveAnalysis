"""Rebuild the ADAN56 fixture from Boileau et al., Figshare 1586944 v1, file 2386684."""
import argparse
import csv
from hashlib import sha256
import math
from pathlib import Path
from zipfile import ZipFile

digest = "d556b5d247e47db79707f5f3bd51934567f6d1b9f784e95d9774f0efb50c5723"
methods = ("FVM", "DCG", "LCG", "FEM", "McC", "STM")
# The order is specified in the author's README. Use the file's subsegment ids.
sites = ("1", "29", "47", "5", "44", "48", "13", "8", "51", "10b", "53a", "54")
names = ("aortic_arch_I", "thoracic_aorta_III", "abdominal_aorta_V", "common_carotid_R",
         "renal_R", "common_iliac_R", "internal_carotid_R", "radial_R", "internal_iliac_R",
         "posterior_interosseous_R", "femoral_R_II", "anterior_tibial_R")


def write(path, rows):
    with path.open("x", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def extract(archive, dest):
    if sha256(archive.read_bytes()).hexdigest() != digest:
        raise ValueError("expected the original Benchmark6_ADAN56.zip, Figshare v1")
    dest.mkdir(parents=True)
    with ZipFile(archive) as z:
        def rows(name):
            text = z.read("Benchmark6_ADAN56/"+name).decode("ascii")
            for line in text.splitlines():
                if line.strip():
                    yield line.split()

        vessels, loads, labels = [], [], {}
        nodes, parents = {"0"}, set()
        for key, start, end, length, rp, rd, r1, r2, c, name in rows("mesh.txt"):
            if key in labels or start not in nodes or end in nodes:
                raise ValueError("expected a parent-first tree")
            nodes.add(end)
            parents.add(start)
            labels[key] = name
            vessels.append(dict(id=key, start=start, end=end, length_m=float(length)*.01,
                                radius_in_m=float(rp)*.01, radius_out_m=float(rd)*.01, name=name))
            if float(r1) > 0:
                loads.append(dict(id=key, node=end, rp_pa_s_m3=float(r1)*1.e5, rd_pa_s_m3=float(r2)*1.e5,
                                  c_m3_pa=float(c)*1.e-5))
            elif (float(r1), float(r2), float(c)) != (-1., -1., -1.):
                raise ValueError("invalid load marker")
        if (len(vessels) != 77 or len(loads) != 31 or nodes-parents != {r["node"] for r in loads} or
                tuple(labels[k] for k in sites) != names):
            raise ValueError("unexpected geometry or observation ids")
        write(dest/"mesh.csv", vessels)
        write(dest/"loads.csv", loads)
        drive = [dict(t=float(t), q_m3_s=float(q)*1.e-6) for t, q in rows("inflow.txt")]
        if len(drive) != 22 or drive[0]["t"] != 0 or drive[-1]["t"] != 1 or drive[0]["q_m3_s"] != drive[-1]["q_m3_s"]:
            raise ValueError("invalid piecewise linear drive")
        write(dest/"drive.csv", drive)
        drift = []
        for method in methods:
            samples = [dict(t=i*.001) for i in range(1000)]
            for key, unit in (("P", "kpa"), ("Q", "ml_s")):
                cycles = [[], [], []]
                for row in rows("NumData/"+method+"_"+key+".txt"):
                    t = float(row[0])
                    if not 7-1.e-10 <= t < 10-1.e-10:
                        continue
                    j = round(1000*t)-7000
                    block, index = divmod(j, 1000)
                    values = list(map(float, row[1:]))
                    if (len(values) != 12 or not all(map(math.isfinite, values)) or
                            abs(t-.001*(7000+j)) > 1.e-10 or index != len(cycles[block])):
                        raise ValueError("expected consecutive 1 ms samples")
                    cycles[block].append(values)
                    if block == 2:
                        samples[index].update({f"{k}_{unit}": v for k, v in zip(sites, values)})
                if any(len(cycle) != 1000 for cycle in cycles):
                    raise ValueError("incomplete late cycle")
                for k, site in enumerate(sites):
                    for beat in (9, 10):
                        a, b = (cycles[j] for j in (beat-9, beat-8))
                        diff = math.fsum((x[k]-y[k])**2 for x, y in zip(a, b))
                        norm = math.fsum(y[k]**2 for y in b)
                        drift.append(dict(method=method, id=site, field=key, beat=beat,
                                          relative_l2=math.sqrt(diff/norm)))
            write(dest/(method+".csv"), samples)
        write(dest/"drift.csv", drift)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    extract(args.archive, args.output)
