"""Compare finite-volume pressure and flow to causal path superposition."""
import csv
import math
import sys
from pathlib import Path
import subprocess
from verify_returns import verify


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def difference(pred, obs, key):
    a, b = ([float(row[key]) for row in table] for table in (pred, obs))
    peak = max(map(abs, b))
    assert peak > 0 and all(map(math.isfinite, a+b))
    return math.sqrt(sum((x-y)**2 for x, y in zip(a, b))/sum(y*y for y in b)), max(
        abs(x-y) for x, y in zip(a, b))/peak


source = Path(__file__).resolve().parents[1]/"examples"/"alastruey2009"/"arteries.csv"
scores = []
for ref in (1, 2):
    dest = Path(sys.argv[3])/f"mesh{ref}"
    subprocess.run([sys.argv[1], source, str(ref), dest], check=True)
    subprocess.run([sys.argv[2], source, "1", "27", ".5", ".2", dest/"tracking",
                    "--rho", "1050", "--via", "5", "--floor", "0.00001",
                    "--drive", dest/"incident.csv"], check=True)
    pred, obs = read(dest/"tracking"/"response.csv"), read(dest/"probe.csv")
    assert len(pred) == len(obs) == 800 and all(a["t"] == b["t"] for a, b in zip(pred, obs))
    p, q = (difference(pred, obs, k) for k in ("p_pa", "q_m3_s"))
    scores.append((p[0], q[0]))
    print(f"mesh={ref} pressure_L2={p[0]:.7g} flow_L2={q[0]:.7g} "
          f"pressure_peak_normalized_error={p[1]:.7g} flow_peak_normalized_error={q[1]:.7g}")
assert all(fine < coarse and fine < .1 for coarse, fine in zip(*scores))
verify(sys.argv[1], sys.argv[2], source, Path(sys.argv[3]))
