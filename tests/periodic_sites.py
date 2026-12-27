"""Selected-station tables must be exact subsets of the unfiltered solve."""
import csv
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

data = Path(__file__).resolve().parent/"graph9"
exe = Path(sys.argv[1])


def table(folder, name):
    with (folder/(name+".csv")).open() as f:
        return list(csv.DictReader(f))


def run(name, *args, reject=None):
    dest = root/name
    r = subprocess.run([exe, data/"arteries.csv", data/"loads.csv", root/"flow.csv", dest,
                        "--resistance", "total", "--area", "--bins", "6", "--match-ac",
                        "--cycles", "3", "--substeps", "8", *args], capture_output=True, text=True)
    if reject:
        assert r.returncode and reject in r.stderr and not dest.exists(), r
    else:
        assert not r.returncode, r.stderr
    return dest


with TemporaryDirectory() as tmp:
    root = Path(tmp)
    (root/"flow.csv").write_text("t,q_m3_s\n"+"".join(
        f"{j/160},{12.e-6*(1.-math.cos(math.tau*j/128))}\n" for j in range(128)))
    linear = run("linear")
    full = run("full", "--second-order", "--ends")
    for file in linear.glob("*.csv"):
        assert (full/file.name).read_bytes() == file.read_bytes(), file
    assert not (linear/"second_order.csv").exists()
    index = root/"selected.csv"
    index.write_text("id\nIntercostals\nAorticArchA\n")
    sample = run("sample", "--sites", index, "--second-order", "--ends")
    sites = ["root", "AorticArchA", "Intercostals"]
    assert table(sample, "sites") == [dict(id=j) for j in sites]
    assert not (full/"sites.csv").exists()
    for name in ("full", "matched", "matched_ac", "driven", "arrest", "second_order"):
        expected = [{k: v for k, v in row.items() if k == "t" or
                     k.startswith(("root_", "mAorticArchA_", "mIntercostals_"))}
                    for row in table(full, name)]
        assert table(sample, name) == expected, name
    for name in ("startup", "propagation", "harmonics", "second_order_harmonics", "ends", "second_order_ends"):
        assert table(sample, name) == [r for r in table(full, name) if r["id"] in sites]
    for name in ("terminal", "tree", "parameters", "rcr", "terminal_match", "second_order_scale"):
        assert table(full, name) == table(sample, name), name
    index.write_text("id\nroot\n")
    run("empty", "--sites", index, "--ends", reject="non-root")
    for body, message in [("id\n", "missing"), ("id\nBad\n", "unknown"), ("id\nroot\nroot\n", "duplicate"),
                          ("sites\nIntercostals\n", "single id")]:
        index.write_text(body)
        run("invalid", "--sites", index, reject=message)
    run("duplicate", "--sites", index, "--sites", index, reject="duplicate")
    run("reject", "--second-order", "--profile", "womersley", reject="fixed-profile")
    # Positive midpoint reference, negative distal prediction at high
    # steady flux. No partial output is left if port validation fails.
    header = (data/"arteries.csv").read_text().splitlines()[0]
    (root/"tube.csv").write_text(header+"\n1,a,b,1,.0001,5,test,,\n")
    (root/"load.csv").write_text("id,r_pa_s_m3\n1,5.e7\n")
    (root/"constant.csv").write_text("t,q_m3_s\n0,.002\n.01,.002\n.02,.002\n")
    invalid = root/"invalid-ports"
    args = [exe,root/"tube.csv",root/"load.csv",root/"constant.csv",invalid,"--resistance",
            "pure","--mu",".004","--bins","1","--area"]
    result = subprocess.run([*args,"--ends"],capture_output=True,text=True)
    assert result.returncode and "nonpositive area" in result.stderr and not invalid.exists(), result
    subprocess.run(args,check=True)
