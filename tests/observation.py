"""An irregular partial beat on an absolute clock, mixed fields and failure preconditions."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1])
origin = 12.375


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def head(path, content):
    path.write_text("id,t,p_pa,q_m3_s\n"+content)


with tempfile.TemporaryDirectory() as base:
    d = Path(base)
    graph, loads, drive, obs = [d/x for x in ("g", "loads", "inlet", "obs")]
    graph.write_text("id,from,to,length_m,area_m2,c_m_s,c_source,r_from,r_to\n1,a,b,.3,.0002,6,test,0,0\n")
    loads.write_text("id,r_pa_s_m3\n1,31500000\n")
    q = lambda t: 45e-6+24e-6*math.cos(math.tau*t+.41)+7e-6*math.sin(math.tau*t*5)
    drive.write_text("t,q_m3_s\n"+"".join(f"{origin+j/64},{q(j/64)}\n" for j in range(64)))
    times = [(j+.22*math.sin(j))/53 for j in range(-2, 52) if j not in (3, 20, 21, 22)]

    def run(name, *options, fail=None):
        path = d/name
        args = [exe, graph, loads, drive, path, "--resistance", "pure", "--rho", "1050", "--bins", "12"]
        r = subprocess.run(args+list(options), capture_output=True, text=True)
        if fail:
            assert r.returncode and fail in r.stderr and not path.exists(), (r, fail)
        else:
            assert not r.returncode, r.stderr
        return path

    opts = ["--observations", obs]
    lines = [f"root,{origin+t},,{q(t)}\n" for t in times]
    lines.extend(f"1,{origin+t},12000,\n" for t in times[:-1])
    lines.extend(f"1,{origin+t},,-1e-5\n" for t in times[1:])
    head(obs, "".join(lines))
    result = run("result", *opts, "--fit-bins", "6", "--clock-bound", ".001")
    scores = rows(result/"observation_scores.csv")
    assert len(scores) == 3 and int(scores[0]["samples"]) == len(times)
    assert float(scores[0]["fit_rms"]) < 1e-18 and float(scores[0]["rms_pct"]) < 2e-11
    assert all(not r["ac_l2_pct"] for r in scores[1:]) and not scores[-1]["rms_pct"]
    clock = rows(result/"observation_clock.csv")
    assert len(clock) == 3 and all(r["field"] == "p" for r in clock if r["scope"] == "mean")
    root = next(r for r in clock if r["id"] == "root")
    assert float(root["minimum"]) < 2e-11 and float(root["maximum"]) > .1
    assert not any(r["phase_rms_pct"] for r in rows(result/"observation_bands.csv") if r["id"] == "1")
    modes = rows(result/"observation_modes.csv")
    a = next(r for r in modes if r["id"] == "root" and r["h"] == "1")
    for name in ("measured", "simulated"):
        assert abs(float(a[name+"_re"])-12e-6*math.cos(.41)) < 1e-18
        assert abs(float(a[name+"_im"])-12e-6*math.sin(.41)) < 1e-18
    assert len(rows(result/"observation_traces.csv")) == len(lines)
    assert not (result/"observation_changes.csv").exists()
    changes = "--observation-changes"
    run("single", *opts, changes, fail="multiple models")
    run("missing-obs", changes, "--second-order", fail="require --observations")
    run("twice", *opts, "--second-order", changes, changes, fail="duplicate")
    paired = run("paired", *opts, "--second-order", changes)
    assert not (paired/"observation_modes.csv").exists()
    diffs = rows(paired/"observation_changes.csv")
    scores = rows(paired/"observation_scores.csv")
    assert len(diffs) == 3*13
    for site, field in (("root", "q"), ("1", "p"), ("1", "q")):
        a, b = [r for r in scores if r["id"] == site and r["field"] == field]
        terms = [r for r in diffs if r["id"] == site and r["field"] == field]
        assert [int(r["h"]) for r in terms] == list(range(13))
        assert all(r["model"] == b["model"] and r["reference"] == a["model"] for r in terms)
        for col, metric in (("rmse_contribution", "rmse"), ("rms_contribution_pp", "rms_pct")):
            if a[metric]:
                value = math.fsum(float(r[col]) for r in terms)
                assert math.isclose(value, float(b[metric])-float(a[metric]), abs_tol=1.e-10)
            else:
                assert all(r[col] == "" for r in terms)
    # Observation processing never changes the propagation or matches a time offset.
    original = run("plain")
    assert not (original/"observation_scores.csv").exists()
    for file in original.glob("*.csv"):
        assert file.read_bytes() == (result/file.name).read_bytes()
    run("bad-bound", *opts, "--clock-bound", "-1", fail="negative")
    run("no-file", "--fit-bins", "0", fail="require --observations")
    run("large-band", *opts, "--fit-bins", "13", fail="exceed")
    run("repeated", *opts, "--fit-bins", "0", "--fit-bins", "2", fail="duplicate")
    for name, content, failure in (("missing", "", "no observations"), ("empty", "root,0,,\n", "empty"),
                                    ("unknown", "x,0,2,0\n", "unknown"), ("nan", "1,0,nan,\n", "number"),
                                    ("ordering", "1,2,3,\n1,1,5,\n", "increasing")):
        head(obs, content)
        run(name, *opts, fail=failure)
    head(obs, "root,1,2,\nroot,2,3,\nroot,3,4,\n")
    run("rank", *opts, "--fit-bins", "1", fail="rank")
    run("short", *opts, "--fit-bins", "2", fail="insufficient")
    raw = run("raw", *opts)
    assert not (raw/"observation_bands.csv").exists() and not (raw/"observation_clock.csv").exists()
    assert len(rows(raw/"observation_traces.csv")) == 3
