"""Disjoint same-edge reflection groups, causal synthesis and tree return map."""
from collections import defaultdict
import csv
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
examples = Path(__file__).resolve().parents[1]/"examples"/"alastruey2009"


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def close(x, y, tol=1e-12):
    assert math.isclose(float(x), float(y), abs_tol=tol, rel_tol=tol), (x, y)


def run(graph, name, horizon, *options, probe="1", fraction=".5"):
    out = work/name
    subprocess.run([exe, graph, "1", probe, fraction, str(horizon), out, "--rho", "1050",
                    "--floor", "0", *options], check=True)
    return out


def check_paths(graph, name, duration):
    # Reclassify full signed itineraries independently of the stack metadata.
    raw = run(graph, name+"-raw", duration, "--paths", "--via", "3", "--drive", drive)
    detail = run(graph, name, duration, "--reflections", "--via", "3", "--drive", drive)
    assert not (raw/"reflections.csv").exists() and not (detail/"paths.csv").exists()
    for table in ("response.csv", "impulse.csv"):
        assert (raw/table).read_bytes() == (detail/table).read_bytes()
    edges = {r["id"]: r for r in read(graph)}
    expected = defaultdict(list)
    for path in read(raw/"paths.csv"):
        arcs = re.findall(r"([<>])(\d+)", path["edges"])
        reflected = [a for a, b in zip(arcs, arcs[1:]) if a[1] == b[1] and a[0] != b[0]]
        node = edge = direction = ""
        if reflected:
            sign, edge = reflected[-1]
            node = edges[edge]["to" if sign == ">" else "from"]
            direction = "forward" if sign == ">" else "backward"
        key = (len(reflected), node, edge, direction, round(1e12*float(path["delay_s"])), path["direction"])
        expected[key].append(float(path["p_gain"]))
    groups = read(detail/"reflections.csv")
    for g in groups:
        for direct, prefix in (("forward", "pf"), ("backward", "pb")):
            key = (int(g["order"]), g["node"], g["incident_edge"], g["incident_direction"],
                   round(1e12*float(g["delay_s"])), direct)
            items = expected.pop(key, [])
            assert len(items) == int(g["n_"+direct])
            close(g[prefix+"_gain"], math.fsum(items))
    assert not expected
    components = defaultdict(list)
    for row in read(detail/"components.csv"):
        components[row["t"]].append(row)
    for row in read(detail/"response.csv"):
        parts = components.pop(row["t"])
        for field in ("pf_pa", "pb_pa", "p_pa", "q_m3_s"):
            close(row[field], math.fsum(float(r[field]) for r in parts), 1e-18 if field == "q_m3_s" else 1e-12)
    assert not components
    return groups


with tempfile.TemporaryDirectory() as tmp:
    work = Path(tmp)
    drive = work/"drive.csv"
    drive.write_text("t,pf_pa\n"+"".join(f"{i/200},{math.cos(.18*i)}\n" for i in range(251)))
    tree = check_paths(examples/"tree.csv", "tree", 1.25)
    loop = check_paths(examples/"loop.csv", "loop", 1.25)
    assert not (work/"loop"/"returns.csv").exists()
    assert any(r["order"] == "0" and int(r["n_backward"]) for r in loop)
    same = [r for r in tree if abs(float(r["delay_s"])-4.25/5.6) < 1e-12 and int(r["n_backward"])]
    assert {k: sum(int(r["n_backward"]) for r in same if int(r["order"]) == k)
            for k in (1, 2, 5)} == {1: 1, 2: 2, 5: 3}
    sites = read(work/"tree"/"returns.csv")
    assert len(sites) == 5
    for site in sites:
        hit, = (r for r in tree if r["order"] == "1" and r["node"] == site["node"])
        close(hit["delay_s"], .25/5.6+float(site["round_trip_s"]))
        close(hit["pb_gain"], site["return_gain"])

    # Equal-time opposite returns. One daughter is entered against its CSV
    # orientation. Cross-sibling transmission is not a second reflection.
    graph = work/"pair.csv"
    header = (examples/"tree.csv").read_text().splitlines()[0]+"\n"
    graph.write_text(header+"B,right,j,1,.001,2,test,-.5,\n"
                     "1,root,j,1,.002,2,test,0,\nA,j,left,1,.001,2,test,,.5\n")
    pair = run(graph, "pair", 2, "--reflections", fraction="0")
    hit, = [r for r in read(pair/"impulse.csv") if int(r["n_backward"])]
    close(hit["delay_s"], 2)
    close(hit["pb_gain"], 0)
    signals = {r["node"]: r for r in read(pair/"reflections.csv") if int(r["n_backward"])}
    assert set(signals) == {"left", "right"} and signals["right"]["incident_direction"] == "backward"
    close(signals["left"]["pb_gain"], .25)
    close(signals["right"]["pb_gain"], -.25)
    opposite = run(graph, "opposite", 2, "--reflections", probe="B", fraction=".25")
    site, = read(opposite/"returns.csv")
    assert site["node"] == "right" and site["incident_direction"] == "backward"
    close(site["distance_m"], .25)
    close(site["round_trip_s"], .25)
    close(site["return_gain"], -.5)
    cross, = [r for r in read(opposite/"reflections.csv") if r["node"] == "left"]
    assert cross["order"] == "1"
    close(cross["pb_gain"], .25)

    # The probe-relative map covers even matched sites beyond the time window.
    graph = examples/"arteries.csv"
    model = run(graph, "root", .001, "--reflections", fraction="0")
    sites = {r["node"]: r for r in read(model/"returns.csv")}
    assert len(sites) == 55 and all(0 < float(row["sensitivity"]) <= 1 for row in sites.values())
    close(sites["26"]["sensitivity"], .02557068606412652)
    close(sites["26"]["return_gain"], 0)
    close(sites["26"]["round_trip_s"], 2*(.04/4.3+.02/4.3+.039/4.2+.052/4.3+.08/6.8))
    close(sites["55"]["sensitivity"], sites["49"]["sensitivity"])
    close(sites["55"]["round_trip_s"], sites["49"]["round_trip_s"])
