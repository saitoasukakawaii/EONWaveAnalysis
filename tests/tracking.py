"""End-to-end impulse, arrival provenance and causal convolution checks."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
examples = Path(__file__).resolve().parents[1]/"examples"/"alastruey2009"


def run(graph, probe, horizon, name, *options, error=None, fraction=".5"):
    dest = work/name
    result = subprocess.run([exe, graph, "1", probe, fraction, horizon, dest, "--rho", "1050", *options],
                            capture_output=True, text=True)
    if error:
        assert result.returncode and error in result.stderr and not dest.exists(), result
    else:
        assert not result.returncode, result.stderr
    return dest


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def close(value, target, tol=1e-12):
    assert math.isclose(float(value), target, rel_tol=tol, abs_tol=tol), (value, target)


def check_delay_lines(graph, arrivals):
    """Independent lossless 1D characteristics on a 25 cm grid.

    Advance all waves together, enforcing continuity and conservation at
    each time step. No trajectory enumeration or pressure threshold.
    """
    tubes = []
    ends = {}
    boundary = {}
    for row in rows(graph):
        a, b = row["from"], row["to"]
        size = round(float(row["length_m"])*4)
        f, r = [0.]*size, [0.]*size
        y = float(row["area_m2"])/(1050*5.6)
        tubes.append((a, b, f, r))
        ends.setdefault(a, []).append((r, f, y))
        ends.setdefault(b, []).append((f, r, y))
        for node, value in [(a, row["r_from"]), (b, row["r_to"])]:
            if value:
                boundary[node] = float(value)
    tubes[0][2][0] = 1.
    by_tick = {round(float(a["delay_s"])*5.6*4): a for a in arrivals}
    for tick in range(1, 45):
        row = by_tick.get(tick, {})
        close(row.get("pf_gain", 0), tubes[0][2][0])
        close(row.get("pb_gain", 0), tubes[0][3][0])
        next_values = []
        for node, connections in ends.items():
            if node in boundary:
                p = connections[0][0][-1]*(1+boundary[node])
            else:
                p = 2*sum(x[-1]*y for x, _, y in connections)/sum(y for _, _, y in connections)
            for x, out, _ in connections:
                next_values.append((out, p-x[-1]))
        for out, value in next_values:
            out[:] = [value]+out[:-1]


with tempfile.TemporaryDirectory() as temp:
    work = Path(temp)
    # Fig. 9, same-time backward paths in the source midpoint.
    for shape, count in (("tree", 1494), ("loop", 9908)):
        result = run(examples/(shape+".csv"), "1", "2", shape, "--floor", "0", "--paths")
        arrivals = rows(result/"impulse.csv")
        assert len(arrivals) == 22 and int(arrivals[-1]["n_backward"]) == count
        check_delay_lines(examples/(shape+".csv"), arrivals)
        close(arrivals[1]["pb_gain"], 4/21)
        for prev, now in zip(arrivals, arrivals[1:]):
            close(now["pf_gain"], -float(prev["pb_gain"]))
            assert now["n_forward"] == prev["n_backward"]
    paths = rows(work/"tree"/"paths.csv")
    group = [r for r in paths if r["direction"] == "backward" and abs(float(r["delay_s"])-4.25/5.6)<1e-10]
    assert len(group) == 6
    assert sorted(round(float(r["p_gain"]), 4) for r in group) == [.0023]*2+[.0035]*3+[.426]
    # Table 3 assigns 1.00 m to edge 5 and 1.25 m to edge 4.
    assert max(group, key=lambda r: abs(float(r["p_gain"])))["edges"] == ">1>2>5<5<2<1"
    longer = next(r for r in paths if r["edges"] == ">1>2>4<4<2<1")
    close(longer["delay_s"], 4.75/5.6)

    # Fig. 10, 55 arteries. Direct pressure gain and right carotid detour.
    graph = examples/"arteries.csv"
    result = run(graph, "27", ".5", "arteries", "--via", "5", "--paths")
    a = rows(result/"impulse.csv")
    first = .04/4.3+.02/4.3+.039/4.2+.052/4.3+.052/5
    close(a[0]["delay_s"], first)
    assert round((float(a[0]["p_gain"])-1)*100) == 62
    right = next(r for r in a if int(r["n_via"]))
    close(right["delay_s"], first+2*(.034/4.6+.177/5.3))
    assert right["n_via"] == "1"
    p = rows(result/"paths.csv")
    assert sum(int(r["n_via"]) for r in a) == sum(int(r["via"]) for r in p)
    assert min((r for r in p if r["via"] == "1"), key=lambda r: float(r["delay_s"]))["edges"] == ">1>3>5<5<3>2>14>18>27"

    # Two-wave superposition, fractional delays, orientation and zero history.
    header = graph.read_text().splitlines()[0]+"\n"
    tube = work/"tube.csv"
    tube.write_text(header+"1,a,b,1,.001,2,test,0,-0.5\n")
    drive = work/"drive.csv"
    drive.write_text("t,pf_pa\n"+"".join(f"{3+i/10},{i}\n" for i in range(11)))
    r = run(tube, "1", "1", "tube", "--via", "b", "--drive", drive)
    for i, rec in enumerate(rows(r/"response.csv")):
        pf, pb = max(0, i-2.5), -.5*max(0, i-7.5)
        close(rec["pf_pa"], pf)
        close(rec["pb_pa"], pb)
        close(rec["via_pa"], pb)
        close(rec["q_m3_s"], (pf-pb)/2100000, 1e-16)
    run(tube, "1", "1", "limit", "--limit", "1", error="budget")
    run(tube, "1", "1", "via", "--via", "z", error="via node")
    run(tube, "1", ".1", "short", "--drive", drive, error="duration")
    run(tube, "1", "1", "probe", fraction="1.1", error="bounds")
    drive.write_text("t,pf_pa\n0,0\n.1,1\n.3,1\n")
    run(tube, "1", "1", "timing", "--drive", drive, error="nonuniform")
    tube.write_text(header+"1,a,b,1,.001,2,test,0,0\n2,c,d,1,.001,2,test,0,0\n")
    run(tube, "1", "1", "isolated", error="disconnected")
    tube.write_text(header+"1,a,b,1,.001,2,test,0,0\n2,b,c,1,.001,2,test,,0\n")
    run(tube, "1", "1", "junction", error="external nodes")
