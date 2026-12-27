"""Power, flow orientation and multi-node excitation at the CLI boundary."""
import csv
import cmath
import math
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1])
example = Path(__file__).resolve().parents[1]/"examples"/"graph"


def read(folder, name):
    with (folder/(name+".csv")).open() as stream:
        return list(csv.DictReader(stream))


def z(row, key):
    return complex(float(row[key+"_re"]), float(row[key+"_im"]))


def close(a, b, atol=1e-17):
    assert abs(a-b) < atol+2e-10*abs(b), (a, b)


def run(case, path, *options, error=None):
    out = root/case
    result = subprocess.run([exe, path/"segments.csv", path/"loads.csv", path/"sources.csv",
                             out, "--links", path/"links.csv", *options], text=True, capture_output=True)
    if error:
        assert result.returncode and error in result.stderr and not out.exists(), result
    else:
        assert not result.returncode, result.stderr
    return out


def verify(folder, src):
    balance = read(folder, "balance")
    loads = {r["id"]: r for r in read(src, "loads")}
    edges = {r["id"]: r for r in read(src, "segments")}
    links = {r["id"]: r for r in read(src, "links")}
    for b in balance:
        def group(name):
            return [r for r in read(folder, name) if r["hz"] == b["hz"]]

        hz = float(b["hz"])
        s, factor = 2j*math.pi*hz, 2 if hz else 1
        p = {r["node"]: z(r, "p") for r in group("nodes")}
        q = {r["node"]: z(r, "q_source") for r in group("nodes")}
        power = factor*math.fsum((p[k]*v.conjugate()).real for k, v in q.items())
        close(float(b["input_w"]), power)
        assert power > 0 and abs(float(b["residual_w"])) < power*1e-11
        assert float(b["max_imbalance_m3_s"]) < 1e-16 and float(b["scaled_residual"]) < 1e-12
        for row in group("segments"):
            edge = edges[row["id"]]
            q[edge["from"]] -= z(row, "q_start")
            q[edge["to"]] += z(row, "q_end")
            assert float(row["loss_w"]) >= -1e-14
        for row in group("links"):
            edge = links[row["id"]]
            r, l, c = (float(edge[k]) for k in ("r_pa_s_m3", "l_pa_s2_m3", "c_m3_pa"))
            dp = p[edge["from"]]-p[edge["to"]]
            flow, storage = z(row, "exchange"), z(row, "storage")
            close(flow, dp/(r+s*l) if r else 0.)
            close(storage, dp*s*c)
            close(float(row["loss_w"]), factor*r*abs(flow)**2)
            q[edge["from"]] -= flow+storage
            q[edge["to"]] += flow+storage
        for row in group("terminals"):
            load = loads[row["node"]]
            rp, rd, c = (float(load[k]) for k in ("rp_pa_s_m3", "rd_pa_s_m3", "c_m3_pa"))
            flow = z(row, "q")
            qc = flow/(1+s*rd*c)
            close(p[row["node"]], rp*flow+rd*qc)
            close(float(row["loss_w"]), factor*(rp*abs(flow)**2+rd*abs(qc)**2))
            q[row["node"]] -= flow
        assert max(map(abs, q.values())) < 1e-16
        for group_name, field in [("links", "link_w"), ("segments", "segment_w"), ("terminals", "terminal_w")]:
            close(float(b[field]), math.fsum(float(r["loss_w"]) for r in group(group_name)))


def cycle(folder, n):
    # Independent time-domain balances. Reverse and forward transports
    # are integrated without adding septum movement to fluid exchange.
    p, balance = {}, {}
    nodes = read(folder, "node_cycle")
    assert len(nodes) == n*6
    source_work = 0.
    for r in nodes:
        key = r["node"], r["t"]
        p[key] = float(r["p_pa"])
        balance[key] = float(r["q_source_m3_s"])-float(r["q_terminal_m3_s"])
        source_work += p[key]*float(r["q_source_m3_s"])/n
    close(source_work, math.fsum(float(x["input_w"]) for x in read(folder, "balance")))
    for name in ("segment", "link"):
        edges = {r["id"]: r for r in read(example, name+"s")}
        data = read(folder, name+"_cycle")
        assert len(data) == n*len(edges)
        for r in data:
            e = edges[r["id"]]
            a, b = ((e["from"], r["t"]), (e["to"], r["t"]))
            if name == "segment":
                balance[a] -= float(r["q_start_m3_s"])
                balance[b] += float(r["q_end_m3_s"])
            else:
                close(float(r["delta_p_pa"]), p[a]-p[b], 2e-11)
                close(float(r["displacement_m3"]), (p[a]-p[b])*float(e["c_m3_pa"]))
                total = float(r["exchange_m3_s"])+float(r["storage_m3_s"])
                balance[a] -= total
                balance[b] += total
        if name == "link":
            storage = [float(r["storage_m3_s"]) for r in data if r["id"] == "septum"]
            assert max(storage) > 1e-9 and abs(math.fsum(storage)/n) < 1e-18
    assert max(map(abs, balance.values())) < 1e-16
    volumes = {(r["kind"], r["id"]): r for r in read(folder, "volumes")}
    assert volumes["exchange", "septum"]["direction"] == "closed"
    assert float(volumes["exchange", "septum"]["forward_m3"]) == 0
    assert float(volumes["exchange", "near"]["reverse_m3"]) > 1e-7
    for r in volumes.values():
        close(float(r["forward_m3"])-float(r["reverse_m3"]), float(r["net_m3"]))
    return volumes


def orifice(folder):
    """Recompute nonlinear pressures and work using a direct DFT of the CSV samples."""
    reports = {r["id"]: r for r in read(folder, "orifices")}
    assert set(reports) == {"near", "far"}
    balances = read(folder, "balance")
    assert [float(r["hz"]) for r in balances] == list(range(16))
    assert all(abs(float(r["residual_w"])) < 1e-13 and float(r["max_imbalance_m3_s"]) < 1e-16
               for r in balances)
    edges = {r["id"]: r for r in read(example, "links")}
    p = {(r["node"], r["hz"]): z(r, "p") for r in read(folder, "nodes")}
    drops = {(r["id"], r["hz"]): z(r, "drop") for r in read(folder, "orifice_drop")}
    for hole in read(example, "orifices"):
        name = hole["id"]
        results = reports[name]
        r = float(edges[name]["r_pa_s_m3"])
        inertance = float(edges[name]["l_pa_s2_m3"])
        k = .5*1060/(float(hole["area_m2"])*float(hole["cd"]))**2
        q = [float(row["exchange_m3_s"]) for row in read(folder, "link_cycle") if row["id"] == name]
        n = len(q)
        assert int(results["quadrature_samples"]) == n == 512
        assert float(results["relative_flow_residual"]) < 1.e-9
        assert float(results["projected_error_pa"]) < 1.e-6
        assert float(results["omitted_rms_pa"]) > 0.
        loss = k*math.fsum(abs(x)**3 for x in q)/n
        close(float(results["mean_quadratic_w"]), loss)
        links = [row for row in read(folder, "links") if row["id"] == name]
        close(math.fsum(float(row["loss_w"]) for row in links), loss+r*math.fsum(x*x for x in q)/n)
        assert abs(z(links[3], "exchange")) > 1.e-11  # undriven harmonic
        for row in links:
            h = row["hz"]
            omega = 2*math.pi*float(h)
            d = k*sum(abs(x)*x*cmath.exp(-1j*omega*j/n) for j, x in enumerate(q))/n
            close(drops[name, h], d, 1.e-8)
            pressure = p[edges[name]["from"], h]-p[edges[name]["to"], h]
            close(pressure, drops[name, h]+(r+1j*omega*inertance)*z(row, "exchange"), 1.e-10)


with tempfile.TemporaryDirectory() as directory:
    root = Path(directory)
    out = run("two_lumens", example, "--mu", ".0035", "--profile", "womersley")
    verify(out, example)
    assert len(read(out, "balance")) == 4 and len(read(out, "nodes")) == 24
    assert any(abs(z(row, "storage")) > 1e-10 for row in read(out, "links") if row["id"] == "septum")
    assert "womersley" in (out/"report.md").read_text()
    for name in ("sources", "loads", "links"):
        (root/(name+".csv")).write_bytes((example/(name+".csv")).read_bytes())
    segments = (example/"segments.csv").read_text().splitlines()
    def shape(value):
        lines = [segments[0]+",rectangular_aspect", segments[1]+","+str(value)]
        (root/"segments.csv").write_text("\n".join(lines+[r+",0" for r in segments[2:]])+"\n")
    shape(0)
    unchanged = run("without_aspect", root, "--mu", ".0035", "--profile", "womersley")
    assert read(unchanged, "nodes") == read(out, "nodes")
    shape(.5)
    run("bad_aspect", root, error="aspect ratio")
    shape(1.5)
    rect = run("aspect", root, "--mu", ".0035", "--profile", "womersley")
    verify(rect, root)
    assert read(rect, "nodes") != read(out, "nodes") and "aspect ratio 1.5" in (rect/"report.md").read_text()
    options = ["--mu", ".0035", "--profile", "womersley", "--period", "1", "--samples"]
    coarse = cycle(run("coarse", example, *options, "125"), 125)
    fine = cycle(run("fine", example, *options, "512", "--net-atol", ".00001"), 512)
    assert coarse["exchange", "near"]["direction"] == "forward"
    assert fine["exchange", "near"]["direction"] == "unresolved"
    for key, r in coarse.items():
        other = fine[key]
        close(float(r["net_m3"]), float(other["net_m3"]))
        bound = float(r["split_bound_m3"])+float(other["split_bound_m3"])
        assert abs(float(r["forward_m3"])-float(other["forward_m3"])) <= bound+1e-18
    run("bad_cycle", example, "--period", ".75", "--samples", "100", error="harmonics")
    run("nyquist", example, *options, "10", error="Nyquist")
    run("negative", example, *options, "32", "--net-atol", "-1", error="tolerance")
    run("missing", example, "--period", "1", error="together")
    holes = ["--orifices", example/"orifices.csv"]
    nonlinear = run("nonlinear", example, *options, "512", *holes, "--harmonics", "15")
    cycle(nonlinear, 512)
    orifice(nonlinear)
    run("nocycle", example, *holes, "--harmonics", "15", error="use --orifices")
    run("noholes", example, *options, "32", "--harmonics", "15", error="use --orifices")
    run("truncated", example, *options, "32", *holes, "--harmonics", "3", error="retain all")
    run("oversized", example, *options, "32", *holes, "--harmonics", "16", error="Nyquist")
    for data in ["near,0,1", "near,1,0", "near,1,1.01", "septum,1,1", "x,1,1", "near,1,1\nnear,1,1"]:
        path = root/"invalid.csv"
        path.write_text("id,area_m2,cd\n"+data+"\n")
        run("invalid", example, *options, "32", "--orifices", path, "--harmonics", "15",
            error="orifice area")
    # Pure resistor bridge, no vessels needed. Inject at two nodes on the AC bin.
    (root/"segments.csv").write_text((example/"segments.csv").read_text().splitlines()[0]+"\n")
    (root/"links.csv").write_text("id,from,to,r_pa_s_m3,l_pa_s2_m3,c_m3_pa\n"
                                 "ia,i,a,1e8,0,0\nao,a,o,3e8,0,0\nib,i,b,2e8,0,0\n"
                                 "bo,b,o,2e8,0,0\nab,a,b,1e8,1e5,2e-9\n")
    (root/"loads.csv").write_text("id,rp_pa_s_m3,rd_pa_s_m3,c_m3_pa\no,1e7,9e7,1e-9\n")
    header = "hz,node,q_re,q_im\n"
    sources = root/"sources.csv"
    sources.write_text(header+"4,i,1e-6,0\n0,i,1e-6,0\n4,b,0,2e-7\n")
    out = run("bridge", root, "--reference", "1e7")
    verify(out, root)
    dc, ac = read(out, "terminals")
    close(z(dc, "q"), 1e-6)
    close(z(ac, "q"), 1e-6+2e-7j)
    close(z(read(out, "links")[4], "exchange"), 4e-6/23)
    sources.write_text(header+"4,i,1e-6,0\n")
    run("nodc", root, "--period", ".25", "--samples", "64", error="explicit DC")
    sources.write_text(header+"0,i,0,0\n4,i,1e-6,0\n")
    ac_only = run("ac_only", root, "--period", ".25", "--samples", "64", "--net-rtol", ".02")
    for v in read(ac_only, "volumes"):
        assert v["direction"] == "unresolved" and float(v["net_m3"]) == 0.
        close(float(v["forward_m3"]), float(v["reverse_m3"]))
    for body, message in [("0,i,1,0\n0,i,2,0", "duplicate"), ("0,i,1,1", "real DC"),
                          ("1,missing,1,0", "unknown source"), ("-1,i,2,0", "nonnegative"),
                          ("1,i,nan,0", "invalid number")]:
        sources.write_text(header+body+"\n")
        run("bad", root, error=message)
    run("scale", example, "--reference", "0", error="scale")
    run("malformed", example, "--mu", "1", "--mu", "2", error="duplicate")
