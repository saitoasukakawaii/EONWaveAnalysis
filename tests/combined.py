"""Closed-form current-cycle forward wave over an exponential pressure tail."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
n, tau, pout, ref, dt = 100, 1.25, 2000., 10000., .01
z = 1060*5/.0004
p = [800.*(1-math.cos(2*math.pi*i/n)) for i in range(n)]
q = [v/z for v in p]
tail = [8000.*math.exp(-i*dt/tau) for i in range(n)]
header = ["t", "cycle", "root_mid_p", "root_mid_q", "left_mid_p", "left_mid_q"]
full = [[i*dt, 4, pout+tail[i]+p[i], q[i], pout+tail[i]+p[i-10], q[i-10]/2] for i in range(n)]
matched = [[i*dt, 4, ref+p[i], q[i], ref+p[i-10], q[i-10]/2] for i in range(n)]


def write(path, rows, width=6):
    with path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header[:width])
        w.writerows(r[:width] for r in rows)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def close(value, target, tol=1e-9):
    assert math.isclose(float(value), target, abs_tol=tol, rel_tol=1e-10), (value, target)


with tempfile.TemporaryDirectory() as tmp:
    d = Path(tmp)
    tree = Path(__file__).resolve().parents[1]/"examples"/"tree.csv"
    write(d/"full", full)
    write(d/"paired", matched)
    hist = ["--history", str(tau), str(pout)]
    pair = ["--matched", d/"paired", str(ref)]

    def run(name, *args, error=None):
        out = d/name
        result = subprocess.run([exe, tree, d/"full", out, *args], text=True, capture_output=True)
        if error:
            assert result.returncode and error in result.stderr and not out.exists(), result
        else:
            assert not result.returncode, result.stderr
        return out

    out = run("combined", *hist, *pair)
    h, c, w = [read(out/f) for f in ("history.csv", "conduit.csv", "windkessel3.csv")]
    assert len(h) == len(c) == len(w) == 2*n
    g = sum(q)/2/(sum(tail)+sum(p))
    for k in range(2*n):
        i = k % n
        j = i if k < n else i-10
        close(h[k]["history_pa"], pout+tail[i])
        close(h[k]["older_pa"], tail[i]*math.exp(-1/tau))
        close(h[k]["previous_pa"], tail[i]*(1-math.exp(-1/tau)))
        close(h[k]["cycle_pa"], p[j])
        close(h[k]["history_q_m3_s"], 0 if k < n else tail[i]*g, 1e-16)
        close(w[k]["excess_pa"], p[j])
        close(w[k]["reservoir_pa"], pout+tail[i])
        for key in ("backward_pa", "vascular_pa", "cycle_peripheral_pa"):
            close(c[k][key], 0)
        close(c[k]["forward_pa"], p[j])
        close(c[k]["cardiac_pa"], p[j])
        di = (p[j]-p[j-1])**2/5300 if i else 0.
        close(c[k]["di_W_m2"], di)
        if k < n:
            close(h[k]["cycle_di_W_m2"], di)
            close(h[k]["cycle_dif_W_m2"], di)
            close(h[k]["cycle_dib_W_m2"], 0)
            close(h[k]["cycle_wi_W_m2_s2"], di/dt**2, 1e-7)
        if i == 0:
            close(h[k]["di_W_m2"], 0)
            close(h[k]["cycle_di_W_m2"], 0)
    out = run("fractional", "--w3", "--arrival", "left", ".105")
    close(read(out/"windkessel3.csv")[n]["excess_pa"], (p[-10]+p[-11])/2)
    out = run("only", *pair)
    assert not (out/"history.csv").exists() and not read(out/"conduit.csv")[0]["cycle_peripheral_pa"]
    out = run("smooth", *hist, "--smooth")
    close(read(out/"history.csv")[0]["history_pa"], sum(full[i][2] for i in (-1, 0, 0, 1))/4)
    run("tau", "--history", "0", "2000", error="tau")
    run("lag", "--w3", "--arrival", "left", "1.1", error="arrival")
    run("unknown", "--w3", "--arrival", "fork", ".1", error="unmeasured")
    write(d/"paired", matched, 4)
    run("missing", *pair, error="measured stations")
    for j, reason in [(0, "times"), (1, "cycle"), (3, "inlet flow")]:
        rows = [r.copy() for r in matched]
        for i, r in enumerate(rows):
            r[j] += (1 if j != 3 else 1e-6*(-1)**i)
        write(d/"paired", rows)
        run("bad"+str(j), *pair, "--smooth", error=reason)

    terminal = d/"terminal"
    dist = ["--distributed", terminal, "1e-8", str(pout)]
    rt = (sum(tail)+sum(p))/sum(q)
    tau2 = rt*1e-8
    with terminal.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow("t id rp rd c q zero_q zero_next_q".split())
        for site in ("left", "right"):
            for i in range(n):
                t = i*dt
                writer.writerow([t, site, 1e8, 1e8, 1e-9, 0, 1e-7*t, 1e-7*(t+1)])
    out = run("stopped", *dist)
    w2 = read(out/"distributed.csv")
    # Constant slope gives a constant source in the pressure ODE.
    steady = pout+rt*2*5e-2*1e-7
    for i, row in enumerate(w2[:n]):
        for key, t in [("history_pa", i*dt), ("history_next_pa", i*dt+1)]:
            close(row[key], steady+(ref-steady)*math.exp(-t/tau2))
        close(float(row["reservoir_pa"])+float(row["excess_pa"]), full[i][2])
    arrest = d/"arrest.csv"
    def stopped_file(m=2*n, offset=0., inflow=0., shift=0.):
        with arrest.open("w",newline="") as f:
            w = csv.writer(f)
            w.writerow(("t","p_pa","q_m3_s"))
            for i in range(m):
                w.writerow([dt*i+shift,offset+pout+8000*math.exp(-dt*i/tau),inflow])

    stopped_file()
    audit = run("audit",*dist,"--arrest",arrest)
    check = read(audit/"history_check.csv")
    corrected = read(audit/"history_intensity.csv")
    assert len(check)==2*n and len(corrected)==n
    for i,r in enumerate(check):
        close(r["arrest_pa"],pout+8000*math.exp(-dt*i/tau))
        close(r["w2_pa"],steady+(ref-steady)*math.exp(-dt*i/tau2))
        close(r["exponential_pa"],pout+8000*math.exp(-dt*i/tau2))
        close(r["w2_error_pa"],float(r["w2_pa"])-float(r["arrest_pa"]))
    for i,r in enumerate(corrected):
        close(r["arrest_cycle_pa"],p[i])
        close(r["arrest_backward_W_m2_s2"],0,1e-16)
        close(r["arrest_forward_W_m2_s2"],((p[i]-p[i-1])/dt)**2/(1060*5) if i else 0)
    run("missingdist","--arrest",arrest,error="needs --distributed")
    for key,kwargs,err in [("short",dict(m=n),"two complete"),("time",dict(shift=dt),"time mismatch"),
                           ("flow",dict(inflow=1e-7),"zero inflow"),("state",dict(offset=1),"initial states")]:
        stopped_file(**kwargs)
        run("arrest"+key,*dist,"--arrest",arrest,error=err)
    run("ambiguous", *dist, *hist, error="excludes")
    run("filter", *dist, "--smooth", error="excludes")
    terminal.write_text(terminal.read_text().split("0.0,right")[0])
    run("incomplete", *dist, error="incomplete terminal")
