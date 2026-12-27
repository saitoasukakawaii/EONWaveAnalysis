"""Manufactured step-domain solution and convergence for the periodic BE/BDF2 rules."""
import cmath
import csv
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

exe = Path(sys.argv[1])
example = Path(__file__).resolve().parents[1]/"examples"/"graph"
period = .8


def rows(folder, name):
    with (folder/(name+".csv")).open() as f:
        return list(csv.DictReader(f))


def close(x, target, atol=2e-17):
    assert abs(x-target) < atol+3e-10*abs(target), (x, target)


def run(src, dest, *options, error=None):
    result = subprocess.run([exe, src/"segments.csv", src/"loads.csv", src/"sources.csv", dest,
                             "--links", src/"links.csv", *options], text=True, capture_output=True)
    if error:
        assert result.returncode and error in result.stderr and not dest.exists(), result
    else:
        assert result.returncode == 0, result.stderr


def manufactured(folder, n, method, nonlinear):
    # Start with the exchange, not with a Fourier response. Apply backward
    # differences in physical time to prescribe the source at the first node.
    dt = period/n
    r, l, c = 9e6, 2e5, 3e-10
    rp, rd, cap = 1.2e7, 1.2e8, 1e-9
    k = 530./(.76*2.5e-5)**2 if nonlinear else 0.

    def derivative(y):
        if method == "be":
            return [(v-y[j-1])/dt for j, v in enumerate(y)]
        return [(1.5*v-2*y[j-1]+.5*y[j-2])/dt for j, v in enumerate(y)]

    def mean_product(a, b):
        return math.fsum(x*y for x, y in zip(a, b))/n

    q = [1e-6*(.21+1.7*math.cos(math.tau*j/n+.42)+.12*math.sin(3*math.tau*j/n)
               +.27*math.cos((n//2)*math.tau*j/n)) for j in range(n)]
    drop = [k*abs(x)*x for x in q]
    dp = [r*x+l*dx+d for x, dx, d in zip(q, derivative(q), drop)]
    storage = [c*dx for dx in derivative(dp)]
    u = [x+v for x, v in zip(q, storage)]
    with (folder/"sources.csv").open("w") as f:
        f.write("hz,node,q_re,q_im\n")
        for h in range(n//2+1):
            v = sum(x*cmath.exp(-1j*math.tau*j*h/n) for j, x in enumerate(u))/n
            f.write(f"{h/period},i,{v.real},{0. if h == 0 or 2*h == n else v.imag}\n")
    out = folder/f"{method}-{n}-{int(nonlinear)}"
    flags = ["--period", str(period), "--samples", str(n), "--time-symbol", method]
    if nonlinear:
        flags.extend(["--orifices", folder/"holes.csv"])
    run(folder, out, *flags)
    links, nodes = rows(out, "link_cycle"), rows(out, "node_cycle")
    inlet = [r for r in nodes if r["node"] == "i"]
    outlet = [r for r in nodes if r["node"] == "o"]
    assert len(links) == len(inlet) == len(outlet) == n
    p_cap = [float(row["p_pa"])-rp*x for row, x in zip(outlet, u)]
    d_cap = derivative(p_cap)
    for j, row in enumerate(links):
        close(float(row["t"]), j*dt)
        close(float(row["exchange_m3_s"]), q[j])
        close(float(row["storage_m3_s"]), storage[j])
        close(float(row["delta_p_pa"]), dp[j], 3e-10)
        close(float(inlet[j]["q_source_m3_s"]), u[j])
        close(float(outlet[j]["q_terminal_m3_s"]), u[j])
        close(float(inlet[j]["p_pa"])-float(outlet[j]["p_pa"]), dp[j], 3e-10)
        close(cap*d_cap[j]+p_cap[j]/rd, u[j])
    volumes = next(r for r in rows(out, "volumes") if r["kind"] == "exchange")
    close(float(volumes["forward_m3"]), dt*sum(max(0., x) for x in q))
    close(float(volumes["reverse_m3"]), dt*sum(max(0., -x) for x in q))
    close(float(volumes["net_m3"]), dt*sum(q))
    assert float(volumes["split_bound_m3"]) == 0
    step, power = rows(out, "step_power"), rows(out, "balance")
    assert len(step) == len(power) == n//2+1 and sum(int(x["weight"]) for x in step) == n
    for h, row in enumerate(step):
        assert int(row["weight"]) == (1 if h == 0 or 2*h == n else 2)
        assert min(float(row[x]) for x in ("link_step_w", "terminal_step_w")) >= 0
    link_loss = l*mean_product(q, derivative(q))+mean_product(dp, storage)
    load_loss = cap*mean_product(p_cap, d_cap)
    close(sum(float(x["link_step_w"]) for x in step), link_loss)
    close(sum(float(x["terminal_step_w"]) for x in step), load_loss)
    close(sum(float(x["link_w"]) for x in power), r*mean_product(q, q)+mean_product(q, drop)+link_loss)
    close(sum(float(x["terminal_w"]) for x in power),
          rp*mean_product(u, u)+mean_product(p_cap, p_cap)/rd+load_loss)
    assert max(abs(float(x["residual_w"])) for x in power) < 1e-16
    if nonlinear:
        info, = rows(out, "orifices")
        assert int(info["quadrature_samples"]) == n and float(info["omitted_rms_pa"]) == 0.
        assert float(info["projected_error_pa"]) < 1e-8
        close(float(info["mean_quadratic_w"]), mean_product(q, drop))


def convergence(folder):
    # An independent continuous reference includes Womersley memory,
    # taper, an RCR, two hydraulic links and a compliant septum.
    def pressure(method, n):
        out = folder/f"vessel-{method}-{n}"
        flags = ["--mu", ".0035", "--profile", "womersley", "--period", "1", "--samples", str(n)]
        if method:
            flags.extend(["--time-symbol", method])
        run(example, out, *flags)
        r = next(r for r in rows(out, "nodes") if r["node"] == "t0" and float(r["hz"]) == 1)
        return complex(float(r["p_re"]), float(r["p_im"]))

    target = pressure("", 512)
    for method, order in (("be", 1), ("bdf2", 2)):
        errors = [abs(pressure(method, n)-target)/abs(target) for n in (64, 128, 256)]
        assert all(abs(math.log2(a/b)-order) < .15 for a, b in zip(errors, errors[1:])), errors
        print(method, errors)


with TemporaryDirectory() as tmp:
    root = Path(tmp)
    (root/"segments.csv").write_text((example/"segments.csv").read_text().splitlines()[0]+"\n")
    (root/"loads.csv").write_text("id,rp_pa_s_m3,rd_pa_s_m3,c_m3_pa\no,1.2e7,1.2e8,1e-9\n")
    (root/"links.csv").write_text("id,from,to,r_pa_s_m3,l_pa_s2_m3,c_m3_pa\nhole,i,o,9e6,2e5,3e-10\n")
    (root/"holes.csv").write_text("id,area_m2,cd\nhole,2.5e-5,0.76\n")
    for steps in (19, 20, 32):
        for rule in ("be", "bdf2"):
            for loss in (False, True):
                manufactured(root, steps, rule, loss)
    manufactured(root, 257, "be", True)
    manufactured(root, 258, "bdf2", True)
    convergence(root)
    (root/"sources.csv").write_text("hz,node,q_re,q_im\n0,i,0,0\n10,i,0,2e-6\n")
    base = ["--period", "1", "--samples", "20", "--time-symbol"]
    run(root, root/"bad", *base, "be", error="real Nyquist")
    run(root, root/"bad", *base, "bdf2", "--harmonics", "9", error="all bins")
    run(root, root/"bad", *base, "other", error="be or bdf2")
    run(root, root/"bad", "--time-symbol", "be", error="together")
    run(root, root/"bad", "--time-symbol", "be", "--samples", "1025", "--period", "1", error="1024")
