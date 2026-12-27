"""Offline end-to-end checks for site clocks, signed delays, and timing ranges."""
import csv
import io
import math
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
sample = Path(__file__).resolve().parents[1]/"examples"/"pwdb"


def run(data, *options, fail=False):
    p = subprocess.run([exe, *options], encoding="utf-8", input=data, capture_output=True, timeout=30)
    if fail:
        assert p.returncode == 1 and "eon-pwdb:" in p.stderr, (options, p.stderr)
        return
    assert p.returncode == 0, p.stderr
    return p.stdout


def near(a, b):
    assert math.isclose(float(a), b, rel_tol=3.e-12, abs_tol=1.e-14), (a, b)


def parse(data):
    return list(csv.DictReader(io.StringIO(data)))


local = run((sample/"PUA.csv").read_text(encoding="utf-8"), "--pua", "--bins", "20")
lookup = {(r["site"], r["subject"]): r for r in parse(local)}
routes = sample/"paths.csv"
actual = parse(run(local, "--paths", routes, "--timing-bound", ".001"))
expected = parse(routes.read_text(encoding="utf-8"))
assert len(actual) == len(expected) == 22
for row, route in zip(actual, expected):
    for k in ("path", "subject", "upstream", "downstream"):
        assert row[k] == route[k]

    def clock(site):
        r = lookup[route[site], row["subject"]]
        period = int(r["n"])/500
        foot = float(r["foot_s"])
        return float(r["onset_s"])+(foot if foot < period/2 else foot-period)

    length, t = float(route["distance_m"]), float(route["reference_period_s"])
    raw = clock("downstream")-clock("upstream")
    lag = raw-t*round(raw/t)
    assert row["status"] == row["range_status"] == "resolved"
    near(row["distance_m"], length)
    near(row["reference_period_s"], t)
    near(row["timing_bound_s"], .001)
    near(row["delay_s"], lag)
    near(row["speed_m_s"], length/lag)
    near(row["min_speed_m_s"], length/(lag+.001))
    near(row["max_speed_m_s"], length/(lag-.001))
near(actual[0]["delay_s"], .07671799545399911)
near(actual[2]["speed_m_s"], 6.464853279488334)
head, *rows = local.splitlines()
unordered = "\n".join([head, *reversed(rows)])
assert parse(run(unordered, "--timing-bound", ".001", "--paths", routes)) == actual

with tempfile.TemporaryDirectory() as work:
    f = Path(work)/"r.csv"
    route_head = "path,subject,upstream,downstream,distance_m,reference_period_s\n"
    route = "A-b_2,1,X,Y,.25,.8\n"
    header = "subject,site,n,foot_s,onset_s\n"
    u, v = "1,X,399,.797,-.768\n", "1,Y,401,.003,.078\n"
    data = header+u+v
    f.write_bytes(("\ufeff"+route_head+route).replace("\n", "\r\n").encode())
    opts = ("--paths", f)
    one = parse(run("\ufeff"+data, *opts))[0]
    near(one["delay_s"], .05)
    near(one["speed_m_s"], 5.)
    assert one["range_status"] == "not_requested" and not any(
        one[k] for k in ("timing_bound_s", "min_speed_m_s", "max_speed_m_s"))
    for gap in ("", "NaN"):
        missing = parse(run(data.replace(".797", gap), *opts))[0]
        assert missing["status"] == "missing" and not missing["speed_m_s"] and not missing["delay_s"]
    for bad in (data+v, header+v, data.replace(".797", ".798"), data.replace("399", "15"),
                data.replace("n,", "x,"), data.replace("n,", "site,"), data.replace(".078", "inf"),
                data.replace(".078", "1."), data.replace("1,X", "0,X"), data+"a,b,c", ""):
        run(bad, *opts, fail=True)
    for extra in (("--pua",), ("--bins", "1"), ("--a3",), ("--shoulder-ms", "32"),
                  ("--timing-bound", "-.001"), ("--timing-bound", "nan"), opts):
        run(data, *opts, *extra, fail=True)
    for invalid in (route_head, "", route, route_head+route*2, route_head+route.replace("X", "Y"),
                    route_head+route.replace(".25", "0"), route_head+route.replace(".8", "0"),
                    route_head+route.replace("1,X", "2,X"), route_head+route.replace(".25", "nan"),
                    route_head+route.rstrip()+",bad", route_head+route.replace("A-", "=A-")):
        f.write_text(invalid, encoding="utf-8")
        run(data, *opts, fail=True)
    run(data, "--paths", Path(work)/"absent", fail=True)
