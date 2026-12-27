"""Check input projection, generated modes, site selection and CLI errors."""
import csv
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def read(directory, name):
    with (directory/(name+".csv")).open() as f:
        return list(csv.DictReader(f))


exe = Path(sys.argv[1])
source = Path(__file__).resolve().parent/"graph9"
with TemporaryDirectory() as tmp:
    d = Path(tmp)
    sites = d/"sites.csv"
    sites.write_text("id\nIntercostals\nAorticArchA\n")

    def run(name, *options, fail=""):
        dst = d/name
        r = subprocess.run([exe, source/"arteries.csv", source/"loads.csv", d/"flow.csv", dst,
                            "--resistance", "total", "--area", "--bins", "6", "--ends",
                            "--mu", ".004", "--third-order", *options], capture_output=True, text=True)
        if fail:
            assert r.returncode and fail in r.stderr and not dst.exists(), r
        else:
            assert r.returncode == 0, r.stderr
        return dst

    for n in (17, 128, 257):
        clock = [math.tau*j/n for j in range(n)]
        expected = [15.e-6+9.e-6*math.cos(2*t+.31) for t in clock]
        extra = [2.e-6*math.sin(7*t)+(.3e-6*(-1)**j if n == 128 else 0.)
                 for j, t in enumerate(clock)]
        (d/"flow.csv").write_text("t,q_m3_s\n"+"".join(
            f"{j/n},{expected[j]+extra[j]}\n" for j in range(n)))
        full = run(f"full{n}", "--drive-bins", "2")
        sample = run(f"sample{n}", "--sites", sites, "--drive-bins", "2")
        projected = read(full, "drive")
        assert len(projected) == n and projected == read(sample, "drive")
        for j, r in enumerate(projected):
            assert abs(float(r["q_input_m3_s"])-expected[j]-extra[j]) < 1e-18
            assert abs(float(r["q_drive_m3_s"])-expected[j]) < 1e-18
            assert abs(float(r["q_removed_m3_s"])-extra[j]) < 1e-18
        for name in ("full", "matched", "second_order", "third_order"):
            for j, r in enumerate(read(full, name)):
                assert abs(float(r["root_mid_q"])-expected[j]) < 1e-18
        selected = {"root", "Intercostals", "AorticArchA"}
        for name in ("third_order_harmonics", "third_order_ends"):
            assert read(sample, name) == [r for r in read(full, name) if r["id"] in selected]
        assert read(full, "third_order_scale") == read(sample, "third_order_scale")
        reports = (sample/"report.md").read_text()
        assert "third_order_scale.csv" in reports and "drive.csv" in reports
        def sixth(key):
            return max(abs(complex(float(r["p_mid_re"]), float(r["p_mid_im"])))
                       for r in read(sample, key+"_order_harmonics") if float(r["hz"]) == 6.)
        assert sixth("second") < 1e-10 and sixth("third") > 1e-6
    dc = run("steady", "--drive-bins", "0")
    assert all(abs(float(r["root_mid_q"])-15.e-6)<1e-18 for r in read(dc, "third_order"))
    run("overshoot", "--drive-bins", "7", fail="exceed")
    run("twice", "--drive-bins", "0", "--drive-bins", "1", fail="duplicate")
    run("profile", "--profile", "womersley", fail="fixed-profile")
    run("invalid", "--wall-time", "-.003", fail="wall time")
    viscous = run("voigt", "--wall-time", ".003")
    report = (viscous/"report.md").read_text()
    assert "wall viscous stress" in report and "third_order_ends.csv" in report
    (d/"flow.csv").write_text("t,q_m3_s\n0,0\n0,0\n0,0\n")
    run("zero-duration", fail="duration")
