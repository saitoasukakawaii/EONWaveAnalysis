"""Independent checks on the public CLI outputs. Requires only Python 3."""
import cmath
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

exe = Path(sys.argv[1]).resolve()
example = Path(__file__).resolve().parents[1] / "examples"


def close(actual, expected):
    if not math.isclose(float(actual), expected, rel_tol=1e-10, abs_tol=1e-11):
        raise AssertionError((actual, expected))


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def run(*args, error=None):
    proc = subprocess.run([exe, *args], capture_output=True, text=True)
    if error:
        if not proc.returncode or error not in proc.stderr:
            raise AssertionError(proc)
    elif proc.returncode:
        raise AssertionError(proc.stderr)


with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    data = tmp / "traces.csv"
    tree = example / "tree.csv"
    with data.open("wb") as f:
        subprocess.run([sys.executable, example / "generate.py"], stdout=f, check=True)
    out = tmp / "results"
    run(tree, data, out, "--cycle", "1", "--bins", "10", "--timing-bound", ".0005",
        "--rc", "1e8", "1.5e-8", "1000", "9500")
    run(tree, data, out, error="exists")
    wave = rows(out / "waves.csv")
    assert len(wave) == 2000
    for r in wave[:500]:
        close(float(r["reservoir_pa"])+float(r["excess_pa"]), float(r["p_pa"]))
    assert not wave[-1]["reservoir_pa"]
    nodes = rows(out / "stations.csv")
    close(nodes[0]["reflection_magnitude"], .25)
    close(nodes[1]["T_pressure"], 1)
    close(nodes[2]["R_pressure"], .5)
    close(nodes[2]["parent_power_fraction"], .5)
    spectrum = rows(out / "spectrum.csv")
    assert len(spectrum) == 44 and spectrum[3]["zin_abs"] == ""
    for k in (1, 2, 5, 9):
        r = spectrum[k]
        gamma = .25 * cmath.exp(-2j*math.pi*k*.2)
        zin = 13_250_000 * (1+gamma)/(1-gamma)
        measured = complex(float(r["zin_re"]), float(r["zin_im"]))
        close(abs(measured-zin) / abs(zin), 0)
        close(r["gamma_abs"], .25)
        close(r["timing_phase_bound_rad"], math.pi*k*.001)
    prop = rows(out / "propagation.csv")
    close(prop[0]["delay_s"], .05)
    close(prop[0]["phase_speed_m_s"], 5)
    close(prop[0]["attenuation_np_m"], 0)
    source, = rows(out / "sources.csv")
    assert source["id"] == "left"
    close(source["round_trip_s"], .2)
    close(source["fitted_gain"], .25)
    close(source["predicted_gain"], .25)
    close(source["signed_match"], 1)
    svg = ET.parse(out / "spacetime.svg")
    assert len(svg.findall(".//{http://www.w3.org/2000/svg}g")) == 8
    assert "500 Hz" in (out / "report.md").read_text(encoding="utf8")

    # Intermediate nodes can be unmeasured. Traverse to nearest measured ancestor.
    data.write_text(data.read_text().replace("fork_mid_", "unused_mid_"))
    other = tmp / "sparse"
    run(tree, data, other, "--smooth")
    prop = rows(other / "propagation.csv")
    assert prop[0]["up"] == "root" and prop[0]["down"] == "left"
    close(prop[0]["delay_s"], .1)
    close(prop[0]["adjusted_attenuation_np_m"], 0)
    assert not prop[0]["timing_phase_bound_rad"]
    assert not rows(other / "waves.csv")[0]["reservoir_pa"]
    data.write_text("t,root_mid_p,root_mid_q\n0,1,0\n.1,2,1\n.21,3,1\n")
    run(tree, data, tmp / "bad", error="uniformly")
    assert not (tmp / "bad").exists()

    with data.open("wb") as f:
        subprocess.run([sys.executable, example / "pulse.py"], stdout=f, check=True)
    beat = tmp / "beat"
    run(tree, data, beat, "--beat")
    a, b = rows(beat / "pulse.csv")
    close(a["ap_pa"], 800)
    close(b["aix_ratio"], .2)
    close(a["notch_s"], .36)
    path, = rows(beat / "transit.csv")
    close(path["xcorr_pwv_m_s"], 5)
    close(path["pp_ratio"], 1.1)
    svg = ET.parse(beat / "pulse.svg")
    assert len(svg.findall(".//{*}polyline")) == 4
    assert len(svg.findall(".//{*}circle/{*}title")) == 10
    assert "pulse.svg" in (beat / "report.md").read_text(encoding="utf8")

    advanced = tmp / "advanced"
    run(tree, data, advanced, "--beat", "--shoulder-ms", "32", "--events", ".01")
    candidates = rows(advanced / "pulse.csv")
    assert candidates[0]["candidate_method"] == "two_peaks"
    assert candidates[0]["window_samples"] == "17"
    close(candidates[0]["candidate_aix_ratio"], .2)
    assert (advanced/"waves.csv").read_bytes() == (beat/"waves.csv").read_bytes()
    events = rows(advanced/"events.csv")
    assert {e["type"] for e in events} == {"FCW", "FEW", "BCW", "BEW"}
    for e in events:
        assert (float(e["integral_wi_W_m2_s"])>0) == e["type"].startswith("F")
        assert (float(e["delta_p_pa"])>0) == (e["type"][1]=="C")
    run(tree, data, tmp/"no_beat", "--events", ".01", error="requires --beat")
    run(tree, data, tmp/"bad_threshold", "--beat", "--events", "0", error="fraction")
