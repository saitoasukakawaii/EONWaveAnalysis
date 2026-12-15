"""Exercise the importer and variable-area WIA with a tiny local PWDB layout."""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

exe = Path(sys.argv[1]).resolve()
adapter = Path(__file__).resolve().parents[1] / "tools" / "pwdb.py"


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def invoke(*args, error=None):
    p = subprocess.run(args, capture_output=True, text=True)
    if error is not None:
        assert p.returncode != 0 and error in p.stderr, p.stderr
    else:
        assert p.returncode == 0, p.stderr


def near(value, ref):
    assert math.isclose(float(value), ref, abs_tol=1e-9, rel_tol=1e-9), (value, ref)


with tempfile.TemporaryDirectory() as d:
    root = Path(d)
    archive = root/"PWs_csv.zip"
    onsets = root/"pwdb_onset_times.csv"
    signal = root/"signals.csv"
    tree = root/"tree.csv"
    out = root/"results"
    sites = ("AorticRoot", "IliacBif")
    n = 500
    p = [90-10*math.cos(2*math.pi*i/n) for i in range(n)]
    channels = {"P": p, "U": [.1+(v-80)*133.33/5300 for v in p],
                "A": [.0004*(1+.01*(v-80)) for v in p]}
    with zipfile.ZipFile(archive, "w") as z:
        for site in sites:
            for channel, values in channels.items():
                header = "Subject Number, " + ", ".join(f"pt{i+1}" for i in range(n+2))
                row = "7," + ",".join(map(str, values)) + ",NaN,NaN"
                z.writestr(f"csv/PWs_{site}_{channel}.csv", header+"\n"+row+"\n")
    onsets.write_text("Subject Number, AorticRoot_P, AorticRoot_U, AorticRoot_A, "
                      "IliacBif_P, IliacBif_U, IliacBif_A\n7,0,0,0,.05,.05,.05\n")
    tree.write_text("id,parent,length_m,area_m2,c_m_s,c_source,load_pa_s_m3\n"
                    "AorticRoot,,0,.0004,5,fixture,\nIliacBif,AorticRoot,.25,.0004,5,fixture,\n")
    args = [sys.executable, adapter, archive, "7", signal, *sites]
    invoke(*args, error="require pwdb_onset_times")
    invoke(*args, "--onsets", onsets)
    raw = read(signal)
    assert len(raw) == n
    near(raw[250]["AorticRoot_mid_p"], 13333)
    near(raw[275]["IliacBif_mid_q"], channels["A"][250]*channels["U"][250])
    invoke(exe, tree, signal, out, "--beat", "--pair", *sites, ".35")
    a, b = read(out/"pulse.csv")
    for item in (a, b):
        near(item["map_pa"], 90*133.33)
        near(item["pp_pa"], 20*133.33)
        near(item["c_sos_m_s"], 5)
        near(item["c_pu_m_s"], 5)
        assert item["velocity_source"] == "Q/A(t)" and not item["aix_ratio"]
    waves = read(out/"velocity_waves.csv")
    assert len(waves) == 2*n
    for i, item in enumerate(waves[:n]):
        near(item["u_m_s"], channels["U"][i])
        near(item["dib_W_m2"], 0)
        near(item["di_W_m2"], (p[i]-p[i-1])**2*133.33**2/5300)
    path, given = read(out/"transit.csv")
    near(path["foot_pwv_m_s"], 5)
    near(path["xcorr_pwv_m_s"], 5)
    near(given["xcorr_pwv_m_s"], 7)
    invoke(exe, tree, signal, root/"bad", "--beat", "--pair", "none", sites[1], ".3",
           error="distinct measured")
    signal.write_text(signal.read_text().replace("1,0.0,", "2,0.0,", 1))
    invoke(exe, tree, signal, root/"bad", "--beat", error="one cycle")
    onsets.write_text(onsets.read_text().replace(".05", ".051"))
    invoke(sys.executable, adapter, archive, "7", root/"bad.csv", *sites, "--onsets", onsets,
           error="off the sampling grid")

    # Unequal site lengths must be explicit. A half-cycle apex at index 200
    # on a 400-point grid reaches index 250 on the 500-point grid, then 275
    # after the separate 50 ms onset correction.
    onsets.write_text(onsets.read_text().replace(".051", ".05"))
    unequal = root/"different.zip"
    with zipfile.ZipFile(unequal, "w") as z:
        for site, length in zip(sites, (500, 400)):
            for channel in ("P", "U", "A"):
                header = "Subject Number, " + ", ".join(f"pt{i+1}" for i in range(length))
                levels = {"P": 100., "U": .15, "A": .0004}
                values = [levels[channel]]*length
                if channel == "P":
                    values[length//2] += 10
                z.writestr(f"PWs_{site}_{channel}.csv", header+"\n7,"+",".join(map(str, values))+"\n")
    target = root/"regridded.csv"
    cmd = [sys.executable, adapter, unequal, "7", target, *sites, "--onsets", onsets]
    invoke(*cmd, error="Check periods")
    assert not target.exists()
    invoke(*cmd, "--resample-sites")
    interpolated = read(target)
    near(interpolated[275]["IliacBif_mid_p"], 110*133.33)
    near(interpolated[274]["IliacBif_mid_p"], 102*133.33)
    metadata = json.loads(Path(str(target)+".json").read_text())
    assert metadata["sites"]["IliacBif"] == {
        "original_samples": 400, "output_samples": 500, "phase_interpolation": "periodic_linear",
        "onset_shift_samples": {"P": 25, "U": 25, "A": 25}}

    # Exercise the external reference runner including its native-period path
    # without downloading the database in routine CI.
    subjects = [1+729*k for k in range(6)] + [4374]
    with zipfile.ZipFile(archive, "w") as z:
        for site, length in zip(sites, (500, 498)):
            for channel in ("P", "U", "A"):
                header = "Subject Number, " + ", ".join(f"pt{i+1}" for i in range(length))
                values = {"P": [80, 100], "U": [.12, .15], "A": [.0004, .00042]}[channel]
                samples = ",".join(map(str, values*(length//2)))
                rows = "".join(f"{sid},{samples}\n" for sid in subjects)
                z.writestr(f"PWs_{site}_{channel}.csv", header+"\n"+rows)
    onsets.write_text(onsets.read_text().splitlines()[0]+"\n"+"".join(
        f"{sid},0,0,0,.05,.05,.05\n" for sid in subjects))
    fields = [site+"_"+label for site in sites for label in ("SBP_V","DBP_V","MBP","PP")]
    (root/"pwdb_pw_indices.csv").write_text("Subject Number, Age, "+", ".join(fields)+"\n"+
        "".join(f"{sid},{age},100,80,90,20,100,80,90,20\n"
                for sid, age in zip(subjects, [25, 25, 35, 45, 55, 65, 75])))
    invoke(sys.executable, Path(__file__).with_name("pwdb_reference.py"), exe, root)
