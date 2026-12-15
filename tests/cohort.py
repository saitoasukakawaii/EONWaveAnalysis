"""Small independent fixture for PWDB stream validation and aggregation."""
import csv
import io
from pathlib import Path
import subprocess
import sys
import tempfile
from zipfile import ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"tools"))
from pwdb_cohort import audit

exe = Path(sys.argv[1]).resolve()
sites = ("AorticRoot", "IliacBif")
header = "Subject Number, " + ", ".join(f"pt{i+1}" for i in range(102)) + "\n"
wave = ",".join(map(str, [80, 100]*50))+",NaN,NaN\n"
matrix = header+"2,"+wave+"1,"+wave
for bad in (matrix+"2,"+wave, matrix.replace("80,100", "80,NaN", 1),
            matrix.replace("pt2,", "pt3,"), header, matrix.replace("80,", "inf,", 1)):
    assert subprocess.run([exe], input=bad, text=True, capture_output=True).returncode != 0
p = subprocess.run([exe], input=matrix, text=True, capture_output=True, check=True)
results = list(csv.DictReader(io.StringIO(p.stdout)))
assert len(results) == 2 and results[0]["n"] == "100"
assert abs(float(results[1]["pp_mmhg"])-20)<1e-10

with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    with ZipFile(root/"PWs_csv.zip", "w") as z:
        for site in sites:
            z.writestr(f"csv/PWs_{site}_P.csv", matrix)
    (root/"pwdb_onset_times.csv").write_text(
        "Subject Number,AorticRoot_P,IliacBif_P\n1,0,.05\n2,0,.05\n")
    columns = [s+"_"+k for s in sites for k in ("SBP_V","DBP_V","MBP","PP","AP","PTT")]
    ref = root/"pwdb_pw_indices.csv"
    ref.write_text("Subject Number,Age,"+",".join(columns)+"\n"+"".join(
        f"{i},25,100,80,90,20,3,0,100,80,90,20,NaN,.05\n" for i in (1,2)))
    result = audit(exe,root,root/"ok",sites=sites,subjects=2)
    assert result["pressure_mmhg"]["count"] == 16 and result["pressure_passed"]
    assert result["sites"]["IliacBif"]["ap_reference_count"] == 0
    assert result["sites"]["IliacBif"]["onset_vs_ptt_ms"]["max_abs"] == 0
    ref.write_text(ref.read_text().replace("100,80", "101,80", 1))
    try:
        audit(exe,root,root/"bad",sites=sites,subjects=2)
    except ValueError as exc:
        assert "pressure discrepancies" in str(exc)
        assert len((root/"bad"/"violations.csv").read_text().splitlines()) == 2
    else:
        raise AssertionError("corrupt reference passed")
