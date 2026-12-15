"""Replay two pressure sites from each of six subject strata in PWDB v0.2.0."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from pwdb import convert

exe, database = map(Path, sys.argv[1:])
sites = ["AorticRoot", "IliacBif"]
with tempfile.TemporaryDirectory() as folder:
    root = Path(folder)
    # Fixture c, area and length only exercise the interface. Validate
    # pressure statistics independently of these assumed model parameters.
    tree = root / "tree.csv"
    tree.write_text("id,parent,length_m,area_m2,c_m_s,c_source,load_pa_s_m3\n"
                    "AorticRoot,,0,0.0004,5,fixture,\n"
                    "IliacBif,AorticRoot,0.4,5e-5,6,fixture,\n")
    with (database / "pwdb_pw_indices.csv").open(encoding="utf-8-sig") as stream:
        reference = csv.DictReader(stream, skipinitialspace=True)
        selected = {1+729*k for k in range(6)}
        errors = []
        for row in reference:
            subject = int(row["Subject Number"])
            if subject not in selected:
                continue
            selected.remove(subject)
            signal = root / f"{subject}.csv"
            n = convert(database / "PWs_csv.zip", subject, sites, signal,
                        database / "pwdb_onset_times.csv")
            out = root / str(subject)
            subprocess.run([exe, tree, signal, out, "--beat"], check=True)
            with (out / "pulse.csv").open() as f:
                measures = list(csv.DictReader(f))
            if [item["id"] for item in measures] != sites:
                raise ValueError("missing station")
            for item in measures:
                site = item["id"]
                for label, metric in (("SBP", "sbp"), ("DBP", "dbp"), ("MBP", "map"), ("PP", "pp")):
                    key = site+"_"+label
                    ref = float(row[key] if key in row else row[key+"_V"])
                    observed = float(item[metric+"_pa"])/133.33
                    error = abs(observed-ref)
                    if not math.isfinite(error) or error > .05:
                        raise ValueError((subject, site, key, observed, ref, error))
                    errors.append(error)
            print(f"subject={subject} age={row['Age']} samples={n} two sites checked")
        if selected:
            raise ValueError(f"missing subjects {selected}")
        print(f"PWDB comparisons={len(errors)} max_abs_error_mmHg={max(errors):.8g}")
