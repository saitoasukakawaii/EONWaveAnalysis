"""Replay two pressure sites across all six age groups in PWDB v0.2.0."""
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
    tree = root / "tree.csv"
    with (database / "pwdb_pw_indices.csv").open(encoding="utf-8-sig") as stream:
        reference = csv.DictReader(stream, skipinitialspace=True)
        selected = {1, 730, 1459, 2188, 2917, 3646, 4374}
        ages = set()
        errors = []
        for row in reference:
            subject = int(row["Subject Number"])
            if subject not in selected:
                continue
            selected.remove(subject)
            ages.add(int(row["Age"]))
            lengths = {}
            for site in sites:
                # Preserve each original native period for the reference check.
                # The topology coefficients do not enter any pressure statistic.
                tree.write_text("id,parent,length_m,area_m2,c_m_s,c_source,load_pa_s_m3\n"
                                f"{site},,0,0.0004,5,fixture,\n")
                signal = root / f"{subject}-{site}.csv"
                n = convert(database / "PWs_csv.zip", subject, [site], signal)
                lengths[site] = n
                out = root / f"{subject}-{site}"
                subprocess.run([exe, tree, signal, out, "--beat"], check=True)
                with (out / "pulse.csv").open() as f:
                    item, = list(csv.DictReader(f))
                if item["id"] != site:
                    raise ValueError("missing station")
                for label, metric in (("SBP", "sbp"), ("DBP", "dbp"), ("MBP", "map"), ("PP", "pp")):
                    key = site+"_"+label
                    ref = float(row[key] if key in row else row[key+"_V"])
                    observed = float(item[metric+"_pa"])/133.33
                    error = abs(observed-ref)
                    if not math.isfinite(error) or error > .05:
                        raise ValueError((subject, site, key, observed, ref, error))
                    errors.append(error)
            print(f"subject={subject} age={row['Age']} native_samples={lengths}", flush=True)
            # Separate multi-site integration check, without using interpolated
            # values to assess the database reference indices.
            tree.write_text((Path(__file__).resolve().parents[1]/"examples"/"pwdb_tree.csv").read_text())
            combined = root / f"paired-{subject}.csv"
            convert(database / "PWs_csv.zip", subject, sites, combined,
                    database / "pwdb_onset_times.csv", resample_sites=True)
            subprocess.run([exe, tree, combined, root / f"pair-{subject}", "--beat"], check=True)
        if selected:
            raise ValueError(f"missing subjects {selected}")
        if ages != {25, 35, 45, 55, 65, 75}:
            raise ValueError(f"unexpected age coverage: {sorted(ages)}")
        print(f"PWDB comparisons={len(errors)} max_abs_error_mmHg={max(errors):.8g}")
