"""Cross-check two independent raw ALE integrals and extract the global recovery sensitivity."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

from ale_ledger import groups, read, summarize, write


def project(steps, audit_root):
    cases, result = {}, []
    for (family, name, hole), rows in groups(steps).items():
        if not family.startswith("tbad-") or any(Path(v).name != v or v in (".", "..") for v in (family, name)):
            raise ValueError("unrecognized local case")
        key = family, name
        path = audit_root/("verify-"+family[5:])/name
        if key not in cases:
            summary = (path/"summary.json").read_bytes()
            meta = json.loads(summary)
            sections = read(path/"sections.csv")
            if (meta["n"] != len(rows) or meta["cycles"] != 5 or not meta["stable"] or
                    not all(m["passed"] for cycle in meta["cycle_checks"] for m in cycle.values())):
                raise ValueError("unsettled 3D cycle")
            cases[key] = meta, sections, sha256(summary).hexdigest()
        meta, sections, fingerprint = cases[key]
        ledger, tear = summarize(rows), meta["tears"][hole]
        expected_area = 8. if name=="small_"+hole else 32.
        if len(rows) != meta["n"] or abs(tear["area_mm2"]-expected_area) > 1.e-10:
            raise ValueError("unmatched opening")
        record = dict(family=family, case=name, opening=hole, steps=len(rows), summary_sha256=fingerprint)
        discrepancies = []
        for side, tag in (("entry", "true_side"), ("exit", "false_side")):
            entries = [r for r in sections if int(r["section"]) == meta["registry"][hole][tag]]
            if (len(entries) != len(rows) or
                    any(abs(float(a["phase_s"])-float(b["phase_s"])) > 1.e-12 for a, b in zip(rows, entries))):
                raise ValueError("section clocks diverge")
            for row, section in zip(rows, entries):
                discrepancies.append(abs(1.e6*float(row[side+"_m3"])-
                                         float(row["dt_s"])*float(section["raw_Q_relative_mL_s"])))
            for k, field in (("net", "net"), ("forward", "positive"), ("reverse", "reverse")):
                discrepancies.append(abs(1.e6*ledger[f"{side}_{k}_m3"]-tear["raw_"+side][field+"_mL"]))
            corrected = tear["projected_"+side]
            record["raw_"+side+"_ml"] = tear["raw_"+side]["net_mL"]
            record["projected_"+side+"_ml"] = corrected["net_mL"]
            record["projected_"+side+"_gross_ml"] = corrected["positive_mL"]+corrected["reverse_mL"]
            check = math.fsum(float(a["dt_s"])*float(b["recovered_Q_relative_mL_s"]) for a, b in zip(rows, entries))
            if abs(check-corrected["net_mL"]) > 1.e-13:
                raise ValueError("inconsistent projection")
        record["uniform_entry_ml"] = tear["uniform_weight_entry"]["net_mL"]
        record["max_raw_difference_ml"] = max(discrepancies)
        if not record["max_raw_difference_ml"] < 1.e-13:
            raise ValueError("raw integration disagreement")
        result.append(record)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("steps", type=Path)
    parser.add_argument("audit_root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    write(args.output, project(read(args.steps), args.audit_root))
