"""Extract a small PWDB v0.2.0 PDDL test set, preserving pressure tokens."""
import argparse
import csv
from pathlib import Path
from zipfile import ZipFile

from audit_pwdb import verify_inputs
from pwdb_cohort import read_table, SITES

# First ID of each age group at every site, plus boundary cases for label
# alignment, missing landmarks, derivative fallbacks and ordering.
EXTRA = {"Carotid": [455], "AorticRoot": [144], "AntTibial": [11, 17], "SupTemporal": [80, 113]}
DIAGNOSTICS = [("Radial",10),("Digital",11),("AbdAorta",2389),("Brachial",913),
               ("SupTemporal",118),("AntTibial",22)]
LABELS = ["PP", "AP", "AI", "Pms_T", "Psys_T", "P1in_T", "P1in_V", "P1pk_T", "P1pk_V",
          "P2in_T", "P2pk_T", "P2pk_V"]


def fixture(source, dest, precise=False):
    verify_inputs(source)
    refs = read_table(source/"pwdb_pw_indices.csv")
    ids = [min(i for i,r in refs.items() if int(r["Age"])==a) for a in range(25,76,10)]
    selection = [(site,i) for site in SITES for i in [*ids,*EXTRA.get(site,[])]]+DIAGNOSTICS
    records = {}
    with ZipFile(source/"PWs_csv.zip") as z:
        for site in SITES:
            member, = (k for k in z.namelist() if Path(k).name==f"PWs_{site}_P.csv")
            lines = z.read(member).decode("utf-8-sig").splitlines()[1:]
            raw = {int(line.split(",",1)[0]):line for line in lines}
            for name,subject in selection:
                if name!=site:
                    continue
                values = [s.strip() for s in raw[subject].split(",")[1:]]
                while values[-1] in ("","NaN","nan"):
                    values.pop()
                records[site,subject] = values
    samples,cases = [],[]
    for sid,(site,subject) in enumerate(selection,1):
        ref,values = refs[subject],records[site,subject]
        samples.append([sid, *values])
        cases.append([sid,site,subject,ref["Age"],len(values),*(ref[site+"_"+k] for k in LABELS)])
    dest.mkdir(parents=True)
    with (dest/"cases.csv").open("w",newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(["id","site","subject","age","n",*LABELS])
        writer.writerows(cases)
    width = max(map(len,samples))
    with (dest/"PWs_fixture_P.csv").open("w",newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(["Subject Number",*(f"pt{j}" for j in range(1,width))])
        for row in samples:
            writer.writerow(row+["NaN"]*(width-len(row)))
    if precise:
        from pwdb_mat import load_pressure,verify_mat,write_pressure
        mat = source/"PWs_mat.zip"
        verify_mat(mat)
        full = {}
        with ZipFile(mat) as z:
            for site in SITES:
                p = load_pressure(z,site)
                for name,subject in selection:
                    if name==site:
                        full[name,subject] = p[subject-1]
        with (dest/"PWs_precise_P.csv").open("w",newline="") as f:
            write_pressure([full[key] for key in selection],f)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--mat",action="store_true",help="include full precision from PWs_mat.zip")
    args = parser.parse_args()
    fixture(args.directory,args.output,args.mat)
