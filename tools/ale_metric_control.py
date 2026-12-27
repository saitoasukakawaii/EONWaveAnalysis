"""Prepare one scratch translation unit for the optional simplex-metric experiment.

The external solver source and build stay untouched. Link this object before
the ordinary static core. Use the default (non-AVX2) residual and tangent.
"""
import argparse
from hashlib import sha256
from pathlib import Path


source_hash = "20f9f14253baf837873f84cbc47cf050f13b5bd58cf9fd2857c02f31880020ad"
old = "for(int a=0;a<3;++a) K[i][j]+=G[a][i]*G[a][j];"
new = """for(int a=0;a<4;++a) K[i][j]+=G[a][i]*G[a][j];
            K[i][j]=std::cbrt(.25)*K[i][j];"""


def prepare(source,out):
    text = source.read_bytes()
    if sha256(text).hexdigest()!=source_hash or text.decode().count(old)!=1:
        raise ValueError("the optional control requires the documented external element version")
    body = text.decode().replace(old,new)
    body = body.replace("Use the first three reference coordinates (the fourth node is the origin).",
                        "Offline symmetric VMS control. Use all four barycentric gradients.")
    with out.open("x") as f:
        f.write("#if defined(EONSIM_VMS_PACK4) && EONSIM_VMS_PACK4\n"
                "#error The independent control needs the generic AD path\n#endif\n")
        f.write(body)
    print(sha256(out.read_bytes()).hexdigest(),out)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    prepare(args.source,args.output)
