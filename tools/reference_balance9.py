"""Two finer native spacings for the 68-beat jcjWK9 case, with frozen historical loads."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

from reference_jcj9 import dump, inputs, inspect, project, solve, spectra

LEVELS = {"half": .000375, "quarter": .0001875}


def run(exe, source, out):
    out.mkdir(parents=True)
    model = inputs(source, out, exe)
    for name, dx in LEVELS.items():
        dest = out/name
        dest.mkdir()
        # Only retain checked midpoint coefficients and the omitted RMS.
        with TemporaryDirectory(dir=out) as temp:
            folder = Path(temp)/name
            network = solve(exe, source, folder, model, dx)
            stats, values = inspect(folder, network, dest, False)
            spectra(dest, network, values)
            dump(dest/"metrics.csv", [dict(target_dx_m=dx, **stats)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--input", type=Path, default=project.parent/"EONCardio1D"/"input"/"jcjWK9")
    args = parser.parse_args()
    run(args.solver.resolve(), args.input, args.output)
