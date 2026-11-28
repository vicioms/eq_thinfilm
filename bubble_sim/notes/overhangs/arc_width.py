"""Width of arcs of length ell about their mean line and about a smooth cubic (spline with no interior
knot), for every flat-wall case at Lx = 1024, with the method of
../interface_roughness/make_bubble_arc_figure.py. Writes arc_width_statistics.json."""
import json
import sys
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent / "interface_roughness"))
import make_bubble_arc_figure as arc  # noqa: E402
from make_figures import decode  # noqa: E402
from measure import CASES, ROOT  # noqa: E402

L = 1024


def main():
    rng = np.random.default_rng(20261129)
    report = {}
    for label, run, a, D in CASES:
        z = np.load(ROOT / "runs" / run / "walls.npz")
        ids = np.flatnonzero((z["L"] == L) & (z["aniso"] == a))
        walls = []
        for i in ids:
            curve = decode(z, i)
            line = np.vstack((curve, curve[:1] + (L, 0)))
            line = line[np.r_[True, np.linalg.norm(np.diff(line, axis=0), axis=1) > 0]]
            walls.append(arc.resample(line))
        draws = rng.integers(len(walls), size=(2000, len(walls)))
        key = f"{label} {D}"
        report[key] = {"n": len(walls)}
        for method in arc.METHODS:
            rows = [arc.widths(points, ds, np.array([float(L), 0.]), len(points)*ds, method)
                    for points, ds in walls]
            w2, X = map(np.array, zip(*rows))
            r = arc.ensemble(w2, X, draws)
            report[key][method] = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in r.items()}
        print(key, len(walls), flush=True)
    report["definition"] = ("arcs of length ell (start points ell/4 apart) of the uniformly resampled contour; "
                            "w^2 = mean square deviation from the reference (line: mean line along the chord, "
                            "X = chord length; cubic: parametric cubic in s, deviation along its normal, X = its "
                            "length); zeta = d ln w / d ln X with 95% bootstrap intervals over walls; Lx = 1024")
    (OUT / "arc_width_statistics.json").write_text(json.dumps(report, indent=1) + "\n")


if __name__ == "__main__":
    main()
