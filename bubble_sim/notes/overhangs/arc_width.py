"""Width of arcs of length ell about a smooth cubic (spline with no interior knot), for every flat-wall
case and size, with the method of ../interface_roughness/make_bubble_arc_figure.py.
Writes arc_width_statistics.json."""
import json
import sys
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent / "interface_roughness"))
import make_bubble_arc_figure as arc  # noqa: E402
from make_figures import decode  # noqa: E402
from measure import CASES, ROOT, SIZES  # noqa: E402


def flat_resampled(z, i, L):
    curve = decode(z, i)
    line = np.vstack((curve, curve[:1] + (L, 0)))
    line = line[np.r_[True, np.linalg.norm(np.diff(line, axis=0), axis=1) > 0]]
    return line, *arc.resample(line)


def main():
    rng = np.random.default_rng(20261129)
    report = {}
    for label, run, a, D in CASES:
        z = np.load(ROOT / "runs" / run / "walls.npz")
        key = f"{label} {D}"
        report[key] = {}
        for L in SIZES:
            ids = np.flatnonzero((z["L"] == L) & (z["aniso"] == a))
            if len(ids) == 0:
                continue
            rows = []
            for i in ids:
                _, points, ds = flat_resampled(z, i, L)
                rows.append(arc.widths(points, ds, np.array([float(L), 0.]), len(points)*ds, "cubic"))
            w2, X = map(np.array, zip(*rows))
            r = arc.ensemble(w2, X, rng.integers(len(rows), size=(2000, len(rows))))
            report[key][L] = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in r.items()}
            print(key, L, len(rows), flush=True)
    report["definition"] = ("arcs of length ell <= P/4 (start points ell/4 apart) of the uniformly resampled contour; "
                            "w^2 = mean square deviation from a parametric cubic in s (deviation along its normal, "
                            "X = its length); zeta = d ln w / d ln X with 95% bootstrap intervals over walls")
    (OUT / "arc_width_statistics.json").write_text(json.dumps(report, indent=1) + "\n")


if __name__ == "__main__":
    main()
