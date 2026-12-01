"""Bubbles at stronger disorder, Delta = 0.08 (runs/fss_D0.08, R0 = L/6, L = 512 ... 4096), with the estimators and
figure layouts of make_bubble_figures.py and make_bubble_arc_figure.py.

  fig17_bubble_strong_profiles   a = 1, L = 1024, seed 0: contour, h(theta), h(s)
  fig18_bubble_strong_scaling    a = 1: mean perimeter versus L, raw spectra of h(theta) and h(s) at L = 2048, 4096
  (a = 0, the control: statistics only)
  fig19_bubble_strong_arc_width_line, fig20_bubble_strong_arc_width_cubic
                                 a = 1, edge-like and screw-like arcs, with flat edge (runs/flat_D0.08_b90_A2) and
                                 screw (runs/flat_D0.08_b0_A2) walls at a = 1, L = 2048, Delta = 0.08
-> bubble_strong_statistics.json, bubble_strong_arc_width.json
"""
import json

import matplotlib.pyplot as plt
import numpy as np

import make_bubble_figures as mb
import make_bubble_arc_figure as ma

DELTA = 0.08
mb.DATA = mb.ROOT / "runs/fss_D0.08/contours.npz"
mb.SIZES = (512, 1024, 2048, 4096)
mb.GUIDE_RANGE, mb.GUIDE_LABEL_L = (440, 5000), 2800
mb.RNG = np.random.default_rng(20261201)
ma.RNG = np.random.default_rng(20261202)
ma.FLAT = mb.ROOT / "runs/flat_D0.08_b0_A2/walls.npz"
ma.EDGE = mb.ROOT / "runs/flat_D0.08_b90_A2/walls.npz"
ma.NAMES = dict(line=(None, "fig19_bubble_strong_arc_width_line"),
                cubic=(None, "fig20_bubble_strong_arc_width_cubic"))


def main():
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "font.family": "DejaVu Sans", "pdf.fonttype": 42})
    z = np.load(mb.DATA)
    main_contour = mb.bubbles(z)
    report = {}
    for a, names in ((1, ("fig17_bubble_strong_profiles", "fig18_bubble_strong_scaling")),
                     (0, (None, None))):
        groups, spectra, rep = mb.analyse(z, main_contour, a)
        example = next(r for r in groups[1024] if r["seed"] == 0)
        if names[0]:
            mb.profile_figure(example, names[0])
        if names[1]:
            mb.scaling_figure(rep, groups, names[1])
        rep["example"] = dict(L=1024, seed=0, P=example["P"], R=example["R"], multivalued_fraction=example["multi"])
        report[f"a={a}"] = rep
        print(a, rep["perimeter_fit"], flush=True)
    report["source"] = str(mb.DATA.relative_to(mb.ROOT))
    report["geometry"] = (f"bubble, Delta = {DELTA}, R0 = L/6; h(theta) from rays about the area centroid, "
                          "period 2 pi R, R = sqrt(A/pi)")
    (mb.OUT / "bubble_strong_statistics.json").write_text(json.dumps(report, indent=2) + "\n")

    arcs = dict(method=ma.__doc__.strip(), source=[str(p.relative_to(mb.ROOT)) for p in (mb.DATA, ma.FLAT, ma.EDGE)])
    for method in ma.METHODS:
        result, example = ma.bubbles(z, main_contour, 1, ma.SECTORS, method)
        flat = dict(edge=ma.flat_walls(ma.EDGE, 1, method), screw=ma.flat_walls(ma.FLAT, 1, method))
        ma.anisotropic_figure(result, flat, example, method)
        arcs[method] = {"a=1": {name: {str(L): ma.table(r) for L, r in result[name].items()} for name in ma.SECTORS}}
        for name in ma.SECTORS:
            arcs[method]["a=1"][name]["flat"] = ma.table(flat[name])
    (mb.OUT / "bubble_strong_arc_width.json").write_text(json.dumps(arcs, indent=1) + "\n")


if __name__ == "__main__":
    main()
