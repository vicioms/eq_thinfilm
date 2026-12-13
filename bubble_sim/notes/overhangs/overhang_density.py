"""Number and size of overhangs of edge walls (b90, a = 1) versus Delta and Lx, from the saved contours (walls.npz).

An overhang is a maximal run of adjacent multivalued columns x = j + 1/2 (periodic in x); its size is the number of
columns in the run. Per wall: rho = (number of overhangs) / Lx, the multivalued fraction and the overhang sizes;
the size-weighted mean size s_w = sum s^2 / sum s over all overhangs (the size of the overhang that a multivalued
column belongs to); bootstrap 95% intervals over walls.
  fig10_overhang_density: (a) rho versus Delta for every Lx, with the fit ln rho = b - c / Delta at Lx = 1024;
                          (b) rho versus Lx and (c) size-weighted mean size s_w versus Lx, for every Delta
-> overhang_density.json
"""
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from measure import crossings
from make_overhang_figures import SIZE_COLORS, DELTA_MARKERS, delta_colors

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "notes/interface_roughness"))
from make_figures import decode  # noqa: E402

DELTAS = ("0.02", "0.025", "0.03", "0.035", "0.04", "0.045", "0.05", "0.06", "0.07", "0.08")
SIZES = (256, 512, 1024, 2048, 4096)
SIZE_MARKERS = ("o", "s", "^", "D", "v")   # as in the roughness note, L = 256 ... 4096
MIN_WALLS = 8
FIT_L = 1024
MARKERS = dict(DELTA_MARKERS, **{"0.025": "8", "0.03": "d", "0.035": "P", "0.045": "X"})


def overhangs(curve, L):
    """Multivalued fraction and sizes (columns) of the runs of multivalued columns."""
    *_, n = crossings(curve, L)
    m = n > 1
    if not m.any():
        return 0., []
    if m.all():
        return 1., [L]
    r = np.roll(m, -int(np.argmin(m))).astype(int)   # start on a single-valued column
    d = np.diff(np.r_[0, r, 0])
    return float(m.mean()), (np.flatnonzero(d == -1) - np.flatnonzero(d == 1)).tolist()


def measure(rng):
    out = {}
    for D in DELTAS:
        z = np.load(ROOT / f"runs/flat_D{D}_b90_A2/walls.npz")
        for L in SIZES:
            ids = np.flatnonzero((z["L"] == L) & (z["aniso"] == 1.0))
            if len(ids) < MIN_WALLS:
                continue
            rows = [overhangs(decode(z, i), L) for i in ids]
            mf = np.array([r[0] for r in rows])
            rho = np.array([len(r[1]) for r in rows]) / L
            sizes = np.concatenate([r[1] for r in rows]) if any(r[1] for r in rows) else np.zeros(0)
            boot = rng.integers(len(ids), size=(4000, len(ids)))
            s1 = np.array([sum(r[1]) for r in rows], float)
            s2 = np.array([sum(v * v for v in r[1]) for r in rows], float)
            sw = s2.sum() / s1.sum() if s1.sum() else 0.
            sw_b = s2[boot].sum(axis=1) / np.maximum(s1[boot].sum(axis=1), 1)
            size_ci = [0., 0.]
            if len(sizes) > 1:
                sb = sizes[rng.integers(len(sizes), size=(4000, len(sizes)))].mean(axis=1)
                size_ci = np.quantile(sb, [.025, .975]).tolist()
            out.setdefault(D, {})[L] = dict(
                walls=len(ids), overhangs=int(len(sizes)), walls_with_overhang=float(np.mean(rho > 0)),
                rho=float(rho.mean()), rho_ci95=np.quantile(rho[boot].mean(axis=1), [.025, .975]).tolist(),
                multivalued_fraction=float(mf.mean()), mean_size=float(sizes.mean()) if len(sizes) else 0.,
                mean_size_ci95=size_ci, weighted_size=float(sw),
                weighted_size_ci95=np.quantile(sw_b, [.025, .975]).tolist() if sw else [0., 0.],
                max_size=int(sizes.max()) if len(sizes) else 0)
            o = out[D][L]
            print(f"Delta={D:5s} Lx={L:4d} walls={len(ids):3d} overhangs={o['overhangs']:4d} rho={o['rho']:.2e} "
                  f"mean size={o['mean_size']:.1f} s_w={o['weighted_size']:.1f} max={o['max_size']}", flush=True)
    return out


def fits(data):
    """ln rho = b - c / Delta, ln rho = b - c / Delta^2 and ln rho = b + c ln Delta over the Delta with overhangs at
    Lx = FIT_L (least squares, unweighted), with the predicted rho and expected count at Delta = 0.02."""
    Ds = [D for D in data if FIT_L in data[D] and data[D][FIT_L]["overhangs"] > 0 and float(D) >= 0.025]
    x = np.array([float(D) for D in Ds])
    y = np.log([data[D][FIT_L]["rho"] for D in Ds])
    cols = sum(data["0.02"][L]["walls"] * L for L in (512, 1024) if L in data["0.02"])
    seen = sum(data["0.02"][L]["overhangs"] for L in (512, 1024) if L in data["0.02"])
    out = dict(deltas=Ds, delta_002=dict(columns=int(cols), overhangs=int(seen)))
    for name, f, at in (("inverse", lambda v: 1 / v, 1 / .02), ("inverse_square", lambda v: v**-2., .02**-2.),
                        ("power", np.log, np.log(.02))):
        p, res, *_ = np.polyfit(f(x), y, 1, full=True)
        pred = float(np.exp(np.polyval(p, at)))
        out[name] = dict(slope=float(p[0]), intercept=float(p[1]), rms=float(np.sqrt(res[0] / len(x))),
                         rho_002=pred, expected_count_002=pred * cols)
    return out


def figure(data, fit):
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.8), layout="constrained")
    ax = axes[0]
    for L, c, m in zip(SIZES, SIZE_COLORS, SIZE_MARKERS):
        Ds = [D for D in DELTAS if L in data.get(D, {}) and data[D][L]["overhangs"] > 0]
        x = np.array([float(D) for D in Ds])
        y = np.array([data[D][L]["rho"] for D in Ds])
        ci = np.array([data[D][L]["rho_ci95"] for D in Ds]).T
        lo = np.where(ci[0] > 0, ci[0], y / 3)
        ax.errorbar(x, y, yerr=[y - lo, ci[1] - y], ls="none", marker=m, color=c, ms=5, capsize=2,
                    label=rf"$L_x={L}$")
    xx = np.linspace(.019, .085, 200)
    f = fit["inverse"]
    ax.plot(xx, np.exp(f["intercept"] + f["slope"] / xx), ":", color="black", lw=1.3)
    ax.set_yscale("log")
    ax.set_xlabel(r"$\Delta$")
    ax.set_ylabel(r"overhangs per column $\rho$")
    ax.legend(frameon=False, fontsize=9, title="Edge walls", title_fontsize=10, alignment="left")
    ax.set_title("(a)", loc="left")

    colors = delta_colors([D for D in DELTAS if D != "0.02"])
    for k, (key, label) in enumerate((("rho", r"overhangs per column $\rho$"),
                                      ("weighted_size", r"size-weighted overhang size $s_w$")), start=1):
        ax = axes[k]
        for D in DELTAS:
            if D == "0.02":
                continue
            Ls = [L for L in SIZES if L in data[D] and data[D][L]["overhangs"] > 0]
            y = np.array([data[D][L][key] for L in Ls])
            ci = np.array([data[D][L][key + "_ci95"] for L in Ls]).T
            ax.errorbar(Ls, y, yerr=[np.clip(y - ci[0], 0, None), np.clip(ci[1] - y, 0, None)], marker=MARKERS[D],
                        color=colors[D], ms=5, capsize=2, lw=1, label=rf"$\Delta={float(D):g}$")
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        ax.set_xticks(SIZES, labels=[str(L) for L in SIZES])
        ax.set_xlabel(r"$L_x$")
        ax.set_ylabel(label)
        ax.set_title(f"({'abc'[k]})", loc="left")
    axes[2].set_ylim(top=axes[2].get_ylim()[1] * 12)   # room for the legend above the data
    axes[2].legend(frameon=False, fontsize=8, ncol=2, loc="upper left")
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"fig10_overhang_density.{ext}", dpi=200)


def main():
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "font.family": "DejaVu Sans", "pdf.fonttype": 42})
    data = measure(np.random.default_rng(20261212))
    fit = fits(data)
    print(json.dumps(fit, indent=1))
    (OUT / "overhang_density.json").write_text(json.dumps(dict(
        data={D: {str(L): v for L, v in r.items()} for D, r in data.items()}, fit=fit,
        definition=__doc__.strip()), indent=1) + "\n")
    figure(data, fit)


if __name__ == "__main__":
    main()
