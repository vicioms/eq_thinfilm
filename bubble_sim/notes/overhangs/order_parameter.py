"""Is there a critical disorder Delta_c for overhangs? Finite-size scan of overhang order parameters.

For every flat-wall series runs/flat_D<Delta>_b<angle>_A2 with a walls.npz, and every Lx, per wall:
  l_max / Lx   x-extent of the largest overhang (longest run of columns crossed more than once,
               periodic in x) over Lx: -> 0 if overhangs stay finite, -> a constant if they span the box;
  u_o / W      KFR Eq. 11 over the width (ratio of disorder averages, as in measure.py);
  P / Lx       arc length over Lx: -> constant for a self-affine wall, ~ Lx^(D_f - 1) for a fractal one;
  multivalued fraction of the columns, and the deepest fold (largest spread of crossing heights in one column);
  P split into the arc near single-valued columns (per column, minus 1: the slope term of a self-affine wall) and
  the arc near multivalued columns (over Lx: the overhang term); a segment belongs to the column x = j + 1/2
  nearest its midpoint.
Orientations: edge (b90, a = 1), 45 deg (b45, a = 1), screw (b0, a = 1), isotropic (b0, a = 0).

A sharp transition shows up as curves O(Delta) for different Lx crossing at one Delta_c (falling with Lx below,
rising above) and as a collapse in (Delta - Delta_c) Lx^(1/nu); a crossover gives curves that only shift with Lx.
The crossing is estimated for each pair of consecutive sizes from the sign change of O(Lx2) - O(Lx1), linear
in ln Delta. The collapse (Houdayer-Hartmann quality, grid search) is attempted only when at least three sizes
have at least three Delta each. Size trend per Delta, pooling every size: least-squares exponents s of
<P>/Lx - 1 ~ Lx^s and <l_max>/Lx ~ Lx^s over Lx >= 512 (at least three sizes), with bootstrap intervals;
s = 0 for overhangs that stay bounded.

  python order_parameter.py          # -> order_parameter_statistics.json, delta_c_<orientation>.pdf/png
"""
import json
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter, ScalarFormatter
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "notes/interface_roughness"))
sys.path.insert(0, str(OUT))
from make_figures import decode  # noqa: E402
from measure import crossings, wall  # noqa: E402

ORIENTATIONS = (("edge", "Edge walls", 90, 1.0), ("45", r"$45^\circ$ walls", 45, 1.0),
                ("screw", "Screw walls", 0, 1.0), ("isotropic", "Isotropic walls", 0, 0.0))
SIZES = (256, 512, 1024, 2048, 4096)
SIZE_COLORS = ("#37658b", "#23947d", "#d4932b", "#ac4263", "#6b4f9e")   # as in the roughness note
SIZE_MARKERS = ("o", "s", "^", "D", "v")
NBOOT = 1000
MIN_WALLS = 8      # sizes with fewer finished walls (runs in progress) are left out
TICKS = (0.02, 0.04, 0.06, 0.08, 0.12, 0.16)
TREND_SIZES = (512, 1024, 2048, 4096)


def overhang_extent(curve, L):
    """Per wall: largest overhang along x (columns), deepest fold (height), arc length near single- and multivalued
    columns, plus u_o^2, W^2, P, multivalued fraction."""
    line, col, y, n = crossings(curve, L)
    multi = n > 1
    if multi.all():
        l_max = L
    elif not multi.any():
        l_max = 0
    else:
        m = np.roll(multi, -int(np.flatnonzero(~multi)[0])).astype(np.int8)   # start on a single-valued column
        edges = np.flatnonzero(np.diff(np.r_[0, m, 0]))
        l_max = int(np.max(edges[1::2] - edges[::2]))
    top, bottom = np.full(L, -np.inf), np.full(L, np.inf)
    np.maximum.at(top, col, y)
    np.minimum.at(bottom, col, y)
    seg = np.linalg.norm(np.diff(line, axis=0), axis=1)
    near = multi[np.mod(np.floor((line[:-1, 0] + line[1:, 0]) / 2).astype(np.int64), L)]
    r = wall(curve, L)
    return dict(l_max=l_max, depth=float(np.max(top - bottom)), uo2=r["uo2"], W2=r["W2"], P=r["P"], multi=r["multi"],
                P_single=float(seg[~near].sum() / max(np.sum(~multi), 1)), P_multi=float(seg[near].sum()))


def summarize(rows, L, rng):
    """Disorder averages with bootstrap 95% intervals (ratios of averages resampled jointly)."""
    v = {k: np.array([r[k] for r in rows], float) for k in rows[0]}
    draws = rng.integers(len(rows), size=(NBOOT, len(rows)))
    obs = {"l_max_over_L": lambda i: v["l_max"][i].mean(-1) / L,
           "uo_over_W": lambda i: np.sqrt(v["uo2"][i].mean(-1) / v["W2"][i].mean(-1)),
           "P_over_L": lambda i: v["P"][i].mean(-1) / L,
           "multivalued_fraction": lambda i: v["multi"][i].mean(-1),
           "depth_over_W": lambda i: v["depth"][i].mean(-1) / np.sqrt(v["W2"][i].mean(-1)),
           "single_valued_arc_minus_1": lambda i: v["P_single"][i].mean(-1) - 1,
           "overhang_arc_over_L": lambda i: v["P_multi"][i].mean(-1) / L}
    every = np.arange(len(rows))
    out = {k: dict(value=float(f(every)), ci95=np.quantile(f(draws), [.025, .975]).tolist()) for k, f in obs.items()}
    out["n"] = len(rows)
    out["l_max_over_L"]["std"] = float(np.std(v["l_max"] / L))   # sample-to-sample spread: peaks at Delta_c
    out["spanning_fraction"] = float(np.mean(v["l_max"] >= L / 4))
    return out


def size_trend(rows_by_L, rng):
    """Exponents s of <P>/L - 1, <l_max>/L and the two parts of the arc ~ L^s over TREND_SIZES, bootstrap 95%
    intervals."""
    sizes = [L for L in TREND_SIZES if L in rows_by_L]
    if len(sizes) < 3:
        return None
    x = np.log(sizes) - np.log(sizes).mean()
    out = {}
    for name, f in (("excess_P_over_L", lambda r, L: r["P"] / L - 1), ("l_max_over_L", lambda r, L: r["l_max"] / L),
                    ("single_valued_arc_minus_1", lambda r, L: r["P_single"] - 1),
                    ("overhang_arc_over_L", lambda r, L: r["P_multi"] / L)):
        v = [np.array([f(r, L) for r in rows_by_L[L]]) for L in sizes]
        boot = np.array([u[rng.integers(len(u), size=(NBOOT, len(u)))].mean(-1) for u in v])
        slope = lambda m: np.log(np.maximum(m, 1e-12)).T @ x / (x @ x)
        out[name] = dict(s=float(slope(np.array([u.mean() for u in v]))),
                         ci95=np.quantile(slope(boot), [.025, .975]).tolist())
    out["sizes"] = sizes
    return out


def series():
    """{orientation: {Delta: {L: summary}}} from every flat_D*_b*_A2 folder with walls.npz, and the size trends
    {orientation: {Delta: trend}}."""
    rng = np.random.default_rng(20261128)
    data = {key: {} for key, *_ in ORIENTATIONS}
    trend = {key: {} for key, *_ in ORIENTATIONS}
    trend_rng = np.random.default_rng(20261130)   # separate stream: the summaries do not change
    for d in sorted((ROOT / "runs").glob("flat_D*_b*_A2")):
        m = re.fullmatch(r"flat_D([0-9.]+)_b(\d+)_A2", d.name)
        if m is None or not (d / "walls.npz").exists():
            continue
        D, angle = m.group(1), int(m.group(2))
        z = np.load(d / "walls.npz")
        for key, _, ang, a in ORIENTATIONS:
            if ang != angle:
                continue
            rows_by_L = {}
            for L in SIZES:
                ids = np.flatnonzero((z["L"] == L) & (z["aniso"] == a))
                if len(ids) < MIN_WALLS:
                    continue
                rows = rows_by_L[L] = [overhang_extent(decode(z, i), L) for i in ids]
                data[key].setdefault(D, {})[L] = summarize(rows, L, rng)
                s = data[key][D][L]
                print(f"{key:9s} D={D:5s} L={L:5d} n={len(ids):3d}  l_max/L={s['l_max_over_L']['value']:.3f}  "
                      f"uo/W={s['uo_over_W']['value']:.3f}  P/L={s['P_over_L']['value']:.3f}", flush=True)
            t = size_trend(rows_by_L, trend_rng)
            if t is not None:
                trend[key][D] = t
                print(f"{key:9s} D={D:5s} trend over Lx = {t['sizes'][0]}-{t['sizes'][-1]}: "
                      + "  ".join(f"{k} ~ Lx^{t[k]['s']:+.3f} [{t[k]['ci95'][0]:+.3f}, {t[k]['ci95'][1]:+.3f}]"
                                  for k in ("excess_P_over_L", "l_max_over_L", "single_valued_arc_minus_1",
                                            "overhang_arc_over_L")), flush=True)
    return data, trend


def curves(block, name):
    """{L: (Delta array, value, lower, upper)} sorted in Delta."""
    out = {}
    for L in SIZES:
        pts = sorted((float(D), s[name]["value"], *s[name]["ci95"]) for D, by_L in block.items()
                     for LL, s in by_L.items() if int(LL) == L)
        if pts:
            out[L] = tuple(np.array(c) for c in zip(*pts))
    return out


def crossings_in_delta(c):
    """Bracket [Delta_k, Delta_k+1] where d = O(L2) - O(L1) goes from not significantly positive (d <= sigma)
    to significantly positive (d > 2 sigma), sigma from the two bootstrap intervals; Delta_c interpolates
    d = 0 linearly in ln Delta (clipped to the bracket)."""
    found = []
    sizes = sorted(c)
    for L1, L2 in zip(sizes, sizes[1:]):
        common = np.intersect1d(c[L1][0], c[L2][0])
        if len(common) < 2:
            continue
        pick = [(c[L][0] == D).argmax() for L in (L1, L2) for D in common]
        i1, i2 = np.array(pick[:len(common)]), np.array(pick[len(common):])
        diff = c[L2][1][i2] - c[L1][1][i1]
        sigma = np.hypot((c[L1][3] - c[L1][2])[i1], (c[L2][3] - c[L2][2])[i2]) / 3.92
        for k in np.flatnonzero((diff[:-1] <= sigma[:-1]) & (diff[1:] > 2 * sigma[1:])):
            x0, x1 = np.log(common[k]), np.log(common[k + 1])
            x = x0 - diff[k] * (x1 - x0) / (diff[k + 1] - diff[k]) if diff[k] < 0 else x0
            found.append(dict(L1=L1, L2=L2, bracket=[float(common[k]), float(common[k + 1])],
                              Delta_c=float(np.exp(np.clip(x, x0, x1)))))
    return found


def collapse(c):
    """Grid search of (Delta_c, 1/nu) minimizing the Houdayer-Hartmann quality of O vs (Delta - Delta_c) L^(1/nu)."""
    sizes = [L for L in sorted(c) if len(c[L][0]) >= 3]
    if len(sizes) < 3:
        return None
    lo = min(c[L][0].min() for L in sizes)
    hi = max(c[L][0].max() for L in sizes)
    best = (np.inf, None, None)
    for Dc in np.linspace(lo, hi, 121):
        for inv_nu in np.linspace(.2, 3., 57):
            x = {L: (c[L][0] - Dc) * L**inv_nu for L in sizes}
            err = {L: np.maximum((c[L][3] - c[L][2]) / 3.92, 1e-3) for L in sizes}
            S, count = 0., 0
            for L in sizes:
                for xi, yi, ei in zip(x[L], c[L][1], err[L]):
                    vals, errs = [], []
                    for M in sizes:
                        if M == L or not (x[M][0] <= xi <= x[M][-1]):
                            continue
                        j = min(max(np.searchsorted(x[M], xi), 1), len(x[M]) - 1)
                        t = (xi - x[M][j - 1]) / (x[M][j] - x[M][j - 1])
                        vals.append(c[M][1][j - 1] + t * (c[M][1][j] - c[M][1][j - 1]))
                        errs.append(err[M][j - 1] + t * (err[M][j] - err[M][j - 1]))
                    if vals:
                        S += (yi - np.mean(vals))**2 / (ei**2 + np.mean(np.square(errs)))
                        count += 1
            if count >= 4 and S / count < best[0]:
                best = (S / count, Dc, inv_nu)
    return None if best[1] is None else dict(quality=float(best[0]), Delta_c=float(best[1]), inv_nu=float(best[2]))


PANELS = (("l_max_over_L", r"largest overhang $\ell_{\max}/L_x$", "linear"),
          ("uo_over_W", r"$u_o/W$", "linear"),
          ("P_over_L", r"arc length $P/L_x$", "log"))


def figure(block, title, name):
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.8))
    for ax, (obs, ylabel, yscale), letter in zip(axes, PANELS, "abc"):
        c = curves(block, obs)
        for L, (D, v, lo, hi) in c.items():
            k = SIZES.index(L)
            ax.errorbar(D, v, yerr=[v - lo, hi - v], color=SIZE_COLORS[k], marker=SIZE_MARKERS[k], ms=5, lw=1.2,
                        capsize=2, label=rf"$L_x={L}$")
        ax.set_xscale("log")
        ax.set_yscale(yscale)
        deltas = [D for D in TICKS if min(map(float, block)) <= D <= max(map(float, block))]
        ax.set_xticks(deltas, [f"{D:g}" for D in deltas])
        ax.xaxis.set_minor_formatter(NullFormatter())
        if yscale == "log":
            ax.yaxis.set_major_formatter(ScalarFormatter())
            ax.yaxis.set_minor_formatter(ScalarFormatter())
        ax.set_xlabel(r"$\Delta$")
        ax.set_ylabel(ylabel)
        ax.set_title(f"({letter})", loc="left")
    axes[0].legend(frameon=False, fontsize=8, title=title, title_fontsize=9, alignment="left")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=200)
    plt.close(fig)


def main():
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "font.family": "DejaVu Sans", "pdf.fonttype": 42})
    data, trend = series()
    result = dict(definition=__doc__.split("\n\n")[1], series=data, trend=trend, crossings={}, collapse={})
    for key, title, *_ in ORIENTATIONS:
        if not data[key]:
            continue
        found = {obs: crossings_in_delta(curves(data[key], obs)) for obs, *_ in PANELS}
        result["crossings"][key] = found
        result["collapse"][key] = {obs: collapse(curves(data[key], obs)) for obs, *_ in PANELS}
        for obs, f in found.items():
            if f:
                print(key, obs, "crossings:", ", ".join(f"{x['L1']}/{x['L2']}: {x['Delta_c']:.3f}" for x in f))
        figure(data[key], title, f"delta_c_{key}")
    (OUT / "order_parameter_statistics.json").write_text(json.dumps(result, indent=1) + "\n")


if __name__ == "__main__":
    main()
