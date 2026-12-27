"""u_o / W of edge walls versus Lx at Delta = 0.03 and 0.04, from every a = 1 wall in runs/flat_D<Delta>_b90_A2/walls.npz.

u_o / W is the ratio of disorder averages of order_parameter.py, with 95% bootstrap intervals over walls.

  python uo_over_W_edge.py          # -> uo_over_W_edge.pdf/png
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

from order_parameter import MIN_WALLS, OUT, ROOT, SIZES, decode, wall

SERIES = (("0.03", "#24567d", "o", "white"), ("0.04", "#a64b26", "s", "#a64b26"))
TICKS = (0, .1, .2, .5, 1, 2, 5, 10)
NBOOT = 10000


def ratio(D, rng):
    """[(Lx, walls, u_o / W, lower, upper)] in percent."""
    z = np.load(ROOT / f"runs/flat_D{D}_b90_A2/walls.npz")
    out = []
    for L in SIZES:
        ids = np.flatnonzero((z["L"] == L) & (z["aniso"] == 1.0))
        if len(ids) < MIN_WALLS:
            continue
        rows = [wall(decode(z, i), L) for i in ids]
        uo2, W2 = (np.array([r[k] for r in rows]) for k in ("uo2", "W2"))
        draws = rng.integers(len(ids), size=(NBOOT, len(ids)))
        boot = np.sqrt(uo2[draws].mean(-1) / W2[draws].mean(-1))
        out.append((L, len(ids), *(100 * np.r_[np.sqrt(uo2.mean() / W2.mean()), np.quantile(boot, [.025, .975])])))
        print(f"Delta={D} Lx={L:4d} n={len(ids):3d}  u_o/W = {out[-1][2]:.3f}%  [{out[-1][3]:.3f}, {out[-1][4]:.3f}]")
    return out


def main():
    rng = np.random.default_rng(20261221)
    fig, ax = plt.subplots(figsize=(7.5, 5))
    fig.subplots_adjust(left=.15, right=.96, top=.885, bottom=.245)
    for D, color, marker, face in SERIES:
        L, _, v, lo, hi = np.array(ratio(D, rng)).T
        ax.errorbar(L, v, yerr=(v - lo, hi - v), ls="none", marker=marker, ms=8, color=color, mfc=face, mew=1.8,
                    lw=1.5, capsize=4, capthick=1.5, label=rf"$\Delta={D}$", zorder=3, clip_on=False)
    ax.set_xscale("log", base=2)
    ax.set_yscale("symlog", linthresh=.1, linscale=.7)
    ax.set(xlim=(200, 5400), ylim=(-.014, 16), xlabel="$L_x$", ylabel=r"$u_o/W$ (%)")
    ax.xaxis.set_major_locator(FixedLocator(SIZES))
    ax.yaxis.set_major_locator(FixedLocator(TICKS))
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_formatter(FuncFormatter(lambda t, _: f"{t:g}"))
        axis.set_minor_locator(NullLocator())
    ax.tick_params(labelsize=12)
    ax.xaxis.label.set_size(12)
    ax.yaxis.label.set_size(12)
    ax.grid(axis="y", color="#dcdcdc", lw=.8)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("Edge walls", loc="left", fontsize=15)
    # above the axes: inside, it would cover the lower error bar at Delta = 0.03, Lx = 4096
    ax.legend(loc="lower right", bbox_to_anchor=(1, 1), ncol=2, frameon=False, fontsize=11)
    fig.text(.15, .09, "95% bootstrap intervals. Vertical scale is linear up to 0.1%, then logarithmic.",
             fontsize=9.5, color="#4d4d4d")
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"uo_over_W_edge.{ext}", dpi=200)


if __name__ == "__main__":
    main()
