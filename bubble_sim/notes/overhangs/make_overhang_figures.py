"""Figures of the overhang note: quenched force with pinned contours (Lx = 512, seed 0) and arc-length spectra at Lx = 1024."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D
from matplotlib.ticker import NullFormatter
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "notes/interface_roughness"))
import bubble_depinning as bd  # noqa: E402
from make_figures import decode  # noqa: E402

PANELS = [("Isotropic", "flat_D0.04_b0_A2", 0.0, 0.0),
          ("Edge", "flat_D0.04_b90_A2", 1.0, 90.0),
          (r"$45^\circ$", "flat_D0.04_b45_A2", 1.0, 45.0),
          ("Screw", "flat_D0.04_b0_A2", 1.0, 0.0)]
COLORS = {"Isotropic": "#275c83", "Edge": "#ac2f3a", "Screw": "#2f7d4f", "45deg": "#6b4f9e"}
MARKERS = {"0.02": "o", "0.04": "s", "0.08": "^", "0.16": "D"}
PANEL_ORDER = (("Isotropic", "Isotropic"), ("Edge", "Edge"), ("Screw", "Screw"), ("45deg", r"$45^\circ$"))


def force_figure():
    L, seed, margin = 512, 0, 30
    data = []
    for title, run, a, beta in PANELS:
        p = bd.Params(L=L, noise="dislocation", coupling="field", Delta=0.04, w=3.0, burgers_angle=beta,
                      aniso=a, geometry="flat", aspect=2.0, seed=seed)
        _, g, _, _ = bd.make_disorder(p, np.random.default_rng(seed))
        g[:2, :] -= 1.0
        z = np.load(ROOT / "runs" / run / "walls.npz")
        i = np.flatnonzero((z["L"] == L) & (z["aniso"] == a) & (z["seed"] == seed))[0]
        curve = decode(z, i)
        line = np.vstack((curve, curve[:1] + (L, 0)))
        y0, y1 = int(line[:, 1].min()) - margin, int(line[:, 1].max()) + margin
        data.append((title, g, line, y0, y1))
    left = [d[4] - d[3] for d in data[:3]]
    fig = plt.figure(figsize=(9.5, 5.2), layout="constrained")
    grid = fig.add_gridspec(1, 2)
    axes = list(grid[0].subgridspec(3, 1, height_ratios=left).subplots()) + [fig.add_subplot(grid[1])]
    for ax, (title, g, line, y0, y1), tag in zip(axes, data, "abcd"):
        image = ax.imshow(g, origin="lower", cmap="PuOr_r", vmin=-.1, vmax=.1, interpolation="nearest", alpha=.5,
                          extent=(-.5, L - .5, -.5, g.shape[0] - .5))
        ax.plot(line[:, 0], line[:, 1], c="black", lw=1.6,
                path_effects=[pe.Stroke(linewidth=3.6, foreground="white"), pe.Normal()])
        ax.set(xlim=(0, L), ylim=(y0, y1), title=f"({tag}) {title}")
        ax.set_xticks([0, 128, 256, 384, 512])
        ax.tick_params(labelsize=8)
        ax.title.set_fontsize(10)
    for ax in axes[:2]:
        ax.set_xticklabels([])
    for ax in (axes[2], axes[3]):
        ax.set_xlabel(r"$x$")
    for ax in axes:
        ax.set_ylabel(r"$y$")
    bar = fig.colorbar(image, ax=axes[3], shrink=.6, ticks=[-.1, 0, .1])
    bar.ax.set_title(r"$\eta_a$", fontsize=10)
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"fig1_force.{ext}", dpi=200)
    plt.close(fig)


GUIDES = {"qEW": 1.25, "qKPZ": .633}
RANGES = ((2, 11), (12, 45))   # large and small scales at Lx = 1024


def guide_segments(n, S):
    """For each range, the guide (qEW or qKPZ) closer to the fitted slope; equal neighbours are merged."""
    picks = []
    for a, b in RANGES:
        take = (n >= a) & (n <= b)
        zeta = (-np.polyfit(np.log(n[take]), np.log(S[take]), 1)[0] - 1) / 2
        name = min(GUIDES, key=lambda g: abs(GUIDES[g] - zeta))
        if picks and picks[-1][0] == name:
            picks[-1] = (name, picks[-1][1], b)
        else:
            picks.append((name, a, b))
    return picks


def spectra_figure(stats):
    n = np.array(stats["spectra_L1024"]["n"])
    keep = n <= 45
    n = n[keep]
    S = {k: np.array(v)[keep] for k, v in stats["spectra_L1024"]["S"].items()}
    fig, axes = plt.subplots(2, 2, figsize=(9.5, 6.6), layout="constrained", sharex=True)
    for ax, (label, title), tag in zip(axes.flat, PANEL_ORDER, "abcd"):
        keys = [k for k in S if k.split()[0] == label]
        handles = []
        for k in keys:
            D = k.split()[1]
            c = COLORS[label]
            ax.loglog(n, S[k], ls="none", marker=MARKERS[D], ms=4.5, color=c,
                      mfc="none" if D == "0.02" else c, mew=.9)
            handles.append(Line2D([], [], ls="none", marker=MARKERS[D], color=c,
                                  mfc="none" if D == "0.02" else c, label=fr"$\Delta={float(D):g}$"))
            # guides fitted in amplitude to each range: below the smallest Delta, above the largest one
            if k not in (keys[0], keys[-1]):
                continue
            factor = .4 if k == keys[0] else 2.5
            for name, a, b in guide_segments(n, S[k]):
                take = (n >= a) & (n <= b)
                slope = 1 + 2*GUIDES[name]
                amp = factor*np.exp(np.mean(np.log(S[k][take]) + slope*np.log(n[take])))
                nn = np.geomspace(a, b, 20)
                ax.plot(nn, amp*nn**-slope, "--", c="black", lw=.9)
                middle = np.sqrt(a*b)
                ax.text(middle, amp*middle**-slope*(1.8 if factor > 1 else .55), name, fontsize=7,
                        ha="center", va="bottom" if factor > 1 else "top")
        ax.legend(handles=handles, frameon=False, fontsize=8, loc="lower left")
        ax.set(title=f"({tag}) {title}")
        ax.set_xticks([2, 4, 8, 16, 32], labels=["2", "4", "8", "16", "32"])
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.title.set_fontsize(10)
    for ax in axes[1]:
        ax.set_xlabel(r"Fourier mode $n$")
    for ax in axes[:, 0]:
        ax.set_ylabel(r"$S_h(n)$")
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"fig2_spectra.{ext}", dpi=200)
    plt.close(fig)


def local_figure(stats):
    local = stats["local_zeta_L1024"]
    fig, axes = plt.subplots(2, 2, figsize=(9.5, 6.2), layout="constrained", sharex=True, sharey=True)
    for ax, (label, title), tag in zip(axes.flat, PANEL_ORDER, "abcd"):
        keys = [k for k in local if k.split()[0] == label]
        for j, k in enumerate(keys):
            D = k.split()[1]
            c = COLORS[label]
            x = np.array(local[k]["n"])*1.03**(j - (len(keys) - 1)/2)
            z = np.array(local[k]["zeta"])
            ci = np.array(local[k]["ci95"])
            ax.errorbar(x, z, yerr=np.abs(np.stack((z - ci[:, 0], ci[:, 1] - z))), ls="-", lw=.6,
                        marker=MARKERS[D], ms=4, color=c, mfc="none" if D == "0.02" else c, mew=.9,
                        elinewidth=.6, capsize=0, label=fr"$\Delta={float(D):g}$")
        for name, ls in (("qEW", "--"), ("qKPZ", "-.")):
            ax.axhline(GUIDES[name], ls=ls, c="black", lw=.9)
            ax.text(1.01, GUIDES[name], name, fontsize=8, ha="left", va="center",
                    transform=ax.get_yaxis_transform())
        ax.set(xscale="log", xlim=(2.4, 110), ylim=(0, 2.6), title=f"({tag}) {title}")
        ax.set_xticks([2, 4, 8, 16, 32, 64], labels=["2", "4", "8", "16", "32", "64"])
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(0, 1))
        ax.title.set_fontsize(10)
        top = ax.secondary_xaxis("top", functions=(lambda v: 1024/np.maximum(v, 1e-9), lambda v: 1024/np.maximum(v, 1e-9)))
        top.set_xticks([512, 256, 128, 64, 32, 16], labels=["512", "256", "128", "64", "32", "16"])
        top.xaxis.set_minor_formatter(NullFormatter())
        top.tick_params(labelsize=8)
    for ax in axes[1]:
        ax.set_xlabel(r"Fourier mode $n$")
    for ax in axes[:, 0]:
        ax.set_ylabel(r"local $\zeta$")
    fig.text(.5, 1.0, r"scale $L_x/n$", ha="center", va="bottom", fontsize=9)
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"fig3_local_zeta.{ext}", dpi=200, bbox_inches="tight")
    plt.close(fig)


def width_figure(arcs, name):
    """Arc width w about the smooth cubic versus the arc size X, Lx = 1024, with reference slopes."""
    fig, axes = plt.subplots(2, 2, figsize=(9.5, 6.4), layout="constrained", sharex=True)
    for ax, (label, panel), tag in zip(axes.flat, PANEL_ORDER, "abcd"):
        keys = [k for k in arcs if k.split()[0] == label]
        for k in keys:
            D = k.split()[1]
            c = COLORS[label]
            r = arcs[k]["cubic"]
            ax.loglog(r["X"], r["w"], ls="none", marker=MARKERS[D], ms=4.5, color=c,
                      mfc="none" if D == "0.02" else c, mew=.9, label=fr"$\Delta={float(D):g}$")
        # reference slopes over the large arcs, X >= 50: qEW above the largest Delta, qKPZ below the smallest
        for zeta, guide, k, factor in ((1.25, "qEW", keys[-1], 2.2), (.633, "qKPZ", keys[0], 1/2.2)):
            X, w = np.array(arcs[k]["cubic"]["X"]), np.array(arcs[k]["cubic"]["w"])
            take = X >= 50
            amp = factor*np.exp(np.mean(np.log(w[take]) - zeta*np.log(X[take])))
            xx = np.geomspace(40, X.max()*1.2, 20)
            ax.plot(xx, amp*xx**zeta, "--" if guide == "qEW" else "-.", c="black", lw=.9)
            ax.text(xx[0], amp*xx[0]**zeta*(1.35 if factor > 1 else .72), guide, fontsize=8,
                    ha="left", va="bottom" if factor > 1 else "top")
        ax.set(title=f"({tag}) {panel}", xlim=(5.5, 560))
        ax.set_xticks([8, 16, 32, 64, 128, 256], labels=["8", "16", "32", "64", "128", "256"])
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.legend(frameon=False, fontsize=8, loc="upper left")
        ax.title.set_fontsize(10)
    for ax in axes[1]:
        ax.set_xlabel(r"$X$")
    for ax in axes[:, 0]:
        ax.set_ylabel(r"$w$")
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=200)
    plt.close(fig)


def arc_figure(arcs, method, name):
    """Local exponent d ln w / d ln X of the arc width about the cubic, Lx = 1024."""
    fig, axes = plt.subplots(2, 2, figsize=(9.5, 6.0), layout="constrained", sharex=True, sharey=True)
    for ax, (label, panel), tag in zip(axes.flat, PANEL_ORDER, "abcd"):
        keys = [k for k in arcs if k.split()[0] == label]
        for j, k in enumerate(keys):
            D = k.split()[1]
            c = COLORS[label]
            r = arcs[k][method]
            x = np.array(r["X"])*1.03**(j - (len(keys) - 1)/2)
            z = np.array(r["zeta"])
            ci = np.array(r["ci95"])
            ax.errorbar(x, z, yerr=np.abs(np.stack((z - ci[0], ci[1] - z))), ls="-", lw=.6,
                        marker=MARKERS[D], ms=4, color=c, mfc="none" if D == "0.02" else c, mew=.9,
                        elinewidth=.6, capsize=0, label=fr"$\Delta={float(D):g}$")
        for guide, ls in (("qEW", "--"), ("qKPZ", "-.")):
            ax.axhline(GUIDES[guide], ls=ls, c="black", lw=.9)
            ax.text(1.01, GUIDES[guide], guide, fontsize=8, ha="left", va="center",
                    transform=ax.get_yaxis_transform())
        ax.set(xscale="log", xlim=(5.5, 560), ylim=(0, 2.6), title=f"({tag}) {panel}")
        ax.set_xticks([8, 16, 32, 64, 128, 256], labels=["8", "16", "32", "64", "128", "256"])
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.legend(frameon=False, fontsize=8, loc="lower left")
        ax.title.set_fontsize(10)
    for ax in axes[1]:
        ax.set_xlabel(r"$X$")
    for ax in axes[:, 0]:
        ax.set_ylabel(r"local $\zeta=d\ln w/d\ln X$")
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=200)
    plt.close(fig)


def main():
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "font.family": "DejaVu Sans", "pdf.fonttype": 42})
    force_figure()
    stats = json.loads((OUT / "overhang_statistics.json").read_text())
    spectra_figure(stats)
    local_figure(stats)
    arcs = json.loads((OUT / "arc_width_statistics.json").read_text())
    arcs.pop("definition")
    width_figure(arcs, "fig4_arc_width")
    arc_figure(arcs, "cubic", "fig5_arc_local")


if __name__ == "__main__":
    main()
