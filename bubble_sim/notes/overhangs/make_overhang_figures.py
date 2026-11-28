"""Figures of the overhang note: quenched force with pinned contours (Lx = 512, seed 0) and arc-length spectra at Lx = 1024."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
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
        image = ax.imshow(g, origin="lower", cmap="RdBu_r", vmin=-.1, vmax=.1, interpolation="nearest",
                          extent=(-.5, L - .5, -.5, g.shape[0] - .5))
        ax.plot(line[:, 0], line[:, 1], c="black", lw=.9)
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


def spectra_figure(stats):
    n = np.array(stats["spectra_L1024"]["n"])
    S = {k: np.array(v) for k, v in stats["spectra_L1024"]["S"].items()}
    fig, axes = plt.subplots(2, 2, figsize=(9.5, 6.6), layout="constrained", sharex=True)
    for ax, (label, title), tag in zip(axes.flat, (("Isotropic", "Isotropic"), ("Edge", "Edge"),
                                                   ("Screw", "Screw"), ("45deg", r"$45^\circ$")), "abcd"):
        keys = [k for k in S if k.split()[0] == label]
        handles = []
        for k in keys:
            D = k.split()[1]
            c = COLORS[label]
            ax.loglog(n, S[k], ls="none", marker=MARKERS[D], ms=4.5, color=c,
                      mfc="none" if D == "0.02" else c, mew=.9)
            handles.append(Line2D([], [], ls="none", marker=MARKERS[D], color=c,
                                  mfc="none" if D == "0.02" else c, label=fr"$\Delta={float(D):g}$"))
        # guides through the data: qEW three times above the largest Delta, qKPZ three times below the smallest
        nn = np.geomspace(n[0], n[-1], 50)
        for zeta, name, k, factor in ((1.25, "qEW", keys[-1], 3), (.633, "qKPZ", keys[0], 1/3)):
            amp = factor*np.median(S[k]*n**(1 + 2*zeta))
            ax.plot(nn, amp*nn**-(1 + 2*zeta), "--", c="black", lw=.9)
            ax.text(nn[0]*1.05, amp*nn[0]**-(1 + 2*zeta)*(1.5 if factor > 1 else .35), name, fontsize=8,
                    va="bottom" if factor > 1 else "top")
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


def main():
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "font.family": "DejaVu Sans", "pdf.fonttype": 42})
    force_figure()
    spectra_figure(json.loads((OUT / "overhang_statistics.json").read_text()))


if __name__ == "__main__":
    main()
