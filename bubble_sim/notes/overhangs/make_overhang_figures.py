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
sys.path.insert(0, str(OUT))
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


SIZE_COLORS = ("#37658b", "#23947d", "#d4932b", "#ac4263", "#6b4f9e")   # L = 256 ... 4096, as in the roughness note
SIZE_MARKERS = ("o", "s", "^", "D", "v")
SIZE_LIST = (256, 512, 1024, 2048, 4096)
GREYS = {"0.02": ".65", "0.08": ".45", "0.16": ".15"}


def arc_figure(arcs, label, title, run, a, name):
    """(a) arcs of length 256 of the Delta = 0.04, Lx = 1024, seed 0 wall with their cubics, (b) width about the
    cubic versus X for every size at Delta = 0.04 (other Delta: grey lines, largest size), (c) local exponent."""
    import make_bubble_arc_figure as arcmod
    from arc_width import flat_resampled
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.8), layout="constrained")
    z = np.load(ROOT / "runs" / run / "walls.npz")
    i = np.flatnonzero((z["L"] == 1024) & (z["aniso"] == a) & (z["seed"] == 0))[0]
    line, points, ds = flat_resampled(z, i, 1024)
    arcmod.example_panel(axes[0], (line, points, ds), lambda j, phi: (SIZE_COLORS[2], SIZE_COLORS[0])[j % 2], "cubic")
    main_key = f"{label} 0.04"
    others = [k for k in arcs if k.split()[0] == label and k != main_key]
    sizes = [L for L in SIZE_LIST if str(L) in arcs[main_key]]
    style = {L: (c, m) for L, c, m in zip(SIZE_LIST, SIZE_COLORS, SIZE_MARKERS)}

    ax = axes[1]
    for L in sizes:
        r = arcs[main_key][str(L)]
        ax.loglog(r["X"], r["w"], ls="none", marker=style[L][1], color=style[L][0], ms=5)
    for k in others:
        r = arcs[k][max(arcs[k], key=int)]
        ax.loglog(r["X"], r["w"], color=GREYS[k.split()[1]], lw=1.2)
    r = arcs[main_key][str(sizes[-1])]
    anchor = np.exp(np.interp(np.log(200), np.log(r["X"]), np.log(r["w"])))
    xx = np.geomspace(60, max(r["X"])*1.2, 100)
    ax.plot(xx, 1.6*anchor*(xx/200)**1.25, "--", c="black", lw=1.3)
    ax.text(xx[-1], 1.6*anchor*(xx[-1]/200)**1.25*1.15, r"$\zeta=1.25$", ha="right", va="bottom", fontsize=10)
    ax.plot(xx, .5*anchor*(xx/200)**.63, ":", c="black", lw=1.6)
    ax.text(xx[-1], .5*anchor*(xx[-1]/200)**.63*.8, r"$\zeta=0.63$", ha="right", va="top", fontsize=10)
    handles = [Line2D([], [], c=style[L][0], marker=style[L][1], ls="none", label=fr"$L_x={L}$") for L in sizes]
    handles += [Line2D([], [], c=GREYS[k.split()[1]], lw=1.2,
                       label=fr"$\Delta={float(k.split()[1]):g}$, $L_x={max(arcs[k], key=int)}$") for k in others]
    ax.legend(handles=handles, frameon=False, fontsize=7, loc="upper left")
    ax.set(xlabel=r"$X$", ylabel=r"$w$", title="(b) Width about the cubic")

    ax = axes[2]
    for L in sizes:
        r = arcs[main_key][str(L)]
        zeta, ci = np.array(r["zeta"]), np.array(r["ci95"])
        ax.errorbar(r["X"], zeta, yerr=np.abs(ci - zeta), ls="none", marker=style[L][1], color=style[L][0],
                    ms=5, capsize=2, lw=.8)
    for k in others:
        r = arcs[k][max(arcs[k], key=int)]
        ax.plot(r["X"], r["zeta"], color=GREYS[k.split()[1]], lw=1.2)
    ax.axhline(1.25, ls="--", c="black", lw=1.3)
    ax.axhline(.63, ls=":", c="black", lw=1.6)
    ax.text(6.5, 1.25*1.03, r"$\zeta=1.25$", fontsize=10)
    ax.text(6.5, .63*1.04, r"$\zeta=0.63$", fontsize=10)
    ax.set(xscale="log", xlabel=r"$X$", ylabel=r"$d\ln w/d\ln X$", ylim=(.3, 2.6), title="(c) Local exponent")
    for ax in axes[1:]:
        ax.xaxis.set_minor_formatter(NullFormatter())
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=200)
    plt.close(fig)


DELTA_MARKERS = {"0.02": "o", "0.04": "s", "0.05": "v", "0.06": "<", "0.07": ">", "0.08": "^", "0.10": "p",
                 "0.12": "h", "0.16": "D"}


def delta_colors(deltas):
    """Shades of the edge colour, light (small Delta) to dark (large Delta)."""
    base = np.array(matplotlib.colors.to_rgb(COLORS["Edge"]))
    t = np.linspace(0, 1, len(deltas))
    shade = [np.clip(np.where(x < .5, base + (1 - base) * (.5 - x) * 1.1, base * (1 - (x - .5) * 1.1)), 0, 1)
             for x in t]
    return dict(zip(deltas, shade))


def edge_delta_figure(stats):
    """(a) S_h(n) of edge walls at Lx = 1024 for every Delta, (b) the same at Lx = 4096 (n <= 180, the scales
    Lx / n of (a)), averaged in logarithmic bins of n above n = 8, (c) local exponent versus scale Lx / n at
    Lx = 4096."""
    series = stats["edge_delta_spectra"]
    deltas = list(series["1024"])
    color = delta_colors(deltas)
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.8), layout="constrained")
    for ax, L, nmax, tag in ((axes[0], "1024", 45, "a"), (axes[1], "4096", 180, "b")):
        for D, r in series[L].items():
            n, S = np.array(r["n"]), np.array(r["S"])
            keep = n <= nmax
            n, S = n[keep], S[keep]
            if L == "4096":   # one point per mode up to n = 8, then logarithmic bins (8 per factor 2)
                edges = np.r_[np.arange(2, 9), np.geomspace(9, nmax + 1, 21)[1:]]
                which = np.digitize(n, edges) - 1
                n = np.array([np.exp(np.log(n[which == k]).mean()) for k in np.unique(which)])
                S = np.array([S[which == k].mean() for k in np.unique(which)])
            ax.loglog(n, S, ls="none", marker=DELTA_MARKERS[D], ms=3.5, color=color[D],
                      mfc="none" if D == "0.02" else color[D], mew=.8)
        # guides: qEW below the smallest Delta, qKPZ above the largest one, over the large scales
        lo, hi = series[L][min(series[L], key=float)], series[L][max(series[L], key=float)]
        nn = np.geomspace(2, nmax / 4, 30)
        for r, z, ls, lw, f, va in ((lo, 1.25, "--", 1.1, .12, "top"), (hi, .63, ":", 1.4, 3, "bottom")):
            n, S = np.array(r["n"]), np.array(r["S"])
            take = n <= nmax / 4
            amp = f * np.exp(np.mean(np.log(S[take]) + (1 + 2 * z) * np.log(n[take])))
            ax.plot(nn, amp * nn**-(1 + 2 * z), ls, c="black", lw=lw)
            mid = np.sqrt(nn[0] * nn[-1])
            ax.text(mid, amp * mid**-(1 + 2 * z) * (.5 if va == "top" else 2), fr"$\zeta={z:g}$", ha="left",
                    va=va, fontsize=9)
        ticks = [2, 4, 8, 16, 32] + ([64, 128] if nmax > 64 else [])
        ax.set_xticks(ticks, labels=[str(t) for t in ticks])
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set(xlabel=r"Fourier mode $n$", ylabel=r"$S_h(n)$", title=fr"({tag}) $L_x={L}$")
    handles = [Line2D([], [], ls="none", marker=DELTA_MARKERS[D], color=color[D], mfc="none" if D == "0.02" else color[D],
                      label=fr"$\Delta={float(D):g}$") for D in deltas]
    axes[0].legend(handles=handles, frameon=False, fontsize=7, loc="lower left", title="Edge walls",
                   title_fontsize=8, alignment="left", ncol=2)
    ax = axes[2]
    for D, r in series["4096"].items():
        loc = r["local"]
        x = 4096 / np.array(loc["n"])
        z, ci = np.array(loc["zeta"]), np.array(loc["ci95"])
        ax.errorbar(x, z, yerr=np.abs(np.stack((z - ci[:, 0], ci[:, 1] - z))), ls="-", lw=.6,
                    marker=DELTA_MARKERS[D], ms=3.5, color=color[D], mew=.8, elinewidth=.6, capsize=0)
    ax.axhline(1.25, ls="--", c="black", lw=1.1)
    ax.axhline(.63, ls=":", c="black", lw=1.4)
    ax.text(2400, 1.25 * 1.03, r"$\zeta=1.25$", fontsize=9, ha="right", va="bottom")
    ax.text(2400, .63 * .96, r"$\zeta=0.63$", fontsize=9, ha="right", va="top")
    ax.set(xscale="log", xlim=(12, 2500), ylim=(0, 2.6), xlabel=r"scale $L_x/n$", ylabel=r"local $\zeta$",
           title=r"(c) Local exponent, $L_x=4096$")
    ax.set_xticks([16, 64, 256, 1024], labels=["16", "64", "256", "1024"])
    ax.xaxis.set_minor_formatter(NullFormatter())
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"fig9_spectra_edge_delta.{ext}", dpi=200)
    plt.close(fig)


def main():
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "font.family": "DejaVu Sans", "pdf.fonttype": 42})
    force_figure()
    stats = json.loads((OUT / "overhang_statistics.json").read_text())
    spectra_figure(stats)
    local_figure(stats)
    edge_delta_figure(stats)
    arcs = json.loads((OUT / "arc_width_statistics.json").read_text())
    arcs.pop("definition")
    for label, title, run, a, name in (("Isotropic", "Isotropic walls", "flat_D0.04_b0_A2", 0.0, "fig4_arc_isotropic"),
                                       ("Edge", "Edge walls", "flat_D0.04_b90_A2", 1.0, "fig5_arc_edge"),
                                       ("Screw", "Screw walls", "flat_D0.04_b0_A2", 1.0, "fig6_arc_screw"),
                                       ("45deg", r"$45^\circ$ walls", "flat_D0.04_b45_A2", 1.0, "fig7_arc_45")):
        arc_figure(arcs, label, title, run, a, name)


if __name__ == "__main__":
    main()
