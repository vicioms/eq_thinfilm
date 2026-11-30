"""u_o / W and arc-length spectra of critical flat walls, from the saved contours (walls.npz)."""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "notes/interface_roughness"))
from make_figures import decode  # noqa: E402

# (label, run, a): isotropic, edge, screw and 45-degree walls, every Delta available
CASES = [("Isotropic", f"flat_D{D}_b0_A2", 0.0, D) for D in ("0.02", "0.04")] + \
        [("Edge", f"flat_D{D}_b90_A2", 1.0, D) for D in ("0.02", "0.04", "0.08", "0.16")] + \
        [("Screw", f"flat_D{D}_b0_A2", 1.0, D) for D in ("0.02", "0.04")] + \
        [("45deg", f"flat_D{D}_b45_A2", 1.0, D) for D in ("0.02", "0.04")]
SIZES = (256, 512, 1024, 2048, 4096)
NMAX = 128  # modes kept for the spectra at L = 1024 (the figure shows n <= 45)
# edge walls at every Delta: spectra at Lx = 1024 and 4096, modes kept up to the same scale Lx / n = 8
EDGE_SERIES = ("0.02", "0.04", "0.05", "0.06", "0.07", "0.08", "0.10", "0.12", "0.16")
SERIES_NMAX = {1024: 128, 4096: 512}
MIN_WALLS = 8


def crossings(curve, L):
    """Closed contour line and the heights y where it crosses each column x = j + 1/2 (column index j)."""
    line = np.vstack((curve, curve[:1] + (L, 0)))
    line = line[np.r_[True, np.linalg.norm(np.diff(line, axis=0), axis=1) > 0]]
    p, q = line[:-1], line[1:]
    low, high = np.minimum(p[:, 0], q[:, 0]), np.maximum(p[:, 0], q[:, 0])
    c0 = np.ceil(low - .5).astype(np.int64)
    count = np.maximum(np.ceil(high - .5).astype(np.int64) - c0, 0)
    seg = np.repeat(np.arange(len(p)), count)
    col = np.repeat(c0, count) + np.arange(count.sum()) - np.repeat(np.cumsum(count) - count, count)
    y = p[seg, 1] + (col + .5 - p[seg, 0]) * (q[seg, 1] - p[seg, 1]) / (q[seg, 0] - p[seg, 0])
    col = np.mod(col, L)
    n = np.bincount(col, minlength=L)
    assert np.all(n % 2 == 1)
    return line, col, y, n


def wall(curve, L, nmax=NMAX):
    """Crossing-height variance per column x = j + 1/2 (KFR Eq. 11) and h(s) = y(s) along the arc length."""
    line, col, y, n = crossings(curve, L)
    mean = np.bincount(col, y, L) / n
    var = np.bincount(col, y**2, L) / n - mean**2
    length = np.r_[0., np.cumsum(np.linalg.norm(np.diff(line, axis=0), axis=1))]
    P = length[-1]
    N = int(np.ceil(P))
    hs = np.interp(np.arange(N) * P / N, length, line[:, 1])
    hs -= hs.mean()
    hn2 = np.abs(np.fft.rfft(hs) / N)**2
    return dict(uo2=float(np.mean(np.maximum(var, 0))), W2=float(np.mean(hs**2)), P=P,
                multi=float(np.mean(n > 1)), hn2=hn2[:nmax + 1])


def edge_series():
    """Mean S_h(n) and local exponents (windows [n0, 2 n0], bootstrap 95%) of edge walls at every Delta, Lx = 1024
    and 4096 (sizes with fewer than MIN_WALLS walls are left out)."""
    rng = np.random.default_rng(20261201)   # separate stream: the Lx = 1024 statistics above do not change
    out = {}
    for L, nmax in SERIES_NMAX.items():
        n = np.arange(2, nmax + 1)
        starts = np.unique(np.round(2 * 2**(np.arange(0, 4 * np.log2(nmax / 4) + 1) / 4)).astype(int))

        def slope(S, a, b):
            take = (n >= a) & (n <= b)
            x = np.log(n[take]) - np.log(n[take]).mean()
            return (-(np.log(S[..., take]) @ x) / (x @ x) - 1) / 2

        for D in EDGE_SERIES:
            z = np.load(ROOT / "runs" / f"flat_D{D}_b90_A2" / "walls.npz")
            ids = np.flatnonzero((z["L"] == L) & (z["aniso"] == 1.0))
            if len(ids) < MIN_WALLS:
                continue
            hn2 = np.array([wall(decode(z, i), L, nmax)["hn2"][2:] for i in ids])
            boot = hn2[rng.integers(len(hn2), size=(2000, len(hn2)))].mean(axis=1)
            mean = hn2.mean(axis=0)
            out.setdefault(str(L), {})[D] = dict(
                walls=len(ids), n=n.tolist(), S=mean.tolist(),
                local=dict(n=[float(np.sqrt(a * 2 * a)) for a in starts],
                           zeta=[float(slope(mean, a, 2 * a)) for a in starts],
                           ci95=[np.quantile(slope(boot, a, 2 * a), [.025, .975]).tolist() for a in starts]))
            print("edge series", L, D, len(ids), flush=True)
    return out


def main():
    table, spectra = {}, {}
    for label, run, a, D in CASES:
        z = np.load(ROOT / "runs" / run / "walls.npz")
        key = f"{label} {D}"
        table[key] = {}
        for L in SIZES:
            ids = np.flatnonzero((z["L"] == L) & (z["aniso"] == a))
            if len(ids) == 0:
                continue
            rows = [wall(decode(z, i), L) for i in ids]
            uo2 = np.array([r["uo2"] for r in rows])
            W2 = np.array([r["W2"] for r in rows])
            table[key][L] = dict(n=len(rows), uo_over_W=float(np.sqrt(uo2.mean() / W2.mean())),
                                 uo=float(np.sqrt(uo2.mean())), W=float(np.sqrt(W2.mean())),
                                 multivalued_fraction=float(np.mean([r["multi"] for r in rows])),
                                 P_over_L=float(np.mean([r["P"] for r in rows]) / L))
            if L == 1024:
                spectra[key] = np.array([r["hn2"][2:] for r in rows])
            print(key, L, len(rows), f"{100*table[key][L]['uo_over_W']:.2f}", flush=True)
    n = np.arange(2, NMAX + 1)
    rng = np.random.default_rng(20261128)

    def slope(S, a, b):
        take = (n >= a) & (n <= b)
        x = np.log(n[take]) - np.log(n[take]).mean()
        return (-(np.log(S[..., take]) @ x) / (x @ x) - 1) / 2

    zeta, local = {}, {}
    starts = np.unique(np.round(2 * 2**(np.arange(0, 21) / 4)).astype(int))   # windows [n0, 2 n0], n0 = 2 ... 64
    for key, hn2 in spectra.items():
        draws = rng.integers(len(hn2), size=(2000, len(hn2)))
        boot = hn2[draws].mean(axis=1)
        mean = hn2.mean(axis=0)
        zeta[key] = {f"{a}_{b}": dict(zeta=float(slope(mean, a, b)),
                                      ci95=np.quantile(slope(boot, a, b), [.025, .975]).tolist())
                     for a, b in ((2, 8), (2, 11), (12, 45), (2, 45))}
        local[key] = dict(n=[float(np.sqrt(a * 2 * a)) for a in starts],
                          zeta=[float(slope(mean, a, 2 * a)) for a in starts],
                          ci95=[np.quantile(slope(boot, a, 2 * a), [.025, .975]).tolist() for a in starts])
        spectra[key] = mean.tolist()
    (OUT / "overhang_statistics.json").write_text(json.dumps(
        dict(table=table, spectra_L1024=dict(n=n.tolist(), S=spectra), zeta_L1024=zeta,
             local_zeta_L1024=dict(window="least-squares slope over n0 <= n <= 2 n0, at n = sqrt(2) n0", **local),
             edge_delta_spectra=edge_series(),
             definition="u_o^2 = <mean over columns of the variance of crossing heights>, "
                        "W^2 = <variance of h(s) = y(s) along s>, both disorder averages; "
                        "S_h(n) = <|h_n|^2> of the mean-subtracted h(s)"), indent=1) + "\n")


if __name__ == "__main__":
    main()
