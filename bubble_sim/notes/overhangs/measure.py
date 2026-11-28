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
NMAX = 45   # modes kept for the spectra at L = 1024


def wall(curve, L):
    """Crossing-height variance per column x = j + 1/2 (KFR Eq. 11) and h(s) = y(s) along the arc length."""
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
    mean = np.bincount(col, y, L) / n
    var = np.bincount(col, y**2, L) / n - mean**2
    length = np.r_[0., np.cumsum(np.linalg.norm(np.diff(line, axis=0), axis=1))]
    P = length[-1]
    N = int(np.ceil(P))
    hs = np.interp(np.arange(N) * P / N, length, line[:, 1])
    hs -= hs.mean()
    hn2 = np.abs(np.fft.rfft(hs) / N)**2
    return dict(uo2=float(np.mean(np.maximum(var, 0))), W2=float(np.mean(hs**2)), P=P,
                multi=float(np.mean(n > 1)), hn2=hn2[:NMAX + 1])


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
                spectra[key] = np.mean([r["hn2"] for r in rows], axis=0)[2:].tolist()
            print(key, L, len(rows), f"{100*table[key][L]['uo_over_W']:.2f}", flush=True)
    n = np.arange(2, NMAX + 1)
    zeta = {key: {f"{a}_{b}": float((-np.polyfit(np.log(n[(n >= a) & (n <= b)]),
                                                 np.log(np.array(S)[(n >= a) & (n <= b)]), 1)[0] - 1) / 2)
                  for a, b in ((2, 8), (12, NMAX), (2, NMAX))} for key, S in spectra.items()}
    (OUT / "overhang_statistics.json").write_text(json.dumps(
        dict(table=table, spectra_L1024=dict(n=n.tolist(), S=spectra), zeta_L1024=zeta,
             definition="u_o^2 = <mean over columns of the variance of crossing heights>, "
                        "W^2 = <variance of h(s) = y(s) along s>, both disorder averages; "
                        "S_h(n) = <|h_n|^2> of the mean-subtracted h(s)"), indent=1) + "\n")


if __name__ == "__main__":
    main()
