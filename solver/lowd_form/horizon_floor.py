#!/usr/bin/env python3
"""Does the top band of the horizon data set the horizon series' radius at low D? (notes/LOW_D_FORM_S.md, section 4)

The horizon series continues p, m, a, c from the horizon data (m_h, a_h, Delta) in u = 1 - x. On the stored M 320
tilted states its radius R shrinks like 0.24 sqrt(D - 3) and reaches the last node's u0 = 0.025 near D 3.011. The
states' high harmonics at the outer nodes and in m_h are a flat floor that falls with M (aliasing of the centre's
unresolved pulse). This script computes R of the stored data and of the same data with m_h and a_h low-passed to the
harmonics k <= K, with the root test of hp/horizon_radius.py (E2, the slope of ln max_lanes |c_k u0^k| over the 40
orders below kmax), per field and over all fields, and over all fields for windows ending at 90, 130, ..., kmax: a
radius that grows in proportion to the window's last order is the late-order growth of an entire function (the
truncated harmonics), not a singularity.

Readings fixed before the first run: if the top band sets R, R(low-passed at K = 161) is at least 1.5 R(stored);
if it does not, the two differ by less than 10%. Whether that band is the solution's is bands.py's question. The control `--mutate=lowband` removes no harmonic:
it adds to m_h and a_h a change of the same 2-norm as the removed top band, spread over harmonics 3-11, so that a
change of R from the data's size alone, not from its band, shows.

    python3 solver/lowd_form/horizon_floor.py STATE.npz [--K 161] [--kmax 250] [--threads 4]
        [--mutate=lowband]

Prints only; nothing is saved. Needs hpkernel (hp/build.sh).
"""
import argparse
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
from hpkernel.driver import make_solver  # noqa: E402

W = 40
FIELDS = ("p", "m", "a", "c")


def e2_root(t, K, u0):
    """hp/horizon_radius.py's E2 on the window [K - W, K]"""
    ks = np.arange(K - W, K + 1)
    y = t[K - W:K + 1]
    ok = y > 0
    s = np.polyfit(ks[ok], np.log(y[ok]), 1)[0]
    return float(u0 * math.exp(-s))


def band_split(f, K, odd):
    """(low, high) parts of a half-grid field: harmonics k <= K and k > K of its parity"""
    M = len(f)
    full = np.r_[f, -f] if odd else np.r_[f, f]
    F = np.fft.rfft(full)
    k = np.arange(len(F))
    lo = np.fft.irfft(np.where(k <= K, F, 0), n=2 * M)[:M]
    return lo, f - lo


def lowband_change(f, size, odd, rng):
    """a change of 2-norm `size` in harmonics 3-11 of the field's parity"""
    M = len(f)
    F = np.zeros(M + 1, complex)
    ks = [k for k in range(3, 12) if (k % 2 == 1) == odd]
    F[ks] = rng.standard_normal(len(ks)) + 1j * rng.standard_normal(len(ks))
    g = np.fft.irfft(F, n=2 * M)[:M]
    return g * size / np.linalg.norm(g)


def radius(zh, zl, meta, kmax, threads):
    M, nodes = int(meta["M"]), list(meta["nodes"])
    s = make_solver(meta["D"], M, nodes=nodes, kt=meta["kt"], kc=meta["kc"], ks=kmax, threads=threads, kfreeze=None)
    sig = s.series_scale(1)
    hh, hl = s.series(zh, zl, 1, True)
    c = (np.asarray(hh) + np.asarray(hl)).reshape(-1, 4, M)
    u0 = 1.0 - nodes[-1]
    b = c * ((u0 / sig) ** np.arange(c.shape[0]))[:, None, None]
    t = np.abs(b).max(axis=2)
    out = {f: e2_root(t[:, q], kmax, u0) for q, f in enumerate(FIELDS)}
    out["all"] = e2_root(t.max(axis=1), kmax, u0)
    out["last_term"] = float(t[kmax].max())
    out["windows"] = {K: e2_root(t.max(axis=1), K, u0) for K in range(W + 50, kmax + 1, 40)}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("--K", type=int, default=161)
    ap.add_argument("--kmax", type=int, default=250)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--mutate", default="")
    a = ap.parse_args()
    d = np.load(a.state, allow_pickle=True)
    zh, zl, meta = d["zh"].copy(), d["zl"].copy(), json.loads(str(d["meta"]))
    M, K = int(meta["M"]), len(meta["nodes"])
    off_m, off_a = 2 * M + 4 * M * K, 3 * M + 4 * M * K
    base = radius(zh, zl, meta, a.kmax, a.threads)
    zh2 = zh.copy()
    sizes = []
    rng = np.random.default_rng(7)
    for off, odd in ((off_m, True), (off_a, False)):
        f = zh[off:off + M] + zl[off:off + M]
        lo, hi = band_split(f, a.K, odd)
        sizes.append(float(np.linalg.norm(hi) / np.linalg.norm(f)))
        if a.mutate == "lowband":
            zh2[off:off + M] = zh[off:off + M] + lowband_change(f, np.linalg.norm(hi), odd, rng)
        else:
            zh2[off:off + M] = zh[off:off + M] - hi
    filt = radius(zh2, zl, meta, a.kmax, a.threads)
    tag = "lowband change" if a.mutate == "lowband" else f"low-passed k <= {a.K}"
    print(f"D {meta['D']}  M {M}  u0 {1 - meta['nodes'][-1]:.4f}  kmax {a.kmax}")
    print(f"  top band k > {a.K} of m_h, a_h (2-norm relative): {sizes[0]:.2e}, {sizes[1]:.2e}")
    for name, r in (("stored", base), (tag, filt)):
        print(f"  {name:22s} R: " + "  ".join(f"{f} {r[f]:.4f}" for f in FIELDS) + f"  all {r['all']:.4f}"
              f"  last term {r['last_term']:.1e}")
    for name, r in (("stored", base), (tag, filt)):
        print(f"  {name:22s} R by window end K (R / K): " + "  ".join(f"{K}: {v:.4f} ({v / K:.2e})"
                                                              for K, v in r["windows"].items()))
    ratio = filt["all"] / base["all"]
    verdict = "the top band sets R" if ratio >= 1.5 else ("R unchanged" if abs(ratio - 1) < 0.1 else "neither reading")
    print(f"  R ratio {ratio:.3f}: {verdict}")


if __name__ == "__main__":
    main()
