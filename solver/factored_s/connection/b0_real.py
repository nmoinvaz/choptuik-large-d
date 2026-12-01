#!/usr/bin/env python3
"""#1131: b_0(a) of #1129's stored horizon series, split into a Delta-free part, a Stokes part and a z = infinity part.

Input: ampl.py files of #1129 (raw I1129-mac/planted): the a = 1 horizon series y1_k(theta) of U, V, X, c, G to order
K >= N. b_0(a) = y_N^(a)/(1+a)^N comes from y1 by the exact transform of gauss_b0.b0_weights. With a second file at
Delta + dDelta (--fm0), the split tested is
    b_0(a; Delta) = W(a) + (Delta - Delta*) d_Delta b_0(a) + Z_a,
with W = b_0 of the converged state ("ladder"), and the Stokes part of the ladder S = (b_0^fm0 - W) 10^(-b1ratio),
where 10^b1ratio = (Delta_fm0 - Delta*)/(Delta_ladder - Delta*) is #1129's band-1 ratio (B_1 is linear in Delta).

Rows (criteria in the raw README of I1131-mac, written before the run):
  R1 planted: the same per-field code on Gauss series (gauss_b0's model, three s as three theta) returns
     gauss_b0.b0_direct, rel <= 1e-30. Control --mutate=binom must fail it.
  R2 the ladder's slope d log10 b_0 / d log10(1+a) on [0, 1] per theta, against the Gauss law's Re(sigma - N)
     = (G_0 (N+1) - 1)/(1 - G_0) over theta (hp/derive_band1.py, I1129 le_exponents.py).
  R3 max_theta |W| > 100 max_theta |S| at every a <= 1 (needs --fm0).
  R4 log10 b_0(16) - log10 b_0(8) = N log10(v_16/v_8) within 0.2, v = a/(1+a).
  R5 reported: b_0 ((1+a) t_J)^N, b_0's own weight at the join x_J (E_N b_0 (1-t)^N there).

    python3 b0_real.py --planted [--mutate=binom]
    python3 b0_real.py LADDER.npz [--fm0 FM0.npz --b1ratio 22.81] [--xj 0.7] [--out OUT.json]

Exit status 1 when the planted check fails. R2-R4 are measured verdicts and do not change the exit status.
"""
import argparse
import json
import sys

import mpmath as mp
import numpy as np

from gauss_b0 import a1_series, b0_direct, b0_weights, h_coeffs, lg

AVALS = [0, 0.25, 0.5, 1, 2, 4, 8, 16]
FIELDS = ["U", "V", "X", "c", "G"]


def b0_field(Y, N, avals, mutate=None):
    """b_0(a) per theta and the cancellation in decades, from Y[k][theta] (the a = 1 series)."""
    nth = len(Y[0])
    out = {}
    for a in avals:
        w = b0_weights(N, a, mutate)
        bs, canc = [], 0.0
        for i in range(nth):
            terms = [w[k] * Y[k][i] for k in range(1, N + 1)]
            b = mp.fsum(terms)
            bs.append(b)
            canc = max(canc, lg(max(abs(x) for x in terms)) - lg(b))
        out[a] = (bs, canc)
    return out


def planted(mutate):
    mp.mp.dps = 100
    N, S = 40, [mp.mpc(0, "3.44"), mp.mpc("0.3", "1.7"), mp.mpc(1, "0.5")]
    hs = [h_coeffs(N, s, N) for s in S]
    ys = [a1_series(h, N) for h in hs]
    Y = [[ys[i][k] for i in range(len(S))] for k in range(N + 1)]
    got = b0_field(Y, N, AVALS, mutate)
    worst = max(lg(got[a][0][i] / b0_direct(hs[i], N, a) - 1) for a in AVALS for i in range(len(S)))
    ok = worst <= -30
    print(f"R1 planted (N {N}, 3 s, a {AVALS}): worst log10 rel {worst:.2f}  {'PASS' if ok else 'FAIL'}")
    return ok, worst


def load(path, N):
    z = np.load(path)
    assert float(z["a"]) == 1.0 and int(z["K"]) >= N, (path, float(z["a"]), int(z["K"]))
    Y = {f: [[mp.mpf(s) for s in z[f][k]] for k in range(N + 1)] for f in FIELDS}
    meta = {k: (z[k].item() if z[k].ndim == 0 else None) for k in ("prec", "dps", "K", "D", "Delta")}
    return Y, meta


def main():
    p = argparse.ArgumentParser()
    p.add_argument("ladder", nargs="?")
    p.add_argument("--fm0")
    p.add_argument("--b1ratio", type=float, default=22.81)
    p.add_argument("--xj", type=float, default=0.7)
    p.add_argument("--planted", action="store_true")
    p.add_argument("--mutate", choices=["binom"])
    p.add_argument("--out")
    o = p.parse_args()

    ok, worst = planted(o.mutate)
    rep = {"R1": {"worst_log10_rel": worst, "ok": ok, "mutate": o.mutate}}
    if o.planted or not ok:
        sys.exit(0 if ok else 1)

    mp.mp.dps = 200
    z = np.load(o.ladder)
    D = float(z["D"])
    N = int(round(D / 2)) - 1
    Y, meta = load(o.ladder, N)
    G0 = [mp.mpf(s) for s in z["G"][0]]
    resN = [float((g * (N + 1) - 1) / (1 - g)) for g in G0]
    rep.update({"file": o.ladder, "meta": meta, "N": N, "ReSigmaMinusN": [min(resN), max(resN)]})
    print(f"{o.ladder}: D {D:g} N {N} prec {meta['prec']} K {meta['K']}; Re(sigma-N) over theta "
          f"[{min(resN):.2f}, {max(resN):.2f}]")
    W = {f: b0_field(Y[f], N, AVALS) for f in FIELDS}
    if o.fm0:
        Yf, metaf = load(o.fm0, N)
        dD = float(mp.mpf(metaf["Delta"]) - mp.mpf(meta["Delta"]))
        B = {f: b0_field(Yf[f], N, AVALS) for f in FIELDS}
        rep.update({"fm0": o.fm0, "dDelta": dD, "b1ratio": o.b1ratio})
        print(f"fm0 {o.fm0}: dDelta {dD:.3e}; S = (b0_fm0 - W) 10^-{o.b1ratio}")

    t0J = 1 - mp.mpf(o.xj) ** 2
    rows = {}
    print("\nlog10 max_theta |b_0| per a (cancellation in decades); d = fm0 - ladder; join weight b_0((1+a)t_J)^N")
    print("field  row   " + "".join(f"{a:>9g}" for a in AVALS))
    for f in FIELDS:
        r = {"W": [lg(max(abs(x) for x in W[f][a][0])) for a in AVALS],
             "Wcanc": [W[f][a][1] for a in AVALS]}
        tJ = [t0J / (1 + a - a * t0J) for a in AVALS]
        r["join"] = [r["W"][i] + N * float(mp.log10((1 + AVALS[i]) * tJ[i])) for i in range(len(AVALS))]
        slopes = [(lg(W[f][1][0][i]) - lg(W[f][0][0][i])) / float(mp.log10(2)) for i in range(len(G0))]
        r["slope01"] = [min(slopes), max(slopes)]
        r["slope01_max"] = (r["W"][AVALS.index(1)] - r["W"][0]) / float(mp.log10(2))
        if o.fm0:
            dl = {a: [B[f][a][0][i] - W[f][a][0][i] for i in range(len(G0))] for a in AVALS}
            r["d"] = [lg(max(abs(x) for x in dl[a])) for a in AVALS]
            r["S"] = [x - o.b1ratio for x in r["d"]]
            r["W_over_S"] = [r["W"][i] - r["S"][i] for i in range(len(AVALS))]
            r["W_over_S_min_theta"] = [min(lg(W[f][a][0][i]) - lg(dl[a][i]) + o.b1ratio for i in range(len(G0)))
                                       for a in AVALS]
        rows[f] = r
        print(f"{f:5s}  W     " + "".join(f"{x:9.2f}" for x in r["W"]))
        print(f"{'':5s}  canc  " + "".join(f"{x:9.1f}" for x in r["Wcanc"]))
        if o.fm0:
            print(f"{'':5s}  d     " + "".join(f"{x:9.2f}" for x in r["d"]))
            print(f"{'':5s}  W/S   " + "".join(f"{x:9.2f}" for x in r["W_over_S"]))
        print(f"{'':5s}  join  " + "".join(f"{x:9.2f}" for x in r["join"]))
    rep["rows"] = rows

    lo, hi = min(resN), max(resN)
    v = {f: (rows[f]["slope01"], rows[f]["slope01_max"]) for f in FIELDS}
    r2 = all(lo <= v[f][0][0] and v[f][0][1] <= hi for f in FIELDS)
    print(f"\nR2 slope on [0,1] per theta vs Gauss law [{lo:.2f}, {hi:.2f}]: "
          + "; ".join(f"{f} [{v[f][0][0]:.1f}, {v[f][0][1]:.1f}] (max-theta {v[f][1]:.1f})" for f in FIELDS)
          + f"  -> {'OK' if r2 else 'BAD for option (b)'}")
    rep["R2"] = r2
    if o.fm0:
        ia = [i for i, a in enumerate(AVALS) if a <= 1]
        m = min(rows[f]["W_over_S"][i] for f in FIELDS for i in ia)
        r3 = m > 2
        print(f"R3 min over fields and a <= 1 of log10(max|W| / max|S|): {m:.2f} (bar 2) -> "
              f"{'W dominates: BAD for option (b)' if r3 else 'S comparable: option (b) not excluded'}")
        rep["R3"] = {"min_log10_W_over_S": m, "W_dominates": r3}
    i8, i16 = AVALS.index(8), AVALS.index(16)
    pred = N * float(mp.log10((mp.mpf(16) / 17) / (mp.mpf(8) / 9)))
    dev = {f: rows[f]["W"][i16] - rows[f]["W"][i8] - pred for f in FIELDS}
    r4 = all(abs(x) <= 0.2 for x in dev.values())
    print(f"R4 log10 b0(16) - log10 b0(8) - N log10(v16/v8) [pred {pred:.2f}]: "
          + " ".join(f"{f} {x:+.2f}" for f, x in dev.items()) + f"  -> {'OK' if r4 else 'BAD'}")
    rep["R4"] = {"pred": pred, "dev": dev, "ok": r4}
    if o.out:
        with open(o.out, "w") as fh:
            json.dump(rep, fh, indent=1)


if __name__ == "__main__":
    main()
