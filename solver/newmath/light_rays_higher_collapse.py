#!/usr/bin/env python3
"""light_rays_higher_collapse.py: do the curves of most turns against D fall together in D or in k/(D-2)? (notes/LIGHT_RAYS_HIGHER.md)

    light_rays_higher_collapse.py [--out=light_rays_higher_collapse.csv]   reads light_rays_higher_turns.csv (solutions 2, 3, 4, 6, from
                                                                 `light_rays_higher.py mergeturns`) and light_rays_turns.csv (solution 1), takes each solution's
                                                                 falling branch (the largest set of the highest D that never rises by more than 0.02), and at
                                                                 each level of turns in the range every solution covers reads the D where its curve crosses it
                                                                 (linear in D).  Writes one row per level: each solution's D and k/(D-2), and the spread
                                                                 (max - min) / mean of the D's and of the k/(D-2)'s; the last rows give the median and the
                                                                 largest spread over the levels
    light_rays_higher_collapse.py --selftest [--mutate=swap]   planted curves that fall together exactly in D, then exactly in k/(D-2): each
                                                                 must come out with the spread 0 in its own coordinate and a spread above 0.15 in the other;
                                                                 exit 1 otherwise (--mutate=swap moves one planted curve by 10 % in its coordinate: the check must exit 1)
Needs only numpy.  The levels of turns are `level_7` of `light_rays_check.py turns`, which jitters by 1e-3 (its bar is 0.01).
"""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
TURNS, SOL1 = os.path.join(HERE, "light_rays_higher_turns.csv"), os.path.join(HERE, "light_rays_turns.csv")
OUT = KW.get("out", os.path.join(HERE, "light_rays_higher_collapse.csv"))
COLS = ["k", "level", "D", "k_over_Dm2"]


def curves():
    """{k: [(D, level_7)]} sorted by D; solution 1 takes, at each D, the state with the most nodes in x"""
    C = {}
    for r in csv.DictReader(open(TURNS)):
        C.setdefault(int(r["solution"]), set()).add((float(r["D"]), float(r["level_7"])))
    best = {}
    for r in csv.DictReader(open(SOL1)):
        if r["state"] not in ("flat", "ring"):
            nq = int(r["state"].rsplit("_nq", 1)[1]); D = round(float(r["D"]), 4)
            if nq > best.get(D, (0, 0))[0]:
                best[D] = (nq, float(r["level_7"]))
    C[1] = {(D, t) for D, (_, t) in best.items()}
    return {k: sorted(v) for k, v in sorted(C.items())}


def falling(pts, rise=0.02):
    """the points from the highest D downward that stay a falling curve: going down in D the turns may not drop by more than `rise`"""
    out = [pts[-1]]
    for D, t in pts[-2::-1]:
        if t < out[-1][1] - rise:
            break
        out.append((D, t))
    return out[::-1]


def crossing(pts, level):
    """the D where the falling curve passes `level`, linear in D between neighbors; None outside the curve"""
    for (d0, t0), (d1, t1) in zip(pts, pts[1:]):
        if (t0 - level) * (t1 - level) <= 0 and t0 != t1:
            return d0 + (level - t0) * (d1 - d0) / (t1 - t0)
    return None


def spread(v):
    v = np.asarray(v, float)
    return float((v.max() - v.min()) / v.mean())


def collapse(C, step=0.05):
    """rows [k, level, D, k/(D-2)] per solution and level, and the spreads per level"""
    F = {k: falling(p) for k, p in C.items()}
    F = {k: p for k, p in F.items() if len(p) > 1}
    lo = max(min(t for _, t in p) for p in F.values()); hi = min(max(t for _, t in p) for p in F.values())
    levels = np.arange(np.ceil(lo / step) * step, hi + 1e-9, step)
    rows, spr = [], []
    for L in levels:
        D = {k: crossing(p, L) for k, p in F.items()}
        if any(v is None for v in D.values()):
            continue
        s = {k: k / (D[k] - 2) for k in D}
        rows += [[k, f"{L:.2f}", f"{D[k]:.4f}", f"{s[k]:.4f}"] for k in D]
        spr.append((float(L), spread(list(D.values())), spread(list(s.values())), spread([(D[k] - 2) / np.sqrt(k) for k in D])))
    return F, rows, spr


def single(C, F):
    """one row per solution with a single point (a lone D): its D, and where each other solution's curve reaches its turns; the spreads over all of them"""
    out = []
    for k, p in C.items():
        if k in F:
            continue
        D0, L = falling(p)[0]; D = {j: crossing(q, L) for j, q in F.items()}; D[k] = D0
        ok = {j: v for j, v in D.items() if v is not None}
        out.append((k, L, ok, spread(list(ok.values())), spread([j / (v - 2) for j, v in ok.items()])))
    return out


def selftest():
    mut = KW.get("mutate") == "swap"; bad = []
    ks = [1, 2, 3, 4, 6]; Ds = np.linspace(4, 14, 80)
    for name in ("D", "k/(D-2)"):
        S = np.linspace(0.45, 0.12, 80)
        C = {k: [(float(x), float(2.0 / (x - 3))) for x in Ds] if name == "D" else [(float(2 + k / v), float(2.0 * v)) for v in S] for k in ks}
        if mut:
            C[3] = [(x * 1.1 if name == "D" else 2 + (x - 2) * 1.1, t) for x, t in C[3]]
        _, _, spr = collapse(C)
        a, b = np.median([s[1] for s in spr]), np.median([s[2] for s in spr])
        own, other = (a, b) if name == "D" else (b, a)
        ok = own < 0.02 and other > 0.15
        print(f"planted in {name}: median spread in D {a:.4f}, in k/(D-2) {b:.4f}: {'ok' if ok else 'FAIL'}")
        if not ok:
            bad.append(name)
    sys.exit(1 if bad else 0)


def main():
    C = curves(); F, rows, spr = collapse(C); one = single(C, F)
    for k, p in F.items():
        print(f"solution {k}: {len(p)} points on the falling branch, D {p[0][0]:.4g} to {p[-1][0]:.4g}, turns {p[0][1]:.3f} to {p[-1][1]:.3f}")
    with open(OUT, "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n"); w.writerow(COLS); w.writerows(rows)
        w.writerow([]); w.writerow(["level", "spread_D", "spread_k_over_Dm2", "spread_Dm2_over_sqrt_k_post_hoc"]); w.writerows([[f"{a:.2f}", f"{b:.4f}", f"{c:.4f}", f"{d:.4f}"] for a, b, c, d in spr])
    for k, L, ok, a, b in one:
        print(f"solution {k} alone, {L:.3f} turns at D {ok[k]:.3f}: the others reach it at " + ", ".join(f"{j}: {v:.3f}" for j, v in ok.items() if j != k)
              + f"; spread in D {a:.3f}, in k/(D-2) {b:.3f}")
    with open(OUT, "a", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        if one:
            w.writerow([]); w.writerow(["alone", "level", "k", "D", "k_over_Dm2", "spread_D", "spread_k_over_Dm2"])
            w.writerows([[k, f"{L:.3f}", j, f"{v:.4f}", f"{j / (v - 2):.4f}", f"{a:.4f}", f"{b:.4f}"] for k, L, ok, a, b in one for j, v in ok.items()])
    if spr:
        print(f"{len(spr)} levels {spr[0][0]:.2f} to {spr[-1][0]:.2f}: spread in D median {np.median([s[1] for s in spr]):.3f} largest {max(s[1] for s in spr):.3f}; "
              f"in k/(D-2) median {np.median([s[2] for s in spr]):.3f} largest {max(s[2] for s in spr):.3f}; "
              f"in (D-2)/sqrt(k), chosen after seeing the data, median {np.median([s[3] for s in spr]):.3f} largest {max(s[3] for s in spr):.3f}")
    else:
        print("no level is covered by every solution")


if __name__ == "__main__":
    selftest() if "selftest" in KW else main()
