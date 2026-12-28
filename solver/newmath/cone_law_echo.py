#!/usr/bin/env python3
"""cone_law_echo.py: the growing rates of the echoing solutions at D = infinity as a chain (notes/CONNECTION_LAWS.md, 5).  A rate is fixed mod 2 i omega and mod conjugation.

  chain [--csv=FILE] [--mutate=mix]   solutions 4 to 10 of mode_field.csv: their k - 1 pairs, each used once, form one chain lam_1, lam_2, ... with even steps.  Bar: every step within
                                   6% of the solution's mean step.  Control: the same search with the imaginary parts permuted among the pairs of a solution
  limit [--mutate=turn]            the large-omega limit of the two smoothness conditions for a modulated center.  Must give 0, 1, 2; its chain is set beside the stored one (bar 10%)
--mutate: mix, the stored imaginary parts permuted; turn, the tail wave's quarter turn left out.  Exit 1 when a bar is missed.

limit: G(t) is the squared length of one echo on the limit curve (limit_next.py), th the distance of the center from its zigzag.  The center's amplitude and phase are modulated like
e^(lam tau); the rough wave born at the zigzag and the tail wave must cancel for both, on the path above the cone point and on the path below (s = +1, -1):
  row_s = (w^2/4 I(lam, 2) + T,  w lam/2 I(lam, 1) + i s (T - Z)),  I(lam, a) = int (t - th)^(lam - a) dG,  T = (w/2)^lam e^(i s pi lam/2),  Z = th^lam e^(i s pi lam),  det = 0."""
import csv
import itertools
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", "..")
from cone_law import KW, MUT, say
argv = sys.argv; sys.argv = sys.argv[:1]; sys.path.insert(0, os.path.join(ROOT, "solver/inner_conv")); import limit_next as L; sys.argv = argv


def stored():
    """{solution: (omega, [rates with 0 <= Im <= omega, the known 0, 1, 2 left out])}"""
    out = {}
    for r in csv.DictReader(open(os.path.join(ROOT, "solver/inner_conv/data/mode_field.csv"))):
        z = complex(float(r["rate_re"]), float(r["rate_im"])); k = int(r["solution"])
        if r["role"] == "spherical" and z.imag > 1e-3: out.setdefault(k, []).append(z)
    return {k: (L.STATES[k][0], v) for k, v in out.items() if k > 1}


def chain(w, v):
    """the chain with the most even steps that starts at the lowest rate, uses each pair once and takes the copy of each next pair (mod 2 i omega, conjugation) nearest to an even step;
    returns (largest deviation from the mean step over its size, the chain)"""
    v = sorted(v, key=lambda z: z.real); best = (math.inf, [])
    for a, b in itertools.permutations(range(len(v)), 2):
        ch, left = [v[a]], [z for i, z in enumerate(v) if i != a]; z = v[b]; ch.append(z); left.remove(z)
        while left:
            g = 2 * ch[-1] - ch[-2]; c = [(abs(y - g), i, y) for i, z in enumerate(left) for q in (z, z.conjugate()) for m in (-1, 0, 1, 2) for y in (q + 2j * w * m,)]; _, i, y = min(c); ch.append(y); left.pop(i)
        st = np.diff(ch); e = float(np.max(np.abs(st - st.mean())) / abs(st.mean()))
        if e < best[0] and st.mean().imag > 0: best = (e, ch)
    return best


def guess(ends, at, k):
    """first pair, mean step and last pair of solution k from the parabola in 1/omega through three solutions"""
    u, xs = 1 / L.STATES[k][0], [ends[i][0] for i in at]; f = lambda c: sum(ends[i][c] * math.prod((u - y) / (x - y) for y in xs if y != x) for i, x in zip(at, xs)); return f(1), f(2), f(1) + (k - 2) * f(2)


def chains():
    bad, rows, ends = 0, [], {}; rng = np.random.default_rng(1326); hit = tot = 0
    for k, (w, v) in sorted(stored().items()):
        if k < 4: continue
        if MUT == "mix": v = [complex(z.real, y) for z, y in zip(v, rng.permutation([z.imag for z in v]))]
        e, ch = chain(w, v); st = np.diff(ch).mean(); T = 2j * math.pi / st; rows.append([k, f"{w:.6f}", len(v), f"{st.real:.6f}", f"{st.imag:.6f}", f"{T.real:.6f}", f"{T.imag:.6f}", f"{e:.4f}"])
        bad += say(e < 0.06, f"solution {k:2d}: {len(v)} pairs, one chain from {ch[0]:.3f} to {ch[-1]:.3f}, mean step {st:.4f}, largest deviation {100 * e:.1f}% (bar 6%); 2 pi i/step = {T:.3f}")
        if k > 4 and MUT != "mix":
            y0 = np.array([z.imag for z in v])
            for _ in range(200 if k < 8 else 60):
                y = rng.permutation(y0)
                if not (y == y0).all(): hit += chain(w, [complex(z.real, a) for z, a in zip(v, y)])[0] < 0.06; tot += 1
        ends[k] = 1 / w, ch[0], st, ch[-1]
    if tot:
        bad += say(hit / tot < 0.05, f"control: with the imaginary parts permuted {hit} of {tot} sets of rates pass the bar"); off = max(abs(guess(ends, (5, 6, 7), k)[2] - ends[k][3]) for k in (8, 9, 10))
        bad += say(off < 0.05, f"first pair and mean step taken on in 1/omega from solutions 5, 6, 7 give the fastest pair of 8, 9, 10 within {off:.3f} (bar 0.05)")
        for k in (11, 12): z, t, e = guess(ends, (8, 9, 10), k); print(f"     forecast for solution {k}: {k - 1} pairs from {z:.3f} in steps of {t:.4f} to {e:.3f}")
    if "csv" in KW:
        with open(KW["csv"], "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([["solution", "omega", "pairs", "step_re", "step_im", "delay_re", "delay_im", "largest_deviation"]] + rows)
    return bad


X = np.arange(-45, 8, 0.02)


def limit():
    def side(th, s): t = np.exp(X + 0.4j * s); e = 1e-4; return (L.G(t * np.exp(e)) - L.G(t * np.exp(-e))) / (2 * e), np.log(t - th)
    def det(lam, w, th, g):
        def row(s):
            dG, ls = g[s]; I = lambda a: 0.02 * np.sum(np.exp((lam - a) * ls) * dG); T = np.exp(lam * (math.log(w / 2) + (1j * s * math.pi / 2 if MUT != "turn" else 0))); Z = np.exp(lam * (math.log(th) + 1j * s * math.pi))
            return w * w / 4 * I(2) + T, w * lam / 2 * I(1) + 1j * s * (T - Z)
        (a, b), (c, d) = row(1), row(-1); return (a * d - b * c) / w**3
    def root(z, *a):
        for _ in range(60):
            f = det(z, *a); dz = f / ((det(z + 1e-5, *a) - det(z - 1e-5, *a)) / 2e-5); z -= dz * min(1, 0.4 / abs(dz))
            if abs(dz) < 1e-10: return z
        return complex("nan")
    bad = 0; miss = []
    for k, (w, v) in sorted(stored().items()):
        if k < 5: continue
        th = L.STATES[k][1]; g = {s: side(th, s) for s in (1, -1)}; known = [root(z + 0.05, w, th, g) for z in (0j, 1 + 0j, 2 + 0j)]; e = max(abs(z - i) for i, z in enumerate(known)); a = chain(w, v)[1]; got = []
        for j in range(3): got.append(root(got[-1] + (got[-1] - got[-2] if j > 1 else 0.6 + 1.4j) if got else 2 + 1.5j, w, th, g))
        st, sg = np.diff(a).mean(), np.diff(got).mean(); miss.append(abs(sg / st - 1)); bad += e > 0.03
        print(f"     solution {k:2d}: 0, 1, 2 to {e:.3f}; chain {got[0]:.3f}, step {sg:.3f}; stored {a[0]:.3f}, step {st:.3f}; step off by {100 * miss[-1]:.0f}%")
    say(not bad, "0, 1 and 2 are roots within 0.03"); return bad + say(max(miss) < 0.1, f"the limit's step is the stored one within 10%: off by {100 * miss[0]:.0f}% at solution 5 and {100 * miss[-1]:.0f}% at 10")


if __name__ == "__main__":
    fs = {"chain": chains, "limit": limit}; bad = sum(int(fs[a]()) for a in ([a for a in sys.argv[1:] if not a.startswith("--")] or ["chain"])); print("PASS" if not bad else f"{bad} FAILED"); sys.exit(bool(bad))
