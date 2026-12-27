#!/usr/bin/env python3
"""second_box_forecast_361.py CENTRE.json ... J M --sets=0,1,2/0,1 --test=D,D --e0=1/10000: a forecast of nk_box.py from a few solved centres (#361, proof/A_all_second_box.md).

Each CENTRE is a saved centre of nk_point.py (its D is read from the file; "inf" is e = 0). Its block inverse is formed here, in memory. A set of --sets names the centres
(by their place in the list) through which xbar(e), Eh(e) and X'(e) are interpolated as polynomials in e. At every D of --test it prints what a sample of nk_box.py would see:
X'F (the same column-sum bound as nk_point.bounds) and the largest column of 1 - X'F' among j <= J + 1, |mu| <= M2, without the cut and rounding terms, which do not come
from the interpolation. It then takes the Chebyshev coefficients of the set on [0, --e0], runs nk_box.Box.ellipse on them for the ellipses of --ell, and prints the number
of samples N at which nk_box.py's `between` would give a near column below --zmax and X'F below --rmax.
The options of nk_point.py (--rho --Jc --Mc --M2 --dN --dL) apply; a small --M2 (61) keeps the matrices small. Not a certificate."""
import json
import sys
import time
from fractions import Fraction
from types import SimpleNamespace

import numpy as np
from flint import arb, arb_mat

import nk_box
from nk_box import ball, cheb
from nk_fixed import Fld, Z0
from nk_point import Exact, Matrices, Point, kw

t0 = time.time()
say = lambda *v: print(f"[{time.time() - t0:5.0f} s]", *v, flush=True)
e_of = lambda d: Fraction(0) if d == "inf" else 1 / (Fraction(d) - 2)


def lagrange(es, e):
    return [float(np.prod([float((e - b) / (a - b)) for b in es if b != a])) for a in es]


def combine(rows, weights):
    """sum of the lists of rows of acb with float weights"""
    w = [arb(v) for v in weights]
    return [[sum((v * c for v, c in zip(q, w)), Z0).mid() for q in zip(*r)] for r in zip(*rows)]


def columns(pt, mt, X):
    """nk_point.Point.bounds' column sums of 1 - X F' from the matrices alone"""
    jj, mc = mt.cols
    J, M, n, half = pt.J, pt.M, pt.n, pt.half
    inside = (jj <= J) & (mc <= M)
    inb = (mt.jr <= J) & (abs(mt.mr) <= M)
    V = mt.V
    Vin = -V[inb]
    idx = np.array([half[(int(x), int(y))] for x, y in zip(jj[inside], mc[inside])])
    ci = np.nonzero(inside)[0]
    Vin[idx, ci] += 1
    H = X[:, :n] @ Vin
    H[:, np.nonzero((jj == 0) & (mc == 1))[0]] += X[:, n:n + 1]
    H[idx, ci] -= 1
    H[n, -1] -= 1
    Zc = np.abs(H).sum(0) + np.abs(V[~inb]).sum(0)
    return float(Zc[:-1][inside].max()), float(Zc[:-1][~inside].max()), float(Zc[-1])


def main():
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    files, J, M = a[:-2], int(a[-2]), int(a[-1])
    fr = Fraction(kw.get("rho", "41/1024"))
    e0 = Fraction(kw["e0"])
    zmax, rmax = float(kw.get("zmax", 0.85)), float(kw.get("rmax", 1e-15))
    nodes = []
    for f in files:
        D = json.load(open(f))["D"]
        e = e_of(D)
        pt = Point(ball(e), fr, J, M, say)
        full, w, Eh = pt.load(f)
        pt.defect(pt.real(full), w, Eh)
        pt.st.derivative_fields()
        X = pt.inverse(Matrices(pt.st, J, M, max(M + 14, 41), J + 6, 1e-3))
        Eh = pt.st.Eh.rows() if e else [[Z0] * (2 * pt.L + 1) for _ in range(pt.N + 1)]
        nodes.append(dict(e=e, D=D, Y=pt.Ya, w=pt.w, Eh=Eh, X=X, Xn=np.abs(X).sum(0).max()))
        say(f"centre {len(nodes) - 1}: D {D} e {float(e):.4e} |X'| {nodes[-1]['Xn']:.3e} omega {float(pt.w):.15f}")
    n0 = nodes[0]
    for i, q in enumerate(nodes[1:], 1):
        say(f"|X'_{i} - X'_0| / |X'_0| = {np.abs(q['X'] - n0['X']).sum(0).max() / n0['Xn']:.3e} at e - e_0 = {float(q['e'] - n0['e']):.3e}")
    ells = [float(v) for v in kw.get("ell", "3,4,5,6,8,10,12,14,17,20").split(",")]
    for group in kw["sets"].split("/"):
        ids = [int(v) for v in group.split(",")]
        S = [nodes[i] for i in ids]
        es = [q["e"] for q in S]
        K = len(S)
        say(f"set {group}: K {K}, D {', '.join(str(q['D'])[:12] for q in S)}")
        for D in kw.get("test", "").split(","):
            if not D:
                continue
            e = e_of(D)
            lw = lagrange(es, e)
            pt = Point(ball(e), fr, J, M, say)
            Y = combine([q["Y"] for q in S], lw)
            w = sum((q["w"] * arb(c) for q, c in zip(S, lw)), arb(0)).mid()
            Eh = Fld.of(combine([q["Eh"] for q in S], lw), pt.L)
            pt.defect(Y, w, Eh, True, 5)
            pt.st.derivative_fields()
            X = sum(q["X"] * c for q, c in zip(S, lw))
            col = np.abs(X).sum(0)
            Xn = float(col.max())
            out = float(sum((abs(v) for j, p in enumerate(pt.r) for i, v in enumerate(p) if j > pt.Jc or abs(i - pt.L) > pt.Mc), arb(0)).abs_upper())
            out += float(sum((abs(v) for j, p in enumerate(pt.big) for i, v in enumerate(p) if j > J or abs(i - pt.Mc) > M), arb(0)).abs_upper())
            F = np.array([float(abs(z).abs_upper()) for z in pt.inblock()])
            R = float((col[:pt.n] * F).sum()) + out + pt.st.AG.e * Xn
            line = f"  test D {D}: |F| block {F.sum():.1e}, outside {out:.1e}; X'F {R:.2e}"
            if "nocolumns" not in kw:
                mt = Matrices(pt.st, J, pt.M2, pt.Lm, pt.N1, pt.tol)
                inside, outside, zw = columns(pt, mt, X)
                line += f"; columns: block {inside:.4f}, next {outside:.4f}, w {zw:.1e}"
                if kw.get("exact") == "1":
                    mine = columns(pt, mt, pt.inverse(mt))
                    line += f" (with the inverse formed here: {mine[0]:.4f}, {mine[1]:.4f}, {mine[2]:.1e})"
            say(line)
        # Chebyshev coefficients on [0, e0] of the interpolating polynomial
        c, h = e0 / 2, e0 / 2
        pts = [ball((e - c) / h) for e in es]
        T = arb_mat([cheb(s, K) for s in pts]).inv()
        Yc = [[[sum((v * T[m, k] for k, v in enumerate(z)), Z0).mid() for z in zip(*r)] for r in zip(*[q["Y"] for q in S])] for m in range(K)]
        wc = [sum((q["w"] * T[m, k] for k, q in enumerate(S)), arb(0)).mid() for m in range(K)]
        Tf = np.array([[float(T[m, k].mid()) for k in range(K)] for m in range(K)])
        nX = np.array([np.abs(sum(Tf[m, k] * q["X"] for k, q in enumerate(S))).sum(0).max() for m in range(K)])
        aY = np.array([[[abs(complex(v)) for v in r] for r in y] for y in Yc])
        say("  Chebyshev coefficients on [0, e0]: |w_m|", " ".join(f"{abs(float(v)):.1e}" for v in wc))
        say("  |Y_m|", " ".join(f"{v:.2e}" for v in aY.sum((1, 2))), "  |X_m|", " ".join(f"{v:.2e}" for v in nX))
        box = nk_box.Box(Fraction(0), e0, K, ".", J, M)
        box.aY, box.aw, box.nX = aY, np.array([abs(float(v)) for v in wc]), nX
        lw = lagrange(es, c)
        pt = Point(ball(c), fr, J, M, say)
        pt.defect(combine([q["Y"] for q in S], lw), sum((q["w"] * arb(v) for q, v in zip(S, lw)), arb(0)).mid(), Fld.of(combine([q["Eh"] for q in S], lw), pt.L), True, 5)
        pt.st.derivative_fields()
        mt = SimpleNamespace(e0=float(pt.e), rf=pt.rf, w0=float(pt.w))
        ex = Exact(pt.st)
        B = [box.ellipse(ex, mt, R) for R in ells]
        say("  ellipses:", " ".join(f"{R:.0f}: {b[0]:.1e}, {b[1]:.1e};" for R, b in zip(ells, B)))
        for col, name, most, target in ((0, "near columns", float(kw.get("own", 0.66)), zmax), (1, "X'F", float(kw.get("ownR", 1e-16)), rmax)):
            for N in range(3, 80, 2):
                best = min(((most + 2 * b[col] * R ** -float(d) / (R - 1)) / np.cos(np.pi * d / (2 * N)) + 2 * b[col] * R ** -float(d) / (R - 1), R, d)
                           for R, b in zip(ells, B) for d in range(1, N))
                if best[0] <= target:
                    say(f"  {name}: {most:.3g} at the nodes, at most {target:.3g} on the box needs N {N} (ellipse {best[1]:.0f}, degree {best[2]}: {best[0]:.3g})")
                    break
            else:
                say(f"  {name}: no N below 80 reaches {target:.3g}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
