#!/usr/bin/env python3
"""second_box_reach_361.py CENTRE.json ... J M [--high0=0.6519] [--nodes=1,2,3 --e0=1/2000 --ell=2,3,4]: how large an e = 1/(D - 2) nk_box.py can reach with the
block (J, M) (#361, proof/A_all_second_box.md). A forecast, not a certificate.

At each center (any D; the solve need only be good to about 1e-10) it forms the block inverse and prints the largest column of 1 - X'F' among the block's and among
those next to it (j = J + 1), without the cut and rounding terms, and nk_point.py's bound of the columns j > J + 1,
(1/(2J + 3) + e)(|c|^2/rho + d0 back/(J + 3)) + errf, errf = |X'A| (|op of the enclosed fields - op| + 1e-13 op + rem back) being its rounding allowance.
--high0=V: that bound at the first center must be V to 0.002, or it exits 1 (section 12 of A_all_second.md has 0.6519 at D = infinity); --mutate=noback drops
the second term and must fail.
--nodes: these centers (places in the list) are the K Chebyshev nodes of [0, --e0]; it prints their |Y_m| and |X_m| and nk_box.Box.ellipse's bounds on --ell.
The options of nk_point.py (--rho --Jc --Mc --M2 --dN --dL) apply; --M2 need not exceed M here."""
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
from nk_point import Exact, Matrices, Norms, Point, kw

t0 = time.time()
say = lambda *v: print(f"[{time.time() - t0:5.0f} s]", *v, flush=True)
e_of = lambda d: Fraction(0) if d == "inf" else 1 / (Fraction(d) - 2)


def columns(pt, mt, X):
    """the column sums of 1 - X F' from the matrices alone, in chunks"""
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
    Zc = np.abs(H).sum(0)
    out = np.nonzero(~inb)[0]
    for i in range(0, len(out), 4000):
        Zc += np.abs(V[out[i:i + 4000]]).sum(0)
    return float(Zc[:-1][inside].max()), float(Zc[:-1][~inside].max())


def main():
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    files, J, M = a[:-2], int(a[-2]), int(a[-1])
    fr = Fraction(kw.get("rho", "41/1024"))
    nodes = [int(v) for v in kw["nodes"].split(",")] if "nodes" in kw else []
    kept, high_first = {}, None
    for i, f in enumerate(files):
        D = json.load(open(f))["D"]
        e = e_of(D)
        pt = Point(ball(e), fr, J, M, say)
        full, w, Eh = pt.load(f)
        pt.defect(pt.real(full), w, Eh, True, 5)        # E solved again: a loose center's E is stale, and errf multiplies its error by |X'A|
        pt.st.derivative_fields()
        mt = Matrices(pt.st, J, pt.M2, pt.Lm, pt.N1, pt.tol)
        X = pt.inverse(mt)
        block, beside = columns(pt, mt, X)
        far = Norms(mt, extra=True)
        back = 0.0 if kw.get("mutate") == "noback" else far.d0 * far.back / (J + 3)
        inb = (mt.jr <= J) & (abs(mt.mr) <= M)
        wt = np.ones(len(mt.jr))
        wt[inb] = (np.abs(X).sum(0) * (1 + 1e-10))[: pt.n]
        XA = max(1 / np.sqrt(1 + (mt.w0 * 0.999999) ** 2) + float(e), float((wt * mt.ar).max()))
        plain = Norms(mt)
        errf = XA * (abs(far.op - plain.op) + plain.op * 1e-13 + mt.rem * plain.back)
        high = (1 / (2 * J + 3) + float(e)) * (far.n["c"] ** 2 / pt.rf + back) + errf if far.q < 1 else np.inf
        high_first = high if high_first is None else high_first
        say(f"centre {i}: D {D} e {float(e):.4e} |X'| {np.abs(X).sum(0).max():.3e} omega {float(pt.w):.15f}; block {block:.4f}, next {beside:.4f}, high {high:.4f} (errf {errf:.4f}, |X'A| {XA:.3e})")
        if i in nodes:
            kept[i] = dict(e=e, Y=pt.Ya, w=pt.w, Eh=pt.st.Eh.rows(), X=X)
        del mt
    if nodes:
        e0 = Fraction(kw["e0"])
        S = [kept[i] for i in nodes]
        K = len(S)
        c, h = e0 / 2, e0 / 2
        T = arb_mat([cheb(ball((q["e"] - c) / h), K) for q in S]).inv()
        Yc = [[[sum((v * T[m, k] for k, v in enumerate(z)), Z0).mid() for z in zip(*r)] for r in zip(*[q["Y"] for q in S])] for m in range(K)]
        wc = [sum((q["w"] * T[m, k] for k, q in enumerate(S)), arb(0)).mid() for m in range(K)]
        nX = np.array([np.abs(sum(float(T[m, k].mid()) * q["X"] for k, q in enumerate(S))).sum(0).max() for m in range(K)])
        aY = np.array([[[abs(complex(v)) for v in r] for r in y] for y in Yc])
        say("Chebyshev coefficients on [0, e0]: |w_m|", " ".join(f"{abs(float(v)):.1e}" for v in wc))
        say("|Y_m|", " ".join(f"{v:.2e}" for v in aY.sum((1, 2))), "  |X_m|", " ".join(f"{v:.2e}" for v in nX))
        box = nk_box.Box(Fraction(0), e0, K, ".", J, M)
        box.aY, box.aw, box.nX = aY, np.array([abs(float(v)) for v in wc]), nX
        at_c = lambda s: [sum((v * t for v, t in zip(z, cheb(ball(s), K))), Z0).mid() for z in zip(*[sum(Yc[m], []) for m in range(K)])]
        mid, width = at_c(Fraction(0)), len(Yc[0][0])
        Y = [mid[j:j + width] for j in range(0, len(mid), width)]
        pt = Point(ball(c), fr, J, M, say)
        Eh = Fld.of([[sum((v * t for v, t in zip(z, lw)), Z0).mid() for z in zip(*r)] for lw in [[arb(float(v.mid())) for v in (T.transpose() * arb_mat([[x] for x in cheb(arb(0), K)])).entries()]] for r in zip(*[q["Eh"] for q in S])], pt.L)
        pt.defect(Y, sum((v * t for v, t in zip(wc, cheb(arb(0), K))), arb(0)).mid(), Eh, True, 5)
        pt.st.derivative_fields()
        ex = Exact(pt.st)
        ells = [float(v) for v in kw.get("ell", "1.5,2,3,4,5,6,8,10").split(",")]
        B = [box.ellipse(ex, SimpleNamespace(e0=float(pt.e), rf=pt.rf, w0=float(pt.w)), R) for R in ells]
        say("ellipses:", " ".join(f"{R:g}: {b[0]:.1e}, {b[1]:.1e};" for R, b in zip(ells, B)))
    if "high0" in kw and not abs(high_first - float(kw["high0"])) < 0.002:
        say(f"FAIL: high at the first center is {high_first:.4f}, not {kw['high0']}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
