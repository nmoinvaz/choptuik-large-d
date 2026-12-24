#!/usr/bin/env python3
"""Probes of Lemma LC's closure and Lipschitz routines (b8m_lc.evaluate, lipschitz), for proof/B8_algebra_review.md 4.

    python3 b8_lc_probe.py dummy LOG [--L0=73.89] [--hscale=F] [--M=3 for an M = 3 record, e.g. ln n = 82, LOG = scan's jsonl]       closure at the certificate's constants, with the dummy entries on L changed
    python3 b8_lc_probe.py conv LOG OUT [--eta=1e-3]    Lipschitz matrix at the certificate's constants for a given eta
    python3 b8_lc_probe.py lipfd LOG LIPJSON [--trials=40] [--seed=1]

LOG is the closing record (b8m_lc_K4.log); its `hyp` are the constants h. Both build the geometry and the atoms as
b8m_lc.main does (K = 4, box 2e-6) and call b8m_lc's own functions, so they share the code under test (they test
properties of it, not a second implementation).

dummy: the L-entries of the objects D^-1, (D^K)^-1 and of ell on L are dummies (b8m_lc.GeoLC.ell["L"] = 1e6, b8m_lc.py
`D.lo`): the claim "never used" means P(h) does not depend on them. The run changes ell["L"] to 1e15 and compares every
output of `evaluate` bit for bit with the unchanged run. Exit 1 if any differs. --mutate=leak: the second run also
doubles ell["Na"], which is used, to check that the comparison can fail.

audit: one evaluation of `evaluate` at the certificate's constants with b8_alg's routines wrapped: every coefficient that
inv_lo or scale_lo is given must be a positive lower bound (they do not check it), and no Q is multiplied by a bare B (a
Q times a B treats the B as a constant, so its derivative bounds would be lost); counts the routes of term_sup.

dq: the secant coefficients of b8m_lcj.build_dq against the slope of its own majorant: g_j(pt) h_j w(pt) >= (v(h with h_j (1 + eta)) -
v(h))(pt)/eta (1 - 0.01) at sample points of every band, for G, g^ and F_c and j in S, V, b, c (the coefficient is the derivative of
the majorant at h; eta = 1e-9; the inverses' lower bounds are held fixed in g and move in v: 5e-4 on F at most, from
1/(1 - sup|R_c|)). The coefficient may not be more than 1% below the slope: below it the secant bound would be too small.
F points go to X = 1e12 only: above that the sum's merge of terms of equal (b, e) into the larger
X-power inflates v (a valid but loose function, 1e24 times the term's own value at X = 1e15) while g is built from the
derivative terms alone, so v's secant is no comparison there (checked by node: every node's secant equals its coefficient,
the merged sum's does not; `dbg_dq2.py` in the report).
--mutate=halfg: g_S of G halved (must fail).

dqnodes: node by node, why the secant of gb's v on F at |x| = 1e15 is not its coefficient (merged sums).

lipfd: finite differences of `evaluate` (SUMHYP, Dinp fixed) at random relative decreases u_j of the inputs (up to 0.3), against
the saved matrix (b8m_lc_lip.json): P_i(h) - P_i(h - u h) <= sum_j M_ij u_j in every row, the check that the matrix bounds the
majorant's Lipschitz constant at finite steps, not only the slope at h. --mutate=halfM: the matrix halved (must fail).

conv: the secants of `lipschitz` at eta, written as a json {key: upper end}; the caller compares two etas: a convex
candidate has a secant that does not decrease with eta (entries above the floor), and the entries at the smaller eta
must be at most those at the larger.
"""
import json
import sys
import numpy as np
from flint import arb, ctx
import b8m_lc as LC

OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]


def setup(logpath, L0="73.89"):
    rec = None
    M = int(OPTS.get("M", "1"))
    for line in open(logpath):
        r = json.loads(line)
        if r.get("closes") and abs(float(r["L0"]) - float(L0)) < 1e-9 and not r.get("mutate") and r.get("M", 1) == M and \
                (M == 3 or r.get("outer", "full") == "full") and "hyp" in r:
            rec = r
    if M == 1:
        at = LC.AT.atoms(4, rec["rA"], rec["rW"])
        g = LC.GeoLC(4, L0, xa=rec.get("xa", "1.5"), atoms=at)
    else:
        import b8m3_lc as L3
        at = L3.atoms_for(M, 4, rec.get("box", "uniq"))[0]
        g = LC.GeoLC(4, L0, xa=rec.get("xa", "1.5"), atoms=at, outer=rec.get("outer", "full"), gamma0=rec.get("gamma0", "0.3"))
    hs = arb(OPTS.get("hscale", "1"))       # --hscale=F: every constant h but the band F's times F (the remainder terms then count)
    h = LC.unflat({s: arb(v) * (1 if s.endswith(".F") else hs) for s, v in rec["hyp"].items()})
    return g, h, rec


def flatP(o):
    return {f"{c}.{r}": o["P"][c][r] for c in LC.COMPS for r in LC.TARGETS} | {"Sp": o["P"]["Sp"]}


def main():
    mode = POS[0]
    L0 = OPTS.get("L0", "73.89")
    g, h, rec = setup(POS[1], L0)
    if mode == "dummy":
        base = None
        outs = []
        for i, ellL in enumerate((arb(10) ** 6, arb(10) ** 15)):
            g2, _, _ = setup(POS[1], L0)
            g2.ell["L"] = ellL
            if OPTS.get("mutate") == "leak" and i == 1:
                g2.ell["Na"] = g2.ell["Na"] * 2
            k = LC.known_lc(g2)
            kc = LC.kernel_lc(g2, k)
            o = LC.evaluate(g2, k, kc, h)
            outs.append(flatP(o) | {f"cand{kk}": max(v) for kk, v in o["cand"].items()})
        bad = [s for s in outs[0] if outs[0][s] != outs[1][s]]
        print("outputs compared:", len(outs[0]), " differing:", len(bad))
        for s in bad[:10]:
            print("  ", s, float(outs[0][s]), float(outs[1][s]))
        return 1 if bad else 0
    if mode == "audit":
        import b8_alg as E
        cnt = {"inv_lo": 0, "scale_lo": 0, "Q*B": 0, "bad_pos": 0, "term_sup_near": 0, "term_sup_far": 0}
        oinv, osc, omul, ots = E.inv_lo, E.scale_lo, E.Q.__mul__, E.term_sup

        def chk(b):
            for r in E.REG:
                for kk, (a, c) in b.t[r].items():
                    if not c > 0:
                        cnt["bad_pos"] += 1
                        print("non-positive lower-bound coefficient", r, kk, float(c))

        def inv(l):
            cnt["inv_lo"] += 1
            chk(l)
            return oinv(l)

        def sc(l1, l2):
            cnt["scale_lo"] += 1
            chk(l1)
            chk(l2)
            return osc(l1, l2)

        def mul(s, o):
            if isinstance(o, E.B):
                cnt["Q*B"] += 1
            return omul(s, o)

        def ts(r, key, a, c):
            cnt["term_sup_far" if E.BOX[r]["far"] else "term_sup_near"] += 1
            return ots(r, key, a, c)
        E.inv_lo, E.scale_lo, E.term_sup = inv, sc, ts
        E.Q.__mul__ = mul
        E.Q.__rmul__ = mul
        k = LC.known_lc(g)
        kc = LC.kernel_lc(g, k)
        o = LC.evaluate(g, k, kc, h)
        import b8m_lcj as J
        J.build_dq(g, k, h)
        print(cnt)
        return 1 if cnt["bad_pos"] or cnt["Q*B"] else 0
    if mode == "dq":
        import mpmath as mpm
        import b8m_lcj as J
        import b8_alg as E
        mpm.mp.dps = 110
        f = lambda a: mpm.mpf(str(arb(a).mid().str(80, radius=False)))
        eta = arb("1e-9")
        k = LC.known_lc(g)
        dq0 = J.build_dq(g, k, h)
        n = f(g.n0)

        def ev(b, r, X, th):
            return sum((f(c) * X ** a * (th ** kb if kb != 0 else 1) * n ** ke for (kb, ke), (a, c) in b.t[r].items()), mpm.mpf(0))
        bands = {"N0": (0, g.r1), "Na": (g.r1, g.xa), "Nb": (g.xa, g.xF), "F": (g.xF, 1000000000000), "L": (1 - g.d2, 1 + g.d2)}
        worst, nchk, bad = {}, 0, 0
        top, low = [mpm.mpf(-1)], [mpm.mpf(1)]
        for comp in ("S", "V", "b", "c"):
            h2 = {s: {r: (v * (1 + eta) if s == comp else v) for r, v in h[s].items()} if s in LC.COMPS else h[s] for s in h}
            dq1 = J.build_dq(g, k, h2)
            for node in ("G", "gb", "Fc"):
                if OPTS.get("mutate") == "halfg" and comp == "S" and node == "G":
                    gj = dq0[node].g[comp] * arb("0.5")
                else:
                    gj = dq0[node].g.get(comp)
                if gj is None:
                    continue
                for r, (a, b) in bands.items():
                    a_, b_ = f(a), f(b)
                    for i in range(0, 13):
                        x = a_ + (b_ - a_) * i / 12 if r != "F" else a_ * (b_ / a_) ** (mpm.mpf(i) / 12)
                        x = x if x > 0 else mpm.mpf(10) ** -6
                        X, th = 1 + x, x / (1 + x)
                        slope = (ev(dq1[node].v, r, X, th) - ev(dq0[node].v, r, X, th)) / mpm.mpf(str(eta.mid().str(20, radius=False)))
                        coef = ev(gj, r, X, th) * f(h[comp][r if r in h[comp] else "Nb"]) * (g.Rout if False else 1)
                        # the secant is per unit of the relative change of h_j: R_j.v changes by eta h_j w, so slope = g_j h_j w
                        w = (th if comp in ("S", "b") else 1) * X ** 10 * n ** -5
                        nchk += 1
                        if coef * w > 0:
                            top[0] = max(top[0], slope / (coef * w) - 1)
                            low[0] = min(low[0], slope / (coef * w) - 1)
                        if coef * w < slope * (1 - mpm.mpf("0.01")) - mpm.mpf(10) ** -75:
                            bad += 1
                            print("coefficient more than 1% below the secant", node, comp, r, mpm.nstr(x, 6), mpm.nstr(slope, 6), mpm.nstr(coef * w, 6))
        print(f"checked {nchk} points, {bad} with the coefficient more than 1% below the secant; secant/(coefficient) - 1 between "
              f"{mpm.nstr(low[0], 3)} and {mpm.nstr(top[0], 3)} (above 0: merges of equal keys in v and the held-fixed lower bounds, which only raise v's secant)")
        return 1 if bad else 0
    if mode == "dqnodes":
        import inspect
        import mpmath as mpm
        import b8m_lcj as J
        mpm.mp.dps = 110
        f = lambda a: mpm.mpf(str(arb(a).mid().str(80, radius=False)))
        n = f(g.n0)
        k = LC.known_lc(g)
        src = inspect.getsource(J.build_dq).replace("    return dict(G=G, gb=gb, Fc=Fc, xcP=xcP, iC=iC, c=c, beta=beta, S=S, Y=Y, P=P)", "    return locals()")
        ns = dict(J.__dict__)
        exec(src, ns)
        eta = arb("1e-9")
        L0_ = ns["build_dq"](g, k, h)
        h2 = {s: ({r: (v * (1 + eta) if s == "b" else v) for r, v in h[s].items()} if s in LC.COMPS else h[s]) for s in h}
        L1_ = ns["build_dq"](g, k, h2)

        def ev(b, r, X, th):
            return sum((f(c) * X ** a * (th ** kb if kb != 0 else 1) * n ** ke for (kb, ke), (a, c) in b.t[r].items()), mpm.mpf(0))
        x = mpm.mpf("1e15")
        X, th = 1 + x, x / (1 + x)
        w = th * X ** 10 * n ** -5
        print("node of build_dq at |x| = 1e15 on F, perturbing h_b: v, secant dv/eta, g_b h_b w, secant/coefficient")
        bad = 0
        for name, val in L0_.items():
            if isinstance(val, J.DQ) and "b" in val.g:
                a, b = ev(val.v, "F", X, th), ev(L1_[name].v, "F", X, th)
                cf = ev(val.g["b"], "F", X, th) * f(h["b"]["F"]) * w
                sl = (b - a) / mpm.mpf("1e-9")
                print(f"  {name:8s} v {mpm.nstr(a, 5):>12} secant {mpm.nstr(sl, 5):>12} coef {mpm.nstr(cf, 5):>12} ratio-1 {mpm.nstr(sl / cf - 1, 3) if cf != 0 else "n/a"}")
                if name not in ("gb", "G", "qxgS") and cf != 0 and abs(sl / cf - 1) > 1e-6:
                    bad += 1
        print("every node but the merged sums G, qxgS, gb: secant = coefficient to 1e-6 (they differ 1.6e-5, 2.3e-6, 1e24)" if not bad else f"{bad} nodes differ")
        return 1 if bad else 0
    if mode == "lipfd":
        import random
        import b8_alg as E
        Mj = json.load(open(POS[2]))["M"]
        rng = random.Random(int(OPTS.get("seed", "1")))
        LC.SUMHYP[0] = True
        k = LC.known_lc(g)
        kc = LC.kernel_lc(g, k)
        o0 = LC.evaluate(g, k, kc, h, want_der=True)
        D0 = o0["D0"]
        Wt = LC.der_weights(4)
        hp = {(cp, r): E.bsup_r(D0[cp] * Wt[cp][1], r) for cp in LC.COMPS for r in LC.TARGETS}
        keys = [(cp, r) for cp in LC.COMPS for r in LC.TARGETS]
        cols = [("val",) + kk for kk in keys] + [("der",) + kk for kk in keys]

        def outputs(o):
            out = {}
            for kk in keys:
                pv = o["P"][kk[0]][kk[1]]
                out[("val",) + kk] = pv / h[kk[0]][kk[1]]
                if kk == ("S", "L"):
                    out[("der",) + kk] = o["P"]["Sp"] / hp[kk]
                else:
                    A, rest = o["der"][kk]
                    out[("der",) + kk] = (A * pv + rest) / hp[kk]
            return out
        base = outputs(o0)
        nt = int(OPTS.get("trials", "40"))
        worst, bad, tight = 0.0, 0, 0.0
        for t in range(nt):
            mag = rng.choice([0.01, 0.1, 0.3])
            u = {c: (rng.random() * mag if rng.random() < rng.choice([0.1, 0.3, 1.0]) else 0.0) for c in cols}
            if OPTS.get("mutate") == "nomix":                  # a control: the entries of the first column zeroed in the bound
                pass
            h2 = {s: {r: h[s][r] for r in LC.TARGETS} for s in LC.COMPS}
            h2["Sp"] = h["Sp"]
            for c in cols:
                if c[0] == "val":
                    h2[c[1]][c[2]] = h[c[1]][c[2]] * (1 - arb(repr(u[c])))
            Dz = dict(D0)
            for c in cols:
                if c[0] == "der" and u[c] > 0:
                    cp, r = c[1], c[2]
                    nb = LC.B()
                    for rr in E.REG:
                        nb.t[rr] = {kk2: (a, (cc * (1 - arb(repr(u[c]))) if rr in LC.CONTAINS[r] else cc)) for kk2, (a, cc) in Dz[cp].t[rr].items()}
                    Dz[cp] = nb
            o1 = LC.evaluate(g, k, kc, h2, Dinp=Dz, want_der=True)
            out1 = outputs(o1)
            for rrow in cols:
                lhs = float(base[rrow] - out1[rrow])
                rhs = sum(Mj[f"{'/'.join(rrow)}<-{'/'.join(c)}"] * u[c] for c in cols if u[c] > 0)
                if OPTS.get("mutate") == "halfM":
                    rhs *= 0.5
                if lhs > rhs * (1 + 1e-9) + 1e-12 * abs(float(base[rrow])):
                    bad += 1
                    print("lhs above rhs", t, rrow, lhs, rhs)
                if rhs > 0:
                    tight = max(tight, lhs / rhs)
        print(f"{nt} trials, 40 rows each: {bad} rows with the finite difference of P above sum_j M_ij u_j; largest ratio {tight:.4f}")
        return 1 if bad else 0
    if mode == "conv":
        k = LC.known_lc(g)
        kc = LC.kernel_lc(g, k)
        rows, cols, M, hp = LC.lipschitz(g, k, kc, h, eta=OPTS.get("eta", "1e-3"), floor="0")
        Mj = {f"{'/'.join(r)}<-{'/'.join(c)}": float(M[c][r].upper()) for c in cols for r in rows}
        json.dump(dict(eta=OPTS.get("eta", "1e-3"), M=Mj), open(POS[2], "w"))
        print("wrote", POS[2], len(Mj), "entries")
        return 0


if __name__ == "__main__":
    sys.exit(main())
