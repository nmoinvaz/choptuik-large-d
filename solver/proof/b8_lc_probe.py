#!/usr/bin/env python3
"""Probes of Lemma LC's closure and Lipschitz routines (b8m_lc.evaluate, lipschitz), for proof/B8_algebra_review.md 4.

    python3 b8_lc_probe.py dummy LOG [--L0=73.89] [--hscale=F]       closure at the certificate's constants, with the dummy entries on L changed
    python3 b8_lc_probe.py conv LOG OUT [--eta=1e-3]    Lipschitz matrix at the certificate's constants for a given eta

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
    for line in open(logpath):
        r = json.loads(line)
        if r.get("closes") and abs(r["L0"] - float(L0)) < 1e-9 and not r.get("mutate") and r.get("outer", "full") == "full":
            rec = r
    at = LC.AT.atoms(4, rec["rA"], rec["rW"])
    g = LC.GeoLC(4, L0, xa=rec.get("xa", "1.5"), atoms=at)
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
        print(cnt)
        return 1 if cnt["bad_pos"] or cnt["Q*B"] else 0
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
