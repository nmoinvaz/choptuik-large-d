#!/usr/bin/env python3
"""Issue #366 review (proof/B8_arc_review.md): a second computation of B8's arc-mode closure P(h) < h, at the h of
b8m_scan.py rows, with the P2 review's mpmath-interval code (review_p2/p2_b8.py and its p2_alg.py, p2_atoms.py,
p2_formal-style recursion, p2_lc.py: its own formal series, atoms, bound algebra and Lemma K constants; nothing is
imported from solver/proof) and the arc geometry: the far region F is x_F <= |x| <= n^gamma, so its box has
rho <= rho_max = (1 + n_0^gamma)^2 / n_0, with gamma an exact rational (3/10) and d0 = 0 (c(0) = c^K(0)).

Checks per row: P(h) < h componentwise; P(h) and the kernel constants agree with the b8m_scan.py record within 1 %.

    python3 arc_p2b8.py --log=FILE --L0=14,16 [--gamma=3/10] [--out=FILE.json]      (from solver/proof/review_366)
    --gamma=33/100 is the control: the F box of a radius past the arc's bound must break the agreement (exit 3).
"""
import json
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "review_p2"))

from mpmath import iv, mp  # noqa: E402

import p2_atoms as AT  # noqa: E402
import p2_b8 as B  # noqa: E402
import p2_lc as LC  # noqa: E402
from p2_alg import R, Reg, up_iv, gt  # noqa: E402
from p2_common import PREC, hi as HI, lo as LO  # noqa: E402

OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
COMPS = ("V", "S", "b", "c")
KERNEL = ("sstar", "HF", "NF", "KF", "gF", "gN0", "gN1")


class GeoArc(B.GeoB8):
    """B8's regions with the far region cut at |x| = n^gamma (arc mode); every other box as in p2_b8.GeoB8"""

    def __init__(self, L0, gamma):
        super().__init__(L0)
        g = iv.mpf(gamma.numerator) / gamma.denominator
        self.Rout = iv.exp(g * self.L0)                 # n_0^gamma, with ln n_0 = L0 exactly
        if not HI(self.xF) < LO(self.Rout):
            raise ValueError("n_0^gamma below x_F: the far region is empty")
        self.rho_max = (1 + self.Rout) ** 2 / self.n0     # decreasing in n for 2 gamma < 1
        self.boxes["F"]["rho"] = up_iv(self.rho_max)
        Reg.set(self.boxes, self.n0)


def fval(v):
    return float(mp.make_mpf(v.v)) if isinstance(v, R) else float(HI(v))


def main():
    mp.prec = PREC
    gamma = Fraction(OPTS.get("gamma", "3/10"))
    rows = {}
    for line in open(OPTS["log"]):
        r = json.loads(line)
        if r.get("closes") and r.get("outer") == "arc":
            rows[r["L0"]] = r
    t0 = time.time()
    D, consts, rems = AT.atoms(4, "2e-6", "2e-6")
    LC.CONSTS.clear()
    LC.CONSTS.update(consts)
    print(f"atoms over the box ({time.time() - t0:.0f} s); structural entries removed, largest over the box: "
          f"{max(float(HI(v)) for v in rems.values()):.2e}", flush=True)
    allok, out = True, []
    for L in (float(v) for v in OPTS["L0"].split(",")):
        rec = rows[L]
        geo = GeoArc(repr(L), gamma)
        k = LC.known(geo, D, consts)
        kc = B.kernel(geo, k, D)
        h = {c: R(up_iv(iv.mpf(repr(rec["hyp"][c])) * (1 + iv.mpf("1e-12")))) for c in COMPS}
        P = B.improve(geo, k, kc, h, iv.mpf(0))
        ok = all(gt(h[c].v, P[c].v) for c in COMPS)
        devP = {c: (fval(P[c]) - rec["P_hyp"][c]) / rec["P_hyp"][c] for c in COMPS}
        devK = {a: (fval(kc[a]) - rec["kernel"][a]) / rec["kernel"][a] for a in KERNEL}
        rho = float(HI(geo.rho_max))
        agree = all(abs(v) <= 1e-2 for v in list(devP.values()) + list(devK.values())) \
            and abs(rho - rec["rho_max"]) <= 1e-2 * rec["rho_max"]
        print(f"ln n0 = {L}: rho_max {rho:.6e} (b8m_scan {rec['rho_max']:.6e})", flush=True)
        print("   kernel: " + ", ".join(f"{a} {fval(kc[a]):.6g} ({devK[a]:+.1e})" for a in KERNEL))
        for c in COMPS:
            print(f"   {c}: h = {fval(h[c]):.6e}, P(h) = {fval(P[c]):.6e} (ratio {fval(P[c]) / fval(h[c]):.4f}); "
                  f"b8m_scan's P(h) {rec['P_hyp'][c]:.6e} (relative difference {devP[c]:+.1e})")
        print(f"=> closure P(h) < h: {ok}; agreement with b8m_scan within 1 %: {agree}", flush=True)
        allok = allok and ok and agree
        out.append(dict(L0=L, gamma=str(gamma), rho_max=rho, closes=ok, agree=agree,
                        kernel={a: fval(kc[a]) for a in KERNEL}, P={c: fval(P[c]) for c in COMPS},
                        h={c: fval(h[c]) for c in COMPS}, devP=devP, devK=devK))
    if "out" in OPTS:
        with open(OPTS["out"], "w") as fh:
            json.dump(out, fh, indent=1)
    print(f"ALL ROWS: {'OK' if allok else 'FAIL'} ({time.time() - t0:.0f} s)")
    if gamma != Fraction(3, 10):
        print(f"CONTROL gamma = {gamma}: a check must FAIL: {'caught' if not allok else 'NOT caught'}")
        return 0 if not allok else 3
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main())
