#!/usr/bin/env python3
"""Review of proof/B3_scope.md 15 (#364): the fast kernel at M = 3, numerically, against the certified input of Lemma K.

Lemma K needs Lambda/x = lambda(x) (I + H'), lambda = (n - 1)/(x (x^2 - 1)), the same scalar on every harmonic, and
||H'|| <= sup ||eta|| / ((n - 1)(1 - sup ||Gamma||)) =: hp (b8m_bounds.kernel_consts, regions R and F).  Here Lambda = (D^K)^-1 A^K is
built from the original model's series at the centre (b8m3_review_direct.series, K = 4) with mpmath, and ||H'||_1 (induced l1 norm) is
computed at points of the ray arg x = alpha, |x| from 0.1 to n^0.3, at ln n = 15 and 20, and compared with hp from the certified atoms
(box `zero`, b8m3_cert.make_atoms).  It also reports the largest relative spread of the eigenvalues of Lambda/x around lambda.
    python3 b8m3_review_kernel.py [L,L] [--ctl=h1000]     exit 0 iff ||H'||_1 <= hp at every point; --ctl=h1000: ||H'|| x 1000 (must exit 1)
"""
import os
import sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
sys.argv = [sys.argv[0]]
import mpmath as mp                       # noqa: E402
import b8m3_review_direct as D            # noqa: E402
import b8m3_cert as CE                    # noqa: E402
import b8m_bounds as MB                   # noqa: E402
import b8_alg as E                        # noqa: E402

mp.mp.dps = 50
O, Ev = D.O, D.E
REF = D.REF


def lam_matrix(ep, xv, om, cK, bK):
    n = 1 / ep
    Cm = mp.matrix(4, 4)
    Bb = mp.matrix(4, 4)
    cb = D.conv(cK, Ev, bK, Ev, Ev, 4)
    for i, mu in enumerate(O):
        for j, nu in enumerate(O):
            if mu - nu in Ev:
                Cm[i, j] = cK[Ev.index(mu - nu)]
                Bb[i, j] = cb[Ev.index(mu - nu)]
    Id = mp.eye(4)
    Om = mp.diag([1j * m * om for m in O])
    iC = mp.inverse(Cm)
    Bm = Id - Bb * iC + Cm * Om * iC
    Am = (n - 1) * Cm * Cm + Cm * Bb - xv ** 2 * Om - xv ** 2 * Bm
    Dm = xv ** 2 * Id - Cm * Cm
    return mp.inverse(Dm) * Am / xv


def l1norm(Mx):
    return max(sum(abs(Mx[i, j]) for i in range(Mx.rows)) for j in range(Mx.cols))


def hp_bound(L):
    at, rs, _ = CE.make_atoms(4, "zero")
    g = MB.Geo(4, repr(L), atoms=at, outer="arc")
    k = MB.known(g)
    n0 = g.n0
    nf = E.up(n0 / (n0 - 1))
    eta = k["x2"] * k["etaT"]
    gmax = {r: E.bsup_r(k["Gam"].v, r) for r in E.REG}
    return max(E.up(E.bsup_r(eta.v * E.B.mono(nf, eN=-1), r) / (1 - gmax[r])) for r in ("R", "F"))


def main():
    Ls = [float(v) for v in (POS[0] if POS else "15,20").split(",")]
    P, Mm, be, c, mod, omg = D.series(4)
    _, ST, bT, cT, _ = D.reduced(P, Mm, be, c, 4)
    om = mp.mpf((D.W0 * D.WF).numerator) / (D.W0 * D.WF).denominator
    ok = True
    for L in Ls:
        hp = float(hp_bound(L))
        ep, n = mp.exp(-L), mp.exp(L)
        worst, wspread = 0.0, 0.0
        for r in (0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 40.0, float(n ** D.GAMMA)):
            xv = mp.mpf(r) * mp.expj(D.ALPHA)
            cK = D.evv(cT, ep, xv, Ev)
            bK = D.evv(bT, ep, xv, Ev)
            lam = (n - 1) / (xv * (xv ** 2 - 1))
            Lx = lam_matrix(ep, xv, om, cK, bK)
            Hp = Lx / lam - mp.eye(4)
            h = float(l1norm(Hp)) * (1000 if OPTS.get("ctl") == "h1000" else 1)
            ev = mp.eig(Lx)[0]
            sp = max(abs(e_ / lam - 1) for e_ in ev)
            worst, wspread = max(worst, h), max(wspread, float(sp))
        good = worst <= hp
        ok &= good
        print(f"ln n = {L}: largest ||H'||_1 on the ray {worst:.3e} against hp = {hp:.3e} (bound / numeric {hp / worst:.3g}); "
              f"largest |eigenvalue of Lambda/x over lambda - 1| {wspread:.3e}  {'OK' if good else 'VIOLATED'}", flush=True)
    print("KERNEL INPUT HOLDS" if ok else "KERNEL INPUT VIOLATED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
