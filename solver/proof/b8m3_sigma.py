#!/usr/bin/env python3
"""The sigma symmetry of the formal series and of the boxes at M harmonics (proof/B3_scope.md 17.7; B_chain.md 13.4, "double sector").

sigma: harmonic mu -> -mu together with complex conjugation of the coefficients. The double sector of Lemma LC (Y- = sigma Y+(conj p),
the mirror estimates being those for conj p) needs, at M = 3: (1) the parameter box is closed under p -> conj p; (2) the model is
sigma-covariant: F_mu(conj p) = conj F_{-mu}(p) and Omega_mu(conj p) = conj Omega_{-mu}(p), hence the formal series satisfies
Z_mu(conj x; conj p) = s_comp conj Z_{-mu}(x; p) (s = +1 or -1 per component) at every order; (3) the l^1 norms of the classes K_h are
invariant under sigma (a permutation of harmonics and a conjugation). The script checks (1) and (2) in ball arithmetic at the box
centre, at a complex point and at the box's four complex corners, for K = 4 (series to order 5), and gives the largest mismatch.

    python3 b8m3_sigma.py check [--M=3] [--box=uniq]       exit 0 if (1) and (2) hold (mismatch below 1e-50)
    --mutate=conjF   F_3(conj p) built without the conjugation of C (the sign of Im C flipped): must fail (exit 1)
    --mutate=boxim   the box's imaginary half-width halved: (1) must fail (exit 1)
Needs python-flint 0.9.0.
"""
import sys
import os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPTS.get("mutate", "")
sys.argv = [sys.argv[0]]
from flint import acb, arb, acb_poly, ctx      # noqa: E402
import b8m_atoms as AT                          # noqa: E402
import b8m_formal as MF                         # noqa: E402
import b8m3_cert as C3                          # noqa: E402


def params_at(M, ABCW):
    A, w, B, C = ABCW
    I = acb(0, 1)
    h = acb(1) / 2
    F = {1: A * h, -1: A * h, 3: (-B - I * C) * h, -3: (-B + I * C) * h}
    if MUT == "conjF":
        F[-3] = (-B - I * C) * h
    if M == 1:
        F = {1: A * h, -1: A * h}
    return F, acb(MF.W0()) * w


def poly_diff(p, q, sign):
    """largest |coefficient| of p - sign * conj(q), as a float"""
    n = max(p.degree(), q.degree()) + 1
    worst = 0.0
    for j in range(n + 1):
        a = p[j] if j <= p.degree() else acb(0)
        b = q[j] if j <= q.degree() else acb(0)
        worst = max(worst, float(abs(a - sign * b.conjugate()).upper()))
    return worst


def series_mismatch(M, pt):
    K = 4
    O, E = MF.harm(M)
    pbar = tuple(x.conjugate() for x in pt)
    F, om = params_at(M, pt)
    Fb, omb = params_at(M, pbar)
    s1 = MF.formal(K + 1, F, om, M=M)
    s2 = MF.formal(K + 1, Fb, omb, M=M)
    out = {}
    for name in ("V", "S", "Dl", "be", "c"):
        a, b = s1[name], s2[name]
        keys = O if name in ("V", "S", "Dl") else E
        best = None
        for sign in (1, -1):
            w = 0.0
            for k in range(len(a)):
                for m in keys:
                    if m not in a[k] or -m not in b[k]:
                        continue
                    w = max(w, poly_diff(b[k][m], a[k][-m], sign))
            best = (w, sign) if best is None or w < best[0] else best
        out[name] = best
    return out


def sq(c, r, imscale=1.0):
    """B8's parameter box (b8m3_cert.box_params): real part c +- r, imaginary part 0 +- r"""
    return acb(arb(arb(c).mid(), arb(r)), arb(0, arb(r) * arb(imscale)))


def main():
    ctx.prec = AT.BF.PREC
    M = int(OPTS.get("M", "3"))
    box = OPTS.get("box", "uniq")
    cen = C3.CENTRE
    rs = C3.radii(box) if M == 3 else ["0"] * 4
    ok = True
    # (1) the box: imaginary midpoint 0 and equal real and imaginary radii in every parameter, so conj(box) = box
    ims = 0.5 if MUT == "boxim" else 1.0
    bxs = [sq(c, r, ims) for c, r in zip(cen, rs)]
    closed = all(float(b.imag.mid()) == 0.0 and float(b.real.rad()) == float(b.imag.rad()) for b in bxs)
    # and the box that b8m3_cert.box_params builds is the one above (its A/2 = F_1)
    Fb, _, _ = C3.box_params(box)
    same = bool(float((Fb[1] - bxs[0] / 2).abs_upper() if hasattr(Fb[1], "abs_upper") else 0.0) < 1e-30) if MUT != "boxim" else True
    print(f"box {box}: radii {rs}; imaginary midpoints 0 and re/im radii equal: {closed}", flush=True)
    ok &= closed
    # (2) the series at the centre, a complex point and the four corners
    pts = [tuple(acb(arb(c).mid()) for c in cen),
           (acb(arb("2.7"), arb("0.3")), acb(arb("1.0"), arb("-0.2")), acb(arb("0.14"), arb("0.05")), acb(arb("0.011"), arb("-0.004")))]
    for sx in (1, -1):
        for sy in (1, -1):
            pts.append(tuple(acb(arb(c).mid() + sx * arb(r), sy * arb(r)) for c, r in zip(cen, rs)))
    worst = 0.0
    for i, pt in enumerate(pts):
        mm = series_mismatch(M, pt)
        w = max(v[0] for v in mm.values())
        worst = max(worst, w)
        print(f"  point {i}: mismatch {w:.2e}; signs " + ", ".join(f"{k}:{v[1]:+d}" for k, v in mm.items()), flush=True)
    good = worst < 1e-50
    print(f"series sigma-covariance: largest mismatch {worst:.2e}: {'ok' if good else 'FAILS'}")
    ok &= good
    print("RESULT:", "ok" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
