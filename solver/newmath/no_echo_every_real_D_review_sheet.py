"""The start check of no_echo_every_real_D.py lets a root of another sheet through: a demonstration.

    python3 no_echo_every_real_D_review_sheet.py --csv       (exit 0: a certified root of another sheet is accepted)
    python3 no_echo_every_real_D_review_sheet.py --mutate=repair      (with 0 < Im L < pi asked as well; must exit 1)

Away from the center the program certifies a root of exp(L) - 1 - L = 2 omega m^2, L = ln(1 + m q), and asks only
Im q > 0 at Re omega = 22. The root on the next branch of the logarithm, 2 pi < Im L < 3 pi, also has Im q > 0: it is
the preimage of omega + i pi n. Here that root is certified by the program's own krawczyk() and handed to the
program's own Walk() as its start. The first steps are then tried, to see whether anything later refuses it."""
import cmath
import csv
import sys

import no_echo_every_real_D as P
from flint import acb, arb, ctx


def other_sheet(m, w):
    """a certified root (q, u) with Im L near 2 pi, and its L"""
    c = 2 * P.flt(w) * float(m) ** 2
    L = 2j * cmath.pi
    for _ in range(200):                                  # L = ln(c + 1 + L) + 2 pi i contracts onto that branch
        L = cmath.log(c + 1 + L) + 2j * cmath.pi
    L = acb(L.real, L.imag)
    k = P.krawczyk(L, P.expm1(L) - L - 2 * w * m * m, P.expm1(L), P.expm1, "no certificate")
    return P.expm1(k) / m, k.exp(), k


def main():
    ctx.prec = P.PREC
    repair = "--mutate=repair" in sys.argv
    original = P.root
    rows, accepted = [], 0
    for name in ("0.5", "0.2", "0.05"):
        m, w = arb(name), acb(P.XS, 1)
        q, u, L = other_sheet(m, w)
        if repair and not (L.imag > 0 and L.imag < arb.pi()):
            print("m = %s: Im L = %s is refused by the repaired test" % (name, L.imag.str(5, radius=False)))
            continue

        def start_root(mm, ww, guess, depth=0):
            if bool(ww.real == P.XS):
                return q, u
            return original(mm, ww, guess, depth)

        P.root = start_root
        then = "the next steps pass too"
        try:
            walk = P.Walk(m, 1, float(P.XS), 1.0, P.new_counts())          # raises Stop if the start is refused
            accepted += 1
            try:
                walk.go(x=18.0)
            except P.Stop as err:
                then = "a later step refuses it: %s" % err
        except P.Stop as err:
            then = "refused at the start: %s" % err
        finally:
            P.root = original
        res = ((u - 1) - u.log() - 2 * m * m * w).abs_lower()
        rows.append((name, float(q.real.mid()), float(q.imag.mid()), float(L.imag.mid()), float(res), then))
        print("m = %s: q = %s, Im L = %s, principal residual %s; accepted by the start check; %s" % (
            name, q.str(6, radius=False), L.imag.str(5, radius=False), res.str(5, radius=False), then))
    if "--csv" in sys.argv and not repair:
        with open("no_echo_every_real_D_review_sheet.csv", "w", newline="") as fh:
            out = csv.writer(fh, lineterminator="\n")
            out.writerow(["m", "q_re", "q_im", "im_L", "principal_residual", "afterwards"])
            out.writerows(rows)
    ok = accepted == 3
    print("PASS: the start check accepts a root of another sheet" if ok else "FAIL: it is not accepted")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
