#!/usr/bin/env python3
"""A referee's computation for Theorem B of notes/NO_ECHO_LARGE_D.md (#1326): the zeros of the late constant S(n)
of (w + psi)^2 psi' = n((1 + w) psi - w) at real 1 < n <= 40, and the difference of the two solutions at each.

    python no_echo_theorem_B_review.py --csv=no_echo_theorem_B_review.csv      # about 5 min
    python no_echo_theorem_B_review.py --mutate=coef                           # must exit 1

scan   S(n) by integrating the plane equation (no_echo_S_review.S_of), on a grid of step 0.2; a zero at each
       change of sign, refined by the Illinois method.
late   the same zeros from the recursion alone: a_J / ((4/n)^g Gamma(g)) with Richardson's rule. No integration.
delta  at each zero f_1 is real on w > 0, and Theorem B needs the center's solution to differ from it. The center's
       solution is its series in 1/(1 + w)^2, carried to w = rho by the same Taylor steps. (psi_c - psi_1) over
       pi times the mode, in units of the envelope (2 s0/pi) n^(5/4) 2^(n/2-2) e^(-3n/8) of the large-n form.
The error of a zero is the larger of its change under a second setting of the integration and its distance from the
zero of the recursion.
--mutate=coef: a_2 times 1 + 1e-6 in the recursion of `late`; its zeros move by far more than the error.
delta is computed twice: the center's series left at w = 4 or at w = 6, with the two settings of S.
--mutate=center: g_0 of the first of these times 1 + 1e-6; the two values of delta then differ."""
import csv
import math
import sys
from pathlib import Path

from flint import acb, arb, ctx

sys.path.insert(0, str(Path(__file__).resolve().parent))
import no_echo_S_review as sr                                                       # this referee's own S(n)

kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
MUT = kw.get("mutate")
S0 = 0.1328129                                                                      # s_0 of the note's large-n form
rows, bad = [], 0


def say(ok, part, case, quantity, value="", bound=""):
    global bad
    bad += not ok
    rows.append([part, case, quantity, value, bound, "ok" if ok else "FAIL"])
    print("%-4s %-6s %-12s %-52s %s %s" % ("ok" if ok else "FAIL", part, case, quantity, value, bound), flush=True)


def solve(n, second=False):
    rho = min(n / 400.0, 0.12) * (0.8 if second else 1)
    if second:
        return sr.S_of(n, rho=rho, frac=0.22, K=72, extra=int(3 * n) + 400, theta0=0.68)
    return sr.S_of(n, rho=rho, extra=int(3 * n) + 300)


def S(n, second=False):
    o = solve(n, second)
    return float(o["S"].mid())


def late(n, J=520, order=12):
    ctx.prec = 1200
    a = sr.formal(n, J, arb("1e-6") if MUT == "coef" else 0)
    g = lambda j: arb(j + 2) - arb(n) / 2
    js = list(range(J - order, J + 1))
    tab = [a[j] / ((arb(4) / n) ** g(j) * g(j).gamma()) for j in js]
    for k in range(1, order + 1):
        tab = [(js[i + k] * tab[i + 1] - js[i] * tab[i]) / k for i in range(len(tab) - 1)]
    return float(tab[0].mid())


def illinois(f, a, b, fa, fb, tol=1e-12):
    side = 0
    for _ in range(60):
        c = (a * fb - b * fa) / (fb - fa)
        fc = f(c)
        if fc == 0 or abs(b - a) < tol:
            return c
        if fc * fb < 0:
            a, fa, side = b, fb, 0
        else:
            fa, side = (fa / 2 if side else fa), 1
        b, fb = c, fc
        if abs(b - a) < tol:
            return b
    return b


def secant(f, x, h=1e-4, tol=1e-12):
    x0, x1 = x - h, x + h
    f0, f1 = f(x0), f(x1)
    for _ in range(20):
        if f1 == f0:
            break
        x2 = x1 - f1 * (x1 - x0) / (f1 - f0)
        x0, f0, x1 = x1, f1, x2
        if abs(x1 - x0) < tol:
            break
        f1 = f(x1)
    return x1


def center(n, rho, prec, w0=4.0, K=90, bump=0):
    """psi_c(rho): psi = 1 + g(t)/(1 + w), t = (1 + w)^-2, (1 + t g)^2 (g + 2 t g') + n (g + 1) = 0"""
    ctx.prec = prec
    nn = arb(n)
    g = [-nn / (nn + 1) * (1 + arb(bump))]
    u = [arb(1)]
    uu = [arb(1)]
    for k in range(1, K):
        u.append(g[k - 1])
        uu.append(sum((u[i] * u[k - i] for i in range(k + 1)), arb(0)))
        rest = sum((uu[i] * (1 + 2 * (k - i)) * g[k - i] for i in range(1, k + 1)), arb(0))
        g.append(-rest / (1 + 2 * k + nn))
    t = 1 / (1 + arb(w0)) ** 2
    val = sum((g[k] * t ** k for k in range(K)), arb(0))
    assert abs(float((g[K - 1] * t ** (K - 1)).mid())) < 1e-30
    psi = acb(1 + val / (1 + arb(w0)))
    w, end = arb(w0), arb(rho)                                  # rho as S_of has it: the exact decimal
    while w > end:
        x = float(w.mid())
        nxt = arb(x - min(0.3 * x, 60 * x * x / n))
        nxt = nxt if nxt > end * (1 + arb("1e-9")) else end.mid()
        psi, _ = sr.step(nn, acb(w), psi, acb(nxt) - acb(w), prec)
        w = nxt if nxt > end * (1 + arb("1e-9")) else end
    return psi.real.mid()


def delta(n, second=False):
    """(psi_c - Re psi_1) / (pi mode), over the envelope of the large-n form"""
    o = solve(n, second)
    ctx.prec = o["prec"]
    psi1, mode = o["psi"].real.mid(), o["mode"].mid()
    if second:
        pc = center(n, str(o["rho"]), o["prec"], w0=6.0, K=140)
    else:
        pc = center(n, str(o["rho"]), o["prec"], bump="1e-6" if MUT == "center" else 0)
    c = (pc - psi1) / (arb.pi() * mode)
    unit = arb(n) ** (arb(5) / 4) * arb(2) ** (arb(n) / 2 - 2) * (-3 * arb(n) / 8).exp()
    return float((c / (2 * arb(S0) / arb.pi() * unit)).mid())


if __name__ == "__main__":
    forecast = 18
    # below 4 the recursion's terms are all positive and S has no zero
    for n in (1.05, 1.5, 2.0, 2.5, 3.0, 3.5, 3.95):
        ctx.prec = 300
        a = sr.formal(n, 60)
        # at j = 2 only one product has indices 1, 1, 1: a_2 = 4/n - 1, below (8/n - 1) a_1
        two = bool(abs(a[2] - (4 / arb(n) - 1)) < arb("1e-60")) and bool(a[2] > 0) and bool(a[2] < 8 / arb(n) - 1)
        # equality at j = 3, so the balls are compared with room for their own radius
        ok = all(bool(a[j] - (arb(4 * j) / arb(n) - 1) * a[j - 1] > -arb("1e-60") * a[j]) and bool(a[j] > 0)
                 for j in range(3, 61))
        v = S(n)
        say(two and ok and v > 0, "below4", f"n={n}", "a_2 = 4/n-1 > 0; a_j >= (4j/n-1) a_(j-1), j=3..60; S > 0",
            "%.6g" % v, "> 0")
    grid = [1.1 + 0.2 * i for i in range(int((40 - 1.1) / 0.2) + 1)] + [40.0]
    vals = [S(n) for n in grid]
    zeros = [illinois(S, grid[i], grid[i + 1], vals[i], vals[i + 1]) for i in range(len(grid) - 1)
             if vals[i] * vals[i + 1] < 0]
    say(len(zeros) == forecast, "scan", "1<n<=40", "changes of sign of S on the grid; forecast 18", str(len(zeros)), "18")
    gaps = [4] + [2 * m for m in range(3, 20)]
    one = len(zeros) == 18 and abs(zeros[0] - 4) < 1e-9 and all(2 * m < z < 2 * m + 0.5 for m, z in zip(range(3, 20), zeros[1:]))
    say(one, "gaps", "1<n<=40", "n = 4, then one zero in each (2m, 2m + 1/2), m = 3..19", str(one), "True")
    note = {4: 4.0, 6: 6.109774, 8: 8.167782, 10: 10.205442, 12: 12.232506}
    for z in zeros:
        m = 4 if abs(z - 4) < 0.1 else int(z - z % 2)
        second = secant(lambda x: S(x, True), z, 1e-6)
        other = secant(late, z, 1e-4)
        err = max(abs(second - z), abs(other - z))
        say(err < 1e-8, "zero", f"n={z:.6f}", "zero; recursion's minus it; second setting's minus it",
            "%.12f" % z, "%.1e %.1e" % (other - z, second - z))
        if m in note:
            say(abs(z - note[m]) < 1.5e-6, "note", f"n={z:.6f}", "the zero the notes print", "%.6f" % z, "%.6f" % note[m])
        say(True, "shape", f"n={z:.6f}", "(2m + 1/2 - zero) sqrt(n), m whole", "%.4f" % ((2 * round((z - 0.5) / 2 + 0.2) + 0.5 - z) * math.sqrt(z)))
        d, d2 = delta(z), delta(z, True)
        say(0.5 < abs(d) < 2, "delta", f"n={z:.6f}", "(psi_c - psi_1)/(pi mode) over the large-n envelope",
            "%.4f" % d, "0.5<|.|<2")
        say(abs(d - d2) < 1e-10, "delta2", f"n={z:.6f}", "delta minus delta from another start, rho and steps",
            "%.1e" % (d - d2), "1e-10")
    # psi = w is exact at n = 4: a check of delta's two solutions
    o = solve(4.0)
    ctx.prec = o["prec"]
    miss = abs(float((o["psi"].real.mid() - arb(str(o["rho"]))).mid()))
    pc = center(4.0, str(o["rho"]), o["prec"])
    say(miss < 1e-30, "exact", "n=4", "Re psi_1(rho) - rho", "%.1e" % miss, "1e-30")
    say(abs(float((pc - arb(str(o["rho"]))).mid())) > 0, "exact", "n=4", "psi_c(rho) - rho is not 0",
        pc.str(6, radius=False), "rho = %s" % o["rho"])
    if "csv" in kw:
        with open(kw["csv"], "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["part", "case", "quantity", "value", "bound", "verdict"])
            w.writerows(rows)
    print("FAIL (%d)" % bad if bad else "all OK")
    sys.exit(1 if bad else 0)
