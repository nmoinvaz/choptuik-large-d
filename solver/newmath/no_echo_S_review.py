#!/usr/bin/env python3
"""A referee's own value of the late constant S(n) of the limit plane equation (#1326):
(w + psi)^2 psi' = n((1 + w) psi - w), a_j from a_1 = 1.  No code of no_echo_whole_D.py is used.

Method: the solution that has the formal series sum a_j w^j is integrated by Taylor steps out along the ray
arg w = 3 pi/4 and round the arc to w = rho.  There Im psi is exponentially small and obeys the linearised
equation, Im psi = pi S w^alpha e^(-n/(4w)) e^(B(w)), which gives S.  By Cauchy's formula
a_j = S (4/n)^(j+2-n/2) Gamma(j+2-n/2) (1 + O(1/j)), so sign a_j = sign S for late j.
This is floating point (the midpoints of flint balls), not a certificate.

    python no_echo_S_review.py --csv=no_echo_S_review.csv      # n = 5..60, 100, 200, 500, 1000; an hour
    python no_echo_S_review.py 5 6 --mutate=alpha              # must exit 1

--mutate=alpha: the exponent of w off by 1e-6, so the two radii disagree.  --mutate=coef: a_2 times 1 + 1e-6 in
the recursion whose late terms are compared, so that check fails.
"""
import csv, math, subprocess, sys, time
from pathlib import Path
from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
MUTATE = None

def formal(n, J, bump=0):
    """a_j of (w + psi)^2 psi' = n((1 + w) psi - w), a_1 = 1"""
    n = arb(n)
    a = [arb(0), arb(1)]; u = [arb(0), arb(2)]; v = [arb(0), arb(0), arb(4)]
    for j in range(2, J + 1):
        # [u^2 psi']_j = n (a_j + a_{j-1} - [j = 1]); a_j sits alone on the right
        s = arb(0)
        for i in range(2, j):
            s += v[i] * (j - i + 1) * a[j - i + 1]
        if j > 2:
            v.append(sum((u[p] * u[j - p] for p in range(1, j)), arb(0)))
        s += v[j] * a[1]
        a.append((s / n - a[j - 1]) * (1 + bump if j == 2 else 1)); u.append(a[j])
    return a

def prefactor(n, a, rho, K):
    """alpha and B(rho) with delta = s w^alpha e^(-n/4w) e^B, delta'/delta = (n(1+w) - 2 u psi')/u^2, u = w + psi"""
    u = [a[1] + 1] + [a[j] for j in range(2, K + 3)]                       # u/w
    dp = [j * a[j] for j in range(1, K + 3)]                               # psi'
    v = [sum((u[i] * u[k - i] for i in range(k + 1)), arb(0)) for k in range(K + 2)]
    num = []                                                              # n(1+w) - 2 w (u/w) psi'
    for k in range(K + 2):
        t = (arb(n) if k in (0, 1) else arb(0))
        if k:
            t -= 2 * sum((u[i] * dp[k - 1 - i] for i in range(k)), arb(0))
        num.append(t)
    g = []
    for k in range(K + 2):
        g.append((num[k] - sum((v[i] * g[k - i] for i in range(1, k + 1)), arb(0))) / v[0])
    alpha = g[1]
    B = arb(0); last = None; used = 0; least = None
    for k in range(2, K + 2):
        term = g[k] * rho**(k - 1) / (k - 1)
        size = abs(float(term.mid()))
        if least is not None and k > 12 and size > 1e3 * least and size > 1e-30:
            break
        B += term; used = k; last = size
        least = size if least is None or (size < least and size > 0) else least
    return g[0], alpha, B, last, used

def step(n, w0, c0, h, prec):
    """Taylor series of the solution at w0 summed at w0 + h"""
    c = [c0]; u = [w0 + c0]; v = [u[0] * u[0]]; val = c0; hk = acb(1)
    floor = -(prec - 100) * math.log(2); small = 0; k = 0
    while True:
        rhs = n * ((1 + w0) * c[k] + (c[k - 1] if k else 0) - (w0 if k == 0 else 0) - (1 if k == 1 else 0))
        for i in range(1, k + 1):
            rhs -= v[i] * ((k - i + 1) * c[k - i + 1])
        c.append((rhs / (v[0] * (k + 1))).mid())
        k += 1
        hk *= h
        term = c[k] * hk
        val += term
        u.append((c[k] + 1 if k == 1 else c[k]))
        s = acb(0)
        for i in range((k + 1) // 2):
            s += u[i] * u[k - i]
        s *= 2
        if k % 2 == 0:
            s += u[k // 2] * u[k // 2]
        v.append(s.mid())
        if term.is_zero() or float(abs(term).mid().log().mid()) < floor:
            small += 1
        else:
            small = 0
        if small >= 4:
            return val.mid(), k
        if k > 6000:
            raise RuntimeError("series too long")

def S_of(n, rho=None, frac=0.3, K=60, extra=None, theta0=0.75):
    rho = rho or min(n / 400.0, 0.12)
    prec = int(n / (4 * rho) * 1.45) + (extra if extra is not None else 5 * n + 250)
    ctx.prec = prec
    a = formal(n, K + 4)
    r = arb(str(rho))
    g0, alpha, B, last, used = prefactor(n, a, r, K)
    assert abs(float((g0 - arb(n) / 4).mid())) < 1e-20
    r0 = r / 4
    e = acb(0, arb.pi() * arb(str(theta0))).exp()
    w = (r0 * e).mid()
    # start: the formal series, all its terms; the last ones must be negligible
    psi = acb(0); p = acb(1); tail = 0.0
    for j in range(1, K + 4):
        p *= w
        t = a[j] * p
        psi += t
        if j > K - 2:
            tail = max(tail, float(abs(t).mid()))
    assert tail < 1e-40 * rho, ("start series", tail)
    psi = psi.mid()
    nn = arb(n); nsteps = 0
    # out along the ray
    cur = float(r0.mid()); top = float(r.mid())
    while cur < top * (1 - 1e-12):
        nxt = cur + min(frac * cur, 60 * cur * cur / n)
        if nxt >= top * (1 - 1e-12):
            nxt = r
        nxt = arb(nxt)
        w1 = (nxt * e).mid()
        psi, k = step(nn, w, psi, w1 - w, prec)
        w = w1; cur = float(nxt.mid()); nsteps += 1
    # round the arc to the positive axis
    top = float(r.mid())
    m = int(math.ceil(theta0 * math.pi * top / min(frac * top, 60 * top * top / n)))
    for i in range(1, m + 1):
        th = arb(str(theta0)) * (m - i) / m
        w1 = (r * acb(0, arb.pi() * th).exp()).mid() if i < m else acb(r.mid())
        psi, k = step(nn, w, psi, w1 - w, prec)
        w = w1; nsteps += 1
    s = psi.imag / (r**(alpha + (arb("1e-6") if MUTATE == "alpha" else 0)) * (-nn / (4 * r)).exp() * B.exp())
    return dict(psi=psi, mode=psi.imag / s, S=s / arb.pi(), alpha=float(alpha.mid()), trunc=last, used=used, prec=prec, steps=nsteps, rho=rho)

def late(n, J=420, order=10):
    """S from the recursion's late terms, Richardson in 1/j; usable for n <= 60"""
    ctx.prec = 900
    a = formal(n, J, arb("1e-6") if MUTATE == "coef" else 0)
    js = list(range(J - order, J + 1))
    tab = [a[j] / ((arb(4) / n)**(arb(j + 2) - arb(n) / 2) * (arb(j + 2) - arb(n) / 2).gamma()) for j in js]
    for k in range(1, order + 1):
        tab = [(js[i + k] * tab[i + 1] - js[i] * tab[i]) / k for i in range(len(tab) - 1)]
    return tab[0].mid()

def theirs():
    """the signs of no_echo_whole_D.csv, from the file beside this script or from the branch that has it"""
    f = HERE / "no_echo_whole_D.csv"
    if f.exists():
        text = f.read_text()
    else:
        text = subprocess.run(["git", "-C", str(HERE), "show", "a0a405449:solver/newmath/no_echo_whole_D.csv"],
                              capture_output=True, text=True, check=True).stdout
    return {int(r["n"]): r["sign"] for r in csv.DictReader(text.splitlines())}

def main(argv):
    global MUTATE
    out = None
    ns = []
    for arg in argv:
        if arg.startswith("--mutate="):
            MUTATE = arg.split("=")[1]
            assert MUTATE in ("alpha", "coef")
        elif arg.startswith("--csv="):
            out = arg.split("=")[1]
        else:
            ns.append(int(arg))
    ns = ns or list(range(5, 61)) + [100, 200, 500, 1000]
    sign = theirs()
    rows, fails = [], 0
    for n in ns:
        t = time.time()
        # the bits needed grow with n; with too few the two settings disagree
        rho = min(n / 400.0, 0.25) if n < 500 else 0.4
        K = 60 if n < 500 else 90
        first = S_of(n, rho=rho, K=K, extra=300 + (3 * n if n > 60 else 0))
        second = S_of(n, rho=rho * (0.8 if n < 500 else 1.15), frac=0.22, K=K + 12,
                      extra=450 + (3 * n if n > 60 else 0), theta0=0.68)
        ctx.prec = first["prec"]
        S = first["S"].mid()
        unit = arb(n)**(arb(5) / 4) * arb(2)**(arb(n) / 2 - 2) * (-3 * arb(n) / 8).exp()   # as no_echo_late.py
        value = float((S / unit).mid())
        diff = abs(float(((second["S"] - first["S"]) / S).mid()))
        lt = late(n) if n <= 60 else None
        ctx.prec = first["prec"]
        ratio = float((lt / S).mid()) if lt is not None else float("nan")
        # -(2 s0/pi) sin(pi n/2 - pi/4), the note's large-n form (s0 = 0.1328129, taken from the note)
        form = -2 * 0.1328129 / math.pi * math.sin(math.pi * n / 2 - math.pi / 4)
        same = sign[n] == ("+" if S > 0 else "-")
        bad = [] if same else ["sign"]
        if not diff < 1e-8:
            bad.append("two settings")
        if lt is not None and not abs(ratio - 1) < (1e-8 if n <= 40 else 1e-5):
            bad.append("late terms")
        if n >= 20 and not abs(value / form - 1) < 1.65 / math.sqrt(n):
            bad.append("large-n form")
        fails += bool(bad)
        rows.append([n, S.str(20, radius=False), "%.2e" % diff, "%.12f" % ratio, "%.6f" % (value / form), sign[n],
                     "yes" if same else "no"])
        print(n, S.str(16, radius=False), "settings", rows[-1][2], "late/S", rows[-1][3], "over form", rows[-1][4],
              "FAIL " + ",".join(bad) if bad else "OK", "%.0fs" % (time.time() - t), flush=True)
    if out:
        with open(out, "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["n", "S", "rel_diff_two_settings", "late_terms_over_S", "S_in_late_units_over_large_n_form",
                        "sign_in_no_echo_whole_D_csv", "signs_agree"])
            w.writerows(rows)
    print("FAIL (%d)" % fails if fails else "all OK")
    return 1 if fails else 0

if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
