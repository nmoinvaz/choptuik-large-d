#!/usr/bin/env python3
"""cone_law_rates.py: the rough part at the light cone of a disturbance e^(lam tau) of a solution without an echo, for large r (notes/CONNECTION_LAWS.md, 3).

n = D - 2, Q = r^2/n, al = 1 - Q, J = N - n/2 with N = n/(2 al), th = 0.9102722 (1 - Q/2)/r.  Derived for r -> infinity at fixed Q and lam:

    rough part of the disturbance/rough part of the solution = (n sqrt(2Q)/lam) (1 - lam)/(lam - al) Q^(-lam/al) sin pi(J - lam/al - 3/4 - th) sin(pi N)/(sin pi(J - 3/4 - th) sin pi(N - lam/al)),

in powers of 1 - (1 - Q) x^2 at the cone, for dphi/dtau = r at the center (the disturbance: 1).  On a solution that is smooth at the cone J = 3/4 + th + a whole number, so the
rates of its modes are lam = 1 and lam = p (1 - Q), p = 2, 3, ... and -1, -2, ...

  derive [--mutate=tip|focus]       the algebra of the derivation, symbolic
  planted [--mutate=nu]             the extractor on made-up series with known rough parts
  rates [--csv=FILE] [--mutate=al]  rates of the members of MEMBERS against p (1 - Q); --mutate=al drops the factor 1 - Q
  stored [--mutate=al]              the same on the rates of no_echo_pairs.csv (made before the law)
  trial [--csv=FILE] [--mutate=quarter]   trial r between two members: zeros in lam and the ratio above; --mutate=quarter puts 1/4 for 3/4
Exit 1 when a bar of notes/CONNECTION_LAWS.md 3 is missed.  python-flint, one process, under 5 minutes each."""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); ARGS = sys.argv[:]; sys.argv = ARGS[:1]
import no_echo as ne  # noqa: E402
import no_echo_modes as nm  # noqa: E402
from flint import acb, acb_mat, arb, ctx  # noqa: E402

sys.argv = ARGS; KW = dict((a[2:].split("=", 1) + ["1"])[:2] for a in ARGS[1:] if a.startswith("--")); MUT = KW.get("mutate", ""); ctx.prec = 700; Z = arb(0); B0 = 0.9102722
MEMBERS = ((12, 10, 200), (23.7, 9, 200), (60, 12, 280), (100, 10, 320), (100, 20, 360))      # n, number (0 is the first), series length


def theta(n, r): return B0 * (1 - (r * r / n / 2 if n else 0)) / r


def disturbance(B, lam, K):
    """no_echo_modes.mode's recursion, every coefficient of o = delta(p - m)/(2x) kept"""
    n, c, E, O, q, cw = B; cv = nm.cv
    e, o, d, g, b = [lam * 0], [lam * 0 + 1], [lam * 0], [lam * 0], [lam * 0]; G = [2 * k * v for k, v in enumerate(c)]; h = [(2 * k + n - 1) * v for k, v in enumerate(E)]; O2 = [2 * k * v for k, v in enumerate(O)]; he, oo = [lam * 0], [lam * 0]
    for k in range(1, K):
        s = (2 * k - 1 + lam) * o[k - 1] - cv(he, c, k, 0, k - 1) - cv(d, h, k, 0, k - 1) - cv(e, G, k, 0, k - 1) - cv(g, E, k, 0, k - 1)
        e.append(s / (2 * k + n - 1)); he.append((2 * k + n - 1) * e[k]); b.append(-(4 * cv(e, E, k) + 4 * cv(o, O, k - 1) + cv(b, q, k, 0, k - 1)) / (2 * k + n - 1))
        g.append(cv(d, q, k, 0, k - 1) - cv(b, cw, k)); d.append(g[k] / (2 * k))
        o.append(((2 * k + lam) * e[k] - cv(oo, c, k, 0, k - 1) - cv(d, O2, k) - cv(o, G, k, 0, k - 1) - cv(g, O, k)) / (2 * k)); oo.append(2 * k * o[k])
    return o


def cone(c):
    """u = x^2 where c(x) = x"""
    f = lambda u: sum((v * u**i for i, v in enumerate(c)), Z) - u.sqrt(); a, b = arb("0.9"), arb("1.2")
    while f(b) > 0: b = b * arb("1.2")
    for _ in range(int(ctx.prec * 0.9)): m = ((a + b) / 2).mid(); a, b = (m, b) if f(m) > 0 else (a, m)
    return ((a + b) / 2).mid()


def rough(co, uc, fams, terms):
    """leading coefficients of (1 - u/uc)^nu, nu in fams: coefficients of the series' second half are a sum over nu + i, i < terms, solved exactly"""
    U = terms * len(fams); K = len(co) - 1; gap = max(1, K // (2 * U)); ks = [K - gap * i for i in range(U)]; cols = []
    for nu in fams:
        for i in range(terms):
            a = acb(-(nu + i)); cols.append([a.rising(ks[0]) / acb(arb(ks[0] + 1).gamma())]); v = cols[-1][0]
            for k0, k1 in zip(ks, ks[1:]):
                for k in range(k0, k1, -1): v = v * k / (a + k - 1)
                cols[-1].append(v)
    A = acb_mat([[cols[j][i] for j in range(U)] for i in range(U)]); y = acb_mat([[acb(co[k]) * acb(uc)**k] for k in ks]); s = A.solve(y)
    return [complex(s[j * terms, 0]) for j in range(len(fams))]


def case(n, r, K):
    B = nm.back(arb(n) if n == int(n) else arb(str(n)), r, K); return B, cone(B[1])


def ratio(n, r, B, uc, lam, terms=4):
    """rough part of the disturbance over that of the solution, both of the field phi: p's exponent is one less, so divide by the exponent"""
    Q = r * r / arb(str(n)); al = 1 - Q; N = arb(str(n)) / (2 * al); l = lam / al if isinstance(lam, acb) else acb(lam) / al; o = disturbance(B, lam, len(B[1]))
    c0 = rough(B[3], uc, [acb(N - 1)], terms)[0]; c2 = rough(o, uc, [acb(N - 2), acb(N - 1) - l], terms)[1]; return c2 / complex(acb(N) - l) / (c0 / float(N))


def formula(n, r, lam):
    import cmath
    Q = r * r / n; al = 1 - Q; N = n / (2 * al); J = N - n / 2; s = lambda z: cmath.sin(math.pi * z); q = 0.25 if MUT == "quarter" else 0.75; t = theta(n, r); l = lam / al
    return n * math.sqrt(2 * Q) / lam * (1 - lam) / (lam - al) * cmath.exp(-l * math.log(Q)) * s(J - l - q - t) * s(N) / (s(J - q - t) * s(N - l))


def secant(f, a, tol=1e-9):
    b = a + 0.01; fa, fb = f(a), f(b)
    for _ in range(40):
        a, fa, b = b, fb, b - float((fb * (b - a) / (fb - fa)).real if isinstance(fb, complex) else (fb * arb(b - a) / (fb - fa)).mid()); fb = f(b)
        if abs(b - a) < tol: return b
    return float("nan")


def say(ok, text):
    print(("ok   " if ok else "FAIL ") + text, flush=True); return not ok


def derive():
    import sympy as sp
    x, X, Y, lam, Q, n = sp.symbols("x X Y lambda Q n", positive=True); b = sp.sqrt(Q / 2); al = 1 - Q; bad = 0
    c2 = 1 + Q * x**2; sg = (n if MUT != "focus" else n - 1) * c2 / (x * (x**2 - c2))
    bad += say(sp.simplify((x * sg)**2 - c2 * sg**2 - n * c2 / x * sg) == 0, "the rough wave e^S, S_t^2 - c^2 S_r^2 - n (c^2/r) S_r = 0 at order n^2, with c^2 = 1 + 2 r^2 phi_t^2")
    w = n / (2 * al) * sp.log(1 - al * X) - n / 2 * sp.log(X)
    bad += say(sp.simplify(sp.diff(w.subs(X, x**2), x) - sg) == 0, "S = N ln(1 - (1 - Q) x^2) - (n/2) ln x^2: the exponent N at the cone, and the center's n/2 for x^2")
    H = sp.symbols("H"); yt = -1 / Q; tip = yt if MUT != "tip" else yt * 2
    g = lambda Y, H: 2 * b * n / al * (1 + lam / ((lam - al) * Y) + H * (Y / yt)**(-lam / al))
    e = al * Y * sp.diff(g(Y, H), Y) + lam * g(Y, H) - 2 * b * lam * n * (Y + 1) / (al * Y)
    bad += say(sp.simplify(sp.expand(sp.powsimp(e))) == 0, "delta S = e^(lam tau) g(Y), Y = (1 - Q) x^2 - 1, for phi = b tau + e^(lam tau): 2 S_t dS_t - 2 c^2 S_r dS_r - n (c^2/r) dS_r = 4 r^2 phi_t dphi_t S_t^2/c^2")
    lhs = (al * X - 1) * sp.diff(sp.Function("g")(X), X)     # the same equation from the wave operator, before the change of variable
    S = sp.Function("s")(x); G = sp.Function("G")(x); sp1 = sg
    full = 2 * (x * sp1) * (lam * G + x * G.diff(x)) - 2 * c2 * sp1 * G.diff(x) - n * c2 / x * G.diff(x) - 4 * x**2 * b * lam * (x * sp1)**2 / c2
    red = sp1 * ((x**2 - c2) * G.diff(x) + 2 * x * lam * G) - 4 * b * lam * x**4 * sp1**2 / c2
    bad += say(sp.simplify(full - red) == 0, "   that equation is S' ((x^2 - c^2) g' + 2 x lam g) = 4 b lam x^4 S'^2/c^2")
    h = sp.solve(sp.simplify(g(tip, H).subs((tip / yt)**(-lam / al), 1)), H)[0]
    bad += say(sp.simplify(h + al * (lam - 1) / (lam - al)) == 0, f"delta S = 0 at the tip c = 0 (Y = -1/Q) gives the rough coefficient H = -(1 - Q)(lam - 1)/(lam - 1 + Q): found {sp.factor(h)}")
    return bad


def planted():
    uc, K, nu, lam = arb("1.3"), 240, arb("17.37"), arb("2.21"); bad = 0

    def series(parts, K):
        out = [acb(0)] * (K + 1)
        for a, v in parts:
            t = acb(a)
            for k in range(K + 1): out[k] += t / acb(uc)**k; t = t * (k - acb(v)) / (k + 1)
        return out
    co = series([(2.5, nu - 1), (0.3, nu), (-1.7, nu - lam), (0.4, nu - lam + 1), (0.1, nu - lam + 3), (0.2, 2 * nu)], K)
    co = [v + acb((2 * uc)**(-k)) for k, v in enumerate(co)]                          # an analytic part that ends at twice the cone's radius
    d = 0.05 if MUT == "nu" else 0; a, b = rough(co, uc, [acb(nu - 1), acb(nu - lam) + d], 4)
    bad += say(abs(a - 2.5) < 1e-5 and abs(b + 1.7) < 1e-5, f"planted 2.5 and -1.7, found {a.real:.9f} and {b.real:.9f} (bar 1e-5)")
    return bad


def rates():
    bad, rows = 0, []
    for n, j, K in MEMBERS:
        r = nm.strength(arb(str(n)), j, K); Q = float(r)**2 / n; al = 1 - Q; B = nm.back(arb(str(n)), r, K); f = lambda l: nm.mode(B, arb(l), K); got = []
        for p in (-2, -1, 2, 3, 4):
            z = secant(f, p * al); unit = 1 if MUT == "al" else al; got.append(z / unit); rows.append([n, j, f"{float(r):.10f}", f"{Q:.6f}", p, f"{z:.9f}", f"{z / al:.6f}", K])
        J = n / 2 * Q / al; tol = {2: 0.02, 3: 0.05, 4: 0.12}; ok = all(abs(got[2 + i] - p) < tol[p] for i, p in enumerate((2, 3, 4)))
        bad += say(ok, f"n {n:g} number {j}: r^2 {float(r)**2:.3f} Q {Q:.4f} J {J:.4f}, rates over 1 - Q near -2, -1, 2, 3, 4: " + " ".join(f"{v:.4f}" for v in got) + "  (bars 0.02, 0.05, 0.12 for 2, 3, 4)")
    if "csv" in KW: write(KW["csv"], ["n", "number", "r", "Q", "p", "rate", "rate_over_1_minus_Q", "K"], rows)
    return bad


def stored():
    """every real rate above 1.02 (1 - Q) of no_echo_pairs.csv that is not the shift's 1, against the whole number next to it"""
    by = {}
    for r in csv.DictReader(open(os.path.join(HERE, "no_echo_pairs.csv"))):
        if r["kind"] == "real" and float(r["change_K"]) < 1e-6: by.setdefault((r["D"], int(r["j"]), float(r["r"])), []).append(float(r["Re_lambda"]))
    miss, bad = [], 0
    for (D, j, r), v in by.items():
        if D == "inf" or r * r < 3: continue
        al = 1 - r * r / (float(D) - 2); w = sorted((l for l in v if l > 1.02 * al and abs(l - 1) > 1e-6), key=lambda l: l)
        for p, l in zip((2, 3), w): miss.append((abs(l / (al if MUT != "al" else 1) - p), D, j, p))
    m2 = sorted(m for m, _, _, p in miss if p == 2); m3 = sorted(m for m, _, _, p in miss if p == 3)
    bad += say(len(m2) > 10 and m2[-1] < 0.12 and m3[-1] < 0.25, f"stored rates, r^2 > 3: second multiple {len(m2)} cases, median miss {m2[len(m2) // 2]:.4f}, worst {m2[-1]:.4f} (bar 0.12); third {len(m3)} cases, median {m3[len(m3) // 2]:.4f}, worst {m3[-1]:.4f} (bar 0.25)")
    return bad


TRIAL = ((40, 9.25, 240), (40, 9.5, 240), (40, 14.0, 240), (90, 12.4, 300))                  # n, J, series length


def trial():
    bad, rows = 0, []
    for n, J, K in TRIAL:
        Q = 2 * J / (n + 2 * J); al = 1 - Q; r = arb(Q * n).sqrt().mid(); rf = float(r); B, uc = case(n, r, K); t = theta(n, rf); q = 0.25 if MUT == "quarter" else 0.75; frac = (J - q - t) % 1
        want = [frac + p for p in (1, 2, 3) if 1.4 < frac + p < 3.6]; got = [secant(lambda l: ratio(n, r, B, uc, arb(l)), w * al) / al for w in want]
        bad += say(all(abs(a - b) < 0.05 for a, b in zip(got, want)), f"n {n} J {J} r {rf:.4f} Q {Q:.4f}: rates over 1 - Q " + " ".join(f"{a:.4f}" for a in got) + " against " + " ".join(f"{b:.4f}" for b in want) + " (bar 0.05)")
        for a, b in zip(got, want): rows.append([n, J, f"{rf:.8f}", "zero", f"{b:.6f}", "0", f"{a:.6f}", "0", f"{abs(a - b):.2e}"])
        for l in (-1.6, -0.45, 0.4, 1.3, 1.75, 2.6, complex(1.2, 1.5), complex(0.5, 3)):
            lam = acb(complex(l).real, complex(l).imag) * al if isinstance(l, complex) else arb(l) * al; a = ratio(n, r, B, uc, lam); b = formula(n, rf, l * al); e = abs(a / b - 1)
            bad += say(e < 3 / rf, f"   lam/(1 - Q) = {l}: ratio {a:.5g}, formula {b:.5g}, relative miss {e:.3f} (bar 3/r = {3 / rf:.2f})")
            rows.append([n, J, f"{rf:.8f}", "ratio", complex(l).real, complex(l).imag, f"{a.real:.8g}{a.imag:+.8g}i", f"{b.real:.8g}{b.imag:+.8g}i", f"{e:.2e}"])
    if "csv" in KW: write(KW["csv"], ["n", "J", "r", "kind", "re_lambda_over_1_minus_Q_or_formula", "im", "computed", "formula", "miss"], rows)
    return bad


def write(name, head, rows):
    with open(name, "w", newline="") as g: csv.writer(g, lineterminator="\n").writerows([head] + rows)


if __name__ == "__main__":
    todo = [a for a in ARGS[1:] if not a.startswith("--")] or ["derive", "planted", "stored", "rates", "trial"]; bad = sum({"derive": derive, "planted": planted, "rates": rates, "stored": stored, "trial": trial}[t]() for t in todo)
    print("PASS" if not bad else f"{bad} FAILED"); sys.exit(1 if bad else 0)
