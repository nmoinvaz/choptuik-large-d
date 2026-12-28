#!/usr/bin/env python3
"""cone_law_rates.py: the rough part at the light cone of a disturbance e^(lam tau) of a solution without an echo, for large r (notes/CONNECTION_LAWS.md, 3).

n = D - 2, Q = r^2/n, al = 1 - Q, N = n/(2 al), J = N - n/2, th = 0.9102722 (1 - Q/2)/r, X = x^2, Y = al X - 1 (0 at the cone, -1/Q where c = 0).  Derived formally for
r -> infinity at fixed Q and lam, for dphi/dtau = r/sqrt(2n) at the center and 1 for the disturbance.  Beyond the cone, continued around it through complex x, the parts that are
not smooth there are the imaginary parts, and

  Im(disturbance)/Im(solution) = (n sqrt(2Q)/(lam al)) [1 + lam/((lam - al) Y) - al (lam - 1)/(lam - al) (Q Y)^(-lam/al) sin pi(J - lam/al - 3/4 - th)/sin pi(J - 3/4 - th)].

The last term is the disturbance's own rough part: its exponent at the cone is N - lam/al.  On a solution that is smooth at the cone J = 3/4 + th + a whole number, so the
rates of its modes are lam = 1 and lam = p (1 - Q), p = 2, 3, ... and -1, -2, ...

  derive [--mutate=tip|focus]       the algebra of the derivation, symbolic
  shift [--mutate=late]             the continuation against the exact mode lam = 1 (a shift of t)
  rates [--csv=FILE] [--mutate=al]  rates of the members of MEMBERS against p (1 - Q); --mutate=al drops the factor 1 - Q
  stored [--mutate=al]              the same on the rates of no_echo_pairs.csv (made before the law)
  trial [--csv=FILE] [--mutate=quarter]   trial r between two members: the ratio above; --mutate=quarter puts 1/4 for 3/4
Exit 1 when a bar of notes/CONNECTION_LAWS.md 3 is missed.  python-flint for the series, float64 for the continuation, one process, under 5 minutes each."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); ARGS = sys.argv[:]; sys.argv = ARGS[:1]
import no_echo as ne  # noqa: E402
import no_echo_modes as nm  # noqa: E402
from flint import acb, arb, ctx  # noqa: E402

sys.argv = ARGS; KW = dict((a[2:].split("=", 1) + ["1"])[:2] for a in ARGS[1:] if a.startswith("--")); MUT = KW.get("mutate", ""); ctx.prec = 700; B0 = 0.9102722
MEMBERS = ((23.7, 9, 200), (60, 12, 280), (100, 10, 320), (100, 20, 360))      # n, number (0 is the first), series length; Q < 1/2, where the cone is the series' nearest singularity


def theta(n, r): return B0 * (1 - (r * r / n / 2 if n else 0)) / r


def start(n, r, lam, u, K=70):
    """E, c and the disturbance e, o, delta c, delta B/B at x^2 = u from the center's series (the recursion of no_echo_modes.mode, every unknown kept)"""
    n, c, E, O, q, cw = nm.back(arb(repr(float(n))), arb(r), K); cv = nm.cv; lam = acb(complex(lam).real, complex(lam).imag)
    e, o, d, g, b = [lam * 0], [lam * 0 + 1], [lam * 0], [lam * 0], [lam * 0]; G = [2 * k * v for k, v in enumerate(c)]; h = [(2 * k + n - 1) * v for k, v in enumerate(E)]; O2 = [2 * k * v for k, v in enumerate(O)]; he, oo = [lam * 0], [lam * 0]
    for k in range(1, K):
        s = (2 * k - 1 + lam) * o[k - 1] - cv(he, c, k, 0, k - 1) - cv(d, h, k, 0, k - 1) - cv(e, G, k, 0, k - 1) - cv(g, E, k, 0, k - 1)
        e.append(s / (2 * k + n - 1)); he.append((2 * k + n - 1) * e[k]); b.append(-(4 * cv(e, E, k) + 4 * cv(o, O, k - 1) + cv(b, q, k, 0, k - 1)) / (2 * k + n - 1))
        g.append(cv(d, q, k, 0, k - 1) - cv(b, cw, k)); d.append(g[k] / (2 * k))
        o.append(((2 * k + lam) * e[k] - cv(oo, c, k, 0, k - 1) - cv(d, O2, k) - cv(o, G, k, 0, k - 1) - cv(g, O, k)) / (2 * k)); oo.append(2 * k * o[k])
    return np.array([np.polyval(np.array([complex(v) for v in a])[::-1], u) for a in (E, c, e, o, d, b)])


def rhs(n, b, lam):
    """d/d ln u of (E, c, e, o, delta c, delta B/B), the equations behind those series; O = (E + b)/c"""
    def f(L, y):
        u = np.exp(L); E, c, e, o, d, B = y; O = (E + b) / c; q = 2 * E * E + 2 * u * O * O - 4 * c * E * O; G = c * q; D = c * c - u
        a0 = -(n - 1) * c * E - E * G + u * O; b0 = -O * G; tE, tO = (c * a0 + u * b0) / D, (a0 + c * b0) / D; g = d * q - B * c * (q + n - 1)
        a = -(n - 1) * c * e - e * G - d * (tE + (n - 1) * E) - g * E + u * (1 + lam) * o; h = lam * e - o * G - d * tO - g * O
        return np.array([tE, G, (c * a + u * h) / D, (a + c * h) / D, g, -(n - 1) * B - 4 * (e * E + u * o * O) - B * q]) / 2
    return f


def beyond(n, r, lam, us):
    """[(Im p of the disturbance, Im p of the solution, Im of x dE/dx/b)] at real x^2 = u past the cone, reached above it"""
    from scipy.integrate import solve_ivp
    b, uc, L = r / math.sqrt(2 * n), 1 / (1 - r * r / n), math.log(0.15); f = rhs(n, b, complex(lam)); out = []; H = 0.9j

    def go(y, a, z): return solve_ivp(lambda t, y: f(a + (z - a) * t, y) * (z - a), (0, 1), y, rtol=1e-13, atol=1e-16, method="DOP853").y[:, -1]
    y = go(start(n, r, lam, 0.15), L, L + 0.4 + H); a = L + 0.4 + H
    for u in us:
        z = math.log(u); y = go(y, a, z + H); a = z + H; w = go(y, a, z); E, c, e, o = w[:4]; x = math.sqrt(u); out.append(((e + x * o).imag, (E + x * (E + b) / c).imag, e.imag, 2 * f(z, w)[0].imag / b))
    return out


def height(n, Q, u):
    """Re S at x^2 = u past the cone: the log of the size of the solution's rough part over that at its birth"""
    return n / (2 * (1 - Q)) * math.log(Q * ((1 - Q) * u - 1)) - n / 2 * math.log(Q * u)


def formula(n, r, lam, u):
    import cmath
    Q = r * r / n; al = 1 - Q; J = n / 2 * Q / al; Y = al * u - 1; s = lambda z: cmath.sin(math.pi * z); q = (0.25 if MUT == "quarter" else 0.75) + theta(n, r); l = lam / al
    return n * math.sqrt(2 * Q) / (lam * al) * (1 + lam / ((lam - al) * Y) - al * (lam - 1) / (lam - al) * cmath.exp(-l * math.log(Q * Y)) * s(J - l - q) / s(J - q))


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


def shift():
    """lam = 1 is a shift of t: its e is x dE/dx/b exactly, on any r"""
    n, J = 40.0, 9.25; Q = 2 * J / (n + 2 * J); r = math.sqrt(Q * n); w = beyond(n, r, 1.0 if MUT != "late" else 1.01, [5.0 / (1 - Q), 7.0 / (1 - Q)]); e = max(abs(v[2] / v[3] - 1) for v in w)
    return say(e < 1e-6, f"past the cone the mode lam = 1 is the shift of t: relative difference {e:.1e} (bar 1e-6)")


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


TRIAL = ((0.20, 20.30), (0.45, 20.60), (0.30, 41.00), (0.30, 80.45), (0.10, 41.45))              # Q, J
SPOTS = (0.4, 1.3, 1.75, 2.6, -0.45, -1.6, complex(1.2, 1.5), complex(0.5, 3))                  # lam/(1 - Q)


def trial():
    bad, rows = 0, []
    for Q, J in TRIAL:
        n = 2 * J * (1 - Q) / Q; r = math.sqrt(Q * n); us = []
        for h in (-14.0, -8.0):
            a, b = 1.01 / (1 - Q), 1e4
            for _ in range(80): m = math.sqrt(a * b); a, b = (m, b) if height(n, Q, m) < h else (a, m)
            us.append(a)
        worst = 0
        for l in SPOTS:
            for u, w in zip(us, beyond(n, r, l * (1 - Q), us)):
                if isinstance(l, complex): w2 = beyond(n, r, (l * (1 - Q)).conjugate(), us)[us.index(u)]; a = (w[0] + w2[0]) / 2 / w[1]; f = (formula(n, r, l * (1 - Q), u) + formula(n, r, (l * (1 - Q)).conjugate(), u)).real / 2
                else: a = w[0] / w[1]; f = formula(n, r, l * (1 - Q), u).real
                size = n * math.sqrt(2 * Q) / abs(l * (1 - Q)**2) * max(1, abs((l * (1 - Q) - 1) / (l - 1)) * (Q * ((1 - Q) * u - 1))**(-complex(l).real) / abs(math.sin(math.pi * (J - 0.75 - theta(n, r)))) * math.cosh(math.pi * complex(l).imag))
                e = abs(a - f) / size; worst = max(worst, e); rows.append([Q, J, f"{r:.8f}", complex(l).real, complex(l).imag, f"{u:.6f}", f"{a:.8g}", f"{f:.8g}", f"{e:.2e}"])
        bad += say(worst < 1.5 / r, f"Q {Q} J {J} n {n:.2f} r {r:.4f}: largest miss over the size of its terms {worst:.4f}, times r {worst * r:.3f} (bar 1.5/r)")
    if "csv" in KW: write(KW["csv"], ["Q", "J", "r", "re_lambda_over_1_minus_Q", "im", "x2", "ratio_computed", "ratio_formula", "miss_over_size"], rows)
    return bad


def write(name, head, rows):
    with open(name, "w", newline="") as g: csv.writer(g, lineterminator="\n").writerows([head] + rows)


if __name__ == "__main__":
    todo = [a for a in ARGS[1:] if not a.startswith("--")] or ["derive", "shift", "stored", "rates", "trial"]; bad = sum({"derive": derive, "shift": shift, "rates": rates, "stored": stored, "trial": trial}[t]() for t in todo)
    print("PASS" if not bad else f"{bad} FAILED"); sys.exit(1 if bad else 0)
