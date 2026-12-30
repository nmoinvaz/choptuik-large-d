"""Second program for A_series_convergence.md (#1329), written apart from check_series_convergence.py and sharing only its CSV files.

    python3 proof/check_series_convergence_second.py [--mutate=drop|bound|center]

The series for phi_0 = cos(tau), a_0 = 1 by plain Fourier coefficients in mpmath (80 digits) to order 16 at e = 1/2, 1/8, 1/50: the l1 norms of phi_n against
series_convergence_coeffs.csv (1e-8) and the momentum constraint (1e-60).  Then the constants of section 4 from the five conditions, K against series_convergence_bound.csv (1e-6), and
the majorant sequences of Lemma 1 against the class to order 120.  Last, with sympy, that c = alpha/a and
the polar-areal equation of a hold with a^2 = 1 + 2 e_1 s E, so that a = 1 at s = 0.  --mutate=drop leaves out the term -2 e j phi_j E_(n-j) of the wave equation; --mutate=bound takes K / 10^6 for the class; --mutate=center
turns the sign of the curvature term.  Each must exit 1.  Needs mpmath and sympy (gmpy2 makes it faster): about a minute.  No 80-bit longdouble.
"""
import csv
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = next((v.split("=", 1)[1] for v in sys.argv[1:] if v.startswith("--mutate=")), None)
assert MUT in (None, "drop", "bound", "center"), MUT
KAPPA = 32


class Fourier(dict):
    """a trigonometric polynomial {k: coefficient of e^(i k tau)}"""

    def scale(s, c):
        return Fourier({k: v * c for k, v in s.items()})

    def __mul__(s, o):
        r = Fourier()
        for a, x in s.items():
            for b, y in o.items(): r[a + b] = r.get(a + b, 0) + x * y
        return r

    def less(s, m):
        """(d/dtau - m) of it"""
        return Fourier({k: v * (1j * k - m) for k, v in s.items()})

    def l1(s):
        return sum((abs(v) for v in s.values()), mp.mpf(0))


def total(terms):
    r = Fourier()
    for t in terms:
        for k, v in t.items(): r[k] = r.get(k, 0) + v
    return r


def series(e, N):
    """phi_0 .. phi_N and the worst relative residual of the momentum constraint"""
    e1 = e / (1 - e); half = mp.mpf(1) / 2; phi, a, k, S, E = [Fourier({1: half, -1: half})], [Fourier({0: mp.mpf(1)})], [], [], []
    for n in range(N):
        if n: a.append(total([E[n - 1 - j] * a[j] for j in range(n)]).scale(mp.mpf(-1) / n))
        k.append(total([a[n - j] * phi[j].less(2 * j) for j in range(n + 1)]))
        S.append(total([k[j] * k[n - j] for j in range(n + 1)] + [(phi[i + 1] * phi[n - i]).scale(2 * e * (i + 1) * (n - i)) for i in range(n)]))
        own = total([E[j] * total([S[n - 1 - j].scale(half), E[n - 1 - j].scale(-1)]) for j in range(n)]).scale(2 * e1); E.append(total([S[n].scale(half), own]).scale(1 / (1 + 2 * e1 * (n + 1))))
        wave = [a[n - j] * k[j].less(1 + 2 * j) for j in range(n + 1)] + ([] if MUT == "drop" else [(phi[j] * E[n - j]).scale(-2 * e * j) for j in range(1, n + 1)])
        phi.append(total(wave).scale(1 / ((n + 1) * (1 + e + 2 * e * n))))
    worst = mp.mpf(0)
    for n in range(N - 1):
        g = [Fourier({0: 1 - e})] + [E[i].scale(2 * e) for i in range(n)]; px = [phi[i + 1].scale(i + 1) for i in range(n + 1)]; kp = [total([k[j] * px[i - j] for j in range(i + 1)]) for i in range(n + 1)]
        left = total([a[n - j] * E[j].less(2 + 2 * j) for j in range(n + 1)]); right = total([kp[i] * g[n - i] for i in range(n + 1)]); worst = max(worst, total([left, right.scale(-1)]).l1() / left.l1())
    return phi, worst


def constants(e, rho0, A, B):
    """the least K of the five conditions, and (f, g, h, s, p)"""
    e1 = e / (1 - e); c = 8 + 2 * rho0; H0 = 2 * c * A * B; P0 = H0 ** 2 / (2 * (1 + 2 * e1)); R0 = H0 ** 2 / 2 + P0; f = 32 * c ** 2 * A ** 2 * B / (1 + e); g = 8 * P0 * A; h = 3 * c * (B * g + A * f)
    s = 2 * (2 * H0 * h + 2 * e * KAPPA * f ** 2); p = s / (2 * e1) + 8 * P0 * R0; r = s / 2 + p

    def closes(K):
        return (KAPPA * g * f / K <= B * g + A * f and KAPPA * h * h / K <= 2 * H0 * h + 2 * e * KAPPA * f * f and 4 / K * (P0 * r + R0 * p + KAPPA * p * r / K) <= p / 2
                and g * K >= 2 * (P0 * g + A * p + KAPPA * p * g / K) and f * K >= 81 * c / (16 * e) * (g * H0 + A * h + KAPPA * g * h / K) + mp.mpf(27) / 16 * f * (P0 + KAPPA * p / K))
    lo, hi = mp.mpf(1), mp.mpf(10) ** 60
    for _ in range(300):
        m = mp.sqrt(lo * hi); lo, hi = (lo, m) if closes(m) else (m, hi)
    return hi, (f, g, h, s, p)


def class_ratio(e, rho0, A, B, N, K, cs):
    """the largest ratio of Lemma 1's sequences to the class for 1 <= n <= N"""
    f, g, h, s, p = cs; e1 = e / (1 - e); c = 8 + 2 * rho0; F, G, H, S, P = [B], [A], [], [], []; worst = 0
    for n in range(N):
        if n: G.append(sum(P[n - 1 - j] * G[j] for j in range(n)) / n)
        H.append((n + 2) * c * sum(G[n - j] * F[j] for j in range(n + 1))); S.append(sum(H[j] * H[n - j] for j in range(n + 1)) + 2 * e * sum((i + 1) * (n - i) * F[i + 1] * F[n - i] for i in range(n)))
        P.append((S[n] / 2 + 2 * e1 * sum(P[j] * (S[n - 1 - j] / 2 + P[n - 1 - j]) for j in range(n))) / (1 + 2 * e1 * (n + 1)))
        F.append(((n + 2) * c * sum(G[n - j] * H[j] for j in range(n + 1)) + 2 * e * sum(j * F[j] * P[n - j] for j in range(1, n + 1))) / ((n + 1) * (1 + e + 2 * e * n)))
        if n: w, m = K ** (n - 1), n + 1; worst = max(worst, F[n] * m ** 3 / (f * w), G[n] * m ** 3 / (g * w), H[n] * m ** 2 / (h * w), S[n] * m ** 2 / (s * w), P[n] * m ** 3 / (p * w))
    return worst


def center():
    """what is left of c = alpha/a and of a's equation when a^2 = 1 + 2 e_1 s E and E solves the metric equation; s = r^2 / (2 n), e = 1/n"""
    import sympy as sp
    s, e = sp.symbols("s e", positive=True); E, S = sp.Function("E")(s), sp.Function("S")(s); n = 1 / e; e1 = e / (1 - e); a2 = 1 + 2 * e1 * s * E; sign = -1 if MUT == "center" else 1
    dlog_a = -sign * (n - 1) / 2 * (a2 - 1) + s * S / 2; dlog_alpha = sign * (n - 1) / 2 * (a2 - 1) + s * S / 2; metric = E + 2 * e1 * sp.diff(s * E, s) - S / 2 - 2 * e1 * s * E * (S / 2 - E)
    return sp.simplify(2 * s * E - (dlog_alpha - dlog_a)), sp.simplify(2 * s * sp.diff(a2, s) - 2 * a2 * dlog_a - 2 * s * metric)


def main():
    mp.mp.dps = 80; bad = 0; rows = lambda name: csv.DictReader(open(os.path.join(HERE, name), newline="")); frac = lambda t: mp.mpf(t.split("/")[0]) / mp.mpf(t.split("/")[1])
    l1 = {(r["e"], int(r["n"])): float(r["l1"]) for r in rows("series_convergence_coeffs.csv") if r["case"] == "cos"}
    for e in ("1/2", "1/8", "1/50"):
        phi, resid = series(frac(e), 17); miss = max(abs(phi[n].l1() / l1[e, n] - 1) for n in range(17)); ok = miss < 1e-8 and resid < 1e-60; bad += not ok
        print(f"  [{'ok' if ok else 'FAIL'}] e {e}: phi_0 .. phi_16 off by {float(miss):.1e} at most, constraint residual {float(resid):.1e}")
    for r in rows("series_convergence_bound.csv"):
        e, rho0, A = frac(r["e"]), mp.mpf(r["rho0"]), mp.mpf(r["A"]); B = mp.exp(rho0); K, cs = constants(e, rho0, A, B); w = class_ratio(e, rho0, A, B, 120, K / (10 ** 6 if MUT == "bound" else 1), cs)
        ok = abs(K / mp.mpf(r["K"]) - 1) < 1e-6 and abs(B / mp.mpf(r["B"]) - 1) < 1e-6 and w <= 1 + mp.mpf(10) ** -40; bad += not ok
        print(f"  [{'ok' if ok else 'FAIL'}] e {r['e']}: K {float(K):.6e} (stored {float(r['K']):.6e}), sequences at most {float(w):.3g} of the class to order 120")
    left = center(); ok = left == (0, 0); bad += not ok; print(f"  [{'ok' if ok else 'FAIL'}] a^2 = 1 + 2 e_1 s E solves the metric equations: left over {left[0]} and {left[1]}")
    print("pass" if not bad else f"{bad} FAILED"); return int(bad > 0)


if __name__ == "__main__":
    sys.exit(main())
