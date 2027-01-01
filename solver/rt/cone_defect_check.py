"""The residual of the stored orbit (cone_defect.py) at single points, by other formulas and another method. Not a bound.

    python3 cone_defect_check.py data/exist2_orbit.json [--windows 1,40,100] [--steps 40] [--bar 1e-26] [--mutate=NAME]

Along one ray the functions follow from integrals from the center (the closed forms in the proof of Hernanz's Lemma 9), taken by
Taylor steps of 1/40 in s (--steps) with 60 terms, at 600 bits. At 300 bits the rounding near s = 1 reaches 1e-26 in window 128.
    rho'' = W rho' - Psi^2 rho, G = int W, Psi = s^-2 int t q dt, a = rho / s, chi = e^G / a^2, beta = s^-1 int e^G dt / a^2,
    Z = int beta a Psi dt / rho, M = int t^2 a^3 Psi^2 beta e^-G dt / (s^2 rho),
and N_q = (s Z)'' - (q - 2 Psi) / s, N_W = -2 Z Psi + 2 chi M. cone_defect.py uses none of these: it solves averaged
Volterra equations for c_hat = a'/a, chi, beta, Z and M by polynomials in the time and s. Shared: the file of the orbit, the polynomials
it stands for (class Window) and the flow's equation.

Printed: the largest |d_sigma x - d_s((1 - s) x) - N(x)|, rounding included, over s = 0.1, 0.2, ..., 1 at the middle and the
end of each window. Exits 1 above the bar. Mutations (each must exit 1): field (the term 2 chi M scaled by 1 + 1e-15), ray (rho'' with Psi^2 scaled by 1 + 1e-15).
"""
import argparse
import json
import os
import sys

from flint import arb, arb_series, ctx, fmpz

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cone_defect as cd

L = 60


def series(c):
    return arb_series(c, L)


def local(coef, s0):
    """Taylor series at s0 of sum c_n T_n((s - 2/5) / (13/20))."""
    t = series([(s0 - arb(2) / 5) * 20 / 13, arb(20) / 13])
    a, b, out = series([1]), t, series([coef[0]]) + coef[1] * t
    for c in coef[2:]:
        a, b = b, 2 * t * b - a
        out += c * b
    return out


def at(f, h):
    v = arb(0)
    for c in reversed([f[i] for i in range(L)]):
        v = v * h + c
    return v.mid()


def integral(f, c0):
    return series([c0] + [f[i] / (i + 1) for i in range(L - 1)])


def deriv(f):
    return series([(i + 1) * f[i + 1] for i in range(L - 1)])


def down(f, k):
    """f / s^k at s0 = 0, for a series that starts at order k."""
    return series([f[i + k] for i in range(L - k)])


def ray(q, W, mutate, steps):
    """N(x) at s = 0.1, ..., 1."""
    h = arb(1) / steps
    one = 1 + arb(10) ** -15
    rho, drho, G, Iq, Ie, Iz, Im = arb(0), arb(1), arb(0), arb(0), arb(0), arb(0), arb(0)
    out = []
    for j in range(steps + 1):
        s0 = h * j
        s = series([s0, 1])
        qs, Ws = local(q, s0), local(W, s0)
        g = integral(Ws, G)
        eg = g.exp()
        iq = integral(s * qs, Iq)
        Psi = down(iq, 2) if j == 0 else iq / (s * s)
        P2 = Psi * Psi * (one if mutate == "ray" else 1)
        r = [rho, drho]                                                       # rho'' = W rho' - Psi^2 rho, order by order
        for n in range(L - 2):
            v = sum((Ws[i] * (n - i + 1) * r[n - i + 1] - P2[i] * r[n - i] for i in range(n + 1)), arb(0))
            r.append(v / ((n + 1) * (n + 2)))
        R = series(r)
        ie = integral(eg, Ie)
        a = down(R, 1) if j == 0 else R / s
        be = (down(ie, 1) if j == 0 else ie / s) / (a * a)
        iz = integral(be * a * Psi, Iz)
        im = integral(s * s * a * a * a * P2 * be / eg, Im)
        Z = down(iz, 1) / a if j == 0 else iz / R
        M = down(im, 3) / a if j == 0 else im / (s * s * R)
        if j % (steps // 10) == 0 and j:
            z2 = deriv(deriv(s * Z))
            two = 2 * (one if mutate == "field" else 1)
            out.append((s0, z2[0] - (qs[0] - 2 * Psi[0]) / s0, two * (eg[0] / (a[0] * a[0])) * M[0] - 2 * Z[0] * Psi[0],
                        qs[1] * (1 - s0) - qs[0], Ws[1] * (1 - s0) - Ws[0]))
        rho, drho, G, Iq, Ie, Iz, Im = at(R, h), at(deriv(R), h), at(g, h), at(iq, h), at(ie, h), at(iz, h), at(im, h)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("orbit")
    ap.add_argument("--windows", default="1,40,100")
    ap.add_argument("--bar", type=float, default=1e-26)
    ap.add_argument("--steps", type=int, default=40, help="Taylor steps from s = 0 to 1, a multiple of 10")
    ap.add_argument("--mutate")
    a = ap.parse_args()
    with open(a.orbit) as f:
        st = json.load(f)
    P, Nw, T = st["P"], st["Nw"], int(st["T"], 16)
    ctx.prec, ctx.cap = 600, L
    sc = arb(1) / arb(fmpz(1 << P))
    want, worst = [int(v) for v in a.windows.split(",")], 0.0
    for j, _, K, _, Fq, FW in cd.walk(st, max(want)):
        if j + 1 in want:
            n_ = range(len(Fq[0]))
            val = lambda R, u: [sum((arb(fmpz(r[n])) * u ** i for i, r in enumerate(R)), arb(0)).mid() * sc for n in n_]
            der = lambda R, u: [sum((arb(fmpz(r[n])) * i * u ** (i - 1) for i, r in enumerate(R) if i), arb(0)).mid() * sc * Nw / (arb(fmpz(T)) * sc)
                             for n in n_]
            for u in (arb(1) / 2, arb(1)):
                q, W, dq, dW = (f(R, u) for f in (val, der) for R in (Fq, FW))
                big = 0.0
                for s0, nq, nw, lq, lw in ray(q, W, a.mutate, a.steps):
                    for v in (local(dq, s0)[0] - lq - nq, local(dW, s0)[0] - lw - nw):
                        big = max(big, abs(float(v.mid())) + float(v.rad()))
                print(f"window {j + 1}, time {u.str(2)} of it: largest residual at ten points {big:.2e}", flush=True)
                worst = max(worst, big)
    if not worst < a.bar:
        print(f"FAIL: above {a.bar}")
        sys.exit(1)
    print("PASS")


if __name__ == "__main__":
    main()
