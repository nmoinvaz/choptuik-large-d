"""The defect of the stored orbit at points of the complex ellipse, from the ray ODEs of the double null system. Not a bound.

    python3 exrev_defect.py WINDOWS.json [--windows 1,40,128] [--us 0,0.5,1] [--angles 6] [--eta 0.22] [--mutate=NAME]

WINDOWS.json comes from exrev_dump.py (the polynomial rows of each window, as hex integers over 2^P). This file imports nothing
from cone_*.py. From q(u, s) and W(u, s) (Chebyshev series in (s - 2/5) / (13/20), monomials in the window time u) it follows the
ray s -> tau s* from the center by Taylor steps in s (Picard iteration on series, 700 bits) for
    R' = A, A' = W A - R Psi^2, Omega' = (W/2) Omega, M' = R^2 (1 - 2M/R) Psi^2 / (2A), (R w)' = -B Psi,  B = -Omega^2 (1 - 2M/R) / (4A)
with Psi = s^-2 int t q dt, start R = 0, A = 1, Omega = 2, M = 0, and then forms
    N_q = -Psi' + 2 F + s F',  F = w',   N_W = 2 (-B' / R - w Psi),
the same N as the note's (exrev_flow.py compares them at the float level). The residual is
    d_sigma x - (1 - s) x_s + x - N(x),  d_sigma = (Nw / T) d_u,
at s* = 2/5 + (13/20) (cos(theta - i eta)) for theta = k pi / (angles - 1), k = 0 ... angles - 1, and at the window times --us.
Printed: the largest |residual| per window against the note's bound (data/exist2_defect.csv). Exits 1 if a value is above the bound.
B' is also taken from the derivative of the series and from -Omega^2 M / (2 R^2); their difference is printed.
Mutations (each must exit 1): coef (q row 3 of the time polynomial scaled by 1 + 1e-20), sign (N_W sign), window (the time
derivative of the next window), mass (M' with 1/A replaced by 1).
"""
import argparse
import csv
import json
import os
import sys
import time

from flint import acb, acb_series, arb, ctx, fmpz

ctx.prec, ctx.cap = 700, 60
L = 60
SC, H = arb(2) / 5, arb(13) / 20


def ser(c):
    return acb_series(c, L)


def integ(f, c0):
    return ser([c0] + [f[i] / (i + 1) for i in range(L - 1)])


def down(f, k):
    return ser([f[i + k] for i in range(L - k)])


def cheb_local(coef, s0):
    """Taylor series at s0 of sum c_n T_n((s - 2/5) / (13/20))."""
    t = ser([(s0 - SC) / H, 1 / H])
    a, b, out = ser([1]), t, ser([coef[0]]) + coef[1] * t
    for c in coef[2:]:
        a, b = b, 2 * t * b - a
        out += c * b
    return out


def time_coef(rows, u, P, deriv):
    """Chebyshev coefficients of the time polynomial (or its derivative) at u."""
    tot = None
    for i, r in enumerate(rows):
        if deriv:
            if not i:
                continue
            f = i * u ** (i - 1)
        else:
            f = u ** i
        v = [acb(arb(fmpz(int(x, 16))) * f) for x in r]
        tot = v if tot is None else [a + b for a, b in zip(tot, v)]
    sc = arb(1) / arb(fmpz(1 << P))
    return [c * sc for c in tot]


def step(s0, j, q, W, st, mut):
    """One Taylor step of the ray ODEs from s0. Returns the series at s0 and the state at s0 + h."""
    R0, A0, O0, M0, P0, Iq = st
    x = ser([s0, 1])
    qs, Ws = cheb_local(q, s0), cheb_local(W, s0)
    iq = integ(x * qs, Iq)
    Psi = down(iq, 2) if j == 0 else iq / (x * x)
    P2 = Psi * Psi
    E = Ws / 2
    R, A, O, M, P = ser([R0, A0]), ser([A0]), ser([O0]), ser([M0]), ser([P0])
    for _ in range(L + 2):
        MR = down(M, 1) / down(R, 1) if j == 0 else M / R
        Nn = 1 - 2 * MR
        B = -(O * O) * Nn / (4 * A)
        R, A, O, M, P = (integ(A, R0), integ(2 * E * A - R * P2, A0), integ(E * O, O0),
                         integ(R * R * Nn * P2 / (2 * (ser([1]) if mut == "mass" else A)), M0), integ(-B * Psi, P0))
    MR = down(M, 1) / down(R, 1) if j == 0 else M / R
    Nn = 1 - 2 * MR
    B = -(O * O) * Nn / (4 * A)
    return dict(R=R, A=A, O=O, M=M, P=P, B=B, Psi=Psi, qs=qs, Ws=Ws, iq=iq, s0=s0)


def advance(S, h):
    def at(f):
        v = acb(0)
        for c in reversed([f[i] for i in range(L)]):
            v = v * h + c
        return v
    return (at(S["R"]), at(S["A"]), at(S["O"]), at(S["M"]), at(S["P"]), at(S["iq"]))


def defect_at(rows, drows, P, u, Nw, T, sstar, steps, mut):
    q = time_coef(rows[0], u, P, False)
    W = time_coef(rows[1], u, P, False)
    dq = time_coef(drows[0], u, P, True)
    dW = time_coef(drows[1], u, P, True)
    f = Nw / T
    h = sstar / steps
    st = (acb(0), acb(1), acb(2), acb(0), acb(0), acb(0))
    for j in range(steps + 1):
        S = step(h * j, j, q, W, st, mut)
        if j == steps:
            break
        st = advance(S, h)
    s = S["s0"]
    R, A, B, P_, Psi = S["R"], S["A"], S["B"], S["P"], S["Psi"]
    w = P_ / R
    F = (-B * Psi - A * w) / R
    Bs_formula = -(S["O"] * S["O"]) * S["M"] / (2 * R * R)
    Bs = B[1]
    Nq = -Psi[1] + 2 * F[0] + s * F[1]
    NW = 2 * (-Bs / R[0] - w[0] * Psi[0])
    if mut == "sign":
        NW = -NW
    qs, Ws = S["qs"], S["Ws"]
    rq = f * dq_at(dq, s) - (1 - s) * qs[1] + qs[0] - Nq
    rW = f * dq_at(dW, s) - (1 - s) * Ws[1] + Ws[0] - NW
    return rq, rW, Bs - Bs_formula[0]


def dq_at(c, s):
    return cheb_local(c, s)[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("windows_json")
    ap.add_argument("--windows", default="1")
    ap.add_argument("--us", default="0,0.5,1")
    ap.add_argument("--angles", type=int, default=6)
    ap.add_argument("--eta", default="0.22")
    ap.add_argument("--steps", type=int, default=40)
    ap.add_argument("--mutate")
    ap.add_argument("--bounds", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "exist2_defect.csv"))
    a = ap.parse_args()
    d = json.load(open(a.windows_json))
    P, Nw = d["P"], d["Nw"]
    T = arb(fmpz(int(d["T"], 16))) / arb(fmpz(1 << P))
    bounds = {int(r["window"]): (float(r["residual_q"]), float(r["residual_W"])) for r in csv.DictReader(open(a.bounds))}
    eta = arb(a.eta)
    us = [arb(x) for x in a.us.split(",")]
    bad = False
    for wj in [int(v) for v in a.windows.split(",")]:
        win = d["windows"][str(wj)]
        rows = (win["q"], win["W"])
        drows = rows
        if a.mutate == "coef":
            r = [list(x) for x in win["q"]]
            r[3] = [hex(int(int(x, 16) * (1 + 10 ** -20))) for x in r[3]]
            rows = (r, win["W"])
            drows = rows
        if a.mutate == "window":
            drows = (d["windows"][str(wj + 1)]["q"], d["windows"][str(wj + 1)]["W"]) if str(wj + 1) in d["windows"] else rows
        big = [0.0, 0.0]
        bsd = 0.0
        t0 = time.time()
        for k in range(a.angles):
            theta = arb.pi() * k / max(a.angles - 1, 1)
            sstar = acb(SC + H * theta.cos() * eta.cosh(), H * theta.sin() * eta.sinh())
            for u in us:
                rq, rW, bd = defect_at(rows, drows, P, u, Nw, T, sstar, a.steps, a.mutate)
                big[0] = max(big[0], float(abs(rq).mid()))
                big[1] = max(big[1], float(abs(rW).mid()))
                bsd = max(bsd, float(abs(bd).mid()))
                print(f"  window {wj} theta {k}/{a.angles - 1} u {u.str(3)}: |res_q| {float(abs(rq).mid()):.2e} |res_W| {float(abs(rW).mid()):.2e}", flush=True)
        bq, bw = bounds[wj]
        print(f"window {wj}: max over {a.angles * len(us)} points q {big[0]:.3e} W {big[1]:.3e}; note's bound q {bq:.3e} W {bw:.3e}; "
              f"|B' two ways| {bsd:.1e}; {time.time() - t0:.0f} s", flush=True)
        if big[0] > bq or big[1] > bw:
            bad = True
    print("FAIL" if bad else "PASS")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
