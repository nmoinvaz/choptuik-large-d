"""The source at -S0 of notes/LADDER_LAW.md (step 4), from solved states with all their digits (needs python-flint).

points DIR [n ...]    the powers of v = s/(s + a) are rewritten for a larger a, 1.5 times the one that puts -S0 at
    v = -1, so that the center's singular points near -S0 are the nearest ones.  They are read from the late powers.
    Then the length C(S) is continued to them, and omega^2 int C^2/(4 S^2) dS + i omega ln S from there is compared
    with the closed form's from -S0, and the size conditions are given without that change:
    data/ladder_law_source.csv
order DIR [n ...]     the next order of a disturbance's exponent on the solved centers near -S0, and what is left of
    the equation of step 2 after it: data/ladder_law_next_order.csv
check DIR [--mutate=next_order|digits|angle]
    the next order cancels the equation's weighted mean, and two ranges of powers give the same singular points;
    exit 1 when one fails, and each mutation must fail
"""

import csv
import gzip
import os
import sys

import numpy as np
from flint import acb, acb_poly, arb, ctx, fmpz

import ladder_law as law
from ladder_law_center import SIZES, agm_k

HERE = os.path.dirname(os.path.abspath(__file__))
OPT = dict(x[2:].partition("=")[::2] for x in sys.argv if x.startswith("--"))
MUT, F, G = OPT.get("mutate"), 3.0, 256
TH, MU = 2 * np.pi * np.arange(G) / G, np.fft.fftfreq(G, 1 / G)
SOURCE, ORDER = f"{HERE}/data/ladder_law_source.csv", f"{HERE}/data/ladder_law_next_order.csv"


def closed(y, B):
    """C^2 of the closed form at S = -S0 + y, y complex"""
    a = B / np.tanh(2 * B * y)
    return (4 * agm_k((a - B) / (a + B)) / np.sqrt(a + B) / (2 * np.pi)) ** 2


def powers(path, top=260):
    """the powers of u = S/(S + F S0) of each harmonic of a state, from its powers of v = s/(s + a)"""
    ctx.prec = 900
    t = (gzip.open(path, "rt") if path.endswith(".gz") else open(path)).read().split()
    M, J, a, w = int(t[0]), int(t[1]), arb(t[2]), arb(t[3])
    K, x, J = (M + 1) // 2, t[4:], min(J - 45, top)
    if MUT == "digits":
        x = [z[:12] + ("e" + z.split("e")[1] if "e" in z else "") for z in x[: 4 * K * (J + 1)]]
    Y = [[acb(arb(x[4 * K * j + 2 * i]), arb(x[4 * K * j + 2 * i + 1])) for j in range(J + 1)] for i in range(K)]
    y0, wf = np.array([complex(y[0]) for y in Y]), float(w)
    k = law.brentq(lambda k: law.power(k) - (abs(y0) ** 2).sum() / 2 / wf**2, 1e-4, 0.8)
    a0, B = map(float, law.shape(k))
    S0 = np.arctanh(B / a0) / (2 * B)
    r = arb(2 * F * S0 / wf**2) / a
    fac = [arb(fmpz.fac_ui(j)) for j in range(J + 1)]
    H, ctx.cap = acb_poly([(1 - r) ** d / fac[d] for d in range(J + 1)]), J + 1
    U = np.zeros((J + 1, K), complex)
    for i in range(K):  # v^j = r^j u^j (1 + (r - 1) u)^-j, with binomials (m-1)!/((j-1)! (m-j)!)
        P = acb_poly([0] + [Y[i][j] * r**j / fac[j - 1] for j in range(1, J + 1)]) * H
        U[:, i] = [y0[i]] + [complex(P[m] * fac[m - 1]) for m in range(1, J + 1)]
    return U, k, wf, S0, B


def nearest(U, m, n=14):
    """the two nearest singular points S/S0, conjugate to each other, from a three-term recurrence of late powers"""
    up, down = [], []
    for c in U[:, :4].T:
        s = abs(c[m]) ** (1 / m)
        q = c[m - n - 2 : m + 1] / s ** np.arange(m - n - 2, m + 1)
        p = np.linalg.lstsq(np.column_stack([q[:n], q[1 : n + 1]]), q[2 : n + 2], rcond=None)[0]
        for z in np.roots([1, -p[1], -p[0]]) * s:
            u = 1 / z
            (up if u.imag > 0 else down).append(F * u / (1 - u))
    if not up or not down:
        return np.nan
    x, y = np.array(up), np.array(down)
    return (np.median(x.real) + np.median(y.real)) / 2 + 1j * (np.median(x.imag) - np.median(y.imag)) / 2


def lnc(S, U, S0, w, eta=0.0):
    """ln c(theta + i eta, S) and q along a path of S from 0"""
    u, K = S / (S + F * S0), U.shape[1]
    y, z, p = np.zeros((len(S), K), complex), np.zeros((len(S), K), complex), np.ones(len(S), complex)
    for c in U:
        y, z, p = y + p[:, None] * c, z + p[:, None] * c.conj(), p * u
    e = np.exp(1j * np.outer(2 * np.arange(K) + 1, TH + 1j * eta))
    q = (y @ e + z @ (1 / e)) ** 2 / 2 / w**2
    return np.vstack([0 * q[:1], np.cumsum(np.diff(S)[:, None] * (q[1:] + q[:-1]) / 2, 0)]), q


def scaled(ell, Y):
    """|Y L| with L = ln(4 / (B y)) at the point y = S + S0: near -S0 the closed form has C^2 = 2 y L^2 / pi^2"""
    Y = complex(Y.real, abs(Y.imag))
    return abs(Y * (ell + np.log(4 / Y)))


def point(path):
    U, k, w, S0, B = powers(path)
    J, N = len(U) - 1, 2001
    Y = np.array([(nearest(U, m) + 1) * w for m in range(J - 80, J - 3, 19)])
    Yc = np.nanmedian(Y.real) + 1j * np.nanmedian(Y.imag)
    x = np.linspace(0, 1, N)
    u = x * (Yc / w - 1) / (F + Yc / w - 1)
    S = F * S0 * u / (1 - u)
    with np.errstate(all="ignore"):  # the average over theta runs above or below the singular curve
        c = np.array([np.exp(lnc(S, U, S0, w, e)[0]).mean(1) ** 2 for e in (-0.15, -0.1, -0.07, -0.04)])
        C2 = np.median(c.real, 0) + 1j * np.median(c.imag, 0)
        off = np.sort(abs(c - C2), 0)[2]
    end = min((int(np.argmax(~(off < 1e-3))) or N) - 5, int(0.96 * N))
    fit = slice(end - 150, end)
    C2[end:] = np.polyval(np.polyfit(x[fit], C2[fit], 2), x[end:])
    g = np.zeros(N, complex)
    g[1:] = w * w * (C2[1:] - closed(S[1:] + S0, B)) / (4 * S[1:] ** 2)
    g[0] = g[1]
    y = np.linspace(0, 1, 4001) ** 2 * (S[-1] + S0)
    h = np.r_[0, w * w * closed(y[1:], B) / (4 * (y[1:] - S0) ** 2)]
    D = -np.trapezoid(g, S) - np.trapezoid(h, y) - 1j * w * np.log(-S[-1] / S0)
    R = -S0 * (1 - np.exp(-np.linspace(0, 1, 3001) * np.log(50)))
    at0 = np.exp(lnc(R, U, S0, w)[0]).mean(1).real ** 2
    row = [w, k, np.log(2 * w / np.arctanh(k)), Yc.real, abs(Yc.imag), np.nanstd(Y), D.real, D.imag, x[end], at0[-1]]
    return row + [f(k, w) - D.real for f in SIZES.values()] + [scaled(row[2], Yc)]


def angle(U, w, S0):
    """how far a state's first power of S is from ((D - 2)(D - 1)Y - F^2 Y)/omega^2, D = t d/dt = omega d/d(theta)"""
    e = np.exp(1j * np.outer(TH, 2 * np.arange(U.shape[1]) + 1))
    D, y = 1j * w * (2 * np.arange(U.shape[1]) + 1), 2 * (e @ U[0]).real
    d = ((D - 2) * (D - 1) * U[0] - e.conj().T @ y**3 / 2 / G) / w**2
    return abs(U[1] / (F * S0) - d).max() / abs(d).max()


def order(path, at=(0.5, 0.3, 0.2, 0.1, 0.05)):
    """the exponent's order 1 near -S0: V = w^2 v0 + w v1 + v2 - i theta with -v0' = C^2/(4 S^2)"""
    U, k, w, S0, B = powers(path)
    U = U if MUT == "angle" else U.conj()  # the solver's angle is -omega ln|t|, here it is +omega ln|t|
    if (miss := angle(U, w, S0)) > 1e-6:
        print(f"the angle has the wrong sign: the first power of S is off by {miss:.2f}")
        return [[np.nan] * 5 for _ in at]
    S = -S0 * (1 - np.exp(-np.linspace(0, 1, 4001) * np.log(50)))
    lc, q = lnc(S, U, S0, w)
    c, q, S = np.exp(lc.real)[40:], q.real[40:], S[40:]
    s = S[:, None]
    dS = lambda f: np.gradient(f, axis=0, edge_order=2) / np.gradient(S).reshape(-1, *[1] * (f.ndim - 1))
    dth = lambda f: np.fft.ifft(1j * MU * np.fft.fft(f, axis=1), axis=1)
    inv = np.where(MU == 0, 0, 1 / (1j * np.where(MU == 0, 1, MU)))
    integral = lambda f: np.fft.ifft(inv * np.fft.fft(f, axis=1), axis=1)
    C = c.mean(1)
    r, g = C / (2 * S), integral(c - C[:, None])
    m1 = ((c - C[:, None]) * dS(g)).mean(1) / (2 * S) - 1j / S
    v1 = dS(r[:, None] * g) + m1[:, None]
    t = -v1 / (2 * r[:, None])
    dh = c * t + 2 * s * v1 + 1j
    h = integral(dh)
    m2 = (c * t * t).mean(1) / C + (c * dS(h)).mean(1) / C - 1.5 / S
    y = S + S0
    if MUT == "next_order":
        m2 = m2 + np.log(4 / (B * y)) ** 2 / (24 * y)
    VS = -((w * r[:, None]) ** 2) + w * v1 + m2[:, None] + dS(h)
    D = lambda f: w * dth(f) - 2 * s * dS(f)
    DV = w * dth(w * r[:, None] * g + h) - 1j * w - 2 * s * VS
    R = DV**2 - DV - D(DV) - (1 - DV) * D(c) / c - w * w * q * c * c + w * w * VS * c * c
    rows = []
    for e in at:
        i = np.argmin(abs(y / S0 - e))
        rate = (y * (w * (m1 + 1j / S) + m2 + 1.5 / S))[i].real
        rows.append([w, e, rate, np.log(4 / (B * y[i])) ** 2 / 24, abs((R[i] / c[i]).mean()) / w**2])
    return rows


def table(dirs, ns, f, path, head):
    rows = []
    for n in ns or range(15, 101, 5):
        p = next((q for d in dirs for q in (f"{d}/n{n}.txt", f"{d}/n{n}.txt.gz") if os.path.exists(q)), None)
        if p:
            r = f(p)
            rows += [[n] + [f"{x:.6g}" for x in y] for y in (r if isinstance(r[0], list) else [r])]
            print(*rows[-1], flush=True)
    if not MUT:
        with open(path, "w", newline="") as o:
            csv.writer(o, lineterminator="\n").writerows([head.split()] + rows)


def check(d):
    bad = 0
    if MUT == "angle":
        return any(np.isnan(order(f"{d}/n20.txt", (0.5,))[0]))
    a, b = (order(f"{d}/n{n}.txt", (0.5,))[0] for n in (20, 75))
    ok = b[4] / a[4] < 1.2 * a[0] / b[0]
    print(f"{'PASS' if ok else 'FAIL'} weighted mean left at 0.5 S0, over omega^2: {a[4]:.3f} at 20, {b[4]:.3f} at 75")
    bad += not ok
    U, _, w, _, _ = powers(f"{d}/n60.txt")
    x, y = (nearest(U, m, 30) * w for m in (len(U) - 5, len(U) - 45))
    ok = abs(x - y) < 0.1
    print(f"{'PASS' if ok else 'FAIL'} singular points of 60, two ranges of powers: {abs(x - y):.3f} S0/omega apart")
    return bad + (not ok)


if __name__ == "__main__":
    v = [x for x in sys.argv[1:] if not x.startswith("--")]
    dirs, ns = [x for x in v[1:] if not x.isdigit()], [int(x) for x in v[1:] if x.isdigit()]
    if v[:1] == ["points"]:
        head = (
            "solution omega k l distance_times_omega_over_S0 height_times_omega_over_S0 spread size_added phase_added"
        )
        table(
            dirs,
            ns,
            point,
            SOURCE,
            head + " continued_to C2_at_0.02_S0 zigzag_size_left tail_size_left distance_times_L",
        )
    elif v[:1] == ["order"]:
        head = "solution omega y_over_S0 rate_per_ln_y estimate_L2_over_24 weighted_mean_left_over_omega2"
        table(dirs, ns or [20, 50, 75], order, ORDER, head)
    elif v[:1] == ["check"]:
        sys.exit(check(dirs[0]) > 0)
    else:
        sys.exit(__doc__)
