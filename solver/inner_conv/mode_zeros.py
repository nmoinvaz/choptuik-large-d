#!/usr/bin/env python3
"""mode_zeros.py: sign changes of the test field's modes on the echoing solutions at D = infinity (#1330, notes/MODE_ZEROS.md).

A test field u on the solution obeys u_s = D^2 u (proof/A_all_modes_shift.md); its modes e^(lam tau) chi(tau, u) are the eigenvectors of mode_tensor.py's operator with l = 0, and Q = (d_tau + 2T) chi / c is
(up to a positive factor) Du. Every eigenvalue is read in the odd class, folded to 0 <= Im <= omega (the constant 1 is at Im = omega). A rate is used only when it moves by less than 1e-3 between two (J, M).
Zeros are counted for Re(e^(i th) e^(lam tau) chi) along tau, per period 2 pi / omega of the solution (an echo), on a ray of fixed u (u = r^2/(n t^2), a fraction of the series' radius).

    mode_zeros.py convert V.npz OUT.npz J rho         a state of conv_v.py (series in v = u/(u + a)) as a state of conv.py (series in u, scaled by rho^j)
    mode_zeros.py table --states=DIR --csv=FILE      data/mode_zeros.csv: solutions first, second, third (DIR/<name>_inf.npz); the states are made by
                                                       conv.py zero first 46 0.05 3,7,13,17 --out=first_inf.npz
                                                       conv.py zero second 46 0.0361 5,7,9,11,13,15,17,19,21 --out=second_inf.npz
                                                       conv.py zero is not used for the third: it stops at the M = 3 zero (notes/MODE_ZEROS.md).
    mode_zeros.py control [--mutate=NAME]             must-fail controls
Float64 only; no 80-bit longdouble."""
import csv
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
ARGV = sys.argv[1:]
kw = dict(v[2:].split("=", 1) for v in ARGV if v.startswith("--"))
pos = [v for v in ARGV if not v.startswith("--")]
mutate = kw.get("mutate")
sys.argv = sys.argv[:1]
import conv  # noqa: E402
import mode_tensor as mt  # noqa: E402

T0 = time.time()
say = lambda *v: print(f"[{time.time() - T0:5.0f} s]", *v, flush=True)


def convert(src, out, J, rho):
    import conv_center as cc
    z = np.load(src); M, J0, A, x = int(z["M"]), int(z["J"]), float(z["a"]), z["x"]
    K = (M + 1) // 2; n = 4 * K * (J0 + 1); assert len(x) == n + 1 and float(z["e"]) == 0
    Y = x[:n].reshape(2, J0 + 1, K, 2); Yc = Y[0, ..., 0] + 1j * Y[0, ..., 1]; s = conv.Conv(M, J, rho); P = np.zeros((J + 1, K), complex)
    for i in range(K): P[:, i] = [complex(c) for c in cc.to_u(list(Yc[:, i]), A, cc.mp.mpf(rho), J)]
    conv.save(out, s, s.pack(P, x[n])); print(f"{src}: M {M}, J {J0} in v -> J {J} in u, rho {rho}, Delta {2 * np.pi / x[n]:.12f}, |R| in u {np.linalg.norm(s.res(s.pack(P, x[n]))):.1e}")


class DBg(mt.Bg):
    """mt.Bg with the harmonic products formed by direct convolution in place of the FFT (the FFT's error is a fraction of the largest entry and swamps the small ones; the third solution needs this)"""

    def __init__(s, path, H=48):
        sv, x = conv.load(path); D, w = sv.unpack(x); s.J, s.M, s.rho, s.e, s.w, s.H = sv.J, sv.M, sv.rho, sv.e, float(w), H; J, e, rho = s.J, s.e, s.rho
        e1 = e / (1 - e); s.n = np.inf if not e else 1 / e; m = np.arange(-H, H + 1); cv = lambda a, b: np.convolve(a, b)[H:3 * H + 1]
        Y = np.zeros((J + 1, 2 * H + 1), complex)
        for mm in range(-sv.L, sv.L + 1):
            if abs(mm) <= H: Y[:, mm + H] = D[:J + 1, mm + sv.L]
        Z, c, E, P = (np.zeros_like(Y) for _ in range(4)); c[0, H] = 1; zero = np.zeros(2 * H + 1, complex)

        def sg(f, g, k0, k1): return sum((cv(f[k], g[k1 - k]) for k in range(k0, k1 + 1)), zero)
        for j in range(J + 1):
            if j: c[j] = rho * sg(c, E, 0, j - 1) / (2 * j)
            cZ = Y[j] * (2 * j + 1 + 1j * m * w) / (1 + e * (2 * j + 1)); Z[j] = cZ - sg(c, Z, 1, j) if j else cZ
            P[j] = (sg(Y, Y, 0, j) + e * rho * sg(Z, Z, 0, j - 1)) / 2
            E[j] = (P[j] + e1 * rho * sum((cv(E[k], P[j - 1 - k] - E[j - 1 - k]) for k in range(j)), zero)) / (1 + e1 * (2 * j + 2))
        s.Yc, s.Zc, s.cc, s.Ec = Y, Z, c, E; s.cE = np.array([sg(c, E, 0, j) for j in range(J + 1)])


def zero_count(vals, tol=1e-9):
    """sign changes of a real sequence, values below tol of the largest ignored"""
    v = vals[np.abs(vals) > tol * np.abs(vals).max()]; return int(np.sum(v[1:] * v[:-1] < 0))


class Modes:
    """eigenvalues and eigenvectors of the test-field operator at one (J, M) of one background"""

    def __init__(s, bg, J, M, parity="odd"):
        s.bg, s.J, s.M = bg, J, M; s.op = mt.Op(bg, 0, J, M, parity); s.ev, s.vec = mt.spectrum(s.op); s.c = mt.centre(s.op, s.vec)

    def pick(s, re_min=-2.5):
        w = s.bg.w; return [i for i in np.argsort(-s.ev.real) if s.ev[i].real > re_min and -1e-4 < s.ev[i].imag < w * (1 + 1e-6)]

    def series(s, i, tau, uu, which="chi"):
        """e^(-lam tau) times the field at (tau, uu): rows of tau; uu a number"""
        op, bg = s.op, s.bg; v = s.vec[:op.N, i] if which == "chi" else s.vec[op.N:, i]; nm = len(op.mu); S = v.reshape(bg.J + 1 if False else s.J + 1, nm)
        E = np.exp(1j * np.outer(tau, op.mu) * bg.w); return (E @ S.T) @ (uu / bg.rho) ** np.arange(s.J + 1)


def echo_counts(m, i, uus, periods=8, per=400, which="chi", thetas=(0.0, 0.7853981634, 1.5707963268, 2.3561944902)):
    """zeros per echo of Re(e^(i th) e^(i b tau) F) for each fraction in uus, over `periods` periods; for a real eigenvalue the phase th is the one that makes the field real"""
    w = m.bg.w; b = m.ev[i].imag; tau = np.arange(periods * per) / per * 2 * np.pi / w; out = []
    for uu in uus:
        F = m.series(i, tau, uu, which) * np.exp(1j * b * tau)
        if abs(b) < 1e-6 or abs(b - w) < 1e-6 * w:
            th = -0.5 * np.angle(np.sum(F * F)); ths = (th,)
        else: ths = thetas
        zs = [zero_count((np.exp(1j * t) * F).real) / periods for t in ths]; out.append((min(zs), max(zs)))
    return out


SOLUTIONS = (("first", 1, 46, 17), ("second", 2, 46, 21), ("third", 3, 60, 31))
FRACTIONS = (0.0, 0.25, 0.5, 0.75)


def spectrum_rows(name, k, J, M, states, tol=1e-3):
    """the eigenvalues with Re > -2.5 and 0 <= Im <= omega that move by less than tol between (J, M), (J - 8, M) and (J, M - 4), with their zero counts"""
    path = os.path.join(states, name + "_inf.npz"); bg = DBg(path); R = conv.Conv(bg.M, bg.J, bg.rho).report(conv.load(path)[1])["radius"]
    ms = [Modes(bg, J, M), Modes(bg, J - 8, M), Modes(bg, J, M - 4)]; rows = []
    for i in ms[0].pick():
        js = [min(m.pick(-3.0), key=lambda j: abs(m.ev[j] - ms[0].ev[i])) for m in ms[1:]]; d = [abs(m.ev[j] - ms[0].ev[i]) for m, j in zip(ms[1:], js)]
        if max(d) > tol: continue
        cnt = lambda m, j, which="chi": [echo_counts(m, j, [f * R for f in FRACTIONS], which=which)]
        zs = [echo_counts(m, j, [f * R for f in FRACTIONS]) for m, j in zip(ms, [i] + js)]; zq = echo_counts(ms[0], i, [f * R for f in FRACTIONS], which="Q")
        fmt = lambda z: "/".join(f"{lo:g}" if lo == hi else f"{lo:g}-{hi:g}" for lo, hi in z)
        rows.append([k, name, f"{ms[0].ev[i].real:.6f}", f"{ms[0].ev[i].imag:.6f}", f"{d[0]:.1e}", f"{d[1]:.1e}", f"{ms[0].c[i]:.2f}", f"{R:.4f}", fmt(zs[0]), fmt(zs[1]), fmt(zs[2]), fmt(zq)])
        say(rows[-1])
    return rows


HEAD = ["k", "solution", "lam_re", "lam_im", "change_J", "change_M", "centre_harmonic", "radius_u", "chi_zeros_r0/25/50/75", "chi_zeros_J-8", "chi_zeros_M-4", "Q_zeros"]


def table():
    rows = []
    for name, k, J, M in SOLUTIONS:
        if os.path.exists(os.path.join(kw["states"], name + "_inf.npz")): rows += spectrum_rows(name, k, J, M, kw["states"])
        else: say(f"{name}: no state, skipped")
    with open(kw["csv"], "w", newline="") as h: wr = csv.writer(h, lineterminator="\n"); wr.writerow(HEAD); wr.writerows(rows)


if __name__ == "__main__":
    if pos[0] == "convert": convert(pos[1], pos[2], int(pos[3]), float(pos[4]))
    elif pos[0] == "table":
        table()
