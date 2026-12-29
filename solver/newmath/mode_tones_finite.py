#!/usr/bin/env python3
"""mode_tones_finite.py: the tones of the echo-averaged background at finite D (#1326; notes/MODE_TONES_FINITE_D.md).

The averaged equation is that of a scalar test field on the background (l = 0 of mode_tensor.py), with the echo mean c0 of c, at e = 1/(D - 2):
    (lam' + 2 theta) chi = c0 Q,   (lam' + 1 + 2 theta) Q = (1 + e (2 theta + 1)) 2 c0 chi_u,        L = 2 + lam' - i omega,
on the powers of v = u/(u + a), theta = u d/du. At e = 0 it is the equation of mode_tones.py. The harmonics 2d of c couple the families of the tone.

    mode_tones_finite.py tones STATE... [--J=60 --K=6 --D=D --tol=3e-3]      per state: averaged tones, second-order tone of the first pair, harmonic stack
    mode_tones_finite.py check [--states=DIR --J=60]                            checks and controls; exit 1 when one fails
    mode_tones_finite.py forecast --states=DIR --out=FILE [--solutions=2,3,4,5] [--J=100 --K=6]
                                                                                 mode_tones_finite_forecast.csv: one row per state of chain_finite_rates.csv (written before the scoring)
    mode_tones_finite.py score --forecast=FILE --out=FILE                       mode_tones_finite_table.csv: forecast against the solved rows of chain_finite_rates.csv / chain_finite_pairs.csv
    mode_tones_finite.py ablate STATE... [--J= --M=]                            the full operator of mode_finite.py with its feedback terms switched on one at a time

Controls (--mutate=): c1 (c0 = 1), half (c0/2), sign (second-order term of the wrong sign, mode_tones.py's), ecoef (drops the e terms of the operator), shift (L = lam' + 1 - i omega).
Numerical evidence. Float64 (eigenvalues of dense matrices); mode_tones.py needs python-flint. States are `M J a` / omega / digits text files of mode_finite.py."""
import csv
import math
import os
import sys
import time

import numpy as np
import scipy.linalg as sl

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "solver", "inner_conv"))
sys.path.insert(0, HERE)
import mode_finite as MF  # noqa: E402
import mode_tones as MT  # noqa: E402

KW, ARGS, MUT = MT.KW, MT.ARGS, MT.MUT
T0 = time.time()


def say(t):
    print(f"[{time.time() - T0:5.0f} s] {t}", flush=True)


def fold(x, w):
    return MT.fold(x, w)


class Bg:
    """the background of one state as float64 series: c harmonics, the scale s of the powers, e"""

    def __init__(self, path, J, D=None):
        st = MF.State(path, D=D)
        self.st, self.J, self.a, self.w, self.L = st, J, st.a, st.w, st.L
        self.e = 0.0 if MUT == "e0" else st.e
        self.s = round(0.85 * min(MF.rho_of(st, J), 1.0), 4)
        self.c = st.series(J)["c"]
        n = self.J + 1
        k = np.arange(n)
        self.DL = np.diag(k * 1.0) - np.diag((k[1:] - 1) * self.s, -1)
        self.DV = np.diag(-2.0 * k) + np.diag(k[1:] / self.s, 1) + np.diag((k[1:] - 1) * self.s, -1)

    def harmonic(self, h):
        """the series of the harmonic h of c, as a lower triangular Toeplitz matrix on the scaled powers"""
        n = self.J + 1
        f = self.c[:, self.L + h]
        if MUT == "c1" and h == 0:
            f = np.zeros(n, complex)
            f[0] = 1
        if MUT == "half" and h == 0:
            f = f / 2
        return sum(np.diag(np.full(n - d, f[d] * self.s ** d), -d) for d in range(n) if f[d] != 0) if np.any(f) else np.zeros((n, n), complex)

    def coupling(self, h):
        """[[0, C_h], [R 2 C_h DV / a, 0]], R = 1 + e (2 theta + 1)"""
        n = self.J + 1
        C = self.harmonic(h)
        R = np.eye(n) if MUT == "ecoef" else (1 + self.e) * np.eye(n) + 2 * self.e * self.DL
        Z = np.zeros((n, n), complex)
        return np.block([[Z, C], [2 * R @ C @ (self.DV / self.a), Z]])

    def diag(self):
        n = self.J + 1
        Z = np.zeros((n, n))
        return np.block([[-2 * self.DL, Z], [Z, -2 * self.DL - np.eye(n)]])

    def H0(self):
        return self.diag() + self.coupling(0)


def avg_tones(bg, tol=3e-3, step=8):
    """eigenvalues lam' of the averaged equation that agree between J and J - step, Im >= 0 and Re > -1.5"""
    ev = sl.eigvals(bg.H0())
    sub = Bg.__new__(Bg)
    sub.__dict__.update(bg.__dict__)
    sub.J = bg.J - step
    sub.DL, sub.DV = bg.DL[:sub.J + 1, :sub.J + 1], bg.DV[:sub.J + 1, :sub.J + 1]
    sub.DL = np.diag(np.arange(sub.J + 1) * 1.0) - np.diag((np.arange(1, sub.J + 1) - 1) * bg.s, -1)
    sub.DV = np.diag(-2.0 * np.arange(sub.J + 1)) + np.diag(np.arange(1, sub.J + 1) / bg.s, 1) + np.diag((np.arange(1, sub.J + 1) - 1) * bg.s, -1)
    ev2 = sl.eigvals(sub.H0())
    good = [z for z in ev if np.isfinite(z) and z.imag >= -1e-9 and z.real > -1.5 and np.abs(ev2 - z).min() < tol]
    return sorted(good, key=lambda z: z.imag)


def to_L(s, w):
    """the rate L = 2 + lam' - i omega, with Im L folded as the solved lists do"""
    L = 2 + s - 1j * w
    return complex(L.real, L.imag)


def first_pair_avg(tones, w):
    """the tone of the first pair: the lowest growth above the front tone (lam' = 0 is the front's twin, L = 2 - i omega)"""
    above = [z for z in tones if z.real > 1e-3 and z.imag > 0.5 * w]
    if not above:
        return None
    return min(above, key=lambda z: z.real)


def stack(bg, K, dmax=3):
    """eigenvalues L of the harmonic stack of the families mu = -(2K - 1) .. 2K - 1 (every coupling of c up to the harmonic 2 dmax): the test field on the background at all orders in the echoing part"""
    mus = list(range(-(2 * K - 1), 2 * K, 2))
    n = 2 * (bg.J + 1)
    Hc = {h: bg.coupling(h) for h in range(-2 * dmax, 2 * dmax + 1, 2)}
    D0 = bg.diag()
    H = np.zeros((len(mus) * n, len(mus) * n), complex)
    for i, m in enumerate(mus):
        for j, nu in enumerate(mus):
            h = m - nu
            if abs(h) <= 2 * dmax:
                H[i * n:(i + 1) * n, j * n:(j + 1) * n] = Hc[h] + ((D0 - 1j * m * bg.w * np.eye(n)) if i == j else 0)
    ev = sl.eigvals(H)
    return 2 + ev[np.isfinite(ev)]


def window(L, w, lo=1.0, hi=4.0):
    """the eigenvalues of the central families: |Im L| <= omega, with L and conj(L) kept"""
    return L[(L.real > lo) & (L.real < hi) & (np.abs(L.imag) <= w * 1.0001)]


def pair_of(L, w, front_below=None):
    """(mean, sq, kind, L1, L2) of the lowest tone above the front among eigenvalues L (the stack's, central window): a complex pair, or the two lowest real ones"""
    W = window(L, w)
    cx = sorted({(round(z.real, 7), round(abs(z.imag), 7)) for z in W if abs(z.imag) > 1e-5 and abs(z.imag) < w * 0.9999})
    re = sorted({round(z.real, 7) for z in W if abs(z.imag) <= 1e-5})
    return cx, re


def pt2(bg, s0, d=3):
    """second-order lam' of the tone near s0 (mode_tones.corrected_tone), the harmonics +-2d of c as the coupling"""
    n2 = 2 * (bg.J + 1)
    H = MT.acb_mat(n2, n2)
    A = bg.H0()
    for i in range(n2):
        for j in range(n2):
            if A[i, j] != 0:
                H[i, j] = MT.acb(float(A[i, j].real), float(A[i, j].imag))
    V = {}
    for dd in list(range(-d, 0)) + list(range(1, d + 1)):
        B = bg.coupling(2 * dd)
        m = MT.acb_mat(n2, n2)
        for i in range(n2):
            for j in range(n2):
                if B[i, j] != 0:
                    m[i, j] = MT.acb(float(B[i, j].real), float(B[i, j].imag))
        V[dd] = m
    z, dl = MT.corrected_tone(H, V, bg.w, MT.acb(s0.real, s0.imag), n2)
    return MT.cx(z + dl)


def tones_cmd():
    J, K = int(KW.get("J", 60)), int(KW.get("K", 6))
    for path in ARGS[1:]:
        bg = Bg(path, J, KW.get("D"))
        t = avg_tones(bg, float(KW.get("tol", 3e-3)))
        say(f"{os.path.basename(path)} D {bg.st.D} e {bg.e:.5g} omega {bg.w:.9f} J {J} s {bg.s}")
        for z in t:
            say(f"  lam' {z.real:10.6f} {z.imag:10.6f}   L {2 + z.real:9.6f} {z.imag - bg.w:+10.6f}")
        s1 = first_pair_avg(t, bg.w)
        if s1 is not None:
            c = pt2(bg, s1)
            say(f"  first pair: averaged L {2 + s1.real:.6f} {s1.imag - bg.w:+.6f}   second order L {2 + c.real:.6f} {c.imag - bg.w:+.6f}")
        L = stack(bg, K)
        cx, re = pair_of(L, bg.w)
        say(f"  stack K {K}: complex L (Re, |Im|) {cx[:4]}   real {re[:6]}")


def main():
    cmd = ARGS[0] if ARGS else ""
    if cmd == "tones":
        tones_cmd()
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
