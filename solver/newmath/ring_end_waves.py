#!/usr/bin/env python3
"""ring_end_waves.py: where does growth of a wave with l lobes end, from the two closed rays alone? (#1335; notes/RING_END.md section 6)

A wave with l lobes across circles at the ring of solution 1.  Its eigenvalue over a half echo is
    lambda = exp(n T/2) exp(-i L S) exp(-i (m + 1/2) theta),     L = l + (n - 1)/2,
S the angle turned per half echo (radians; the action of a null ray, which is minus the angle turned), theta = arccos(tr/2) the angle of the
linearized return map, T the half echo in tau, m = 0 the leading wave.  Below the merger the two rings are real, and above it they are a
complex pair.  Both S and tr are series in sigma = +-sqrt(D_end - D), the unstable ring at +sigma and the stable one at -sigma, so
    g = (S_u - S_s)/2 = sigma^3 P(u),     (tr_s + tr_u)/2 - 2 = u E1(u),     (tr_u - tr_s)/(2 sigma) = Q(u),     u = D_end - D,
and above the merger sigma = i sqrt(D - D_end).  Everything is fitted to rings below the merger.  No wave enters.

    ring_end_waves.py planted [--mutate=halve|nozp|flip]   exact resonances of a quantum cubic (plus quartic) oscillator against the same formula
    ring_end_waves.py predict RINGS.csv --rates=CSV ...    the ends and the rates of the formula from a table of rings

Float64.  The planted check solves a complex-scaled oscillator in a harmonic basis (numpy, complex128).
"""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "proof"))
KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUT = KW.get("mutate")
FAILS = []


def check(name, ok, detail=""):
    print(f"{'PASS' if ok else 'FAIL'}  {name}  {detail}", flush=True)
    if not ok:
        FAILS.append(name)


def finish():
    print("exit", 1 if FAILS else 0, "failed:", FAILS if FAILS else "none")
    sys.exit(1 if FAILS else 0)


def pfit(x, y, deg):
    import la
    x = np.asarray(x, float)
    return la.polyfit(x, np.asarray(y, float), deg)


# ------------------------------------------------------------------------------------------------------------------------ the model
class Model:
    """series in u = D_end - D of the pair, fitted below the merger.  deg = (dP, dE, dQ): degrees of P, E1 and Q in u"""

    def __init__(self, D, Ss, Su, ts, tu, Dend, deg=(1, 1, 1)):
        D, Ss, Su, ts, tu = (np.asarray(v, float) for v in (D, Ss, Su, ts, tu))
        u = Dend - D
        assert (u > 0).all(), "rings must lie below the merger"
        s = np.sqrt(u)
        self.Dend, self.deg = Dend, deg
        self.P = pfit(u, (Su - Ss) / 2 / s ** 3, deg[0])
        self.E1 = pfit(u, ((ts + tu) / 2 - 2) / u, deg[1])
        self.Q = pfit(u, (tu - ts) / 2 / s, deg[2])

    def log_extra(self, eps, L, m=0, mut=None):
        """ln |lambda| per half echo minus n T/2, at D = D_end + eps, eps > 0: -L Im-part of g plus the zero-point part"""
        sc = 1j * np.sqrt(eps)
        P, E1, Q = np.polyval(self.P, -eps), np.polyval(self.E1, -eps), np.polyval(self.Q, -eps)
        gc = sc ** 3 * P
        trc = 2 - eps * E1 + sc * Q
        th = np.arccos(trc / 2 + 0j)
        if th.real < 0:
            th = -th
        Sfac = 0.5 if mut == "halve" else 1.0
        zp = 0.0 if mut == "nozp" else 1.0
        if mut == "flip":
            zp = -1.0
        return float(np.real(-1j * (Sfac * L * gc + zp * (m + 0.5) * th)))


# ------------------------------------------------------------------------------------------------------- planted quantum oscillator
def planted_potential(a, b, c4, eps):
    """V(q) = -a eps q - b q^3/3 + c4 q^4/4, H = p^2/2 + V, flow time 1 per half echo"""
    return lambda q: -a * eps * q - b * q ** 3 / 3 + c4 * q ** 4 / 4


def planted_rings(a, b, c4, eps):
    """equilibria of V at eps < 0: the two real roots of -a eps - b q^2 + c4 q^3 nearest zero, stable (V'' > 0) first"""
    r = np.roots([c4, -b, 0.0, -a * eps])
    r = r[np.abs(r.imag) < 1e-12].real
    r = r[np.argsort(np.abs(r))[:2]]
    V = planted_potential(a, b, c4, eps)
    d2 = lambda q: -2 * b * q + 3 * c4 * q ** 2
    st = [q for q in r if d2(q) > 0][0]
    un = [q for q in r if d2(q) < 0][0]
    return st, un, V, d2


def planted_table(a, b, c4, Dend, Ds):
    rows = []
    for D in Ds:
        st, un, V, d2 = planted_rings(a, b, c4, D - Dend)
        rows.append((D, V(st), V(un), 2 * np.cos(np.sqrt(d2(st))), 2 * np.cosh(np.sqrt(-d2(un)))))
    return np.array(rows).T


def resonance(a, b, c4, eps, L, guess, N=240, Om=None, theta=0.3):
    """the complex-scaled eigenvalue of H = p^2/2 + V(q), hbar = 1/L, nearest guess (basis: harmonic oscillator of frequency Om)"""
    hb = 1.0 / L
    Om = Om or 30.0
    ad = np.diag(np.sqrt(np.arange(1, N)), -1)
    A = ad.T
    X = np.sqrt(hb / (2 * Om)) * (A + ad)
    Pm = 1j * np.sqrt(hb * Om / 2) * (ad - A)
    ph = np.exp(1j * theta)
    Xs = ph * X
    X3 = Xs @ Xs @ Xs
    H = np.exp(-2j * theta) * (Pm @ Pm) / 2 - a * eps * Xs - b * X3 / 3 + c4 * (X3 @ Xs) / 4
    w = np.linalg.eigvals(H[: N - 20, : N - 20])
    return w[np.argmin(np.abs(w - guess))]


def cmd_planted():
    a, b, c4, Dend = 8.16, 16.2, 12.0, 3.4625
    Ds = np.linspace(3.38, 3.455, 9)
    D, Ss, Su, ts, tu = planted_table(a, b, c4, Dend, Ds)
    mut = MUT
    mod = Model(D, Ss, Su, ts, tu, Dend, deg=(1, 1, 1))
    worst, rows = 0.0, []
    for eps in (0.01, 0.02, 0.04, 0.06):
        for L in (8, 16, 32, 64, 128):
            V = planted_potential(a, b, c4, eps)
            f = mod.log_extra(eps, L, 0, mut)
            # leading guess: V at the complex fixed point and the zero-point energy
            r = np.roots([c4, -b, 0.0, -a * eps])
            qc = [q for q in r if q.imag > 1e-12][0]
            g0 = V(qc) + 0.5 * np.sqrt(-2 * b * qc + 3 * c4 * qc ** 2 + 0j) / L
            ex = [resonance(a, b, c4, eps, L, g0, N=n, theta=th) for n, th in ((240, 0.45), (320, 0.4))]
            err_ex = abs(ex[0] - ex[1])
            lam = L * ex[1].imag
            rows.append((eps, L, f, lam, err_ex * L))
            if abs(lam) > 0.05:
                worst = max(worst, abs(f - lam) / abs(lam))
    print("eps   L     formula   exact     |exact(N,theta) spread|*L")
    for r in rows:
        print("%.3f %4d  %9.4f %9.4f  %.1e" % r)
    big = max(r[4] for r in rows)
    check("exact resonances agree between basis sizes and scaling angles", big < 1e-3, f"largest L spread {big:.1e} (bar 1e-3)")
    check("formula within 25 % of the exact ln|lambda| where it exceeds 0.05", worst < 0.25, f"worst {worst:.3f}")
    finish()


cmds = {"planted": cmd_planted}

if __name__ == "__main__":
    if not ARGS or ARGS[0] not in cmds:
        print(__doc__)
        sys.exit(2)
    cmds[ARGS[0]]()
