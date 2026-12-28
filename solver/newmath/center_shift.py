#!/usr/bin/env python3
"""center_shift.py: is the miss of the period law and of the growing-rate chain a phase that one region adds? (#1326; notes/CENTER_SHIFT.md)

  plant  [--csv=FILE] [--mutate=core|norm|levels]     item 1: levels, defects and the phase between them for a solvable radial problem
  (more commands are added below their sections)

The planted problem (atomic units, angular parameter lam = 0.4 so that no logarithm enters): -u''/2 + [lam(lam+1)/(2 r^2) + V(r)] u = E u, with
V = -V0 for r < a (a flat core) and -1/r beyond.  Outside the core u = alpha f + beta g, with f = r^(lam+1)(1+...) and g = r^(-lam)(1+...) the two
Frobenius solutions of the Coulomb equation, analytic in E.  The decaying wave W_{nu,lam+1/2}(2r/nu), nu = (-2E)^(-1/2), is c_f f + c_g g, and
c_g/c_f = -G(nu) sin(pi(nu - lam))/sin(pi(nu + lam)) with G smooth.  A level needs beta/alpha = c_g/c_f.  With rho = -(beta/alpha)/G this is
tan(pi nu) = (1 + rho)/(1 - rho) tan(pi lam): the core alone, at ANY E, gives Lambda(E) = arctan(...)/pi, and the defect is mu(E) = -Lambda(E) mod 1;
a level is where nu(E) = n - mu(E).  The levels come from a finite-difference solve of the whole equation, which shares no code with this.
Needs numpy, scipy, mpmath.  Exit 1 when a bar is missed; --mutate makes the check fail (core: the core phase is made with V0 times 1.1;
norm: G with the wrong power; levels: the finite-difference levels with a wrong V0)."""
import csv
import math
import os
import sys

import numpy as np
from mpmath import mp
from scipy.integrate import solve_ivp
from scipy.linalg import eigh_tridiagonal

HERE = os.path.dirname(os.path.abspath(__file__))
KW = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate", "")
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]


def say(ok, text):
    print(("ok   " if ok else "FAIL ") + text, flush=True)
    return not ok


# ---------------------------------------------------------------- item 1: the planted problem
LAM, A_CORE, V0 = 0.375, 1.0, 2.0
RM = 3.0


def coulomb_pair(nu, r):
    """f, g and their r-derivatives at r for E = -1/(2 nu^2), by the Frobenius functions in terms of 1F1 (mpmath, 30 digits)"""
    mp.dps = 30
    nu, r = mp.mpf(nu), mp.mpf(r)
    z = 2 * r / nu
    F1 = lambda a, b: (mp.hyp1f1(a, b, z), a / b * mp.hyp1f1(a + 1, b + 1, z))
    out = []
    for p, a, b in ((LAM + 1, LAM + 1 - nu, 2 * LAM + 2), (-LAM, -LAM - nu, -2 * LAM)):
        h, dh = F1(a, b)
        e = mp.e ** (-r / nu)
        v = r**p * e * h
        dv = e * (p * r ** (p - 1) * h - r**p * h / nu + r**p * dh * 2 / nu)
        out.append((v, dv))
    return out


def G_of(nu):
    mp.dps = 30
    nu = mp.mpf(nu)
    pw = 2 * LAM + 1 if MUT != "norm" else 2 * LAM
    return mp.gamma(2 * LAM + 1) / mp.gamma(-2 * LAM - 1) * (nu / 2) ** pw * mp.gamma(nu - LAM) / mp.gamma(1 + LAM + nu)


def core_state(E, v0, rm=RM):
    """(u, u') at rm from the core alone, by integrating u'' = [lam(lam+1)/r^2 + 2V - 2E] u from r0 outward with the series start"""
    V = lambda r: -v0 if r < A_CORE else -1.0 / r
    r0 = 1e-7
    f = lambda r, y: [y[1], (LAM * (LAM + 1) / r**2 + 2 * V(r) - 2 * E) * y[0]]
    y = [r0 ** (LAM + 1), (LAM + 1) * r0**LAM]
    s1 = solve_ivp(f, [r0, A_CORE], y, method="DOP853", rtol=1e-13, atol=1e-30)
    s2 = solve_ivp(f, [A_CORE, rm], s1.y[:, -1], method="DOP853", rtol=1e-13, atol=1e-30)
    return s2.y[0, -1], s2.y[1, -1]


def defect(E, v0=None):
    """mu(E) in [0, 1) and Lambda from the core alone"""
    v0 = (V0 * 1.1 if MUT == "core" else V0) if v0 is None else v0
    nu = 1 / math.sqrt(-2 * E)
    u, du = core_state(E, v0)
    (f, df), (g, dg) = coulomb_pair(nu, RM)
    det = f * dg - g * df
    al, be = (u * dg - g * du) / det, (f * du - u * df) / det
    rho = -(be / al) / G_of(nu)
    lam_ = float(mp.atan((1 + rho) / (1 - rho) * mp.tan(mp.pi * LAM)) / mp.pi)
    return (-lam_) % 1.0, lam_


def whittaker_ratio_check(nu):
    """c_g/c_f from the Gamma functions against -G sin/sin: the identity behind rho"""
    mp.dps = 30
    nu = mp.mpf(nu)
    cf = mp.rgamma(-LAM - nu) * mp.gamma(-2 * LAM - 1) * (nu / 2) ** (-LAM - 1)
    cg = mp.rgamma(LAM + 1 - nu) * mp.gamma(2 * LAM + 1) * (nu / 2) ** LAM
    return float(abs((cg / cf) / (-G_of(nu) * mp.sin(mp.pi * (nu - LAM)) / mp.sin(mp.pi * (nu + LAM))) - 1))


def fd_levels(v0, nmax, h, R=200.0):
    """the lowest bound levels of the whole equation by finite differences on a uniform grid with a node at r = a (the error is first order in h, because u ~ r^(lam+1), then second; levels_extrap removes both)"""
    N = int(round(R / h))
    r = h * np.arange(1, N + 1)
    V = np.where(r < A_CORE - 1e-12, -v0, -1 / r) + LAM * (LAM + 1) / (2 * r**2)
    d = 1 / h**2 + V
    e = -0.5 / h**2 * np.ones(N - 1)
    w = eigh_tridiagonal(d, e, select="i", select_range=(0, nmax - 1), eigvals_only=True)
    return w


def levels_extrap(v0, nmax):
    w1, w2, w3 = (fd_levels(v0, nmax, h) for h in (0.002, 0.001, 0.0005))
    r1, r2 = 2 * w2 - w1, 2 * w3 - w2
    return (4 * r2 - r1) / 3


def plant_cmd():
    bad = 0
    rows = []
    # 1. the identity behind rho and the core integrator against its exact Bessel form
    bad += say(max(whittaker_ratio_check(x) for x in (2.37, 3.81, 5.62)) < 1e-20, "c_g/c_f = -G sin/sin to 1e-20 at nu = 2.37, 3.81, 5.62")
    from scipy.special import jv, jvp

    E = -0.3
    K = math.sqrt(2 * (E + V0))
    ex = A_CORE**0.5 * jv(LAM + 0.5, K * A_CORE)
    u, du = core_state(E, V0, rm=A_CORE + 1e-9)
    dex = 0.5 * A_CORE**-0.5 * jv(LAM + 0.5, K * A_CORE) + A_CORE**0.5 * K * jvp(LAM + 0.5, K * A_CORE)
    bad += say(abs((du / u) / (dex / ex) - 1) < 1e-6, f"core integrator against sqrt(r) J_(lam+1/2)(K r): log-derivative at a within {abs((du / u) / (dex / ex) - 1):.1e} (bar 1e-6)")
    # 2. levels from the whole equation, and their defects
    n_lev = 6
    Eg = levels_extrap(V0 if MUT != "levels" else 1.1 * V0, n_lev)
    bound = [e for e in Eg if e < 0]
    nus = [1 / math.sqrt(-2 * e) for e in bound]
    # the level number: nu = n - mu, n = ceil(nu) is the largest integer below nothing, so take the n with 0 <= mu < 1; the nodeless level is n = 1
    mu_lev = [(-x) % 1.0 for x in nus]
    # 3. the core's own defect at each level energy and between them
    mu_core = [defect(e)[0] for e in bound]
    dev = [abs(((a - b + 0.5) % 1.0) - 0.5) for a, b in zip(mu_core, mu_lev)]
    for i, (e, nu, a, b) in enumerate(zip(bound, nus, mu_lev, mu_core)):
        rows.append(["level", i + 1, f"{e:.9f}", f"{nu:.7f}", f"{a:.7f}", f"{b:.7f}", f"{dev[i]:.1e}"])
    print("level  E            nu          mu from the level   mu from the core alone   difference")
    for r in rows:
        print("  ".join(str(x) for x in r[1:]))
    bar_lev = 1e-5
    bad += say(max(dev) < bar_lev, f"defect from the core alone = defect from the level, levels 1 to {len(bound)}: worst {max(dev):.1e} (bar {bar_lev:g})")
    # 4. between the levels: a Ritz fit through the levels' defects alone predicts the core's mu at the midpoints
    nu_pts = np.array(nus)
    unwrap = np.unwrap(2 * np.pi * np.array(mu_lev)) / (2 * np.pi)
    # Ritz in nu: mu(E) = c0 + c1/ (nu-term) -> a quadratic in E through levels 3..7 (Ritz expansion in the energy)
    sel = list(range(2, len(bound)))
    P = np.polyfit([bound[i] for i in sel], [unwrap[i] for i in sel], 2)
    mids = [(bound[i] + bound[i + 1]) / 2 for i in range(1, len(bound) - 1)]
    off = []
    for e in mids:
        m = defect(e)[0]
        pred = np.polyval(P, e) % 1.0
        d = abs(((m - pred + 0.5) % 1.0) - 0.5)
        off.append(d)
        rows.append(["between", "", f"{e:.9f}", f"{1 / math.sqrt(-2 * e):.7f}", f"{pred:.7f}", f"{m:.7f}", f"{d:.1e}"])
    bad += say(max(off) < 2e-5, f"between the levels the core's defect is on the Ritz curve through the levels: worst {max(off):.1e} (bar 2e-5), {len(off)} midpoints")
    # 5. the defect is a smooth function of E but the wave at those E is not a level: show the core's defect is not constant
    span = max(unwrap[2:]) - min(unwrap[2:])
    const = max(abs(((defect(e)[0] - np.mean(unwrap[2:]) + 0.5) % 1.0) - 0.5) for e in mids)
    bad += say(const > 20 * max(off), f"control: a constant defect (the mean of levels 3 to {len(bound)}) misses the core's value at the midpoints by {const:.1e}, over 20 times the Ritz curve's {max(off):.1e}")
    if "csv" in KW:
        with open(KW["csv"], "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["kind", "n", "E", "nu", "mu_level_or_ritz", "mu_core", "difference"])
            w.writerows(rows)
    print("PASS" if not bad else f"{bad} FAILED")
    return bad


if __name__ == "__main__":
    cmd = ARGS[0] if ARGS else "plant"
    sys.exit(int(bool({"plant": plant_cmd}[cmd]())))
