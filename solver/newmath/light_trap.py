#!/usr/bin/env python3
"""light_trap.py: how the echo of solution 1 opens and closes the place where light can be held, D = 3.4 to 3.8 (notes/LIGHT_TRAP.md, #1335).

Run from the repository root.

    light_trap.py trap --bg=DIR [--mutate=c|floor]
                                  light_trap.csv and light_trap_open.csv: with the metric held still at each moment, where light can circle (the
                                  least value of V = alpha^2/x^2 - a^2), where it slips off (the next greatest value), and the largest 2m/r

"Held still" is the metric frozen at one tau.  A ray's energy per unit angular momentum is H = y + (c/x) sqrt(y^2 + a^2), y = x p_x/L, c = alpha/a.
Its least value over y is sqrt(V), so frozen rays with sqrt(V_held) <= H < sqrt(V_wall) stay inside the wall.  A half echo T = pi/omega is one
period of the metric; moments are given as tau/T.

`trap` first runs the same code on a planted metric that obeys the same field equation, x c_x = (n - 1) c (a^2 - 1), and whose answers come from its
formula.  It exits 1 and writes nothing when the planted answers are missed.  --mutate=c takes V without the factor a^2 on c, and --mutate=floor
searches for the held place only above x = 0.06; both must exit 1.

DIR holds the samples of light_movie.py (its docstring)."""
import math
import os
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import light_movie as M  # noqa: E402

lr = M.lr
TRAP_CSV = os.path.join(HERE, "light_trap.csv")
OPEN_CSV = os.path.join(HERE, "light_trap_open.csv")
XMIN, XMAX = 0.01, 0.7
NX, NMOMENT = (1500, 6000), (96, 384)                      # two x grids and two numbers of moments; the first of each is the table's


# ---------------------------------------------------------------------------------------------- one moment
def potential(bg, tau, x, mutate=""):
    """V and dV/dx"""
    a, ax, _, al, alx, _ = bg.eval(tau, x)
    if mutate == "c":
        al, alx = al / a, (alx - al * ax / a) / a
    return (al / x) ** 2 - a ** 2, 2 * al * alx / x ** 2 - 2 * al ** 2 / x ** 3 - 2 * a * ax


def bisect(f, lo, hi, iters=50):
    """roots of f between lo and hi, arrays, where f(lo) and f(hi) differ in sign"""
    lo, hi = np.array(lo, float), np.array(hi, float); low = f(lo) < 0
    for _ in range(iters):
        mid = (lo + hi) / 2; same = (f(mid) < 0) == low
        lo, hi = np.where(same, mid, lo), np.where(same, hi, mid)
    return (lo + hi) / 2


def trap(bg, tau, nx=NX[0], mutate=""):
    """(x held, x wall, x inner, V held, V wall), or None where V has no least value.  x inner is where V regains its value at the wall."""
    x = np.geomspace(0.06 if mutate == "floor" else XMIN, XMAX, nx); dv = potential(bg, tau, x, mutate)[1]
    rise = np.flatnonzero((dv[:-1] < 0) & (dv[1:] >= 0))
    if not rise.size:
        return None
    i = rise[0]; fall = np.flatnonzero((dv[:-1] > 0) & (dv[1:] <= 0)); fall = fall[fall > i]
    if not fall.size:
        return None
    f = lambda v: potential(bg, tau, v, mutate)[1]
    held, wall = bisect(f, x[[i, fall[0]]], x[[i + 1, fall[0] + 1]])
    vh, vw = potential(bg, tau, np.array([held, wall]), mutate)[0]
    inner = bisect(lambda v: potential(bg, tau, v, mutate)[0] - vw, [XMIN / 2], [held])[0]
    return float(held), float(wall), float(inner), float(vh), float(vw)


def gravity(bg, tau):
    """the largest 2m/r = 1 - 1/a^2 and the x where it sits"""
    x = np.linspace(0.005, 1, 4000); a = bg.eval(tau, x)[0]; i = int(np.argmax(a)); return float(1 - 1 / a[i] ** 2), float(x[i])


def switches(bg, T, moments, nx=NX[0], mutate=""):
    """the moments tau/T at which the trap closes and opens, found between the moments of a grid and then halved down, and the share of T open"""
    s = np.arange(moments + 1) / moments; op = [trap(bg, v * T, nx, mutate) is not None for v in s]; out = []
    for i in range(moments):
        if op[i] != op[i + 1]:
            lo, hi = s[i], s[i + 1]
            for _ in range(30):
                mid = (lo + hi) / 2
                if (trap(bg, mid * T, nx, mutate) is not None) == op[i]:
                    lo = mid
                else:
                    hi = mid
            out.append(("closes" if op[i] else "opens", (lo + hi) / 2))
    edges = [0.0, *(v for _, v in out), 1.0]; state = op[0]; share = 0.0
    for lo, hi in zip(edges, edges[1:]):
        share += (hi - lo) * state; state = not state
    return out, share


# ---------------------------------------------------------------------------------------------- planted metrics
PN, PX0 = 1.5, 0.01                                        # n = D - 2 and the x^2 at which the planted 2m/r peaks
PT = 1.7


def planted_a2(s, x2, mean, swing):
    return 1 + (mean + swing * math.cos(2 * math.pi * s)) * (x2 / PX0) * np.exp(1 - x2 / PX0)


def planted_c(s, x2, mean, swing):
    """from x c_x = (n - 1) c (a^2 - 1) and c = 1 at x = 1"""
    amp = mean + swing * math.cos(2 * math.pi * s)
    return np.exp((PN - 1) / 2 * amp * math.e * (np.exp(-1 / PX0) - np.exp(-x2 / PX0)))


def planted(mean, swing, Nq=192, N=64):                 # 128 nodes miss a by 8e-6, 192 by 7e-8
    """the planted metric sampled like a state and read by the same class"""
    x2 = (1 - np.cos(np.pi * np.arange(Nq + 1) / Nq)) / 2; F = np.zeros((5, Nq + 1, N))
    for j in range(N):
        s = 2 * j / N                                      # N samples of two periods of the metric
        F[2, :, j] = np.sqrt(planted_a2(s, x2, mean, swing)); F[3, :, j] = planted_c(s, x2, mean, swing)
    with tempfile.TemporaryDirectory() as tmp:
        p = os.path.join(tmp, "planted.npz"); np.savez(p, F=F, om=math.pi / PT, n=PN)
        return lr.State(p)


def planted_exact(s, mean, swing):
    """held, wall and inner x of the planted metric from its formula, or None"""
    from scipy.optimize import brentq

    def V(x):
        return planted_a2(s, x * x, mean, swing) * ((planted_c(s, x * x, mean, swing) / x) ** 2 - 1)

    def dV(x, h=1e-30):
        return float(np.imag(V(x + 1j * h)) / h)           # complex step: exact to rounding
    x = np.geomspace(XMIN, XMAX, 40001); d = np.imag(V(x + 1e-30j)); rise = np.flatnonzero((d[:-1] < 0) & (d[1:] >= 0))
    if not rise.size:
        return None
    fall = np.flatnonzero((d[:-1] > 0) & (d[1:] <= 0)); i, j = rise[0], fall[fall > rise[0]][0]
    held, wall = (brentq(dV, x[k], x[k + 1], xtol=1e-14) for k in (i, j))
    return held, wall, brentq(lambda v: V(v) - V(wall), XMIN / 2, held, xtol=1e-14)


PLANTED = (2.6, 1.2)                                       # mean and swing of the planted a^2 - 1: opens and closes once in each period


def planted_trap(mutate):
    bg = planted(*PLANTED); worst = 0.0; agree = True
    for s in np.arange(48) / 48:
        got, want = trap(bg, s * PT, NX[0], mutate), planted_exact(s, *PLANTED)
        if (got is None) != (want is None):
            agree = False
        elif got is not None:
            worst = max(worst, max(abs(g - w) for g, w in zip(got[:3], want)))
    lo, hi = 0.0, 0.5
    for _ in range(30):
        mid = (lo + hi) / 2; lo, hi = (mid, hi) if planted_exact(mid, *PLANTED) else (lo, mid)
    sw, share = switches(bg, PT, NMOMENT[0], NX[0], mutate)
    miss = abs(share - 2 * lo)
    ok = agree and worst < 1e-6 and miss < 1e-5 and [w for w, _ in sw] == ["closes", "opens"]
    print(f"{'PASS' if ok else 'FAIL'} planted: open and closed at the same {'48 moments' if agree else 'moments: NO'}; held, wall and inner x within "
          f"{worst:.1e} of the formula (bar 1e-6); open share {share:.6f} against {2 * lo:.6f} (bar 1e-5)", flush=True)
    return ok


# ---------------------------------------------------------------------------------------------- the table
def cmd_trap(bgdir, mutate):
    if not planted_trap(mutate) or mutate:
        return 1
    rows, summary = [], []
    for D in M.BGS:
        bg = lr.State(M.bg_path(bgdir, D)); T = bg.Delta / 2
        fine = 0.0; got = {}
        for i in range(NMOMENT[0]):
            s = i / NMOMENT[0]; t = trap(bg, s * T); g, gx = gravity(bg, s * T); got[i] = t
            rows.append([f"{D:g}", f"{s:.6f}", *(["", "", "", ""] if t is None else [f"{t[0]:.6f}", f"{t[1]:.6f}", f"{t[2]:.6f}", f"{t[4] - t[3]:.6g}"]),
                         f"{g:.6f}", f"{gx:.6f}"])
            u = trap(bg, s * T, NX[1])
            assert (t is None) == (u is None), (D, s, "the two x grids disagree")
            if t is not None:
                fine = max(fine, max(abs(p - q) for p, q in zip(t[:3], u[:3])))
        (sw, share), (sw2, share2) = (switches(bg, T, m) for m in NMOMENT)
        assert [w for w, _ in sw] == ["closes", "opens"] == [w for w, _ in sw2], (D, sw, sw2)
        counted = sum(t is not None for t in got.values()) / NMOMENT[0]
        g = [float(r[6]) for r in rows if r[0] == f"{D:g}"]
        thr = [gravity(bg, v * T)[0] for _, v in sw]
        summary.append([f"{D:g}", f"{T:.6f}", f"{share:.5f}", f"{sw[0][1]:.5f}", f"{sw[1][1]:.5f}", f"{min(g):.4f}", f"{max(g):.4f}",
                        f"{thr[0]:.4f}", f"{thr[1]:.4f}", f"{counted:.5f}", f"{abs(share2 - share):.1e}", f"{fine:.1e}"])
        print(*summary[-1], flush=True)
    M.write_csv(TRAP_CSV, "D moment x_held x_wall x_inner depth gravity_max gravity_x".split(), rows)
    M.write_csv(OPEN_CSV, ("D half_echo open_share closes opens gravity_low gravity_high gravity_at_closing gravity_at_opening open_share_counted "
                           "share_change_more_moments x_change_finer_grid").split(), summary)
    return 0


def main(argv):
    kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in argv if v.startswith("--"))
    cmd = next((v for v in argv if not v.startswith("--")), "")
    mutate = kw.get("mutate", "")
    mutations = {"trap": ("c", "floor")}
    assert cmd in mutations and mutate in ("", *mutations[cmd]) and "bg" in kw, __doc__
    return cmd_trap(kw["bg"], mutate)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
