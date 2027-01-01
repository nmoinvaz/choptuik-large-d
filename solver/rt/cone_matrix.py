"""The matrix step of the flow road for solution 2 at D = 4, in parts with their own outputs (notes/SECOND_EXISTENCE_D4_matrix.md).

The matrices are evaluated along the certified orbit of data/exist2_orbit.json (256-bit windows of cone_defect.py), not along the
float64 orbit of cone_orbit.py: its error of 1e-9 would be multiplied by S and K2. Every number written here is float64 with a
rounding bound of the propagator (a bound with a margin, no directed rounding) or an estimate; each output names which.

    python3 cone_matrix.py orbit  --out DIR [--keep 129]                  windows of the certified orbit as float64 (q, W coefficients)
    python3 cone_matrix.py check  --orbit DIR/orbit.npz --float ORBIT.npz    the windows against the float64 orbit, and their joints
    python3 cone_matrix.py group  --orbit DIR/orbit.npz --float ORBIT.npz --c C --out DIR   one group's propagator and its bound
    python3 cone_matrix.py gcheck --orbit DIR/orbit.npz --float ORBIT.npz [--nc 120]       the group code against Runge-Kutta, and the bound
    python3 cone_matrix.py cost   --out data/exist2_matrix_cost.csv LOG...  the timing logs of cone_pilot.py as rows

`orbit` needs python-flint (arb integers) and takes about 10 minutes on one process. `check` exits 1 when a test fails;
--mutate=shift evaluates the windows at the wrong time and must make it exit 1.
"""
import argparse
import csv
import json
import os
import re
import sys
import time
from fractions import Fraction

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "proof"))

HERE = os.path.dirname(os.path.abspath(__file__))
ORBIT_JSON = os.path.join(HERE, "data", "exist2_orbit.json")
MUT = None
for _a in sys.argv[1:]:
    if _a.startswith("--mutate="):
        MUT = _a.split("=", 1)[1]
MUTF = 1e-6 if MUT == "smallbound" else 1.0


def fail(msg):
    print("FAIL " + msg)
    sys.exit(1)


def cmd_orbit(out, keep):
    import cone_defect as cd
    st = json.load(open(ORBIT_JSON))
    P, Nw, T = st["P"], st["Nw"], Fraction(int(st["T"], 16), 1 << st["P"])
    rows = np.zeros((Nw, 64, 2, keep))
    t0 = time.time()
    for j, nd, K, win, Fq, FW in cd.walk(st, Nw):
        for i, (rq, rW) in enumerate(zip(Fq, FW)):
            rows[j, i, 0] = [v / (1 << P) for v in rq[:keep]]
            rows[j, i, 1] = [v / (1 << P) for v in rW[:keep]]
        print(f"window {j + 1} of {Nw}: {time.time() - t0:.0f} s, order {K}, degree {nd.N}", flush=True)
    os.makedirs(out, exist_ok=True)
    np.savez(os.path.join(out, "orbit.npz"), rows=rows, T=float(T), Nw=Nw, D=4.0, sa=-0.25, sb=1.05, P=P)
    print("PASS")


def load_orbit(path):
    z = np.load(path)
    return z["rows"], float(z["T"]), int(z["Nw"]), float(z["sa"]), float(z["sb"])


def window_coef(rows, j, u):
    """Chebyshev coefficients (q, W) of the orbit at the time u in [0, 1] of window j (power series in u of the rows)."""
    pw = u ** np.arange(rows.shape[1])
    return np.tensordot(pw, rows[j], axes=(0, 0))


def cmd_check(orbit, flt):
    rows, T, Nw, sa, sb = load_orbit(orbit)
    z = np.load(flt)
    X, G, n = z["X"], z["X"].shape[0], int(z["n"])
    sc, h = (sa + sb) / 2, (sb - sa) / 2
    j_ = np.arange(n + 1)
    s = (sa + sb) / 2 + (sb - sa) / 2 * np.cos(np.pi * j_ / n)
    y = (s - sc) / h
    w = T / Nw
    worst = 0.0
    for g in range(G):
        t = g * T / G
        j = min(int(t / w + 1e-9), Nw - 1)
        u = (t - j * w) / w + (0.05 if MUT == "shift" else 0.0)
        c = window_coef(rows, j, u)
        v = np.r_[np.polynomial.chebyshev.chebval(y, c[0]), np.polynomial.chebyshev.chebval(y, c[1])]
        worst = max(worst, np.abs(v - X[g]).max())
    print(f"certified windows against the float64 orbit at its {G} nodes: largest difference {worst:.2e} (the float64 orbit is good to about 1e-9)")
    joint = max(np.abs(window_coef(rows, j, 1.0) - window_coef(rows, j + 1, 0.0)).max() for j in range(Nw - 1))
    print(f"end of window j against the start of window j + 1: largest difference {joint:.2e}")
    print(f"T certified {T!r}, float64 orbit {float(z['T'])!r}, difference {abs(T - float(z['T'])):.2e}")
    if not worst < 1e-6:
        fail("the certified windows and the float64 orbit differ")
    if not joint < 1e-13:
        fail("a joint of two windows is not continuous")
    print("PASS")


def tangent_class():
    from cone_linear import Tangent

    class CertTangent(Tangent):
        """Tangent of cone_linear.py with the state taken from the certified windows (time in [0, T], T the certified half echo)."""

        def __init__(self, orbit, flt, eta_a, nc, cut=1e-13):
            from cone_closing import cheb_coef_matrix
            from cone_core import Cone
            from cone_linear import Basis
            self.rows, self.T, self.Nw, sa, sb = load_orbit(orbit)
            z = np.load(flt)
            self.C = Cone(float(z["D"]), int(z["n"]), float(z["sa"]), float(z["sb"]))
            assert abs(self.C.D - 4) < 1e-12 and abs(self.C.sa - sa) < 1e-15 and abs(self.C.sb - sb) < 1e-15
            self.b = Basis(self.C.sa, self.C.sb, eta_a, nc)
            self.Cm = cheb_coef_matrix(self.C.n)
            self.cut = cut
            self.y = (self.C.s - self.b.sc) / self.b.h

        def data(self, t):
            w = self.T / self.Nw
            j = min(max(int(t / w + 1e-9), 0), self.Nw - 1)
            c = window_coef(self.rows, j, (t - j * w) / w)
            cv = np.polynomial.chebyshev.chebval
            return np.r_[cv(self.y, c[0]), cv(self.y, c[1])]
    return CertTangent


def group_prop(tg, t0, w, NS, times, kt=None):
    """The propagator of the window [t0, t0 + w] over NS substeps with its entrywise bound: the rounding of the Taylor recurrences
    and a bound of their truncation (cone_cert_linear.substep_bounded), composed by Hernanz's (56)-(57) (cone_cert_linear.compose).
    The interpolation of B in the time (`times` Chebyshev times) and the cut of its coefficient functions are not in the bound."""
    import cone_cert_linear as cl
    from math import lgamma, log
    N = tg.b.N
    u = np.cos((2 * np.arange(times) + 1) * np.pi / (2 * times))
    Bs = np.array([tg.DN(tg.data(t0 + w / 2 * (1 + v))) for v in u])
    bu = cl.interp_matrix_poly(Bs, u)
    b = bu * (2.0 / w) ** np.arange(times)[:, None, None]
    est = 0.0
    for ux in (-0.93, -0.31, 0.12, 0.77):
        Bx = tg.DN(tg.data(t0 + w / 2 * (1 + ux)))
        est = max(est, np.abs(np.abs(Bx - np.polynomial.polynomial.polyval(ux, bu)).sum(0)).max())
    L0 = np.zeros((2 * N, 2 * N))
    L0[:N, :N] = L0[N:, N:] = tg.b.L
    delta = w / NS
    Psis, Es, tails, rhos, kts = [], [], [], [], []
    for k in range(NS):
        bs = cl.shift_poly(b, k * delta - w / 2)
        keep = [i for i in range(times) if i == 0 or np.abs(bs[i]).sum(0).max() * delta ** (i + 1) > 1e-19]
        bs = bs[:keep[-1] + 1]
        rho = float((np.abs(L0 * delta) + sum(np.abs(bs[i]) * delta ** (i + 1) for i in range(len(bs)))).sum(0).max())
        KT = kt or next(m for m in range(4, 200) if (m + 1) * log(rho) - lgamma(m + 2) + rho < log(1e-17))
        if MUT == "order":
            KT = 6
        Phi, E, tail, rho, _ = cl.substep_bounded(L0, bs, delta, KT)
        Psis.append(Phi)
        Es.append(E + tail)
        tails.append(tail)
        rhos.append(rho)
        kts.append(KT)
    U, D = cl.compose(Psis, Es)
    return U, D, dict(tail=max(tails), rho=max(rhos), KT=max(kts), interp_estimate=est, terms=len(bs), w=w)


def cmd_group(orbit, flt, c, G, nc, NS, times, out):
    t0_ = time.time()
    tg = tangent_class()(orbit, flt, 0.22, nc)
    w = tg.T / G
    U, D, info = group_prop(tg, c * w, w, NS, times)
    os.makedirs(out, exist_ok=True)
    name = os.path.join(out, f"g{c:03d}.npz")
    np.savez(name + ".tmp.npz", U=U, D=D)
    os.replace(name + ".tmp.npz", name)
    info.update(c=c, G=G, nc=nc, NS=NS, times=times, seconds=time.time() - t0_, bound="float64 rounding of the recurrences + Taylor tail, "
                "composed by (56)-(57), factor 1 + 1e-9; interpolation of B in the time and the cut of its coefficients NOT in it",
                maxD=float(D.max()), maxU=float(np.abs(U).max()))
    with open(os.path.join(out, f"g{c:03d}.json"), "w") as f:
        json.dump(info, f)
    print(f"group {c}: {info['seconds']:.0f} s, KT {info['KT']}, rho {info['rho']:.2f}, tail {info['tail']:.1e}, max D {info['maxD']:.2e}, "
          f"interpolation estimate {info['interp_estimate']:.1e}")


def cmd_gcheck(orbit, flt, nc):
    """A group's propagator against the Runge-Kutta window of cone_linear.py, and its bound against the same group at another
    substep count: |U_4 - U_8| <= D_4 + D_8 entrywise (the second is an independent rounding and truncation)."""
    tg = tangent_class()(orbit, flt, 0.22, nc)
    N, w = tg.b.N, tg.T / 280
    t0 = 100 * w
    U4, D4, i4 = group_prop(tg, t0, w, 4, 12)
    U2, D2, i2 = group_prop(tg, t0, w, 2, 12)
    R = tg.window(t0, t0 + w, 8)
    e = np.abs(U4 - R)[:, :N // 2].sum(0).max() / np.abs(R).sum(0).max()
    print(f"nc {nc}: against the Runge-Kutta window, columns of degree < {N // 2}: {e:.1e}")
    viol = np.abs(U4 - U2) - (D4 + D2) * MUTF
    print(f"|U_4 - U_2| against D_4 + D_2: largest difference over the bound {viol.max():.2e}; largest |U_4 - U_2| {np.abs(U4 - U2).max():.2e}, "
          f"largest bound {(D4 + D2).max():.2e}, entries over the bound {(viol > 0).sum()}")
    if not e < 1e-7:
        fail("the group propagator and the Runge-Kutta window differ")
    if (viol > 0).any():
        fail("the entrywise bound does not hold")
    print("PASS")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd")
    ap.add_argument("files", nargs="*")
    ap.add_argument("--out")
    ap.add_argument("--keep", type=int, default=129)
    ap.add_argument("--orbit")
    ap.add_argument("--float", dest="flt")
    ap.add_argument("--mutate")
    ap.add_argument("--c", type=int)
    ap.add_argument("--G", type=int, default=280)
    ap.add_argument("--nc", type=int, default=550)
    ap.add_argument("--NS", type=int, default=4)
    ap.add_argument("--times", type=int, default=14)
    a = ap.parse_args()
    if a.cmd == "orbit":
        cmd_orbit(a.out, a.keep)
    elif a.cmd == "group":
        cmd_group(a.orbit, a.flt, a.c, a.G, a.nc, a.NS, a.times, a.out)
    elif a.cmd == "gcheck":
        cmd_gcheck(a.orbit, a.flt, a.nc)
    elif a.cmd == "check":
        cmd_check(a.orbit, a.flt)
    else:
        fail("unknown command " + a.cmd)


if __name__ == "__main__":
    main()
