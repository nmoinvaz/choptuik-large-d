"""The matrix step of the flow road for solution 2 at D = 4, in parts with their own outputs (notes/SECOND_EXISTENCE_D4_matrix.md).

The matrices are evaluated along the certified orbit of data/exist2_orbit.json (256-bit windows of cone_defect.py), not along the
float64 orbit of cone_orbit.py: its error of 1e-9 would be multiplied by S and K2. Every number written here is float64 with a
rounding bound of the propagator (a bound with a margin, no directed rounding) or an estimate; each output names which.

    python3 cone_matrix.py orbit  --out DIR [--keep 129]                  windows of the certified orbit as float64 (q, W coefficients)
    python3 cone_matrix.py check  --orbit DIR/orbit.npz --float ORBIT.npz    the windows against the float64 orbit, and their joints
    python3 cone_matrix.py group  --orbit DIR/orbit.npz --float ORBIT.npz --c C --out DIR [--cut 1e-13] [--dd]   one group's propagator and its bound
    python3 cone_matrix.py gcheck --orbit DIR/orbit.npz --float ORBIT.npz [--nc 120]       the group code against Runge-Kutta, and the bound
    python3 cone_matrix.py chain  --gdir DIR --cdir DIR --G 280             the products P(c, 0) and P(G, b) of the groups' matrices
    python3 cone_matrix.py sweep  ... --cdir DIR --k1 400 --procs 10 --out DIR   the table of S, one file per column b (restartable)
    python3 cone_matrix.py ssum   ... --out DIR [--csv data/exist2_matrix_S.csv]   S and its first-order rounding margin (S.json)
    python3 cone_matrix.py z1     ... --ft ORBIT.npz --out DIR               the parts of Z1 (z1.json), with each part's class
    python3 cone_matrix.py mult   ... --out FILE.json                        the multipliers of the half-echo map against the float64 orbit's
    python3 cone_matrix.py scheck ... --out DIR                              S at sample groups from its definition, against the sweep
    python3 cone_matrix.py close  ... --out DIR --mult FILE.json --ball LOG --tlog TPART.log [--csv data/exist2_matrix_close.csv]  the closing test, each entry's class (close.json)
    python3 cone_matrix.py nodes REF.npz OTHER.npz ... --out FILE.json [--expect above] [--bar 1e-8]   maps made with fewer nodes against a reference
    python3 cone_matrix.py interp F8.npz F14.npz F20.npz --out FILE.json [--expect below]   one group's map against the number of nodes of B in the time
    python3 cone_matrix.py ztest   the composition bound of z1 on planted data (--mutate=first or swap must exit 1)
    python3 cone_matrix.py stest   the sweep and its margin on a small random case against the definition and 80-bit sums
    python3 cone_matrix.py cost   --out data/exist2_matrix_cost.csv [--gdir DIR] LOG...  the timing logs of cone_pilot.py and the groups as rows

`orbit` needs python-flint (arb integers) and takes about 10 minutes on one process. `check` exits 1 when a test fails;
--mutate=shift evaluates the windows at the wrong time and must make it exit 1. The other controls: stest --mutate=dropsub or nomargin,
mult --mutate=dropgroup, scheck and close --mutate=halved, close --mutate=orbit (each must exit 1).
`stest` sums in np.longdouble (80 bits): it needs an x86 machine and stops with a message on an ARM Mac.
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
import cone_rows
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "proof"))

HERE = os.path.dirname(os.path.abspath(__file__))
ORBIT_JSON = os.path.join(HERE, "data", "exist2_orbit.json")
MUT = None
for _a in sys.argv[1:]:
    if _a.startswith("--mutate="):
        MUT = _a.split("=", 1)[1]
MUTF = 1e-6 if MUT == "smallbound" else 1.0
ETA_STAR = 0.215
DELTA_280 = 6.637e-4
ETA_S = ETA_STAR + DELTA_280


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


def cmd_group(orbit, flt, c, G, nc, NS, times, out, cut=1e-13, dd=False):
    t0_ = time.time()
    tg = tangent_class()(orbit, flt, 0.22, nc, cut)
    if dd:
        import cone_dd
        tg.DN = lambda x: cone_dd.dn(tg, x).f64()
    w = tg.T / G
    U, D, info = group_prop(tg, c * w, w, NS, times)
    os.makedirs(out, exist_ok=True)
    name = os.path.join(out, f"g{c:03d}.npz")
    np.savez(name + ".tmp.npz", U=U, D=D)
    os.replace(name + ".tmp.npz", name)
    info.update(c=c, G=G, nc=nc, NS=NS, times=times, cut=cut, dd=dd, seconds=time.time() - t0_, bound="float64 rounding of the recurrences + Taylor tail, "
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


U53 = 2.0 ** -53


def gam(p):
    return p * U53 / (1.0 - p * U53)


def weights(N, eta_star=0.215, eta_a=0.22):
    """J, rs (eta_a coordinates to eta_star, twice), and the column weights km of the norm, for N coefficients per component. km is
    for the data class of sup <= 1 on E_eta_s (ETA_S, the ellipse of the comparison flow's output for 280 groups): |a_j| <= km_j with
    a_j = cosh(j eta_star) c_j, km_j = (1 + e^(-2 j eta_star)) e^(-j (eta_s - eta_star)), km_0 = 1."""
    m = np.arange(N)
    rs = np.exp(m * (eta_star - eta_a)) * (1 + np.exp(-2 * m * eta_star)) / (1 + np.exp(-2 * m * eta_a))
    j = np.arange(1, N)
    km = np.r_[1.0, (1 + np.exp(-2 * eta_star * j)) * np.exp(-(ETA_S - eta_star) * j)]
    return np.r_[-np.ones(N), np.ones(N)], np.r_[rs, rs], km


def chains(Us, path=None):
    """F[c] = P(c, 0) = U_{c-1} ... U_0 and B[b] = P(G, b) = U_{G-1} ... U_b, as memory maps in the folder `path` when it is given."""
    G, n = len(Us), Us[0].shape[0]

    def arr(name):
        if path is None:
            return np.zeros((G + 1, n, n))
        return np.lib.format.open_memmap(os.path.join(path, name + ".npy"), mode="w+", dtype=np.float64, shape=(G + 1, n, n))
    F, B = arr("F"), arr("B")
    F[0] = B[G] = np.eye(n)
    for c in range(G):
        F[c + 1] = Us[c] @ F[c]
    for b in range(G - 1, -1, -1):
        B[b] = B[b + 1] @ Us[b]
    return F, B


def bordered_matrix(U, vc, psi, k1, N, rs, J):
    """[[J U - I, vc], [psi, 0]] on degrees <= k1, in the coordinates of eta_star, the indices, and the scaled J U."""
    idx = np.r_[np.arange(k1 + 1), N + np.arange(k1 + 1)]
    Mst = (J[:, None] * U) * rs[:, None] / rs[None, :]
    Mf = np.zeros((2 * k1 + 3, 2 * k1 + 3))
    Mf[:-1, :-1] = Mst[np.ix_(idx, idx)] - np.eye(2 * k1 + 2)
    Mf[:-1, -1], Mf[-1, :-1] = vc[idx], psi[idx]
    if MUT == "nophase":
        Mf[-1, :-1] = 0.0
    return idx, Mf, Mst


def bordered_inverse(U, vc, psi, k1, N, rs, J):
    """A_fin: the inverse of [[J U - I, vc], [psi, 0]] on degrees <= k1, in the coordinates of eta_star, and the indices."""
    idx, Mf, Mst = bordered_matrix(U, vc, psi, k1, N, rs, J)
    return idx, np.linalg.inv(Mf), Mst


def row_min(K, km):
    """Sum over the rows of K of the smaller of the two bounds of |row . a| on the data class (cone_rows.rows)."""
    inf, l2 = cone_rows.rows(K, km[:len(km) // 2])
    return float(np.minimum(inf, l2).sum())


def sweep_b(b, Us, F, B, A, idx, rs, J, km):
    """Column b of the table of the proof's S (cone_linear.py's): for each c, the sum over the columns of km times the column sums of
    |K(c, b)|, K(c, b) = P(c, 0) A J P(G, b) - [1 <= b <= c] P(c, b) on the degrees <= k1 (`idx`). Also what the rounding bound of
    `margin` needs from the chain P(c, b): V[c] = rs |P(c, b)| (rs as a row vector), Y[c] = |P(c, b)|[:, idx] (km / rs_idx),
    cvec = |comps| km, and dB, the weights of the rounding of the product A J P(G, b)."""
    G, n = len(Us), F.shape[1]
    ri = rs[idx]
    w = km / ri
    sc = lambda M: M * rs[:, None] / ri[None, :]
    Pb = np.asarray(B[b])
    if b:
        comps = A[:-1, :-1] @ ((J * rs)[idx, None] * Pb[np.ix_(idx, idx)] / ri[None, :])
        dB = rs[idx] * (np.abs(Pb[np.ix_(idx, idx)]) @ w)
    else:
        comps, dB = A[:-1, :-1], km.copy()
    cvec = np.abs(comps) @ km
    lam, lam2 = np.zeros(G), np.zeros(G)
    V, Y = np.zeros((G, n)), np.zeros((G, n))
    P = np.eye(n)
    for c in range(G):
        left = sc(np.asarray(F[c])[:, idx])
        K = left @ comps
        if b == 0:
            Q = np.asarray(F[c])
        else:
            if c > b:
                P = Us[c - 1] @ P
            Q = P if c >= b else None
            if Q is not None:
                K = K - (0 if MUT == "dropsub" else 1) * sc(P[:, idx])
        lam[c] = np.abs(K).sum(0) @ km
        lam2[c] = row_min(K, km) * (0.9 if MUT == "rows" else 1.0)
        if Q is not None:
            V[c] = rs @ np.abs(Q)
            Y[c] = np.abs(Q)[:, idx] @ w
    return lam, V, Y, cvec, dB, lam2


def margin(Us, F, B, A, idx, rs, J, km, tabs, G, g=None, ug=None, gn=0.0):
    """A bound of the rounding error of the sums lam[c] of `sweep_b` (first order in u, no directed rounding, second-order terms
    left out): the error of each chain P(c, b) is sum_a |P(c, a+1)| g |U_a| |P(a, b)|, and with the left vector rs the sums
    separate into matrix-matrix products over a, so that no triple product is formed. `tabs` is the list of (lam, V, Y, cvec, dB).
    `g` and `ug` are the relative error of one product and of one elementwise operation when the chains are in double-double
    (cone_matrix_dd.py); the sums of |K| in float64 keep the 2500 U53 term. `gn` is a relative entrywise error added to every group
    map U_a in the chains (the noise of B, which is not rounding): it enters as g + gn where the chains' error sums do."""
    n = F.shape[1]
    ri = rs[idx]
    dd = g is not None
    g = g if dd else gam(n)
    ug = ug if dd else U53
    nu = np.zeros((G, len(idx)))
    t3 = np.zeros(G)
    Dv = np.zeros(len(idx))
    for a in range(G):
        Ua = np.abs(Us[a])
        Fa = np.abs(np.asarray(F[a])[:, idx]) / ri[None, :]
        if a + 1 < G:
            M = tabs[a + 1][1][a + 1:G]
            nu[a + 1:G] += (M @ ((g + gn) * Ua)) @ Fa
        Z = (g + gn) * (Ua @ np.stack([tabs[b][2][a] for b in range(a + 1)], axis=1))
        Wa = np.abs(np.asarray(B[a + 1])[idx]) @ Z
        Dv += rs[idx] * Wa.sum(1)
        if a + 1 < G and a >= 1:
            M = tabs[a + 1][1][a + 1:G]
            t3[a + 1:G] += (M @ Z[:, 1:]).sum(1)
    Ap = np.abs(A[:-1, :-1])
    Cs = sum(t[3] for t in tabs)
    DBs = sum(t[4] for t in tabs[1:])
    lam = sum(t[0] for t in tabs)
    mar = np.zeros(G)
    for c in range(G):
        al = rs @ np.abs(np.asarray(F[c]))
        al = al[idx] / ri
        a1 = al @ Ap
        sub = sum(t[1][c][idx] @ (km / ri) for b, t in enumerate(tabs) if 1 <= b <= c)
        mar[c] = (nu[c] @ Cs + a1 @ Dv + t3[c] + (2 * (g if dd else gam(len(idx))) + 2 * ug) * (a1 @ DBs + al @ km)
                  + 2500 * U53 * (lam[c] + sub))
    return lam, 1.01 * mar


def brute_S(Us, A, idx, rs, J, km, rows=False):
    """cone_linear.py's S by its definition, with every P(c, b) formed as a product of group matrices. With `rows` the sums of the
    smaller row bounds instead (the sums of `row_min`)."""
    G, n = len(Us), Us[0].shape[0]

    def P(c, b):
        M = np.eye(n)
        for g in range(b, c):
            M = Us[g] @ M
        return M
    lam = np.zeros(G)
    for c in range(G):
        for b in range(G):
            K = (rs[:, None] * P(c, 0)[:, idx] / rs[None, idx]) @ (A[:-1, :-1] @ ((J * rs)[idx, None] * P(G, b)[np.ix_(idx, idx)] / rs[None, idx])
                                                                  if b else A[:-1, :-1])
            if 1 <= b <= c:
                K = K - rs[:, None] * P(c, b)[:, idx] / rs[None, idx]
            lam[c] += row_min(K, km) if rows else np.abs(K).sum(0) @ km
    return lam


def cmd_stest(out):
    """The sweep against the definition at N = 16 coefficients per component and G = 7 groups, and the rounding margin against the same
    sums in extended precision. The controls: a dropped subtraction of P(c, b) in the sweep (`--mutate=dropsub`) and a margin cut by 1e6 (`--mutate=nomargin`)."""
    if np.finfo(np.longdouble).nmant < 63:
        fail("stest needs an 80-bit np.longdouble (x86); this machine's is narrower")
    rng = np.random.default_rng(3)
    N, G, k1 = 16, 7, 11
    J, rs, km0 = weights(N)
    n = 2 * N
    Us = [np.eye(n) + 0.6 * rng.standard_normal((n, n)) / np.sqrt(n) for _ in range(G)]
    idx = np.r_[np.arange(k1 + 1), N + np.arange(k1 + 1)]
    F, B = chains(Us)
    vc, psi = rng.standard_normal(n), rng.standard_normal(n)
    idx, A, _ = bordered_inverse(F[G], vc, psi, k1, N, rs, J)
    km = np.r_[km0[:k1 + 1], km0[:k1 + 1]]
    ref = brute_S(Us, A, idx, rs, J, km)
    tabs = [sweep_b(b, Us, F, B, A, idx, rs, J, km) for b in range(G)]
    lam, mar = margin(Us, F, B, A, idx, rs, J, km, tabs, G)
    d = np.abs(lam - ref).max() / ref.max()
    ref2 = brute_S(Us, A, idx, rs, J, km, rows=True)
    lam2 = sum(t[5] for t in tabs)
    d2 = np.abs(lam2 - ref2).max() / ref2.max()
    print(f"row bounds against the definition: largest relative difference {d2:.2e}; sums of the smaller row bounds at most S: "
          f"{bool(np.all(lam2 <= lam * (1 + 1e-12)))}")
    if d2 > 1e-10 or not np.all(lam2 <= lam * (1 + 1e-12)):
        fail("the row bounds and their definition differ")
    print(f"sweep against the definition: largest relative difference {d:.2e}")
    ld = np.longdouble
    Ul = [u.astype(ld) for u in Us]
    Fl = [np.eye(n, dtype=ld)]
    for u in Ul:
        Fl.append(u @ Fl[-1])
    Al = A.astype(ld)
    lam_l = np.zeros(G, dtype=ld)
    for c in range(G):
        for b in range(G):
            Pcb = np.eye(n, dtype=ld)
            for g in range(b, c):
                Pcb = Ul[g] @ Pcb
            PGb = np.eye(n, dtype=ld)
            for g in range(b, G):
                PGb = Ul[g] @ PGb
            comp = Al[:-1, :-1] @ ((J * rs).astype(ld)[idx, None] * PGb[np.ix_(idx, idx)] / rs.astype(ld)[None, idx]) if b else Al[:-1, :-1]
            K = (rs.astype(ld)[:, None] * Fl[c][:, idx] / rs.astype(ld)[None, idx]) @ comp
            if 1 <= b <= c:
                K = K - rs.astype(ld)[:, None] * Pcb[:, idx] / rs.astype(ld)[None, idx]
            lam_l[c] += np.abs(K).sum(0) @ km.astype(ld)
    err = np.abs(lam - lam_l.astype(np.float64))
    mm = mar * (1e-6 if MUT == "nomargin" else 1.0)
    print(f"float64 sums against 80-bit sums: largest error {err.max():.2e} (relative {err.max() / lam.max():.1e}); margin {mm.max():.2e}; "
          f"margin covers the error: {bool(np.all(err <= mm))}")
    if d > 1e-10:
        fail("the sweep and the definition differ")
    if not np.all(err <= mm):
        fail("the rounding margin does not cover the error")
    print("PASS")


def extend_inverse(A, idx, n):
    """A on the degrees `idx` and the border, -I on the other degrees of the n coefficients (the approximate inverse A_fin + (-I))."""
    Ae = np.zeros((n + 1, n + 1))
    hi = np.setdiff1d(np.arange(n), idx)
    Ae[hi, hi] = -1.0
    lo = np.r_[idx, n]
    Ae[np.ix_(lo, lo)] = A
    return Ae


def defect_blocks(F, cs, A, idx, Mall, rs):
    """The defect of the approximate inverse on all n_c degrees, R = I - A_ext M (`extend_inverse`), measured after the propagation: per
    output block c, ||P(c, 0) R_x|| (the largest column sum over the columns of x_0, plus the column of T, since the norm of the pair is
    a maximum), split into the columns on `idx` and the others; and the time row of R (largest entry in its x columns plus the entry of
    T)."""
    n = Mall.shape[0] - 1
    R = np.eye(n + 1) - extend_inverse(A, idx, n) @ Mall
    hi = np.setdiff1d(np.arange(n), idx)
    out = {}
    for c in cs:
        P = np.asarray(F[c]) * rs[:, None] / rs[None, :]
        cs_ = np.abs(P @ R[:n, :]).sum(0)
        out[c] = dict(all=float(cs_[:n].max() + cs_[n]), lo_columns=float(cs_[idx].max() + cs_[n]),
                      hi_columns=float(cs_[hi].max() + cs_[n]) if len(hi) else 0.0)
    return out, float(np.abs(R[n, :n]).max() + abs(R[n, n])), float(np.abs(R[:n, :]).sum(0)[:n].max() + np.abs(R[:n, n]).sum())


def block_sums(c, Us, F, B, A, idx, rs, J, km):
    """For output block c, on the degrees `idx` and the bordered inverse A: lam = the table's sum of S (`sweep_b`'s lam[c] over all b),
    psi = the column of the phase row's right side, sum_i |(rs P(c, 0) A[:-1, -1])_i|, and T = the row of the time, |A[-1, -1]| +
    sum_b sum_j km_j |(A[-1, :-1] J rs P(G, b) / rs)_j| (the same for every c). The table leaves psi and T out."""
    G, n = len(Us), F.shape[1]
    ri = rs[idx]
    sc = lambda M: M * rs[:, None] / ri[None, :]
    Aff, aT, aP = A[:-1, :-1], A[-1, :-1], A[:-1, -1]
    left = sc(np.asarray(F[c])[:, idx])
    lam, T = 0.0, abs(A[-1, -1])
    P = None
    for b in range(G - 1, -1, -1):
        if b == c:
            P = np.eye(n)
        elif b < c:
            P = P @ Us[b]
        if b:
            Mb = (J * rs)[idx, None] * np.asarray(B[b])[np.ix_(idx, idx)] / ri[None, :]
            K = left @ (Aff @ Mb)
            T += np.abs(aT @ Mb) @ km
        else:
            K = left @ Aff
            T += np.abs(aT) @ km
        if 1 <= b <= c:
            K = K - sc(P[:, idx])
        lam += np.abs(K).sum(0) @ km
    psi = np.abs(left @ aP).sum()
    if MUT == "nopsi":
        psi = 0.0
    if MUT == "noT":
        T = 0.0
    return lam, psi, T


def cmd_xtest(out=None):
    """`block_sums` against the inverse of the whole bordered shooting matrix of a small case (N = 16, G = 7, every degree kept), in the
    coordinates of the norm: the unknowns x_0 ... x_{G-1} and T, the equations U_{c-1} x_{c-1} - x_c = r_c, J U_{G-1} x_{G-1} - x_0 +
    v T = r_0 and psi x_0 = r_psi. The norm of block c is the sum over the right sides b of km_j times the column sums of the block
    (c, b), plus the column sum of the block (c, psi); the row of T the same. Controls: `--mutate=nopsi` and `--mutate=noT` drop the
    psi column and the T row from `block_sums`; each must exit 1."""
    rng = np.random.default_rng(5)
    N, G = 16, 7
    J, rs, km0 = weights(N)
    n = 2 * N
    Us = [np.eye(n) + 0.6 * rng.standard_normal((n, n)) / np.sqrt(n) for _ in range(G)]
    F, B = chains(Us)
    vc, psi = rng.standard_normal(n), rng.standard_normal(n)
    idx, A, _ = bordered_inverse(F[G], vc, psi, N - 1, N, rs, J)
    km = np.r_[km0, km0]
    Up = [rs[:, None] * u / rs[None, :] for u in Us]
    M = np.zeros((G * n + 1, G * n + 1))
    for c in range(1, G):
        M[c * n:(c + 1) * n, (c - 1) * n:c * n] = Up[c - 1]
        M[c * n:(c + 1) * n, c * n:(c + 1) * n] = -np.eye(n)
    M[:n, (G - 1) * n:G * n] = J[:, None] * Up[G - 1]
    M[:n, :n] = -np.eye(n)
    M[:n, -1], M[-1, :n] = vc, psi
    S = np.linalg.inv(M)
    worst = 0.0
    for c in (0, 3, G - 1):
        lam, ps, T = block_sums(c, Us, F, B, A, idx, rs, J, km)
        rows = slice(c * n, (c + 1) * n)
        ref_lam = sum(np.abs(S[rows, b * n:(b + 1) * n]).sum(0) @ km for b in range(G))
        ref_psi = np.abs(S[rows, -1]).sum()
        ref_T = sum(np.abs(S[-1, b * n:(b + 1) * n]) @ km for b in range(G)) + abs(S[-1, -1])
        d = max(abs(lam - ref_lam) / ref_lam, abs(ps - ref_psi) / ref_psi, abs(T - ref_T) / ref_T)
        print(f"c {c}: table {lam:.6e} ({ref_lam:.6e}), psi {ps:.6e} ({ref_psi:.6e}), T {T:.6e} ({ref_T:.6e}); relative difference {d:.1e}")
        worst = max(worst, d)
    if worst > 1e-9:
        fail("block_sums and the inverse of the whole matrix differ")
    print("PASS")


def cmd_extra(orbit, flt, gdir, cdir, G, nc, k1, cs, out):
    """What the proof's bound on the inverse has beyond the table of S at degrees <= k1 (notes/SECOND_EXISTENCE_D4_matrix.md section 5), at
    the output blocks `cs`, for three approximate inverses: `k1` (A_fin on the degrees <= k1, the table of the sweep), `ext` (A_fin on
    the degrees <= k1 and -I on the degrees k1 < j < n_c, inputs of every degree of the n_c coefficients) and `all` (the inverse of the
    whole bordered matrix of n_c coefficients). Per variant: the table sum, psi (the column of the phase row's right side) and T (the row
    of the time); hi = lam_ext - lam_k1 is what the degrees above k1 add to the table of the sweep. `defect` holds, for `k1` and `all`,
    the defect of the approximate inverse after the propagation (`defect_blocks`); the first is the defect of `ext`."""
    tg = tangent_class()(orbit, flt, 0.22, nc)
    N = tg.b.N
    J, rs, km0 = weights(N)
    Us, Es, info = load_groups(gdir, G)
    F, B = (np.load(os.path.join(cdir, f"{x}.npy"), mmap_mode="r") for x in ("F", "B"))
    res, dfc = {}, {}
    vca, psia = end_vectors(tg, N - 1, N)
    idxa, Mall, _ = bordered_matrix(np.asarray(F[G]), vca, psia, N - 1, N, rs, J)
    for name, kk in (("k1", k1), ("ext", k1), ("all", N - 1)):
        vc, psi = end_vectors(tg, kk, N)
        idx, A, _ = bordered_inverse(np.asarray(F[G]), vc, psi, kk, N, rs, J)
        if name != "ext":
            dfc[name] = defect_blocks(F, cs, A, idx, Mall, rs)
        else:
            dfc[name] = dfc["k1"]
            A, idx = extend_inverse(A, idx, 2 * N), np.arange(2 * N)
        print(f"{name}: defect of P(c, 0)(I - A M), columns: {dfc[name][0]}; time row {dfc[name][1]:.3e}; I - A M alone {dfc[name][2]:.3e}; norm A "
              f"{np.abs(A).sum(0).max():.4g}", flush=True)
        km = np.r_[km0[:kk + 1], km0[:kk + 1]] if name != "ext" else np.r_[km0, km0]
        res[name] = {}
        for c in cs:
            t0 = time.time()
            res[name][c] = block_sums(c, Us, F, B, A, idx, rs, J, km)
            print(f"{name} c {c}: table {res[name][c][0]:.4e} psi {res[name][c][1]:.4e} T {res[name][c][2]:.4e} ({time.time() - t0:.0f} s)", flush=True)
    defect = {k: dict(blocks={str(c): v for c, v in dfc[k][0].items()}, time_row=dfc[k][1], I_minus_AM=dfc[k][2]) for k in dfc}
    rows = [dict(c=c, lam_k1=res["k1"][c][0], lam_ext=res["ext"][c][0], lam_all=res["all"][c][0], hi=res["ext"][c][0] - res["k1"][c][0],
                 psi_k1=res["k1"][c][1], psi_ext=res["ext"][c][1], psi_all=res["all"][c][1], T_k1=res["k1"][c][2], T_ext=res["ext"][c][2],
                 T_all=res["all"][c][2]) for c in cs]
    with open(out, "w") as f:
        json.dump(dict(rows=rows, defect=defect, k1=k1, nc=nc, G=G, cls="estimate: float64 sums at the blocks listed, with the inverse of the whole matrix of n_c "
                       "coefficients; the parts beyond n_c are in the cut and the tail of Z1"), f, indent=1)


def load_groups(gdir, G):
    Us, Es, info = [], [], []
    for c in range(G):
        z = np.load(os.path.join(gdir, f"g{c:03d}.npz"))
        Us.append(z["U"])
        Es.append(z["D"])
        with open(os.path.join(gdir, f"g{c:03d}.json")) as f:
            info.append(json.load(f))
    return Us, Es, info


def cmd_chain(gdir, cdir, G):
    os.makedirs(cdir, exist_ok=True)
    t0 = time.time()
    Us, Es, info = load_groups(gdir, G)
    F, B = chains(Us, cdir)
    for x in (F, B):
        x.flush()
    print(f"chains of {G} groups, {Us[0].shape[0]} coefficients: {time.time() - t0:.0f} s; largest |P(G,0)| {np.abs(F[G]).max():.3e}")


def end_vectors(tg, k1, N):
    """The time column (velocity at the end of the half echo, J applied) and the phase row, as cone_linear.py forms them."""
    C, T = tg.C, tg.T
    xe = tg.data(T)
    vel = C.rhs(np.r_[-xe[:C.n1], xe[C.n1:]])
    f0 = C.rhs(tg.data(0.0))
    i = int(np.argmax(np.abs(f0)))
    comp, node = i // C.n1, i % C.n1
    vc = np.zeros(2 * N)
    for k in (0, 1):
        co = tg.Cm @ vel[k * C.n1:(k + 1) * C.n1]
        co[np.abs(co) < 1e-12 * np.abs(co).max()] = 0
        vc[k * N:k * N + min(C.n + 1, N)] = (co * np.cosh(0.215 * np.arange(C.n + 1)))[:N]
    x0 = (C.s[node] - tg.b.sc) / tg.b.h
    psi = np.zeros(2 * N)
    psi[comp * N:(comp + 1) * N] = np.cos(np.arange(N) * np.arccos(x0)) / np.cosh(0.215 * np.arange(N))
    return vc, psi


def _sweep_job(b):
    return b, sweep_b(b, *_SW)


def cmd_sweep(orbit, flt, gdir, cdir, G, nc, k1, procs, out):
    import multiprocessing as mp
    global _SW
    os.makedirs(out, exist_ok=True)
    tg = tangent_class()(orbit, flt, 0.22, nc)
    N = tg.b.N
    J, rs, km0 = weights(N)
    Us, Es, info = load_groups(gdir, G)
    F, B = (np.load(os.path.join(cdir, f"{x}.npy"), mmap_mode="r") for x in ("F", "B"))
    vc, psi = end_vectors(tg, k1, N)
    idx, A, Mst = bordered_inverse(np.asarray(F[G]), vc, psi, k1, N, rs, J)
    np.save(os.path.join(out, "A.npy"), A)
    km = np.r_[km0[:k1 + 1], km0[:k1 + 1]]
    _SW = (Us, F, B, A, idx, rs, J, km)
    todo = [b for b in range(G) if not os.path.exists(os.path.join(out, f"s{b:03d}.npz"))]
    t0 = time.time()
    with mp.get_context("fork").Pool(procs) as pool:
        for b, (lam, V, Y, cvec, dB, lam2) in pool.imap_unordered(_sweep_job, todo):
            nm = os.path.join(out, f"s{b:03d}.npz")
            np.savez(nm + ".tmp.npz", lam=lam, V=V, Y=Y, cvec=cvec, dB=dB, lam2=lam2)
            os.replace(nm + ".tmp.npz", nm)
            print(f"b {b}: {time.time() - t0:.0f} s", flush=True)


def cmd_ssum(orbit, flt, gdir, cdir, G, nc, k1, sdir, csvout=None):
    tg = tangent_class()(orbit, flt, 0.22, nc)
    N = tg.b.N
    J, rs, km0 = weights(N)
    Us, Es, info = load_groups(gdir, G)
    F, B = (np.load(os.path.join(cdir, f"{x}.npy"), mmap_mode="r") for x in ("F", "B"))
    idx = np.r_[np.arange(k1 + 1), N + np.arange(k1 + 1)]
    km = np.r_[km0[:k1 + 1], km0[:k1 + 1]]
    A = np.load(os.path.join(sdir, "A.npy"))
    tabs = []
    for b in range(G):
        z = np.load(os.path.join(sdir, f"s{b:03d}.npz"))
        tabs.append((z["lam"], z["V"], z["Y"], z["cvec"], z["dB"]))
    lam, mar = margin(Us, F, B, A, idx, rs, J, km, tabs, G)
    lam2 = sum(np.load(os.path.join(sdir, f"s{b:03d}.npz"))["lam2"] for b in range(G))
    if MUT == "halved":
        lam, mar, lam2 = lam / 2, mar / 2, lam2 / 2
    r = dict(S_float=float(lam.max()), margin_at_worst_c=float(mar[lam.argmax()]), S_plus_margin=float((lam + mar).max()),
             worst_c=int(lam.argmax()), smallest_over_c=float(lam.min()), groups=G, k1=k1, nc=nc, eta_S=ETA_S,
             S_rows=float(lam2.max()), S_rows_plus_margin=float((lam2 + mar).max()), worst_c_rows=int(lam2.argmax()),
             classes=dict(S_float="estimate: float64 sums", S_plus_margin="first-order rounding bound (no directed rounding, "
                          "second-order terms left out); the propagators' own error is not in it (that is Z1's)",
                          S_rows="the same sums with the smaller of the l-infinity and l2 bound of each row (cone_rows.py); the margin "
                          "of S_plus_margin covers it (l2 of an error is at most its weighted l1)",
                          eta_S="the data class of S: sup <= 1 on the ellipse E_eta_S"))
    print(json.dumps(r))
    with open(os.path.join(sdir, "S.json"), "w") as f:
        json.dump(r, f, indent=1)
    if csvout:
        with open(csvout, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["c", "S_float", "rounding_margin", "S_rows"])
            for c in range(G):
                w.writerow([c, f"{lam[c]:.9e}", f"{mar[c]:.6e}", f"{lam2[c]:.9e}"])
    return r


def delta_recursion(Us, Eps, B, X, g):
    """The composition bound of the exact half-echo product: with V_a the exact group maps, |V_a P(a, b) - P(a+1, b)| <= Eps_a |P(a, b)|
    entrywise, and Delta(n, b) = sum_{a >= b} (|P(n, a+1)| + Delta(n, a+1)) Eps_a |P(a, b)| bounds |V(n, b) - P(n, b)| for n = G. Writes
    X[b] = |B[b]| + Delta(G, b) (the bound of |V(G, b)|, X[G] = I) for b = G-1..0, each Delta rounded up by 1 + 4 g, and returns
    Delta(G, 0). One chain P(a, b) per b and three products per pair. `--mutate=first` leaves Delta out of the sum (the bound of the
    first-order code), `swap` applies Eps_a from the wrong side; both must make `ztest` exit 1."""
    G, n = len(Us), Us[0].shape[0]
    X[G] = np.eye(n)
    for b in range(G - 1, -1, -1):
        P = np.eye(n)
        Dl = np.zeros((n, n))
        for a in range(b, G):
            Pa = np.abs(P)
            R = Pa @ Eps[a] if MUT == "swap" else Eps[a] @ Pa
            Xa = np.abs(np.asarray(B[a + 1])) if MUT == "first" else np.asarray(X[a + 1])
            Dl += Xa @ R
            P = Us[a] @ P
        Dl *= 1 + 4 * g
        X[b] = np.abs(np.asarray(B[b])) + Dl
        if b == 0:
            return Dl


def cmd_ztest():
    """Planted data for `delta_recursion`: random group maps U_a with singular values in [1, 4], exact maps V_a = U_a + Theta_a with
    Theta_a = 0.2 U_a times a standard normal entry by entry and Eps_a = |Theta_a| (the local defect, with no slack), G = 6. The bound must hold in every entry of
    |V(G, b) - P(G, b)| for every b over 40 draws, and `--mutate=first` or `swap` must miss."""
    rng = np.random.default_rng(5)
    n, G = 7, 6
    miss = 0
    worst = 0.0
    for _ in range(40):
        Us, Vs, Eps = [], [], []
        for a in range(G):
            Q1, _r = np.linalg.qr(rng.standard_normal((n, n)))
            Q2, _r = np.linalg.qr(rng.standard_normal((n, n)))
            U = Q1 @ np.diag(rng.uniform(1, 4, n)) @ Q2
            Th = 0.2 * U * rng.standard_normal((n, n))
            Us.append(U)
            Eps.append(np.abs(Th))
            Vs.append(U + Th)
        B = np.zeros((G + 1, n, n))
        B[G] = np.eye(n)
        for b in range(G - 1, -1, -1):
            B[b] = B[b + 1] @ Us[b]
        X = np.zeros((G + 1, n, n))
        D0 = delta_recursion(Us, Eps, B, X, 0.0)
        for b in range(G):
            Vn, Pn = np.eye(n), np.eye(n)
            for a in range(b, G):
                Vn, Pn = Vs[a] @ Vn, Us[a] @ Pn
            Db = X[b] - np.abs(B[b])
            gap = np.abs(Vn - Pn) - Db
            miss += int((gap > 1e-9 * np.abs(Pn)).sum())
            worst = max(worst, float(np.max(np.abs(Vn - Pn) / np.maximum(Db, 1e-300))))
    print(f"entries of |V - P| above the bound: {miss}; largest ratio of |V - P| to the bound {worst:.3f}")
    if miss:
        fail("the composition bound misses an entry")
    print("PASS")


def cmd_z1(orbit, flt, ftorbit, gdir, cdir, G, nc, k1, sdir, out):
    """The parts of Z1 for the reduced system on degrees <= k1, with the class of each: the entrywise propagator error of the half
    echo D = sum_a |P(G,a+1)| E'_a |P(a,0)| (first order; E'_a the group's rounding and Taylor bound plus the rounding of the chain),
    the residual of the float inverse, the rows above k1, and, as estimates, what the cut at n_c discards and the tail above k1
    (the comparison flow of cone_majorant.py on the float64 orbit `ftorbit`)."""
    from cone_majorant import Ellipse, Majorant, schedule
    t0 = time.time()
    tg = tangent_class()(orbit, flt, 0.22, nc)
    N, T = tg.b.N, tg.T
    J, rs, km0 = weights(N)
    n2 = 2 * N
    Us, Es, info = load_groups(gdir, G)
    F, B = (np.load(os.path.join(cdir, f"{x}.npy"), mmap_mode="r") for x in ("F", "B"))
    vc, psi = end_vectors(tg, k1, N)
    idx, A, Mst = bordered_inverse(np.asarray(F[G]), vc, psi, k1, N, rs, J)
    AA = np.abs(A)
    g2 = gam(n2)
    ri = rs[idx]
    Eps = [(Es[a] + g2 * np.abs(Us[a])) * (1 + 4 * g2) for a in range(G)]
    X = np.lib.format.open_memmap(os.path.join(cdir, "X.npy"), mode="w+", dtype=np.float64, shape=(G + 1, n2, n2))
    D = delta_recursion(Us, Eps, B, X, g2)
    X.flush()
    print(f"the composition bound Delta(G, b): {time.time() - t0:.0f} s", flush=True)
    comp = np.zeros((len(idx) + 1, len(idx)))
    Jr = (J * rs)[idx, None]
    Ai, Aab = A[:, :-1], np.abs(A[:, :-1])
    for a in range(G):
        Ba1 = np.asarray(B[a + 1])
        Dl1 = np.asarray(X[a + 1]) - np.abs(Ba1)
        L = np.abs(Ai @ (Jr * Ba1[idx])) + Aab @ (Jr * Dl1[idx])
        comp += (L @ Eps[a]) @ (np.abs(np.asarray(F[a])[:, idx]) / ri[None, :])
    D *= 1 + 1e-9
    comp *= 1 + 1e-9
    print(f"and the composed sum: {time.time() - t0:.0f} s", flush=True)
    Ds = D * rs[:, None] / rs[None, :]
    rnd = (AA[:, :-1] @ Ds[np.ix_(idx, idx)]).sum(0)
    Mf = np.zeros((len(idx) + 1,) * 2)
    Mf[:-1, :-1] = Mst[np.ix_(idx, idx)] - np.eye(len(idx))
    Mf[:-1, -1], Mf[-1, :-1] = vc[idx], psi[idx]
    AM = A @ Mf
    invres = (np.abs(np.eye(len(idx) + 1) - AM) + gam(len(idx) + 1) * (AA @ np.abs(Mf))).sum(0)[:-1]
    rest = np.ones(n2, bool)
    rest[idx] = False
    row = np.abs(Mst[np.ix_(rest, idx)]).sum(0) + Ds[np.ix_(rest, idx)].sum(0)
    rel = float((Ds.sum(0) / np.abs(Mst).sum(0))[:k1 + 1].max())
    mm = np.arange(N)
    kap = 2 * np.exp(-mm * (0.22 - 0.215)) * 0.5 * (1 + np.exp(-2 * mm * 0.215))
    kap[0] = 1.0
    kk = np.r_[kap[:k1 + 1], kap[:k1 + 1]]
    # the cut at degree n_c and the tail above k1 as in cone_linear.py, with the windows being the groups
    maj = Majorant(ftorbit, 0.22, G)
    big = tangent_class()(orbit, flt, 0.22, nc + 60)
    Nb = big.b.N
    hi = np.r_[np.arange(N, Nb), Nb + np.arange(N, Nb)]
    lo = np.r_[np.arange(N), Nb + np.arange(N)]
    P0 = maj.edge([nc + 1], 0.22, 0.22)
    marks = [0, G // 4, G // 2, 3 * G // 4, G - max(G // 10, 1)]
    gr = [np.log(maj.run(P0, w * T / G, T, max(int((G - w) * 8), 8), False, maj.E.g1)[0].max()) for w in marks]
    cutv = np.zeros(n2)
    for w in range(G):
        if w % 5 == 2 or w == 0:
            push = np.abs(big.DN(big.data((w + 0.5) * T / G))[np.ix_(hi, lo)]).sum(axis=0)
        cutv += np.exp(np.interp(w, marks, gr)) * (T / G) * (push @ np.abs(np.asarray(F[w])))
    cs = cutv / rs
    out_ = (AA[:, :-1] @ kk).sum() * cs[idx]
    eta0 = schedule(0.22, T, maj.E.sc, maj.E.h)[1][0]
    g10 = Ellipse(tg.C.sa, tg.C.sb, eta0).g1
    edge = maj.edge([k1 + 1], 0.215, eta0)
    chi_ = maj.run(edge, 0, T, 560, True, g10)[0].max()
    ksum = 2 * np.exp(-(k1 + 1) * 0.005) / (1 - np.exp(-0.005))
    tail = chi_ * ((AA[:, :-1] @ kk).sum() + 2 * ksum) + AA[:, -1].sum() * 2 * np.exp(-(k1 + 1) * 0.215)
    z_abs = (rnd + invres + row).max()
    z_comp = (comp.sum(0) + invres + row).max()
    r = dict(G=G, nc=nc, k1=k1, norm_A=float(AA.sum(0).max()), rounding_abs=float(rnd.max()), composed=float(comp.sum(0).max()),
             inverse_residual=float(invres.max()), rows=float(row.max()), outside=float(out_.max()), tail=float(tail),
             Z1_admissible_abs=float(z_abs), Z1_admissible_composed=float(z_comp),
             Z1_with_estimates_abs=float(max(z_abs + out_.max(), tail)), Z1_with_estimates_composed=float(max(z_comp + out_.max(), tail)),
             relative_D_over_M=rel, growth_marks=[float(g) for g in gr],
             classes=dict(rounding_abs="bound with a margin (composition of the proof, no directed rounding)", composed="bound with a margin (same)",
                          inverse_residual="bound with a margin", rows="first-order bound with a margin",
                          outside="estimate (float64 comparison flow and push)", tail="estimate (float64 comparison flow)"),
             seconds=time.time() - t0)
    print(json.dumps(r, indent=1))
    with open(out, "w") as f:
        json.dump(r, f, indent=1)
    return r


REF_MULT = [64392.16361, 878.33579, 72.44322, 3.68574, 1.0]


def cmd_mult(orbit, flt, gdir, cdir, G, nc, out):
    """The largest multipliers of J U(G, 0) against those of the float64 orbit (notes/SECOND_EXISTENCE_D4.md section 3): a
    wrong or missing group changes them. `--mutate=dropgroup` leaves group G // 3 out of the product and must exit 1."""
    tg = tangent_class()(orbit, flt, 0.22, nc)
    N = tg.b.N
    J, rs, km = weights(N)
    F, B = (np.load(os.path.join(cdir, f"{x}.npy"), mmap_mode="r") for x in ("F", "B"))
    U = np.asarray(F[G])
    if MUT == "dropgroup":
        c = G // 3
        U = np.asarray(B[c + 1]) @ np.asarray(F[c])
    Mst = (J[:, None] * U) * rs[:, None] / rs[None, :]
    ev = np.linalg.eigvals(Mst)
    ev = np.abs(ev[np.argsort(-np.abs(ev))])[:5]
    dev = float(np.max(np.abs(ev / REF_MULT - 1)))
    ok = dev < 1e-4
    print("multipliers " + " ".join(f"{e:.6f}" for e in ev) + f"; largest relative difference from the float64 orbit's {dev:.2e}")
    with open(out, "w") as f:
        json.dump(dict(multipliers=[float(e) for e in ev], ref=REF_MULT, relative_difference=dev, ok=bool(ok)), f, indent=1)
    if not ok:
        fail("the multipliers of the half-echo map are not those of the orbit")
    print("PASS")


def cmd_scheck(orbit, flt, gdir, cdir, G, nc, k1, sdir):
    """S by its definition, formed with the chain P(c, b) built from the left, for a few c, against the sweep's sums."""
    tg = tangent_class()(orbit, flt, 0.22, nc)
    N = tg.b.N
    J, rs, km0 = weights(N)
    Us, Es, info = load_groups(gdir, G)
    F, B = (np.load(os.path.join(cdir, f"{x}.npy"), mmap_mode="r") for x in ("F", "B"))
    idx = np.r_[np.arange(k1 + 1), N + np.arange(k1 + 1)]
    km = np.r_[km0[:k1 + 1], km0[:k1 + 1]]
    A = np.load(os.path.join(sdir, "A.npy"))
    ri = rs[idx]
    lam = sum(np.load(os.path.join(sdir, f"s{b:03d}.npz"))["lam"] for b in range(G))
    if MUT == "halved":
        lam = lam / 2
    with open(os.path.join(sdir, "S.json")) as f:
        worst = json.load(f)["worst_c"]
    res = []
    for c in sorted({worst, 0, G // 2, G - 1}):
        left = rs[:, None] * np.asarray(F[c])[:, idx] / ri[None, :]
        tot = 0.0
        P = np.eye(Us[0].shape[0])
        for b in range(c, -1, -1):
            if b < c:
                P = P @ Us[b]
            if b == 0:
                comps = A[:-1, :-1]
            else:
                comps = A[:-1, :-1] @ ((J * rs)[idx, None] * np.asarray(B[b])[np.ix_(idx, idx)] / ri[None, :])
            K = left @ comps
            if 1 <= b <= c:
                K = K - rs[:, None] * P[:, idx] / ri[None, :]
            tot += np.abs(K).sum(0) @ km
        for b in range(c + 1, G):
            comps = A[:-1, :-1] @ ((J * rs)[idx, None] * np.asarray(B[b])[np.ix_(idx, idx)] / ri[None, :])
            tot += np.abs(left @ comps).sum(0) @ km
        res.append((c, float(tot), float(lam[c])))
        print(f"c {c}: by the definition {tot:.6e}, by the sweep {lam[c]:.6e}, relative difference {abs(tot / lam[c] - 1):.1e}", flush=True)
    d = max(abs(t / l - 1) for c, t, l in res)
    with open(os.path.join(sdir, "scheck.json"), "w") as f:
        json.dump(dict(samples=res, largest_relative_difference=d, ok=bool(d < 1e-8)), f, indent=1)
    if d >= 1e-8:
        fail("the sweep and the definition differ")
    print("PASS")


def cmd_interp(files, out, expect="above"):
    """One group's map made with different numbers of interpolation nodes of B in the time (`group --times 8, 14, 20`, files given
    in that order): the largest difference of two maps in the weights of the norm, against the same norm of the group's rounding bound D.
    `ratio` is the largest difference over that norm: the factor that the group bounds would have to grow by to cover the differences
    (an estimate from one group), and `close` scales Z1 by it. `--expect above` (the default) exits 1 when the bound covers the
    differences (`--mutate=same` compares a file with itself and must exit 1), as for files made by float64 DN: the noise is there.
    `--expect below` exits 1 when it does not: the differences of files made with DN in double-double and the cut 1e-30
    (`group --dd --cut 1e-30`) must fall below the bound, and those of the same run with the cut 1e-13 must make it exit 1."""
    N = np.load(files[0])["U"].shape[0] // 2
    J, rs, km = weights(N)
    nrm = lambda M: float((np.abs(M) * rs[:, None] / rs[None, :]).sum(0).max())
    Ms = [np.load(f) for f in files]
    if MUT == "same":
        Ms = [Ms[0]] * len(Ms)
    d = [nrm(Ms[i]["U"] - Ms[j]["U"]) for i in range(len(Ms)) for j in range(i + 1, len(Ms))]
    Dn = max(nrm(m["D"]) for m in Ms)
    r = dict(files=[os.path.basename(os.path.dirname(f)) + "/" + os.path.basename(f) for f in files], differences=d, largest_difference=max(d),
             norm_D=Dn, ratio=max(d) / Dn, norm_U=nrm(Ms[0]["U"]), expect=expect, cls="estimate: the noise is measured on one group")
    print(json.dumps(r))
    with open(out, "w") as f:
        json.dump(r, f, indent=1)
    if expect == "above" and r["ratio"] <= 1:
        fail("the node-count differences are inside the bound: the control for the noise did not see noise")
    if expect == "below" and r["ratio"] > 1:
        fail(f"the node-count differences are above the bound by the factor {r['ratio']:.0f}")
    print(f"the differences are {'above' if r['ratio'] > 1 else 'below'} the bound by the factor", f"{r['ratio']:.3g}" if r["ratio"] < 1 else f"{r['ratio']:.0f}")


def cmd_nodes(files, out, expect="below", bar=1e-8):
    """One group's map made with different numbers of nodes of B in the time (`group --times`), the first file the reference: the change of
    the weighted norm of U and the weighted norm of the difference over that of the reference, for each other file. `--expect below` exits 1
    unless both are at most `bar` (the maps made with fewer nodes may replace the reference); `--expect above` exits 1 unless one is over
    it (the control: too few nodes must miss). `--mutate=scale` multiplies the second map by 1 + 1e-6 and must exit 1 under `below`."""
    N = np.load(files[0])["U"].shape[0] // 2
    J, rs, km = weights(N)
    nrm = lambda M: float((np.abs(M) * rs[:, None] / rs[None, :]).sum(0).max())
    R = np.load(files[0])["U"]
    nR = nrm(R)
    rows = []
    for f in files[1:]:
        U = np.load(f)["U"]
        if MUT == "scale":
            U = U * (1 + 1e-6)
        rows.append(dict(file=os.path.basename(os.path.dirname(f)) + "/" + os.path.basename(f), norm_change=abs(nrm(U) / nR - 1),
                         difference=nrm(U - R) / nR))
    worst = max(max(r["norm_change"], r["difference"]) for r in rows)
    r = dict(reference=files[0], norm_reference=nR, rows=rows, worst=worst, bar=bar, expect=expect,
             cls="estimate: a comparison of computed maps, not a bound")
    print(json.dumps(r))
    with open(out, "w") as f:
        json.dump(r, f, indent=1)
    if expect == "below" and worst > bar:
        fail(f"a map differs from the reference by {worst:.2e} > {bar:.0e}")
    if expect == "above" and worst <= bar:
        fail(f"no map differs from the reference by more than {bar:.0e} (largest {worst:.2e})")
    print("PASS", f"largest {worst:.2e}")


def t_part(G, L, K2, tlog):
    """K2 with the part from the change of T (notes/SECOND_EXISTENCE_PROOF_STEPS.md section 7): K2 + 2 c_T L, c_T = c_D + b c_conv, from
    exgaps_tpart.py's c_D and c_conv (float64 with a closed-form tail: estimates). b is either ln L / tau_g (an estimate, the growth rate of
    the majorant) or the enclosure b_enc of exrig_tpart.py, read from its log `tlog` (the line 'at x = 1 largest ...'). The third term
    (X2 dT dT', 1e-9 of K2 in the note's table) is left out. Returns a dict."""
    import exgaps_tpart as et
    dl, _ = et.growth(G)
    eta_m = et.ETA_STAR + dl
    cd, _ = et.c_D(et.ETA_STAR, eta_m)
    cc = float(et.c_conv(et.ETA_STAR, eta_m))
    b_est = float(np.log(L) / (et.T_HALF / G))
    mo = re.search(r"at x = 1 largest ([0-9.e+-]+)", open(tlog).read())
    if not mo:
        fail("no enclosure of b in " + tlog)
    b_enc = float(mo.group(1))
    tw = 0.0 if MUT == "nottpart" else 1.0
    out = dict(c_D=float(cd), c_conv=cc, b_est=b_est, b_enc=b_enc)
    for k, b in (("est", b_est), ("enc", b_enc)):
        out["c_T_" + k] = float(cd) + b * cc
        out["K2_" + k] = K2 + tw * 2 * (float(cd) + b * cc) * L
    return out


def cmd_close(sjson, zjson, schk, mjson, ball, defect, G, T, out, csvout=None, ijson=None, tlog=None, xjson=None):
    """4 S^2 K2 eps <= 1 and Z1 < 1 with every entry's class. eps is the largest residual of the orbit's windows (ball arithmetic,
    data/exist2_defect.csv) times the group's length times L; L and K2 = 2 L / rho come from cone_ball.py's log (float64: an estimate),
    and K2 gets the part from the change of T (t_part). It passes only when 4 S^2 K2 eps <= 1 with b enclosed and S plus its margin.
    Exit 1 when the test fails or a consistency check (multipliers, S against its definition) does not hold.
    `--mutate=orbit` takes the defect of the float64 orbit (its distance from the certified one, 5.5e-7) for the residual.
    Without `xjson` (the output of `extra`) S leaves out the degrees above k1 of the inverse, the phase row's column, the time row and the
    factor 1 / (1 - Z) of the inequality of notes/SECOND_EXISTENCE_D4_matrix.md section 8; with it the last test is made with them."""
    with open(sjson) as f:
        Sj = json.load(f)
    with open(zjson) as f:
        Zj = json.load(f)
    with open(schk) as f:
        Cj = json.load(f)
    with open(mjson) as f:
        Mj = json.load(f)
    txt = open(ball).read()
    mo = re.search(r"ball of radius ([0-9.e+-]+) closes on every group; largest L ([0-9.e+-]+) .*K2 = 2 L / rho ([0-9.e+-]+)", txt)
    if not mo:
        fail("no closing ball in the log of cone_ball.py")
    rho, L, K2 = (float(mo.group(i)) for i in (1, 2, 3))
    with open(defect) as f:
        rows = list(csv.DictReader(f))
    res = max(float(r["residual_q"]) + float(r["residual_W"]) for r in rows)
    if MUT == "orbit":
        res = 5.45e-7
    eps = res * (T / G) * L
    S_est, S_adm = Sj["S_float"], Sj["S_plus_margin"]
    if MUT == "halved":
        S_est, S_adm = S_est / 2, S_adm / 2
    consistent = Cj["ok"] and abs(S_est / Sj["S_float"] - 1) < 1e-8
    eta_S = 0.3 if MUT == "eta" else Sj.get("eta_S")
    eta_m = ETA_STAR + DELTA_280 * 280 / G
    eta_ok = eta_S is not None and eta_S <= eta_m + 1e-12 and eta_S <= 0.22
    S_rows = Sj.get("S_rows_plus_margin")
    t_rows = None if S_rows is None else 4 * S_rows ** 2 * K2 * eps
    t_est = 4 * S_est ** 2 * K2 * eps
    t_adm = 4 * S_adm ** 2 * K2 * eps
    tp = t_part(G, L, K2, tlog)
    K2b = dict(est=tp["K2_est"], enc=tp["K2_enc"])
    tt = {(k, sn): 4 * Sv ** 2 * K2b[k] * eps for k in K2b for sn, Sv in (("S float", S_est), ("S + margin", S_adm))}
    ref = {140: None, 280: (3.52e11, 8.69e12)}.get(G)
    tp_ok = ref is None or all(abs(K2b[k] / r - 1) < 0.01 for k, r in zip(("est", "enc"), ref))
    ball_ok = 2 * S_adm * eps <= rho
    z_adm, z_est = Zj["Z1_admissible_composed"], Zj["Z1_with_estimates_composed"]
    S_ext = t_ext = None
    if xjson:
        with open(xjson) as f:
            Xj = json.load(f)
        ehi = max(max(v["all"] for v in Xj["defect"]["k1"]["blocks"].values()), Xj["defect"]["k1"]["time_row"])
        add = max(r["hi"] + r["psi_ext"] for r in Xj["rows"])
        t_all = max(r["T_ext"] for r in Xj["rows"])
        S_ext = max(S_adm + add, t_all) / (1 - ehi)
        t_ext = 4 * S_ext ** 2 * K2b["enc"] * eps
    ratio = None
    if ijson:
        with open(ijson) as f:
            ratio = json.load(f)["ratio"]
    z_adm_abs, z_est_abs = Zj["Z1_admissible_abs"], Zj["Z1_with_estimates_abs"]
    rows_out = [
        ("eps", f"{eps:.3e}", "residual (ball arithmetic) x group length x L (estimate): so an estimate"),
        ("residual", f"{res:.3e}", "ball arithmetic (exist2_defect.csv, q plus W, largest window)"),
        ("L", f"{L:.4e}", "estimate (float64, cone_ball.py)"),
        ("rho", f"{rho:.2e}", "estimate (float64)"),
        ("K2 = 2 L / rho (without the part from the change of T)", f"{K2:.3e}", "estimate"),
        ("c_D, c_conv", f"{tp['c_D']:.4e}, {tp['c_conv']:.4e}", "estimate (exgaps_tpart.py: float64, closed-form tail)"),
        ("b estimated = ln L / tau_g", f"{tp['b_est']:.4e}", "estimate, not a bound"),
        ("b enclosed (exrig_tpart.py)", f"{tp['b_enc']:.6e}", "bound, conditional on the reading of Lemma 2 and 3 (notes section 7.1)"),
        ("K2 with the T part, b estimated", f"{K2b['est']:.3e}", "estimate"),
        ("K2 with the T part, b enclosed", f"{K2b['enc']:.3e}", "estimate (L is an estimate)"),
        ("K2 with the T part against the note's table", str(tp_ok), "consistency check (1%)"),
        *[(f"4 S^2 K2 eps, T part, b {k}, {sn}", f"{v:.3e}", "estimate") for (k, sn), v in [((k2, sn2), tt[(k2, sn2)])
                                                                                      for k2 in ("est", "enc") for sn2 in ("S float", "S + margin")]],
        *([("S with the degrees k1 to n_c, the psi column, the T row and 1/(1 - Z)", f"{S_ext:.4e}",
            f"estimate: S + margin plus the largest hi + psi of the blocks in {xjson}; the time row {t_all:.3e}; Z = {ehi:.2e}, the defect "
            "after the propagation; the degrees above n_c are not in it"),
           ("4 S^2 K2 eps with them, T part, b enclosed", f"{t_ext:.3e}", "estimate")] if xjson else
          [("S leaves out", "the degrees above k1, the psi column, the T row, the defect Z", "not covered (`extra` measures them)")]),
        ("eta_S, eta_m (G groups), eta of eps", f"{eta_S}, {eta_m:.7f}, 0.22", "S's data class must lie in the ellipse of L's output "
         "(eta_S <= eta_m, K2 = 2 L / rho) and in that of eps (cone_defect.py: sup on E_0.22): " + str(eta_ok)),
        *([("S with the smaller row bounds, + margin", f"{S_rows:.4e}", "estimate (l-infinity and l2 bound per row, cone_rows.py)"),
           ("4 S^2 K2 eps, S of the row bounds + margin (K2 without the T part)", f"{t_rows:.3e}", "estimate")] if S_rows else []),
        ("S float", f"{S_est:.4e}", "estimate"),
        ("S + rounding margin", f"{S_adm:.4e}", "bound with a margin (first order)"),
        ("4 S^2 K2 eps, S float", f"{t_est:.3e}", "estimate"),
        ("4 S^2 K2 eps, S + margin", f"{t_adm:.3e}", "estimate (K2 and L are estimates)"),
        ("2 S eps <= rho", str(ball_ok), "estimate"),
        ("Z1 composed, admissible parts", f"{z_adm:.3e}", "bound with a margin (rounding, composed, inverse residual, rows)"),
        ("Z1 composed, with cut and tail", f"{z_est:.3e}", "parts flagged estimate in z1.json are in it"),
        ("Z1 absolute values first, admissible", f"{z_adm_abs:.3e}", "bound with a margin"),
        ("Z1 absolute values first, with cut and tail", f"{z_est_abs:.3e}", "estimate"),
        *([("Z1 composed scaled by the node-count noise / D", f"{z_adm * ratio:.3e}",
            f"estimate: every group's bound taken {ratio:.0f} times larger (measured on group 275)"),
           ("Z1 absolute values first, scaled the same way", f"{z_adm_abs * ratio:.3e}", "estimate")] if ratio else []),
        ("multipliers match the float64 orbit's", str(Mj["ok"]), "consistency check"),
        ("S against its definition", str(Cj["ok"]) + f" ({Cj['largest_relative_difference']:.1e})", "consistency check"),
    ]
    for r in rows_out:
        print(f"{r[0]:<46}{r[1]:<14}{r[2]}")
    t_enc = tt[("enc", "S + margin")]
    reasons = [m for ok, m in (
        (t_enc <= 1, f"4 S^2 K2 eps = {t_enc:.3g} > 1 with the T part, b enclosed, S + margin"),
        (t_ext is None or t_ext <= 1, "4 S^2 K2 eps = " + (f"{t_ext:.3g}" if t_ext else "") + " > 1 with the parts of the inverse that S leaves out"),
        (tp_ok, "K2 with the T part does not reproduce the note's table"),
        (eta_ok, f"the data class of S (eta_S = {eta_S}) is not inside the ellipses of L ({eta_m:.7f}) and of eps (0.22)"),
        (ball_ok, "2 S eps > rho"), (z_est < 1 and z_adm < 1, "Z1 >= 1"),
        (ratio is None or z_adm * ratio < 1, "Z1 with the node-count noise >= 1"),
        (Mj["ok"], "the multipliers do not match the float64 orbit's"), (consistent, "S does not match its definition")) if not ok]
    passes = not reasons
    verdict = dict(eps=eps, L=L, rho=rho, K2=K2, S_float=S_est, S_plus_margin=S_adm, test_float=t_est, test_margin=t_adm,
                   tpart=tp, test_tpart={f"{k} {sn}": v for (k, sn), v in tt.items()}, test_tpart_enclosed_margin=t_enc,
                   factor_below_1=1 / t_adm if t_adm else None, Z1_admissible=z_adm, Z1_with_estimates=z_est,
                   admissible_entries_only=False, passes_with_estimates=passes,
                   why_not_admissible="K2 and L are float64 estimates, the cut and the tail are estimates, the interpolation of B in the "
                   "time and the float64 evaluation of B are in no bound" + ("" if xjson else "; S leaves out the degrees above k1, the psi column, the "
                   "T row and 1/(1 - Z) of the inverse"), S_with_all_parts=S_ext, test_with_all_parts=t_ext, rows=rows_out)
    with open(out, "w") as f:
        json.dump(verdict, f, indent=1)
    if csvout and not MUT:
        with open(csvout, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["entry", "value", "class"])
            w.writerows(rows_out)
    if not passes:
        for m in reasons:
            print("  reason:", m)
        fail("the closing test does not hold")
    print("PASS (with estimates flagged above; it is not a proof)")


def cmd_cost(logs, gdir, out):
    """data/exist2_matrix_cost.csv: the timing lines of cone_pilot.py's logs (one substep at full size) and, when `gdir` holds group
    files, the measured seconds of each group (`group`'s json), with the sums in CPU hours. Exit 1 when a log has no timing line."""
    rows = []
    pat = re.compile(r"one substep: order (\d+), (\d+) matrix products, ([0-9.]+) s of CPU .*?relative error bound of its columns "
                     r"([0-9.e+-]+); peak memory ([0-9.]+) GB")
    for lf in logs:
        txt = open(lf).read()
        m = pat.search(txt)
        if not m:
            fail("no timing line in " + lf)
        hh = re.search(r"all 280 windows of 4 substeps: ([0-9.]+) CPU hours", txt)
        nc = re.search(r"nc(\d+)", os.path.basename(lf))
        rows.append(dict(kind="substep", source=os.path.basename(lf), nc=int(nc.group(1)) if nc else "", seconds=float(m.group(3)),
                         order=int(m.group(1)), products=int(m.group(2)), error_bound=m.group(4), peak_gb=float(m.group(5)),
                         cpu_hours_280_windows_4_substeps=hh.group(1) if hh else ""))
    if gdir and os.path.isdir(gdir):
        tot = 0.0
        for fn in sorted(os.listdir(gdir)):
            if fn.endswith(".json"):
                with open(os.path.join(gdir, fn)) as f:
                    j = json.load(f)
                tot += j["seconds"]
                rows.append(dict(kind="group", source=fn, nc=j["nc"], seconds=j["seconds"], order=j["KT"], products="",
                                 error_bound=f"{j['maxD']:.3e}", peak_gb="", cpu_hours_280_windows_4_substeps=""))
        rows.append(dict(kind="groups_total", source=gdir and os.path.basename(gdir), nc="", seconds=tot, order="", products="",
                         error_bound="", peak_gb="", cpu_hours_280_windows_4_substeps=round(tot / 3600, 1)))
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} rows to {out}")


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
    ap.add_argument("--cut", type=float, default=1e-13, help="group: the relative cut of the coefficient functions of B")
    ap.add_argument("--dd", action="store_true", help="group: DN in double-double (cone_dd.py), rounded once to float64")
    ap.add_argument("--ft", help="the float64 orbit of cone_orbit.py for the comparison flow (the same file as --float)")
    ap.add_argument("--csv", help="ssum: data/exist2_matrix_S.csv; close: data/exist2_matrix_close.csv")
    ap.add_argument("--interp", help="the output of `interp`, for `close`")
    ap.add_argument("--bar", type=float, default=1e-8, help="nodes: the relative bar")
    ap.add_argument("--expect", choices=["above", "below"], default="above", help="interp: exit 1 unless the differences are above (float64 DN) or below the bound")
    ap.add_argument("--mult", help="the output of `mult`")
    ap.add_argument("--ball", help="the log of cone_ball.py for 280 groups")
    ap.add_argument("--tlog", help="close: the log of exrig_tpart.py, for the enclosed b")
    ap.add_argument("--defect", default=os.path.join(HERE, "data", "exist2_defect.csv"))
    ap.add_argument("--T", type=float, default=1.3044723718250877)
    ap.add_argument("--gdir")
    ap.add_argument("--cdir")
    ap.add_argument("--k1", type=int, default=400)
    ap.add_argument("--extra", help="close: the output of `extra`")
    ap.add_argument("--cs", default="253", help="extra: the output blocks, as c1,c2,...")
    ap.add_argument("--procs", type=int, default=10)
    a = ap.parse_args()
    if a.cmd == "orbit":
        cmd_orbit(a.out, a.keep)
    elif a.cmd == "group":
        cmd_group(a.orbit, a.flt, a.c, a.G, a.nc, a.NS, a.times, a.out, a.cut, a.dd)
    elif a.cmd == "gcheck":
        cmd_gcheck(a.orbit, a.flt, a.nc)
    elif a.cmd == "chain":
        cmd_chain(a.gdir, a.cdir, a.G)
    elif a.cmd == "sweep":
        cmd_sweep(a.orbit, a.flt, a.gdir, a.cdir, a.G, a.nc, a.k1, a.procs, a.out)
    elif a.cmd == "mult":
        cmd_mult(a.orbit, a.flt, a.gdir, a.cdir, a.G, a.nc, a.out)
    elif a.cmd == "scheck":
        cmd_scheck(a.orbit, a.flt, a.gdir, a.cdir, a.G, a.nc, a.k1, a.out)
    elif a.cmd == "close":
        cmd_close(a.out + "/S.json", a.out + "/z1.json", a.out + "/scheck.json", a.mult, a.ball, a.defect, a.G, a.T, a.out + "/close.json", a.csv, a.interp, a.tlog, a.extra)
    elif a.cmd == "z1":
        cmd_z1(a.orbit, a.flt, a.ft, a.gdir, a.cdir, a.G, a.nc, a.k1, a.out, a.out + "/z1.json")
    elif a.cmd == "ssum":
        cmd_ssum(a.orbit, a.flt, a.gdir, a.cdir, a.G, a.nc, a.k1, a.out, a.csv)
    elif a.cmd == "nodes":
        cmd_nodes(a.files, a.out, a.expect, a.bar)
    elif a.cmd == "interp":
        cmd_interp(a.files, a.out, a.expect)
    elif a.cmd == "ztest":
        cmd_ztest()
    elif a.cmd == "stest":
        cmd_stest(a.out)
    elif a.cmd == "xtest":
        cmd_xtest()
    elif a.cmd == "extra":
        cmd_extra(a.orbit, a.flt, a.gdir, a.cdir, a.G, a.nc, a.k1, [int(x) for x in a.cs.split(",")], a.out)
    elif a.cmd == "cost":
        cmd_cost(a.files, a.gdir, a.out)
    elif a.cmd == "check":
        cmd_check(a.orbit, a.flt)
    else:
        fail("unknown command " + a.cmd)


if __name__ == "__main__":
    main()
