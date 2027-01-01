"""The comparison flow that bounds, in Hernanz's proof of solution 1 (technical report, 22 December 2026, his Lemmas 19 and
20 and Appendix A), what a linearized light-ray flow does to a function of which only the sizes on the sets xi E are known.
Here for any orbit of cone_orbit.py at D = 4, in float64 without rounding bounds: numerical evidence, not a proof.

E = E_eta is the ellipse with the foci s_a, s_b of the orbit, 0 <= xi <= 1 the gauge, and the profile of f is p_f(xi) = sup
of |f| on xi E. Every coefficient of DN along the orbit is replaced by its profile, every averaging operator A_k by
xi^-(k+1) int_0^xi t^k p dt, every sign by +. The transport becomes P(xi) -> e^-t P(d(xi)), 1 - d = (1 - xi)(1 - eps), eps =
(1 - e^-t) g1, g1 the gauge of s = 1: the edge xi = 1 is carried inward. Two kinds of start:
  one       the profile 1 (any data bounded by 1), on the fixed ellipse eta_a
  edge(m)   T_m / cosh(m eta_star): 2 exp(-m (eta_star - eta_xi)), on ellipses that grow from eta_0 to eta_a in half an echo

    python3 cone_majorant.py ORBIT.npz [--eta_star 0.215] [--eta_a 0.22] [--m 100,200,300] [--grid 400] [--steps 560]
                             [--windows 70] [--csv OUT.csv] [--label 1] [--expect one=29.0,edge=10] [--mutate=NAME]

  groups    the bound L_i of the linearized flow over one of --groups shooting groups, data bounded by 1 on eta_star. It gives
            K2 = 2 L / rho, the change of the derivative on a ball of radius rho (his text: L is several hundred for
            solution 1 and 35 groups, and rho = 1e-5)

`data/exist2_majorant.csv` holds its rows for solutions 1 and 2 (`--m 200,300,350,400,450,500,600 --groups 35,140`).

Prints ln of the growth over half an echo and over its eighths. --expect compares with published numbers (within 3 %
for `one`, 1.5 in the exponent for `edge`) and exits 1 when they differ. Mutations, each of which must then exit 1:
sign (half of the terms dropped: signs kept instead of +, modeled by the coefficient of delta c' set to 0), jump (the
coefficients of solution W scaled by 1.2).
"""
import argparse
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cone_closing import cheb_coef_matrix
from cone_core import Cone


def eta_of(s, sc, h):
    """Elliptic coordinate eta of the complex points s."""
    return np.abs(np.arccosh((s - sc) / h + 0j).real)


class Ellipse:
    def __init__(self, sa, sb, eta, nth=181):
        self.sc, self.h, self.eta = (sa + sb) / 2, (sb - sa) / 2, eta
        self.th = np.linspace(0, np.pi, nth)
        self.edge = self.sc + self.h * np.cosh(eta + 1j * self.th)
        self.sbar = np.abs(self.edge).max()
        self.g1 = 1.0 / (self.sc + self.h * np.cosh(eta))

    def eta_xi(self, xi):
        """Largest elliptic coordinate on xi E."""
        return np.array([eta_of(x * self.edge, self.sc, self.h).max() if x > 0 else eta_of(np.array([0j]), self.sc, self.h)[0]
                         for x in np.atleast_1d(xi)])


def speed(eta, sc, h):
    """Rate at which the transport enlarges the ellipse (Hernanz's Eq. (24))."""
    th = np.linspace(0, np.pi, 721)
    return ((h * np.sinh(eta) * np.cosh(eta) - (1 - sc) * np.sinh(eta) * np.cos(th)) /
            (h * (np.sinh(eta) ** 2 + np.sin(th) ** 2))).min()


def schedule(eta_a, T, sc, h, n=2000):
    """eta(t) on [0, T] with eta(T) = eta_a, eta' = speed."""
    dt, e = T / n, eta_a
    out = [e]
    for _ in range(n):
        k = speed(e, sc, h)
        e -= dt * speed(e - dt / 2 * k, sc, h)
        out.append(e)
    return np.linspace(0, T, n + 1), np.array(out[::-1])


NAMES = ("Psi", "sPsi", "ch", "c", "c1", "skap", "kap", "chi", "ichi", "beta", "sbeta", "Z", "sZ", "M", "sM", "bh", "bp",
         "cp", "q2P", "sWc", "bPcZ", "PboX", "P2oX", "P2boX2")


def coefficients(C, x):
    """Nodal values of the coefficient functions of DN at the data x (D = 4), in the order of NAMES."""
    n1, s = C.n1, C.s
    f = {k: v.v for k, v in C.cone_funcs(x[:n1], x[n1:]).items()}
    q, W, Psi, ch, c, chi, beta, Z, M = (f[k] for k in ("q", "W", "Psi", "chat", "c", "chi", "beta", "Z", "M"))
    c1, kap = 1 + c, W - 2 * ch
    chih = C.A0 @ (kap * chi)
    bh = C.A1 @ (chih - 2 * beta * ch)
    bp = chih - bh - 2 * beta * ch
    cp = W * c1 - s * Psi ** 2 - ch * c1
    return np.array([Psi, s * Psi, ch, c, c1, s * kap, kap, chi, 1 / chi, beta, s * beta, Z, s * Z, M, s * M, bh, bp, cp,
                     q - 2 * Psi, s * (W - ch), beta * Psi - c1 * Z, Psi * beta / chi, Psi ** 2 / chi,
                     Psi ** 2 * beta / chi ** 2])


class Majorant:
    """B-bar on a grid of gauges, and its flow. Profiles are arrays (2, grid, columns)."""

    def __init__(self, orbit, eta_a, windows=70, shells=40, grid=400, mutate=None, per=4, upper=False):
        d = np.load(orbit)
        self.D, self.T, self.n = float(d["D"]), float(d["T"]), int(d["n"])
        assert abs(self.D - 4) < 1e-12, "the coefficient list is that of D = 4"
        C = self.C = Cone(self.D, self.n, float(d["sa"]), float(d["sb"]))
        self.E = Ellipse(C.sa, C.sb, eta_a)
        self.eta_a, self.mut = eta_a, mutate
        X, G = d["X"], d["X"].shape[0]
        self.shells = np.linspace(0.02, 1.0, shells)
        z = (self.shells[:, None] * self.E.edge[None, :] - self.E.sc) / self.E.h
        ac = np.arccosh(z + 0j)
        V = np.cosh(np.arange(self.n + 1)[:, None, None] * ac[None])
        Cm = cheb_coef_matrix(self.n)
        self.times = (np.arange(windows * per) + 0.5) * self.T / (windows * per)
        prof = []
        self.coef_max = 0.0
        for t in self.times:
            j = int(t / (self.T / G))
            y = C.flow(X[j], t - j * self.T / G, 0.003)
            if mutate == "jump":
                y = np.r_[y[:C.n1], 1.2 * y[C.n1:]]
            f = coefficients(C, y)
            co = f @ Cm.T
            co[np.abs(co) < 1e-12 * np.abs(co).max(axis=1, keepdims=True)] = 0.0
            self.coef_max = max(self.coef_max, np.abs(co[:, -8:]).max())
            v = np.abs(np.tensordot(co, V, axes=(1, 0))).max(axis=2)
            prof.append(np.maximum.accumulate(v, axis=1))
        self.prof = np.array(prof)                                       # (time, function, shell)
        g = np.r_[np.linspace(0, 0.9, grid // 2, endpoint=False), 1 - 0.1 * np.geomspace(1, 1e-5, grid - grid // 2 - 1), 1.0]
        self.g = g
        self.dg = np.diff(g)
        if upper:                            # each coefficient at the next shell outward, the largest of neighboring times
            i = np.minimum(np.searchsorted(self.shells, g - 1e-12), shells - 1)
            p = np.maximum(np.maximum(np.r_[self.prof[1:], self.prof[-1:]], np.r_[self.prof[:1], self.prof[:-1]]), self.prof)
            self.on = p[:, :, i]
        else:
            self.on = np.array([[np.interp(g, self.shells, p) for p in row] for row in self.prof])

    def coef(self, t):
        i = min(max(np.searchsorted(self.times, t) - 1, 0), len(self.times) - 2)
        w = np.clip((t - self.times[i]) / (self.times[i + 1] - self.times[i]), 0, 1)
        return dict(zip(NAMES, (1 - w) * self.on[i] + w * self.on[i + 1]))

    def cum(self, f):
        """int_0^xi f dt on the grid, trapezoid."""
        out = np.zeros_like(f)
        np.cumsum(0.5 * (f[1:] + f[:-1]) * self.dg[:, None], axis=0, out=out[1:])
        return out

    def A(self, k, p):
        g = self.g[:, None]
        r = self.cum(g ** k * p)
        out = np.empty_like(p)
        out[1:] = r[1:] / g[1:] ** (k + 1)
        out[0] = p[0] / (k + 1)
        return out

    def volterra(self, k, f, gc):
        """y = A_k [f + gc y], gc = O(xi): Y = xi^(k+1) y solves Y' = xi^k f + (gc / xi) Y."""
        g = self.g[:, None]
        r = np.empty_like(self.g)
        r[1:] = gc[1:] / self.g[1:]
        r[0] = r[1]
        e = np.zeros_like(self.g)
        np.cumsum(0.5 * (r[1:] + r[:-1]) * self.dg, out=e[1:])
        Y = np.exp(e)[:, None] * self.cum(np.exp(-e)[:, None] * g ** k * f)
        out = np.empty_like(f)
        out[1:] = Y[1:] / g[1:] ** (k + 1)
        out[0] = f[0] / (k + 1)
        return out

    def B(self, t, P):
        c = {k: v[:, None] for k, v in self.coef(t).items()}
        dq, dW = P
        s0 = self.E.sbar
        dPsi = self.A(1, dq)
        dch = self.volterra(1, c["c1"] * dW + 2 * c["sPsi"] * dPsi, c["skap"][:, 0])
        dchi = c["chi"] * s0 * self.cum(dW + 2 * dch)
        db = self.volterra(0, dchi + 2 * c["sbeta"] * dch, 2 * c["c"][:, 0])
        y = c["Psi"] * db + c["beta"] * dPsi + c["sZ"] * dch
        dZ = self.volterra(0, y, c["c"][:, 0])
        dF = 2 * c["PboX"] * dPsi + c["P2oX"] * db + c["P2boX2"] * dchi
        dM = self.volterra(2, dF + c["sM"] * dch, c["c"][:, 0])
        dchih = self.A(0, c["kap"] * dchi + c["chi"] * (dW + 2 * dch))
        two = 2 * c["ch"] * db + 2 * c["beta"] * dch
        dbh = self.A(1, dchih + two)
        dbp = dchih + dbh + two
        dcp = c["c1"] * (dW + dch) + c["sWc"] * dch + 2 * c["sPsi"] * dPsi
        if self.mut == "sign":
            dcp = 0 * dcp
        nq = (c["Psi"] * dbp + c["bp"] * dPsi + c["q2P"] * dbh + c["bh"] * (dq + 2 * dPsi) + c["Z"] * dcp + c["cp"] * dZ
              + c["bPcZ"] * dch + c["ch"] * (y + c["c1"] * dZ))
        nw = 2 * c["Psi"] * dZ + 2 * c["Z"] * dPsi + 2 * c["M"] * dchi + 2 * c["chi"] * dM
        return np.array([nq, nw])

    def shift(self, P, dt, g1, grow):
        """P(d(xi)), interpolated in ln P."""
        e = (1 - np.exp(-dt)) * g1
        d = self.g + (1 - self.g) * e if grow else np.maximum(self.g, e + np.exp(-dt) * self.g)
        L = np.log(np.maximum(P, 1e-300))
        i = np.clip(np.searchsorted(self.g, d, side="right") - 1, 0, len(self.g) - 2)
        w = ((d - self.g[i]) / self.dg[i])[None, :, None]
        return np.exp((1 - w) * L[:, i] + w * L[:, i + 1])

    def run(self, P, t0, t1, steps, grow, g1, source=None):
        """Flow of the profiles P from t0 to t1 (second-order splitting, no rounding bounds). Returns the end and the sup at
        each step."""
        dt = (t1 - t0) / steps
        hist = []
        src = 0.0 if source is None else source
        for j in range(steps):
            t = t0 + (j + 0.5) * dt
            Q = self.shift(P, dt / 2, g1, grow) * np.exp(-dt / 2)
            k1 = self.B(t, Q) + src
            k2 = self.B(t, Q + dt / 2 * k1) + src
            k3 = self.B(t, Q + dt / 2 * k2) + src
            k4 = self.B(t, Q + dt * k3) + src
            P = self.shift(Q + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4), dt / 2, g1, grow) * np.exp(-dt / 2)
            hist.append(P.max(axis=(0, 1)))
        return P, np.array(hist)

    def edge(self, m, eta_star, eta_0):
        """Profiles of T_m / cosh(m eta_star) on xi E_(eta_0), eta_0 <= eta_star, both components."""
        ex = Ellipse(self.C.sa, self.C.sb, eta_0).eta_xi(self.g)
        p = np.array([np.minimum(1.0, 2 * np.exp(-k * (eta_star - ex))) for k in m]).T
        return np.array([p, p])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("orbit")
    ap.add_argument("--eta_star", type=float, default=0.215)
    ap.add_argument("--eta_a", type=float, default=0.22)
    ap.add_argument("--m", default="100,200,300,400,600")
    ap.add_argument("--grid", type=int, default=400)
    ap.add_argument("--steps", type=int, default=560)
    ap.add_argument("--windows", type=int, default=70)
    ap.add_argument("--upper", action="store_true", help="coefficients rounded up to the next shell and over neighboring times")
    ap.add_argument("--groups", default="", help="numbers of shooting groups, such as 35,70")
    ap.add_argument("--label", default="")
    ap.add_argument("--csv")
    ap.add_argument("--expect")
    ap.add_argument("--mutate")
    a = ap.parse_args()
    M = Majorant(a.orbit, a.eta_a, a.windows, grid=a.grid, mutate=a.mutate, upper=a.upper)
    E = M.E
    ts, es = schedule(a.eta_a, M.T, E.sc, E.h)
    eta0 = es[0]
    print(f"T {M.T:.10f}  foci {M.C.sa:g}, {M.C.sb:g}  eta_star {a.eta_star}  eta_a {a.eta_a}  growth rate of the ellipse "
          f"{speed(a.eta_a, E.sc, E.h):.4f}  eta_0 {eta0:.5f}  g1 {E.g1:.4f}  last Chebyshev coefficients {M.coef_max:.1e}")
    one = np.ones((2, len(M.g), 1))
    P, h = M.run(one, 0, M.T, a.steps, False, E.g1)
    lo = float(np.log(P.max()))
    L = np.log(np.r_[1.0, h[:, 0]])
    qs = [L[(i + 1) * a.steps // 8] - L[i * a.steps // 8] for i in range(8)]
    print(f"one: ln growth over half an echo {lo:.2f};  over its eighths " + " ".join(f"{v:.1f}" for v in qs))
    eight = []
    for i in range(8):
        p, _ = M.run(one, i * M.T / 8, (i + 1) * M.T / 8, a.steps // 8, False, E.g1)
        eight.append(float(np.log(p.max())))
    print("one, restarted at each eighth: " + " ".join(f"{v:.1f}" for v in eight))
    gs = Ellipse(M.C.sa, M.C.sb, a.eta_star).g1
    groups = {}
    for G in [int(v) for v in a.groups.split(",") if v]:
        Lg = []
        for i in range(G):
            p, hh = M.run(one, i * M.T / G, (i + 1) * M.T / G, max(8, a.steps // G), True, gs)
            Lg.append(max(p.max(), hh.max()))
        L = max(Lg)
        groups[G] = L
        print(f"{G} groups: largest L {L:.3e} (group {int(np.argmax(Lg)) + 1}), median {np.median(Lg):.2e};  K2 = 2 L / rho at "
              f"rho = 0.1 / L: {20 * L * L:.2e}")
    ms = [int(v) for v in a.m.split(",")]
    g10 = Ellipse(M.C.sa, M.C.sb, eta0).g1
    P0 = M.edge(ms, a.eta_star, eta0)
    Pe, _ = M.run(P0, 0, M.T, a.steps, True, g10)
    end, start = Pe.max(axis=(0, 1)), P0.max(axis=(0, 1))
    rows = []
    for k, m in enumerate(ms):
        print(f"edge({m}): start {start[k]:.2e}  end {end[k]:.2e}  ln growth {np.log(end[k] / start[k]):.2f}")
        rows.append([a.label, M.T, M.n, a.grid, a.steps, a.eta_star, a.eta_a, eta0, f"{lo:.3f}", f"{max(eight):.3f}", m,
                     f"{start[k]:.4e}", f"{end[k]:.4e}", f"{np.log(end[k] / start[k]):.3f}"])
    if a.csv:
        new = not os.path.exists(a.csv)
        with open(a.csv, "a", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            if new:
                w.writerow("solution,T,n,grid,steps,eta_star,eta_a,eta_0,ln_growth_one,ln_growth_eighth,m,edge_start,edge_end,"
                           "ln_growth_edge".split(","))
            w.writerows(rows)
    if a.expect:
        e = dict(v.split("=") for v in a.expect.split(","))
        bad = []
        if "one" in e and abs(lo / float(e["one"]) - 1) > 0.03:
            bad.append(f"ln growth {lo:.2f} against {e['one']}")
        k = ms.index(300) if 300 in ms else 0
        if "edge" in e and abs(np.log(end[k] / start[k]) - float(e["edge"])) > 1.5:
            bad.append(f"ln growth at the edge {np.log(end[k] / start[k]):.2f} against {e['edge']}")
        if bad:
            print("FAIL:", "; ".join(bad))
            sys.exit(1)
        print("PASS")


if __name__ == "__main__":
    main()
