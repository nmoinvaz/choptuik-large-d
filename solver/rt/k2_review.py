"""Independent review of K2, the bound on the second derivative of the shooting map in the closing test of the second existence proof
(notes/SECOND_EXISTENCE_K2_review.md). Float64 unless a command says otherwise.

    python3 k2_review.py toy [--mutate=NAME]
    python3 k2_review.py tube --out DIR [--orbit ORBIT.npz] [--groups 140,280] [--mutate=NAME]

toy: a five-mode quadratic flow, three groups and an unknown final time. Every term of D^2 of F = (Phi_i(x_i) - x_(i+1), J Phi_tau(x_(G-1)) -
x_0, psi(x_0) - psi(xbar_0)) is assembled from the first and second variational flows and from f, and compared with central differences of
the first derivative DF computed along the map. The hand formula for row 0 is
    J [ D2Phi(h, h') + Df(Phi) DPhi h th' + Df(Phi) DPhi h' th + Df(Phi) f(Phi) th th' ].
Mutations (each must exit 1): dropc (one mixed term), dropd (the T-T term), signc (a mixed term with the wrong sign), dropb (D2Phi of the
last group), noj (no J on the T terms).

tube: the ball of the closing test against the orbit. For each group count, the comparison flow of cone_ball.py (float64, no rounding
bounds: numerical evidence) gives L and the differences of the cone functions; every coefficient profile is raised by what the
differences allow for a ball of radius r = 2 S eps (S and eps of the matrix notes), and the largest relative raise is compared with
the 1e-6 by which cone_tail.py inflates the profiles of b. Also printed: the gauge of E_eta_m in dilations of E_eta_star and the
growth of P(xi) to xi = 1, for L on E_eta_m. Checks: the raise stays below 1e-6, L equals data/exist2_ball.csv to 1e-3, every group
closes. Mutations (each must exit 1): bigball (r = rho), prof99 (profiles times 0.99).
"""
import argparse
import csv
import os
import sys
import time

import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
MUT = None
bad = []


def check(name, ok, msg=""):
    print(("ok   " if ok else "FAIL ") + name + (" " + msg if msg else ""))
    if not ok:
        bad.append(name)


class Toy:
    def __init__(self, d=5, G=3, seed=3):
        rg = np.random.default_rng(seed)
        self.d, self.G = d, G
        self.A = -np.eye(d) + 0.4 * rg.standard_normal((d, d))
        self.B = 0.5 * rg.standard_normal((d, d, d))
        self.Bs = self.B + self.B.transpose(0, 2, 1)
        self.J = np.diag([-1.0, 1.0, -1.0, 1.0, -1.0][:d])
        self.psi = rg.standard_normal(d)
        self.tg = 0.3

    def f(self, y):
        return self.A @ y + np.einsum("kij,i,j->k", self.B, y, y)

    def Df(self, y):
        return self.A + np.einsum("kij,j->ki", self.Bs, y)

    def flow(self, x, tau, order=2):
        d = self.d

        def rhs(_, u):
            y, P, Q = u[:d], u[d:d + d * d].reshape(d, d), u[d + d * d:].reshape(d, d, d)
            Df = self.Df(y)
            dP = Df @ P
            dQ = np.einsum("kl,lab->kab", Df, Q) + np.einsum("kij,ia,jb->kab", self.Bs, P, P)
            return np.r_[self.f(y), dP.ravel(), dQ.ravel()]
        u0 = np.r_[x, np.eye(d).ravel(), np.zeros(d ** 3)]
        s = solve_ivp(rhs, [0, tau], u0, method="DOP853", rtol=1e-13, atol=1e-15)
        u = s.y[:, -1]
        return u[:d], u[d:d + d * d].reshape(d, d), u[d + d * d:].reshape(d, d, d)

    def F(self, z, xbar):
        d, G = self.d, self.G
        xs, T = z[:G * d].reshape(G, d), z[-1]
        out = [self.flow(xs[i], self.tg)[0] - xs[i + 1] for i in range(G - 1)]
        out.append(self.J @ self.flow(xs[-1], self.tg + T - self.G * self.tg)[0] - xs[0])
        out.append(np.array([self.psi @ (xs[0] - xbar[0])]))
        return np.concatenate(out)

    def DF(self, z):
        d, G = self.d, self.G
        xs, T = z[:G * d].reshape(G, d), z[-1]
        M = np.zeros((G * d + 1, G * d + 1))
        for i in range(G - 1):
            M[(i + 1) * d:(i + 2) * d, i * d:(i + 1) * d] = self.flow(xs[i], self.tg)[1]
            M[(i + 1) * d:(i + 2) * d, (i + 1) * d:(i + 2) * d] -= np.eye(d)
        tau = self.tg + T - G * self.tg
        y, P, _ = self.flow(xs[-1], tau)
        M[:d, (G - 1) * d:G * d] = self.J @ P
        M[:d, :d] -= np.eye(d)
        M[:d, -1] = self.J @ self.f(y)
        M[G * d, :d] = self.psi
        return M

    def fd(self, z, h, k, e):
        c = lambda e: ((self.DF(z + e * k) - self.DF(z - e * k)) @ h) / (2 * e)
        return (4 * c(e / 2) - c(e)) / 3

    def D2F_formula(self, z, h, k):
        """Rows of D^2 F [(h, th), (k, th')] from the pieces, G groups, the last one with the unknown time."""
        d, G = self.d, self.G
        xs, T = z[:G * d].reshape(G, d), z[-1]
        hx, th = h[:-1].reshape(G, d), h[-1]
        kx, tk = k[:-1].reshape(G, d), k[-1]
        out = np.zeros(G * d + 1)
        for i in range(G - 1):
            _, _, Q = self.flow(xs[i], self.tg)
            out[(i + 1) * d:(i + 2) * d] = np.einsum("kab,a,b->k", Q, hx[i], kx[i])
        tau = self.tg + T - G * self.tg
        y, P, Q = self.flow(xs[-1], tau)
        Df = self.Df(y)
        ci = 1.0 if MUT != "signc" else -1.0
        r = np.einsum("kab,a,b->k", Q, hx[-1], kx[-1])
        if MUT == "dropb":
            r = 0 * r
        r = r + Df @ P @ hx[-1] * tk
        if MUT != "dropc":
            r = r + ci * Df @ P @ kx[-1] * th
        if MUT != "dropd":
            r = r + Df @ self.f(y) * th * tk
        out[:d] = (r if MUT == "noj" else self.J @ r)
        return out


def cmd_toy(a):
    t = Toy()
    rg = np.random.default_rng(11)
    d, G = t.d, t.G
    xbar = [0.3 * rg.standard_normal(d) for _ in range(G)]
    z = np.r_[np.concatenate(xbar), t.G * t.tg] + 0.01 * rg.standard_normal(G * d + 1)
    worst = 0.0
    eps = 2e-3
    for tr in range(4):
        h, k = rg.standard_normal(G * d + 1), rg.standard_normal(G * d + 1)
        fd = t.fd(z, h, k, eps)
        fm = t.D2F_formula(z, h, k)
        rel = np.abs(fd - fm).max() / np.abs(fd).max()
        worst = max(worst, rel)
        print(f"trial {tr}: |fd| {np.abs(fd).max():.3e}, |fd - formula| / |fd| {rel:.2e}")
    check("D2F formula against central differences of DF", worst < 1e-8, f"worst {worst:.2e}")
    h, k = rg.standard_normal(G * d + 1), rg.standard_normal(G * d + 1)
    h[:-1], k[:-1] = 0, 0
    h[-1], k[-1] = 1.0, 1.0
    fd = t.fd(z, h, k, eps)
    y, P, Q = t.flow(z[(G - 1) * d:G * d], t.tg + z[-1] - G * t.tg)
    dd = t.J @ (t.Df(y) @ t.f(y))
    check("T-T term is J Df(Phi) f(Phi), the second derivative of J Phi_tau in tau", np.abs(fd[:d] - dd).max() < 1e-7 * np.abs(dd).max())
    if MUT is not None:
        return
    return


SOL = {140: dict(rho=5.623e-7, S=2.6e5, eps=3.4e-24, dm=1.327e-3), 280: dict(rho=3.162e-6, S=5.199e5, eps=3.763e-25, dm=6.637e-4)}
INFL = 1e-6


def load_profiles(a):
    import cone_ball  # noqa: F401
    from cone_tail import float_profiles
    pp, xp = os.path.join(a.out, "prof_s2.npy"), os.path.join(a.out, "xi.npy")
    if os.path.exists(pp) and os.path.exists(xp) and not a.orbit:
        prof, xi = np.load(pp), np.load(xp)
        return prof, xi, float(np.load(os.path.join(a.out, "T.npy")))
    prof, xi, T = float_profiles(a.orbit)
    np.save(pp, prof)
    np.save(xp, xi)
    np.save(os.path.join(a.out, "T.npy"), np.array(T))
    return prof, xi, T


def gauge_growth(eta_m, eta_star, n=4001):
    """Smallest xi with E_eta_m inside xi E_eta_star (dilation about 0), by bisection over the boundary of E_eta_m."""
    from cone_defect import H, SC
    sc, h = float(SC), float(H)
    th = np.linspace(0, np.pi, n)
    s = sc + h * np.cosh(eta_m + 1j * th)
    lo, hi = np.full(n, 0.5), np.full(n, 3.0)
    for _ in range(80):
        mid = (lo + hi) / 2
        inside = np.arccosh((s / mid - sc) / h).real <= eta_star
        hi = np.where(inside, mid, hi)
        lo = np.where(inside, lo, mid)
    return hi.max()


def cmd_tube(a):
    import cone_ball as cb
    from cone_defect import ETA, H, SC
    os.makedirs(a.out, exist_ok=True)
    prof, xi, T = load_profiles(a)
    if MUT == "prof99":
        prof = prof * 0.99
    ref = {int(r["groups"]): float(r["L"]) for r in csv.DictReader(open(os.path.join(HERE, "data", "exist2_ball.csv"))) if r["solution"] == "2"}
    per, n = 6, prof.shape[0]
    dl = np.r_[1 - np.linspace(0.004, 0.96, 240), 0.04 * np.geomspace(1, 1e-5, 160)[1:], 0.0]
    B = cb.Cells(prof, xi, float(SC) + float(H) * np.cosh(float(ETA)))
    B.grid(dl)
    xs = B.x
    rows = []
    for groups in (int(g) for g in a.groups.split(",")):
        sol = SOL[groups]
        rho = sol["rho"]
        r = rho if MUT == "bigball" else 2 * sol["S"] * sol["eps"]
        m, h = n // groups, T / n / per
        Ls, raises, closes, tops = [], [], [], []
        t0 = time.time()
        for g in range(groups):
            parts = range(g * m, (g + 1) * m)
            P = np.full((2, len(xs), 1), rho)
            try:
                _, _, rec = cb.flow(B, parts, h, per, P, xs, None, True)
                Pend, top, r2 = cb.flow(B, parts, h, per, P, xs, rec, True)
            except OverflowError:
                Ls.append(np.nan), raises.append(np.inf), closes.append(False), tops.append(None)
                continue
            closes.append(all((r2[k] < 2 * rec[k] * (1 + 1e-12)).all() for k in rec if rec[k] is not None) and bool((2 * rec["chi"] < 0.5).all()))
            worst = 0.0
            for p in parts:
                B.at(p)
                o = cb.raise_by(B.c, rec, 2.0 * r / rho)
                worst = max(worst, max(((o[k] - B.c[k]) / np.maximum(B.c[k], 1e-300)).max() for k in o))
            Ls.append(top / rho), raises.append(worst), tops.append(Pend / rho)
        gL = int(np.nanargmax(Ls))
        Pe = tops[gL]
        lo, hi = np.searchsorted(xs, 1 - 1e-3), np.searchsorted(xs, 1 - 1e-4)
        slope = np.log(Pe[:, -1, 0].max() / Pe[:, lo, 0].max()) / (xs[-1] - xs[lo])
        slope2 = np.log(Pe[:, -1, 0].max() / Pe[:, hi, 0].max()) / (xs[-1] - xs[hi])
        xm = gauge_growth(float(ETA) + sol["dm"], float(ETA))
        rows.append(dict(groups=groups, rho=rho, r=r, L=np.nanmax(Ls), group=gL, L_csv=ref[groups], all_close=all(closes), raise_max=max(raises),
                         raise_group=int(np.argmax(raises)), margin=INFL / max(raises), xi_m_minus_1=xm - 1, slope=slope, slope_fine=slope2,
                         L_m_over_L=float(np.exp(slope * (xm - 1))), seconds=time.time() - t0))
        print(f"{groups} groups: r {r:.3e} of rho {rho:.3e}; L {rows[-1]['L']:.5e} (group {gL}, csv {ref[groups]:.4e}); all close {all(closes)}; "
              f"largest relative raise {rows[-1]['raise_max']:.3e} (group {rows[-1]['raise_group']}), margin to 1e-6: {rows[-1]['margin']:.3e}; "
              f"xi_m - 1 {xm - 1:.3e}, d ln P / d xi {slope:.2f} (fine {slope2:.2f}), L_m / L about {rows[-1]['L_m_over_L']:.5f}; {rows[-1]['seconds']:.0f} s")
    with open(os.path.join(a.out, "tube.csv" if MUT is None else f"tube_{MUT}.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        for r_ in rows:
            w.writerow({k: (f"{v:.6e}" if isinstance(v, float) else v) for k, v in r_.items()})
    for r_ in rows:
        check(f"{r_['groups']} groups: every group closes", r_["all_close"])
        check(f"{r_['groups']} groups: the raise at r stays below the inflation 1e-6 of b", r_["raise_max"] < INFL, f"{r_['raise_max']:.3e}")
        check(f"{r_['groups']} groups: L equals data/exist2_ball.csv to 1e-3", abs(r_["L"] / r_["L_csv"] - 1) < 1e-3, f"{r_['L'] / r_['L_csv'] - 1:+.2e}")


def main():
    global MUT
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["toy", "tube"])
    ap.add_argument("--mutate")
    ap.add_argument("--out", default=".")
    ap.add_argument("--orbit")
    ap.add_argument("--groups", default="140,280")
    a = ap.parse_args()
    MUT = a.mutate
    {"toy": cmd_toy, "tube": cmd_tube}[a.cmd](a)
    print("FAIL: " + ", ".join(bad) if bad else "PASS")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
