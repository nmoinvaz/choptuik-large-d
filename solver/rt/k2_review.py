"""Independent review of K2, the bound on the second derivative of the shooting map in the closing test of the second existence proof
(notes/SECOND_EXISTENCE_K2_review.md). Float64 unless a command says otherwise.

    python3 k2_review.py toy [--mutate=NAME]
    python3 k2_review.py tube --out DIR [--orbit ORBIT.npz] [--groups 140,280] [--mutate=NAME]
    python3 k2_review.py lout --out DIR [--group 274] [--groups 280] [--mutate=NAME]
    python3 k2_review.py factors --out DIR [--mutate=NAME]
    python3 k2_review.py lcarry --out DIR [--group 274] [--groups 280] [--per 10,20] [--mutate=NAME]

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

lout: L of one group under the variants a rigorous flow needs: the transport read at the upper neighbor of the cell (outward) instead of
interpolated in ln P, and 1, 2 and 4 times the steps. Checks: the outward L is at least the interpolated one, and the interpolated variants close (whether the outward ones close is printed).
Mutation (must exit 1): inward (the lower neighbor).

factors: the closing product 4 S^2 K2 eps of the notes' tables, K2 = 2 L / rho + 2 c_T L + X2 with c_T = c_D + b c_conv, for 140 and
280 groups with b of the chain u2, and for each factor the multiplier that brings the product to 1. The constants are typed from the
notes' tables (exgaps_tpart.py, exist2_ball.csv, exist2_matrix_close.csv). Checks: K2 equals the note's 8.85e11 (280) and 2.30e12 (140)
to 1%; the product is below 1 at 280 groups and above 1 at 140, as the note says, and above 1 at 280 groups with S plus the rounding
margin of its sums (2.079e6, notes/SECOND_EXISTENCE_D4_matrix.md 3). Mutations (each must exit 1): bigS (S times 2), noT (K2 without the
T part), nomargin (S plus margin replaced by S), no277 (0.277 replaced by 0.5).

lcarry: L of one group on the grid carried with the transport, as cone_tail.run does (no interpolation, every step rounded upward by
1 + 1e-9, the enclosure of each step by trial), in two passes as cone_ball.py. The differences are recorded on a fixed grid of x
(the least upper value of the cells at or above each point) and read back the same way. Checks: the ball closes, and L is within
a factor of 2 of the cone_ball value (the scheme is the one a rigorous run would use). Mutation (must exit 1): once (raise by the
differences themselves instead of twice them).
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


def flow_variant(cb, B, parts, h, per, P, xs, extra, mode):
    """cone_ball.flow with the transport read at the lower, interpolated or upper neighbor of each cell."""
    from cone_defect import H, SC
    g1 = 1 / (float(SC) + float(H) * np.cosh(cb.ETA_STAR))
    e = (1 - np.exp(-h)) * g1
    d = xs + (1 - xs) * e
    i = np.clip(np.searchsorted(xs, d, side="right") - 1, 0, len(xs) - 2)
    w = ((d - xs[i]) / (xs[i + 1] - xs[i]))[None, :, None]
    if mode == "interp":
        T = lambda f: np.exp((1 - w) * np.log(f[:, i] + 1e-300) + w * np.log(f[:, i + 1] + 1e-300))
    elif mode == "outward":
        T = lambda f: f[:, i + 1]
    else:
        T = lambda f: f[:, i]
    top, rec = P.max(), None
    for p in parts:
        B.at(p)
        base = B.c
        if extra is not None:
            B.c = cb.raise_by(base, extra, 2.0)
        for _ in range(per):
            k1 = B(P)
            k2 = B(P + h * k1)
            P = np.exp(-h) * T(P) + h / 2 * T(k1 + k2)
            top = max(top, P.max())
            dd = cb.differences(B, B.c, P[0], P[1])
            rec = dd if rec is None else {k: None if v is None else np.maximum(v, dd[k]) for k, v in rec.items()}
    return P, top, rec


def cmd_lout(a):
    import cone_ball as cb
    from cone_defect import ETA, H, SC
    prof, xi, T = load_profiles(a)
    groups, g = int(a.groups), a.group
    rho = SOL[groups]["rho"]
    n = prof.shape[0]
    dl = np.r_[1 - np.linspace(0.004, 0.96, 240), 0.04 * np.geomspace(1, 1e-5, 160)[1:], 0.0]
    B = cb.Cells(prof, xi, float(SC) + float(H) * np.cosh(float(ETA)))
    B.grid(dl)
    xs, m = B.x, n // groups
    parts = range(g * m, (g + 1) * m)
    base = None
    for mult in (1, 2, 4):
        for mode in ("interp", "outward") if MUT != "inward" else ("interp", "inward"):
            per, h = 6 * mult, T / n / (6 * mult)
            t0 = time.time()
            P = np.full((2, len(xs), 1), rho)
            _, _, rec = flow_variant(cb, B, parts, h, per, P, xs, None, mode)
            _, top, r2 = flow_variant(cb, B, parts, h, per, P, xs, rec, mode)
            ok = all((r2[k] < 2 * rec[k] * (1 + 1e-12)).all() for k in rec if rec[k] is not None)
            L = top / rho
            base = L if base is None else base
            print(f"group {g} of {groups}: steps x{mult} {mode}: L {L:.6e} ({L / base - 1:+.3e} against x1 interp), closes {ok}, {time.time() - t0:.1f} s")
            if mode != "interp":
                check(f"x{mult} {mode}: L at least the interpolated one", L >= Lint * (1 - 1e-12), f"{L / Lint - 1:+.2e}")
            else:
                Lint = L
            if mode == "interp":
                check(f"x{mult} interp: the ball closes", ok)


def flow_carried(cb, B, parts, per, T, n, rho, extra, xr, eta, cells=40):
    from cone_defect import H, SC
    UP = 1 + 1e-9
    h = T / n / per * (1 + 1e-14)
    g1 = 1 / (float(SC) + float(H) * np.cosh(eta)) * (1 + 1e-14)
    eps = -np.expm1(-h) * g1 * (1 + 1e-14)
    fac = (1 + 1e-14) / (1 - eps)
    top = 1e-7
    nc = int(np.ceil(np.log(1 / top) / (cells * -np.log1p(-eps)))) + 2
    dl = top * np.exp(np.arange(nc) * cells * -np.log1p(-eps))[::-1]
    dl = np.r_[dl[dl < 1 - 1e-4], 0.0]
    P = np.full((2, len(dl), 1), rho)
    nx = lambda Q: np.concatenate([Q[:, 1:], Q[:, -1:]], axis=1)
    em = np.exp(-h) * (1 + 1e-14)
    peak, rec = rho, None
    for p in parts:
        for _ in range(per):
            B.grid(dl)
            B.at(p)
            if extra is not None:
                ir = np.minimum(np.searchsorted(xr, B.x * (1 - 1e-12)), len(xr) - 1)
                B.c = cb.raise_by(B.c, {k: None if v is None else v[ir] for k, v in extra.items()}, 2.0)
            b0 = B(nx(P))
            Q = (P + h * b0) * (1 + 1e-3)
            for _ in range(60):
                bQ = B(nx(Q))
                need = (P + h * bQ) * UP
                if (Q >= need).all():
                    break
                Q = np.maximum(Q, need * (1 + 1e-3))
            else:
                raise OverflowError
            Pn = (em * P + h * b0 + 0.5 * h * h * B(nx(bQ))) * UP
            Pn = np.maximum.accumulate(Pn, axis=1)
            dd = cb.differences(B, B.c, nx(P)[0], nx(P)[1])
            ix = np.minimum(np.searchsorted(B.x, xr * (1 - 1e-12)), len(B.x) - 1)
            cur = {k: None if v is None else v[ix] for k, v in dd.items()}
            rec = cur if rec is None else {k: None if v is None else np.maximum(v, cur[k]) for k, v in rec.items()}
            P = Pn
            peak = max(peak, P.max())
            dl = dl * fac
            keep = dl < 1 - 1e-6
            dl, P = dl[keep], P[:, keep]
    return P, peak, rec


def cmd_lcarry(a):
    import cone_ball as cb
    from cone_defect import ETA, H, SC
    prof, xi, T = load_profiles(a)
    groups, g = int(a.groups), a.group
    rho = SOL[groups]["rho"]
    n = prof.shape[0]
    B = cb.Cells(prof, xi, float(SC) + float(H) * np.cosh(float(ETA)))
    m = n // groups
    xr = np.r_[np.linspace(0.004, 0.96, 240), 1 - 0.04 * np.geomspace(1, 1e-5, 160)[1:], 1.0]
    ref = 6568.76 if groups == 280 else 38272.9
    for per in (int(v) for v in a.per.split(",")):
        t0 = time.time()
        fac = 1.0 if MUT == "once" else 2.0
        Ls, oks = [], []
        for gg in (range(groups) if g < 0 else [g]):
            parts = range(gg * m, (gg + 1) * m)
            _, _, rec = flow_carried(cb, B, parts, per, T, n, rho, None, xr, 0.215)
            _, peak, r2 = flow_carried(cb, B, parts, per, T, n, rho, rec, xr, 0.215)
            oks.append(all((r2[k] < fac * rec[k] * (1 + 1e-12)).all() for k in rec if rec[k] is not None) and bool((2 * rec["chi"] < 0.5).all()))
            Ls.append(peak / rho)
        gL = int(np.argmax(Ls))
        print(f"{groups} groups, {per} steps per part, carried grid: largest L {max(Ls):.6e} (group {gL if g < 0 else g}), against cone_ball {max(Ls) / ref - 1:+.3%}; "
              f"all close {all(oks)}; {time.time() - t0:.1f} s")
        check(f"{per} steps: the ball closes on the carried grid", all(oks))
        check(f"{per} steps: L within a factor of 2 of cone_ball", 0.5 < max(Ls) / ref < 2, f"{max(Ls) / ref:.4f}")


CLOSE = {
    140: dict(L=3.8273e4, rho=5.623e-7, cD=5.114e6, cconv=1.510e3, S=2.6e5, eps=3.4e-24, K2note=2.30e12),
    280: dict(L=6.5690e3, rho=3.162e-6, cD=2.0754e7, cconv=3.0170e3, S=5.199e5, eps=3.763e-25, K2note=8.85e11, Smargin=2.079e6),
}
B_U2, X2 = 1.5356e4, 2.2918e4


def closing(c, b=B_U2, S=None, Lm=1.0):
    S = c["S"] if S is None else S
    cT = c["cD"] + b * c["cconv"]
    K2 = 2 * c["L"] / c["rho"] + 2 * cT * c["L"] * Lm + X2
    return cT, K2, 4 * S * S * K2 * c["eps"]


def cmd_factors(a):
    rows = []
    for G, c in CLOSE.items():
        S = c["S"] * (2.0 if MUT == "bigS" else 1.0)
        cT, K2, prod = closing(c, S=S)
        if MUT == "noT":
            K2 = 2 * c["L"] / c["rho"]
            prod = 4 * S * S * K2 * c["eps"]
        allowed = 1 / (4 * S * S * c["eps"])
        lin = lambda part: (allowed - (K2 - part)) / part
        T0 = 2 * c["cD"] * c["L"]
        Tb = 2 * B_U2 * c["cconv"] * c["L"]
        ent = [
            ("S", "computed, float64 (exmat run), no enclosure", 1 / np.sqrt(prod)),
            ("eps", "computed, ball arithmetic residual times L: an estimate", 1 / prod),
            ("L", "estimate: float64 cone_ball on E_eta_star", allowed / K2),
            ("rho (2L/rho term only)", "estimate", np.inf if 2 * c["L"] / c["rho"] >= allowed else 1 / ((allowed - (K2 - 2 * c["L"] / c["rho"])) / (2 * c["L"] / c["rho"]))),
            ("c_D", "computed, float64, closed-form tail", lin(T0)),
            ("b (c_conv b)", "enclosed at the stored orbit (chain u2), conditional on the ray reading", lin(Tb)),
            ("c_conv", "computed, closed form", lin(Tb)),
            ("X2", "enclosed at the stored orbit, not over the ball", (allowed - (K2 - X2)) / X2),
        ]
        rows.append((G, cT, K2, allowed, prod, ent))
        print(f"{G} groups: c_T {cT:.4e}, K2 {K2:.4e} (note {c['K2note']:.2e}), allowed {allowed:.4e}, 4 S^2 K2 eps = {prod:.4f}")
        ent = [(n_, st, m_ if m_ > 0 else np.nan) for n_, st, m_ in ent]
        rows[-1] = (G, cT, K2, allowed, prod, ent)
        for name, st, mlt in ent:
            txt = f"x{mlt:.4g}" if mlt == mlt else "none (above 1 at any value)"
            print(f"    {name:26s} {txt:>28s} brings the product to 1   [{st}]")
        tp = os.path.join(a.out, "tube.csv")
        if os.path.exists(tp):
            lm = float({int(r["groups"]): r["L_m_over_L"] for r in csv.DictReader(open(tp))}[G])
            print(f"    with L on E_eta_m taken as {lm:.5f} L (extrapolation of the flow to xi_m): product {closing(c, S=S, Lm=lm)[2]:.4f}")
    with open(os.path.join(a.out, "factors.csv" if MUT is None else f"factors_{MUT}.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["groups", "factor", "status", "multiplier_to_break"])
        for G, cT, K2, allowed, prod, ent in rows:
            for name, st, mlt in ent:
                w.writerow([G, name, st, f"{mlt:.4g}" if mlt == mlt else "none"])
    for G, cT, K2, allowed, prod, ent in rows:
        check(f"{G} groups: K2 equals the note's to 1%", abs(K2 / CLOSE[G]["K2note"] - 1) < 0.01, f"{K2 / CLOSE[G]['K2note'] - 1:+.2e}")
    c8 = CLOSE[280]
    pm = closing(c8, S=c8["S"] if MUT == "nomargin" else c8["Smargin"])[2]
    print(f"280 groups with S plus the rounding margin of its sums ({c8['Smargin']:.3e}): 4 S^2 K2 eps = {pm:.3f}")
    for S_, e_, what in [(5.1e5, 3.0e-25, "the rounded S, eps of the note's table"), (4.556e5, 3.763e-25, "S = 4.556e5 with the matrix run's eps"),
                         (c8["S"], c8["eps"], "S, eps of the matrix run")]:
        print(f"280 groups, {what}: 4 S^2 K2 eps = {closing(c8, S=S_)[2] / c8['eps'] * e_:.4f}")
    r277 = closing(c8, S=4.556e5)[2]
    check("280 groups: S = 4.556e5 gives the 0.277 of the closing table", abs(r277 - (0.277 if MUT != "no277" else 0.5)) < 1e-3, f"{r277:.4f}")
    check("280 groups: the product with S plus its margin is above 1, as the matrix note says", pm > 1, f"{pm:.3f}")
    check("280 groups: the product is below 1", rows[1][4] < 1, f"{rows[1][4]:.4f}")
    check("140 groups: the product is above 1, as the note says", rows[0][4] > 1, f"{rows[0][4]:.4f}")


def main():
    global MUT
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["toy", "tube", "lout", "lcarry", "factors"])
    ap.add_argument("--mutate")
    ap.add_argument("--out", default=".")
    ap.add_argument("--orbit")
    ap.add_argument("--groups", default="140,280")
    ap.add_argument("--group", type=int, default=274)
    ap.add_argument("--per", default="10")
    a = ap.parse_args()
    MUT = a.mutate
    {"toy": cmd_toy, "tube": cmd_tube, "lout": cmd_lout, "lcarry": cmd_lcarry, "factors": cmd_factors}[a.cmd](a)
    print("FAIL: " + ", ".join(bad) if bad else "PASS")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
