#!/usr/bin/env python3
"""mode_pilot.py: the growing modes of a conv.py state as the singular points of 1 - K(lam) on the center series' own space, float64 (#361,
proof/A_all_spacetime_review.md 4).

A perturbation e^(lam tau) h(u, theta) of Y, tau = -ln(-t), changes omega d_theta to omega d_theta + lam in the two evolution equations and leaves the
equations of E and c alone. So h = K(lam) h with nk_point.py's derivative K and two shifted diagonals:
    d = H(Y1 h + Z1 dZ + R1 d),  dZ = B(W I d + c h),  K h = A(G I d + c dZ),   I f = (1/2) int_0^u f,  H = 1/(1 + e1(2j + 2)),
    A = (1 + e(2j + 1))/(2j + 1 + lam + i mu omega),  B: u^(j+1) -> 2(j + 1)/(2j + 2 + lam + i mu omega) u^j,
    Y1 = (1 + e1 u E) Y,  Z1 = e u (1 + e1 u E) Z,  R1 = e1 u (P - 2E),  W = cY,  G = cZ.
The gauge is c = 1 at the center, so the known singular points are lam = 0 (shift of theta, h = Y_theta) and lam = 1 (shift of t, h = (2T + 1 + omega d_theta) Y).
lam and lam + 2 i omega are the same mode, and the modes with even harmonics in h are those of the odd ones at lam + i omega. The coefficients are scaled by rho^j.

    mode_pilot.py STATE.npz --zeros=0,1,2.003 [--box=J:M] [--want=0,1,2.0030045 --tol=1e-6]       the zeros next to the starts, and the known vectors
    mode_pilot.py STATE.npz --count=a:b:c:d,... [--want=3,0]                                       winding of det(1 - K) on Re a..b, Im c..d (in units of omega)
    mode_pilot.py STATE.npz --arcs=-0.1:16:4 --norms=1                                         what a proof of the count would need
    mode_pilot.py STATE.npz --limit=STATE_INF.npz                                              n |K at 1/n - K at 0|, bounded if K converges in norm
    [--rho=0.036] [--csv=data/mode_pilot.csv] [--mutate=half|energy|center]          half: lam left out of B; energy: d = 0; center: the time shift tested with 2T + omega d_theta     exit 1 when a check fails
data/mode_pilot.csv keeps every row.  Its rows of D 45.05 at J 24 and 30 are unresolved: they count 6 and 4 zeros in Im -0.5 to 0.5 omega and 2 and 3 in Im 0.5 to 1.5 omega, where J 44 and 54 count 3 and 0.  Read the rows of J 44 and above."""
import os
import sys
import time

import numpy as np

from scipy.signal import fftconvolve

import conv

kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--"))
mutate = kw.get("mutate")
bad = 0


def check(name, ok):
    global bad
    bad += not ok; print(f"  [{'ok' if ok else 'FAIL'}] {name}", flush=True)


def fields(Yc, w, e, rho, drop=False):
    """E, c, Z as coefficient arrays [j, mu] of (u/rho)^j e^(i mu theta) from those of Y: E's and c's equations and the second equation, order by order; drop: without e u Z^2/2 in P (a control)"""
    Jn, W = Yc.shape; L = W // 2; mu = np.arange(-L, L + 1); e1 = e / (1 - e); E, c, Z, P = (np.zeros((Jn + 1, W), complex) for _ in range(4)); c[0, L] = 1
    mul = lambda a, b: np.convolve(a, b)[L:-L] if L else a * b
    cv = lambda A, B, j: sum((mul(A[i], B[j - i]) for i in range(j + 1)), np.zeros(W, complex))
    ee = 0.0 if drop else e
    for j in range(Jn):
        P[j] = cv(Yc, Yc, j) / 2 + (ee * rho * cv(Z, Z, j - 1) / 2 if j else 0)
        E[j] = (P[j] + (e1 * rho * cv(E, P - E, j - 1) if j else 0)) / (1 + e1 * (2 * j + 2))
        c[j + 1] = rho * cv(c, E, j) / (2 * (j + 1))
        if j + 1 < Jn: Z[j] = 2 * (j + 1) / (2 * j + 2 + 1j * mu * w) * cv(c, Yc, j + 1) / rho
    return E[:Jn], c[:Jn], Z[:Jn], mu


def conv2(A, B):
    """the product of two coefficient arrays, on the box of the first"""
    L = A.shape[1] // 2; return fftconvolve(A, B)[:len(A), L:-L]


class Modes:
    def __init__(s, state, J, M, rho, dL=12):
        q, x = conv.load(state); Dc, w = q.unpack(x); s.e, s.w, s.J, s.M, s.rho, s.Ms = q.e, w, J, M, rho, q.M; e = q.e; e1 = e / (1 - e); L = M + dL
        N = max(J, q.J) + 1; Y = np.zeros((N, 2 * 4 * L + 1), complex); a = Dc[:q.J + 1, :-1] * ((rho / q.rho) ** np.arange(q.J + 1))[:, None]; Y[:q.J + 1, 4 * L - q.L:4 * L + q.L + 1] = a
        E, c, Z, _ = fields(Y, w, e, rho); mul = conv2; up = lambda f: rho * np.vstack([np.zeros((1, f.shape[1])), f[:-1]]); one = lambda f: f + e1 * up(mul(E, f))
        P = (mul(Y, Y) + e * up(mul(Z, Z))) / 2; s.f = dict(Y=Y, c=c, W=mul(c, Y), G=mul(c, Z), Y1=one(Y), Z1=e * up(one(Z)), R1=e1 * up(P - 2 * E)); s.Y = Y
        s.o = np.arange(-L, L + 1); s.v = s.o[s.o % 2 == 0]; s.o = s.o[s.o % 2 == 1]; s.K1 = J + 2; s.jo = np.repeat(np.arange(J + 2), len(s.o)); s.mo = np.tile(s.o, J + 2); s.jv = np.repeat(np.arange(J + 2), len(s.v)); s.mv = np.tile(s.v, J + 2)
        s.inn = np.nonzero((s.jo <= J) & (abs(s.mo) <= M))[0]; T = s.mult; H = 1 / (1 + e1 * (2 * s.jv + 2)); s.e1 = e1
        lo = np.arange(len(s.jv)) - len(s.v); I = lambda A: np.where(lo[:, None] >= 0, A[lo] * (rho / 2 / np.maximum(s.jv, 1))[:, None], 0)       # rows j of I d come from rows j - 1 of d
        s.IdY = lambda d: I(d); c_ = T("c", s.o, s.o)[:, s.inn]; s.co, s.G, s.Wm = T("c", s.o, s.o), T("G", s.o, s.v), T("W", s.o, s.v); s.c_ = c_
        s.HY = H[:, None] * T("Y1", s.v, s.o)[:, s.inn]; s.HZ = H[:, None] * T("Z1", s.v, s.o); s.HR = H[:, None] * T("R1", s.v, s.v)
        s.II = I(np.eye(len(s.jv))); s.WI = s.Wm @ s.II; s.GI = s.G @ s.II

    def mult(s, name, r, k):
        """multiplication by a field: rows (j, mu in r), columns (j', mu' in k)"""
        f = s.f[name]; h = f.shape[1] // 2; n = s.K1; m = r[:, None] - k[None]; out = np.zeros((n * len(r), n * len(k)), complex); T = [f[d][m + h] for d in range(min(n, len(f)))]
        for a in range(n):
            for b in range(a + 1): out[a * len(r):(a + 1) * len(r), b * len(k):(b + 1) * len(k)] = T[a - b]
        return out

    def B(s, lam, A):
        k = len(s.o); lam = 0 if mutate == "half" else lam; j = s.jo[:-k]; out = np.zeros_like(A); out[:-k] = (2 * (j + 1) / (2 * j + 2 + lam + 1j * s.mo[:-k] * s.w) / s.rho)[:, None] * A[k:]; return out

    def K(s, lam):
        e = s.e
        if mutate == "energy": d = 0 * s.HY
        elif e: d = np.linalg.solve(np.eye(len(s.jv)) - s.HR - s.HZ @ s.B(lam, s.WI), s.HY + s.HZ @ s.B(lam, s.c_))
        else: d = s.HY
        dZ = s.B(lam, s.WI @ d + s.c_); a = (1 + e * (2 * s.jo + 1)) / (2 * s.jo + 1 + lam + 1j * s.mo * s.w); return (a[:, None] * (s.GI @ d + s.co @ dZ))[s.inn]

    def F(s, lam): return np.eye(len(s.inn)) - s.K(lam)

    def vec(s, name):
        """the known vectors on the block: the shift of theta, of t, and at D = infinity of r^2 (LARGE_D.md, Proposition 5)"""
        N, W = s.Y.shape; h = W // 2; mu = np.arange(-h, h + 1); j = np.arange(N)[:, None]; Y = s.Y; k = 0 if mutate == "center" else 1
        if name == "theta": v = 1j * mu[None] * Y
        elif name == "t": v = (2 * j + k + 1j * mu[None] * s.w) * Y
        else:
            F2 = np.convolve(Y[0], Y[0])[h:-h] / 4; p = -2 * F2 / (1 + 1j * mu * s.w); up = np.vstack([Y[1:], np.zeros((1, W))]) / s.rho                    # y = 2 F xi + ..., so Y_0 = 2F; T Y/u: coefficient j is (j+1) Y_(j+1)
            v = 2 * (j + 1) * up + np.array([np.convolve(p, r)[h:-h] for r in (2 * j + 1 + 1j * mu[None] * s.w) * Y])
        return v[s.jo[s.inn], s.mo[s.inn] + h]


def row(m, kind, where, value, note):
    """one line of the table --csv=FILE (data/mode_pilot.csv)"""
    if "csv" not in kw: return
    new = not os.path.exists(kw["csv"]); D = "inf" if not m.e else f"{1 / m.e + 2:.10g}"
    with open(kw["csv"], "a") as h: h.write(("D,harmonics_of_state,j_max,mu_max,rho,kind,where,value,note\n" if new else "") + f"{D},{m.Ms},{m.J},{m.M},{m.rho:.6f},{kind},{where},{value},{note}\n")


def zero(m, lam, rng):
    """a zero of 1/(a^T F^-1 b), by secants"""
    n = len(m.inn); a, b = rng.normal(size=n), rng.normal(size=n) * (0.5 ** m.jo[m.inn]); g = lambda l: 1 / (a @ np.linalg.solve(m.F(l), b)); x0, x1 = lam + 1e-3, lam - 7e-4j; f0, f1 = g(x0), g(x1)
    for _ in range(12):
        x2 = x1 - f1 * (x1 - x0) / (f1 - f0); x0, f0, x1 = x1, f1, x2
        if abs(x1 - x0) < 1e-12: break
        f1 = g(x1)
    return x1


def winding(m, a, b, c, d, say=True):
    """the winding of det(1 - K) round the box, steps halved until the phase moves by less than 0.8, and what a proof would meet on it"""
    P = [a + 1j * c, b + 1j * c, b + 1j * d, a + 1j * d, a + 1j * c]; tot, pts, worst, inv, rate = 0.0, 0, 0.0, 0.0, 0.0
    def ph(l):
        F = m.F(l); return np.linalg.slogdet(F), F
    for p, q in zip(P, P[1:]):
        t = [0.0]                                                         # first steps of 0.25, longer where Re lam is large; halved below
        while t[-1] < 1: t.append(min(1.0, t[-1] + max(0.25, 0.06 * (p + t[-1] * (q - p)).real) / abs(q - p)))
        (s0, _), F0 = ph(p); t0 = 0.0; k = 1; pts += 1
        while k < len(t):
            (s1, _), F1 = ph(p + t[k] * (q - p)); pts += 1; z = np.angle(s1 / s0)
            if abs(z) > 0.8 and t[k] - t0 > 1e-4: t.insert(k, (t0 + t[k]) / 2); continue
            X = np.linalg.inv(F1); inv = max(inv, np.abs(X).sum(0).max()); rate = max(rate, np.abs(X @ (F1 - F0)).sum(0).max() / (abs(q - p) * (t[k] - t0))); tot += z; worst = max(worst, abs(z)); s0, F0, t0 = s1, F1, t[k]; k += 1
    return tot / (2 * np.pi), pts, worst, inv, rate


def arcs(m, a, b, k):
    """how many expansion points a proof of the count needs: along the half contour (both sectors: Im = omega/2 from Re a to b, Re = a and Re = b for Im 0..omega; the rest by lam -> conj lam and
    lam -> lam + 2 i omega), with the k smallest singular directions of 1 - K put aside as a border: G = [[1 - K, U], [V*, 0]], step so that |G^-1 (G(lam + step) - G(lam))| = 1/2"""
    n = len(m.inn); tot, gmax, smin = 0, 0.0, np.inf
    for p, q in ((a + 0.5j * m.w, b + 0.5j * m.w), (a, a + 1j * m.w), (b, b + 1j * m.w)):
        t, cnt, L = 0.0, 0, abs(q - p); u = (q - p) / L
        while t < L:
            l = p + t * u; F = m.F(l); U, sv, Vh = np.linalg.svd(F); G = np.zeros((n + k, n + k), complex); G[:n, :n] = F; G[:n, n:] = U[:, -k:]; G[n:, :n] = Vh[-k:]; X = np.linalg.inv(G); h = 1e-4
            r = np.abs(X[:, :n] @ (m.F(l + h * u) - F)).sum(0).max() / h; gmax = max(gmax, np.abs(X).sum(0).max()); smin = min(smin, np.abs(np.linalg.det(X[n:, n:]))); jump = max(0.5 / r, L / 40); c = jump * 2 * r; cnt += c; t += jump
        print(f"  {p:.3f} to {q:.3f}: {cnt:.0f} arcs", flush=True); tot += cnt
    return tot, gmax, smin


def reach(m):
    """the least Re lam (integers) from which |K(lam)| < 1 by norms alone at D = infinity: A after B gains at most max over t > 0 of (t + 1)/((t + Re lam)(t + 1 + Re lam)), A alone 1/(1 + Re lam)"""
    nm = {k: np.abs(v).sum() for k, v in m.f.items()}; r = m.rho; t = np.arange(1, 4001, 2.0)
    for L in range(1, 2000):
        ab = ((t + 1) / ((t + L) * (t + 1 + L))).max(); v = ab * (nm["c"] ** 2 / r + nm["c"] * nm["W"] * nm["Y"] / 2) + r / 2 * nm["G"] * nm["Y"] / (1 + L)
        if v < 1: return L, v
    return None, None


if __name__ == "__main__":
    assert mutate in (None, "half", "energy", "center")
    t0 = time.time(); a = [v for v in sys.argv[1:] if not v.startswith("--")]; J, M = (int(v) for v in kw.get("box", "36:17").split(":")); m = Modes(a[0], J, M, float(kw.get("rho", 37 / 1024))); rng = np.random.default_rng(361)
    D = "inf" if not m.e else f"{1 / m.e + 2:.6g}"; print(f"D {D}: {len(m.inn)} unknowns (j <= {J}, |mu| <= {M}), rho {m.rho:.5f}, omega {m.w:.10f}  {time.time() - t0:.0f} s", flush=True)
    if "zeros" in kw:
        for i, st in enumerate(kw["zeros"].split(",")):
            z = zero(m, complex(st), rng); F = m.F(z); sv = np.linalg.svd(F, compute_uv=False); print(f"  start {st}: zero at {z.real:.12f} {z.imag:+.1e}i; the two smallest singular values there {sv[-1]:.1e}, {sv[-2]:.1e}  {time.time() - t0:.0f} s", flush=True); row(m, "zero", f"start {st}", f"{z.real:.12f}", f"smallest singular values {sv[-1]:.1e} and {sv[-2]:.1e}")
            if "want" in kw: w = float(kw["want"].split(",")[i]); check(f"zero minus {w}: {z.real - w:+.1e}", abs(z - w) < float(kw.get("tol", 1e-6)))
        for lam, name in ((0.0, "theta"), (1.0, "t")) + (((2.0, "r2"),) if not m.e else ()):
            v = m.vec(name); res = np.abs(m.F(lam) @ v).sum() / np.abs(v).sum(); off = np.abs(m.F(lam + 0.3) @ v).sum() / np.abs(v).sum(); print(f"  |(1 - K({lam:g})) h|/|h| for the shift of {name}: {res:.1e}; at lam {lam + 0.3:g}: {off:.1e}")
            if "want" in kw: check(f"the shift of {name} is a mode at {lam:g}", res < 1e-3 * off)
    if "count" in kw:
        for i, v in enumerate(kw["count"].split(",")):
            p, q, c, d = (float(x) for x in v.split(":")); k, pts, worst, inv, rate = winding(m, p, q, c * m.w, d * m.w)
            print(f"  Re {p:g}..{q:g}, Im {c:g}..{d:g} omega: winding {k:+.6f} ({pts} points, largest phase step {worst:.2f}); on the contour |F^-1| <= {inv:.1f}, |F^-1 dF/dlam| <= {rate:.1f} (column sums)  {time.time() - t0:.0f} s", flush=True); row(m, "winding", f"Re {p:g} to {q:g}; Im {c:g} to {d:g} omega", f"{k:.6f}", f"{pts} points; inverse at most {inv:.1e} on the contour")
            if "want" in kw and "zeros" not in kw: check(f"winding {kw['want'].split(',')[i]}", abs(k - float(kw["want"].split(",")[i])) < 1e-6)
    if "arcs" in kw:
        p, q, k = kw["arcs"].split(":"); tot, g, d = arcs(m, float(p), float(q), int(k)); print(f"  with {k} directions put aside: {tot:.0f} arcs, bordered inverse at most {g:.0f} (column sums), smallest |det| of its corner {d:.1e}  {time.time() - t0:.0f} s"); row(m, "arcs", f"Re {p} to {q}; {k} directions aside", f"{tot:.0f}", f"bordered inverse at most {g:.1f}; smallest corner determinant {d:.1e}")
    if "limit" in kw:
        z = Modes(kw["limit"], J, M, m.rho); assert not z.e; vals = []
        for l in (0.5, 2.5, 1 + 0.5j * m.w, 8.0): vals.append(np.abs(m.K(l) - z.K(l)).sum(0).max() / m.e)
        print(f"  largest column sum of K(lam) at e minus K(lam) at e = 0, times n, at lam 0.5, 2.5, 1 + i omega/2, 8: " + ", ".join(f"{v:.0f}" for v in vals)); row(m, "limit", "lam 0.5; 2.5; 1 + i omega/2; 8", " ".join(f"{v:.1f}" for v in vals), "n times the largest column sum of K at e minus K at e = 0")
    if "norms" in kw: print("  |K(lam)| < 1 by norms alone from Re lam = %s (%.3f)" % reach(m))
    print("all ok" if not bad else f"{bad} checks failed"); sys.exit(1 if bad else 0)
