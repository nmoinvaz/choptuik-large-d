#!/usr/bin/env python3
"""ring_stay.py: how long does light stay just above the end of the light rings? (#1335; notes/RING_END.md section 7)

The half-echo return map P(z; D), z = (x, y) at phase 0, is that of ring_end.py.  Below the end of a pair of rings (D_end) it has two fixed points; above it a ray
started on the last stable ring stays near the ghost of the pair for a number of half echoes.  Everything here is built from the states at D <= D_end (rings, the
Jacobian and the map itself at any z) and from nothing above it, until a forecast is written.

    ring_stay.py frame     the D_end rule (rings only), the curves of the rings, the Jordan frame (X, V) of the map at the merger, the first step against D
    ring_stay.py models    the counts of every model (old map, half step, exact first step, higher terms, two-dimensional map, extrapolated exact map) at a list of D
    ring_stay.py split     the 31 % split into its parts, in three orders
    ring_stay.py planted   a planted area-preserving map with a cubic term, started away from rest, through the same code (--mutate=start|cubic)
    ring_stay.py exponent  the exponent of the count against D - D_end over D - D_end 1e-4 to 5e-3 for the old and the corrected maps
    ring_stay.py waves     the wave ends of ring_end_waves.py with the D_end of the rule

Float64, numpy; fits through la.  Needs the states of out-ringend (solution 1) and out-ringstay (the new D) as .npz files of light_rays_higher.py.
"""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "proof"))
sys.path.insert(0, HERE)
KW = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
ARGS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUT = KW.get("mutate")
FAILS = []


def check(name, ok, detail=""):
    print(("ok   " if ok else "FAIL ") + name + (f": {detail}" if detail else ""), flush=True)
    if not ok:
        FAILS.append(name)


def finish():
    if FAILS:
        print("FAILED:", ", ".join(FAILS)); sys.exit(1)
    print("all checks pass")


def lstsq(A, y):
    import la
    return la.lstsq(np.asarray(A, float), np.asarray(y, float), cov=False).x


def polyfit(x, y, deg):
    import la
    return la.polyfit(np.asarray(x, float), np.asarray(y, float), deg)


# -------------------------------------------------------------------------------------------------------------- D_end from the rings alone
def pair_rows(rows):
    """(D, xs, ys, xu, yu, ts, tu) of each D that has both rings, from the rows of a `track` table (kind stable and unstable), by D"""
    out = []
    for D in sorted({float(r["D"]) for r in rows if r["kind"] in ("stable", "unstable")}):
        s = [r for r in rows if float(r["D"]) == D and r["kind"] == "stable"]; u = [r for r in rows if float(r["D"]) == D and r["kind"] == "unstable"]
        if s and u:
            out.append((D, float(s[0]["x"]), float(s[0]["y"]), float(u[0]["x"]), float(u[0]["y"]), float(s[0]["trace"]), float(u[0]["trace"])))
    return np.array(out)


def joint_residual(Dend, P):
    """sum over the three analytic quantities of the pair, each fitted as c1 u + c2 u^2 (u = D_end - D, zero at the end), of its squared residual over its squared size:
    sep^2 = (x_u - x_s)^2, ((tr_u - tr_s) / 2)^2 and (tr_s + tr_u) / 2 - 2"""
    D, xs, ys, xu, yu, ts, tu = P.T; u = Dend - D
    if u.min() <= 0:
        return np.inf
    A = np.stack([u, u * u], axis=1) / np.array([1.0, u.max()]); tot = 0.0
    for q in ((xu - xs) ** 2, ((tu - ts) / 2) ** 2, (ts + tu) / 2 - 2):
        c = lstsq(A, q); tot += float(np.sum((A @ c - q) ** 2) / np.sum(q ** 2))
    return tot


def joint_dend(P, lo=None, hi=None):
    """D_end by the rule: the D_end that makes the three analytic combinations of the pair (sep^2, the trace difference squared, the trace sum minus 4) vanish together, each as
    c1 u + c2 u^2, by golden-section search of joint_residual over (last D, last D + 0.02).  Rings only; returns D_end"""
    a = P[:, 0].max() + 1e-6 if lo is None else lo; b = P[:, 0].max() + 0.02 if hi is None else hi; g = (np.sqrt(5) - 1) / 2
    c, d = b - g * (b - a), a + g * (b - a); fc, fd = joint_residual(c, P), joint_residual(d, P)
    for _ in range(80):
        if fc < fd:
            b, d, fd = d, c, fc; c = b - g * (b - a); fc = joint_residual(c, P)
        else:
            a, c, fc = c, d, fd; d = a + g * (b - a); fd = joint_residual(d, P)
    return 0.5 * (a + b)


def ring_curves(P, Dend, degA=2, degB=2):
    """z_s = A(D) - sigma B(D), z_u = A(D) + sigma B(D), sigma = sqrt(D_end - D): A, B are polynomials in D - D_end (coefficients highest first) for x and for y by least squares over both
    rings.  Returns {'x': (A, B), 'y': (A, B)}"""
    D = P[:, 0]; u = Dend - D; sg = np.sqrt(u); e = D - Dend; out = {}
    for name, (js, ju) in (("x", (1, 3)), ("y", (2, 4))):
        cols = [e ** k for k in range(degA + 1)]; colsB = [sg * e ** k for k in range(degB + 1)]
        As = np.stack(cols + [-c for c in colsB], axis=1); Au = np.stack(cols + colsB, axis=1)
        c = lstsq(np.vstack([As, Au]), np.concatenate([P[:, js], P[:, ju]]))
        out[name] = (c[:degA + 1][::-1], c[degA + 1:][::-1])
    return out


def ring_at(cur, Dend, D, which="stable"):
    """(x, y) of the ring from the curves; below the end only"""
    e = D - Dend; sg = np.sqrt(max(Dend - D, 0.0)) * (-1 if which == "stable" else 1)
    return np.array([np.polyval(cur[k][0], e) + sg * np.polyval(cur[k][1], e) for k in ("x", "y")])


def ring_slope(cur, Dend, D):
    """d(x, y)/dD of the stable ring: A' - sigma' B - sigma B' with sigma' = -1 / (2 sigma) and the stable ring at A - sigma B"""
    e = D - Dend; sg = np.sqrt(Dend - D); out = []
    for k in ("x", "y"):
        A, B = cur[k]; out.append(np.polyval(np.polyder(A), e) - (-1 / (2 * sg)) * np.polyval(B, e) - sg * np.polyval(np.polyder(B), e))
    return np.array(out)


# -------------------------------------------------------------------------------------------------------------- the return map beyond the end
SAMP1 = os.path.expanduser("~/Source/out-ringend/r1/samp")
SAMPUP = os.path.expanduser("~/Source/out-ringend/r1/samp_up")
SAMP2 = os.path.expanduser("~/Source/out-ringend/r4/samp")
SAMPNEW = os.path.expanduser("~/Source/out-ringstay/r1/samp_up")
_RE = None


def RE():
    """ring_end as a module (it reads its own options from sys.argv when imported) and the ray code"""
    global _RE
    if _RE is None:
        import ring_end
        _RE = (ring_end, ring_end.load_rays())
    return _RE


def lagrange_weights(Ds, D):
    """weights w_i with sum_i w_i g(Ds_i) = the polynomial of degree len(Ds) - 1 through the points, at D"""
    Ds = np.asarray(Ds, float); w = np.ones(len(Ds))
    for i in range(len(Ds)):
        for j in range(len(Ds)):
            if i != j:
                w[i] *= (D - Ds[j]) / (Ds[i] - Ds[j])
    return w


class Family:
    """the half-echo map P(z; D) at D beyond the states, by the polynomial in D through P(z; D_i) - z at the given states (all at or below the end of the pair): one RK4 of the state's
    background per state and call, so no ray above the end enters.  states: list of .npz paths"""
    def __init__(s, files, N=1600):
        R, L = RE(); s.L, s.N, s.b, s.Ds = L, N, [], []
        for f in sorted(files):
            b, _ = R.state_for(L, f); s.b.append(b); s.Ds.append(b.n + 2)
        o = np.argsort(s.Ds); s.b = [s.b[i] for i in o]; s.Ds = np.array(s.Ds)[o]

    def exact(s, z, i):
        """P at the i-th state's own D"""
        b = s.b[i]; zz = np.array(z, float).reshape(2, -1)
        zT, Phi, ang, alive, _, tl = s.L.rk4(b, 0.0, b.Delta / 2, zz, s.N, xlim=(b.XLO, 1.0))
        return zT, Phi, alive

    def F(s, z, D, deg=None, last=None):
        """P(z; D) - z for columns z (2, B) at D (B values, or one) extrapolated from the last `last` states: for each column the polynomial in D of degree `deg` (default last - 1, an
        interpolation) through P(z; D_i) - z.  One RK4 of the state's background per state and call, so no ray above the end enters.  A column whose ray leaves in any state is nan"""
        last = len(s.b) if last is None else last; idx = list(range(len(s.b) - last, len(s.b))); deg = last - 1 if deg is None else deg
        zz = np.array(z, float).reshape(2, -1); Dv = np.broadcast_to(np.asarray(D, float), (zz.shape[1],)); Fi = []; good = np.ones(zz.shape[1], bool)
        for i in idx:
            zT, _, alive = s.exact(zz, i); good &= np.asarray(alive, bool)
            Fi.append(zT - zz)
        Ds = s.Ds[idx]; out = np.full_like(zz, np.nan)
        for j, d in enumerate(Dv):
            if not good[j]:
                continue
            if deg == last - 1:
                w = lagrange_weights(Ds, d)
            else:
                V = np.vander(Ds - d, deg + 1, increasing=True); w = np.linalg.pinv(V)[0]
            out[:, j] = sum(wi * f[:, j] for wi, f in zip(w, Fi))
        return out

    def orbits(s, z0, Dv, K, **kw):
        """x, y at K returns of the ray from z0 for every D in Dv, as arrays (K + 1, len(Dv)); nan after a state's ray leaves"""
        Dv = np.atleast_1d(np.asarray(Dv, float)); z = np.tile(np.array(z0, float).reshape(2, 1), (1, len(Dv))); X, Y = [z[0].copy()], [z[1].copy()]
        for _ in range(K):
            ok = np.isfinite(z[0]); zn = np.full_like(z, np.nan)
            if ok.any():
                zn[:, ok] = z[:, ok] + s.F(z[:, ok], Dv[ok], **kw)
            z = zn; X.append(z[0].copy()); Y.append(z[1].copy())
        return np.array(X), np.array(Y)


def count(xs, delta):
    R, _ = RE(); return R.half_echoes_to(xs, delta)[0]


# -------------------------------------------------------------------------------------------------------------- the leapfrog models
def leapfrog(f, x0, d1, K=400, vmax=50.0):
    """x_{n+1} = 2 x_n - x_{n-1} + f(x_n) with x_1 = x_0 + d1: the returns x_0 ... x_K of the map x'' = f(x), in half echoes.  The old map of ring_end.passage_map is d1 = f(x_0)"""
    xs = [x0, x0 + d1]
    for _ in range(K - 1):
        xs.append(2 * xs[-1] - xs[-2] + f(xs[-1]))
        if abs(xs[-1] - xs[-2]) > vmax or not np.isfinite(xs[-1]):
            break
    return xs


def quad_f(nf, D):
    """f(x) = a eps + b (x - xc)^2 of ring_end.normal_form at D (xc a straight line in eps)"""
    eps = D - nf["Dend"]; xc = nf["xc0"] + nf["xc1"] * eps
    return lambda x: nf["a"] * eps + nf["b"] * (x - xc) ** 2


def hermite_coeffs(P, x0):
    """for each pair (rows of pair_rows) the cubic f(q) = (q - qs)(q - qu)(al + be q), q = x - x0, with f' = tr - 2 at both zeros: the coefficients (c0, c1, c2, c3) of 1, q, q^2, q^3"""
    out = []
    for D, xs, ys, xu, yu, ts, tu in P:
        qs, qu = xs - x0, xu - x0; ms, mu = (ts - 2) / (qs - qu), (tu - 2) / (qu - qs); be = (mu - ms) / (qu - qs); al = ms - be * qs
        s1, p = qs + qu, qs * qu; out.append([al * p, p * be - al * s1, al - be * s1, be])
    return np.array(out)


def cubic_family(P, x0, Dend, deg=2):
    """f(x; D) with the four coefficients of the cubic through both rings and both traces fitted as polynomials of degree deg in D - D_end over the pairs below the end (they are symmetric in the
    two rings, so analytic through D_end), evaluated at any D"""
    C = hermite_coeffs(P, x0); cs = [polyfit(P[:, 0] - Dend, C[:, k], deg) for k in range(4)]
    def at(D):
        c = [np.polyval(cs[k], D - Dend) for k in range(4)]
        return lambda x: ((c[3] * (x - x0) + c[2]) * (x - x0) + c[1]) * (x - x0) + c[0]
    return at, cs


Z0 = (0.3646838, -0.867254)       # the stable ring of D 3.46221, which the rays of ring_end.py start from
D0 = 3.46220703125


def load_pairs(path, sampling="nq160"):
    rows = [r for r in csv.DictReader(open(path)) if r["sampling"] == sampling]
    return pair_rows(rows)


def below_files(root=SAMP1, dmax=D0 + 1e-9):
    out = []
    for f in sorted(os.listdir(root)):
        if f.endswith("_nq160.npz") and float(f[1:].split("_")[0]) <= dmax:
            out.append(os.path.join(root, f))
    return out


def first_step_table(fam, cur, Dend, Ds, K=None):
    """at the ring z0 of D_0: the first step P(z0; D) - z0 to first order in D - D_0, (I - J) z*'(D_0) (D - D_0), with J the ring's Jacobian (RK4 variational matrix) and z*' the slope of the
    stable ring from its curve, against the extrapolated exact step; and the first step of the rays above the end where it is known.  Rows: (D, first order x, y, extrapolated x, y)"""
    zT, Phi, alive = fam.exact(np.array(Z0).reshape(2, 1), len(fam.b) - 1); J = Phi[:, :, 0]; zp = ring_slope(cur, Dend, fam.Ds[-1])
    dPdD = (np.eye(2) - J) @ zp
    rows = []
    for D in Ds:
        f = fam.F(np.array(Z0).reshape(2, 1), D, last=5, deg=3)[:, 0]; rows.append((D, *(dPdD * (D - fam.Ds[-1])), *f))
    return J, zp, dPdD, rows
