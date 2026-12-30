#!/usr/bin/env python3
"""ring_stay.py: how long does light stay just above the end of the light rings? (#1335; notes/RING_STAY.md)

The half-echo return map P(z; D), z = (x, y) at phase 0, is that of ring_end.py.  Below the end of a pair of rings (D_end) it has two fixed points; above it a ray
started on the last stable ring stays near the ghost of the pair for a number of half echoes.  Everything here is built from the states at D <= D_end (rings, the
Jacobian and the map itself at any z) and from nothing above it, until a forecast is written.

    ring_stay.py frame     the D_end rule (rings only), the Jordan frame (X, V) of the map at the merger, the first step against D
    ring_stay.py split     the 31 % split into its parts, in three orders
    ring_stay.py exponent  the exponent of the count against D - D_end over D - D_end 1e-4 to 5e-3 for the old and the corrected maps
    ring_stay.py forecast  the return map extended in D from the states at or below the end, and the ray counts it gives (written before any ray)
    ring_stay.py score     the forecast against the rays (--mutate=scale fails it)
    ring_stay.py planted   a planted area-preserving map with a cubic term, from rest and not from rest (--mutate=start|cubic|deg)

ring_stay_tables.sh writes the tables of notes/RING_STAY.md, and the wave ends with ring_end_waves.py.  Float64, numpy; fits through la.  Needs the states of out-ringend (solution 1) and out-ringstay (the new D) as .npz files of light_rays_higher.py.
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
    c1 u + c2 u^2, found by a scan of joint_residual over 4000 points of (last D, last D + 0.05) and golden-section search inside the best cell.  Rings only; returns D_end"""
    a = P[:, 0].max() + 1e-6 if lo is None else lo; b = P[:, 0].max() + 0.05 if hi is None else hi
    g = np.linspace(a, b, 4001); r = [joint_residual(x, P) for x in g]; i = int(np.argmin(r)); a, b = g[max(i - 1, 0)], g[min(i + 1, len(g) - 1)]; w = (np.sqrt(5) - 1) / 2
    c, d = b - w * (b - a), a + w * (b - a); fc, fd = joint_residual(c, P), joint_residual(d, P)
    for _ in range(80):
        if fc < fd:
            b, d, fd = d, c, fc; c = b - w * (b - a); fc = joint_residual(c, P)
        else:
            a, c, fc = c, d, fd; d = a + w * (b - a); fd = joint_residual(d, P)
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


class FamilyBase:
    """the half-echo map P(z; D) at D beyond the states, by the polynomial in D through P(z; D_i) - z at states (all at or below the end of the pair).  A subclass gives Ds (the D of the
    states) and exact(z, i): P, its Jacobian and the alive flags at the i-th state's own D"""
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


class Family(FamilyBase):
    """the states are .npz files of light_rays_higher.py: one RK4 of the state's background per state and call, so no ray above the end enters"""
    def __init__(s, files, N=1600):
        R, L = RE(); s.L, s.N, s.b, s.Ds = L, N, [], []
        for f in sorted(files):
            b, _ = R.state_for(L, f); s.b.append(b); s.Ds.append(b.n + 2)
        o = np.argsort(s.Ds); s.b = [s.b[i] for i in o]; s.Ds = np.array(s.Ds)[o]

    def exact(s, z, i):
        """P, its Jacobian (2, 2, B) and the alive flags at the i-th state's own D"""
        b = s.b[i]; zz = np.array(z, float).reshape(2, -1)
        zT, Phi, ang, alive, _, tl = s.L.rk4(b, 0.0, b.Delta / 2, zz, s.N, xlim=(b.XLO, 1.0))
        return zT, Phi, alive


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


def ring_jacobian_step(fam, cur, Dend, z0, i=-1):
    """at the ring z0 of the i-th state (D_i): its Jacobian J (the variational matrix of one half echo), the slope z*' of the stable ring from the curves, and
    dP/dD = (I - J) z*' (from P(z*(D); D) = z*(D)): the first step of a ray of the ring at D is dP/dD (D - D_i) to first order in D - D_i"""
    i = i % len(fam.b); zT, Phi, alive = fam.exact(np.array(z0, float).reshape(2, 1), i); J = Phi[:, :, 0]; zp = ring_slope(cur, Dend, fam.Ds[i])
    return J, zp, (np.eye(2) - J) @ zp


def merger_frame(J, zc):
    """the Jordan frame of the Jacobian J = I + N at the merger (tr J = 2, N nilpotent), x kept as the position: e = (1, (J22 - 1) / J12) spans the null space of N, and
    V = J12 (y - y_c) - (J22 - 1) (x - x_c) is the coordinate that N moves along e: N (x, y) = V e.  Returns (e, the row (v_x, v_y) of V, the trace, det)"""
    J12, J22 = J[0, 1], J[1, 1]
    return np.array([1.0, (J22 - 1) / J12]), np.array([-(J22 - 1), J12]), float(np.trace(J)), float(np.linalg.det(J))


# -------------------------------------------------------------------------------------------------------------- a planted map
class HiddenMap:
    """a planted area-preserving map with known rings, traces and cubic term, in coordinates that are not the Jordan ones.  Hidden: V' = V + f(X; D), X' = X + V', with
    f = a eps + b X^2 + c3 X^3 + d eps X, eps = D - D_end.  Seen: x = X + xc + mu V, y = V.  A ray at a ring of D_0 starts at rest there and its first step at D is (1 + mu) f in x"""
    def __init__(s, Dend=3.4625, a=2.8, b=46.0, c3=190.0, d=1.5, xc=0.37, mu=-2.0 / 3.0):
        s.Dend, s.a, s.b, s.c3, s.d, s.xc, s.mu = Dend, a, b, c3, d, xc, mu

    def f(s, X, D):
        e = D - s.Dend; return s.a * e + s.b * X * X + s.c3 * X ** 3 + s.d * e * X

    def P(s, z, D):
        z = np.asarray(z, float).reshape(2, -1); X = z[0] - s.xc - s.mu * z[1]; V = z[1] + s.f(X, D); X = X + V
        return np.stack([X + s.xc + s.mu * V, V])

    def jac(s, z, D, h=1e-6):
        z = np.asarray(z, float).reshape(2, -1); J = np.zeros((2, 2, z.shape[1]))
        for j in range(2):
            dz = np.zeros_like(z); dz[j] = h; J[:, j] = (s.P(z + dz, D) - s.P(z - dz, D)) / (2 * h)
        return J

    def rings(s, D):
        """(x_s, y_s, x_u, y_u, tr_s, tr_u): the two fixed points near the merger, V = 0 and f = 0"""
        e = D - s.Dend; r = np.roots([s.c3, s.b, s.d * e, s.a * e]); r = np.sort(r[np.abs(r.imag) < 1e-12].real); r = r[np.argsort(np.abs(r))][:2]; r = np.sort(r)
        tr = [2 + s.b * 2 * X + 3 * s.c3 * X * X + s.d * e for X in r]; return (r[0] + s.xc, 0.0, r[1] + s.xc, 0.0, tr[0], tr[1])


class PlantedFamily(FamilyBase):
    def __init__(s, hm, Ds):
        s.hm, s.Ds, s.b = hm, np.array(Ds, float), [None] * len(Ds)

    def exact(s, z, i):
        zz = np.asarray(z, float).reshape(2, -1); return s.hm.P(zz, s.Ds[i]), s.hm.jac(zz, s.Ds[i]), np.ones(zz.shape[1], bool)




# -------------------------------------------------------------------------------------------------------------- the chain from the rings
def chain(fam, pairs, z0, mutate=None, deg=2):
    """everything the normal-form models take from the states below the end: D_end by the rule, the cubic f(x; D) through both rings and both traces, and the first step of a ray of the ring
    z0 of the last state, to first order in D - D_0.  Returns a dict; mutate = 'cubic' flips the cubic coefficient, 'start' is used by `models`"""
    Dend = joint_dend(pairs); cur = ring_curves(pairs, Dend); at, cs = cubic_family(pairs, z0[0], Dend, deg)
    if mutate == "cubic":
        cs[3] = -np.asarray(cs[3])
    J, zp, dPdD = ring_jacobian_step(fam, cur, Dend, z0)
    return dict(Dend=Dend, cur=cur, f=at, cs=cs, J=J, zp=zp, dPdD=dPdD, D0=float(fam.Ds[-1]), x0=float(z0[0]))


def model_counts(ch, D, delta, mutate=None, d1=None):
    """half echoes to |x - x_0| >= delta of the leapfrog x'' = f(x; D) with the cubic f of the chain and the first step d1 (default: first order from the rings; mutate = 'start' uses the old
    start d1 = f(x_0), V = 0 before the first push)"""
    f = ch["f"](D); x0 = ch["x0"]
    if d1 is None:
        d1 = ch["dPdD"][0] * (D - ch["D0"])
    if mutate == "start":
        d1 = f(x0)
    return count(leapfrog(f, x0, d1), delta)


def cmd_planted():
    """ring_stay.py planted [--mutate=start|cubic|deg]: a hidden area-preserving map with a known cubic term (HiddenMap: V' = V + f(X), X' = X + V', seen as x = X + xc + mu V), rings below
    its end, a ray of the last ring followed above it.  The chain of this module sees only the rings, the traces and the map at the last ring.  Checks: D_end of the rule, the cubic coefficient
    of f, the first step to first order, the extrapolated exact map (the count to 1e-6), f of the chain against the planted f.  --mutate=start (the old V = 0 start) fails
    the first step, --mutate=cubic (the sign of the cubic term) fails the cubic coefficient and f, --mutate=deg (the extrapolated map of degree 0 in D, the map of the last state) fails both extrapolated counts, from rest and not at rest.  The leapfrog count in the seen x is printed, not scored: the seen x carries mu V
    and the leapfrog of x alone misses it by 4 to 17 % here (the planted map has no other defect), which is the leapfrog's miss on the real rays"""
    hm = HiddenMap(); Dend = hm.Dend; Ds = Dend - np.array([0.040, 0.030, 0.022, 0.016, 0.011, 0.007, 0.0045, 0.0030, 0.0020])
    P = np.array([(D, *hm.rings(D)[:2], *hm.rings(D)[2:4], *hm.rings(D)[4:]) for D in Ds]); fam = PlantedFamily(hm, Ds)
    z0 = np.array([P[-1, 1], 0.0]); delta = 0.1; ch = chain(fam, P, z0, mutate=MUT)
    check("D_end of the rule", abs(ch["Dend"] - Dend) < 3e-5, f"{ch['Dend']:.7f} against the planted {Dend:.7f}")
    c3 = ch["cs"][3]; c3fit = float(np.polyval(c3, 0.0)); check("cubic coefficient of f at D_end (relative 1 %)", abs(c3fit / hm.c3 - 1) < 0.01, f"{c3fit:.2f} against {hm.c3:.2f}")
    rows = []
    for e in (0.0001, 0.0005, 0.002, 0.006):
        D = Dend + e; z = z0.reshape(2, 1); xs_ = [z0[0]]
        for _ in range(60):
            z = hm.P(z, D); xs_.append(float(z[0, 0]))
            if abs(xs_[-1] - xs_[0]) > 0.5:
                break
        true = count(xs_, delta); true1 = xs_[1] - xs_[0]
        first = ch["dPdD"][0] * (D - ch["D0"]); cm = model_counts(ch, D, delta, mutate=MUT)
        xo, _ = fam.orbits(z0, D, len(xs_) - 1, last=5, deg=0 if MUT == "deg" else 3); cp = count(xo[:, 0], delta)
        d1 = ch["dPdD"][0] * (D - ch["D0"]) if MUT != "start" else ch["f"](D)(z0[0])
        rows.append((e, true, cp, cm))
        print(f"  D - D_end {e:.4f}: planted {true:.4f}  extrapolated map {cp:.4f}  leapfrog {cm:.4f}   first step planted {true1:.6f} chain {d1:.6f}")
        check(f"first step within 5 % of the planted one at D - D_end {e}", abs(d1 / true1 - 1) < 0.05, f"{d1:.6f} against {true1:.6f}")
        check(f"extrapolated map count to 1e-6 at D - D_end {e}", abs(cp - true) < 1e-6, f"{cp:.6f} against {true:.6f}")
        fq = ch["f"](D)
        for q in (0.02, 0.05):
            check(f"f of the chain within 2 % of the planted f at q = {q}, D - D_end {e}", abs(fq(z0[0] + q) / hm.f(z0[0] + q - hm.xc, D) - 1) < 0.02,
                  f"{fq(z0[0] + q):.5f} against {hm.f(z0[0] + q - hm.xc, D):.5f}")
    v0 = 0.004; zm = np.array([z0[0] + hm.mu * v0, v0]).reshape(2, 1)
    for e in (0.0005, 0.002):
        D = Dend + e; z = zm.copy(); xs_ = [float(z[0, 0])]
        for _ in range(60):
            z = hm.P(z, D); xs_.append(float(z[0, 0]))
            if abs(xs_[-1] - xs_[0]) > 0.5:
                break
        true = count(xs_, delta); xo, _ = fam.orbits(zm[:, 0], D, len(xs_) - 1, last=5, deg=0 if MUT == "deg" else 3); cp = count(xo[:, 0], delta)
        print(f"  start with V = {v0} (not at rest), D - D_end {e:.4f}: planted {true:.4f}  extrapolated map {cp:.4f}")
        check(f"extrapolated map count to 1e-6 from a start with V = {v0} at D - D_end {e}", abs(cp - true) < 1e-6, f"{cp:.6f} against {true:.6f}")
    finish()


# -------------------------------------------------------------------------------------------------------------- the forecast
SOL = {1: dict(rings="ring_end_rings.csv", root=SAMP1, dmax=D0 + 1e-9, last=5, deg=3, K=6, Ds=[3.4685, 3.483, 3.49], delta=0.1, from_D=D0),
       2: dict(rings="ring_end_rings_s2.csv", root=SAMP2, dmax=3.73925 + 1e-9, last=4, deg=3, K=6, Ds=[3.74525, 3.75], delta=None, from_D=3.73925)}


def delta_scale():
    """delta of solution 2: 0.1 times L_2 / L_1, with L the ratio of the second to the third derivative of f at the double zero of the cubic f of the rings at D_end (the distance over which
    the cubic term catches up with the quadratic one)"""
    L = []
    for k in (1, 2):
        c = SOL[k]; P = load_pairs(os.path.join(HERE, c["rings"])); P = P[P[:, 0] <= c["dmax"]]; De = joint_dend(P); x0 = P[-1, 1]
        at, cs = cubic_family(P, x0, De, min(2, len(P) - 2)); co = [np.polyval(cs[j], 0.0) for j in range(4)]; p = np.poly1d(co[::-1])
        d1, d2, d3 = p.deriv(), p.deriv().deriv(), p.deriv().deriv().deriv(); r = np.roots(co[::-1]); qc = float(min(r, key=lambda z: abs(d1(z))).real); L.append(abs(d2(qc) / d3(qc)))
    return 0.1 * L[1] / L[0], L


def solution(k):
    """(pairs below the end, D_end by the rule, the stable ring of the last state, the state files)"""
    c = SOL[k]; P = load_pairs(os.path.join(HERE, c["rings"])); P = P[P[:, 0] <= c["dmax"]]; root = KW.get(f"root{k}", c["root"]); nq = KW.get("nq", "160")
    files = [os.path.join(root, f) for f in sorted(os.listdir(root)) if f.endswith(f"_nq{nq}.npz") and float(f[1:].split("_")[0]) <= c["dmax"]]
    return P, joint_dend(P), np.array([P[-1, 1], P[-1, 2]]), files


def cmd_forecast():
    """ring_stay.py forecast --sol=1|2 [--N=1600] [--K=6] [--D=D1,D2] [--nq=160 --root1=DIR --root2=DIR] [--out=CSV]: the half echoes at each D from the ring of the last state below the end: the scored forecast (the exact
    return map extended in D: P(z; D) - z by the polynomial of degree deg in D through the last `last` states) and the leapfrogs of the cubic of the rings (not scored).  Only states
    at or below the end are read"""
    k = int(KW.get("sol", "1")); c = SOL[k]; N = int(KW.get("N", "1600")); K = int(KW.get("K", str(c["K"]))); Ds = [float(v) for v in KW["D"].split(",")] if "D" in KW else c["Ds"]
    delta = c["delta"] if c["delta"] is not None else delta_scale()[0]
    P, Dend, z0, files = solution(k); fam = Family(files, N=N); assert abs(fam.Ds[-1] - c["from_D"]) < 1e-6, fam.Ds
    print(f"solution {k}: D_end {Dend:.6f} (rule, {len(P)} pairs), start ({z0[0]:.10f}, {z0[1]:.10f}) at D {fam.Ds[-1]:.5f}, delta {delta:.5f}, states {list(fam.Ds)}, N {N}, last {c['last']} deg {c['deg']}", flush=True)
    X, Y = fam.orbits(z0, Ds, K, last=c["last"], deg=c["deg"]); ch = chain(fam, P, z0); rows = []
    for j, D in enumerate(Ds):
        xs_ = list(X[:, j]); cp = count(xs_, delta); f = ch["f"](D); x0 = z0[0]; dd = D - ch["D0"]
        mods = dict(old=count(leapfrog(f, x0, f(x0)), delta), half=count(leapfrog(f, x0, f(x0) / 2), delta), first_order=count(leapfrog(f, x0, ch["dPdD"][0] * dd), delta))
        rows.append(dict(sol=k, D=D, D_minus_end=D - Dend, delta=delta, N=N, last=c["last"], deg=c["deg"], map=cp, **mods, returns=" ".join(f"{v:.6f}" for v in xs_)))
        print(f"  D {D:.5f} (D - D_end {D - Dend:.5f}): extrapolated map {cp:.4f}   old {mods['old']:.4f} half {mods['half']:.4f} first order {mods['first_order']:.4f}   x: {rows[-1]['returns']}", flush=True)
    if "out" in KW:
        with open(KW["out"], "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


# -------------------------------------------------------------------------------------------------------------- the first step
def ray_returns(path=os.path.join(HERE, "ring_end_rays.csv")):
    """{state: [(x, y) at return 0, 1, 2, ...]} of the table of ring_end.py rays, with D"""
    out = {}
    for r in csv.DictReader(open(path)):
        d = out.setdefault(r["state"], dict(D=float(r["D"]), z=[])); d["z"].append((float(r["x"]), float(r["y"])))
    return out


def cmd_frame():
    """ring_stay.py frame [--N=1600] [--out=CSV]: at the stable ring z0 of the last state below the end: the Jacobian J of one half echo, the Jordan frame of J (a nilpotent N = J - I at the
    merger: x is the position and V = J12 (y - y_c) - (J22 - 1) (x - x_c) the velocity along it), the slope z*' of the ring in D and dP/dD = (I - J) z*'.  Table: the first step of the ray at each D
    of ring_end_rays.csv (above the end) against the old start f(x_0), the half start f / 2, the first order dP/dD (D - D_0) and the ratio of the delayed-kick theory,
    (dP/dD)_x / (V . dP/dD), the share of f that a ray moves in its first half echo when it starts from a ring"""
    N = int(KW.get("N", "1600")); P, Dend, z0, files = solution(1); fam = Family(files, N=N); ch = chain(fam, P, z0); J, dP = ch["J"], ch["dPdD"]
    e, vrow, tr, det = merger_frame(J, z0)
    print(f"J of the ring at D {fam.Ds[-1]:.5f}: [[{J[0,0]:.6f} {J[0,1]:.6f}] [{J[1,0]:.6f} {J[1,1]:.6f}]]  trace {tr:.6f} det {det:.6f}")
    print(f"null vector e = (1, {e[1]:.6f}); V = {vrow[0]:.6f} (x - x_c) + {vrow[1]:.6f} (y - y_c); z*' = ({ch['zp'][0]:.6f}, {ch['zp'][1]:.6f}); dP/dD = ({dP[0]:.6f}, {dP[1]:.6f}); V . dP/dD = {vrow @ dP:.6f}")
    share = dP[0] / (vrow @ dP); print(f"delayed-kick share of f in the first step: {share:.5f}")
    rays = ray_returns(); rows = []; seen = set()
    for st, d in sorted(rays.items(), key=lambda kv: kv[1]["D"]):
        D = d["D"]
        if D <= Dend or round(D, 6) in seen or len(d["z"]) < 2:
            continue
        seen.add(round(D, 6)); f0 = ch["f"](D)(z0[0]); d1 = d["z"][1][0] - d["z"][0][0]; fo = dP[0] * (D - ch["D0"])
        rows.append(dict(D=D, D_minus_end=D - Dend, f_x0=f0, first_step_ray=d1, ratio_ray=d1 / f0, first_order=fo, ratio_first_order=fo / f0, f_eps_from_V=(vrow @ dP) * (D - ch["D0"])))
        r = rows[-1]; print(f"  D {D:.5f}: f(x_0) {f0:.6f}  ray first step {d1:.6f} ({d1 / f0:.4f} f)  first order {fo:.6f} ({fo / f0:.4f} f)  V.dP/dD (D-D_0) {r['f_eps_from_V']:.6f}")
    if "out" in KW and rows:
        with open(KW["out"], "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


# -------------------------------------------------------------------------------------------------------------- the split of the miss
def model_table(fam, P, z0, Ds, delta=0.1):
    """counts of the leapfrogs at each D: start in (old: d1 = f(x_0), half: f / 2, first: first order from the rings) and f in (quad: the normal form of ring_end.py at the D_end of the rule,
    cubic: the cubic of the rings with its coefficients as polynomials in D).  Returns (chain, {D: {(start, f): count}})"""
    R, _ = RE(); Dend = joint_dend(P); ch = chain(fam, P, z0); nf = R.normal_form(P[:, 0], P[:, 1], P[:, 3], P[:, 5], P[:, 6], Dend=Dend); x0 = z0[0]; out = {}
    for D in Ds:
        fq, fc = quad_f(nf, D), ch["f"](D); dd = ch["dPdD"][0] * (D - ch["D0"]); out[D] = {}
        for fn, f in (("quad", fq), ("cubic", fc)):
            for sn, d1 in (("old", f(x0)), ("half", f(x0) / 2), ("first", dd)):
                out[D][(sn, fn)] = count(leapfrog(f, x0, d1), delta)
    return ch, nf, out


ORDERS = {"S1,S2,H": [("old", "quad"), ("half", "quad"), ("first", "quad"), ("first", "cubic")],
          "S1,H,S2": [("old", "quad"), ("half", "quad"), ("half", "cubic"), ("first", "cubic")],
          "H,S1,S2": [("old", "quad"), ("old", "cubic"), ("half", "cubic"), ("first", "cubic")]}
PARTS = {"S1,S2,H": ("S1", "S2", "H"), "S1,H,S2": ("S1", "H", "S2"), "H,S1,S2": ("H", "S1", "S2")}


def cmd_split():
    """ring_stay.py split [--N=1600] [--out=CSV]: the miss of the old map at each D of the rays (ring_end_rays.csv, delta 0.1, low end of the count) split into S1 (the half-step start in place of
    the full push), S2 (the first step of the first-order theory in place of the half) and H (the cubic of the rings and the D dependence of its coefficients in place of the quadratic normal form),
    taken in three orders, and the rest; each part is a difference of counts as a share of the ray's count.  The S1 and S2 parts are one change of the start (old -> first order) cut in two"""
    N = int(KW.get("N", "1600")); P, Dend, z0, files = solution(1); fam = Family(files, N=N); rays = ray_returns(); R, _ = RE()
    cnt = {}
    for r in csv.DictReader(open(os.path.join(HERE, "ring_end_rays.csv"))):
        if r["return"] == "0" and round(float(r["D"]), 6) not in cnt and float(r["D"]) > Dend:
            cnt[round(float(r["D"]), 6)] = float(r["half_echoes_0.1_low"])
    Ds = sorted(cnt); ch, nf, tab = model_table(fam, P, z0, Ds); rows = []
    print(f"D_end {Dend:.6f}; quad normal form a {nf['a']:.4f} b {nf['b']:.3f}; first-order first step share of f at the first D above: see `frame`")
    for D in Ds:
        ray = cnt[round(D, 6)]; row = dict(D=D, D_minus_end=D - Dend, ray=ray, **{f"{s}_{f}": tab[D][(s, f)] for s in ("old", "half", "first") for f in ("quad", "cubic")})
        for o, seq in ORDERS.items():
            c = [tab[D][k] for k in seq]; names = PARTS[o]
            for i, nm in enumerate(names):
                row[f"{o}:{nm}_pct"] = 100 * (c[i + 1] - c[i]) / ray
            row[f"{o}:rest_pct"] = 100 * (ray - c[-1]) / ray
        row["total_pct"] = 100 * (ray - tab[D][("old", "quad")]) / ray; rows.append(row)
        print(f"D {D:.5f}  ray {ray:.4f}  old {tab[D][('old', 'quad')]:.4f}  half {tab[D][('half', 'quad')]:.4f}  first-order start {tab[D][('first', 'quad')]:.4f}  cubic+first {tab[D][('first', 'cubic')]:.4f}   miss of old {row['total_pct']:+.1f} %")
        for o in ORDERS:
            print("     [" + o + "]  " + "  ".join(f"{nm} {row[f'{o}:{nm}_pct']:+6.1f}" for nm in PARTS[o]) + f"  rest {row[f'{o}:rest_pct']:+6.1f}  (% of the ray's count)")
    if "out" in KW:
        with open(KW["out"], "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


# -------------------------------------------------------------------------------------------------------------- the exponent
EXP_RAY_D = [3.46275703125, 3.46300703125, 3.46400703125, 3.46455078125, 3.46689453125]


def window_slopes(Dd, T, Dend):
    """slopes of ln T against ln (D - D_end) over every window of three or more consecutive points (R.exponent, a straight line through la.polyfit): (all points, median of the windows, min, max)"""
    R, _ = RE(); n = len(Dd); sl = [R.exponent(Dd[i:j], T[i:j], Dend) for i in range(n) for j in range(i + 3, n + 1)]
    return R.exponent(Dd, T, Dend), float(np.median(sl)), min(sl), max(sl)


def slopes(rows, Dend):
    """prints the slopes of ln T against ln (D - Dend) of every count column of the rows: at the five D of the rays and at every row"""
    sel = [r for r in rows if r["D"] in EXP_RAY_D]; Dd = np.array([r["D"] for r in sel]); print(f"D_end {Dend:.6f}")
    for name in ("ray_low", "ray_high", "map", "old_quad", "half_quad", "first_cubic"):
        T = np.array([r[name] for r in sel]); res = window_slopes(Dd, T, Dend)
        print(f"slope {name:12s} at the five ray D: all {res[0]:+.3f}  windows median {res[1]:+.3f} range {res[2]:+.3f} to {res[3]:+.3f}")
    Dd = np.array([r["D"] for r in rows])
    for name in ("map", "old_quad", "half_quad", "first_cubic"):
        T = np.array([r[name] for r in rows]); r_ = window_slopes(Dd, T, Dend); print(f"slope {name:12s} at all {len(rows)} D: all {r_[0]:+.3f}  windows median {r_[1]:+.3f} range {r_[2]:+.3f} to {r_[3]:+.3f}")


def cmd_exponent():
    """ring_stay.py exponent [--N=800] [--K=12] [--out=CSV] | --reslope=CSV --Dend=X (the slopes of a table already made, with another D_end): the count against D - D_end at the five D of the rays below 3.4669 and at log-spaced D - D_end from 1e-4 to 5e-3: the rays (low end at the
    first D), the extrapolated return map and the leapfrogs (old start with the quadratic normal form, first-order start with the cubic of the rings), with the slope of ln T on ln (D - D_end) of each,
    over all points and over every window of three or more.  D_end is the one of the rule"""
    if "reslope" in KW:
        slopes([{k: (float(v) if k != "D" else float(v)) for k, v in r.items()} for r in csv.DictReader(open(KW["reslope"]))], float(KW["Dend"])); return
    N = int(KW.get("N", "800")); K = int(KW.get("K", "12")); P, Dend, z0, files = solution(1); fam = Family(files, N=N); R, _ = RE()
    Dg = sorted(set(EXP_RAY_D) | {Dend + e for e in np.geomspace(1e-4, 5e-3, 7)}); X, Y = fam.orbits(z0, Dg, K, last=SOL[1]["last"], deg=SOL[1]["deg"])
    ch, nf, tab = model_table(fam, P, z0, Dg); rays = {round(r["D"], 6): r for r in ray_returns().values()}; csvr = list(csv.DictReader(open(os.path.join(HERE, "ring_end_rays.csv"))))
    low = {round(float(r["D"]), 6): (float(r["half_echoes_0.1_low"]), float(r["half_echoes_0.1_high"])) for r in csvr if r["return"] == "0"}
    rows = []
    for j, D in enumerate(Dg):
        rl = low.get(round(D, 6), (float("nan"),) * 2)
        rows.append(dict(D=D, D_minus_end=D - Dend, ray_low=rl[0], ray_high=rl[1], map=count(list(X[:, j]), 0.1), old_quad=tab[D][("old", "quad")], first_cubic=tab[D][("first", "cubic")], half_quad=tab[D][("half", "quad")]))
        print("  " + "  ".join(f"{k} {v:.5g}" if isinstance(v, float) else f"{k} {v}" for k, v in rows[-1].items()), flush=True)
    slopes(rows, Dend)
    if "out" in KW:
        with open(KW["out"], "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


# -------------------------------------------------------------------------------------------------------------- the score
def ray_count_from_x(xs, delta):
    """half echoes to |x - x_0| >= delta from the returns of a ray (nan after it left): the low end of ring_end.half_echoes_to; the high end needs the part of the half echo in which it left,
    so a count between the last return and the departure is flagged with the second value True"""
    R, _ = RE(); lo, hi = R.half_echoes_to(xs, delta, float("nan")); return lo, bool(np.isnan(hi))


def cmd_score():
    """ring_stay.py score FORECAST.csv RAYS.csv [--bar_near=0.05 --bar_far=0.10 --near=0.01] [--out=CSV [--append] --config=NAME]: the forecast (column `map`, and the unscored leapfrogs) against the ray at each D of the forecast, the
    relative miss against the bar (5 % within 0.01 of D_end, 10 % beyond).  A ray that left the domain before it was delta away at a return counts as its low end and is flagged.
    --mutate=scale multiplies the forecast by 1.12: the bar must then fail (exit 1)"""
    fc = list(csv.DictReader(open(ARGS[1]))); rays = {}
    for r in csv.DictReader(open(ARGS[2])):
        d = rays.setdefault(round(float(r["D"]), 6), []); d.append(float(r["x"]))
    near, bn, bf = float(KW.get("near", 0.01)), float(KW.get("bar_near", 0.05)), float(KW.get("bar_far", 0.10)); rows = []
    for r in fc:
        D = float(r["D"]); ray, left = ray_count_from_x(rays[round(D, 6)], float(r["delta"])); bar = bn if float(r["D_minus_end"]) <= near else bf; row = dict(sol=r["sol"], D=D, D_minus_end=float(r["D_minus_end"]), delta=float(r["delta"]), ray=ray, left_before_delta=left, bar=bar)
        for k in ("map", "old", "half", "first_order"):
            v = float(r[k]) * (1.12 if (MUT == "scale" and k == "map") else 1.0); row[k] = v; row[k + "_miss"] = v / ray - 1
        rows.append(row)
        print(f"solution {r['sol']} D {D:.5f}: ray {ray:.4f}{' (left the domain)' if left else ''}  forecast {row['map']:.4f} ({100 * row['map_miss']:+.2f} %, bar {100 * bar:.0f} %)   unscored: old {100 * row['old_miss']:+.1f} %, half {100 * row['half_miss']:+.1f} %, first order {100 * row['first_order_miss']:+.1f} %")
        check(f"solution {r['sol']} D {D:.5f} within {100 * bar:.0f} %", abs(row["map_miss"]) <= bar, f"{100 * row['map_miss']:+.2f} %")
    if "out" in KW:
        new = not os.path.exists(KW["out"]) or "append" not in KW
        with open(KW["out"], "w" if new else "a", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["config"] + list(rows[0])); new and w.writeheader(); w.writerows({"config": KW.get("config", ""), **r} for r in rows)
    finish()


if __name__ == "__main__":
    cmds = {"planted": cmd_planted, "forecast": cmd_forecast, "frame": cmd_frame, "split": cmd_split, "exponent": cmd_exponent, "score": cmd_score}
    if not ARGS or ARGS[0] not in cmds:
        sys.exit(__doc__)
    cmds[ARGS[0]]()
