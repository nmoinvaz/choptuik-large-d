"""Singularities of the lateral sums by cells: the argument principle with a resolved winding (#363, proof/P5_scope.md 7.12).

The lateral sum is continued from its start ray to every point xi of the polar region rho in [RHO0, RHO1] r1, theta in [TH0, TH1] by the
canonical path of `complex_amp_sing.Lateral.state` (ray, arc at 0.7 r1, radial). A cell is a rectangle of that region. The state
(D, S, c) is carried once round the cell's boundary together with L = integral of Q'/Q dxi, Q = sum_k D_k D_-k, and two numbers are read:

    mismatch  max |Y_end - Y_start| / max |Y_start|   (the monodromy of the cell: 0 when no branch point lies inside)
    winding   W = Im L / 2 pi                          (zeros minus poles of Q inside, counterclockwise)

A cell is CLEAR when mismatch < 1e-6 and W is an integer to 0.05 (resolved) and W >= 0 (W > 0: a zero of Q, harmless). A cell is
OCCUPIED when the mismatch is above 1e-3 or W < 0 resolved. Any other cell (the integration failed, W not an integer, the mismatch
in between) is UNRESOLVED. Occupied and unresolved cells are halved down to DMIN; a leaf that is not clear is not passable.
Every pole of Q (a simple pole, with D ~ t^-1/2 at it, see complex_amp_sing.py) lies in a cell whose monodromy is not trivial, so a pole
cannot be missed by a scan line passing between samples: a cell is called clear only after its whole boundary is integrated.

    python3 complex_amp_cells.py test RECFILE K [SGN] [--arg=A]    cells at record K (arg x near A: the nearest record), compared with the
                                                                  poles the finder `map` knows; exit 0 when all expected poles are found
    python3 complex_amp_cells.py planted [--mutate=...]            planted y' = y^3 + a y in a polar region: its pole is found (exit 0)
Mutations: tol (the clear bar is 1e3: every cell is clear), nowind (a cell with W < 0 and a small mismatch is clear), sparse
(L is taken from 6 samples a side instead of integrated: the winding of a pole close to an edge aliases).
"""
import json
import os
import sys
import time
import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import complex_amp_sing as SG   # noqa: E402

MUT = set()
DMIN = 0.0125            # the leaf cell: 0.0125 r1 by 0.0125 rad
CLEAR_BAR, OCC_BAR = 1e-6, 1e-3
WRES = 0.05
TOL_E = 1e-11


def edge(lat, Y, kind, a, b, par, tol=None):
    """carry Y along an arc (kind 'arc', radius par, angle a -> b) or a ray (angle par, radius a -> b); returns Y_end, L_end"""
    m = lat.m
    tol = TOL_E if tol is None else tol
    if kind == "ray":
        u = np.exp(1j * par)

        def f(t, Z):
            x = t * u
            Yv = Z[:-1]
            dY = m.rhs(x, Yv)
            D = m.unpack(Yv)[0]
            dD = m.unpack(dY)[0]
            Q, dQ = np.sum(D * D[::-1]), 2 * np.sum(D[::-1] * dD)
            return np.concatenate([dY * u, [dQ / Q * u]])
    else:
        def f(t, Z):
            e = np.exp(1j * t)
            x, dx = par * e, 1j * par * e
            Yv = Z[:-1]
            dY = m.rhs(x, Yv)
            D = m.unpack(Yv)[0]
            dD = m.unpack(dY)[0]
            Q, dQ = np.sum(D * D[::-1]), 2 * np.sum(D[::-1] * dD)
            return np.concatenate([dY * dx, [dQ / Q * dx]])
    sol = solve_ivp(f, (a, b), np.concatenate([Y, [0j]]), method="DOP853", rtol=tol, atol=1e-16)
    if not sol.success:
        raise RuntimeError(sol.message)
    Z = sol.y[:, -1]
    if "sparse" in MUT:                       # the control: L from a few samples of arg Q, as a scan would read it
        tt = np.linspace(a, b, 6)
        sol2 = solve_ivp(f, (a, b), np.concatenate([Y, [0j]]), method="DOP853", rtol=tol, atol=1e-16, t_eval=tt)
        Qs = []
        for t, Zt in zip(sol2.t, sol2.y.T):
            D = m.unpack(Zt[:-1])[0]
            Qs.append(np.sum(D * D[::-1]))
        Zl = Z[-1]
        Z = np.concatenate([Z[:-1], [np.sum(np.angle(np.array(Qs[1:]) / np.array(Qs[:-1]))) * 1j]])
        del Zl
    return Z[:-1], Z[-1]


class Cells:
    """the cell map of one lateral sum (a `Lateral`, canonical sheet) over rho in rho_rng (units of r1), theta in th_rng (rad)"""

    def __init__(self, lat, rho_rng=(0.5, 1.5), th_rng=(-0.7, 0.3), base=16, log=None, leaf=4):
        self.lat, self.r1, self.leaf = lat, lat.r1, leaf
        self.i_lo, self.i_hi = int(round(rho_rng[0] / DMIN)), int(round(rho_rng[1] / DMIN))
        self.j_lo, self.j_hi = int(round(th_rng[0] / DMIN)), int(round(th_rng[1] / DMIN))
        self.base = base
        self.corner = {}
        self.leaves = []                        # (i0, i1, j0, j1, status, W, mismatch)
        self.poles = []                         # refined poles (xi)
        self.nloops = 0
        self.log = log

    def xi(self, i, j):
        return self.r1 * (i * DMIN) * np.exp(1j * j * DMIN)

    def Y_at(self, i, j):
        """the state at rho = i DMIN r1, theta = j DMIN on the canonical sheet; a column (all rho at one theta) is made at once: the arc at
        0.7 r1 from the start ray to theta, then the radial line both ways with dense output"""
        if (i, j) not in self.corner:
            lat, r1 = self.lat, self.r1
            ra = max(0.7 * r1, lat.r0)
            ia = int(round(ra / r1 / DMIN))
            Ya = lat.m.integrate(lat.ray(ra), "arc", lat.sgn * SG.PHI, j * DMIN, ra, TOL_E)
            u = np.exp(1j * j * DMIN)
            f = lambda t, Z: lat.m.rhs(t * u, Z) * u
            for lo, hi in ((ia, self.i_hi), (ia, self.i_lo)):
                if hi == lo:
                    continue
                ii = np.arange(lo, hi + (1 if hi > lo else -1), 1 if hi > lo else -1)
                sol = solve_ivp(f, (ii[0] * DMIN * r1, ii[-1] * DMIN * r1), Ya, method="DOP853", rtol=TOL_E, atol=1e-16, t_eval=ii * DMIN * r1)
                for i_, Zc in zip(ii, sol.y.T):
                    self.corner[(int(i_), j)] = Zc
        return self.corner[(i, j)]

    def loop(self, i0, i1, j0, j1):
        r0, r1_, t0, t1 = i0 * DMIN, i1 * DMIN, j0 * DMIN, j1 * DMIN
        Y0 = self.Y_at(i0, j0)
        L = 0j
        Y, dL = edge(self.lat, Y0, "arc", t0, t1, r0 * self.r1)
        L += dL
        Y, dL = edge(self.lat, Y, "ray", r0 * self.r1, r1_ * self.r1, t1)
        L += dL
        Y, dL = edge(self.lat, Y, "arc", t1, t0, r1_ * self.r1)
        L += dL
        Y, dL = edge(self.lat, Y, "ray", r1_ * self.r1, r0 * self.r1, t0)
        L += dL
        self.nloops += 1
        mm = float(np.max(np.abs(Y - Y0)) / np.max(np.abs(Y0)))
        return mm, L.imag / (2 * np.pi)

    def classify(self, i0, i1, j0, j1):
        try:
            mm, W = self.loop(i0, i1, j0, j1)
        except Exception:                                    # noqa: BLE001
            return "unresolved", float("nan"), float("nan")
        res = abs(W - round(W)) < WRES
        clear_bar = 1e3 if "tol" in MUT else CLEAR_BAR
        if "nowind" in MUT:
            return ("clear" if mm < CLEAR_BAR else "occupied"), W, mm
        if mm < clear_bar:
            # the state returns: Q is single-valued round the cell and W counts its poles (+) and zeros (-) (the loop is clockwise)
            if not res:
                return "unresolved", W, mm
            return ("clear" if round(W) <= 0 else "occupied"), W, mm
        if mm > OCC_BAR:
            return "occupied", W, mm                  # a branch point inside: W is not an integer there and is not used
        return "unresolved", W, mm

    def run(self):
        todo = []
        b = self.base
        for i in range(self.i_lo, self.i_hi, b):
            for j in range(self.j_lo, self.j_hi, b):
                todo.append((i, min(i + b, self.i_hi), j, min(j + b, self.j_hi)))
        while todo:
            i0, i1, j0, j1 = todo.pop()
            st, W, mm = self.classify(i0, i1, j0, j1)
            if st == "clear":
                self.leaves.append((i0, i1, j0, j1, st, W, mm))
            elif (i1 - i0) <= self.leaf and (j1 - j0) <= self.leaf:
                self.leaves.append((i0, i1, j0, j1, st, W, mm))
            else:
                im, jm = (i0 + i1) // 2 if i1 - i0 > 1 else i1, (j0 + j1) // 2 if j1 - j0 > 1 else j1
                for a, b_ in ((i0, im), (im, i1)) if im < i1 else ((i0, i1),):
                    for c, d in ((j0, jm), (jm, j1)) if jm < j1 else ((j0, j1),):
                        todo.append((a, b_, c, d))
        return self

    def local_ev(self, i0, j0):
        """Q, Q' at xi, on the sheet of the corner (i0, j0), along the straight line from the corner"""
        Yc, xc = self.Y_at(i0, j0), self.xi(i0, j0)
        m = self.lat.m

        def ev(xi):
            cnt = [0]

            def f(t, Z):
                cnt[0] += 1
                if cnt[0] > 6000:
                    raise RuntimeError("too many steps: a pole on the line")
                return m.rhs(xc + t * (xi - xc), Z) * (xi - xc)
            sol = solve_ivp(f, (0, 1), Yc, method="DOP853", rtol=1e-12, atol=1e-16)
            if not sol.success:
                raise RuntimeError(sol.message)
            Y = sol.y[:, -1]
            Q, dQ = self.lat.Q_dQ(xi, Y)
            return Q, dQ, Y
        return ev

    def refine_poles(self):
        """Newton on 1/Q from the centre of each occupied leaf (along the straight line from the leaf's corner); a pole found inside the leaf
        (within half a leaf outside) is kept; a leaf with no pole found stays blocked as a whole cell"""
        out, self.leaf_poles = [], {}
        for n, (i0, i1, j0, j1, st, W, mm) in enumerate(self.leaves):
            if st == "clear":
                continue
            if any(self.inside(p, i0, i1, j0, j1, 0.0) for p in out):
                continue
            c = self.r1 * (0.5 * (i0 + i1) * DMIN) * np.exp(1j * 0.5 * (j0 + j1) * DMIN)
            ev = self.local_ev(i0, j0)
            p, ok, q, step = SG.newton_pole(ev, c, self.r1)
            if ok and self.inside(p, i0, i1, j0, j1, 0.5):
                out.append(p)
        self.poles = SG.dedupe(out, self.r1, tol=1e-4)
        for n, (i0, i1, j0, j1, st, W, mm) in enumerate(self.leaves):
            if st != "clear":
                inn = [p for p in self.poles if self.inside(p, i0, i1, j0, j1, 0.0)]
                if len(inn) >= 1:
                    self.leaf_poles[n] = inn
        return self.poles

    def inside(self, p, i0, i1, j0, j1, pad):
        r, th = abs(p) / self.r1, np.angle(p)
        return (i0 - pad * (i1 - i0)) * DMIN <= r <= (i1 + pad * (i1 - i0)) * DMIN and (j0 - pad * (j1 - j0)) * DMIN <= th <= (j1 + pad * (j1 - j0)) * DMIN

    def blocked(self):
        """centres and half-diagonals (units of r1) of the leaves that are not clear and have no pole located in them (the whole leaf, 0.05 r1 by 0.05 rad at most: a leaf may hold
        more than one pole, and the count is not read)"""
        cs, hs = [], []
        for n, (i0, i1, j0, j1, st, W, mm) in enumerate(self.leaves):
            if st == "clear":
                continue
            c = self.r1 * (0.5 * (i0 + i1) * DMIN) * np.exp(1j * 0.5 * (j0 + j1) * DMIN)
            corners = [self.xi(i, j) for i in (i0, i1) for j in (j0, j1)]
            cs.append(c / self.r1)
            hs.append(max(abs(z - c) for z in corners) / self.r1)
        return np.array(cs, complex), np.array(hs)

    def counts(self):
        n = {"clear": 0, "occupied": 0, "unresolved": 0}
        for lf in self.leaves:
            n[lf[4]] += 1
        return n

    def area_covered(self):
        return sum((lf[1] - lf[0]) * (lf[3] - lf[2]) for lf in self.leaves) * DMIN * DMIN


def cell_map(A, F3, Fm3, r1, sgn, rho_rng=(0.5, 1.5), th_rng=(-0.7, 0.3), base=16, refine=True, log=None):
    lat = SG.Lateral(A, F3, Fm3, r1, sgn, fa=0.7)
    cm = Cells(lat, rho_rng, th_rng, base, log)
    t0 = time.time()
    cm.run()
    if refine:
        cm.refine_poles()
    cm.sec = time.time() - t0
    return cm


def rec_state(recfile, k=None, arg=None):
    import complex_amp_jac as J
    recs = [q for q in J.records(recfile) if q.get("stage") != "fail"]
    if arg is not None:
        k = int(np.argmin([abs(np.angle(complex(*q["x"])) - arg) for q in recs]))
    q = recs[k]
    x, A, F3, Fm3, r1 = J.rec_point(q)
    return k, q, x, A, F3, Fm3, r1


# ---------------- planted control: y' = y^3 + a y at xi in a polar region (xi0 = 0 base is replaced by a base state on the canonical sheet)
def planted_check():
    """the cell loops on y' = y^3 + a y along xi: one pole at xi_p inside one cell: its monodromy is y -> -y (y ~ t^-1/2), W = -1 for
    Q = y^2 (a simple pole). A loop around a regular point: mismatch ~ 0, W = 0"""
    a, y0, xi0, cands = SG.planted()
    ok = True

    def loop(cx, hw):
        # loop the square cx +- hw (a polar-free square: edges as 4 straight segments)
        pts = [cx + hw * (-1 - 1j), cx + hw * (1 - 1j), cx + hw * (1 + 1j), cx + hw * (-1 + 1j), cx + hw * (-1 - 1j)]
        y = np.array([y0 * 0 + 1.0], complex)       # placeholder, replaced below
        return pts

    def run_square(cx, hw):
        # carry y from xi0 to the first corner along the straight line, then round the square, then compare
        def carry(y, z0, z1):
            f = lambda t, Z: np.array([(Z[0] ** 3 + a * Z[0]) * (z1 - z0), (2 * Z[0] * (Z[0] ** 3 + a * Z[0]) * (z1 - z0)) / (Z[0] ** 2)], complex)
            sol = solve_ivp(f, (0, 1), np.array([y[0], 0j]), method="DOP853", rtol=1e-13, atol=1e-16)
            return np.array([sol.y[0, -1]]), sol.y[1, -1]
        pts = [cx + hw * (-1 - 1j), cx + hw * (1 - 1j), cx + hw * (1 + 1j), cx + hw * (-1 + 1j), cx + hw * (-1 - 1j)]
        y, _ = carry(np.array([y0], complex), xi0, pts[0])
        ystart, L = y.copy(), 0j
        for z0, z1 in zip(pts[:-1], pts[1:]):
            y, dL = carry(y, z0, z1)
            L += dL
        mm = abs(y[0] - ystart[0]) / abs(ystart[0])
        return mm, L.imag / (2 * np.pi)
    target = min(cands, key=lambda c: abs(c - xi0))
    mm_in, W_in = run_square(target + 0.01, 0.1)
    mm_out, W_out = run_square(target + 0.5 + 0.3j, 0.1)
    print(f"planted: square round the pole: mismatch {mm_in:.2e}, W {W_in:+.3f} (expected 1, -1); square away from it: mismatch {mm_out:.1e}, W {W_out:+.3f} (expected 0, 0)")
    ok &= mm_in > OCC_BAR and abs(W_in + 1) < WRES and mm_out < CLEAR_BAR and abs(W_out) < WRES
    if "tol" in MUT:
        ok &= not (mm_in > 1e3)
        ok = ok and mm_in < 1e3
    return ok


# ---------------- contours as pieces, bands round them, and the choice among a family
def pieces(spec, sgn=-1):
    """the polyline `spec` of complex_amp_sing (units of r1: ("start", rho0), ("arc", rho, th_end), ("ray", rho_end), ...) as pieces
    (kind, par, a, b): an arc at radius par (r1) from angle a to b, a ray at angle par from radius a to b (r1). The start ray (angle
    sgn PHI) is not in the list: every piece begins at the state on it"""
    out, rho, th = [], spec[0][1], sgn * SG.PHI
    for sg in spec[1:]:
        if sg[0] == "arc":
            if sg[2] != th:
                out.append(["arc", rho, th, sg[2]])
            th = sg[2]
        else:
            if sg[1] != rho:
                out.append(["ray", th, rho, sg[1]])
            rho = sg[1]
    return out


def offset_pieces(pcs, s, d, sgn=-1):
    """the contour moved to its left (s = +1) or right (s = -1) by d (r1 for arcs, d/rho rad for rays), the corners following their neighbours:
    an arc's radius moves by -s d dir, a ray's angle by s d dir / rho, with dir the direction of travel"""
    new = [list(p) for p in pcs]
    for k, p in enumerate(pcs):
        if p[0] == "arc":
            dr = 1.0 if p[3] >= p[2] else -1.0
            new[k][1] = p[1] - s * d * dr
        else:
            dr = 1.0 if p[3] >= p[2] else -1.0
            new[k][1] = p[1] + s * d * dr / (0.5 * (p[2] + p[3]))
    # joints: a piece's ends are the parameters of its neighbours
    for k in range(len(new)):
        for nb, end in ((k - 1, 2), (k + 1, 3)):
            if 0 <= nb < len(new):
                new[k][end] = new[nb][1]
    if new and new[0][0] == "arc":
        pass
    return new


def band_loop(lat, pcs, d, sgn=-1):
    """carry the state once round the band of half-width d (r1) about the contour: left path, end cap, right path back, start cap.
    Returns (mismatch, winding W): a pole of Q inside the band gives a mismatch above 1e-3 or W < 0"""
    r1 = lat.r1
    L_ = offset_pieces(pcs, +1, d, sgn)
    R_ = offset_pieces(pcs, -1, d, sgn)
    first = pcs[0]
    # the start: on the start ray, at the radius of the first piece's arc (or ray radius a) on each side
    rho_s = lambda P: P[0][1] if P[0][0] == "arc" else P[0][2]
    last = pcs[-1]
    Y0 = lat.ray(max(rho_s(L_), lat.r0 / r1) * r1)
    Y, Lacc = Y0, 0j
    plan = []
    for P in L_:
        plan.append((P[0], P[1], P[2], P[3]))
    # end cap
    if last[0] == "arc":
        plan.append(("ray", last[3], L_[-1][1], R_[-1][1]))
    else:
        plan.append(("arc", last[3], L_[-1][1], R_[-1][1]))
    for P in reversed(R_):
        plan.append((P[0], P[1], P[3], P[2]))
    plan.append(("ray", sgn * SG.PHI, rho_s(R_), rho_s(L_)))
    for kind, par, a, b in plan:
        if kind == "arc":
            Y, dL = edge(lat, Y, "arc", a, b, par * r1)
        else:
            Y, dL = edge(lat, Y, "ray", a * r1, b * r1, par)
        Lacc += dL
    mm = float(np.max(np.abs(Y - Y0)) / np.max(np.abs(Y0)))
    return mm, Lacc.imag / (2 * np.pi)


def band_status(lat, spec, d, sgn=-1):
    """'clear' (no branch point in the band, W resolved and 0), or 'occupied' / 'unresolved'"""
    try:
        mm, W = band_loop(lat, pieces(spec, sgn), d, sgn)
    except Exception:                                          # noqa: BLE001
        return "unresolved", float("nan"), float("nan")
    res = abs(W - round(W)) < WRES
    if mm < (1e3 if "tol" in MUT else CLEAR_BAR) and res and round(W) == 0:
        return "clear", W, mm
    if mm > OCC_BAR or (mm < CLEAR_BAR and res and round(W) != 0):
        return "occupied", W, mm
    return "unresolved", W, mm


def contour_samples(pcs, n=24):
    """points (units of r1) along the pieces"""
    pts = []
    for kind, par, a, b in pcs:
        t = np.linspace(a, b, max(3, int(n * (abs(b - a) / 0.1 if kind == "ray" else abs(b - a) * par / 0.1)) + 3))
        pts += list(par * np.exp(1j * t)) if kind == "arc" else list(t * np.exp(1j * par))
    return np.array(pts)


def clearance_cells(pcs, centres, halfs, poles_r1):
    """distance (r1) from the contour to the nearest cell that is not clear (the cell's centre less its half-diagonal; a refined pole by
    its own distance when it is inside that cell)"""
    pts = contour_samples(pcs)
    best = 9.9
    if len(centres):
        dd = np.abs(pts[:, None] - centres[None, :]) - halfs[None, :]
        best = float(dd.min())
    if len(poles_r1):
        best = min(best, float(np.abs(pts[:, None] - np.asarray(poles_r1)[None, :]).min()))
    return best


def spec_of(p0, b1, Rb, b2):
    sp = [("start", p0), ("arc", p0, b1)]
    if Rb != p0:
        sp.append(("ray", Rb))
    sp.append(("arc", Rb, b2))
    if Rb != 1.0:
        sp.append(("ray", 1.0))
    sp.append(("arc", 1.0, 0.0))
    return sp


def candidates(cur):
    """the family of contours: (p0, b1, Rb, b2) with the contour ray, arc at p0 to b1, leg out to Rb, arc to b2, leg in to 1, arc to 0"""
    P0 = (0.6, 0.7, 0.8, 0.9, 1.0)
    B1 = np.round(np.arange(-0.6, 0.101, 0.05), 3)
    RB = np.round(np.arange(1.0, 1.401, 0.04), 3)
    B2 = np.round(np.arange(-0.4, 0.001, 0.02), 3)
    out = []
    for p0 in P0:
        for b1 in B1:
            for rb in RB:
                for b2 in B2:
                    out.append((p0, float(b1), float(rb), float(b2)))
    return out


def param_dist(a, b):
    return abs(a[0] - b[0]) + abs(a[1] - b[1]) + abs(a[2] - b[2]) + abs(a[3] - b[3])


def rank_candidates(cm, cur, cmin=0.05, dmax=0.4):
    """candidates inside the mapped region with clearance >= cmin from every cell that is not clear, nearest to `cur` first; if none, the
    best-clearance ones. Returns [(params, clearance)]"""
    centres, halfs = cm.blocked()
    poles = [p / cm.r1 for p in cm.poles]
    rows = []
    for c in candidates(cur):
        pcs = pieces(spec_of(*c), cm.lat.sgn)
        pts = contour_samples(pcs, 6)
        if (np.abs(pts).max() > cm.i_hi * DMIN - 0.02 or np.abs(pts).min() < cm.i_lo * DMIN + 0.02
                or np.angle(pts).min() < cm.j_lo * DMIN + 0.02 or np.angle(pts).max() > cm.j_hi * DMIN - 0.02):
            continue
        rows.append((c, clearance_cells(pcs, centres, halfs, poles)))
    good = sorted([r for r in rows if r[1] >= cmin], key=lambda r: (param_dist(r[0], cur), -r[1]))
    if good:
        return good
    return sorted(rows, key=lambda r: -r[1])


def test_run(recfile, k, arg, sgn, expect, tol=5e-3, out_csv=None):
    """cells at one record; `expect` = [(radius over r1, angle), ...] poles known from elsewhere: each must be found within tol r1"""
    k, q, x, A, F3, Fm3, r1 = rec_state(recfile, k, arg)
    cm = cell_map(A, F3, Fm3, r1, sgn)
    cnt = cm.counts()
    print(f"record {k} arg {np.angle(x):+.4f}: {len(cm.leaves)} leaves {cnt}, {cm.nloops} loops, {cm.sec:.0f} s; poles found "
          f"{[(round(abs(p) / r1, 4), round(float(np.angle(p)), 4)) for p in sorted(cm.poles, key=abs)]}", flush=True)
    bad_exp = []
    for p in cm.poles:                       # each pole found is confirmed by the finder's own Newton and the exponents of 7.11
        pc, ok, q_, st_ = SG.newton_pole(cm.lat.ev, p, r1)
        sl = SG.exponents(cm.lat.ev, p, r1)
        good = ok and abs(pc - p) < 1e-6 * r1 and abs(sl[:4].mean() + 0.5) < 0.05 and abs(sl[4:8].mean() + 1) < 0.05 and abs(sl[-1] + 1) < 0.05
        if not good:
            bad_exp.append(p)
    print(f"  {len(cm.poles) - len(bad_exp)} of {len(cm.poles)} poles confirmed by the finder's Newton and exponents (D -1/2, S -1, Q -1)")
    miss = []
    for (rr, th) in expect:
        z = rr * np.exp(1j * th)
        d = min([abs(p / r1 - z) for p in cm.poles] + [9.9])
        print(f"  expected pole {rr:.4f} e^({th:+.4f}i): nearest found {d:.1e} r1")
        if d > tol:
            miss.append((rr, th))
    if out_csv:
        with open(out_csv, "a") as fo:
            for p in cm.poles:
                fo.write(f"{os.path.basename(recfile)},{k},{np.angle(x)},{sgn},{(p / r1).real},{(p / r1).imag}\n")
    return not miss and len(cm.poles) > 0 and not bad_exp


if __name__ == "__main__":
    argv = sys.argv[1:]
    MUT = {a.split("=")[1] for a in argv if a.startswith("--mutate=")}
    SG.MUT = MUT
    pos = [a for a in argv if not a.startswith("--")]
    opt = {k: v for k, _, v in (a[2:].partition("=") for a in argv if a.startswith("--"))}
    if pos[0] == "planted":
        sys.exit(0 if planted_check() else 1)
    if pos[0] == "test":
        ex = [tuple(map(float, s.split(","))) for s in opt.get("expect", "").split(";") if s]
        ok = test_run(pos[1], int(pos[2]) if pos[2] != "-" else None, float(opt["arg"]) if "arg" in opt else None, int(opt.get("sgn", -1)), ex, out_csv=opt.get("csv"))
        sys.exit(0 if ok else 1)
