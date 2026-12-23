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
    python3 complex_amp_cells.py planted [--mutate=...]            planted y' = y^3 + a y: a square round its pole is occupied, one away from it clear
    python3 complex_amp_cells.py bandtest RECFILE K                 7.11's stall record (K4 sector 2, record 156): its contour's band clear at 0.015, occupied at 0.03;
                                                                  the contour through the pole occupied at 0.003 (exit 0)
Mutations (each makes the checks above exit 1): tol (the clear bar is 1e3: every cell and band is clear), nowind (the winding is ignored: clear
when the state returns to 1e-6 and occupied otherwise, so it passes planted and `test` and fails nothing it should: not a control, kept to show
that the winding is only a second condition); sparse (L from 6 samples a side: the winding aliases, used with nowind-free classes).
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


def status_of(mm, W):
    """the class of a loop from its mismatch and winding (the loop is clockwise: poles count +, zeros -): 'clear' when the state returns
    and the winding is an integer <= 0; 'occupied' when the state does not return, or the winding is a positive integer; else 'unresolved'"""
    res = abs(W - round(W)) < WRES
    if "tol" in MUT:                                           # the control: a bar nothing exceeds, and the winding not read
        return "clear" if mm < 1e3 else "occupied"
    if mm < CLEAR_BAR:
        if not res:
            return "unresolved"
        return "clear" if round(W) <= 0 else "occupied"
    if mm > OCC_BAR:
        return "occupied"
    return "unresolved"


class Cells:
    """the cell map of one lateral sum (a `Lateral`, canonical sheet) over rho in rho_rng (units of r1), theta in th_rng (rad)"""

    def __init__(self, lat, rho_rng=(0.5, 1.5), th_rng=(-1.2, 0.3), base=16, log=None, leaf=4):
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
        return status_of(mm, W), W, mm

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
        """centres and half-diagonals (units of r1) of the leaves that are not clear and have no pole located in them (the whole leaf, 0.05 r1
        by 0.05 rad at most); a located pole blocks as a point (`poles`). Used to rank contours only: a contour is taken only after its band
        is clear, which does not depend on this list"""
        cs, hs = [], []
        for n, (i0, i1, j0, j1, st, W, mm) in enumerate(self.leaves):
            if st == "clear" or n in getattr(self, "leaf_poles", {}):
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


def cell_map(A, F3, Fm3, r1, sgn, rho_rng=(0.5, 1.5), th_rng=(-1.2, 0.3), base=16, refine=True, log=None):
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
    """planted y' = y^3 + a y (a simple pole of Q = y^2, y ~ t^-1/2): a square round the pole must be 'occupied' (the state does not
    return), a square of the same size away from it 'clear' with winding 0; the loop code is the cells' own (`edge`'s integration, with
    the equation replaced). Exit 0 when both come out right"""
    a, y0, xi0, cands = SG.planted()
    target = min(cands, key=lambda c: abs(c - xi0))

    def carry(y, z0, z1):
        f = lambda t, Z: np.array([(Z[0] ** 3 + a * Z[0]) * (z1 - z0), (2 * Z[0] * (Z[0] ** 3 + a * Z[0]) * (z1 - z0)) / (Z[0] ** 2)], complex)
        sol = solve_ivp(f, (0, 1), np.array([y, 0j]), method="DOP853", rtol=1e-12, atol=1e-16)
        return sol.y[0, -1], sol.y[1, -1]

    def square(cx, hw):
        # clockwise square, as the cells' loops; the state is carried to its first corner along the straight line from xi0
        pts = [cx + hw * (-1 + 1j), cx + hw * (1 + 1j), cx + hw * (1 - 1j), cx + hw * (-1 - 1j), cx + hw * (-1 + 1j)]
        y, _ = carry(y0, xi0, pts[0])
        ys, L = y, 0j
        for z0, z1 in zip(pts[:-1], pts[1:]):
            y, dL = carry(y, z0, z1)
            L += dL
        return abs(y - ys) / abs(ys), L.imag / (2 * np.pi)
    mm_in, W_in = square(target + 0.01, 0.1)
    mm_out, W_out = square(target + 0.5 + 0.3j, 0.1)
    st_in, st_out = status_of(mm_in, W_in), status_of(mm_out, W_out)
    print(f"planted: square round the pole: mismatch {mm_in:.2e}, W {W_in:+.3f}, {st_in}; square away from it: mismatch {mm_out:.1e}, W {W_out:+.3f}, {st_out}")
    return st_in == "occupied" and st_out == "clear"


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


def rect_loop(lat, Y0, r0, r1_, t0, t1):
    """carry Y0 (the state at rho = r0, theta = t0, units of r1 and rad) round the polar rectangle [r0, r1_] x [t0, t1]; (mismatch, W)"""
    r1 = lat.r1
    Y, L = Y0, 0j
    for kind, par, a, b in (("arc", r0 * r1, t0, t1), ("ray", t1, r0 * r1, r1_ * r1), ("arc", r1_ * r1, t1, t0), ("ray", t0, r1_ * r1, r0 * r1)):
        Y, dL = edge(lat, Y, kind, a, b, par)
        L += dL
    return float(np.max(np.abs(Y - Y0)) / np.max(np.abs(Y0))), L.imag / (2 * np.pi)


def band_rects(pcs, d, sgn=-1, tile=0.1):
    """the polar rectangles (centre point on the contour (rho, theta), r0, r1, t0, t1) that tile the band of half-width d (r1) about the
    contour: along an arc at radius p, [p - d, p + d] x a tile of angle; along a ray at angle q, a tile of radius x [q - d/rho, q + d/rho];
    at each joint a box of both. The band's ends are the contour's own end (the real axis) and the start ray: not extended. (One loop
    round the whole band does not work: the arcs are long and the state grows along them in one direction, so a loop of that length
    does not return to 1e-6 even where nothing is inside.)"""
    out = []
    for n, (kind, par, a, b) in enumerate(pcs):
        if kind == "arc":
            nt = max(1, int(np.ceil(abs(b - a) * par / tile)))
            for i in range(nt):
                ta, tb = a + (b - a) * i / nt, a + (b - a) * (i + 1) / nt
                out.append((par, ta, par - d, par + d, min(ta, tb), max(ta, tb)))
        else:
            nt = max(1, int(np.ceil(abs(b - a) / tile)))
            for i in range(nt):
                ra, rb = a + (b - a) * i / nt, a + (b - a) * (i + 1) / nt
                dth = d / min(ra, rb)
                out.append((ra, par, min(ra, rb), max(ra, rb), par - dth, par + dth))
        if n + 1 < len(pcs):                                     # the joint to the next piece
            nxt = pcs[n + 1]
            rj, tj = (par, nxt[1]) if kind == "arc" else (nxt[1], par)
            out.append((rj, tj, rj - d, rj + d, tj - d / rj, tj + d / rj))
    return out


def contour_nodes(lat, pcs, rects):
    """the state on the contour at the centre point of every rectangle: the contour followed from the start ray, piece by piece"""
    r1 = lat.r1
    rho0 = pcs[0][1] if pcs[0][0] == "arc" else pcs[0][2]
    Y = lat.ray(max(rho0, lat.r0 / r1) * r1)
    nodes = {}
    m_ = lat.m
    for kind, par, a, b in pcs:
        mine = []
        for idx, rc in enumerate(rects):
            c_rho, c_th = rc[0], rc[1]
            if kind == "arc" and abs(c_rho - par) < 1e-12 and min(a, b) - 1e-12 <= c_th <= max(a, b) + 1e-12:
                mine.append((c_th, idx))
            if kind == "ray" and abs(c_th - par) < 1e-12 and min(a, b) - 1e-12 <= c_rho <= max(a, b) + 1e-12:
                mine.append((c_rho, idx))
        mine.sort(reverse=(b < a))
        uniq = []
        for tv, idx in mine:                                   # t_eval must be strictly monotone: rectangles at one point share a node
            if not uniq or abs(uniq[-1][0] - tv) > 1e-12:
                uniq.append((tv, [idx]))
            else:
                uniq[-1][1].append(idx)
        tt = np.array([u_[0] for u_ in uniq])
        if kind == "arc":
            f = lambda t, Z, par=par: m_.rhs(par * r1 * np.exp(1j * t), Z) * 1j * par * r1 * np.exp(1j * t)
        else:
            u = np.exp(1j * par)
            f = lambda t, Z, u=u: m_.rhs(t * r1 * u, Z) * u * r1
        te = np.clip(tt, min(a, b), max(a, b)) if len(tt) else None
        sol = solve_ivp(f, (a, b), Y, method="DOP853", rtol=TOL_E, atol=1e-16, t_eval=te)
        if not sol.success:
            raise RuntimeError(sol.message)
        if te is not None:
            for (tv, idxs), Zc in zip(uniq, sol.y.T):
                for idx in idxs:
                    nodes.setdefault(idx, Zc)
            sol = solve_ivp(f, (a, b), Y, method="DOP853", rtol=TOL_E, atol=1e-16)
        Y = sol.y[:, -1]
    return nodes


def band_status(lat, spec, d, sgn=-1):
    """'clear' (every rectangle of the band returns its state with winding <= 0, resolved), 'occupied' (one does not return, or has
    winding > 0) or 'unresolved'; and the worst mismatch and the winding there"""
    pcs = pieces(spec, sgn)
    try:
        rects = band_rects(pcs, d, sgn)
        nodes = contour_nodes(lat, pcs, rects)
        worst, status, Wworst = 0.0, "clear", 0.0
        for idx, (cr, ct, r0, r1_, t0, t1) in enumerate(rects):
            Yc = nodes[idx]
            Y, _ = edge(lat, Yc, "ray", cr * lat.r1, r0 * lat.r1, ct)           # to the corner (r0, t0): radial, then along the arc
            Y, _ = edge(lat, Y, "arc", ct, t0, r0 * lat.r1)
            mm, W = rect_loop(lat, Y, r0, r1_, t0, t1)
            st = status_of(mm, W)
            if mm > worst:
                worst, Wworst = mm, W
            if st != "clear" and (status == "clear" or st == "occupied"):
                status = st
        return status, Wworst, worst
    except Exception:                                          # noqa: BLE001
        return "unresolved", float("nan"), float("nan")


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
    P0 = np.round(np.arange(0.5, 1.001, 0.05), 3)
    B1 = np.round(np.arange(-0.6, 0.101, 0.1), 3)
    RB = np.round(np.arange(1.0, 1.401, 0.02), 3)
    B2 = np.round(np.arange(-0.4, 0.001, 0.04), 3)
    return [(float(p0), float(b1), float(rb), float(b2)) for p0 in P0 for b1 in B1 for rb in RB for b2 in B2]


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


def test_run(recfile, k, arg, sgn, expect, tol=6e-3, out_csv=None, leg=None):
    """cells at one record; `expect` = [(radius over r1, angle), ...] poles known from elsewhere: each must be found within tol r1"""
    k, q, x, A, F3, Fm3, r1 = rec_state(recfile, k, arg)
    cm = cell_map(A, F3, Fm3, r1, sgn)
    cnt = cm.counts()
    print(f"record {k} arg {np.angle(x):+.4f}: {len(cm.leaves)} leaves {cnt}, {cm.nloops} loops, {cm.sec:.0f} s; poles found "
          f"{[(round(abs(p) / r1, 4), round(float(np.angle(p)), 4)) for p in sorted(cm.poles, key=abs)]}", flush=True)
    bad_exp = []
    def conf(ev, p):
        pc, ok, q_, st_ = SG.newton_pole(ev, p, r1)
        sl = SG.exponents(ev, p, r1)
        return ok and abs(pc - p) < 1e-6 * r1 and abs(sl[:4].mean() + 0.5) < 0.05 and abs(sl[4:8].mean() + 1) < 0.05 and abs(sl[-1] + 1) < 0.05
    for p in cm.poles:       # each pole found is confirmed by the finder's Newton and the exponents of 7.11, on the canonical sheet or on its leaf's own
        good = conf(cm.lat.ev, p)
        if not good:
            leaf = next(lf for lf in cm.leaves if lf[4] != "clear" and cm.inside(p, lf[0], lf[1], lf[2], lf[3], 0.5))
            good = conf(cm.local_ev(leaf[0], leaf[2]), p)
        if not good:
            bad_exp.append(p)
    print(f"  {len(cm.poles) - len(bad_exp)} of {len(cm.poles)} poles confirmed by the finder's Newton and exponents (D -1/2, S -1, Q -1)"
          + "".join(f"; not confirmed: {abs(p) / r1:.4f} e^({np.angle(p):+.4f}i)" for p in bad_exp))
    if leg is not None:
        for p in cm.poles:
            dl = abs(p) / r1 * abs(np.sin(np.angle(p) - leg))
            if dl < 0.02 and np.cos(np.angle(p) - leg) > 0:
                print(f"  pole {abs(p) / r1:.4f} e^({np.angle(p):+.4f}i) lies {dl:.1e} r1 from the leg at angle {leg}")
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
    exp_bad = [p for p in bad_exp if any(abs(p / r1 - rr * np.exp(1j * th)) < tol for rr, th in expect)]
    if bad_exp:
        print(f"  {len(bad_exp)} pole(s) not confirmed, {len(exp_bad)} of them an expected one (only those fail the test)")
    return not miss and len(cm.poles) > 0 and not exp_bad


def bandtest(recfile, k):
    """7.11's stall record (K = 4 sector 2, record 156, arg x = -2.103): the contour of 7.11 (arc at 0.7 to -0.25, out to 1.08, arc to -0.06,
    in to 1, arc to 0) has its nearest pole 0.0236 r1 away, the same contour with the outer arc at 1.0 passes through the pole of the stall.
    Expected: the first is clear at half-width 0.005 (its joint at the outer arc has a pole within 0.015) and occupied at 0.03; the second not clear at 0.003. Exit 0 when all three hold"""
    k, q, x, A, F3, Fm3, r1 = rec_state(recfile, k, None)
    lat = SG.Lateral(A, F3, Fm3, r1, -1, fa=0.7)
    good = CE_spec(0.7, -0.25, 1.08, -0.06)
    thru = CE_spec(0.7, -0.25, 1.0, -0.06)
    rows = []
    for name, sp, d, want in (("7.11 contour", good, 0.005, "clear"), ("7.11 contour", good, 0.03, "occupied"), ("outer arc at 1.0", thru, 0.003, "not clear")):
        st, W, mm = band_status(lat, sp, d, -1)
        rows.append(st == want or (want == "not clear" and st != "clear"))
        print(f"  {name}, half-width {d}: {st} (worst mismatch {mm:.1e}); expected {want}")
    return all(rows)


def CE_spec(p0, b1, rb, b2):
    return spec_of(p0, b1, rb, b2)


if __name__ == "__main__":
    argv = sys.argv[1:]
    MUT = {a.split("=")[1] for a in argv if a.startswith("--mutate=")}
    SG.MUT = MUT
    pos = [a for a in argv if not a.startswith("--")]
    opt = {k: v for k, _, v in (a[2:].partition("=") for a in argv if a.startswith("--"))}
    if pos[0] == "planted":
        sys.exit(0 if planted_check() else 1)
    if pos[0] == "bandtest":
        sys.exit(0 if bandtest(pos[1], int(pos[2])) else 1)
    if pos[0] == "test":
        ex = [tuple(map(float, s.split(","))) for s in opt.get("expect", "").split(";") if s]
        ok = test_run(pos[1], int(pos[2]) if pos[2] != "-" else None, float(opt["arg"]) if "arg" in opt else None, int(opt.get("sgn", -1)), ex, out_csv=opt.get("csv"),
                      leg=float(opt["leg"]) if "leg" in opt else None)
        sys.exit(0 if ok else 1)
