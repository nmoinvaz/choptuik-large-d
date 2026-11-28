#!/usr/bin/env python3
"""l = 1 growth rate without the near-solution ladder: reduced orthonormalized shooting (#1111 stage 2).

DSSEll.mode_matrix's determinant reduces exactly to the matching at the last node,
    det M(lam) = det[-G, H],   G = Phi_11 ... Phi_1 C0 (blk, nc),   H = block 12 (blk, nh),
where C0 is block 0 (centre data -> node 0), Phi_i block i (node i-1 -> node i) and H the horizon block, each the
derivative of DSSEll's discrete block map (ell_fastm.block_lin, the variational RK4 map; block 12 optionally in
double-double, ell_fastdd). Any formulation exactly equivalent to det M has det M's roots, and so its scatter
(stage 1: the scatter is the exact discrete operator's), whatever the arithmetic. This one changes what is matched.

Structure (k_c 55, D 16, the #1111 progress comments): with orthonormal bases Q_G of the centre-regular subspace and
Q_H of the horizon-regular one at node 11, A = [-Q_G, Q_H] has 54 singular values from 1e-5 to 1e-13 and then a gap
to 1e-1. 53 of them are the same at every lam and for both states. They are near-solutions: the images of the
deepest decaying centre directions (G's singular values 1e-6.2 to 1e-8.8 of the largest) lie within span[the other
images, the horizon basis] to a residual of 1.1e-6 or less, at every lam. The state difference changes those
residuals. The 54th is lam_1's own and carries the root. det M = prod of all singular values (signed), so its root
moves with the near-solutions' residuals. At k_c 31, D 10.5 rho_max (below) is 1.3e-2 already for the deepest
direction, so nothing is dropped below and the root is det M's.
so nothing is dropped below and the root is det M's.

The method (Godunov's orthonormalization: QR after every block, the diagonal of R kept positive):
    1. at a reference lam_ref: G = Q T by the QR sweep and T = U diag(s) V^T (s descending). The decaying directions
       are those with s / s[0] < theta0. For k = 1, 2, ... of them, deepest first, rho_max(k) is the norm of the
       residual of their images Q U[:, nc-k:] outside span[Q U[:, :nc-k], Q_H]. It does not decrease with k. The
       deepest m are dropped, m the largest k with rho_max(k) < floor, and V_d = V[:, :nc-m] is kept;
    2. at each lam: A(lam) = [-Q_d(lam), Q_H(lam)], Q_d the QR sweep of C0 V_d, Q_H the QR of H;
       P = the Q factor of A(lam_ref), fixed; f(lam) = det(P^T A(lam)), carried as (sign, ln|f|);
    3. lam_1 = the root of f by Brent's method on sign exp(ln|f| - ref).
With m = 0 (floor 0, or no near-solutions) A is square and f = det(P^T) det A: det M's sign and roots (the control
--mutate=keepall). With m > 0 the matching is over-determined by m rows; P keeps the rows that A(lam_ref) spans. So
the dropped near-solutions and their residual directions leave the condition, which becomes: span[kept centre
images] and E_h have a direction in common. Whole singular directions of G are dropped, never combinations of them:
a combination weighted by 1/s turns with lam at up to 7e3 per unit lam at k_c 55 (the deep images' sensitivity),
and its root then depends on lam_ref by 1e-2 (float64 grid test of #1111 stage 2). The floor belongs in the gap of
rho_max: at k_c 55, D 16 rho_max is 1.1e-6 for the 44 deepest and 7.7e-4 with the next pair (s = 1e-6.0), and
the default 3e-5 lies in it. A floor inside the near-solution band (1e-6 there) drops an incomplete set, and the root
scatters again. The checks: the root's spread over lam_ref and over floors inside the gap, and the gap itself (the
root records carry rho_max at the cut and one past it).

    python ell_orth.py blocks STUB_OR_MAP STATE D LAMS OUTDIR [--b12=f64|fast|ddm] [--tag=NAME]
        the 13 blocks at each lam of LAMS (comma-separated) saved to OUTDIR/<tag>_lam<lam>.npz. STUB_OR_MAP: a stub
        record (.jsonl, ell_fastm.load_system's record-system check) or a chord state's .map.json (as
        i1101_weakdir.py root rebuilds it).
    python ell_orth.py root STUB_OR_MAP STATE D LO HI OUT.jsonl [--theta0=1e-2] [--floors=3e-5,...]
                       [--lrefs=lo,hi,L,...] [--tol=1e-10] [--maxev=30] [--b12=f64|fast|ddm|rust|cheb:A:B:M]
                       [--interp=A:B:M] [--cache=DIR] [--tag=NAME] [--pin=STATEBLOB,SRCBLOB]
                       [--mutate=keepall|cutplus|lref]
        the root of f in (LO, HI) for every lam_ref and floor, by Brent (tolerance tol); one record per evaluation
        (kind eval) and one per root (kind root: the root, its bracket, n_reg, n_d, the dropped count, rho_max(k) for
        every k with its value at the cut and one past it, A's smallest singular value at the root), appended. --b12=cheb:A:B:M takes
        blocks 0-11 in float64 and block 12 by barycentric interpolation of M double-double blocks (ell_fastdd) at
        Chebyshev points of [A, B], checked against one more direct block at A + 0.37 (B - A) (bar 1e-12 relative;
        refused otherwise, and refused unless (LO, HI) lies in [A, B]); --interp=A:B:M interpolates all 13 blocks
        the same way from M nodes (block 12 by --b12 at the nodes; the check covers every block); --b12=rust takes
        ellrs's block 12 (ell_b12rs, DDEll's bits; ELL_ORTH_B12_THREADS threads); --cache keeps the blocks on disk.
        Exit 0 if every root reached tol, 4 if one did not, 3 if refused (not the saved system, a pin, the
        interpolation check).
    python ell_orth.py plant REC STATE D OTHER.npy OUT.npy [--eps=1e-11] [--nodes=1,2,3] [--fields=p,m,q]
        STATE moved by eps along the unit vector of (OTHER - STATE) restricted to those nodes' fields (a strong inner
        direction: #1101's state difference has its strong part there), saved with a stub record OUT.jsonl (the
        record of D with |F| recomputed) so that ell_fastm.load_system rebuilds it.
    python ell_orth.py selftest [--mutate=keepall|cutplus|lref]
        the planted cases below; exit 0 only if every case reads as written.

Planted cases (planted_system; revised while the selftest was written, before any real-data run used it: first the
near-solutions lay in span[H] alone, where det M's root does not move; then their residuals were too shallow for
det M's root to move by 1e-5; then the method changed from residual-floored combinations to the tail drop, the floor
from 1e-7 to 3e-5 and the control wrongdrop, which did not fire on this model, to cutplus). At node 11: regular
images G0 (12), two decaying images Yr with an O(1) residual and the horizon basis H (38) are R K(lam). R is a
52-dimensional subspace of R^60 and det K = (lam - r) times a positive function, r = 2.2449011058. Eight decaying
images Yn = G0 A + H Gamma + N Zn diag(rho), N the complement of R, rho = 1e-5, 1e-6, 3e-7, 1e-8, 1e-10, 1e-12,
1e-13, 1e-14: near-solutions regular at both ends. The centre map is [G0, Yr, Yn] diag(S) Vc^T, S = 1 for the
regular and 1e-2 to 1e-5 for the decaying images, Vc random orthogonal. Blocks 1-11 are random orthogonal, block 0 =
(Phi_11 ... Phi_1)^T times the centre map. det M's root is r in exact arithmetic. A "state" (seed 1, 2) adds
1e-14 N E to Yn and 1e-16 E max|B| to every block (E normal). Bracket (r - 0.004, r + 0.006), theta0 0.1, floor
3e-5, lam_ref the bracket's low end.
  P1 noise-free: f's root within 1e-9 of r. det M's root is reported, not judged: float64 rounding is already a
     state noise against rho 1e-14.
  P2 seeds 1 and 2: f's roots within 1e-8 of r and of each other.
  P3 seeds 1 and 2, floor 0 (det M): the two roots differ by more than 1e-5, or one has left the bracket. This
     checks that the planted ladder scatters det M; if it does not, P2 means nothing.
  Controls (each must make the selftest exit 1): keepall (floor forced to 0: P1 and P2 fail), cutplus (one decaying
  direction past the cut dropped too: no root, P1 and P2 fail), lref (P recomputed at every lam: P1 and P2 fail).

References (checked 2026-11-28 against Math-Net.Ru, SIAM's DOI pages and a copy of the paper): S. K. Godunov,
Numerical solution of boundary-value problems for systems of linear ordinary differential equations, Uspekhi Mat.
Nauk 16:3(99), 171-174 (1961) (Russ. Math. Surveys 16:3); S. D. Conte, The numerical solution of linear boundary
value problems, SIAM Rev. 8(3), 309-321 (1966), doi:10.1137/1008063; J.-P. Berrut and L. N. Trefethen, Barycentric
Lagrange interpolation, SIAM Rev. 46(3), 501-517 (2004), doi:10.1137/S0036144502417715; R. P. Brent, Algorithms for
Minimization without Derivatives (Prentice-Hall, 1973), ch. 4 *(unverified)*, as scipy's brentq."""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

MUTATE = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
NB = 13                                               # blocks: centre, 11 segments, horizon


# ---------------------------------------------------------------- the system and its blocks
def load(stub_or_map, st, D):
    """(S, z, info): a stub record's system (ell_fastm.load_system) or a chord state's saved map (as
    i1101_weakdir.rootcmd rebuilds it); info carries the check message and whether it is the saved system"""
    from dss_ell import DSSEll, NODES_STD
    if stub_or_map.endswith(".map.json"):
        meta = json.load(open(stub_or_map))
        z = np.load(st)
        S = DSSEll(kc=meta["kc"], nodes=NODES_STD, n=D - 2, ell=1, Delta_ref=z[-1], Ks=meta["Ks"], u0=meta["u0"],
                   rk=meta["rk"])
        S.freeze_from(z, meta["kappa"])
        keys = {str(k): k for k in S.steps_map}
        S.steps_map = {keys[k]: v for k, v in meta["steps_map"].items()}
        with np.errstate(all="ignore"):
            F = float(np.linalg.norm(S.residual(z[None, :])[0]))
        same = abs(F - meta["F"]) <= 1e-2 * meta["F"]
        msg = (f"{os.path.basename(st)}: map {meta['map']}, {sum(S.steps_map.values())} steps, |F| {F:.10e} (saved "
               f"{meta['F']:.10e}): {'the saved system' if same else 'NOT the saved system'}")
        return S, z, dict(same=same, msg=msg, F=F, steps=int(sum(S.steps_map.values())), kc=meta["kc"])
    from ell_fastm import load_system
    S, z, rec, same, msg = load_system(stub_or_map, st, D)
    with np.errstate(all="ignore"):
        F = float(np.linalg.norm(S.residual(z[None, :])[0]))
    return S, z, dict(same=same, msg=msg, F=F, steps=int(sum(S.steps_map.values())), kc=rec["kc"])


def blocks_at(S, z, lam, b12="f64", E=None):
    """[C0, Phi_1, ..., Phi_11, H] at lam (float64, (blk, nf) each: d(end state)/d(inputs), DSSEll.mode_matrix's
    blocks without the -I), and the double-double block 12 (hi, lo) when b12 is fast or ddm (E: ell_ddm.DDEll(S))"""
    from ell_fastm import block_lin
    blocks, offs = S._block_list()
    om = 2 * np.pi / z[-1]
    B = []
    with np.errstate(all="ignore"):
        for b, (c0, nf, fun, tgt) in enumerate(blocks):
            if b == NB - 1 and b12 != "f64":
                break
            B.append(np.ascontiguousarray(block_lin(S, b, z[c0:c0 + nf], om, float(lam))[1].T))
    dd12 = None
    if b12 != "f64":
        c0, nf, fun, tgt = blocks[-1]
        if b12 == "fast":
            from ell_fastdd import DDJac
            dc = DDJac(E).block12(z, lam)
            dd12 = (np.ascontiguousarray(dc.h.T), np.ascontiguousarray(dc.l.T))
        elif b12 == "rust":
            t, _ = E.rs.block12(z, lam)
            dd12 = (np.ascontiguousarray(t.h.T), np.ascontiguousarray(t.l.T))
        elif b12 == "ddm":
            Md = E.mode_matrix(z, lam, only=[NB - 1])
            blk = 3 * S.n_odd + 2 * S.n_even
            r0 = (NB - 1) * blk
            dd12 = (Md.h[r0:r0 + blk, c0:c0 + nf].copy(), Md.l[r0:r0 + blk, c0:c0 + nf].copy())
        else:
            raise ValueError(f"--b12={b12}: f64, fast, ddm or rust")
        B.append(dd12[0] + dd12[1])
    return B, dd12


# ---------------------------------------------------------------- the reduced matching
def qrp(A):
    """thin QR with the diagonal of R made non-negative (the unique Gram-Schmidt factors of a full-rank A)"""
    Q, R = np.linalg.qr(A)
    d = np.sign(np.diag(R))
    d[d == 0] = 1.0
    return Q * d, R * d[:, None]


def sweep(B, X):
    """Godunov's sweep of the columns C0 X through blocks 1-11: (Q at the last node, the R factors)"""
    Q, R = qrp(B[0] @ X)
    Rs = [R]
    for i in range(1, NB - 1):
        Q, R = qrp(B[i] @ Q)
        Rs.append(R)
    return Q, Rs


def centre_map(B):
    """G = Q T over the full centre data: Q (blk, nc), T = R_11 ... R_0 (nc, nc), and per node the log10 of the
    diagonal of R (the growth of each direction of the propagated basis in that block)"""
    nc = B[0].shape[1]
    Q, Rs = sweep(B, np.eye(nc))
    T = Rs[0]
    for R in Rs[1:]:
        T = R @ T
    return Q, T, [np.log10(np.abs(np.diag(R))) for R in Rs]


def det_M(B):
    """det M = det[-G, H] by the full sweep: (sign, ln|det|) (equal to slogdet of DSSEll's M in exact arithmetic)"""
    Q, T, _ = centre_map(B)
    QH, RH = qrp(B[-1])
    s, l = np.linalg.slogdet(np.hstack([-Q, QH]))
    return float(s), float(l + np.sum(np.log(np.abs(np.diag(T)))) + np.sum(np.log(np.abs(np.diag(RH)))))


class Reduced:
    """f(lam) = det(P^T [-Q_d(lam), Q_H(lam)]), V_d and P fixed at a reference lam (module docstring): of the centre
    map's decaying directions (singular value below theta0 of the largest), the deepest m are dropped, m the largest
    count whose images lie within span[the other images, horizon] to a residual below floor (rho_max(m) < floor)"""

    def __init__(self, Bref, theta0=1e-2, floor=3e-5):
        self.theta0, self.floor = float(theta0), float(floor)
        if MUTATE == "keepall":
            self.floor = 0.0
        Q, T, self.logdiag = centre_map(Bref)
        U, s, Vt = np.linalg.svd(T)
        self.s = s / s[0]
        nc = len(s)
        self.n_reg = int(np.sum(self.s >= self.theta0))
        QH, _ = qrp(Bref[-1])
        rho = []
        m = 0
        for k in range(1, nc - self.n_reg + 1):
            Pi = np.linalg.qr(np.hstack([Q @ U[:, :nc - k], QH]))[0]
            Yd = Q @ U[:, nc - k:]
            rho.append(float(np.linalg.norm(Yd - Pi @ (Pi.T @ Yd), 2)))
            if rho[-1] < self.floor:
                m = k
        if MUTATE == "cutplus" and m < nc - self.n_reg:    # control: one decaying mode past the cut dropped too
            m += 1
        keep = np.arange(nc - m)
        self.rho = np.array(rho)                            # rho_max(k): the k deepest dropped, k = 1 ...
        self.m = m
        self.Vd = Vt[keep].T.copy()
        self.n_d = self.Vd.shape[1]
        self.P = np.linalg.qr(self.A(Bref))[0]

    def A(self, B):
        Qd, _ = sweep(B, self.Vd)
        QH, _ = qrp(B[-1])
        return np.hstack([-Qd, QH])

    def f(self, B):
        """(sign, ln|f|, smallest singular value of A (the over-determined residual), smallest and next singular
        values of P^T A)"""
        A = self.A(B)
        P = np.linalg.qr(A)[0] if MUTATE == "lref" else self.P
        PA = P.T @ A
        s, l = np.linalg.slogdet(PA)
        sv = np.linalg.svd(A, compute_uv=False)
        sp = np.linalg.svd(PA, compute_uv=False)
        return float(s), float(l), float(sv[-1]), float(sp[-1]), float(sp[-2])


def brent(g, lo, hi, tol, maxev, glo=None, ghi=None):
    """Brent's zero finder on g (callable lam -> value) in (lo, hi), g's ends of opposite sign; returns
    (root, bracket, evaluations); scipy's brentq with its own bracket tracking"""
    from scipy.optimize import brentq
    ev = []
    br = [lo, hi, glo if glo is not None else g(lo), ghi if ghi is not None else g(hi)]
    if np.sign(br[2]) == np.sign(br[3]):
        return None, (lo, hi), ev

    def gg(lam):
        if lam == br[0]:
            return br[2]
        if lam == br[1]:
            return br[3]
        v = g(lam)
        ev.append((lam, v))
        if np.sign(v) == np.sign(br[2]):
            br[0], br[2] = lam, v
        else:
            br[1], br[3] = lam, v
        if len(ev) >= maxev:
            raise StopIteration
        return v
    try:
        r = brentq(gg, lo, hi, xtol=tol, rtol=4 * np.finfo(float).eps, maxiter=maxev + 5)
    except StopIteration:
        r = None
    return r, (br[0], br[1]), ev


def opts(argv):
    return [a for a in argv if not a.startswith("--")], dict(a[2:].split("=", 1) for a in argv
                                                             if a.startswith("--") and "=" in a)


class BlockCache:
    """the blocks of one system by lam, computed once and kept in memory and (with a directory) on disk"""

    def __init__(self, S, z, info, b12="f64", cache=None, tag="state", log=print, interp=None):
        self.S, self.z, self.info, self.b12, self.cache, self.tag, self.log = S, z, info, b12, cache, tag, log
        self.mem = {}
        self.E = None
        self.n_new = 0
        self.sec = 0.0
        self.cheb = None
        self.direct_b12 = b12
        if b12 != "f64":
            import ell_ddm
            self.E = ell_ddm.DDEll(S)
        if b12 == "rust":
            from ell_b12rs import RsB12
            self.E.rs = RsB12(S, self.E, threads=int(os.environ.get("ELL_ORTH_B12_THREADS", "0")))
            log(f"block 12 by ellrs, {self.E.rs.R.threads} threads")
        if cache:
            os.makedirs(cache, exist_ok=True)
        self.interp = None
        if interp:
            a, b, m = interp.split(":")
            self.interp = ChebAll(self, float(a), float(b), int(m))
        if b12.startswith("cheb"):
            _, a, b, m = b12.split(":")
            self.direct_b12 = "fast"
            self.cheb = Cheb12(self, float(a), float(b), int(m))

    def fn(self, lam, b12):
        return os.path.join(self.cache, f"{self.tag}_{b12}_lam{float(lam)!r}.npz") if self.cache else None

    def direct(self, lam, b12=None):
        """the blocks computed (or loaded) with block 12 by b12 (default: the direct kind, f64 or fast/ddm)"""
        b12 = b12 or self.direct_b12
        lam = float(lam)
        key = (lam, b12)
        if key in self.mem:
            return self.mem[key]
        fn = self.fn(lam, b12)
        if fn and os.path.exists(fn):
            d = np.load(fn)
            if float(d["F"]) == self.info["F"] and int(d["steps"]) == self.info["steps"]:
                self.mem[key] = [d[f"arr_{i}"] for i in range(NB)]
                return self.mem[key]
        t0 = time.time()
        B, dd12 = blocks_at(self.S, self.z, lam, b12, self.E)
        dt = time.time() - t0
        self.sec += dt
        self.n_new += 1
        self.log(f"    blocks at lam {lam!r}: {dt:.0f} s (b12 {b12})")
        if fn:
            np.savez(fn, *B, lam=lam, F=self.info["F"], steps=self.info["steps"])
        self.mem[key] = B
        return B

    def __call__(self, lam):
        if self.interp is not None:
            return self.interp(float(lam))
        if self.cheb is None:
            return self.direct(lam)
        lam = float(lam)
        B = list(self.direct(lam, "f64")[:NB - 1])
        return B + [self.cheb(lam)]


class Cheb12:
    """block 12 in double-double at m Chebyshev points of the first kind on [a, b], interpolated in lam by the
    barycentric formula (block 12 is an entire function of lam); check() compares one more direct block with it"""

    def __init__(self, cache, a, b, m=9):
        self.a, self.b, self.m = float(a), float(b), int(m)
        k = np.arange(m)
        th = (2 * k + 1) * np.pi / (2 * m)
        self.x = 0.5 * (a + b) + 0.5 * (b - a) * np.cos(th)
        self.w = (-1.0) ** k * np.sin(th)
        self.V = [cache.direct(float(x))[-1] for x in self.x]

    def __call__(self, lam):
        d = lam - self.x
        if np.any(d == 0):
            return self.V[int(np.argmin(np.abs(d)))].copy()
        c = self.w / d
        out = np.zeros_like(self.V[0])
        for ci, Vi in zip(c, self.V):
            out += ci * Vi
        return out / np.sum(c)

    def check(self, cache, lam):
        Bd = cache.direct(float(lam))[-1]
        return float(np.max(np.abs(self(lam) - Bd)) / np.max(np.abs(Bd)))


class ChebAll:
    """all 13 blocks at m Chebyshev points of the first kind on [a, b] (block 12 by the cache's direct kind),
    interpolated in lam by the barycentric formula (every block is an entire function of lam)"""

    def __init__(self, cache, a, b, m=9):
        self.a, self.b, self.m = float(a), float(b), int(m)
        k = np.arange(m)
        th = (2 * k + 1) * np.pi / (2 * m)
        self.x = 0.5 * (a + b) + 0.5 * (b - a) * np.cos(th)
        self.w = (-1.0) ** k * np.sin(th)
        self.V = [cache.direct(float(x)) for x in self.x]

    def __call__(self, lam):
        d = lam - self.x
        if np.any(d == 0):
            return [B.copy() for B in self.V[int(np.argmin(np.abs(d)))]]
        c = self.w / d
        c = c / np.sum(c)
        return [sum(ci * Vi[j] for ci, Vi in zip(c, self.V)) for j in range(NB)]

    def check(self, cache, lam):
        """per block max |interpolated - direct| / max |direct| at lam"""
        Bd = cache.direct(float(lam))
        Bi = self(float(lam))
        return [float(np.max(np.abs(x - y)) / np.max(np.abs(y))) for x, y in zip(Bi, Bd)]


def root_one(R, cache, lo, hi, tol, maxev, out=None):
    """the root of R's f in (lo, hi) by Brent on sign exp(ln|f| - ref), ref the larger end's ln|f|; returns a record"""
    t0 = time.time()
    recs = {}

    def ev(lam):
        if lam not in recs:
            s, l, smin, p1, p2 = R.f(cache(lam))
            recs[lam] = dict(lam=lam, sign=s, ln=l, smin_A=smin, smin_PA=p1, next_PA=p2)
            if out:
                out(dict(kind="eval", **recs[lam]))
        return recs[lam]
    a, b = ev(lo), ev(hi)
    ref = max(a["ln"], b["ln"])
    g = lambda lam: ev(lam)["sign"] * np.exp(ev(lam)["ln"] - ref)
    root, br, evs = brent(g, lo, hi, tol, maxev, g(lo), g(hi))
    rec = dict(kind="root", root=root, bracket=list(br), width=br[1] - br[0], n_eval=len(recs),
               status="tol" if root is not None else ("nosign" if a["sign"] == b["sign"] else "maxev"),
               sec=round(time.time() - t0, 1))
    if root is not None:
        e = recs[min(recs, key=lambda x: abs(x - root))]
        rec.update(smin_A_at_root=e["smin_A"], next_PA_at_root=e["next_PA"])
    return rec


def blockscmd(argv):
    args, o = opts(argv)
    src, st, D, lams, outd = args[0], args[1], float(args[2]), [float(v) for v in args[3].split(",")], args[4]
    b12 = o.get("b12", "f64")
    tag = o.get("tag", os.path.basename(st).replace(".npy", ""))
    S, z, info = load(src, st, D)
    print(info["msg"], flush=True)
    if not info["same"]:
        return 3
    E = None
    if b12 != "f64":
        import ell_ddm
        E = ell_ddm.DDEll(S)
    os.makedirs(outd, exist_ok=True)
    for lam in lams:
        t0 = time.time()
        B, dd12 = blocks_at(S, z, lam, b12, E)
        t1 = time.time()
        extra = {}
        if dd12 is not None:
            from ell_fastm import block_lin
            blocks, offs = S._block_list()
            c0, nf, fun, tgt = blocks[-1]
            with np.errstate(all="ignore"):
                extra["B12_f64"] = block_lin(S, NB - 1, z[c0:c0 + nf], 2 * np.pi / z[-1], lam)[1].T
            extra["B12_hi"], extra["B12_lo"] = dd12
        fn = os.path.join(outd, f"{tag}_lam{lam!r}.npz")
        np.savez(fn, *B, lam=lam, F=info["F"], steps=info["steps"], **extra)
        sM, lM = det_M(B)
        print(f"lam {lam!r}: blocks {t1 - t0:.0f} s (b12 {b12}); det M by the sweep {sM:+.0f} {lM:.10f}; {fn}",
              flush=True)
    return 0


def blob(path):
    import subprocess
    return subprocess.run(["git", "hash-object", "--no-filters", path], capture_output=True, text=True,
                          check=True).stdout.strip()


def plantcmd(argv):
    """a state moved by eps along the inner-node part of another state's difference (a strong inner vector), with a
    stub record that rebuilds its system"""
    args, o = opts(argv)
    recf, st, D, other, outp = args[0], args[1], float(args[2]), args[3], args[4]
    eps = float(o.get("eps", 1e-11))
    nodes = [int(v) for v in o.get("nodes", "1,2,3").split(",")]
    fields = o.get("fields", "p,m,q").split(",")
    S, z, info = load(recf, st, D)
    print(info["msg"], flush=True)
    if not info["same"]:
        return 3
    zo = np.load(other)
    sizes, K, L = S.layout()
    offs = np.concatenate([[0], np.cumsum(sizes)])
    names = ("p", "m", "a", "c", "q")
    mask = np.zeros(L, bool)
    for i in nodes:
        for f in fields:
            j = 2 + 5 * i + names.index(f)
            mask[offs[j]:offs[j + 1]] = True
    dz = np.where(mask, zo - z, 0.0)
    v = dz / np.linalg.norm(dz)
    zp = z + eps * v
    np.save(outp, zp)
    with np.errstate(all="ignore"):
        F = float(np.linalg.norm(S.residual(zp[None, :])[0]))
    rec = [json.loads(l) for l in open(recf) if l.strip() and json.loads(l).get("D") == D][-1]
    rec = dict(rec, F=F, src=f"{os.path.basename(st)} + {eps:g} along the inner part of {os.path.basename(other)} - it",
               plant=dict(eps=eps, nodes=nodes, fields=fields, frac_of_difference=float(np.linalg.norm(dz) /
                                                                                     np.linalg.norm(zo - z))))
    stub = outp.replace(".npy", ".jsonl")
    open(stub, "w").write(json.dumps(rec) + "\n")
    print(f"planted: |dz| {eps:g} along nodes {nodes} fields {fields} ({rec['plant']['frac_of_difference']:.3f} of "
          f"|other - state|); |F| {F:.10e} (state {info['F']:.10e}); saved {outp} and {stub}", flush=True)
    return 0


def rootcmd(argv):
    args, o = opts(argv)
    src, st, D, lo, hi, outf = args[0], args[1], float(args[2]), float(args[3]), float(args[4]), args[5]
    if "pin" in o:
        pst, psrc = o["pin"].split(",")
        bst, bsrc = blob(st), blob(src)
        print(f"pins: state {bst} (wanted {pst}), stub or map {bsrc} (wanted {psrc})", flush=True)
        if not (bst.startswith(pst) and bsrc.startswith(psrc)):
            print("a pin differs: refused", flush=True)
            return 3
    theta0 = float(o.get("theta0", 1e-2))
    floors = [float(v) for v in o.get("floors", "3e-5").split(",")]
    lrefs = [lo if v == "lo" else hi if v == "hi" else float(v) for v in o.get("lrefs", "lo").split(",")]
    tol, maxev, b12 = float(o.get("tol", 1e-10)), int(o.get("maxev", 30)), o.get("b12", "f64")
    tag = o.get("tag", os.path.basename(st).replace(".npy", ""))
    S, z, info = load(src, st, D)
    print(info["msg"], flush=True)
    if not info["same"]:
        return 3
    cache = BlockCache(S, z, info, b12, o.get("cache"), tag, log=lambda m: print(m, flush=True),
                       interp=o.get("interp"))
    if cache.interp is not None:
        ci = cache.interp
        xc = ci.a + 0.37 * (ci.b - ci.a)
        err = ci.check(cache, xc)
        print(f"all blocks interpolated from {ci.m} nodes on [{ci.a!r}, {ci.b!r}] (block 12 {cache.direct_b12}): at lam "
              f"{xc!r} max |interpolated - direct| / max |direct| per block: {' '.join(f'{v:.1e}' for v in err)} "
              f"(bar 1e-12)", flush=True)
        if not max(err) <= 1e-12:
            print("the interpolation misses its bar: refused", flush=True)
            return 3
        if not (ci.a <= lo and hi <= ci.b):
            print("the bracket is not inside the interpolation interval: refused", flush=True)
            return 3
    if cache.cheb is not None:
        xc = cache.cheb.a + 0.37 * (cache.cheb.b - cache.cheb.a)
        err = cache.cheb.check(cache, xc)
        print(f"block 12 interpolated from {cache.cheb.m} double-double nodes on [{cache.cheb.a!r}, {cache.cheb.b!r}]: "
              f"at lam {xc!r} max |interpolated - direct| / max |direct| = {err:.2e} (bar 1e-12)", flush=True)
        if not err <= 1e-12:
            print("the interpolation misses its bar: refused", flush=True)
            return 3
        if not (cache.cheb.a <= lo and hi <= cache.cheb.b):
            print("the bracket is not inside the interpolation interval: refused", flush=True)
            return 3
    print(f"bracket ({lo!r}, {hi!r}), theta0 {theta0:g}, floors {floors}, lam_ref {lrefs}, tol {tol:g}, b12 {b12}, "
          f"mutate {MUTATE or 'none'}", flush=True)
    rc = 0
    with open(outf, "a") as fo:
        def out(r):
            fo.write(json.dumps(r) + "\n")
            fo.flush()
        for lref in lrefs:
            for fl in floors:
                t0 = time.time()
                R = Reduced(cache(lref), theta0, fl)
                head = dict(D=D, kc=info["kc"], state=os.path.basename(st), tag=tag, steps=info["steps"], F=info["F"],
                            theta0=theta0, floor=R.floor, lref=lref, b12=b12, mutate=MUTATE, n_reg=R.n_reg,
                            n_d=R.n_d, n_dropped=R.m, rho_at_cut=float(R.rho[R.m - 1]) if R.m else None,
                            rho_next=float(R.rho[R.m]) if R.m < len(R.rho) else None,
                            rho=[float(v) for v in R.rho], s_dropped_max=float(R.s[len(R.s) - R.m]) if R.m else None)
                rec = root_one(R, cache, lo, hi, tol, maxev, out=lambda r: out(dict(head, **r)))
                rec = dict(head, **rec, sec_total=round(time.time() - t0, 1))
                out(rec)
                print(f"  lam_ref {lref!r} floor {R.floor:g}: n_reg {R.n_reg}, n_d {R.n_d} ({rec['n_dropped']} dropped; "
                      f"rho_max at the cut {rec['rho_at_cut']}, with one more {rec['rho_next']}): root "
                      f"{rec['root']!r} ({rec['status']}, bracket width {rec['width']:.1e}, {rec['n_eval']} evaluations); "
                      f"at the root: smallest sv of A {rec.get('smin_A_at_root', float('nan')):.2e}, next sv of P^T A "
                      f"{rec.get('next_PA_at_root', float('nan')):.2e}", flush=True)
                if rec["status"] != "tol":
                    rc = 4
    print(f"blocks computed {cache.n_new} ({cache.sec:.0f} s)", flush=True)
    return rc


# ---------------------------------------------------------------- planted block systems
PLANT_R = 2.2449011058


def planted_system(seed=0, eta=1e-14, delta=1e-16):
    """lam -> the 13 blocks of a planted system (module docstring): at node 11 the regular images G0 (12), two decaying
    images Yr with an O(1) residual, the horizon basis H (38) are R K(lam) with det K = (lam - r) prod d_i(lam), R a
    52-dimensional subspace of R^60; eight decaying images Yn = G0 A + H Gamma + N Zn diag(rho), N the complement of R
    (within span[G0, H] to rho: near-solutions regular at both ends); the centre map G = [G0, Yr, Yn] diag(S) Vc^T, blocks 1-11 random orthogonal, block 0
    = (Phi_11 ... Phi_1)^T G. seed > 0 adds the 'state' noise: eta N E to Yn and delta E max|B| to every block."""
    rs = np.random.default_rng(11)
    n, n0, nr, nn, nh = 60, 12, 2, 8, 38
    O = np.linalg.qr(rs.standard_normal((n, n)))[0]
    Rsp, Nsp = O[:, :52], O[:, 52:]
    Ra = np.linalg.qr(rs.standard_normal((52, 52)))[0]
    Rb = np.linalg.qr(rs.standard_normal((52, 52)))[0]
    Gam = 0.3 * rs.standard_normal((nh, nn))
    An = 0.3 * rs.standard_normal((n0, nn))
    Zn = np.linalg.qr(rs.standard_normal((nn, nn)))[0]
    rho = np.array([1e-5, 1e-6, 3e-7, 1e-8, 1e-10, 1e-12, 1e-13, 1e-14])
    S = np.concatenate([np.ones(n0), np.logspace(-2, -5, nr + nn)])
    Vc = np.linalg.qr(rs.standard_normal((n0 + nr + nn,) * 2))[0]
    Phis = [np.linalg.qr(np.eye(n) + 0.3 * rs.standard_normal((n, n)))[0] for _ in range(11)]
    Phi = np.eye(n)
    for P_ in Phis:
        Phi = P_ @ Phi
    rn = np.random.default_rng(1000 + seed)
    En = rn.standard_normal((nn, nn)) if seed else np.zeros((nn, nn))
    EB = [rn.standard_normal(B.shape) if seed else None for B in [np.zeros((n, n0 + nr + nn))] + Phis + [np.zeros((n, nh))]]

    def blocks(lam):
        d = np.concatenate([[lam - PLANT_R], 1.5 + 0.5 * np.cos(np.arange(1, 52) + 3 * lam)])
        X = Rsp @ (Ra * d) @ Rb.T
        G0, Yr, H = X[:, :n0], X[:, n0:n0 + nr], X[:, n0 + nr:]
        Yn = G0 @ An + H @ Gam + Nsp @ (Zn * rho + eta * En)
        G = np.hstack([G0, Yr, Yn]) * S @ Vc.T
        B = [Phi.T @ G] + [P_.copy() for P_ in Phis] + [H]
        if seed:
            B = [b + delta * e * np.max(np.abs(b)) for b, e in zip(B, EB)]
        return B
    return blocks


class FnCache:
    """BlockCache's interface over a function lam -> blocks"""

    def __init__(self, fun):
        self.fun, self.mem, self.n_new, self.sec = fun, {}, 0, 0.0

    def __call__(self, lam):
        if lam not in self.mem:
            self.mem[lam] = self.fun(lam)
            self.n_new += 1
        return self.mem[lam]


def selftest():
    r = PLANT_R
    lo, hi = r - 0.004, r + 0.006
    ok = True

    def run(seed, floor):
        c = FnCache(planted_system(seed))
        R = Reduced(c(lo), 0.1, floor)
        rec = root_one(R, c, lo, hi, 1e-13, 40)
        return rec, R
    print(f"planted root r = {r!r}, bracket ({lo!r}, {hi!r}); mutate {MUTATE or 'none'}", flush=True)
    rec, R = run(0, 3e-5)
    good = rec["root"] is not None and abs(rec["root"] - r) <= 1e-9
    ok &= good
    print(f"P1 noise-free, floor 3e-5: n_reg {R.n_reg}, dropped {R.m}, rho_max {' '.join(f'{v:.1e}' for v in R.rho)}; root "
          f"{rec['root']!r}, |root - r| {abs(rec['root'] - r) if rec['root'] is not None else float('nan'):.1e} "
          f"(<= 1e-9) {'ok' if good else 'FAIL'}", flush=True)
    rec0, _ = run(0, 0.0)
    print(f"   (det M, noise-free: root {rec0['root']!r}, |root - r| "
          f"{abs(rec0['root'] - r) if rec0['root'] is not None else float('nan'):.1e}; float64 rounding against rho 1e-12, "
          f"reported only)", flush=True)
    roots = []
    for seed in (1, 2):
        rec, R = run(seed, 3e-5)
        roots.append(rec["root"])
        print(f"   seed {seed}, floor 3e-5: dropped {R.m}, rho_max {' '.join(f'{v:.1e}' for v in R.rho)}; root {rec['root']!r}",
              flush=True)
    good = all(v is not None and abs(v - r) <= 1e-8 for v in roots) and abs(roots[0] - roots[1]) <= 1e-8
    ok &= good
    print(f"P2 noisy states, floor 3e-5: |root - r| {[abs(v - r) if v is not None else None for v in roots]}, "
          f"between seeds {abs(roots[0] - roots[1]) if None not in roots else None} (each <= 1e-8) "
          f"{'ok' if good else 'FAIL'}", flush=True)
    dm = []
    for seed in (1, 2):
        rec, R = run(seed, 0.0)
        dm.append(rec["root"])
    good = None not in dm and abs(dm[0] - dm[1]) > 1e-5
    if None in dm:
        good = True                                     # a root lost from the bracket is scatter too
    ok &= good
    print(f"P3 det M (floor 0) on the two noisy states: roots {dm}; between seeds "
          f"{abs(dm[0] - dm[1]) if None not in dm else 'a root left the bracket'} (> 1e-5: the planted ladder "
          f"scatters det M) {'ok' if good else 'FAIL'}", flush=True)
    print(f"selftest (mutate {MUTATE or 'none'}): {'PASS' if ok else 'FAIL'}", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "blocks":
        sys.exit(blockscmd(sys.argv[2:]))
    if cmd == "root":
        sys.exit(rootcmd(sys.argv[2:]))
    if cmd == "selftest":
        sys.exit(selftest())
    if cmd == "plant":
        sys.exit(plantcmd(sys.argv[2:]))
    print(__doc__)
    sys.exit(2)
