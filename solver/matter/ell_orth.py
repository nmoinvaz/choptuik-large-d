#!/usr/bin/env python3
"""l = 1 growth rate without the decaying-mode ladder: reduced orthonormalized shooting (#1111 stage 2).

DSSEll.mode_matrix's determinant reduces exactly to the matching at the last node,
    det M(lam) = det[-G, H],   G = Phi_11 ... Phi_1 C0 (blk, nc),   H = block 12 (blk, nh),
where C0 is block 0 (centre data -> node 0), Phi_i block i (node i-1 -> node i) and H the horizon block, each the
derivative of DSSEll's discrete block map (ell_fastm.block_lin, the variational RK4 map). G's singular values carry
the ladder of matter/ELL.md section 6: centre-regular directions whose images at the last node are 1e-8 (k_c 31,
D 10.5) to below 1e-15 (k_c 55, D 16) of the largest. Their image directions are set by the background to a relative
accuracy (background error)/(singular value), so any formulation that keeps them, exactly equivalent to det M, has
det M's roots and their scatter (stage 1: the scatter is the exact discrete operator's, not rounding).

Here the centre-regular subspace is propagated outward by Godunov's orthonormalization (QR after every block, the
diagonal of R kept positive), and only its part above a threshold theta of the centre map's largest singular value is
matched:
    1. at a reference lam_ref: G = Q T by the QR sweep; the SVD T = U diag(s) V^T; V_d = the columns of V with
       s / s[0] >= theta (n_d of them); the horizon basis Q_H from the QR of H;
    2. at each lam: A(lam) = [-Q_d(lam), Q_H(lam)], blk x (n_d + nh), Q_d the QR sweep of C0 V_d;
       P = the Q factor of A(lam_ref) (blk x (n_d + nh), fixed);
       f(lam) = det(P^T A(lam)), carried as (sign, ln|f|);
    3. lam_1 = the root of f by Brent's method on sign exp(ln|f| - ref).
With theta = 0 (n_d = nc) A is square and f = det(P^T) det A, whose sign is det M's: the same roots (the control
--mutate=keepall). With theta > 0 the matching is over-determined by nc - n_d rows; P keeps the rows that A(lam_ref)
spans, so the root is that of the dropped modes' absence: it moves by about (their contribution at the last node,
<= theta times their centre amplitude) / (f's slope), and by nothing of order (background error)/(dropped singular
value). The theta and lam_ref scans of the root (command root) measure both.

    python ell_orth.py blocks STUB_OR_MAP STATE D LAMS OUTDIR [--b12=f64|fast|ddm] [--tag=NAME]
        the 13 blocks at each lam of LAMS (comma-separated) saved to OUTDIR/<tag>_lam<lam>.npz (float64; with
        --b12=fast or ddm also the double-double block 12's high and low parts). STUB_OR_MAP: a stub record
        (.jsonl, ell_fastm.load_system's record-system check) or a chord state's .map.json (i1101_weakdir's chord).
    python ell_orth.py root STUB_OR_MAP STATE D LO HI OUT.jsonl [--theta=1e-10,...] [--lref=L] [--tol=1e-10]
                       [--maxev=20] [--b12=f64|fast|ddm] [--mutate=keepall] [--cache=DIR]
        the root of f in (LO, HI) for each theta (first theta by Brent, the others by Brent on the cached blocks
        and new ones as needed); lam_ref defaults to LO. One record per evaluation and one per root, appended.
    python ell_orth.py selftest [--mutate=keepall|nodrop|lref]
        planted block systems with a known root (below); exit 0 only if every case reads as written.

Planted cases (written before the first run). A block system of the real layout's shape (nc = 20 centre, nh = 30
horizon, blk = 50) whose matching at the last node is G = W diag(K_L, K_S) and H likewise, W a random orthogonal
matrix: a low sector whose 2x2-reduced determinant is (lam - r) times a positive function (r = 2.2449011058 planted),
and a ladder sector of 8 centre directions with images 10^-3 ... 10^-14 at node 0, matched to its own horizon
directions with no root in the bracket. Blocks 1-11 are fixed near-orthogonal maps. "Background error": every block
B -> B + delta E_B max|B|, E_B random normal, two seeds (two "states").
  P1 delta = 0: f's root within 1e-11 of r (theta 1e-6), and the det M root (theta 0) within 1e-11 of r.
  P2 delta = 1e-9, seeds 1 and 2: f's roots (theta 1e-6) within 1e-8 of r and of each other.
  P3 the same with theta 0 (det M): the two roots differ by more than 1e-5 (the ladder's scatter is planted; if
     this fails the planted model does not have the effect and P2 means nothing).
  Controls (each must make the selftest exit 1): keepall (theta forced to 0 everywhere: P2 fails), nodrop (the
  ladder directions kept in V_d although theta says drop: P2 fails), lref (P recomputed at every lam: f has no sign
  change, P1 fails).

References: S. K. Godunov, On the numerical solution of boundary-value problems for systems of linear ordinary
differential equations, Uspekhi Mat. Nauk 16(3), 171 (1961) *(unverified)*; S. D. Conte, The numerical solution of
linear boundary value problems, SIAM Rev. 8, 309 (1966) *(unverified)*; R. P. Brent, Algorithms for Minimization
without Derivatives (Prentice-Hall, 1973), ch. 4 *(unverified)*, as scipy's brentq."""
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
        elif b12 == "ddm":
            Md = E.mode_matrix(z, lam, only=[NB - 1])
            blk = 3 * S.n_odd + 2 * S.n_even
            r0 = (NB - 1) * blk
            dd12 = (Md.h[r0:r0 + blk, c0:c0 + nf].copy(), Md.l[r0:r0 + blk, c0:c0 + nf].copy())
        else:
            raise ValueError(f"--b12={b12}: f64, fast or ddm")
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
    """f(lam) = det(P^T [-Q_d(lam), Q_H(lam)]) with V_d and P fixed at a reference lam (module docstring)"""

    def __init__(self, Bref, theta, lref=None):
        self.theta = 0.0 if MUTATE == "keepall" else float(theta)
        self.lref = lref
        Q, T, self.logdiag = centre_map(Bref)
        U, s, Vt = np.linalg.svd(T)
        self.s = s / s[0]
        keep = self.s >= self.theta
        if MUTATE == "nodrop":
            keep[:] = True
        self.Vd = Vt[keep].T.copy()
        self.n_d = int(keep.sum())
        self.P = np.linalg.qr(self.A(Bref))[0]

    def A(self, B):
        Qd, _ = sweep(B, self.Vd)
        QH, _ = qrp(B[-1])
        return np.hstack([-Qd, QH])

    def f(self, B):
        A = self.A(B)
        P = np.linalg.qr(A)[0] if MUTATE == "lref" else self.P
        s, l = np.linalg.slogdet(P.T @ A)
        sv = np.linalg.svd(A, compute_uv=False)
        return float(s), float(l), float(sv[-1]), float(sv[-2])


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


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "blocks":
        sys.exit(blockscmd(sys.argv[2:]))
    print(__doc__)
    sys.exit(2)
