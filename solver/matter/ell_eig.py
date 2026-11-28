#!/usr/bin/env python3
"""Eigenvalues of an analytic matrix family T(lam) in a disc: Beyn's contour integral, a lift of the lam-independent
floor, and polishing (#1115, matter/ELL_EIG.md).

Generic over a solve of T(z) X = V:
  1. beyn: the moments A_k = (2 pi i)^-1 int lam^k T(lam)^-1 V dlam (k = 0, 1) by the trapezoid rule on N points of
     the circle |lam - c| = r (for a real family, T(conj lam) = conj T(lam) halves the solves). The rank of A_0 counts
     singular values above rank_rel s_0 and above abs_tol N max |X_j| (an empty circle gives quadrature noise only);
     the eigenvalues are those of U_0^H A_1 W_0 S_0^-1, the eigenvectors U_0 times its eigenvectors. The rule on every
     other point gives a second set (half_diff, an error estimate).
  2. polish: Newton's method on the bordered system [[T(lam), T'(lam) x], [u^H, 0]] [dx; dlam] = -[T x; u^H x - 1]
     (u the start vector), and residual inverse iteration (Neumaier 1985) when Newton does not converge. Converged:
     a step below 1e-12 relative, or a step below STALL (1e-8) that stops halving after 3 steps (rounding-limited;
     the last step is recorded as last_dlam).
  3. lift: the floor's singular triplets (sigma < tau sigma_max) at five real points of the diameter, c + r t,
     t = -1, -1/2, 0, 1/2, 1. A triplet of the point t = -1 is lam-independent when every other point has a candidate
     value within dsig of its value in log10 (absolute values, nearest unmatched, greedy; sigma_max moves with lam). The lift is W = sigma_max U_f V_f^H over the
     lam-independent triplets of the point t = -1, fixed, so T + W stays analytic. A decoupled lam-independent floor
     keeps every eigenvalue under the lift (det(T + W) = det T times a nonzero factor) while the solve becomes
     well-conditioned. A triplet whose value moves (an eigenvalue's own direction, whose value dips near it) is kept.
     Candidates below RES_FLOOR sigma_max (1e-13, about 500 u: there float64 assembly noise moves a value by 0.05 in
     log10) are unresolved: they are lifted as by size and counted apart, since float64 cannot resolve an eigenvalue
     carried there.
     Values, not singular vectors, are compared: a floor in a Schur complement of a chain (ell_eigs.ill_operator's
     coupled form, the shooting structure) has vectors that turn with lam through the chain while its values do not.
     --mutate=sizelift lifts every candidate (ell_eigs.floor_lift's rule), --mutate=nolift none.
On a hybridized floor (an eigenvalue coupled to the floor's directions) the lifted family is a reduced operator: its
eigenvalue is the one with the couplings removed, conditional on their being negligible (ELL_EIG.md section 2).

    python ell_eig.py planted [--mutate=beyn|nopolish]
        ell_eigs.planted's quadratic family (n 40) on its circle: every true eigenvalue inside found within 1e-10 after
        the polish, none extra (P1). --mutate=beyn drops the lam weight of A_1; --mutate=nopolish skips the polish.
        Each must fail (exit 1).
    python ell_eig.py planted_ill [--mutate=nolift|sizelift]
        ell_eigs.ill_operator at rel 1e-2, 1e-13, 1e-17, decoupled and coupled, the 'none' and 'one' circles of
        ell_eigs.planted_ill and its bar (polished converged eigenvalues inside, merged within 1e-8, equal to the true
        ones inside within 1e-8), with the lam-independent lift (P2). --mutate=nolift must fail.
    python ell_eig.py planted_hyb [--mutate=sizelift|nolift]
        (P3) (a) ill_operator's decoupled form at rel 1e-10 with the floor coupled to T0 at strength eta, the Schur shift
        (eta^2/eps)|C||D| 1e-4 of |T0|: the exact eigenvalue near T0's (from the Schur complement of the planted
        factors) must differ from T0's by more than 1e-6, and the lam-independent lift must return the exact one
        within 1e-8 (it keeps the floor member that carries the zero: a solve fix); the size lift's value, the
        decoupled one, is printed for reading. (First written at rel 1e-13 with the bar "the lifted eigenvalue is
        T0's within 1e-8", which has the two lifts reversed; revised after its first run, before any real data.) (b) T0's
        eigenvalue made weak (T0 times a constant left factor that scales its left eigen-direction by 1e-6, which
        keeps every eigenvalue; 1e-11 would leave it known only to u/1e-11 after the mixing): the lifted eigenvalue must be T0's within 1e-8. --mutate=sizelift must miss (b) by
        more than 1e-6.
    python ell_eig.py blocks CACHE TAG A B M [--check=X] [--m2=7]
        a real family from cached blocks (ell_orth BlockCache files TAG_<b12>_lam<lam>.npz at the m Chebyshev points
        of [A, B]): M(lam) assembled as DSSEll.mode_matrix from the 13 blocks, each a barycentric interpolant in lam,
        M' its derivative. --check compares the interpolant against a direct block file at X.
    python ell_eig.py disc CACHE TAG A B M C R OUT.jsonl [--N=32] [--p=12] [--op=node11|M] [--lift=lamind|size|none]
                          [--tau=1e-4] [--dsig=0.05] [--b12=rust|fast] [--rii_max=15]
        Beyn on the family (+ W) in the disc |lam - C| = R, polished; the interpolant at the disc's top point against
        the one on the m - 2 inner nodes (refused above 1e-12 of max |block|); one record with the lift's selection
        and every eigenvalue. --op=node11 (default): Node11Family with lam_r = C (in M, lam_1's member lies near
        rounding, #1025); --op=M: the full mode matrix. Every lifted value is conditional on the reduced operator.

References: W.-J. Beyn, An integral method for solving nonlinear eigenvalue problems, Linear Algebra Appl. 436 (2012)
3839; A. Neumaier, Residual inverse iteration for the nonlinear eigenvalue problem, SIAM J. Numer. Anal. 22 (1985) 914;
A. Ruhe, Algorithms for the nonlinear eigenvalue problem, SIAM J. Numer. Anal. 10 (1973) 674 (the bordered Newton
step is his "Newton's method applied to the nonlinear system"); J.-P. Berrut and L. N. Trefethen, Barycentric Lagrange
interpolation, SIAM Rev. 46 (2004) 501."""
import json
import os
import sys
import time

import numpy as np
import scipy.linalg as sl

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
MUT = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
NB = 13


# ---------------------------------------------------------------- Beyn
def _beyn_eigs(A0, A1, rank_rel, abs_floor):
    U, s, Wh = np.linalg.svd(A0, full_matrices=False)
    k = int(np.sum(s > max(rank_rel * s[0], abs_floor))) if s[0] > 0 else 0
    if k == 0:
        return np.array([]), np.zeros((A0.shape[0], 0)), s
    B = (U[:, :k].conj().T @ A1 @ Wh[:k].conj().T) / s[:k]
    ev, Y = np.linalg.eig(B)
    return ev, U[:, :k] @ Y, s


def beyn(solve, n, c, r, N=24, p=12, real=True, seed=7, rank_rel=1e-9, abs_tol=1e-10):
    """eigenvalues of T inside |lam - c| = r; solve(lam, V) -> T(lam)^-1 V. Returns dict(ev, vec, sv, rank, ev_half)"""
    V = np.random.default_rng(seed).standard_normal((n, p))
    A = [np.zeros((n, p), complex) for _ in range(4)]   # A0, A1 on all points; on the even points
    xs = 0.0
    js = range(N // 2) if real else range(N)
    for j in js:
        th = 2 * np.pi * (j + 0.5) / N
        lam = c + r * np.exp(1j * th)
        X = solve(lam, V) * (r * np.exp(1j * th) / N)
        xs = max(xs, float(np.linalg.norm(X, 2)))
        w1 = X if MUT == "beyn" else lam * X
        if real:                                       # the conjugate point adds the conjugate term
            a0, a1 = 2 * X.real, 2 * w1.real
        else:
            a0, a1 = X, w1
        A[0] += a0; A[1] += a1
        # the rule on every other point: point j if j is even; for a real family the conjugate point N - 1 - j
        # stands for itself, and it is even when j is odd (the pair's sum is not this rule's)
        if j % 2 == 0:
            A[2] += 2 * X; A[3] += 2 * w1
        elif real:
            A[2] += 2 * X.conj(); A[3] += 2 * w1.conj()
    fl = abs_tol * N * xs
    ev, vec, s = _beyn_eigs(A[0], A[1], rank_rel, fl)
    evh = _beyn_eigs(A[2], A[3], rank_rel, fl)[0]
    return dict(ev=ev, vec=vec, sv=s, rank=len(ev), ev_half=evh, abs_floor=fl)


# ---------------------------------------------------------------- polish
def bordered_newton(Tf, dTf, lam, x, tol=1e-12, maxit=20):
    """Newton on [T(lam) x = 0, u^H x = 1]; returns (lam, x, its, last |dlam|, converged)"""
    u = x / np.linalg.norm(x)
    x = x / (u.conj() @ x)
    n = len(x)
    dl = np.inf
    for it in range(maxit):
        T = Tf(lam)
        Tx = T @ x
        K = np.zeros((n + 1, n + 1), complex)
        K[:n, :n] = T
        K[:n, n] = dTf(lam) @ x
        K[n, :n] = u.conj()
        rhs = -np.concatenate([Tx, [u.conj() @ x - 1.0]])
        try:
            d = sl.solve(K, rhs, check_finite=False)
        except (sl.LinAlgError, ValueError):
            return lam, x, it, dl, False
        x = x + d[:n]
        dl0, dl = dl, abs(d[n])
        lam = lam + d[n]
        if not np.isfinite(lam):
            return lam, x, it + 1, dl, False
        if dl < tol * max(1.0, abs(lam)) or stalled(it, dl, dl0, lam):
            return lam, x, it + 1, dl, True
    return lam, x, maxit, dl, False


STALL = 1e-8                                          # a step below this (relative) that stops shrinking: converged


def stalled(it, dl, dl0, lam):
    """rounding-limited convergence: after 3 steps the step no longer halves and is below STALL relative (an
    ill-conditioned eigenvalue is fixed only to its condition times u; the last step is reported as its accuracy)"""
    return it >= 3 and dl >= 0.5 * dl0 and dl < STALL * max(1.0, abs(lam))


def rii(Tf, dTf, lam, x, tol=1e-12, maxit=40):
    """residual inverse iteration (Neumaier 1985), shift fixed at the start: lam_{k+1} from u^H T(s)^-1 T(lam) x_k = 0
    by Newton's method, x_{k+1} = x_k - T(s)^-1 T(lam_{k+1}) x_k"""
    lu = sl.lu_factor(Tf(lam), check_finite=False)
    u = x / np.linalg.norm(x)
    x = x / (u.conj() @ x)
    dl = np.inf
    for it in range(maxit):
        l0 = lam
        try:
            for _ in range(8):
                f = u.conj() @ sl.lu_solve(lu, Tf(lam) @ x, check_finite=False)
                fp = u.conj() @ sl.lu_solve(lu, dTf(lam) @ x, check_finite=False)
                if fp == 0 or not np.isfinite(f / fp):
                    break
                lam = lam - f / fp
            x = x - sl.lu_solve(lu, Tf(lam) @ x, check_finite=False)
            x = x / (u.conj() @ x)
        except (ValueError, sl.LinAlgError, FloatingPointError):
            return lam, x, it, dl, False
        dl0, dl = dl, abs(lam - l0)
        if not (np.isfinite(lam) and np.all(np.isfinite(x))):
            return lam, x, it + 1, dl, False
        if dl < tol * max(1.0, abs(lam)) or stalled(it, dl, dl0, lam):
            return lam, x, it + 1, dl, True
    return lam, x, maxit, dl, False


def polish_all(Tf, dTf, res, c, r, tol=1e-12, rii_max=40):
    """polish every Beyn eigenvalue within 1.5 r (bordered Newton, then RII if it fails); upper half plane only for a
    real family (conjugates added). Returns records."""
    out = []
    for e, v in sorted(zip(res["ev"], res["vec"].T), key=lambda t: abs(t[0] - c)):
        real = abs(e.imag) < 1e-7 * max(1.0, abs(e))
        if not real and e.imag < 0:
            continue
        x0 = v.copy()
        if MUT == "nopolish" or abs(e - c) > 1.5 * r:
            lam, x, it, dl, conv, how = e, x0, 0, None, None, "none"
        else:
            lam, x, it, dl, conv = bordered_newton(Tf, dTf, complex(e), x0, tol)
            how = "newton"
            if not conv or abs(lam - e) > r:
                lam, x, it, dl, conv = rii(Tf, dTf, complex(e), x0, tol, maxit=rii_max)
                how = "rii"
            if real and conv:
                lam = complex(lam.real, 0.0) if abs(lam.imag) < 1e-10 * max(1.0, abs(lam)) else lam
        if np.isfinite(lam) and np.all(np.isfinite(x)):
            T = Tf(lam)
            resid = float(np.linalg.norm(T @ x) / (np.linalg.norm(T) * np.linalg.norm(x)))   # Frobenius norm of T
        else:
            lam, resid, conv = complex(np.nan, np.nan), np.inf, False
        hd = float(min((abs(e - h) for h in res["ev_half"]), default=np.inf))
        rec = dict(beyn=[float(e.real), float(e.imag)], lam=[float(np.real(lam)), float(np.imag(lam))], how=how,
                   its=it, last_dlam=None if dl is None else float(dl), converged=conv, resid=resid, half_diff=hd,
                   moved=float(abs(lam - e)), inside=bool(abs(lam - c) < r))
        out.append(rec)
        if not real:
            out.append(dict(rec, beyn=[rec["beyn"][0], -rec["beyn"][1]], lam=[rec["lam"][0], -rec["lam"][1]]))
    return out


def inside_set(recs, merge=1e-8):
    """converged polished eigenvalues inside, merged within merge"""
    got = []
    for q in recs:
        lq = complex(*q["lam"])
        if q["inside"] and q["converged"] and all(abs(lq - g) >= merge for g in got):
            got.append(lq)
    return got


# ---------------------------------------------------------------- lift
RES_FLOOR = 1e-13                                     # below this times sigma_max a value is float64 noise


def lift_select(Tf, c, r, tau=1e-6, dsig=0.05, ts=(-1.0, -0.5, 0.0, 0.5, 1.0), mode=None, res_floor=RES_FLOOR):
    """(W or None, info): the lam-independent floor of T on the real diameter (module docstring)"""
    mode = mode or ("size" if MUT == "sizelift" else ("none" if MUT == "nolift" else "lamind"))
    svs = []
    for t in ts:
        U, s, Vh = np.linalg.svd(np.real_if_close(Tf(complex(c + r * t))))
        svs.append((U, s, Vh))
    U0, s0, Vh0 = svs[0]
    cand = np.where(s0 < tau * s0[0])[0]
    info = dict(mode=mode, tau=tau, dsig=dsig, n_cand=int(len(cand)), sigma_max=float(s0[0]),
                cand_log10=[float(v) for v in np.log10(s0[cand] / s0[0])])
    if mode == "none" or len(cand) == 0:
        info.update(n_lift=0)
        return None, info
    if mode == "size":
        keep = cand
    else:
        ok = np.ones(len(cand), bool)
        unres = s0[cand] < res_floor * s0[0]           # unresolved: lifted as by size, counted apart
        maxdev = np.zeros(len(cand))
        for (U, s, Vh) in svs[1:]:
            pool = list(np.where(s < 10 * tau * s[0])[0])
            lv = np.log10(s)                           # absolute: sigma_max itself moves with lam
            for ci in np.argsort(s0[cand]):            # smallest first, greedy nearest unmatched
                j = cand[ci]
                l0 = np.log10(s0[j])
                if not pool:
                    ok[ci] = False
                    continue
                k = min(pool, key=lambda q: abs(lv[q] - l0))
                dev = abs(lv[k] - l0)
                maxdev[ci] = max(maxdev[ci], dev)
                if dev <= dsig:
                    pool.remove(k)
                else:
                    ok[ci] = False
        ok |= unres
        keep = cand[ok]
        info.update(n_unresolved=int(np.sum(unres)), n_resolved_lamind=int(np.sum(ok & ~unres)),
                    maxdev_log10=[float(v) for v in maxdev], excluded=[int(j) for j in cand[~ok]],
                    excluded_log10=[float(np.log10(s0[j] / s0[0])) for j in cand[~ok]])
    info.update(n_lift=int(len(keep)))
    if len(keep) == 0:
        return None, info
    W = s0[0] * (U0[:, keep] @ Vh0[keep])
    return W, info


def lifted(Tf, W):
    return Tf if W is None else (lambda lam: Tf(lam) + W)


def lu_solver(Tf):
    return lambda lam, V: sl.lu_solve(sl.lu_factor(Tf(lam), check_finite=False), V, check_finite=False)


# ---------------------------------------------------------------- planted families
def quad_family(seed=1, n=40):
    rng = np.random.default_rng(seed)
    A, B, C = (rng.standard_normal((n, n)) for _ in range(3))
    L0 = np.block([[np.zeros((n, n)), np.eye(n)], [A, -B]])
    L1 = np.block([[np.eye(n), np.zeros((n, n))], [np.zeros((n, n)), C]])
    true = sl.eigvals(L0, L1)
    true = true[np.isfinite(true)]
    return (lambda lam: A - lam * B - lam ** 2 * C), (lambda lam: -B - 2 * lam * C), true


def planted():
    T, dT, true = quad_family()
    c = float(true[np.argmin(np.abs(true - 0.5))].real)
    d = np.unique(np.round(np.abs(true - c), 12))
    r = 0.5 * (d[3] + d[4])
    inside = [t for t in true if abs(t - c) < r]
    res = beyn(lu_solver(T), 40, c, r, 64, 10)
    got = inside_set(polish_all(T, dT, res, c, r))
    found = sum(min((abs(g - t) for g in got), default=np.inf) < 1e-10 for t in inside)
    bad = [g for g in got if min(abs(g - t) for t in inside) >= 1e-10] if inside else got
    ok = found == len(inside) and not bad
    print(f"planted (P1): circle |lam - {c:.6f}| = {r:.6f} holds {len(inside)}; A_0 rank {res['rank']}; {found} found "
          f"within 1e-10, {len(bad)} extra ({'OK' if ok else 'BAD'})" + (f"  [MUTATION {MUT}]" if MUT else ""))
    return ok


def ill_family(rel, coupled, eta=0.0, weak=0.0, seed=2):
    """ell_eigs.ill_operator (same seeds and factors) with derivatives; eta couples the floor to T0 (decoupled form
    only), weak scales T0's left eigen-direction at its eigenvalue nearest 0.5 (a constant left factor). Returns
    (T, dT, true eigenvalues of the operator, T0's eigenvalue nearest 0.5, info)"""
    rng = np.random.default_rng(1)
    n0 = 40
    A, B, C = (rng.standard_normal((n0, n0)) for _ in range(3))
    L0 = np.block([[np.zeros((n0, n0)), np.eye(n0)], [A, -B]])
    L1 = np.block([[np.eye(n0), np.zeros((n0, n0))], [np.zeros((n0, n0)), C]])
    true = sl.eigvals(L0, L1)
    true = true[np.isfinite(true)]
    re = np.sort(true[np.abs(true.imag) < 1e-12].real)
    lt = re[np.argmin(np.abs(re - 0.5))]
    T0 = lambda lam: A - lam * B - lam ** 2 * C
    dT0 = lambda lam: -B - 2 * lam * C
    Lw = np.eye(n0)
    if weak:
        Uw, sw, Vw = np.linalg.svd(T0(lt))
        y = Uw[:, -1]                                  # left null vector at the eigenvalue
        Lw = np.eye(n0) - (1 - weak) * np.outer(y, y)
    g = np.random.default_rng(seed)
    m = 8
    K = g.standard_normal((m, m)); K = K - K.T
    s = np.exp(g.uniform(np.log(0.5), np.log(2.0), m))
    eps = rel * np.linalg.norm(T0(0.5), 2)
    n = n0 + m
    P = np.linalg.qr(g.standard_normal((n, n)))[0]
    Q = np.linalg.qr(g.standard_normal((n, n)))[0]
    nb = 60
    R = g.standard_normal((nb, nb)) / np.sqrt(nb)
    F, G = g.standard_normal((nb, n)), g.standard_normal((n, nb))
    h = np.random.default_rng(11)
    Cc, Dc = h.standard_normal((n0, m)), h.standard_normal((m, n0))
    Ef = lambda lam: eps * (sl.expm(lam * K) * s[None, :])
    dEf = lambda lam: eps * ((K @ sl.expm(lam * K)) * s[None, :])

    def Z(lam, d=False):
        dt = complex if np.iscomplexobj(lam) else float
        X = np.zeros((n, n), dt)
        X[:n0, :n0] = Lw @ (dT0(lam) if d else T0(lam))
        X[n0:, n0:] = dEf(lam) if d else Ef(lam)
        if eta and not d:
            X[:n0, n0:] = eta * Cc
            X[n0:, :n0] = eta * Dc
        return P @ X @ Q

    info = dict(eps=float(eps), n=n)
    if not coupled:
        return (lambda lam: Z(lam)), (lambda lam: Z(lam, True)), true, lt, \
            dict(info, Schur=(lambda lam: T0(lam) - eta ** 2 * Cc @ np.linalg.solve(Ef(lam), Dc)),
                 dSchur=dT0)

    def Zf(lam, d=False):
        Tc = 3 * np.eye(nb) + 0.1 * lam * R
        S_ = Z(lam)
        Ti = np.linalg.solve(Tc, F)
        if not d:
            return np.block([[Tc, F], [G, S_ + G @ Ti]])
        dTc = 0.1 * R
        dS = Z(lam, True) - G @ np.linalg.solve(Tc, dTc @ Ti)
        return np.block([[dTc, np.zeros_like(F)], [np.zeros_like(G), dS]])
    return (lambda lam: Zf(lam)), (lambda lam: Zf(lam, True)), true, lt, info


def circles(true):
    re = np.sort(true[np.abs(true.imag) < 1e-12].real)
    c1 = re[np.argmin(np.abs(re - 0.5))]
    dd = np.sort(np.abs(true - c1))
    g = np.linspace(-2, 2, 4001)
    dist = np.array([np.min(np.abs(true - x)) for x in g])
    return (("none", g[np.argmax(dist)], 0.25 * dist.max()), ("one", c1, 0.25 * dd[1]))


def run_case(T, dT, n, c, r, tau=1e-6):
    W, info = lift_select(T, c, r, tau=tau)
    Tl = lifted(T, W)
    dTl = dT
    res = beyn(lu_solver(Tl), n, c, r, 24, 12)
    return inside_set(polish_all(Tl, dTl, res, c, r)), res, info


def planted_ill():
    allok = True
    for coupled in (False, True):
        for rel in (1e-2, 1e-13, 1e-17):
            T, dT, true, lt, info0 = ill_family(rel, coupled)
            n = T(0.3).shape[0]
            for case, c, r in circles(true):
                inside = [t for t in true if abs(t - c) < r]
                got, res, info = run_case(T, dT, n, c, r)
                found = sum(min((abs(u - t) for u in got), default=np.inf) < 1e-8 for t in inside)
                ok = found == len(inside) and len(got) == len(inside)
                allok &= ok
                print(f"planted_ill (P2): {'coupled' if coupled else 'decoupled'}, rel {rel:.0e}, {case}: holds "
                      f"{len(inside)}; lift {info['mode']} {info.get('n_lift', 0)} of {info['n_cand']}; A_0 rank "
                      f"{res['rank']} (sv {res['sv'][0]:.1e} .. {res['sv'][-1]:.1e}); {found} found, {len(got)} "
                      f"inside ({'OK' if ok else 'BAD'})" + (f"  [MUTATION {MUT}]" if MUT else ""), flush=True)
    print(f"planted_ill: {'OK' if allok else 'BAD'}")
    return allok


def schur_root(info, lt):
    """the exact eigenvalue near lt of the eta-coupled decoupled family: a zero of det(T0 - eta^2 C (eps E)^-1 D),
    by Newton on the bordered Schur complement"""
    Sf = info["Schur"]
    dS = lambda lam: (Sf(lam + 1e-7) - Sf(lam - 1e-7)) / 2e-7
    U, s, Vh = np.linalg.svd(Sf(lt))
    lam, x, it, dl, conv = bordered_newton(Sf, dS, complex(lt), Vh[-1].conj(), tol=1e-14)
    return lam, conv


def planted_hyb():
    ok_all = True
    # (a) hybridized floor at rel 1e-10 (resolved): eta with (eta^2/eps)|C||D| = 1e-4 |T0|
    rel = 1e-10
    T, dT, true, lt, info = ill_family(rel, False)
    eps = info["eps"]
    rng = np.random.default_rng(11)
    Cc, Dc = rng.standard_normal((40, 8)), rng.standard_normal((8, 40))
    T0n = np.linalg.norm(T(0.5), 2)
    eta = np.sqrt(1e-4 * T0n * eps / (np.linalg.norm(Cc, 2) * np.linalg.norm(Dc, 2)))
    T, dT, true, lt, info = ill_family(rel, False, eta=eta)
    lex, conv = schur_root(info, lt)
    shift = abs(lex - lt)
    c, r = [x for x in circles(true) if x[0] == "one"][0][1:]
    got, res, li = run_case(T, dT, info["n"], c, r)
    near = min((abs(g - lex) for g in got), default=np.inf)
    W2, li2 = lift_select(T, c, r, mode="size")
    T2 = lifted(T, W2)
    got2 = inside_set(polish_all(T2, dT, beyn(lu_solver(T2), info["n"], c, r, 24, 12), c, r))
    near2 = min((abs(g - lt) for g in got2), default=np.inf)
    ok_a = conv and shift > 1e-6 and near < 1e-8
    ok_all &= ok_a
    print(f"planted_hyb (P3a): rel {rel:.0e}, eta {eta:.2e}, eps {eps:.2e}: exact eigenvalue {lex.real:.12f} "
          f"({'converged' if conv else 'NOT converged'}), {shift:.2e} from T0's {lt:.12f} (bar > 1e-6); lift "
          f"{li['mode']} {li.get('n_lift', 0)} of {li['n_cand']}: eigenvalue {near:.1e} from the exact one (bar 1e-8) "
          f"({'OK' if ok_a else 'BAD'}); for reading, the size lift ({li2.get('n_lift', 0)} of {li2['n_cand']}) "
          f"gives one {near2:.1e} from T0's: the decoupled value" + (f"  [MUTATION {MUT}]" if MUT else ""), flush=True)
    rel = 1e-13
    # (b) weak eigenvalue: T0's left eigen-direction scaled by 1e-6
    T, dT, true, lt, info = ill_family(rel, False, weak=1e-6)
    got, res, li = run_case(T, dT, info["n"], c, r)
    near = min((abs(g - lt) for g in got), default=np.inf)
    ok_b = near < 1e-8
    ok_all &= ok_b
    print(f"planted_hyb (P3b): weak eigenvalue (left direction x 1e-6): lift {li['mode']} {li.get('n_lift', 0)} of "
          f"{li['n_cand']} (excluded log10 sigma {', '.join(f'{v:.1f}' for v in li.get('excluded_log10', []))}); "
          f"A_0 rank {res['rank']}; nearest eigenvalue {near:.1e} from T0's (bar 1e-8) ({'OK' if ok_b else 'BAD'})"
          + (f"  [MUTATION {MUT}]" if MUT else ""), flush=True)
    print(f"planted_hyb: {'OK' if ok_all else 'BAD'}")
    return ok_all


# ---------------------------------------------------------------- the real family from cached blocks
class BlockFamily:
    """M(lam) = DSSEll.mode_matrix's layout from the 13 blocks, each a barycentric interpolant in lam of cached real
    blocks at the m Chebyshev points (first kind) of [a, b] (ell_orth.ChebAll's nodes and files)"""

    def __init__(self, cache, tag, a, b, m, b12="rust", nodes_sel=None):
        self.a, self.b, self.m = float(a), float(b), int(m)
        k = np.arange(m)
        th = (2 * k + 1) * np.pi / (2 * m)
        x = 0.5 * (a + b) + 0.5 * (b - a) * np.cos(th)
        w = (-1.0) ** k * np.sin(th)
        sel = np.arange(m) if nodes_sel is None else np.asarray(nodes_sel)
        self.x, self.w = x[sel], w[sel]
        if nodes_sel is not None:                       # a subset: the general weights 1 / prod (x_j - x_k)
            d = self.x[:, None] - self.x[None, :]
            np.fill_diagonal(d, 1.0)
            self.w = 1.0 / np.prod(d, axis=1)
            self.w = self.w / np.max(np.abs(self.w))
        self.V = []
        for xi in self.x:
            d = np.load(os.path.join(cache, f"{tag}_{b12}_lam{float(xi)!r}.npz"))
            self.V.append([d[f"arr_{i}"] for i in range(NB)])
            self.F, self.steps = float(d["F"]), int(d["steps"])
        B0 = self.V[0]
        blk = B0[1].shape[0]
        nc, nh = B0[0].shape[1], B0[12].shape[1]
        self.blk, self.n = blk, 13 * blk
        no = nh - nc                                   # nc = no + ne, nh = 2 no + ne
        ne = nc - no
        K = 12
        sizes = [no, ne] + [no, no, ne, ne, no] * K + [no, ne, no]
        offs = np.concatenate([[0], np.cumsum(sizes)])
        self.cols = [(0, nc)] + [(int(offs[2 + 5 * (i - 1)]), blk) for i in range(1, K)] + [(int(offs[2 + 5 * K]), nh)]
        self.tgt = list(range(K)) + [K - 1]
        self.node0 = int(offs[2])
        assert offs[-1] == self.n, (offs[-1], self.n)

    def coef(self, lam):
        d = lam - self.x
        if np.any(d == 0):
            j = int(np.argmin(np.abs(d)))
            return None, j
        c = self.w / d
        return c / np.sum(c), d

    def blocks(self, lam, deriv=False):
        c, d = self.coef(lam)
        if c is None:
            if deriv:
                raise ValueError("derivative at a node: shift lam")
            return [B.copy() for B in self.V[d]]
        P = [sum(ci * Vi[j] for ci, Vi in zip(c, self.V)) for j in range(NB)]
        if not deriv:
            return P
        # p'(x) = sum_j c_j (p(x) - V_j) / (x - x_j), c normalized
        return [sum(ci * (P[j] - Vi[j]) / di for ci, Vi, di in zip(c, self.V, d)) for j in range(NB)]

    def assemble(self, Bl, with_eye=True):
        dt = np.result_type(*Bl)
        M = np.zeros((self.n, self.n), dt)
        for b, Bb in enumerate(Bl):
            c0, nf = self.cols[b]
            r0 = b * self.blk
            M[r0:r0 + self.blk, c0:c0 + nf] = Bb
            if with_eye:
                t0 = self.node0 + self.blk * self.tgt[b]
                M[r0:r0 + self.blk, t0:t0 + self.blk] -= np.eye(self.blk)
        return M

    def T(self, lam):
        lam = complex(lam) if np.iscomplex(lam) else float(np.real(lam))
        return self.assemble(self.blocks(lam))

    def dT(self, lam):
        return self.assemble(self.blocks(complex(lam), True), with_eye=False)


class Node11Family:
    """the matching at node 11 as an analytic family, from a BlockFamily: T(lam) = [-G(lam) T_r^-1, H(lam) R_r^-1],
    G = Phi_11 ... Phi_1 C0 by the sweep (G = Q R_11 ... R_0, unnormalized QR at every block, so complex lam is
    allowed and G = Q T exactly), H = Q_H R_H; T_r and R_r the triangular factors at the real reference lam_r. At
    lam_r, T = [-Q_G, Q_H], ell_orth's orthonormal matching A; det T = det M times a constant, so T has M's
    eigenvalues. T' by the four-point difference with step h."""

    def __init__(self, BF, lam_r, h=1e-5):
        self.BF, self.lam_r, self.h = BF, float(lam_r), float(h)
        self.n = BF.blk
        Q, Tt, QH, RH = self._parts(self.lam_r)
        self.Tri = Tt
        self.RHi = RH

    def _parts(self, lam):
        B = self.BF.blocks(lam)
        Q, R = np.linalg.qr(B[0])
        Tt = R
        for i in range(1, NB - 1):
            Q, R = np.linalg.qr(B[i] @ Q)
            Tt = R @ Tt
        QH, RH = np.linalg.qr(B[NB - 1])
        return Q, Tt, QH, RH

    def T(self, lam):
        Q, Tt, QH, RH = self._parts(lam)
        a = sl.solve_triangular(self.Tri.T, Tt.T, lower=True).T          # Tt Tri^-1
        b = sl.solve_triangular(self.RHi.T, RH.T, lower=True).T
        return np.hstack([-Q @ a, QH @ b])

    def dT(self, lam):
        h = self.h * max(1.0, abs(lam))
        f = self.T
        return (-f(lam + 2 * h) + 8 * f(lam + h) - 8 * f(lam - h) + f(lam - 2 * h)) / (12 * h)


def blockscmd(argv):
    args = [a for a in argv if not a.startswith("--")]
    o = dict(a[2:].split("=", 1) for a in argv if a.startswith("--") and "=" in a)
    cache, tag, a, b, m = args[0], args[1], float(args[2]), float(args[3]), int(args[4])
    Fm = BlockFamily(cache, tag, a, b, m, b12=o.get("b12", "rust"))
    print(f"{tag}: n {Fm.n}, blk {Fm.blk}, {m} nodes on [{a}, {b}], |F| {Fm.F:.4e}, steps {Fm.steps}")
    if "check" in o:
        X = float(o["check"])
        d = np.load(os.path.join(cache, f"{tag}_{o.get('b12', 'rust')}_lam{X!r}.npz"))
        Bi = Fm.blocks(X)
        err = [float(np.max(np.abs(Bi[j] - d[f"arr_{j}"])) / np.max(np.abs(d[f"arr_{j}"]))) for j in range(NB)]
        print(f"interpolant at {X!r} against the direct blocks: max per-block relative {max(err):.2e}")
        sign, ld = np.linalg.slogdet(Fm.T(X))
        import ell_orth as eo
        s2, l2 = eo.det_M([d[f"arr_{j}"] for j in range(NB)])
        print(f"slogdet of the assembled M at {X!r}: {sign:+.0f} {ld:.6f}; ell_orth.det_M by the sweep {s2:+.0f} {l2:.6f}")
    return 0


def disccmd(argv):
    args = [a for a in argv if not a.startswith("--")]
    o = dict(a[2:].split("=", 1) for a in argv if a.startswith("--") and "=" in a)
    cache, tag, a, b, m, c, r, outf = args[0], args[1], float(args[2]), float(args[3]), int(args[4]), \
        float(args[5]), float(args[6]), args[7]
    N, p = int(o.get("N", 32)), int(o.get("p", 12))
    t0 = time.time()
    Fm = BlockFamily(cache, tag, a, b, m, b12=o.get("b12", "rust"))
    # interpolation check at the disc's top point: against the interpolant on the m - 2 inner nodes
    z = complex(c, r)
    B1 = Fm.blocks(z)
    sub = BlockFamily(cache, tag, a, b, m, b12=o.get("b12", "rust"), nodes_sel=np.arange(1, m - 1))
    B2 = sub.blocks(z)
    ierr = max(float(np.max(np.abs(x - y)) / np.max(np.abs(x))) for x, y in zip(B1, B2))
    print(f"{tag}: n {Fm.n}; interpolant at {z} against {m - 2} inner nodes: {ierr:.2e} (bar 1e-12)", flush=True)
    rec = dict(tag=tag, cache=cache, nodes=[a, b, m], disc=[c, r], N=N, p=p, interp_check=ierr, F=Fm.F,
               steps=Fm.steps)
    if ierr > 1e-12:
        rec.update(status="refused")
        open(outf, "a").write(json.dumps(rec) + "\n")
        return 3
    op = o.get("op", "node11")
    Fo = Node11Family(Fm, c) if op == "node11" else Fm
    rec.update(op=op, n=Fo.n)
    tau, dsig = float(o.get("tau", 1e-4)), float(o.get("dsig", 0.05))
    W, li = lift_select(Fo.T, c, r, tau=tau, dsig=dsig, mode=o.get("lift", "lamind"))
    print(f"lift: {li['mode']}, {li.get('n_lift', 0)} of {li['n_cand']} candidates below {tau:g} sigma_max "
          f"({time.time() - t0:.0f} s)", flush=True)
    Tl = lifted(Fo.T, W)
    res = beyn(lu_solver(Tl), Fo.n, c, r, N, p)
    print(f"Beyn: A_0 rank {res['rank']} of p {p}; sv {', '.join(f'{v:.2e}' for v in res['sv'])} ({time.time() - t0:.0f} s)",
          flush=True)
    recs = polish_all(Tl, Fo.dT, res, c, r, rii_max=int(o.get("rii_max", 15)))
    for q in recs:
        print(f"  {complex(*q['beyn']):.10f} -> {complex(*q['lam']):.12f} ({q['how']}, {q['its']} its, converged "
              f"{q['converged']}, resid {q['resid']:.1e}, half_diff {q['half_diff']:.1e}, inside {q['inside']})", flush=True)
    rec.update(lift=li, beyn_sv=[float(v) for v in res["sv"]], rank=res["rank"], eigs=recs,
               inside=[[g.real, g.imag] for g in inside_set(recs)], sec=round(time.time() - t0),
               status="lifted (conditional on the reduced operator)" if W is not None else "unlifted")
    open(outf, "a").write(json.dumps(rec) + "\n")
    return 0


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd in ("planted", "planted_ill", "planted_hyb"):
        sys.exit(0 if {"planted": planted, "planted_ill": planted_ill, "planted_hyb": planted_hyb}[cmd]() else 1)
    sys.exit({"blocks": blockscmd, "disc": disccmd}[cmd](sys.argv[2:]))
