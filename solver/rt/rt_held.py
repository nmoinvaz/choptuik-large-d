"""The held-coordinate re-solve of the RT system (issue #1023, notes/RT_FORMULATION.md section 14.1): Newton from a
state z_s with the coordinate <q, z> held at its start value, to tell a root set (the held system is solvable, the
residual reaches the solver's floor) from an isolated root (it is not, and the residual stays at the obstruction).

    python3 solver/rt/rt_held.py START.npz --q Q.npz --q_k K|K1,K2,..|all [--ref C.npz] --out OUT.jsonl --tag TAG
        [--save S.npz]
        [--prec 192] [--it_max 8] [--max_products 250] [--time_cap 2700] [--compare STATE.npz] [--unfold_seed 1023]
    python3 solver/rt/rt_held.py START.npz --out OUT.jsonl --tag TAG [...]      (no hold: plain Newton, a control)
    python3 solver/rt/rt_held.py --planted set|iso|iso_mix|iso2|set4|iso4|iso4_2 [--mutate=wrongdir|delta0]
        [--out OUT.jsonl]
    python3 solver/rt/rt_held.py --selftest_same

Holding a coordinate removes one unknown, so the held system is bordered with one unknown lam:

    G(z, lam) = (F(z) + lam r, <q, z - z_s>),

r a fixed rough vector (default_rng(1023) normal entries, max|r| = 1). G is exactly quadratic, so its products are
rt_mpsolve.jv_central's exact central differences. On a root set G has solutions with lam = 0; at an isolated root its
solution has F(z) = -lam r. The reading is Phi = max|F(z)| = |lam| at the returned iterate, from the arb iterate in
memory (a state rounded to double-double reads about 1e-31 at D 40.02). F is rt_mp.RTmp.residual_m at --prec bits.
Each Newton step is rt_mpsolve.fgmres to 1e-30 relative with at most --max_products products, preconditioned by
rt_mpsolve.LUdd of the f64 bordered Jacobian [[J64, r], [q^T, 0]] at z_s, built once; its J64 block is
rt_model.RT.jacobian's central differences of RT.residual, bit for bit. The step and its line search are
rt_mpsolve.newton_mp's (full steps below max|dz| --full_below, else halved up to six times while max|G| does not fall),
and the iterate of lowest max|G| is returned. The loop stops by the floor rule of AGENTS.md (a step that cuts max|G| by
less than 10 with max|dz| at most 1e-12), after --it_max steps, or once --time_cap seconds have passed (checked before
each step). Without --q it is plain Newton on F with LUdd(J64), the control. The existing solvers are not changed.

Several rows (--q_k a list, or all) hold each: G(z, lam) = (F(z) + sum_i lam_i r_i, q (z - z_s)), with r_i the rows of
default_rng(1023)'s k x L normal draws, each scaled to max|r_i| = 1 (r_1 is the single hold's r; --unfold_seed draws
them from another seed). Holding all four
coordinates of a four-dimensional root set's tangent space fixes a point of the set, and leaves the bordered system
without near-null directions.

--planted CASE runs the same loop, fgmres, LUdd and products on manufactured problems F(z) = U f(V^T (z - z0)), L = 400
at 192 bits, U and V products of eight Householder reflections (rt_mpsolve.householders), f quadratic, the start moved
by 1e-17 of max|z| with rt_perturb.move. The cases, their bars and controls are those of section 14.1, written before
the runs:
  set      roots on the curved four-dimensional set a = K(t, t), b = 0 of w = (t, a, b), f = (C(b, b), S_a (a - K(t,
           t)), S_b b); q is the set's unit tangent along a random t-direction at a point c of the set (rounded to
           double-double), rounded to f64, plus a planted error of 1e-12 along a b-direction. Pass: Phi <= 1e-40,
           max|G| <= 1e-40, the hold held. --mutate=wrongdir holds the b-direction itself (no tangent part) and must
           fail.
  iso      an isolated root at z0 with gains 1e-20, 1e-21, 1e-22, 1e-23 (w = (t, s); f_1 = s_1 t_1 + beta t_1^2 with
           beta = 0 depends on t_1 alone); q = V e_1 in f64. Phi_pred = |s_1 tau + beta tau^2| max|r| / |(U^T r)_1|,
           tau = (V^T (z_s - z0))_1. Pass: |Phi / Phi_pred - 1| <= 1e-3, max|G| <= 1e-6 Phi, the hold held.
           --mutate=delta0 starts at c with the hold at c, keeps the delta = 1e-17 Phi_pred, and must fail.
  iso_mix  iso with q = V (e_1 + 1e-12 e_s) normalized, e_s the strongest direction: the start's max|F| is about
           1e-12 delta, eight orders above Phi_pred, which must still be met.
  iso2     iso with s_1 = 1e-40 and beta = 1, so Phi_pred is second order (beta tau^2), at delta = 1e-17 and 1e-16:
           both within 1e-3 of Phi_pred and their ratio in [99, 101].
  set4, iso4, iso4_2  the same with four holds: set4 holds an orthonormal basis of the tangent space at c (each row
           with a 1e-12 error along its own b-direction) from c + delta times its first row; iso4 holds V e_1 .. V e_4
           from c + delta V e_1, so t stays at the start's t_s and Phi_pred = max|sum_i lam_i r_i| with
           lam = -rho^-1 f_t(t_s, 0), rho_ji = (U^T r_i)_j; iso4_2 is iso4 with iso2's s_1 and beta at both deltas.
           set4 --mutate=wrongdir holds a b-direction in place of the fourth tangent row and moves the start along
           it; iso4 --mutate=delta0 as iso's. Bars as for set, iso and iso2.
The hold held: |<q, z - z_s>| (each row) <= 1e-6 of the offset |<q, z_s - c>| (its 2-norm over the rows) at the end.
Exit 0 on pass, 1 on fail.

--selftest_same checks that the loop is the existing solver's step: on rt_mpsolve's planted kappa = 1e20 system (L 300)
it gives newton_mp's iterates bit for bit for two steps without a hold, and the bordered Jacobian's J block equals
RT.jacobian bit for bit on a small RT grid. Its control --mutate=halfstep takes every step at half length and must fail.

Methods: the extra row is that of the bordered system of pseudo-arclength continuation (H. B. Keller, in Applications
of Bifurcation Theory, ed. P. H. Rabinowitz, Academic Press 1977, 359-384), with an unfolding unknown in place of the
continuation parameter; the inner solves and preconditioner are rt_mpsolve's (its docstring has the references).
"""
import os
for _v in ("VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "2")
import sys
import json
import time
import hashlib
import argparse
import numpy as np
import flint

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rt_mpsolve as mps          # noqa: E402
from rt_perturb import move       # noqa: E402

arb = flint.arb
UNFOLD_SEED = 1023


def unfold_vector(L, seed=UNFOLD_SEED, k=None):
    """r (k None) or k rows r_i: default_rng(seed)'s normal draws, each scaled to max|r_i| = 1; row 0 is r"""
    if k is None:
        r = np.random.default_rng(seed).normal(size=L)
        return r / np.abs(r).max()
    R = np.random.default_rng(seed).normal(size=(k, L))
    return R / np.abs(R).max(axis=1)[:, None]


class Held:
    """G(y) for y = (z, lam): (F(z) + lam r, <q, z - z_s>); without q, G = F. With q of k rows (a 2-d array), lam has
    k entries and G = (F(z) + sum_i lam_i r_i, q (z - z_s))."""

    def __init__(self, F, L, q=None, z_s=None, r=None):
        self.F, self.L = F, L
        self.k = 0 if q is None else (1 if np.ndim(q) == 1 else len(q))
        self.multi = q is not None and np.ndim(q) == 2
        self.q = None if q is None else [mps.obj(v) for v in np.atleast_2d(q)]
        self.z_s = z_s
        self.r = None if r is None else [mps.obj(v) for v in np.atleast_2d(r)]

    def __call__(self, y):
        if self.q is None:
            return self.F(y)
        z, lam = y[:self.L], y[self.L:]
        top = self.F(z)
        for li, ri in zip(lam, self.r):
            top = top + li * ri
        return np.concatenate([top, np.array([(qi * (z - self.z_s)).sum().mid() for qi in self.q], dtype=object)])

    def start(self, z):
        return z if self.q is None else np.concatenate([z, np.array([arb(0)] * self.k, dtype=object)])

    def z(self, y):
        return y if self.q is None else y[:self.L]

    def parts(self, y, Gy):
        """(Phi = max|F(z)|, lam, <q, z - z_s>) from G(y); lam and the holds are lists with several rows"""
        if self.q is None:
            return mps.amax(Gy), None, None
        Fz = Gy[:self.L]
        for li, ri in zip(y[self.L:], self.r):
            Fz = Fz - li * ri
        lam = [float(v.mid()) for v in y[self.L:]]
        hold = [float(v.mid()) for v in Gy[self.L:]]
        return mps.amax(mps.mids(Fz)), (lam if self.multi else lam[0]), (hold if self.multi else hold[0])


def fv(v, spec):
    """a float, or a list of them in brackets"""
    return "[" + ", ".join(format(x, spec) for x in v) + "]" if isinstance(v, list) else format(v, spec)


def amax_list(v):
    return max(abs(x) for x in v) if isinstance(v, list) else abs(v)


def jacobian64(res64, z64, L, r=None, q=None, batch=256):
    """the f64 Jacobian of F at z64, RT.jacobian's central differences (the same batches, so the same bits), bordered
    with the columns r and the rows q when q is given"""
    n = L + (0 if q is None else (1 if np.ndim(q) == 1 else len(q)))
    M = np.zeros((n, n))
    for s in range(0, L, batch):
        idx = np.arange(s, min(L, s + batch))
        E = np.zeros((len(idx), L))
        E[np.arange(len(idx)), idx] = 1.0
        M[:L, idx] = ((res64(z64[None, :] + E) - res64(z64[None, :] - E)) / 2).T
    if q is not None:
        M[:L, L:] = np.atleast_2d(r).T
        M[L:, :L] = np.atleast_2d(q)
    return M


def newton(G, y, P, it_max=8, tol=0.0, inner_tol=1e-30, max_products=250, full_below=1e-4, floor_cut=10.0,
           floor_dz=1e-12, time_cap=None, parts=None, log=print, halfstep=False):
    """Newton on G from y with the preconditioner P: rt_mpsolve.newton_mp's step and line search, the floor rule of
    AGENTS.md, a step cap and a time cap. Returns (the iterate of lowest max|G|, info)."""
    t0 = time.time()
    Gy = G(y)
    r = mps.amax(Gy)
    info = dict(res=[r], phi=[], lam=[], hold=[], products=[], inner_res=[], step=[], dz=[], secs=[], stop="it_max")

    def note(yy, GG):
        if parts is not None:
            ph, la, ho = parts(yy, GG)
            info["phi"].append(ph)
            info["lam"].append(la)
            info["hold"].append(ho)

    note(y, Gy)
    log(f"    step 0: max|G| {r:.3e}" + (f", Phi {info['phi'][-1]:.3e}" if info["phi"] else ""), flush=True)
    best = (r, 0, y)
    for it in range(it_max):
        if r <= tol:
            info["stop"] = "tol"
            break
        if time_cap is not None and time.time() - t0 > time_cap:
            info["stop"] = "time cap"
            break
        ts = time.time()
        dz, gi = mps.fgmres(lambda u: mps.jv_central(G, y, u), P, mps.mids(-Gy), tol=inner_tol,
                            max_products=max_products)
        lam = arb(1) / 2 if halfstep else arb(1)
        small = full_below is not None and mps.amax(dz) < full_below
        for _ in range(7):
            yn = mps.mids(y + lam * dz)
            Gn = G(yn)
            rn = mps.amax(Gn)
            if rn < r or small:
                break
            lam = lam / 2
        y, Gy = yn, Gn
        step = float(lam.mid())
        info["products"].append(gi["products"])
        info["inner_res"].append(gi["res"][-1] if gi["res"] else None)
        info["step"].append(step)
        info["dz"].append(mps.amax(dz) * step)
        info["secs"].append(round(time.time() - ts, 2))
        note(y, Gy)
        prev, r = r, rn
        info["res"].append(r)
        ir = info["inner_res"][-1]
        held_part = (f", Phi {info['phi'][-1]:.3e}, lam {fv(info['lam'][-1], '+.3e')}, hold "
                     f"{fv(info['hold'][-1], '+.1e')}" if info["lam"] and info["lam"][-1] is not None else
                     (f", Phi {info['phi'][-1]:.3e}" if info["phi"] else ""))
        log(f"    step {it + 1}: max|G| {prev:.3e} -> {r:.3e}" + held_part
            + f", {gi['products']} products to {ir if ir is not None else float('nan'):.1e}, step {step:g}, max|dz| "
            f"{info['dz'][-1]:.1e}, {info['secs'][-1]} s", flush=True)
        if r < best[0]:
            best = (r, it + 1, y)
        if r <= tol:
            info["stop"] = "tol"
            break
        if prev < floor_cut * r and info["dz"][-1] <= floor_dz:
            info["stop"] = "floor"
            break
    info["best"] = best[1]
    info["t_newton"] = round(time.time() - t0, 1)
    return best[2], info


def solve(F, res64, L, z_s, q=None, r=None, it_max=8, max_products=250, full_below=1e-4, time_cap=None, log=print,
          halfstep=False):
    """the held (q given) or plain re-solve from z_s (arb): the bordered f64 Jacobian at z_s and its LUdd, then newton.
    Returns (G, y, info), info with the final Phi, lam, hold and max|G|."""
    if q is not None and r is None:
        r = unfold_vector(L, k=len(q) if np.ndim(q) == 2 else None)
    G = Held(F, L, q, z_s, r)
    t = time.time()
    M = jacobian64(res64, mps.to_f64(z_s), L, r, q)
    t_jac = time.time() - t
    P = mps.LUdd(M, overwrite=True)
    del M
    log(f"  f64 {'bordered ' if q is not None else ''}Jacobian {t_jac:.1f} s, LUdd {P.secs:.1f} s, pivot ratio "
        f"{P.pivot_ratio:.1e}", flush=True)
    y, info = newton(G, G.start(z_s), P, it_max=it_max, max_products=max_products, full_below=full_below,
                     time_cap=time_cap, parts=G.parts, log=log, halfstep=halfstep)
    Gy = G(y)
    info["G_end"] = mps.amax(Gy)
    info["phi_end"], info["lam_end"], info["hold_end"] = G.parts(y, Gy)
    info.update(t_jac=round(t_jac, 1), t_lu=round(P.secs, 1), pivot_ratio=P.pivot_ratio)
    return G, y, info


# ------------------------------------------------------------------------------------------------ planted problems
class Planted:
    """F(z) = U f(V^T (z - z0)) with f quadratic (section 14.1's cases), in arb and batched f64."""

    def __init__(self, case, L=400, m=200, seed=1023, s1=None, beta=0.0):
        rng = np.random.default_rng(seed)
        self.case, self.L, self.m = case, L, m
        self.HU = mps.householders(L, 8, rng)
        self.HV = mps.householders(L, 8, rng)
        self.z0 = rng.normal(size=L)
        self.z0a = mps.obj(self.z0)
        if case == "set":
            nb = L - 4 - m
            self.Sa = np.exp(rng.uniform(np.log(1e-3), 0.0, size=m))
            self.Sb = np.exp(rng.uniform(np.log(1e-3), 0.0, size=nb))
            self.pairs = [(k, l) for k in range(4) for l in range(k, 4)]
            self.Km = 0.5 * rng.normal(size=(m, len(self.pairs)))
            self.cC = 0.1 * rng.normal(size=(4, nb))
            self.pC = [rng.permutation(nb) for _ in range(4)]
        else:
            ns = L - 4
            self.sig = np.array([1e-20, 1e-21, 1e-22, 1e-23])
            if s1 is not None:
                self.sig[0] = s1
            self.beta = beta
            self.Ss = np.exp(rng.uniform(np.log(1e-3), 0.0, size=ns))
            self.cT = 0.1 * rng.normal(size=(3, ns))
            self.pT = [rng.permutation(ns) for _ in range(3)]
            self.cS = 0.1 * rng.normal(size=(2, ns))
            self.pS = [rng.permutation(L) for _ in range(4)]

    def f(self, w):
        """f(w) on the last axis (a 1-d object array or a 2-d f64 batch)"""
        t = w[..., :4]
        if self.case == "set":
            m = self.m
            a, b = w[..., 4:4 + m], w[..., 4 + m:]
            tt = np.stack([t[..., k] * t[..., l] for k, l in self.pairs], axis=-1)
            C = np.stack([(self.cC[i] * b * b[..., self.pC[i]]).sum(axis=-1) for i in range(4)], axis=-1)
            return np.concatenate([C, self.Sa * (a - tt @ self.Km.T), self.Sb * b], axis=-1)
        s = w[..., 4:]
        f1 = self.sig[0] * t[..., 0] + self.beta * t[..., 0] * t[..., 0]
        ft = [self.sig[j] * t[..., j] + (self.cT[j - 1] * s * s[..., self.pT[j - 1]]).sum(axis=-1) for j in (1, 2, 3)]
        p = self.pS
        fs = (self.Ss * s + self.cS[0] * w[..., p[0][4:]] * w[..., p[1][4:]]
              + self.cS[1] * w[..., p[2][4:]] * w[..., p[3][4:]])
        return np.concatenate([np.stack([f1] + ft, axis=-1), fs], axis=-1)

    def Vt(self, v):
        return mps.apply_H(self.HV, v, rev=True)

    def V(self, w):
        return mps.apply_H(self.HV, w)

    def res_arb(self, z):
        return mps.mids(mps.apply_H(self.HU, self.f(mps.mids(self.Vt(z - self.z0a)))))

    def res64(self, Z):
        W = mps.apply_H64(self.HV, (Z - self.z0).T, rev=True).T
        return mps.apply_H64(self.HU, self.f(W).T).T

    def V64(self, w):
        return mps.apply_H64(self.HV, np.asarray(w, dtype=float)[:, None])[:, 0]


def dd_obj(hl):
    return mps.from_dd(*hl)


def planted(case, mutate=None, log=print, out=None):
    flint.ctx.prec = 192
    four, second = case in ("set4", "iso4", "iso4_2"), case in ("iso2", "iso4_2")
    kind = "set" if case.startswith("set") else "iso"
    s1, beta = (1e-40, 1.0) if second else (None, 0.0)
    pb = Planted(kind, s1=s1, beta=beta)
    L, rng = pb.L, np.random.default_rng(10230)

    def unit(j):
        u = np.zeros(L)
        u[j] = 1.0
        return u

    if kind == "set":
        t_c = 0.3 * rng.normal(size=4)
        w_c = mps.obj(np.r_[t_c, np.zeros(L - 4)])
        tta = np.array([w_c[k] * w_c[l] for k, l in pb.pairs], dtype=object)
        w_c[4:4 + pb.m] = mps.mids(tta @ pb.Km.T)              # a = K(t, t) in arb: a point of the set
        c = mps.to_dd(mps.mids(pb.z0a + pb.V(w_c)))
        e = rng.normal(size=4)
        e /= np.linalg.norm(e)
        Kp = np.array([sum(pb.Km[i, j] * (e[k] * t_c[l] + t_c[k] * e[l]) for j, (k, l) in enumerate(pb.pairs))
                       for i in range(pb.m)])
        nb = L - 4 - pb.m
        jb = 4 + pb.m + int(np.argmax(pb.Sb))                 # the strongest b-direction
        eb = np.zeros(L)
        eb[jb] = 1.0
        if four:
            # an orthonormal basis of the tangent space at c (f64), each row with a 1e-12 error along a b-direction
            cols = []
            for j in range(4):
                ej = np.eye(4)[j]
                Kj = np.array([sum(pb.Km[i, jj] * (ej[k] * t_c[l] + t_c[k] * ej[l]) for jj, (k, l) in
                                   enumerate(pb.pairs)) for i in range(pb.m)])
                cols.append(pb.V64(np.r_[ej, Kj, np.zeros(nb)]))
            T = np.linalg.qr(np.array(cols).T)[0].T
            jbs = 4 + pb.m + np.argsort(pb.Sb)[::-1][:4]          # the four strongest b-directions
            q = np.array([T[i] + 1e-12 * pb.V64(unit(jbs[i])) for i in range(4)])
            if mutate == "wrongdir":
                q[3] = pb.V64(unit(jbs[0]))
            q = q / np.linalg.norm(q, axis=1)[:, None]
        elif mutate == "wrongdir":
            q = pb.V64(eb)
        else:
            tq = pb.V64(np.r_[e, Kp, np.zeros(nb)])
            tq /= np.linalg.norm(tq)
            q = tq + 1e-12 * pb.V64(eb)
        if not four:
            q = q / np.linalg.norm(q)
        deltas = [1e-17]
    else:
        # c: the root moved by 1e-30 in random directions and kept in double-double, a near-root like the RT's c
        c = mps.to_dd(mps.mids(pb.z0a + mps.obj(1e-30 * rng.normal(size=L))))
        e1 = np.zeros(L)
        e1[0] = 1.0
        q = pb.V64(e1)
        if four:
            q = np.array([pb.V64(unit(j)) for j in range(4)])
            q = q / np.linalg.norm(q, axis=1)[:, None]
        if case == "iso_mix":
            es = np.zeros(L)
            es[4 + int(np.argmax(pb.Ss))] = 1.0
            q = pb.V64(e1 + 1e-12 * es)
        if not four:
            q = q / np.linalg.norm(q)
        deltas = [1e-17, 1e-16] if second else [1e-17]
    # the move: along the first held row; set4's wrongdir moves along its wrong (b-direction) row, as set's does
    qmove = (q[3] if mutate == "wrongdir" and kind == "set" else q[0]) if four else q
    r = unfold_vector(L, k=4 if four else None)
    ca = dd_obj(c)
    ok_all, phis = True, []
    for delta in deltas:
        zs = move(c[0], c[1], delta, 0, direction=qmove)
        za = dd_obj(zs)
        start = ca if mutate == "delta0" else za
        F0 = mps.amax(pb.res_arb(start))
        offsets = [float((mps.obj(v) * (za - ca)).sum().mid()) for v in np.atleast_2d(q)]
        offset = float(np.linalg.norm(offsets)) if four else offsets[0]
        log(f"planted {case}{' --mutate=' + mutate if mutate else ''}, delta {delta:g}: max|z| "
            f"{np.abs(c[0]).max():.3f}, start max|F| {F0:.3e}, held offset <q, z_s - c> {offset:.3e}", flush=True)
        G, y, info = solve(pb.res_arb, pb.res64, L, start, q=q, r=r, log=log)
        phi, Gend, hold = info["phi_end"], info["G_end"], info["hold_end"]
        held = amax_list(hold) <= 1e-6 * abs(offset)
        rec = dict(test="planted", case=case, mutate=mutate, delta=delta, L=L, start_res=F0, offset=offset, phi=phi,
                   lam=info["lam_end"], G=Gend, hold=hold, res=info["res"], phis=info["phi"], stop=info["stop"],
                   products=info["products"])
        if kind == "set":
            ok = phi <= 1e-40 and Gend <= 1e-40 and held
            log(f"  Phi {phi:.3e} (<= 1e-40), max|G| {Gend:.3e} (<= 1e-40), hold {fv(hold, '+.1e')} (|.| <= 1e-6 x "
                f"offset: {held}): {'PASS' if ok else 'FAIL'}", flush=True)
        else:
            # the prediction: row 1 of f depends on t_1 alone, which the hold fixes; delta0 keeps delta's prediction
            tau = pb.Vt(za - pb.z0a)[0]
            if four:
                # t is held at the start's t_s: f_t(t_s, s = 0) + rho lam = 0, rho_ji = (U^T r_i)_j, F = -sum lam_i r_i
                ts = pb.Vt(za - pb.z0a)[:4]
                ft = ([arb(pb.sig[0]) * ts[0] + arb(pb.beta) * ts[0] * ts[0]]
                      + [arb(pb.sig[j]) * ts[j] for j in (1, 2, 3)])
                rho = [mps.apply_H(pb.HU, mps.obj(ri), rev=True)[:4] for ri in r]
                A = flint.arb_mat(4, 4, [rho[i][j] for j in range(4) for i in range(4)])
                lam_p = A.solve(flint.arb_mat(4, 1, [-v for v in ft]))
                Fp = sum((lam_p[i, 0] * mps.obj(r[i]) for i in range(4)), mps.obj(np.zeros(L)))
                pred = mps.amax(mps.mids(Fp))
            else:
                rho1 = mps.apply_H(pb.HU, mps.obj(r), rev=True)[0]
                pred = float(abs(arb(pb.sig[0]) * tau + arb(pb.beta) * tau * tau).mid()) / abs(float(rho1.mid()))
            ratio = phi / pred
            ok = abs(ratio - 1) <= 1e-3 and Gend <= 1e-6 * phi and held
            log(f"  Phi {phi:.6e}, Phi_pred {pred:.6e} (sigma_1 tau {abs(pb.sig[0] * float(tau.mid())):.2e}, beta "
                f"tau^2 {float((arb(pb.beta) * tau * tau).mid()):.2e}), ratio {ratio:.9f} (|ratio - 1| <= 1e-3), "
                f"max|G| {Gend:.2e} (<= 1e-6 Phi), hold {fv(hold, '+.1e')} (held: {held}); start max|F| / Phi "
                f"{(F0 / phi if phi else float('inf')):.2e}: {'PASS' if ok else 'FAIL'}", flush=True)
            rec.update(pred=pred, ratio=ratio, tau=float(tau.mid()))
        phis.append(phi)
        rec["ok"] = bool(ok)
        if out:
            with open(out, "a") as fh:
                fh.write(json.dumps(rec) + "\n")
        ok_all = ok_all and ok
    if second and len(phis) == 2:
        sc = phis[1] / phis[0]
        oks = 99 <= sc <= 101
        log(f"  scaling Phi(1e-16) / Phi(1e-17) = {sc:.4f} (in [99, 101]): {'PASS' if oks else 'FAIL'}")
        ok_all = ok_all and oks
    log(f"planted {case}{' --mutate=' + mutate if mutate else ''}: {'PASS' if ok_all else 'FAIL'}")
    return ok_all


def selftest_same(mutate=None, log=print):
    """the loop without a hold is newton_mp's step, bit for bit; jacobian64's J block is RT.jacobian's"""
    from rt_model import RT
    flint.ctx.prec = 192
    rng = np.random.default_rng(105)
    L = 300
    s = np.exp(rng.uniform(np.log(1e-4), 0.0, size=L))
    s[rng.choice(L, size=12, replace=False)] = np.logspace(-9, -20, 12)
    s[np.argmax(s)] = 1.0
    so = mps.obj(s)
    HU, HV = mps.householders(L, 8, rng), mps.householders(L, 8, rng)
    A = lambda v: mps.apply_H(HU, so * mps.apply_H(HV, v, rev=True))
    A64 = mps.apply_H64(HU, s[:, None] * mps.apply_H64(HV, np.eye(L), rev=True))
    b = A(mps.obj(rng.normal(size=L)))
    res = lambda x: A(x) - b
    x0 = mps.obj(np.zeros(L))
    xa, ok_a, ia = mps.newton_mp(None, x0, mps.LUdd(A64), tol=1e-300, it_max=2, residual=res)
    G = Held(res, L)
    xb, ib = newton(G, x0, mps.LUdd(A64), it_max=2, max_products=80, full_below=None, floor_dz=-1.0,
                    log=lambda *a, **k: None, halfstep=mutate == "halfstep")
    same = all(u.mid() == v.mid() for u, v in zip(xa, xb)) and ia["res"] == ib["res"]
    log(f"selftest_same: newton_mp max|F| {' '.join(f'{v:.3e}' for v in ia['res'])}, this loop "
        f"{' '.join(f'{v:.3e}' for v in ib['res'])}; iterates equal bit for bit: {same}")
    rt = RT(40.020065, 8, 11)
    z = 0.1 * np.random.default_rng(3).normal(size=rt.L)
    Jsame = bool(np.array_equal(jacobian64(rt.residual, z, rt.L), rt.jacobian(z)))
    log(f"selftest_same: jacobian64 equals RT.jacobian bit for bit on 8 x 11 (L {rt.L}): {Jsame}")
    ok = same and Jsame
    log(f"selftest_same{' --mutate=' + mutate if mutate else ''}: {'PASS' if ok else 'FAIL'}")
    return ok


# ------------------------------------------------------------------------------------------------ the RT run
def sha(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def rss_peak_gb():
    import resource
    m = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return round(m / (2 ** 30 if sys.platform == "darwin" else 2 ** 20), 2)


def run_rt(a):
    from rt_model import RT
    from rt_mp import RTmp
    flint.ctx.prec = a.prec
    d = np.load(a.start)
    D, Nt, N = float(d["D"]), int(d["Nt"]), int(d["N"])
    K = int(d["horizon"]) if "horizon" in d.files else 0
    rt = RT(D, Nt, N, horizon=K)
    rm = RTmp(D, Nt, N, prec=a.prec, horizon=K)
    L = rt.L
    z_s = mps.from_dd(d["zh"], d["zl"])
    q = None
    if a.q:
        Qf = np.load(a.q)["q"]
        q = Qf if a.q_k == "all" else (Qf[[int(v) for v in a.q_k.split(",")]] if "," in a.q_k else Qf[int(a.q_k)])
    hold = 'none' if q is None else f'{a.q} row {a.q_k} (sha256 {sha(a.q)[:16]})'
    print(f"== {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())} UTC {a.tag}: start {a.start} (D {D}, {Nt}x{N}, "
          f"K {K}, sha256 {sha(a.start)[:16]}), hold {hold},"
          f" prec {a.prec}, it_max {a.it_max}, max_products {a.max_products}, time cap {a.time_cap} s", flush=True)
    print(f"  start max|F| {mps.amax(rm.residual_m(z_s)):.3e}, max|z| {float(np.abs(d['zh']).max()):.6e}", flush=True)
    offset = None
    if q is not None and a.ref:
        c = np.load(a.ref)
        cz = mps.from_dd(c["zh"], c["zl"])
        offs = [float((mps.obj(v) * (z_s - cz)).sum().mid()) for v in np.atleast_2d(q)]
        offset = float(np.linalg.norm(offs)) if np.ndim(q) == 2 else offs[0]
        print(f"  held offset <q, z_s - c> {fv(offs if np.ndim(q) == 2 else offset, '.6e')}"
              + (f", 2-norm {offset:.6e}" if np.ndim(q) == 2 else "") + f" (c = {a.ref})", flush=True)
    r = None if q is None else unfold_vector(L, seed=a.unfold_seed, k=len(q) if np.ndim(q) == 2 else None)
    G, y, info = solve(rm.residual_m, rt.residual, L, z_s, q=q, r=r, it_max=a.it_max, max_products=a.max_products,
                       full_below=a.full_below, time_cap=a.time_cap)
    z = G.z(y)
    rec = dict(tag=a.tag, start=a.start, start_sha256=sha(a.start), q=a.q, q_k=a.q_k if q is not None else None,
               n_holds=0 if q is None else (len(q) if np.ndim(q) == 2 else 1),
               q_sha256=sha(a.q) if a.q else None, ref=a.ref, offset=offset, D=D, grid=[Nt, N], K=K, L=L, prec=a.prec,
               phi=info["phi_end"], lam=info["lam_end"], G=info["G_end"], hold=info["hold_end"],
               res=info["res"], phis=info["phi"], lams=info["lam"], holds=info["hold"], products=info["products"],
               inner_res=info["inner_res"], step=info["step"], dz=info["dz"], secs=info["secs"], stop=info["stop"],
               best=info["best"], t_jac=info["t_jac"], t_lu=info["t_lu"], t_newton=info["t_newton"],
               pivot_ratio=info["pivot_ratio"], rss_peak_gb=rss_peak_gb(), unfold_seed=a.unfold_seed,
               versions=dict(python=sys.version.split()[0], numpy=np.__version__, flint=flint.__version__))
    line = (f"  {a.tag}: {len(info['res']) - 1} steps (stop: {info['stop']}, returned step {info['best']}), max|G| "
            f"{info['res'][0]:.3e} -> {info['G_end']:.3e}, Phi = max|F(z)| {info['phi_end']:.3e}")
    if q is not None:
        line += f", lam {fv(info['lam_end'], '+.3e')}, hold {fv(info['hold_end'], '+.1e')}"
        if offset:
            rec["hold_rel"] = amax_list(info["hold_end"]) / abs(offset)
            line += f" ({rec['hold_rel']:.1e} of the offset)"
    if a.compare:
        cmp_ = np.load(a.compare)
        dh, dl = mps.to_dd(mps.mids(z - mps.from_dd(cmp_["zh"], cmp_["zl"])))
        rec["dist_compare"] = float(np.abs(dh + dl).max())
        line += f"; max|z - {os.path.basename(a.compare)}| {rec['dist_compare']:.3e}"
    print(line + f"; Newton {info['t_newton']} s, peak memory {rec['rss_peak_gb']} GB", flush=True)
    if a.save:
        zh, zl = mps.to_dd(z)
        np.savez(a.save, z=zh, zh=zh, zl=zl, D=D, Nt=Nt, N=N, horizon=K,
                 lam=np.atleast_1d(info["lam_end"] if info["lam_end"] is not None else 0.0))
        rec["save"] = a.save
    if a.out:
        with open(a.out, "a") as fh:
            fh.write(json.dumps(rec) + "\n")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("start", nargs="?")
    ap.add_argument("--q", default=None, help="Q.npz (rt_angles.py --complement's q rows): hold <q_k, z>")
    ap.add_argument("--q_k", default="0", help="a row of Q.npz's q, a comma list of rows, or all: hold each")
    ap.add_argument("--ref", default=None, help="C.npz: report the held offset <q, z_s - c>")
    ap.add_argument("--prec", type=int, default=192)
    ap.add_argument("--it_max", type=int, default=8)
    ap.add_argument("--max_products", type=int, default=250)
    ap.add_argument("--full_below", type=float, default=1e-4)
    ap.add_argument("--time_cap", type=float, default=2700.0, help="seconds; checked before each Newton step")
    ap.add_argument("--unfold_seed", type=int, default=UNFOLD_SEED, help="the seed of the unfolding rows r_i")
    ap.add_argument("--out", default=None, help="JSONL record (appended)")
    ap.add_argument("--tag", default="held")
    ap.add_argument("--save", default=None, help="the returned iterate, double-double, with lam")
    ap.add_argument("--compare", default=None, help="a stored state: print max|z - it|")
    ap.add_argument("--planted", default=None, choices=["set", "iso", "iso_mix", "iso2", "set4", "iso4", "iso4_2"])
    ap.add_argument("--selftest_same", action="store_true")
    ap.add_argument("--mutate", default=None, choices=["wrongdir", "delta0", "halfstep"])
    a = ap.parse_args()
    if a.selftest_same:
        return 0 if selftest_same(a.mutate) else 1
    if a.planted:
        return 0 if planted(a.planted, a.mutate, out=a.out) else 1
    if not a.start:
        ap.error("give START.npz, --planted or --selftest_same")
    if a.out or a.save:
        sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
        from raw_out import require_raw
        require_raw(a.out, a.save)
    return run_rt(a)


if __name__ == "__main__":
    sys.exit(main())
