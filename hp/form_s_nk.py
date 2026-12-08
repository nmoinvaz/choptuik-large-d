#!/usr/bin/env python3
"""Newton-Krylov steps for form S's held solves (#1117, notes/FORM_S_NK.md): the Newton step J d = -F solved by GCR,
GMRES in its GCR form (Saad and Schultz, SIAM J. Sci. Stat. Comput. 7 (1986) 856, doi:10.1137/0907058; Eisenstat,
Elman and Schultz, SIAM J. Numer. Anal. 20 (1983) 345, doi:10.1137/0720023), right-preconditioned by the quad-double
LU of a Jacobian formed once and reused, with J u from a forward difference of octo-double residuals (an inexact
Newton method, Dembo, Eisenstat and Steihaug, SIAM J. Numer. Anal. 19 (1982) 400, doi:10.1137/0719025; matrix-free,
Knoll and Keyes, J. Comput. Phys. 193 (2004) 357, doi:10.1016/j.jcp.2003.08.010).

    python3 form_s_nk.py jvpcheck STATE.npz OUTDIR [--harm 5] [--kmax 13] [--threads 2] [--hexp 170,200,230]
        [--central 0] [--mutate none|delta|scale] [--bar 1e-45] [--jac_from DUMP.npz]
    python3 form_s_nk.py probe STATE.npz OUTDIR [--harm 5] [--kmax 13] [--threads 2] [--pc_from STATE2.npz]
        [--pc_parts 4] [--hexp 200]

jvpcheck: at STATE (form_s.py release_ls's systems for harmonic --harm: the inner one, kfreeze harm - 2 with harm..kmax
held), the difference jvp of columns e_j against the quad-double Jacobian's columns j, for one column of each group
(p1, c0, the first and last node's p, m, c, m_h, Delta), max |jvp - J e_j| / max |J e_j| per column, at each --hexp
(h = 2^-hexp); exit 1 when the best h's worst column is above --bar. --mutate delta drops u's Delta entry from the
difference (the Delta column then reads 0) and must fail; scale multiplies J u by 1 + 1e-3.
probe: the costs (an octo-, quad- and double-double residual, the double- and quad-double Jacobians, QDLu's factors and
one solve) and the GCR step of the target system (kfreeze harm) against its quad-double LU solve, with the
preconditioner from the inner system at STATE and, with --pc_from, from the inner system at another state.
One JSON record per check in OUTDIR/nk_probe.jsonl or nk_jvpcheck.jsonl.
    python3 form_s_nk.py trueres STATE.npz OUTDIR --items NAME=STEP.npz[@x],NAME=STEP.npz~OTHER.npz,... [--kf 23]
        [--kmax 23] [--hexp 140] [--central 1] [--also f210,c210] [--threads 8]
trueres: the true residual |F + J s| / |F| of steps saved by release_ls --nk_save_at, on the joint release's target system,
by the central difference product at 2^-hexp; `@x` scales the step (a control), `~` gives |J (sA - sB)| / |F|; --also
adds the solves' own operators. Planted truth: form_s_trueres_test.py.
"""
import hashlib
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

ETA_MIN = 1e-26  # the forcing term's floor, clear of the double-double coefficients' floor near 1e-32
HEXP = 210  # h = 2^-210: the difference jvp's columns within 1e-63 of the qd Jacobian's at D 1291, m_h's within 8e-54


def _o8(z):
    from octo_corrector import o8
    return o8(z)


def parts_n(z, n):
    """z's first n parts as contiguous float64 arrays, zeros past its own count"""
    L = len(z[0])
    return tuple(np.ascontiguousarray(np.asarray(z[q], dtype=float)) if q < len(z) else np.zeros(L) for q in range(n))


def pow2_of(x):
    """the power of two 2^e with max |x| in [2^(e-1), 2^e) (1 for x = 0): scaling by it is exact"""
    m = float(np.abs(np.asarray(x)).max())
    return float(2.0 ** np.frexp(m)[1]) if m > 0 else 1.0


def scale_parts(z, a):
    """a z part by part; exact when a is a power of two"""
    return tuple(np.ascontiguousarray(np.asarray(p) * a) for p in z)


def maxabs(F):
    return float(np.abs(np.asarray(F[0]) + np.asarray(F[1])).max())


def dd_div(a, b):
    """a / b for double-double scalars (hi, lo), multidouble's elementwise div"""
    from multidouble import div
    h, l = div(np.array([a[0]]), np.array([a[1]]), np.array([b[0]]), np.array([b[1]]))
    return float(np.asarray(h)[0]), float(np.asarray(l)[0])


def dd_dot2(x, y):
    """x . y in double-double from the leading two parts of each"""
    from multidouble import dd_dot
    r = dd_dot(x[0], x[1], y[0], y[1])
    return float(r[0]), float(r[1])


def q_axpy(c, x, y):
    """y + c x in quad-double, c a double-double scalar (hi, lo): two quad-double axpys"""
    from multidouble import qd_axpy
    y = qd_axpy(float(c[0]), *x, *y)
    if c[1] != 0.0:
        y = qd_axpy(float(c[1]), *x, *y)
    return tuple(np.ascontiguousarray(np.asarray(p)) for p in y)


def o_axpy(c, x, y):
    """y + c x in octo-double, c a double-double scalar (hi, lo), x and y eight parts (fewer are padded with zeros)"""
    from multidouble import od_axpy
    x, y = parts_n(x, 8), parts_n(y, 8)
    y = od_axpy(float(c[0]), *x, *y)
    if c[1] != 0.0:
        y = od_axpy(float(c[1]), *x, *y)
    return _o8(y)


def o_scale(x, a):
    """a x in octo-double, a an f64 scalar"""
    from multidouble import od_axpy
    z = np.zeros(len(x[0]))
    return _o8(od_axpy(float(a), *parts_n(x, 8), *([z] * 8)))


def q_scale(x, a):
    """a x in quad-double, a an f64 scalar"""
    from multidouble import qd_axpy
    z = np.zeros(len(x[0]))
    return tuple(np.ascontiguousarray(np.asarray(p)) for p in qd_axpy(float(a), *x, z, z, z, z))


def q4(z8):
    """an octo-double vector rounded to quad-double (octo_corrector.q4_of_o)"""
    from octo_corrector import q4_of_o
    return q4_of_o(z8)


def blob8(z):
    """sha1 of a state's parts (bytes of the eight float64 arrays), naming the state a preconditioner was formed at"""
    h = hashlib.sha1()
    for p in parts_n(z, 8):
        h.update(np.ascontiguousarray(p).tobytes())
    return h.hexdigest()


def layout_hash(meta):
    """sha1 of the layout a Jacobian belongs to: M, D_str, nodes, kt, kc, ks, segs and the Moebius a"""
    key = dict(M=int(meta["M"]), D=str(meta["D_str"]), nodes=[float(x) for x in meta["nodes"]], kt=meta.get("kt", 36),
               kc=meta["kc"], ks=meta["ks"], segs=meta.get("segs"), hmob=meta.get("hmob", 0.0))
    return hashlib.sha1(json.dumps(key, sort_keys=True).encode()).hexdigest()


FS_MUT_JVP_DELTA = 58  # form_s.rs's jvp_s control: v's Delta entry not seeded (wip/i1117-jvp-s, PR #1118)


class JvpExact:
    """J u at z8 by the kernel's exact form-S product (Solver.jvp_s, multishoot's Shooting::jvp; PR #1118) at `parts`
    parts (4: quad-double duals at z8's leading four parts, and u's parts 4-7, when not zero, by a second product in
    double-double, counted in n_lo; 8: octo-double). mutate "delta":
    the kernel's control FS_MUT_JVP_DELTA (v's Delta entry not seeded); "scale": J u times 1 + 1e-3. Counts its
    products as `n` and their seconds."""

    def __init__(self, s, z8, parts=4, mutate="none"):
        from form_s import base_solver
        self.base, self.mu = base_solver(s)
        if not hasattr(self.base, "jvp_s"):
            raise AttributeError("this hpkernel has no jvp_s (#1117, PR #1118)")
        self.parts = int(parts)
        self.z = [np.ascontiguousarray(p) for p in parts_n(z8, self.parts)]
        self.mutate = mutate
        self.n, self.t, self.n_lo = 0, 0.0, 0

    def __call__(self, u):
        from multidouble import od_axpy
        t0 = time.time()
        mu = FS_MUT_JVP_DELTA if self.mutate == "delta" else self.mu
        u8 = parts_n(u, 8)
        out = self.base.jvp_s(self.z, [np.ascontiguousarray(p) for p in u8[:self.parts]], mu)
        jv = parts_n(out[:self.parts], 8)
        if self.parts == 4 and any(np.any(p) for p in u8[4:]):
            # u's lower four parts (2^-212 |u| and below, but |u| reaches 1e30-1e40 along the near-null directions):
            # their product in double-double, from their leading two (the sum of parts 4..7 as hi + lo)
            from multidouble import dd_add
            rh, rl = dd_add(u8[4], u8[5], u8[6] + u8[7], np.zeros(len(u8[0])))
            zd = [self.z[0], self.z[1]]
            o2 = self.base.jvp_s(zd, [np.ascontiguousarray(np.asarray(rh)), np.ascontiguousarray(np.asarray(rl))], mu)
            jv = _o8(od_axpy(1.0, *parts_n(o2[:2], 8), *jv))
            self.n_lo += 1
        if self.mutate == "scale":
            from multidouble import od_axpy
            jv = _o8(od_axpy(1e-3, *jv, *jv))
        self.t += time.time() - t0
        self.n += 1
        return jv


def make_jvp(s, z8, F8, jvp="diff", hexp=HEXP, central=False, mutate="none"):
    """the product for nk_solve: "diff" (Jvp, octo-double differences), "exact" (JvpExact at four parts, quad-double),
    "exact8" (JvpExact at eight parts); an exact one on a kernel without jvp_s falls back to "diff" with a notice"""
    if jvp in ("exact", "exact8"):
        try:
            return JvpExact(s, z8, parts=8 if jvp == "exact8" else 4, mutate=mutate)
        except AttributeError as e:
            if not getattr(make_jvp, "noted", False):
                make_jvp.noted = True
                print(f"note: {e}; the difference jvp instead", flush=True)
    return Jvp(s, z8, F8, hexp=hexp, central=central, mutate=mutate)


class Jvp:
    """J u at z8 for form S's (held) system s: (F(z + h u') - F(z)) / h times 2^e, u' = u / 2^e with max |u'| in
    [1/2, 1), h = 2^-hexp, F the octo-double residual (F8 its value at z8, passed in); central: (F(z + h u') - F(z -
    h u')) / 2h. Every scaling is by a power of two, so the only roundings are the residuals' and the octo-double
    state's (about 2^-424 |z| / h relative). mutate "delta": u's Delta entry dropped (the Delta column then reads 0);
    "scale": J u times 1 + 1e-3. Counts its residual evaluations and their seconds."""

    def __init__(self, s, z8, F8, hexp=HEXP, central=False, mutate="none"):
        self.s, self.z8, self.F8 = s, _o8(z8), _o8(parts_n(F8, 8))
        self.h = 2.0 ** -int(hexp)
        self.central, self.mutate = bool(central), mutate
        self.n, self.t = 0, 0.0

    def resid(self, z):
        t0 = time.time()
        F = self.s.residual_s([np.ascontiguousarray(p) for p in z])
        self.t += time.time() - t0
        self.n += 1
        return _o8(parts_n(F, 8))

    def __call__(self, u):
        from multidouble import od_axpy
        u8 = parts_n(u, 8)
        a = pow2_of(u8[0])
        un = [np.array(p) for p in scale_parts(u8, 1.0 / a)]
        if self.mutate == "delta":
            for p in un:
                p[-1] = 0.0
        un = tuple(np.ascontiguousarray(p) for p in un)
        Fp = self.resid(_o8(od_axpy(self.h, *un, *self.z8)))
        if self.central:
            Fm = self.resid(_o8(od_axpy(-self.h, *un, *self.z8)))
            d, fac = od_axpy(-1.0, *Fm, *Fp), a / (2.0 * self.h)
        else:
            d, fac = od_axpy(-1.0, *self.F8, *Fp), a / self.h
        out = scale_parts(d, fac)
        if self.mutate == "scale":
            out = _o8(od_axpy(1e-3, *out, *out))
        return out


class Pc:
    """the preconditioner: the quad-double LU (multidouble's QDLu) of form S's Jacobian at z8 (jacobian_s at `parts`
    parts of z8: 2, the double-double Jacobian; 4, the quad-double one), kept with where it was formed (the state's
    blob8, the system's kfreeze, the layout's hash) and its seconds. Saved as npz (J's parts, meta) for restarts."""

    def __init__(self, J=None, meta=None):
        self.J, self.meta = J, dict(meta or {})
        self.lu, self.t_lu = None, 0.0
        if J is not None:
            self.factor()

    @classmethod
    def form(cls, s, z8, parts=4, meta=None):
        from form_s import base_solver
        base, mu = base_solver(s)
        L = len(z8[0])
        t0 = time.time()
        J = base.jacobian_s([np.ascontiguousarray(z8[q]) for q in range(parts)], mu)
        tj = time.time() - t0
        Jq = [np.ascontiguousarray(np.asarray(J[q])) if q < len(J) else np.zeros((L, L)) for q in range(4)]
        pc = cls(Jq, dict(meta or {}, parts=parts, state=blob8(z8), t_jac=round(tj, 2),
                          utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime())))
        return pc

    def factor(self):
        from multidouble import QDLu
        t0 = time.time()
        self.lu = QDLu(*[np.ascontiguousarray(p) for p in self.J])
        self.t_lu = time.time() - t0
        self.meta["t_lu"] = round(self.t_lu, 2)

    def __call__(self, r4):
        return tuple(np.ascontiguousarray(np.asarray(p)) for p in self.lu.solve(*parts_n(r4, 4)))

    def save(self, path):
        np.savez(path, J0=self.J[0], J1=self.J[1], J2=self.J[2], J3=self.J[3], meta=json.dumps(self.meta))

    @classmethod
    def load(cls, path):
        d = np.load(path)
        return cls([np.asarray(d[f"J{q}"]) for q in range(4)], json.loads(str(d["meta"])))


def gcr_q(apply, precond, b4, max_products=25, res_tol=ETA_MIN, step_tol=1e-12, verbose=False, stall=0, max_seconds=0.0,
          trace=None, judge=None, true_stall=3, true_cut=10.0, true_mutate="none", jtrace=None):
    """x with A x = b, b four parts (quad-double), by GCR on A M^-1: each iteration u = M^-1 r, w = A u (apply returns
    any number of parts; four are kept), w orthogonalized twice against the earlier w's with the same coefficients on
    u, both scaled to |w|_2 = 1, then x += c u, r -= c w with c = w.r / w.w. The coefficients are double-double (from
    the leading two parts). w and r are quad-double; u and x are octo-double, and apply gets u's eight parts: u = M^-1 r
    reaches 1e30-1e40 times |r| along the near-null directions while w = A u is of order one, so a quad-double u breaks
    w = A u at about 2^-212 |A| |u|, which held a planted cond-1e30 solve's true residual at 1e-19 while its own r was
    at 1e-32 (form_s_nk_test.py). All are updated with the same coefficients, so r stays b - A x to the rounding of
    the products given. Stops when |r|_2 <= res_tol |b|_2 and the update |c u| <= step_tol |x|
    (the residual barely shows an error along a weak direction, notes/MIXED_PRECISION.md item 7), or after
    max_products products, or at a stall (|r| above half its value `stall` products earlier; not converged; 0, the
    default: never, since GMRES's residual can sit on a plateau for as many products as the preconditioned operator
    has outlying eigenvalues before it falls: 11-13 products in form_s_nk_test.py's planted cases). Returns (x, info):
    products, res (|r| / |b| after each), changes, converged, seconds; x in eight parts. max_seconds: stop after the
    first product that ends that many seconds after the first began (capped; 0, the default: never). trace(j, x, rr, ch,
    seconds) is called after each product.

    judge(x) -> four parts of b - A_J x, A_J an operator accurate far below res_tol (central difference at a small h).
    The recurrence r -= c w treats each product w = A u as exact, so r drifts from b - A x by the product errors times
    the early coefficients, which are of order one; the recurred |r| can sit 1e10 below the true one (Greenbaum 1997,
    SIAM J. Matrix Anal. Appl. 18, 535). With judge, a pass of the stop test calls it once and stops only if the true
    |r| / |b| <= res_tol too. Otherwise r is replaced by the true residual (Van der Vorst and Ye 2000, SIAM J. Sci.
    Comput. 22, 835, at the stop rather than on their error-bound schedule) and projected on the stored w's, with the
    same coefficients on u, so that r is orthogonal to them again; the next corrections are of the size of the true
    residual and carry the product error only at that size. Stops, not converged (`true_stalled`), when the judged
    residual is cut by less than true_cut over the last true_stall judges. Each judge is a product beyond
    max_products. true_mutate (controls): "skip" never calls judge (the old stop), "noproj" replaces without the
    projection. jtrace(record) gets each judge: j, rr, rho, rr_after, dx (the projection's change of x, relative),
    xd and xd_after (x's last entry at the judge and after the projection), seconds. info["judges"] lists them."""
    L = len(b4[0])
    zero = np.zeros(L)
    x = (zero,) * 8
    r = parts_n(b4, 4)
    nb = float(np.linalg.norm(r[0] + r[1]))
    U, W, WW = [], [], []
    info = dict(products=0, res=[], changes=[], converged=False, t_apply=0.0, t_pc=0.0, judges=[])
    if true_mutate == "skip":
        judge = None
    t_start = time.time()
    if not nb > 0:
        info["converged"] = True
        return x, info
    while info["products"] < max_products:
        t0 = time.time()
        u = parts_n(precond(r), 8)
        info["t_pc"] += time.time() - t0
        t0 = time.time()
        w = parts_n(apply(u), 4)
        info["t_apply"] += time.time() - t0
        info["products"] += 1
        for _ in range(2):
            for Uj, Wj, wwj in zip(U, W, WW):
                be = dd_div(dd_dot2(Wj, w), wwj)
                nbe = (-be[0], -be[1])
                w = q_axpy(nbe, Wj, w)
                u = o_axpy(nbe, Uj, u)
        nw = float(np.linalg.norm(w[0] + w[1]))
        if not nw > 0:
            break
        w, u = q_scale(w, 1.0 / nw), o_scale(u, 1.0 / nw)
        ww = dd_dot2(w, w)
        c = dd_div(dd_dot2(w, r), ww)
        x = o_axpy(c, u, x)
        r = q_axpy((-c[0], -c[1]), w, r)
        U.append(u)
        W.append(w)
        WW.append(ww)
        ch = abs(c[0]) * float(np.linalg.norm(u[0] + u[1])) / max(float(np.linalg.norm(x[0] + x[1])), 1e-300)
        rr = float(np.linalg.norm(r[0] + r[1])) / nb
        info["changes"].append(ch)
        info["res"].append(rr)
        if verbose:
            print(f"      gcr {len(U)}: |r|/|b| {rr:.2e}, change {ch:.2e}", flush=True)
        if trace is not None:
            trace(len(U), x, rr, ch, time.time() - t_start)
        if rr <= res_tol and ch <= step_tol:
            if judge is None:
                info["converged"] = True
                break
            t0 = time.time()
            rt = parts_n(judge(x), 4)
            rho = float(np.linalg.norm(rt[0] + rt[1])) / nb
            jr = dict(j=len(U), rr=rr, rho=rho, xd=float(np.asarray(x[0])[-1]))
            info["judges"].append(jr)
            hist = [q["rho"] for q in info["judges"]]
            if rho <= res_tol:
                info["converged"] = info["true_converged"] = True
            elif true_stall and len(hist) > true_stall and rho > hist[-1 - true_stall] / true_cut:
                info["true_stalled"] = True
            else:
                x_old, r = x, rt
                if true_mutate != "noproj":
                    for Uj, Wj, wwj in zip(U, W, WW):
                        cj = dd_div(dd_dot2(Wj, r), wwj)
                        x = o_axpy(cj, Uj, x)
                        r = q_axpy((-cj[0], -cj[1]), Wj, r)
                dx = o_axpy((-1.0, 0.0), x_old, x)
                jr.update(rr_after=float(np.linalg.norm(r[0] + r[1])) / nb,
                          dx=float(np.linalg.norm(dx[0] + dx[1])) / max(float(np.linalg.norm(x[0] + x[1])), 1e-300),
                          xd_after=float(np.asarray(x[0])[-1]))
            jr["t"] = round(time.time() - t0, 2)
            if verbose:
                print(f"      judge {len(hist)}: true |r|/|b| {rho:.2e} (recurred {rr:.2e})", flush=True)
            if jtrace is not None:
                jtrace(jr)
            if info.get("converged") or info.get("true_stalled"):
                break
            continue
        if stall and len(info["res"]) > stall and rr > 0.5 * info["res"][-1 - stall]:
            info["stalled"] = True
            break
        if max_seconds and time.time() - t_start >= max_seconds:
            info["capped"] = True
            break
    return x, info


def save_step(path, d, **meta):
    """a Newton step d (eight parts, physical units) as npz: parts d0..d7 and its meta as json"""
    np.savez(path, **{f"d{q}": np.asarray(p) for q, p in enumerate(parts_n(d, 8))}, meta=json.dumps(meta))


def load_step(path):
    """(d eight parts, meta) of save_step's file"""
    z = np.load(path)
    return tuple(np.asarray(z[f"d{q}"]) for q in range(8)), json.loads(str(z["meta"]))


def nk_solve(s, z8, F8, pc, res_tol=ETA_MIN, step_tol=1e-12, max_products=25, hexp=HEXP, central=False,
             mutate="none", verbose=False, jvp="diff", stall=0, max_seconds=0.0, trace=None, save_at=(), save_path="",
             true_tol=0.0, judge_hexp=140, true_stall=3, true_mutate="none", jtrace=None):
    """the Newton step d with J d = -F at z8 (F8 the octo-double residual there) by gcr_q, preconditioned by pc: b = -F
    scaled by a power of two to max |b| in [1/2, 1), the step scaled back; returns (d eight parts, info) with the jvp's
    residual count and seconds. trace(record) gets, after each product, the scaled iterate's pending Delta (dDelta, and
    dDelta_lo, its second part), |r|/|b| and the relative update. save_at: products after which the iterate, scaled back,
    is saved as save_path_p<j>.npz (save_step). true_tol > 0: gcr_q's judge, with res_tol = true_tol, by the central
    difference at h = 2^-judge_hexp (true_mutate "judgeG": by the solve's own product); each judged iterate, before its
    replacement, is saved as save_path_j<k>.npz; jtrace(record) gets the judges, dDelta in physical units"""
    a = pow2_of(np.asarray(F8[0]))
    b4 = scale_parts(parts_n(F8, 4), -1.0 / a)
    jv = make_jvp(s, z8, F8, jvp=jvp, hexp=hexp, central=central, mutate=mutate)
    tr = None
    if trace is not None or save_at:
        def tr(j, x, rr, ch, t):
            if trace is not None:
                trace(dict(j=j, dDelta=float(np.asarray(x[0])[-1]) * a, dDelta_lo=float(np.asarray(x[1])[-1]) * a, res=rr,
                           change=ch, t=round(t, 2)))
            if j in save_at:
                save_step(f"{save_path}_p{j}.npz", scale_parts(parts_n(x, 8), a), j=j, res=rr, change=ch, a=a,
                          state=blob8(z8), central=central, hexp=hexp, dDelta=float(np.asarray(x[0])[-1]) * a)
    judge, jj, jt = None, None, None
    if true_tol:
        from multidouble import od_axpy
        res_tol = float(true_tol)
        jj = jv if true_mutate == "judgeG" else Jvp(s, z8, F8, hexp=judge_hexp, central=True)
        b8 = scale_parts(parts_n(F8, 8), -1.0 / a)
        nj = [0]

        def judge(x):
            if save_path:
                save_step(f"{save_path}_j{nj[0]}.npz", scale_parts(parts_n(x, 8), a), j=nj[0], a=a, state=blob8(z8),
                          central=central, hexp=hexp, dDelta=float(np.asarray(x[0])[-1]) * a)
            nj[0] += 1
            return parts_n(od_axpy(-1.0, *parts_n(jj(x), 8), *b8), 4)
        if jtrace is not None:
            def jt(rec):
                rec = dict(rec)
                for k in ("xd", "xd_after"):
                    if k in rec:
                        rec["dDelta" + k[2:]] = rec.pop(k) * a
                jtrace(rec)
    x, info = gcr_q(jv, pc, b4, max_products=max_products, res_tol=res_tol, step_tol=step_tol, verbose=verbose,
                    stall=stall, max_seconds=max_seconds, trace=tr, judge=judge, true_stall=true_stall,
                    true_mutate=true_mutate, jtrace=jt)
    info.update(jvp_resid=jv.n, t_jvp=round(jv.t, 2), jvp=type(jv).__name__, n_lo=getattr(jv, "n_lo", 0))
    if true_tol:
        info.update(judge_resid=jj.n, t_judge=round(jj.t, 2))
    return parts_n(scale_parts(x, a), 8), info


def eta_of(tol, nF):
    """the forcing term: the linear solve's relative residual, min(1e-3, max(ETA_MIN, 0.1 tol / max |F|))"""
    return min(1e-3, max(ETA_MIN, 0.1 * tol / nF)) if nF > 0 else ETA_MIN


class NK:
    """The Newton-Krylov state of one release_ls run (form_s.py --inner nk, --target nk): one preconditioner (Pc),
    formed at the first step that needs it and reused across inner steps, trials, outer steps and harmonics; formed
    again, and the step solved again, when a GCR solve reaches max_products. A Newton step that is rejected or ends at a
    floor above tol is solved again with a more accurate product (the central difference, or after the quad-double
    exact product the octo-double one), which then stays on for the run. jvp: make_jvp's "diff", "exact" or "exact8".
    One record per solve
    and per preconditioner in log (jsonl). meta: the start state's (D_str and the layout, for the saved
    preconditioner's hash); pc_path: a saved preconditioner to start from, refused if its layout hash differs.
    long: a dict of solve's keywords for the target step only (step), for a GCR run past its usual stop (#1222)."""

    def __init__(self, log, meta, hexp=HEXP, central=False, max_products=25, pc_parts=4, pc_path="", mutate="none",
                 verbose=True, jvp="diff", long=None):
        self.log, self.meta, self.jvp, self.long = log, meta, jvp, dict(long or {})
        self.hexp, self.central, self.max_products = int(hexp), bool(central), int(max_products)
        self.pc_parts, self.mutate, self.verbose = int(pc_parts), mutate, verbose
        self.layout = layout_hash(meta)
        self.pc, self.saved = None, True
        self.counts = dict(solves=0, products=0, jvp_resid=0, t_jvp=0.0, t_pc=0.0, refresh=0, t_form=0.0)
        if pc_path:
            pc = Pc.load(pc_path)
            if pc.meta.get("layout") != self.layout:
                raise SystemExit(f"{pc_path}: preconditioner of layout {pc.meta.get('layout')}, not this state's "
                                 f"{self.layout}")
            self.pc = pc
            self._rec(dict(event="pc_loaded", path=os.path.basename(pc_path), t_lu=pc.meta.get("t_lu"),
                           kfreeze=pc.meta.get("kfreeze"), state=pc.meta.get("state")))
            if verbose:
                print(f"    nk: preconditioner loaded from {os.path.basename(pc_path)} (kfreeze {pc.meta.get('kfreeze')}, "
                      f"factored in {pc.meta.get('t_lu')} s)", flush=True)

    def _rec(self, rec):
        rec.setdefault("utc", time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()))
        if self.log:
            write(self.log, rec)

    def refresh(self, s, z8, kf, why, tag=""):
        t0 = time.time()
        self.pc = Pc.form(s, z8, parts=self.pc_parts, meta=dict(kfreeze=kf, layout=self.layout, D_str=self.meta["D_str"],
                                                                 why=why, tag=tag))
        self.saved = False
        self.counts["refresh"] += 1
        self.counts["t_form"] += time.time() - t0
        self._rec(dict(event="pc_formed", why=why, tag=tag, kfreeze=kf, t_jac=self.pc.meta["t_jac"],
                       t_lu=self.pc.meta["t_lu"], state=self.pc.meta["state"]))
        if self.verbose:
            print(f"    nk: preconditioner formed ({why}; kfreeze {kf}, {tag}): Jacobian {self.pc.meta['t_jac']} s, "
                  f"QDLu {self.pc.meta['t_lu']} s", flush=True)

    def save_beside(self, step_path):
        """the preconditioner beside a saved step state (its name with _pc), when one was formed since the last save"""
        if self.pc is None or self.saved:
            return None
        out = step_path[:-4] + "_pc.npz" if step_path.endswith(".npz") else step_path + "_pc.npz"
        self.pc.save(out)
        self.saved = True
        self._rec(dict(event="pc_saved", path=os.path.basename(out), beside=os.path.basename(step_path)))
        return out

    def solve(self, s, z8, F8, eta, kf, tag, step_tol=1e-12, max_products=None, stall=0, max_seconds=0.0, refresh=True,
              trace=False, save_at=(), save_path="", true_tol=0.0, judge_hexp=140, true_stall=3, true_mutate="none"):
        """the Newton step at z8 (F8 its octo-double residual) to relative residual eta; (d, info). refresh False: a
        solve that ends unconverged is kept, not solved again with a new preconditioner. trace: one `product` record
        per product in the log. save_path: the step saved as save_path_final.npz when the solve ends, and as
        save_path_p<j>.npz after each product j in save_at (the start state's blob8 and the preconditioner's in the
        meta). true_tol > 0: nk_solve's judge, which stops the solve on the true residual; one `judge` record each"""
        if self.pc is None:
            self.refresh(s, z8, kf, "first use", tag)
        t0 = time.time()
        mp = self.max_products if max_products is None else int(max_products)
        d, info = nk_solve(s, z8, F8, self.pc, res_tol=eta, step_tol=step_tol, max_products=mp, hexp=self.hexp,
                           central=self.central, mutate=self.mutate, jvp=self.jvp, stall=stall, max_seconds=max_seconds,
                           trace=(lambda r: self._rec(dict(event="product", tag=tag, **r))) if trace else None,
                           save_at=tuple(save_at), save_path=save_path, true_tol=true_tol, judge_hexp=judge_hexp,
                           true_stall=true_stall, true_mutate=true_mutate,
                           jtrace=(lambda r: self._rec(dict(event="judge", tag=tag, **r))) if true_tol else None)
        if save_path:
            save_step(f"{save_path}_final.npz", d, j=info["products"], res=info["res"][-1] if info["res"] else None,
                      change=info["changes"][-1] if info["changes"] else None, state=blob8(z8), kfreeze=kf, tag=tag,
                      pc_state=self.pc.meta.get("state"), pc_kfreeze=self.pc.meta.get("kfreeze"), central=self.central,
                      hexp=self.hexp, dDelta=float(np.asarray(d[0])[-1]))
        refreshed = False
        if refresh and not info["converged"]:
            self.refresh(s, z8, kf, f"GCR at {info['products']} products, |r|/|b| "
                                    f"{info['res'][-1] if info['res'] else float('nan'):.1e}", tag)
            refreshed = True
            first = info
            d, info = nk_solve(s, z8, F8, self.pc, res_tol=eta, step_tol=step_tol, max_products=self.max_products,
                               hexp=self.hexp, central=self.central, mutate=self.mutate, jvp=self.jvp)
            info["first"] = dict(products=first["products"], res=first["res"][-1] if first["res"] else None)
        c = self.counts
        c["solves"] += 1
        c["products"] += info["products"] + (info["first"]["products"] if refreshed else 0)
        c["jvp_resid"] += info["jvp_resid"]
        c["t_jvp"] += info["t_jvp"]
        c["t_pc"] += info["t_pc"]
        info.update(refreshed=refreshed, eta=eta, central=self.central, s=round(time.time() - t0, 2))
        self._rec(dict(event="solve", tag=tag, kfreeze=kf, F=maxabs(F8), eta=eta, products=info["products"],
                       res=info["res"][-1] if info["res"] else None, change=info["changes"][-1] if info["changes"] else None,
                       converged=info["converged"], refreshed=refreshed, central=self.central, t_jvp=info["t_jvp"],
                       t_pc=round(info["t_pc"], 2), s=info["s"], dDelta=float(np.asarray(d[0])[-1]), jvp=info["jvp"],
                       n_lo=info["n_lo"], **({k: info[k] for k in ("t_judge", "judge_resid")} if true_tol else {}),
                       **({"true_tol": true_tol, "judges": len(info["judges"])} if true_tol else {}),
                       **{k: True for k in ("stalled", "capped", "true_stalled", "true_converged") if info.get(k)}))
        return d, info

    def step(self, s, z8, F, kf, tag, eta=ETA_MIN):
        """release_ls's target step: d with J d = -F to relative residual eta (F's octo-double parts)"""
        if len(F) != 8:
            raise ValueError("nk: the difference jvp needs the octo-double residual (--res od)")
        d, info = self.solve(s, z8, _o8(F), eta, kf, tag, **self.long)
        if self.verbose:
            print(f"    nk {tag}: {info['products']} products, |r|/|b| "
                  f"{info['res'][-1] if info['res'] else float('nan'):.1e}, {info['s']} s"
                  f"{' (refreshed)' if info['refreshed'] else ''}", flush=True)
        return d

    def newton(self, s, z8, tol, it_max, halvings, kf, tag, floor_cut=10.0, floor_dz=1e-12):
        """newton_o_s's loop with the Newton-Krylov step, octo-double residual: (z8, converged, records), the records
        with newton_o_s's keys F, F_new, dz, dDelta, accepted, floor, cut"""
        from multidouble import od_axpy
        from octo_corrector import delta_digits
        z8 = _o8(z8)

        def resid(z):
            return _o8(parts_n(s.residual_s([np.ascontiguousarray(p) for p in z]), 8))
        F = resid(z8)
        nF = maxabs(F)
        conv = nF <= tol
        recs = []
        for it in range(it_max):
            if conv:
                break
            t0 = time.time()
            eta = eta_of(tol, nF)
            for attempt in range(2):
                d, info = self.solve(s, z8, F, eta, kf, f"{tag} it {it}")
                dz = float(np.abs(np.asarray(d[0])).max())
                lam, acc, trials = 1.0, False, []
                for _ in range(halvings + 1):
                    zt = _o8(od_axpy(lam, *d, *z8))
                    try:
                        Ft = resid(zt)
                        nt = maxabs(Ft)
                    except BaseException as e:  # a trial whose slaving or horizon LU fails
                        if isinstance(e, KeyboardInterrupt):
                            raise
                        Ft, nt = None, float("inf")
                    trials.append(dict(lam=lam, F=nt))
                    if np.isfinite(nt) and nt < nF:
                        acc = True
                        break
                    lam *= 0.5
                cut = nF / nt if acc else float("nan")
                floor = bool(acc and floor_cut > 0 and cut < floor_cut and lam == 1.0 and nt > tol and dz <= floor_dz)
                if (acc and not floor) or attempt == 1 or self.central or self.jvp == "exact8":
                    break
                # a rejected step or a floor above tol: a more accurate product from here on, the central difference
                # (its truncation is h^2 |F'''| where the forward one's is h |F''|) or the octo-double exact one
                if self.jvp == "exact":
                    self.jvp, what = "exact8", "the octo-double exact product"
                else:
                    self.central, what = True, "the central difference"
                self._rec(dict(event="escalate", to=what, tag=f"{tag} it {it}",
                               why="rejected" if not acc else f"floor, cut {cut:.2f}x"))
                if self.verbose:
                    print(f"    nk {tag} it {it}: step {'rejected' if not acc else f'cut |F| {cut:.2f}x'}; {what} from "
                          f"here on", flush=True)
            rec = dict(it=it, F=nF, dz=dz, dDelta=float(np.asarray(d[0])[-1]), products=info["products"],
                       gcr_res=info["res"][-1] if info["res"] else None, eta=eta, refreshed=info["refreshed"],
                       central=self.central, trials=trials, accepted=acc, nk=True)
            if acc:
                z8, nF, F = zt, nt, Ft
                conv = nF <= tol
            rec.update(F_new=nF, cut=cut, floor=floor and not conv, Delta=delta_digits(z8, 40), s=round(time.time() - t0, 1),
                       utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()))
            recs.append(rec)
            self._rec(dict(event="newton", tag=tag, kfreeze=kf, **{k: v for k, v in rec.items() if k != "trials"},
                           lam=lam if acc else 0.0))
            if self.verbose:
                print(f"    nk {tag} it {it}: |F| {rec['F']:.2e} -> {nF:.2e}, {info['products']} products, |dz| {dz:.1e}, "
                      f"lam {lam if acc else 0:g}, {rec['s']} s", flush=True)
            if rec["floor"] or not acc:
                break
        return z8, conv, recs


def systems(path, harm, kmax, threads):
    """release_ls's two systems for harmonic harm at the state in path: the inner one (kfreeze harm - 2, harm..kmax
    held at the state's values) and the target one (kfreeze harm, harm + 2..kmax held); (z8, meta, s_in, s_tg)"""
    import mpmath as mp
    from form_s import HeldS, make_solver_s
    from octo_corrector import load_o
    from pinning import band_coeffs, band_field
    z8, meta = load_o(path)
    M, nodes = int(meta["M"]), list(meta["nodes"])
    K = len(nodes)
    with mp.workdps(60):
        D = mp.mpf(meta["D_str"])
    kw = dict(kt=meta.get("kt", 36), kc=meta["kc"], ks=meta["ks"], threads=threads, segs=meta["segs"],
              mob=meta.get("hmob", 0.0))
    held_in = list(range(harm, kmax + 1, 2))
    held_tg = list(range(harm + 2, kmax + 1, 2))
    co = band_coeffs(np.asarray(z8[0])[:M], np.asarray(z8[1])[:M], M, held_in, exact=True,
                     rest=[np.asarray(p)[:M] for p in z8[2:]])
    s_in0 = make_solver_s(D, M, nodes, kfreeze=harm - 2, **kw)
    s_tg0 = make_solver_s(D, M, nodes, kfreeze=harm, **kw)
    s_in = HeldS(s_in0, M, K, band_field(co, held_in, M, parts=8))
    s_tg = HeldS(s_tg0, M, K, band_field(co[1:], held_tg, M, parts=8)) if held_tg else s_tg0
    return z8, meta, s_in, s_tg


def columns(meta):
    """one unknown of each group of form S's layout (form_s.groups_s): name -> index"""
    from form_s import groups_s
    M, K = int(meta["M"]), len(meta["nodes"])
    g = groups_s(M, K)
    cols = dict(p1=g["p1"].start, c0=g["c0"].start + 1)
    for f in "pmc":
        cols[f"n0{f}"] = g[f"n0{f}"].start + 2
        cols[f"n{K - 1}{f}"] = g[f"n{K - 1}{f}"].start + 3
    cols["mh"] = g["mh"].start + 1
    cols["Delta"] = 2 * M + 3 * M * K + M  # the last unknown
    return cols


def opts(argv, d):
    from form_s import opts as fo
    return fo(argv, d)


def write(path, rec):
    with open(path, "a") as fh:
        fh.write(json.dumps(rec) + "\n")


def cmd_jvpcheck(argv):
    from raw_out import pop_allow, require_raw
    argv = list(argv)
    allow = pop_allow(argv)
    pos, o = opts(argv, dict(harm="5", kmax="13", threads="2", hexp="170,200,230", central="0", mutate="none",
                             bar="1e-45", jac_from=""))
    path, outdir = pos[0], pos[1]
    os.makedirs(outdir, exist_ok=True)
    log = os.path.join(outdir, "nk_jvpcheck.jsonl")
    require_raw(log, allow=allow)
    z8, meta, s_in, s_tg = systems(path, int(o["harm"]), int(o["kmax"]), int(o["threads"]))
    L = len(z8[0])
    t0 = time.time()
    F8 = _o8(parts_n(s_in.residual_s(list(z8)), 8))
    t_res = time.time() - t0
    t_lo = {}
    for npart in (4, 2):
        t0 = time.time()
        s_in.residual_s([np.ascontiguousarray(z8[q]) for q in range(npart)])
        t_lo[npart] = round(time.time() - t0, 2)
    from form_s import base_solver
    base, mu = base_solver(s_in)
    t0 = time.time()
    if o["jac_from"]:
        # a dump's quad-double Jacobian of the same system at the same state (form_s_nk.py dump, by any kernel that
        # bitcmp found equal)
        dj = np.load(o["jac_from"])
        if json.loads(str(dj["meta"]))["state"] != os.path.basename(path):
            raise SystemExit(f"{o['jac_from']} is a dump at another state")
        J = [np.asarray(dj[f"jac4_{q}"]) for q in range(4)]
    else:
        J = base.jacobian_s([np.ascontiguousarray(z8[q]) for q in range(4)], mu)
    t_jac = time.time() - t0
    cols = columns(meta)
    print(f"jvpcheck at {os.path.basename(path)}: D {meta['D_str']}, inner system of h{o['harm']}, L {L}; od residual "
          f"{t_res:.1f} s (qd {t_lo[4]} s, dd {t_lo[2]} s), qd Jacobian {t_jac:.1f} s; columns {cols}", flush=True)
    best = None
    for he in [int(x) for x in o["hexp"].split(",")]:
        jv = Jvp(s_in, z8, F8, hexp=he, central=o["central"] == "1", mutate=o["mutate"])
        errs = {}
        for nm, j in cols.items():
            e = np.zeros(L)
            e[j] = 1.0
            y = jv((e,))
            from multidouble import qd_axpy
            col = [np.ascontiguousarray(np.asarray(J[q])[:, j]) for q in range(4)]
            diff = qd_axpy(-1.0, *col, *parts_n(y, 4))
            dv = np.asarray(diff[0]) + np.asarray(diff[1])
            scale = float(np.abs(np.asarray(col[0])).max())
            errs[nm] = float(np.abs(dv).max() / scale) if scale > 0 else float(np.abs(dv).max())
        worst = max(errs.values())
        rec = dict(check="jvp", state=os.path.basename(path), D=meta["D_str"], harm=int(o["harm"]), hexp=he,
                   central=o["central"] == "1", mutate=o["mutate"], errs=errs, worst=worst, t_res=round(t_res, 2),
                   t_res_qd=t_lo[4], t_res_dd=t_lo[2],
                   t_jac=round(t_jac, 2), t_jvp=round(jv.t / max(jv.n, 1), 2),
                   utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()))
        write(log, rec)
        print(f"  h = 2^-{he}{' central' if o['central'] == '1' else ''}: worst column error {worst:.2e} ("
              + ", ".join(f"{k} {v:.1e}" for k, v in errs.items()) + f"); {rec['t_jvp']} s per difference", flush=True)
        best = worst if best is None else min(best, worst)
    ok = best <= float(o["bar"])
    print(f"jvp check {'PASS' if ok else 'FAIL'}: best worst-column error {best:.2e} against bar {o['bar']}"
          f"{' (mutate ' + o['mutate'] + ')' if o['mutate'] != 'none' else ''}", flush=True)
    return 0 if ok else 1


def run_summary(d, harm):
    """one release_ls run's harmonic harm from its folder: released, outer steps, the last record's target |F| and
    pending dDelta, Delta of the final state (all eight parts, mpf), and from rls.log the seconds of each target step
    and each inner solve (a trial's print time less the one before it in that outer step)"""
    import glob
    import re
    import mpmath as mp
    from octo_corrector import load_o
    recs = [json.loads(x) for x in open(os.path.join(d, "release_ls.jsonl")) if x.strip()]
    recs = [r for r in recs if r.get("harm") == harm]
    last = recs[-1] if recs else {}
    fin = [p for p in glob.glob(os.path.join(d, f"release_ls_h{harm}_D*.npz")) if not p.endswith(("_step.npz", "_pc.npz"))]
    delta = None
    if fin:
        z, _ = load_o(fin[0])
        with mp.workprec(64 * 53):
            delta = mp.fsum(mp.mpf(float(np.asarray(p)[-1])) for p in z)
    tgt, inner = [], []
    logp = os.path.join(d, "rls.log")
    if os.path.exists(logp):
        prev = None
        for line in open(logp):
            m = re.match(rf"\s+h{harm} outer (\d+): target \|F\| \S+, harmonic-{harm} step \S+ \((\d+) s\)", line)
            if m:
                prev = int(m.group(2))
                tgt.append(prev)
                continue
            m = re.match(rf"\s+h{harm} outer (\d+) trial lam \S+: inner .* \((\d+) s\)", line)
            if m and prev is not None:
                inner.append(int(m.group(2)) - prev)
                prev = int(m.group(2))
    return dict(dir=d, released=bool(last.get("done")), outer=len(recs), F=last.get("F"), pending=last.get("dDelta_full"),
                delta=delta, target_s=tgt, inner_s=inner, total_s=sum(r.get("s", 0) for r in recs))


def cmd_compare(argv):
    """compare DIR_A DIR_B --harm K --tol T --bar B [--a_pending 1]: pass criteria 2-5 of notes/FORM_S_NK.md for runs
    A (reference) and B (Newton-Krylov) of one harmonic: (a) B released, (b) |Delta_B - Delta_A| <= bar, with
    --a_pending 1 against Delta_A plus A's pending step (a logged run released at a looser --ddelta), (c) B's last
    target |F| <= tol, (d) B's mean seconds per inner solve below A's. Exit 1 when one fails."""
    import mpmath as mp
    pos, o = opts(argv, dict(harm="5", tol="1e-48", bar="1e-40", out="", a_pending="0"))
    k = int(o["harm"])
    A, B = run_summary(pos[0], k), run_summary(pos[1], k)

    def mean(v):
        return sum(v) / len(v) if v else float("nan")
    for nm, r in (("A", A), ("B", B)):
        print(f"{nm} {r['dir']}: {'released' if r['released'] else 'NOT released'} after {r['outer']} outer records, "
              f"last target |F| {r['F']:.2e}, pending dDelta {r['pending']:+.2e}, Delta "
              f"{mp.nstr(r['delta'], 50) if r['delta'] is not None else 'none'}; target steps {r['target_s']} s, inner "
              f"solves {r['inner_s']} s (mean {mean(r['inner_s']):.0f} s), total {r['total_s']:.0f} s", flush=True)
    da, lab = A["delta"], "Delta_A"
    if o["a_pending"] == "1" and da is not None and A["pending"] is not None:
        with mp.workprec(64 * 53):
            da = A["delta"] + mp.mpf(A["pending"])
        lab = "(Delta_A + A's pending step)"
    dd = float(abs(B["delta"] - da)) if da is not None and B["delta"] is not None else float("inf")
    ca = B["released"]
    cb = dd <= float(o["bar"])
    cc = B["F"] is not None and B["F"] <= float(o["tol"])
    cd = mean(B["inner_s"]) < mean(A["inner_s"])
    ok = ca and cb and cc and cd
    print(f"(a) B released: {'PASS' if ca else 'FAIL'}; (b) |Delta_B - {lab}| {dd:.2e} against {o['bar']}: "
          f"{'PASS' if cb else 'FAIL'}; (c) B's target |F| {B['F']:.2e} against {o['tol']}: {'PASS' if cc else 'FAIL'}; "
          f"(d) mean inner solve B {mean(B['inner_s']):.0f} s against A {mean(A['inner_s']):.0f} s "
          f"(x{mean(A['inner_s']) / mean(B['inner_s']):.2f}): {'PASS' if cd else 'FAIL'}; overall {'PASS' if ok else 'FAIL'}",
          flush=True)
    if o["out"]:
        write(o["out"], dict(check="compare", harm=k, A=A["dir"], B=B["dir"], dDelta=dd, a_pending=o["a_pending"] == "1",
                             a=ca, b=cb, c=cc, d=cd, ok=ok,
                             A_inner_s=A["inner_s"], B_inner_s=B["inner_s"], A_target_s=A["target_s"],
                             B_target_s=B["target_s"], A_total_s=A["total_s"], B_total_s=B["total_s"],
                             A_F=A["F"], B_F=B["F"], A_pending=A["pending"], B_pending=B["pending"],
                             A_delta=mp.nstr(A["delta"], 60) if A["delta"] is not None else None,
                             B_delta=mp.nstr(B["delta"], 60) if B["delta"] is not None else None,
                             utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime())))
    return 0 if ok else 1


def cmd_dump(argv):
    """dump STATE OUT.npz [--harm 5 --kmax 13 --threads 2 --what res8,jac4 --mutate 0]: the inner system's (release_ls's
    for --harm) residual and Jacobian at STATE, by the kernel on PYTHONPATH, for bitcmp; with the kernel's file and
    the mutate code in the meta"""
    import hpkernel
    from form_s import base_solver
    pos, o = opts(argv, dict(harm="5", kmax="13", threads="2", what="res8,jac4", mutate="0"))
    z8, meta, s_in, _ = systems(pos[0], int(o["harm"]), int(o["kmax"]), int(o["threads"]))
    base, _ = base_solver(s_in)
    mu = int(o["mutate"])
    out, tm = {}, {}
    for w in o["what"].split(","):
        n = int(w[3:])
        zp = [np.ascontiguousarray(z8[q]) for q in range(n)]
        t0 = time.time()
        if w.startswith("res"):
            for q, p in enumerate(base.residual_s(zp, mu)):
                out[f"{w}_{q}"] = np.asarray(p)
        else:
            for q, p in enumerate(base.jacobian_s(zp, mu)):
                out[f"{w}_{q}"] = np.asarray(p)
        tm[w] = round(time.time() - t0, 1)
        print(f"  {w}: {tm[w]} s", flush=True)
    np.savez(pos[1], meta=json.dumps(dict(state=os.path.basename(pos[0]), kernel=hpkernel.__file__, mutate=mu,
                                          harm=int(o["harm"]), seconds=tm)), **out)
    print(f"dump {pos[1]}: {', '.join(sorted(out))} by {hpkernel.__file__}", flush=True)
    return 0


def cmd_bitcmp(argv):
    """bitcmp A.npz B.npz [--expect same|differ]: whether two dumps' arrays are equal bit for bit; exit 1 when the
    outcome is not --expect (same: every array equal; differ: some array differs, the control)"""
    pos, o = opts(argv, dict(expect="same"))
    a, b = np.load(pos[0]), np.load(pos[1])
    keys = sorted(k for k in a.files if k != "meta")
    same = True
    for k in keys:
        x, y = np.asarray(a[k]), np.asarray(b[k])
        eq = x.shape == y.shape and x.tobytes() == y.tobytes()
        nd = int(np.count_nonzero(x != y)) if x.shape == y.shape else -1
        print(f"  {k}: {'bit for bit' if eq else f'{nd} entries differ, max |diff| {float(np.abs(x - y).max()):.1e}'}",
              flush=True)
        same = same and eq
    ok = same == (o["expect"] == "same")
    print(f"bitcmp {os.path.basename(pos[0])} against {os.path.basename(pos[1])}: {'same' if same else 'differ'} "
          f"(expected {o['expect']}): {'PASS' if ok else 'FAIL'}", flush=True)
    return 0 if ok else 1


def cmd_jvpprec(argv):
    """jvpprec STATE OUTDIR [--harm 5 --kmax 13 --threads 2 --jac_from DUMP]: the error of the exact product for
    jvp_s_check's pseudo-random v (default_rng(1117), entries in (-1, 1)) at the inner system of --harm. jvp_s at 2
    and 4 parts and the 2- and 4-part Jacobians times v (summed at 100 digits) are each compared with jvp_s at 8 parts,
    per row relative to s_i = sum_j |J_ij v_j| (jvp_s_check's measure) and relative to max_i s_i (global). rho_i =
    sum_j colmax_j |v_j| / s_i is how much smaller row i is than its columns. A diagnostic: no bar."""
    import mpmath as mp
    from form_s import base_solver
    from raw_out import pop_allow, require_raw
    argv = list(argv)
    allow = pop_allow(argv)
    pos, o = opts(argv, dict(harm="5", kmax="13", threads="2", jac_from=""))
    path, outdir = pos[0], pos[1]
    os.makedirs(outdir, exist_ok=True)
    log = os.path.join(outdir, "nk_jvpprec.jsonl")
    require_raw(log, allow=allow)
    z8, meta, s_in, _ = systems(path, int(o["harm"]), int(o["kmax"]), int(o["threads"]))
    base, mu = base_solver(s_in)
    L = len(z8[0])
    v = np.random.default_rng(1117).uniform(-1.0, 1.0, L)
    tm = {}

    def zp(n):
        return [np.ascontiguousarray(z8[q]) for q in range(n)]

    def jvp(n):
        t0 = time.time()
        out = base.jvp_s(zp(n), [v] + [np.zeros(L) for _ in range(n - 1)], mu)
        tm[f"jvp{n}"] = round(time.time() - t0, 2)
        return [np.asarray(p) for p in out[:n]]
    cand = {"jvp_s 8": jvp(8), "jvp_s 2": jvp(2), "jvp_s 4": jvp(4)}
    Js = {}
    t0 = time.time()
    Js[2] = [np.asarray(p) for p in base.jacobian_s(zp(2), mu)]
    tm["jac2"] = round(time.time() - t0, 1)
    if o["jac_from"]:
        dj = np.load(o["jac_from"])  # a dump of the same system at the same state (form_s_nk.py dump)
        dm = json.loads(str(dj["meta"]))
        if dm["state"] != os.path.basename(path) or int(dm["harm"]) != int(o["harm"]):
            raise SystemExit(f"{o['jac_from']} is a dump of another system or state")
        Js[4] = [np.asarray(dj[f"jac4_{q}"]) for q in range(4)]
    else:
        t0 = time.time()
        Js[4] = [np.asarray(p) for p in base.jacobian_s(zp(4), mu)]
        tm["jac4"] = round(time.time() - t0, 1)
    A0 = np.abs(Js[4][0])
    s = A0 @ np.abs(v)
    rho = (A0.max(axis=0) @ np.abs(v)) / np.where(s > 0, s, np.inf)
    with mp.workdps(100):
        vm = [mp.mpf(float(x)) for x in v]
        ref = [mp.fsum(mp.mpf(float(p[i])) for p in cand["jvp_s 8"]) for i in range(L)]
        sums = {}
        for nm in ("jvp_s 2", "jvp_s 4"):
            sums[nm] = [mp.fsum(mp.mpf(float(p[i])) for p in cand[nm]) for i in range(L)]
        for n in (2, 4):
            sums[f"J{n} v"] = [mp.fsum(mp.mpf(float(Jq[i, j])) * vm[j] for Jq in Js[n] for j in np.flatnonzero(Jq[i]))
                               for i in range(L)]
        err = {nm: np.array([float(abs(c[i] - ref[i])) for i in range(L)]) for nm, c in sums.items()}
        cancel = float(max(s[i] / float(abs(ref[i])) for i in range(L) if ref[i] != 0))
    print(f"jvpprec at {os.path.basename(path)}: D {meta['D_str']}, inner system of h{o['harm']}, L {L}; seconds "
          f"{tm}; max_i s_i {s.max():.2e}, min_i s_i {s.min():.2e}, max_i rho_i {rho.max():.2e}, max_i s_i / |Jv_i| "
          f"{cancel:.2e}", flush=True)
    rec = dict(check="jvpprec", state=os.path.basename(path), D=meta["D_str"], harm=int(o["harm"]), seconds=tm,
               s_max=float(s.max()), s_min=float(s.min()), rho_max=float(rho.max()), cancel=cancel, errs={},
               utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()))
    ok = s > 0
    for nm, e in err.items():
        pr = np.where(ok, e / np.where(ok, s, 1.0), 0.0)
        i = int(np.argmax(pr))
        r = dict(per_row=float(pr.max()), glob=float(e.max() / s.max()), row=i, s_row=float(s[i]),
                 rho_row=float(rho[i]), rows_over_1e_28=int(np.count_nonzero(pr > 1e-28)),
                 rows_over_1e_58=int(np.count_nonzero(pr > 1e-58)))
        rec["errs"][nm] = r
        print(f"  {nm} against jvp_s 8: per row {r['per_row']:.2e} (row {i}, s_i {r['s_row']:.2e}, rho_i "
              f"{r['rho_row']:.2e}), global {r['glob']:.2e}; rows over 1e-28 {r['rows_over_1e_28']}, over 1e-58 "
              f"{r['rows_over_1e_58']}", flush=True)
    write(log, rec)
    return 0


def cmd_cost(argv):
    """cost STATE OUTDIR [--harm 5 --kmax 13 --threads 2 --rounds 3]: the seconds of one product of each kind at the
    inner system of --harm, interleaved over --rounds so that each kind sees the same load: the difference product
    (Jvp, one octo-double residual), the exact product at 4 parts with its double-double remainder (JvpExact, for a u
    with eight nonzero parts, as GCR's u has) and the exact product at 8 parts"""
    from raw_out import pop_allow, require_raw
    argv = list(argv)
    allow = pop_allow(argv)
    pos, o = opts(argv, dict(harm="5", kmax="13", threads="2", rounds="3"))
    path, outdir = pos[0], pos[1]
    os.makedirs(outdir, exist_ok=True)
    log = os.path.join(outdir, "nk_cost.jsonl")
    require_raw(log, allow=allow)
    z8, meta, s_in, _ = systems(path, int(o["harm"]), int(o["kmax"]), int(o["threads"]))
    L = len(z8[0])
    t0 = time.time()
    F8 = _o8(parts_n(s_in.residual_s(list(z8)), 8))  # the first call also sets up the solver
    t_first = round(time.time() - t0, 2)
    rng = np.random.default_rng(1117)
    u = tuple([rng.uniform(-1.0, 1.0, L)] + [rng.uniform(-1.0, 1.0, L) * 2.0 ** (-53 * q) for q in range(1, 8)])
    kinds = dict(diff=Jvp(s_in, z8, F8), exact=JvpExact(s_in, z8, parts=4), exact8=JvpExact(s_in, z8, parts=8))
    tm = {k: [] for k in kinds}
    for _ in range(int(o["rounds"])):
        for k, jv in kinds.items():
            t0 = time.time()
            jv(u)
            tm[k].append(round(time.time() - t0, 2))
    rec = dict(check="cost", state=os.path.basename(path), D=meta["D_str"], harm=int(o["harm"]), L=L,
               threads=int(o["threads"]), t_first_residual=t_first, seconds=tm, n_lo=kinds["exact"].n_lo,
               load=os.getloadavg()[0] if hasattr(os, "getloadavg") else None,
               utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()))
    write(log, rec)
    print(f"cost at {os.path.basename(path)}: D {meta['D_str']}, inner system of h{o['harm']}, L {L}, {o['threads']} "
          f"threads; first residual {t_first} s", flush=True)
    for k, ts in tm.items():
        print(f"  {k}: {', '.join(f'{x:.2f}' for x in ts)} s (median {float(np.median(ts)):.2f} s)", flush=True)
    print(f"  exact's double-double remainder products: {kinds['exact'].n_lo}; load {rec['load']}", flush=True)
    return 0


def cmd_probe(argv):
    from multidouble import od_axpy, qd_axpy
    from raw_out import pop_allow, require_raw
    argv = list(argv)
    allow = pop_allow(argv)
    pos, o = opts(argv, dict(harm="5", kmax="13", threads="2", pc_from="", pc_parts="4", hexp=str(HEXP), central="0",
                             max_products="25"))
    path, outdir = pos[0], pos[1]
    os.makedirs(outdir, exist_ok=True)
    log = os.path.join(outdir, "nk_probe.jsonl")
    require_raw(log, allow=allow)
    harm, kmax, th = int(o["harm"]), int(o["kmax"]), int(o["threads"])
    z8, meta, s_in, s_tg = systems(path, harm, kmax, th)
    L = len(z8[0])
    tm = {}
    for npart in (8, 4, 2):
        t0 = time.time()
        s_tg.residual_s([np.ascontiguousarray(z8[q]) for q in range(npart)])
        tm[f"res{npart}"] = round(time.time() - t0, 2)
    F8 = _o8(parts_n(s_tg.residual_s(list(z8)), 8))
    nF = maxabs(F8)
    print(f"probe at {os.path.basename(path)}: D {meta['D_str']}, h{harm} target |F| {nF:.2e}; residuals od "
          f"{tm['res8']} s, qd {tm['res4']} s, dd {tm['res2']} s", flush=True)
    # the target's step by its own quad-double LU (the reference: release_ls's qq step)
    pc_tg = Pc.form(s_tg, z8, parts=4, meta=dict(kfreeze=harm, role="target"))
    tm["jac4"], tm["qdlu"] = pc_tg.meta["t_jac"], pc_tg.meta["t_lu"]
    t0 = time.time()
    a = pow2_of(np.asarray(F8[0]))
    xr = pc_tg(scale_parts(parts_n(F8, 4), -1.0 / a))
    tm["qdlu_solve"] = round(time.time() - t0, 3)
    dref = scale_parts(xr, a)
    print(f"  qd Jacobian {tm['jac4']} s, QDLu factors {tm['qdlu']} s, one solve {tm['qdlu_solve']} s; "
          f"reference step |d| {float(np.abs(dref[0]).max()):.2e}, dDelta {float(dref[0][-1]):+.3e}", flush=True)
    write(log, dict(check="costs", state=os.path.basename(path), D=meta["D_str"], harm=harm, L=L, threads=th, **tm,
                    F=nF, utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime())))
    pcs = []
    pc_in = Pc.form(s_in, z8, parts=int(o["pc_parts"]), meta=dict(kfreeze=harm - 2, role="inner"))
    print(f"  the inner system's {pc_in.meta['parts']}-part Jacobian {pc_in.meta['t_jac']} s", flush=True)
    write(log, dict(check="costs", state=os.path.basename(path), harm=harm, **{f"jac{o['pc_parts']}_inner":
                                                                              pc_in.meta["t_jac"]}))
    pcs.append(("inner Jacobian at the state", pc_in))
    if o["pc_from"]:
        z8b, _, s_inb, _ = systems(o["pc_from"], harm, kmax, th)
        pcs.append((f"inner Jacobian at {os.path.basename(o['pc_from'])}",
                    Pc.form(s_inb, z8b, parts=int(o["pc_parts"]), meta=dict(kfreeze=harm - 2, role="other state"))))
    from pinning import band_coeffs
    M = int(meta["M"])
    for nm, pc in pcs:
        d, info = nk_solve(s_tg, z8, F8, pc, max_products=int(o["max_products"]), hexp=int(o["hexp"]),
                           central=o["central"] == "1", verbose=True)
        diff = qd_axpy(-1.0, *parts_n(dref, 4), *parts_n(d, 4))
        dv = np.asarray(diff[0]) + np.asarray(diff[1])
        e_rel = float(np.abs(dv).max() / np.abs(np.asarray(dref[0])).max())
        dk = band_coeffs(np.asarray(dv)[:M], np.zeros(M), M, [harm], exact=False)[0]
        dk_ref = band_coeffs(np.asarray(dref[0])[:M], np.asarray(dref[1])[:M], M, [harm], exact=False)[0]
        F_after = maxabs(s_tg.residual_s(list(_o8(od_axpy(1.0, *d, *z8)))))
        rec = dict(check="gcr", pc=nm, state=os.path.basename(path), D=meta["D_str"], harm=harm,
                   pc_state=pc.meta.get("state"), pc_parts=pc.meta.get("parts"), products=info["products"],
                   res=info["res"], changes=info["changes"], converged=info["converged"], err_rel=e_rel,
                   err_dDelta=float(dv[-1]), err_harm=float(max(abs(dk[0]), abs(dk[1]))),
                   harm_ref=float(max(abs(dk_ref[0]), abs(dk_ref[1]))), F_before=nF, F_after=F_after,
                   t_jvp=info["t_jvp"], jvp_resid=info["jvp_resid"], t_pc=round(info["t_pc"], 2),
                   utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()))
        write(log, rec)
        print(f"  GCR with the {nm}: {info['products']} products ({info['t_jvp']} s of residuals, {rec['t_pc']} s of "
              f"solves), |r|/|b| {info['res'][-1] if info['res'] else float('nan'):.1e}; step error {e_rel:.2e} "
              f"relative, dDelta error {rec['err_dDelta']:.1e}, harmonic-{harm} error {rec['err_harm']:.1e} (of "
              f"{rec['harm_ref']:.1e}); |F| after the step {F_after:.2e} (from {nF:.2e})", flush=True)
    return 0


def rel_resid(F8, Js):
    """|F + J s| / |F|, each vector as the sum of its first two parts in the 2-norm, as gcr_q's |r| / |b|: the residual of
    a step s given its product Js (eight parts), F the octo-double residual the step answers (J s = -F)"""
    from multidouble import od_axpy
    r = _o8(od_axpy(1.0, *parts_n(Js, 8), *parts_n(F8, 8)))
    n2 = lambda v: float(np.linalg.norm(np.asarray(v[0]) + np.asarray(v[1])))
    return n2(r) / n2(F8)


def scale_od(z, x):
    """x z in octo-double: part by part for a power of two (exact), else z + (x - 1) z by od_axpy. A part-by-part product
    by another x rounds each part, a relative 1e-16 change of the value that lies outside the weak subspace and moves
    a step's residual by 1e22 |F|"""
    from multidouble import od_axpy
    if x != 0 and abs(np.frexp(x)[0]) == 0.5:
        return scale_parts(parts_n(z, 8), x)
    return _o8(od_axpy(x - 1.0, *parts_n(z, 8), *parts_n(z, 8)))


def step_spec(spec):
    """a trueres item's spec: (path, other path or "", factor): `path` is the step, `path~other` the difference of two
    steps, `@x` a factor on it (the control: @1.001, @-1)"""
    spec, _, fac = spec.partition("@")
    a, _, b = spec.partition("~")
    return a, b, float(fac) if fac else 1.0


def cmd_trueres(argv):
    """The true residual of stored steps on the target system of the joint release (kfreeze --kf, the group's top
    harmonic; --kmax, the release's, holds those above it, none by default), by the
    central difference product at h = 2^-hexp (O(h^2) truncation, rounding about 2^-424 |s| / h, both far below the
    forward difference's 2^-210 products that the solves used): |F + J s| / |F| for `--items name=spec,...` (step_spec;
    a `~` difference gets |J (sA - sB)| / |F| only). Each step's meta state must be the start state's blob8. One record
    per item to OUTDIR/trueres.jsonl, written as it is done (#1222, Amendment 3)."""
    from octo_corrector import load_o
    from multidouble import od_axpy
    from raw_out import pop_allow, require_raw
    argv = list(argv)
    allow = pop_allow(argv)
    pos, o = opts(argv, dict(kf="23", kmax="", threads="8", hexp="140", central="1", items="", commit="", also=""))
    path, outdir = pos[0], pos[1]
    os.makedirs(outdir, exist_ok=True)
    log = os.path.join(outdir, "trueres.jsonl")
    require_raw(log, allow=allow)
    kf = int(o["kf"])
    z8, meta, _, s_tg = systems(path, kf, int(o["kmax"] or kf), int(o["threads"]))
    t0 = time.time()
    F8 = _o8(parts_n(s_tg.residual_s(list(z8)), 8))
    nF = maxabs(F8)
    state = blob8(z8)
    jv = Jvp(s_tg, z8, F8, hexp=int(o["hexp"]), central=o["central"] == "1")
    # --also f210,c210: the operators the solves used (forward or central at 2^-210), on each step's residual too: against
    # the solve's own |r|/|b| it shows the recurrence's drift, against the main product the operator's error
    also = {x: Jvp(s_tg, z8, F8, hexp=int(x[1:]), central=x[0] == "c") for x in o["also"].split(",") if x}
    print(f"trueres at {os.path.basename(path)}: D {meta['D_str']}, kfreeze {kf}, max|F| {nF!r}, state {state[:12]}, central "
          f"{o['central']}, h 2^-{o['hexp']}; first residual {time.time() - t0:.0f} s", flush=True)

    def load(f):
        d, m = load_step(f)
        if m.get("state") != state:
            raise SystemExit(f"{f}: the step was made at state {str(m['state'])[:12]}, not {state[:12]}")
        return d, m

    for item in [x for x in o["items"].split(",") if x]:
        name, spec = item.split("=", 1)
        fa, fb, fac = step_spec(spec)
        t1, n0 = time.time(), sum(j_.n for j_ in [jv, *also.values()])
        sa, ma = load(fa)
        s_ = scale_od(sa, fac)
        rec = dict(check="trueres", name=name, spec=spec, kf=kf, hexp=int(o["hexp"]), central=o["central"] == "1",
                   state=state, maxF=nF, factor=fac,
                   sha1=[hashlib.sha1(open(f, "rb").read()).hexdigest() for f in (fa, fb) if f],
                   step_meta={k: ma.get(k) for k in ("j", "res", "change", "central", "hexp", "pc_state", "pc_kfreeze", "dDelta")})
        if fb:
            sb, _ = load(fb)
            s_ = scale_od(_o8(od_axpy(-1.0, *parts_n(sb, 8), *parts_n(sa, 8))), fac)
            den = float(np.abs(parts_n(sa, 1)[0]).max())
            rec.update(kind="prod", dDelta=float(s_[0][-1]), smax_rel=float(np.abs(s_[0]).max()) / den)
        else:
            rec.update(kind="resid", dDelta=float(np.asarray(s_[0])[-1]))
        Js = jv(s_)
        n2 = lambda v: float(np.linalg.norm(np.asarray(v[0]) + np.asarray(v[1])))
        rec["jf"] = n2(Js) / n2(F8)
        if not fb:
            r = _o8(od_axpy(1.0, *parts_n(Js, 8), *parts_n(F8, 8)))
            rec.update(rho=rel_resid(F8, Js), rho_max=float(np.abs(np.asarray(r[0]) + np.asarray(r[1])).max()) / nF)
            for k, jx in also.items():
                rec[f"rho_{k}"] = rel_resid(F8, jx(s_))
        rec.update(residuals=sum(j_.n for j_ in [jv, *also.values()]) - n0, seconds=round(time.time() - t1, 1), load=os.getloadavg()[0],
                   utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()), commit=o["commit"])
        write(log, rec)
        print(f"  {name}: {rec['kind']} " + (f"rho {rec['rho']:.3e} (max-norm {rec['rho_max']:.3e}), " if not fb else "")
              + "".join(f"rho_{k} {rec['rho_' + k]:.3e}, " for k in also if not fb)
              + f"|J s|/|F| {rec['jf']:.6e}, dDelta {rec['dDelta']:.16e}, {rec['seconds']} s", flush=True)
    return 0


def main():
    cmd = sys.argv[1]
    return dict(jvpcheck=cmd_jvpcheck, probe=cmd_probe, compare=cmd_compare, dump=cmd_dump, bitcmp=cmd_bitcmp,
                jvpprec=cmd_jvpprec, cost=cmd_cost, trueres=cmd_trueres)[cmd](sys.argv[2:])


if __name__ == "__main__":
    sys.exit(main())
