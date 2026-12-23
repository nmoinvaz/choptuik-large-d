#!/usr/bin/env python3
"""omega_1 of the O(1/n) inner problem in multiprecision (notes/FIRST_ORDER.md section 3, #1326).

The selection at O(1/n) asks for the point x(eps) = x* + eps dx, eps = 1/n, where the M-harmonic jump g(x, eps) of the
first-order inner system vanishes: K dx = -J_n with K = dg/dx and J_n = dg/d eps at (x*, 0). first_order_hier.py solves
that in double precision with deflated directions. Here the system is integrated at 256 bits (certify_M's Taylor
stepper from the optimally truncated series), K and J_n are read from raw jumps, and the 6 x 6 solve is one shot.

The eps system (first_order_jet.py's q1 terms, written out for the M-model):
    xi^2 y' + i mu w xi y = [c s] - eps [c Om],      Om = s - xi s' - E s,   E = y^2/2
    xi^2 s' + i mu w xi s = [c xi y'] + [(cE + eps c Psi) y] - [c y],   Psi = s^2/2 - y xi y'
    xi c'                 = cE + eps [c Psi]
with the gauge c(0) = 1 - eps F^2 (c_1(0) = -g_1) and the profile correction K_1 = 0. eps is carried as a jet: the start
series is the generic recursion with eps terms (series_eps), and J_n is one extra variational column, forced by
db = d f / d eps along the unperturbed trajectory (forcing).

    python3 first_order_mp.py point --M=5 --p=A,wf,B3,C3,B5,C5 [--rho=0.12] [--xi1=RHO] [--prec=256] [--inttol=1e-32 --N=30] [--out=f.json]
        K, J_n, dx, omega_1 and Delta_1 = -2 pi omega_1 / omega*^2 at p
    python3 first_order_mp.py check --M=5 [--rho=0.12] [--mutate=drop|q1y|q1c|coupling|start]
        the known zero (solver/proof/certify_M.START, converged in multiprecision) against first_order_hier_M{M}_xi0.2.json:
        PASS (exit 0) iff omega_1 agrees to --tol (default 2e-3 relative) and dx to the same
    python3 first_order_mp.py collect --out=data/first_order_mp_second.csv --runs known:0.12:256:R/known_M3_rho012.json
            known:0.12:256:R/known_M5_rho012.json second:0.12:256:R/second_M3r_rho012.json second:0.2:256:R/second_M3r_rho020.json
            second:0.12:256:R/second_M5_rho012.json second:0.2:256:R/second_M5_rho020.json second:0.12:384:R/second_M5_rho012_p384.json
            second:0.10:256:S/slope7_r0.10.json second:0.09:256:S/slope7_r0.09.json
        the table; R is I1326-slope-dh610/runs and S is I1326-sprite-m7 in the raw-data repository
"""
import argparse
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PROOF = os.path.join(HERE, "..", "proof")
sys.path.insert(0, PROOF)

from flint import acb, arb, acb_mat, arb_mat, acb_series, ctx  # noqa: E402
import certify_M as CM  # noqa: E402
import certify_M_sys as CS  # noqa: E402
import certify_M_lohner as CL  # noqa: E402

MUTATE = set()          # drop (no 1/n source terms), q1y (y source sign), q1c (c source off), start (eps start column sign flipped)
STATE = {"flags": None}


# ---------------------------------------------------------------- the eps series (jets in eps, order 1)

def series_eps(Fh, w, J, M, eps, gauge=True):
    """coefficients d_j, s_j, g_j of CS.series_generic_M for the eps system; Fh, w, eps: acb_series (prec 2)"""
    odd, even = CS.harmonics(M)
    zero = acb_series([0], prec=2)
    one = acb_series([1], prec=2)
    I = CS.I
    sy = 0 if "drop" in MUTATE else (-1 if "q1y" in MUTATE else 1)
    sc = 0 if ("drop" in MUTATE or "q1c" in MUTATE) else 1

    def mul(X, Y, keep):
        out = {k: zero for k in keep}
        for i, xi in X.items():
            for j, yj in Y.items():
                if i + j in out:
                    out[i + j] = out[i + j] + xi * yj
        return out

    F2 = mul(Fh, Fh, even)
    g0 = {nu: (one if nu == 0 else zero) - (eps * F2[nu] if gauge else zero) for nu in even}
    gn = dict(g0)
    gn[0] = gn[0] - 1

    def ginv(rhs, space):
        x = dict(rhs)
        for _ in range(2):
            t = mul(gn, x, space)
            x = {k: rhs[k] - t[k] for k in space}
        return x

    d = [{mu: 2 * Fh[mu] for mu in odd}]
    sl, om = [], []
    g = [g0]
    e = [None]
    ce = [None]
    psi = [None]
    for j in range(J):
        R = {mu: (2 * j + 1 + I * mu * w) * d[j][mu] for mu in odd}
        for i in range(1, j + 1):
            t = mul(g[i], sl[j - i], odd)
            for mu in odd:
                R[mu] = R[mu] - t[mu]
        sj = ginv(R, odd)
        sl.append(sj)

        def om_k(k):
            out = {mu: -(2 * k + 1) * sl[k][mu] for mu in odd}
            for m in range(1, k + 1):
                t = mul(e[m], sl[k - m], odd)
                for mu in odd:
                    out[mu] = out[mu] - t[mu]
            return out
        if sy:
            om.append(om_k(j))
            Q = {mu: zero for mu in odd}
            for i in range(j + 1):
                t = mul(g[i], om[j - i], odd)
                for mu in odd:
                    Q[mu] = Q[mu] + t[mu]
            sl[j] = ginv({mu: R[mu] + sy * eps * Q[mu] for mu in odd}, odd)
            om[j] = om_k(j)
        m = j + 1
        em = {nu: zero for nu in even}
        for i in range(m):
            t = mul(d[i], d[m - 1 - i], even)
            for nu in even:
                em[nu] = em[nu] + t[nu] / 2
        e.append(em)
        cm = {nu: zero for nu in even}
        for i in range(m):
            t = mul(g[i], e[m - i], even)
            for nu in even:
                cm[nu] = cm[nu] + t[nu]
        pm = {nu: -2 * m * em[nu] for nu in even}
        for a in range(m - 1):
            t = mul(sl[a], sl[m - 2 - a], even)
            for nu in even:
                pm[nu] = pm[nu] + t[nu] / 2
        psi.append(pm)
        if sc:
            cp = {nu: zero for nu in even}
            for i in range(m):
                t = mul(g[i], psi[m - i], even)
                for nu in even:
                    cp[nu] = cp[nu] + t[nu]
            cm = {nu: cm[nu] + sc * eps * cp[nu] for nu in even}
        ce.append(cm)
        g.append({nu: cm[nu] / (2 * m) for nu in even})
        num = {mu: (2 * j + 2 + I * mu * w) * sl[j][mu] for mu in odd}
        for i in range(1, j + 2):
            t = mul(g[i], d[j + 1 - i], odd)
            for mu in odd:
                num[mu] = num[mu] - 2 * (j + 1 - i) * t[mu]
        for mm in range(1, j + 2):
            t = mul(ce[mm], d[j + 1 - mm], odd)
            for mu in odd:
                num[mu] = num[mu] - t[mu]
        d.append(ginv({mu: num[mu] / (2 * j + 2) for mu in odd}, odd))
    return d, sl, g


def eps_start(p, M, r0, phi0):
    """(values at xi0 from the generic series, d/d eps of the start state), both nd long, at the truncation CS.optimal_n"""
    n, smallest = CS.optimal_n([arb(x.mid()) for x in p], M, r0)
    xi0 = acb(arb(r0)) * CS.la.cexp(CS.I * arb(phi0))
    W = CS.W0()
    ctx.cap = 2
    pa = [acb_series([acb(x)], prec=2) for x in p]
    Fh = CS.profile(pa, M, acb_series([1], prec=2))
    w = acb_series([acb(W * p[1])], prec=2)
    eps = acb_series([0, 1], prec=2)
    d, sl, g = series_eps(Fh, w, n, M, eps)
    vj = CS.series_state(d, sl, g, acb_series([xi0], prec=2), n, M)
    c0, c1 = [], []
    for v in vj:
        cs = v.coeffs()
        c0.append(cs[0] if len(cs) > 0 else acb(0))
        c1.append(cs[1] if len(cs) > 1 else acb(0))
    if "start" in MUTATE:
        c1 = [-x for x in c1]
    return c0, c1, n, smallest


# ---------------------------------------------------------------- the forced column

def forcing(sys_, ctxv):
    """b = d f / d eps along the unperturbed trajectory, as (nd Taylor-coefficient lists in the leg parameter)"""
    cache, xs, ixs, dxs, zero = ctxv
    D, S, C, w, E, cE, dD = cache
    ODD, EVEN = sys_.OSET, sys_.ESET
    pr = CS.pr
    xi, ixi = xs, ixs
    ixi2 = ixi * ixi
    sg = -1 if "coupling" in CS.MUTATE else 1
    xdD = {m: xi * dD[m] for m in sys_.ODD}
    a, b, c = pr(C, xdD, sys_.ODD, zero), pr(cE, D, sys_.ODD, zero), pr(C, D, sys_.ODD, zero)
    r2 = {m: a[m] + sg * b[m] - c[m] for m in sys_.ODD}
    dS = {m: (r2[m] - CS.I * m * w * xi * S[m]) * ixi2 for m in sys_.ODD}
    sy = 0 if "drop" in MUTATE else (-1 if "q1y" in MUTATE else 1)
    sc = 0 if ("drop" in MUTATE or "q1c" in MUTATE) else 1
    ES = pr(E, S, sys_.ODD, zero)
    Om = {m: S[m] - xi * dS[m] - ES[m] for m in sys_.ODD}
    CO = pr(C, Om, sys_.ODD, zero)
    bD = {m: -sy * CO[m] * ixi2 for m in sys_.ODD}
    SS, DX = pr(S, S, sys_.EVEN, zero), pr(D, xdD, sys_.EVEN, zero)
    Psi = {v: SS[v] / 2 - DX[v] for v in sys_.EVEN}
    bcE = {v: sc * x for v, x in pr(C, Psi, sys_.EVEN, zero).items()}
    bC = {v: bcE[v] * ixi for v in sys_.EVEN}
    t1, t2 = pr(C, {m: xi * bD[m] for m in sys_.ODD}, sys_.ODD, zero), pr(bcE, D, sys_.ODD, zero)
    bS = {m: (t1[m] + sg * t2[m]) * ixi2 for m in sys_.ODD}
    return ([bD[m] for m in sys_.ODD] + [bS[m] for m in sys_.ODD] + [bC[v] for v in sys_.EVEN])


_taylor_V_cols = CL.taylor_V_cols


def taylor_V_forced(sys_, ctxv, N, W0m, with_A0=False):
    """CL.taylor_V_cols with the last column of W inhomogeneous: W' = A W + b e_last"""
    cache, xs, ixs, dxs, zero = ctxv
    L = N + 1
    ctx.cap = L
    n, nd = sys_.n, sys_.nd
    Acols = []
    for j in range(n):
        F = sys_.lin_unit(cache, j, xs, ixs, zero)
        Acols.append([(F[i] * dxs).coeffs() for i in range(nd)])
    Ak = []
    for k in range(N + 1):
        Mk = acb_mat(n, n)
        for j in range(n):
            col = Acols[j]
            for i in range(nd):
                cs = col[i]
                if k < len(cs):
                    Mk[i, j] = cs[k]
        Ak.append(Mk)
    bs = [(f * dxs).coeffs() for f in forcing(sys_, ctxv)]
    m = W0m.ncols()
    Wk = [W0m]
    for k in range(N):
        acc = Ak[k] * Wk[0]
        for j in range(1, k + 1):
            acc = acc + Ak[k - j] * Wk[j]
        for i in range(nd):
            if k < len(bs[i]):
                acc[i, m - 1] = acc[i, m - 1] + bs[i][k]
        Wk.append(acc * acb(arb(1) / (k + 1)))
    if with_A0:
        A0 = max(sum(float(abs(Ak[0][i, j]).mid()) for j in range(n)) for i in range(n)) + 1e-300
        return Wk, A0
    return Wk


# ---------------------------------------------------------------- K, J_n and the selection

def evaluate(M, pstr, log=None):
    """K (m x m), J_n (m), g (m) at p, raw jump units"""
    CM.PREC = int(os.environ.get("CERTIFY_M_PREC", CM.PREC))
    ctx.prec = CM.PREC
    s = CS.SysM(M)
    p = CM.exact_p(pstr)
    m = M + 1
    path = CM.path_for(M)
    old = os.environ.get("CERTIFY_M_START")
    os.environ["CERTIFY_M_START"] = "placeholder"
    dirs = [[arb(1) if i == k else arb(0) for i in range(m)] for k in range(m)]
    vals, ders, _, _ = CM.start_data(M, p, dirs)
    if old is None:
        del os.environ["CERTIFY_M_START"]
    else:
        os.environ["CERTIFY_M_START"] = old
    ctx.prec = CM.PREC
    W0 = CS.W0()
    cols = [list(ders[k]) + [acb(W0 if k == 1 else 0)] for k in range(m)]
    v0, v1, ntr, small = eps_start(p, M, path[0], path[1])
    gap = max(float(abs(a - b).mid()) for a, b in zip(v0, vals))
    ctx.prec = CM.PREC
    cols.append(list(v1) + [acb(0)])
    CL.taylor_V_cols = taylor_V_forced
    try:
        y, Wm, steps, _ = CL.numerics_run(s, vals, W0 * p[1], cols, path, N=CM.NUM_N, tol=CM.NUM_TOL, log=log,
                                          with_legs=True)
    finally:
        CL.taylor_V_cols = _taylor_V_cols
    ell = CM.jump_rows(s)
    n = s.n
    z = arb_mat([[y[i].real] for i in range(n)] + [[y[i].imag] for i in range(n)])
    Z = arb_mat(2 * n, m + 1)
    for i in range(n):
        for j in range(m + 1):
            Z[i, j], Z[n + i, j] = Wm[i, j].real, Wm[i, j].imag
    gv, Dv = ell * z, ell * Z
    K = [[arb(Dv[i, j].mid()) for j in range(m)] for i in range(m)]
    Jn = [arb(Dv[i, m].mid()) for i in range(m)]
    g = [arb(gv[i, 0].mid()) for i in range(m)]
    info = {"steps": steps, "start_n": ntr, "start_smallest": small, "start_base_gap": gap,
            "path": [str(x) for x in path], "prec": CM.PREC, "tol": CM.NUM_TOL, "N": CM.NUM_N}
    return p, K, Jn, g, info


def select(p, K, Jn):
    """dx from K dx = -J_n at 768 bits; omega_1 = w_inf dx[1]; Delta_1 = -2 pi omega_1 / omega*^2"""
    old = ctx.prec
    ctx.prec = CM.KPREC
    m = len(Jn)
    Km = arb_mat([[K[i][j] for j in range(m)] for i in range(m)])
    rhs = arb_mat([[-Jn[i]] for i in range(m)])
    dx = Km.solve(rhs)
    dxl = [dx[i, 0] for i in range(m)]
    W0 = CS.W0()
    w1 = W0 * dxl[1]
    wstar = W0 * p[1]
    delta1 = -2 * arb.pi() * w1 / (wstar * wstar)
    res = Km * dx - rhs
    resn = max(abs(float(res[i, 0].mid())) for i in range(m))
    ctx.prec = old
    return dxl, w1, delta1, resn


def parse_p(s):
    return [x.strip() for x in s.split(",")]


def report(M, pstr, log=None, out=None):
    t0 = time.time()
    p, K, Jn, g, info = evaluate(M, pstr, log)
    dx, w1, d1, resn = select(p, K, Jn)
    rec = {"M": M, "p": pstr, "info": info, "omega1": w1.str(30, radius=False), "delta1": d1.str(30, radius=False),
           "omega_star": (CS.W0() * p[1]).str(30, radius=False), "dx": [x.str(30, radius=False) for x in dx],
           "g_max": float(max(abs(float(x.mid())) for x in g)), "Jn": [float(x.mid()) for x in Jn],
           "K_max": float(max(abs(float(K[i][j].mid())) for i in range(M + 1) for j in range(M + 1))),
           "solve_residual": resn, "seconds": time.time() - t0, "mutate": sorted(MUTATE | CS.MUTATE)}
    print(f"M {M}: omega_1 {rec['omega1']}  Delta_1 {rec['delta1']}  max|g| {rec['g_max']:.2e}  "
          f"start gap {info['start_base_gap']:.1e}  [{rec['seconds']:.0f} s]", flush=True)
    if out:
        os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
        with open(out, "w") as fh:
            json.dump(rec, fh, indent=1)
    return rec


def collect(out, runs):
    """CSV of run records: each --runs entry is zero:rho:prec:file (file a `point` or `check` record)."""
    rows = ["zero,M,rho,prec_bits,omega1,delta1,omega_star,max_abs_g,seconds"]
    for r in runs:
        zero, rho, prec, f = r.split(":", 3)
        d = json.load(open(f))
        rows.append(",".join([zero, str(d["M"]), rho, prec, d["omega1"], d["delta1"], d["omega_star"],
                              f"{d['g_max']:.3g}", f"{d['seconds']:.0f}"]))
    with open(out, "w") as fh:
        fh.write("\n".join(rows) + "\n")
    return 0


KNOWN = {3: "first_order_hier_M3_xi0.2.json", 5: "first_order_hier_M5_xi0.2.json"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["point", "check", "collect"])
    ap.add_argument("--M", type=int, default=5)
    ap.add_argument("--p")
    ap.add_argument("--rho", default=None)
    ap.add_argument("--xi1", default=None)
    ap.add_argument("--prec", type=int, default=None)
    ap.add_argument("--inttol", type=float, default=None)
    ap.add_argument("--N", type=int, default=None)
    ap.add_argument("--mutate", default=None)
    ap.add_argument("--tol", type=float, default=2e-3)
    ap.add_argument("--out")
    ap.add_argument("--log")
    ap.add_argument("--runs", nargs="*", default=[])
    a, rest = ap.parse_known_args()
    if a.cmd == "collect":
        return collect(a.out, a.runs)
    if rest:
        ap.error(f"unrecognized arguments: {' '.join(rest)}")
    if a.rho:
        os.environ["CERTIFY_M_RHO"] = a.rho
        os.environ["CERTIFY_M_XI1"] = a.xi1 or a.rho
    if a.inttol:
        CM.NUM_TOL = a.inttol
    if a.N:
        CM.NUM_N = a.N
    if a.prec:
        os.environ["CERTIFY_M_PREC"] = str(a.prec)
    if a.mutate:
        if a.mutate == "coupling":
            CS.MUTATE.add("coupling")
        else:
            MUTATE.add(a.mutate)
    if a.cmd == "point":
        report(a.M, parse_p(a.p), a.log, a.out)
        return 0
    ref = json.load(open(os.path.join(HERE, "data", KNOWN[a.M])))
    pstr = parse_p(a.p) if a.p else CM.START[a.M]
    rec = report(a.M, pstr, a.log, a.out)
    w1 = float(rec["omega1"])
    ok = abs(w1 - ref["omega1"]) <= a.tol * abs(ref["omega1"])
    dx = [float(x) for x in rec["dx"]]
    rd = max(abs(x - y) for x, y in zip(dx, ref["dx"])) / max(abs(y) for y in ref["dx"])
    ok = ok and rd <= a.tol
    print(f"stored omega_1 {ref['omega1']:.6f}: relative difference {abs(w1 - ref['omega1']) / abs(ref['omega1']):.2e}; "
          f"dx max relative difference {rd:.2e}; {'PASS' if ok else 'FAIL'} (bar {a.tol:g})")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
