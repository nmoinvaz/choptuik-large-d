#!/usr/bin/env python3
"""Numeric checks for proof/B3_hyps.md (#364): the named hypotheses of Theorem B(3), one subcommand per row.

    sym     H9: the reflection sigma(Y)_mu = conj(Y_-mu) at M = 3.
            S1 the exact model (f_eps, f_0 of b5_system.py) commutes with Y(z) -> sigma(Y(zbar)) at random complex states;
            S2 the secant matrix at a real z, with Y- = sigma Y+ and the segment between them, commutes with sigma;
            S3 the formal series at A(3)'s centre is fixed by sigma (and not by -sigma on the odd fields);
            S4 the label generator G is sigma-symmetric, its eigenvalues come in conjugate pairs, and the stored k-frame matrix
               raw_mid = V (I + R) V^-1 of j1_close_M3_flow_<u>.json has M = raw - I with M[-a,-b] = conj M[a,b]
            python3 b3_hyps_check.py sym [--flow=j1_close_M3_flow_0.00855.json] [--box=data/A_M_box_M3_1e-10.json]
    Mutations (exit 1 = caught, 3 = not caught): --mutate=noreflect (sigma without mu -> -mu: S1, S2 fail), --mutate=sign
    (-sigma on the odd fields as the lower sum: S3 fails), --mutate=entry (one stored entry of I + R times 1.001: S4 fails)

Needs python-flint 0.9.0, mpmath, numpy, scipy. No 80-bit longdouble. Run from solver/proof.
"""
import json
import os
import random
import sys

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPTS.get("mutate")
M = 3


def verdict(ok, msg):
    print(("PASS " if ok else "FAIL ") + msg)
    return ok


# ----------------------------------------------------------------------------------------------------------------------
# H9
# ----------------------------------------------------------------------------------------------------------------------
def refl(X):
    """sigma on a dict harmonic -> value: sigma(X)_mu = conj(X_-mu); the mutation drops mu -> -mu"""
    if MUT == "noreflect":
        return {m: mp.conj(v) for m, v in X.items()}
    return {m: mp.conj(X[-m]) for m in X}


def dist(X, Y):
    return max(abs(X[m] - Y[m]) for m in X)


def sym_model(npts=6):
    """S1: f(sigma Y, zbar) = sigma f(Y, z) for the exact model f_eps and its inner limit f_0"""
    import b5_system as BS
    BS.set_M(M)
    ODD, EVEN = BS.ODD, BS.EVEN
    mp.mp.dps = 50
    rnd = random.Random(7)
    cr = lambda: mp.mpc(rnd.uniform(-1, 1), rnd.uniform(-1, 1))
    worst = mp.mpf(0)
    for _ in range(npts):
        z = mp.mpc(rnd.uniform(0.002, 0.03), rnd.uniform(-0.01, 0.01))
        w = mp.mpf(rnd.uniform(1, 4))
        eps = mp.mpf(rnd.uniform(1e-6, 1e-4))
        P = {m: 2 * cr() for m in ODD}
        Phi = {m: z * cr() for m in ODD}
        C = {k: (1 if k == 0 else 0) + z * cr() for k in EVEN}
        vt = {k: cr() for k in EVEN}
        zb = mp.conj(z)
        for name, fn in (("f_eps", lambda mdl, *a: mdl.f_eps(*a)), ("f_0", lambda mdl, *a: mdl.f_0(*a))):
            mdl = BS.Model(w, eps if name == "f_eps" else 0, mp)
            a = fn(mdl, z, P, Phi, C, vt)
            b = fn(mdl, zb, refl(P), refl(Phi), refl(C), refl(vt))
            for i in range(4 if name == "f_eps" else 3):
                worst = max(worst, dist(b[i], refl(a[i])))
    return worst


def sym_secant():
    """S2: at a real z, Y- = sigma Y+, the secant matrix A = int_0^1 Df_0(Y- + s psi) ds (psi = Y+ - Y-, 12 Gauss-Legendre nodes, a
    symmetric rule; Df_0 by central differences) commutes with sigma: A[i,j] = conj A[pi i, pi j]"""
    import b5_system as BS
    BS.set_M(M)
    ODD, EVEN = BS.ODD, BS.EVEN
    mp.mp.dps = 60
    rnd = random.Random(11)
    cr = lambda: mp.mpc(rnd.uniform(-1, 1), rnd.uniform(-1, 1))
    z = mp.mpf("0.012")
    w = mp.mpf("2.3")
    mdl = BS.Model(w, 0, mp)
    idx = [("P", m) for m in ODD] + [("F", m) for m in ODD] + [("C", k) for k in EVEN]

    def pack(Y):
        return [Y[a][m] for a, m in idx]

    def unpack(v):
        Y = {"P": {}, "F": {}, "C": {}}
        for (a, m), x in zip(idx, v):
            Y[a][m] = x
        return Y

    def sig(v):
        Y = unpack(v)
        return pack({a: refl(Y[a]) for a in Y})

    perm = {i: idx.index((a, -m)) for i, (a, m) in enumerate(idx)} if MUT != "noreflect" else {i: i for i in range(len(idx))}

    def rhs(v):
        Y = unpack(v)
        dP, dPhi, dC, _ = mdl.f_0(z, Y["P"], Y["F"], Y["C"], {k: 0 for k in EVEN})
        return pack({"P": dP, "F": dPhi, "C": dC})

    def jac(v):
        n = len(v)
        h = mp.mpf(10) ** -20
        J = mp.zeros(n, n)
        for j in range(n):
            vp, vm = list(v), list(v)
            vp[j] += h
            vm[j] -= h
            fp, fm = rhs(vp), rhs(vm)
            for i in range(n):
                J[i, j] = (fp[i] - fm[i]) / (2 * h)
        return J

    yp = [2 * cr() for _ in ODD] + [z * cr() for _ in ODD] + [(1 if k == 0 else 0) + z * cr() for k in EVEN]
    ym = sig(yp)
    psi = [a - b for a, b in zip(yp, ym)]
    xs, ws = np.polynomial.legendre.leggauss(12)
    A = mp.zeros(len(idx), len(idx))
    for x, wt in zip(xs, ws):
        s = (mp.mpf(float(x)) + 1) / 2
        s = mp.mpf(x.item()) * 0 + (mp.mpf(1) + mp.mpf(str(x))) / 2
        A += jac([a + s * b for a, b in zip(ym, psi)]) * (mp.mpf(str(wt)) / 2)
    worst = max(abs(A[i, j] - mp.conj(A[perm[i], perm[j]])) for i in range(len(idx)) for j in range(len(idx)))
    return worst / max(abs(A[i, j]) for i in range(len(idx)) for j in range(len(idx)))


def sym_series(box):
    """S3: the formal series of the M = 3 system at A(3)'s centre has sigma-symmetric coefficients; -sigma on the odd fields does not"""
    from flint import acb, arb, ctx
    import certify_M_sys as CS
    ctx.prec = 300
    bx = json.load(open(box))
    p = [arb(s) for s in bx["p"]]
    w = CS.W0() * p[1]
    Fh = CS.profile([acb(x) for x in p], M, acb(1))
    d, sl, g = CS.series_generic_M(Fh, w, 14, M)
    sgn = -1 if MUT == "sign" else 1
    cj = lambda x: x.conjugate() if hasattr(x, "conjugate") else x
    worst = arb(0)
    for j in range(len(d)):
        for mu in d[j]:
            worst = max(worst, abs(d[j][mu] - sgn * cj(d[j][-mu])).upper())
    for j in range(len(sl)):
        for mu in sl[j]:
            worst = max(worst, abs(sl[j][mu] - sgn * cj(sl[j][-mu])).upper())
    for j in range(len(g)):
        for nu in g[j]:
            worst = max(worst, abs(g[j][nu] - cj(g[j][-nu])).upper())
    scale = max(abs(d[j][mu]).upper() for j in range(len(d)) for mu in d[j])
    return float(worst), float(scale)


def generator_np(p, w):
    """G = Ct0 - (3/2 + i a w) at M = 3, with Ct0 = [P0 P0]/4 and P0 = 2F (b7_M3_check.generator), as a numpy array in the order (-3,-1,1,3)"""
    odd = [-3, -1, 1, 3]
    A, B3, C3 = p[0], p[2], p[3]
    P0 = {1: -1j * A, -1: 1j * A, 3: -1j * B3 + C3, -3: 1j * B3 + C3}   # the product is projected on |nu| <= M + 1
    E = {}
    for a in odd:
        for b in odd:
            E[a + b] = E.get(a + b, 0) + P0[a] * P0[b]
    G = np.zeros((4, 4), complex)
    for i, a in enumerate(odd):
        for j, b in enumerate(odd):
            G[i, j] = (E.get(a - b, 0) / 4 if abs(a - b) <= M + 1 else 0) - ((1.5 + 1j * a * w) if a == b else 0)
    return G


def sym_label(box, flow_path):
    """S4: sigma-symmetry of G, of its spectrum, and of M = V R V^-1 from the stored flow matrix"""
    bx = json.load(open(box))
    p = [float(mp.mpf(s)) for s in bx["p"]]
    w = 2 * np.pi / 1.64389375 * p[1]
    G = generator_np(p, w)
    J = np.eye(4)[::-1]                                   # harmonic reversal a -> -a
    symG = np.abs(G - J @ G.conj() @ J).max()
    ev, Vr = np.linalg.eig(G)
    flow = json.load(open(flow_path))
    lam = [complex(float(mp.mpf(a.strip("[]").split("+/-")[0])), float(mp.mpf(b.strip("[]").split("+/-")[0]))) for a, b in flow["lam"]]
    order = [int(np.argmin(abs(ev - l))) for l in lam]
    V = Vr[:, order]
    V = V / np.linalg.norm(V, axis=0)
    pairs = max(abs(sorted(ev, key=lambda x: (round(x.real, 6), x.imag))[i] - np.conj(sorted(ev, key=lambda x: (round(x.real, 6), -x.imag))[i])) for i in range(4)) if False else None
    lamres = max(min(abs(ev - np.conj(l))) for l in ev)
    IR = np.array([[complex(*flow["IR_mid"][i][j]) for j in range(4)] for i in range(4)])
    raw = np.array([[complex(*flow["raw_mid"][i][j]) for j in range(4)] for i in range(4)])
    if MUT == "entry":
        raw[0, 1] *= 1.001
    Mm = raw - np.eye(4)                                  # k-frame matrix M_f, frame-free
    resid = np.abs(Mm - J @ Mm.conj() @ J).max()
    rows = np.abs(Mm).sum(axis=1)
    return symG, lamres, resid, float(np.abs(Mm).max()), rows


def cmd_sym():
    box = OPTS.get("box", os.path.join(HERE, "data", "A_M_box_M3_1e-10.json"))
    flow = OPTS.get("flow", os.path.join(HERE, "j1_close_M3_flow_0.00855.json"))
    ok = True
    w1 = sym_model()
    ok &= verdict(w1 < mp.mpf(10) ** -40, f"S1 model f_eps, f_0 commute with sigma: worst {mp.nstr(w1, 3)}")
    w2 = sym_secant()
    ok &= verdict(w2 < mp.mpf(10) ** -25, f"S2 secant matrix on a real z commutes with sigma: worst relative {mp.nstr(w2, 3)}")
    w3, sc = sym_series(box)
    ok &= verdict(w3 < 1e-70 * max(sc, 1), f"S3 formal series (14 terms) fixed by sigma: worst {w3:.2e} of scale {sc:.2e}")
    g, lr, rs, mx, rows = sym_label(box, flow)
    ok &= verdict(g < 1e-14, f"S4a G[-a,-b] = conj G[a,b]: {g:.2e}")
    ok &= verdict(lr < 1e-9, f"S4b spectrum closed under conjugation: {lr:.2e}")
    ok &= verdict(rs < 1e-12, f"S4c stored raw_mid - I = M_f has M[-a,-b] = conj M[a,b]: residual {rs:.2e} of max|M| {mx:.2f}")
    ok &= verdict(abs(rows[3] - 0.7586) < 5e-4 and abs(rows[2] - 0.2956) < 5e-4,
                  f"S4d rows of |M_f| for nu = 1, 3: {rows[2]:.4f}, {rows[3]:.4f} (B7_M3_review.md 2: 0.2956, 0.7586)")
    return 0 if ok else 1


# ----------------------------------------------------------------------------------------------------------------------
# H10
# ----------------------------------------------------------------------------------------------------------------------
def lt_inverse_norm(Mball, t, tag=None):
    """Upper bound (arb) of ||L_t^-1|| for L_t: x -> [(I + t M) k]_+ on antisymmetric k, x = k_+ in C^2, with M an acb_mat in the order
    (-3, -1, 1, 3) and t an arb ball. L_t x = A x + B conj(x); its inverse is read from the 4 x 4 complex matrix [[A, B], [conj B, conj A]]
    acting on (x, conj x). The norm is that of x -> A' x + B' conj(x) for |x|_inf = max_j |x_j|: max_i sum_j (|A'_ij| + |B'_ij|)."""
    from flint import acb, acb_mat, arb
    Bm = acb_mat(4, 4)
    for i in range(4):
        for j in range(4):
            Bm[i, j] = acb(1 if i == j else 0) + Mball[i, j] * t
    A = [[Bm[2 + i, 2 + j] for j in range(2)] for i in range(2)]
    Bc = [[-Bm[2 + i, 1 - j] for j in range(2)] for i in range(2)]
    big = acb_mat(4, 4)
    for i in range(2):
        for j in range(2):
            big[i, j] = A[i][j]
            big[i, 2 + j] = Bc[i][j]
            big[2 + i, j] = Bc[i][j].conjugate()
            big[2 + i, 2 + j] = A[i][j].conjugate()
    inv = big.inv()
    return max((sum((abs(inv[i, j]).upper() + abs(inv[i, 2 + j]).upper() for j in range(2)), arb(0)) for i in range(2)), key=lambda a: a.upper())


def sigma_min_ball(Mball, nt=200):
    """1 / max over t in [0, 1] of the upper bound of ||L_t^-1||, with t running over nt closed intervals (the ball inverse of the
    matrix with t an interval encloses it for every t in the interval)"""
    from flint import arb
    worst = arb(0)
    for k in range(nt):
        t = arb((2 * k + 1) / (2.0 * nt), 1 / (2.0 * nt))
        v = lt_inverse_norm(Mball, t)
        worst = v if v.upper() > worst.upper() else worst
    return 1 / worst.upper(), worst.upper()


def sigma_brute(Mmid, ts, trials=4000):
    """float64 upper bound of 1 / ||L_t^-1|| by a search over x with |x|_inf = 1: min |L_t x|_inf (random starts, Nelder-Mead on the phases and the
    ratio of moduli)"""
    from scipy.optimize import minimize
    rng = np.random.default_rng(5)
    out = []
    for t in ts:
        Bm = np.eye(4) + t * Mmid

        def f(v):
            x1 = np.exp(1j * v[0])
            x2 = v[2] * np.exp(1j * v[1])
            if abs(v[2]) > 1:
                return 10.0
            k = np.array([-np.conj(x2), -np.conj(x1), x1, x2])
            return float(np.abs((Bm @ k)[2:]).max())
        best = 10.0
        for _ in range(60):
            r = minimize(f, [rng.uniform(0, 6.3), rng.uniform(0, 6.3), rng.uniform(0, 1)], method="Nelder-Mead", options=dict(xatol=1e-10, fatol=1e-12))
            best = min(best, r.fun)
            x = [rng.uniform(0, 6.3), rng.uniform(0, 6.3), 1.0]
        # the other branch: |x2| = 1 and |x1| <= 1 (the search above fixes |x1| = 1)
        def g(v):
            x2 = np.exp(1j * v[0])
            x1 = v[2] * np.exp(1j * v[1])
            if abs(v[2]) > 1:
                return 10.0
            k = np.array([-np.conj(x2), -np.conj(x1), x1, x2])
            return float(np.abs((Bm @ k)[2:]).max())
        for _ in range(60):
            r = minimize(g, [rng.uniform(0, 6.3), rng.uniform(0, 6.3), rng.uniform(0, 1)], method="Nelder-Mead", options=dict(xatol=1e-10, fatol=1e-12))
            best = min(best, r.fun)
        out.append(best)
    return out


def lt_float(Mmid, t):
    """float64 (A', B') of the inverse real-linear map of L_t, from the 4 x 4 complex matrix [[A, B], [conj B, conj A]]"""
    Bm = np.eye(4) + t * Mmid
    A = Bm[2:, 2:]
    Bc = -Bm[2:, [1, 0]]
    big = np.block([[A, Bc], [Bc.conj(), A.conj()]])
    inv = np.linalg.inv(big)
    return inv[:2, :2], inv[:2, 2:]


def sigma_true(Mmid, t):
    """1 / ||L_t^-1|| with the true operator norm: for x_i = sum_j (A'_ij y_j + B'_ij conj y_j), |y_j| <= 1, the supremum of |x_i| is
    max over theta of sum_j |A'_ij + e^{2 i theta} conj(B'_ij)| (the support function of a sum of ellipses); the sum of the
    semi-axes sum_j (|A'_ij| + |B'_ij|) used by lt_inverse_norm is its upper bound, equal only when the major axes are parallel"""
    A, B = lt_float(Mmid, t)
    th = np.linspace(0, np.pi, 20001)
    nrm = 0.0
    for i in range(2):
        tot = sum(np.abs(A[i, j] + np.exp(2j * th) * np.conj(B[i, j])) for j in range(2))
        nrm = max(nrm, float(tot.max()))
    return 1 / nrm


def planted_sigma():
    """the norm formula against brute force on random 4 x 4 matrices (no stored data): 1 / ||L^-1|| from lt_inverse_norm equals the minimum of |L x|_inf over
    |x|_inf = 1, to the search's accuracy, and never exceeds it"""
    from flint import acb, acb_mat, arb, ctx
    ctx.prec = 200
    rng = np.random.default_rng(1)
    worst_gap, worst_below, cons = 0.0, 0.0, 0.0
    for _ in range(4):
        Mm = 0.35 * (rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)))
        Mb = acb_mat([[acb(float(Mm[i, j].real), float(Mm[i, j].imag)) for j in range(4)] for i in range(4)])
        ex = float(1 / lt_inverse_norm(Mb, arb(1)).upper())
        tr = sigma_true(Mm, 1.0)
        br = sigma_brute(Mm, [1.0])[0]
        worst_gap = max(worst_gap, br - tr)
        worst_below = max(worst_below, ex - tr, tr - br)
        cons = max(cons, tr - ex) if "cons" in dir() else tr - ex
    return worst_gap, worst_below, cons


def cmd_sigma():
    from flint import acb, acb_mat, arb, ctx
    ctx.prec = 200
    flow = json.load(open(OPTS.get("flow", os.path.join(HERE, "j1_close_M3_flow_0.00855.json"))))
    eps = json.load(open(OPTS.get("eps", os.path.join(HERE, "j1_close_M3_eps.json"))))
    res = json.load(open(OPTS.get("res", os.path.join(HERE, "b7_M3_result_Tustar.json"))))
    box = json.load(open(OPTS.get("box", os.path.join(HERE, "data", "A_M_box_M3_1e-10.json"))))
    ok = True
    gap, below, cons = planted_sigma()
    ok &= verdict(below < 1e-9 and gap < 1e-4 and cons > 0, f"P1 planted, 4 random matrices: brute force - true sigma <= {gap:.1e}, the semi-axis sum below the true sigma by up to {cons:.1e} (it must not exceed it: {below:.1e})")
    Mb = acb_mat(4, 4)
    for i in range(4):
        for j in range(4):
            re, im = flow["raw_mid"][i][j]
            r = flow["raw_rad"][i][j]
            Mb[i, j] = acb(arb(re, r), arb(im, r)) - (1 if i == j else 0)
    if MUT == "entry":
        Mb[3, 2] = -Mb[3, 2]
    smin, nrm = sigma_min_ball(Mb, int(OPTS.get("nt", "200")))
    ok &= verdict(float(smin) > 0.806, f"P2 sigma_min over t in [0, 1] in balls (200 intervals): {float(smin):.5f} >= 0.806 (review: 0.806 balls, 0.813 float64)")
    mid = np.array([[complex(*flow["raw_mid"][i][j]) for j in range(4)] for i in range(4)]) - np.eye(4)
    ts = [0.0, 0.25, 0.5, 0.75, 1.0]
    br = sigma_brute(mid, ts)
    ex = [float(1 / lt_inverse_norm(Mb, arb(t)).upper()) for t in ts]
    tr = [sigma_true(mid, t) for t in ts]
    ok &= verdict(all(b - e > -1e-6 for b, e in zip(br, ex)) and all(e <= x + 1e-9 for e, x in zip(ex, tr)) and max(b - x for b, x in zip(br, tr)) < 1e-4,
                  "P3 sigma_t at t = 0, .25, .5, .75, 1: balls (semi-axis sum) / true norm / search: " + ", ".join(f"{e:.5f}/{x:.5f}/{b:.5f}" for e, x, b in zip(ex, tr, br)))
    print(f"   true sigma_min over a fine t grid (float64): {min(sigma_true(mid, k / 400) for k in range(401)):.5f}")
    # mu = ||V|| eps_L ||V^-1|| and the frame
    p = [arb(s) for s in box["p"]]
    w = 2 * arb.pi() / arb("1.64389375") * p[1]
    Ac, B3, C3 = p[0], p[2], p[3]
    I_ = acb(0, 1)
    P0 = {1: -I_ * Ac, -1: I_ * Ac, 3: -I_ * B3 + C3, -3: I_ * B3 + C3}
    E = {}
    for a in (-3, -1, 1, 3):
        for b in (-3, -1, 1, 3):
            E[a + b] = E.get(a + b, acb(0)) + P0[a] * P0[b]
    odd = [-3, -1, 1, 3]
    G = acb_mat(4, 4)
    for i, a in enumerate(odd):
        for j, b in enumerate(odd):
            G[i, j] = (E.get(a - b, acb(0)) / 4 if abs(a - b) <= M + 1 else acb(0)) - ((acb(3) / 2 + I_ * a * w) if a == b else acb(0))
    ev, Rm = G.eig(right=True, algorithm="rump")
    cols = [[Rm[r, j] for r in range(4)] for j in range(4)]
    V = acb_mat([[cols[j][r] / arb(sum((abs(c) ** 2 for c in cols[j]), arb(0))).sqrt() for j in range(4)] for r in range(4)])
    Vi = V.inv()
    nV = max(sum((abs(V[i, j]).upper() for j in range(4)), arb(0)) for i in range(4)).upper()
    nVp = max(sum((abs(V[i, j]).upper() for j in range(4)), arb(0)) for i in (2, 3)).upper()
    nVi = max(sum((abs(Vi[i, j]).upper() for j in range(4)), arb(0)) for i in range(4)).upper()
    epsL = float(list(eps["rows"].values())[0]["epsL"]) * (0.0 if MUT == "tail" else 1.0)
    mu = nV * epsL * nVi
    ok &= verdict(0 <= res["nV"] - float(nV) < 1e-7 and 0 <= res["nVi"] - float(nVi) < 1e-7, f"P4 ||V|| = {float(nV):.9f}, ||V^-1|| = {float(nVi):.9f} (records {res['nV']:.9f}, {res['nVi']:.9f}); ||V_+|| = {float(nVp):.6f}")
    # the degree test: n >= C_E ||V_+|| N_l ||V^-1|| / ((1 - mu) sigma_min m_d)
    import math
    cl = lambda x: float(x)
    dstart = flow["wP_at_z1"] * list(eps["rows"].values())[0]["sP"] + flow["Xi_at_z1"] * list(eps["rows"].values())[0]["sC"]
    dslow = (flow["Sigma"] + epsL * (1 + flow["Sigma"])) * dstart * (1 + epsL) * cl(nV) * cl(nVi)    # slow start of the fast-type solution at z_s
    print(f"   slow-start term of the exact R~ (not in the flow's matrix): d_start = {dstart:.3e}, in the k frame {dslow:.2e}")
    lnn = res["lnCE"] + math.log(cl(nV)) + math.log(res["Nl"]) + math.log(cl(nVi)) - math.log((1 - cl(mu)) * cl(smin) - dslow) - math.log(res["mbd"])
    lnn_p = lnn + math.log(cl(nVp)) - math.log(cl(nV))
    print(f"   mu = {float(mu):.5f}, (1 - mu) sigma_min = {(1 - float(mu)) * float(smin):.5f}; ln n0 (degree) = {lnn:.3f} with ||V||, {lnn_p:.3f} with ||V_+||; the review's 101.55 / 101.65")
    ok &= verdict(lnn > 101.5 and lnn < 102.5, f"P5 ln n0 with the tail and the exact constant: {lnn:.3f}, inside (101.5, 102.5)")
    print(f"   Q: ln n0 of b7_M3.py's test (row sum, flow only, rho_R = {res['rho_Rk']:.4f}): {res['lnCE'] + math.log(cl(nV)) + math.log(res['Nl']) + math.log(cl(nVi)) - math.log(1 - res['rho_Rk']) - math.log(res['mbd']):.3f}")
    return 0 if ok else 1


def main():
    cmds = {"sym": cmd_sym, "sigma": cmd_sigma}
    if not POS or POS[0] not in cmds:
        print(__doc__)
        return 2
    rc = cmds[POS[0]]()
    if MUT:
        print(f"MUTATION {MUT}: {'caught' if rc == 1 else 'NOT caught'}")
        return 1 if rc == 1 else 3
    return rc


if __name__ == "__main__":
    sys.exit(main())
