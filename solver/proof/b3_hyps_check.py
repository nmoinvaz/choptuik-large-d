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

    sigma   H10: sigma_min = min over t in [0, 1] of 1 / ||L_t^-1||, L_t: k_+ -> [(I + t M_f) k]_+ on antisymmetric k, in balls (the inverse of the 4 x 4 complex
            matrix [[A, B], [conj B, conj A]], t an interval), against the true norm (theta maximum) and a brute-force search, then ln n0 of the degree test
            python3 b3_hyps_check.py sigma [--ell=ell.json]      mutations: entry (a wrong matrix entry), tail (epsilon_L = 0)
    s1      H7: (S1)'s n1 at M = 3, the weighted crude Groenwall on lemma S(3)'s cells for the three stages of the chain at ln n = 100
            python3 b3_hyps_check.py s1 [--nth=96 --nr=6 --json=f --planted=0]      mutations: stiff, ball (--planted=0 integrates the variational flow, 5 min)
    ell     H8: the rest of l~ from Lemma L's integral formulas against b7_M3.py's bridge      python3 b3_hyps_check.py ell [--json=f]      mutation: rho
    delta   H4: A4 (delta(ln n) <= delta_ref from ln n = 66) and A2 (the conversion of lemma S's eta)      mutations: dphi, kphi
Exit 0 = every check passes; 1 = a check fails (with --mutate, 1 = caught, 3 = not caught). Needs python-flint 0.9.0, mpmath, numpy, scipy. No 80-bit
longdouble. Run from solver/proof, with records in the tree.
"""
import json
import os
import random
import time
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
    if "ell" in OPTS:                                   # the l~ of the direct derivation (cmd_ell --json), with the tail
        Nl2 = max(r_["ell_tail"] for r_ in json.load(open(OPTS["ell"]))["rows"])
        lnn2 = lnn + math.log(Nl2 / res["Nl"])
        print(f"   with N_l = {Nl2:.3e} (direct rest, tail included) in place of b7_M3's {res['Nl']:.3e}: ln n0 (degree) = {lnn2:.3f}")
    print(f"   mu = {float(mu):.5f}, (1 - mu) sigma_min = {(1 - float(mu)) * float(smin):.5f}; ln n0 (degree) = {lnn:.3f} with ||V||, {lnn_p:.3f} with ||V_+||; the review's 101.55 / 101.65")
    ok &= verdict(lnn > 101.5 and lnn < 102.5, f"P5 ln n0 with the tail and the exact constant: {lnn:.3f}, inside (101.5, 102.5)")
    print(f"   Q: ln n0 of b7_M3.py's test (row sum, flow only, rho_R = {res['rho_Rk']:.4f}): {res['lnCE'] + math.log(cl(nV)) + math.log(res['Nl']) + math.log(cl(nVi)) - math.log(1 - res['rho_Rk']) - math.log(res['mbd']):.3f}")
    return 0 if ok else 1


# ----------------------------------------------------------------------------------------------------------------------
# H7: (S1)'s n1 at M = 3
# ----------------------------------------------------------------------------------------------------------------------
def planted_amplification(inner, t, c, s0, theta, cP, cC, dU=0.25):
    """the variational flow W' = A(z) W of the inner (eps = 0) system, A = d f_0 / dY at Y_N(z), along z = rho e^{i theta} from s0 to g(theta), in the
    variable U = 1/rho (RK4, steps dU, A by central differences of b5_system.Model.f_0 in mpmath at 20 digits), and the weighted gain
    max_i sum_j |T_ij| w_j(s0) / w_i(g) with w_P = cP rho, w_Phi = rho, w_C = cC rho: the quantity the Groenwall bound G must dominate"""
    import mpmath as mp
    import numpy as np
    import b5_system as BS
    ODD, EVEN = BS.ODD, BS.EVEN
    mp.mp.dps = 20
    rep = inner.rep
    mid = lambda x: complex(float(x.real.mid()), float(x.imag.mid()))
    pol = lambda p, z: sum(mid(cf) * z ** k for k, cf in enumerate(p.coeffs()))
    w = mp.mpf(str(float(rep["w"].real.mid())))
    mdl = BS.Model(w, 0, mp)
    idx = [("P", m) for m in ODD] + [("F", m) for m in ODD] + [("C", k) for k in EVEN]
    n = len(idx)
    z0 = {k: mp.mpc(0) for k in EVEN}

    def rates(y):
        P = {m: y[i] for i, m in enumerate(ODD)}
        Ph = {m: y[4 + i] for i, m in enumerate(ODD)}
        C = {k: y[8 + i] for i, k in enumerate(EVEN)}
        return None, P, Ph, C

    def f(zc, y):
        _, P, Ph, C = rates(y)
        dP, dPh, dC, _ = mdl.f_0(zc, P, Ph, C, z0)
        return [dP[m] for m in ODD] + [dPh[m] for m in ODD] + [dC[k] for k in EVEN]

    def state(zc):
        zc = complex(zc)
        P = {m: pol(rep["P"][m], zc) for m in ODD}
        Q = {m: pol(rep["Q"][m], zc) for m in ODD}
        C = {k: pol(rep["C"][k], zc) for k in EVEN}
        Cop = lambda X: {a: sum(C.get(a - b, 0) * X[b] for b in ODD) for a in ODD}
        CQ = Cop(Q)
        Ph = {m: CQ[m] - (1 + 1j * m * float(w)) * P[m] for m in ODD}
        return [P[m] for m in ODD] + [Ph[m] for m in ODD] + [C[k] for k in EVEN]

    def Amat(zc):
        y = state(zc)
        A = np.zeros((n, n), complex)
        for j in range(n):
            h = 1e-6 * max(abs(y[j]), 1.0)
            yp, ym = [mp.mpc(v) for v in y], [mp.mpc(v) for v in y]
            yp[j] += h
            ym[j] -= h
            fp, fm = f(mp.mpc(zc), yp), f(mp.mpc(zc), ym)
            for i in range(n):
                A[i, j] = complex((fp[i] - fm[i]) / (2 * h))
        return A

    e = np.exp(1j * theta)
    s0f, g = float(s0.mid()), float((t * la_exp(-c * theta)).mid())
    U0, U1 = 1 / s0f, 1 / g
    nst = int(np.ceil((U0 - U1) / dU))
    h = (U1 - U0) / nst
    T = np.eye(n, dtype=complex)

    def B(U):
        rho = 1 / U
        return -rho ** 2 * e * Amat(rho * e)

    U = U0
    for _ in range(nst):
        k1 = B(U) @ T
        k2 = B(U + h / 2) @ (T + h / 2 * k1)
        k3 = B(U + h / 2) @ (T + h / 2 * k2)
        k4 = B(U + h) @ (T + h * k3)
        T = T + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        U += h
    om = lambda r: np.array([cP * r] * 4 + [r] * 4 + [cC * r] * 5)
    a0, a1 = om(s0f), om(g)
    return float(max(sum(abs(T[i, j]) * a0[j] for j in range(n)) / a1[i] for i in range(n)))


def la_exp(x):
    import la
    return la.exp(x)


def cmd_s1():
    """(S1) of B1_ustar_M.md 3 step 1 at M = 3, the weighted crude Groenwall of b1_ustar_M_rev.py (its cells_of, padded, domain_ok, row_sum) with
    lemma S(3)'s cells (j1_h2_path_M3.Inner: r_p 0.110, box 1e-9, tube x5781), for the targets of the chain at ln n = 100 and its anchor Z = 0.0026.
    Along z = rho e^{i theta}, rho in [s0, g(theta)], g = t e^{-c theta}: N(rho) <= e^G (N_arc + F); the ray stays in half the ball while this is
    below N_ball: ln n1 = ln(bound/ball) + L0. Mutations: --mutate=stiff (the stiff term with the wrong sign: G falls below the closed form of
    its integral, caught), --mutate=ball (ball radii x 100: |C - 1| < 1/2 fails)"""
    import math
    argv = sys.argv
    sys.argv = [argv[0], "--M=3", "--L0=" + OPTS.get("L0", "100")]
    import j1_h2_path_M3 as H
    sys.argv = [argv[0]] + ([f"--mutate={MUT}"] if MUT in ("ball",) else [])
    import b1_ustar_M_rev as RV
    sys.argv = argv
    from flint import arb, acb, ctx
    import la
    BB = RV.BB
    ODD, EVEN = BB.ODD, BB.EVEN
    assert len(ODD) == 4 and len(EVEN) == 5, "the model is not set to M = 3"
    RV.MUT = MUT if MUT == "ball" else None
    up = BB.up
    L0 = float(OPTS.get("L0", "100"))
    ctx.prec = 200
    inner = H.Inner(H.RP, OPTS.get("box", "1e-9"), OPTS.get("tubefac", "5781"))
    ctx.prec = 200
    eps0, t0 = inner.eps0, inner.t0
    h2 = json.load(open(os.path.join(HERE, "j1_close_M3_h2.json")))
    Z = float(OPTS.get("Z", "0.0026"))
    xb = {k: arb(v) for k, v in next(a for a in h2["anchors"] if abs(a["Z"] - Z) < 1e-12)["x"].items()}
    paths = json.load(open(os.path.join(HERE, "j1_close_M3_path.json")))["rows"]
    targets = [(0.0033, 0.01), (0.0048, 0.01), (0.00855, None)]
    far = {round(r["t"], 6): r["c"] for r in json.load(open(os.path.join(HERE, "b7_M3_path_far.json")))["rows"]}
    cs = {round(r["t"], 6): r["c"] for r in paths}
    s0 = arb(repr(Z)) * la.cos(RV.KAPPA)
    R = RV.rad()
    cP, cC = arb(OPTS.get("cP", "0.03")), arb(OPTS.get("cC", "0.003"))
    nth, nr = int(OPTS.get("nth", "48")), int(OPTS.get("nr", "3"))
    rp = arb(H.RP)
    fails, rows = [], []
    for t, c in targets:
        c = c if c is not None else (cs.get(round(t, 6)) or far[round(t, 6)])
        u = arb(repr(t))
        c = arb(repr(c))
        ratio = RV.region_in_D(u, c, rp, f"t={t}", fails)
        if ratio is None:
            continue
        cells = RV.cells_of(u, c, s0, nth, nr)
        slices, vconst, vcoup = [], arb(0), arb(0)
        t_start = time.time()
        for row in cells:
            Gth, Fint = arb(0), arb(0)
            for cell in row:
                z, rlo, rhi, t1, t2 = cell
                q = BB.cell_inner(inner.rep, inner.dp, z, up(rhi), 0)
                if not RV.domain_ok(q, R, fails, f"t={t}"):
                    print("FAILED: " + "; ".join(fails))
                    return 1
                q2 = RV.padded(q, R, rlo)
                J = BB.cell_jac(inner.o, q2)
                for key in list(J):
                    if key[0][0] == "C" and key[1][0] == "C":
                        J[key] = J[key] + len(EVEN) * R["v"] / 4
                rph, rc, tf = BB.cell_residual(inner.o, q, eps0, t0)
                ell, Gc = BB.cell_eps_part(inner.o, q, t0, rad=R)
                e = acb(arb(eps0 / 2, eps0 / 2))
                tb = acb(arb(0, t0), arb(0, t0))
                Pb = {m: q["P"][m] + BB.ball(R["P"]) for m in ODD}
                Ptb = {m: q["Pt"][m] + BB.ball(R["F"]) for m in ODD}
                Cb = {k: q["C"][k] + BB.ball(R["C"]) for k in EVEN}
                vb = {k: BB.ball(R["v"]) for k in EVEN}
                sup = BB.amax(BB.vt_integrand(inner.o, z, e, tb, Pb, Ptb, Cb, vb))
                lv = {key: sup / (R[key] / 2) for key in "PFCv"}
                Fs, Ps = [("F", m) for m in ODD], [("P", m) for m in ODD]
                Cs, Vs = [("C", k) for k in EVEN], [("v", k) for k in EVEN]
                JFP, JFC, JFF = RV.row_sum(J, Fs, Ps), RV.row_sum(J, Fs, Cs), RV.row_sum(J, Fs, Fs)
                JCP, JCC, JCv = RV.row_sum(J, Cs, Ps), RV.row_sum(J, Cs, Cs), RV.row_sum(J, Cs, Vs)
                nP, nC, nV = len(ODD), len(EVEN), len(EVEN)
                AF = -1 + JFF + JFP * cP + JFC * cC + ell["P"] * nP * cP + ell["C"] * nC * cC
                BF_ = ell["F"] * nP
                AP, AC = 1 / (2 * cP) - 1, arb(-1)
                e1 = 1 + eps0
                KC = (JCP * e1 + eps0 * nP) * cP / cC + (JCC * e1 + eps0 * nC)
                Amax = max(AF, AP, AC, key=float)
                if float(Amax.upper()) < 0:
                    Amax = arb(0)
                wmax = {"P": cP * up(rhi), "F": arb(1), "C": cC * up(rhi)}
                Av = lv["P"] * nP * wmax["P"] + lv["F"] * nP * wmax["F"] + lv["C"] * nC * wmax["C"]
                selfv = 1 - 2 * eps0 * lv["v"] * nV
                if not bool(selfv > arb("0.5")):
                    fails.append(f"t={t}: the b-mode row does not contract")
                    print("FAILED: " + "; ".join(fails))
                    return 1
                coupl_v = 2 * eps0 * Av / selfv
                JFv = ell["v"] * nV
                Cmax = KC + (JCv * e1 + eps0 * nV) * coupl_v / (cC * rlo) + JFv * coupl_v / rlo ** 2
                dr = rhi - rlo
                integ = Amax * la.log(rhi / rlo) + BF_ * (1 / rlo - 1 / rhi) + max(Cmax, arb(0), key=float) * dr
                Gth = Gth + max(integ, arb(0), key=float)
                V0 = (xb["v"] * eps0 + 2 * eps0 * tf) / selfv
                vconst, vcoup = max(vconst, V0, key=float), max(vcoup, coupl_v, key=float)
                fF = rph * eps0 * (1 / rlo - 1 / rhi) + JFv * V0 * (1 / rlo - 1 / rhi)
                fC = (rc * eps0 + (JCv * e1 + eps0 * nV) * V0) / cC * la.log(rhi / rlo)
                Fint = Fint + fF + fC
            t1 = row[0][3]
            g1 = u * la.exp(-c * t1)
            sign = -1 if MUT == "stiff" else 1
            stiff = max(arb(0), la.cos(t1), key=float) * (1 / s0 - 1 / g1) / 2 * sign
            slices.append((t1, Gth + stiff, Fint, g1, stiff))
        Narc = max(xb["P"] * eps0 / (cP * s0), xb["F"] * eps0, xb["C"] * eps0 / (cC * s0), key=float)
        Gmax = max((x[1] for x in slices), key=float)
        Fmax = max((x[2] for x in slices), key=float)
        rhomax = max((x[3] for x in slices), key=float)
        Nball = min(R["P"] / (2 * cP * rhomax), R["F"] / 2, R["C"] / (2 * cC * rhomax), key=float)
        bound0 = la.exp(Gmax) * (Narc + Fmax)
        ln_n1 = float((la.log(bound0 / Nball) + arb(L0)).mid())
        sc1 = la.exp(-(arb(ln_n1) - arb(L0)))                                   # every term of the b-mode bound is proportional to eps
        uv = (vconst + vcoup * Nball) * sc1
        ok_v = bool(uv < R["v"] / 2)
        stiff_cf = float(max(((1 / s0 - 1 / x[3]) / 2 * max(arb(0), la.cos(x[0]), key=float)).mid() for x in slices))
        stiff_got = float(max(x[4] for x in slices).mid())
        rows.append(dict(t=t, c=float(c.mid()), G=float(Gmax.upper()), stiff_closed_form=stiff_cf, ln_bound_over_ball_at_L0=float(la.log(bound0 / Nball).mid()), ln_n1=ln_n1, b_mode_ok=ok_v, ratio_D=ratio))
        print(f"t = {t}, c = {float(c.mid()):.4f}: {sum(len(r_) for r_ in cells)} cells in {time.time() - t_start:.0f} s, G = {float(Gmax.upper()):.2f} (stiff part, closed form {stiff_cf:.2f}); "
              f"ln(bound/ball) at e^{L0:g} = {rows[-1]['ln_bound_over_ball_at_L0']:.2f}; ln n1 = {ln_n1:.2f}; b-mode in half ball {ok_v}; max g/D-edge {ratio:.4f}", flush=True)
        if "planted" in OPTS and t == float(OPTS.get("planted_t", "0.00855")):
            for th in [float(x) for x in OPTS["planted"].split(",") if x != "1"] or [0.0]:
                amp = planted_amplification(inner, u, c, s0, th, float(cP.mid()), float(cC.mid()))
                i = min(len(slices) - 1, int(th / float((RV.ALPHA / nth).mid())))
                Gi = float(slices[i][1].upper())
                okp = math.log(amp) <= Gi
                print(f"   planted: the linear flow along theta = {th}: ln gain {math.log(amp):.2f} <= G = {Gi:.2f}: {okp}", flush=True)
                if not okp:
                    fails.append(f"t={t}: the planted amplification e^{math.log(amp):.1f} exceeds e^G = e^{Gi:.1f} at theta {th}")
        if stiff_got < stiff_cf - 1e-9:
            fails.append(f"t={t}: the stiff term {stiff_got:.2f} is below the closed form of its integral {stiff_cf:.2f}")
        if not ok_v:
            fails.append(f"t={t}: the b-mode bound leaves its half ball")
    if "json" in OPTS:
        json.dump(dict(rows=rows, fails=fails, L0=L0, Z=Z, mutate=MUT), open(OPTS["json"], "w"), indent=1)
    if fails:
        print("FAILED: " + "; ".join(fails))
        return 1
    print("s1: every ray's crude bound is finite; n1 = e^max(ln n1) = e^%.2f" % max(r_["ln_n1"] for r_ in rows))
    return 0


# ----------------------------------------------------------------------------------------------------------------------
# H8: the rest of l~ from Lemma L's formulas
# ----------------------------------------------------------------------------------------------------------------------
def cmd_ell():
    """J_nu = chi_nu . psi(u*), chi in the (D, S, C) variables (lemma P's record). With D = xi P, S = z Q, Phi = [C Q] + [psi_C Q] - D P for the jump (psi_C the C part),
    psi_S = u* C^-1 (psi_Phi + Dg psi_P - [psi_C Q]) and so
        J_nu = l0 (I + R) S~ + rho_P psi_P + rho_C psi_C,   l0 = u* e^{-1/2u*} chi_S C^-1 V u*^Lambda,
        rho_P = xi chi_D + u* chi_S C^-1 Dg,  rho_C = chi_C - u* (chi_S C^-1)[Q .].
    Lemma L (B_chain.md 2.3) bounds the slow parts of the fast-type solution with label S~ from the integral formulas alone:
        psi_P = V p~, |p~_j(z)| <= A e^{-1/2z} z^{Re lam_j + 1};   |psi_C(z)| <= 2 e^{kC z} kP A z^{mu_- + 3} e^{-1/2z},
    A = sup |a~| <= |S~| exp(int_0^z g), g(t) = t^{-delta}(gF + gP) + 2 gC kP e^{kC t} t^{2-delta}. rest_nu = |rho_P|_1 max_mu |psi_P,mu| + |rho_C|_1 |psi_C|, per
    unit |S~|_inf. Compared with b7_M3.py's rest (the homogeneous bridge): direct <= bridge must hold. --mutate=rho (the D part of rho_P without xi) must move
    rest by orders (the cancellation is lost): caught when the direct rest exceeds the bridge's."""
    import math
    argv = sys.argv
    sys.argv = [argv[0], "--M=3", "--L0=100"]
    import j1_h2_path_M3 as H
    sys.argv = argv
    from flint import acb, arb, acb_mat, ctx
    import la
    ctx.prec = 192
    ustar = "0.00855"
    inner = H.Inner(H.RP, "1e-9", "5781")
    ctx.prec = 192
    u = arb(ustar)
    xi = u.sqrt()
    ODD, EVEN = H.ODD, H.EVEN
    q = inner.cell(acb(u), H.up(u), arb(0))
    C = q["C"]
    Cm = acb_mat([[C.get(a - b, acb(0)) for b in ODD] for a in ODD])
    Ci = Cm.inv()
    w = inner.rep["w"]
    Dg = acb_mat([[(1 + acb(0, 1) * a * w) if a == b else acb(0) for b in ODD] for a in ODD])
    seg = json.load(open(os.path.join(HERE, f"j1_close_M3_seg_{ustar}.json")))
    sp, fr = seg["sups"], seg["frame"]
    flow = json.load(open(os.path.join(HERE, f"j1_close_M3_flow_{ustar}.json")))
    eps = list(json.load(open(os.path.join(HERE, "j1_close_M3_eps.json")))["rows"].values())[0]
    adj = json.load(open(os.path.join(HERE, "b7_M3_adj_M3_0.00855.json")))
    # my own V, Lambda from G (b3_hyps_check's generator)
    bx = json.load(open(os.path.join(HERE, "data", "A_M_box_M3_1e-10.json")))
    p = [arb(x) for x in bx["p"]]
    wv = 2 * arb.pi() / arb("1.64389375") * p[1]
    I_ = acb(0, 1)
    P0 = {1: -I_ * p[0], -1: I_ * p[0], 3: -I_ * p[2] + p[3], -3: I_ * p[2] + p[3]}
    E = {}
    for a_ in (-3, -1, 1, 3):
        for b_ in (-3, -1, 1, 3):
            E[a_ + b_] = E.get(a_ + b_, acb(0)) + P0[a_] * P0[b_]
    G = acb_mat(4, 4)
    for i, a_ in enumerate(ODD):
        for j, b_ in enumerate(ODD):
            G[i, j] = (E.get(a_ - b_, acb(0)) / 4 if abs(a_ - b_) <= 4 else acb(0)) - ((acb(3) / 2 + I_ * a_ * wv) if a_ == b_ else acb(0))
    ev, Rm = G.eig(right=True, algorithm="rump")
    cols = [[Rm[r, j] for r in range(4)] for j in range(4)]
    V = acb_mat([[cols[j][r] / arb(sum((abs(c) ** 2 for c in cols[j]), arb(0))).sqrt() for j in range(4)] for r in range(4)])
    lam = list(ev)
    delta = arb(fr["delta"])
    mu_lo = arb(fr["mu_lo"])
    kP, kC = arb(sp["kP"]), arb(sp["kC"])
    intg = (arb(sp["gF"]) + arb(sp["gP"])) * la.pow_arb(u, 1 - delta) / (1 - delta) + 2 * arb(sp["gC"]) * kP * la.exp(kC * u) * la.pow_arb(u, 3 - delta) / (3 - delta)
    Ag = la.exp(intg)
    ef = la.exp(-1 / (2 * u))
    absV = [[abs(V[i, j]).upper() for j in range(4)] for i in range(4)]
    pt = max((sum((absV[m][j] * Ag * ef * la.pow_arb(u, lam[j].real + 1) for j in range(4)), arb(0)) for m in range(4)), key=lambda x: x.upper()).upper()
    pc = (2 * la.exp(kC * u) * kP * Ag * la.pow_arb(u, mu_lo + 3) * ef).upper()
    print(f"   int_0^u* g = {float(intg.upper()):.4f}, A <= {float(Ag.upper()):.3f}; |psi_P| <= {float(pt):.3e}, |psi_C| <= {float(pc):.3e} per unit |S~|")
    ref = json.load(open(os.path.join(HERE, "b7_M3_result_Tustar.json")))
    pos = {nm: i for i, nm in enumerate(adj["order"])}
    pa = lambda x: acb(arb(x[0]), arb(x[1]))
    upl = acb_mat([[la.exp(lam[j] * la.log(u)) if i == j else acb(0) for j in range(4)] for i in range(4)])
    Rn = arb(flow["norm_R"])
    Rtail = Rn + arb(eps["epsL"]) * (1 + Rn)
    print("   nu: ||l0||_1, rest direct, rest bridge (b7_M3.py), l~ direct (flow), l~ direct (with tail), stored l~ (flow, tail)")
    store = {1: (2.5691167776309738e-06, 2.70e-6), 3: (6.553351291074311e-06, 6.91e-6)}
    out, ok = [], True
    for a_, nu in enumerate((1, 3)):
        ch = [pa(x) for x in adj["chi"][a_]]
        chD = [ch[pos[f"D{m:+d}"]] for m in ODD]
        chS = [ch[pos[f"S{m:+d}"]] for m in ODD]
        chC = [ch[pos[f"C{m:+d}"]] for m in EVEN]
        rowS = acb_mat([chS]) * Ci
        l0 = rowS * V * upl * acb(u * ef)
        l0n = sum((abs(l0[0, j]).upper() for j in range(4)), arb(0)).upper()
        xfac = arb(1) if MUT == "rho" else xi
        rhoP = [xfac * chD[j] * (1 if MUT != "rho" else 1) + (rowS * Dg)[0, j] * u for j in range(4)]
        if MUT == "rho":
            rhoP = [chD[j] + (rowS * Dg)[0, j] * u for j in range(4)]
        rhoC = [chC[k] - u * sum((rowS[0, i2] * q["Q"][ODD[i2] - EVEN[k]] for i2 in range(4) if (ODD[i2] - EVEN[k]) in ODD), acb(0)) for k in range(len(EVEN))]
        rest = (sum((abs(x).upper() for x in rhoP), arb(0)) * pt + sum((abs(x).upper() for x in rhoC), arb(0)) * pc).upper()
        # the bridge's rest: tot - l0 (1 + Rn) in the stored record is not kept; the stored l~ is l0 (1 + Rn) + rest
        l_flow = l0n * (1 + Rn) + rest
        l_tail = l0n * (1 + Rtail) + rest
        sflow, stail = store[nu]
        rest_bridge = sflow - float(l0n) * (1 + float(Rn))
        print(f"   {nu}: {float(l0n):.3e}  {float(rest):.3e}  {rest_bridge:.3e}  {float(l_flow):.3e}  {float(l_tail):.3e}  stored {sflow:.3e}, {stail:.3e}")
        out.append(dict(nu=nu, l0=float(l0n), rest_direct=float(rest), rest_bridge=rest_bridge, ell_flow=float(l_flow), ell_tail=float(l_tail)))
        ok &= float(rest) < rest_bridge
    ok &= verdict(ok, "Q1 the direct rest (Lemma L's integral formulas) is below the bridge's, per row")
    # Q2: the algebra psi_Q = C^-1 (psi_Phi + Dg psi_P - [psi_C Q]) with the mid values C = (C+ + C-)/2, Q = (Q+ + Q-)/2, on random jumps
    import numpy as np
    rng = np.random.default_rng(9)
    wf = float(w.real.mid())
    Dn = np.diag([1 + 1j * m * wf for m in ODD])
    worst = 0.0
    for _ in range(5):
        r6 = lambda n_: rng.normal(size=n_) + 1j * rng.normal(size=n_)
        Pp, Pm_, Qp_, Qm_ = r6(4), r6(4), r6(4), r6(4)
        Cp, Cm_ = r6(5), r6(5)
        conv = lambda c, v: np.array([sum(c[EVEN.index(a - b)] * v[ODD.index(b)] for b in ODD if (a - b) in EVEN) for a in ODD])
        Phi = lambda P_, Q_, C_: conv(C_, Q_) - Dn @ P_
        psiPhi = Phi(Pp, Qp_, Cp) - Phi(Pm_, Qm_, Cm_)
        psiP, psiQ, psiC = Pp - Pm_, Qp_ - Qm_, Cp - Cm_
        Cmid, Qmid = (Cp + Cm_) / 2, (Qp_ + Qm_) / 2
        Cmat = np.array([[Cmid[EVEN.index(a - b)] if (a - b) in EVEN else 0 for b in ODD] for a in ODD])
        rec = np.linalg.solve(Cmat, psiPhi + Dn @ psiP - conv(psiC, Qmid))
        worst = max(worst, float(np.abs(rec - psiQ).max()))
    ok &= verdict(worst < 1e-12, f"Q2 psi_Q = C^-1 (psi_Phi + Dg psi_P - [psi_C Q]) with mid values, on random jumps: {worst:.1e}")
    if "json" in OPTS:
        json.dump(dict(rows=out, A=float(Ag.upper()), pt=float(pt), pc=float(pc), mutate=MUT), open(OPTS["json"], "w"), indent=1)
    return 0 if ok else 1


# ----------------------------------------------------------------------------------------------------------------------
# H4: A2 (the conversion of lemma S's eta) and A4 (the data delta of (H8)(ii) at M = 3)
# ----------------------------------------------------------------------------------------------------------------------
def cmd_delta():
    """A4: b8m3_h8's certified (H8)(ii) data at M = 3 (the records of j1_close_M3_h8.json: delta_P, delta_Phi, delta_C, delta_theta at ln n = 65 ... 100) lie below
    delta_ref = (1, 200, 10, 20), the data B5(1)(3)'s super-solution is built with, from ln n = 66 on, and delta_Phi does not increase with ln n. A2: lemma S(3)'s remainder
    in the variables (P, Phi, C, theta): eta_P = eta_p, eta_C = eta_c, eta_theta = 0, Phi = V + [(C - 1) Q], V = Q - (1 + s) P, so
    eta_Phi = eta_v + [eta_c Q_N] + [(C_N - 1) eta_Q] + [eta_c eta_Q], eta_Q = eta_v + (1 + s) eta_p. With |eta_j| <= (rho_S / w_j) |z|^{k_j} (k = 20 for p and v, 21 for c; lemma S
    record lemma6_sector_M3_rp0.1_1e-6.json) every component is below B = (rho_S / w_min)|z|^20 times K: K = 1 for P, C and K_Phi computed here for Phi, against the 10^6 of
    b8m3_h8.py. --mutate=dphi: delta_Phi x 1.2 (A4 fails), --mutate=kphi: K_Phi x 10^7 (A2 fails)"""
    argv = sys.argv
    sys.argv = [argv[0], "--M=3", "--L0=15"]
    import j1_h2_path_M3 as H
    sys.argv = argv
    from flint import acb, arb, ctx
    ctx.prec = 192
    ok = True
    ref = dict(P=1.0, Phi=200.0, C=10.0, th=20.0)
    recs = json.load(open(os.path.join(HERE, "j1_close_M3_h8.json")))
    recs = recs["records"] if isinstance(recs, dict) else recs
    prev = None
    rows = []
    for r in sorted(recs, key=lambda r: r["L0"]):
        d = dict(r["delta"])
        if MUT == "dphi":
            d["Phi"] *= 1.2
        good = r["L0"] < 66 or all(d[k] <= ref[k] for k in ref)
        mono = prev is None or d["Phi"] <= prev + 1e-9
        prev = d["Phi"]
        rows.append((r["L0"], d["Phi"], good, mono))
    ok &= verdict(all(g and m for _, _, g, m in rows),
                  "A4 delta(ln n) <= (1, 200, 10, 20) from ln n = 66, delta_Phi nonincreasing: " + ", ".join(f"{L:g}: {p:.2f}" for L, p, _, _ in rows))
    # A2
    ls = json.load(open(os.path.join(HERE, "lemmas_M_runs", "lemma6_sector_M3_rp0.1_1e-6.json")))
    rho = arb(ls["rho_S"])
    wts = [float(w) for w in ls["wts_S"]]
    wmin = min(wts)
    kk = int(ls["k"])
    inner = H.Inner(H.RP, "1e-9", "5781")
    ctx.prec = 192
    L0 = 15.0
    r = arb(float(__import__("math").exp(-0.4 * L0)))
    z = acb(arb(0, r), arb(0, r))
    q = inner.cell(z, H.up(r), arb(0))
    ODD, EVEN = H.ODD, H.EVEN
    w = inner.rep["w"]
    D = max((abs(1 + acb(0, 1) * m * w).upper() for m in ODD), key=float)
    Qn = max((abs(q["Q"][m]).upper() for m in ODD), key=float)
    sC1 = sum((abs(q["C"][k] - (1 if k == 0 else 0)).upper() for k in EVEN), arb(0))
    B = rho / arb(wmin) * r ** kk
    E = {}
    for i, (nm, m) in enumerate([("p", mm) for mm in ODD] + [("v", mm) for mm in ODD] + [("c", nn) for nn in EVEN]):
        E[(nm, m)] = rho / arb(wts[i]) * r ** (kk + (1 if nm == "c" else 0))
    Ep = max((v for (nm, _), v in E.items() if nm == "p"), key=float)
    Ev = max((v for (nm, _), v in E.items() if nm == "v"), key=float)
    Ec = max((v for (nm, _), v in E.items() if nm == "c"), key=float)
    Eq = Ev + D * Ep
    nC = len(EVEN)
    bound = Ev + nC * Ec * Qn + sC1 * Eq + nC * Ec * Eq
    Kphi = float((bound / B).upper()) * (1e7 if MUT == "kphi" else 1.0)
    Kpc = float((max(Ep, Ec) / B).upper())
    ok &= verdict(Kphi < 1e6 and Kpc <= 1.0, f"A2 conversion at |z| <= e^-6 (ln n >= 15): K_P,C = {Kpc:.3f} <= 1, K_Phi = {Kphi:.4f} (|Q| {float(Qn.upper()):.1f}, |C - 1|_1 {float(sC1.upper()):.3f}, |D| {float(D):.2f}) against the code's 1e6")
    return 0 if ok else 1


def main():
    cmds = {"sym": cmd_sym, "sigma": cmd_sigma, "s1": cmd_s1, "ell": cmd_ell, "delta": cmd_delta}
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
