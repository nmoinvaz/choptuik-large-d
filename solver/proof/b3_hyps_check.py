#!/usr/bin/env python3
"""Numeric checks for proof/B3_hyps.md (#364): the named hypotheses of Theorem B(3), one subcommand per row.

    sym     H9: the reflection sigma(Y)_mu = conj(Y_-mu) at M = 3.
            S1 the exact model (f_eps, f_0 of b5_system.py) commutes with Y(z) -> sigma(Y(zbar)) at random complex states;
            S2 the secant matrix at a real z, with Y- = sigma Y+ and the segment between them, commutes with sigma;
            S3 the formal series at A(3)'s centre is fixed by sigma (and not by -sigma on the odd fields);
            S4 the label generator G is sigma-symmetric, its eigenvalues come in conjugate pairs, and the stored flow
               matrix I + R of j1_close_M3_flow_<u>.json, in the frame V of G, gives a k-frame matrix M = V R V^-1 with
               M[-a,-b] = conj M[a,b] (the column phases of V are not stored: three relative phases are fitted, and the
               residual is what is reported)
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
    P0 = {1: -1j * A, -1: 1j * A, 3: -1j * B3 + C3, -3: 1j * B3 + C3}
    E = {}
    for a in odd:
        for b in odd:
            E[a + b] = E.get(a + b, 0) + P0[a] * P0[b]
    G = np.zeros((4, 4), complex)
    for i, a in enumerate(odd):
        for j, b in enumerate(odd):
            G[i, j] = E.get(a - b, 0) / 4 - ((1.5 + 1j * a * w) if a == b else 0)
    return G


def sym_label(box, flow_path):
    """S4: sigma-symmetry of G, of its spectrum, and of M = V R V^-1 from the stored flow matrix"""
    from scipy.optimize import least_squares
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
    if MUT == "entry":
        IR[0, 1] *= 1.001
    R = IR - np.eye(4)
    Vi = np.linalg.inv(V)

    def Mmat(ph):
        D = np.diag(np.exp(1j * np.concatenate([[0], ph])))
        return V @ D @ R @ np.linalg.inv(D) @ Vi

    def res(ph):
        Mm = Mmat(ph)
        d = Mm - J @ Mm.conj() @ J
        return np.concatenate([d.real.ravel(), d.imag.ravel()])
    best = None
    rnd = np.random.default_rng(3)
    for _ in range(40):
        r = least_squares(res, rnd.uniform(-np.pi, np.pi, 3), xtol=1e-15, ftol=1e-15, gtol=1e-15)
        if best is None or r.cost < best.cost:
            best = r
    Mm = Mmat(best.x)
    resid = np.abs(Mm - J @ Mm.conj() @ J).max()
    return symG, lamres, resid, float(np.abs(Mm).max())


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
    g, lr, rs, mx = sym_label(box, flow)
    ok &= verdict(g < 1e-14, f"S4a G[-a,-b] = conj G[a,b]: {g:.2e}")
    ok &= verdict(lr < 1e-9, f"S4b spectrum closed under conjugation: {lr:.2e}")
    ok &= verdict(rs < 1e-9 * max(mx, 1), f"S4c stored flow, M[-a,-b] = conj M[a,b] after fitting 3 phases: residual {rs:.2e} of max|M| {mx:.2f}")
    return 0 if ok else 1


def main():
    cmds = {"sym": cmd_sym}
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
