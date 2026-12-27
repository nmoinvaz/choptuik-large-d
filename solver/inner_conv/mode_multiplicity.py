#!/usr/bin/env python3
"""mode_multiplicity.py: at finite D the order of a zero of det(1 - K(lam, e)) is the dimension of the root space of L_e (#361, proof/A_all_modes_multiplicity.md).

L_e is the linearization of the equations of A_all.md 1 about a state of conv.py, the perturbed E eliminated through (1 - H R1)^-1 and the perturbed c = c I d. Its pieces come from mode_pilot.Modes
(dense, on the box j <= J + 1, |mu| <= M + dL). Checks (exit 1 when one fails):
  1 identity   Schur complement of (lam - L_e) on h equals (lam + D1)(1 - K(lam, e)) of mode_pilot.K, at random lam, to rounding
  2 linearize  (lam - L_e)(h, k) equals the derivative of the nonlinear residual of the equations (trapezoid rule on a circle in the step), to rounding
  3 modes      round lam = 0, 1 and the third zero: winding of det(1 - K) (pilot's K and the Schur K of L_e) against the eigenvalues of L_e in the circle
  4 planted    pencils with a double root: one Jordan block, and two independent vectors: order 2 and root space 2 on both sides; nullities 1 and 2
    mode_multiplicity.py STATE.npz [--box=22:17] [--dL=12] [--rho=0.04] [--mutate=afac|z1|factor|planted|nokern]
afac: the weight 1 + e(2j+1) left out of L; z1: Z1 left out of L; factor: j-dependent term added to the factor lam + D1; planted: a block of size 3 where 2 is expected; nokern: nullity test off by one"""
import sys
import numpy as np
import mode_pilot as P

kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--")); mut = kw.get("mutate"); bad = 0
assert mut in (None, "afac", "z1", "factor", "planted", "nokern")


def check(name, ok):
    global bad
    bad += not ok; print(f"  [{'ok' if ok else 'FAIL'}] {name}", flush=True)


def pencil_blocks(m):
    """dense L_e on h, k (odd harmonics) and d (even): L11, L12, L21, L22, and the diagonal D1 of the factor"""
    e, e1, w, rho = m.e, m.e1, m.w, m.rho; T = m.mult; o, v = m.o, m.v; no = len(m.jo)
    Hd = 1 / (1 + e1 * (2 * m.jv + 2)); D1 = 2 * m.jo + 1 + 1j * m.mo * w; a = 1 + e * (2 * m.jo + 1) if mut != "afac" else np.ones(no)
    N = np.linalg.inv(np.eye(len(m.jv)) - Hd[:, None] * T("R1", v, v)); dh = N @ (Hd[:, None] * T("Y1", v, o)); dk = N @ (Hd[:, None] * T("Z1", v, o)) * (mut != "z1")
    Q = np.zeros((no, no), complex); k = len(o); Q[:-k, k:] = np.diag(2 * (m.jo[:-k] + 1) / rho); GI, WI, co = m.G @ m.II, m.Wm @ m.II, m.co
    return a[:, None] * (GI @ dh) - np.diag(D1), a[:, None] * (GI @ dk + co), Q @ (WI @ dh + co), Q @ (WI @ dk) - np.diag(D1 + 1), D1


def schur(L, n, D1, lam):
    """Sigma = P11 - P12 P22^-1 P21 for P = lam - L, and 1 - K = Sigma/(lam + D1) (rows scaled)"""
    Pm = lam * np.eye(2 * n) - L; S = Pm[:n, :n] - Pm[:n, n:] @ np.linalg.solve(Pm[n:, n:], Pm[n:, :n]); d = lam + D1 + (0.1 * np.arange(n) % 7 if mut == "factor" else 0)
    return S, S / d[:, None]


def winding(F, c, r, n=48):
    """winding number of det F round the circle |lam - c| = r (phase steps checked below 1)"""
    ph = np.array([np.linalg.slogdet(F(c + r * np.exp(2j * np.pi * t / n)))[0] for t in range(n + 1)]); st = np.angle(ph[1:] / ph[:-1]); assert abs(st).max() < 1.0, "phase step"
    return st.sum() / (2 * np.pi)


def residual(m, Y, Z, lam):
    """the two equations of A_all.md 1 on coefficient arrays [j, mu] (scaled by rho^j), E and c from Y, Z by the recurrences of mode_pilot.fields; rows j < 12"""
    e, e1, rho, w = m.e, m.e1, m.rho, m.w; Jn, W = Y.shape; Lh = W // 2; mu = np.arange(-Lh, Lh + 1); E, c, P_ = (np.zeros((Jn + 1, W), complex) for _ in range(3)); c[0, Lh] = 1
    cv = lambda A, B, j: sum((np.convolve(A[i], B[j - i])[Lh:-Lh] for i in range(j + 1)), np.zeros(W, complex))
    for j in range(Jn):
        P_[j] = cv(Y, Y, j) / 2 + (e * rho * cv(Z, Z, j - 1) / 2 if j else 0); E[j] = (P_[j] + (e1 * rho * cv(E, P_ - E, j - 1) if j else 0)) / (1 + e1 * (2 * j + 2)); c[j + 1] = rho * cv(c, E, j) / (2 * (j + 1))
    j = np.arange(Jn)[:, None]; cZ = np.array([cv(c, Z, i) for i in range(Jn)]); cY = np.array([cv(c, Y, i) for i in range(Jn)] + [np.zeros(W, complex)])
    return (2 * j + 1 + lam + 1j * mu * w) * Y - (1 + e * (2 * j + 1)) * cZ, (2 * j + 2 + lam + 1j * mu * w) * Z - 2 * (j + 1) / rho * cY[1:]


def identity(m, L, n, D1, rng):
    for lam in (0.37 + 0.2j, 1.9 - 0.9j):
        S, F = schur(L, n, D1, lam); Kp = m.K(lam); err = abs(F[np.ix_(m.inn, m.inn)] - (np.eye(len(m.inn)) - Kp)).max(); check(f"Schur K of L_e vs mode_pilot.K at lam = {lam}: {err:.1e}", err < 1e-10)


def linearize(m, L, n, rng):
    """(lam - L_e)(h, k) against the derivative of residual() at (Y, Z), for h, k with j <= 2, |mu| <= 1"""
    lam = 0.37 + 0.2j; e, c, Z, _ = P.fields(m.Y, m.w, m.e, m.rho); Jn, W = m.Y.shape; hc = W // 2; x = np.zeros(2 * n, complex); H, Kk = np.zeros((Jn, W), complex), np.zeros((Jn, W), complex)
    for i in range(n):
        if m.jo[i] <= 2 and abs(m.mo[i]) <= 1: x[i], x[n + i] = rng.normal(size=2) + 1j * rng.normal(size=2); H[m.jo[i], hc + m.mo[i]], Kk[m.jo[i], hc + m.mo[i]] = x[i], x[n + i]
    NP, r = 16, 1e-2; ac, bc = 0, 0
    for t in range(NP):
        z = r * np.exp(2j * np.pi * t / NP); a_, b_ = residual(m, m.Y + z * H, Z + z * Kk, lam); ac = ac + a_ / z / NP; bc = bc + b_ / z / NP
    Pm = (lam * np.eye(2 * n) - L) @ x
    rows = [i for i in range(n) if m.jo[i] <= 6 and abs(m.mo[i]) <= 5]; got = np.r_[[ac[m.jo[i], hc + m.mo[i]] for i in rows], [bc[m.jo[i], hc + m.mo[i]] for i in rows]]
    want = np.r_[Pm[rows], Pm[[n + i for i in rows]]]; err = abs(got - want).max() / abs(want).max(); check(f"(lam - L_e)(h, k) vs derivative of the nonlinear residual: {err:.1e}", err < 1e-8)


def modes(m, L, n, D1, rng):
    print("  zeros of 1 - K on the box:", flush=True); l3 = P.zero(m, 2.0, rng); ev = np.linalg.eigvals(L); Fp = lambda lam: np.eye(len(m.inn)) - m.K(lam); Fl = lambda lam: schur(L, n, D1, lam)[1]
    for lam0 in (0.0, 1.0, l3.real):
        cnt = (abs(ev - lam0) < 0.25).sum(); wp = winding(Fp, lam0, 0.25); wl = winding(Fl, lam0, 0.25)
        print(f"    circle round {lam0:.9f}: winding det(1 - K) {wp:+.4f} (pilot's K), {wl:+.4f} (Schur K of L_e); eigenvalues of L_e inside {cnt}", flush=True); check(f"order = root space = 1 at {lam0:.6f}", round(wp) == round(wl) == cnt == 1 and abs(wp - 1) < 1e-6)
    s = [x for x in ev if x.real > -0.1 and -m.w < x.imag <= m.w]; print("    eigenvalues of L_e with Re > -0.1 in the strip:", ", ".join(f"{x:.4f}" for x in sorted(s, key=lambda z: z.real))); check("three in the strip", len(s) == 3)


def planted(rng):
    """6 x 6 pencil, h and k of size 3, a double eigenvalue 0.7: one Jordan block, or two independent vectors; the same schur() and winding() as above"""
    D1 = np.array([1.0, 3.0, 5.0]) + 0j; V = np.eye(6) + 0.4 * rng.normal(size=(6, 6)); lam0 = 0.7
    for name, blk, dim, nul in (("one Jordan block", [[lam0, 1], [0, lam0]], 2, 1), ("two independent vectors", [[lam0, 0], [0, lam0]], 2, 2)):
        J = np.diag([-3, -4.5, 5.0, 6.5]).astype(complex); J = np.block([[np.array(blk, complex), np.zeros((2, 4))], [np.zeros((4, 2)), J]])
        if mut == "planted" and nul == 1: J[:3, :3] = [[lam0, 1, 0], [0, lam0, 1], [0, 0, lam0]]
        L = V @ J @ np.linalg.inv(V); Fl = lambda lam: schur(L, 3, D1, lam)[1]; w = winding(Fl, lam0, 0.3); cnt = (abs(np.linalg.eigvals(L) - lam0) < 0.3).sum()
        sv = np.linalg.svd(Fl(lam0), compute_uv=False); nk = (sv < 1e-7 * sv[0]).sum() + (mut == "nokern"); sl = np.linalg.svd(lam0 * np.eye(6) - L, compute_uv=False); nl = (sl < 1e-7 * sl[0]).sum()
        print(f"  planted, {name}: winding {w:+.4f}, eigenvalues inside {cnt}, nullity of 1 - K {nk}, nullity of lam - L {nl}", flush=True)
        check(f"{name}: order {dim} = root space {dim}; nullity {nul}", round(w) == dim and abs(w - dim) < 1e-6 and cnt == dim and nk == nul and nl == nul)


if __name__ == "__main__":
    J, M = (int(x) for x in kw.get("box", "22:17").split(":")); rng = np.random.default_rng(361); m = P.Modes([a for a in sys.argv[1:] if not a.startswith("--")][0], J, M, float(kw.get("rho", 0.04)), int(kw.get("dL", 12)))
    L11, L12, L21, L22, D1 = pencil_blocks(m); n = len(D1); L = np.block([[L11, L12], [L21, L22]]); print(f"D {1 / m.e + 2:.6g}: e {m.e:.3e}, h and k {n} unknowns each (j <= {J + 1}), d {len(m.jv)}, omega {m.w:.8f}", flush=True)
    identity(m, L, n, D1, rng); linearize(m, L, n, rng)
    if not bad: modes(m, L, n, D1, rng)
    planted(rng)
    print("all ok" if not bad else f"{bad} checks failed"); sys.exit(1 if bad else 0)
