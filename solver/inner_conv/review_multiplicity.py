#!/usr/bin/env python3
"""review_multiplicity.py: a finite-dimensional test of the maps of proof/A_all_modes_multiplicity.md 3 (#361 review).

A linear system x' = A(t) x of dimension 3 with A(t) = Q'Q^-1 + Q B Q^-1, Q(t) = exp(i w t)(1 + eps S(t)) antiperiodic in T = pi/w and B with a Jordan block at
l0 (complex, inside the strip). Flow U(t, 0) by an ODE solver (not from Q). M = -U(T, 0). L is the Hill matrix of the odd harmonics (the L_e of the note
with no E, c). Variants: jordan2 (block of size 2 at l0 and a simple l1), diag (two independent vectors at l0), jordan3 (block of size 3).
Checks, per variant (each can fail):
  1 root     Riesz projection of L on a circle round l0: rank = algebraic multiplicity; nilpotent part N_G on its range; the Jordan sizes of N_G
  2 theta    Theta v = v(0) is injective on the root space G (rank), and M Theta = mu0 Theta e^{T N} on G (Prop 3 a, b)
  3 onto     the range of Theta G is the root space of M at mu0 = e^{l0 T} (Prop 3 c), dimension and subspace
  4 vz       for z in V: v_z(t) = e^{-l0 t} U(t, 0) e^{-S0 t/T} z, M|_V = mu0 e^{S0}: antiperiodic, (L - l0) v_z = v_{S0 z}/T in the harmonics, Theta v_z = z,
             and the span of the v_z is G (Prop 3 c and Lemma 4.2's Fourier sum)
  5 schur    h = the first component (the first two for diag, so that P22 is invertible at l0), k the rest: Sigma(l) = P11 - P12 P22^-1 P21, P = l - L. Winding of det Sigma round l0 = the order of the zero
             = dim G, nullity of Sigma(l0) = number of blocks; a chain (h1, h2) gives Sigma (h1 + eps h2) = O(eps^2) (Prop 2 a)
    review_multiplicity.py [--mutate=sign|noS|logterm|phi1]
Exit 1 when a check fails. sign: e^{+S0 t/T} for e^{-S0 t/T}; noS: M = +U(T, 0); logterm: S0 = N - N^2/2 without the second term;
phi1: the root function h1 alone where order 2 is expected. numpy and scipy only; no code of mode_multiplicity.py."""
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm

kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--")); mut = kw.get("mutate"); bad = 0
assert mut in (None, "sign", "noS", "logterm", "phi1")
w = 1.3; T = np.pi / w; l0 = 0.35 + 0.4j; l1 = -1.2 + 0.3j; eps = 0.1; K = 61; kmax = 14; Ng = 256
rng = np.random.default_rng(7); Cm = None
S = {k: (rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))) / 2 for k in (-1, 0, 1)}
Cm = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))[0]; Ci = Cm.conj().T
mus = np.arange(-K, K + 1, 2); nh = len(mus); tol = {"jordan2": 1e-5, "diag": 1e-5, "jordan3": 2e-3}


def check(name, val, bound):
    global bad
    ok = bool(val < bound); bad += not ok; print(f"  [{'ok' if ok else 'FAIL'}] {name}: {val:.2e} (< {bound:.0e})", flush=True)


def Qt(t): return np.eye(3) + eps * sum(S[k] * np.exp(2j * k * w * t) for k in S)
def dQt(t): return eps * sum(S[k] * 2j * k * w * np.exp(2j * k * w * t) for k in S)


def Bmat(var):
    if var == "jordan2": return np.array([[l0, 1, 0], [0, l0, 0], [0, 0, l1]])
    if var == "diag": return np.diag([l0, l0, l1])
    return np.array([[l0, 1, 0], [0, l0, 1], [0, 0, l0]])


def blocks(B):
    """A(t) and its Fourier coefficients A_k of e^{2 i k w t}"""
    A = lambda t: Cm @ (1j * w * np.eye(3) + dQt(t) @ np.linalg.inv(Qt(t)) + Qt(t) @ B @ np.linalg.inv(Qt(t))) @ Ci
    ts = np.arange(Ng) * T / Ng; As = np.array([A(t) for t in ts])
    Ak = {k: np.einsum("j,jab->ab", np.exp(-2j * k * w * ts), As) / Ng for k in range(-kmax, kmax + 1)}
    return A, Ak


def hill(Ak):
    L = np.zeros((3 * nh, 3 * nh), complex)
    for a, mu in enumerate(mus):
        L[3 * a:3 * a + 3, 3 * a:3 * a + 3] += -1j * mu * w * np.eye(3)
        for k, M in Ak.items():
            b = a - k
            if 0 <= b < nh: L[3 * a:3 * a + 3, 3 * b:3 * b + 3] += M
    return L


def flow(A):
    f = lambda t, y: (A(t) @ y.reshape(3, 3)).ravel()
    ts = np.arange(Ng + 1) * T / Ng
    s = solve_ivp(f, (0, T), np.eye(3, dtype=complex).ravel(), method="DOP853", t_eval=ts, rtol=1e-13, atol=1e-14)
    return s.y.T.reshape(-1, 3, 3)


def riesz(Mx, c, r, n=240):
    z = c + r * np.exp(2j * np.pi * (np.arange(n) + 0.5) / n); P = 0
    for zz in z: P = P + (zz - c) * np.linalg.inv(zz * np.eye(len(Mx)) - Mx)
    return P / n


def basis(P, tl=1e-6):
    U_, s, _ = np.linalg.svd(P); m = int(np.sum(s > tl)); return U_[:, :m]


def gap(X, Y):
    """largest distance of the columns of X from the span of Y (columns of unit length)"""
    if X.shape[1] == 0 or Y.shape[1] == 0: return 1.0
    Qy = basis(Y, 1e-9); X = X / np.linalg.norm(X, axis=0)
    return np.linalg.norm(X - Qy @ (Qy.conj().T @ X), axis=0).max()


def sizes(Nm, tl):
    """Jordan block sizes of a nilpotent matrix from the nullities of its powers"""
    m = len(Nm); nul = [0]
    for s in range(1, m + 2):
        sv = np.linalg.svd(np.linalg.matrix_power(Nm, s), compute_uv=False); nul.append(int(np.sum(sv < tl)))
    ge = [nul[s] - nul[s - 1] for s in range(1, m + 2)]
    return sorted([sum(1 for s in range(len(ge)) if ge[s] > t) for t in range(max(ge[0], 1))], reverse=True), ge


def winding(F, c, r, n=96):
    z = c + r * np.exp(2j * np.pi * np.arange(n + 1) / n); ph = [np.linalg.slogdet(F(zz))[0] for zz in z]
    return sum(np.angle(ph[i + 1] / ph[i]) for i in range(n)) / (2 * np.pi)


def run(var):
    global bad
    print(f"-- {var}", flush=True); tl = tol[var]; B = Bmat(var); A, Ak = blocks(B); L = hill(Ak); Us = flow(A)
    UT = Us[-1]; Mx = UT if mut == "noS" else -UT; mu0 = np.exp(l0 * T); ts = np.arange(Ng) * T / Ng
    # exact monodromy of the construction as an independent test of the flow: x = Q e^{Bt} x0 with Q(T) = -Q(0)
    ex = -Cm @ Qt(0) @ expm(B * T) @ np.linalg.inv(Qt(0)) @ Ci; check("flow vs Q e^{BT} Q0^-1", np.linalg.norm(UT - ex), 1e-9)
    # 1 root space of L
    PL = riesz(L, l0, 0.15); G = basis(PL); m = G.shape[1]; Lg = np.linalg.lstsq(G, L @ G, rcond=None)[0]; Ng_ = Lg - l0 * np.eye(m)
    sz, _ = sizes(Ng_, tl); want = {"jordan2": [2], "diag": [1, 1], "jordan3": [3]}[var]
    check("root space: rank - expected", abs(m - sum(want)), 0.5); check("Jordan sizes of N_G - expected", float(sz != want), 0.5)
    # 2 Theta
    Th = np.tile(np.eye(3), nh); TG = Th @ G
    check("Theta injective on G: 1/sigma_min", 1 / np.linalg.svd(TG, compute_uv=False)[-1], 1e3)
    check("M Theta - mu0 Theta e^{TN}", np.linalg.norm(Mx @ TG - mu0 * TG @ expm(T * Ng_)), tl * 10)
    # 3 onto
    PM = riesz(Mx, mu0, 0.5 * abs(mu0)); V = basis(PM); check("dim V(mu0) - dim G", abs(V.shape[1] - m), 0.5); check("range Theta G in V", gap(TG, V), tl * 10)
    check("V in range Theta G", gap(V, TG), tl * 10)
    if V.shape[1] != m: return
    # 4 v_z
    Mv = np.linalg.lstsq(V, Mx @ V, rcond=None)[0]; Nm = Mv / mu0 - np.eye(m)
    S0 = Nm if mut == "logterm" else sum(((-1) ** (q + 1)) * np.linalg.matrix_power(Nm, q) / q for q in range(1, m + 1))
    check("M|V = mu0 e^S0", np.linalg.norm(mu0 * expm(S0) - Mv), tl * 10)
    sg = 1 if mut == "sign" else -1; vs = []; per = 0
    for i in range(m):
        c = np.eye(m)[i]; vt = np.array([np.exp(-l0 * t) * Us[j] @ V @ expm(sg * S0 * t / T) @ c for j, t in enumerate(ts)])
        vT = np.exp(-l0 * T) * Us[-1] @ V @ expm(sg * S0) @ c; per = max(per, np.linalg.norm(vT + vt[0]))
        vs.append(np.concatenate([np.einsum("j,ja->a", np.exp(-1j * mu * w * ts), vt) / Ng for mu in mus]))
    Z = np.array(vs).T; check("v_z antiperiodic: |v(T) + v(0)|", per, tl * 10)
    NLz = (L - l0 * np.eye(3 * nh)) @ Z; rhs = Z @ S0 / T
    check("(L - l0) v_z - v_{S0 z}/T", np.linalg.norm(NLz - rhs) / np.linalg.norm(Z), tl * 10)
    check("Theta v_z - z", np.linalg.norm(Th @ Z - V), tl * 10); check("span v_z = G", max(gap(Z, G), gap(G, Z)), tl * 10)
    # 5 Schur
    n = nh; Pm = lambda lam: lam * np.eye(3 * nh) - L
    hc = 2 if var == "diag" else 1; ih = np.array([3 * a + q for a in range(nh) for q in range(hc)]); ik = np.array([3 * a + q for a in range(nh) for q in range(hc, 3)])
    def Sig(lam):
        P = Pm(lam); return P[np.ix_(ih, ih)] - P[np.ix_(ih, ik)] @ np.linalg.solve(P[np.ix_(ik, ik)], P[np.ix_(ik, ih)])
    d22 = np.abs(np.linalg.eigvals(L[np.ix_(ik, ik)]) - l0).min(); check("eigenvalues of L22 clear of the circle: 0.15/dist", 0.15 / d22, 1.0)
    wd = winding(lambda lam: Sig(lam), l0, 0.15); check("winding det Sigma - dim G", abs(wd - m), 0.1)
    sv = np.linalg.svd(Sig(l0), compute_uv=False); nulity = int(np.sum(sv < 1e-4 * sv[0])); check("nullity Sigma(l0) - blocks", abs(nulity - len(want)), 0.5)
    if var == "jordan2":
        v1 = G @ np.linalg.eig(Ng_)[1][:, np.argmin(abs(np.linalg.eig(Ng_)[0]))]
        Nf = L - l0 * np.eye(3 * nh); v2 = np.linalg.lstsq(Nf, v1, rcond=None)[0]; check("chain: N v2 - v1", np.linalg.norm(Nf @ v2 - v1), 1e-6)
        h = lambda v: v[ih]
        for e_ in (1e-2, 1e-3):
            phi = h(v1) if mut == "phi1" else h(v1) + e_ * h(v2); r = np.linalg.norm(Sig(l0 + e_) @ phi) / e_ ** 2
            check(f"|Sigma phi|/eps^2 at eps {e_:g} (order >= 2)", r, 25)
    return


for var in ("jordan2", "diag", "jordan3"): run(var)
print("review_multiplicity:", "FAIL" if bad else "ok", f"({bad} failed)"); sys.exit(1 if bad else 0)
