#!/usr/bin/env python3
"""mode_wave_grid.py: tensor- and vector-type modes of the echoing solution below D = 200, on a grid in x = r/(-t) (#1335, proof/A_all_modes_low.md).

Both perturbation equations are one wave equation on the background (alpha = c a, c = alpha/a, a, the gauge c(tau, 1) = 1; tau = -ln(-t)):
    (-t)^2 alpha a M[W] = x^-nu d_x(x^nu c W_x) - (d_tau + x d_x + 1) Pi - c a^2 Lam W / x^2,       Pi = (W_tau + x W_x) / c,
tensor type (W = psi):  nu = n,  Lam = l (l + n - 1);   vector type (W = Omega):  nu = -n,  Lam = (l - 1)(l + n);     n = D - 2.
The regular solution at the center is x^s with s^2 + (nu - 1) s - Lam = 0: s = l (tensor), s = n + l (vector: F_a ~ r^l, r^(n-1) F^a = eps^ab D_b Omega, so
Omega_r ~ r^(n+l-1); the other root is 1 - l). The vector's dimensionless rate is that of f_a = r^-n Omega: W = e^(-sigma tau) ~ with sigma = n (tensor 0).
With W = e^(lam tau) x^s chi(tau, q), Pi = e^(lam tau) x^s Theta, q = x^2 and chi, Theta polynomials in q (Chebyshev-Lobatto nodes on [0, 1], no condition at q = 1: the cone x = 1 is a characteristic of
speed x - c = 0 and the other family leaves the domain), the system is first order in tau, so lam enters linearly (D_q = q d_q, g = (a^2 - 1)/q, regular at q = 0):
    chi_tau   = c Theta - (s + 2 D_q - sigma) chi
    Theta_tau = -(s + 2 D_q + 1 - sigma) Theta + c [4 q chi_qq + 2 (2 s + 1 + nu) chi_q] + c g [((n - 1) s - Lam) chi + 2 (n - 1) q chi_q]
(c_x = c (n - 1)(a^2 - 1)/x is the background's own equation). The coefficients c, c g are periodic in tau with the background's period: harmonics mu of omega, two classes (mu even / odd).

    mode_wave_grid.py flat [--mutate=parity] [--nq=NQ]         c = 1, a = 1: lam = -l - k for both types, the first four, at the grid size that fits n
    The table data/mode_wave_grid.csv (series route: conv.py states, mode_tensor.py / mode_vector.py operators, where the grid fails) is written by
      mode_wave_grid.py ladder --type=tensor --states=S --Ds=150,100,70,67.74,60.01,55,50,45.05 --out=T.csv   (and --type=vector --out=V.csv, two processes)
      mode_wave_grid.py zerocheck --states=S --Ds=150,100,70,67.74,60.01,55,50,45.05 --tol=1e-5 --out=Z.csv
      mode_wave_grid.py merge --parts=T.csv,V.csv --zero=Z.csv --states=S --csv=data/mode_wave_grid.csv;   mode_wave_grid.py md data/mode_wave_grid.csv
    mode_wave_grid.py controls --which=a1|nfriction | deltacheck --files=A,B --out=FILE | scan STATE --nqs=.. --mp=.. [--second] | mp_monodromy STATE --nq=..
    mode_wave_grid.py bgcheck STATE --nq=NQ --bg=DIR          the sampled background against its own equations
    mode_wave_grid.py zero STATE --nq=NQ --bg=DIR             l = 0 tensor: lam = 0 with psi = 1 (even class) and psi = the background's field (odd class)
    mode_wave_grid.py modes TYPE L STATE --nq=NQ --mp=MP --bg=DIR [--csv=FILE]   the rightmost rates of each class
Float64 only; no 80-bit longdouble."""
import csv
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import dss_colloc  # noqa: E402
from dss import DSSMulti  # noqa: E402

kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
mutate = kw.get("mutate")
assert mutate in (None, "a1", "parity", "nfriction", "c1"), mutate
T0 = time.time()
say = lambda *v: print(f"[{time.time() - T0:5.0f} s]", *v, flush=True)


def cheb(Nq):
    """Chebyshev-Gauss-Lobatto nodes q_0 = 0 < ... < q_Nq = 1 on [0, 1] and the matrix of d/dq"""
    j = np.arange(Nq + 1); t = np.cos(np.pi * j / Nq); cj = np.where((j == 0) | (j == Nq), 2.0, 1.0) * (-1.0) ** j
    T = np.tile(t, (Nq + 1, 1)).T; dT = T - T.T; Dt = np.outer(cj, 1 / cj) / (dT + np.eye(Nq + 1)); Dt -= np.diag(Dt.sum(1))
    return (1 - t) / 2, Dt * (-2.0)


# ------------------------------------------------------------------------------------------------ the background on the grid
def sample(path, Nq, qlo=0.0, refine=1):
    """p, m, a, c of a stored state at the nodes x_i = sqrt(q_i) and at N = 2 M equally spaced tau of one period: array (4, Nq + 1, N), and omega, n"""
    zh, meta = dss_colloc.load_state(path); nodes0 = list(meta["nodes"])
    sm = DSSMulti(nodes=nodes0, u0=1 - nodes0[-1], n=meta["D"] - 2, N=2 * meta["M"], Kc=meta["kc"], Ks=meta["ks"], x0=nodes0[0], log_steps=400); N = sm.N
    p1, c0, states, mS, aS, om = sm.unpack_ms(zh[None, :]); q, _ = cheb(Nq); q = qlo + (1 - qlo) * q; xs = np.sqrt(q); nodes = sm.nodes; out = np.zeros((5, Nq + 1, N))
    Pc, Mc, Ac, Cc = sm.centre_series(p1, c0, om); Ps, Ms, As, Cs = sm.ssh_series(mS, aS, om)
    for i, x in enumerate(xs):
        if x <= nodes[0]:
            s = np.stack([sm.eval_series(S, x) for S in (Pc, Mc, Ac, Cc)])
        elif x >= nodes[-1]:
            s = np.stack([sm.eval_series(S, 1 - x) for S in (Ps, Ms, As, Cs)])
        else:
            k = max(j for j in range(len(nodes)) if nodes[j] <= x); s = states[k] if x == nodes[k] else sm.seg(states[k], nodes[k], x, om) if refine == 1 or nodes[k] >= 0.4 else sm.integrate(states[k], nodes[k], x, refine * sm.nseg(nodes[k], x, om), om)
        out[:4, i] = s[:, 0]
    out[4, 1:] = (out[2, 1:] ** 2 - 1) / q[1:, None]; out[4, 0] = 2 * Ac[2][0]
    return out, float(om[0]), float(meta["D"]) - 2


def get_bg(path, Nq, cache):
    f = os.path.join(cache, f"{os.path.basename(path)[:-4]}_nq{Nq}.npz")
    if os.path.exists(f): z = np.load(f); return z["F"], float(z["om"]), float(z["n"])
    F, om, n = sample(path, Nq); os.makedirs(cache, exist_ok=True); np.savez(f, F=F, om=om, n=n); return F, om, n


def flat_bg(n, Nq, N=64, om=1.0):
    q, _ = cheb(Nq); F = np.zeros((5, Nq + 1, N)); F[2] = 1; F[3] = 1; return F, om, n


# ------------------------------------------------------------------------------------------------ the operator
def harmonics(f, H):
    """coefficients c_k of f(tau) = sum c_k e^(i k omega tau) for |k| <= H, from the N samples on axis -1"""
    N = f.shape[-1]; c = np.fft.fft(f, axis=-1) / N; return c[..., np.arange(-H, H + 1) % N]


def toeplitz(ck, mu, H):
    """T[mu, nu] = c_(mu - nu) for the harmonics mu (array), with ck the coefficients -H..H on the last axis"""
    d = mu[:, None] - mu[None, :]; ok = np.abs(d) <= H; return np.where(ok, ck[..., np.clip(d + H, 0, 2 * H)], 0)


class Op:
    """lam v = Mat v for v = (chi, Theta) at the nodes, on the harmonics of one class, |mu| <= Mp"""

    def __init__(s, typ, l, F, om, n, Nq, Mp, parity):
        q, Dm = cheb(Nq); s.q, s.Nq, s.Mp, s.om, s.n, s.typ, s.l, s.parity = q, Nq, Mp, om, n, typ, l, parity
        if typ == "tensor": nu, Lam, sg, sig = n, l * (l + n - 1), l, 0.0
        else: nu, Lam, sg, sig = (-(n - 1) if mutate == "nfriction" else -n), (l - 1) * (l + n), n + l, n
        c, g = F[3], F[4]
        if mutate == "a1": g = np.zeros_like(g)
        if mutate == "c1": c = np.ones_like(c)
        mus = np.arange(-Mp, Mp + 1); mu = mus[mus % 2 == (1 if parity == "odd" else 0)]; nm = len(mu); s.mu = mu; H = 2 * Mp + 2
        Cc = toeplitz(harmonics(c, H), mu, H); CG = toeplitz(harmonics(c * g, H), mu, H)           # (Nq+1, nm, nm)
        I = np.eye(Nq + 1); Q = np.diag(q); A1 = sg * I + 2 * Q @ Dm - sig * I
        R = 4 * Q @ Dm @ Dm + 2 * (2 * sg + 1 + nu) * Dm; S = ((n - 1) * sg - Lam) * I + 2 * (n - 1) * Q @ Dm
        Im = np.eye(nm); Z = 1j * s.om * np.diag(mu)
        def kron(Aq, Am): return np.einsum("ij,ab->iajb", Aq, Am).reshape((Nq + 1) * nm, (Nq + 1) * nm)
        Mcc = -kron(A1, Im) - kron(I, Z)
        Mct = np.einsum("iab,ij->iajb", Cc, I).reshape((Nq + 1) * nm, (Nq + 1) * nm)
        Mtc = np.einsum("iab,ij->iajb", Cc, R).reshape(*Mct.shape) + np.einsum("iab,ij->iajb", CG, S).reshape(*Mct.shape)
        Mtt = -kron(A1 + I, Im) - kron(I, Z)
        s.mat = np.block([[Mcc, Mct], [Mtc, Mtt]]); s.N = (Nq + 1) * nm; s.nm = nm

    def spectrum(s):
        ev, vec = np.linalg.eig(s.mat); return ev, vec

    def centre(s, vec):
        """mean harmonic of each eigenvector"""
        w = np.abs(vec.reshape(2, s.Nq + 1, s.nm, -1)) ** 2; w = w.sum((0, 1)); return (w * s.mu[:, None]).sum(0) / w.sum(0)

    def rightmost(s, k=6, cmax=None):
        """the k rightmost eigenvalues whose eigenvectors sit near harmonic 0 (|centre| <= cmax), Im folded into (-om, om]"""
        ev, vec = s.spectrum(); c = s.centre(vec); cmax = 0.6 + s.Mp / 4 if cmax is None else cmax; ok = np.abs(c) <= cmax
        idx = [i for i in np.argsort(-ev.real) if ok[i]][:k]; return ev[idx], vec[:, idx]


class Op2(Op):
    """the same problem as one second-order equation in tau, (d_tau + A1 + 1)(d_tau + A1) chi - (c_tau / c)(d_tau + A1) chi = c^2 (L + g S) chi, whose second-derivative coefficient 4 q (q - c^2) vanishes at the cone node
    (c = 1, q = 1); quadratic in lam, linearized as (chi, lam chi)"""

    def __init__(s, typ, l, F, om, n, Nq, Mp, parity):
        q, Dm = cheb(Nq); s.q, s.Nq, s.Mp, s.om, s.n, s.typ, s.l, s.parity = q, Nq, Mp, om, n, typ, l, parity
        if typ == "tensor": nu, Lam, sg, sig = n, l * (l + n - 1), l, 0.0
        else: nu, Lam, sg, sig = (-(n - 1) if mutate == "nfriction" else -n), (l - 1) * (l + n), n + l, n
        c, g = F[3], F[4]; N = c.shape[-1]
        if mutate == "a1": g = np.zeros_like(g)
        k = np.fft.fftfreq(N, 1 / N); ct = np.fft.ifft(np.fft.fft(c, axis=-1) * 1j * om * k, axis=-1).real / c
        mus = np.arange(-Mp, Mp + 1); mu = mus[mus % 2 == (1 if parity == "odd" else 0)]; nm = len(mu); s.mu = mu; H = 2 * Mp + 2
        Ct = toeplitz(harmonics(ct, H), mu, H); C2 = toeplitz(harmonics(c * c, H), mu, H); C2g = toeplitz(harmonics(c * c * g, H), mu, H)
        I = np.eye(Nq + 1); Q = np.diag(q); A1 = sg * I + 2 * Q @ Dm - sig * I; R = 4 * Q @ Dm @ Dm + 2 * (2 * sg + 1 + nu) * Dm; S = ((n - 1) * sg - Lam) * I + 2 * (n - 1) * Q @ Dm
        Im = np.eye(nm); Z = 1j * om * np.diag(mu); NN = (Nq + 1) * nm
        def kron(Aq, Am): return np.einsum("ij,ab->iajb", Aq, Am).reshape(NN, NN)
        def node(Mn, Aq): return np.einsum("iab,ij->iajb", Mn, Aq).reshape(NN, NN)
        P = kron(A1, Im) + kron(I, Z)
        K1 = 2 * P + np.eye(NN) - node(Ct, I); K0 = P @ (P + np.eye(NN)) - node(Ct, I) @ P - node(C2, R) - node(C2g, S)
        s.mat = np.block([[np.zeros((NN, NN)), np.eye(NN)], [-K0, -K1]]); s.N = NN; s.nm = nm; s.Z = 2

    def centre(s, vec):
        w = np.abs(vec[:s.N].reshape(s.Nq + 1, s.nm, -1)) ** 2; w = w.sum(0); return (w * s.mu[:, None]).sum(0) / w.sum(0)


# ------------------------------------------------------------------------------------------------ tests
def flat():
    """c = 1, a = 1: the rates -l - k (every n); the grid's size must fit n (Nq = 6 for n <= 8, 4 above: float64 rounding, see the note), the first four found to 1e-4"""
    bad = 0
    for typ in ("tensor", "vector"):
        for n in (2.0, 8.0, 65.74):
            for l in (2, 3):
                Nq = int(kw["nq"]) if "nq" in kw else (6 if n <= 8 else 4); F, om, n_ = flat_bg(n, Nq); par = "odd" if mutate == "parity" else "even"; op = Op(typ, l, F, om, n_, Nq, 4, par); ev, vec = op.spectrum(); ev = ev[np.abs(op.centre(vec)) < 0.3]
                real = np.sort(ev[abs(ev.imag) < 1e-3].real)[::-1]; want = -l - np.arange(4.0)
                err = np.max(abs(real[:4] - want)) if len(real) >= 4 else np.inf; ok = err < 1e-4; bad += not ok
                print(f"  [{'ok' if ok else 'FAIL'}] flat {typ} n {n} l {l} {par} Nq {Nq}: rightmost real {np.round(real[:4], 6)}; -l - k found to {err:.1e}")
    print("PASS" if not bad else f"{bad} FAILED"); return bad


def bgcheck(path, Nq):
    """the sampled background against its own equations (c_q = c (n - 1) g / 2, a_q = a [p^2 + m^2 + (n - 1)(1 - a^2)] / (4 q), c = 1 at q = 1), with d/dq by the Chebyshev matrix"""
    F, om, n = get_bg(path, Nq, kw["bg"]); q, Dm = cheb(Nq); p, m, a, c, g = F; a2 = a * a
    r1 = Dm @ c - c * (n - 1) * g / 2; r2 = np.zeros_like(a); r2[1:] = (Dm @ a)[1:] - a[1:] * (p[1:] ** 2 + m[1:] ** 2 + (n - 1) * (1 - a2[1:])) / (4 * q[1:, None])
    sc1 = np.abs(Dm @ c).max(); sc2 = np.abs(Dm @ a).max(); e3 = np.abs(c[-1] - 1).max()
    ok = r1.max() < 1e-7 * max(sc1, 1) and e3 < 1e-9 and np.abs(r2).max() < 1e-7 * max(sc2, 1); ok = ok and not mutate
    say(f"{os.path.basename(path)} Nq {Nq}: D {n + 2:.5f} omega {om:.6f}; max |c_q - c(n-1)g/2| {abs(r1).max():.1e} (of {sc1:.2g}), |a_q - ...| {abs(r2).max():.1e} (of {sc2:.2g}), |c(1) - 1| {e3:.1e}"); return int(not ok)


def fold(z, om):
    """Im folded into [0, om]: the rates repeat modulo 2 i om inside a class, and the conjugate is the same mode"""
    z = z - 2j * om * np.round(z.imag / (2 * om)); return complex(z.real, abs(z.imag))


def zero(path, Nq, Mp):
    """l = 0, tensor type: lam = 0 with psi = 1 in the even class (chi = 1, Theta = 0) and psi = the background's own field in the odd class (Theta = (p - m)/(2 x) at the nodes)"""
    F, om, n = get_bg(path, Nq, kw["bg"]); q, Dm = cheb(Nq); p, m, a, c = F[:4]; N = F.shape[-1]; bad = 0
    ref = np.zeros((Nq + 1, N)); ref[1:] = (p[1:] - m[1:]) / (2 * np.sqrt(q[1:, None]))
    for cls in ("even", "odd"):
        par = ("odd" if cls == "even" else "even") if mutate == "parity" else cls; op = (Op2 if "second" in kw else Op)("tensor", 0, F, om, n, Nq, Mp, par); ev, vec = op.spectrum(); cen = op.centre(vec)
        k = min((i for i in range(len(ev)) if abs(cen[i]) < 0.5), key=lambda i: abs(ev[i])); v = vec[:, k]; th = (v[op.N:] if "second" not in kw else v[:op.N] * 0).reshape(Nq + 1, op.nm); chi = v[:op.N].reshape(Nq + 1, op.nm)
        if cls == "even": want = np.zeros((Nq + 1, op.nm), complex); want[:, op.nm // 2] = 1; have = chi
        else:
            Hh = harmonics(ref, N // 2 - 1); idx = op.mu + (N // 2 - 1); want = np.zeros((Nq + 1, op.nm), complex); want[1:] = Hh[1:, idx] if par == "odd" else 0; have = th.copy(); have[0] = 0
        cos = abs(np.vdot(want, have)) / max(np.linalg.norm(want) * np.linalg.norm(have), 1e-300); ok = abs(ev[k]) < float(kw.get("tol", 1e-6)) and 1 - cos < 1e-6; bad += not ok
        say(f"  [{'ok' if ok else 'FAIL'}] l = 0 {cls} class (operator class {par}), Nq {Nq}, Mp {Mp}: lam nearest 0 = {ev[k]:.2e}; 1 - cos to {'psi = 1' if cls == 'even' else 'the field (p - m)/2x'}: {1 - cos:.1e}")
    return int(bad > 0)


def modes(typ, l, path, Nq, Mp):
    F, om, n = get_bg(path, Nq, kw["bg"]); rows = []; kk = int(kw.get("k", 4))
    for par in ("even", "odd"):
        op = Op(typ, l, F, om, n, Nq, Mp, par); ev, _ = op.rightmost(kk)
        for r, z in enumerate(ev): z = fold(z, om); rows.append([typ, os.path.basename(path)[:-4], n + 2, l, par, Nq, Mp, r + 1, f"{z.real:.9f}", f"{z.imag:.9f}"]); say(f"{typ} D {n + 2:.4f} l {l} {par} Nq {Nq} Mp {Mp}: rank {r + 1}: {z.real:+.7f} {z.imag:+.5f}i")
    if "csv" in kw:
        new = not os.path.exists(kw["csv"])
        with open(kw["csv"], "a", newline="") as h:
            wr = csv.writer(h, lineterminator="\n")
            if new: wr.writerow(["type", "state", "D", "l", "class", "Nq", "Mp", "rank", "lambda_re", "lambda_im"])
            wr.writerows(rows)
    return 0


RADAU = None


def radau():
    r6 = np.sqrt(6.0); c = np.array([(4 - r6) / 10, (4 + r6) / 10, 1.0])
    A = np.array([[(88 - 7 * r6) / 360, (296 - 169 * r6) / 1800, (-2 + 3 * r6) / 225], [(296 + 169 * r6) / 1800, (88 + 7 * r6) / 360, (-2 - 3 * r6) / 225], [(16 - r6) / 36, (16 + r6) / 36, 1 / 9]])
    return c, A


def tau_matrices(typ, l, F, om, n, Nq, taus):
    """A(tau) for each tau in taus: d/dtau (chi, Theta) = A (chi, Theta) at the nodes (the system of the module docstring), the coefficients c and c g by trigonometric interpolation of the N samples"""
    q, Dm = cheb(Nq); c, g = F[3], F[4]
    if mutate == "a1": g = np.zeros_like(g)
    if mutate == "c1": c = np.ones_like(c)
    if typ == "tensor": nu, Lam, sg, sig = n, l * (l + n - 1), l, 0.0
    else: nu, Lam, sg, sig = (-(n - 1) if mutate == "nfriction" else -n), (l - 1) * (l + n), n + l, n
    I = np.eye(Nq + 1); Q = np.diag(q); A1 = sg * I + 2 * Q @ Dm - sig * I
    R = 4 * Q @ Dm @ Dm + 2 * (2 * sg + 1 + nu) * Dm; S = ((n - 1) * sg - Lam) * I + 2 * (n - 1) * Q @ Dm
    N = c.shape[-1]; k = np.fft.fftfreq(N, 1 / N); ck = np.fft.fft(c, axis=-1) / N; gk = np.fft.fft(c * g, axis=-1) / N
    out = np.zeros((len(taus), 2 * (Nq + 1), 2 * (Nq + 1)))
    for it, t in enumerate(taus):
        ph = np.exp(1j * om * k * t); cv = (ck @ ph).real; cgv = (gk @ ph).real
        out[it, :Nq + 1, :Nq + 1] = -A1; out[it, :Nq + 1, Nq + 1:] = np.diag(cv); out[it, Nq + 1:, :Nq + 1] = cv[:, None] * R + cgv[:, None] * S; out[it, Nq + 1:, Nq + 1:] = -(A1 + I)
    return out


def monodromy(typ, l, F, om, n, Nq, steps=200):
    """the fundamental matrix over half a period (the coefficients c, a are even under tau -> tau + Delta/2) by Radau IIA (order 5, L-stable) steps; its eigenvalues nu = exp(lam Delta/2) (lam mod 2 i om)"""
    cr, Ar = radau(); half = np.pi / om; h = half / steps; m = 2 * (Nq + 1); Phi = np.eye(m)
    taus = np.array([i * h + cr[j] * h for i in range(steps) for j in range(3)]); Ms = tau_matrices(typ, l, F, om, n, Nq, taus).reshape(steps, 3, m, m)
    for i in range(steps):
        B = np.eye(3 * m)
        for a_ in range(3):
            for b_ in range(3): B[a_ * m:(a_ + 1) * m, b_ * m:(b_ + 1) * m] -= h * Ar[a_, b_] * Ms[i, a_]
        rhs = np.concatenate([Ms[i, a_] @ Phi for a_ in range(3)]); K = np.linalg.solve(B, rhs)
        Phi = Phi + h * (Ar[2, 0] * K[:m] + Ar[2, 1] * K[m:2 * m] + Ar[2, 2] * K[2 * m:])
    return Phi, half


# ------------------------------------------------------------------------------------------------ the series route (conv.py states), where the grid fails
def series_zero(path, tag):
    """mode_tensor.zero on a conv.py state (l = 0: lam = 0 with the background's own field), its printed lam nearest 0 and exit code"""
    import contextlib
    import io
    import re
    import mode_tensor as mt
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf): code = mt.zero(path)
    m = re.search(r"lam nearest 0: (\S+); angle to its eigenvector: 1 - cos = (\S+)", buf.getvalue()); lam, c1 = (complex(m.group(1).replace("j", "j")), float(m.group(2))) if m else (np.nan, np.nan)
    say(f"zero {tag}: exit {code}, lam nearest 0 {lam:.2e}, 1 - cos {c1:.1e}"); return [tag, code, f"{abs(lam):.3e}", f"{c1:.3e}"]


def ladder():
    """rows of mode_tensor.rows_for (tensor) or mode_vector (vector, which patches mode_tensor.Op) for the states DIR/first_<D>.npz: one type per process"""
    import mode_tensor as mt
    typ = kw["type"]
    if typ == "vector": import mode_vector  # noqa: F401
    Ds = kw["Ds"].split(","); ls = [int(v) for v in kw.get("ls", "2,3,4,6").split(",")]; rows = []
    for D in Ds:
        for l in ls:
            rows += [[typ] + r for r in mt.rows_for("first", l, D, kw["states"])]; say(f"{typ} D {D} l {l} done")
            with open(kw["out"], "w", newline="") as h: wr = csv.writer(h, lineterminator="\n"); wr.writerow(["type"] + mt.HEAD); wr.writerows(rows)
    return 0


def zerocheck():
    rows = [series_zero(os.path.join(kw["states"], f"first_{D}.npz"), D) for D in kw["Ds"].split(",")]
    with open(kw["out"], "w", newline="") as h: wr = csv.writer(h, lineterminator="\n"); wr.writerow(["D", "exit", "abs_lam_nearest_0", "one_minus_cos"]); wr.writerows(rows)
    return int(any(r[1] for r in rows))


def merge():
    """data/mode_wave_grid.csv from the two ladder files and the zero checks"""
    import conv
    zero = {r["D"]: r for r in csv.DictReader(open(kw["zero"]))}; rows = []; om = {}
    for f in kw["parts"].split(","): rows += list(csv.DictReader(open(f)))
    with open(kw["csv"], "w", newline="") as h:
        wr = csv.writer(h, lineterminator="\n"); wr.writerow(["method", "omega", "zero_abs_lam", "zero_1_minus_cos"] + list(rows[0].keys()))
        for r in rows:
            z = zero.get(r["D"], {})
            if r["D"] not in om: sv, x = conv.load(os.path.join(kw["states"], f"{r['solution']}_{r['D']}.npz")); om[r["D"]] = float(sv.unpack(x)[1])
            wr.writerow(["series", f"{om[r['D']]:.9f}", z.get("abs_lam_nearest_0", ""), z.get("one_minus_cos", "")] + list(r.values()))
    return 0


def md(path):
    """the tables of the note: the rightmost lam of the even class by type, l and D (a * marks a change above 1e-3 under J - 8 or M - 4), and the distance of its imaginary part from a multiple of omega, in the odd class"""
    allrows = list(csv.DictReader(open(path))); rows = [r for r in allrows if r["class"] == "even" and r["sign"] == "any"]; Ds = sorted({r["D"] for r in rows}, key=float, reverse=True)
    for typ in ("tensor", "vector"):
        print(f"\n{typ}, Re lam\n\n| l | " + " | ".join(f"D {d}" for d in Ds) + " |\n|---|" + "---|" * len(Ds))
        for l in sorted({int(r["l"]) for r in rows}):
            cells = []
            for d in Ds:
                r = next((r for r in rows if r["type"] == typ and r["D"] == d and int(r["l"]) == l), None); cells.append("" if r is None else f"{float(r['lambda_re']):.4f}" + ("*" if max(float(r["change_J"]), float(r["change_M"])) > 1e-3 else ""))
            print(f"| {l} | " + " | ".join(cells) + " |")
        odd = [r for r in allrows if r["class"] == "odd" and r["sign"] == "any" and r["type"] == typ]
        print(f"\n{typ}, distance of Im lam from a multiple of omega, odd class (0 = real)\n\n| l | " + " | ".join(f"D {d}" for d in Ds) + " |\n|---|" + "---|" * len(Ds))
        for l in sorted({int(r["l"]) for r in rows}):
            print(f"| {l} | " + " | ".join(next((f"{abs(float(r['lambda_im']) - float(r['omega']) * round(float(r['lambda_im']) / float(r['omega']))):.3f}" for r in odd if r["D"] == d and int(r["l"]) == l), "") for d in Ds) + " |")
    return 0


def controls():
    """the three controls, each must exit 1: the background's a set to 1 (E = 0 in the operator only: the eigenvector put into the covariant equation with the true b = a^2 fails), the field zero in the wrong class, the vector's friction n - 1"""
    which = kw["which"]; import mode_tensor as mt
    if which == "a1":
        orig = mt.Bg.__init__
        def init(s, *a, **k): orig(s, *a, **k); s.cE = 0 * s.cE
        mt.Bg.__init__ = init; return mt.resid(int(kw.get("l", 2)), kw["D"])
    if which == "nfriction":
        import mode_vector as mv
        orig = mt.flat_bg; mt.flat_bg = lambda e, rho, w, H=4: orig(1 / (1 / e - 1) if e else e, rho, w, H); return mv.flat()
    raise SystemExit("which: a1 | nfriction (parity: run `mode_tensor.py zero STATE --mutate=parity`)")


def mp_monodromy(path, Nq):
    """the half-period monodromy of the grid operator in 256-bit arithmetic (python-flint, mpmath for the eigenvalues): the spatial truncation alone, with no float64 rounding to hide spurious modes"""
    from flint import arb, arb_mat, ctx
    import mpmath as mp
    ctx.prec = 256; mp.mp.dps = 70; typ, l = kw.get("type", "tensor"), int(kw.get("l", 0)); F, om, n = get_bg(path, Nq, kw["bg"]); steps = int(kw.get("steps", 150))
    half = np.pi / om; h = half / steps; m = 2 * (Nq + 1); cr = radau()[0]; r6 = arb(6).sqrt()
    Ah = [[(88 - 7 * r6) / 360, (296 - 169 * r6) / 1800, (-2 + 3 * r6) / 225], [(296 + 169 * r6) / 1800, (88 + 7 * r6) / 360, (-2 - 3 * r6) / 225], [(16 - r6) / 36, (16 + r6) / 36, arb(1) / 9]]
    taus = np.array([i * h + cr[j] * h for i in range(steps) for j in range(3)]); Ms = tau_matrices(typ, l, F, om, n, Nq, taus).reshape(steps, 3, m, m); hh = arb(float(h))
    Phi = arb_mat(m, m, [1 if i == j else 0 for i in range(m) for j in range(m)])
    for i in range(steps):
        Mi = [arb_mat(Ms[i, a].tolist()) for a in range(3)]
        B = arb_mat([[(1 if (a == b and r == c) else 0) - hh * Ah[a][b] * Mi[a][r, c] for b in range(3) for c in range(m)] for a in range(3) for r in range(m)])
        rhs = [Mi[a] * Phi for a in range(3)]; K = B.solve(arb_mat([[rhs[a][r, c] for c in range(m)] for a in range(3) for r in range(m)]))
        Phi = Phi + hh * arb_mat([[Ah[2][0] * K[r, c] + Ah[2][1] * K[m + r, c] + Ah[2][2] * K[2 * m + r, c] for c in range(m)] for r in range(m)])
    Pm = mp.matrix(m, m)
    for i in range(m):
        for j in range(m): Pm[i, j] = mp.mpf(Phi[i, j].mid().str(75, radius=False))
    lam = sorted([mp.log(mp.mpc(z)) / mp.mpf(float(half)) for z in mp.eig(Pm, left=False, right=False)], key=lambda z: -z.real)[:6]
    say(f"{os.path.basename(path)} {typ} l {l} Nq {Nq} steps {steps}: rightmost Floquet exponents (mod 2 i omega) in 256-bit arithmetic: " + ", ".join(mp.nstr(z, 6) for z in lam)); return int(lam[0].real > 1e-3)


def deltacheck(files):
    """each conv.py state's period against hp/data/solutions_all_D.csv (first solution), by a linear fit through the four rows nearest in D"""
    import conv
    rows = [(float(r["D"]), float(r["Delta"])) for r in csv.DictReader(open(os.path.join(HERE, "..", "..", "hp", "data", "solutions_all_D.csv"))) if r["solution"] == "1"]; Dt = np.array([r[0] for r in rows]); out = []
    for f in files:
        sv, x = conv.load(f); D, w = sv.unpack(x); D = 1 / sv.e + 2; Delta = 2 * np.pi / float(w); i = np.argsort(abs(Dt - D))[:4]; fit = np.polyfit(Dt[i] - D, [rows[k][1] for k in i], 1)[1]
        say(f"{os.path.basename(f)}: D {D:.4f}, M {sv.M}, J {sv.J}: Delta {Delta:.10f}, table {fit:.10f}, difference {Delta - fit:+.1e}"); out.append([os.path.basename(f), f"{D:.4f}", sv.M, sv.J, f"{Delta:.10f}", f"{fit:.10f}", f"{Delta - fit:+.2e}"])
    if "out" in kw:
        with open(kw["out"], "w", newline="") as h: wr = csv.writer(h, lineterminator="\n"); wr.writerow(["state", "D", "M", "J", "Delta", "Delta_table", "difference"]); wr.writerows(out)
    return 0


def scan(path):
    """the eigenvalue nearest -l and the three rightmost of one class for several Nq, for the first-order operator Op or (--second) the degenerate second-order form Op2"""
    typ, l, par, Mp = kw.get("type", "tensor"), int(kw.get("l", 0)), kw.get("parity", "odd"), int(kw["mp"])
    for Nq in [int(v) for v in kw["nqs"].split(",")]:
        F, om, n = get_bg(path, Nq, kw["bg"]); op = (Op2 if "second" in kw else Op)(typ, l, F, om, n, Nq, Mp, par); ev, vec = op.spectrum(); ok = np.abs(op.centre(vec)) < 0.6 + Mp / 4; e = ev[ok]
        tg = float(kw.get("target", -l)); say(f"{typ} l {l} {par} {os.path.basename(path)} {'second-order' if 'second' in kw else 'first-order'} Nq {Nq} Mp {Mp}: nearest {tg}: {np.round(e[np.argsort(abs(e - tg))[:1]], 4)}, rightmost {np.round(e[np.argsort(-e.real)[:3]], 3)}")
    return 0


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a[0] == "flat": sys.exit(int(bool(flat())))
    if a[0] == "zero": sys.exit(zero(a[1], int(kw["nq"]), int(kw["mp"])))
    if a[0] == "modes": sys.exit(modes(a[1], int(a[2]), a[3], int(kw["nq"]), int(kw["mp"])))
    if a[0] == "ladder": sys.exit(ladder())
    if a[0] == "zerocheck": sys.exit(zerocheck())
    if a[0] == "merge": sys.exit(merge())
    if a[0] == "md": sys.exit(md(a[1]))
    if a[0] == "controls": sys.exit(int(bool(controls())))
    if a[0] == "mp_monodromy": sys.exit(mp_monodromy(a[1], int(kw["nq"])))
    if a[0] == "deltacheck": sys.exit(deltacheck(kw["files"].split(",")))
    if a[0] == "scan": sys.exit(scan(a[1]))
    if a[0] == "bgcheck": sys.exit(bgcheck(a[1], int(kw["nq"])))
