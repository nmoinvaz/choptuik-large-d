#!/usr/bin/env python3
"""stokes_link_check3.py: a second program for proof/A_stokes_link.md at three harmonics, M = 3 (#364, #361).

It was written without reading stokes_link.py, conv.py, conv_mp.py or lateral_np.py. It shares with them the model's
equations (C_selection.md 4.1, in the form also used by stokes_link_check.py, the M = 1 check), python-flint, and the
stored zero of data/stokes_link.csv as a start and a comparison. In u = xi^2, with y = xi Y, sigma = xi^2 S, c = C,
s_mu = i mu omega, odd |mu| <= M for Y and S, even |nu| <= M + 1 for C, every product projected on its result:

    G = [C S] - (1 + s) Y,  E = [Y Y]/2,   u^2 Z' = H(u, Z) with
    H_Y = u G / 2,  H_S = ([C G] + u (-(2 + s) S + [[C E] Y])) / 2,  H_C = u^2 [C E] / 2.

The free data are A (Y_(0,1) = -i A) and D3 = Y_(0,3) (complex); Y_(0,-mu) = conj Y_(0,mu).

The fast solutions of the linearized equation, e^(-1/(2u)) u^b sum_m w_m u^m, are computed exactly by a recursion (b an
eigenvalue of -3/2 - s + T(C_1)). Their Y part is e^(-1/(2u)) u^(b+1) sum_m h_m u^m. The coefficients of the formal series
then grow like  Y_j / 2^j = sum_k K_k sum_m h_(k,m) 2^-m Gamma(j + gamma_k - m),  gamma_k = -(b_k + 1), and the jump is
Delta = Z+ - Z- = 2 pi i e^(-1/(2u)) sum_k K_k sum_m h_(k,m) 2^-m (2u)^(-gamma_k + m). Only the four constants K_k are
read from the coefficients; nothing is fitted to the jump. Z+ and Z- are integrated separately (nothing is reflected) by
Taylor steps in python-flint from the truncated series on arg u = +-3 pi/4 along the ray and then the arc to real u.
The modes are named by their dominant harmonic: 3 and -3 are the strong ones, 1 and -1 the weak ones.

  K0   the formal series solves u^2 Z' = H
  K1   the zero of the closed system (coefficients of u^(J+1) of harmonics 1 and 3 vanish) equals the stored one (--sol=1)
  K2   the linearization: A_0^2 = A_0/2, trace (M+1)/2, slow rows 0, and dH_Z/du gives the matrix -3/2 - s + T(C_1)
  K0b  the fast solutions solve the linearized equation (H differentiated numerically)
  K0c  the integrator reproduces the series at a point where the series is still accurate
  K0d  the jump changes by less than 1e-25 with more Taylor terms, shorter steps, a smaller start and more bits
  K3   radius of the coefficients at the zero
  K4   growth off the zero with exact h: residual, change between two windows, K_(-k) = conj K_k
  K5   jump by integration against the predicted jump, harmonics 1 and 3, at u = 0.02 and 0.01 (bar 1e-2, falling)
  K5w  the weak modes: (integrated - strong prediction) against the weak prediction (bar 1e-2)
  K5b  the jump at the zero over the jump off it (bar 1e-20)
  K7   two real directions of (A, omega, D3) that keep K_3 = 0 to first order: the jump of the weak modes alone
  K8   (--mode=compare, --sol=1) stokes_link.py's stored amplitudes, jumps (all 20 points), exponents and y+, redone here

Commands, from solver/inner_conv (about 15, 15 and 22 minutes, one process each), which write data/stokes_link_check3.csv:

    python3 stokes_link_check3.py --sol=1 --csv=data/stokes_link_check3.csv
    python3 stokes_link_check3.py --sol=2 --csv=data/stokes_link_check3.csv
    python3 stokes_link_check3.py --mode=compare --csv=data/stokes_link_check3.csv

--sol=2 exits 1: K3's bar on single ratios, set for solution 1, does not hold there (the nearest singularities are a
conjugate pair and the ratios beat; the block radii are rows of the CSV).

--start=A,omega,ReD3,ImD3 starts Newton there (it still runs to convergence at the last depth). Mutations, each must exit 1:
--mutate=sign (gamma -> -gamma), norm (pi for 2 pi), zero (a point 1e-6 off used as the zero), series (the recursion's
Y_(5,1) times 1 + 1e-6 after the zero is found), swap (the weak and strong modes exchange exponents), dir (K7's direction
tilted out of the null space by 1e-3), b (K2's formula matrix minus 1), fast (one w_m of the fast solutions times
1 + 1e-6, K0b), step (K0d's second setting coarse instead of fine), and with --mode=compare, stored (the points moved
by 2 delta, K8 and K8b) and zero (y+ taken a point 1e-6 off the zero, K8c). Needs no 80-bit longdouble."""
import cmath
import csv
import math
import os
import sys
import time
from operator import mul

import numpy as np
from flint import acb, acb_mat, acb_poly, arb, arb_mat, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
STORED = os.path.join(HERE, "data", "stokes_link.csv")
M = 3
ODD = list(range(-M, M + 1, 2))
EVEN = list(range(-M - 1, M + 2, 2))
NO, NE = len(ODD), len(EVEN)
NV = 2 * NO + NE
ZERO = acb(0)
# for each result, the pairs of input indices
CO = [[(k, ODD.index(m - n)) for k, n in enumerate(EVEN) if m - n in ODD] for m in ODD]      # even x odd -> odd
OO = [[(i, ODD.index(n - a)) for i, a in enumerate(ODD) if n - a in ODD] for n in EVEN]     # odd x odd -> even
EE = [[(k, EVEN.index(n - p)) for k, p in enumerate(EVEN) if n - p in EVEN] for n in EVEN]  # even x even -> even

T0 = time.time()


def log(s):
    print(f"{s}   [{time.time() - T0:.0f} s]", flush=True)


def sdot(a, b, n):
    return sum(map(mul, a[:n + 1], b[n::-1]), ZERO)


def s_of(w):
    return [acb(0, m * w) for m in ODD]


def y_data(p):
    """p = (A, omega, ReD3, ImD3) -> Y_0 over ODD"""
    A, _, d3r, d3i = p
    y = {1: acb(0, -A), -1: acb(0, A), 3: acb(d3r, d3i), -3: acb(d3r, -d3i)}
    return [y.get(m, ZERO) for m in ODD]


def series(p, J, bad=False):
    """formal solution to order J, as lists Y[i][j], S[i][j], C[k][j]"""
    s = s_of(p[1])
    Y = [[v] for v in y_data(p)]
    S = [[(1 + s[i]) * Y[i][0]] for i in range(NO)]
    C = [[acb(1) if n == 0 else ZERO] for n in EVEN]
    E = [[] for _ in EVEN]
    CE = [[] for _ in EVEN]
    for m in range(J):
        for k in range(NE):
            E[k].append((sum((sdot(Y[a], Y[b], m) for a, b in OO[k]), ZERO) / 2).mid())
        for k in range(NE):
            CE[k].append(sum((sdot(C[a], E[b], m) for a, b in EE[k]), ZERO).mid())
        new = []
        for i in range(NO):
            cey = sum((sdot(CE[k], Y[b], m) for k, b in CO[i]), ZERO)
            # sum_(a=1..m) 2 (m+1-a) C_a Y_(m+1-a)
            acc = ZERO
            for k, b in CO[i]:
                Ck, Yb = C[k], Y[b]
                for a in range(1, m + 1):
                    acc += Ck[a] * Yb[m + 1 - a] * (2 * (m + 1 - a))
            v = (((2 * m + 2 + s[i]) * S[i][m] - cey - acc) / (2 * (m + 1))).mid()
            if bad and m == 4 and ODD[i] == 1:
                v = v * (1 + arb("1e-6"))
            new.append(v)
        for i in range(NO):
            Y[i].append(new[i])
        for k in range(NE):
            C[k].append((CE[k][m] / (2 * (m + 1))).mid())
        newS = []
        for i in range(NO):
            v = (2 * (m + 1) + 1 + s[i]) * Y[i][m + 1]
            for k, b in CO[i]:
                Ck, Sb = C[k], S[b]
                for a in range(1, m + 2):
                    v -= Ck[a] * Sb[m + 1 - a]
            newS.append(v.mid())
        for i in range(NO):
            S[i].append(newS[i])
    return Y + S + C


def H(u, Z, w):
    s = s_of(w)
    Y, S, C = Z[:NO], Z[NO:2 * NO], Z[2 * NO:]
    G = [sum((C[k] * S[b] for k, b in CO[i]), ZERO) - (1 + s[i]) * Y[i] for i in range(NO)]
    E = [sum((Y[a] * Y[b] for a, b in OO[k]), ZERO) / 2 for k in range(NE)]
    CE = [sum((C[a] * E[b] for a, b in EE[k]), ZERO) for k in range(NE)]
    HY = [u * G[i] / 2 for i in range(NO)]
    HS = [(sum((C[k] * G[b] for k, b in CO[i]), ZERO)
           + u * (-(2 + s[i]) * S[i] + sum((CE[k] * Y[b] for k, b in CO[i]), ZERO))) / 2 for i in range(NO)]
    HC = [u * u * CE[k] / 2 for k in range(NE)]
    return HY + HS + HC


# ---------------------------------------------------------------- the zero

def closure(p, J, harmonics):
    Z = series(p, J + 1)
    out = []
    for m in harmonics:
        v = Z[ODD.index(m)][J + 1]
        out += [v.real, v.imag]
    return out


def newton(p, free, harmonics, J, tol, prec):
    """Newton in the parameters free for the coefficient of u^(J+1) of these harmonics; steps are capped at 0.05"""
    h = arb(2) ** (-(prec // 3))
    n = len(free)
    for it in range(30):
        f0 = closure(p, J, harmonics)
        cols = [closure([p[i] + (h if i == c else 0) for i in range(4)], J, harmonics) for c in free]
        Jm = arb_mat([[((cols[c][r] - f0[r]) / h).mid() for c in range(n)] for r in range(n)])
        d = Jm.solve(arb_mat([[-x.mid()] for x in f0]), algorithm="approx")
        step = max(abs(float(d[i, 0].mid())) for i in range(n))
        lam = min(1.0, 0.05 / step) if step else 1.0
        for k, c in enumerate(free):
            p[c] = (p[c] + d[k, 0] * lam).mid()
        log(f"   zero J={J} unknowns {free} it {it}: step {step:.2e}")
        if step < tol:
            return p
    raise SystemExit(f"FAIL Newton did not converge at J = {J}")


def find_zero(p, depths, prec, d3first):
    """p = (A, omega, ReD3, ImD3). d3first: D3 alone at the given A and omega first (harmonic 3), from the given D3."""
    ctx.prec = prec
    p = [arb(x) for x in p]
    if d3first:
        p = newton(p, [2, 3], [3], 40, 1e-20, prec)
    for J in depths:
        p = newton(p, [0, 1, 2, 3], [1, 3], J, 2.0 ** (-int((0.6 if J == depths[-1] else 0.15) * prec)), prec)
    return p


# ---------------------------------------------------------------- linearization and the fast solutions

def jac_series(Z, w, N):
    """A_n = coefficient of u^n of dH/dZ (u, Z(u)), n < N, as acb_mat"""
    s = s_of(w)

    def P(c):
        return acb_poly(c[:N])

    def cut(p):
        c = p.coeffs()[:N]
        return c + [ZERO] * (N - len(c))

    Y = [P(Z[i]) for i in range(NO)]
    S = [P(Z[NO + i]) for i in range(NO)]
    C = [P(Z[2 * NO + k]) for k in range(NE)]
    nil = acb_poly([])
    one = acb_poly([1])
    half = acb(1) / 2
    G = [acb_poly(cut(sum((C[k] * S[b] for k, b in CO[i]), nil) - (1 + s[i]) * Y[i])) for i in range(NO)]
    E = [acb_poly(cut(sum((Y[a] * Y[b] for a, b in OO[k]), nil) * half)) for k in range(NE)]
    CE = [acb_poly(cut(sum((C[a] * E[b] for a, b in EE[k]), nil))) for k in range(NE)]
    out = [[[ZERO] * NV for _ in range(NV)] for _ in range(N)]
    for col in range(NV):
        dY = [one if col == i else nil for i in range(NO)]
        dS = [one if col == NO + i else nil for i in range(NO)]
        dC = [one if col == 2 * NO + k else nil for k in range(NE)]
        dG = [sum((dC[k] * S[b] + C[k] * dS[b] for k, b in CO[i]), nil) - (1 + s[i]) * dY[i] for i in range(NO)]
        dE = [sum((Y[a] * dY[b] for a, b in OO[k]), nil) for k in range(NE)]
        dCE = [acb_poly(cut(sum((dC[a] * E[b] + C[a] * dE[b] for a, b in EE[k]), nil))) for k in range(NE)]
        dHY = [cut(dG[i] * half) for i in range(NO)]
        dHS1 = [cut(sum((dC[k] * G[b] + C[k] * dG[b] for k, b in CO[i]), nil) * half) for i in range(NO)]
        dHS2 = [cut((sum((dCE[k] * Y[b] + CE[k] * dY[b] for k, b in CO[i]), nil) - (2 + s[i]) * dS[i]) * half) for i in range(NO)]
        dHC = [cut(dCE[k] * half) for k in range(NE)]
        for i in range(NO):
            for n in range(N):
                out[n][i][col] = dHY[i][n - 1] if n >= 1 else ZERO
                out[n][NO + i][col] = dHS1[i][n] + (dHS2[i][n - 1] if n >= 1 else ZERO)
        for k in range(NE):
            for n in range(N):
                out[n][2 * NO + k][col] = dHC[k][n - 2] if n >= 2 else ZERO
    return [acb_mat([[out[n][r][c].mid() for c in range(NV)] for r in range(NV)]) for n in range(N)]


def fast_left_right(w, Z):
    """V: unit vectors of delta S. L: the linearized G at u = 0."""
    s = s_of(w)
    V = acb_mat([[1 if r == NO + i else 0 for i in range(NO)] for r in range(NV)])
    L = [[ZERO] * NV for _ in range(NO)]
    for i in range(NO):
        L[i][NO + i] = acb(1)
        L[i][i] = -(1 + s[i])
        for k, b in CO[i]:
            L[i][2 * NO + k] += Z[NO + b][0]
    return V, acb_mat(L)


def B_formula(Z, w):
    s = s_of(w)
    C1 = {n: Z[2 * NO + k][1] for k, n in enumerate(EVEN)}
    return acb_mat([[(C1.get(m - n, ZERO) - (arb(3) / 2 + s[i] if m == n else 0)) for n in ODD] for i, m in enumerate(ODD)])


def modes(Z, w, mm, bad=False):
    """the four fast solutions: exponent b, gamma and the vectors w_0 .. w_(mm+1) (13-vectors), named by dominant harmonic"""
    A = jac_series(Z, w, mm + 3)
    V, L = fast_left_right(w, Z)
    B = L * A[1] * V
    vals, R = B.eig(right=True, algorithm="approx")
    I = acb_mat([[1 if i == j else 0 for j in range(NO)] for i in range(NO)])
    out = {}
    for k in range(NO):
        b = vals[k].mid()
        mu = min(ODD, key=lambda m: abs(float(b.imag.mid()) + m * float(w.mid())))
        g = [R[i, k].mid() for i in range(NO)]
        g = [(x / g[ODD.index(mu)]).mid() for x in g]
        ws = [V * acb_mat([[x] for x in g])]
        for m in range(1, mm + 2):
            r = ws[m - 1] * (b + m - 1)
            for n in range(1, m + 1):
                r -= A[n] * ws[m - n]
            wsl = r * (-2)                                # the slow part (A_0 = P/2, so A_0 - 1/2 = -(1 - P)/2)
            t = A[1] * wsl
            for n in range(2, m + 2):
                t += A[n] * ws[m + 1 - n]
            c = (I * (b + m) - B).solve(L * t - L * wsl * (b + m), algorithm="approx")
            v = wsl + V * c
            if bad and m == 3:
                v = v * (1 + arb("1e-6"))
            ws.append(acb_mat([[v[i, 0].mid()] for i in range(NV)]))
        out[mu] = dict(b=b, gamma=(-(b + 1)).mid(), w=ws)
    assert sorted(out) == ODD, f"modes not separated: {sorted(out)}"
    return out, A


def h_of(mode, m, i):
    return mode["w"][m + 1][i, 0]


def fit_K(Z, md, gam, j0, j1, mm):
    """K_k from Y_j / 2^j = sum_k K_k sum_m h_(k,m) 2^-m Gamma(j + gamma_k - m), least squares over j0..j1"""
    rows, rhs = [], []
    for j in range(j0, j1 + 1):
        scale = 1 / abs(acb(j - arb("3.22")).gamma())
        cols = []
        for mu in ODD:
            gm = gam[mu]
            G = (acb(j) + gm).gamma()
            tot = [ZERO] * NO
            top = min(mm, j // 2)
            z = acb(j) + gm
            p2 = arb(1)
            for m in range(top + 1):
                for i in range(NO):
                    tot[i] += h_of(md[mu], m, i) * G * p2
                z = z - 1
                G = G / z
                p2 = p2 / 2
            cols.append(tot)
        for i in range(NO):
            rows.append([(cols[c][i] * scale).mid() for c in range(NO)])
            rhs.append((Z[i][j] / arb(2) ** j * scale).mid())
    A = acb_mat(rows)
    bb = acb_mat([[x] for x in rhs])
    Ah = A.conjugate().transpose()
    x = (Ah * A).solve(Ah * bb, algorithm="approx")
    r = A * x - bb
    res = max(float((abs(r[i, 0]) / abs(bb[i, 0])).mid()) for i in range(len(rhs)))
    return {mu: x[c, 0].mid() for c, mu in enumerate(ODD)}, res


def predicted(md, K, gam, u, mm, which, norm):
    """norm i e^(-1/(2u)) sum_(k in which) K_k sum_(m <= m*) h_(k,m) 2^-m (2u)^(-gamma_k + m), cut at the smallest term.
    Returns the values over ODD and the size of the smallest terms."""
    u = arb(u)
    tot = [ZERO] * NO
    small = [0.0] * NO
    for mu in which:
        base = acb(2 * u) ** (-gam[mu])
        terms = []
        p = acb(1)
        for m in range(mm + 1):
            terms.append([h_of(md[mu], m, i) * p for i in range(NO)])
            p = p * u                                      # 2^-m (2u)^m = u^m
        mags = [max(float(abs(x).mid()) for x in t) for t in terms]
        cut = min(range(1, mm + 1), key=lambda m: mags[m])
        for i in range(NO):
            tot[i] += K[mu] * base * sum((terms[m][i] for m in range(cut + 1)), ZERO)
            small[i] += float(abs(K[mu] * base * terms[cut][i]).mid())
    f = acb(0, norm) * (-1 / (2 * u)).exp()
    return [f * t for t in tot], [float(abs(f).mid()) * x for x in small]


# ---------------------------------------------------------------- integration

def taylor_step(z0, uc, h, w, N):
    """Z(uc + h) from Z(uc) = z0 by N terms of the Taylor series of u^2 Z' = H"""
    s = s_of(w)
    Y = [[z0[i]] for i in range(NO)]
    S = [[z0[NO + i]] for i in range(NO)]
    C = [[z0[2 * NO + k]] for k in range(NE)]
    Z = Y + S + C
    G = [[] for _ in ODD]
    T = [[] for _ in ODD]
    E = [[] for _ in EVEN]
    CE = [[] for _ in EVEN]
    uc2 = uc * uc
    inv = 1 / uc2
    for n in range(N):
        for i in range(NO):
            G[i].append((sum((sdot(C[k], S[b], n) for k, b in CO[i]), ZERO) - (1 + s[i]) * Y[i][n]).mid())
        for k in range(NE):
            E[k].append((sum((sdot(Y[a], Y[b], n) for a, b in OO[k]), ZERO) / 2).mid())
        for k in range(NE):
            CE[k].append(sum((sdot(C[a], E[b], n) for a, b in EE[k]), ZERO).mid())
        Hn = []
        for i in range(NO):
            T[i].append((sum((sdot(CE[k], Y[b], n) for k, b in CO[i]), ZERO) - (2 + s[i]) * S[i][n]).mid())
        for i in range(NO):
            v = uc * G[i][n]
            if n:
                v += G[i][n - 1]
            Hn.append(v / 2)
        for i in range(NO):
            v = sum((sdot(C[k], G[b], n) for k, b in CO[i]), ZERO) + uc * T[i][n]
            if n:
                v += T[i][n - 1]
            Hn.append(v / 2)
        for k in range(NE):
            v = uc2 * CE[k][n]
            if n:
                v += 2 * uc * CE[k][n - 1]
            if n > 1:
                v += CE[k][n - 2]
            Hn.append(v / 2)
        new = []
        for q in range(NV):
            v = Hn[q] - 2 * n * uc * Z[q][n]
            if n > 1:
                v -= (n - 1) * Z[q][n - 1]
            new.append((v * inv / (n + 1)).mid())
        for q in range(NV):
            Z[q].append(new[q])
    out, tail = [], 0.0
    ah = float(abs(h).mid())
    for q in range(NV):
        v = ZERO
        for c in reversed(Z[q]):
            v = v * h + c
        out.append(v.mid())
        tail = max(tail, float(abs(Z[q][N]).mid() * arb(ah) ** N))
    return out, tail


def series_at(Z, u, J):
    """the truncated formal series, cut at its smallest term; returns values and that term"""
    mags = []
    p = acb(1)
    pw = []
    for j in range(J + 1):
        pw.append(p)
        mags.append(max(float((abs(Z[q][j] * p)).mid()) for q in range(NV)))
        p = p * u
    cut = min(range(20, J + 1), key=lambda j: mags[j])
    return [sum((Z[q][j] * pw[j] for j in range(cut)), ZERO).mid() for q in range(NV)], mags[cut]


def lateral(Z, J, w, u1, sgn, opt):
    """Z+ (sgn = 1) or Z- (sgn = -1) at real u1: from |u0| on arg u = sgn 3 pi/4 along the ray to |u| = u1, then the arc"""
    N, theta, u0abs = opt["N"], arb(opt["theta"]), arb(opt["u0"])
    phi = arb.pi() * 3 * sgn / 4
    ray = acb(0, phi).exp()
    z, first = series_at(Z, (u0abs * ray).mid(), J)
    tail = 0.0
    r = u0abs
    u1 = arb(u1)
    while r < u1 * (1 - arb("1e-30")):
        rn = (r * (1 + theta)).mid()
        if not rn < u1:
            rn = u1
        uc = (r * ray).mid()
        z, t = taylor_step(z, uc, ((rn - r) * ray).mid(), w, N)
        tail = max(tail, t)
        r = rn
    nstep = int(float((abs(phi) / theta).mid())) + 1
    for k in range(nstep):
        a = (phi * (nstep - k) / nstep).mid()
        b = (phi * (nstep - k - 1) / nstep).mid()
        uc = (u1 * acb(0, a).exp()).mid()
        un = (u1 * acb(0, b).exp()).mid() if k < nstep - 1 else acb(u1)
        z, t = taylor_step(z, uc, (un - uc).mid(), w, N)
        tail = max(tail, t)
    return z, max(tail, first)


def jump(Z, J, w, u1, opt):
    ctx_prec = ctx.prec
    ctx.prec = opt["prec"]
    Zl = [[v for v in c] for c in Z]
    zp, ep = lateral(Zl, J, w, u1, 1, opt)
    zm, em = lateral(Zl, J, w, u1, -1, opt)
    ctx.prec = ctx_prec
    return [(zp[i] - zm[i]).mid() for i in range(NO)], max(ep, em)


# ---------------------------------------------------------------- checks

def num(x, d=6):
    c = complex(float(x.real.mid()), float(x.imag.mid()))
    return f"{c.real:.{d}e}{c.imag:+.{d}e}j"


def aabs(x):
    return float(abs(x).mid())


def rel(a, b, ref):
    return float((abs(a - b) / abs(ref)).mid())


def compare(p0, J, mm, opt, mut, put, check):
    """K8: stokes_link.py's stored M = 3 rows, at its own points, rebuilt here from this program's zero.
    Its a_k is the coefficient of Gamma(j + gamma_k) in D_(j,1) / 2^j, which is K_k h_(k,0,1) here; its JD1 is the jump of
    y = xi Y at xi = 1/4, so u = 1/16."""
    st = {}
    with open(STORED) as f:
        for r in csv.DictReader(f):
            if r["M"] == str(M):
                st[(r["point"], r["quantity"])] = r["value"]
    i1 = ODD.index(1)
    xi, u1 = arb("0.25"), "0.0625"
    worst = dict(strong=0.0, weak=0.0, jump=0.0, gamma=0.0)
    idx = {"D0im": 0, "w": 1, "D1re": 2, "D1im": 3}         # D0 = -i A, D1 = D3
    moves = [(f"{c}{'+' if s > 0 else '-'}", [(c, s)]) for c in ("w", "D0im", "D1re", "D1im") for s in (1, -1)]
    moves += [("w+2", [("w", 2)]), ("w+D0im+", [("w", 1), ("D0im", 1)])]
    for d, (name, mv) in [(d, m) for d in ("1e-06", "1e-07") for m in moves]:
        tag = f"{name}@{d}"
        dd = arb(d) * (2 if mut == "stored" else 1)
        p = list(p0)
        for c, s in mv:                                     # its moves are relative
            p[idx[c]] = (p[idx[c]] * (1 + s * dd)).mid()
        Z = series(p, J)
        md, _ = modes(Z, p[1], mm)
        gam = {mu: md[mu]["gamma"] for mu in ODD}
        K, res = fit_K(Z, md, gam, J - 40, J, mm)
        for k, mu in enumerate(ODD):                       # its a0..a3 are ordered by Im gamma: -3, -1, 1, 3
            mine = K[mu] * h_of(md[mu], 0, i1)
            theirs = acb_of(st[(tag, f"a{k}")])
            e = rel(mine, theirs, mine)
            kind = "strong" if abs(mu) == 3 else "weak"
            worst[kind] = max(worst[kind], e)
            put("compare", tag, "", mu, "a_here", num(mine, 12))
            put("compare", tag, "", mu, "a_relative_difference", f"{e:.3e}")
            if tag == "w+@1e-06":
                worst["gamma"] = max(worst["gamma"], rel(gam[mu], acb_of(st[("w+", f"gamma{k}")]), gam[mu]))
        D, _ = jump(Z, J, p[1], u1, opt)
        mine = D[i1] * xi
        e = rel(mine, acb_of(st[(tag, "JD1")]), mine)
        worst["jump"] = max(worst["jump"], e)
        put("compare", tag, u1, 1, "JD1_here", num(mine, 12))
        put("compare", tag, u1, 1, "JD1_relative_difference", f"{e:.3e}")
        log(f"   {tag}: a_k differ by {max(rel(K[m] * h_of(md[m], 0, i1), acb_of(st[(tag, f'a{k}')]), K[m] * h_of(md[m], 0, i1)) for k, m in enumerate(ODD) if abs(m) == 3):.1e} (strong), "
            f"{max(rel(K[m] * h_of(md[m], 0, i1), acb_of(st[(tag, f'a{k}')]), K[m] * h_of(md[m], 0, i1)) for k, m in enumerate(ODD) if abs(m) == 1):.1e} (weak); JD1 by {e:.1e}")
    pz = list(p0)
    if mut == "zero":
        pz[0] = (pz[0] * (1 + arb("1e-6"))).mid()           # a point off the zero, used as the zero
    Z = series(pz, J)
    ctx_prec = ctx.prec
    ctx.prec = opt["prec"]
    zp, _ = lateral(Z, J, pz[1], u1, 1, opt)
    ctx.prec = ctx_prec
    ssum = sum((Z[i1][j] * xi ** (2 * j + 1) for j in range(121)), ZERO)     # past j = 200 it diverges
    for name, mine, key in (("yplus_1_lateral", zp[i1] * xi, "yplus_1_lateral"), ("yplus_1_series_sum", ssum, "yplus_1_series_sum")):
        e = rel(mine, acb_of(st[("zero", key)]), mine)
        put("compare", "zero", u1, 1, f"{name}_here", num(mine, 12))
        put("compare", "zero", u1, 1, f"{name}_relative_difference", f"{e:.3e}")
        worst[name] = e
    check("K8 amplitudes", worst["strong"] < 1e-6 and worst["weak"] < 5e-2 and worst["gamma"] < 1e-9,
          f"stored a_k against K_k g_k at {2 * len(moves)} points: strong {worst['strong']:.1e}, weak {worst['weak']:.1e}; exponents {worst['gamma']:.1e}")
    check("K8b jump", worst["jump"] < 1e-4, f"stored JD1 against xi Delta_1 integrated here at {2 * len(moves)} points: at most {worst['jump']:.1e}")
    check("K8c y+ at the zero", worst["yplus_1_lateral"] < 1e-9 and worst["yplus_1_series_sum"] < 1e-9,
          f"stored y+_1(1/4): by integration {worst['yplus_1_lateral']:.1e}, by the series sum {worst['yplus_1_series_sum']:.1e}")


def acb_of(s):
    z = complex(s)
    return acb(arb(z.real), arb(z.imag))


def write_csv(path, label, rows):
    old = []
    if os.path.exists(path):
        with open(path, newline="") as f:
            old = [r for r in list(csv.reader(f))[1:] if r[0] != label]
    new = [[label] + [str(x) for x in r] for r in rows]
    with open(path, "w", newline="") as f:
        wr = csv.writer(f, lineterminator="\n")
        wr.writerow(["solution", "kind", "point", "u", "harmonic", "quantity", "value"])
        wr.writerows(sorted(old + new, key=lambda r: r[0]))


def main():
    kw = dict(x[2:].split("=", 1) for x in sys.argv[1:] if x.startswith("--"))
    mut = kw.get("mutate")
    assert mut in (None, "sign", "norm", "zero", "series", "swap", "dir", "b", "fast", "step", "stored")
    sol = int(kw.get("sol", 1))
    prec = int(kw.get("prec", 1200))
    J = int(kw.get("J", 260))
    mm = int(kw.get("mm", 120))
    us = [x for x in kw.get("us", "0.02,0.01").split(",")]
    opt = dict(N=int(kw.get("N", 70)), theta=kw.get("theta", "0.1"), u0=kw.get("u0", "0.002"), prec=int(kw.get("iprec", 400)))
    ctx.prec = prec
    fails, rows = [], []

    def check(name, ok, text):
        log(("ok   " if ok else "FAIL ") + name + ": " + text)
        rows.append(("check", name, "", "", "pass" if ok else "fail", text))
        if not ok:
            fails.append(name)

    def put(kind, point, u, harm, quantity, value):
        rows.append((kind, point, u, harm, quantity, value))

    # ---- the zero
    winf = arb("3.88177304253162692686071294039") / arb("1.0156030948577332960")
    ref = {}
    with open(STORED) as f:
        for r in csv.DictReader(f):
            if r["M"] == str(M) and r["kind"] == "zero":
                ref[r["quantity"]] = r["value"]
    if "start" in kw:
        p0 = find_zero(kw["start"].split(","), [200], prec, False)
    else:
        start = [ref["A"][:14], ref["omega"][:14]] if sol == 1 else ["3.7706", arb("1.1286") * winf]
        p0 = find_zero(start + [0, 0], [60, 100, 140, 200], prec, True)
    if kw.get("mode") == "compare":
        compare(p0, J, mm, opt, mut, put, check)
        log("done; " + ("FAILED: " + ", ".join(fails) if fails else "all checks pass"))
        if "csv" in kw and not mut:
            write_csv(kw["csv"], "compare", rows)
        sys.exit(1 if fails else 0)
    if mut == "zero":
        p0[0] = (p0[0] * (1 + arb("1e-6"))).mid()           # a point off the zero, used as the zero from here on
    A, w, d3r, d3i = p0
    for name, v in zip(("A", "omega", "D3re", "D3im"), p0):
        put("zero", "zero", "", "", name, v.str(40, radius=False))
    put("zero", "zero", "", "", "omega_over_winf", (w / winf).str(20, radius=False))
    put("zero", "zero", "", "", "Delta", (2 * arb.pi() / w).str(30, radius=False))
    log(f"zero of solution {sol}: A {float(A.mid()):.12f}, omega {float(w.mid()):.12f} (omega/omega_inf {float((w / winf).mid()):.8f}), "
        f"D3 {float(d3r.mid()):.10f} {float(d3i.mid()):+.10f}i")
    Z0 = series(p0, J, bad=(mut == "series"))
    i1, i3 = ODD.index(1), ODD.index(3)
    for i, m in ((i1, 1), (i3, 3)):
        for j in (40, 60, 80, 100, 120, 140):
            put("zero", "zero", "", m, f"log10_top_j{j}", f"{float((abs(Z0[i][j]).log() / arb(10).log()).mid()):.6f}")
    if sol == 1:
        dA = aabs(A - arb(ref["A"]))
        dw = aabs(w - arb(ref["omega"]))
        dtop = max(abs(float((abs(Z0[i3][j]).log() / arb(10).log()).mid()) - float(ref[f"log10_top_j{j}"])) for j in (40, 60, 80, 100, 120, 140))   # top harmonic
        put("compare", "zero", "", "", "A_minus_stored", f"{dA:.3e}")
        put("compare", "zero", "", "", "omega_minus_stored", f"{dw:.3e}")
        put("compare", "zero", "", 3, "max_log10_top_minus_stored", f"{dtop:.3e}")
        check("K1 zero against stored", dA < 1e-25 and dw < 1e-25 and dtop < 1e-5,
              f"A - stored {dA:.1e}, omega - stored {dw:.1e}, log10|D_(j,3)| j 40..140 differ by at most {dtop:.1e}")
    # ---- K0
    u = arb("0.0007")
    Ncut = 90
    Zu = [sum((Z0[q][j] * u ** j for j in range(Ncut)), ZERO) for q in range(NV)]
    dZu = [sum((Z0[q][j] * j * u ** (j - 1) for j in range(1, Ncut)), ZERO) for q in range(NV)]
    Hv = H(u, Zu, w)
    res0 = max(aabs(u * u * dZu[q] - Hv[q]) for q in range(NV)) / max(aabs(x) for x in Hv)
    check("K0 series solves the system", res0 < 1e-60, f"|u^2 Z' - H|/|H| = {res0:.1e} at u = 7e-4, {Ncut} terms")
    # ---- K2
    md0, A0s = modes(Z0, w, mm, bad=(mut == "fast"))
    V, L = fast_left_right(w, Z0)
    A0 = A0s[0]
    P = A0 * A0 * 2 - A0
    nil = max(aabs(P[r, c]) for r in range(NV) for c in range(NV))
    tr = sum((A0[q, q] for q in range(NV)), ZERO)
    slow = max(aabs(A0[r, c]) for r in list(range(NO)) + list(range(2 * NO, NV)) for c in range(NV))
    dVL = A0 * 2 - V * L
    dvl = max(aabs(dVL[r, c]) for r in range(NV) for c in range(NV))
    Bn = L * A0s[1] * V
    Bf = B_formula(Z0, w)
    if mut == "b":
        Bf -= acb_mat([[1 if i == j else 0 for j in range(NO)] for i in range(NO)])
    dB = max(aabs(Bn[r, c] - Bf[r, c]) for r in range(NO) for c in range(NO))
    check("K2 linearization", nil < 1e-100 and aabs(tr - arb(M + 1) / 2) < 1e-100 and slow == 0 and dvl < 1e-100 and dB < 1e-100,
          f"|2 A0^2 - A0| {nil:.1e}, trace {num(tr, 3)}, slow rows of A0 {slow:.1e}, |2 A0 - V L| {dvl:.1e}, |L A1 V - formula| {dB:.1e}")
    for mu in ODD:
        g = md0[mu]["gamma"]
        put("exponent", "zero", "", mu, "gamma", num(g, 10))
        log(f"   mode {mu:+d}: gamma = {num(g, 10)}; harmonics -3,-1,1,3 of w0: " + " ".join(f"{aabs(md0[mu]['w'][0][NO + i, 0]):.3f}" for i in range(NO)))
    # ---- K0b: fast solutions solve the linearized equation
    uu = arb("0.0004")
    Ncut = 40
    Zu = [sum((Z0[q][j] * uu ** j for j in range(120)), ZERO) for q in range(NV)]
    worst = 0.0
    eps = arb(10) ** -80
    for mu in (1, 3):
        b = md0[mu]["b"]
        v = [sum((md0[mu]["w"][m][q, 0] * uu ** m for m in range(Ncut)), ZERO) for q in range(NV)]
        dv = [sum((md0[mu]["w"][m][q, 0] * m * uu ** (m - 1) for m in range(1, Ncut)), ZERO) for q in range(NV)]
        hp = H(uu, [Zu[q] + eps * v[q] for q in range(NV)], w)
        hm = H(uu, [Zu[q] - eps * v[q] for q in range(NV)], w)
        lhs = [v[q] / 2 + uu * b * v[q] + uu * uu * dv[q] for q in range(NV)]
        err = max(aabs(lhs[q] - (hp[q] - hm[q]) / (2 * eps)) for q in range(NV)) / max(aabs(x) for x in lhs)
        worst = max(worst, err)
    check("K0b fast solutions", worst < 1e-35, f"|u^2 delta' - H_Z delta| / |.| = {worst:.1e} at u = 4e-4, {Ncut} terms")
    # ---- K0c: integrator against the series
    ctx.prec = opt["prec"]
    u0 = arb(opt["u0"])
    ray = acb(0, arb.pi() * 3 / 4).exp()
    z, _ = series_at(Z0, (u0 * ray).mid(), J)
    r = u0
    for k in range(5):
        z, _ = taylor_step(z, (r * ray).mid(), (r * arb(opt["theta"]) * ray).mid(), w, opt["N"])
        r = (r * (1 + arb(opt["theta"]))).mid()
    zs, term = series_at(Z0, (r * ray).mid(), J)
    d = max(aabs(z[q] - zs[q]) for q in range(NV))
    ctx.prec = prec
    check("K0c integrator", d < 1e-55, f"|Taylor steps - series| = {d:.1e} at |u| = {float(r.mid()):.5f} on arg 3 pi/4 (series' smallest term {term:.1e})")
    # ---- K3
    ratios = {}
    for i, m in ((i1, 1), (i3, 3)):
        r = [float((abs(Z0[i][j + 1]) / abs(Z0[i][j])).mid()) for j in range(60, 120)]
        rho = float((-(abs(Z0[i][120] / Z0[i][60]).log()) / 60).exp().mid())
        ratios[m] = (max(r), rho)
        put("zero", "zero", "", m, "max_ratio_j60_120", f"{max(r):.4f}")
        put("zero", "zero", "", m, "rho_j60_120", f"{rho:.5f}")
        for j in (60, 100, 140):                        # single ratios beat when the nearest singularities are a pair
            put("zero", "zero", "", m, f"rho_block_j{j}_{j + 40}", f"{float((-(abs(Z0[i][j + 40] / Z0[i][j]).log()) / 40).exp().mid()):.5f}")
        y = [complex(float((Z0[i][120 + k] / Z0[i][120]).real.mid()), float((Z0[i][120 + k] / Z0[i][120]).imag.mid())) for k in range(4)]
        det = y[1] * y[1] - y[0] * y[2]                 # y_(k+2) = a y_(k+1) + b y_k: the two nearest singularities are 1 / roots
        ra, rb = (y[2] * y[1] - y[3] * y[0]) / det, (y[3] * y[1] - y[2] * y[2]) / det
        for n, sg in enumerate((1, -1)):
            x = 1 / ((ra + sg * cmath.sqrt(ra * ra + 4 * rb)) / 2)
            put("zero", "zero", "", m, f"singularity_{n + 1}_abs_u_j120", f"{abs(x):.5f}")
            put("zero", "zero", "", m, f"singularity_{n + 1}_arg_u_over_pi_j120", f"{cmath.phase(x) / math.pi:.4f}")
    lim = (0.07, 0.10) if sol == 1 else (0.0, 1.0)
    check("K3 radius at the zero", all(v[0] < 40 and lim[0] < v[1] < lim[1] for v in ratios.values()),
          ", ".join(f"harmonic {m}: ratio at most {v[0]:.2f} (j 60..120), radius {v[1]:.4f}" for m, v in ratios.items()))
    # ---- points off the zero
    d1 = arb("0.001")
    pts = {"A+": [A * (1 + d1), w, d3r, d3i], "w+": [A, w * (1 + d1), d3r, d3i], "D3+": [A, w, d3r + d1 / 10, d3i + d1 / 10]}
    use = kw.get("points", "A+,w+,D3+").split(",")
    norm = 1 if mut == "norm" else 2
    norm = arb.pi() * norm

    def gammas(md):
        gam = {mu: md[mu]["gamma"] for mu in ODD}
        if mut == "sign":
            gam = {mu: -g for mu, g in gam.items()}
        if mut == "swap":
            gam = {1: gam[3], 3: gam[1], -1: gam[-3], -3: gam[-1]}
        return gam

    off = {}
    k4 = [0.0, 0.0, 0.0]
    k5 = {}
    k5w = {}
    for tag in use:
        p = pts[tag]
        Z = series(p, J, bad=(mut == "series"))
        md, _ = modes(Z, p[1], mm)
        gam = gammas(md)
        K, res = fit_K(Z, md, gam, J - 40, J, mm)
        K2, _ = fit_K(Z, md, gam, J - 90, J - 50, mm)
        change = max(rel(K[mu], K2[mu], K[mu]) for mu in ODD)
        conj = max(rel(K[-mu], K[mu].conjugate(), K[mu]) for mu in (1, 3))
        ratio = aabs(Z[i1][250] / Z[i1][249]) / 250
        k4 = [max(k4[0], res), max(k4[1], change), max(k4[2], conj)]
        for mu in ODD:
            put("amplitude", tag, "", mu, "K", num(K[mu], 12))
            put("exponent", tag, "", mu, "gamma", num(gam[mu], 10))
        put("amplitude", tag, "", "", "fit_residual", f"{res:.3e}")
        put("amplitude", tag, "", "", "window_change_per_mode", f"{change:.3e}")
        put("amplitude", tag, "", "", "weak_over_strong", f"{aabs(K[1]) / aabs(K[3]):.3e}")
        put("amplitude", tag, "", 1, "ratio_over_j_250", f"{ratio:.4f}")
        log(f"   point {tag}: |K_3| {aabs(K[3]):.6e}, |K_1| {aabs(K[1]):.6e}, |K_1/K_3| {aabs(K[1]) / aabs(K[3]):.3e}; "
            f"fit residual {res:.1e}, window change {change:.1e}, ratio/j {ratio:.3f}")
        off[tag] = dict(p=p, K=K, md=md, gam=gam)
        for u1 in us + (["0.04"] if tag == use[0] else []):
            D, ierr = jump(Z, J, p[1], u1, opt)
            full, small = predicted(md, K, gam, u1, mm, ODD, norm)
            strong, _ = predicted(md, K, gam, u1, mm, (3, -3), norm)
            weak, _ = predicted(md, K, gam, u1, mm, (1, -1), norm)
            off[tag][("D", u1)] = D
            for i, m in ((i1, 1), (i3, 3)):
                e = rel(D[i], full[i], D[i])
                ew = rel(D[i] - strong[i], weak[i], weak[i])
                cutrel = small[i] / aabs(D[i])
                put("jump", tag, u1, m, "integrated", num(D[i], 12))
                put("jump", tag, u1, m, "predicted", num(full[i], 12))
                put("jump", tag, u1, m, "predicted_weak_only", num(weak[i], 12))
                put("jump", tag, u1, m, "relative_difference", f"{e:.3e}")
                put("jump", tag, u1, m, "smallest_term_over_jump", f"{cutrel:.3e}")
                put("jump", tag, u1, m, "weak_over_jump", f"{aabs(weak[i]) / aabs(D[i]):.3e}")
                put("jump", tag, u1, m, "integrated_minus_strong_vs_weak", f"{ew:.3e}")
                put("jump", tag, u1, m, "integration_tail", f"{ierr:.3e}")
                log(f"   jump {tag} u={u1} harmonic {m}: integrated {num(D[i])}, predicted {num(full[i])}, relative difference {e:.2e} "
                    f"(smallest term/jump {cutrel:.1e}); weak part/jump {aabs(weak[i]) / aabs(D[i]):.1e}, "
                    f"(integrated - strong) against weak {ew:.2e}; integration tail {ierr:.1e}")
                if u1 in us:
                    k5[(tag, u1, m)] = e
                    k5w[(tag, u1, m)] = ew
    fine = dict(opt, N=opt["N"] + 25, theta="0.08", u0="0.0015", prec=opt["prec"] + 200)
    if mut == "step":
        fine = dict(opt, N=14, theta="0.3")
    Zf = series(off[use[0]]["p"], J, bad=(mut == "series"))
    worsti = 0.0
    for u1 in us:
        D, _ = jump(Zf, J, off[use[0]]["p"][1], u1, fine)
        for i, m in ((i1, 1), (i3, 3)):
            q = rel(D[i], off[use[0]][("D", u1)][i], D[i])
            worsti = max(worsti, q)
            put("jump", use[0], u1, m, "integration_change_finer_steps", f"{q:.3e}")
    check("K0d integration error", worsti < 1e-25,
          f"Delta at {use[0]} with more Taylor terms, shorter steps, a smaller start and 200 more bits changes by at most {worsti:.1e} (relative)")
    check("K4 growth of the coefficients", k4[0] < 1e-30 and k4[1] < 1e-20 and k4[2] < 1e-30,
          f"exact h: fit residual {k4[0]:.1e}, change of each K between windows {k4[1]:.1e}, K_(-k) - conj K_k {k4[2]:.1e}")
    fall = all(k5[(t, us[1], m)] <= max(k5[(t, us[0], m)], 1e-12) for t in use for m in (1, 3))
    check("K5 jump", max(k5.values()) < 1e-2 and fall,
          f"worst relative difference at u = {us[0]}: {max(v for k, v in k5.items() if k[1] == us[0]):.2e}, at u = {us[1]}: "
          f"{max(v for k, v in k5.items() if k[1] == us[1]):.2e}; falling for every point and harmonic: {fall}")
    check("K5w weak modes", max(v for k, v in k5w.items() if k[1] == us[1]) < 1e-2,
          f"(integrated - strong) against weak, worst at u = {us[1]}: {max(v for k, v in k5w.items() if k[1] == us[1]):.2e}, at u = {us[0]}: "
          f"{max(v for k, v in k5w.items() if k[1] == us[0]):.2e}")
    # ---- K5b: at the zero
    Zz = series(p0, J, bad=(mut == "series"))
    worstz = 0.0
    for u1 in us:
        D, ierr = jump(Zz, J, w, u1, opt)
        for i, m in ((i1, 1), (i3, 3)):
            q = aabs(D[i]) / aabs(off[use[0]][("D", u1)][i])
            worstz = max(worstz, q)
            put("zero_jump", "zero", u1, m, "abs_jump", f"{aabs(D[i]):.3e}")
            put("zero_jump", "zero", u1, m, "over_jump_off", f"{q:.3e}")
    check("K5b jump at the zero", worstz < 1e-20, f"|Delta| at the zero over |Delta| at {use[0]}: at most {worstz:.1e}")
    # ---- K7: directions with K_3 = 0 to first order
    h = arb(10) ** -40
    cols = []
    md, _ = modes(Z0, w, mm)
    Kz, _ = fit_K(Z0, md, gammas(md), J - 40, J, mm)
    for c in range(4):
        p = [p0[i] + (h if i == c else 0) for i in range(4)]
        Z = series(p, J, bad=(mut == "series"))
        md, _ = modes(Z, p[1], mm)
        K, _ = fit_K(Z, md, gammas(md), J - 40, J, mm)
        dK3, dK1 = (K[3] - Kz[3]) / h, (K[1] - Kz[1]) / h
        cols.append([dK3.real.mid(), dK3.imag.mid(), dK1.real.mid(), dK1.imag.mid()])
    J4 = [[cols[c][r] for c in range(4)] for r in range(4)]
    for r, nm in enumerate(("ReK3", "ImK3", "ReK1", "ImK1")):
        for c, pn in enumerate(("A", "omega", "D3re", "D3im")):
            put("jacobian", "zero", "", "", f"d{nm}_d{pn}", J4[r][c].str(12, radius=False))
    sv = np.linalg.svd(np.array([[float(x.mid()) for x in r] for r in J4]), compute_uv=False)
    for n, x in enumerate(sv):
        put("jacobian", "zero", "", "", f"singular_value_{n + 1}", f"{x:.4e}")
    log("   d(K_3, K_1)/d(A, omega, D3): singular values " + " ".join(f"{x:.3e}" for x in sv))
    pairs = [(a, b) for a in range(4) for b in range(a + 1, 4)]
    a, b = max(pairs, key=lambda q: aabs(acb(J4[0][q[0]] * J4[1][q[1]] - J4[0][q[1]] * J4[1][q[0]])))
    free = [c for c in range(4) if c not in (a, b)]
    Mp = arb_mat([[J4[0][a], J4[0][b]], [J4[1][a], J4[1][b]]])
    dirs = []
    for c in free:
        y = Mp.solve(arb_mat([[-J4[0][c]], [-J4[1][c]]]), algorithm="approx")
        d = [arb(0)] * 4
        d[c], d[a], d[b] = arb(1), y[0, 0].mid(), y[1, 0].mid()
        nrm = sum((x * x for x in d), arb(0)).sqrt()
        d = [(x / nrm).mid() for x in d]
        if mut == "dir":
            g = [J4[0][i] for i in range(4)]
            gn = sum((x * x for x in g), arb(0)).sqrt()
            d = [(d[i] + arb("1e-3") * g[i] / gn).mid() for i in range(4)]
        dirs.append(d)
    eps = arb(10) ** -12
    k7 = dict(strong=0.0, full=0.0, weak=0.0)
    for n, d in enumerate(dirs):
        tag = f"dir{n + 1}"
        p = [(p0[i] + eps * d[i]).mid() for i in range(4)]
        Z = series(p, J, bad=(mut == "series"))
        md, _ = modes(Z, p[1], mm)
        gam = gammas(md)
        K, res = fit_K(Z, md, gam, J - 40, J, mm)
        ratio = aabs(K[3]) / aabs(K[1])
        k7["strong"] = max(k7["strong"], ratio)
        for i, pn in enumerate(("A", "omega", "D3re", "D3im")):
            put("direction", tag, "", "", pn, d[i].str(20, radius=False))
        for mu in ODD:
            put("amplitude", tag, "", mu, "K", num(K[mu], 12))
        put("amplitude", tag, "", "", "fit_residual", f"{res:.3e}")
        put("direction", tag, "", "", "K3_over_K1", f"{ratio:.3e}")
        log(f"   {tag} = " + " ".join(f"{float(x.mid()):+.6f}" for x in d) + f" (A, omega, D3): |K_3| {aabs(K[3]):.3e}, |K_1| {aabs(K[1]):.3e}, residual {res:.1e}")
        for u1 in us:
            D, ierr = jump(Z, J, p[1], u1, opt)
            full, small = predicted(md, K, gam, u1, mm, ODD, norm)
            weak, _ = predicted(md, K, gam, u1, mm, (1, -1), norm)
            for i, m in ((i1, 1), (i3, 3)):
                e, ew = rel(D[i], full[i], D[i]), rel(D[i], weak[i], D[i])
                k7["full"] = max(k7["full"], e)
                k7["weak"] = max(k7["weak"], ew)
                put("jump", tag, u1, m, "integrated", num(D[i], 12))
                put("jump", tag, u1, m, "predicted", num(full[i], 12))
                put("jump", tag, u1, m, "predicted_weak_only", num(weak[i], 12))
                put("jump", tag, u1, m, "relative_difference", f"{e:.3e}")
                put("jump", tag, u1, m, "relative_difference_weak_only", f"{ew:.3e}")
                put("jump", tag, u1, m, "integration_tail", f"{ierr:.3e}")
                log(f"   jump {tag} u={u1} harmonic {m}: integrated {num(D[i])}, weak modes alone {num(weak[i])}: {ew:.2e}; all modes: {e:.2e}; tail {ierr:.1e}")
    check("K7 weak modes alone", k7["strong"] < 1e-3 and k7["weak"] < 1e-2 and k7["full"] < 1e-2,
          f"|K_3/K_1| at most {k7['strong']:.1e}; jump against the weak modes alone {k7['weak']:.2e}, against all modes {k7['full']:.2e}")
    log("done; " + ("FAILED: " + ", ".join(fails) if fails else "all checks pass"))
    if "csv" in kw and not mut:
        write_csv(kw["csv"], str(sol), rows)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
