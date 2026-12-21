#!/usr/bin/env python3
"""Lemma B5(1) (proof/B5_inner.md): double-precision assessment, NOT rigorous. Four things:

  lip       the Lipschitz coefficients of the W-system (W = Y_out - Z_in in the state (P, Phi, C, vt)) along the M = 1
            inner solution, and the contraction constant Lambda(Z, kappa) of the fixed-point map of section 3 (kernel
            factors exactly as in b5_bounds.py), with Perron weights; for choosing (Z, kappa) before the rigorous run.
  zmax      Z_max(M, kappa), the largest Z at which the same sampled map still contracts (Perron root of L below 1),
            by bisection in Z; the Perron root is bracketed by Collatz-Wielandt bounds. Numerical evidence, not a
            certificate: the coefficients are sampled at points, not enclosed over cells, the eps-parts and the vt row
            are dropped (both are below 1e-13 at the n0 of B5_inner.md 5.1), and lemma S's coverage is not imposed.
            Checks (exit 1 if one fails): K1 (M = 1 only, the planted check) the stored sampled 0.9371 at Z = 0.0085,
            kappa = 0.3, and the sampled root below every certified Lambda of b5_bounds_scan.log, and Z_max(1, 0.3) in
            [0.0090, 0.0100]; K2 the sampled Phi <- P coefficients at |z| <= 1e-7 against the closed form at t = 0;
            K3 the truncated inner series solves the inner system at |z| = Z_max; K4 the bisection's bracket, and the
            Perron root nondecreasing in Z over the bisection's points. Mutations (exit 0 when a check catches them,
            3 when none does, 2 for an unknown name): --mutate=jac doubles the sampled Phi <- P coefficients;
            --mutate=drop drops the profile's top harmonic F_{+-M} from the inner series (at M = 7 its effect on K2,
            5e-6, is below K2's bar); --mutate=drop2 drops F_{+-(M-2)} instead (M >= 3); --mutate=trunc cuts the
            inner series to 4 terms.
  residual  the residual of the inner solution in the exact model, f_eps(Z_in) - Z_in', on a ray z -> 0 at fixed
            eps: the Phi component must be O(eps/|z|) (|r| |z|/eps bounded), not O(eps/|z|^2).
            --mutate=offsol evaluates it at Z_in + 1e-2 z (off the solution): |r| |z|/eps must then grow like 1/|z|.
  sizes     sup over |z| <= Z, 0 <= arg z <= pi/2 + kappa of the inner quantities that enter the bounds.

The inner solution is the formal series truncated at N terms (mpmath, the M = 1 zero x^ of proof/A_certify.md), which
on |z| <= 0.012 is within e^{-1/(2|z|)} ~ 1e-18 of the lateral sum: adequate for an assessment. --M=3 and --M=5 use
the M-harmonic model (b5_system.set_M) at Theorem A(M)'s centre p^ (proof/A_M.md 6.2, proof/A_M2.md 6.4) in every
command; --M=7 uses it at the uncertified chart centre of data/A_M2_chart_M7.json.

    python3 b5_numeric.py lip [--Z=0.008] [--kappa=0.2] [--M=1]
    python3 b5_numeric.py residual [--mutate=offsol] [--M=1]
    python3 b5_numeric.py sizes [--Z=0.008] [--kappa=0.2] [--M=1]
    python3 b5_numeric.py zmax [--M=1|3|5|7] [--kappas=0.3] [--nr=6] [--na=9] [--ref=zmax_M1.json] [--json=out.json]
                               [--mutate=jac|drop|drop2|trunc]
        --ref: a zmax run at M = 1 on the same grid, for the ratio Z_max(M)/Z_max(1) and the implied ln n0(M)
"""
import math
import os
import sys

import mpmath as mp
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import b5_system as BS  # noqa: E402
from series_arb import SeriesArb  # noqa: E402
from flint import acb, arb, ctx  # noqa: E402

A_STAR, WF_STAR = "2.5421480475", "0.7769940136"
# the parameter point of each M: Theorem A(1)'s zero (proof/A_certify.md), Theorem A(3)'s centre (proof/A_M.md 6.2),
# Theorem A(5)'s centre p^ of data/A_M2_chart_M5.json (proof/A_M2.md 6.4), and at M = 7 the chart centre p of
# data/A_M2_chart_M7.json (data/M7_zero_mp.json's zero, max|g| 3e-60), which is not a certified zero; rounded to 18 digits
CENTRES = {1: [A_STAR, WF_STAR],
           3: ["2.72647588563088004", "1.01560309485773330", "0.144419478470076894", "0.0110874258881167086"],
           5: ["2.71857918921174241", "0.999228403206567783", "0.149203574911447506", "0.0147190524902513529",
               "0.00840534690576166107", "0.00147034518159157803"],
           7: ["2.71923774123696315", "1.00002556319903343", "0.148980081765815358", "0.0147709109019161642",
               "0.00842441670924801111", "0.00151122567855477607", "0.000474221876922253351",
               "0.000121684325435763527"]}
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
M = int(OPTS.get("M", "1"))
if M not in CENTRES:
    print(f"no parameter point for M = {M}; known: {sorted(CENTRES)}")
    sys.exit(2)
BS.set_M(M)
ODD, EVEN = BS.ODD, BS.EVEN
MUT = OPTS.get("mutate")
COMPS = [("P", m) for m in ODD] + [("F", m) for m in ODD] + [("C", k) for k in EVEN] + [("v", k) for k in EVEN]


def omega():
    return float(2 * mp.pi / mp.mpf("1.64389375") * mp.mpf(CENTRES[M][1]))


def inner_series(J=120):
    if M > 1:
        import fixed_point_M as FPM
    ctx.prec = 256
    W0 = 2 * arb.pi() / arb("1.64389375")
    if M == 1:
        A = arb(A_STAR)
        Fh = {1: acb(0, -A / 2), -1: acb(0, A / 2)}
    else:
        Fh = FPM.fh_from(CENTRES[M], M)
    if MUT in ("drop", "drop2"):                        # MUTATION: the profile's harmonic F_{+-M} or F_{+-(M-2)} dropped
        top = M if MUT == "drop" else M - 2
        Fh = {m: (acb(0) if abs(m) == top else v) for m, v in Fh.items()}
    sa = SeriesArb(Fh, acb(W0 * arb(CENTRES[M][1])), M=M)
    d, s, g = sa.series(J)
    cx = lambda c: complex(float(c.real.mid()), float(c.imag.mid()))
    D = [{m: cx(dj[m]) for m in ODD} for dj in d]
    S = [{m: cx(sj[m]) for m in ODD} for sj in s]
    G = [{k: cx(gj[k]) for k in EVEN} for gj in g]
    return D, S, G


class Inner:
    def __init__(self, N=None):
        self.D, self.S, self.G = inner_series()
        self.N = N

    def at(self, z):
        """P, Q, C and z-derivatives at z (complex), truncated at the smallest term"""
        N = self.N or min(len(self.S), max(8, int(0.5 / abs(z))))
        zp = [z ** j for j in range(N + 1)]
        P = {m: sum(self.D[j][m] * zp[j] for j in range(N)) for m in ODD}
        Q = {m: sum(self.S[j][m] * zp[j] for j in range(N)) for m in ODD}
        C = {k: sum(self.G[j][k] * zp[j] for j in range(N)) for k in EVEN}
        dP = {m: sum(j * self.D[j][m] * zp[j - 1] for j in range(1, N)) for m in ODD}
        dQ = {m: sum(j * self.S[j][m] * zp[j - 1] for j in range(1, N)) for m in ODD}
        dC = {k: sum(j * self.G[j][k] * zp[j - 1] for j in range(1, N)) for k in EVEN}
        return P, Q, C, dP, dQ, dC


class NP:
    """numpy versions of the pieces of the W-system (state (P, Phi, C, vt)); the eps -> 0 parts"""

    def __init__(self, w):
        self.mdl = BS.Model(w, 0, mp_=NPmp())
        self.w = w

    def rhs0(self, z, Y):
        """(P', Phi'-Phi/(2z^2), C') of the eps -> 0 system at the state Y (dict by component)"""
        P = {m: Y[("P", m)] for m in ODD}
        Phi = {m: Y[("F", m)] for m in ODD}
        C = {k: Y[("C", k)] for k in EVEN}
        vt = {k: Y[("v", k)] for k in EVEN}
        dP, dPhi, dC, G0 = self.mdl.f_0(z, P, Phi, C, vt)
        out = {("P", m): dP[m] for m in ODD}
        out.update({("F", m): G0[m] for m in ODD})
        out.update({("C", k): dC[k] for k in EVEN})
        return out


class NPmp:
    """minimal mpmath-like shim for Model.solve with numpy complex"""

    @staticmethod
    def matrix(A):
        return np.array(A, dtype=complex)

    @staticmethod
    def lu_solve(A, b):
        return np.linalg.solve(A, b)


def state_in(inner, z, w):
    P, Q, C, dP, dQ, dC = inner.at(z)
    s = {m: 1j * m * w for m in ODD}
    CQ = BS.proj(C, Q, ODD)
    Phi = {m: CQ[m] - (1 + s[m]) * P[m] for m in ODD}
    Y = {("P", m): P[m] for m in ODD}
    Y.update({("F", m): Phi[m] for m in ODD})
    Y.update({("C", k): C[k] for k in EVEN})
    Y.update({("v", k): 0j for k in EVEN})
    return Y, dict(P=P, Q=Q, C=C, dP=dP, dQ=dQ, dC=dC, Phi=Phi)


def jac(f, z, Y, h=1e-7):
    base = f(z, Y)
    J = {}
    for cj in COMPS:
        Yp = dict(Y)
        Yp[cj] = Y[cj] + h
        fp = f(z, Yp)
        for ci in base:
            J[(ci, cj)] = (fp[ci] - base[ci]) / h
    return J


def sample_domain(Z, kappa, nr=6, na=9):
    az = np.pi / 2 + kappa
    for r in np.geomspace(Z * 1e-3, Z, nr):
        for th in np.linspace(0, az, na):
            yield r * np.exp(1j * th)


def coeff_sups(inner, npm, w, Z, kappa, nr=6, na=9):
    """scaled coefficients, sup over the sampled sector: Phi row |z| |dG/dY| (all sources; the Phi source carries an
    extra |t| in its weight), C row |dg/dY|"""
    gam = {}
    for z in sample_domain(Z, kappa, nr, na):
        Y, _ = state_in(inner, z, w)
        J = jac(npm.rhs0, z, Y)
        for (ci, cj), v in J.items():
            if ci[0] == "P":
                continue
            sc = abs(z) * abs(v) if ci[0] == "F" else abs(v)
            gam[(ci, cj)] = max(gam.get((ci, cj), 0.0), sc)
    if MUT == "jac":                                    # MUTATION: the Phi <- P coefficients doubled
        gam = {k: (2 * v if k[0][0] == "F" and k[1][0] == "P" else v) for k, v in gam.items()}
    return gam


def assemble(gam, Z, kappa):
    """the matrix L of proof/B5_inner.md section 4 from the coefficients, without the eps-parts and the vt row"""
    a = np.sin(kappa) / 2
    sk = np.sin(kappa)
    n = len(COMPS)
    L = np.zeros((n, n))
    idx = {c: i for i, c in enumerate(COMPS)}
    for m in ODD:
        L[idx[("P", m)], idx[("F", m)]] = Z / 2
    for (ci, cj), g in gam.items():
        i, j = idx[ci], idx[cj]
        if ci[0] == "F":
            if cj[0] == "F":
                L[i, j] = g * Z / (a - 2 * sk * Z)       # integrand g |t|^0 (w_Phi ~ |t|), fast kernel, weight |z|
            else:
                L[i, j] = g / (a - sk * Z)               # integrand g |t|^-1, fast kernel, weight |z|
        elif ci[0] == "C":
            L[i, j] = g * Z                              # radial slow integral of an O(1) integrand, weight 1
    return L, idx


def lip(Z, kappa, verbose=True):
    w = omega()
    inner = Inner()
    npm = NP(w)
    gam = coeff_sups(inner, npm, w, Z, kappa)
    L, idx = assemble(gam, Z, kappa)
    a = np.sin(kappa) / 2
    n = len(COMPS)
    ev = np.linalg.eigvals(L)
    rho = max(abs(ev))
    # Perron weights (positive eigenvector of L + tiny), weighted max-row-sum norm
    Lp = L + 1e-12
    evl, evc = np.linalg.eig(Lp)
    k = int(np.argmax(evl.real))
    u = np.abs(evc[:, k].real) + 1e-9
    wts = 1 / u
    lam = max(sum(wts[i] * L[i, j] / wts[j] for j in range(n)) for i in range(n))
    if verbose:
        print(f"Z = {Z}, kappa = {kappa} (a = sin(kappa)/2 = {a:.4f}): spectral radius {rho:.4f}, weighted norm {lam:.4f}")
        big = sorted(((L[idx[ci], idx[cj]], ci, cj) for (ci, cj) in gam), reverse=True)[:8]
        print("   largest entries: " + "; ".join(f"{ci[0]}{ci[1]:+d}<-{cj[0]}{cj[1]:+d} {v:.3g}" for v, ci, cj in big))
        print("   Phi-row coefficients |z||dG/dY| (max): "
              + ", ".join(f"<-{t} {max(v for (ci, cj), v in gam.items() if ci[0] == 'F' and cj[0] == t):.3g}"
                          for t in ("P", "F", "C")))
    return rho, lam


def residual(mutate=None):
    """r_Phi = f_eps(Z_in) - Z_in' on the ray arg z = 1 (and 0), |z| from 5e-3 to 5e-5, eps = 1e-10"""
    mp.mp.dps = 40
    w = mp.mpf(omega())
    inner = Inner()
    eps = mp.mpf("1e-10")
    mdl = BS.Model(w, eps, mp)
    print(f"residual of the inner solution in the exact model, eps = {eps}" + (" [MUTATION offsol]" if mutate else ""))
    out = []
    for th in (0.0, 1.0, 1.9):
        for r in (5e-3, 2e-3, 1e-3, 5e-4, 2e-4, 1e-4, 5e-5):
            z = mp.mpc(r * np.cos(th), r * np.sin(th))
            zc = complex(z)
            Yd, q = state_in(inner, zc, float(w))
            P = {m: mp.mpc(q["P"][m]) for m in ODD}
            Phi = {m: mp.mpc(q["Phi"][m]) for m in ODD}
            if mutate == "offsol":
                Phi = {m: Phi[m] + mp.mpf("1e-2") * z for m in ODD}
            C = {k: mp.mpc(q["C"][k]) for k in EVEN}
            vt = {k: mp.mpc(0) for k in EVEN}
            dP, dPhi, dC, dvt = mdl.f_eps(z, P, Phi, C, vt)
            # Z_in' from the inner system at the same state (exact for the solution; the mutation compares like with like)
            _, dPhi0, dC0, _ = BS.Model(w, 0, mp).f_0(z, P, Phi, C, vt)
            rF = max(abs(dPhi[m] - dPhi0[m]) for m in ODD)
            rC = max(abs(dC[k] - dC0[k]) for k in EVEN)
            out.append((th, r, float(rF * abs(z) / eps), float(rC / eps)))
            print(f"  arg z = {th:.1f}, |z| = {r:.0e}: |r_Phi| |z|/eps = {float(rF * abs(z) / eps):10.4g}   "
                  f"|r_C|/eps = {float(rC / eps):.4g}")
    vals = [o[2] for o in out if o[1] <= 1e-3]
    growth = max(vals) / min(vals)
    return out, growth


def sizes(Z, kappa):
    w = omega()
    inner = Inner()
    mx = {}
    for z in sample_domain(Z, kappa, nr=8, na=11):
        Y, q = state_in(inner, z, w)
        for key in ("P", "Q", "Phi", "dP", "dQ"):
            mx[key] = max(mx.get(key, 0), max(abs(v) for v in q[key].values()))
        mx["(C-1)/z"] = max(mx.get("(C-1)/z", 0), max(abs(q["C"][k] - (1 if k == 0 else 0)) / abs(z) for k in EVEN))
        mx["Phi/z"] = max(mx.get("Phi/z", 0), max(abs(v) / abs(z) for v in q["Phi"].values()))
    print(f"sup over |z| <= {Z}, 0 <= arg z <= pi/2 + {kappa}: " + ", ".join(f"|{k}| {v:.4g}" for k, v in mx.items()))
    return mx


# ----------------------------------------------------------------------------------------------------------------------
# zmax: the largest Z at which the sampled map still contracts
# ----------------------------------------------------------------------------------------------------------------------
LIP_STORED = 0.9371                 # b5_numeric_lip.log: lip at M = 1, Z = 0.0085, kappa = 0.3, default grid
Z_WORK1 = 0.0085                    # B(1)'s working radius (proof/B5_inner.md 5.2)
# the terms of ln n0 that forecast_n0.py (choptuik-large-d-raw I364-mac/desk/; proof/B3_scope.md 4) keeps at their
# M = 1 values: ln(||V^-1|| (x_Phi,-1 + x_Phi,+1)) and B7's margin 89.75 - 76.942; and kappa1 of B5(1)'s domain condition
REST1, MARGIN1, KAPPA1 = math.log(1.481 * (39861 + 38849)), 89.75 - 76.942, 0.6
FORECAST_Q = (3.529, 4.306, 5.774)  # proof/B3_scope.md 4: |3 + 2 s_mu|, Perron root, largest entry, M = 3 over M = 1
# lemma S(M)'s R+, the certified one first: over B5(1)'s complex box at M = 1 (proof/B5_inner.md 5.4), over the real box
# x^ +- 1e-6 at M = 3 and 5 (proof/A_lemmas_M.md 3.3), and at M = 3 extrapolated to contraction 1 (proof/B3_scope.md 4).
# None is certified at M = 7, so the working Z there is not capped and no smallest ln n0 over kappa is given
RP = {1: {"certified 0.14^2": 0.14 ** 2},
      3: {"certified 0.1^2": 0.01, "extrapolated 0.1077^2": 0.1077 ** 2},
      5: {"certified 0.08^2": 0.0064},
      7: {}}


def perron(L, tol=1e-12, itmax=200000):
    """Collatz-Wielandt bracket lo <= rho(L) <= hi of the nonnegative L on the P, Phi, C components (the vt rows are 0
    here, so vt adds only the eigenvalue 0), by power iteration on B + I, whose Perron root is rho(B) + 1; also the
    right and left Perron vectors"""
    keep = [i for i, c in enumerate(COMPS) if c[0] != "v"]
    B = L[np.ix_(keep, keep)]
    vecs = []
    for Bm in (B, B.T):
        x = np.ones(len(keep))
        for it in range(1, itmax + 1):
            y = Bm @ x + x
            r = y / x
            lo, hi = r.min() - 1, r.max() - 1
            x = y / y.max()
            if hi - lo <= tol * hi:
                break
        vecs.append((lo, hi, it, x))
    (lo, hi, it, xr), (_, _, _, xl) = vecs
    return lo, hi, it, keep, xr, xl


def elasticities(L, keep, xr, xl):
    """the share of each entry in the Perron root, L_ij y_i x_j / (rho y.x) (they sum to 1), by block and harmonic"""
    B = L[np.ix_(keep, keep)]
    rho = xl @ B @ xr / (xl @ xr)
    E = np.outer(xl, xr) * B / (rho * (xl @ xr))
    out = {}
    for a, i in enumerate(keep):
        for b, j in enumerate(keep):
            if E[a, b] > 0:
                ci, cj = COMPS[i], COMPS[j]
                key = f"{ci[0]}<-{cj[0]}" + (f" |mu|={abs(ci[1])}" if ci[0] == "F" else "")
                out[key] = out.get(key, 0.0) + float(E[a, b])
    return dict(sorted(out.items(), key=lambda kv: -kv[1]))


def rho_at(cx, Z, kappa):
    gam = coeff_sups(cx["inner"], cx["npm"], cx["w"], Z, kappa, cx["nr"], cx["na"])
    L, idx = assemble(gam, Z, kappa)
    lo, hi, it, keep, xr, xl = perron(L)
    return dict(Z=Z, lo=float(lo), hi=float(hi), it=it, L=L, gam=gam, keep=keep, xr=xr, xl=xl)


def zcross(cx, kappa, target=1.0, zlo=1e-4, zhi=0.03, rtol=1e-5):
    """geometric bisection for the Z at which the sampled Perron root crosses target"""
    a, b = rho_at(cx, zlo, kappa), rho_at(cx, zhi, kappa)
    pts = [a, b]
    if not (a["hi"] < target < b["lo"]):
        return dict(ok=False, a=a, b=b, pts=pts)
    while zhi / zlo - 1 > rtol:
        zm = math.sqrt(zlo * zhi)
        r = rho_at(cx, zm, kappa)
        pts.append(r)
        if r["hi"] < target:
            zlo, a = zm, r
        elif r["lo"] > target:
            zhi, b = zm, r
        else:
            break
    return dict(ok=True, a=a, b=b, pts=pts)


def t0_closed(w):
    """d(t G0_mu)/dP_nu at t = 0 in closed form (C = 1, Phi = 0, P = 2F; proof/B5_inner.md Lemma 2; the formula of
    choptuik-large-d-raw I364-mac/desk/coeffs_t0.py): ([E0 dP] + [[P dP] P] - D2 D dP)_mu / 2, E0 = [P P]/2. Its
    own product and profile, not b5_system's"""
    x = [float(v) for v in CENTRES[M]]
    F = {m: 0j for m in ODD}
    F[1], F[-1] = -0.5j * x[0], 0.5j * x[0]
    for i, nu in enumerate(range(3, M + 1, 2)):
        F[nu], F[-nu] = -0.5j * x[2 + 2 * i] + 0.5 * x[3 + 2 * i], 0.5j * x[2 + 2 * i] + 0.5 * x[3 + 2 * i]

    def prod(f, g, keep):
        out = {k: 0j for k in keep}
        for i, a in f.items():
            for j, b in g.items():
                if i + j in out:
                    out[i + j] += a * b
        return out

    P = {m: 2 * F[m] for m in ODD}
    E0 = {k: v / 2 for k, v in prod(P, P, EVEN).items()}
    F2 = prod(F, F, EVEN)
    Bt, G = {}, np.zeros((len(ODD), len(ODD)), complex)
    for c, nu in enumerate(ODD):
        dP = {m: (1.0 if m == nu else 0.0) for m in ODD}
        t1, t2, t3 = prod(E0, dP, ODD), prod(prod(P, dP, EVEN), P, ODD), prod(F2, dP, ODD)
        for r, mu in enumerate(ODD):
            s = 1j * mu * w
            Bt[(mu, nu)] = (t1[mu] + t2[mu] - (2 + s) * (1 + s) * dP[mu]) / 2
            G[r, c] = t3[mu] - (1.5 + s) * dP[mu]
    mu_plus = float(max(np.linalg.eigvals(G).real))      # lemma L's mu_+ (proof/B_chain.md 2.1)
    return Bt, mu_plus


def series_residual(inner, w, Z, kappa, na):
    """the truncated inner series in the inner system at |z| = Z (eps = 0, Theta = [P P]/2): 2 z P' = Phi,
    2 z^2 Q' = Cop Phi - z D2 Q + z [[C E0] P], C' = [C E0]/2, each relative to the size of its terms"""
    worst = 0.0
    for th in np.linspace(0, np.pi / 2 + kappa, na):
        z = Z * np.exp(1j * th)
        _, q = state_in(inner, z, w)
        P, Q, C, dP, dQ, dC, Phi = (q[k] for k in ("P", "Q", "C", "dP", "dQ", "dC", "Phi"))
        E0 = {k: v / 2 for k, v in BS.proj(P, P, EVEN).items()}
        CE = BS.proj(C, E0, EVEN)
        CPhi, BP = BS.proj(C, Phi, ODD), BS.proj(CE, P, ODD)
        for m in ODD:
            D2 = 2 + 1j * m * w
            worst = max(worst, abs(2 * z * dP[m] - Phi[m]) / (abs(Phi[m]) + abs(2 * z * dP[m]) + 1e-300))
            rhs = [CPhi[m], -z * D2 * Q[m], z * BP[m]]
            worst = max(worst, abs(2 * z * z * dQ[m] - sum(rhs)) / sum(abs(t) for t in rhs))
        for k in EVEN:
            worst = max(worst, abs(dC[k] - CE[k] / 2) / (abs(CE[k] / 2) + 1e-300))
    return worst


def certified_rows():
    """(kappa, Z, Lambda) of the certified scan b5_bounds_scan.log"""
    import re
    rows, cur = [], None
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "b5_bounds_scan.log")) as f:
        for line in f:
            m = re.match(r"kappa = ([0-9.]+), Z = ([0-9.]+) ", line)
            if m:
                cur = (float(m.group(1)), float(m.group(2)))
            m = re.search(r"Lambda <= ([0-9.]+);", line)
            if m and cur:
                rows.append((cur[0], cur[1], float(m.group(1))))
                cur = None
    return rows


def zmax_cmd():
    import json
    import time
    if MUT not in (None, "jac", "drop", "drop2", "trunc") or (MUT == "drop2" and M < 3):
        print(f"unknown mutation {MUT}" + (" at M = 1" if MUT == "drop2" else ""))
        sys.exit(2)
    t0 = time.time()
    w = omega()
    nr, na = int(OPTS.get("nr", "6")), int(OPTS.get("na", "9"))
    cx = dict(inner=Inner(N=4 if MUT == "trunc" else None), npm=NP(w), w=w, nr=nr, na=na)
    kappas = [float(k) for k in OPTS.get("kappas", "0.3").split(",")]
    ref = json.load(open(OPTS["ref"])) if "ref" in OPTS else None
    Bt, mu_plus = t0_closed(w)
    print(f"M = {M}, centre {CENTRES[M]}, omega = {w:.6f}, mu_+ = {mu_plus:.5f}; grid {nr} radii x {na} angles"
          + (f"  [MUTATION {MUT}]" if MUT else ""))
    checks, res = {}, dict(M=M, centre=CENTRES[M], omega=w, mu_plus=mu_plus, nr=nr, na=na, mutate=MUT, kappa={})
    for kap in kappas:
        zc = zcross(cx, kap)
        a, b = zc["a"], zc["b"]
        ev = float(max(abs(np.linalg.eigvals(a["L"]))))
        r = dict(ok=zc["ok"], zlo=a["Z"], zhi=b["Z"], rho_lo=[a["lo"], a["hi"]], rho_hi=[b["lo"], b["hi"]],
                 rho_numpy=ev, steps=len(zc["pts"]))
        print(f"kappa = {kap}: bracket {'found' if zc['ok'] else 'NOT FOUND'}; Z_max in [{a['Z']:.6g}, {b['Z']:.6g}] "
              f"(rho {a['lo']:.6f}..{a['hi']:.6f} at the lower end, {b['lo']:.6f}..{b['hi']:.6f} at the upper; "
              f"numpy's eigvals {ev:.6f}; {len(zc['pts'])} evaluations)")
        idx = {c: i for i, c in enumerate(COMPS)}
        big = sorted(((a["L"][idx[ci], idx[cj]], ci, cj) for (ci, cj) in a["gam"]), reverse=True)[:8]
        print("   largest entries of L at Z_max: " + "; ".join(f"{ci[0]}{ci[1]:+d}<-{cj[0]}{cj[1]:+d} {v:.3g}"
                                                         for v, ci, cj in big))
        el = elasticities(a["L"], a["keep"], a["xr"], a["xl"])
        r["elasticities"] = el
        print("   shares of the Perron root at Z_max: " + ", ".join(f"{k} {v:.3f}" for k, v in el.items() if v >= 0.005))
        r["coeff_max"] = {t: max(v for (ci, cj), v in a["gam"].items() if ci[0] == "F" and cj[0] == t)
                          for t in ("P", "F", "C")}
        r["coeff_max_C"] = {t: max(v for (ci, cj), v in a["gam"].items() if ci[0] == "C" and cj[0] == t)
                            for t in ("P", "C")}
        print("   Phi-row coefficients |z||dG/dY| (max): " + ", ".join(f"<-{t} {v:.4g}" for t, v in r["coeff_max"].items())
              + "; C-row |dg/dY| (max): " + ", ".join(f"<-{t} {v:.4g}" for t, v in r["coeff_max_C"].items()))
        # K4: the bracket, and the root nondecreasing in Z over the bisection's points
        pts = sorted(zc["pts"], key=lambda p: p["Z"])
        mono = all(q["hi"] >= p["lo"] * (1 - 1e-9) for p, q in zip(pts, pts[1:]))
        checks[f"K4 kappa={kap}"] = zc["ok"] and mono
        print(f"   K4 bracket {'ok' if zc['ok'] else 'missing'}, root nondecreasing over {len(pts)} points: {mono} "
              f"({'PASS' if checks[f'K4 kappa={kap}'] else 'FAIL'})")
        # K2: the sampled Phi <- P coefficients at |z| <= 1e-7 against the closed form at t = 0
        g0 = coeff_sups(cx["inner"], cx["npm"], w, 1e-7, kap, nr, na)
        bmax = max(abs(v) for v in Bt.values())
        e2 = max(abs(g0[(("F", mu), ("P", nu))] - abs(Bt[(mu, nu)])) for (mu, nu) in Bt) / bmax
        checks[f"K2 kappa={kap}"] = e2 < 1e-5
        r["t0_err"] = e2
        print(f"   K2 sampled |z d(G0)/dP| at |z| <= 1e-7 vs the closed form at t = 0 (largest {bmax:.4f}): worst "
              f"difference {e2:.2e} of the largest ({'PASS' if e2 < 1e-5 else 'FAIL'}, bar 1e-5)")
        # K3: the truncated series solves the inner system on the ring |z| = Z_max
        e3 = series_residual(cx["inner"], w, a["Z"], kap, max(na, 9))
        checks[f"K3 kappa={kap}"] = e3 < 1e-9
        r["series_residual"] = e3
        print(f"   K3 inner series in the inner system at |z| = Z_max: worst relative residual {e3:.2e} "
              f"({'PASS' if e3 < 1e-9 else 'FAIL'}, bar 1e-9)")
        if M == 1:
            rw = rho_at(cx, Z_WORK1, kap)
            r["rho_work"] = [rw["lo"], rw["hi"]]
            print(f"   sampled root at the working Z = {Z_WORK1}: {rw['lo']:.6f}..{rw['hi']:.6f}")
        res["kappa"][str(kap)] = r
    if M == 1 and "planted" in OPTS:
        # K1: the planted check, against the stored double-precision value and the certified scan
        r3 = rho_at(cx, Z_WORK1, 0.3)
        k1a = abs(r3["hi"] - LIP_STORED) < 1e-4
        print(f"K1a sampled root at Z = {Z_WORK1}, kappa = 0.3: {r3['hi']:.6f} against the stored {LIP_STORED} "
              f"({'PASS' if k1a else 'FAIL'}, bar 1e-4)")
        k1b = True
        for kap, Z, lam in certified_rows():
            rr = rho_at(cx, Z, kap)
            ok = rr["hi"] <= lam
            k1b &= ok
            print(f"K1b kappa = {kap}, Z = {Z}: sampled {rr['hi']:.4f} <= certified {lam:.4f}: {ok}")
        print(f"K1b sampled root below every certified Lambda of b5_bounds_scan.log: {'PASS' if k1b else 'FAIL'}")
        z3 = zcross(cx, 0.3)
        k1c = z3["ok"] and 0.0090 <= z3["a"]["Z"] and z3["b"]["Z"] <= 0.0100
        print(f"K1c Z_max(1, kappa = 0.3) = {z3['a']['Z']:.6g} in [0.0090, 0.0100] (the certified scan closes at 0.009 "
              f"and fails at 0.0091): {'PASS' if k1c else 'FAIL'}")
        checks.update({"K1a": k1a, "K1b": k1b, "K1c": k1c})
    if ref:
        # the ratio to M = 1 per kappa; the forecast is scored at kappa = 0.3, the kappa of B(1) and of B3_scope.md 4.
        # The working Z: (i) at kappa = 0.3, the same fraction of Z_max as B(1)'s Z = 0.0085 (forecast_n0.py's
        # construction); (ii) at every kappa, the Z at which the sampled root equals B(1)'s working value at
        # (0.0085, 0.3). ln n0 is B7's competition of forecast_n0.py with the M = 1 terms REST1 and MARGIN1
        res["vs_M1"] = {}
        same = ref["nr"] == nr and ref["na"] == na
        rho1 = ref["kappa"].get("0.3", {}).get("rho_work", [None, None])[1]
        if not same or rho1 is None:
            print("--ref: not a kappa = 0.3 run on the same grid; no comparison")
        else:
            chain = lambda u: 1 / (2 * u) + (1 - mu_plus) * math.log(u) + REST1 + MARGIN1
            best = None
            for kap in kappas:
                rk = ref["kappa"].get(str(kap))
                zm = res["kappa"][str(kap)]["zlo"]
                z1 = rk["zlo"] if rk else float("nan")             # no M = 1 run at this kappa: no ratio
                q = z1 / zm
                zt = zcross(cx, kap, target=rho1)["a"]["Z"]
                u = zt * math.cos(kap)
                cov = {tag: rp * math.sin(math.pi / 4 - kap) for tag, rp in RP[M].items()}
                cert = next(iter(RP[M]), None)
                d = dict(zmax1=z1, ratio=zm / z1, q=q, z_work=zt, u_star=u, ln_n0=chain(u), domain=KAPPA1 / u,
                         coverage=cov)
                line = (f"kappa = {kap}: Z_max(1) = {z1:.6g}, Z_max({M}) = {zm:.6g}, ratio {zm / z1:.4f}, factor "
                        f"{q:.3f}; working Z (sampled root {rho1:.4f}) {zt:.6g}, u* = {u:.6g}, 1/(2u*) = "
                        f"{1 / (2 * u):.1f}, ln n0 ~ {chain(u):.1f}; kappa1/(Z cos kappa) = {KAPPA1 / u:.1f}; ")
                if cert is None:
                    print(line + f"lemma S({M})'s coverage: none certified, so no cap on the working Z")
                else:
                    zu = min(zt, cov[cert])                  # limit (b) or lemma S's coverage (a), the smaller
                    uu = zu * math.cos(kap)
                    d.update(covered=bool(cov[cert] >= zt), z_use=zu, ln_n0_use=chain(uu))
                    print(line + f"lemma S({M})'s coverage " + ", ".join(f"{v:.5f} at R+ = {t}" for t, v in cov.items())
                          + f" ({'covers' if d['covered'] else 'does NOT cover'} the working Z at R+ = {cert}; with "
                          f"the smaller of the two, Z = {zu:.6g}, ln n0 ~ {chain(uu):.1f})")
                if kap == 0.3 and rk:
                    zw = zm * Z_WORK1 / z1
                    uw = zw * math.cos(kap)
                    d.update(z_frac=zw, u_frac=uw, ln_n0_frac=chain(uw), domain_frac=KAPPA1 / uw)
                    if M == 3:                               # the M = 5 forecast is scored against M = 3 in the raw folder
                        hit = FORECAST_Q[0] <= q <= FORECAST_Q[2]
                        d["forecast_hit"] = bool(hit)
                        print(f"   forecast (B3_scope.md 4, kappa = 0.3): factor {FORECAST_Q[0]}-{FORECAST_Q[2]}, measured "
                              f"{q:.3f}: {'HIT' if hit else 'MISS'} ({'milder' if q < FORECAST_Q[0] else 'worse' if q > FORECAST_Q[2] else 'inside'})")
                    print(f"   working Z at the same fraction of Z_max as B(1)'s 0.0085: {zw:.6g}, u* = {uw:.6g}, "
                          f"1/(2u*) = {1 / (2 * uw):.1f}, (1 - mu_+) ln u* = {(1 - mu_plus) * math.log(uw):.2f}, "
                          f"ln n0 ~ {chain(uw):.1f} (mu_+ = {mu_plus:.5f}; REST {REST1:.3f}, B7's margin {MARGIN1:.3f} "
                          f"at M = 1's values); kappa1/(Z cos kappa) = {KAPPA1 / uw:.1f}")
                if cert is not None and (best is None or d["ln_n0_use"] < best[1]["ln_n0_use"]):
                    best = (kap, d)
                res["vs_M1"][str(kap)] = d
            if best:
                print(f"smallest ln n0 over the scan, Z the smaller of limit (b) and lemma S({M})'s certified coverage: "
                      f"{best[1]['ln_n0_use']:.1f} at kappa = {best[0]} (Z = {best[1]['z_use']:.6g})")
                res["best_kappa"] = best[0]
            elif not RP[M]:
                print(f"no smallest ln n0 over kappa: lemma S({M})'s coverage is not certified")
    checks = {k: bool(v) for k, v in checks.items()}
    allok = all(checks.values())
    res["checks"], res["seconds"] = checks, time.time() - t0
    if "json" in OPTS:
        with open(OPTS["json"], "w") as f:
            json.dump(res, f, indent=1)
    print(f"checks: {', '.join(f'{k} ' + ('PASS' if v else 'FAIL') for k, v in checks.items())}; "
          f"{'ALL PASS' if allok else 'SOME FAIL'}  [{time.time() - t0:.0f} s]")
    if MUT:
        print(f"MUTATION {MUT}: {'caught' if not allok else 'NOT caught'}")
        sys.exit(0 if not allok else 3)
    sys.exit(0 if allok else 1)


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("--") else "lip"
    Z = float(OPTS.get("Z", "0.008"))
    kap = float(OPTS.get("kappa", "0.2"))
    if cmd == "lip":
        for zz in [float(x) for x in OPTS.get("Zs", str(Z)).split(",")]:
            for kk in [float(x) for x in OPTS.get("kappas", str(kap)).split(",")]:
                lip(zz, kk)
    elif cmd == "residual":
        out, growth = residual(OPTS.get("mutate"))
        print(f"spread of |r_Phi| |z|/eps over |z| <= 1e-3: factor {growth:.3g} "
              f"({'bounded: O(eps/|z|)' if growth < 3 else 'GROWS: not O(eps/|z|)'})")
        if OPTS.get("mutate") == "offsol":
            sys.exit(0 if growth >= 3 else 3)
        sys.exit(0 if growth < 3 else 1)
    elif cmd == "sizes":
        sizes(Z, kap)
    elif cmd == "zmax":
        zmax_cmd()
