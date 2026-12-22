#!/usr/bin/env python3
"""The last two held inputs of ln n0(M): B8's data and the overestimate f1 of the certified x_Phi (proof/B3_scope.md 12, #364).

Double precision (mpmath, numpy, python-flint for the formal series), NOT rigorous: numerical evidence and conjecture, no
bound. Nothing is certified here and no certificate code is written. M is set by --M= (1, 3 or 5), as in b5_numeric.py.

    python3 n0_held.py lead   --M=3 [--out=f.json]   B8's leading (H8) data from first_order_jet.py: phi_1 per harmonic,
                              delta_Phi = max|phi_1|, delta_C = max|[F^2]|, delta_vt = 2 delta_C. M = 1 check: b5_data.log.
    python3 n0_held.py outer  --M=3 [--out=f.json] [--K=4]   the formal 1/n series (b8m_formal.py) at the centre of Theorem A(M):
              d0     the light-cone gauge offset |c_5(0)|_1 (c_k(1) = 0 at every order), the actual size of what Lemma LC
                     bounds by d0 n^-5 (3.586e6 at M = 1, b8m_lc_K4.log)
              h      the actual remainder constants of the series in the c(0) = c^K(0) gauge, K = 4: sup over the sector
                     of |V_5|/(1+|x|)^10, |S_5|/(theta (1+|x|)^10), |c_5|/(1+|x|)^10 (l1 over harmonics), against the
                     certified h_V, h_S, h_c of b8m_scan_K4_box.log at ln n0 = 73.89. Checks: the top-degree coefficients
                     of the order-k series against the inner series of series_arb.py (moduli, k = 1..5), and the residual
                     of the original projected equations (b8m_formal.check_model_residual) with this M's profile
              dPhiR  the remainder part of delta_Phi on the inner arc |x| = n^0.3 at ln n = L (--L=45,50,...), from the
                     order-5 series in the light-cone gauge: n^1.4 max_mu |x d/dx W^R_P|, W^R_P = C^-1 (R_V + R_S - [R_c P^K])
    python3 n0_held.py f1     --M=3 [--ustars=a,b | --Zs=a,b,c | --fracs=0.5,0.75,0.9037] [--delta=P,F,C,v] [--nr=6 --na=9] [--inner=n0_inner.json[,..]] [--out=f.json]
              B5(1)'s super-solution method in double precision: the matrix L of b5_numeric.py (sampled coefficients, the
              eps-parts dropped) and the sampled forcing R_Phi, R_C, T_F of b5_bounds.py, x = (I - L)^-1 (F + delta)
              with data delta = the leading data of `lead` (--dscale=1) ; f1 = sum_mu x_Phi,mu / sum_mu actual x_Phi,mu
              at u* = Z cos(kappa) (the actual from n0_inner.py's rows in --inner). The method has no solution when the
              Perron root of L is 1 or more, which is for Z above Z_max(M, kappa); f1 is then infinite.
    python3 n0_held.py f1 --M=1 --planted   the five right-hand sides of b5_bounds_k0.3_Z0.0085.json against the certified
                              x_Phi (bar: cert/10 <= sampled <= 1.01 cert; the lower bar was cert/3 in the forecast, see B3_scope.md 12)
    python3 n0_held.py check  [--M=1]                the planted checks of lead, outer (d0, h, dPhiR) and f1 at M = 1

Mutations (a must-fail control per measured constant; exit 1 when `check` catches it, 3 when not, 2 unknown):
    lead_sign   the gauge sign of [F^2] flipped in the leading data     (caught by lead)
    d0_scale    d0 and the remainder multiplied by 1e7                    (caught by d0 and dPhiR)
    h_scale     the order-5 series multiplied by 1.01                     (caught by the top-degree check of h)
    h_cert      h_cert replaced by h/10                                   (caught by the h bar)
    no_forcing  the forcing of the super-solution dropped                 (caught by the f1 bar, forcing row)
    jac4        the Phi <- P entries of L multiplied by 4                 (caught by the f1 bar: no solution)
    jac         b5_numeric's own mutation (the sampled Phi <- P entries doubled): moves Z_max (caught by the Z_max check)
    arch_slack  the certification slack s(1) dropped from `arch`          (caught by its M = 1 check)
    rcert_scale the certified remainder R1(L) of (H8)(ii) multiplied by 10      (caught by `floor --M=1`: L_H8(1) must be 45)

    python3 n0_held.py dref --M=3 --ustar=0.0024 --lead=.. --lead1=.. --outer=.. --outer1=.. --h8out=.. [--drefs=200,..] [--lever=r:72.35,inv:48.90]
              delta_ref (B5(1)'s bound on the (H8) data) is a free choice: the floor L_H8 and the cost ln c of a larger delta_Phi
              in the majorant's x_Phi, and ln n0 = max(lever + ln c, L_H8) for the f = f1 rows of the lever table.
    python3 n0_held.py floor --M=3 --h8out=a45.out,a50.out --lead1=lead_M1.json --lead=lead_M3.json --outer1=outer_M1.json
                              --outer=outer_M3.json [--dref=200] [--out=f.json]
              The ln n at which (H8)(ii) in the light-cone gauge holds, L_H8(M), by the scaling conjecture
              R_cert(M, L) = g R_cert(1, L), g = h_S,actual(M)/h_S,actual(1) (the S remainder sets the derivative bound),
              T(M) + R_cert(M, L) <= delta_ref. R_cert(1, L) is B8's certified remainder part of delta_Phi at L = 45 and 50
              (b8m_h8.py --outer=arc --d0=1e7 output, whose two points give the slope, 0.2 = (1 - 2 gamma) K - 2 + 2 gamma).
              At M = 1 (g = 1) it is the planted check: the integer from which the certified (H8)(ii) holds is 45.
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import la  # noqa: E402
import b5_numeric as BN  # noqa: E402  (reads --M=, sets b5_system's M)
import b5_system as BS  # noqa: E402

OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPTS.get("mutate")
M = BN.M
ODD, EVEN = BS.ODD, BS.EVEN
KAPPA, GAMMA = 0.3, 0.3
K = int(OPTS.get("K", "4"))                              # the truncation order of the series (B8 uses 4)
ALPHA_X = math.pi / 4 + KAPPA / 2                     # B8's sector arg x in [0, alpha]
CERT_H = {"V": 2414642.2816111273, "S": 6270361.403328837, "c": 166561.43402355904}   # b8m_scan_K4_box.log, ln n0 = 73.89
CERT_D0 = 3.586e6                                      # b8m_lc_K4.log (B8_constants.md / B_chain.md 13)
# (H8)(ii) in the light-cone gauge, d0 = 1e7: delta_Phi at ln n0 = 45 and 50 (P7_scope.md 4.4.7, raw I366-mac/lc_chain)
CERT_DPHI_LC = {45.0: 180.1, 50.0: 114.7}
CERT_T_PHI = 76.568                                    # the series part of delta_Phi (b8m_h8_K4_L73.89.log)
B5_FORCING_JSON = os.path.join(HERE, "b5_bounds_k0.3_Z0.0085.json")
KNOWN_MUT = (None, "lead_sign", "d0_scale", "h_scale", "h_cert", "no_forcing", "jac4", "rcert_scale", "jac", "arch_slack")
if MUT not in KNOWN_MUT:
    print(f"unknown mutation {MUT}")
    sys.exit(2)


# ----------------------------------------------------------------------------------------------------------------------
# lead: B8's leading data
# ----------------------------------------------------------------------------------------------------------------------
def lead():
    """phi_1 per harmonic and [F^2] from first_order_jet.py, an O(1/n) jet recursion sharing no code with b5_system:
    P^(1) = (phi_1/2) z, Phi^(1) = phi_1 z, C^(1)(0) = -[F^2] (the light-cone gauge; the mutation lead_sign uses +[F^2])"""
    for sub in ("inner_pert", "inner_stokes", "inner_borel", ""):
        sys.path.insert(0, os.path.join(HERE, "..", sub))
    from first_order_jet import JetModel, Dir, F2h, W0 as JW0
    import fixed_point_M as FPM
    Fh = {m: complex(float(v.real.mid()), float(v.imag.mid())) for m, v in FPM.fh_from(BN.CENTRES[M], M).items()}
    g1 = F2h(Fh, M)
    sgn = 1.0 if MUT == "lead_sign" else -1.0
    gauge = {k: sgn * v for k, v in g1.items()}
    jm = JetModel(M, JW0 * float(BN.CENTRES[M][1]), Fh, [Dir("n", q1=True)], [0, 1], {1: ({}, gauge)})
    jm.series_at(1.0, 4, stop=False)
    phi1 = {m: 2 * complex(jm.ser["D"][1][1][m + jm.L]) for m in ODD}
    g1 = {k: complex(g1.get(k, 0)) for k in EVEN}
    dPhi = max(abs(v) for v in phi1.values())
    dC = max(abs(v) for v in g1.values())
    return dict(M=M, phi1={str(k): [v.real, v.imag] for k, v in phi1.items()},
                F2={str(k): [v.real, v.imag] for k, v in g1.items()}, delta_P=0.0, delta_Phi=dPhi, delta_C=dC,
                delta_vt=2 * dC, phi1_abs={str(k): abs(v) for k, v in phi1.items()})


# b5_data.log (M = 1), the independent route (b5_formulas residual limits)
B5DATA = dict(phi1=74.9299 + 15.7144j, dPhi=76.56, dC=3.23125)


def lead_check(r):
    if M != 1:
        return []
    ph = complex(r["phi1"]["1"][0], r["phi1"]["1"][1])
    e1 = abs(ph - B5DATA["phi1"]) / abs(B5DATA["phi1"])
    e2 = abs(r["delta_C"] - B5DATA["dC"]) / B5DATA["dC"]
    e3 = abs(r["delta_vt"] - 2 * B5DATA["dC"]) / (2 * B5DATA["dC"])
    return [("lead: phi_1(+1) vs b5_data.log", e1, 1e-5), ("lead: delta_C vs b5_data.log", e2, 1e-5),
            ("lead: delta_vt = 2 delta_C vs b5_data.log", e3, 1e-5)]


# ----------------------------------------------------------------------------------------------------------------------
# outer: the formal series at the centre of Theorem A(M)
# ----------------------------------------------------------------------------------------------------------------------
def outer_series(order):
    """b8m_formal.formal() to `order` at the centre of A(M), in the profile convention of B8 (F_{+-1} = A/2: the rotation
    F_mu -> i^mu F_mu of b5's F_{+-1} = -+ i A/2, which multiplies harmonic mu by a phase and leaves every modulus alone).
    Returns (LC-gauge series, c(0) = c^K(0)-gauge series, F, omega, MF)"""
    from flint import acb, arb, ctx
    import b8m_formal as MF
    import fixed_point_M as FPM
    ctx.prec = 256
    Fh = FPM.fh_from(BN.CENTRES[M], M)
    F = {m: Fh[m] * (acb(0, 1) ** m) for m in Fh}
    om = acb(MF.W0() * arb(BN.CENTRES[M][1]))
    lc = MF.formal(order, F, om, M)
    gk = MF.formal(order, F, om, M, gauge0_from=K)
    return lc, gk, F, om, MF


def polys(pd, harms):
    """{harmonic: acb_poly} -> numpy coefficient matrix [harmonic][degree] (complex128)"""
    deg = max(p.degree() for p in pd.values())
    out = np.zeros((len(harms), deg + 1), dtype=complex)
    for i, m in enumerate(harms):
        for j, c in enumerate(pd[m].coeffs()):
            out[i, j] = complex(float(c.real.mid()), float(c.imag.mid()))
    return out


def peval(cm, x):
    """values of the polynomials at the points x (array): shape (harmonics, points)"""
    xp = np.vander(np.atleast_1d(x), cm.shape[1], increasing=True)
    return cm @ xp.T


def sector_grid():
    r = np.geomspace(1e-3, 1e4, 200)
    a = np.linspace(0.0, ALPHA_X, 13)
    return (r[:, None] * np.exp(1j * a[None, :])).ravel()


def h_actual(gk, harms_o, harms_e, xmax=None):
    """sup over the sector of the l1 norms of the order-(K+1) terms against B8's weights (V: 1, S: 1/theta, c: 1)"""
    kk = K + 1
    sc = 1.01 if MUT == "h_scale" else 1.0
    x = sector_grid()
    if xmax is not None:                              # the near region N1 (|x| <= x_F + 1 = 21), where B8's S-forcing sits
        x = x[np.abs(x) <= xmax]
    ax = np.abs(x)
    w10 = (1 + ax) ** (2 * kk)
    th = ax / (1 + ax)
    out = {}
    for nm, pd, hs, wt in (("V", gk["V"][kk], harms_o, w10), ("S", gk["S"][kk], harms_o, w10 * th),
                           ("c", gk["c"][kk], harms_e, w10)):
        v = np.abs(peval(polys(pd, hs), x)).sum(axis=0) * sc / wt
        i = int(np.argmax(v))
        out[nm] = dict(h=float(v[i]), at_abs=float(ax[i]), at_arg=float(np.angle(x[i])))
    return out


def top_degree_check(lc, F, om, MF):
    """moduli of the top-degree coefficients of order k (k = 1..5) against the certified-route inner series, as
    b8m_formal.check_inner: Delta's x^(2k+1), S's x^(2k), c's x^(2k) against series_arb (shares no code with b8m_formal)"""
    from flint import acb, arb, ctx
    from series_arb import SeriesArb
    ctx.prec = 256
    Fh = {m: F[m] * (acb(0, 1) ** (-m)) for m in F}                            # F_{+-1} = -+ i A/2 (undo the rotation)
    sa = SeriesArb(Fh, om, M=M, prec=256)
    d, s, g = sa.series(K + 2)
    worst = 0.0
    sc = 1.01 if MUT == "h_scale" else 1.0
    for k in range(1, K + 2):
        for m in lc["O"]:
            a = lc["Dl"][k][m].coeffs()[2 * k + 1] * sc
            worst = max(worst, abs(float(abs(a).mid()) - float(abs(d[k][m]).mid())) / float(abs(d[k][m]).mid()))
            a = lc["S"][k][m].coeffs()[2 * k] * sc
            worst = max(worst, abs(float(abs(a).mid()) - float(abs(s[k - 1][m]).mid())) / float(abs(s[k - 1][m]).mid()))
        for kk in lc["E"]:
            cs = lc["c"][k][kk].coeffs()
            if len(cs) > 2 * k:
                ref = float(abs(g[k][kk]).mid())
                if ref > 1e-30:
                    worst = max(worst, abs(float(abs(cs[2 * k] * sc).mid()) - ref) / ref)
    return worst


def op_matrix(cd, harms_o, harms_e, x):
    """the operator f -> [c f] on odd harmonics from the even vector c(x) (dict nu -> value): C[mu, nu] = c_{mu - nu}"""
    n = len(harms_o)
    C = np.zeros((n, n), dtype=complex)
    for i, mu in enumerate(harms_o):
        for j, nu in enumerate(harms_o):
            C[i, j] = cd.get(mu - nu, 0.0)
    return C


def dphiR(lc, harms_o, harms_e, L, npts=13):
    """n^(2 - 2 gamma) max_mu |x d/dx W^R_P| on the arc |x| = n^gamma, W^R_P = C^-1 (R_V + R_S - [R_c P^K]), the remainder R
    taken as eps^(K+1) Z_(K+1) in the light-cone gauge (eps = 1/n); P^K = C^-1 Y^K with Y^K = V^K + S^K, C = C^K"""
    n = math.exp(L)
    eps = 1.0 / n
    kk = K + 1
    r = n ** GAMMA
    sc = 1e7 if MUT == "d0_scale" else 1.0
    mats = {nm: [polys(lc[nm][k], harms_o if nm in ("V", "S") else harms_e) for k in range(kk + 1)] for nm in ("V", "S", "c")}

    def WRP(x):
        def tot(nm, kmax, kmin=0):
            return sum(eps ** k * peval(mats[nm][k], x)[:, 0] for k in range(kmin, kmax + 1))
        VK, SK, cK = tot("V", K), tot("S", K), tot("c", K)
        RV, RS, Rc = eps ** kk * peval(mats["V"][kk], x)[:, 0] * sc, eps ** kk * peval(mats["S"][kk], x)[:, 0] * sc, \
            eps ** kk * peval(mats["c"][kk], x)[:, 0] * sc
        Cm = op_matrix(dict(zip(harms_e, cK)), harms_o, harms_e, x)
        Rm = op_matrix(dict(zip(harms_e, Rc)), harms_o, harms_e, x)
        PK = np.linalg.solve(Cm, VK + SK)
        return np.linalg.solve(Cm, RV + RS - Rm @ PK)
    best = 0.0
    for a in np.linspace(0.0, ALPHA_X, npts):
        x = r * np.exp(1j * a)
        h = 1e-4 * x
        d = (WRP(x + h) - WRP(x - h)) / (2 * h)
        best = max(best, float(np.max(np.abs(x * d))) * n ** (2 - 2 * GAMMA))
    return best


def outer(Ls):
    lc, gk, F, om, MF = outer_series(K + 1)
    O, E = lc["O"], lc["E"]
    c5 = np.array([complex(float(lc["c"][K + 1][k].coeffs()[0].real.mid()), float(lc["c"][K + 1][k].coeffs()[0].imag.mid()))
                   if lc["c"][K + 1][k].coeffs() else 0 for k in E])
    d0 = float(np.abs(c5).sum()) * (1e7 if MUT == "d0_scale" else 1.0)
    h = h_actual(gk, O, E)
    hN1 = h_actual(gk, O, E, xmax=21.0)
    worst = top_degree_check(lc, F, om, MF)
    res = dict(M=M, K=K, d0=d0, h=h, h_N1=hN1, top_degree_worst=worst, dPhiR={str(L): dphiR(lc, O, E, L) for L in Ls},
               growth_per_order={})
    # growth of the series with the order: sup over the sector of |S_k|/(theta (1+|x|)^(2k)) for k = 1..K+1 (l1)
    x = sector_grid()
    ax = np.abs(x)
    for k in range(1, K + 2):
        v = np.abs(peval(polys(gk["S"][k], O), x)).sum(axis=0) / (ax / (1 + ax) * (1 + ax) ** (2 * k))
        res["growth_per_order"][str(k)] = float(v.max())
    return res


def model_residual_check():
    """b8m_formal.check_model_residual with this M's profile: the decay exponents of the residual of the ORIGINAL projected
    equations at the truncated series must be K + 1 and K (within 0.15)"""
    lc, gk, F, om, MF = outer_series(K)
    orig = MF.params
    MF.params = lambda rA="0", rW="0", M=M, F_=None: (F, om)
    try:
        sl = MF.check_model_residual(K, M)
    finally:
        MF.params = orig
    return max(abs(s - t) for s, t in sl)


def outer_checks(r, with_model=True):
    out = []
    if M == 1:
        out.append(("d0: |c_5(0)|_1 within [3.6e2, 3.586e6]", None, None, 3.6e2 <= r["d0"] <= CERT_D0))
        cert = dict(CERT_H)
        if MUT == "h_cert":
            cert = {k_: r["h"][k_]["h"] / 10 for k_ in cert}
        for k_ in ("V", "S", "c"):
            out.append((f"h_{k_} in [h_cert/1e4, h_cert]", None, None, cert[k_] / 1e4 <= r["h"][k_]["h"] <= cert[k_]))
        for Lk, cert_v in CERT_DPHI_LC.items():
            rc = cert_v - CERT_T_PHI
            a = r["dPhiR"][str(Lk)] if str(Lk) in r["dPhiR"] else None
            if a is not None:
                out.append((f"dPhiR(L = {Lk:g}) <= cert {rc:.1f} (the gap {rc / a:.2g} is reported, not barred)", None, None, a <= rc))
    out.append(("top-degree moduli vs series_arb, worst relative (bar 1e-6)", r["top_degree_worst"], 1e-6,
                r["top_degree_worst"] < 1e-6))
    return out


# ----------------------------------------------------------------------------------------------------------------------
# f1: the super-solution method in double precision
# ----------------------------------------------------------------------------------------------------------------------
def sampled_forcing(inner, w, Z, kappa, nr=6, na=9, eps=1e-12):
    """sup over the sampled sector of R_Phi = |z r_Phi/eps|, R_C = |r_C|/eps, T_F = |z dvt| at vt = 0, eps -> 0 (as
    b5_numeric.residual: f_eps(Y_in) - f_0(Y_in) at the inner state, mpmath at 40 digits)"""
    import mpmath as mp
    mp.mp.dps = 40
    mdl = BS.Model(mp.mpf(w), mp.mpf(eps), mp)
    mdl0 = BS.Model(mp.mpf(w), 0, mp)
    Rp = Rc = Tf = 0.0
    for z in BN.sample_domain(Z, kappa, nr, na):
        _, q = BN.state_in(inner, z, w)
        zz = mp.mpc(z)
        P = {m: mp.mpc(q["P"][m]) for m in ODD}
        Phi = {m: mp.mpc(q["Phi"][m]) for m in ODD}
        C = {k: mp.mpc(q["C"][k]) for k in EVEN}
        vt = {k: mp.mpc(0) for k in EVEN}
        dP, dPhi, dC, dvt = mdl.f_eps(zz, P, Phi, C, vt)
        _, dPhi0, dC0, _ = mdl0.f_0(zz, P, Phi, C, vt)
        Rp = max(Rp, float(max(abs(dPhi[m] - dPhi0[m]) for m in ODD) * abs(zz) / eps))
        Rc = max(Rc, float(max(abs(dC[k] - dC0[k]) for k in EVEN) / eps))
        Tf = max(Tf, float(max(abs(zz * dvt[k]) for k in EVEN)))
    return dict(R_phi=Rp, R_C=Rc, T_F=Tf)


def majorant(inner, npm, w, Z, kappa, nr=6, na=9):
    """L (sampled), its Perron root and the forcing at Z"""
    gam = BN.coeff_sups(inner, npm, w, Z, kappa, nr, na)
    if MUT == "jac4":
        gam = {k_: (4 * v if k_[0][0] == "F" and k_[1][0] == "P" else v) for k_, v in gam.items()}
    L, idx = BN.assemble(gam, Z, kappa)
    ev = float(max(abs(np.linalg.eigvals(L))))
    fo = sampled_forcing(inner, w, Z, kappa, nr, na)
    return L, idx, ev, fo


def rhs_vectors(Z, kappa, fo, delta):
    """b = F + delta per component in BN.COMPS order; F_Phi = R_phi/(a - sin k Z), F_C = R_C Z, F_vt = 2 T_F (b5_bounds.py)"""
    sk = math.sin(kappa)
    a = sk / 2
    F = {}
    for c in BN.COMPS:
        if c[0] == "F":
            F[c] = fo["R_phi"] / (a - sk * Z)
        elif c[0] == "C":
            F[c] = fo["R_C"] * Z
        elif c[0] == "v":
            F[c] = 2 * fo["T_F"]
        else:
            F[c] = 0.0
    if MUT == "no_forcing":
        F = {c: 0.0 for c in F}
    return F


def solve_x(L, b):
    n = len(BN.COMPS)
    try:
        x = la.solve(np.eye(n) - L, np.array(b))
    except (np.linalg.LinAlgError, ZeroDivisionError, la.IllConditioned):
        return None
    return x if np.all(np.isfinite(x)) and np.all(x >= -1e-9 * np.max(np.abs(x))) else None


def xphi(L, F, delta):
    """the super-solution x_Phi for b = F + delta (delta: block -> value), as {mu: x}, or None"""
    b = [F[c] + delta.get(c[0], 0.0) for c in BN.COMPS]
    x = solve_x(L, b)
    if x is None:
        return None
    return {m: float(x[BN.COMPS.index(("F", m))]) for m in ODD}


def f1_planted(Z=0.0085):
    """the five right-hand sides of b5_bounds_k0.3_Z0.0085.json (M = 1): forcing, unit data in P, Phi, C, vt"""
    w = BN.omega()
    inner, npm = BN.Inner(), BN.NP(w)
    L, idx, ev, fo = majorant(inner, npm, w, Z, KAPPA)
    cert = json.load(open(B5_FORCING_JSON))[0]["supersolution"]
    F = rhs_vectors(Z, KAPPA, fo, {})
    zero = {c: 0.0 for c in F}
    rows = []
    for tag, FF, dl in (("forcing", F, {}), ("unit_P", zero, {"P": 1.0}), ("unit_F", zero, {"F": 1.0}),
                        ("unit_C", zero, {"C": 1.0}), ("unit_v", zero, {"v": 1.0})):
        x = xphi(L, FF, dl)
        cx = max(cert[tag]["x"]["F-1"], cert[tag]["x"]["F+1"])
        sx = max(x.values()) if x else math.inf
        ok = x is not None and cx / 10 <= sx <= 1.01 * cx
        rows.append(dict(tag=tag, sampled=sx, cert=cx, ratio=sx / cx if x else None, ok=ok))
    return dict(Z=Z, perron=ev, forcing=fo, rows=rows,
                cert_forcing=dict(R_phi=91.6, R_C=3.43, T_F=4.15))


def zmax_of(inner, npm, w):
    cx = dict(inner=inner, npm=npm, w=w, nr=6, na=9)
    zc = BN.zcross(cx, KAPPA)
    return 0.5 * (zc["a"]["Z"] + zc["b"]["Z"]), zc["a"]["Z"], zc["b"]["Z"]


def actual_xphi(path_list, ustar):
    """sum over harmonics of n0_inner's actual |Z1_Phi|/u* at ustar (rows of the given files)"""
    for p in path_list:
        for r in json.load(open(os.path.expanduser(p)))["rows"]:
            if abs(r["ustar"] - ustar) < 1e-12:
                return float(sum(r["x1_mu"]))
    return None


def f1(delta):
    w = BN.omega()
    inner, npm = BN.Inner(), BN.NP(w)
    zm, zlo, zhi = zmax_of(inner, npm, w)
    if "ustars" in OPTS:                              # matching points u*: Z = u*/cos(kappa)
        Zs = [float(v) / math.cos(KAPPA) for v in OPTS["ustars"].split(",")]
    elif "Zs" in OPTS:
        Zs = [float(v) for v in OPTS["Zs"].split(",")]
    else:
        Zs = [zm * float(v) for v in OPTS.get("fracs", "0.5,0.75,0.9037").split(",")]
    inners = OPTS.get("inner", "").split(",") if "inner" in OPTS else []
    rows = []
    nr, na = int(OPTS.get("nr", "6")), int(OPTS.get("na", "9"))
    for Z in Zs:
        L, idx, ev, fo = majorant(inner, npm, w, Z, KAPPA, nr, na)
        F = rhs_vectors(Z, KAPPA, fo, delta)
        xm = xphi(L, F, delta)
        us = Z * math.cos(KAPPA)
        xa = actual_xphi(inners, round(us, 4)) if inners else None
        xs = sum(xm.values()) if xm else None
        rows.append(dict(Z=Z, ustar=us, perron=ev, forcing=fo, x_major=xm, x_major_sum=xs, x_actual_sum=xa,
                         f1=(xs / xa if xs and xa else None)))
    return dict(M=M, Zmax=zm, Zmax_bracket=[zlo, zhi], delta=delta, rows=rows)


# ----------------------------------------------------------------------------------------------------------------------
def dref_cmd():
    """delta_ref is a free choice of B5(1) (H8): a larger delta_Phi lowers the floor L_H8 and raises x_Phi through the unit-data
    response. For each delta_ref: L_H8 (S_far), the majorant's x_Phi sum relative to the one with the leading data (c), and
    ln n0 = max(lever + ln c, L_H8) for the best f = f1 rows given in --lever=<label>:<value>,..."""
    import copy
    ustar = float(OPTS["ustar"])
    Z = ustar / math.cos(KAPPA)
    w = BN.omega()
    inner, npm = BN.Inner(), BN.NP(w)
    L, idx, ev, fo = majorant(inner, npm, w, Z, KAPPA)
    ld = json.load(open(os.path.expanduser(OPTS["lead"])))
    base = {"P": 0.0, "F": ld["delta_Phi"], "C": ld["delta_C"], "v": ld["delta_vt"]}
    F = rhs_vectors(Z, KAPPA, fo, base)
    x0 = sum(xphi(L, F, base).values())
    levers = {k_: float(v) for k_, v in (p.split(":") for p in OPTS.get("lever", "").split(",") if p)}
    sub = copy.copy(OPTS)
    rows = []
    for dr in [float(v) for v in OPTS.get("drefs", "200,250,300,400,600,1000").split(",")]:
        dl = dict(base, F=dr)
        c = sum(xphi(L, F, dl).values()) / x0
        OPTS["dref"] = str(dr)
        fl = floor_cmd(quiet=True)
        row = dict(dref=dr, c=c, ln_c=math.log(c), L_S=fl["L_H8"]["S_far"]["L"], L_V=fl["L_H8"]["V_near"]["L"])
        row["total"] = {k_: max(v + row["ln_c"], row["L_S"]) for k_, v in levers.items()}
        row["total_V"] = {k_: max(v + row["ln_c"], row["L_V"]) for k_, v in levers.items()}
        rows.append(row)
        print(f"  delta_ref = {dr:g}: x_Phi sum x{c:.3f} (ln {row['ln_c']:.3f}); L_H8 = {row['L_S']:.2f} (S), {row['L_V']:.2f} (V); "
              + "; ".join(f"{k_}: max({v:.2f} + {row['ln_c']:.2f}, floor) = {row['total'][k_]:.2f} (V floor {row['total_V'][k_]:.2f})"
                          for k_, v in levers.items()))
    OPTS.clear()
    OPTS.update(sub)
    if "out" in OPTS:
        json.dump(dict(M=M, ustar=ustar, rows=rows), open(OPTS["out"], "w"), indent=1)
    return 0


def floor_cmd(quiet=False):
    def h8_remainder(path):
        for line in open(os.path.expanduser(path)):
            if line.startswith("{") and '"delta_R"' in line:
                d = json.loads(line)
                return d["L0"], d["delta_R"]["Phi"], d["delta_T"]["Phi"]
        raise RuntimeError(f"no (H8) record in {path}")
    pts = sorted(h8_remainder(p) for p in OPTS["h8out"].split(","))
    (L1, R1, T1), (L2, R2, _) = pts[0], pts[-1]
    if MUT == "rcert_scale":
        R1, R2 = 10 * R1, 10 * R2
    slope = math.log(R1 / R2) / (L2 - L1)
    ld1, ld = json.load(open(os.path.expanduser(OPTS["lead1"]))), json.load(open(os.path.expanduser(OPTS["lead"])))
    o1, o = json.load(open(os.path.expanduser(OPTS["outer1"]))), json.load(open(os.path.expanduser(OPTS["outer"])))
    dref = float(OPTS.get("dref", "200"))
    Tm = T1 + (ld["delta_Phi"] - ld1["delta_Phi"])            # the series part at M: the certified T at M = 1 plus the change of max |phi_1|
    res = dict(M=M, slope=slope, R_cert_1=dict(zip([L1, L2], [R1, R2])), T=Tm, dref=dref, margin=dref - Tm, L_H8={})
    for tag, g in (("S_far", o["h"]["S"]["h"] / o1["h"]["S"]["h"]), ("S_near", o["h_N1"]["S"]["h"] / o1["h_N1"]["S"]["h"]),
                   ("V_near", o["h_N1"]["V"]["h"] / o1["h_N1"]["V"]["h"])):
        marg = dref - Tm
        L = L2 + math.log(g * R2 / marg) / slope if marg > 0 else math.inf
        res["L_H8"][tag] = dict(g=g, L=L)
    if quiet:
        return res
    print(f"M = {M}: certified remainder at M = 1: R({L1:g}) = {R1:.4g}, R({L2:g}) = {R2:.4g}, slope {slope:.4f} per unit of ln n; "
          f"series part T = {Tm:.4g}, delta_ref = {dref:g}, margin {dref - Tm:.4g}")
    for tag, v in res["L_H8"].items():
        print(f"  {tag}: g = {v['g']:.4g}; (H8)(ii) holds from ln n = {v['L']:.2f}")
    if M == 1:
        ok = 44.0 < res["L_H8"]["S_far"]["L"] <= 45.0
        print(f"planted: M = 1 gives {res['L_H8']['S_far']['L']:.2f}, the certified integer is 45 (fails at 44): {'PASS' if ok else 'FAIL'}")
        if MUT:
            print(f"MUTATION {MUT}: the check must FAIL: {'caught' if not ok else 'NOT caught'}")
            return 1 if not ok else 3
        return 0 if ok else 1
    if "out" in OPTS:
        json.dump(res, open(OPTS["out"], "w"), indent=1)
    return 0


MARGIN_B7 = 12.69          # B7's margin at M = 1 (P7_scope.md 4.4.1: 89.632 - 76.942), held at every M in `arch`


def arch_cmd():
    """ln n0 in B(1)'s architecture (jump at u* = Z cos kappa inside Z_max, B5(1)'s super-solution), with the terms measured:
    1/(2u*) + (1 - mu+) ln u* + ln(||V^-1|| x_cert) + B7's margin, x_cert = s(1) x_majorant, s(1) = the M = 1 certified
    x_Phi sum (b5_jump_d0_1e7.json) over the M = 1 majorant (f1 --M=1 --delta=<certified data>). B7's margin is held."""
    f = json.load(open(os.path.expanduser(OPTS["f1json"])))
    f1 = json.load(open(os.path.expanduser(OPTS["f1json1"])))
    xc = sum(json.load(open(os.path.join(HERE, "b5_jump_d0_1e7.json")))["xPhi"])
    s1 = xc / f1["rows"][0]["x_major_sum"]
    if MUT == "arch_slack":                                   # the certification slack of M = 1 dropped
        s1 = 1.0
    meta = json.load(open(os.path.expanduser(OPTS["inner"])))
    mu, Vinv = meta["mu_plus"], meta["Vinv_norm"]
    out = dict(M=M, s1=s1, rows=[])
    print(f"M = {M}: s(1) = certified {xc:.6g} / majorant {f1['rows'][0]['x_major_sum']:.6g} = {s1:.4f}; mu+ = {mu:.6f}, ||V^-1|| = {Vinv:.4f}, "
          f"B7 margin held at {MARGIN_B7}")
    for r in f["rows"]:
        if not r["x_major_sum"]:
            continue
        u = r["ustar"]
        t = [1 / (2 * u), (1 - mu) * math.log(u), math.log(Vinv * s1 * r["x_major_sum"]), MARGIN_B7]
        out["rows"].append(dict(Z=r["Z"], ustar=u, perron=r["perron"], terms=t, ln_n0=sum(t)))
        print(f"  u* = {u:.5g} (Perron root {r['perron']:.3f}): 1/(2u*) {t[0]:.2f}, (1-mu+) ln u* {t[1]:.2f}, ln(||V^-1|| x_cert) {t[2]:.2f}, "
              f"margin {t[3]:.2f}: ln n0 = {sum(t):.2f}")
    if M == 1:
        ok = abs(out["rows"][-1]["ln_n0"] - 89.632) < 0.2
        print(f"planted: M = 1 at u* = 0.0081 gives {out['rows'][-1]['ln_n0']:.2f} against the certified crossing 89.632: "
              f"{'PASS' if ok else 'FAIL'}")
        if MUT:
            print(f"MUTATION {MUT}: the check must FAIL: {'caught' if not ok else 'NOT caught'}")
            return 1 if not ok else 3
    if "out" in OPTS:
        json.dump(out, open(OPTS["out"], "w"), indent=1)
    return 0


def pr(name, val, bar, ok):
    print(f"  {name}: " + (f"{val:.3e} (bar {bar:.0e}): " if val is not None else "") + ("PASS" if ok else "FAIL"))
    return ok


def cmd_check():
    ok = True
    print(f"planted checks at M = {M}" + (f"   [MUTATION {MUT}]" if MUT else ""))
    r = lead()
    for name, v, bar in lead_check(r):
        ok &= pr(name, v, bar, v < bar)
    Ls = [45.0, 50.0]
    o = outer(Ls)
    print(f"  d0 = |c_5(0)|_1 = {o['d0']:.4e} (certified bound {CERT_D0:.3e})")
    print("  h (V, S, c) = " + ", ".join(f"{o['h'][k_]['h']:.4e}" for k_ in "VSc") + "; certified " +
          ", ".join(f"{CERT_H[k_]:.4e}" for k_ in "VSc"))
    print("  dPhiR = " + ", ".join(f"L = {k_}: {v:.4g}" for k_, v in o["dPhiR"].items()))
    for name, v, bar, good in outer_checks(o):
        ok &= pr(name, v, bar, good)
    if MUT in (None, "h_scale", "d0_scale", "h_cert"):
        pass
    if MUT in (None, "jac"):                              # Z_max(M, 0.3) against B3_scope.md 7 and 8 (M = 1: the certified scan's range)
        w = BN.omega()
        zm, zlo, zhi = zmax_of(BN.Inner(), BN.NP(w), w)
        ref = {1: (0.0090, 0.0100), 3: (0.0027738 * (1 - 1e-4), 0.0027738 * (1 + 1e-4)), 5: (0.0012589 * (1 - 1e-4), 0.0012589 * (1 + 1e-4))}[M]
        good = ref[0] <= zm <= ref[1]
        print(f"  Z_max({M}, 0.3) = {zm:.7g} in [{ref[0]:.7g}, {ref[1]:.7g}]: {'PASS' if good else 'FAIL'}")
        ok &= good
    if M == 1 and MUT in (None, "no_forcing", "jac4"):
        pl = f1_planted()
        print(f"  f1 planted at Z = 0.0085: sampled Perron root {pl['perron']:.4f}; sampled forcing "
              f"R_phi {pl['forcing']['R_phi']:.3f}, R_C {pl['forcing']['R_C']:.3f}, T_F {pl['forcing']['T_F']:.3f} "
              f"(certified 91.6, 3.43, 4.15)")
        for rr in pl["rows"]:
            print(f"    {rr['tag']:8s} sampled x_Phi {rr['sampled']:.4g} vs certified {rr['cert']:.4g}: ratio "
                  f"{rr['ratio'] if rr['ratio'] is None else round(rr['ratio'], 3)} (bar 1/10 to 1.01): "
                  f"{'PASS' if rr['ok'] else 'FAIL'}")
            ok &= rr["ok"]
    if MUT:
        print(f"MUTATION {MUT}: the check must FAIL: {'caught' if not ok else 'NOT caught'}")
        return 1 if not ok else 3
    print("checks: " + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


def main():
    cmd = POS[0] if POS else "check"
    out = None
    if cmd == "check":
        return cmd_check()
    if cmd == "floor":
        return floor_cmd()
    if cmd == "arch":
        return arch_cmd()
    if cmd == "dref":
        return dref_cmd()
    if cmd == "lead":
        out = lead()
        print(f"M = {M}: phi_1 = " + ", ".join(f"mu {k}: {abs(complex(*v)):.5g}" for k, v in out["phi1"].items())
              + f"; delta_Phi = {out['delta_Phi']:.5g}, delta_C = {out['delta_C']:.5g}, delta_vt = {out['delta_vt']:.5g}")
        for name, v, bar in lead_check(out):
            pr(name, v, bar, v < bar)
    elif cmd == "outer":
        Ls = [float(v) for v in OPTS.get("L", "45,50,60,70,80").split(",")]
        out = outer(Ls)
        print(f"M = {M}, K = {K}: d0 = |c_5(0)|_1 = {out['d0']:.4e}")
        print("  h = " + ", ".join(f"{k_}: {out['h'][k_]['h']:.4e} (at |x| = {out['h'][k_]['at_abs']:.3g})" for k_ in "VSc"))
        print("  h on |x| <= 21 (B8's near region N1) = " + ", ".join(f"{k_}: {out['h_N1'][k_]['h']:.4e} (at |x| = {out['h_N1'][k_]['at_abs']:.3g})" for k_ in "VSc"))
        print("  sup |S_k|/weight by order: " + ", ".join(f"{k_}: {v:.4g}" for k_, v in out["growth_per_order"].items()))
        print("  dPhiR(L) = " + ", ".join(f"{k_}: {v:.4g}" for k_, v in out["dPhiR"].items()))
        print(f"  top-degree moduli vs series_arb: worst relative {out['top_degree_worst']:.2e}")
        if "model" in OPTS:
            out["model_exponent_error"] = model_residual_check()
            print(f"  model residual exponents: worst |exponent - expected| = {out['model_exponent_error']:.3f} (bar 0.15)")
    elif cmd == "f1":
        if "planted" in OPTS:
            out = f1_planted()
            for rr in out["rows"]:
                print(f"  {rr['tag']:8s} sampled {rr['sampled']:.4g} certified {rr['cert']:.4g} ratio {rr['ratio']}")
        else:
            ld = lead()
            delta = {"P": 0.0, "F": ld["delta_Phi"], "C": ld["delta_C"], "v": ld["delta_vt"]}
            if "delta" in OPTS:                       # e.g. the certified data of the d0 = 1e7 run: 8.23e-5,122.309,3.2313,6.4632
                delta = dict(zip("PFCv", (float(v) for v in OPTS["delta"].split(","))))
            out = f1(delta)
            print(f"M = {M}: Z_max(0.3) = {out['Zmax']:.7g}; data delta = {delta}")
            for r in out["rows"]:
                print(f"  Z = {r['Z']:.6g} (u* = {r['ustar']:.6g}): Perron root {r['perron']:.4f}; forcing "
                      f"{r['forcing']}; sum x_Phi (majorant) = {r['x_major_sum']}; actual = {r['x_actual_sum']}; f1 = {r['f1']}")
    else:
        print(f"unknown command {cmd}")
        return 2
    if "out" in OPTS and out is not None:
        with open(OPTS["out"], "w") as fh:
            json.dump(out, fh, indent=1, default=str)
    return 0


if __name__ == "__main__":
    sys.exit(main())
