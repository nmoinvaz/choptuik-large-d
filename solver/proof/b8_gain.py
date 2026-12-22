#!/usr/bin/env python3
"""Does B8's bootstrap close at M = 3? The kernel gain and the closing ln n for odd M (proof/B3_scope.md 14, #364).

Double precision where it is a measurement (sampled suprema, long-double range for rho^(K+1)); the exact polynomial algebra of the
formal series is in ball arithmetic at 256 bits, as in b8m_atoms.py, because the residuals of the series cancel to O(eps^K).
NOT a certificate: numerical evidence. Nothing here has been reviewed; the M-general atoms are checked against b8m_atoms.py at
M = 1 only (and against numpy at M = 1, 3, 5: det, adj, eta).

Layers
  atoms_M(K, M, F, om)   b8m_atoms.atoms for every odd M: the same descriptor dict D, with the (M+1) x (M+1) determinant and
                         adjugate of C^K by Laplace expansion (b8m_atoms hard-codes the 2 x 2 case), plus the exact polynomials
  bound mode             b8m_bounds.py (the bound algebra, balls) run on those atoms: an upper bound of the bootstrap at M, the
                         same code path as the certified M = 1 constants (`bound`)
  sampled mode           the same inequalities with every sup taken over sampled points and every norm evaluated exactly at the
                         point (float64): a lower estimate of the bound mode, constant by constant (`sampled`, `h8`, ...)

    python3 b8_gain.py atoms --M=3 [--K=4]            descriptor tables; --M=1 compares them with b8m_atoms
    python3 b8_gain.py bound L0,L0 --M=3 [--outer=full|arc] [--log=f]   b8m_scan.py on the atoms of M (--M=1 --rA=2e-6 --rW=2e-6 is it)
    python3 b8_gain.py bound2csv --logs=M:file,M:file --csv=f           the logs of `bound` as CSV rows
    python3 b8_gain.py sampled lo:hi:step|L0,L0 --M=3 [--outer=..] [--d0=..] [--grid=1] [--csv=f]   sampled bootstrap per ln n
    python3 b8_gain.py diag L0,L0 --M=3 [--outer=..] [--csv=f]        forcing, linear part L of P, its spectral radius, binding regions
    python3 b8_gain.py ablate --M=3 --outer=full --hi=200 [--csv=f]   closing ln n with one term changed (kernel gains, transport,
                                                                       forcing, ||Omega||, weights r^|mu|)
    python3 b8_gain.py weights --M=3 --outer=full --L0=150 [--csv=f]  best per-harmonic weights (Nelder-Mead on rho(L)), then the closing
    python3 b8_gain.py h8 L0,L0 --M=3 --lead=lead.json [--d0=..]      remainder part of delta_Phi of (H8)(ii) on |x| = n^0.3 (arc)
    python3 b8_gain.py h8thr --M=3 --lead=lead.json --d0=.. --drefs=200,400,1000 [--rscale=2.26] [--csv=f]   smallest ln n with T + R <= delta_ref
    python3 b8_gain.py sstar [--csv=f]                                ln n at which the ray decay margin s_* reaches 0
    python3 b8_gain.py check [--csv=f --ratio_csv=f]                  planted checks (exit 0 / 1)

The tables, in data/: b8_gain_scan.csv (sampled and bound2csv), b8_gain_kernel.csv (sampled at equal ln n), b8_gain_ablate.csv
and b8_gain_ablate5.csv (ablate at M = 1, 3 and at 5), b8_gain_diag.csv (diag), b8_gain_weights.csv (weights), b8_gain_h8.csv
and b8_gain_h8_scaled.csv (h8thr, the second with --rscale), b8_gain_sstar.csv (sstar), b8_gain_checks.csv and
b8_gain_ratio.csv (check).

Mutations (--mutate=NAME, each must make `check` exit 1): det_sign, drop_harmonic, series, kernel_sign, grid, dref_low, centre_typo, lp_nocons.

The bootstrap inequality, every constant named (proof/B8_constants.md 5 and 6). P(h) < h componentwise for
h = (h_V, h_S, h_beta, h_c), w1 = rho^(K+1), w_S = theta rho^(K+1), rho = (1 + |x|)^2/n, theta = |x|/(1 + |x|):
    P_V = ||Omega|| (1/(2K+2) + phi_d) h_S + 2 |F|_1 d0
    P_c = (1/(2K+2) + phi_d) sup_{N0,N1,F} (|R_c||beta| + |c^K||R_beta| + |rho_4|)/w1 + d0
    P_S = max_{r in N0,N1,F} [ sup_r |G_1|/w_S + gamma_r sup_{P(r)} (|x G_1'| + |x||W_2|)/w_S ]
    P_beta = max_r [ sup_r |g^|/((n-1) w_S) + (1/(n0-1) + phi_d) sup_{Q(r)} |x g^'|/((n-1) w_S) ]
  from the kernel (Lemma K): s_* = sin(kappa) - sup_{R,F} ||eta||/((n-1)(1 - ||Gamma||));
    H_F = sup_F ||eta||/((1 - ||Gamma||)|x^2 - 1|); N_F = (1 - 1/n0)/(rho_max q_F), q_F = 1 + 2 sin(kappa)/x_F^2 + x_F^-4;
    K_F = exp(H_F^2/(4 N_F s_alpha^2)), s_alpha = sin(alpha)/alpha, alpha = pi/4 + kappa/2;
    gamma_F = K_F sqrt(q_F) rho_max n/(n-1)/s_* + K_F sqrt(pi/(N_F s_alpha^2));  gamma_N0, gamma_N1: 500 cells per radial segment,
    cell value K_r sqrt(Q_r)/((n-1) s_*) + min(alpha e^(H_r alpha), e^(H_r^2/(4 N_r s_alpha^2)) sqrt(pi/(N_r s_alpha^2))),
    N_r = (n-1) r^2/Q_r, Q_r = 1 + 2 r^2 sin(kappa) + r^4, H_r = sup ||eta||/((1 - ||Gamma||)|s^2 - 1|)
  from the data: the norms (l1 over harmonics; induced on operators) of V, S, beta, c - 1, [c beta], Gamma = (C^2 - I)/(x^2 - 1),
    eta~ = Neta/det C (eta = x^2 eta~), tau_D, tau_v, tau_b, rho_4 and their x d/dx, x (x d/dx)' (the atoms), ||Omega|| = M|omega|,
    |2F|_1, d0 (the light-cone gauge offset of Lemma LC); for (H8)(ii) T_Phi = max_mu |phi_1,mu|, delta_C = max |[F^2]|
  choices: K = 4, kappa = 0.3, kappa_1 = 0.6, delta = 0.05 (phi_d = arcsin(delta/2)), x_F = 20, r_1 = 0.05, gamma = 0.3, the
    mode (R_out = R'_n = (kappa_1 n/(cos(kappa) ln n))^(1/2) "full", or n^gamma "arc"), delta_ref, d0, the norm (l1; weighted).
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
for _sub in ("inner_pert", "inner_stokes", "inner_borel", ""):
    sys.path.insert(0, os.path.join(HERE, "..", _sub))
import numpy as np                                    # noqa: E402
from flint import acb, arb, acb_poly, ctx             # noqa: E402
import b8_formal as BF                                # noqa: E402
import b8m_formal as MF                               # noqa: E402
import b8m_atoms as AT                                # noqa: E402

PREC = BF.PREC
ctx.prec = PREC

OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPTS.get("mutate", "")
KNOWN_MUT = ("", "det_sign", "drop_harmonic", "kernel_sign", "dref_low", "grid", "series", "centre_typo", "lp_nocons")
if MUT not in KNOWN_MUT:
    print(f"unknown mutation {MUT}")
    sys.exit(2)

# the parameter points of b5_numeric.CENTRES (Theorem A(M)'s centre p^ for M = 3, 5), copied: importing b5_numeric parses
# argv and loads the inner solver. check_centres() compares them with its source text.
A_STAR, WF_STAR = "2.5421480475", "0.7769940136"
CENTRES = {1: [A_STAR, WF_STAR],
           3: ["2.72647588563088004", "1.01560309485773330", "0.144419478470076894", "0.0110874258881167086"],
           5: ["2.71857918921174241", "0.999228403206567783", "0.149203574911447506", "0.0147190524902513529",
               "0.00840534690576166107", "0.00147034518159157803"]}


def check_centres():
    txt = open(os.path.join(HERE, "b5_numeric.py")).read()
    typo = (lambda v: v[:-1] + ("0" if v[-1] != "0" else "1")) if MUT == "centre_typo" else (lambda v: v)    # the control
    return all(f'"{typo(s)}"' in txt for c in CENTRES.values() for s in c)


def profile(M, rA="0", rW="0"):
    """(F, omega) of the centre of A(M) in B8's convention (F_{+-1} = A/2: harmonic m rotated by i^m from fixed_point_M's
    F_{+-1} = -+ i A/2, a phase that leaves every modulus alone). M = 1 with a box radius is b8m_formal.params."""
    ctx.prec = PREC
    if M == 1:
        return MF.params(rA, rW, M=1)
    import fixed_point_M as FPM
    if rA != "0" or rW != "0":
        raise ValueError("a parameter box is defined for M = 1 only")
    Fh = FPM.fh_from(CENTRES[M], M)
    F = {m: Fh[m] * (acb(0, 1) ** m) for m in Fh}
    om = acb(MF.W0() * arb(CENTRES[M][1]))
    return F, om


# ------------------------------------------------------------------ the determinant for every odd M
def bp_det(Mx, rows, cols, memo=None):
    """determinant of the submatrix rows x cols of a matrix of bivariate polynomials {j: acb_poly} (Laplace along the
    first row; memoized over the column sets)"""
    memo = {} if memo is None else memo
    key = (tuple(rows), tuple(cols))
    if key in memo:
        return memo[key]
    if len(rows) == 1:
        out = Mx.get((rows[0], cols[0]), {})
    else:
        out = {}
        for pos, c in enumerate(cols):
            a = Mx.get((rows[0], c), {})
            if not a:
                continue
            sub = bp_det(Mx, rows[1:], cols[:pos] + cols[pos + 1:], memo)
            if not sub:
                continue
            term = BF.bmul(a, sub)
            sgn = -1 if pos % 2 else 1
            if MUT == "det_sign" and pos == 1:
                sgn = -sgn
            out = BF.badd(out, BF.bscale(term, sgn))
    memo[key] = out
    return out


def det_adj(C, O):
    """(det C, adj C) of the operator C on the odd harmonics O; C and the results are dicts {(mu, nu): bivariate}"""
    n = len(O)
    memo = {}
    det = bp_det(C, list(O), list(O), memo)
    adj = {}
    for i, r in enumerate(O):
        for j, c in enumerate(O):
            # adj[r, c] = (-1)^(i + j) det(C without row c and column r)
            rows = [O[k] for k in range(n) if k != j]
            cols = [O[k] for k in range(n) if k != i]
            d = bp_det(C, rows, cols, {}) if n > 1 else BF.bconst(acb(1))
            adj[(r, c)] = BF.bscale(d, -1 if (i + j) % 2 else 1)
    return det, adj


# ------------------------------------------------------------------ b8m_atoms.atoms for every odd M
def atoms_M(K, M, F, om, rems_out=None, polys_out=None):
    """The descriptor dict D (the same keys and form as b8m_atoms.atoms) and consts, for odd M, with b and c on |nu| <= M + 1,
    p and m on |mu| <= M. consts: absw = ||Omega|| = M |omega|, absf = |2F|_1 / 4 (b8m_bounds' d0 term is 4 absf d0 at
    M = 1, where it is 2|F|_1 d0)."""
    O, E = MF.harm(M)
    one = BF.bconst(acb(1))
    PO = polys_out if polys_out is not None else {}
    fs = MF.formal(K + 1, F, om, M=M)
    V = {m: AT.comp_bp(fs["V"], m, K) for m in O}
    S = {m: AT.comp_bp(fs["S"], m, K) for m in O}
    if MUT == "series":                     # the control: S's eps^1 coefficient scaled by 1.01, as b8m_atoms --mutate=series
        S = {m: {j: (p * acb("1.01") if j == 1 else p) for j, p in S[m].items()} for m in O}
    Dl = {m: AT.comp_bp(fs["Dl"], m, K) for m in O}
    be = {k: AT.comp_bp(fs["be"], k, K) for k in E}
    c = {k: AT.comp_bp(fs["c"], k, K) for k in E}
    cm1 = dict(c)
    cm1[0] = BF.badd(c[0], BF.bscale(one, -1))
    Om = {m: acb(0, m) * om for m in O}
    D, rems = {}, {}

    def mult_op(g):
        # control drop_harmonic: the coupling between the top harmonic and the others is dropped
        return {(mu, nu): ({} if (MUT == "drop_harmonic" and mu != nu and max(abs(mu), abs(nu)) == M) else g.get(mu - nu, {}))
                for mu in O for nu in O}

    def put(name, v, jmin=None, m0=0, parity=0, deriv=2):
        vv, r = AT.struct_vec(v, jmin, m0, parity)
        rems[name] = r
        D[name] = AT.vdesc(vv)
        d1, _ = AT.struct_vec(AT.vxd(vv), jmin, max(m0, 1) if m0 > 0 else 0, parity)
        D["x" + name + "'"] = AT.vdesc(d1)
        PO[name], PO["x" + name + "'"] = ("vec", vv), ("vec", d1)
        if deriv >= 2:
            d2, _ = AT.struct_vec(AT.vxd(d1), jmin, max(m0, 1) if m0 > 0 else 0, parity)
            D["x(x" + name + "')'"] = AT.vdesc(d2)
            PO["x(x" + name + "')'"] = ("vec", d2)
        return vv

    put("V", V, None, 0, 0)
    S = put("S", S, 1, 2, 0)
    put("S/x2", AT.vdivx2(S), 1, 0, 0)
    be = put("beta", be, 1, 2, 0)
    put("beta/x2", AT.vdivx2(be), 1, 0, 0)
    cm1 = put("c-1", cm1, 1, 0, 0)
    cb = AT.vprod(c, be, E)
    cb = put("cb", cb, 1, 2, 0)
    put("cb/x2", AT.vdivx2(cb), 1, 0, 0)
    Y = AT.vadd(V, S)
    put("Y", Y, None, 0, 0)
    put("Dl", Dl, None, 1, 1)
    C = AT.mat_add(mult_op(c))
    I2 = {(mu, nu): (one if mu == nu else {}) for mu in O for nu in O}
    C2mI = AT.mat_add(AT.mat_mul(C, C), AT.mat_scale(I2, -1))
    Gam = {}
    for k, p in C2mI.items():
        q = {}
        for j, pp in p.items():
            qq, r = divmod(pp, acb_poly([-1, 0, 1]))
            for cf in r.coeffs():
                if not cf.contains(0):
                    raise ValueError("Gamma: C^2 - I not divisible by x^2 - 1")
            q[j] = qq
        Gam[k] = BF.bp(q)
    Gam = {k: AT.struct_vec({0: v}, 1, 0, 0)[0][0] for k, v in Gam.items()}
    D["Gamma"] = AT.mdesc(Gam)
    xG = {k: BF.bx(BF.bdx(v)) for k, v in Gam.items()}
    D["xGamma'"] = AT.mdesc(xG)
    xxG = {k: BF.bx(BF.bdx(v)) for k, v in xG.items()}
    D["x(xGamma')'"] = AT.mdesc(xxG)
    PO["Gamma"], PO["xGamma'"], PO["x(xGamma')'"] = ("mat", Gam), ("mat", xG), ("mat", xxG)
    det, adj = det_adj(C, O)
    detm1 = AT.struct_vec({0: BF.badd(det, BF.bscale(one, -1))}, 1, 0, 0)[0][0]
    D["det-1"] = AT.desc_table([detm1])
    D["xdet'"] = AT.desc_table([BF.bx(BF.bdx(detm1))])
    D["x(xdet')'"] = AT.desc_table([BF.bx(BF.bdx(BF.bx(BF.bdx(detm1))))])
    PO["det-1"], PO["xdet'"] = ("sca", detm1), ("sca", BF.bx(BF.bdx(detm1)))
    PO["x(xdet')'"] = ("sca", BF.bx(BF.bdx(BF.bx(BF.bdx(detm1)))))
    nm1 = BF.badd(BF.bconst(acb(1), -1), BF.bscale(one, -1))          # n - 1 = eps^-1 - 1
    cbx2 = AT.vdivx2(cb)
    Mcb, Mcbx2 = mult_op(cb), mult_op(cbx2)
    OmM = {(mu, nu): (BF.bconst(Om[mu]) if mu == nu else {}) for mu in O for nu in O}
    detI = {(mu, nu): (det if mu == nu else {}) for mu in O for nu in O}
    comm = AT.mat_add(AT.mat_mul(C, OmM), AT.mat_scale(AT.mat_mul(OmM, C), -1))
    t1 = {k: BF.bmul(BF.bmul(nm1, det), v) for k, v in Gam.items()}
    t2 = {k: BF.bmul(det, v) for k, v in AT.mat_mul(C, Mcbx2).items()}
    t3 = AT.mat_scale(AT.mat_mul(detI, AT.mat_add(AT.mat_scale(OmM, 2), I2)), -1)
    t4 = AT.mat_scale(AT.mat_mul(AT.mat_add(comm, AT.mat_scale(Mcb, -1)), adj), -1)
    Neta = AT.mat_add(t1, t2, t3, t4)
    Neta = {k: AT.struct_vec({0: v}, 0, 0, 0)[0][0] for k, v in Neta.items()}
    D["Neta"] = AT.mdesc(Neta)
    xN = {k: BF.bx(BF.bdx(v)) for k, v in Neta.items()}
    D["xNeta'"] = AT.mdesc(xN)
    xxN = {k: BF.bx(BF.bdx(v)) for k, v in xN.items()}
    D["x(xNeta')'"] = AT.mdesc(xxN)
    PO["Neta"], PO["xNeta'"], PO["x(xNeta')'"] = ("mat", Neta), ("mat", xN), ("mat", xxN)
    epsP = BF.bconst(acb(1), 1)
    Sx = {m: BF.bdx(S[m]) for m in O}
    cSx = AT.vprod(c, Sx, O)
    cbS = AT.vprod(cb, S, O)
    cS = AT.vprod(c, S, O)
    tauD = AT.vadd(AT.vx(cSx), AT.vscale(AT.vx({m: BF.bdx(Dl[m]) for m in O}, 2), -1),
                   {m: BF.bscale(BF.bx(Dl[m]), -Om[m]) for m in O}, cbS,
                   {m: BF.bmul(nm1, cS[m]) for m in O})
    put("tauD", tauD, K, 2, 0)
    tauv = AT.vadd(AT.vprod(c, Dl, O), AT.vscale(AT.vx(Y), -1))
    put("tauv", tauv, K + 1, 3, 1)
    H = AT.vscale(AT.vadd(AT.vprod(S, S, E), AT.vprod(Dl, Dl, E)), acb("0.5"))
    bH = AT.vprod(be, H, E)
    taub = AT.vadd(AT.vxd(be), {k: BF.bmul(nm1, be[k]) for k in E}, AT.vprod(be, be, E),
                   AT.vscale(H, -1), {k: BF.bmul(epsP, H[k]) for k in E},
                   AT.vscale({k: BF.bmul(epsP, bH[k]) for k in E}, -1))
    put("taub", taub, K, 2, 0)
    rho4 = AT.vadd(AT.vxd(c), AT.vscale(cb, -1))
    put("rho4", rho4, K + 1, 2, 0)
    sumF = sum((abs(F[m]) for m in O), arb(0))
    consts = dict(Fabs={m: float(abs(F[m]).mid()) for m in O}, absw=arb((M * abs(om)).upper()), absf=arb((sumF / 2).upper()))
    if rems_out is not None:
        rems_out.update(rems)
    return D, consts


def centre_zeros_M(K, M):
    """b8m_atoms.centre_zeros for every M: every structural entry removed must be rounding noise at the centre"""
    F, om = profile(M)
    rc = {}
    atoms_M(K, M, F, om, rems_out=rc)
    return all(v < arb(AT.ZERO_BOUND) for v in rc.values()), {k: float(v) for k, v in rc.items()}


def desc_equal(Da, Db):
    """the two descriptor dicts agree: same keys, m0, w, and every coefficient ball equal in its upper end"""
    worst = 0.0
    for k in set(Da) | set(Db):
        a, b = Da.get(k), Db.get(k)
        if a is None or b is None:
            if a is not b:
                return False, f"{k}: one is None"
            continue
        if a["m0"] != b["m0"] or a["w"] != b["w"] or set(a["coef"]) != set(b["coef"]):
            return False, f"{k}: shape differs"
        for kk, v in a["coef"].items():
            w = b["coef"][kk]
            denom = max(abs(float(v)), 1e-300)
            worst = max(worst, abs(float(v) - float(w)) / denom)
    return worst < 1e-12, f"worst relative difference {worst:.2e}"


def cmd_atoms():
    M = int(OPTS.get("M", "1"))
    K = int(OPTS.get("K", "4"))
    F, om = profile(M)
    D, C = atoms_M(K, M, F, om)
    print(f"M = {M}, K = {K}: |omega| = {float(abs(om)):.6f}, ||Omega|| = {float(C['absw']):.6f}, absf = {float(C['absf']):.6f}")
    if M == 1:
        D1, C1 = AT.atoms(K, "0", "0")
        ok, msg = desc_equal(D, D1)
        print(f"descriptors against b8m_atoms.atoms: {'equal' if ok else 'DIFFER'} ({msg})")
        return 0 if ok else 1
    for k, d in D.items():
        if d is None:
            print(f"  {k:12s} (zero)")
            continue
        js = {}
        for (j, m), v in d["coef"].items():
            js[j] = js.get(j, arb(0)) + v
        print(f"  {k:12s} m0 {d['m0']}, w {d['w']:+d}, j {min(js)}..{max(js)}: "
              + ", ".join(f"[{j}] {float(v):.4g}" for j, v in sorted(js.items())[:4]))
    return 0


# ------------------------------------------------------------------ sampled mode
# The inequalities of b8m_bounds.known / kernel_consts / improve, evaluated in float64 at sample points: every descriptor
# bound |p(x)| <= theta^m0 X^w sum_j ... is replaced by the exact norm of the exact polynomial at the point, every region
# supremum by the maximum over the points of the region, every lower bound by its value at the point. Since each
# replacement is at most the certified one, a sampled constant is at most the bound-mode constant (checked by `check`).
KAPPA, KAPPA1, DELTA, XF, R1, GAMMA0 = 0.3, 0.6, 0.05, 20.0, 0.05, 0.3
ALPHA = np.pi / 4 + KAPPA / 2
SK = np.sin(KAPPA)
SALPHA = np.sin(ALPHA) / ALPHA
PHID = np.arcsin(DELTA / 2)
REGS = ("N0", "N1", "R", "F")
PATH_P = {"N0": ("N0",), "N1": ("R", "N1"), "F": ("R", "F")}
PATH_Q = {"N0": ("N0",), "N1": ("N0", "N1"), "F": ("N0", "N1", "F")}
XREG = ("N0", "N1", "F")
KZ = 80                                  # powers of z = x^2/n cached


def terms_of(bp):
    J, Mm, C = [], [], []
    for j, p in bp.items():
        for m, cf in enumerate(p.coeffs()):
            z = complex(float(cf.real.mid()), float(cf.imag.mid()))
            if z != 0:
                J.append(j)
                Mm.append(m)
                C.append(z)
    return np.array(J, int), np.array(Mm, int), np.array(C, complex)


def gamma_F_formula(n, rho_max, hp_ray, HF, sk=None, nf=None):
    """Lemma K.3 on F (proof/B8_constants.md 5): s_* = sin(kappa) - sup||H'|| on the ray and the far region,
    N_F = (1 - 1/n)/(rho_max q_F), K_F = exp(H_F^2/(4 N_F s_alpha^2)),
    gamma_F = K_F sqrt(q_F) rho_max n/(n-1)/s_* + K_F sqrt(pi/(N_F s_alpha^2))"""
    sk = SK if sk is None else sk
    nf = n / (n - 1) if nf is None else nf
    sstar = sk - hp_ray
    if not sstar > 0:
        raise ValueError("ray decay margin s_* not positive")
    qF = 1 + 2 * SK / XF ** 2 + 1 / XF ** 4
    NF = (1 - 1 / n) / (rho_max * qF)
    KF = float(np.exp(HF ** 2 / (4 * NF * SALPHA ** 2)))
    gF = KF * qF ** 0.5 * rho_max * nf / sstar + KF * (np.pi / (NF * SALPHA ** 2)) ** 0.5
    return sstar, NF, KF, gF


def weight_fn(wr):
    """the weight of harmonic m: wr ** |m| for a number wr >= 1, or the dict {|m|: weight}"""
    if isinstance(wr, dict):
        return lambda m: np.longdouble(wr[abs(m)])
    return lambda m: np.longdouble(wr) ** abs(m)


class Pts:
    """sample points of the regions N0, N1, R, F for n = e^L0 and the cached powers of z = x^2/n"""

    def __init__(self, L0, outer, grid=1, x=None, wr=1.0):
        if np.finfo(np.longdouble).minexp > -16000:
            sys.exit("b8_gain.py's sampled parts need an 80-bit np.longdouble (x86-64 Linux): (e^-200)^5 underflows a double")
        self.wr = wr
        self.L0 = L0
        self.n = np.exp(np.longdouble(L0))       # extended precision for the range: rho^(K+1) underflows a double
        n = self.n
        self.Rout = (KAPPA1 * n / (np.cos(KAPPA) * L0)) ** 0.5 if outer == "full" else n ** GAMMA0
        if not self.Rout > XF:
            raise ValueError("R_out below x_F")
        self.cache = {}
        if x is not None:                    # an explicit point set, no regions
            self.reg = {}
            self._finish(np.asarray(x, complex))
            return
        g = max(1, int(grid))
        args = lambda m: np.linspace(0.0, ALPHA, m * g - (g - 1) if g > 1 else m)
        pts, reg = [], {}

        def add(name, r, a):
            x = (np.asarray(r, np.longdouble)[:, None] * np.exp(1j * np.asarray(a, np.longdouble))[None, :]).ravel()
            pts.append(x)
            reg.setdefault(name, []).append(np.arange(self.size(), self.size() + len(x)))
            self._sz = self.size() + len(x)
        self._sz = 0
        self.size = lambda: self._sz
        add("N0", np.geomspace(1e-4, R1, 8 * g), args(7))
        d2 = DELTA / 2
        rN1 = np.unique(np.concatenate([np.geomspace(R1, XF, 40 * g), [1 - d2, 1 + d2, 1.0, 0.9, 1.1]]))
        add("N1", rN1, args(15))
        ring = 1 + d2 * 1.0000001 * np.exp(1j * np.linspace(0, np.pi, 13 * g))
        keep = (np.angle(ring) >= 0) & (np.angle(ring) <= ALPHA)
        pts.append(ring[keep])
        reg["N1"].append(np.arange(self.size(), self.size() + int(keep.sum())))
        self._sz += int(keep.sum())
        add("R", np.geomspace(1e-4, XF, 40 * g), [ALPHA])
        rF = np.unique(np.concatenate([np.geomspace(XF, self.Rout, 40 * g), [self.Rout]]))
        if MUT == "grid":                       # the control: the far end of F is not sampled
            rF = rF[rF < 0.5 * self.Rout]
        add("F", rF, args(15))
        add("A", [n ** GAMMA0], args(15))                         # the inner arc |x| = n^gamma of B5 (H8)
        self.x = np.concatenate(pts)
        self.reg = {k: np.concatenate(v) for k, v in reg.items()}
        # the disc |x - 1| < delta/2 is not in the domain
        good = ~(np.abs(self.x - 1) < d2 * (1 - 1e-12))
        newidx = np.cumsum(good) - 1
        for k in ("N0", "N1", "R", "F", "A"):
            self.reg[k] = newidx[self.reg[k][good[self.reg[k]]]]
        self.x = self.x[good]
        self._finish(self.x)

    def _finish(self, x):
        self.x = np.asarray(x, np.clongdouble)
        x = self.x
        self.ax = np.abs(x)
        self.X = 1 + self.ax
        self.th = self.ax / self.X
        self.rho = self.X ** 2 / self.n
        z = x ** 2 / self.n
        self.Zk = np.cumprod(np.concatenate([np.ones((1, len(z)), np.clongdouble), np.tile(z, (KZ, 1))]), axis=0)

    def evalbp(self, bp):
        """sum_j eps^j p_j(x) at the points, via x^m eps^j = x^(m mod 2) z^(m div 2) eps^(j - m div 2)"""
        J, Mm, C = terms_of(bp)
        out = np.zeros(len(self.x), np.clongdouble)
        if len(J) == 0:
            return out
        k, par, e = Mm // 2, Mm % 2, J - Mm // 2
        if k.max() >= KZ:
            raise ValueError("degree beyond the cached powers of z")
        with np.errstate(over="ignore", under="ignore"):
            co = C.astype(np.clongdouble) * np.exp(-np.longdouble(self.L0) * e.astype(np.longdouble))
            for p in (0, 1):
                for kk in np.unique(k[par == p]):
                    s = co[(par == p) & (k == kk)].sum()
                    out += (self.x if p else 1.0) * s * self.Zk[kk]
        return out

    def norm(self, obj):
        """exact l1 norm at the points; with wr > 1 the weighted norm sum_mu wr^|mu| |f_mu| (vectors) and its induced
        operator norm max_nu sum_mu wr^(|mu| - |nu|) |A_mu,nu|; wr >= 1 keeps the norm submultiplicative"""
        kind, d = obj
        wf = weight_fn(self.wr)
        if kind == "sca":
            return np.abs(self.evalbp(d))
        if kind == "vec":
            return sum(wf(m) * np.abs(self.evalbp(p)) for m, p in d.items()) if d \
                else np.zeros(len(self.x), np.longdouble)
        cols = sorted({c for (_, c) in d})
        best = np.zeros(len(self.x), np.longdouble)
        for c in cols:
            best = np.maximum(best, sum(wf(r) / wf(c) * np.abs(self.evalbp(p))
                                        for (r, c2), p in d.items() if c2 == c))
        return best

    def val(self, polys, name):
        key = id(polys), name
        if key not in self.cache:
            self.cache[key] = self.norm(polys[name])
        return self.cache[key]


class NQ:
    """|f| <= v, |x f'| <= d, |x (x f')'| <= d2 (arrays over the sample points); lo as in b8_alg.Q"""

    def __init__(self, v, d=None, d2=None, lo=None):
        self.v, self.d, self.d2, self.lo = v, d, d2, lo

    def __add__(self, o):
        add = lambda a, b: None if (a is None or b is None) else a + b
        return NQ(self.v + o.v, add(self.d, o.d), add(self.d2, o.d2))

    def __mul__(self, o):
        if not isinstance(o, NQ):
            return NQ(self.v * o, None if self.d is None else self.d * o, None if self.d2 is None else self.d2 * o)
        d = None if (self.d is None or o.d is None) else self.d * o.v + self.v * o.d
        d2 = None
        if all(t is not None for t in (self.d, o.d, self.d2, o.d2)):
            d2 = self.d2 * o.v + self.d * o.d * 2 + self.v * o.d2
        return NQ(self.v * o.v, d, d2)

    __rmul__ = __mul__


def qinv(g, what="lower bound"):
    if not np.all(g.lo > 0):
        raise ValueError(what)
    il = 1 / g.lo
    d = None if g.d is None else g.d * il * il
    d2 = None
    if g.d is not None and g.d2 is not None:
        d2 = g.d2 * il * il + g.d * g.d * il ** 3 * 2
    return NQ(il, d, d2)


def one_plus(small):
    q = NQ(1 + small.v, small.d, small.d2)
    q.lo = 1 - small.v
    if not np.all(q.lo > 0):
        raise ValueError("1 - small not positive")
    return q


class Samp:
    """the sampled analogue of b8m_bounds.Geo + known(): everything the bootstrap needs, at the points"""

    def __init__(self, K, M, L0, outer, polys, consts, grid=1, d0=0.0, scales=None, wr=1.0):
        self.K, self.M, self.L0, self.outer, self.d0 = K, M, L0, outer, d0
        self.scales = dict(gF=1.0, hp=1.0, forcing=1.0, couple=1.0)
        self.scales.update(scales or {})
        self.wr = wr
        self.P = P = Pts(L0, outer, grid, wr=wr)
        self.n = P.n
        self.absw = float(consts["absw"].mid()) * self.scales.get("omega", 1.0)
        self.absf = sum(float(weight_fn(wr)(m)) * v for m, v in consts["Fabs"].items()) / 2
        self.polys = polys
        self.rho_max = float(P.rho[P.reg["F"]].max())
        self.known()

    def fd(self, name, dname=None, d2name=None):
        g = lambda k: None if k is None else self.P.val(self.polys, k)
        return NQ(g(name), g(dname), g(d2name))

    def sup(self, arr, regions):
        idx = np.concatenate([self.P.reg[r] for r in regions])
        v = arr[idx]
        if not np.all(np.isfinite(v)):
            raise ValueError("non-finite value in a supremum")
        return float(v.max())

    def known(self):
        P, n = self.P, self.n
        ax = P.ax
        N = len(ax)
        LD = np.longdouble
        one = NQ(np.ones(N, LD), np.zeros(N, LD), np.zeros(N, LD))
        k = {}
        x = NQ(ax, ax.copy(), ax.copy(), lo=ax.copy())
        x2 = NQ(ax ** 2, 2 * ax ** 2, 4 * ax ** 2)
        nf = n / (n - 1)
        zero = np.zeros(N, LD)
        eps = NQ(np.full(N, 1 / n), zero, zero)
        eps1 = NQ(np.full(N, nf / n), zero, zero)
        nm1 = NQ(np.full(N, n), zero, zero)
        Om = NQ(np.full(N, self.absw), zero, zero)
        half, two = NQ(np.full(N, 0.5), zero, zero), NQ(np.full(N, 2.0), zero, zero)
        for nm in ("V", "S", "S/x2", "beta", "beta/x2", "c-1", "cb", "cb/x2", "Y", "Dl", "tauD", "tauv", "taub", "rho4"):
            k[nm] = self.fd(nm, "x" + nm + "'", "x(x" + nm + "')'")
        k["xtauv"] = self.fd("xtauv'", "x(xtauv')'")
        k["xc"] = self.fd("xc-1'", "x(xc-1')'")
        k["Gam"] = self.fd("Gamma", "xGamma'", "x(xGamma')'")
        det = one_plus(self.fd("det-1", "xdet'", "x(xdet')'"))
        iDet = qinv(det)
        Neta = self.fd("Neta", "xNeta'", "x(xNeta')'")
        etaT = Neta * iDet
        cK = one_plus(k["c-1"])
        iCK = qinv(cK)
        omG = one_plus(k["Gam"])
        a2 = np.abs(P.x ** 2 - 1)
        x2m1 = NQ(a2, 2 * ax ** 2, 4 * ax ** 2, lo=a2.copy())
        DK = x2m1 * omG
        DK.lo = x2m1.lo * omG.lo
        AK = nm1 * omG + x2 * etaT
        rel = k["Gam"].v + (1 + k["Gam"].v) / n + (x2 * etaT).v / n
        if not np.all(rel < 1):
            raise ValueError("A^K lower bound")
        AK.lo = (1 - rel) * n
        BK = one + k["cb"] * iCK + cK * Om * iCK
        bbK = one + k["beta"] * eps1
        DltX = iCK * k["Y"]
        Dlt = x * DltX
        e = (Om + BK + cK * k["cb/x2"]) * eps1
        ope = one_plus(e)
        ellx2 = bbK * (k["S/x2"] + DltX * iCK)
        q = ellx2 * qinv(ope) * DK * eps1
        rho2 = (x2 * k["rho4"] * iCK * k["Y"] + cK * k["tauD"] + x * k["xtauv"] + x * k["xc"] * iCK * k["tauv"]
                + x * cK * Om * iCK * k["tauv"])
        rho3 = k["taub"] + bbK * iCK * k["tauv"] * (Dlt + k["Dl"]) * half
        fs_ = self.scales["forcing"]
        if fs_ != 1.0:
            rho2, rho3 = rho2 * fs_, rho3 * fs_
            k["rho4"] = k["rho4"] * fs_
        rho4 = k["rho4"]
        k.update(one=one, x=x, x2=x2, eps=eps, eps1=eps1, nm1=nm1, Om=Om, half=half, two=two, det=det, etaT=etaT, cK=cK,
                 iCK=iCK, omG=omG, DK=DK, iDK=qinv(DK), AK=AK, iAK=qinv(AK), BK=BK, bbK=bbK, Dlt=Dlt, q=q,
                 xq=NQ(q.d, q.d2), rho2=rho2, rho3=rho3, nf=nf)
        self.k = k
        self.kc = self.kernel(self.scales["hp"])
        self.kc["gF"] *= self.scales["gF"]
        self.kc["gN0"] *= self.scales.get("gN", 1.0)
        self.kc["gN1"] *= self.scales.get("gN", 1.0)

    # -------------------------------------------------------------- Lemma K, sampled
    def kernel(self, hp_scale=1.0):
        """s_*, H_F, N_F, K_F, gamma_F as b8m_bounds.kernel_consts, with sup over the sampled points of R and F of
        ||eta||/(n (1 - ||Gamma||)) and of ||eta||/(|x^2 - 1| (1 - ||Gamma||)); gamma_N0, gamma_N1 from cells of radii"""
        P, k, n = self.P, self.k, self.n
        eta = (k["x2"] * k["etaT"]).v
        G = k["Gam"].v
        hpv = eta * k["nf"] / n / (1 - G) * hp_scale
        sk = -SK if MUT == "kernel_sign" else SK          # the control: Lemma K.1's sign of Re(lambda dx) flipped
        hp_ray = max(self.sup(hpv, ("R",)), self.sup(hpv, ("F",)))
        HFv = eta / ((1 - G) * np.abs(P.x ** 2 - 1)) * hp_scale
        HF = self.sup(HFv, ("F",))
        sstar, NF, KF, gF = gamma_F_formula(n, self.rho_max, hp_ray, HF, sk, k["nf"])
        gN = {"N0": 0.0, "N1": 0.0}
        d2 = DELTA / 2
        args9 = np.linspace(0.0, ALPHA, 9)
        for reg, segs in (("N0", [(0.0, R1)]), ("N1", [(R1, 1 - d2), (1 - d2, 1 + d2), (1 + d2, XF)])):
            for a, b in segs:
                edges = np.linspace(a, b, 501)                # the certified 500 cells per segment
                rad = edges.copy()
                rad[0] = max(rad[0], 1e-9)
                xs = rad[:, None] * np.exp(1j * args9)[None, :]
                outside = np.abs(xs - 1) >= d2 * (1 - 1e-12)
                Pk = Pts(self.L0, self.outer, x=xs.ravel(), wr=self.wr)
                etak = Pk.ax ** 2 * Pk.val(self.polys, "Neta") / (1 - Pk.val(self.polys, "det-1"))
                Gk = Pk.val(self.polys, "Gamma")
                den = (1 - Gk) * np.abs(Pk.x ** 2 - 1)
                Hp = (etak / den * hp_scale).reshape(xs.shape)
                Hp = np.where(outside, Hp, 0.0).max(axis=1)
                Hc = np.maximum(Hp[:-1], Hp[1:])
                ra, rb = edges[:-1], edges[1:]
                Qa = 1 + 2 * rb * rb * SK + rb ** 4
                Np = (n - 1) * ra * ra / Qa
                opt1 = Hc * ALPHA
                with np.errstate(all="ignore"):
                    opt2 = np.where(Np > 0, Hc * Hc / (4 * Np * SALPHA ** 2), np.inf)
                    lnK = np.minimum(opt1, opt2)
                    arc2 = np.where(Np > 0, np.exp(opt2) * np.sqrt(np.pi / (Np * SALPHA ** 2)), np.inf)
                    arc1 = ALPHA * np.exp(opt1)
                    g = np.exp(lnK) * np.sqrt(Qa) / ((n - 1) * sstar) + np.minimum(arc1, arc2)
                if not np.all(np.isfinite(g)):
                    raise ValueError("kernel cell not finite")
                gN[reg] = max(gN[reg], float(g.max()))
        return dict(sstar=sstar, HF=HF, NF=NF, KF=KF, gF=gF, gN0=gN["N0"], gN1=gN["N1"])

    # -------------------------------------------------------------- the improvement map, sampled
    def improve(self, b, extra=False):
        k, P, n = self.k, self.P, self.n
        K, nf = self.K, k["nf"]
        N = len(P.ax)
        w1 = P.rho ** (K + 1)
        wS = P.th * P.rho ** (K + 1)
        iwS = 1 / wS
        one, x, x2, eps, eps1, nm1, Om, half, two = (k[s] for s in ("one", "x", "x2", "eps", "eps1", "nm1", "Om", "half", "two"))
        cK, iCK, SK_, VK, bK, AK, iAK, DK, iDK, BK, bbK, YK, q, xq = (
            k["cK"], k["iCK"], k["S"], k["V"], k["beta"], k["AK"], k["iAK"], k["DK"], k["iDK"], k["BK"], k["bbK"], k["Y"],
            k["q"], k["xq"])
        MK, Dlt, DlK, rho2, rho3, rho4 = k["cb"], k["Dlt"], k["Dl"], k["rho2"], k["rho3"], k["rho4"]
        zero = np.zeros(N, np.longdouble)

        def build(RS, RbH, Rc, RV):
            Rb = RbH + q * RS
            Rb0 = q * RS
            c = cK + Rc
            c.lo = cK.lo - Rc.v
            if not np.all(c.lo > 0):
                raise ValueError("c lower bound")
            beta = bK + Rb
            c.d = (c * beta).v
            c.d2 = None
            iC = qinv(NQ(c.v, c.d, None, c.lo))
            S, V, Y = SK_ + RS, VK + RV, YK + RV + RS
            dC = Rc
            dD = (cK * two + Rc) * Rc
            D = NQ(DK.v + dD.v)
            D.lo = DK.lo - dD.v
            if not np.all(D.lo > 0):
                raise ValueError("D lower bound")
            D.d = (x2 * two).v + (c * c * beta * two).v
            iD = qinv(D)
            RcbK = Rc * bK

            def AB(Rbx):
                cRb = c * Rbx
                dB = (cRb + RcbK) * iC + MK * iC * dC * iCK + dC * Om * iC + cK * Om * iC * dC * iCK
                dA = nm1 * dD + dC * MK + c * (cRb + RcbK) + x2 * dB
                return dA, dB

            dA0, dB0 = AB(Rb0)
            A0, B0 = AK + dA0, BK + dB0
            G1 = iAK * (dA0 * S + dD * iD * (A0 * S + x2 * B0 * V) + x2 * (dB0 * V + BK * RV) + rho2)
            Mh = c * RbH
            W2 = iD * qinv(x) * (c * Mh * S + x2 * Mh * iC * Y)
            xgS = iDK * AK * G1 + x * W2
            return dict(Rb=Rb, c=c, iC=iC, beta=beta, S=S, V=V, Y=Y, dC=dC, dD=dD, D=D, G1=G1, W2=W2, xgS=xgS)

        def gbeta(R, RS, RV):
            iC, S, Y, Rb, dC = R["iC"], R["S"], R["Y"], R["Rb"], R["dC"]
            Dl = x * iC * Y
            H = (S * S + Dl * Dl) * half
            dDl = x * iC * (RV + RS) + iC * dC * Dlt
            g3 = bbK * (RS * RS * half + (x * iC * RV + iC * dC * (x * iCK * RS + Dlt)) * Dlt + dDl * dDl * half)
            return Rb * (bK * two + Rb) + eps * Rb * H + g3 + xq * RS + q * R["xgS"] + rho3

        def arr(s, w):
            return NQ(w * s)

        RS, RbH, Rc = arr(b["S"], wS), arr(b["b"], wS), arr(b["c"], w1)
        RV = NQ(w1 * b["V"], wS * (self.absw * b["S"]))
        R1_ = build(RS, RbH, Rc, RV)
        RS_d = (AK * iDK).v * (RS.v + R1_["G1"].v) + x.v * R1_["W2"].v
        gb1 = gbeta(R1_, RS, RV)
        RbH_d = gb1.v + nm1.v * RbH.v
        Rc_d = Rc.v * R1_["beta"].v + cK.v * R1_["Rb"].v + rho4.v
        RS, RbH, Rc = NQ(wS * b["S"], RS_d), NQ(wS * b["b"], RbH_d), NQ(w1 * b["c"], Rc_d)
        R2 = build(RS, RbH, Rc, RV)
        G1, W2 = R2["G1"], R2["W2"]
        gb = gbeta(R2, RS, RV)
        loc = G1.v * iwS
        integ = (G1.d + x.v * W2.v) * iwS
        gam = {"N0": self.kc["gN0"], "N1": self.kc["gN1"], "F": self.kc["gF"]}
        self.detail = dict(S={r: (self.sup(loc, (r,)), gam[r] * self.sup(integ, PATH_P[r])) for r in XREG})
        bS = max(a + b for a, b in self.detail["S"].values())
        gl = gb.v * nf / n * iwS
        gi = gb.d * nf / n * iwS
        fac = nf / n + PHID
        self.detail["b"] = {r: (self.sup(gl, (r,)), fac * self.sup(gi, PATH_Q[r])) for r in XREG}
        bbn = max(a + b for a, b in self.detail["b"].values())
        slow = 1.0 / (2 * K + 2) + PHID
        bV = self.absw * slow * b["S"]
        bc = slow * self.sup((Rc.v * R2["beta"].v + cK.v * R2["Rb"].v + rho4.v) * iwS, XREG)
        if self.d0 > 0:
            bV += 4 * self.absf * self.d0
            bc += self.d0
        out = dict(V=bV, S=bS, b=bbn, c=bc)
        if extra:
            return out, dict(RS=RS, Rc=Rc, RV=RV, R2=R2)
        return out

    def dphi_remainder(self, h):
        """the remainder part of delta_Phi of (H8)(ii) on the inner arc |x| = n^gamma (b8m_h8.py part R): W_P = C^-1 (R_V +
        R_S - [R_c P^K]), W_Phi = x W_P' by the product rule, n^(2 - 2 gamma) sup |W_Phi|, at the hypothesis h"""
        k = self.k
        _, X = self.improve(h, extra=True)
        PK = k["iCK"] * k["Y"]
        WP = X["R2"]["iC"] * (X["RV"] + X["RS"] + X["Rc"] * PK)
        return float(self.n ** (2 - 2 * GAMMA0)) * self.sup(WP.d, ("A",))

    def bootstrap(self, slacks=(1.1, 1.5), eps=0.01, down=25, iters=120):
        """b8m_scan.py's test: iterate b <- P(b) from 0, then descend h <- (1 + eps) P(h) from slack * b until
        (1 + eps) P(h) <= h; closure means P(h) < h in every component"""
        b = dict(V=0.0, S=0.0, b=0.0, c=0.0)
        try:
            for it in range(iters):
                nb = self.improve(b)
                rel = max(abs(nb[s] - b[s]) / (1e-30 + nb[s]) for s in b)
                b = nb
                if rel < 1e-5 or any(v > 1e40 for v in b.values()):
                    break
            if any(v > 1e40 for v in b.values()):
                return dict(closes=None, fail="diverges", b=b)
        except ValueError as ex:
            return dict(closes=None, fail=str(ex), b=b)
        for sl in slacks:
            h = {s: v * sl for s, v in b.items()}
            try:
                for st in range(down):
                    Pt = self.improve(h)
                    Th = {s: v * (1 + eps) for s, v in Pt.items()}
                    if all(Th[s] <= h[s] for s in b):
                        if all(Pt[s] < h[s] for s in b):
                            return dict(closes=sl, b=b, hyp=h, P_hyp=Pt, ratio={s: Pt[s] / h[s] for s in b})
                        break
                    h = Th
            except ValueError as ex:
                continue
        return dict(closes=None, fail="no descent", b=b)


def make_samp(M, K, L0, outer, grid=1, d0=0.0, rA="0", rW="0"):
    F, om = profile(M, rA, rW)
    po = {}
    D, C = atoms_M(K, M, F, om, polys_out=po)
    return Samp(K, M, L0, outer, po, C, grid=grid, d0=d0)


CSV_FIELDS = ["mode", "M", "K", "outer", "d0", "L0", "rho_max", "closes", "fail", "sstar", "HF", "NF", "KF", "gF", "gN0", "gN1",
              "b_V", "b_S", "b_b", "b_c", "h_V", "h_S", "h_b", "h_c"]


def write_rows(path, rows):
    import csv
    new = not os.path.exists(path)
    with open(path, "a", newline="") as fh:
        w = csv.DictWriter(fh, CSV_FIELDS, extrasaction="ignore")
        if new:
            w.writeheader()
        for r in rows:
            w.writerow(r)


def samp_row(S, res, mode="sampled"):
    return dict(mode=mode, M=S.M, K=S.K, outer=S.outer, d0=S.d0, L0=S.L0, rho_max=float(S.rho_max), closes=res["closes"] or "",
                fail=res.get("fail", ""), **{a: float(v) for a, v in S.kc.items()},
                **{"b_" + a: float(v) for a, v in res["b"].items()},
                **{"h_" + a: float(v) for a, v in res.get("hyp", res["b"]).items()})


def sampled_rows(M, K, outer, Ls, d0=0.0, grid=1, rA="0", rW="0", polys=None, verbose=True, scales=None, wr=1.0):
    if polys is None:
        F, om = profile(M, rA, rW)
        po = {}
        D, C = atoms_M(K, M, F, om, polys_out=po)
    else:
        po, C = polys
    rows = []
    for L0 in Ls:
        try:
            S = Samp(K, M, L0, outer, po, C, grid=grid, d0=d0, scales=scales, wr=wr)
            res = S.bootstrap()
            row = samp_row(S, res)
        except ValueError as ex:
            row = dict(mode="sampled", M=M, K=K, outer=outer, d0=d0, L0=L0, closes="", fail=str(ex))
        if verbose:
            print(f"M={M} {outer} d0={d0:g} L0={L0:g}: closes={row['closes'] or 'no'} {row['fail']}"
                  + (f"  s*={row['sstar']:.4f} gF={row['gF']:.4f} rho_max={row['rho_max']:.5f}" if "sstar" in row else ""),
                  flush=True)
        rows.append(row)
    return rows, (po, C)


def threshold(rows):
    """the smallest L0 of the scanned grid from which every larger scanned L0 closes"""
    rs = sorted(rows, key=lambda r: r["L0"])
    thr = None
    for r in reversed(rs):
        if r["closes"]:
            thr = r["L0"]
        else:
            break
    return thr


def cmd_sampled():
    """b8_gain.py sampled L0,L0,... | lo:hi:step  --M=3 [--K=4] [--outer=full|arc] [--d0=0] [--grid=1] [--csv=file]"""
    M = int(OPTS.get("M", "1"))
    spec = POS[1]
    if ":" in spec:
        lo, hi, st = (float(v) for v in spec.split(":"))
        Ls = list(np.arange(hi, lo - 1e-9, -st))
    else:
        Ls = [float(v) for v in spec.split(",")]
    rows, _ = sampled_rows(M, int(OPTS.get("K", "4")), OPTS.get("outer", "full"), Ls, float(OPTS.get("d0", "0")),
                           int(OPTS.get("grid", "1")), OPTS.get("rA", "0"), OPTS.get("rW", "0"))
    thr = threshold(rows)
    print(f"threshold (smallest scanned L0 from which all larger scanned L0 close): {thr}")
    if "csv" in OPTS:
        write_rows(OPTS["csv"], rows)
    return 0


def cmd_h8():
    """b8_gain.py h8 L0,L0,... --M=3 --lead=lead_M3.json [--d0=1e7] [--K=4] [--csv=f]  (arc mode): the remainder part of delta_Phi
    on the arc |x| = n^0.3 at the closing hypothesis, and T + R against delta_ref (the leading data T from n0_held.py lead)"""
    import json
    M = int(OPTS.get("M", "1"))
    K = int(OPTS.get("K", "4"))
    d0 = float(OPTS.get("d0", "0"))
    lead = json.load(open(OPTS["lead"]))
    T = float(lead["delta_Phi"])
    F, om = profile(M, OPTS.get("rA", "0"), OPTS.get("rW", "0"))
    po = {}
    D, C = atoms_M(K, M, F, om, polys_out=po)
    rows = []
    for L0 in [float(v) for v in POS[1].split(",")]:
        S = Samp(K, M, L0, "arc", po, C, grid=int(OPTS.get("grid", "1")), d0=d0)
        res = S.bootstrap()
        row = dict(M=M, d0=d0, L0=L0, closes=res["closes"] or "", T_Phi=T, R_Phi="", total="", s_ratio="")
        if res["closes"]:
            R = S.dphi_remainder(res["hyp"])
            row.update(R_Phi=R, total=T + R, h_S=res["hyp"]["S"])
        rows.append(row)
        print(row, flush=True)
    if "csv" in OPTS:
        import csv
        new = not os.path.exists(OPTS["csv"])
        with open(OPTS["csv"], "a", newline="") as fh:
            w = csv.DictWriter(fh, ["M", "d0", "L0", "closes", "T_Phi", "R_Phi", "total", "h_S", "s_ratio"], extrasaction="ignore")
            if new:
                w.writeheader()
            w.writerows(rows)
    return 0


def jacobian(S, eps_rel=1e-3):
    """P(0) and the matrix dP/dh at h = 0 by finite differences (P is a polynomial in h whose linear part dominates for small h)"""
    keys = ["V", "S", "b", "c"]
    f = S.improve({k: 0.0 for k in keys})
    Lm = np.zeros((4, 4))
    for j, kj in enumerate(keys):
        t = eps_rel * max(f[kj], 0.1 * f["S"], 1.0)          # relative to the forcing's scale: a smaller step is lost to rounding
        h = {k: 0.0 for k in keys}
        h[kj] = t
        Pj = S.improve(h)
        for i, ki in enumerate(keys):
            Lm[i, j] = (Pj[ki] - f[ki]) / t
    return f, Lm


def cmd_diag():
    """b8_gain.py diag L0,L0,.. --M=3 [--outer=full] : forcing f = P(0), the linear part L of P, its spectral radius, and the
    thresholds with one term scaled (kernel gain gF x 0.5, transport H' x 0.5, forcing x 0.5)"""
    M = int(OPTS.get("M", "1"))
    K = int(OPTS.get("K", "4"))
    outer = OPTS.get("outer", "full")
    F, om = profile(M, OPTS.get("rA", "0"), OPTS.get("rW", "0"))
    po = {}
    D, C = atoms_M(K, M, F, om, polys_out=po)
    rows = []
    for L0 in [float(v) for v in POS[1].split(",")]:
        S = Samp(K, M, L0, outer, po, C, d0=float(OPTS.get("d0", "0")))
        f, Lm = jacobian(S)
        ev = np.linalg.eigvals(Lm)
        r = float(np.max(np.abs(ev)))
        print(f"M={M} {outer} L0={L0:g}: spectral radius of L = {r:.4f}; f = " + ", ".join(f"{k} {v:.3g}" for k, v in f.items()))
        res = S.bootstrap()
        hh = res.get("hyp", res["b"])
        detail = {}
        if all(np.isfinite(v) and v < 1e30 for v in hh.values()):
            try:
                S.improve(hh)
                for comp in ("S", "b"):
                    for reg, (a, b) in S.detail[comp].items():
                        detail[f"P{comp}_{reg}_local"], detail[f"P{comp}_{reg}_gain_integral"] = float(a), float(b)
                    print(f"   P_{comp} at h = {'hyp' if res['closes'] else 'last iterate'}: " + "; ".join(
                        f"{reg}: local {a:.3g} + gain*integral {b:.3g}" for reg, (a, b) in S.detail[comp].items()))
            except ValueError as ex:
                print("   detail refused:", ex)
        print("   L (rows V, S, b, c; columns the same):")
        for i, k in enumerate(["V", "S", "b", "c"]):
            print("   " + k + "  " + "  ".join(f"{Lm[i, j]:10.4g}" for j in range(4)))
        kind, dN = S.polys["Neta"]
        dg = np.zeros(len(S.P.x), np.longdouble)
        og = np.zeros(len(S.P.x), np.longdouble)
        for c in sorted({c for (_, c) in dN}):
            ev = {rc: np.abs(S.P.evalbp(p)) for rc, p in dN.items() if rc[1] == c}
            dg = np.maximum(dg, ev.get((c, c), 0))
            og = np.maximum(og, sum(v for rc, v in ev.items() if rc[0] != c))
        iF = S.P.reg["F"]
        rows.append(dict(M=M, outer=outer, L0=L0, rho_L=r, neta_diag_F=float(dg[iF].max()), neta_offdiag_F=float(og[iF].max()),
                         **{"f_" + k: v for k, v in f.items()}, closes=res["closes"] or "", **detail,
                         **{f"L_{a}{b}": Lm[i, j] for i, a in enumerate("VSbc") for j, b in enumerate("VSbc")}))
    if "csv" in OPTS:
        import csv
        new = not os.path.exists(OPTS["csv"])
        with open(OPTS["csv"], "a", newline="") as fh:
            names = (["M", "outer", "L0", "closes", "rho_L", "neta_diag_F", "neta_offdiag_F"] + ["f_" + k for k in "VSbc"]
                     + [f"P{c}_{r_}_{t}" for c in "Sb" for r_ in ("N0", "N1", "F") for t in ("local", "gain_integral")]
                     + [f"L_{a}{b}" for a in "VSbc" for b in "VSbc"])
            w = csv.DictWriter(fh, names, extrasaction="ignore")
            if new:
                w.writeheader()
            w.writerows(rows)
    return rows


ARC_MIN = float(np.log(XF) / GAMMA0) + 1e-3          # n^gamma > x_F


def closes_at(M, K, outer, L0, polys, d0=0.0, scales=None, wr=1.0, grid=1):
    po, C = polys
    try:
        S = Samp(K, M, L0, outer, po, C, grid=grid, d0=d0, scales=scales, wr=wr)
        return bool(S.bootstrap()["closes"]), S
    except ValueError:
        return False, None


def bisect_threshold(M, K, outer, polys, hi, lo=None, tol=0.25, **kw):
    """the smallest L0 (to tol) at which the sampled bootstrap closes, assuming closure is monotone in L0 (checked on the
    scans); returns (threshold, edge) with edge True when it closes at the lowest L0 the geometry allows"""
    lo = ARC_MIN if (lo is None and outer == "arc") else (lo if lo is not None else 20.0)
    if not closes_at(M, K, outer, hi, polys, **kw)[0]:
        return float("nan"), False
    if closes_at(M, K, outer, lo, polys, **kw)[0]:
        return lo, True
    while hi - lo > tol:
        mid = 0.5 * (hi + lo)
        if closes_at(M, K, outer, mid, polys, **kw)[0]:
            hi = mid
        else:
            lo = mid
    return hi, False


def cmd_ablate():
    """b8_gain.py ablate --M=3 --outer=full --hi=200 [--csv=f]: the closing ln n with one term changed at a time"""
    M = int(OPTS.get("M", "1"))
    K = int(OPTS.get("K", "4"))
    outer = OPTS.get("outer", "full")
    hi = float(OPTS["hi"])
    d0 = float(OPTS.get("d0", "0"))
    F, om = profile(M, OPTS.get("rA", "0"), OPTS.get("rW", "0"))
    po = {}
    D, C = atoms_M(K, M, F, om, polys_out=po)
    variants = [("base", {}, 1.0), ("gF x 0.5", dict(gF=0.5), 1.0), ("gF x 0", dict(gF=0.0), 1.0),
                ("gamma_N0, gamma_N1 x 0.5", dict(gN=0.5), 1.0), ("gamma_N0, gamma_N1 x 0", dict(gN=0.0), 1.0),
                ("transport H' x 0.5", dict(hp=0.5), 1.0), ("transport H' x 0", dict(hp=0.0), 1.0),
                ("forcing x 0.5", dict(forcing=0.5), 1.0)]
    if M > 1:
        variants.append((f"||Omega|| = |omega| (not {M}|omega|)", dict(omega=1.0 / M), 1.0))
    variants.insert(5, ("all kernel gains (F, N0, N1) x 0.5", dict(gF=0.5, gN=0.5), 1.0))
    variants.insert(6, ("all kernel gains (F, N0, N1) x 0", dict(gF=0.0, gN=0.0), 1.0))
    variants += [(f"weights r = {r}", {}, r) for r in (1.1, 1.25, 1.5, 2.0, 3.0, 5.0)]
    if OPTS.get("variants") == "new":
        variants = [v for v in variants if v[0].startswith("all kernel")]
    rows = []
    for name, sc, wr in variants:
        thr, edge = bisect_threshold(M, K, outer, (po, C), hi, d0=d0, scales=sc, wr=wr)
        print(f"M={M} {outer} d0={d0:g} {name}: closes from ln n = {thr:.2f}{' (edge: closes at the lowest L0 allowed)' if edge else ''}",
              flush=True)
        rows.append(dict(M=M, outer=outer, d0=d0, variant=name, threshold=round(thr, 3), edge=edge))
    if "csv" in OPTS:
        import csv
        new = not os.path.exists(OPTS["csv"])
        with open(OPTS["csv"], "a", newline="") as fh:
            w = csv.DictWriter(fh, ["M", "outer", "d0", "variant", "threshold", "edge"])
            if new:
                w.writeheader()
            w.writerows(rows)
    return 0


def weight_constraints(M):
    """submultiplicativity of the weights: w_{a+b} <= w_a w_b whenever a + b is kept by the projection (odd x odd -> even
    |.| <= M + 1, even x odd -> odd |.| <= M, even x even -> even |.| <= M + 1), as (|a+b|, |a|, |b|) triples"""
    O = [m for m in range(-M, M + 1) if m % 2]
    E = [k for k in range(-(M + 1), M + 2) if k % 2 == 0]
    cons = set()
    for A, Bs, top in ((O, O, M + 1), (E, O, M), (E, E, M + 1)):
        for a in A:
            for b in Bs:
                if abs(a + b) <= top:
                    cons.add((abs(a + b), abs(a), abs(b)))
    if MUT == "lp_nocons":                    # the control: only the sums that grow are constrained
        cons = {(c, a, b) for c, a, b in cons if c > max(a, b)}
    return sorted(cons)


def weight_violation(w, cons):
    return max(0.0, max(np.log(w[c]) - np.log(w[a]) - np.log(w[b]) for c, a, b in cons))


def cmd_weights():
    """b8_gain.py weights --M=3 --outer=full --L0=150 [--hi=200]: the best per-harmonic weights, searched on the spectral
    radius of the linear part of P at L0 (Nelder-Mead from w = 1, a penalty for any violation of submultiplicativity),
    then the closing ln n with the best weights by bisection"""
    from scipy.optimize import minimize
    M = int(OPTS.get("M", "3"))
    K = int(OPTS.get("K", "4"))
    outer = OPTS.get("outer", "full")
    L0 = float(OPTS["L0"])
    F, om = profile(M, OPTS.get("rA", "0"), OPTS.get("rW", "0"))
    po = {}
    D, C = atoms_M(K, M, F, om, polys_out=po)
    cons = weight_constraints(M)
    ks = list(range(0, M + 2))
    print(f"weights on |m| = {ks}; {len(cons)} submultiplicativity constraints")

    def rho_L(w):
        wd = dict(zip(ks, w))
        if min(w) <= 0:
            return 10.0
        viol = weight_violation(wd, cons)
        if viol > 1e-9:
            return 5.0 + viol
        try:
            S = Samp(K, M, L0, outer, po, C, wr=wd)
            f, Lm = jacobian(S)
            return float(np.max(np.abs(np.linalg.eigvals(Lm))))
        except ValueError:
            return 9.0
    base = rho_L(np.ones(len(ks)))
    best = (base, np.ones(len(ks)))
    rng = np.random.default_rng(1)
    starts = [np.ones(len(ks))] + [np.exp(rng.uniform(-0.5, 0.5, len(ks))) for _ in range(int(OPTS.get("starts", "6")))]
    for w0 in starts:
        if weight_violation(dict(zip(ks, w0)), cons) > 1e-9:
            continue
        r = minimize(lambda lw: rho_L(np.exp(lw)), np.log(w0), method="Nelder-Mead",
                     options=dict(maxfev=int(OPTS.get("maxfev", "150")), xatol=1e-3, fatol=1e-4))
        if r.fun < best[0]:
            best = (float(r.fun), np.exp(r.x))
    wbest = {k: round(float(v), 6) for k, v in zip(ks, best[1])}
    print(f"spectral radius of L at ln n = {L0:g}: weights 1: {base:.4f}; best weights {wbest}: {best[0]:.4f}")
    rows = [dict(M=M, outer=outer, L0=L0, variant="weights 1", rho_L=round(base, 5), threshold="")]
    hi = float(OPTS.get("hi", L0 + 60))
    wd = dict(zip(ks, best[1]))
    thr1, e1 = bisect_threshold(M, K, outer, (po, C), hi)
    thr2, e2 = bisect_threshold(M, K, outer, (po, C), hi, wr=wd)
    print(f"closing ln n: weights 1: {thr1:.2f}; best weights: {thr2:.2f}")
    rows[0]["threshold"] = round(thr1, 3)
    rows.append(dict(M=M, outer=outer, L0=L0, variant="best weights " + str({k: round(float(v), 4) for k, v in wd.items()}),
                     rho_L=round(best[0], 5), threshold=round(thr2, 3)))
    if "csv" in OPTS:
        import csv
        new = not os.path.exists(OPTS["csv"])
        with open(OPTS["csv"], "a", newline="") as fh:
            w = csv.DictWriter(fh, ["M", "outer", "L0", "variant", "rho_L", "threshold"])
            if new:
                w.writeheader()
            w.writerows(rows)
    return 0


# ------------------------------------------------------------------ checks
CERT_LOG = os.path.join(HERE, "b8m_scan_K4_box.log")          # the certified M = 1 records (K = 4, ln n0 = 73.89, ...)
CERT_H8 = {45.0: 103.56, 50.0: 38.10}                         # B3_scope.md 12.3: remainder part of delta_Phi, arc mode, d0 = 1e7
CERT_H8_TOTAL = {45.0: 180.125, 50.0: 114.664}
RESULTS = []


def report(name, value, bar, ok):
    RESULTS.append(dict(check=name, value=value, bar=bar, ok=bool(ok)))
    print(f"  {'PASS' if ok else 'FAIL'}  {name}: {value}  (bar: {bar})", flush=True)
    return ok


def eval_bp_num(bp, x, eps):
    return sum(eps ** j * sum(complex(float(c.real.mid()), float(c.imag.mid())) * x ** m
                              for m, c in enumerate(q.coeffs())) for j, q in bp.items())


def check_det():
    """det and adj of a random matrix of bivariate polynomials, at the dimensions of M = 1, 3, 5 (2, 4, 6), against numpy"""
    rng = np.random.default_rng(7)
    ok, worst = True, 0.0
    x, eps = 0.7 + 0.4j, 0.3
    for n in (2, 4, 6):
        O = list(range(n))
        Mx = {}
        for r in O:
            for c in O:
                Mx[(r, c)] = {j: acb_poly([int(v) for v in rng.integers(-3, 4, 3)]) for j in range(2)}
        det, adj = det_adj(Mx, O)
        A = np.array([[eval_bp_num(Mx[(r, c)], x, eps) for c in O] for r in O])
        d_num = np.linalg.det(A)
        d_poly = eval_bp_num(det, x, eps)
        Ad = np.array([[eval_bp_num(adj[(r, c)], x, eps) for c in O] for r in O])
        e1 = abs(d_poly - d_num) / abs(d_num)
        e2 = np.abs(A @ Ad - d_num * np.eye(n)).max() / abs(d_num)
        worst = max(worst, e1, e2)
    ok = worst < 1e-9
    return report("det and adjugate for 2 x 2, 4 x 4, 6 x 6 (M = 1, 3, 5) against numpy", f"{worst:.2e}", "1e-9", ok)


def check_atoms_m1():
    F, om = profile(1)
    D, C = atoms_M(4, 1, F, om)
    D1, C1 = AT.atoms(4, "0", "0")
    ok, msg = desc_equal(D, D1)
    return report("atoms_M(M = 1) equal to b8m_atoms.atoms (every descriptor coefficient)", msg, "1e-12", ok)


def cert_record(L0):
    import json
    for line in open(CERT_LOG):
        r = json.loads(line)
        if abs(r["L0"] - L0) < 1e-9 and r.get("closes"):
            return r
    raise ValueError(f"no certified record at {L0}")


def check_ratio_m1(csv_path=None):
    """sampled constants against the certified ones of b8m_scan_K4_box.log at ln n0 = 73.89 and 62: sampled <= certified (s_*
    and the lower bounds the other way), each ratio within [0.2, 1]"""
    ok = True
    rows = []
    for L0 in (73.89, 62.0):
        cert = cert_record(L0)
        F, om = profile(1, "2e-6", "2e-6")
        po = {}
        D, C = atoms_M(4, 1, F, om, polys_out=po)
        S = Samp(4, 1, L0, "full", po, C)
        res = S.bootstrap()
        if not res["closes"]:
            return report(f"sampled bootstrap closes at ln n0 = {L0}", "does not close", "closes", False)
        for name in ("gF", "HF", "KF", "gN0", "gN1", "NF", "sstar"):
            a, b = float(S.kc[name]), cert["kernel"][name]
            ratio = a / b
            good = (ratio >= 1 - 1e-6 and ratio <= 5) if name in ("sstar", "NF") else (0.2 <= ratio <= 1 + 1e-6 if name != "gN1" else ratio <= 1 + 1e-6)
            ok &= good
            rows.append(dict(L0=L0, constant=name, sampled=a, certified=b, ratio=ratio, ok=good))
        for name in ("V", "S", "b", "c"):
            a, b = float(res["b"][name]), cert["b_fixed"][name]
            good = 0.2 <= a / b <= 1 + 1e-6
            ok &= good
            rows.append(dict(L0=L0, constant="b_" + name, sampled=a, certified=b, ratio=a / b, ok=good))
    if csv_path:
        import csv
        with open(csv_path, "w", newline="") as fh:
            w = csv.DictWriter(fh, ["L0", "constant", "sampled", "certified", "ratio", "ok"])
            w.writeheader()
            w.writerows(rows)
    worst = max(r["ratio"] for r in rows if r["constant"] not in ("sstar", "NF"))
    return report("sampled constants at M = 1 against b8m_scan_K4_box.log (gF, HF, KF, gN0, gN1, b_V..b_c at 73.89 and 62)",
                  f"largest ratio {worst:.4f}, smallest {min(r['ratio'] for r in rows if r['constant'] not in ('sstar', 'NF', 'gN1')):.3f}",
                  "all in [0.2, 1], s_* and N_F at least the certified", ok)


def planted_true_gain(n, eta0, K=4, nang=9, npts=120000):
    """sup over targets x in F of  int_{P_x} |E(x,s)| w(s)/w(x) |ds|/|s|  for the scalar kernel R' = (n - 1 + eta0) Phi'(x) R,
    Phi = (1/2) ln(1 - x^-2), E(x, s) = exp((n - 1 + eta0)(Phi(x) - Phi(s))): constant coefficients, known propagator
    (Gamma = 0 and eta = eta0). Quadrature on the path (ray to r e^{i alpha}, then the arc), eta0 over its phases."""
    L0 = float(np.log(n))
    Rout = (KAPPA1 * n / (np.cos(KAPPA) * L0)) ** 0.5
    Phi = lambda z: 0.5 * np.log(1 - z ** -2.0 + 0j)
    best = 0.0
    sign = -1.0 if MUT == "kernel_sign" else 1.0
    for r in (XF, 0.5 * (XF + Rout), Rout):
        for phi in np.linspace(0.0, ALPHA, nang):
            x = r * np.exp(1j * phi)
            # ray: t from 0 to r at angle alpha, nodes dense near t = r; arc: angle from alpha down to phi
            t = r * (1 - np.geomspace(1e-9, 1.0, npts))[::-1]
            t = t[t > 1e-6]
            sr = t * np.exp(1j * ALPHA)
            ua = np.linspace(ALPHA, phi, npts)
            sa = r * np.exp(1j * ua)
            for th in (0.0, np.pi / 2, np.pi, 3 * np.pi / 2):
                e0 = eta0 * np.exp(1j * th)
                tot = 0.0
                for s_path, w_ds in ((sr, np.gradient(np.abs(sr))), (sa, np.abs(np.gradient(sa)))):
                    ex = sign * ((n - 1 + e0) * (Phi(x) - Phi(s_path))).real
                    with np.errstate(over="ignore", under="ignore"):
                        wr = (np.abs(s_path) / (1 + np.abs(s_path))) / (r / (1 + r)) * ((1 + np.abs(s_path)) / (1 + r)) ** (2 * (K + 1))
                        f = np.exp(ex) * wr / np.abs(s_path) * np.abs(w_ds)
                    tot += float(np.nansum(f))
                best = max(best, tot)
    return best


def check_planted_kernel():
    """a constant-coefficient scalar kernel with a known propagator: the formula of gamma_F_formula (the same function that
    Samp.kernel uses) must be at least the true gain, and within a factor 30 of it (not vacuous)"""
    n = 1e5
    ok = True
    out = []
    for eta0 in (0.0, 2000.0):
        L0 = float(np.log(n))
        Rout = (KAPPA1 * n / (np.cos(KAPPA) * L0)) ** 0.5
        rho_max = (1 + Rout) ** 2 / n
        hp = abs(eta0) / (n - 1)
        HF = abs(eta0) / (XF ** 2 - 1)
        try:
            sstar, NF, KF, gF = gamma_F_formula(n, rho_max, hp, HF, -SK if MUT == "kernel_sign" else SK)
        except ValueError:
            return report("planted kernel: formula defined", "s_* not positive", "positive", False)
        G = planted_true_gain(n, eta0)
        good = (gF >= G) and gF <= 30 * G
        ok &= good
        out.append(f"eta0 = {eta0:g}: true {G:.4f}, formula {float(gF):.4f} (K_F {KF:.3f})")
    return report("planted constant-coefficient kernel: true gain <= formula <= 30 x true gain", "; ".join(out), "both rows", ok)


def check_grid():
    """the sampled constants at M = 1 and M = 3 do not change when the grid is doubled"""
    ok, worst = True, 0.0
    for M, L0, outer in ((1, 62.0, "full"), (3, 200.0, "full"), (3, 18.0, "arc")):
        F, om = profile(M, "2e-6" if M == 1 else "0", "2e-6" if M == 1 else "0")
        po = {}
        D, C = atoms_M(4, M, F, om, polys_out=po)
        S1 = Samp(4, M, L0, outer, po, C, grid=1)
        S2 = Samp(4, M, L0, outer, po, C, grid=2)
        r1, r2 = S1.bootstrap(), S2.bootstrap()
        for name in ("gF", "HF", "KF", "sstar"):
            a, b = float(S1.kc[name]), float(S2.kc[name])
            worst = max(worst, abs(a - b) / abs(b))
        for name in ("V", "S", "b", "c"):
            a, b = float(r1["b"][name]), float(r2["b"][name])
            worst = max(worst, abs(a - b) / abs(b))
        ok &= bool(r1["closes"]) == bool(r2["closes"])
    ok &= worst < 5e-3
    return report("grid doubled: kernel constants and b_fixed at M = 1 (62), M = 3 (200, 18 arc)", f"worst relative change {worst:.2e}", "5e-3", ok)


def check_h8_m1():
    """(H8)(ii) at M = 1, arc mode, d0 = 1e7: the sampled remainder part of delta_Phi is at most the certified 103.56 (ln n = 45)
    and 38.10 (50) and at least 0.2 of them; T + R <= delta_ref at 45, 50; with delta_ref below T (control dref_low) there
    is no ln n at which it holds"""
    import json
    T = 76.568                                # series part of delta_Phi at M = 1 (b8m_h8_K4_L73.89.log, B3_scope.md 12.2)
    dref = 0.9 * T if MUT == "dref_low" else 200.0
    F, om = profile(1, "2e-6", "2e-6")
    po = {}
    D, C = atoms_M(4, 1, F, om, polys_out=po)
    ok, msg = True, []
    for L0, cert in CERT_H8.items():
        S = Samp(4, 1, L0, "arc", po, C, d0=1e7)
        res = S.bootstrap()
        if not res["closes"]:
            return report("(H8) at M = 1: bootstrap closes at ln n = %g" % L0, "no", "closes", False)
        R = S.dphi_remainder(res["hyp"])
        good = 0.2 * cert <= R <= cert * (1 + 1e-9) and T + R <= dref
        ok &= good
        msg.append(f"ln n = {L0:g}: R = {R:.2f} (certified {cert}), T + R = {T + R:.2f}")
    return report(f"(H8)(ii) at M = 1, arc, d0 = 1e7, delta_ref = {dref:.1f}", "; ".join(msg), "R in [0.2, 1] x certified; T + R <= delta_ref", ok)


def check_eta_numeric():
    """eta = A^K - (n-1)(I - Gamma) from A's definition (A = (n-1) C^2 + C B - x^2 Omega - x^2 B', B' = I - B C^-1 + C Omega C^-1,
    B = M_[c beta]) with numpy matrices at a point, against det * eta~ = Neta / det of atoms_M (polynomial division, Laplace
    determinant and adjugate): M = 1, 3, 5. Shares only the series c, beta with atoms_M."""
    x, n = 0.6 + 0.45j, 40.0
    eps = 1 / n
    worst = 0.0
    for M in (1, 3, 5):
        F, om = profile(M)
        po = {}
        atoms_M(4, M, F, om, polys_out=po)
        O, E = MF.harm(M)
        ev = lambda name: {k: eval_bp_num(bp, x, eps) for k, bp in po[name][1].items()}
        c = ev("c-1")
        c[0] = c.get(0, 0) + 1
        cb = ev("cb")
        Mop = lambda g: np.array([[g.get(mu - nu, 0) for nu in O] for mu in O], complex)
        C, Bm = Mop(c), Mop(cb)
        Om = np.diag([1j * mu * complex(om.real.mid(), om.imag.mid()) for mu in O])
        I = np.eye(len(O))
        Ci = np.linalg.inv(C)
        Bp = I - Bm @ Ci + C @ Om @ Ci
        A = (n - 1) * C @ C + C @ Bm - x ** 2 * Om - x ** 2 * Bp
        Gam = (C @ C - I) / (x ** 2 - 1)
        eta = A - (n - 1) * (I - Gam)
        Neta = np.array([[eval_bp_num(po["Neta"][1].get((mu, nu), {}), x, eps) if po["Neta"][1].get((mu, nu), {}) else 0
                          for nu in O] for mu in O], complex)
        det = 1 + eval_bp_num(po["det-1"][1], x, eps)
        eta_poly = x ** 2 * Neta / det
        worst = max(worst, np.abs(eta - eta_poly).max() / np.abs(eta).max())
    return report("eta from A's definition (numpy inverse) against Neta / det of atoms_M, M = 1, 3, 5", f"{worst:.2e}", "1e-8", worst < 1e-8)


def check_zeros_M():
    """Lemma F's structural zeros at the centre for M = 3 and 5: every removed entry is rounding noise"""
    worst = 0.0
    for M in (3, 5):
        ok, rc = centre_zeros_M(4, M)
        worst = max(worst, max(rc.values()))
    return report("structural zeros of Lemma F at M = 3, 5 (largest removed entry)", f"{worst:.2e}", f"{AT.ZERO_BOUND}", worst < float(AT.ZERO_BOUND))


def check_bound_m1():
    """bound mode at M = 1 (b8m_bounds.py on atoms_M, box 2e-6) reproduces the kernel constants of b8m_scan_K4_box.log at ln n0 = 73.89"""
    import b8m_bounds as MB
    F, om = profile(1, "2e-6", "2e-6")
    D, C = atoms_M(4, 1, F, om)
    g = MB.Geo(4, "73.89", atoms=(D, C))
    kc = MB.kernel_consts(g, MB.known(g))
    cert = cert_record(73.89)
    worst = max(abs(float(kc[a]) - cert["kernel"][a]) / abs(cert["kernel"][a]) for a in ("sstar", "HF", "NF", "KF", "gF", "gN0"))
    return report("bound mode at M = 1 reproduces the kernel constants of b8m_scan_K4_box.log (73.89)", f"{worst:.1e}", "1e-9", worst < 1e-9)


def check_weights_lp():
    """the submultiplicative weights of every M are at least 1 in each harmonic: the minimum of log w_k over the polytope
    w_{a+b} <= w_a w_b (the products the projection keeps) is 0, by a linear program"""
    from scipy.optimize import linprog
    worst, ncons = 0.0, {}
    for M in (1, 3, 5):
        cons = weight_constraints(M)
        ks = list(range(0, M + 2))
        A = []
        for c, a, b in cons:
            row = np.zeros(len(ks))
            row[c] += 1
            row[a] -= 1
            row[b] -= 1
            A.append(row)
        ncons[M] = len(cons)
        for k in ks:
            cvec = np.zeros(len(ks))
            cvec[k] = 1
            r = linprog(cvec, A_ub=np.array(A), b_ub=np.zeros(len(A)), bounds=[(-50, 50)] * len(ks))
            worst = max(worst, abs(r.fun))
    return report("weights: min log w_k over submultiplicative weights, M = 1, 3, 5 (constraints %s)" % ncons, f"{worst:.1e}", "1e-7", worst < 1e-7)


def cmd_check():
    M = int(OPTS.get("M", "1"))
    print(f"b8_gain.py check (mutation: {MUT or 'none'})")
    ok = True
    for fn in (check_centres_report, check_det, check_atoms_m1, check_eta_numeric, check_zeros_M, lambda: check_ratio_m1(OPTS.get("ratio_csv")),
               check_bound_m1, check_weights_lp, check_planted_kernel, check_grid, check_h8_m1):
        try:
            ok &= fn()
        except ValueError as ex:                      # a refusal of the code under test is a failed check
            ok &= report(getattr(fn, "__name__", "check"), f"refused: {ex}", "no refusal", False)
    print("ALL CHECKS PASS" if ok else "CHECK FAILED")
    if "csv" in OPTS:
        import csv
        with open(OPTS["csv"], "w", newline="") as fh:
            w = csv.DictWriter(fh, ["check", "value", "bar", "ok"])
            w.writeheader()
            w.writerows(RESULTS)
    return 0 if ok else 1


def check_centres_report():
    return report("CENTRES equal b5_numeric.CENTRES (source text)", "", "all strings found", check_centres())


def cmd_h8thr():
    """b8_gain.py h8thr --M=3 --lead=lead_M3.json --d0=a,b --drefs=200,400,1000 [--csv=f]: the smallest ln n (arc mode) at which the
    bootstrap closes and T_Phi + R_Phi <= delta_ref, by bisection (the remainder falls with ln n, checked on a scan)"""
    import json
    M = int(OPTS.get("M", "1"))
    K = int(OPTS.get("K", "4"))
    T = float(json.load(open(OPTS["lead"]))["delta_Phi"])
    rscale = float(OPTS.get("rscale", "1"))       # certified/sampled ratio of the remainder at M = 1 (2.255), to read the sampled R as a bound
    F, om = profile(M, OPTS.get("rA", "0"), OPTS.get("rW", "0"))
    po = {}
    D, C = atoms_M(K, M, F, om, polys_out=po)
    rows = []
    for d0 in [float(v) for v in OPTS.get("d0", "0").split(",")]:
        cache = {}

        def total(L0):
            if L0 not in cache:
                try:
                    S = Samp(K, M, L0, "arc", po, C, d0=d0)
                    res = S.bootstrap()
                    cache[L0] = (T + rscale * S.dphi_remainder(res["hyp"])) if res["closes"] else float("inf")
                except ValueError:
                    cache[L0] = float("inf")
            return cache[L0]
        hi = float(OPTS.get("hi", "150"))
        for dref in [float(v) for v in OPTS.get("drefs", "200").split(",")]:
            lo, h = ARC_MIN, hi
            if not total(h) <= dref:
                thr = float("nan")
            elif total(lo) <= dref:
                thr = lo
            else:
                while h - lo > 0.1:
                    mid = 0.5 * (h + lo)
                    if total(mid) <= dref:
                        h = mid
                    else:
                        lo = mid
                thr = h
            row = dict(M=M, d0=d0, delta_ref=dref, T_Phi=T, rscale=rscale, L_H8=round(thr, 3), total_at_L=round(total(round(thr, 3)) if thr == thr else float("nan"), 3))
            print(row, flush=True)
            rows.append(row)
    if "csv" in OPTS:
        import csv
        new = not os.path.exists(OPTS["csv"])
        with open(OPTS["csv"], "a", newline="") as fh:
            w = csv.DictWriter(fh, ["M", "d0", "delta_ref", "T_Phi", "rscale", "L_H8", "total_at_L"])
            if new:
                w.writeheader()
            w.writerows(rows)
    return 0


def cmd_bound2csv():
    """b8_gain.py bound2csv --logs=M:file,M:file --csv=out: the JSON records of `bound` runs as rows of the scan CSV (mode = bound)"""
    import json
    rows = []
    for item in OPTS["logs"].split(","):
        M, path = item.split(":", 1)
        for line in open(path):
            r = json.loads(line)
            row = dict(mode="bound", M=int(M), K=r["K"], outer=r["outer"], d0=r.get("d0", "0"), L0=r["L0"], rho_max=r["rho_max"],
                       closes=r.get("closes") or "", fail=r.get("fail", ""), **r.get("kernel", {}))
            row.update({"b_" + a: v for a, v in r.get("b_fixed", {}).items()})
            row.update({"h_" + a: v for a, v in r.get("hyp", {}).items()})
            rows.append(row)
    write_rows(OPTS["csv"], rows)
    print(f"{len(rows)} rows written to {OPTS['csv']}")
    return 0


def cmd_sstar():
    """b8_gain.py sstar [--csv=f]: the ln n and rho_max at which the ray decay margin s_* of Lemma K.1 reaches 0 (sampled), per M and mode:
    below it no gain bounds anything, whatever the loop gain"""
    K = int(OPTS.get("K", "4"))
    rows = []
    for M in (1, 3, 5):
        F, om = profile(M, "2e-6" if M == 1 else "0", "2e-6" if M == 1 else "0")
        po = {}
        D, C = atoms_M(K, M, F, om, polys_out=po)
        for outer, lo, hi in (("full", 20.0, 400.0), ("arc", ARC_MIN, 60.0)):
            def ok(L0):
                try:
                    Samp(K, M, L0, outer, po, C)
                    return True
                except ValueError:
                    return False
            a, b = lo, hi
            if ok(a):
                rows.append(dict(M=M, outer=outer, L0_sstar0="<= %g" % a, rho_max=""))
                continue
            while b - a > 0.02:
                m = 0.5 * (a + b)
                a, b = (a, m) if ok(m) else (m, b)
            S = Samp(K, M, b, outer, po, C)
            rows.append(dict(M=M, outer=outer, L0_sstar0=round(b, 3), rho_max=round(float(S.rho_max), 5)))
            print(rows[-1], flush=True)
    if "csv" in OPTS:
        import csv
        with open(OPTS["csv"], "w", newline="") as fh:
            w = csv.DictWriter(fh, ["M", "outer", "L0_sstar0", "rho_max"])
            w.writeheader()
            w.writerows(rows)
    return 0


def cmd_bound():
    """b8m_scan.py (the certified-form bootstrap: ball arithmetic, the bound algebra of b8_alg) on the atoms of M.
    b8_gain.py bound L0,L0,... --M=3 [--K=4] [--outer=full|arc] [--d0=0] [--rA --rW (M = 1 only)] [--log=f]
    At M = 1 with --rA=2e-6 --rW=2e-6 this is b8m_scan.py itself."""
    import runpy
    M = int(OPTS.get("M", "1"))
    K = int(OPTS.get("K", "4"))
    AT.atoms = lambda K_, rA="0", rW="0", **kw: atoms_M(K_, M, *profile(M, rA, rW))
    AT.centre_zeros = lambda K_: centre_zeros_M(K_, M)
    sys.argv = ["b8m_scan.py", str(K), POS[1]] + [a for a in sys.argv[1:] if a.startswith("--") and
                                                  a.split("=")[0] not in ("--M", "--K", "--mutate")]
    runpy.run_path(os.path.join(HERE, "b8m_scan.py"), run_name="__main__")
    return 0


if __name__ == "__main__":
    cmd = POS[0] if POS else ""
    if cmd == "atoms":
        sys.exit(cmd_atoms())
    if cmd == "bound":
        sys.exit(cmd_bound())
    if cmd == "sampled":
        sys.exit(cmd_sampled())
    if cmd == "check":
        sys.exit(cmd_check())
    if cmd == "sstar":
        sys.exit(cmd_sstar())
    if cmd == "bound2csv":
        sys.exit(cmd_bound2csv())
    if cmd == "h8thr":
        sys.exit(cmd_h8thr())
    if cmd == "weights":
        sys.exit(cmd_weights())
    if cmd == "ablate":
        sys.exit(cmd_ablate())
    if cmd == "diag":
        cmd_diag()
        sys.exit(0)
    if cmd == "h8":
        sys.exit(cmd_h8())
    print(__doc__)
    sys.exit(2)
