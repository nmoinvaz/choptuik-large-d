#!/usr/bin/env python3
"""uniform_d_questions.py: the two open questions of #1128 (notes/D_UNIFORM_QUESTIONS.md).

    uniform_d_questions.py q3 [--mutate=rt_n2|s_sign|s_degree]    sympy, exact; about 1 minute, under ulimit -v 4500000
    uniform_d_questions.py q4 [--mutate=jll_flat|rescale_flat]    stored tables only; seconds

q3 compares four systems on the points of the note's table, each read from the code that holds it:
  S    form S (hp/src/form_s.rs, module comment): E1, E3, E4, E5 below, checked against solver/lit_gaps_dss/mc_check.py's
       own x-equations (cx, px, mx) and its slaving (flux - H_rhs), which are executed, not copied;
  RT   the Reiterer-Trubowitz / Ecker-Ecker-Grumiller equations: `Omegas` of solver/rt/rt_eqs_check.py, extracted with
       ast and executed (the file itself runs a minute of checks on import);
  AL   the system of the present certificate (proof/A_all.md 1): `new` of solver/inner_conv/form_check.py, executed up
       to its check loop.
For each it computes, with exact sympy: the total degree of every residual in the unknowns and their jets (clearing a
denominator in an unknown first), the degree in n (or the powers of e = 1/n), and the terms that vanish at D = 3.
The expected values are asserted. --mutate=rt_n2 weakens both (D - 2)(D - 3) of Omega_3 to (D - 3) in the executed
source, s_sign flips the sign of G p in E3, s_degree replaces G = (n-1) c (1/B - 1) by (n-1) c (1 - B): each must
exit 1.

q4 reads the stored tables of #1128 (solver/factored_s/join2_weak.csv, join2_proj.csv, solver/inner_conv/data/*.csv and
nk_box1.json) and prints the powers of n of the pieces of the join's reduction: the slaved block's smallest singular value,
the weak block's singular values after the powers of section 17, the gap, and the constants of the certificate that does
not split fast from slow. --mutate=jll_flat puts a constant for the slaved block's values, rescale_flat puts the
predicted powers into the weak block's values: each makes a claim of the note fail (exit 1).
Needs only float64; no 80-bit longdouble."""
import ast
import csv
import json
import re
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
mode = next((a for a in sys.argv[1:] if not a.startswith("--")), None)
MUT = next((a[9:] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
assert mode in ("q3", "q4") and MUT in (None, "rt_n2", "s_sign", "s_degree", "jll_flat", "rescale_flat"), sys.argv
FAIL = []


def report(label, ok, extra=""):
    print(f"  {'ok  ' if ok else 'FAIL'} {label}{(' : ' + extra) if extra else ''}")
    if not ok:
        FAIL.append(label)


def finish():
    print(f"\n{'ALL CHECKS PASS' if not FAIL else f'{len(FAIL)} CHECK(S) FAILED'}" + (f" (mutation {MUT})" if MUT else ""))
    sys.exit(1 if FAIL else 0)


# ===================================================================================================== q3
def q3():
    import sympy as sp

    n, x, om = sp.symbols("n x omega", positive=True)
    p, m, c, B = sp.symbols("p m c B")
    px, mx, cx, pth, mth, Bth = sp.symbols("p_x m_x c_x p_th m_th B_th")
    jets = [p, m, c, B, px, mx, cx, pth, mth, Bth]

    def deg(e, vars_):
        num, den = sp.fraction(sp.together(e))
        return sp.Poly(sp.expand(num), *vars_).total_degree(), den

    # ---------------------------------------------------------------- S: form S, as in hp/src/form_s.rs's comment
    src = (ROOT / "hp/src/form_s.rs").read_text()
    for needle in ("x c_x         = (n-1) c (a^2 - 1)", "x (x - c) p_x = -omega x p_th + G p - c p + (n/2) c (p + m)",
                   "x (x + c) m_x = -omega x m_th - G m + c m - (n/2) c (p + m)",
                   "omega dB/dtheta = [(n - 1) + q] B - (n - 1),      q = ((x - c) p^2 + (x + c) m^2) / x",
                   "Unknowns z (L = 3M(K+1) + 1): p1, c0 | node i: p, m, c | m_h | Delta"):
        report(f"form_s.rs states: {needle[:48]}...", needle in src)
    q = ((x - c) * p ** 2 + (x + c) * m ** 2) / x
    G = (n - 1) * c * (1 / B - 1)
    if MUT == "s_degree":
        G = (n - 1) * c * (1 - B)
    gp = -G if MUT == "s_sign" else G          # the sign of G p in E3 (the mutation flips it)
    E1 = x * cx - G
    E3 = x * (x - c) * px + om * x * pth - gp * p + c * p - (n / 2) * c * (p + m)
    E4 = x * (x + c) * mx + om * x * mth + G * m - c * m + (n / 2) * c * (p + m)
    E5 = om * Bth - ((n - 1) + q) * B + (n - 1)

    # the same equations from mc_check.py's own code (executed up to its helper definitions)
    mc = (ROOT / "solver/lit_gaps_dss/mc_check.py").read_text().split("def ddx")[0]
    mc = mc.replace("sys.argv", "[]")
    ns = {}
    exec(mc, ns)
    a_, pt_, mt_ = ns["a"], ns["pt"], ns["mt"]
    sub = {ns["n"]: n, ns["x"]: x, ns["p"]: p, ns["m"]: m, ns["c"]: c, ns["a"]: 1 / sp.sqrt(B), pt_: om * pth, mt_: om * mth}
    cx_c, px_c, mx_c = (sp.sympify(ns[k]).xreplace(sub) for k in ("cx", "px", "mx"))
    report("E1 = x c_x - G, with mc_check's c_x", sp.simplify(E1.subs(cx, cx_c)) == 0)
    report("E3 = 0 at mc_check's p_x", sp.simplify(E3.subs(px, px_c)) == 0)
    report("E4 = 0 at mc_check's m_x", sp.simplify(E4.subs(mx, mx_c)) == 0)
    lna_t = (ns["flux"] - ns["RH"]).xreplace(sub)                       # a_tau / a, the slaving of form S
    Bt_code = -2 * B * lna_t                                            # B = 1/a^2, d_tau = omega d_theta
    report("E5: omega B_th = B_tau of mc_check's slaving (momentum constraint, a_x from the Hamiltonian one)",
           sp.simplify(E5.subs(Bth, Bt_code / om)) == 0)

    # degrees in the unknowns and jets: with B as the unknown, denominators cleared
    dS = {k: deg(e, jets) for k, e in (("E1", E1), ("E3", E3), ("E4", E4), ("E5", E5))}
    for k, (d, den) in dS.items():
        print(f"    S {k}: degree {d}, denominator {den}")
    report("S, B the unknown: degrees (E1, E3, E4, E5) = (2, 3, 3, 4), the pole is B (the apparent horizon)",
           [dS[k][0] for k in ("E1", "E3", "E4", "E5")] == [2, 3, 3, 4] and all(sp.simplify(dS[k][1] / B) != 0 for k in ("E1", "E3", "E4")))
    # quadratic with four auxiliary unknowns per node: Gf, s = p^2 + m^2, d = p^2 - m^2, qa
    Gf, s_, d_, qa = sp.symbols("Gf s d qa")
    aux_defs = [B * Gf - (n - 1) * c * (1 - B), s_ - (p ** 2 + m ** 2), d_ - (p ** 2 - m ** 2), x * qa - (x * s_ - c * d_)]
    E1q = x * cx - Gf
    E3q = x * (x - c) * px + om * x * pth - (Gf if MUT != "s_sign" else -Gf) * p + c * p - (n / 2) * c * (p + m)
    E4q = x * (x + c) * mx + om * x * mth + Gf * m - c * m + (n / 2) * c * (p + m)
    E5q = x * om * Bth - ((n - 1) * x + x * qa) * B + (n - 1) * x
    allv = jets + [Gf, s_, d_, qa]
    dq = [sp.Poly(sp.expand(e), *allv).total_degree() for e in (E1q, E3q, E4q, E5q, *aux_defs)]
    print("    S with Gf, s, d, qa as unknowns: degrees", dq)
    report("S, four auxiliary unknowns per node: every residual quadratic", max(dq) == 2)
    back = sp.simplify(E5q.subs(qa, (x * s_ - c * d_) / x).subs({s_: p ** 2 + m ** 2, d_: p ** 2 - m ** 2}) - x * E5)
    report("the auxiliary form of E5 is x E5", back == 0)
    # powers of n
    nS = {k: sp.Poly(sp.expand(sp.fraction(sp.together(e))[0]), n).degree() for k, e in (("E1", E1), ("E3", E3), ("E4", E4), ("E5", E5))}
    print("    S: degree in n of E1, E3, E4, E5:", list(nS.values()))
    report("S: n enters to the first power only", max(nS.values()) == 1 and min(nS.values()) == 1)
    zero3 = [sp.simplify(e.subs(n, 1)) for e in (E1, E3, E5)]
    print("    S at n = 1 (D = 3): E1 =", zero3[0], "; E3 =", zero3[1], "; E5 =", zero3[2])
    report("S at D = 3: G drops (c constant), E5 loses its source term", zero3[0] == x * cx and sp.simplify(zero3[2] - (om * Bth - q * B)) == 0)
    # the slaving's operator at fixed (p, m, c): L = omega d_th - (n - 1) - q, as the mean of L's symbol
    print("    S slaving: constant-q symbol of L at harmonic k is i k omega - (n - 1) - q: a zero at n - 1 = -q (needs q_min > -(n - 1))")

    # ---------------------------------------------------------------- RT: Omegas of rt_eqs_check.py, extracted
    rt = (ROOT / "solver/rt/rt_eqs_check.py").read_text()
    tree = ast.parse(rt)
    fn = next(nd for nd in tree.body if isinstance(nd, ast.FunctionDef) and nd.name == "Omegas")
    fsrc = ast.get_source_segment(rt, fn)
    if MUT == "rt_n2":
        assert "(Dn - 3) * (Dn - 2) * w1" in fsrc
        assert "X / 4 * (Dn - 2) * ((Dn - 3) *" in fsrc
        fsrc = fsrc.replace("(Dn - 3) * (Dn - 2) * w1", "(Dn - 3) * w1").replace("X / 4 * (Dn - 2) * ((Dn - 3) *", "X / 4 * ((Dn - 3) *")
    t, X, mu = sp.symbols("t xi mu")
    nsr = {"sp": sp, "X": X, "mu": mu, "k3": sp.Rational(1, 2)}
    exec(fsrc, nsr)
    names = ["w1", "w2m", "w2p", "w3m", "w3p", "w4m", "w4p"]
    F = {k: sp.Function(k)(t, X) for k in names}
    w2, w3, w4 = {1: F["w2p"], -1: F["w2m"]}, {1: F["w3p"], -1: F["w3m"]}, {1: F["w4p"], -1: F["w4m"]}
    Dop = lambda s, f: s * sp.diff(f, t) + mu * (1 + s * X) * sp.diff(f, X)
    Dn = n + 2
    rows = {}
    syms = {}
    for s in (1, -1):
        for i, Om in enumerate(nsr["Omegas"](s, F["w1"], w2, w3, w4, Dop, Dn), 1):
            rows[(s, i)] = Om
    atoms = set()
    for Om in rows.values():
        atoms |= {a for a in sp.preorder_traversal(Om) if isinstance(a, sp.Derivative) or (isinstance(a, sp.core.function.AppliedUndef))}
    for k, a in enumerate(sorted(atoms, key=str)):
        syms[a] = sp.Symbol(f"j{k}")
    # derivatives first (they contain the functions)
    def jetted(e):
        for a in sorted(atoms, key=lambda a: -len(str(a))):
            e = e.subs(a, syms[a])
        return e
    jr = {k: sp.expand(jetted(v)) for k, v in rows.items()}
    jv = list(syms.values())
    dRT = {k: sp.Poly(v, *jv, mu).total_degree() for k, v in jr.items()}
    dRTf = {k: sp.Poly(v, *jv).total_degree() for k, v in jr.items()}
    nRT = {k: sp.Poly(v, n).degree() for k, v in jr.items()}
    for s in (1,):
        print("    RT Omega_1..5^+: degree in (mu, omega jets)", [dRT[(s, i)] for i in range(1, 6)], "; in omega jets alone",
              [dRTf[(s, i)] for i in range(1, 6)], "; degree in n", [nRT[(s, i)] for i in range(1, 6)])
    report("RT: every Omega is quadratic in (mu, omega, derivatives), and in the omegas alone for i = 1, 2, 3, 5",
           max(dRT.values()) == 2 and all(dRTf[(s, i)] == 2 for s in (1, -1) for i in (1, 2, 3, 5)))
    report("RT: Omega_3 carries n^2 (the (D - 2)(D - 3)), the others n^1", [nRT[(1, i)] for i in range(1, 6)] == [1, 1, 2, 1, 0] and max(nRT.values()) == 2,
           f"degrees in n {[nRT[(1, i)] for i in range(1, 6)]}")
    gone = {}
    for i in range(1, 6):
        Pi = sp.Poly(jr[(1, i)], *jv, mu)
        gone[i] = sum(1 for mon, co in Pi.terms() if sp.simplify(co.subs(n, 1)) == 0)
    print("    RT at n = 1: number of monomials of each Omega^+ whose coefficient vanishes at D = 3:", gone)
    report("RT at D = 3: monomials of Omega_1, 2, 3 vanish (a factor D - 3); none of Omega_4, 5",
           gone[1] > 0 and gone[2] > 0 and gone[3] > 0 and gone[4] == 0 and gone[5] == 0)
    # RT equations imposed: rt_model.py's residual
    rtm = (ROOT / "solver/rt/rt_model.py").read_text()
    report("RT prototype imposes (1 + P) Omega_1, Omega_2, Omega_3, Omega_4 and a phase row; Omega_5 is not a row",
           "return [E[..., 1:] for E in (E1, O2, O3, O4)]" in rtm and "O5 =" not in rtm and "Re (omega_4)_{1,0} = 0" in rtm)
    report("RT unknown count L = n1 + 3 nf + 1 is in rt_model.py", "self.L = self.n1 + 3 * self.nf + 1" in rtm and "self.n1 = self.Nt * len(self.pos)" in rtm and "self.nf = self.Nt * (N + 1)" in rtm)
    Nt, N = 40, 79
    Lrt = Nt * ((N + 1) // 2) + 3 * Nt * (N + 1) + 1
    print(f"    RT unknowns at EEG's 40 x 80: {Lrt}; per Fourier mode: {Lrt / Nt:.1f}")
    Ls = 3 * 32 * (5 + 1) + 1
    print(f"    S unknowns at M = 32, K = 5: {Ls}")
    report("unknown counts: RT 11201 at 40 x 80, S 577 at M 32, K 5", Lrt == 11201 and Ls == 577)

    # ---------------------------------------------------------------- AL: the present certificate's system
    fc = (ROOT / "solver/inner_conv/form_check.py").read_text().split("bad = 0")[0].replace("sys.argv", "[]")
    nal = {}
    exec(fc, nal)
    new, e, e1, u = nal["new"], nal["e"], nal["e1"], nal["u"]
    Y, Z, E, cc, xi, th = (nal[k] for k in ("Y", "Z", "E", "c", "x", "th"))
    jet2 = {}
    fl = [Y, Z, E, cc]
    for f in fl:
        for a in (f, sp.diff(f, xi), sp.diff(f, th)):
            jet2[a] = sp.Symbol(f"a{len(jet2)}")
    def jt(ex):
        ex = sp.expand(ex)
        for a in sorted(jet2, key=lambda a: -len(str(a))):
            ex = ex.subs(a, jet2[a])
        return ex
    jv2 = list(jet2.values())
    dAL, eAL = [], []
    for eq in new:
        num, den = sp.fraction(sp.together(sp.expand(eq)))
        P_ = sp.Poly(jt(num), *jv2)
        dAL.append(P_.total_degree())
        pe = sp.Poly(sp.expand(jt(num)), e)
        eAL.append((pe.degree(), min(mm[0] for mm in pe.monoms()), sp.factor(den)))
    print("    AL equations (Y, Z, E): degree", dAL, "; degree and lowest power in e of the numerator, denominator:", eAL)
    report("AL: Y and Z equations quadratic, the E equation cubic (E Y^2); the cubic goes with P = (Y^2 + e u Z^2)/2 as an unknown",
           dAL == [2, 2, 3])
    report("AL: e enters analytically at e = 0 (lowest power 0, denominator free of e or a power of (1 - e) only)",
           all(lo == 0 for _, lo, _ in eAL) and all(sp.simplify(d_.subs(e, 0)) != 0 for _, _, d_ in eAL))
    new0 = [sp.simplify(q_.subs(e, 0)) for q_ in new]
    print("    AL at e = 0 (D = infinity): E-equation", sp.factor(new0[2]))
    report("AL at e = 0: E = (Y^2)/2 (the E equation reduces to u (E - Q) with Q = Y^2/2)",
           sp.simplify(new0[2] - u * (E - Y ** 2 / 2)) == 0)
    report("AL: the Hamiltonian equation for E is integrated; the momentum constraint is not a row (proof/A_all_spacetime.md 1, step 3)",
           "momentum constraint is implied" in (ROOT / "proof/A_all_spacetime.md").read_text())

    # the Hamiltonian identity of form S, from mc_check.py itself
    r = subprocess.run([sys.executable, str(ROOT / "solver/lit_gaps_dss/mc_check.py")], capture_output=True, text=True)
    report("mc_check.py exits 0: form S's H_tau = (n-1) a^2 H and form A's x E_x = -(n-1) a^2 E", r.returncode == 0, r.stdout.strip().splitlines()[-1] if r.stdout else r.stderr[-200:])
    finish()


# ===================================================================================================== q4
def q4():
    import numpy as np

    rows = list(csv.DictReader(open(ROOT / "solver/factored_s/join2_weak.csv")))
    proj = list(csv.DictReader(open(ROOT / "solver/factored_s/join2_proj.csv")))
    # predicted powers (section 17): sigma_j(S/E) ~ n^-(Re lambda_j + 1)
    pred = {3: [2.217642, 2.217642, 2.237009, 2.237009], 5: [2.206729, 2.206729, 2.196877, 2.196877, 2.216231, 2.216231]}
    out = {}
    for M in (3, 5):
        rr = [r for r in rows if int(r["M"]) == M and r["set"] == "theorem"]
        D = np.array([float(r["D"]) for r in rr])
        nn = D - 2
        S = np.array([[float(v) for v in r["S_sv"].split()] for r in rr])
        jll = np.array([float(r["Jll_smin"]) for r in rr])
        gap = np.array([float(r["gap"]) for r in rr])
        if MUT == "jll_flat":
            jll = np.full_like(jll, 0.3)
        if MUT == "rescale_flat":
            S = np.array([[nn[i] ** -(pred[M][k] + 1) for k in range(S.shape[1])] for i in range(len(nn))])
        out[M] = (D, nn, S, jll, gap)

    def slope(nn, y, lo, hi, D):
        mk = (D >= lo) & (D <= hi)
        return float(np.polyfit(np.log(nn[mk]), np.log(y[mk]), 1)[0])

    print("1. the slaved block J_ll: its smallest singular value (the join's scaled Jacobian, section 14.1), stored for D 30..1000")
    for M in (3, 5):
        D, nn, S, jll, gap = out[M]
        sl = {w: slope(nn, jll, *w, D) for w in ((80, 200), (200, 500), (500, 1000))}
        print(f"   M = {M}: local power of n over D 80-200, 200-500, 500-1000: " + ", ".join(f"{v:+.3f}" for v in sl.values())
              + f"; sigma sqrt(n) at D 500, 700, 1000: " + ", ".join(f"{jll[D == d][0] * np.sqrt(d - 2):.4f}" for d in (500, 700, 1000)))
        report(f"M = {M}: ||J_ll^-1|| grows like n^0.5 in the join's units (power of sigma_min within 0.1 of -0.5 for D >= 500)",
               abs(sl[(500, 1000)] + 0.5) < 0.1)
        report(f"M = {M}: ||J_ll^-1|| is not bounded in n: sigma_min falls by more than 3 from D 30 to 1000", jll[0] / jll[-1] > 3)

    gr = [r for r in rows if r["set"] == "grid" and int(r["M"]) == 3]
    gv = np.array([float(r["Jll_smin"]) * np.sqrt(float(r["D"]) - 2) for r in gr])
    print(f"   the grid join of join2_weak.csv, M = 3, x_l = 0.7, D {gr[0]['D']} to {gr[-1]['D']}: sigma_min sqrt(n) from {gv[0]:.3f} to {gv[-1]:.3f}")
    report("the grid join with (p1, Delta) small falls like n^-1/2 too (sigma sqrt(n) within 0.28 and 0.40)", gv.min() > 0.28 and gv.max() < 0.40)
    print("1b. the elimination with the unknowns (c0, Delta) kept instead of (p1, Delta): the grid join of section 14, M = 3, at x_l = 1/sqrt 2"
          " (the partition and x_l both differ from 1; the tables do not separate them)")
    pw = list(csv.DictReader(open(ROOT / "solver/factored_s/join2_power.csv")))
    mn = {float(r["D"]): float(r["value"]) for r in pw if r["kind"] == "sigmaLL" and r["id"] == "min"}
    mxv = {float(r["D"]): float(r["value"]) for r in pw if r["kind"] == "sigmaLL" and r["id"] == "max"}
    Dp = np.array(sorted(mn))
    amin = np.array([mn[d] for d in Dp])
    amax = np.array([mxv[d] for d in Dp])
    if MUT == "jll_flat":
        amin = amin / np.sqrt(Dp - 2)
    sl2 = slope(Dp - 2, amin, 300, 1000, Dp)
    print(f"   {len(Dp)} solutions, D {Dp[0]:g} to {Dp[-1]:g}: sigma_min(J_ll) in [{amin.min():.4g}, {amin.max():.4g}], sigma_max in [{amax.min():.4g}, {amax.max():.4g}]; "
          f"local power of n of sigma_min over D 300-1000: {sl2:+.4f}")
    report("with (c0, Delta) kept, J_ll is uniformly invertible: sigma_min >= 1.29 at all 82 D, flat in n (power within 0.05 of 0)", amin.min() > 1.29 and abs(sl2) < 0.05)
    for k in (1, 2, 3, 4):
        sj = np.array([float(r["value"]) for r in pw if r["kind"] == "sigmaJ" and r["id"] == str(k)])
        print(f"   sigma_{k} of the join, power of n over D 300-1000: {slope(Dp - 2, sj, 300, 1000, Dp):+.2f}")

    print("2. the weak block: sigma_j(S/E) against n^-(Re lambda_j + 1), the exponents of section 17")
    for M in (3, 5):
        D, nn, S, jll, gap = out[M]
        k = S.shape[1]
        P = np.array(pred[M])
        resc = S * nn[:, None] ** (P[None, :] + 1 - 1 + 0)     # sigma n^(Re lambda + 1) with Re lambda + 1 = pred + 1 below
        resc = S * nn[:, None] ** (P[None, :] + 1.0)
        # S/E singular values are in the join's units; the claim of section 17 is sigma_j ~ n^-(Re lambda_j + 1)
        sel = D >= 300
        print(f"   M = {M}: local power of each sigma_j, D 500-1000: " + " ".join(f"{slope(nn, S[:, j], 500, 1000, D):+.2f}" for j in range(k))
              + "; predicted " + " ".join(f"{-(P[j] + 1):+.2f}" for j in range(k)))
        print(f"   M = {M}: sigma_j n^(Re lambda_j + 1) at D 300..1000, per j (min, max over D): "
              + " ".join(f"[{resc[sel, j].min():.2e}, {resc[sel, j].max():.2e}]" for j in range(k)))
        spread = resc[sel].max(axis=0) / resc[sel].min(axis=0)
        cond = resc[sel].max() / resc[sel].min()
        print(f"   M = {M}: ratio max/min over D of each rescaled sigma_j: " + " ".join(f"{v:.2f}" for v in spread)
              + f"; the rescaled values differ across j by a factor {resc[sel].max(axis=0).max() / resc[sel].min(axis=0).min():.3g}")
        ex = [slope(nn, S[:, j], 500, 1000, D) + (P[j] + 1) for j in range(k)]
        report(f"M = {M}: every sigma_j falls faster than the predicted power at D 500-1000 (excess below 0 in the exponent), by "
               + ", ".join(f"{-v:.2f}" for v in ex), all(v < -0.01 for v in ex))
        report(f"M = {M}: after the rescaling by the predicted powers the weak block's values still differ across j by more than 100 (a constant that depends on M, not on n)" if M == 3 else
               f"M = {M}: after the rescaling the weak block's values still differ across j by more than 10", resc[sel].max() / resc[sel].min() > (100 if M == 3 else 10))

    print("3. the gap between the weak and the other directions, at the join's fixed x_l = 0.7")
    xl = {float(r["xl"]) for r in proj}
    report("every stored join has x_l = 0.7 (the gap below says nothing about a join placed at E = 1)", xl == {0.7})
    for M in (3, 5):
        D, nn, S, jll, gap = out[M]
        ds = [d for d in (200, 250, 300, 320, 400, 500, 700, 1000) if (D == d).any()]
        print(f"   M = {M}: gap at D {', '.join(str(d) for d in ds)}: " + ", ".join(f"{gap[D == d][0]:.3g}" for d in ds)
              + "; ln E at x_l = 0.7 (0.02 n): " + ", ".join(f"{0.5 * (d - 2) * np.log((1 - 0.49) / 0.49):.1f}" for d in ds))
        report(f"M = {M}: the gap falls below 10 at D 700 and 1000", gap[D == 700][0] < 10 and gap[D == 1000][0] < 10)

    print("4. what does not split fast from slow: the certificate of proof/A_all.md 7 (stored)")
    nb = json.load(open(ROOT / "solver/inner_conv/data/nk_box1.json"))
    Zc, Cc, Rc, rc = (float(nb[k]) for k in ("Z", "C", "R", "radius"))
    Jb, Mb = int(nb["J"]), int(nb["M"])
    print(f"   box e in {nb['box']}: Z = {Zc}, C = {Cc:.3g}, R = {Rc:.3g}, r = {rc:.3g}; block J = {Jb}, M = {Mb}; "
          f"real unknowns of the block {(Jb + 1) * (Mb + 1) + 1}; uniqueness radius (1 - Z)/C = {(1 - Zc) / Cc:.3g}")
    report("the box closes: Z + C r < 1 and R + (Z - 1) r + C r^2/2 < 0", Zc + Cc * rc < 1 and Rc + (Zc - 1) * rc + Cc * rc ** 2 / 2 < 0)
    sec = list(csv.DictReader(open(ROOT / "solver/inner_conv/data/nk_box_second.csv")))
    Zs = [float(r["Z"]) for r in sec]
    lo = [Fraction(r["e_lo"]) for r in sec]
    hi = [Fraction(r["e_hi"]) for r in sec]
    print(f"   second program: {len(sec)} intervals, e from {float(min(lo)):g} to {float(max(hi)):g} (D >= {2 + 1 / float(max(hi)):.2f}); Z in [{min(Zs):.4f}, {max(Zs):.4f}]")
    report("the second program's Z is below 1 on every stored interval", max(Zs) < 1)
    byJ = {}
    for r_ in sec:
        byJ.setdefault(int(r_["J"]), []).append((float(Fraction(r_["e_hi"])), float(r_["Z"])))
    for Jv, v in sorted(byJ.items()):
        v.sort()
        print(f"   J = {Jv}: Z at e = {v[0][0]:.2e}: {v[0][1]:.4f}; at e = {v[-1][0]:.2e}: {v[-1][1]:.4f} ({len(v)} intervals)")
    z60 = sorted(byJ[60])
    report("Z is not flat in e: at J = 60 it rises from below 0.72 at e = 1e-4 to above 0.9 at e = 3e-3 (the bound Z <= 0.967 is uniform, the number is not)",
           z60[0][1] < 0.72 and z60[-1][1] > 0.9 and z60[-1][0] > 2.9e-3)
    cm = list(csv.DictReader(open(ROOT / "solver/inner_conv/data/cone_curve.csv")))
    cmg = list(csv.DictReader(open(ROOT / "solver/inner_conv/data/cone_margin.csv")))
    print("   the light cone's place in u = e r^2/t^2 against the disc rho (D = infinity fields, float64, numerical evidence): "
          + "; ".join(f"n {r['n']}: u_h {float(r['u_h_max']):.4f} (rho {float(r['rho']):.4f})" for r in cm))
    n240 = 5000 / 21 - 0 * 0 + 0  # D = 240.1 -> n = 238.1
    uh = float(next(r for r in cm if r["n"] == "250")["u_h_max"])
    report("at n = 250 the cone is inside the disc by more than a factor 8 (u_h against rho)", float(cm[-1]["rho"]) / uh > 8)
    cmax = float(cmg[1]["c_max"])
    print(f"   e c_max^2 < rho from n = {cmax ** 2 / (5 / 128):.1f} (c_max {cmax}, rho 5/128): the hypothesis of A_all_spacetime.md 3 holds for D >= 240 with room")
    report("the cone hypothesis e c_max^2 < rho holds at n = 238.1 (D = 240.1)", 1 / 238.1 * cmax ** 2 < 5 / 128)
    finish()


if __name__ == "__main__":
    {"q3": q3, "q4": q4}[mode]()
