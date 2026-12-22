#!/usr/bin/env python3
"""P6 route 3: the 1/j identity of the tuned increments (notes/P6_route3.md section 10.9, #361).

WHAT IS CHECKED
At the first tuned order (nu, nu) the increment Delta R_j / K_nu of route3_split.py is a sum over the odd inputs
x_m = d^(m)[m] (m = 1, 3, .., nu - 2) of three kinds of term. With the lapse g^(k)[k] (k = nu - m) and the de-mixing
E_k = E^(k)[k] of theta_series, and if x_{m,l} = q_m T^1_l (1 + O(1/l)) with a regular difference (the family kappa = 1),
the coefficient of rho_j / j (rho_j = T^1_j / T^nu_j) is
    near end, i = 1 of both convolutions : -2 g_1^(k) q_m              g_1^(k) = F2^(k)[k] / 2 = (i k w / 2) P_k
    near end i = 2, far end, interior, nested lapse g2 * e2 (g_1 = 0) : 0
    de-mixing E_k (rho_{j+1} - rho_j)   : i w (kappa - nu) E_k q_m
so  C_1 = i w sum_m q_m [ -k P_k + (kappa - nu) E_k ],   P_k = F2^(k)[k] / (i k w),  k E_k = - sum_{m'} m' P_m' E_{k-m'}.
Tuning (R_j -> 0 at every lower tuned harmonic) gives  sum_m E_{nu'-m} q_m = 0 for nu' = 3, 5, ..: Q(e) E(e) = q_1 e,
E = exp(-P), Q = q_1 e exp(P), and then C_1 = i w (1 - kappa) q_nu, which is 0 for kappa = 1 (section 10.9).

MODES
    python3 route3_partner.py --symbolic [N]      sympy: C_1 = 0 identically in the f_m for nu = 3, 5, .., N (default 11),
                                                  each group's closed form, and C_1 = i w (1 - kappa) q_nu for symbolic kappa
    python3 route3_partner.py --dump FILE         the closed forms against route3_split.py's parts in a --dump=F file
    --mutate=near | demix | chan | kappa          one term's coefficient changed (x 3/2 on -2 g_1, x 3/2 on E, channels
                                                  dropped, kappa = 3 in the de-mixing); each must exit 1

RULES FOR --dump (fixed before the dumps were read; the dumps of the K = 7, 9, 11 runs of 10.8 had been seen as tables
of R^P_j but not compared with these formulas)
 1. R^P_j = j P_j / (X_j / T^nu_j), P in expl, intr, outs, o_chan, o_nc, o_dem, tot, X = x_{nu-2} (x_1 at nu = 3).
    Its limit is C_1^P / q_X, q_X = q_{nu-2}. The limit R_inf is taken from j1 = J/4, j2 = J/2, j3 = J - 2 by solving
    R(j) = R_inf + r_1 / j + r_2 / j^2 exactly in mpmath (an exact 3 x 3 solve, not a float64 fit); R(j2) and R(j3) are
    printed too, so that the two j can be compared.
 2. Pass: |R_inf - prediction| <= 0.01 S_nu for every group, S_nu = max((nu - 3) / 8, 1 / 8). The predictions come from f_m =
    X_0 / 2 of the dump (f_1 = -i/2) through the closed forms, with no fit.
 3. Late amplitude (item 4 of the task): q_m predicted by q_nu = - sum_m E_{nu-m} q_m from the f_m, against u_m(l) = x_{m,l} /
    T^1_l extrapolated from l = J/4, J/2, J (the same 3-point solve): relative error <= 10^-3, for m = 1 .. K - 2.
 4. Control: each --mutate must make the run exit 1 (symbolic and dump).
"""
import json
import sys

import mpmath as mp

MUT = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
OMEGA = 2 * mp.pi / mp.mpf("1.64389375")


def model(nu, f, w, I, c32, kappa=1):
    """The closed forms at target nu, over any field (sympy or mpmath). f: odd m -> f_m (f[1] = F_1, the background).
    Returns the lists P, E, q (q up to nu) and the groups of the 1/j coefficient, each with one line per term."""
    kap = 3 if MUT == "kappa" else kappa
    ks = range(2, nu, 2)

    def F2(k):
        return sum(f[a] * f[k - a] for a in range(1, k, 2))

    P = {k: F2(k) / (I * k * w) for k in ks}
    E = {0: 1}
    for k in ks:
        E[k] = -sum(m * P[m] * E[k - m] for m in range(2, k + 1, 2)) / k
    q = {1: 2 * f[1]}
    for m in range(3, nu + 1, 2):
        q[m] = -sum(E[m - mm] * q[mm] for mm in range(1, m, 2))
    nearf = c32 if MUT == "near" else 1
    demf = c32 if MUT == "demix" else 1

    def near(g1, qm):                            # the i = 1 terms of both convolutions
        return -2 * nearf * g1 * qm

    def dem(Ek, qm):                             # E (rho_{j+1} - rho_j) at its 1/j order
        return I * w * (kap - nu) * demf * Ek * qm

    g1 = {k: I * k * w * P[k] / 2 for k in ks}   # g_1^(k)[k] = F2/2
    grp = {"expl": [], "chan": [], "nc": [], "dem": []}
    if nu == 3:
        grp["expl"] += [near(g1[2], q[1]), dem(E[2], q[1])]          # class A alone, the input is x_1
    else:
        X = nu - 2
        g1pair = f[1] * f[X]                                         # half of the ordered pairs (1, X), (X, 1)
        Ecl = -2 * f[1] * f[X] / (I * (nu - 1) * w)
        grp["expl"] += [near(g1[2], q[X]), near(g1pair, q[1]), dem(E[2], q[X]), dem(Ecl, q[1])]
        for m in range(3, nu - 3, 2):                                # channels k1 = 4 .. nu - 3
            grp["chan"].append(0 if MUT == "chan" else near(g1[nu - m], q[m]))
        grp["nc"].append(near(g1[nu - 1] - g1pair, q[1]))            # non-class pairs of e_{nu-1}; nested g2 * e2: g_1 = 0
        grp["dem"] += [dem(E[nu - m], q[m]) for m in range(3, nu - 3, 2)] + [dem(E[nu - 1] - Ecl, q[1])]
    out = {n: sum(v) if v else 0 for n, v in grp.items()}
    out["outs"] = out["chan"] + out["nc"] + out["dem"]
    out["tot"] = out["expl"] + out["outs"]
    return P, E, q, out


# ---------- sympy: the identity, and the groups in closed form

def symbolic(N):
    import sympy as sp
    w = sp.Symbol("w", positive=True)
    kap = sp.Symbol("kappa")
    ok = True
    print(f"1/j coefficients C_1 of the groups, from the closed forms, symbolic f_m (f_1 = F_1 the background), nu = 3..{N}")
    for nu in range(3, N + 1, 2):
        f = {m: sp.Symbol(f"f{m}") for m in range(1, nu, 2)}
        P, E, q, g = model(nu, f, w, sp.I, sp.Rational(3, 2))
        tot = sp.simplify(sp.expand(g["tot"]))
        # explicit part alone against i w (nu - 3) P_2 q_X
        X = nu - 2
        want = sp.I * w * (nu - 3) * P[2] * q[X]
        dx = sp.simplify(sp.expand(g["expl"] - want))
        # kappa general: C_1 = i w (1 - kappa) q_nu, the model with kappa free and the tuned q
        c1 = 0
        for m in range(1, nu - 1, 2):
            k = nu - m
            c1 += q[m] * (-sp.I * w * k * P[k] + sp.I * w * (kap - nu) * E[k])
        dk = sp.simplify(sp.expand(c1 - sp.I * w * (1 - kap) * q[nu]))
        # q_nu from the tuning identity is the amplitude the tuned x_nu has: q_nu = q_1 [e^(nu-1)] exp(P)
        e = sp.Symbol("e")
        Pe = sum(P[k] * sp.Pow(e, int(k)) for k in P)
        series = sp.series(sp.exp(Pe), e, 0, nu).removeO()
        dq = sp.simplify(sp.expand(q[nu] - q[1] * series.coeff(e, nu - 1)))
        good = tot == 0 and dx == 0 and dk == 0 and dq == 0
        ok &= good
        print(f"  nu = {nu}: C_1 total = {tot}; explicit - i w (nu-3) P_2 q_X = {dx}; "
              f"C_1(kappa) - i w (1-kappa) q_nu = {dk}; q_nu - q_1 [e^(nu-1)] exp(P) = {dq}  {'ok' if good else 'FAILS'}")
    nu = 7
    f = {m: sp.Symbol(f"f{m}") for m in range(1, nu, 2)}
    _, _, q, g = model(nu, f, w, sp.I, sp.Rational(3, 2))
    print("  nu = 7 groups, in P_2, P_4, P_6 (E, q eliminated is long; q_3, q_5 shown):")
    print("   q_3 =", sp.factor(q[3]))
    print("   q_5 =", sp.factor(q[5]))
    print("   expl =", sp.factor(g["expl"]))
    for n in ("chan", "nc", "dem", "outs"):
        print(f"   {n} =", sp.factor(g[n]))
    return ok


# ---------- the dumps

def kummer(lam, n):
    s_ = mp.mpc(0, lam) * OMEGA
    a, b = (1 + s_) / 2, (2 + s_) / 2
    t, out = mp.mpc(1), []
    for l in range(n):
        out.append(t)
        t = t * (a + l) * (b + l) / (l + 1)
    return out


def cx(q):
    return mp.mpc(mp.mpf(q[0]), mp.mpf(q[1]))


def extrap(js, vals):
    """R_inf of R(j) = R_inf + r_1 / j + r_2 / j^2 through three points (exact 3 x 3 solve)"""
    A = mp.matrix([[1, mp.mpf(1) / j, mp.mpf(1) / j ** 2] for j in js])
    return mp.lu_solve(A, mp.matrix(vals))


def dump_check(path):
    mp.mp.dps = 40
    d = json.load(open(path))
    K, J = d["K"], d["J"]
    I = mp.mpc(0, 1)
    f = {1: -I / 2}
    for nu in range(5, K + 1, 2):
        f[nu - 2] = cx(d[str(nu)]["X"][0]) / 2
    ok = True
    print(f"closed forms against {path}: K = {K}, J = {J}, fit {d['fit']}; window j1, j2, j3 = {J // 4}, {J // 2}, {J - 2}")
    # item 4: the late amplitudes
    print("late amplitudes q_m: predicted from the f_m by q_nu = -sum E q, against u_m(l) = x_{m,l} / T^1_l extrapolated")
    print("| m | q_m predicted | u_m extrapolated | rel. error | u_m(J) raw | rel. error raw |")
    print("|---|---|---|---|---|---|")
    T1 = kummer(1, J + 2)
    _, _, q, _ = model(K, f, OMEGA, I, mp.mpf("1.5"))
    for m in range(1, K - 1, 2):
        X = [cx(z) for z in d[str(m + 2)]["X"]] if m >= 3 else None
        if m == 1:
            # x_1 = d_0 T^1 exactly, d_0 = -i, from the nu = 3 dump (X = x_1)
            X = [cx(z) for z in d["3"]["X"]]
        ls = (J // 4, J // 2, J)
        u = [X[l] / T1[l] for l in ls]
        inf = extrap(ls, u)[0]
        err, raw = abs(inf - q[m]) / abs(q[m]), abs(u[2] - q[m]) / abs(q[m])
        ok &= err <= mp.mpf("1e-3")
        print(f"| {m} | {mp.nstr(q[m], 8)} | {mp.nstr(inf, 8)} | {mp.nstr(err, 3)} | {mp.nstr(u[2], 8)} | {mp.nstr(raw, 3)} |")
    print()
    print("groups: R^P_j = j P_j / (X_j / T^nu_j) against the closed form C_1^P / q_X (X = x_{nu-2}); R_inf from the 3-point solve")
    print("| ν | group | predicted | R(j2) | R(j3) | R_inf | r_1 | \\|R_inf − predicted\\| / S_ν |")
    print("|---|---|---|---|---|---|---|---|")
    js = (J // 4, J // 2, J - 2)
    names = (("expl", "expl"), ("intr", "intr"), ("outs", "outs"), ("chan", "o_chan"), ("nc", "o_nc"), ("dem", "o_dem"), ("tot", "tot"))
    for nu in range(3, K + 1, 2):
        r = d[str(nu)]
        _, _, qq, g = model(nu, f, OMEGA, I, mp.mpf("1.5"))
        Sn = max(mp.mpf(nu - 3) / 8, mp.mpf(1) / 8)
        qX = qq[nu - 2]
        T = kummer(nu, J + 2)
        for gname, key in names:
            if key not in r:
                continue
            pred = (g[gname] if gname != "intr" else 0) / qX
            Rj = {j: j * cx(r[key][j - 2]) / (cx(r["X"][j]) / T[j]) for j in js}
            inf = extrap(js, [Rj[j] for j in js])
            e = abs(inf[0] - pred) / Sn
            good = e <= mp.mpf("0.01")
            ok &= good
            print(f"| {nu} | {gname} | {mp.nstr(pred, 5)} | {mp.nstr(Rj[js[1]], 5)} | {mp.nstr(Rj[js[2]], 5)} | {mp.nstr(inf[0], 5)} | "
                  f"{mp.nstr(inf[1], 3)} | {mp.nstr(e, 3)}{'' if good else ' FAILS'} |")
    return ok


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if "--symbolic" in sys.argv:
        good = symbolic(int(args[0]) if args else 11)
    else:
        path = next((a for a in args), None)
        if path is None:
            raise SystemExit(__doc__)
        good = dump_check(path)
    print("PASS" if good else "FAIL")
    sys.exit(0 if good else 1)
