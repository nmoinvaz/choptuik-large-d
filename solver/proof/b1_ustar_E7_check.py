#!/usr/bin/env python3
"""A second reader of chain E7 (Theorem B(1) from n = e^62.5, #366): the two changes of proof/B1_ustar_E4_review.md 4, checked
by code that imports nothing from b1_ustar_E4_levers.py or b5_bounds_tight.py.  Write-up: proof/B1_ustar_E7_review.md.

    python3 b1_ustar_E7_check.py lemmaS [--rp=0.139] [--box=2e-6,1e-6] [--mutate=half]
        Lemma S's contraction at r_p, in my own majorant code (sympy gives the partial derivatives of the field, ball arithmetic the
        majorants): F, lip(rho) and the self-map test F + lip rho < rho for the ball of the chain E4 (rho = 4F/(1 - lip0)) and for the
        tight ball (rho = 1.05 F/(1 - lip(rho)), iterated).  Shared with the code under test: fixed_point.setup (the formal series,
        SeriesArb), the field's equations as written in fixed_point.py's docstring, A_STAR, WF_STAR.  Own: the residual of the series,
        the majorant calculus, the Lipschitz matrix, the weights.  --mutate=half: rho cut to half of the fixed point's size (exit 1).
    python3 b1_ustar_E7_check.py panels --eta=TUBE.json [--box=1.2e-9] --json=panels.json        (7 min) the panel list of the chain's flow
    python3 b1_ustar_E7_check.py cover --eta=TUBE.json --panels=panels.json --cells=cells.json [--nsub=12] [--json=cover.json]
        (a): my own polar boxes about the path (Claim 1) against the stored ones, each in D; every panel's path, cut into nsub pieces, in a cell box
        (ball arithmetic, smallest margin); the lever's rule (largest R over the cells its polar box meets) against the least constant any
        covering allows.  --mutate=leftout (cell --drop left out) and --mutate=swap (one panel reads the smallest R_Phi): exit 1
    python3 b1_ustar_E7_check.py cellsR --eta=TUBE.json [--cells=cells.json] [--only=0,119] [--json=out.json]
        my R_Phi, R_C, T_F per cell (b5_bounds.run of the repository, lemma S's tube replaced by the stored one); exit 1 above 1e-7 relative
    python3 b1_ustar_E7_check.py rphi --eta=TUBE.json --Ls=63.7,62.5 --only=0,119     R_Phi of cells under E4's, the stored, my own, and no tube
    python3 b1_ustar_E7_check.py flow --cellsR=... --cells=... [--need=cover.json] [--assign=rule|needed] <options of b5_path_review.py flow>
        F' with R_Phi, R_C of each panel assigned by my rule; --mutate=smallest (--panel=k) must fail with --need
    python3 b1_ustar_E7_check.py b7 --dir=RECORDS [--mutate=xphi]      B7's degree inequality from the records, mpmath
    python3 b1_ustar_E7_check.py cmp --a=DIR --b=DIR [--exact=1 --ignore=ball]   two folders of json records, relative 1e-12, or bit for bit
Run it from solver/proof (the repository's b5_bounds.py, not the tight copy).  No 80-bit longdouble.

Exit 0 when every check passes, 1 when one fails.  python-flint 0.9.0; no 80-bit longdouble.
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
CMD = next((a for a in sys.argv[1:] if not a.startswith("--")), "")
MUT = OPTS.get("mutate")


def say(*a):
    print(*a, flush=True)


# ----------------------------------------------------------------------------------------------------------------------
# lemma S: a majorant calculus of my own
# ----------------------------------------------------------------------------------------------------------------------
YN = ["P+1", "P-1", "V+1", "V-1", "C+0", "C+2", "C-2"]        # the unknowns: p, v (odd harmonics), c (even): the order of the weights
KIND = {"P": "slow", "V": "fast", "C": "slow"}
PMAX = 40          # a term of power above PMAX is moved down to PMAX (c r^m <= c R^(m - PMAX) r^PMAX on r <= R): the bound at r = R is kept
KLUMP = 8          # the formal series' majorant keeps the powers below KLUMP exactly and lumps the rest at power KLUMP


class Mp:
    """|f(r)| <= sum_m a_m r^m on 0 < r <= R, a_m >= 0 arb"""
    R = None

    def __init__(self, d=None):
        self.d = dict(d or {})

    def __add__(self, o):
        d = dict(self.d)
        for m, a in o.d.items():
            d[m] = d[m] + a if m in d else a
        return Mp(d)

    def scale(self, c):
        return Mp({m: a * c for m, a in self.d.items()})

    def shift(self, s):
        return Mp({m - s: a for m, a in self.d.items()})

    def __mul__(self, o):
        from flint import arb
        d = {}
        for m1, a1 in self.d.items():
            for m2, a2 in o.d.items():
                m, a = m1 + m2, a1 * a2
                if m > PMAX:
                    a, m = a * Mp.R ** (m - PMAX), PMAX
                d[m] = d[m] + a if m in d else a
        return Mp(d)

    def at_R(self):
        from flint import arb
        return sum((a * Mp.R ** m for m, a in self.d.items()), arb(0))


def absup(x):
    from flint import arb
    return arb(abs(x).upper())


def poly_major(p, K=KLUMP):
    """majorant of an acb_poly in z, |z| = r <= R: exact for the powers below K, the rest lumped at K"""
    from flint import arb
    d, tail = {}, arb(0)
    for k, c in enumerate(p.coeffs()):
        if k < K:
            d[k] = absup(c)
        else:
            tail += absup(c) * Mp.R ** (k - K)
    if tail != 0:
        d[K] = tail
    return Mp(d)


def int_bound(mp, kind, ki, a_eff):
    """sup over 0 < r <= R of r^-ki |int| for an integrand majorant mp: slow, int_0^r t^m dt = r^(m+1)/(m+1) (m + 1 >= ki); fast,
    the kernel exp(1/(2t) - 1/(2z)) of the path of A_certify 11.3: |t|^m <= R^(m - ki + 2) |t|^(ki - 2), then |z|^ki / a_eff"""
    from flint import arb
    tot = arb(0)
    for m, a in mp.d.items():
        if kind == "slow":
            if m + 1 < ki or m <= -1:
                raise ValueError(f"slow integrand r^{m} not admissible for weight {ki}")
            tot += a * Mp.R ** (m + 1 - ki) / (m + 1)
        else:
            if m + 2 < ki or m < -2:
                raise ValueError(f"fast integrand r^{m} not admissible for weight {ki}")
            tot += a * Mp.R ** (m + 2 - ki) / a_eff
    return tot


def field_symbols():
    """the field of fixed_point.py's docstring as polynomials of the unknowns (sympy): rows (kind, harmonic, z-power, polynomial)
    with F_row = poly * z^power; the principal part V/(2 z^2) of the v row is not in it (the kernel carries it)"""
    import sympy as sp
    P = {1: sp.Symbol("P1"), -1: sp.Symbol("Pm1")}
    V = {1: sp.Symbol("V1"), -1: sp.Symbol("Vm1")}
    c0, c2, cm2 = sp.symbols("c0 c2 cm2")           # c0 stands for C_0 - 1
    s = {1: sp.Symbol("s1"), -1: sp.Symbol("sm1")}
    Cm1 = {0: c0, 2: c2, -2: cm2}
    C = {0: c0 + 1, 2: c2, -2: cm2}
    odd, even = (1, -1), (0, 2, -2)
    Q = {m: V[m] + (1 + s[m]) * P[m] for m in odd}

    def conv(A, B, keep):
        return {k: sum((A[i] * B[j] for i in A for j in B if i + j == k), sp.Integer(0)) for k in keep}
    CQ = conv(Cm1, Q, odd)
    W = {m: V[m] + CQ[m] for m in odd}
    CW = conv(Cm1, W, odd)
    E = {k: v / 2 for k, v in conv(P, P, even).items()}
    CE = conv(C, E, even)
    CEP = conv(CE, P, odd)
    rows = {}
    for m in odd:
        rows[("P", m)] = (-1, sp.expand((V[m] + CQ[m]) / 2))
        rows[("V", m)] = [(-2, sp.expand((CQ[m] + CW[m]) / 2)),
                          (-1, sp.expand((-(2 + s[m]) * Q[m] - (1 + s[m]) * W[m] + CEP[m]) / 2))]
    for n in even:
        rows[("C", n)] = (0, sp.expand(CE[n] / 2))
    syms = [P[1], P[-1], V[1], V[-1], c0, c2, cm2]
    return rows, syms, s


def lemma_S(rp="0.139", box=("2e-6", "1e-6"), k=12, verbose=True, mutate=None, etafiles=()):
    """returns dict: F, lip0, rho_old, lip_old, ok_old, the tight sequence, weights; every number an upper bound (arb)"""
    import numpy as np
    import sympy as sp
    from flint import acb, arb, acb_poly, ctx
    import fixed_point as FP
    ctx.prec = 320
    Rp = arb(rp) ** 2
    Mp.R = Rp
    W0 = 2 * arb.pi() / arb("1.64389375")
    A = acb(arb(FP.A_STAR, arb(box[0])), arb(0, arb(box[1])))
    wf = acb(arb(FP.WF_STAR, arb(box[0])), arb(0, arb(box[1])))
    A0, wf0 = acb(arb(FP.A_STAR)), acb(arb(FP.WF_STAR))
    w = acb(W0) * wf
    # the series: N by my own rule (the power at which max |coefficient| R^j is smallest), the polynomials from SeriesArb
    sa0 = FP.SeriesArb({1: -acb(0, 1) * A0 / 2, -1: acb(0, 1) * A0 / 2}, acb(W0) * wf0, prec=320)
    J = int(1 / (2 * (float(rp) ** 2))) + 30
    d, s_, g = sa0.series(J)
    mags = [max(abs(d[j][mu]) for mu in (1, -1)) * Rp ** j for j in range(J)]
    N = min(range(1, J), key=lambda j: float(mags[j].mid()))
    sa, N, P, Q, C, R = FP.setup(A, w, rp, 320, N)
    sap, Np_, Pc, Qc, Cc, Rc = FP.setup(A0, acb(W0) * wf0, rp, 320, N)
    sm = {mu: acb(0, 1) * mu * w for mu in (1, -1)}
    # ---- my own residual of the series, from the equations
    X = acb_poly([0, 1])

    def pc(Ad, Bd, keep):
        out = {kk: acb_poly([0]) for kk in keep}
        for i, a in Ad.items():
            for j, b in Bd.items():
                if i + j in out:
                    out[i + j] = out[i + j] + a * b
        return out

    def residual(P, Q, C, sm):
        V = {m: Q[m] - (1 + sm[m]) * P[m] for m in (1, -1)}
        C1 = {n: C[n] - (1 if n == 0 else 0) for n in (0, 2, -2)}
        CQ = pc(C1, Q, (1, -1))
        Wd = {m: V[m] + CQ[m] for m in (1, -1)}
        CW = pc(C1, Wd, (1, -1))
        E = {kk: v * acb(0.5) for kk, v in pc(P, P, (0, 2, -2)).items()}
        CE = pc(C, E, (0, 2, -2))
        CEP = pc(CE, P, (1, -1))
        Np = {m: V[m] + CQ[m] - 2 * X * P[m].derivative() for m in (1, -1)}
        Nv = {m: V[m] + CQ[m] + CW[m] + X * (-(2 + sm[m]) * Q[m] - (1 + sm[m]) * Wd[m] + CEP[m]) - 2 * X * X * V[m].derivative()
              for m in (1, -1)}
        Nc = {n: CE[n] * acb(0.5) - C[n].derivative() for n in (0, 2, -2)}
        return Np, Nv, Nc, V
    sm0 = {mu: acb(0, 1) * mu * acb(W0) * wf0 for mu in (1, -1)}
    Np0, Nv0, Nc0, _ = residual(Pc, Qc, Cc, sm0)             # the vanishing orders are read here, on the unperturbed series
    if mutate == "series":                                    # a control: one coefficient of P_{+1} off by 1e-6 relative, in both the box and the centre run
        for PP in (P, Pc):
            cs = PP[1].coeffs()
            cs[5] = cs[5] * (1 + acb("1e-6"))
            PP[1] = acb_poly(cs)
        Q = dict(Q)
    Np, Nv, Nc, V = residual(P, Q, C, sm)
    if mutate == "series":
        Np1, Nv1, Nc1, _ = residual(Pc, Qc, Cc, sm0)

    def kmin_of(poly):
        cs = poly.coeffs()
        return next((i for i, c in enumerate(cs) if not c.contains(0)), len(cs))
    # the vanishing orders are read at the centre; over the box every lower coefficient must contain 0, at the centre be ~ 0
    res, kmins, low_ok = {}, {}, True
    cen_now = (Np1, Nv1, Nc1) if mutate == "series" else (Np0, Nv0, Nc0)
    for key, num, centre, centre_now, sh, sc in (("P", Np, Np0, cen_now[0], 1, arb(0.5)), ("V", Nv, Nv0, cen_now[1], 2, arb(0.5)), ("C", Nc, Nc0, cen_now[2], 0, arb(1))):
        for mu in num:
            km = kmin_of(centre[mu])
            cs = num[mu].coeffs()
            for i in range(min(km, len(cs))):
                low_ok &= bool(cs[i].contains(0))
                low_ok &= bool(float((absup(centre_now[mu].coeffs()[i]) * Rp ** i).upper()) < 1e-60)
            K = sum((absup(c) * Rp ** (i - km) for i, c in enumerate(cs) if i >= km), arb(0)) * sc
            res[(key, mu)] = (K, km - sh)           # K r^(km - shift)
            kmins[(key, mu)] = km
    # ---- the Lipschitz matrix at ball radius rho (derivative majorants over Y_N + eta), weights w
    rows, syms, ssym = field_symbols()
    idx = {n: i for i, n in enumerate(YN)}
    kw = {("P", 1): k, ("P", -1): k, ("V", 1): k, ("V", -1): k, ("C", 0): k + 1, ("C", 2): k + 1, ("C", -2): k + 1}
    comps = [("P", 1), ("P", -1), ("V", 1), ("V", -1), ("C", 0), ("C", 2), ("C", -2)]
    # sympy -> {y-monomial exponent tuple: acb coefficient (polynomial in s evaluated as a ball)}
    sv = {ssym[1]: sm[1], ssym[-1]: sm[-1]}
    gens = syms + [ssym[1], ssym[-1]]

    def poly_balls(expr):
        pl = sp.Poly(sp.expand(expr), *gens)
        out = {}
        for mon, co in pl.terms():
            ymon, smon = mon[:7], mon[7:]
            cb = acb(arb(int(co.p)) / arb(int(co.q)))
            val = cb * sm[1] ** smon[0] * sm[-1] ** smon[1]
            out[ymon] = out[ymon] + val if ymon in out else val
        return out
    deriv = {}                                   # (row, col) -> list of (zpow, {ymon: acb})
    for rkey, rv in rows.items():
        parts = rv if isinstance(rv, list) else [rv]
        for cj, sy in zip(comps, syms):
            deriv[(rkey, cj)] = [(zp, poly_balls(sp.diff(pol, sy))) for zp, pol in parts]
    base = {}                                    # Y_N majorants of the unknowns
    for m in (1, -1):
        base[("P", m)] = poly_major(P[m])
        base[("V", m)] = poly_major(V[m])
    for n in (0, 2, -2):
        base[("C", n)] = poly_major(C[n] - (1 if n == 0 else 0))

    def lipschitz(rho, wts):
        var = {}
        for i_, cp in enumerate(comps):
            ball = Mp({kw[cp]: arb(rho) / arb(wts[i_])})
            var[i_] = base[cp] + ball
        powers = {}

        def vpow(i_, e):
            if (i_, e) not in powers:
                powers[(i_, e)] = Mp({0: arb(1)}) if e == 0 else (vpow(i_, e - 1) * var[i_])
            return powers[(i_, e)]
        L = [[None] * 7 for _ in range(7)]
        for ri, rk in enumerate(comps):
            for cj, cp in enumerate(comps):
                tot = Mp()
                for zp, pc_ in deriv[(rk, cp)]:
                    part = Mp()
                    for ymon, co in pc_.items():
                        term = Mp({0: absup(co)})
                        for i_, e in enumerate(ymon):
                            if e:
                                term = term * vpow(i_, e)
                        part = part + term
                    tot = tot + part.shift(-zp) * Mp({kw[cp]: arb(1)})       # the unit tube of the column: |d eta_j| <= r^kw
                L[ri][cj] = tot
        return L

    a_eff = arb(((arb(2).sqrt() / 4) - k * Rp / 2).lower())

    def lip_matrix(rho, wts):
        L = lipschitz(rho, wts)
        return [[int_bound(L[i_][j_], KIND[comps[i_][0]], kw[comps[i_]], a_eff) for j_ in range(7)] for i_ in range(7)]

    def wnorm(Lm, wts):
        return arb(max(sum((arb(wts[i_]) * Lm[i_][j_] / arb(wts[j_]) for j_ in range(7)), arb(0)).upper() for i_ in range(7)))
    wts = [1.0] * 7
    L0m = lip_matrix(arb("1e-20"), wts)
    Lf = np.array([[float(x.upper()) for x in r] for r in L0m]) + 1e-12
    ev, evec = np.linalg.eig(Lf)
    vec = np.abs(evec[:, int(np.argmax(ev.real))].real)
    u = vec + 1e-6 * vec.max()
    wts = list(1.0 / u)
    sym = [comps.index((t, -m)) for (t, m) in comps]
    wts = [min(wts[a], wts[b]) for a, b in enumerate(sym)]
    L0m = lip_matrix(arb("1e-20"), wts)
    Fj = [int_bound(Mp({res[cp][1]: res[cp][0]}), KIND[cp[0]], kw[cp], a_eff) for cp in comps]
    F = arb(max((arb(wts[j]) * Fj[j]).upper() for j in range(7)))
    lip0 = wnorm(L0m, wts)
    out = dict(rp=rp, N=N, a_eff=float(a_eff.mid()), kmins={f"{a}{b:+d}": v for (a, b), v in kmins.items()}, low_ok=bool(low_ok), F=F, lip0=lip0,
               weights=wts, comps=comps)
    rho_old = 4 * F / (1 - lip0)
    Lm = lip_matrix(rho_old, wts)
    lip_old = wnorm(Lm, wts)
    out.update(rho_old=rho_old, lip_old=lip_old, ok_old=bool(lip_old < 1) and bool(F + lip_old * rho_old < rho_old) and low_ok)
    # tight: rho <- 1.05 F / (1 - lip(rho)), starting from the old ball, while it falls; every step is tested the same way
    seq = [(rho_old, lip_old)]
    rho, lip = rho_old, lip_old
    for _ in range(12):
        if not lip < 1:
            break
        rn = arb((arb("1.05") * F / (1 - lip)).upper())
        if mutate == "half":
            rn = rn / 2
        if not rn < rho:
            break
        rho = rn
        Lm = lip_matrix(rho, wts)
        lip = wnorm(Lm, wts)
        seq.append((rho, lip))
        if mutate == "half":
            break
    out.update(rho_tight=rho, lip_tight=lip, seq=seq, selfmap_tight=F + lip * rho,
               ok_tight=bool(lip < 1) and bool(F + lip * rho < rho) and low_ok, kw=kw)
    # a stored tube (b5_path_review_lemmaS_*.json: |eta_j| <= e_j r^kw) tested as the ball 1 of the weights 1/e_j: F' + lip' < 1
    out["etatests"] = {}
    for ef in etafiles:
        d_ = json.load(open(ef))["eta"]
        e_ = [arb(int(d_[f"{t.lower()}{m:+d}"][0])) * arb(2) ** int(d_[f"{t.lower()}{m:+d}"][1]) for (t, m) in comps]
        pw = [int(d_[f"{t.lower()}{m:+d}"][2]) for (t, m) in comps]
        assert pw == [kw[c_] for c_ in comps], "the stored tube has other powers"
        w2 = [math.nextafter(1.0 / float(x.upper()), 0.0) for x in e_]      # a float just below 1/e_j: the tube tested is no smaller
        e2 = [arb(1) / arb(x) for x in w2]
        assert all(bool(e2[i_] >= e_[i_]) for i_ in range(7))
        Lm2 = lip_matrix(arb(1), w2)
        lip2 = wnorm(Lm2, w2)
        F2 = arb(max((arb(w2[j]) * Fj[j]).upper() for j in range(7)))
        out["etatests"][ef] = dict(lip=lip2, F=F2, ok=bool(lip2 < 1) and bool(F2 + lip2 < 1), ratio_max=float(max((e2[i_] / e_[i_]).upper() for i_ in range(7))))
    if verbose:
        say(f"lemma S, r_p = {rp}, box {box}, N = {N}, k = {k}, a_eff = {float(a_eff.mid()):.5f}; low coefficients contain 0 and vanish: {low_ok}")
        say(f"  F = {float(F.upper()):.4e}, lip at rho -> 0: {float(lip0.upper()):.5f}")
        say(f"  chain E4's ball  rho = 4F/(1-lip0) = {float(rho_old.upper()):.4e}: lip {float(lip_old.upper()):.5f}, F + lip rho = "
            f"{float((F + lip_old * rho_old).upper()):.4e} < rho: {out['ok_old']}")
        for i_, (r_, l_) in enumerate(seq[1:], 1):
            say(f"  tight step {i_}: rho = {float(r_.upper()):.4e}, lip {float(l_.upper()):.5f}, F + lip rho = {float((F + l_ * r_).upper()):.4e}")
        say(f"  tight ball rho/F = {float((rho / F).upper()):.4f} (1.05/(1-lip) = {float((arb('1.05') / (1 - lip)).upper()):.4f}); "
            f"F + lip rho < rho: {out['ok_tight']}; rho_tight/rho_old = {float((rho / rho_old).upper()):.4f}")
        for ef, t_ in out["etatests"].items():
            say(f"  stored tube {os.path.basename(ef)} (widened by at most {t_['ratio_max']:.3f} to binary weights) as the ball 1: "
                f"lip' {float(t_['lip'].upper()):.5f}, F' {float(t_['F'].upper()):.4e}, F' + lip' < 1: {t_['ok']}")
    return out


def cmd_lemmaS():
    box = tuple(OPTS.get("box", "2e-6,1e-6").split(","))
    efs = [f for f in OPTS.get("eta", "").split(",") if f]
    o = lemma_S(OPTS.get("rp", "0.139"), box, mutate=MUT, etafiles=efs)
    ok = o["ok_old"] and o["ok_tight"] and all(t_["ok"] for t_ in o["etatests"].values())
    if OPTS.get("json"):
        def f(x):
            return float(x.upper()) if hasattr(x, "upper") else x
        json.dump(dict(rp=o["rp"], N=o["N"], F=f(o["F"]), lip0=f(o["lip0"]), rho_old=f(o["rho_old"]), lip_old=f(o["lip_old"]), ok_old=o["ok_old"],
                       rho_tight=f(o["rho_tight"]), lip_tight=f(o["lip_tight"]), ok_tight=o["ok_tight"], weights=o["weights"],
                       seq=[[f(a), f(b)] for a, b in o["seq"]]), open(OPTS["json"], "w"), indent=1)
    say("every test passes" if ok else "A TEST FAILS")
    return 0 if ok else 1



# ----------------------------------------------------------------------------------------------------------------------
# (a): the cells, the panels, the covering
# ----------------------------------------------------------------------------------------------------------------------
def chain_args(extra=()):
    """the options of the chain's `flow` (b5_path_review.py parses them at import)"""
    a = ["x", "flow", f"--rp={OPTS.get('rp', '0.139')}", f"--ustar={OPTS.get('ustar', '0.01359556')}", f"--r1={OPTS.get('r1', '0.00888')}",
         f"--L0={OPTS.get('L0', '62.5')}"]
    return a + list(extra)


def my_cells(u, r1, rp, kappa="0.3", z0="0.002", width="0.002", ncell=120):
    """the polar boxes about the path, from the description of B1_ustar.md Claim 1 (ray: |z| in [z0, r1] at arg alpha; spiral
    |z| = u e^{-c theta}, theta from alpha down to 0; each stretch widened by `width`, relative in |z|, absolute in theta): a list of
    dict(kind, rlo, rhi, tlo, thi, in_D) in ball arithmetic.  alpha = pi/2 + kappa, c = ln(u/r1)/alpha"""
    from flint import arb
    import la
    a = arb.pi() / 2 + arb(kappa)
    c = (arb(u) / arb(r1)).log() / a
    Rp = arb(rp) ** 2
    nray = max(2, int(ncell * 0.4))
    nsp = ncell - nray
    out = []
    for i in range(nray):
        ra, rb = arb(z0) + (arb(r1) - arb(z0)) * i / nray, arb(z0) + (arb(r1) - arb(z0)) * (i + 1) / nray
        out.append(dict(kind="ray", rlo=ra, rhi=rb, tlo=a, thi=a))
    for i in range(nsp):
        t1, t2 = a * (1 - arb(i) / nsp), a * (1 - arb(i + 1) / nsp)         # t1 > t2
        out.append(dict(kind="spiral", rlo=arb(u) * (-c * t1).exp(), rhi=arb(u) * (-c * t2).exp(), tlo=t2, thi=t1))
    w = arb(width)
    for ce in out:
        ce["rlo"], ce["rhi"] = ce["rlo"] * (1 - w), ce["rhi"] * (1 + w)
        ce["tlo"], ce["thi"] = ce["tlo"] - w, ce["thi"] + w
        if float(ce["tlo"].mid()) < 0:
            ce["tlo"] = arb(0)
        if ce["kind"] == "spiral" and float(ce["thi"].mid()) > float(a.mid()) + 1e-12:
            ce["thi"] = a
        # D: rho <= R+ sin(theta + pi/4) at both ends of the theta range (concave on [0, 3pi/4])
        ce["in_D"] = all(bool(ce["rhi"] < Rp * la.sin(t + arb.pi() / 4)) for t in (ce["tlo"], ce["thi"]))
        ce["margin_D"] = min(float(((Rp * la.sin(t + arb.pi() / 4)) / ce["rhi"]).lower()) for t in (ce["tlo"], ce["thi"]))
    return out


def load_PR(extra=()):
    sys.argv = chain_args(extra)
    import b5_path_review as PR
    return PR


def cmd_panels():
    """the panel list of the chain's flow (b5_path_review.panel_chain, as cmd_flow calls it, without the tube): piece, [sa, sb] -> json"""
    PR = load_PR([f"--box={OPTS.get('box', '1.2e-9')}", f"--eta={OPTS['eta']}"])
    from flint import ctx
    ctx.prec = PR.PREC
    Ys_mid, Ys_ball, mod, eta, ls = PR.setup(OPTS.get("box", "1.2e-9"))
    frame = PR.Frame("W")
    ray, sp = PR.path_pieces(c=None)
    hmax = [4.0, 0.04]
    t0 = time.time()
    panels = PR.panel_chain([ray, sp], hmax, frame, mod, Ys_mid, Ys_ball, tube_fn=None, builder=None, builder_disc=None, verbose=True)
    out = [dict(piece=p["piece"], sa=p["sa"].str(40, radius=False), sb=p["sb"].str(40, radius=False), h=float(p["h"].mid())) for p in panels]
    json.dump(dict(rp=PR.RP, ustar=PR.U_STAR, r1=PR.R1, box=OPTS.get("box", "1.2e-9"), S=[ray.S.str(40, radius=False), sp.S.str(40, radius=False)],
                   panels=out, sec=time.time() - t0), open(OPTS["json"], "w"), indent=1)
    say(f"{len(out)} panels in {time.time() - t0:.0f} s -> {OPTS['json']}")
    return 0


def sub_polar(PR, piece, s1, s2):
    """enclosure of the polar box of the path from parameter s1 to s2 (arb): (r ball, theta ball)"""
    from flint import arb, acb
    s = arb((s1 + s2) / 2, ((s2 - s1) / 2).upper())
    U, _ = piece.U_Up(s, acb(0))
    z = 1 / U
    return abs(z), z.arg(), z


def cover_test(PR, panels, cells, nsub=12, S=None):
    """every panel's path, cut into nsub parameter pieces, lies in the polar box of some cell (ball arithmetic); the margin of a point is
    min((r - rlo)/r, (rhi - r)/r, theta - tlo, thi - theta) in the best cell; returns the smallest margin, the worst panel, and per panel
    the cells that contain every piece (for the minimal valid constant)"""
    from flint import arb
    ray, sp = PR.path_pieces(c=None)
    pcs = [ray, sp]
    worst = (1e9, None)
    per = []
    for k, pn in enumerate(panels):
        piece = pcs[pn["piece"]]
        sa, sb = arb(pn["sa"]), arb(pn["sb"])
        wid = (sb - sa) * arb("1e-12")
        sa, sb = sa - wid, sb + wid
        if S is not None:                                   # the widening must not leave the path (the last panel ends on the real axis)
            Sk = arb(S[pn["piece"]])
            if sb > Sk:
                sb = Sk
            if sa < 0:
                sa = arb(0)
        need = []              # per sub-piece: list of (cell index, margin)
        for j in range(nsub):
            s1, s2 = sa + (sb - sa) * j / nsub, sa + (sb - sa) * (j + 1) / nsub
            rb, tb, _ = sub_polar(PR, piece, s1, s2)
            ok = []
            for i, ce in enumerate(cells):
                mr = min(float(((rb.lower() - ce["rlo"]) / rb.upper()).lower()), float(((ce["rhi"] - rb.upper()) / rb.upper()).lower()))
                lo_t = float((tb.lower() - ce["tlo"]).lower())
                hi_t = float((ce["thi"] - tb.upper()).lower())
                if float(ce["tlo"].mid()) == 0.0:
                    lo_t = 1.0                     # the spiral ends on the real axis (theta = alpha - s >= 0 for s <= S, enforced above): the cell stops there
                m = min(mr, lo_t, hi_t)
                if m > 0:
                    ok.append((i, m))
            if not ok:
                worst = (-1.0, (k, j))
            else:
                bm = max(m for _, m in ok)
                if bm < worst[0]:
                    worst = (bm, (k, j))
            need.append(ok)
        per.append(need)
    return worst, per


def rule_assign(z, cells_json, key):
    """the assignment rule of the lever as described in the review: the largest `key` over the cells whose polar box meets the polar box of the
    panel's enclosure z (a complex ball), with a relative 1e-9 tolerance"""
    EPS = 1e-9
    x, y = z.real, z.imag
    xs = (float(x.lower()), float(x.upper()))
    ys = (float(y.lower()), float(y.upper()))
    rr = [math.hypot(a, b) for a in xs for b in ys]
    rlo = 0.0 if (xs[0] <= 0 <= xs[1] and ys[0] <= 0 <= ys[1]) else min(rr)
    rhi = max(rr)
    th = [math.atan2(b, a) for a in xs for b in ys]
    tlo, thi = min(th), max(th)
    vals = [c[key] for c in cells_json if c["rlo"] * (1 - EPS) <= rhi and rlo <= c["rhi"] * (1 + EPS) and c["tlo"] - EPS <= thi and tlo <= c["thi"] + EPS]
    return max(vals) if vals else None


def cmd_cover():
    """(a) item 1: the covering test and the per-panel table.  --panels=panels.json --cells=cells.json (the chain's R per cell)"""
    from flint import arb
    PR = load_PR([f"--box={OPTS.get('box', '1.2e-9')}", f"--eta={OPTS['eta']}"])
    pj = json.load(open(OPTS["panels"]))
    cj = json.load(open(OPTS["cells"]))["cells"]
    u, r1, rp = PR.U_STAR, PR.R1, PR.RP
    mine = my_cells(u, r1, rp)
    ok = True
    say(f"my cells: {len(mine)}, all in D: {all(c['in_D'] for c in mine)}, smallest D margin rho_max/(R+ sin) -> {min(c['margin_D'] for c in mine):.5f}")
    ok &= all(c["in_D"] for c in mine)
    ok &= len(mine) == len(cj)
    # the stored boxes against mine: equal radii, the stored angle ranges contain mine
    dr = 0.0
    for a, b in zip(mine, cj):
        dr = max(dr, abs(float(a["rlo"].mid()) / b["rlo"] - 1), abs(float(a["rhi"].mid()) / b["rhi"] - 1))
        if not (b["tlo"] - 1e-12 <= float(a["tlo"].mid()) and float(a["thi"].mid()) <= b["thi"] + 1e-12):
            say(f"  stored angle range of cell {b['i']} does not contain mine: [{b['tlo']:.5f}, {b['thi']:.5f}] vs [{float(a['tlo'].mid()):.5f}, {float(a['thi'].mid()):.5f}]")
            ok = False
    say(f"stored polar boxes against mine: largest relative difference of rlo, rhi {dr:.2e}; stored angle ranges contain mine: {ok}")
    # --mutate=leftout: one cell is removed from the covering (the cell the first panel needs)
    cells = list(mine)
    cj2 = list(cj)
    if MUT == "leftout":
        drop = int(OPTS.get("drop", "60"))
        del cells[drop]
        del cj2[drop]
    worst, per = cover_test(PR, pj["panels"], cells, nsub=int(OPTS.get("nsub", "12")), S=pj["S"])
    say(f"covering: {len(pj['panels'])} panels x {OPTS.get('nsub', '12')} pieces; smallest margin {worst[0]:.5f} at (panel, piece) {worst[1]}")
    ok &= worst[0] > 0
    # per-panel table: the rule's value, the least constant any covering allows, the discs
    ray, sp = PR.path_pieces(c=None)
    pcs = [ray, sp]
    rows = []
    for k, pn in enumerate(pj["panels"]):
        piece = pcs[pn["piece"]]
        sa, sb = arb(pn["sa"]), arb(pn["sb"])
        s = arb((sa + sb) / 2, ((sb - sa) / 2).upper())
        U, _ = piece.U_Up(s, __import__("flint").acb(0))
        z = 1 / U
        rule = rule_assign(z, cj2, "R_phi")
        rule_C = rule_assign(z, cj2, "R_C")
        if rule is None:
            say(f"panel {k}: meets no cell")
            ok = False
            continue
        need = 0.0
        for sub in per[k]:
            if not sub:
                need = float("inf")
                continue
            need = max(need, min(cj2_["R_phi"] for cj2_ in [cj2[i] if i < len(cj2) else cj2[-1] for i, _ in sub]))
        rows.append(dict(k=k, piece=pn["piece"], rho=[float(abs(z).lower()), float(abs(z).upper())], rule=rule, rule_C=rule_C, needed=need))
    if MUT == "swap":                                  # a control: one panel reads the smallest cell's R_Phi
        rows[int(OPTS.get("panel", "250"))]["rule"] = min(c["R_phi"] for c in cj)
    over = [r["rule"] / r["needed"] for r in rows if r["needed"] not in (0.0, float("inf"))]
    below = [r for r in rows if r["rule"] < r["needed"] * (1 - 1e-12)]
    say(f"per panel: rule value >= least valid constant on {len(rows) - len(below)} of {len(rows)} panels; the rule over-assigns by at most "
        f"{max(over):.3f} x (largest rule/needed), median {sorted(over)[len(over) // 2]:.3f}")
    say(f"R_Phi over the panels: rule min {min(r['rule'] for r in rows):.2f}, max {max(r['rule'] for r in rows):.2f}; "
        f"sum of rule over panels {sum(r['rule'] for r in rows):.1f}, global max of cells {max(c['R_phi'] for c in cj):.2f}")
    ok &= not below
    if OPTS.get("json"):
        json.dump(dict(margin=worst[0], rows=rows), open(OPTS["json"], "w"), indent=1)
    say("covering test passes" if ok else "COVERING TEST FAILS")
    return 0 if ok else 1



def load_eta(path):
    from flint import arb
    d = json.load(open(path))["eta"]
    return {(k[0], int(k[1:])): (arb(int(v[0])) * arb(2) ** int(v[1]), int(v[2])) for k, v in d.items()}


def bb_with(eta_mode, eta_file=None, mine=None):
    """b5_bounds (the repository's, not the tight copy) with lemma S's tube replaced: 'old' as it is, 'file' by a stored tube,
    'mine' by e_j = rho/w_j of my own lemma S, 'zero' eta = 0"""
    sys.argv = ["x", f"--delta={OPTS.get('delta', '1,1000,10,20')}", "--vtlip=1"] + ([f"--ball={OPTS['ball']}"] if "ball" in OPTS else [])
    import b5_bounds as BB
    from flint import arb
    if not hasattr(BB, "_orig_inner_rep"):
        BB._orig_inner_rep = BB.inner_rep
    orig = BB._orig_inner_rep
    cache = {}

    def inner_rep(rp, k, br, bi):
        key = (rp, k, br, bi)
        if key not in cache:
            rep = orig(rp, k, br, bi)
            if eta_mode == "file":
                rep = dict(rep, eta=load_eta(eta_file))
            elif eta_mode == "zero":
                rep = dict(rep, eta={kk: (arb(0), v[1]) for kk, v in rep["eta"].items()})
            elif eta_mode == "mine":
                rep = dict(rep, eta={(t.lower(), m): (mine["rho"] / arb(mine["weights"][i]), mine["kw"][(t, m)]) for i, (t, m) in enumerate(mine["comps"])})
            cache[key] = rep
        return cache[key]
    BB.inner_rep = inner_rep
    return BB


def cell_run(BB, ce, u, rp, L0):
    from flint import acb, arb
    rm, rr = (ce["rlo"] + ce["rhi"]) / 2, (ce["rhi"] - ce["rlo"]) / 2
    tm, tr = (ce["tlo"] + ce["thi"]) / 2, (ce["thi"] - ce["tlo"]) / 2
    rb = arb(rm.mid(), (rr + rm.rad() + rr.rad()).upper())
    tb = arb(tm.mid(), (tr + tm.rad() + tr.rad()).upper())
    import la
    z = acb(rb * la.cos(tb), rb * la.sin(tb))
    BB.make_cells = lambda Z, alpha, **kw: [(z, ce["rlo"], ce["rhi"])]
    r = BB.run(kappa=0.3, Z=float(u), rp=rp, k=12, box=("2e-6", "1e-6"), n0exp=L0, gamma=0.3, kappa1=0.6, rhoW=arb("1e12"), verbose=False)
    return r["R_phi"], r["R_C"], r["TF"]


def cmd_cellsR():
    """my own R_Phi, R_C, T_F per cell (b5_bounds.run on each of my cells, lemma S's tube from --eta), against the chain's cells.json"""
    u, r1, rp, L0 = OPTS.get("ustar", "0.01359556"), OPTS.get("r1", "0.00888"), OPTS.get("rp", "0.139"), float(OPTS.get("L0", "62.5"))
    BB = bb_with("file", OPTS["eta"]) if "eta" in OPTS else bb_with("old")
    cj = json.load(open(OPTS["cells"]))["cells"] if "cells" in OPTS else None
    mine = my_cells(u, r1, rp)
    out, worst = [], 0.0
    only = [int(x) for x in OPTS["only"].split(",")] if "only" in OPTS else range(len(mine))
    for i in only:
        R, RC, TF = cell_run(BB, mine[i], u, rp, L0)
        out.append(dict(i=i, R_phi=R, R_C=RC, TF=TF))
        if cj:
            worst = max(worst, abs(R / cj[i]["R_phi"] - 1), abs(RC / cj[i]["R_C"] - 1), abs(TF / cj[i]["TF"] - 1))
    say(f"{len(out)} cells: R_Phi {min(o['R_phi'] for o in out):.2f} to {max(o['R_phi'] for o in out):.2f}, R_C max {max(o['R_C'] for o in out):.3f}, "
        f"T_F max {max(o['TF'] for o in out):.3f}" + (f"; largest relative difference to the chain's cells.json {worst:.2e}" if cj else ""))
    if OPTS.get("json"):
        json.dump(out, open(OPTS["json"], "w"), indent=1)
    ok = (worst < 1e-7) if cj else True
    return 0 if ok else 1


def cmd_rphi():
    """item 2: R_Phi at chain E4's worst cell (the last one, |z| up to u*, next to the real axis) under four tubes: lemma S's old ball, the stored
    tight tube, my own tight tube (my F and lip), eta = 0.  --Ls=63.7,62.5"""
    u, r1, rp = OPTS.get("ustar", "0.01359556"), OPTS.get("r1", "0.00888"), OPTS.get("rp", "0.139")
    mine_cells = my_cells(u, r1, rp)
    idx = [int(x) for x in OPTS.get("only", "119").split(",")]
    lm = lemma_S(rp, ("2e-6", "1e-6"), verbose=False)
    mine = dict(rho=lm["rho_tight"], weights=lm["weights"], kw=lm["kw"], comps=lm["comps"])
    res = {}
    for L0 in [float(x) for x in OPTS.get("Ls", "63.7,62.5").split(",")]:
        for mode, ef in (("old", None), ("file", OPTS["eta"]), ("mine", None), ("zero", None)):
            BB = bb_with(mode, ef, mine)
            for i in idx:
                R, RC, TF = cell_run(BB, mine_cells[i], u, rp, L0)
                res[f"{L0}:{mode}:{i}"] = R
                say(f"L0 {L0}, tube {mode:5s}, cell {i}: R_Phi {R:.3f}  R_C {RC:.4f}  T_F {TF:.4f}")
    if OPTS.get("json"):
        json.dump(res, open(OPTS["json"], "w"), indent=1)
    return 0



def cmd_flow():
    """F' (b5_path_review.cmd_flow) with the panel's R_Phi and R_C assigned by my own code.  Options of mine: --cellsR (my cmdR table: R per
    cell), --cells (the stored polar boxes), --assign=rule|needed, --need=cover.json (every assigned R_Phi is at least the panel's `needed`),
    --mutate=smallest|leftout; the others are the options of b5_path_review.py flow"""
    import inspect
    mine = ("cellsR", "cells", "assign", "need", "mutate", "panel")
    passthru = [a for a in sys.argv[2:] if not (a.startswith("--") and a[2:].split("=")[0] in mine)]
    PR = load_PR(passthru)
    from flint import arb
    cR = json.load(open(OPTS["cellsR"]))
    cj = json.load(open(OPTS["cells"]))["cells"]
    for c, r in zip(cj, cR):
        c["R_phi"], c["R_C"] = r["R_phi"], r["R_C"]
    cst0 = PR.b5_constants()
    top = max(c["R_phi"] for c in cj)
    if abs(top - float(cst0["R_Phi"].upper())) > 1e-8 * top:
        say(f"my largest cell R_Phi {top} differs from the chain's global {float(cst0['R_Phi'].upper())}: refused")
        return 1
    if cj and max(c["R_C"] for c in cj) > float(cst0["R_C"].upper()) * (1 + 1e-8):
        say("my R_C of a cell exceeds the chain's global R_C: refused")
        return 1
    need = json.load(open(OPTS["need"]))["rows"] if "need" in OPTS else None
    which = OPTS.get("assign", "rule")
    if MUT == "leftout":
        del cj[int(OPTS.get("panel", "119"))]
    state = dict(count=0, bad=[], assigned=[])

    def assign(k, z):
        state["count"] += 1
        if which == "needed":
            rp_ = need[k]["needed"]
            rc_ = rule_assign(z, cj, "R_C")
        else:
            rp_ = rule_assign(z, cj, "R_phi")
            rc_ = rule_assign(z, cj, "R_C")
        if rp_ is None:
            raise ValueError("a panel meets no cell: the cells do not cover the path")
        if MUT == "smallest" and k == int(OPTS.get("panel", "250")):
            rp_ = min(c["R_phi"] for c in cj)
        if need is not None and rp_ < need[k]["needed"] * (1 - 1e-6):
            state["bad"].append((k, rp_, need[k]["needed"]))
        state["assigned"].append(rp_)
        return PR.arb(rp_), PR.arb(rc_)
    src = inspect.getsource(PR.cmd_flow)
    old = "gam = [arb(0), arb(0), upn * Gam_Phi, upn * Gam_Phi] + [upn * zz * zz * Gam_C * kc.real] * 3"
    new = ("RPh_k, RC_k = MY_ASSIGN(k, z)\n        Gam_Phi_k = RPh_k + cst['sum_ell'] * arb(XBALL)\n        Gam_C = Gam_C - cst['R_C'] + RC_k\n"
           "        gam = [arb(0), arb(0), upn * Gam_Phi_k, upn * Gam_Phi_k] + [upn * zz * zz * Gam_C * kc.real] * 3")
    if old not in src:
        say("b5_path_review.cmd_flow changed: the line to replace was not found")
        return 1
    src = src.replace(old, new).replace("def cmd_flow():", "def cmd_flow_mine():")
    PR.__dict__["MY_ASSIGN"] = assign
    exec(compile(src, "cmd_flow(mine)", "exec"), PR.__dict__)
    code = PR.__dict__["cmd_flow_mine"]()
    say(f"my assignment: {state['count']} panels; assigned R_Phi {min(state['assigned']):.2f} to {max(state['assigned']):.2f}; "
        f"{len(state['bad'])} below the covering's need")
    if state["bad"]:
        say("ASSIGNMENT BELOW THE COVERING'S NEED at panels " + ", ".join(str(b[0]) for b in state["bad"][:10]))
        return 1
    return code


def cmd_b7():
    """B7's degree inequality from the stored records, mpmath, 50 digits: ln n >= ln C_E + ln(V_n V_inv) + ln L - ln(1 - V_n V_inv eps_L) - ln min|J_D|,
    C_E = e^{1/(2u*)} u*^{1-mu} V_inv (x_Phi,- + x_Phi,+) from the flow record and lemma L's constants.  --dir=records --flow=flowchain.json"""
    import mpmath as mp
    mp.mp.dps = 50
    D = OPTS["dir"]
    L = lambda n: json.load(open(os.path.join(D, n)))
    flow = json.load(open(OPTS["flow"])) if "flow" in OPTS else L("flowchain_Kf.json")
    jump, lab, adj, ift = L("jump_Kf.json"), L("label.json"), L("b7_adjoint.json"), L("ift.json")
    labf = L("labelflow.json")
    u = mp.mpf(jump["ustar"] if False else OPTS.get("ustar", "0.01359556"))
    mu = mp.mpf(jump["mu_hi"])
    xs = mp.mpf(flow["xPhi"][0]) + mp.mpf(flow["xPhi"][1])
    if MUT == "xphi":                                          # a control: the flow's sum 1000 times too small
        xs = xs / 1000
    Vinv = mp.mpf(labf["Vinv_norm"])
    Vn = mp.mpf(labf["V_norm"])
    epsL = mp.mpf(jump["epsL"])
    lnCE = 1 / (2 * u) + (1 - mu) * mp.log(u) + mp.log(Vinv) + mp.log(xs)
    Lnorm = mp.mpf(ift["lnorm"])
    mbd = mp.mpf(ift["minbd"])
    R = Vn * Vinv * epsL
    lnn = lnCE + mp.log(Vn * Vinv) + mp.log(Lnorm) - mp.log(1 - R) + (-mp.log(mbd))
    say(f"x_Phi sum {float(xs):.2f}; ln C_E {float(lnCE):.4f} (stored {jump['lnCE']:.4f}); kappa_V {float(Vn * Vinv):.4f}, harmonic ||R|| {float(R):.4f}; "
        f"ln||l|| {float(mp.log(Lnorm)):.4f}; -ln min|J_D| {float(-mp.log(mbd)):.4f}")
    say(f"degree test: ln n >= {float(lnn):.4f}  (stored grid value {ift['ln_n0']}; ln C7 stored {ift['lnC7']:.4f}, not recomputed)")
    ok = abs(float(lnCE) - jump["lnCE"]) < 1e-6 and float(lnn) <= ift["ln_n0"] + 1e-9 and float(lnn) > ift["ln_n0"] - 0.05 - 1e-9
    return 0 if ok else 1



def _norm_str(x):
    """a string with every token that holds a / reduced to its last component: the paths of two runs differ, nothing else"""
    return " ".join(t.rsplit("/", 1)[-1] if "/" in t else t for t in x.split(" "))


def _walk(a, b, path, out, tol, skip, exact=False, ignore=()):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if any(sk in str(k) for sk in skip) or str(k) in ignore:
                continue
            if k not in a or k not in b:
                out.append((path + "/" + str(k), "missing", None))
            else:
                _walk(a[k], b[k], path + "/" + str(k), out, tol, skip, exact, ignore)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append((path, "length", (len(a), len(b))))
        else:
            for i, (x, y) in enumerate(zip(a, b)):
                _walk(x, y, f"{path}[{i}]", out, tol, skip, exact, ignore)
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        if exact:
            if a != b or type(a) is not type(b):
                out.append((path, "value", abs(a - b) / max(abs(a), abs(b), 1e-300)))
            return
        d = abs(a - b) / max(abs(a), abs(b), 1e-300)
        if d > tol:
            out.append((path, "value", d))
    elif exact and isinstance(a, str) and isinstance(b, str):
        if _norm_str(a) != _norm_str(b):
            out.append((path, "differs", None))
    elif a != b:
        out.append((path, "differs", None))


def _bump_first_float(x):
    """x with its first float (depth first, dict order) moved one ulp up; the control --mutate=ulp of cmp"""
    done = []

    def go(v):
        if done:
            return v
        if isinstance(v, float) and v == v and abs(v) != float("inf"):
            done.append(1)
            return math.nextafter(v, float("inf"))
        if isinstance(v, dict):
            return {k: go(w) for k, w in v.items()}
        if isinstance(v, list):
            return [go(w) for w in v]
        return v
    return go(x)


def cmd_cmp():
    """my comparison of two folders of records: every .json of --a that --b has.  Default: numbers to a relative --tol (1e-12), keys with time,
    sec, path or the folder names skipped.  --exact=1: every number equal bit for bit (a float with a float, an int with an int), strings equal
    but for the directory part of a path, and only the keys of --ignore (default time,sec,flint: timings and versions) skipped; --ignore=
    adds more, whole key names.  Every file of --a must be in --b (a missing one fails).  Prints the files that differ and the largest relative
    difference"""
    A, B = OPTS["a"], OPTS["b"]
    exact = OPTS.get("exact") == "1"
    tol = float(OPTS.get("tol", "1e-12"))
    skip = ("sec", "time", "flint") if exact else ("sec", "time", "path", "chain", "flow\"", "adj", "jump", "ce_deriv", "h8log", "flint")
    ignore = tuple(k for k in OPTS.get("ignore", "").split(",") if k)
    files = sorted(f for f in os.listdir(A) if f.endswith(".json"))
    nd, worst, nmiss = 0, 0.0, 0
    for f in files:
        out = []
        if not os.path.exists(os.path.join(B, f)):
            say(f"  {f}: not in {B}")
            nmiss += 1
            continue
        try:
            jb = json.load(open(os.path.join(B, f)))
            if MUT == "ulp" and f == files[0]:
                jb = _bump_first_float(jb)                                          # a control: one ulp in the first float of the first file
            _walk(json.load(open(os.path.join(A, f))), jb, "", out, tol, skip, exact, ignore)
        except Exception as e:                                                      # unreadable json
            out.append(("", f"unreadable: {e}", None))
        if out:
            nd += 1
            vals = [o[2] for o in out if o[1] == "value"]
            worst = max([worst] + vals)
            say(f"  {f}: {len(out)} differences, largest relative {max(vals) if vals else 'n/a'}; first {out[0][0]} {out[0][1]}")
    say(f"{len(files)} files compared ({'bit for bit' if exact else f'relative {tol}'}): {nd} differ, {nmiss} missing (largest relative difference {worst:.2e})")
    return 0 if nd == 0 and nmiss == 0 else 1


if __name__ == "__main__":
    if CMD == "lemmaS":
        sys.exit(cmd_lemmaS())
    if CMD == "panels":
        sys.exit(cmd_panels())
    if CMD == "cover":
        sys.exit(cmd_cover())
    if CMD == "cellsR":
        sys.exit(cmd_cellsR())
    if CMD == "rphi":
        sys.exit(cmd_rphi())
    if CMD == "flow":
        sys.exit(cmd_flow())
    if CMD == "b7":
        sys.exit(cmd_b7())
    if CMD == "cmp":
        sys.exit(cmd_cmp())
    print(__doc__)
    sys.exit(2)
