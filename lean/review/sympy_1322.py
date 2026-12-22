#!/usr/bin/env python3
"""#1322 (proof/FORMAL.md row 26): the truncated formal series put through the equations, and xi = -d_tau at fixed x.

Shares with the Lean files only the text of the equations: E1-E4 of hp/src/model.rs (README "Large D") for the fields
p, m, b, c of (x, tau), and expand.py's docstring for the z-form (E1, E2, (A), (B)). The series are built here by a
recursion of this file's own (order by order, from the z-form, with sympy integrals), not by `expand.py`, and not by
`SuperCrit.lean`. Every derivative is sympy's own `diff`.

    python3 review/sympy_1322.py css       # K = 2, beta = 13/10, f = 9/10 (CSS)
    python3 review/sympy_1322.py tau       # K = 1, beta(tau), f(tau) general, with free A_1(tau), B_1(tau)
    python3 review/sympy_1322.py xi        # row 26(b): xi = t d_t + r d_r is -d_tau at fixed x; c Pi = f beta
    python3 review/sympy_1322.py css --mutate=NAME     # exit 1 for each NAME below

css and tau, for the truncation Y^ = sum_{k<=K} eps^k Y_k, etc. (S through K), print:
  1. the coefficients of eps^0 ... eps^K of each z-form residual (zE1, zE2, zA, zB at eps = 1/n): all zero, as
     simplified by sympy; and the coefficient of eps^(K+1) (Q's first coefficient, `Q.coeff 0` of DSS/ZEqBridge.lean),
     non-zero;
  2. the physical residuals E1-E4 of the fields built from the truncation, differentiated in (x, tau) by sympy, against
     the z-form residuals at eps = 1/n and several n: E1 = w zE1, (n-1) E2 = n zE2, E3 - E4 = (sqrt2 x^2/w) n zA,
     E3 + E4 = sqrt2 x zB (up to the factors in DSS/ZEqChange.lean), to 1e-30 relative;
  3. n^(K+1) times each z-form residual at n = 10^3 and 10^4 against the coefficient of eps^(K+1) (the polynomial Q at
     eps = 0), to 1%.
mutations: drop (Y_K, C_K dropped), nodS (S_K dropped), sign_q (tau mode: the beta'/beta term of (A) and (B) with the
wrong sign in the text used to build the series; with beta constant it changes nothing), eps_n1 (the z-form at eps = 1/(n + 1)), lead (Q's first coefficient taken from the
coefficient of eps^K), order (a claimed decay n^-(K+2)).
xi: xi kills h(t/r) (mutation xi_ratio: h(t/r) + t); for Phi(tau, x) = sin(tau) x^2 + exp(tau x) the combination t d_t + r d_r of Phi(-ln(-t), r/(-t)) is -Phi_tau
  (mutations xi_plus, xi_x), and c Pi = f beta for the leading order of the branch (mutations regular, w2).
"""
import sys
import sympy as sp
from sympy.core.function import AppliedUndef
import mpmath as mp

args = [a for a in sys.argv[1:] if not a.startswith("--")]
mode = args[0] if args else "css"
mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
mp.mp.dps = 50
fails = []


def report(name, ok):
    if not ok:
        fails.append(name)
    print(("ok   " if ok else "FAIL ") + name, flush=True)


z, tau, eps = sp.symbols("z tau epsilon", positive=True)
x = sp.symbols("x", positive=True)
t_, r_ = sp.symbols("t r")


def finish():
    print("PASS" if not fails else "FAIL: " + ", ".join(fails), f"(mutation: {mut})" if mut else "")
    sys.exit(1 if fails else 0)


# ----------------------------------------------------------------------------------------------------------
if mode == "xi":
    n_, f_, b_ = sp.symbols("n f beta", positive=True)
    Phi = lambda T, X: sp.sin(T) * X ** 2 + sp.exp(T * X)
    t, r = sp.symbols("t r", real=True)
    T = -sp.log(-t)
    X = r / (-t)
    phi = Phi(T, X)
    xi = t * sp.diff(phi, t) + r * sp.diff(phi, r)
    Ts, Xs = sp.symbols("Ts Xs")
    Phi_tau = sp.diff(Phi(Ts, Xs), Ts)
    expect = -Phi_tau if mut != "xi_plus" else Phi_tau
    if mut == "xi_x":
        expect = -sp.diff(Phi(Ts, Xs), Xs)
    for tv, rv in ((sp.Rational(-1, 2), sp.Rational(3, 4)), (sp.Rational(-3, 1), sp.Rational(2, 5))):
        diff_ = (xi - expect.subs({Ts: T, Xs: X})).subs({t: tv, r: rv})
        report(f"xi = -Phi_tau at t = {tv}, r = {rv}", abs(mp.mpf(sp.N(diff_, 40))) < 1e-30)
    # a function of t/r is killed by xi (DSS/RobertsXi.lean's xi_ratio); a function of t is not
    hh = sp.sin(t / r) + (t / r) ** 3
    kill = (t * sp.diff(hh, t) + r * sp.diff(hh, r)) if mut != "xi_ratio" else (t * sp.diff(hh + t, t) + r * sp.diff(hh + t, r))
    report("xi (h(t/r)) = 0", abs(mp.mpf(sp.N(kill.subs({t: -2, r: sp.Rational(5, 3)}), 40))) < 1e-30)
    # (-t) d_t phi = (d_tau + x d_x) Phi
    dt = (-t) * sp.diff(phi, t)
    rhs = (sp.diff(Phi(Ts, Xs), Ts) + Xs * sp.diff(Phi(Ts, Xs), Xs)).subs({Ts: T, Xs: X})
    report("(-t) d_t phi = (d_tau + x d_x) Phi", abs(mp.mpf(sp.N((dt - rhs).subs({t: -2, r: 5}), 40))) < 1e-30)
    # the leading order: c Pi = f beta, c = f w, Pi = y/(sqrt2 x), y = sqrt2 beta x / w
    xx = sp.symbols("x", positive=True)
    w = sp.sqrt(b_ ** 2 * xx ** 2 - 1)
    y = sp.sqrt(2) * b_ * xx / w
    # the mutations change only the lapse c: the regular branch's f sqrt(beta^2 x^2 + 1), and f w^2
    c = f_ * (sp.sqrt(b_ ** 2 * xx ** 2 + 1) if mut == "regular" else (w ** 2 if mut == "w2" else w))
    Pi = y / (sp.sqrt(2) * xx)
    cPi = sp.simplify(c * Pi - f_ * b_)
    report("c Pi = f beta at the leading order", cPi == 0)
    # and the leading order solves E1 to O(1): x c_x = (n-1) c (b-1) with (n-1)(b-1) = y^2/2
    e1 = xx * sp.diff(c, xx) - c * y ** 2 / 2
    report("E1 at O(1) (x c_x = c y^2/2)", sp.simplify(e1) == 0)
    # xi psi = -sqrt(n) f beta from (d_tau + x d_x) Psi = sqrt(n) c Pi and x d_x Psi = 0
    sn = sp.sqrt(n_)
    Ptau = sn * c * Pi
    report("xi psi = -sqrt(n) f beta", sp.simplify(-Ptau + sn * f_ * b_) == 0)
    finish()

# ----------------------------------------------------------------------------------------------------------
if mode == "css":
    K = 2
    beta = sp.Rational(13, 10)
    f = sp.Rational(9, 10)
    A1 = B1 = 0
    prof = {}
else:
    K = 1
    beta = sp.Function("beta")(tau)
    f = sp.Function("f")(tau)
    A1 = sp.Function("a")(tau)
    B1 = sp.Function("b")(tau)
    prof = {beta: sp.Rational(17, 10) + sp.Rational(2, 5) * sp.sin(tau), f: sp.Rational(4, 5) + sp.Rational(3, 10) * sp.cos(2 * tau),
            A1: sp.cos(tau) / 10, B1: sp.sin(tau) / 20}
qs = -1 if mut == "sign_q" else 1


def zforms(Y, C, U, S, e):
    """(zE1, zE2, zA, zB): the four equations of expand.py's docstring, with eps = e, (A) and E2 times eps."""
    bp = sp.diff(beta, tau)
    q = qs * bp / beta * (z + 1)
    dz = lambda F: sp.diff(F, z)
    D = lambda F: sp.diff(F, tau)
    P = (z + 1) / (beta ** 2 * z) * Y ** 2 + (z + 1) ** 2 / beta ** 4 * S ** 2
    E1 = (z + 1) / z * C + 2 * (z + 1) * dz(C) - C * U
    E2 = e * 2 * (z + 1) * dz(U) - (1 - e + e * U) * (P - U)
    A = e * ((-Y / z + 2 * (z + 1) * dz(Y) - q * Y / z + D(Y) + 2 * q * dz(Y)) - z * C * (2 * S + 2 * (z + 1) * dz(S))) \
        - z * C * (1 - e + e * U) * S
    B = (z + 1) / beta ** 2 * (2 * S + 2 * (z + 1) * dz(S) + D(S) + 2 * q * dz(S)) - C * (-Y / z + 2 * (z + 1) * dz(Y)) \
        - C * (U - 1) * Y
    return E1, E2, A, B


LZ, L1 = sp.Symbol("LZ"), sp.Symbol("L1")


def _numpoint(ex, seed):
    """Value of ex at a pseudo-random point: z, every function of tau and each of its derivatives get rationals that
    depend only on the atom's text and the seed."""
    import random
    import zlib

    def val(atom, lo, hi, den):
        return sp.Rational(random.Random(zlib.crc32(str(atom).encode()) * 7 + seed).randint(lo, hi), den)

    ex = ex.subs({d: val(d, 11, 97, 31) for d in ex.atoms(sp.Derivative) if not d.has(z)})
    ex = ex.subs({a: val(a, 11, 97, 29) for a in ex.atoms(AppliedUndef) if not a.has(z)})
    ex = ex.subs({z: sp.Rational(11 + 13 * seed, 7)})
    return sp.N(ex.subs({eps: sp.Rational(1, 7)}), 30)


def tidy(ex):
    """cancel(together()) with log(z), log(z + 1) held as symbols, so that logs are never combined; checked against the
    untidied expression at two pseudo-random points to 30 digits."""
    ex = sp.sympify(ex)
    t = ex.subs({sp.log(z): LZ, sp.log(z + 1): L1})
    t = sp.cancel(sp.together(t)).subs({LZ: sp.log(z), L1: sp.log(z + 1)})
    for seed in (1, 2):
        a, b = _numpoint(ex, seed), _numpoint(t, seed)
        if a.is_number and b.is_number:
            assert abs(a - b) <= sp.Float(10) ** -25 * (abs(a) + abs(b) + 1), "tidy changed the expression"
    return t


def solve_lin(E, v):
    """The solution of E = 0 for v, E linear in v: -E(v = 0)/(dE/dv)."""
    a = sp.diff(E, v)
    assert not a.has(v), "not linear"
    return tidy(-E.subs(v, 0) / a)



def coeff_k(expr, k):
    return sp.expand(expr).coeff(eps, k)


def integ(g):
    """int_1^z g dz (the normalization of DSS/SuperCrit.lean: z Y_k - A_k and C_k - B_k in the image of I).
    The tau-dependent coefficients (beta, f, a, b and their derivatives) are replaced by symbols for the integral."""
    g = sp.together(g)
    reps = {}
    for atom in sorted(g.atoms(sp.Derivative), key=str) + sorted(g.atoms(AppliedUndef), key=str):
        reps[atom] = sp.Symbol("k%d" % len(reps), positive=True)
    # derivatives first, since a Derivative contains its function
    gs = g.subs({k: v for k, v in reps.items() if isinstance(k, sp.Derivative)}).subs(
        {k: v for k, v in reps.items() if not isinstance(k, sp.Derivative)})
    gs = sp.together(gs)
    anti = sp.integrate(sp.apart(gs, z) if gs.is_rational_function(z) else sp.expand(gs), z)
    back = {v: k for k, v in reps.items()}
    anti = (anti - anti.subs(z, 1)).subs(back)
    return tidy(anti)


# the recursion, order by order
Ys, Cs, Us, Ss = [beta], [f], [(z + 1) / z], [0]
for k in range(1, K + 1):
    Yk, Ck, Uk, Sk, W = sp.symbols("Yk Ck Uk Sk W")
    # (A) at order k gives S_k algebraically (S_j and Y_j, C_j, U_j for j < k known)
    Yt = sum(eps ** j * Ys[j] for j in range(k)) + eps ** k * 0
    Ct = sum(eps ** j * Cs[j] for j in range(k))
    Ut = sum(eps ** j * Us[j] for j in range(k))
    St = sum(eps ** j * Ss[j] for j in range(k)) + eps ** k * Sk
    Ak = coeff_k(zforms(Yt, Ct, Ut, St, eps)[2], k)
    Sk_val = solve_lin(Ak, Sk)
    Ss.append(Sk_val)
    # (B) at order k, with U_k from (E2) at order k: U_k = 2 p1 beta Y_k - (known); gives (z Y_k)'
    Wf = sp.Function("W")(z, tau)
    Yk_f = Wf / z
    Uk_s = sp.Symbol("Uk_s")
    Yt = sum(eps ** j * Ys[j] for j in range(k)) + eps ** k * Yk_f
    Ut = sum(eps ** j * Us[j] for j in range(k)) + eps ** k * Uk_s
    St = sum(eps ** j * Ss[j] for j in range(k + 1))
    Ct = sum(eps ** j * Cs[j] for j in range(k)) + eps ** k * sp.Function("Cf")(z, tau)
    E2k = coeff_k(zforms(Yt, Ct, Ut, St, eps)[1], k)
    Uk_val = solve_lin(E2k, Uk_s)
    Bk = coeff_k(zforms(Yt, Ct, Ut.subs(Uk_s, Uk_val), St, eps)[3], k)
    Bk = tidy(Bk.doit())
    Cf = sp.Function("Cf")(z, tau)
    assert not Bk.has(Cf), "C_k must cancel from (B)"
    Wd = sp.diff(Wf, z)
    alpha = tidy(sp.diff(Bk, Wd))
    rest = tidy(Bk - alpha * Wd)
    assert not rest.has(Wf), "W = z Y_k must enter (B) only through its derivative"
    Wz = tidy(-rest / alpha)
    ak = (A1 if k == 1 else 0)
    Wk = integ(Wz) + ak
    Yk_val = tidy(Wk / z)
    Ys.append(Yk_val)
    Uk_final = tidy(Uk_val.subs({Wf: Wk}).doit())
    Us.append(Uk_final)
    # (E1) at order k gives 2 (z + 1) C_k' = known
    Ct = sum(eps ** j * Cs[j] for j in range(k)) + eps ** k * Cf
    Ut = sum(eps ** j * Us[j] for j in range(k + 1))
    E1k = tidy(coeff_k(zforms(sum(eps ** j * Ys[j] for j in range(k + 1)), Ct, Ut, St, eps)[0], k).doit())
    beta_c = sp.diff(E1k, sp.diff(Cf, z))
    rest = tidy(E1k - beta_c * sp.diff(Cf, z))
    assert not rest.has(Cf), "C_k enters E1 only through its derivative"
    Cz = tidy(-rest / beta_c)
    Cs.append(tidy(integ(Cz) + (B1 if k == 1 else 0)))
    print(f"order {k}: S_{k}, Y_{k}, U_{k}, C_{k} built", flush=True)

if mode == "css":
    report("S_1 = -(beta + beta')/(f z^2)", tidy(Ss[1] + (beta + sp.diff(beta, tau)) / (f * z ** 2)) == 0)
else:
    report("S_1 = -(beta + beta')/(f z^2)", tidy(Ss[1] + (beta + sp.diff(beta, tau)) / (f * z ** 2)) == 0)

# the truncation at K
trunc_K = K - 1 if mut == "drop" else K
Yh = sum(eps ** j * Ys[j] for j in range(K + 1))
Ch = sum(eps ** j * Cs[j] for j in range(K + 1))
Uh = sum(eps ** j * Us[j] for j in range(K + 1))
Sh = sum(eps ** j * Ss[j] for j in range(K + 1))
if mut == "drop":
    Yh -= eps ** K * Ys[K]
    Ch -= eps ** K * Cs[K]
if mut == "nodS":
    Sh -= eps ** K * Ss[K]
res = zforms(Yh, Ch, Uh, Sh, eps)
names = ["zE1", "zE2", "zA", "zB"]
Q0 = []
for nm, R in zip(names, res):
    R = sp.expand(R.doit())
    low = [tidy(R.coeff(eps, j)) for j in range(K + 1)]
    report(f"{nm}: coefficients of eps^0 .. eps^{K} vanish", all(c == 0 for c in low))
    lead = tidy(R.coeff(eps, K + 1))
    report(f"{nm}: coefficient of eps^{K + 1} is not zero", lead != 0)
    Q0.append(R.coeff(eps, K if mut == "lead" else K + 1))

# the physical fields and residuals
sub = prof


def num(e):
    return sp.lambdify((z, tau), e.subs(sub).doit(), "mpmath")


def phys_residuals(xv, tv, nv):
    """E1-E4 of model.rs for the fields built from the truncation, by sympy's own differentiation in (x, tau)."""
    e = 1 / sp.Integer(nv) if mut != "eps_n1" else 1 / sp.Integer(nv + 1)
    bt = beta.subs(sub).doit()
    zz = bt ** 2 * x ** 2 - 1
    ser = lambda L, lo=0: sum(e ** j * L[j] for j in range(len(L)))
    Yx = ser(Ys[:K + 1]).subs(sub).doit().subs(z, zz)
    Cx = ser(Cs[:K + 1]).subs(sub).doit().subs(z, zz)
    Ux = ser(Us[:K + 1]).subs(sub).doit().subs(z, zz)
    Sx = ser(Ss[:K + 1]).subs(sub).doit().subs(z, zz)
    if mut == "drop":
        Yx -= e ** K * Ys[K].subs(sub).doit().subs(z, zz)
        Cx -= e ** K * Cs[K].subs(sub).doit().subs(z, zz)
    if mut == "nodS":
        Sx -= e ** K * Ss[K].subs(sub).doit().subs(z, zz)
    w = sp.sqrt(zz)
    y = sp.sqrt(2) * x / w * Yx
    c = w * Cx
    u = Ux
    sg = sp.sqrt(2) * x ** 2 * Sx
    p = (sg + y) / 2
    m = (sg - y) / 2
    nn = sp.Integer(nv)
    b = 1 + u / (nn - 1)
    G = (nn - 1) * c * (b - 1)
    E1 = x * sp.diff(c, x) - G
    E2 = x * sp.diff(b, x) - b * (p ** 2 + m ** 2) + (nn - 1) * b * (b - 1)
    E3 = x * (x - c) * sp.diff(p, x) + x * sp.diff(p, tau) - G * p + c * p - nn / 2 * c * (p + m)
    E4 = x * (x + c) * sp.diff(m, x) + x * sp.diff(m, tau) + G * m - c * m + nn / 2 * c * (p + m)
    vals = [sp.N(E.subs({x: xv, tau: tv}), 40) for E in (E1, E2, E3, E4)]
    zv = sp.N(zz.subs({x: xv, tau: tv}), 40)
    return vals, zv, w.subs({x: xv, tau: tv}).evalf(40)


zres = [sp.lambdify((z, tau, eps), R.subs(sub).doit(), "mpmath") for R in res]
Q0f = [sp.lambdify((z, tau), q.subs(sub).doit(), "mpmath") for q in Q0]
ok_phys = True
for tv, xv in ((sp.Rational(3, 10), sp.Rational(11, 10)), (sp.Rational(17, 10), sp.Rational(9, 10))):
    bt = float(beta.subs(sub).doit().subs(tau, tv)) if mode != "css" else float(beta)
    if bt ** 2 * float(xv) ** 2 <= 1.2:
        xv = sp.Rational(int(2.0 / bt * 10), 10)
    for nv in (50, 400):
        vals, zv, wv = phys_residuals(xv, tv, nv)
        e = mp.mpf(1) / nv if mut != "eps_n1" else mp.mpf(1) / (nv + 1)
        zr = [fn(mp.mpf(str(zv)), mp.mpf(str(sp.N(tv, 40))), e) for fn in zres]
        n_ = mp.mpf(nv)
        xm = mp.mpf(str(sp.N(xv, 40)))
        wm = mp.mpf(str(wv))
        pred = [wm * zr[0], n_ * zr[1] / (n_ - 1), None, mp.sqrt(2) * xm * zr[3]]
        # E3 - E4 and E3 + E4 against (A) and (B)
        a_phys = mp.mpf(str(vals[2])) - mp.mpf(str(vals[3]))
        b_phys = mp.mpf(str(vals[2])) + mp.mpf(str(vals[3]))
        pa = mp.sqrt(2) * xm ** 2 / wm * n_ * zr[2]
        checks = [("E1 = w zE1", mp.mpf(str(vals[0])), pred[0]), ("E2 = n zE2/(n-1)", mp.mpf(str(vals[1])), pred[1]),
                  ("E3 - E4 = (sqrt2 x^2/w) n zA", a_phys, pa), ("E3 + E4 = sqrt2 x zB", b_phys, pred[3])]
        for nm, ph, zf in checks:
            good = abs(ph - zf) <= mp.mpf(10) ** -25 * (abs(ph) + abs(zf) + mp.mpf(10) ** -30) or abs(ph - zf) <= 1e-25 * max(abs(ph), abs(zf))
            if not good:
                ok_phys = False
                print(f"   {nm} at tau = {tv}, x = {xv}, n = {nv}: physical {mp.nstr(ph, 12)}, z-form {mp.nstr(zf, 12)}")
report("physical E1-E4 of the truncation equal the z-form residuals (factors of DSS/ZEqChange.lean)", ok_phys)

# decay: n^(K+1) zE -> Q.coeff 0
ok_dec = True
for tv, zv in ((sp.Rational(3, 10), mp.mpf(2)), (sp.Rational(17, 10), mp.mpf(5) / 2)):
    for fn, q0, nm in zip(zres, Q0f, names):
        tvm = mp.mpf(str(sp.N(tv, 40)))
        target = q0(zv, tvm)
        order = K + 1 if mut != "order" else K + 2
        vals = [fn(zv, tvm, mp.mpf(1) / nv) * mp.mpf(nv) ** order for nv in (1000, 10000)]
        rel = abs(vals[1] - target) / (abs(target) + mp.mpf(10) ** -30)
        if not (rel < 0.01):
            ok_dec = False
            print(f"   {nm} at tau = {tv}, z = {zv}: n^{order} res = {mp.nstr(vals[1], 8)}, expected {mp.nstr(target, 8)}")
report(f"n^(K+1) times each z-form residual -> the coefficient of eps^(K+1) (K = {K})", ok_dec)
finish()
