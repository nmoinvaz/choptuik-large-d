#!/usr/bin/env python3
"""mode_energy_check.py: the energy estimate for the one-period evolution (hypothesis (HF) of proof/A_all_modes_smooth.md; #361, P13). The checks behind
proof/A_all_modes_energy.md. No state files are needed; the one input of `number` is data/cone_range.csv (certified boxes of sup|c|).

    mode_energy_check.py forms [--mutate=dim|sign]      sympy: the equations of A_all_modes_smooth.md 1 in the variables Pi = Y, Psi = e x Z are the divergence form
                                                        Pi_t + x Pi_x + Pi = x^-n (x^n c Psi)_x, Psi_t + x Psi_x + Psi = (c Pi)_x (e = 1/n); the energy identity with
                                                        its boundary term; the commutators [d, x d/dx] = d, [d*, x d/dx] = d* (--mutate=dim: n + 1 in d*, exit 1;
                                                        --mutate=sign: the scaling term with the other sign, exit 1)
    mode_energy_check.py closure [--kmax=4] [--mutate=odd]           sympy, n symbolic: P_k(a f) = sum_i a_{k,i} P_i f with analytic multipliers a_{k,i} (no pole at x = 0),
                                                        a_{k,k-1} = +-k a'; the level-k equations have the coefficient (k+1) c_x on the other field
    mode_energy_check.py rate [--n=5] [--mutate=dim|sign|smallX|smallk]
                                                        exact rational arithmetic, planted c(x, tau) < X: the rate d/dtau of the top-order energy of high-degree
                                                        polynomial fields, k = 0 to 8, against the bound of step 3 (smallX: X below max c, the flux has the wrong
                                                        sign; smallk: the final inequality with k below k1)
    mode_energy_check.py number [--csv=data/mode_energy.csv] [--mutate=bigm]   python-flint, outward rounded: sup|E| from sup|c| (Schwarz-Pick), max|c_x|, k1(D) at several D
    mode_energy_check.py all [--csv=CSV]                everything, and the mutations with their exit codes

Exact Fractions only (no np.longdouble). Needs sympy and python-flint."""
import csv
import math
import os
import subprocess
import sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
KW = {a[2:].split("=")[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = KW.get("mutate", "")
BAD = []


def say(*a): print(*a, flush=True)


def check(name, ok, detail=""):
    if not ok: BAD.append(name)
    say(f"  [{'ok' if ok else 'FAIL'}] {name} {detail}")


# ---- forms -------------------------------------------------------------------------------------------------------------------------------

def cmd_forms():
    import sympy as sp
    t, x, n = sp.symbols("t x n", positive=True); e = 1 / n
    Y, Z, c = (sp.Function(s)(t, x) for s in "YZc")
    # the equations of A_all_modes_smooth.md 1 in x, u = e x^2: 2u d_u = x d_x, 2 e u (cZ)_u = e x (cZ)_x, 2 (cY)_u = (cY)_x / (e x)
    Yt = -x * Y.diff(x) - Y + (1 + e) * c * Z + e * x * (c * Z).diff(x)
    Zt = -x * Z.diff(x) - 2 * Z + (c * Y).diff(x) / (e * x)
    Pi, Ps = Y, e * x * Z
    nn = n + 1 if MUT == "dim" else n
    Pit = -x * Pi.diff(x) - Pi + x ** -nn * (x ** nn * c * Ps).diff(x)
    Pst = -x * Ps.diff(x) - Ps + (c * Pi).diff(x)
    r1 = sp.simplify(sp.expand(Pit - Yt)); r2 = sp.simplify(sp.expand(Pst - e * x * Zt))
    check("Pi_t = Y_t: Y eq is  Pi_t + x Pi_x + Pi = x^-n (x^n c Psi)_x  (sympy, n symbolic)", r1 == 0, f"residual {r1}")
    check("Psi_t = e x Z_t: Z eq is  Psi_t + x Psi_x + Psi = (c Pi)_x", r2 == 0, f"residual {r2}")
    A, B, cc = (sp.Function(s)(x) for s in ("A", "B", "c"))
    # k even: Pi_k S-type, Psi_k V-type.  d f = f', d* g = -g' - n g / x.  Level-k equations: A_t = -c d*B, B_t = c dA
    ds = lambda g: -g.diff(x) - n * g / x
    dd = lambda g: g.diff(x)
    ev = x ** n * (A * (-cc * ds(B)) + B * (cc * dd(A)))
    want = (cc * x ** n * A * B).diff(x) - cc.diff(x) * x ** n * A * B
    check("k even: x^n [A (-c d*B) + B (c dA)] = (c x^n A B)_x - c_x x^n A B  (the energy integrand, boundary term c X^n A B)", sp.simplify(ev - want) == 0)
    ev = x ** n * (A * (-cc * dd(B)) + B * (cc * ds(A)))
    want = -(cc * x ** n * A * B).diff(x) + cc.diff(x) * x ** n * A * B
    check("k odd: x^n [A (-c dB) + B (c d*A)] = -(c x^n A B)_x + c_x x^n A B  (boundary term -c X^n A B)", sp.simplify(ev - want) == 0)
    g = sp.Function("g")(x)
    sg = -1 if MUT == "sign" else 1
    tr = x ** n * (-x * (A * A / 2).diff(x))
    wt = -(x ** (n + 1) * A * A / 2).diff(x) + sg * (n + 1) / 2 * x ** n * A * A
    check("transport term: -x x^n (A^2/2)_x = -(x^(n+1) A^2/2)_x + (n+1)/2 x^n A^2  (weight (n+1)/2, outflow flux at X)", sp.simplify(tr - wt) == 0)
    c1 = sp.simplify(dd(x * g.diff(x)) - x * dd(g).diff(x) - dd(g))
    c2 = sp.simplify(ds(x * g.diff(x)) - x * ds(g).diff(x) - sg * ds(g))
    check("[d, x d/dx] = d  and  [d*, x d/dx] = d*  (each of the k factors gives -1 at top order: the rate -k)", c1 == 0 and c2 == 0, f"residuals {c1}, {c2}")
    bx, Xs = sp.symbols("b X", positive=True)
    flux = -Xs ** (n + 1) / 2 * (A ** 2 + B ** 2) + sp.Symbol("s") * Xs ** n * sp.Symbol("c0") * A * B
    check("flux at X: X (a^2 + b^2) - 2 |c| |a b| >= 0 iff X >= |c| (so the boundary term has the good sign)", sp.simplify(sp.Matrix([[Xs, -sp.Symbol("c0")], [-sp.Symbol("c0"), Xs]]).det() - (Xs ** 2 - sp.Symbol("c0") ** 2)) == 0)


# ---- closure -----------------------------------------------------------------------------------------------------------------------------

def cmd_closure():
    import sympy as sp
    kmax = int(KW.get("kmax", 4))
    x, n = sp.symbols("x n", positive=True)
    ds = lambda g: -g.diff(x) - n * g / x
    dd = lambda g: g.diff(x)

    def P(k, g, start):                      # start 'S': d first; 'V': d* first
        ops = [dd, ds] if start == "S" else [ds, dd]
        for i in range(k): g = ops[i % 2](g)
        return g

    f = sp.Function("f")(x)

    def closure(expr, k, kind):             # expr linear in f; write it as sum_{i<=k} a_i P_i^kind f
        F = sp.symbols(f"F0:{k + 2}")
        def lin(e):
            e = sp.expand(e)
            for i in range(k + 1, 0, -1): e = e.subs(f.diff(x, i), F[i])
            return sp.expand(e.subs(f, F[0]))
        a = {}; rest = lin(expr)
        for i in range(k + 1, -1, -1):
            pi = lin(P(i, f, kind)); top = pi.coeff(F[i])
            if i == k + 1 and rest.coeff(F[i]) == 0: continue
            a[i] = sp.simplify(rest.coeff(F[i]) / top); rest = sp.expand(rest - a[i] * pi)
        assert sp.simplify(rest) == 0, rest
        return a

    cf = sp.Function("c")(x)
    cs = sp.symbols("c2 c4 c6 c8 c10"); cev = 1 + sum(cs[j] * x ** (2 * j + 2) for j in range(5)) + (cs[4] * x if MUT == "odd" else 0)           # an even analytic multiplier (--mutate=odd: not even)
    aod = x * (1 + sum(cs[j] * x ** (2 * j + 2) for j in range(5)))                                         # an odd one
    for k in range(1, kmax + 1):
        for kind in ("S", "V"):
            a = closure(P(k, cf * f, kind), k, kind)
            top = a[k]; sub = a[k - 1]
            sgn = (-1) ** (k - 1) if kind == "S" else (-1) ** k
            check(f"k = {k}, base {kind}: P_k(c f) = c P_k f + a_(k,k-1) P_(k-1) f + ..., a_(k,k-1) = {'(-1)^(k-1)' if kind == 'S' else '(-1)^k'} k c'", sp.simplify(top - cf) == 0 and sp.simplify(sub - sgn * k * cf.diff(x)) == 0, f"a_k-1 = {sp.simplify(sub)}")
            reg = True
            for i, ai in a.items():
                num, den = sp.fraction(sp.cancel(sp.together(ai.subs(cf, cev).doit())))
                reg = reg and not den.has(x)
            check(f"k = {k}, base {kind}, c even analytic (1 + c2 x^2 + ...): every a_(k,i) is a polynomial in x, n (no pole at x = 0)", reg)
            a = closure(P(k, aod * f, kind if k % 2 == 0 else kind) if False else P(k, aod * f, "V" if kind == "S" else "S"), k, kind) if False else None
        # an odd multiplier changes the type: P^S_k (a g) with g V-type is  sum a_i P^V_i g
        a = closure(P(k, aod * f, "S"), k, "V")
        reg = True
        for i, ai in a.items():
            num, den = sp.fraction(sp.cancel(sp.together(ai)))
            reg = reg and not den.has(x)
        check(f"k = {k}: odd analytic multiplier a = x (1 + ...): P^S_k (a g) = sum a_i P^V_i g with a_i analytic, a_k = (-1)^k a", reg and sp.simplify(a[k] - (-1) ** k * aod) == 0)
        # the level-k equations
        psi = f
        a = closure(P(k, -ds(cf * psi), "S"), k + 1, "V")
        ok = sp.simplify(a[k + 1] + cf) == 0 and sp.simplify(a[k] - (-1) ** k * (k + 1) * cf.diff(x)) == 0
        check(f"k = {k}: P^S_k(-d*(c Psi)) = -c P^V_(k+1) Psi + (-1)^k (k+1) c' P^V_k Psi + lower", ok, f"coefficients {sp.simplify(a[k + 1])}, {sp.simplify(a[k])}")
        a = closure(P(k, dd(cf * psi), "V"), k + 1, "S")
        ok = sp.simplify(a[k + 1] - cf) == 0 and sp.simplify(a[k] - (-1) ** k * (k + 1) * cf.diff(x)) == 0
        check(f"k = {k}: P^V_k(d(c Pi)) = c P^S_(k+1) Pi + (-1)^k (k+1) c' P^S_k Pi + lower", ok, f"coefficients {sp.simplify(a[k + 1])}, {sp.simplify(a[k])}")


# ---- rate: exact Rayleigh quotients --------------------------------------------------------------------------------------------------

class Poly:
    """polynomial in s = x^2 with Fraction coefficients, as a list"""
    pass


def padd(a, b):
    m = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(m)]
def pscale(a, c): return [c * v for v in a]
def pmul(a, b):
    r = [Fr(0)] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        if u:
            for j, v in enumerate(b): r[i + j] += u * v
    return r
def pder(a): return [i * a[i] for i in range(1, len(a))] or [Fr(0)]
def pmulx(a): return [Fr(0)] + list(a)                              # s * a


# S-type field = F(s) for Pi = F; V-type field = x G(s), stored as G.  d: S -> V, G = 2 F_s;  d*: V -> S, F = -2 s G_s - (n+1) G
def op_d(F, n): return pscale(pder(F), 2)
def op_ds(G, n, dimshift=0): return padd(pscale(pmulx(pder(G)), -2), pscale(G, -(n + 1 + dimshift)))


def level(F, G, k, n, dimshift=0):
    """(Pi_k, Psi_k) for Pi = F (S-type), Psi = x G (V-type): P^S_k Pi and P^V_k Psi"""
    A, B = F, G
    for i in range(k):
        A = op_d(A, n) if i % 2 == 0 else op_ds(A, n, dimshift)
        B = op_ds(B, n, dimshift) if i % 2 == 0 else op_d(B, n)
    return A, B


def norm2(A, kind, n, X):
    """int A^2 x^n dx (S-type A(s)) or int (x A)^2 x^n dx (V-type), over [0, X]; exact"""
    off = n + 1 if kind == "S" else n + 3
    tot = Fr(0)
    for i, u in enumerate(A):
        if u:
            for j, v in enumerate(A): tot += u * v * Fr(X) ** (off + 2 * (i + j)) / (off + 2 * (i + j))
    return tot


def inner(A, B, kind, n, X):
    off = n + 1 if kind == "S" else n + 3
    tot = Fr(0)
    for i, u in enumerate(A):
        if u:
            for j, v in enumerate(B): tot += u * v * Fr(X) ** (off + 2 * (i + j)) / (off + 2 * (i + j))
    return tot


def rhs(F, G, c, n, sg=1, dimshift=0):
    """F_t = -(2 s F_s + F) + 2 s (cG)_s + (n+1) c G,  G_t = -(2 s G_s + 2 G) + 2 (cF)_s   (sg = -1: the scaling term with the wrong sign)"""
    cG = pmul(c, G); cF = pmul(c, F)
    Ft = padd(pscale(padd(pscale(pmulx(pder(F)), 2), F), -sg), padd(pscale(pmulx(pder(cG)), 2), pscale(cG, n + 1 + dimshift)))
    Gt = padd(pscale(padd(pscale(pmulx(pder(G)), 2), pscale(G, 2)), -sg), pscale(pder(cF), 2))
    return Ft, Gt


def jacobi_shifted(p, beta):
    """P_p^{(0, beta)}(2u - 1) as a polynomial in u = s / X^2 with Fraction coefficients (orthogonal for u^beta on [0, 1])"""
    def binom(a, b):
        r = Fr(1)
        for i in range(b): r = r * (a - i) / (i + 1)
        return r
    res = [Fr(0)]
    for s in range(p + 1):
        term = [Fr(1)]
        for _ in range(s): term = pmul(term, [Fr(-1), Fr(1)])             # (u - 1)^s
        for _ in range(p - s): term = pmul(term, [Fr(0), Fr(1)])         # u^(p-s)
        res = padd(res, pscale(term, binom(p, p - s) * binom(p + beta, s)))
    return res


def rescale(a, X):                                                         # polynomial in u = s / X^2  ->  in s
    return [v / Fr(X) ** (2 * i) for i, v in enumerate(a)]


def cheb(q):
    """T_q(y) as a polynomial in y"""
    a, b = [Fr(1)], [Fr(0), Fr(1)]
    if q == 0: return a
    for _ in range(q - 1): a, b = b, padd(pscale(pmul([Fr(0), Fr(1)], b), 2), pscale(a, -1))
    return b


def compose_affine(a, s0, R):
    """a(y) with y = (s - s0) / R, as a polynomial in s"""
    out = [Fr(0)]; yp = [Fr(1)]
    for v in a:
        out = padd(out, pscale(yp, v)); yp = pmul(yp, [-Fr(s0) / R, 1 / R])
    return out


def packet(M, q, s0, R, sign, n):
    """Pi = F(s) = (1 - y^2)^(2M) T_q(y), y = (s - s0)/R; Psi = x G with G = sign F rho(s), rho the Taylor polynomial of 1/sqrt(s) at s0 (s0 a rational square), so Psi ~ sign Pi"""
    y = compose_affine([Fr(0), Fr(1)], s0, R)
    g = [Fr(1)]
    for _ in range(2 * M): g = pmul(g, padd([Fr(1)], pscale(pmul(y, y), -1)))
    F = pmul(g, compose_affine(cheb(q), s0, R))
    r0 = Fr(math.isqrt(s0.numerator), math.isqrt(s0.denominator)); assert r0 * r0 == s0
    coef = [Fr(1)]; d = [-Fr(1), Fr(1) / s0]                               # 1/sqrt(s) = s0^-1/2 (1 + (s - s0)/s0)^(-1/2)
    rho = [Fr(0)]; t = [Fr(1)]; binom = Fr(1)
    for j in range(8):
        rho = padd(rho, pscale(t, binom / r0)); t = pmul(t, [-Fr(1), Fr(1) / s0]); binom = binom * (Fr(-1, 2) - j) / (j + 1) * (-1)
    G = pscale(pmul(F, rho), sign)
    return F, G


def cmd_rate():
    n = int(KW.get("n", 5)); X = Fr(3, 2); sg = -1 if MUT == "sign" else 1; dimshift = 1 if MUT == "dim" else 0
    if MUT == "smallX": X = Fr(1, 1) + Fr(1, 10)
    c = [Fr(11, 10), Fr(1, 10), Fr(-1, 40)]                                    # planted c(s) = 1.1 + 0.1 s - 0.025 s^2, s = x^2
    cmax = max(sum(c[i] * Fr(s, 100) ** i for i in range(3)) for s in range(0, 226))
    mx = max(abs(2 * Fr(xs, 100) * (c[1] + 2 * c[2] * Fr(xs, 100) ** 2)) for xs in range(0, 151))
    say(f"  planted c = {float(c[0])} + {float(c[1])} x^2 + {float(c[2])} x^4, max c = {float(cmax):.4f} on [0, 1.5], max|c_x| = {float(mx):.4f}, X = {float(X)}, n = {n}")
    check("planted speed: max c < X", cmax < X, f"{float(cmax):.4f} vs X = {float(X)}")
    kmax = int(KW.get("kmax", 8)); Q = [int(v) for v in KW.get("q", "8,16,32").split(",")]; M = int(KW.get("M", 8))
    s0 = Fr(9, 16); R = Fr(17, 10)
    for k in range(0, kmax + 1):
        beta = (n + 1) / 2 - (k + 1) + (k + 0.5) * float(mx)
        out = []
        for q in Q:
            best = -1e9
            for sign in (1, -1):
                F, G = packet(M, q, s0, R, sign, n)
                Ft, Gt = rhs(F, G, c, n, sg, dimshift)
                A, B = level(F, G, k, n); At, Bt = level(Ft, Gt, k, n)
                ka, kb = ("S", "V") if k % 2 == 0 else ("V", "S")
                nw = norm2(A, ka, n, X) + norm2(B, kb, n, X)
                dw = inner(A, At, ka, n, X) + inner(B, Bt, kb, n, X)
                best = max(best, float(dw / nw))
            out.append(best)
        say(f"    k = {k}: beta_k = (n+1)/2 - (k+1) + (k + 1/2) max|c_x| = {beta:8.4f};  top-order rate, packets q = {Q}: " + ", ".join(f"{v:8.4f}" for v in out))
        check(f"k = {k}: rate {out[-1]:.3f} at q = {Q[-1]} is at most the bound {beta:.3f} (+ 0.10 for the lower-order terms)", out[-1] <= beta + 0.10)
        if k <= 2: check(f"k = {k}: and within 0.2 of it (the packets nearly reach the bound, so the coefficient k + 1/2 is not slack)", out[-1] >= beta - 0.2)
    k1 = math.floor(((n + 1) / 2 - 1 + 0.5 * float(mx) + 0.1) / (1 - float(mx))) + 1
    ksel = 1 if MUT == "smallk" else k1
    bk = (n + 1) / 2 - (ksel + 1) + (ksel + 0.5) * float(mx)
    check(f"final inequality beta_k < -0.1 at k = {ksel} (k1 = {k1} for n = {n})", bk < -0.1, f"beta = {bk:.3f}")


# ---- number: max |c_x| from sup |c| --------------------------------------------------------------------------------------------------

DS = ("1113.111111", "1114", "1500", "2002", "4004", "10000", "100000")


def cmd_number():
    from flint import arb, ctx
    ctx.prec = 200
    box = {}
    with open(os.path.join(HERE, "data", "cone_range.csv")) as h:
        for r in csv.DictReader(h): box[(r["box"], r["end"])] = r
    nodes = list(csv.DictReader(open(os.path.join(HERE, "data", "cone_range_nodes.csv"))))
    nY = max(float(r["Y_norm"]) for r in nodes); nZ = max(float(r["Z_norm"]) for r in nodes); nE = max(float(r["E_norm"]) for r in nodes)
    X = arb(16) / 10; rho = arb(41) / 1024; m = arb("1.5376") if MUT != "bigm" else arb(60)
    for b in ("1", "2"): check(f"box {b}: m = 1.5376 is at least the certified m_upper {box[(b, 'all')]['m_upper']}", m >= arb(box[(b, "all")]["m_upper"]))
    up = lambda a: float(a.upper())
    rows = []
    for Ds in DS:
        D = arb(Ds); n = D - 2; e = 1 / n                         # e is rounded outward below: the upper end is used
        s = e * X * X; A = m.log()
        B = 4 * A * rho ** 3 / ((rho * rho - s * s) * (rho - s) ** 2)               # sup |E| on |u| <= s: E = 2 g_u, g = log c, Re g <= log m, g(0) = 0 (Schwarz-Pick)
        mx = e * X * m * B
        ef, sf, mxf, nf, rf = up(e), up(s), up(mx), float(n.mid()), float(rho.mid())
        # the nonlocal top-order constant (A_all_modes_energy.md 4), from the nodes' norms (certified at the nodes only)
        k0 = math.ceil((nf + 5) / 2); q = (nf - 1) / ((nf + 1) / 2 + k0); Jc = ef * 1.6 ** 2 / (k0 + 2 - (nf + 1) / 2)
        PsiB = ef * 1.6 * nZ; PiB = nY
        dPsi = (1 + ef) * nZ + 2 * sf * nZ / (rf - sf) * ef; dPi = 2 * ef * 1.6 * nY / (rf - sf)
        a1 = ef * 1.6 * 1.5376 * PsiB + Jc * (1.5376 * dPsi + mxf * PsiB); a2 = ef * 1.6 * 1.5376 * PiB + Jc * (1.5376 * dPi + mxf * PiB)
        e1 = ef / (1 - ef); R1 = e1 * sf * (0.5 * (nY ** 2 + sf * ef * nZ ** 2) + 2 * nE)
        b1 = (1 + e1 * sf * nE) * nY; b2 = (1 + e1 * sf * nE) * PsiB
        Cnl = q * math.hypot(a1, a2) * math.hypot(b1, b2) / (1 - q * R1)
        C0 = 0.5 * mxf + Cnl
        k1 = max(math.floor(((nf - 1) / 2 + C0 + 0.1) / (1 - mxf)) + 1, k0)
        bx = "1" if float(D.mid()) >= 2002 else "2"
        rows.append(dict(D=Ds, box=bx, n=round(nf, 6), e_up=ef, s_up=sf, supE_up=up(B), max_cx_up=mxf, one_minus_mx_low=float((1 - mx).lower()), R1_sup_nodes=R1, C_nl_nodes=Cnl, C0_nodes=C0, k1_nodes=k1,
                         sharp_k_note=(1004 if Ds == "2002" else "")))
        check(f"D {Ds}: max|c_x| <= {mxf:.5f} < 1", mxf < 1, f"sup|E| <= {up(B):.2f} on |u| <= {sf:.3e}; k1 = {k1}")
    return rows, (nY, nZ, nE)


def cmd_number_csv():
    rows, nn = cmd_number()
    say(f"  node norms (certified at the 190 nodes, not between): max |Y| {nn[0]:.2f}, |Z| {nn[1]:.2f}, |E| {nn[2]:.2f}")
    if "csv" in KW:
        with open(KW["csv"], "w", newline="") as h:
            w = csv.DictWriter(h, list(rows[0])); w.writeheader(); [w.writerow(r) for r in rows]
        say("wrote", KW["csv"])


def cmd_all():
    me = os.path.abspath(__file__)
    cmd_forms(); cmd_closure(); cmd_rate(); cmd_number_csv()
    ctl = [(["forms", "--mutate=dim"], 1), (["closure", "--kmax=2", "--mutate=odd"], 1), (["number", "--mutate=bigm"], 1), (["forms", "--mutate=sign"], 1), (["rate", "--mutate=dim"], 1), (["rate", "--mutate=sign"], 1), (["rate", "--mutate=smallX"], 1), (["rate", "--mutate=smallk"], 1)]
    for a, want in ctl:
        got = subprocess.run([sys.executable, me] + a, capture_output=True, text=True).returncode
        check(f"control {' '.join(a)}: exit {got}, wanted {want}", got == want)
    return 1 if BAD else 0


def main():
    cmd = ARGS[0]
    if cmd == "forms": cmd_forms()
    elif cmd == "closure": cmd_closure()
    elif cmd == "rate": cmd_rate()
    elif cmd == "number": cmd_number_csv()
    elif cmd == "all": return cmd_all()
    return 1 if BAD else 0


if __name__ == "__main__": sys.exit(main())
