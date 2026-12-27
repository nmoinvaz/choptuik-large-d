#!/usr/bin/env python3
"""mode_scalar.py: modes of scalar type (coupled gravity and field) on the echoing solution (#1335, proof/A_all_modes_scalar.md).

Regge-Wheeler gauge, fields H1, H2, K and chi (the field's perturbation times sqrt(kappa)); H0 = H2 + (q - 1) K from the traceless equation (l >= 2). The equations are those of
notes/SCALAR_MODES_EQS.md (solver/inner_pert/scalar_modes_eqs.py, `coeffs`), taken as sympy expressions in (t, r) and evaluated in the self-similar variables tau = -ln(-t), x = r/(-t) on the
background's own series: every coefficient is a series in x^2 and harmonics of omega tau (class Ser), so no equation is retyped here. A mode e^(lam tau) has K, H2, chi = x^l (series in x^2)
and H1 = x^(l+1) (series). With d_t = e^tau (d_tau + x d_x + w) (w = the number of e^tau factors already in front) and d_r = e^tau d_x, the equations E_r,th, E_t,th (rows j = 0..J), E_t,r and the field
equation (rows j = 1..J+1) are a quadratic pencil in lam; the rows of E_t,r and W at j = 0 are dependent on the others (at j = 0 the two constraints agree) and rows J+1 close the truncation. The
Hamiltonian constraint, E_rr and the trace of E_th,th are not solved for and are evaluated on every eigenvector.

    mode_scalar.py bgcheck STATE [--J= --M=]                    the background equations (tt, tr, rr, th th, field) on a stored state, and the normalization k of the field against conv.py's Y
    mode_scalar.py flat [--mutate=...]                          flat background: the rates -l - k of the test field and of the gravitational wave
    mode_scalar.py translation L D --states=DIR                 l = 1: the closed form of the translation against the equations, and lam = 1 from the pencil
    mode_scalar.py modes L D --states=DIR [--parity=even|odd|both --J= --M= --csv=FILE]
    mode_scalar.py resid L D --states=DIR                       an eigenvector put into the covariant equations at points of the disc
States: DIR/<solution>_<D>.npz as in mode_tensor.py. Float64 only; no 80-bit longdouble."""
import os
import sys
import time

import numpy as np

mutate = None
for v in list(sys.argv[1:]):
    if v.startswith("--mutate="): mutate = v[9:]; sys.argv.remove(v)
assert mutate in (None, "coupling", "gauge", "angular", "mass"), mutate
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "inner_pert"))
import mode_tensor as mt  # noqa: E402

kw = mt.kw
say = mt.say
NG = 256


# ------------------------------------------------------------------------------------------------ 1. series in x^2 and harmonics
class Ctx:
    """J + 1 powers, harmonics |m| <= H, frequency w, and the scale Lam = rho / e of the stored coefficients: f = sum b_(j, m) x^(p + 2j) e^(i m w tau), stored as b Lam^j"""
    J = 0
    H = 48
    w = 1.0
    Lam = 1.0


class Ser:
    def __init__(s, p, a):
        s.p, s.a = p, a

    @staticmethod
    def const(v, p=0):
        a = np.zeros((Ctx.J + 1, 2 * Ctx.H + 1), complex); a[0, Ctx.H] = v; return Ser(p, a)

    def grid(s):
        g = np.zeros((s.a.shape[0], NG), complex); g[:, np.arange(-Ctx.H, Ctx.H + 1) % NG] = s.a; return np.fft.ifft(g, axis=1) * NG

    @staticmethod
    def fromgrid(p, g):
        c = np.fft.fft(g, axis=1)[:, np.arange(-Ctx.H, Ctx.H + 1) % NG] / NG; return Ser(p, c)

    def shifted(s, k):
        """the same function written from the power p - 2k: coefficient j moves to j + k, scaled by Lam^k"""
        a = np.zeros_like(s.a)
        if k >= 0: a[k:] = s.a[:s.a.shape[0] - k] * Ctx.Lam ** k
        else: a[:k] = s.a[-k:] / Ctx.Lam ** (-k)
        return Ser(s.p - 2 * k, a)

    def __add__(s, o):
        if not isinstance(o, Ser): o = Ser.const(o)
        if not np.any(o.a): return s
        if not np.any(s.a): return o
        k = o.p - s.p
        assert abs(k - round(k)) < 1e-12 and round(k) % 2 == 0, (s.p, o.p)
        k = int(round(k)) // 2
        if k >= 0: return Ser(s.p, s.a + o.shifted(k).a)
        return Ser(o.p, s.shifted(-k).a + o.a)

    __radd__ = __add__

    def __neg__(s): return Ser(s.p, -s.a)
    def __sub__(s, o): return s + (-o if isinstance(o, Ser) else -o)
    def __rsub__(s, o): return (-s) + o

    def __mul__(s, o):
        if not isinstance(o, Ser): return Ser(s.p, s.a * o)
        if not np.any(s.a) or not np.any(o.a): return Ser(s.p + o.p, np.zeros_like(s.a))
        f, g = s.grid(), o.grid(); out = np.zeros_like(f)
        for k in range(f.shape[0]): out[k:] += f[k][None, :] * g[:f.shape[0] - k]
        return Ser.fromgrid(s.p + o.p, out)

    __rmul__ = __mul__

    def inv(s):
        """1 / s, for a series whose leading coefficient is a constant"""
        a0 = s.a[0, Ctx.H]; assert abs(a0) > 0 and np.abs(np.delete(s.a[0], Ctx.H)).max() < 1e-12 * abs(a0), "leading coefficient not constant"
        f = s.grid() / a0; g = np.zeros_like(f); g[0] = 1
        for j in range(1, f.shape[0]): g[j] = -sum(f[k] * g[j - k] for k in range(1, j + 1))
        r = Ser.fromgrid(-s.p, g); r.a = r.a / a0; return r

    def sqrt(s):
        """the square root of a series with leading coefficient 1 and p = 0"""
        f = s.grid(); g = np.zeros_like(f); g[0] = 1
        for j in range(1, f.shape[0]): g[j] = (f[j] - sum(g[k] * g[j - k] for k in range(1, j))) / 2
        return Ser.fromgrid(0, g)

    def __truediv__(s, o): return s * (o.inv() if isinstance(o, Ser) else 1.0 / o)
    def __rtruediv__(s, o): return s.inv() * o

    def __pow__(s, k):
        assert isinstance(k, int)
        if k < 0: return (s.inv()) ** (-k)
        r = Ser.const(1.0)
        for _ in range(k): r = r * s
        return r

    # the three derivative operators of the self-similar variables
    def xdx(s):
        pw = s.p + 2 * np.arange(s.a.shape[0]); return Ser(s.p, s.a * pw[:, None])

    def dx(s):
        pw = s.p + 2 * np.arange(s.a.shape[0]); return Ser(s.p - 1, s.a * pw[:, None])

    def dt(s, w):
        """d_tau + x d_x + w on a periodic function"""
        pw = s.p + 2 * np.arange(s.a.shape[0]); m = np.arange(-Ctx.H, Ctx.H + 1)
        return Ser(s.p, s.a * (pw[:, None] + 1j * m[None, :] * Ctx.w + w))


def dsym(f, a, b, w0=0):
    """d_t^a d_r^b f in the weight rule: d_r first (no extra weight), then each d_t adds the current number of e^tau factors"""
    for _ in range(b): f = f.dx()
    w = b
    for _ in range(a): f = f.dt(w); w += 1
    return f


# ------------------------------------------------------------------------------------------------ 2. background as series
class Back:
    """alpha, a, phi0's derivatives as series in x^2 (self-similar variables, e^tau factors removed), from a stored state, or the flat one"""

    def __init__(s, bg=None, kbar=1.0, J=None, flat=False, e=0.0, w=1.0):
        s.flat = flat
        if flat:
            Ctx.J = J; Ctx.w = w; Ctx.H = 48; Ctx.Lam = 0.05 / e; s.e = e; s.n = np.inf if not e else 1 / e
            one = Ser.const(1.0); zero = Ser(0, np.zeros_like(one.a)); s.c, s.a, s.al = one, one, one; s.pt, s.pr = zero, Ser(1, np.zeros_like(one.a)); s.kbar = kbar; return
        e = bg.e; assert e, "D = inf is not supported here: the block is built at finite D"
        s.e, s.n, s.kbar = e, 1 / e, kbar; e1 = e / (1 - e); rho = bg.rho
        Ctx.J = J if J is not None else bg.J; Ctx.w = bg.w; Ctx.H = bg.H; Ctx.Lam = rho / e
        pad = lambda arr: np.concatenate([arr[:Ctx.J + 1], np.zeros((max(0, Ctx.J + 1 - arr.shape[0]), arr.shape[1]))])[:Ctx.J + 1]
        cc, Ec, Yc, Zc = (pad(v) for v in (bg.cc, bg.Ec, bg.Yc, bg.Zc))
        s.c = Ser(0, cc.astype(complex))
        a2 = np.zeros_like(cc, dtype=complex); a2[0, Ctx.H] = 1; a2[1:] = e1 * rho * Ec[:-1]
        s.a = Ser(0, a2).sqrt(); s.al = s.c * s.a
        s.pt = s.c * Ser(0, Yc.astype(complex)) * (1 / kbar)
        s.pr = Ser(1, (e * Zc).astype(complex)) * (1 / kbar)

    def syms(s):
        """values of the symbols f_(a)(b) used by the coefficient expressions"""
        v = {}
        for nm, f in (("al", s.al), ("a", s.a)):
            for a_, b_ in ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)): v[f"{nm}_{a_}{b_}"] = dsym(f, a_, b_)
        z = Ser(0, np.zeros_like(s.c.a)); v["ph_10"], v["ph_01"] = s.pt, s.pr
        v["ph_20"] = s.pt.dt(1); v["ph_11"] = s.pr.dt(1); v["ph_11b"] = s.pt.dx(); v["ph_02"] = s.pr.dx()
        return v


# ------------------------------------------------------------------------------------------------ 3. the equations as terms
_EQ = {}


def load_eqs():
    """the equations of scalar_modes_eqs.coeffs as sympy expressions in symbols: the background's f_ab (a t derivatives, b r derivatives) and the perturbation's P_field_ab"""
    if _EQ: return _EQ
    import sympy as sp
    argv, sys.argv = sys.argv, sys.argv[:1]
    import scalar_modes_eqs as se
    sys.argv = argv
    t, r = se.t, se.r
    c = se.coeffs(); sym = se.lin(se.RW, se.Yf)
    pert = {"H1": se.H1, "H2": se.H2, "K": se.K, "chi": se.chi}; back = {"al": se.al, "a": se.a, "ph": se.ph0}
    sv = {}

    def tosym(e):
        rep = {}
        for d in e.atoms(sp.Derivative):
            nm = str(d.expr.func); cnt = dict(d.variable_count)
            if nm in ("H0",): raise ValueError("H0 left")
            if nm in ("Y",): continue
            a_, b_ = int(cnt.get(t, 0)), int(cnt.get(r, 0))
            rep[d] = sp.Symbol(("P_" if nm in pert else "") + f"{nm}_{a_}{b_}".replace("ph0", "ph"))
        e = e.xreplace(rep)
        rep = {f: sp.Symbol(("P_" if str(f.func) in pert else "") + f"{str(f.func).replace('ph0', 'ph')}_00") for f in e.atoms(sp.Function) if str(f.func) in list(pert) + ["al", "a", "ph0"]}
        return e.xreplace(rep).xreplace({r: sp.Symbol("r", positive=True)})
    _EQ.update(se=se, sp=sp, c=c, sym=sym, tosym=tosym, pert=pert)
    return _EQ


def equation_terms(name, s_extra=0.0):
    """name -> list of (field, a, b, expr) with expr the coefficient of d_t^a d_r^b field, for the equation `name` of coeffs with H0 = H2 + (q - 1 + s_extra) K"""
    Q = load_eqs(); sp, se = Q["sp"], Q["se"]
    base = Q["c"]["thth"] - se.q / 2 * Q["c"]["traceless"] if name == "thth1" else Q["c"][name]
    e = base.subs({se.H0: se.H2 + (se.q - 1 + s_extra) * se.K}).doit()
    e = sp.expand(Q["tosym"](e)); out = []
    ps = {}
    for fld in ("H1", "H2", "K", "chi"):
        for a_ in range(3):
            for b_ in range(3): ps[(fld, a_, b_)] = sp.Symbol(f"P_{fld}_{a_}{b_}")
    rest = e
    for (fld, a_, b_), S in ps.items():
        co = e.coeff(S)
        if co != 0: co = sp.simplify(sp.powdenest(co, force=True)); out.append((fld, a_, b_, co)); rest = rest - co * S
    rest = sp.simplify(rest)
    assert rest == 0, (name, rest)
    return out


def background_exprs():
    Q = load_eqs(); sp, se = Q["sp"], Q["se"]; res = {}
    sv = {sp.sin(se.th): sp.Rational(3, 5), sp.cos(se.th): sp.Rational(4, 5)}
    for k in ("tt", "tr", "rr", "F", "W", "tth", "rth", "thth"):
        e = Q["sym"][k][0]; e = sp.expand_trig(e).subs(sv); res[k] = sp.simplify(sp.powdenest(Q["tosym"](e), force=True))
    return res


_LAM = {}


def evalfun(expr, bsyms, q, L):
    """the sympy expression with the background's series for its f_ab symbols, r = x, and q, L, kappa = 1 numbers: a Ser"""
    sp = load_eqs()["sp"]
    syms = sorted(expr.free_symbols, key=str); names = [str(s) for s in syms]
    key = (str(expr),)
    fn = _LAM.get(key)
    if fn is None:
        fn = _LAM[key] = (names, sp.lambdify(syms, expr, modules=[{}, "math"], cse=True))
    names, f = fn
    x = Ser(1, np.zeros((Ctx.J + 1, 2 * Ctx.H + 1), complex)); x.a[0, Ctx.H] = 1
    vals = []
    for n in names:
        if n == "r": vals.append(x)
        elif n == "q": vals.append(q)
        elif n == "L": vals.append(L)
        elif n == "kappa": vals.append(1.0)
        else: vals.append(bsyms[n])
    r_ = f(*vals)
    return r_ if isinstance(r_, Ser) else Ser.const(r_)


# ------------------------------------------------------------------------------------------------ 4. the background check
def bg_residuals(bg, kbar, J, be=None):
    be = be or background_exprs(); B = Back(bg, kbar=kbar, J=J); bs = B.syms(); q = B.n - 1
    return {k: evalfun(ex, bs, q, 0.0) for k, ex in be.items()}, B


def bgcheck(path):
    """the background equations E_tt, E_tr, E_rr, E_fibre, W, E_th,th with phi0_t = c Y / k, phi0_r = e Z x / k (k = kbar, kappa = 1). E = G - T / k^2 is linear in 1 / k^2: k^2 from the tt component, then every component"""
    bg = mt.Bg(path); J = int(kw.get("J", 30)); be = background_exprs(); r1, B = bg_residuals(bg, 1.0, J, be); r2, _ = bg_residuals(bg, 2.0, J, be)
    out = {}; fit = {}
    for k in ("tt", "tr", "rr"):
        A = r1[k].a - (r1[k].a - r2[k].a) * (1 / (1 - 0.25)); Bk = (r1[k].a - r2[k].a) / (1 - 0.25)    # r(kb) = A + Bk / kb^2
        j = slice(0, J - 6); num = -np.vdot(Bk[j], A[j]).real; den = np.vdot(Bk[j], Bk[j]).real; fit[k] = den / num if num else np.nan    # k^2 = Bk . Bk / (-Bk . A)
    say("k^2 fitted from tt, tr, rr:", fit); bad = 0; H = bg.H; jj = slice(0, J - 6)
    r3, _ = bg_residuals(bg, np.sqrt(2.0), J, be)
    for k, v in r3.items():
        for lo, hi in ((0, 5), (0, 9), (0, 17)):
            cols = slice(H - hi, H + hi + 1); size = max(np.abs(r1[k].a[jj, cols]).max(), 1.0 if k in ("F", "W", "thth", "tth", "rth") else 1e-300); res = np.abs(v.a[jj, cols]).max()
            ok = res < (1e-6 if hi <= 9 else 1e-3) * size or k in ("tth", "rth"); bad += (not ok)
            say(f"  [{'ok' if ok else 'FAIL'}] k = sqrt 2, {k}: harmonics |m| <= {hi}, powers j <= {J - 7}: largest residual coefficient {res:.1e} (the terms: {size:.1e})")
    return int(bad > 0)


# ------------------------------------------------------------------------------------------------ 5. the pencil
KBAR = np.sqrt(2.0)
FIELDS = ("H1", "H2", "K", "chi")


def conv_matrix(c, s, jr, mr, jc, mc):
    """rows (jr, mr), columns (jc, mc): entry Lam^s c[j - j' - s, m - m'] when j - j' - s >= 0"""
    dj = jr[:, None] - jc[None, :] - s; dm = mr[:, None] - mc[None, :]; ok = (dj >= 0) & (dj < c.a.shape[0]) & (np.abs(dm) <= Ctx.H)
    return np.where(ok, c.a[np.clip(dj, 0, c.a.shape[0] - 1), np.clip(dm + Ctx.H, 0, 2 * Ctx.H)], 0) * Ctx.Lam ** s


class Sys:
    """the block system of one case (state, l, J, M, parity): unknown sets for H1, H2, K (harmonics of the class) and chi (the other class), and the blocks of every equation as polynomials in lam"""

    def __init__(s, B, l, J, M, parity, s_extra=0.0):
        s.B, s.l, s.J, s.M, s.parity = B, l, J, M, parity; s.q = B.n - 1; s.L = l * (l + s.q); s.bs = B.syms(); s.s_extra = s_extra
        mA, mB = mt.grid(M, parity), mt.grid(M, "even" if parity == "odd" else "odd"); s.mset = {"H1": mA, "H2": mA, "K": mA, "chi": mB}
        s.pF = {"H1": l + 1.0, "H2": float(l), "K": float(l), "chi": float(l)}
        jj = np.arange(J + 1); s.cols = {}; off = 0
        for f in FIELDS:
            n_ = len(s.mset[f]); s.cols[f] = (off, off + (J + 1) * n_, np.repeat(jj, n_), np.tile(s.mset[f], J + 1)); off += (J + 1) * n_
        s.N = off; s.terms = {}

    def eq(s, name, j0, j1, cls, align=None, drop_chi=False):
        """blocks of the equation `name` for rows j0..j1 of the harmonic class cls ('A' = the metric's, 'B' = chi's): {k: matrix (rows x N)} with k the power of lam"""
        terms = equation_terms(name, s.s_extra); mr_ = s.mset["H1"] if cls == "A" else s.mset["chi"]; nm = len(mr_)
        jr = np.repeat(np.arange(j0, j1 + 1), nm); mr = np.tile(mr_, j1 - j0 + 1)
        prep = []
        for fld, a_, b_, ex in terms:
            if drop_chi and fld == "chi": continue
            if mutate == "coupling" and fld == "chi" and name != "W": continue
            c = evalfun(ex, s.bs, s.q, s.L)
            if not np.any(c.a): continue
            prep.append((fld, a_, b_, c, c.p + s.pF[fld] - b_))
        P0 = min(p for *_, p in prep) if align is None else align; out = {}
        for fld, a_, b_, c, pres in prep:
            sh = (pres - P0) / 2; assert abs(sh - round(sh)) < 1e-9, (name, fld, a_, b_, pres, P0); sh = int(round(sh))
            o0, o1, jc, mc = s.cols[fld]
            M_ = conv_matrix(c, sh, jr, mr, jc, mc)
            poly = [np.ones(len(jc), complex)]; p = s.pF[fld]
            for _ in range(b_): poly = [v * (p + 2 * jc) for v in poly]; p -= 1
            w = b_
            for _ in range(a_):
                d = 1j * mc * Ctx.w + p + 2 * jc + w; new = [np.zeros(len(jc), complex) for _ in range(len(poly) + 1)]
                for k, v in enumerate(poly): new[k + 1] += v; new[k] += v * d
                poly = new; w += 1
            for k, v in enumerate(poly):
                blk = out.setdefault(k, np.zeros((len(jr), s.N), complex)); blk[:, o0:o1] += M_ * v[None, :]
        return out, P0


def rows(l):
    """(equation, first row, last row offset, class, power of the first row): every row j is aligned at the power of its time-derivative term, so the spatial derivatives of E_r,th and W
    reach up to index j + 1 (as the D of mode_tensor.py) and the truncation is unknown_(J+1) = 0"""
    return (("rth", 0, 0, "A", l + 1.0), ("tth", 0, 0, "A", float(l)), ("tr", 0, 0, "A", l - 1.0), ("W", 0, 0, "B", float(l)))


def pencil(S):
    """A0, A1, A2 of the four solved equations: (A0 + lam A1 + lam^2 A2) v = 0"""
    J = S.J; P = {0: [], 1: [], 2: []}; S.P0 = {}
    for name, j0, dj, cls, al in rows(S.l):
        bl, P0 = S.eq(name, j0, J + dj, cls, align=al); S.P0[name] = P0; nr = next(iter(bl.values())).shape[0]
        for k in range(3): P[k].append(bl.get(k, np.zeros((nr, S.N), complex)))
    A = [np.vstack(P[k]) for k in range(3)]
    assert A[0].shape[0] == S.N, (A[0].shape, S.N)
    return A


def companion(S, A):
    """G, B (scaled by rows and columns) and the column scale cs of G v = lam B v, v = (unknowns, zeta = lam chi)"""
    N = S.N; o0, o1 = S.cols["chi"][:2]; nz = o1 - o0
    assert np.abs(np.delete(A[2], np.s_[o0:o1], axis=1)).max() < 1e-12 * max(1, np.abs(A[2]).max()), "lam^2 outside chi"
    G = np.zeros((N + nz, N + nz), complex); Bm = np.zeros_like(G)
    G[:N, :N] = A[0]; G[N:, N:] = np.eye(nz); Bm[:N, :N] = -A[1]; Bm[:N, N:] = -A[2][:, o0:o1]; Bm[N:, o0:o1] = np.eye(nz)
    rs = np.maximum(np.abs(G).max(1), np.abs(Bm).max(1)); rs[rs == 0] = 1; G /= rs[:, None]; Bm /= rs[:, None]
    cs = np.maximum(np.abs(G).max(0), np.abs(Bm).max(0)); cs[cs == 0] = 1; G /= cs[None, :]; Bm /= cs[None, :]
    return G, Bm, cs


def eig_pencil(S, A):
    """all finite eigenvalues and eigenvectors (columns, unknowns only) of (A0 + lam A1 + lam^2 A2) v = 0 by the companion form with zeta = lam chi"""
    import scipy.linalg as sl
    G, Bm, cs = companion(S, A); w, V = sl.eig(G, Bm)
    fin = np.isfinite(w) & (np.abs(w) < 1e6); V = V[:, fin] / cs[:, None]
    return w[fin], V[:S.N]


def eig_shift(S, A, shifts, nev=8, tol=1e-12):
    """the nev eigenvalues nearest each shift, by Arnoldi on (G - shift B)^-1 B (one dense LU per shift)"""
    import scipy.linalg as sl
    import scipy.sparse.linalg as sla
    G, Bm, cs = companion(S, A); n = G.shape[0]; out_w, out_v = [], []
    for sg in shifts:
        lu = sl.lu_factor(G - sg * Bm, check_finite=False)
        op = sla.LinearOperator((n, n), matvec=lambda x: sl.lu_solve(lu, Bm @ x, check_finite=False), dtype=complex)
        mu, V = sla.eigs(op, k=nev, which="LM", tol=tol, ncv=max(3 * nev, 24), v0=np.random.default_rng(1).normal(size=n) + 0j)
        out_w.append(sg + 1 / mu); out_v.append(V / cs[:, None])
    w = np.concatenate(out_w); V = np.concatenate(out_v, axis=1)[:S.N]
    keep = []
    for i in np.argsort(-w.real):
        if all(abs(w[i] - w[j]) > 1e-8 for j in keep): keep.append(i)
    return w[keep], V[:, keep]


# ------------------------------------------------------------------------------------------------ 5b. the equations not solved for
UNUSED = (("Gtt", None), ("rr", None), ("thth", None), ("rth", None))


def unused_blocks(S, jlast):
    """blocks of E_tt-Hamiltonian, E_rr, the trace of E_th,th and E_r,th at its own lowest power (rows j = 0..jlast), each as (A0, A1, A2)"""
    out = {}
    for name, al in (("Gtt", None), ("rr", None), ("thth1" if S.l == 1 else "thth", None), ("rth", S.l - 1.0)):
        bl, P0 = S.eq(name, 0, jlast, "A", align=al); nr = next(iter(bl.values())).shape[0]
        out["thth" if name == "thth1" else name] = [bl.get(k, np.zeros((nr, S.N), complex)) for k in range(3)]
    return out


def constraint_residuals(S, U, lam, v, jmax, mcut=3):
    """relative residual |(A0 + lam A1 + lam^2 A2) v| / (|A0| + |lam| |A1| + |lam|^2 |A2|)|v| of each unused equation, the largest over rows j <= jmax"""
    res = {}
    for name, A in U.items():
        r = A[0] @ v + lam * (A[1] @ v) + lam ** 2 * (A[2] @ v); size = (np.abs(A[0]) + abs(lam) * np.abs(A[1]) + abs(lam) ** 2 * np.abs(A[2])) @ np.abs(v)
        mm = np.tile(S.mset["H1"], jmax + 1); sel = np.abs(mm) <= mcut; nm = len(S.mset["H1"]); rows = slice(0, (jmax + 1) * nm)
        res[name] = float(np.max((np.abs(r[rows]) / np.maximum(size[rows], 1e-12 * size[rows].max()))[sel]))
    return res


def to_vector(S, d):
    """the unknown vector from a dict field -> Ser (same powers and scaling as the unknowns)"""
    v = np.zeros(S.N, complex)
    for fld, ser in d.items():
        o0, o1, jc, mc = S.cols[fld]; k = (ser.p - S.pF[fld]) / 2; assert abs(k - round(k)) < 1e-9, (fld, ser.p, S.pF[fld])
        if round(k) > 0: ser = ser.shifted(round(k))
        elif round(k) < 0: assert np.abs(ser.a[:-round(k)]).max() < 1e-9 * max(1.0, np.abs(ser.a).max()), (fld, "leading terms do not vanish"); ser = ser.shifted(round(k))
        v[o0:o1] = ser.a[jc, mc + Ctx.H]
    return v


def translation_fields(B):
    """section 4 of notes/SCALAR_MODES_EQS.md in the self-similar variables with e^tau removed: H1 = -2 a_t / a, H2 = -2 a_r / a^3, K = 2 (1 - a^2) / (r a^2), chi = phi_r / a^2"""
    a = B.a; x = Ser(1, np.zeros_like(a.a)); x.a[0, Ctx.H] = 1
    return {"H1": dsym(a, 1, 0) * (-2.0) / a, "H2": dsym(a, 0, 1) * (-2.0) / (a ** 3), "K": (1.0 - a * a) * 2.0 / (x * a * a), "chi": B.pr / (a * a)}


# ------------------------------------------------------------------------------------------------ 6. flat
def flat():
    """flat background (c = a = 1, phi0 = 0): chi decouples and is the test field, the metric is a scalar-type gravitational wave. Rates predicted by hand: both obey a massless wave equation with angular number l (the metric through the master
    variable, whose flat potential is that of a scalar in n + 1 space dimensions), so the regular self-similar solutions that are polynomial in (t, r) have lam = -l - k, k = 0, 1, 2, ...; the pencil should give each -l - k twice"""
    bad = 0
    for l in (2, 3):
        for D in (200, 1114):
            for par in ("even", "odd"):
                B = Back(flat=True, J=14, e=1 / (D - 2.0), w=1.0); S = Sys(B, l, 14, 4, par); A = pencil(S); w, V = eig_pencil(S, A)
                U = unused_blocks(S, 8); ok_ = np.abs(w.imag) < 1e-6; idx = np.where(ok_)[0]; idx = idx[np.argsort(-w[idx].real)][:10]
                say(f"flat l {l} D {D} {par}: N {S.N}, finite eigenvalues {len(w)}")
                for k in idx:
                    c = constraint_residuals(S, U, w[k], V[:, k], 8); say(f"    lam {w[k].real:+.6f}   constraint residuals " + " ".join(f"{n} {x:.1e}" for n, x in c.items()))
    return int(bad > 0)


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a[0] == "bgcheck": sys.exit(bgcheck(a[1]))
    if a[0] == "flat": sys.exit(flat())
