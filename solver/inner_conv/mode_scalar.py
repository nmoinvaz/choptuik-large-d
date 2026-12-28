#!/usr/bin/env python3
"""mode_scalar.py: modes of scalar type (coupled gravity and field) on the echoing solution (#1335, proof/A_all_modes_scalar.md).

Regge-Wheeler gauge, fields H1, H2, K and chi (the field's perturbation times sqrt(kappa)), H0 = H2 + (q - 1) K from the traceless equation (l >= 2; l = 1 uses H0 = H2 + q K, the relation of the translation). The equations
are those of notes/SCALAR_MODES_EQS.md (solver/inner_pert/scalar_modes_eqs.py, `coeffs`), taken as sympy expressions in (t, r) and evaluated in tau = -ln(-t), x = r / (-t) on the background's own series: every coefficient is a series
in x^2 and harmonics of omega tau (class Ser), so no equation is retyped here. The field is phi0_t = c Y / k, phi0_r = e x Z / k with k^2 = 2 (kappa = 1; fitted by `bgcheck` from E_tt, E_tr, E_rr, which agree to 1e-5).
A mode e^(lam tau) has K, H2, chi = x^l (series in x^2) and H1 = x^(l+1) (series). With d_t = e^tau (d_tau + x d_x + w) (w = the number of e^tau factors already in front) and d_r = e^tau d_x, the equations E_r,th, E_t,th, E_t,r
(three first-order ones) and the field equation (second order in t) are rows j = 0..J, each aligned at the power of its time-derivative term, so that the spatial derivatives of E_r,th and the field equation reach index j + 1 (as the
Dd of mode_tensor.py) and the truncation is unknown_(J+1) = 0. That is a quadratic pencil (A0 + lam A1 + lam^2 A2) v = 0, linearized with zeta = lam chi. Three equations are not solved for: the Hamiltonian constraint, E_rr and the trace
of E_th,th, and E_r,th at its own lowest power (H2_0 = K_0); each is evaluated on every eigenvector and an eigenvalue whose residual is above 3e-3 (the constraint-violating modes, residual 5e-2 to 1) is not counted.

    mode_scalar.py bgcheck STATE [--J= --mutate=norm]            the background equations (tt, tr, rr, fibre, field, th th) on a stored state with k from the fit; --mutate=norm uses k = 1
    mode_scalar.py flat [--mutate=angular]                       flat background: the rates -l - k of the test field and of the gravitational wave
    mode_scalar.py translation D --states=DIR [--J= --M= --mutate=coupling|gauge]   l = 1: the closed form of the translation in every equation, lam = 1 as an eigenvalue, its eigenvector, at J, M, J - 8, M - 4
    mode_scalar.py modes L D --states=DIR [--parity=even|odd|both --J= --M= --csv=FILE]   the first three distinct physical eigenvalues of each class at (J, M), (J - 8, M), (J, M - 4)
    mode_scalar.py table --states=DIR --csv=data/mode_scalar.csv [--procs=3]   l = 2, 3, 4, 6 at D = 10000, 2002, 1114, 500, 200 (first solution)
    mode_scalar.py modes 2 10000 --solution=second --states=DIR2 --csv=FILE   the second solution at D = 10000 (its rows are appended to data/mode_scalar.csv; DIR2/second_10000.npz from `conv.py go second_inf.npz 21:46:0.0361:10000 --out=PREFIX --name=second`)
    mode_scalar.py resid L D --states=DIR [--J= --M= --lam= --parity= --points=]   an eigenvector and the background put into the seven equations as functions of (t, r) with mpmath derivatives
    mode_scalar.py sizes L --states=DIR                          the size of each field of the eigenvector against chi at several D
    mode_scalar.py md data/mode_scalar.csv                       the tables of the note, from the CSV, with the fit of lam (D - 2) at l = 2
Mutations (exit 1): coupling drops kappa d(delta phi) d phi0 from every equation but the field equation (translation), angular puts L = l^2 (flat), gauge uses H0 = H2 + (q - 1) K at l = 1 (translation), norm puts k = 1 (bgcheck, translation).
States: DIR/<solution>_<D>.npz as in mode_tensor.py (D finite only). Float64 only; no 80-bit longdouble."""
import os
import sys
import time

import numpy as np

mutate = None
for v in list(sys.argv[1:]):
    if v.startswith("--mutate="): mutate = v[9:]; sys.argv.remove(v)
assert mutate in (None, "coupling", "angular", "norm", "gauge"), mutate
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
        s.flat = flat; s.bg_w = w if flat else bg.w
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
    r3, _ = bg_residuals(bg, KBAR, J, be)
    for k, v in r3.items():
        for lo, hi in ((0, 5), (0, 9), (0, 17)):
            cols = slice(H - hi, H + hi + 1); size = max(np.abs(r1[k].a[jj, cols]).max(), 1.0 if k in ("F", "W", "thth", "tth", "rth") else 1e-300); res = np.abs(v.a[jj, cols]).max()
            ok = res < (1e-6 if hi <= 9 else 1e-3) * size or k in ("tth", "rth"); bad += (not ok)
            say(f"  [{'ok' if ok else 'FAIL'}] k = sqrt 2, {k}: harmonics |m| <= {hi}, powers j <= {J - 7}: largest residual coefficient {res:.1e} (the terms: {size:.1e})")
    return int(bad > 0)


# ------------------------------------------------------------------------------------------------ 5. the pencil
KBAR = 1.0 if mutate == "norm" else np.sqrt(2.0)
FIELDS = ("H1", "H2", "K", "chi")


def conv_matrix(c, s, jr, mr, jc, mc):
    """rows (jr, mr), columns (jc, mc): entry Lam^s c[j - j' - s, m - m'] when j - j' - s >= 0"""
    dj = jr[:, None] - jc[None, :] - s; dm = mr[:, None] - mc[None, :]; ok = (dj >= 0) & (dj < c.a.shape[0]) & (np.abs(dm) <= Ctx.H)
    return np.where(ok, c.a[np.clip(dj, 0, c.a.shape[0] - 1), np.clip(dm + Ctx.H, 0, 2 * Ctx.H)], 0) * Ctx.Lam ** s


class Sys:
    """the block system of one case (state, l, J, M, parity): unknown sets for H1, H2, K (harmonics of the class) and chi (the other class), and the blocks of every equation as polynomials in lam"""

    def __init__(s, B, l, J, M, parity, s_extra=0.0):
        s.B, s.l, s.J, s.M, s.parity = B, l, J, M, parity; s.q = B.n - 1; s.L = l * l if mutate == "angular" else l * (l + s.q); s.bs = B.syms(); s.s_extra = s_extra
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
    G, Bm, cs = companion(S, A); n = G.shape[0]; out_w, out_v = [], []; A.clear()      # A is not needed again: this frees its memory
    for sg in shifts:
        M_ = G - sg * Bm; lu = sl.lu_factor(M_, overwrite_a=True, check_finite=False); del M_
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
        res[name] = 0.0 if not size[rows].max() > 0 else float(np.max((np.abs(r[rows]) / np.maximum(size[rows], 1e-12 * size[rows].max()))[sel]))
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


# ------------------------------------------------------------------------------------------------ 6. cases, candidates and the checks
TOL_CONSTRAINT = 3e-3        # the physical eigenvectors are at 1e-5 or better; the false ones (constraint-violating modes) at 5e-2 and above


def case(path, l, J, M, par):
    bg = mt.Bg(path); B = Back(bg, kbar=KBAR, J=J); S = Sys(B, l, J, M, par, s_extra=(0.0 if mutate == "gauge" else 1.0) if l == 1 else 0.0); return bg, B, S


def candidates(S, shifts=None, nev=36, tol=TOL_CONSTRAINT):
    """eigenvalues near the shifts (default: 1/2 and 5/2 - l) with |Im| <= omega, and for each: the constraint residuals, the mean harmonic of its eigenvector, and whether it is physical (every unused constraint at most tol and an eigenvector
    at small harmonics): a list of (lam, constraint residuals, vector, mean harmonic, physical) sorted by Re"""
    shifts = shifts or sorted({0.5, 2.5 - S.l}, reverse=True)
    A = pencil(S); U = unused_blocks(S, S.J); w, V = eig_shift(S, A, shifts, nev=nev); out = []; om = S.B.bg_w
    for k in np.argsort(-w.real):
        if abs(w[k].imag) > om + 1e-3: continue
        v = V[:, k]; wt = sum((np.abs(v[S.cols[f][0]:S.cols[f][1]]) ** 2 * S.cols[f][3]).sum() for f in FIELDS) / sum((np.abs(v[S.cols[f][0]:S.cols[f][1]]) ** 2).sum() for f in FIELDS)
        c = constraint_residuals(S, U, w[k], v, 6, 3)
        out.append((w[k], c, v, wt, max(c.values()) <= tol and abs(wt) <= 0.6 + S.M / 4))
    return out


def distinct(cands, n=3, om=None):
    """the first n distinct physical eigenvalues by real part, a complex conjugate pair counted once (Im >= 0 kept). An eigenvalue with Im = +-omega is the copy of a real one in the other class and is skipped"""
    out = []
    for lam, c, v, wt, ok in cands:
        if not ok or (om and abs(abs(lam.imag) - om) < 2e-3 * om): continue
        z = complex(lam.real, abs(lam.imag))
        if all(abs(z - y[0]) > 1e-6 for y in out): out.append((z, c))
        if len(out) == n: break
    return out


HEAD = ["solution", "D", "l", "class", "rank", "lambda_re", "lambda_im", "J", "M", "change_J", "change_M", "constraint_max", "rejected_max_re", "rejected_min_constraint"]


def rows_for(sol, l, D, states, J0=None, M0=None, classes=("even", "odd")):
    path = os.path.join(states, f"{sol}_{D}.npz"); z = np.load(path); J0, M0 = J0 or int(z["J"]), M0 or int(z["M"]); rows = []
    for par in classes:
        res = {}; rej = None
        for tag, J, M in (("base", J0, M0), ("J", J0 - 8, M0), ("M", J0, M0 - 4)):
            bg, B, S = case(path, l, J, M, par); cs = candidates(S); res[tag] = distinct(cs, 3 if tag == "base" else 8, bg.w)
            if tag == "base":
                r_ = [(x[0].real, max(x[1].values())) for x in cs if not x[4] and x[0].real > -S.l - 2]; rej = (max(r[0] for r in r_), min(r[1] for r in r_)) if r_ else (np.nan, np.nan)
        for i, (z0, c) in enumerate(res["base"]):
            near = lambda tag: min((y[0] for y in res[tag]), key=lambda y: abs(y - z0), default=np.nan)
            dJ, dM = abs(near("J") - z0), abs(near("M") - z0)
            rows.append([sol, D, l, par, i + 1, f"{z0.real:.9f}", f"{z0.imag:.9f}", J0, M0, f"{dJ:.2e}", f"{dM:.2e}", f"{max(c.values()):.1e}", f"{rej[0]:.4f}", f"{rej[1]:.1e}"])
    return rows


def write_rows(path, rows):
    import csv
    with open(path, "w", newline="") as h: wr = csv.writer(h, lineterminator="\n"); wr.writerow(HEAD); wr.writerows(rows)


def show(rows):
    for r in rows: say(f"{r[0]} D {r[1]} l {r[2]} {r[3]} #{r[4]}: lam {float(r[5]):+.9f} {float(r[6]):+.6f}i  J {r[7]} M {r[8]}  change J-8: {r[9]}  change M-4: {r[10]}  constraints {r[11]}; rejected by a constraint: Re up to {r[12]}, smallest residual {r[13]}")


def modes(l, D):
    rows = rows_for(kw.get("solution", "first"), l, D, kw["states"], int(kw["J"]) if "J" in kw else None, int(kw["M"]) if "M" in kw else None, ("even", "odd") if kw.get("parity", "both") == "both" else (kw["parity"],))
    show(rows)
    if "csv" in kw: write_rows(kw["csv"], rows)
    return 0


def job(a): return rows_for(*a)


def table():
    """every case of the table in a pool; each finished case is appended to the CSV at once (--resume skips the cases already in it)"""
    import csv
    import multiprocessing as mp
    jobs = [("first", l, D, kw["states"]) for l in (2, 3, 4, 6) for D in ("10000", "2002", "1114", "500", "200")]
    if "only" in kw: jobs = [j for j in jobs if f"{j[1]}:{j[2]}" in kw["only"].split(",")]
    done = set()
    if os.path.exists(kw["csv"]) and "resume" in kw: done = {(r["solution"], r["D"], int(r["l"])) for r in csv.DictReader(open(kw["csv"]))}
    jobs = [j for j in jobs if (j[0], j[2], j[1]) not in done]
    if not (os.path.exists(kw["csv"]) and "resume" in kw): write_rows(kw["csv"], [])
    with mp.get_context("spawn").Pool(int(kw.get("procs", 3))) as pool:
        for rows in pool.imap_unordered(job, jobs, chunksize=1):
            show(rows)
            with open(kw["csv"], "a", newline="") as h: csv.writer(h, lineterminator="\n").writerows(rows)
    return 0


# ------------------------------------------------------------------------------------------------ 7. flat and the translation
def flat():
    """flat background (c = a = 1, phi0 = 0), l = 2, 3 at D = 200 and 1114. chi decouples (the test field) and the metric is a scalar-type gravitational wave. By hand: both obey a massless wave equation with angular number l (the
    metric through the master variable of Kodama and Ishibashi, whose flat potential is that of a scalar in n + 1 space dimensions, regular solution r^(l + (n + 1)/2)); the solutions regular at the centre and polynomial in (t, r) of degree d have
    lam = -d with d >= l, so lam = -l - k, k = 0, 1, 2, ..., each once for the field (odd class, m = 0) and each once for the wave (even class, m = 0). Eigenvalues of the pencil with a violated constraint are not counted"""
    bad = 0; J, M = 16, 4
    for l in (2, 3):
        for D in (200, 1114):
            for par in ("even", "odd"):
                B = Back(flat=True, J=J, e=1 / (D - 2.0), w=1.0); S = Sys(B, l, J, M, par); A = pencil(S); U = unused_blocks(S, J - 2); w, V = eig_pencil(S, A)
                real = [k for k in np.argsort(-w.real) if abs(w[k].imag) < 1e-6 and w[k].real > -l - 6.5]
                good = [w[k].real for k in real if max(constraint_residuals(S, U, w[k], V[:, k], 8).values()) < 1e-3]; want = -l - np.arange(7.0)
                got = sorted(good, reverse=True); ok = len(got) == len(want) and np.allclose(got, want, atol=1e-5); bad += not ok
                say(f"  [{'ok' if ok else 'FAIL'}] flat l {l} D {D} {par}: eigenvalues with every constraint at rounding level {np.round(got, 6)}; -l - k, k = 0..6, each once expected; rejected by a constraint: {len(real) - len(good)}")
    say("PASS" if not bad else f"{bad} FAILED"); return int(bad > 0)


def translation(path):
    """l = 1: (1) the closed form of the translation (notes/SCALAR_MODES_EQS.md section 4, H0 = H2 + q K) in every equation at lam = 1, (2) lam = 1 as an eigenvalue of the pencil at J, M, J - 8, M - 4 with its eigenvector against the closed form"""
    J, M = int(kw.get("J", 38)), int(kw.get("M", 15)); bad = 0; tol = float(kw.get("tol", 1e-6))
    for tag, J_, M_ in (("base", J, M), ("J-8", J - 8, M), ("M-4", J, M - 4)):
        bg, B, S = case(path, 1, J_, M_, "even"); A = pencil(S); U = unused_blocks(S, J_); v0 = to_vector(S, translation_fields(B)); r = A[0] @ v0 + A[1] @ v0 + A[2] @ v0
        mm = np.concatenate([np.tile(S.mset["H1"], J_ + 1)] * 3 + [np.tile(S.mset["chi"], J_ + 1)]); sz = (np.abs(A[0]) + np.abs(A[1]) + np.abs(A[2])) @ np.abs(v0)
        jmax = 6; rowj = np.concatenate([np.repeat(np.arange(J_ + 1), len(S.mset["H1"]))] * 3 + [np.repeat(np.arange(J_ + 1), len(S.mset["chi"]))]); sel = (np.abs(mm) <= 3) & (rowj <= jmax)
        cf = float(np.max((np.abs(r) / np.maximum(sz, 1e-12 * sz.max()))[sel])); cu = constraint_residuals(S, U, 1.0, v0, jmax, 3)
        w, V = eig_shift(S, A, [0.9 + 0.3j], nev=6); k = int(np.argmin(abs(w - 1.0))); v = V[:, k]; c = constraint_residuals(S, U, w[k], v, jmax, 3)
        low = np.concatenate([(np.abs(S.cols[f_][3]) <= 5) & (S.cols[f_][2] <= 10) for f_ in FIELDS]); a_, b_ = v0[low] / np.linalg.norm(v0[low]), v[low] / np.linalg.norm(v[low])
        d = np.linalg.norm(a_ - b_ * (np.vdot(b_, a_) / abs(np.vdot(b_, a_))))
        lo = tag == "base"; ok = abs(w[k] - 1.0) < (tol if lo else 1e-4) and cf < (1e-5 if lo else 1e-3) and max(cu.values()) < (1e-5 if lo else 1e-3) and max(c.values()) < (1e-5 if lo else 1e-3) and d < (1e-5 if lo else 1e-3); bad += not ok
        say(f"  [{'ok' if ok else 'FAIL'}] D {path.split('_')[-1][:-4]} {tag} (J {J_}, M {M_}): closed form in the four solved equations {cf:.1e}, in the unused ones {max(cu.values()):.1e}; eigenvalue nearest 1: {w[k]:.10f} (lam - 1 = {(w[k] - 1).real:+.1e}); eigenvector against the closed form (powers j <= 10, harmonics |m| <= 5): distance {d:.1e}; its unused constraints {max(c.values()):.1e}")
    return int(bad > 0)


# ------------------------------------------------------------------------------------------------ 8. an eigenvector in the covariant equations
def resid(l, D):
    """an eigenvector (all four fields, e^(lam tau) times its series) and the background's own series put into the seven equations of notes/SCALAR_MODES_EQS.md as functions of (t, r): every t- and r-derivative is a numerical derivative (mpmath,
    30 digits) of the explicit sum at a point of the disc, so the weight rule of d_t = e^tau (d_tau + x d_x + w) and the series algebra of the solver are not used. The residual of each equation is divided by the sum of the sizes of its terms"""
    import mpmath as mp
    mp.mp.dps = 30; sol = kw.get("solution", "first"); path = os.path.join(kw["states"], f"{sol}_{D}.npz"); J, M, par = int(kw.get("J", 30)), int(kw.get("M", 13)), kw.get("parity", "even")
    bg, B, S = case(path, l, J, M, par); A = pencil(S); lam0 = complex(kw.get("lam", "1.0" if l == 1 else "-0.003"))
    w, V = eig_shift(S, A, [lam0 + 0.2j * 0 + 0.1], nev=8); k = int(np.argmin(abs(w - lam0))); lam = w[k]; v = V[:, k]; Q = load_eqs(); sp = Q["sp"]; n = B.n; q = n - 1; L = l * (l + q); om = bg.w
    terms = lambda ser, p0, coefs: [(j, m, coefs[j, m + Ctx.H] / Ctx.Lam ** j, p0 + 2 * j) for j in range(coefs.shape[0]) for m in range(-Ctx.H, Ctx.H + 1) if abs(coefs[j, m + Ctx.H]) > 1e-30]
    def fun(tl, lam_=0.0, wt=0):
        def f(t, r):
            tau = -mp.log(-t); x = -r / t; s = mp.mpc(0)
            for j, m, cf, pw in tl: s += mp.mpc(cf) * x ** pw * mp.exp((lam_ + wt + 1j * m * om) * tau)
            return s
        return f
    bgf = {"a": fun(terms(None, B.a.p, B.a.a)), "al": fun(terms(None, B.al.p, B.al.a)), "pt": fun(terms(None, B.pt.p, B.pt.a), 0.0, 1), "pr": fun(terms(None, B.pr.p, B.pr.a), 0.0, 1)}
    pf = {}
    for f_ in FIELDS:
        o0, o1, jc, mc = S.cols[f_]; arr = np.zeros((S.J + 1, 2 * Ctx.H + 1), complex); arr[jc, mc + Ctx.H] = v[o0:o1]; pf[f_] = fun(terms(None, S.pF[f_], arr), lam)
    worst = {}; rng = np.random.default_rng(7)
    for _ in range(int(kw.get("points", 2))):
        tau0 = rng.uniform(0, 1); x0 = float(np.sqrt(rng.uniform(0.15, 0.4) * bg.rho / bg.e)); t0 = -mp.exp(-tau0); r0 = x0 * mp.exp(-tau0); pt_ = (t0, r0)
        d = lambda f_, a_, b_: mp.diff(lambda t, r: f_(t, r), pt_, (a_, b_)) if a_ + b_ else f_(*pt_)
        vals = {}
        for nm, f_ in (("al", bgf["al"]), ("a", bgf["a"])):
            for a_, b_ in ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)): vals[f"{nm}_{a_}{b_}"] = d(f_, a_, b_)
        vals["ph_10"], vals["ph_01"] = bgf["pt"](*pt_) * 1, bgf["pr"](*pt_) * 1; vals["ph_20"] = d(bgf["pt"], 1, 0); vals["ph_11"] = d(bgf["pt"], 0, 1); vals["ph_02"] = d(bgf["pr"], 0, 1)
        pv = {}
        for f_ in FIELDS:
            for a_ in range(3):
                for b_ in range(3 - a_): pv[f"P_{f_}_{a_}{b_}"] = d(pf[f_], a_, b_)
        for name in ("rth", "tth", "tr", "W", "Gtt", "rr", "thth1" if l == 1 else "thth"):
            res = mp.mpc(0); size = mp.mpf(0)
            for fld, a_, b_, ex in equation_terms(name, 1.0 if l == 1 else 0.0):
                syms = sorted(ex.free_symbols, key=str); fn = sp.lambdify(syms, ex, modules="mpmath")
                args = []
                for s_ in syms:
                    nm = str(s_); args.append({"r": r0, "q": q, "L": L, "kappa": 1}.get(nm, vals.get(nm)))
                term = fn(*args) * pv[f"P_{fld}_{a_}{b_}"]; res += term; size += abs(term)
            worst.setdefault(name, []).append(float(abs(res) / size))
    ok = True
    for name, v_ in worst.items(): say(f"  {name}: |residual| / (sum of the terms' sizes) at {len(v_)} points: {max(v_):.1e}"); ok &= max(v_) < float(kw.get("tol", 1e-5))
    say(f"{sol} D {D} l {l} {par}: eigenvalue {lam:.9f} (J {J}, M {M})  " + ("ok" if ok else "FAIL")); return int(not ok)


# ------------------------------------------------------------------------------------------------ 9. the tables of the note
def md(path):
    """the tables of proof/A_all_modes_scalar.md from the CSV; the fit of lam (D - 2) at l = 2 goes through la.polyfit (double-double, #1167)"""
    import csv
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "proof"))
    import la
    allrows = list(csv.DictReader(open(path))); rows = [r for r in allrows if r["solution"] == "first"]; Ds = ["10000", "2002", "1114", "500", "200"]; Dlow = ["150", "100", "70"]; ls = sorted({int(r["l"]) for r in rows})
    get = lambda l, D, cls, k: next((r for r in rows if int(r["l"]) == l and r["D"] == D and r["class"] == cls and int(r["rank"]) == k), None)
    cell = lambda r: "" if r is None else f"{float(r['lambda_re']):.6f}" + (f" {float(r['lambda_im']):+.4f}i" if abs(float(r["lambda_im"])) > 1e-6 else "")
    for cls in ("even", "odd"):
        print(f"\n{cls} class, the first three distinct physical eigenvalues (Re, and Im when not real):\n\n| l | rank | " + " | ".join(f"D {d}" for d in Ds + Dlow) + " |\n|---|---|" + "---|" * len(Ds + Dlow))
        for l in ls:
            for k in (1, 2, 3): print(f"| {l} | {k} | " + " | ".join(cell(get(l, d, cls, k)) for d in Ds + Dlow) + " |")
    print("\nsecond solution (D, l, M, class, rank, lambda, change under J - 8, change under M - 4, constraints):")
    for r in allrows:
        if r["solution"] == "second": print(f"  D {r['D']} l {r['l']} M {r['M']} {r['class']} #{r['rank']}: {float(r['lambda_re']):+.6f} {float(r['lambda_im']):+.6f}i  {r['change_J']}  {r['change_M']}  {r['constraint_max']}")
    print("\nlargest of the changes under J - 8 and M - 4 among the rank 1 and 2 entries:", max(max(float(r["change_J"]), float(r["change_M"])) for r in rows if int(r["rank"]) <= 2 and abs(float(r["lambda_im"])) < 1e-6))
    print("\nl = 2: lam (D - 2), the real eigenvalue of the even class (A) and of the odd class (B):\n\n| D | D - 2 | A (D - 2) | B (D - 2) | A | B |\n|---|---|---|---|---|---|")
    ev = {}
    for d in Ds + Dlow:
        n = float(d) - 2; A_ = [float(r["lambda_re"]) for r in rows if int(r["l"]) == 2 and r["D"] == d and r["class"] == "even" and abs(float(r["lambda_im"])) < 1e-6]
        B_ = [float(r["lambda_re"]) for r in rows if int(r["l"]) == 2 and r["D"] == d and r["class"] == "odd" and abs(float(r["lambda_im"])) < 1e-6]
        ev[d] = (n, A_[0] * n if A_ else np.nan, B_[0] * n if B_ else np.nan); print(f"| {d} | {n:.0f} | {ev[d][1]:.5f} | {ev[d][2]:.5f} | {A_[0] if A_ else np.nan:.6f} | {B_[0] if B_ else np.nan:.6f} |")
    dl = {}
    for r in csv.DictReader(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "hp", "data", "solutions_all_D.csv"))):
        if r["solution"] == "1" and (r["best"] == "1" or r["D"] not in dl): dl[r["D"]] = float(r["Delta"])
    print("\nper period, kappa Delta (Delta of the first solution from hp/data/solutions_all_D.csv; the issue's D = 4 value for the slowest polar l = 2 mode is -0.07, Delta(4) = %.5f):\n\n| D | Delta | A Delta | B Delta |\n|---|---|---|---|" % dl["4"])
    for d in [x for x in Ds + Dlow if x in dl]: print(f"| {d} | {dl[d]:.5f} | {ev[d][1] / ev[d][0] * dl[d]:.4f} | {ev[d][2] / ev[d][0] * dl[d]:.4f} |")
    for nm, ix in (("A", 1), ("B", 2)):
        eps = np.array([1 / ev[d][0] for d in Ds]); y = np.array([ev[d][ix] for d in Ds]); out = []
        for deg, use in ((1, Ds[:3]), (1, Ds[:4]), (2, Ds), (2, Ds[:4]), (3, Ds), (1, Ds[:2])):
            sel = [Ds.index(d) for d in use]
            if len(sel) <= deg: continue
            c = la.polyfit(eps[sel], y[sel], deg); out.append((deg, len(sel), c[-1]))
        print(f"\nfamily {nm}: lam (D - 2) = c2 + c3 / (D - 2) + ... (la.polyfit), c2 by degree and number of points: " + ", ".join(f"deg {d} on {n_}: {c:.5f}" for d, n_, c in out) + f"; spread over these choices (not an error bar): {max(c for *_, c in out) - min(c for *_, c in out):.1e}")


def sizes(l):
    """the size of each field of the eigenvector of the real eigenvalue of the even class nearest -0.003 (l = 2) or 2 - l (l >= 3), at x^2 = 0.3 rho / e, tau = 0, in the normalization chi = 1 (what powers of n each field carries); J = 30, M = 13"""
    out = []
    for D in kw.get("Ds", "200,500,1114,2002,10000").split(","):
        path = os.path.join(kw["states"], f"first_{D}.npz"); bg, B, S = case(path, l, 30, 13, "even"); A = pencil(S); lam0 = (-0.003 if l == 2 else 2.0 - l) * (1112 / (float(D) - 2) if l == 2 else 1)
        w, V = eig_shift(S, A, [lam0 + 0.1], nev=6); k = int(np.argmin(abs(w - lam0))); v = V[:, k]; x = np.sqrt(0.3 * bg.rho / bg.e); val = {}
        for f_ in FIELDS:
            o0, o1, jc, mc = S.cols[f_]; val[f_] = abs(np.sum(v[o0:o1] * Ctx.Lam ** (-jc) * x ** (S.pF[f_] + 2 * jc)))
        out.append((float(D) - 2, w[k], {f_: val[f_] / val["chi"] for f_ in FIELDS}))
        say(f"D {D} (n = {float(D) - 2:.0f}): lam {w[k].real:.7f}; |H1| : |H2| : |K| : |chi| at xi^2 = 0.3 rho: " + " : ".join(f"{out[-1][2][f_]:.3e}" for f_ in FIELDS))
    for f_ in FIELDS:
        sl = np.log(out[-1][2][f_] / out[-2][2][f_]) / np.log(out[-1][0] / out[-2][0]); say(f"  {f_} / chi ~ n^({sl:+.2f}) between the last two D (the slope of the two points, not a fit)")
    return 0


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a[0] == "bgcheck": sys.exit(bgcheck(a[1]))
    if a[0] == "flat": sys.exit(flat())
    if a[0] == "translation": sys.exit(translation(os.path.join(kw["states"], f"{kw.get('solution', 'first')}_{a[1]}.npz")))
    if a[0] == "modes": sys.exit(modes(int(a[1]), a[2]))
    if a[0] == "table": sys.exit(table())
    if a[0] == "resid": sys.exit(resid(int(a[1]), a[2]))
    if a[0] == "md": sys.exit(md(a[1]) or 0)
    if a[0] == "sizes": sys.exit(sizes(int(a[1])))
