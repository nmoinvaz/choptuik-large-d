#!/usr/bin/env python3
"""review_second_dd.py: an independent check of the double-double block of nk_second.py (#361, review of proof/A_all_second_nk.md section 8).

  review_second_dd.py split [--n=16464] [--mutate=beta]
      the claims of the splitting at the inner size n: the products the code takes for exact are exact (against int64
      products of the integer parts), the parts have the bits the code assumes; --mutate=beta gives the parts 4 bits more, exit 1
  review_second_dd.py compare CENTRE.json --blk=J,M,N [--cols=all|K] [--keep=DIR] [--module=nk_second.py] [--stress=39]
                              [--out=F.json] [--mutate=NAME]
      the block class a second way.  DF at the centre is built here in ball arithmetic (python-flint, 400 bits) from the
      equations of proof/A_all.md section 2 in the complex coordinates x(j, mu), with no code of nk_second.py;
      A is the program's own refined inverse (a pair of float64 matrices in its real coordinates, read from its --keep
      folder or made by running Bounds there); R = I - A DF is formed in arb and its weighted complex column norms are
      taken here.  Passes (exit 0) when, for every column compared, the program's R norm plus its bound is at or above
      this one and the bound is at least the measured difference of the two R norms, the excess is at most 1e-5 (the
      program's rounding part), the program's v is at or above the column norms of A found here, and DF is a normalized
      double-double.  --cols=K compares K random representatives and the edges, the nu = 0 columns, the omega column and the
      worst columns.  --stress=39 makes the program's splitting keep 6 bits, so that the rounded products carry the result
      (the excess check then fails by design; the bound check stays).  Mutations of the second DF (each exit 1): dfentry
      (one entry off by 1e-12 relative), omegacol (the omega column zeroed), kappa (the weights of c doubled)
  review_second_dd.py md [--mutate=eps]       what the program takes from multidouble (exact two_sum and two_prod, dd_add, mul2,
                                              dd_matvec within their limits); --mutate=eps lowers the limit below the measured error, exit 1
  review_second_dd.py rounding [--n=300]      Left.times against exact integer arithmetic, entry by entry, with the bound of the review
  review_second_dd.py chunks CENTRE.json --blk=J,M,N
      DF and its inverse in the program with DD_BLOCK and ROWS made small against the defaults: DF must agree to 2^-85 of
      its column's largest entry (the BLAS orders its rounded products by the matrix shape, so not bit for bit)
  review_second_dd.py faults CENTRE.json --blk=J,M,N --dir=DIR [--only=a,b] [--cols=40] [--stress=K] [--oldsample]
      plants each fault of FAULTS in a copy of nk_second.py under DIR, runs the copy's `block` command and `compare` against it,
      and prints one JSON line per fault (block exit code, check_dd, compare exit code and slack); --oldsample first puts
      back the sample of three random columns (the review's finding 1): omega_sign and gauge then pass check_dd

The script needs python-flint and, for the program's parts, multidouble.  It does not need an 80-bit longdouble."""
import argparse, importlib.util, json, os, re, subprocess, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PREC = 400


def load_program(path=None):
    """nk_second.py of this folder, or a copy of it under another file name (loaded as the module nk_second)"""
    path = path or os.path.join(HERE, "nk_second.py")
    spec = importlib.util.spec_from_file_location("nk_second", path); m = importlib.util.module_from_spec(spec)
    sys.modules["nk_second"] = m; sys.path.insert(0, os.path.dirname(os.path.abspath(path))); spec.loader.exec_module(m)
    return m


# ---------------------------------------------------------------- split

def split_check(n, mutate=None, trials=3, seed=3):
    """the claims behind Left.times at the inner size n itself: X0 Z0, X0 Z1 and X1 Z0 (and the two of the deep split) are
    exact in float64 whatever the order of summation.  Operands: rows and columns of widely different scale, uniform
    entries (so most parts sit at the top of their grid), a row of the largest part value and ties of the rounding.  Each part
    is turned into integers on its scale; the float product must equal the int64 product times the scale, bit for bit."""
    ns = load_program()
    rng = np.random.default_rng(seed); bad = 0; bits = 0; nout = 8
    beta = (53 - int(np.ceil(np.log2(n)))) // 2 - 1          # the code's beta at inner size n
    if mutate == "beta": beta += 4                           # four bits too many: 2 beta + log2 n is past 53
    ex_in = lambda P, axis: np.frexp(np.where(np.abs(P).max(axis=axis, keepdims=True) > 0, np.abs(P).max(axis=axis, keepdims=True), 1.0))[1]
    for t in range(trials):
        X = rng.uniform(-1, 1, (nout, n)) * np.exp(rng.uniform(-6, 6, (nout, 1)))
        Z = rng.uniform(-1, 1, (n, nout)) * np.exp(rng.uniform(-6, 6, (1, nout)))
        X[0] = np.sign(X[0]) * np.abs(X[0]).max(); Z[:, 0] = np.sign(Z[:, 0]) * np.abs(Z[:, 0]).max()   # every entry at the top of the grid
        X[1, :8] = np.ldexp(1.0, np.arange(8) - 4); Z[:8, 1] = X[1, :8]                                # exact powers of two and ties
        def three(M, axis):
            """three parts and the exponent of the input of each split: a part is a multiple of 2^(e - beta) of size at most 2^e"""
            out, es, r = [], [], M
            for _ in range(3):
                es.append(ex_in(r, axis)); P, r = ns.split(r, axis, beta); out.append(P)
            return out, es, r
        (X0, X1, X2), (ex0, ex1, ex2), Xr = three(X, 1); (Z0, Z1, Z2), (ez0, ez1, ez2), Zr = three(Z, 0)
        assert (X0 + X1 + X2 + Xr == X).all() and (Z0 + Z1 + Z2 + Zr == Z).all(), "a split is not exact"
        def ints(P, e):
            q = P / np.ldexp(1.0, e - beta)
            assert (q == np.round(q)).all(), "a part is off its grid"; return np.round(q).astype(np.int64)
        for (P, ep, Q, eq_) in ((X0, ex0, Z0, ez0), (X0, ex0, Z1, ez1), (X1, ex1, Z0, ez0), (X0, ex0, Z2, ez2), (X1, ex1, Z1, ez1)):
            kp, kq = ints(P, ep), ints(Q, eq_)
            bits = max(bits, int(np.ceil(np.log2(max(np.abs(kp).max(), np.abs(kq).max(), 1)))))
            mx = np.abs(kp.astype(object) @ kq.astype(object)).max()
            got = P @ Q; want = np.ldexp((kp @ kq).astype(float), (ep - beta) + (eq_ - beta))
            if mx >= 2 ** 53 or not (got == want).all(): bad += 1
    need = 2 * beta + int(np.ceil(np.log2(n)))
    print(f"split: beta {beta} at inner size {n}; integer parts up to {bits} bits; 2 beta + ceil(log2 n) = {need} against 53; "
          f"products not exact: {bad} of {5 * trials}")
    return bad == 0 and need <= 53



def md_check(mutate=None, N=3000, seed=11):
    """what the code takes from multidouble: two_sum and two_prod exact, dd_add and mul2 within EPS_OP of their operands' size
    (the code's own step bound is EPS_OP = 2^-98 times 8), dd_matvec's sums exact to 2^-90 of the absolute sum"""
    from fractions import Fraction as F
    ns = load_program(); md = ns.md(); rng = np.random.default_rng(seed)
    def rdd(n):
        hi = rng.standard_normal(n) * np.exp(rng.uniform(-12, 12, n)); lo = hi * 2.0 ** -53 * rng.uniform(-1, 1, n); return md.two_sum(hi, lo)
    x, y = rdd(N), rdd(N); y0 = -x[0] * (1 + rng.uniform(-1e-6, 1e-6, N)); y = md.two_sum(y0, y0 * 2.0 ** -53 * rng.uniform(-1, 1, N)); fr = lambda a: [F(float(t)) for t in a]
    bad = 0; worst_add = 0.0; worst_mul = 0.0
    s_, e_ = md.two_sum(x[0], y[0]); p_, q_ = md.two_prod(x[0], y[0])
    for i in range(N):
        if F(float(s_[i])) + F(float(e_[i])) != F(float(x[0][i])) + F(float(y[0][i])): bad += 1
        if F(float(p_[i])) + F(float(q_[i])) != F(float(x[0][i])) * F(float(y[0][i])): bad += 1
    x2, y2 = rdd(N), rdd(N); a2 = ns.add2(x2, y2); worst_add2 = 0.0
    for i in range(N):                                              # dd_add on operands of unrelated size (no cancellation)
        ex = F(float(x2[0][i])) + F(float(x2[1][i])) + F(float(y2[0][i])) + F(float(y2[1][i]))
        worst_add2 = max(worst_add2, float(abs(F(float(a2[0][i])) + F(float(a2[1][i])) - ex) / (abs(F(float(x2[0][i]))) + abs(F(float(y2[0][i]))))))
    a = ns.add2(x, y); m = ns.mul2(x, y)
    for i in range(N):
        X = F(float(x[0][i])) + F(float(x[1][i])); Y = F(float(y[0][i])) + F(float(y[1][i]))
        worst_add = max(worst_add, float(abs(F(float(a[0][i])) + F(float(a[1][i])) - X - Y) / (abs(F(float(x[0][i]))) + abs(F(float(y[0][i]))))))
        worst_mul = max(worst_mul, float(abs(F(float(m[0][i])) + F(float(m[1][i])) - X * Y) / abs(X * Y)))
    k = 64; A = rng.standard_normal((k, k)) * np.exp(rng.uniform(-8, 8, (k, k))); Al = A * 2.0 ** -54 * rng.uniform(-1, 1, (k, k)); v = rng.standard_normal(k); vl = v * 2.0 ** -54
    h, l = md.dd_matvec(A, Al, v, vl); wv = 0.0
    for i in range(k):
        ex = sum((F(float(A[i, j])) + F(float(Al[i, j]))) * (F(float(v[j])) + F(float(vl[j]))) for j in range(k)); ab = sum(abs(F(float(A[i, j]) * float(v[j]))) for j in range(k))
        wv = max(wv, float(abs(F(float(h[i])) + F(float(l[i])) - ex) / ab))
    lim_add, lim_mul = (2.0 ** -98 if mutate != "eps" else 2.0 ** -108), (2.0 ** -98 if mutate != "eps" else 2.0 ** -108)
    worst_add = max(worst_add, worst_add2)
    print(f"multidouble: two_sum/two_prod inexact {bad}; dd_add error/(|x|+|y|) {worst_add:.2e} ({worst_add / 2.0 ** -106:.2f} 2^-106); "
          f"mul2 relative error {worst_mul:.2e} ({worst_mul / 2.0 ** -106:.2f} 2^-106); dd_matvec error/abs sum {wv:.2e}; limit {lim_add:.2e}")
    return bad == 0 and worst_add <= lim_add and worst_mul <= lim_mul and wv <= 2.0 ** -90


def rounding_check(n=300, stress=39, mutate=None, seed=9):
    """the error of Left.times against exact integer arithmetic, entry by entry, with the bound derived in
    proof/A_all_second_nk_review.md section 2:
        |hi + lo - X (Dh + Dl)| <= gam(n + 8) sum_s |X_s| |part_s| + 32 U^2 (|X0| + |X1|) |Dh|
    Operands are nonnegative with a wide spread of magnitudes (rounding errors of positive sums add up), and beta is made small
    (stress) so that the rounded products carry most of the result.  The bound holds with 60 times to spare on this data; the two mutations tried (gam(1 + 8), and the third product left out of the bound)
    did not fire, so this is a report, not a control of the constants (see the review, section 5)"""
    from flint import fmpz_mat
    ns = load_program(); md = ns.md(); rng = np.random.default_rng(seed); U = 2.0 ** -53
    gam = lambda k: k * U / (1 - k * U)
    X = rng.uniform(0.5, 1.5, (n, n)) * np.exp(rng.uniform(-3, 3, (1, n))); Dh = rng.uniform(0.5, 1.5, (n, n)) * np.exp(rng.uniform(-3, 3, (n, 1)))
    Dl = Dh * 2.0 ** -53 * rng.uniform(-1, 1, (n, n)); Dh2, Dl2 = md.two_sum(Dh, Dl)
    base = ns.Left
    class LS(base):
        def __init__(s, Xh, Xl, m): super().__init__(Xh, Xl, 2 ** stress)
    L = LS(X, None, n); hi, lo, parts = L.times(Dh2, Dl2)
    SC = 2 ** 130
    toint = lambda M: fmpz_mat(M.shape[0], M.shape[1], [int(v) for v in np.ldexp(M, 130).ravel()])      # exact: a double times 2^130
    P = toint(X) * toint(Dh2) + toint(X) * toint(Dl2)                                                    # exact product times 2^260
    got = toint(hi) * (2 ** 130) + toint(lo) * (2 ** 130)
    err = np.array([[abs(int(P[i, j]) - int(got[i, j])) / 2.0 ** 260 for j in range(n)] for i in range(n)])
    absX = [np.abs(x) for x in L.P]; keep = 2 if mutate == "noXr" else 3     # noXr: the product with the remainder of X left out of the bound
    bound = sum(a @ np.abs(z) for a, z in list(zip(absX, parts))[:keep]) * (gam(1 + 8) if mutate == "gam1" else gam(n + 8))
    bound = bound + 32 * U * U * ((absX[0] + absX[1]) @ np.abs(Dh2))
    ratio = float((err / bound).max()); print(f"rounding: n {n}, beta {L.beta}; largest error {err.max():.3e}; largest error/bound {ratio:.3e} (must be below 1); "
                                                f"|error| over the bound's first term {float((err / (sum(a @ np.abs(z) for a, z in zip(absX, parts)))).max()):.3e} of 1/(n+8)U = {1 / (gam(n + 8) / (sum(a @ np.abs(z) for a, z in zip(absX, parts))).max()) * 0 + gam(n + 8):.3e}")
    return ratio < 1.0

# ---------------------------------------------------------------- the centre, exact

def read_centre(path):
    from flint import arb, fmpz
    d = json.load(open(path)); S = d["S"]; q = arb(2) ** (-S)
    tab = lambda k: np.array([[arb(fmpz(int(x))) * q for x in row] for row in d[k]], dtype=object)
    from flint import acb
    mk = lambda re, im: np.vectorize(lambda a, b: acb(a, b), otypes=[object])(re, im)
    Y = mk(tab("Yre"), tab("Yim")); c = mk(tab("cre"), tab("cim"))
    return dict(Y=Y, c=c, rho=arb(d["rho"][0]) / d["rho"][1], w=arb(fmpz(int(d["w"]))) * q, rho_frac=tuple(d["rho"]))


def hwid(a): return (a.shape[1] - 1) // 2


class Eq:
    """the equations of proof/A_all.md section 2 in the scaled unknowns (Y_(j,mu) rho^j, c_(p,nu) rho^p, omega):
    F_Y = Y - A(c B(c Y)), F_c = c - 1 - C(Y^2 c)/4, F_w = Y(0,1) + Y(0,-1), with A (j, mu) -> 1/(2j+1+i mu w), B row j+1 -> row j
    by 2(j+1)/(2j+2+i mu w)/rho, C row p-1 -> row p by rho/p.  Everything is a ball; no float enters"""

    def __init__(s, cen, JB, MB, NB, kappa, mutate=None):
        from flint import acb, arb, ctx, acb_poly
        ctx.prec = PREC; s.acb, s.arb, s.poly = acb, arb, acb_poly
        s.cen, s.JB, s.MB, s.NB, s.kappa, s.mut = cen, JB, MB, NB, kappa, mutate
        s.rho, s.w = cen["rho"], cen["w"]; s.zero = acb(0)
        s.MC = hwid(cen["c"]); s.MY = hwid(cen["Y"]); s.Mb = MB + max(s.MC, s.MY) + max(NB - MB, 0)
        s.rows = JB + 2
        s.Yl = s.cut(cen["Y"], s.rows); s.cl = s.cut(cen["c"], s.rows)
        s.ycoords = [(j, m) for j in range(JB + 1) for m in range(-MB, MB + 1) if m % 2 != 0]
        s.ccoords = [(p, v) for p in range(JB + 1) for v in range(-NB, NB + 1) if v % 2 == 0]
        s.n = len(s.ycoords) + len(s.ccoords) + 1; s.nY = len(s.ycoords); s.nC = len(s.ccoords)
        s.Yix = {k: i for i, k in enumerate(s.ycoords)}; s.cix = {k: s.nY + i for i, k in enumerate(s.ccoords)}
        s.P1 = s.conv(s.cl, s.Yl); s.Y2 = s.conv(s.Yl, s.Yl)
        s.Z = s.Bop(s.P1)
        s.P2 = s.conv(s.cl[:s.JB + 1], s.Z[:s.JB + 1])
        s.Zp = s.Bprime(s.P1)
        s.cZp = s.conv(s.cl[:s.JB + 1], s.Zp[:s.JB + 1])
        # columns of the second convolution are done with c as a fixed polynomial
        s.Wk = (2 * s.MC + 1) + (2 * s.Mb + 1) - 1
        s.cpoly = s.poly(list(s.pack(s.cl[:JB + 1], s.MC, s.Wk)))

    def cut(s, a, rows):
        out = np.empty((rows, a.shape[1]), dtype=object); out[:] = s.zero; k = min(rows, a.shape[0]); out[:k] = a[:k]; return out

    def pack(s, a, M, Wk):
        """rows of a centered table, each padded to the width Wk, as one flat list (Kronecker)"""
        out = np.empty((a.shape[0], Wk), dtype=object); out[:] = s.zero; out[:, :a.shape[1]] = a
        return out.ravel()

    def conv(s, a, b):
        """2D convolution of centered tables (rows j, columns mu from -M to M); result rows min(rows(a)+rows(b)-1, ...)"""
        Ma, Mb = hwid(a), hwid(b); Wk = a.shape[1] + b.shape[1] - 1
        r = (s.poly(list(s.pack(a, Ma, Wk))) * s.poly(list(s.pack(b, Mb, Wk)))).coeffs()
        rows = a.shape[0] + b.shape[0] - 1; out = np.empty(rows * Wk, dtype=object); out[:] = s.zero; out[:len(r)] = r
        return out.reshape(rows, Wk)

    def alpha(s, j, m): return 1 / s.acb(2 * j + 1, m * s.w)

    def beta(s, jp, m): return s.acb(2 * jp) / s.acb(2 * jp, m * s.w) / s.rho

    def Bop(s, f):
        """(B f)[j, mu] = beta(j+1, mu) f[j+1, mu]"""
        M = hwid(f); out = np.empty((f.shape[0] - 1, f.shape[1]), dtype=object)
        for j in range(f.shape[0] - 1):
            for k in range(f.shape[1]): out[j, k] = s.beta(j + 1, k - M) * f[j + 1, k]
        return out

    def Bprime(s, f):
        """d/d omega of B: -i mu beta / (2(j+1) + i mu w)"""
        M = hwid(f); out = np.empty((f.shape[0] - 1, f.shape[1]), dtype=object)
        for j in range(f.shape[0] - 1):
            for k in range(f.shape[1]):
                m = k - M; jp = j + 1
                out[j, k] = -s.acb(0, 1) * m * s.beta(jp, m) / s.acb(2 * jp, m * s.w) * f[jp, k]
        return out

    def shift(s, a, dj, dm, rows, M):
        """out[j, mu] = a[j - dj, mu - dm] on rows 0 .. rows-1 and |mu| <= M, zero where a has no entry"""
        Ma = hwid(a); out = np.empty((rows, 2 * M + 1), dtype=object); out[:] = s.zero
        lo, hi = max(-M, dm - Ma), min(M, dm + Ma)
        if lo > hi: return out
        for j in range(max(dj, 0), min(rows, a.shape[0] + dj)):
            out[j, M + lo:M + hi + 1] = a[j - dj, Ma + lo - dm:Ma + hi - dm + 1]
        return out

    def beta_table(s, rows, M):
        t = np.empty((rows, 2 * M + 1), dtype=object)
        for j in range(rows):
            for k in range(2 * M + 1): t[j, k] = s.beta(j + 1, k - M)
        return t

    def column(s, kind, j0, m0):
        """the column of DF (complex coordinates, block rows) for the unit vector at (j0, m0) of kind 'Y', 'c', or 'w'"""
        JB, MB, NB, rho = s.JB, s.MB, s.NB, s.rho; acb = s.acb
        out = np.empty(s.n, dtype=object); out[:] = s.zero; Mb = s.Mb
        if not hasattr(s, "bt"): s.bt = s.beta_table(JB + 1, Mb)
        mk_conv = lambda BW: (s.cpoly * s.poly(list(s.pack(BW, Mb, s.Wk)))).coeffs()
        def conv_out(BW):
            """c (rows <= JB) * BW, on the block rows j <= JB and |mu| <= MB: dict of (j, mu) -> acb"""
            r = mk_conv(BW); off = s.MC + Mb; res = {}
            for (j, m) in s.ycoords:
                k = j * s.Wk + m + off; res[(j, m)] = r[k] if k < len(r) else s.zero
            return res
        if kind == "w":
            for (j, m) in s.ycoords:
                a = s.alpha(j, m); da = -acb(0, 1) * m * a * a
                p2 = s.P2[j, hwid(s.P2) + m]; cz = s.cZp[j, hwid(s.cZp) + m]
                out[s.Yix[(j, m)]] = -(da * p2 + a * cz)
            return out
        if kind == "Y":
            W1 = s.shift(s.cl, j0, m0, JB + 2, Mb)                      # c h
            BW = (s.bt * W1[1:JB + 2]); res = conv_out(BW)
            for (j, m) in s.ycoords: out[s.Yix[(j, m)]] = -s.alpha(j, m) * res[(j, m)]
            h = hwid(s.P1)
            for (p, v) in s.ccoords:
                if p >= 1 and 0 <= p - 1 - j0 and abs(v - m0) <= h and p - 1 - j0 < s.P1.shape[0]:
                    out[s.cix[(p, v)]] = -(acb(1) / 2) * rho / p * s.P1[p - 1 - j0, h + v - m0]
            out[s.Yix[(j0, m0)]] += 1
            if j0 == 0 and abs(m0) == 1: out[s.n - 1] += 1
        else:
            Zs = s.shift(s.Z, j0, m0, JB + 1, MB)                         # delta c * Z, on the block rows
            W1 = s.shift(s.Yl, j0, m0, JB + 2, Mb)                        # Y delta c
            BW = (s.bt * W1[1:JB + 2]); res = conv_out(BW)
            for (j, m) in s.ycoords: out[s.Yix[(j, m)]] = -s.alpha(j, m) * (Zs[j, MB + m] + res[(j, m)])
            h = hwid(s.Y2)
            for (p, v) in s.ccoords:
                if p >= 1 and 0 <= p - 1 - j0 and abs(v - m0) <= h and p - 1 - j0 < s.Y2.shape[0]:
                    out[s.cix[(p, v)]] = -(acb(1) / 4) * rho / p * s.Y2[p - 1 - j0, h + v - m0]
            out[s.cix[(j0, m0)]] += 1
        return out


# ---------------------------------------------------------------- real coordinates (the documented layout)

class Layout:
    """the real coordinates as nk_second.Sym documents them: for Y, a for every representative (mu >= 0, in the order j, mu),
    then b for those with mu > 0; the same for c; omega last.  Representative k of the program is the k-th smallest a index"""

    def __init__(s, eq):
        s.eq = eq; Yr = [(j, m) for (j, m) in eq.ycoords if m >= 0]; cr = [(p, v) for (p, v) in eq.ccoords if v >= 0]
        s.reps = [("Y",) + k for k in Yr] + [("c",) + k for k in cr] + [("w", 0, 0)]
        s.ia, s.ib, base = {}, {}, 0
        for tag, rr in (("Y", Yr), ("c", cr)):
            for i, k in enumerate(rr): s.ia[(tag,) + k] = base + i
            nb = 0
            for k in rr:
                if k[1] > 0: s.ib[(tag,) + k] = base + len(rr) + nb; nb += 1
            base += len(rr) + nb
        s.ia[("w", 0, 0)] = base; s.n = base + 1; assert s.n == eq.n
        s.nrep = len(s.reps); s.order = sorted(s.reps, key=lambda k: s.ia[k])    # program order: by a index

    def cidx(s, tag, j, m): return s.eq.Yix[(j, m)] if tag == "Y" else s.eq.cix[(j, m)]

    def weights(s, mutate=None):
        w = np.ones(s.n)
        kap = s.eq.kappa * (2 if mutate == "kappa" else 1)
        for k, i in list(s.ia.items()) + list(s.ib.items()):
            if k[0] == "c": w[i] = kap
        return w


def to_real_columns(eq, L, cols_c, reps, mutate=None):
    """V = Uinv Dw U in the real columns of the representatives reps: rows a then b.  cols_c: dict (tag, j, m) -> complex column
    of DF.  Returns the columns as an array of arb balls (n x len) and the largest imaginary part met"""
    from flint import arb, acb
    n = L.n; w = L.weights(mutate); out = {}; imax = 0.0
    i_ = acb(0, 1)
    def uinv(x):
        """complex column x (complex coordinates) -> (a, b) rows, complex-valued"""
        v = [acb(0)] * n
        for (tag, j, m), ia in L.ia.items():
            if tag == "w": v[ia] = x[n - 1]; continue
            if m == 0: v[ia] = x[L.cidx(tag, j, 0)]; continue
            v[ia] = (x[L.cidx(tag, j, m)] + x[L.cidx(tag, j, -m)]) / 2
            v[L.ib[(tag, j, m)]] = (x[L.cidx(tag, j, m)] - x[L.cidx(tag, j, -m)]) / (2 * i_)
        return v
    for k in reps:
        tag, j, m = k
        def wcol(cm, scale=1):                               # Dw e_(tag, j, cm): weight rows, divide by the weight of the column
            col = cols_c[(tag, j, cm)]; ci = n - 1 if tag == "w" else L.cidx(tag, j, cm)
            wi = np.ones(n)
            rowsw = np.ones(n)
            for kk, cid in list(eq.Yix.items()): rowsw[cid] = 1.0
            for kk, cid in eq.cix.items(): rowsw[cid] = eq.kappa * (2 if mutate == "kappa" else 1)
            return [col[r] * rowsw[r] / rowsw[ci] for r in range(n)]
        if tag == "w" or m == 0:
            vcols = [(L.ia[k], uinv(wcol(0)))]
        else:
            plus, minus = wcol(m), wcol(-m)
            va = uinv([a + b for a, b in zip(plus, minus)]); vb = uinv([i_ * (a - b) for a, b in zip(plus, minus)])
            vcols = [(L.ia[k], va), (L.ib[k], vb)]
        for idx, v in vcols:
            col = np.empty(n, dtype=object)
            for r in range(n):
                imax = max(imax, abs(float(v[r].imag.mid())) + float(v[r].imag.rad()))
                col[r] = v[r].real
            out[idx] = col
    return out, imax


def complex_norms(Rf, L, kind="plus", only=None):
    """weighted complex l1 norms of the columns e_(j, mu) (the program's representatives) of the real matrix Rf (n x n,
    already weighted): e(+mu) has a = 1/2, b = 1/(2i); e(-mu) has a = 1/2, b = -1/(2i); e(0) has a = 1; then U on the result"""
    n = L.n; out = np.zeros(L.nrep); sign = 1 if kind == "plus" else -1
    pairs = [(k, L.ia[k], L.ib.get(k)) for k in L.reps]
    for t, (k, ia, ib) in enumerate(pairs):
        if only is not None and t not in only: continue
        if ib is None: y = Rf[:, ia].astype(complex)
        else: y = 0.5 * Rf[:, ia] + sign * (1 / (2j)) * Rf[:, ib]
        tot = 0.0
        for (kk, ja) in L.ia.items():
            if kk[0] == "w": tot += abs(y[ja]); continue
            jb = L.ib.get(kk)
            if jb is None: tot += abs(y[ja])
            else: tot += abs(y[ja] + 1j * y[jb]) + abs(y[ja] - 1j * y[jb])
        out[t] = tot
    return out


# ---------------------------------------------------------------- compare

def program_block(ns, centre, blk, kap, Jw, Mw, keep, mutate=None):
    """run the program's block bounding in this process; returns the Bounds object (A, Al, v, colR, err in b.dd)"""
    cen = ns.load_centre(centre)
    return ns.Bounds(cen, *blk, kap[0], Jw, Mw, mutate=mutate, kout=kap[1], kfar=kap[2], dd=True, keep=keep)


def compare(centre, blk, ncols, keep, module, mutate, kap=(5.0, 4.0, 16.0), Jw=130, Mw=1000, quiet=False, out=None, stress=0):
    from flint import arb, arb_mat, acb, ctx
    t0 = time.time(); ctx.prec = PREC
    ns = load_program(module)
    say = lambda s: print(f"  [{time.time() - t0:5.0f} s] {s}", flush=True)
    if stress:
        # the splitting keeps beta = 53 - stress over 2 - 1 bits: smaller parts, so the three rounded products carry much more of
        # the result and the rounding bound is what holds the computed R to the exact one (planted rounding, same code path)
        base = ns.Left
        class LeftStress(base):
            def __init__(s, Xh, Xl, m): super().__init__(Xh, Xl, 2 ** stress)
        ns.Left = LeftStress; say(f"stress {stress}: beta = {(53 - stress) // 2 - 1}")
    b = program_block(ns, centre, blk, kap, Jw, Mw, keep)
    D = b.dd; say(f"program's block bounded: n {b.n}, rounding part {(D.colR_rep + D.err_rep).max():.3e}")
    nz = D.Dh != 0; nrm = float(np.max(np.abs(D.Dl[nz]) / np.abs(D.Dh[nz]))) / 2.0 ** -53; orph = int(((D.Dh == 0) & (D.Dl != 0)).sum())
    say(f"DF normalized: largest |lo| / (U |hi|) {nrm:.4f} (must be at most 1), entries with hi = 0 and lo != 0: {orph}")
    assert nrm <= 1.0 and orph == 0, "DF is not a normalized double-double: the bound's A_l D_l term is not covered"
    eq = Eq(read_centre(centre), *blk, kap[0], mutate); L = Layout(eq); assert L.n == b.n, (L.n, b.n)
    # the program's representative t is the t-th smallest a index: check the layout against its Coords
    assert D.C.nrep == L.nrep
    # columns to compute: all the representatives or a sample that holds the chunk edges, the omega column, mu = 0, the largest-v ones
    reps_all = L.order
    if ncols == "all": sel = list(range(L.nrep))
    else:
        k = int(ncols); rng = np.random.default_rng(5); edges = [t for t in (0, 1, 511, 512, 513, 1023, 1024, 1025, L.nrep - 2, L.nrep - 1) if t < L.nrep]
        zero_mu = [t for t, r in enumerate(reps_all) if r[0] == "c" and r[2] == 0][:3] + [t for t, r in enumerate(reps_all) if r[0] == "c" and r[2] == 0][-2:]
        top = list(np.argsort(-(D.colR_rep + D.err_rep))[:4])
        sel = sorted(set(edges + zero_mu + top + [int(x) for x in rng.choice(L.nrep, k, replace=False)]))
    need = set()
    for t in sel:
        tag, j, m = reps_all[t]; need.add((tag, j, m))
        if tag != "w" and m != 0: need.add((tag, j, -m))
        if tag == "w": need.add(("w", 0, 0))
    cols_c = {}
    for i, key in enumerate(sorted(need)):
        tag, j, m = key
        cols_c[key] = eq.column(tag, j, m)
        if i % 200 == 199: say(f"{i + 1} of {len(need)} columns of DF")
    say(f"{len(need)} columns of DF formed")
    # the symmetry DF(x(+)) <-> conj DF(x(-)) as a check of the real form claim
    asym = 0.0
    for key in need:
        tag, j, m = key
        if tag == "w" or m == 0 or (tag, j, -m) not in cols_c: continue
        c1, c2 = cols_c[key], cols_c[(tag, j, -m)]
        for r in range(0, eq.n, max(1, eq.n // 50)):
            ra = eq.ycoords[r] if r < eq.nY else eq.ccoords[r - eq.nY] if r < eq.n - 1 else None
            if ra is None: continue
            rm = eq.Yix[(ra[0], -ra[1])] if r < eq.nY else eq.cix[(ra[0], -ra[1])]
            d = c1[r] - c2[rm].conjugate(); asym = max(asym, abs(float(d.real.mid())) + abs(float(d.imag.mid())))
    say(f"largest |DF(x(j, mu); row r) - conj DF(x(j, -mu); row r')| over sampled entries: {asym:.2e}")
    vcols, imax = to_real_columns(eq, L, cols_c, [reps_all[t] for t in sel], mutate)
    say(f"real form: largest imaginary part of Uinv Dw U over the columns {imax:.2e}")
    # mutations of the second implementation's DF, after the real form was checked
    mu_idx = list(vcols)
    if mutate == "dfentry":
        c0 = mu_idx[len(mu_idx) // 2]; r0 = int(np.argmax([abs(float(x.mid())) for x in vcols[c0]])); vcols[c0][r0] = vcols[c0][r0] * (1 + arb(10) ** -12)
    if mutate == "omegacol" and L.n - 1 in vcols:
        vcols[L.n - 1][:] = arb(0)
    # R = I - A V on the selected real columns; A from the program in its real coordinates (Ah + Al exact)
    Ah, Al = D.A, (D.Al if D.Al.shape[0] > 1 else None)
    cols_r = sorted(vcols); Vm = arb_mat(L.n, len(cols_r), [vcols[c][r] for r in range(L.n) for c in cols_r])
    del vcols, cols_c
    Rf = np.zeros((L.n, L.n)); rad = 0.0
    step = 250
    for i0 in range(0, L.n, step):
        rows = range(i0, min(i0 + step, L.n))
        ent = []
        for r in rows:
            for k2 in range(L.n):
                x = arb(float(Ah[r, k2]))
                if Al is not None and Al[r, k2] != 0: x = x + arb(float(Al[r, k2]))
                ent.append(x)
        Ar = arb_mat(len(rows), L.n, ent); P = Ar * Vm
        for ii, r in enumerate(rows):
            for jj, c in enumerate(cols_r):
                val = -P[ii, jj] + (1 if r == c else 0)
                Rf[r, c] = float(val.mid()); rad = max(rad, float(val.rad()))
        say(f"rows {i0}..{rows[-1]} of A times DF")
    say(f"largest radius of an entry of R: {rad:.2e}")
    # the weights in A are the program's own (kappa on c rows and columns); Vm was weighted with mine, so a disagreement shows in R
    selset = set(sel); mine_p, mine_m = complex_norms(Rf, L, "plus", selset), complex_norms(Rf, L, "minus", selset)
    # program: columns of the representatives in its order
    prog_R, prog_e = D.colR_rep, D.err_rep
    ok = True; worst_under = 0.0; worst_over = 0.0; rows_out = []
    pairs_ok = 0.0
    for t in sel:
        a, e, m1, m2 = prog_R[t], prog_e[t], mine_p[t], mine_m[t]
        mine = max(m1, m2); pairs_ok = max(pairs_ok, abs(m1 - m2) / max(mine, 1e-300))
        worst_under = max(worst_under, mine - (a + e))              # > 0: the program is below this
        worst_over = max(worst_over, (a + e) - mine)
    sa = np.array(sel); mm = np.maximum(mine_p[sa], mine_m[sa]); dif = np.abs(prog_R[sa] - mm)
    slack = float(np.min(prog_e[sa] / np.maximum(dif, 1e-300)))
    say(f"|program's R norm - mine| over the compared columns: largest {dif.max():.3e}; the bound err over that difference, smallest {slack:.3e}")
    if out: np.savez(out + ".npz", sel=sa, mine=mm, colR=prog_R[sa], err=prog_e[sa], v=D.v[sa])
    # v: the weighted complex column norms of A (Ah + Al) found here, against the program's v (which feeds every window class)
    Af = D.A + (D.Al if D.Al.shape[0] > 1 else 0.0)
    vmine = np.maximum(complex_norms(Af, L, "plus", selset), complex_norms(Af, L, "minus", selset)); vprog = D.v
    v_under = float(np.max(vmine[sel] / vprog[sel]))
    say(f"largest (my column norm of A) / (the program's v) over the compared columns: {v_under:.12f}; largest mine {vmine[sel].max():.4e}, program's {vprog[sel].max():.4e}")
    say(f"largest R norm found here {max(mine_p[sel].max(), mine_m[sel].max()):.3e}")
    say(f"columns compared {len(sel)}; largest (mine - program's R norm plus bound) {worst_under:.3e}; largest (program's - mine) {worst_over:.3e}; "
        f"largest relative difference between my e(+mu) and e(-mu) norms {pairs_ok:.2e}")
    # block class per column: mine plus the program's leave
    Bb = b.B; bY, bC, _ = b.window(True); leave = np.concatenate([bY[Bb.yj, Mw + Bb.ym], bC[Bb.cj, Mw + Bb.cm]])
    colR, err = b.block_part(); of = D.C.of
    prog_cls = (colR[:-1] + err[:-1] + leave); cl_prog = float(prog_cls.max())
    mine_cls = max(float(max(mine_p[t], mine_m[t]) + leave[min(np.where(of == t)[0][0], len(leave) - 1)]) for t in sel if reps_all[t][0] != "w")
    say(f"block class (without the omega column): program's {cl_prog:.9f} (all columns); mine over the compared columns {mine_cls:.9f}")
    good = worst_under <= 0 and slack >= 1.0 and worst_over <= 1e-5 and imax < 1e-60 and asym < 1e-60 and v_under <= 1.0
    rec = dict(blk=blk, n=b.n, columns=len(sel), imag=imax, asym=asym, worst_under=worst_under, worst_over=worst_over, prog_class=cl_prog, mine_class=mine_cls,
               rounding=float((colR + err).max()), slack=slack, maxdiff=float(dif.max()), v_ratio=v_under, R_mine=float(max(mine_p[sel].max(), mine_m[sel].max())), seconds=time.time() - t0, mutate=mutate, ok=bool(good))
    if out: json.dump(rec, open(out, "w"), indent=1)
    print(f"compare {'passes' if good else 'FAILS'}")
    return good




def chunks(centre, blk):
    """DF and A of the program with DD_BLOCK and ROWS made small against the defaults: DF must agree to 2^-85 of its column's largest entry (the
    chunk edges of the column loops and the row slices of A are crossed at this size, which the defaults do not at n = 1334)"""
    ns = load_program(); res = {}
    for tag, db, rows in (("default", ns.DD_BLOCK, ns.ROWS), ("small", 48, 200)):
        ns.DD_BLOCK, ns.ROWS = db, rows
        b = program_block(ns, centre, blk, (5.0, 4.0, 16.0), 130, 1000, None)
        res[tag] = (b.dd.Dh.copy(), b.dd.Dl.copy(), b.dd.colR_rep.copy(), b.dd.err_rep.copy(), b.dd.R0max)
    (h1, l1, c1, e1, _), (h2, l2, c2, e2, _) = res["default"], res["small"]
    hi_same = bool((h1 == h2).all()); cm = np.abs(h1).max(0, keepdims=True)
    rel = float(((np.abs((h1 - h2) + (l1 - l2))) / cm).max())              # the value hi + lo, entry by entry (hi may flip at a tie)
    dc = np.abs(c1 - c2).max(); de = np.abs(e1 / e2 - 1).max()
    print(f"chunks: DF hi identical bit for bit: {hi_same}; hi + lo differs (the BLAS orders its rounded products by the matrix shape) by at most "
          f"{rel:.2e} of the column's largest |hi| (2^-85 = {2.0 ** -85:.2e}); largest |colR default - small| {dc:.2e}; relative change of err {de:.2e}")
    return rel < 2.0 ** -85 and dc < 1e-9


# ---------------------------------------------------------------- faults

FAULTS = [
    ("splitpart", "a split part dropped from the product", "        for x, z in zip(s.P, parts): lo += x @ z\n", "        for x, z in list(zip(s.P, parts))[:2]: lo += x @ z\n"),
    ("gam_n1", "gam(n + 8) taken at n = 1", "for a, z in zip(sums, parts)) * gam(n + 8)", "for a, z in zip(sums, parts)) * gam(1 + 8)"),
    ("colsum_rows", "column sums of A taken over rows", "a_abs = np.abs(s.A).sum(0) + (np.abs(s.Al).sum(0) if s.Al.shape[0] > 1 else 0)", "a_abs = np.abs(s.A).sum(1) + (np.abs(s.Al).sum(1) if s.Al.shape[0] > 1 else 0)"),
    ("mu0_bound", "mu = 0 column counted once in the error bound", "out[p] += cs[n:]; out[~p] *= 2", "out[p] += cs[n:]; out[~p] *= 1"),
    ("mu0_norm", "mu = 0 column counted once in the norm of R and of A", "out[~p] = 2 * np.hypot(x[ra], x[rb]).sum(0) + np.abs(x[r1]).sum(0)", "out[~p] = 1 * np.hypot(x[ra], x[rb]).sum(0) + np.abs(x[r1]).sum(0)"),
    ("al_not_in_a", "the second part of A left out of the column sums of |A|", "a_abs = np.abs(s.A).sum(0) + (np.abs(s.Al).sum(0) if s.Al.shape[0] > 1 else 0)", "a_abs = np.abs(s.A).sum(0)"),
    ("al_not_in_v", "the second part of A left out of the column norms v", "if Al is not None: s.v[reps] += s.C.bound(lo_sums[cols], p)", "if False: s.v[reps] += s.C.bound(lo_sums[cols], p)"),
    ("df_not_with_A", "DF's error term not contracted with |A|", "wform = [(a_abs @ r, t) for r, t in s.form]", "wform = [(r.max(), t) for r, t in s.form]"),
    ("al_term", "the rounding of Al Dh left out", "if i0 == 0: e += (gam(n + 8) + 2 * U) * (wl @ np.abs(Dh))", "if i0 == -1: e += (gam(n + 8) + 2 * U) * (wl @ np.abs(Dh))"),
    ("beta_nolog", "beta without the log2 n term", "s.beta = (53 - int(np.ceil(np.log2(m)))) // 2 - 1", "s.beta = 53 // 2 - 1"),
    ("twosum_term", "the two-sum term left out", "e += 32 * U * U * (sum(sums) @ np.abs(Dh))", "e += 0"),
    ("eps_op", "EPS_OP at 2^-120", "EPS_OP = 2.0 ** -98 ", "EPS_OP = 2.0 ** -120 "),
    ("df_factor", "the 1/2 of the c rows' Y columns taken as 1/4 (a wrong DF)", '((Y, 0, "P1", "0.5"), (c, Y.nr, "Y2", "0.25"))', '((Y, 0, "P1", "0.25"), (c, Y.nr, "Y2", "0.25"))'),
    ("gauge", "the gauge row 2 a taken as a", "Dh[n - 1, i01] = 2.0", "Dh[n - 1, i01] = 1.0"),
    ("omega_sign", "the omega column of DF entered with the wrong sign", "Dh[:Y.nr, n - 1] = np.concatenate([g[0][0], g[1][0]]); Dl[:Y.nr, n - 1] = np.concatenate([g[0][1], g[1][1]])",
     "Dh[:Y.nr, n - 1] = -np.concatenate([g[0][0], g[1][0]]); Dl[:Y.nr, n - 1] = -np.concatenate([g[0][1], g[1][1]])"),
    ("cdirect", "the direct term (delta c) Z left out of the Y rows of the c columns", "hi, lo = add2((hi, lo), zr)", "hi, lo = hi, lo"),
]


SAMPLER_OLD = "        rng = np.random.default_rng(1); return [int(x) for x in rng.choice(s.C.nrep, 3, replace=False)]\n"
SAMPLER_NEW = ("        rng = np.random.default_rng(1); C = s.C; pick = [int(x) for x in rng.choice(C.nrep, 3, replace=False)]\n"
               "        return sorted(set(pick + [0, int(np.where(C.rep_b < 0)[0][0]), C.nrep - 1]))   # Y(0, 1), a mu = 0 column, omega\n")


def run_faults(centre, blk, wdir, names, ncols, stress=0, oldsample=False):
    """each fault in its own copy; the copy's `block` and this script's compare against it, one after the other"""
    src = open(os.path.join(HERE, "nk_second.py")).read(); os.makedirs(wdir, exist_ok=True); rows = []
    if oldsample: assert src.count(SAMPLER_NEW) == 1; src = src.replace(SAMPLER_NEW, SAMPLER_OLD)
    for name, what, old, new in FAULTS:
        if names and name not in names: continue
        assert src.count(old) == 1, f"{name}: the text to replace occurs {src.count(old)} times"
        d = os.path.join(wdir, name); os.makedirs(d, exist_ok=True); path = os.path.join(d, "nk_second.py")
        open(path, "w").write(src.replace(old, new))
        r1 = subprocess.run([sys.executable, path, "block", "--centre", centre, "--blk", ",".join(map(str, blk)), "--out", os.path.join(d, "block.json")],
                            capture_output=True, text=True)
        chk = re.findall(r"dd check (passes|FAILS) \(largest difference/bound ([0-9.e+-]+)\)", r1.stdout)
        rnd = re.findall(r"rounding part \(largest column\) ([0-9.e+-]+)", r1.stdout)
        cls = re.findall(r"block class without the omega column ([0-9.]+)", r1.stdout)
        r2 = subprocess.run([sys.executable, os.path.abspath(__file__), "compare", centre, "--blk", ",".join(map(str, blk)), "--cols", str(ncols),
                             "--module", path, "--keep", os.path.join(d, "keep"), "--out", os.path.join(d, "compare.json"), "--stress", str(stress)], capture_output=True, text=True)
        rec = json.load(open(os.path.join(d, "compare.json"))) if os.path.exists(os.path.join(d, "compare.json")) else {}
        row = dict(name=name, what=what, block_exit=r1.returncode, check_dd=(chk[0] if chk else ("error",)), rounding=rnd[0] if rnd else "", cls=cls[0] if cls else "",
                   compare_exit=r2.returncode, slack=rec.get("slack"), worst_under=rec.get("worst_under"), maxdiff=rec.get("maxdiff"), v_ratio=rec.get("v_ratio"), prog_class=rec.get("prog_class"))
        if r1.returncode not in (0, 1) or not chk: row["block_err"] = r1.stderr[-300:]
        print(json.dumps(row), flush=True); rows.append(row)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("split"); s.add_argument("--n", type=int, default=16464); s.add_argument("--mutate", default=None, choices=["beta"])
    q = sub.add_parser("rounding"); q.add_argument("--n", type=int, default=300); q.add_argument("--stress", type=int, default=39); q.add_argument("--mutate", default=None, choices=["gam1", "noXr"], help="not controls: neither fires")
    m = sub.add_parser("md"); m.add_argument("--mutate", default=None, choices=["eps"])
    c = sub.add_parser("compare"); c.add_argument("centre"); c.add_argument("--blk", required=True); c.add_argument("--cols", default="all")
    c.add_argument("--keep", default=None); c.add_argument("--module", default=None); c.add_argument("--out", default=None)
    c.add_argument("--mutate", default=None, choices=["dfentry", "omegacol", "kappa"]); c.add_argument("--stress", type=int, default=0)
    k = sub.add_parser("chunks"); k.add_argument("centre"); k.add_argument("--blk", required=True)
    f = sub.add_parser("faults"); f.add_argument("centre"); f.add_argument("--blk", required=True); f.add_argument("--dir", required=True)
    f.add_argument("--only", default=""); f.add_argument("--cols", default="40"); f.add_argument("--stress", type=int, default=0); f.add_argument("--oldsample", action="store_true")
    a = ap.parse_args()
    ints = lambda x: tuple(int(v) for v in x.split(","))
    if a.cmd == "split": return 0 if split_check(a.n, a.mutate) else 1
    if a.cmd == "rounding": return 0 if rounding_check(a.n, a.stress, a.mutate) else 1
    if a.cmd == "md": return 0 if md_check(a.mutate) else 1
    if a.cmd == "chunks": return 0 if chunks(a.centre, ints(a.blk)) else 1
    if a.cmd == "faults":
        run_faults(a.centre, ints(a.blk), a.dir, [x for x in a.only.split(",") if x], a.cols, a.stress, a.oldsample); return 0
    if a.cmd == "compare": return 0 if compare(a.centre, ints(a.blk), a.cols, a.keep, a.module, a.mutate, out=a.out, stress=a.stress) else 1


if __name__ == "__main__":
    raise SystemExit(main())
