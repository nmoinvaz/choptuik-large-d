"""Step 6 of #1126: the Taylor radii in x of F0 and of the band E F1 along [0, x_l], the steps a fixed truncation needs,
and where today's taylor_steps go.

In the interior every field is F0 + E F1 + ... with E = x^-n (1 - x^2)^(n/2) (derive_s.py checks 7, 13, 14). F0 obeys
form S's own equations; F1 obeys the G-frame system of check 13, whose exponents at the centre are 1 (vector P = M,
E x = x^(1-n): singular) and 1 + n (E x^(1+n) = x (1 - x^2)^(n/2): regular, one more member of the regular family that
F0's series already spans). So the regular solution is F0 alone with F1 = 0 (check 14), and F0 is form S's centre
series.

  - F0 is the regular solution through the state's centre data (p1, c0, Delta): form_s.rs `centre_series_s`'s
    recurrence in float64 (scale 1), whose order-k matrix divides the fast direction by k - 1 + n. It is checked
    against the state's node values, and its rows against form S's equations at test points.
  - F1 is the G-frame centre series with exponent 1 from P_1 = M_1 = cos theta, and at order k
    c0 [[1-k+n/2, -n/2], [n/2, k-1-n/2]] (P_k, M_k) = -(lower orders), then Bt_k from the B row, dG_k and
    C_k = (dG_k + n sum_l C_(k-2l))/(k - n). Its rows are checked against the G-frame equations, which this script
    forms in sympy by linearizing form S at F0 + eps E F1 and dividing by E (as derive_s.py check 13 does; E stays an
    undefined function with E' = n S0' E, so it cancels exactly and no x^-n reaches float64). Its
    root-test radius is reported; its harmonic j carries (1 - x^2)^(-i omega j), so its local steps are modeled by
    the top harmonic's factor (1 - x^2)^(-i alpha), alpha = omega (2M - 1), whose Taylor coefficients are exact.
  - F0's Taylor coefficients about x0 come from its series on the circle |x - x0| = 0.85 R_c - x0 by FFT (N points):
    a_k = FFT_k / r^k. A coefficient below 1e-13 of the circle's largest value is replaced by Cauchy's bound max|f|/r^k,
    which can only shorten the step, so a count with bounds is an upper bound. The norm is hp's coef_norm: the
    largest |a_k| over the fields p, m, c, a = B^-1/2 and the theta points.
  - The steps follow hp's planner (hp/src/model.rs plan_path): from the last two orders (kt - 1, kt),
    h = min((tol/e1)^(1/(kt-1)), (tol/e2)^(1/kt), hmax), the rest of the segment when h reaches it, half the rest when
    h > 0.6 rest; segments between the state's nodes, plus [0, nodes[0]].
  - Today's steps: a Taylor stepper about x0 > 0 carries the fast mode exp(n (S0(x) - S0(x0))) at the size delta its
    data hold off the slow solution, and its order-k coefficient is delta |fast_k(x0)| ~ delta (n|S0'|)^k/k!, far
    above F0's. Inverting the planner on each of today's steps (meta segs) gives delta_i = min_k tol/(h_i^k
    |fast_k(x_i)|). The law: delta decays as E from the node's seed, ln delta_i = n S0(x_i) + const, down to a floor at
    the double-double rounding.
  - One centre series to x_l: per field, the first order K0 from which every term |a_k| x_l^k, with the geometric tail
    of the root-test radius, stays below tol of the field's value at x_l; and the largest term over that value (the
    cancellation the sum has).
  - The effective radius at order kt along [0, x_l], R_kt = (|a_0|/|a_kt|)^(1/kt), the quantity a step scales with
    (h = R_kt tol^(1/kt) for one field). Where F0's a_kt is below the circle's resolution, R_kt is a lower bound.

Pass criteria, fixed before the runs:
  - the F0 series matches the state's node values at every node inside 0.85 R_c to 1e-10 of their size, and both
    series' rows vanish at the test points to 1e-10 of their largest term (float64; a nonfinite term fails its row);
    otherwise the run fails;
  - --planted: f = R/(R - x) on every lane, given as its series to order K, through the same circle and planner
    code; the step counts must equal those from the exact coefficients R/(R - x0)^(k+1) at R = 1.0, 1.5 and 4;
    --mutate=radius divides the FFT by (1.1 r)^k and must FAIL;
  - --mutate=n forms F0 with 1.2 n and must fail the node match; --mutate=g flips the sign of the fast entries of
    F1's order-k matrix and must fail F1's rows;
  - feasibility (Nathan's bar, judged on the runs together): the factored step count grows by at most 2x from D 10^3 to
    10^5, at tol 1e-64 and order 36, without hp's cap hmax = 0.05 (the capped counts are reported too).
Set after D 1000's first run, before the other D (that run's criterion, the planner on F0 + 2^-104 E within 15% of
today's count per segment, failed at 0.244: it leaves out each node's seed; it is now reported as the plateau model):
  - the seed law on each of today's segments: at least 5 transient steps (delta_i > 30 floor), the slope of ln delta_i
    against n S0(x_i) over them within 0.05 of 1, and the floor (the median delta_i over the segment's second half)
    within 2^+-12 of 2^-104 (double-double; float64 rounding is 2^-52, the plan's truncation 1e-40 = 2^-133);
    --mutate=seed inverts with 1.5 n and --mutate=steps uses equal steps, and each must FAIL.

    python3 interior_s.py --planted [--mutate=radius]
    python3 interior_s.py STATE.npz [--K 300] [--N 128] [--kt 36] [--tols 1e-64,1e-40] [--mutate=n|g|seed|steps]
        [--out OUT.json]

Exit status 1 when a check fails.
"""
import json
import math
import sys
import time

import numpy as np
import sympy as sp

sys.path.insert(0, __file__.rsplit("/", 1)[0] + "/../../ref/inner")
from profile_s import opts  # noqa: E402


def dmat_odd(M):
    N = 2 * M
    D = np.zeros((M, M))
    for i in range(M):
        for j in range(M):
            v = 0.0
            for jj, sgn in ((j, 1.0), (j + M, -1.0)):
                if jj != i:
                    v += sgn * 0.5 * (-1.0) ** (i - jj) / np.tan((i - jj) * np.pi / N)
            D[i, j] = v
    return D


def dmat_even(M):
    D = np.zeros((M, M))
    for i in range(M):
        for j in range(M):
            if i != j:
                D[i, j] = (-1.0) ** (i - j) / np.tan((i - j) * np.pi / M)
    return D


def load(path):
    d = np.load(path, allow_pickle=True)
    mt = json.loads(str(d["meta"]))
    parts = [d[k].astype(float) for k in ("zh", "zl", "z2", "z3", "z4", "z5", "z6", "z7") if k in d.files]
    return mt, sum(parts[1:], parts[0])


def conv(A, B, k, lo=0, hi=None):
    """sum_(i=lo)^(hi) A[i] B[k-i], lane-wise (hi defaults to k)"""
    hi = k if hi is None else hi
    if hi < lo:
        return np.zeros(A.shape[1])
    return np.einsum("im,im->m", A[lo:hi + 1], B[k - hi:k - lo + 1][::-1])


def centre0(p1, c0, om, n, M, K, Do, Ainv):
    """F0: form_s.rs centre_series_s in float64, scale 1"""
    Z = lambda: np.zeros((K + 2, M))  # noqa: E731
    pp, mm, cc, bb, ia, q, dmx = Z(), Z(), Z(), Z(), Z(), Z(), Z()
    bb[0] = 1
    ia[0] = 1
    cc[0] = c0
    pp[1] = p1
    mm[1] = -p1
    nh = n / 2
    for k in range(2, K + 1):
        dp = om * (Do @ pp[k - 1])
        dm = om * (Do @ mm[k - 1])
        w = np.arange(k - 1, 0, -1)[:, None]
        s1p = (cc[1:k] * pp[k - 1:0:-1] * w).sum(0)
        s1m = (cc[1:k] * mm[k - 1:0:-1] * w).sum(0)
        xpx = pp[k - 1] * (k - 1) - s1p
        xmx = mm[k - 1] * (k - 1) + s1m
        jw = np.arange(1, k + 1)[:, None]
        xcxp = (cc[1:k + 1] * pp[k - 1::-1] * jw).sum(0)
        xcxm = (cc[1:k + 1] * mm[k - 1::-1] * jw).sum(0)
        cp = (cc[:k + 1] * pp[k::-1]).sum(0)
        cm = (cc[:k + 1] * mm[k::-1]).sum(0)
        cpm = cp + cm
        r3 = dp + xpx - xcxp + cp - nh * cpm
        r4 = dm + xmx + xcxm - cm + nh * cpm
        mu11, mu12, mu21, mu22 = 1 - k - nh, -nh, nh, k - 1 + nh
        det = -(k - 1) * (k - 1 + n)
        pp[k] = (mu12 * r4 - mu22 * r3) / c0 / det
        mm[k] = (mu21 * r3 - mu11 * r4) / c0 / det
        dmx[k] = (pp[:k + 2] * pp[k + 1::-1]).sum(0) - (mm[:k + 2] * mm[k + 1::-1]).sum(0)
        q[k] = (pp[:k + 1] * pp[k::-1]).sum(0) + (mm[:k + 1] * mm[k::-1]).sum(0) - (cc[:k + 1] * dmx[k::-1]).sum(0)
        bb[k] = Ainv @ (q[1:k + 1] * bb[k - 1::-1]).sum(0)
        ia[k] = -(bb[1:k + 1] * ia[k - 1::-1]).sum(0)
        cc[k] = (n - 1) / k * (cc[:k] * ia[k:0:-1]).sum(0)
    return dict(p=pp[:K + 1], m=mm[:K + 1], c=cc[:K + 1], B=bb[:K + 1], ia=ia[:K + 1], q=q[:K + 1], dmx=dmx[:K + 1])


def centre1(F0, f, om, n, M, K, Do, Ainv, mutate_g=False):
    """F1 in the G frame, exponent 1 (P_1 = M_1 = f)"""
    pp, mm, cc, bb, ia, q, dmx = (F0[k] for k in ("p", "m", "c", "B", "ia", "q", "dmx"))
    c0 = cc[0]
    Z = lambda: np.zeros((K + 1, M))  # noqa: E731
    P, Mm, C, Bt, dq, dG = Z(), Z(), Z(), Z(), Z(), Z()
    SP, SM, SC = Z(), Z(), Z()  # sum_(l >= 0) X_(i - 2l)
    WP, WM = Z(), Z()  # (D + x lambda) X at order i = i X_i - n SX_i
    ks = np.arange(K + 1)[:, None]
    Dp, Dm, G = ks * pp, ks * mm, ks * cc
    pm = pp + mm
    iam1 = ia.copy()
    iam1[0] -= 1
    ia2 = np.array([conv(ia, ia, k) for k in range(K + 1)])
    cia2 = np.array([conv(cc, ia2, k) for k in range(K + 1)])
    nh = n / 2
    sg = -1.0 if mutate_g else 1.0
    for k in range(1, K + 1):
        if k == 1:
            P[1], Mm[1] = f, f
        else:
            S2P = SP[k - 2]
            S2M = SM[k - 2]
            rp = (WP[k - 1] + c0 * n * S2P - conv(cc, WP, k, 1) - conv(C, Dp, k, 0, k - 1) + om * (Do @ P[k - 1])
                  - conv(dG, pp, k, 0, k - 1) - conv(G, P, k, 1) + conv(C, pp, k, 0, k - 1) + conv(cc, P, k, 1)
                  - nh * (conv(C, pm, k, 0, k - 1) + conv(cc, P + Mm, k, 1)))
            rm = (WM[k - 1] - c0 * n * S2M + conv(cc, WM, k, 1) + conv(C, Dm, k, 0, k - 1) + om * (Do @ Mm[k - 1])
                  + conv(dG, mm, k, 0, k - 1) + conv(G, Mm, k, 1) - conv(C, mm, k, 0, k - 1) - conv(cc, Mm, k, 1)
                  + nh * (conv(C, pm, k, 0, k - 1) + conv(cc, P + Mm, k, 1)))
            a11, a12, a21, a22 = c0 * (1 - k + nh), -c0 * nh * sg, c0 * nh * sg, c0 * (k - 1 - nh)
            det = a11 * a22 - a12 * a21
            P[k] = (-rp * a22 + a12 * rm) / det
            Mm[k] = (-a11 * rm + a21 * rp) / det
        SP[k] = P[k] + (SP[k - 2] if k >= 2 else 0)
        SM[k] = Mm[k] + (SM[k - 2] if k >= 2 else 0)
        WP[k] = k * P[k] - n * SP[k]
        WM[k] = k * Mm[k] - n * SM[k]
        # dq = 2 p P + 2 m M - C (p^2 - m^2)/x - c 2 (p P - m M)/x
        # [2 (p P - m M)/x]_l = 2 sum_(i=1)^l (p_i P_(l+1-i) - m_i M_(l+1-i)) (P_0 = M_0 = 0)
        T = lambda l: 2 * (conv(pp, P, l + 1, 1, l) - conv(mm, Mm, l + 1, 1, l))  # noqa: E731
        dq[k] = (2 * conv(pp, P, k) + 2 * conv(mm, Mm, k) - conv(C, dmx, k, 0, k - 1)
                 - sum(cc[j] * T(k - j) for j in range(k + 1)))
        Bt[k] = Ainv @ (conv(q, Bt, k, 1) + conv(dq, bb, k))
        dG[k] = (n - 1) * (conv(C, iam1, k, 0, k - 1) - conv(cia2, Bt, k))
        C[k] = (dG[k] + n * (SC[k - 2] if k >= 2 else 0)) / (k - n)
        SC[k] = C[k] + (SC[k - 2] if k >= 2 else 0)
    return dict(P=P, M=Mm, C=C, Bt=Bt)


def ev(A, x):
    """value and x-derivative of sum_k A[k] x^k (lanes), x scalar (real or complex)"""
    v = np.zeros(A.shape[1], dtype=complex if isinstance(x, complex) else float)
    d = np.zeros_like(v)
    for k in range(A.shape[0] - 1, -1, -1):
        d = d * x + v
        v = v * x + A[k]
    return v, d


def evN(A, xs):
    """sum_k A[k] x^k on the points xs (N,), lanes (M,): (N, M)"""
    v = np.zeros((len(xs), A.shape[1]), dtype=complex)
    for k in range(A.shape[0] - 1, -1, -1):
        v = v * xs[:, None] + A[k]
    return v


def circle_r(Rc, x0):
    """the circle |x - x0| = r stays inside 0.85 of the series' disc"""
    return 0.85 * Rc - x0


def form_s(p, m, c, B, x, n, om, th):
    G = (n - 1) * c * (1 / B - 1)
    q = ((x - c) * p**2 + (x + c) * m**2) / x
    E1 = x * sp.diff(c, x) - G
    E3 = x * (x - c) * sp.diff(p, x) + om * x * sp.diff(p, th) - G * p + c * p - (n / 2) * c * (p + m)
    E4 = x * (x + c) * sp.diff(m, x) + om * x * sp.diff(m, th) + G * m - c * m + (n / 2) * c * (p + m)
    E5 = om * sp.diff(B, th) - ((n - 1) + q) * B + (n - 1)
    return E1, E3, E4, E5


def rows_sym():
    """form S's rows at F0 and the G-frame rows of F1 (d/d eps at F0 + eps E F1, over E), lambdified term by term"""
    x, n, om, th, eps = sp.symbols("x n omega theta epsilon")
    nm = ("p0", "m0", "c0", "B0", "p1", "m1", "c1", "B1")
    fn = {k: sp.Function(k)(x, th) for k in nm}
    E = sp.Function("E")(x)  # E = x^-n (1 - x^2)^(n/2), kept unevaluated: x^-n overflows float64 at x < 1
    F = [fn[k + "0"] + eps * E * fn[k + "1"] for k in ("p", "m", "c", "B")]
    rows0 = form_s(fn["p0"], fn["m0"], fn["c0"], fn["B0"], x, n, om, th)
    rows1 = []
    for r in form_s(*F, x, n, om, th):
        r1 = sp.diff(r, eps).subs(eps, 0).doit().subs(sp.Derivative(E, x), -n / (x * (1 - x**2)) * E)  # E' = n S0' E
        r1 = sp.expand(r1 / E)
        assert not r1.has(E), "E must cancel from the G-frame row"
        rows1.append(r1)
    syms = {}
    rep = {}
    for k in nm:
        f = fn[k]
        for tag, d in (("", f), ("_x", sp.Derivative(f, x)), ("_t", sp.Derivative(f, th))):
            s = sp.Symbol(k + tag)
            syms[k + tag] = s
            if tag:
                rep[d] = s
    args = [x, n, om] + [syms[k + t] for k in nm for t in ("", "_x", "_t")]

    def frz(e):
        e = e.doit().subs(rep)
        for k in nm:
            e = e.subs(fn[k], syms[k])
        return sp.expand(sp.powsimp(sp.expand(e), force=True))

    out = []
    for r in list(rows0) + rows1:
        terms = sp.Add.make_args(frz(r))
        out.append([sp.lambdify(args, t, "numpy") for t in terms])
    return out


def row_check(rows, vals, x, n, om):
    """largest |row| over its largest term, over the 8 rows (F0's 4, F1's 4)"""
    nm = ("p0", "m0", "c0", "B0", "p1", "m1", "c1", "B1")
    args = [x, n, om] + [vals[k + t] for k in nm for t in ("", "_x", "_t")]
    res = []
    for terms in rows:
        tv = [np.broadcast_to(np.asarray(t(*args), dtype=float), vals["p0"].shape) for t in terms]
        tot = np.abs(sum(tv))
        sc = max(np.abs(v).max() for v in tv)
        fin = all(np.isfinite(v).all() for v in tv) and np.isfinite(sc) and sc > 0
        res.append(float(tot.max() / sc) if fin else math.inf)  # a nonfinite term fails the row
    return res


def circle_coefs(series, x0, r, N, kmax, fields, scale, mutate_r=False):
    """Taylor coefficients about x0 of the listed fields over scale, from their series on |x - x0| = r; returns
    (e_k, resolved)"""
    phi = 2 * np.pi * np.arange(N) / N
    xs = x0 + r * np.exp(1j * phi)
    vals = [fdef(series, xs) for fdef in fields]  # (N, lanes) each
    big = max(np.abs(v).max() for v in vals)
    rr = 1.1 * r if mutate_r else r
    e = np.zeros(kmax + 1)
    res = np.ones(kmax + 1, dtype=bool)
    for v in vals:
        a = np.fft.fft(v, axis=0) / N  # a_k r^k
        for k in range(kmax + 1):
            ak = np.abs(a[k]).max()
            if ak < 1e-13 * big:
                res[k] = False
                ak = big  # Cauchy: |a_k| r^k <= max|f|
            e[k] = max(e[k], ak / rr**k / scale)
    return e, res


def plan(ecoef, xa, xb, tol, kt, hmax):
    """hp's plan_path on coefficient norms ecoef(x) -> e (orders 0..kt); returns (steps, list of (x, h, bound))"""
    x, steps, trace = xa, 0, []
    while xb - x > 1e-15:
        e, res = ecoef(x)
        e1, e2 = max(e[kt - 1], 1e-300), max(e[kt], 1e-300)
        h = min((tol / e1) ** (1 / (kt - 1)), (tol / e2) ** (1 / kt), hmax)
        rest = xb - x
        if h >= rest:
            h = rest
        elif h > 0.6 * rest:
            h = 0.5 * rest
        trace.append((x, h, not (res[kt - 1] and res[kt])))
        x = xb if h == rest else x + h
        steps += 1
    return steps, trace


def radius(series, names):
    """root-test radius of the series: the slope of log10 max|a_k| over k in [K/2, K]"""
    nr = np.max([np.abs(series[k]).max(1) for k in names], axis=0)
    K = len(nr) - 1
    ks = np.arange(K // 2, K + 1)
    ok = nr[ks] > 0
    sl = np.polyfit(ks[ok], np.log10(nr[ks][ok]), 1)[0]
    return 10 ** (-sl)


def planted(mutate):
    N, K, kt = 128, 400, 36
    ok = True
    for R in (1.0, 1.5, 4.0):
        ser = {"f": np.array([[R ** -k] * 2 for k in range(K + 1)])}
        fdef = [lambda s, xs: evN(s["f"], xs)]

        def num(x0):
            return circle_coefs(ser, x0, circle_r(R, x0), N, kt, fdef, 1.0, mutate == "radius")

        def exact(x0):
            return np.array([R / (R - x0) ** (k + 1) for k in range(kt + 1)]), np.ones(kt + 1, dtype=bool)

        for tol, hmax in ((1e-64, 1e9), (1e-40, 0.05)):
            sn = sum(plan(num, a, b, tol, kt, hmax)[0] for a, b in ((0, 0.3), (0.3, 0.5), (0.5, 0.7)))
            se = sum(plan(exact, a, b, tol, kt, hmax)[0] for a, b in ((0, 0.3), (0.3, 0.5), (0.5, 0.7)))
            good = sn == se
            ok &= good
            print("planted R %.1f tol %.0e hmax %g: steps %d, exact %d %s" % (R, tol, hmax, sn, se,
                                                                         "PASS" if good else "FAIL"))
    print("planted:", "PASS" if ok else "FAIL")
    return ok


def log_series(c, a, K):
    """Taylor coefficients in u of c ln(1 + u/a), orders 0..K (order 0 set to 0)"""
    k = np.arange(1, K + 1)
    return np.concatenate([[0.0], c * (-1.0) ** (k + 1) / k / a ** k])


def exp_series(g):
    """Taylor coefficients of exp(g(u)) - with g_0 = 0 - by e_k = (1/k) sum_j j g_j e_(k-j)"""
    K = len(g) - 1
    e = np.zeros(K + 1, dtype=g.dtype)
    e[0] = 1
    for k in range(1, K + 1):
        j = np.arange(1, k + 1)
        e[k] = (j * g[1:k + 1] * e[k - 1::-1][:k]).sum() / k
    return e


def fast_series(n, x0, K):
    """Taylor coefficients in u of E(x0 + u)/E(x0) = exp(n (S0(x0 + u) - S0(x0))), S0 = ln(1 - x^2)/2 - ln x"""
    g = (log_series(-n, x0, K) + log_series(n / 2, -(1 - x0), K) + log_series(n / 2, 1 + x0, K))
    return exp_series(g)


def phase_series(alpha, x0, K):
    """|Taylor coefficients| in u of (1 - x^2)^(-i alpha) about x0, over its modulus 1 at x0"""
    g = (log_series(-1j * alpha, -(1 - x0), K) + log_series(-1j * alpha, 1 + x0, K)).astype(complex)
    return np.abs(exp_series(g))


def S0(x):
    return 0.5 * np.log(1 - x * x) - np.log(x)


def seed_law(segs, n, kt, tol, mutate):
    """The fast amplitude delta_i each of today's steps implies: hp's planner takes h = min_k (tol/e_k)^(1/k) over
    k = kt - 1, kt, and with e_k = delta |fast_k(x_i)| this gives delta_i = min_k tol/(h_i^k |fast_k(x_i)|). Each
    segment's last two steps (shortened to its end) are left out."""
    nn = 1.5 * n if mutate == "seed" else n
    res = []
    for sg in segs:
        x = np.array(sg, float)
        h = np.diff(x)
        if mutate == "steps":  # control: the same count of equal steps
            x = np.linspace(x[0], x[-1], len(x))
            h = np.diff(x)
        d = []
        for xi, hi in zip(x[:-3], h[:-2]):
            f = np.abs(fast_series(nn, xi, kt))
            d.append(min(tol / (hi ** k * f[k]) for k in (kt - 1, kt)))
        d = np.array(d)
        floor = float(np.median(d[len(d) // 2:]))
        tr = d > 30 * floor
        slope = (float(np.polyfit(n * S0(x[:-3][tr]), np.log(d[tr]), 1)[0]) if tr.sum() >= 5 else float("nan"))
        res.append(dict(x0=float(x[0]), x1=float(x[-1]), steps=len(h), floor_log2=float(np.log2(floor)),
                        seed_log10=float(np.log10(d[0])), transient_steps=int(tr.sum()), slope=slope,
                        plateau_h_nS0p=float(np.median((h[:-2] * n / (x[:-3] * (1 - x[:-3] ** 2)))[~tr]))))
    return res


def main():
    o, pos = opts(sys.argv[1:])
    if "planted" in o:
        sys.exit(0 if planted(o.get("mutate")) else 1)
    t0 = time.time()
    path = pos[0]
    K, N, kt = int(o.get("K", "300")), int(o.get("N", "128")), int(o.get("kt", "36"))
    tols = [float(v) for v in o.get("tols", "1e-64,1e-40").split(",")]
    mut = o.get("mutate", "")
    mt, z = load(path)
    M, D = int(mt["M"]), float(mt["D"])
    n = D - 2
    om = 2 * math.pi / z[-1]
    p1, c0 = z[:M], z[M:2 * M]
    nodes = [float(v) for v in mt["nodes"]]
    xl = nodes[-1]
    if K >= n:
        sys.exit("K %d must stay below n %g (F1's resonance at k = n + 1)" % (K, n))
    Do, De = dmat_odd(M), dmat_even(M)
    Ainv = np.linalg.inv(om * De - (n - 1) * np.eye(M))
    F0 = centre0(p1, c0, om, 1.2 * n if mut == "n" else n, M, K, Do, Ainv)
    th = np.arange(M) * np.pi / M
    F1 = centre1(F0, np.cos(th), om, n, M, K, Do, Ainv, mutate_g=(mut == "g"))
    R0 = radius(F0, ("p", "m", "c", "B"))
    R1 = radius(F1, ("P", "M", "C", "Bt"))
    print("state %s D %g M %d K %d omega %.4f: series in %.1f s; root-test radii R_c(F0) %.3f, R_c(F1, f = cos theta) "
          "%.3f" % (path, D, M, K, om, time.time() - t0, R0, R1), flush=True)
    ok = True
    # node match: state layout [p1, c0, (p, m, c) at each node, m_h, Delta]
    node = z[2 * M:2 * M + 3 * M * len(nodes)].reshape(len(nodes), 3, M)
    worst, used, per_node = 0.0, 0, []
    for i, xn in enumerate(nodes):
        if xn > 0.85 * R0:
            continue
        used += 1
        wn = max(np.abs(ev(F0[nmf], xn)[0] - node[i, j]).max() / np.abs(node[i, j]).max()
                 for j, nmf in enumerate(("p", "m", "c")))
        per_node.append(float(wn))
        worst = max(worst, wn)
    good = worst <= 1e-10 and used == len(nodes)
    ok &= good
    print("  F0 against the state's %d of %d nodes inside 0.85 R_c: largest difference over the node's size %.1e "
          "(per node %s) %s" % (used, len(nodes), worst, ", ".join("%.1e" % w for w in per_node),
                                "PASS" if good else "FAIL"), flush=True)
    # rows against form S and the G frame at test points
    import warnings
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    rows = rows_sym()
    rmax = [0.0] * 8
    for xt in (0.2, 0.45):
        vals = {}
        for k0, k1, Dm in (("p", "P", Do), ("m", "M", Do), ("c", "C", None), ("B", "Bt", De)):
            for src, key, nm in ((F0, k0, k0 + "0"), (F1, k1, k0 + "1")):
                v, dv = ev(src[key], xt)
                vals[nm], vals[nm + "_x"] = v, dv
                vals[nm + "_t"] = Dm @ v if Dm is not None else np.zeros(M)
        rr = row_check(rows, vals, xt, n, om)
        rmax = [max(a, b) for a, b in zip(rmax, rr)]
    g0, g1 = max(rmax[:4]), max(rmax[4:])
    ok &= g0 <= 1e-10 and g1 <= 1e-10
    print("  rows at x 0.2, 0.45 over their largest term: F0 (form S) %.1e %s, F1 (G frame) %.1e %s" % (
        g0, "PASS" if g0 <= 1e-10 else "FAIL", g1, "PASS" if g1 <= 1e-10 else "FAIL"), flush=True)
    # F0's coefficient norms about x0 (hp's coef_norm: p, m, c, a = B^-1/2)
    f0 = [lambda s, xs, k=k: evN(s[k], xs) for k in ("p", "m", "c")] + [lambda s, xs: evN(s["B"], xs) ** -0.5]
    cache = {}

    def e0(x0):
        if x0 not in cache:
            cache[x0] = circle_coefs(F0, x0, circle_r(R0, x0), N, kt, f0, 1.0)
        return cache[x0]

    def e0g(x0):  # on a grid of 1e-3 below x0 (F0's norms change by < 10% over it; the model's fast part dominates)
        return e0(math.floor(x0 * 1000) / 1000)

    delta = 2.0 ** -104  # double-double lanes (multidouble DV)
    alpha = om * (2 * M - 1)  # the top odd harmonic on M theta points

    def e_today(x0):
        a, res = e0g(x0)
        return a + delta * np.abs(fast_series(n, x0, kt)), res

    def e_phase(x0):
        return phase_series(alpha, x0, kt), np.ones(kt + 1, dtype=bool)

    segs = [(0.0, nodes[0])] + list(zip(nodes[:-1], nodes[1:]))
    today = [len(sg) - 1 for sg in mt["segs"]] if "segs" in mt else None
    ptol = float(mt.get("plan_tol", 1e-40))
    out = dict(state=path, D=D, n=n, M=M, K=K, N=N, kt=kt, omega=om, R_c_F0=R0, R_c_F1=R1, node_match=worst,
               node_match_per_node=per_node,
               rows_F0=g0, rows_F1=g1, taylor_steps=today, plan_tol=ptol, delta=delta, alpha=alpha, counts={})

    def count(name, e, tol, hmax, lo=0, span=None):
        per, nb, hs = [], 0, []
        for a, b in (span or segs[lo:]):
            st, tr = plan(e, a, b, tol, kt, hmax)
            per.append(st)
            nb += sum(t[2] for t in tr)
            hs += [(t[0], t[1]) for t in tr]
        if lo == 1:
            per = [None] + per
        key = "%s, tol %.0e, hmax %s" % (name, tol, "none" if hmax > 1 else hmax)
        hmin = min(hs, key=lambda t: t[1])
        out["counts"][key] = dict(per_segment=per, total=sum(v for v in per if v), bounded_steps=nb, h_min=hmin[1],
                                  x_at_h_min=hmin[0])
        print("  %-52s %s = %5d; smallest h %.2e at x %.3f; %d bounded" % (
            key, per, out["counts"][key]["total"], hmin[1], hmin[0], nb), flush=True)
        return out["counts"][key]

    if today:
        print("  today's taylor_steps %s = %d (plan_tol %.0e, hmax 0.05)" % (today, sum(today), ptol), flush=True)
        # (a) the seed each of today's steps implies, against the law delta(x) = max(floor, delta_node E(x)/E(node))
        sl = seed_law(mt["segs"], n, kt, ptol, mut)
        out["seed_law"] = sl
        for r in sl:
            good = r["transient_steps"] >= 5 and abs(r["slope"] - 1) <= 0.05 and -116 <= r["floor_log2"] <= -92
            ok &= good
            print("  seed law on [%.3f, %.3f], %d steps: seed at the node 1e%.1f, %d transient steps, slope of ln "
                  "delta "
                  "against n S0 %.4f (bar 1 +- 0.05), floor 2^%.1f (bar 2^-116..2^-92), plateau h n|S0'| %.2f %s" % (
                      r["x0"], r["x1"], r["steps"], r["seed_log10"], r["transient_steps"], r["slope"],
                      r["floor_log2"], r["plateau_h_nS0p"], "PASS" if good else "FAIL"), flush=True)
        # (b) the planner on F0 + 2^-104 E alone: the count without the node seeds (reported, not a criterion)
        cm = count("plateau model: F0 + 2^-104 E", e_today, ptol, 0.05, lo=1)
        out["plateau_model_ratio"] = [a / b for a, b in zip(cm["per_segment"][1:], today)]
        print("  plateau model over taylor_steps per segment: %s" % ", ".join(
            "%.3f" % v for v in out["plateau_model_ratio"]), flush=True)
    for tol in tols:
        for hmax in (1e9, 0.05):
            count("F0 (factored)", e0, tol, hmax)
    count("F1 top harmonic, model (1-x^2)^(-i alpha)", e_phase, tols[0], 1e9, span=[(0.0, xl)])
    # one centre series to x_l: per field, the first order K0 from which every term |a_k| x_l^k, with the geometric
    # tail of the root-test radius, stays below tol of the field's value at x_l; and the largest term over that value
    out["centre_order"], out["centre_cancel"] = {}, {}
    gt = 1 / max(1e-300, 1 - xl / R0)
    for tol in tols:
        k0s = []
        for k in ("p", "m", "c", "B"):
            nr = np.abs(F0[k]).max(1) * xl ** np.arange(K + 1)
            val = np.abs(ev(F0[k], xl)[0]).max()
            above = np.nonzero(nr * gt > tol * val)[0]
            k0s.append(int(above[-1]) + 1 if len(above) else 0)
            out["centre_cancel"][k] = float(nr.max() / val)
        k0 = max(k0s)
        okk = R0 > xl and k0 <= K - 20
        out["centre_order"]["%.0e" % tol] = k0 if okk else None
        print("  one centre series to x_l at %.0e: order %s (p, m, c, B: %s); largest term over the value at x_l %s" % (
            tol, k0 if okk else "beyond K (R_c %.3f)" % R0, k0s,
            ", ".join("%.1f" % v for v in out["centre_cancel"].values())), flush=True)
    # the effective radius at order kt along [0, x_l], the quantity that sets a step (h = R_kt (tol/|a_0|)^(1/kt)):
    # R_kt = (|a_0|/|a_kt|)^(1/kt) with hp's norm. F0's a_kt is below the circle's resolution (1e-13 of its largest
    # value, `big`) wherever it is not measured, and then R_kt > r (|a_0| r^kt/(1e-13 big))^(1/kt), a lower bound.
    # The root-test radius of the centre series, R_c, bounds F0's local radius below by R_c - x0.
    prof = []
    for x0 in np.linspace(0, xl, 8):
        x0 = float(x0)
        e, res = e0(x0)
        r = circle_r(R0, x0)
        big = e[kt] * r ** kt if not res[kt] else None  # the Cauchy bound stored in e is big/r^kt
        if res[kt]:
            rf, kf = (e[0] / e[kt]) ** (1 / kt), "measured"
        else:
            rf, kf = r * (e[0] / (1e-13 * big)) ** (1 / kt), "lower bound"
        ep, _ = e_phase(x0)
        prof.append(dict(x=x0, R_F0=float(rf), R_F0_kind=kf, R_F0_disc=float(R0 - x0),
                         R_phase=float((ep[0] / ep[kt]) ** (1 / kt))))
    out["radius_profile"] = prof
    print("  effective radius at order %d (x: F0, '>' a lower bound; phase model): %s" % (kt, ", ".join(
        "%.2f: %s%.3f, %.4f" % (q["x"], ">" if q["R_F0_kind"] != "measured" else "", q["R_F0"], q["R_phase"])
        for q in prof)), flush=True)
    out["verdict"] = "PASS" if ok else "FAIL"
    out["seconds"] = time.time() - t0
    print("checks: %s (%.0f s)" % (out["verdict"], out["seconds"]), flush=True)
    if "out" in o:
        with open(o["out"], "w") as fh:
            json.dump(out, fh)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
