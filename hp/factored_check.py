"""#1129 step 1: form S's factored residual in hp, block by block, against mpmath.

The factored residual has one node, at the state's last node x_l (K = 1, no Taylor steps): its centre block is form S's
regular centre series F0 summed from x = 0 to x_l at order kc (form_s.rs centre_series_s), its horizon block the slow
factor A_0, the horizon series in the Moebius variable t = (1 - z)/(1 + a z) at order ks (horizon_mob; notes
FACTORED_FORM_S.md 8), each minus the node's (p, m, c), and its phase row the state's. z is the state's p1, c0, last
node, m_h and Delta. The kernel forms omega = 2 pi/Delta with 2 pi in the lane's precision (Solver.set_two_pi(1)).

  - Centre: mpmath forms F0 from form S's equations as series in x (no code shared with the kernel),
        E1 = x c' - G,                         G = (n - 1) c (1/B - 1),
        E3 = x (x - c) p' + omega x p_th - G p + c p - (n/2) c (p + m),
        E4 = x (x + c) m' + omega x m_th + G m - c m + (n/2) c (p + m),
        E5 = omega B_th - ((n - 1) + q) B + (n - 1),   x q = (x - c) p^2 + (x + c) m^2
    (#1126 derive_s.py's form S), order by order: at each order k >= 2 the coefficients of E3 and E4 are affine in
    (p_k, m_k) lane by lane and are solved by probing them; then q_k, B_k from E5 (the operator omega D_e - (n - 1),
    probed once), 1/B, and c_k from E1. Order 1 is the regular branch p_1 = p1, m_1 = -p1 (the null vector of order 1's
    matrix), and B_0 = 1, c_0 = c0. The series is then checked against the same rows formed by sympy at test points
    inside x_l, and summed at x_l; both sides use the kernel's d/dtheta matrices (read exactly, with the f64
    remainders when the kernel applies them) and exact 2 pi.
  - Horizon (with --mobius DIR): mobius_mp.py's mpmath series at the same a (the reference of horizon_mob, written
    from the equations separately), summed at t_l, against the kernel's horizon block with no row projected.

Pass criteria, fixed before the runs: the rows vanish at the test points to --bar_row (1e-70) of their largest term;
mpmath's sum at x_l moves by at most --bar/100 from order kc to kc + 40; the kernel's centre values (p, m, c at x_l)
agree with mpmath's to --bar (1e-60), and with --mobius its horizon values agree to --bar. Controls, each of which must
exceed --bar: the kernel with double-double 2 pi (set_two_pi(0)), the kernel with form_s.rs FS_MUT_FLUX (q's c term's
sign), and --mutate=e4 (mpmath's E4 with (n/2)(1 + 1e-30)), which must also fail the row check.

    python3 hp/factored_check.py STATE.npz [--kc 160] [--ks 160] [--a 1] [--dps 100] [--bar 1e-60] [--bar_row 1e-70]
        [--mobius DIR] [--mutate=e4] [--controls 1] [--threads 2]

DIR holds mobius_mp.py (git show origin/wip/large-d-inner:solver/inner_large_d/mobius_mp.py). Exit status 1 when a
check fails.
"""
import glob
import os
import re
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sympy as sp  # noqa: E402
from mpmath import mp  # noqa: E402

import form_s  # noqa: E402
from octo_corrector import load_o  # noqa: E402
from taylor_mp_check import kernel_dmats  # noqa: E402

FS_MUT_FLUX = 51  # form_s.rs: q = q2k + cdx in the centre series


def opts(argv):
    o = dict(kc="160", ks="160", a="1", dps="100", bar="1e-60", bar_row="1e-70", mobius="", mutate="", controls="1",
             threads="2")
    pos, i = [], 0
    while i < len(argv):
        a = argv[i]
        if a.startswith("--") and "=" in a:
            k, v = a[2:].split("=", 1)
            o[k] = v
        elif a.startswith("--"):
            o[a[2:]] = argv[i + 1]
            i += 1
        else:
            pos.append(a)
        i += 1
    return pos, o


def kernel_report():
    """hpkernel's path, ISA and the crate versions its library names"""
    import hpkernel
    d = os.path.dirname(hpkernel.__file__)
    crates = set()
    for so in glob.glob(os.path.join(d, "_hpkernel*")):
        with open(so, "rb") as f:
            b = f.read()
        crates |= {m.decode() for m in re.findall(rb"(multi(?:double|shoot|solver)-\d+\.\d+\.\d+)", b)}
        # a crate from a git [patch]: cargo's checkout directory names the commit
        crates |= {f"{n.decode()}@git:{h.decode()}" for n, h in
                   re.findall(rb"/git/checkouts/(multi(?:double|shoot|solver))-[0-9a-f]+/([0-9a-f]{7,})/", b)}
    return dict(path=hpkernel.__file__, isa=getattr(hpkernel, "isa", lambda: "?")(), crates=sorted(crates))


def factored_z(z8, meta, node=-1):
    """the factored unknowns from a state with K nodes: p1, c0, node `node`'s (p, m, c) (the last by default), m_h
    and Delta (6M + 1)"""
    M, K = int(meta["M"]), len(meta["nodes"])
    on, oh = 2 * M + 3 * M * (node % K), 2 * M + 3 * M * K
    return [np.ascontiguousarray(np.concatenate([q[:2 * M], q[on:on + 3 * M], q[oh:oh + M], q[-1:]])) for q in z8]


def make_fact(meta, kc, ks, a, threads, kfreeze=None, two_pi=1):
    with mp.workdps(60):
        D = mp.mpf(meta["D_str"])
    xl = float(meta["nodes"][-1])
    s = form_s.make_solver_s(D, int(meta["M"]), [xl], kt=int(meta.get("kt", 36)), kc=kc, ks=ks, threads=threads,
                             kfreeze=kfreeze, segs=None, mob=a)
    s.set_two_pi(two_pi)
    return s


def mpsum(parts, i):
    return mp.fsum(mp.mpf(float(p[i])) for p in parts)


def kernel_blocks(s, zf, M, mutate=0):
    """the kernel's octo-double residual at zf: (centre rows, horizon rows, phase row, node) as mpf"""
    F = s.residual_s([np.ascontiguousarray(p) for p in zf], mutate)
    F = [np.asarray(f) for f in F]
    assert len(F[0]) == 6 * M + 1, f"the factored residual has {len(F[0])} rows, not 6M + 1 = {6 * M + 1}"
    with mp.workdps(160):
        rows = [mpsum(F, i) for i in range(6 * M + 1)]
        node = [mpsum(zf, 2 * M + i) for i in range(3 * M)]
    return rows[:3 * M], rows[3 * M:6 * M], rows[6 * M], node


# ---------------------------------------------------------------- mpmath: form S's centre series from its equations
def zeros(K, M):
    Z = np.empty((K, M), dtype=object)
    Z[:] = mp.mpf(0)
    return Z


def cv(A, B, k, lo=0, hi=None):
    """sum_(j=lo)^(hi) A[j] B[k - j], lane-wise (hi defaults to k)"""
    hi = k if hi is None else hi
    s = None
    for j in range(max(lo, 0), hi + 1):
        if 0 <= k - j < len(B) and j < len(A):
            t = A[j] * B[k - j]
            s = t if s is None else s + t
    return s if s is not None else np.array([mp.mpf(0)] * A.shape[1], dtype=object)


def matvec(A, v):
    M = len(v)
    return np.array([mp.fsum(A[i][j] * v[j] for j in range(M)) for i in range(M)], dtype=object)


class Centre:
    """form S's series in x about the centre, coefficients p, m, c, B, ia = 1/B, G, q (rows of (K + 2, M))"""

    def __init__(self, p1, c0, om, n, Do, De, K, mutate=""):
        M = len(p1)
        self.M, self.K, self.om, self.n, self.Do, self.De = M, K, om, n, Do, De
        self.sgn4 = 1 + mp.mpf("1e-30") if mutate == "e4" else 1
        L = K + 3
        self.p, self.m, self.c, self.B, self.ia, self.G, self.q = (zeros(L, M) for _ in range(7))
        self.c[0] = np.array(c0, dtype=object)
        self.B[0] = np.array([mp.mpf(1)] * M, dtype=object)
        self.ia[0] = np.array([mp.mpf(1)] * M, dtype=object)
        self.p[1] = np.array(p1, dtype=object)
        self.m[1] = -self.p[1]
        self.Lop = None
        for k in range(1, K + 1):
            if k >= 2:
                self.solve_pm(k)
            self.solve_rest(k)

    # the equations' order-k coefficients, as series (x f)_k = f_(k-1), (f')_k = (k + 1) f_(k+1)
    def e3(self, k):
        p, m, c, G = self.p, self.m, self.c, self.G
        dp = lambda j: (j + 1) * p[j + 1]  # noqa: E731
        x2dp = dp(k - 2) if k >= 2 else 0 * p[0]
        xcdp = sum((c[j] * dp(k - 1 - j) for j in range(k)), 0 * p[0]) if k >= 1 else 0 * p[0]
        xpth = self.om * matvec(self.Do, p[k - 1]) if k >= 1 else 0 * p[0]
        pm = p + m
        return x2dp - xcdp + xpth - cv(G, p, k) + cv(c, p, k) - (self.n / 2) * cv(c, pm, k)

    def e4(self, k):
        p, m, c, G = self.p, self.m, self.c, self.G
        dm = lambda j: (j + 1) * m[j + 1]  # noqa: E731
        x2dm = dm(k - 2) if k >= 2 else 0 * m[0]
        xcdm = sum((c[j] * dm(k - 1 - j) for j in range(k)), 0 * m[0]) if k >= 1 else 0 * m[0]
        xmth = self.om * matvec(self.Do, m[k - 1]) if k >= 1 else 0 * m[0]
        pm = p + m
        return x2dm + xcdm + xmth + cv(G, m, k) - cv(c, m, k) + self.sgn4 * (self.n / 2) * cv(c, pm, k)

    def qk(self, k):
        """x q = (x - c) p^2 + (x + c) m^2 at order k + 1"""
        p, m, c = self.p, self.m, self.c
        P2 = lambda j: cv(p, p, j)  # noqa: E731
        M2 = lambda j: cv(m, m, j)  # noqa: E731
        return P2(k) + M2(k) - sum((c[j] * (P2(k + 1 - j) - M2(k + 1 - j)) for j in range(k + 2)), 0 * p[0])

    def e5(self, k):
        """omega D_e B - ((n - 1) + q) B + (n - 1) at order k >= 1"""
        B = self.B
        return self.om * matvec(self.De, B[k]) - (self.n - 1) * B[k] - cv(self.q, B, k)

    def e1(self, k):
        return k * self.c[k] - self.G[k]

    def g_of(self, k):
        iam1 = self.ia.copy()
        iam1[0] = iam1[0] - 1
        return (self.n - 1) * cv(self.c, iam1, k)

    def solve_pm(self, k):
        """(p_k, m_k) from E3_k = E4_k = 0, affine in them lane by lane: probed at (0, 0), (1, 0), (0, 1)"""
        M = self.M
        one, zero = np.array([mp.mpf(1)] * M, dtype=object), zeros(1, M)[0]
        self.p[k], self.m[k] = zero.copy(), zero.copy()
        r3, r4 = self.e3(k), self.e4(k)
        self.p[k] = one.copy()
        a11, a21 = self.e3(k) - r3, self.e4(k) - r4
        self.p[k], self.m[k] = zero.copy(), one.copy()
        a12, a22 = self.e3(k) - r3, self.e4(k) - r4
        det = a11 * a22 - a12 * a21
        self.p[k] = (-r3 * a22 + a12 * r4) / det
        self.m[k] = (-a11 * r4 + a21 * r3) / det

    def solve_rest(self, k):
        M = self.M
        self.q[k] = self.qk(k)
        zero = zeros(1, M)[0]
        if self.Lop is None:
            # E5's operator on B_k (order-independent: q_0 = 0), probed column by column at this order
            self.B[k] = zero.copy()
            r = self.e5(k)
            cols = []
            for j in range(M):
                e = zero.copy()
                e[j] = mp.mpf(1)
                self.B[k] = e
                cols.append(self.e5(k) - r)
            self.Lop = mp.inverse(mp.matrix([[cols[j][i] for j in range(M)] for i in range(M)]))
        self.B[k] = zero.copy()
        r = self.e5(k)
        x = self.Lop * mp.matrix(list(-r))
        self.B[k] = np.array([x[i] for i in range(M)], dtype=object)
        self.ia[k] = -cv(self.B, self.ia, k, 1) / self.B[0]
        # c_k from E1_k, affine in c_k with G's c_k term (1/B - 1)_0 = 0
        self.c[k] = zero.copy()
        self.G[k] = self.g_of(k)
        r1 = self.e1(k)
        self.c[k] = np.array([mp.mpf(1)] * M, dtype=object)
        self.G[k] = self.g_of(k)
        a1 = self.e1(k) - r1
        self.c[k] = -r1 / a1
        self.G[k] = self.g_of(k)

    def at(self, x, K=None, der=False):
        """(p, m, c, B) at x from the orders <= K, and their x-derivatives with der"""
        K = self.K if K is None else K
        out = []
        for A in (self.p, self.m, self.c, self.B):
            v = A[K].copy()
            d = 0 * A[K]
            for k in range(K - 1, -1, -1):
                d = d * x + v
                v = v * x + A[k]
            out.append((v, d) if der else v)
        return out


def rows_sym():
    """form S's rows E1, E3, E4, E5 by sympy, with derivatives as symbols, lambdified term by term to mpmath"""
    x, n, om = sp.symbols("x n omega")
    p, m, c, B, px, mx, cx, pt, mt, Bt = sp.symbols("p m c B p_x m_x c_x p_t m_t B_t")
    G = (n - 1) * c * (1 / B - 1)
    q = ((x - c) * p**2 + (x + c) * m**2) / x
    E1 = x * cx - G
    E3 = x * (x - c) * px + om * x * pt - G * p + c * p - (n / 2) * c * (p + m)
    E4 = x * (x + c) * mx + om * x * mt + G * m - c * m + (n / 2) * c * (p + m)
    E5 = om * Bt - ((n - 1) + q) * B + (n - 1)
    args = (x, n, om, p, m, c, B, px, mx, cx, pt, mt, Bt)
    return [[sp.lambdify(args, t, "mpmath") for t in sp.Add.make_args(sp.expand(r))] for r in (E1, E3, E4, E5)]


def row_check(cs, xt, rows):
    """largest |row| over its largest term at x = xt, over the four rows and the lanes"""
    (p, dp), (m, dm), (c, dc), (B, _) = cs.at(xt, der=True)
    # B_th with D_e's row sums removed: the series sets B_0 = 1, whose derivative D_e 1 is the matrices' rounding
    # (1e-48 for the kernel's), not the series'
    rs = matvec(cs.De, [mp.mpf(1)] * cs.M)
    pt, mt, Bt = matvec(cs.Do, p), matvec(cs.Do, m), matvec(cs.De, B) - rs
    worst = mp.mpf(0)
    for terms in rows:
        for i in range(cs.M):
            tv = [t(xt, cs.n, cs.om, p[i], m[i], c[i], B[i], dp[i], dm[i], dc[i], pt[i], mt[i], Bt[i]) for t in terms]
            sc = max(abs(v) for v in tv)
            worst = max(worst, abs(mp.fsum(tv)) / sc)
    return worst


# ---------------------------------------------------------------- mpmath: A_0 (mobius_mp.py)
def mp_horizon(mobius_dir, D, M, a, ks, mh, om, Do, De):
    sys.path.insert(0, mobius_dir)
    import mobius_mp
    o = mobius_mp.make(D, M, a, backend="mp", ks=ks)
    o.Do, o.De = Do, De
    o.horizon(np.array([2 * v for v in mh], dtype=object), om)
    return o.series


def horizon_at(series, xl, a, K):
    tl = (1 - xl * xl) / (1 + a * xl * xl)
    out = {}
    for nm in ("U", "V", "c"):
        ys = series[nm]
        acc = [mp.mpf(0)] * ys.shape[1]
        tp = mp.mpf(1)
        for k in range(K + 1):
            acc = [acc[i] + ys[k][i] * tp for i in range(len(acc))]
            tp *= tl
        out[nm] = acc
    p = [(u + xl * v) / 2 for u, v in zip(out["U"], out["V"])]
    m = [(u - xl * v) / 2 for u, v in zip(out["U"], out["V"])]
    return p + m + out["c"]


def mx(a, b):
    return max(abs(x - y) for x, y in zip(a, b))


def by_field(a, b, M):
    return ", ".join(mp.nstr(mx(a[f * M:(f + 1) * M], b[f * M:(f + 1) * M]), 3) for f in range(3))


def main():
    pos, o = opts(sys.argv[1:])
    t00 = time.time()
    print("kernel", kernel_report(), flush=True)
    z8, meta = load_o(pos[0])
    M, kc, ks, a = int(meta["M"]), int(o["kc"]), int(o["ks"]), float(o["a"])
    dps, bar, bar_row = int(o["dps"]), mp.mpf(o["bar"]), mp.mpf(o["bar_row"])
    zf = factored_z(z8, meta)
    xl_f = float(meta["nodes"][-1])
    print(f"state {pos[0]}: D {meta['D_str']} M {M} K {len(meta['nodes'])} -> factored at x_l {xl_f!r}, kc {kc}, "
          f"ks {ks}, Moebius a {a:g}; mutate '{o['mutate']}'", flush=True)
    s = make_fact(meta, kc, ks, a, int(o["threads"]))
    t0 = time.time()
    cen, hor, ph, node = kernel_blocks(s, zf, M)
    t_res = time.time() - t0
    print(f"kernel residual (octo-double, 6M + 1 = {6 * M + 1} rows) in {t_res:.2f} s: max |centre| "
          f"{mp.nstr(max(abs(v) for v in cen), 3)}, |horizon| {mp.nstr(max(abs(v) for v in hor), 3)}, phase "
          f"{mp.nstr(ph, 3)}", flush=True)
    ok = True
    mp.dps = dps
    D = mp.mpf(meta["D_str"])
    n = D - 2
    vo, ve = kernel_dmats(M)
    Do = [[vo[i * M + j] for j in range(M)] for i in range(M)]
    De = [[ve[i * M + j] for j in range(M)] for i in range(M)]
    delta = mpsum(zf, 6 * M)
    om = 2 * mp.pi / delta
    p1 = [mpsum(zf, i) for i in range(M)]
    c0 = [mpsum(zf, M + i) for i in range(M)]
    xl = mp.mpf(xl_f)
    t0 = time.time()
    cs = Centre(p1, c0, om, n, Do, De, kc + 40, mutate=o["mutate"])
    print(f"mpmath centre series to order {kc + 40} at {dps} digits in {time.time() - t0:.1f} s", flush=True)
    rows = rows_sym()
    worst = mp.mpf(0)
    for f in (0.25, 0.5, 0.75):
        r = row_check(cs, xl * f, rows)
        worst = max(worst, r)
        print(f"  rows E1, E3, E4, E5 at x = {f:g} x_l: largest |row|/|largest term| {mp.nstr(r, 3)}", flush=True)
    ok_rows = worst <= bar_row
    ref = sum((list(v) for v in cs.at(xl)[:3]), [])
    ref_kc = sum((list(v) for v in cs.at(xl, K=kc)[:3]), [])
    d_tr = mx(ref, ref_kc)
    kv = [nd + f for nd, f in zip(node, cen)]
    kv2 = [nd - f for nd, f in zip(node, cen)]
    d_c, d_c2 = mx(kv, ref_kc), mx(kv2, ref_kc)
    sgn = 1 if d_c <= d_c2 else -1
    d_c = min(d_c, d_c2)
    print(f"mpmath's sum at x_l, order {kc} against {kc + 40}: {mp.nstr(d_tr, 3)} (F0's truncation)", flush=True)
    print(f"kernel centre (node {'+' if sgn > 0 else '-'} rows) against mpmath at order {kc}: {mp.nstr(d_c, 4)} "
          f"(p, m, c: {by_field([nd + sgn * f for nd, f in zip(node, cen)], ref_kc, M)}); the other sign "
          f"{mp.nstr(max(mx(kv, ref_kc), mx(kv2, ref_kc)), 3)}", flush=True)
    ok &= ok_rows and d_tr <= bar / 100 and d_c <= bar
    rec = dict(rows=worst, trunc=d_tr, centre=d_c)
    if o["controls"] == "1":
        s0 = make_fact(meta, kc, ks, a, int(o["threads"]), two_pi=0)
        c0_, _, _, _ = kernel_blocks(s0, zf, M)
        d0 = mx([nd + sgn * f for nd, f in zip(node, c0_)], ref_kc)
        c1_, _, _, _ = kernel_blocks(s, zf, M, mutate=FS_MUT_FLUX)
        d1 = mx([nd + sgn * f for nd, f in zip(node, c1_)], ref_kc)
        print(f"control, kernel with double-double 2 pi: {mp.nstr(d0, 3)}; with FS_MUT_FLUX: {mp.nstr(d1, 3)} "
              f"(each must exceed {o['bar']})", flush=True)
        ok &= d0 > bar and d1 > bar
        rec.update(ctl_dd2pi=d0, ctl_flux=d1)
    if o["mobius"]:
        mh = [mpsum(zf, 5 * M + i) for i in range(M)]
        Dox = np.array(Do, dtype=object)
        Dex = np.array(De, dtype=object)
        t0 = time.time()
        ser = mp_horizon(o["mobius"], float(meta["D"]), M, a, ks + 40, mh, om, Dox, Dex)
        print(f"mpmath A_0 (mobius_mp) to order {ks + 40} in {time.time() - t0:.1f} s", flush=True)
        href = horizon_at(ser, xl, mp.mpf(a), ks + 40)
        href_ks = horizon_at(ser, xl, mp.mpf(a), ks)
        hv = [nd + sgn * f for nd, f in zip(node, hor)]
        hv2 = [nd - sgn * f for nd, f in zip(node, hor)]
        d_h, d_h2 = mx(hv, href_ks), mx(hv2, href_ks)
        d_htr = mx(href, href_ks)
        print(f"mpmath A_0 at x_l, order {ks} against {ks + 40}: {mp.nstr(d_htr, 3)} (A_0's truncation)", flush=True)
        print(f"kernel horizon against mpmath at order {ks}: {mp.nstr(min(d_h, d_h2), 4)} (p, m, c: "
              f"{by_field(hv if d_h <= d_h2 else hv2, href_ks, M)}; {'same' if d_h <= d_h2 else 'opposite'} sign as "
              f"the centre's)", flush=True)
        ok &= min(d_h, d_h2) <= bar
        rec.update(horizon=min(d_h, d_h2), horizon_trunc=d_htr)
    print(f"{'PASS' if ok else 'FAIL'}: rows {mp.nstr(worst, 3)} (bar {o['bar_row']}), centre {mp.nstr(d_c, 3)}"
          + (f", horizon {mp.nstr(rec['horizon'], 3)}" if "horizon" in rec else "") + f" (bar {o['bar']}); "
          f"{time.time() - t00:.0f} s", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
