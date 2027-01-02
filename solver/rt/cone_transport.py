"""One group's map as transport plus integral terms, and the source they make out of high degrees (notes/SECOND_EXISTENCE_D4_matrix.md,
section 10). Every number is float64 on the boundary of E_eta_m sampled at 4000 points: an estimate, not an enclosure.

In DN of cone_linear.py the only terms that do not stand behind an integral operator A_k are b_hat * dq in the q row and -Z (1 + c) * dW
(inside dcp); with the derivative part of the basis (d/ds((1 - s) f)) they make the transport U_T of a group: each component is
carried along s -> 1 - (1 - s) e^-tau and multiplied by a weight. U - U_T is the integral part V.

    python3 cone_transport.py weights --orbit DIR/orbit.npz --float ORBIT.npz G...    sup |w| of the group, U_T and U on high data
    python3 cone_transport.py check   ...                                             U_T on the constant q = 1 against w_qq (--mutate=weight must exit 1)
    python3 cone_transport.py chain   ... --ages 80 --out W.npy                       composite weights of a groups, for every start group
    python3 cone_transport.py tail    ... [--gdir DIR] G...                                        bounds of V on degrees 300..539 and 551.. (--mutate=power must exit 1)
    python3 cone_transport.py kappa   W.npy TAIL.log [--mutate=shrink]                kappa and S_transport (shrink must exit 1)
    python3 cone_transport.py leak    ... G0 A                                        the part of the carried high data below degree 300 after A groups
    python3 cone_transport.py degrees ... G                                           sup of U - U_T on one degree of unit sup, degrees 50 to 550
    python3 cone_transport.py lebesgue [--mutate=kernel]                              L_n against (4/pi^2) ln n (kernel: sin(nt), must exit 1)
"""
import argparse
import os
import re
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cone_matrix as cm
import cone_rows

G, NC = 280, 550
EA, ES, EM = 0.22, 0.215, 0.215 + 6.637e-4
LAMBDA_550 = 3.8280350958229072
cv = np.polynomial.chebyshev.chebval
TH = np.linspace(0, 2 * np.pi, 4000, endpoint=False)


class Ctx:
    def __init__(self, orbit, flt, gdir=None):
        self.gdir = gdir
        self.tg = cm.tangent_class()(orbit, flt, EA, NC)
        tg = self.tg
        self.N, self.wg, self.C = tg.b.N, tg.T / G, tg.C
        self.jn = np.arange(self.N)
        self.cha = np.cosh(EA * self.jn)
        self.V = np.polynomial.chebyshev.chebvander(np.cosh(EM + 1j * TH), self.N - 1)

    def sup(self, a):
        N = self.N
        return max(np.abs(self.V @ (a[k * N:(k + 1) * N] / self.cha)).max() for k in (0, 1))

    def fields(self, x):
        C = self.C
        f = {k: v.v for k, v in C.cone_funcs(x[:C.n1], x[C.n1:]).items()}
        W, ch, c, chi, be, Z = (f[k] for k in ("W", "chat", "c", "chi", "beta", "Z"))
        bh = C.A1 @ (C.A0 @ ((W - 2 * ch) * chi) - 2 * be * ch)
        return bh, Z * (1 + c)

    def transport_matrix(self, x):
        tg, N = self.tg, self.N
        bh, zc = self.fields(x)

        def m(v):
            co = tg.Cm @ v
            co[np.abs(co) < tg.cut * max(np.abs(co).max(), 1.0)] = 0.0
            return tg.b.mult(co)
        L = np.zeros((2 * N, 2 * N))
        L[:N, :N] = m(bh)
        L[:N, N:] = -m(zc)
        return L

    def UT(self, g, steps=4):
        cls = type(self.tg)
        ctx = self

        class Loc(cls):
            def DN(self, x):
                return ctx.transport_matrix(x)
        tl = object.__new__(Loc)
        tl.__dict__.update(self.tg.__dict__)
        return tl.window(g * self.wg, (g + 1) * self.wg, steps)

    def U(self, g, steps=4):
        if self.gdir:
            return np.load(os.path.join(self.gdir, f"g{g:03d}.npz"))["U"]
        return self.tg.window(g * self.wg, (g + 1) * self.wg, steps)

    def weight(self, g, K=5):
        """the weights of the group on the boundary of E_eta_m: (row sum sup, |w_qq| sup, w_qW sup, max eta of the image, w_qq)"""
        tg = self.tg
        s = tg.b.sc + tg.b.h * np.cosh(EM + 1j * TH)
        tau = self.wg
        du = tau / K
        us = (np.arange(K) + 0.5) * du
        cb, cz = [], []
        for u in us:
            bh, zc = self.fields(tg.data(g * self.wg + u))
            cb.append(tg.Cm @ bh)
            cz.append(tg.Cm @ zc)

        def pos(r):
            return 1 - (1 - s) * np.exp(-r)
        B = np.array([cv((pos(tau - u) - tg.b.sc) / tg.b.h, c) for u, c in zip(us, cb)])
        Zc = np.array([cv((pos(tau - u) - tg.b.sc) / tg.b.h, c) for u, c in zip(us, cz)])
        e = (B - 1.0) * du
        after = np.cumsum(e[::-1], axis=0)[::-1] - 0.5 * e
        wqq = np.exp(after[0] + 0.5 * e[0])
        wqw = sum(np.abs(np.exp(after[k])) * np.abs(Zc[k]) * np.exp(-u) * du for k, u in enumerate(us))
        row = np.abs(wqq) + wqw
        x = (pos(tau) - tg.b.sc) / tg.b.h
        eta = np.log(np.abs(x + np.sqrt(x + 1) * np.sqrt(x - 1))).max()
        return max(row.max(), np.exp(-tau)), np.abs(wqq).max(), wqw.max(), eta, wqq

    def high_data(self, rng):
        N, cha = self.N, self.cha
        out = []
        for j in (400, 450, 500, 550):
            for k in (0, 1):
                a = np.zeros(2 * N)
                a[k * N + j] = cha[j] / np.cosh(j * EM)
                out.append(a)
        for r in range(8):
            a = np.zeros(2 * N)
            for k in (0, 1):
                c = np.zeros(N)
                c[300:] = rng.standard_normal(N - 300) * np.exp(-rng.uniform(0, 0.02) * self.jn[300:])
                a[k * N:(k + 1) * N] = c * cha
            out.append(a / self.sup(a))
        return out


def cmd_weights(a):
    cx = Ctx(a.orbit, a.float, a.gdir)
    X = cx.high_data(np.random.default_rng(11))
    print(f"g: sup|w| (row sums), |w_qq|, w_qW, max eta of the image of E_eta_m (eta_m = {EM:.7f}); growth of U and U_T on high data "
          f"(degrees 300..550, unit sup), r = sup of (U - U_T) x")
    for g in a.groups:
        t0 = time.time()
        sw, wq, wc, ey, _ = cx.weight(g)
        UT, U = cx.UT(g), cx.U(g)
        gU, gT = max(cx.sup(U @ x) for x in X), max(cx.sup(UT @ x) for x in X)
        r = max(cx.sup((U - UT) @ x) for x in X)
        print(f"g {g:3d}: sup|w| {sw:.4f}  |w_qq| {wq:.4f}  w_qW {wc:.2e}  eta_max {ey:.7f}  growth U {gU:.4f}  U_T {gT:.4f}  r {r:.3e}  "
              f"({time.time() - t0:.0f} s)", flush=True)


def cmd_check(a):
    cx = Ctx(a.orbit, a.float, a.gdir)
    g = 100
    UT = cx.UT(g)
    x = np.zeros(2 * cx.N)
    x[0] = cx.cha[0]
    out = cx.V @ (UT[:cx.N] @ x / cx.cha)
    wqq = cx.weight(g)[4] * (np.exp(0.02) if MUT == "weight" else 1.0)
    d = np.abs(out - wqq).max()
    print(f"group {g}: largest |U_T 1 - w_qq| on the boundary {d:.2e} (|w_qq| up to {np.abs(wqq).max():.4f}; must be below 1e-3)")
    sys.exit(0 if d < 1e-3 else 1)


def cmd_chain(a):
    cx = Ctx(a.orbit, a.float, a.gdir)
    N, cha = cx.N, cx.cha
    t0 = time.time()
    Ms = []
    for g in range(G):
        Ms.append(cx.UT(g).astype(np.float32))
        if g % 20 == 0:
            print(f"U_T {g} built {time.time() - t0:.0f} s", flush=True)
    e0 = np.zeros(2 * N)
    e0[0] = cha[0]
    e1 = np.zeros(2 * N)
    e1[N] = cha[0]

    def boundary(x, k):
        return cx.V @ (x[k * N:(k + 1) * N] / cha)
    res = np.zeros((G, a.ages + 1, 3))
    for g in range(G):
        xq, xW = e0.copy(), e1.copy()
        for n in range(1, min(a.ages, G - g) + 1):
            M = Ms[g + n - 1]
            xq, xW = M @ xq, M @ xW
            rqq, rqW, rWW = boundary(xq, 0), boundary(xW, 0), boundary(xW, 1)
            res[g, n] = (np.abs(rqq).max(), (np.abs(rqq) + np.abs(rqW)).max(), np.abs(rWW).max())
    np.save(a.out, res)
    print("done", flush=True)


def _sh(n):
    j = np.arange(float(n))
    return np.exp((EA - ES) * j) * (1 + np.exp(-2 * EA * j)) / (1 + np.exp(-2 * ES * j))


def cmd_tail(a):
    cx = Ctx(a.orbit, a.float, a.gdir)
    N, cha = cx.N, cx.cha
    n = 20000
    km = cone_rows.class_weights(n, ES, EM)
    sh = _sh(n)
    pw = 2.0 if MUT == "power" else 1.0

    def extrap(R, lo, hi, j0, j1):
        jj = np.arange(lo, hi)
        rho = np.sqrt((np.abs(R[:, lo:hi] * sh[lo:hi]) ** 2 * jj ** (2 * pw)).mean(1))
        J = np.arange(j0, j1)
        return rho * np.sqrt((km[j0:j1] ** 2 * J.astype(float) ** (-2 * pw)).sum())

    def band(R, lo, hi):
        return np.sqrt((np.abs(R[:, lo:hi] * (sh * km)[lo:hi]) ** 2).sum(1))
    print("g: l2 bound of V over degrees 300..539 (matrix) and 551.. (entries times j fitted on 480..539); test: 500..539 predicted from "
          "300..399 against the matrix")
    bad = 0
    for g in a.groups:
        t0 = time.time()
        Uf, UT = cx.U(g), cx.UT(g)
        Mv = Uf - UT
        if a.gdir:
            w = cx.tg.window(g * cx.wg, (g + 1) * cx.wg, 4)
            print(f"g {g}: group file against the float64 window, largest entry difference {np.abs(Uf - w).max():.2e} "
                  f"(largest entry {np.abs(Uf).max():.2e})", flush=True)
        tot = np.zeros(4)
        for rows in (slice(0, N), slice(N, 2 * N)):
            R = cx.V @ (Mv[rows] / cha[:, None])
            c = [sum(f(R[:, k * N:(k + 1) * N]) for k in (0, 1)) for f in
                 (lambda Rk: band(Rk, 300, 540), lambda Rk: extrap(Rk, 480, 540, 551, n), lambda Rk: band(Rk, 500, 540),
                  lambda Rk: extrap(Rk, 300, 400, 500, 540))]
            tot = np.maximum(tot, [x.max() for x in c])
        ok = tot[3] >= 0.8 * tot[2]
        bad += not ok
        print(f"g {g:3d}: r_band(300..539) {tot[0]:.3e}  r_tail(551..) {tot[1]:.3e}  test: 500..539 matrix {tot[2]:.3e} predicted {tot[3]:.3e} "
              f"{'ok' if ok else 'PREDICTION TOO LOW'}  ({time.time() - t0:.0f} s)", flush=True)
    sys.exit(1 if bad else 0)


def cmd_kappa(a):
    res = np.load(a.chain)
    rup = [float(m.group(1)) for m in re.finditer(r"r_tail\(551\.\.\) ([0-9.e+-]+)", open(a.log).read())]
    rmax = max(rup)
    A = res.shape[1] - 1
    tau = 1.3044723718250877 / G
    sc, h = 0.4, 0.65
    s = sc + h * np.cosh(EM + 1j * TH)

    def eta_of(z):
        x = (z - sc) / h
        return np.log(np.abs(x + np.sqrt(x + 1) * np.sqrt(x - 1)))
    D = EM - np.array([0] + [eta_of(1 - (1 - s) * np.exp(-n * tau)).max() for n in range(1, A + 1)])
    cb = lambda nb: np.r_[0, np.exp(-nb * D[1:]) / np.sqrt(1 - np.exp(-2 * D[1:]))]
    k = 0.01 if MUT == "shrink" else 1.0
    Wa = res[:, :, 1]
    Ga = Wa * (k * np.minimum(1 + LAMBDA_550, cb(551)))[None, :]
    ages = (1, 2, 3, 5, 8, 10, 15, 20, 30, 50)
    g0 = int(np.argmax(Wa[:, 30]))
    print(f"r_tail(551..) over {len(rup)} groups: max {rmax:.3e}, min {min(rup):.3e}")
    print("a:     " + " ".join(f"{n:8d}" for n in ages))
    print("Delta  " + " ".join(f"{D[n]:8.1e}" for n in ages))
    print("cb_a   " + " ".join(f"{cb(551)[n]:8.3g}" for n in ages))
    print("W_a    " + " ".join(f"{Wa[g0, n]:8.4f}" for n in ages) + f"   (start group {g0}, the worst for a = 30)")
    print("G_a    " + " ".join(f"{Ga[g0, n]:8.4f}" for n in ages))
    sumG = Ga[:, 1:].sum(1)
    kappa = np.array([rmax * Ga[g, 1:min(A, G - g) + 1].sum() for g in range(G)])
    print(f"1 + Lambda_550 = {1 + LAMBDA_550:.4f}; sum_a G_a: max {sumG.max():.3f}; kappa = r_tail,max x sum: max {kappa.max():.4f}")
    print(f"S_transport = 2 x 27.54 x sum G_a = {2 * 27.54 * sumG.max():.3e}")
    meas = {1: 0.7691, 2: 0.5921, 5: 0.2714, 10: 0.07521, 20: 0.006132, 30: 6.375e-4}
    G3 = Wa * (k * np.minimum(1 + LAMBDA_550, cb(300)))[None, :]
    bad = [n for n, m in meas.items() if G3[:, n].max() < m]
    print("G_a with n = 300 (the degrees of the growth test) at or above the measured growth (lower bounds) at a =", sorted(meas), ":", not bad)
    sys.exit(1 if bad else 0)


def cmd_leak(a):
    cx = Ctx(a.orbit, a.float, a.gdir)
    N = cx.N
    g0, A = a.groups
    X = cx.high_data(np.random.default_rng(11))
    Ms = [cx.UT(g0 + i) for i in range(A)]

    def low(x, hi):
        y = (x / np.tile(cx.cha, 2)).reshape(2, N)
        z = np.zeros_like(y)
        z[:, :hi] = y[:, :hi]
        return max(np.abs(cx.V @ z[k]).max() for k in (0, 1))
    print("a: sup of the carried function, its part of degree < 300 (largest over the test inputs)")
    cur = list(X)
    for n in range(1, A + 1):
        cur = [Ms[n - 1] @ x for x in cur]
        print(f"a {n:2d}: sup {max(cx.sup(x) for x in cur):.4f}  low(<300) {max(low(x, 300) for x in cur):.3e}", flush=True)


def cmd_degrees(a):
    cx = Ctx(a.orbit, a.float, a.gdir)
    g = a.groups[0]
    Mv = cx.U(g) - cx.UT(g)
    print(f"g {g}: sup of (U - U_T) on one Chebyshev degree of unit sup on E_eta_m")
    for j in (50, 100, 200, 300, 400, 450, 500, 520, 540, 548, 550):
        out = []
        for k in (0, 1):
            x = np.zeros(2 * cx.N)
            x[k * cx.N + j] = cx.cha[j] / np.cosh(j * EM)
            out.append(cx.sup(Mv @ x))
        print(f"degree {j:3d}: q input {out[0]:.3e}  W input {out[1]:.3e}  x degree {j * max(out):.3f}")


def cmd_lebesgue(a):
    M = 2_000_001
    t = (np.arange(M) + 0.5) * np.pi / M
    bad = 0
    for n in (1, 2, 5, 10, 50, 100, 550, 1000):
        L = np.mean(np.abs(np.sin((n if MUT == "kernel" else n + 0.5) * t) / np.sin(t / 2)))
        eps = L - 4 / np.pi ** 2 * np.log(n)
        print(f"n {n:4d}: L_n {L:.6f}  L_n - (4/pi^2) ln n = {eps:.5f}  (1.2706 quoted: {'above' if eps > 1.2706 else 'below'} it)")
        bad += not (1.2703 <= eps <= 1.4360) or (n == 1 and abs(L - (1 / 3 + 2 * np.sqrt(3) / np.pi)) > 1e-5)
    print(f"L_550 = {np.mean(np.abs(np.sin(550.5 * t) / np.sin(t / 2))):.10f}")
    sys.exit(1 if bad else 0)


MUT = None
if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["weights", "check", "chain", "tail", "kappa", "leak", "degrees", "lebesgue"])
    ap.add_argument("rest", nargs="*")
    ap.add_argument("--orbit")
    ap.add_argument("--float")
    ap.add_argument("--ages", type=int, default=80)
    ap.add_argument("--gdir", help="take each group's map U from DIR/gNNN.npz (cone_matrix.py group) instead of the float64 window")
    ap.add_argument("--out")
    ap.add_argument("--mutate")
    a = ap.parse_args()
    MUT = a.mutate
    if a.cmd == "kappa":
        a.chain, a.log = a.rest
    else:
        a.groups = [int(x) for x in a.rest]
    globals()["cmd_" + a.cmd](a)
