"""T2's problem (hp/trackb2/PLAN.md, #1148): B2's rows for the manufactured solution of t2_source.py, their Jacobian,
kappa and the Delta column's harmonics. Shared by t2_mms.py (Newton) and t2_atstar.py (at X*, no Newton).

Rows (2M + 1), with n = D - 2, x0 = xi1 n^(1/2) and leg 2 from z = r_c e^(i phi0) (path.run); mutate "inside" reads them
at x0' = 0.9 through the path, "inside_series" at x0' = 0.9 from leg 1's centre series (PLAN.md amendment 4):
  selection  Im u+(x0, theta_i), u = p + m
  gauge      c(theta_i, 1) - 1, from the centre series at x = 1
  phase      sum_i cos(theta_i) P_i
Unknowns: P_i = n^(1/2) p1(theta_i) (i < M), c0(theta_i) (M <= i < 2M), Delta (2M).

The Jacobian's selection rows come from tangents carried along the path (path.run(tangent=...)), the centre series'
part by forward differences at relative step 2^(-P/2). kappa: the 2-norm condition number of the Jacobian whose selection
rows are multiplied by e^(-Pi(theta_i)), Pi = omega^-1 int_0^theta (P^2 - <P^2>), then turned into odd harmonics by the
lanes' DFT, with each harmonic level (2 rows), the gauge block and the phase row scaled to unit 2-norm (fixed before T2
ran, 69390974); kappa_raw is that of the plain rows.
"""
import random
import time

import mpmath as mp
from flint import acb, acb_mat, arb, ctx

import path as PA
import t2_source as T


def tofloat(v):
    return float(v.mid()) if isinstance(v, arb) else float(v.real.mid())


def csum(Cs, x):
    """the centre series' values at x"""
    out = []
    for ser in Cs:
        v, xp = acb(0), acb(1)
        for kk in range(len(ser)):
            v += ser[kk] * xp
            xp *= x
        out.append(v)
    return out


def tail(Cs, x):
    """the largest of the series' last five terms at x (path.run's leg1_tail)"""
    return float(max(abs(PA.mid(ser[kk] * x ** kk)).mid() for ser in Cs for kk in range(len(ser) - 5, len(ser))))


class Problem:
    def __init__(self, D, M=8, bits=282, xi1="0.2", rc=None, k=20, eta=0.15, K0=80, mutate=""):
        ctx.prec = bits
        mp.mp.prec = bits
        self.D, self.M, self.bits, self.k, self.eta, self.K0, self.mutate = D, M, bits, k, eta, K0, mutate
        self.rc = 0.7 * (D - 2) / 998 if rc is None else rc  # z of leg 2's start, fixed in xi^2 = z/n (amendment 2)
        S = T.make_source(arb)
        if mutate == "source":
            S = dict(S, R1=lambda x, t, nn: x * 0)
        self.S = S
        self.n = n = arb(D - 2)
        self.th = [arb.pi() * i / M for i in range(M)]
        self.Pst = [S["P"](arb(0), t, n) for t in self.th]
        self.c0st = [S["c0"](arb(0), t, n) for t in self.th]
        self.Dst = arb(T.CONSTS["Delta"])
        self.x0 = arb("0.9") if mutate in ("inside", "inside_series") else arb(xi1) * n.sqrt()
        self.series_read = mutate == "inside_series"  # rows at x0' from leg 1's centre series, no path
        self.phi0 = arb.pi() / 4 if mutate == "ray" else 5 * arb.pi() / 8
        self.Nu = 2 * M + 1
        self.eps = arb(2) ** (-(bits // 2))

    def star(self):
        return [v.mid() for v in self.Pst + self.c0st + [self.Dst]]

    def start(self, s, seed=1148):
        """X* with relative noise s on P and c0 and Delta* + s (t2_mms.py's start)"""
        rnd = random.Random(seed)
        s0 = arb(s)
        X = [p * (1 + arb(rnd.uniform(-1, 1)) * s0) for p in self.Pst]
        X += [c * (1 + arb(rnd.uniform(-1, 1)) * s0) for c in self.c0st]
        X += [self.Dst + s0]
        return X

    def path(self, X, tangent=None):
        M = self.M
        model = PA.FormS(self.n, X[2 * M], M, X[:M], X[M:2 * M], src=self.S)
        return PA.run(model, self.x0, self.phi0, sign=1, rc=self.rc, k=self.k, eta=self.eta, K0=self.K0,
                      tangent=tangent)

    def selection(self, y):
        M = self.M
        return [(y[i] + y[M + i]).imag for i in range(M)]

    def rows(self, X):
        """the rows F at X (arb midpoints) without the Jacobian, and the path's statistics"""
        M = self.M
        model = PA.FormS(self.n, X[2 * M], M, X[:M], X[M:2 * M], src=self.S)
        C = model.centre(self.K0)
        if self.series_read:
            y = [PA.mid(v) for v in csum(C, acb(self.x0))]
            st = dict(steps=0, series=0, newton=0, leg1_tail=tail(C, acb(self.x0)))
        else:
            y, st, _ = PA.run(model, self.x0, self.phi0, sign=1, rc=self.rc, k=self.k, eta=self.eta, K0=self.K0)
        F = self.selection(y)
        F += [sum((ser[kk] for kk in range(len(ser))), acb(0)).real - 1 for ser in C[2 * M:]]
        F.append(sum((self.th[i].cos() * X[i] for i in range(M)), arb(0)))
        return [a.mid() for a in F], st

    def evaluate(self, X):
        """the rows F and the Jacobian J at X (as arb midpoints), and the path's statistics with the step's cost"""
        M, Nu, n, S, eps, K0 = self.M, self.Nu, self.n, self.S, self.eps, self.K0
        th = self.th
        one = acb(1)
        P, c0, Dl = X[:M], X[M:2 * M], X[2 * M]
        model = PA.FormS(n, Dl, M, P, c0, src=S)
        t, c_cpu = time.time(), time.process_time()
        C = model.centre(K0)
        Cp = []
        for u in range(Nu):
            Xp = list(X)
            e = eps * max(abs(tofloat(X[u])), 1.0)
            Xp[u] = X[u] + e
            mp_ = PA.FormS(n, Xp[2 * M], M, Xp[:M], Xp[M:2 * M], src=S)
            Cp.append((mp_.centre(K0), e))

        def C_t(x):
            b = csum(C, x)
            cols = []
            for Cu, e in Cp:
                cols.append([(a - c) / e for a, c in zip(csum(Cu, x), b)])
            return acb_mat(len(b), Nu, [PA.mid(cols[u][r]) for r in range(len(b)) for u in range(Nu)])

        def mk(mdl):
            dD = Dl * eps
            return PA.FormS(n, Dl + dD, M, P, c0, src=S), 2 * M, dD

        if self.series_read:
            y, Tm = csum(C, acb(self.x0)), C_t(acb(self.x0))
            st = dict(steps=0, series=0, newton=0, leg1_tail=tail(C, acb(self.x0)))
        else:
            y, st, ex = PA.run(model, self.x0, self.phi0, sign=1, rc=self.rc, k=self.k, eta=self.eta, K0=K0,
                               tangent=(C_t, mk))
            Tm = ex["tangent"]
        c1 = csum(C, one)
        Ct1 = C_t(one)
        F, J = [], []
        for i in range(M):
            F.append((y[i] + y[M + i]).imag)
            J.append([(Tm[i, u] + Tm[M + i, u]).imag for u in range(Nu)])
        for i in range(M):
            F.append(c1[2 * M + i].real - 1)
            J.append([Ct1[2 * M + i, u].real for u in range(Nu)])
        F.append(sum((th[i].cos() * P[i] for i in range(M)), arb(0)))
        J.append([th[u].cos() if u < M else arb(0) for u in range(Nu)])
        st["cost_s"] = time.time() - t
        st["cost_cpu_s"] = time.process_time() - c_cpu  # same span as cost_s, without time spent waiting
        return [a.mid() for a in F], [[a.mid() for a in row] for row in J], st

    def kappas(self, J, X):
        """(kappa, kappa_raw, sigma_min/sigma_max of the plain rows)"""
        M, Nu = self.M, self.Nu
        A = mp.matrix([[mp.mpf(v.str(40, radius=False)) for v in row] for row in J])
        sv = mp.svd_r(A, compute_uv=False)
        k_raw = sv[0] / sv[sv.rows - 1] if sv[sv.rows - 1] > 0 else mp.inf
        P = [mp.mpf(v.str(40, radius=False)) for v in X[:M]]
        thm = [mp.pi * i / M for i in range(M)]
        om = 2 * mp.pi / mp.mpf(X[2 * M].str(40, radius=False))
        # Pi(theta) = omega^-1 int_0^theta (P^2 - <P^2>): P^2 on the lanes is even, its DFT gives the integral
        P2 = [p * p for p in P]
        Pi = []
        for t in thm:
            s = (t * 0)
            for h in range(2, M, 2):  # even harmonics of P^2 on M lanes
                a = 2 * sum(P2[i] * mp.cos(h * thm[i]) for i in range(M)) / M
                b = 2 * sum(P2[i] * mp.sin(h * thm[i]) for i in range(M)) / M
                s += (a * mp.sin(h * t) - b * (mp.cos(h * t) - 1)) / h
            Pi.append(s / om)
        W = mp.matrix(Nu, Nu)
        r = 0
        for hj in range(1, M, 2):  # odd harmonics; cos and sin parts
            for f in (mp.cos, mp.sin):
                for i in range(M):
                    W[r, i] = f(hj * thm[i]) * mp.exp(-Pi[i])
                r += 1
        for i in range(M + 1):
            W[M + i, M + i] = 1
        B = W * A
        for r in range(Nu):
            if r < M:
                lev = [r - r % 2, r - r % 2 + 1]
            elif r < 2 * M:
                lev = list(range(M, 2 * M))
            else:
                lev = [2 * M]
            s = mp.sqrt(sum(sum(B[q, c] ** 2 for c in range(Nu)) for q in lev))
            if s == 0:
                continue  # a level whose rows vanish (inside_series): kappa is infinite
            for c in range(Nu):
                B[r, c] /= s
        sv2 = mp.svd_r(B, compute_uv=False)
        k = sv2[0] / sv2[sv2.rows - 1] if sv2[sv2.rows - 1] > 0 else mp.inf
        return float(k), float(k_raw), float(sv[sv.rows - 1] / sv[0])

    def gains(self, J):
        """d Im u(x0)/dDelta by odd harmonic: the lanes' DFT of the Jacobian's Delta column over the selection rows"""
        M = self.M
        thm = [mp.pi * i / M for i in range(M)]
        dcol = [mp.mpf(J[i][2 * M].str(30, radius=False)) for i in range(M)]
        gain = {}
        for h in range(1, M, 2):
            a = 2 * sum(dcol[i] * mp.cos(h * thm[i]) for i in range(M)) / M
            b = 2 * sum(dcol[i] * mp.sin(h * thm[i]) for i in range(M)) / M
            gain[str(h)] = float(mp.sqrt(a * a + b * b))
        return gain
