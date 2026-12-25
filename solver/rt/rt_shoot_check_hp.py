"""An independent residual of a state of the RT shooting solver (rt_shoot.py's file) in 45 digits.

    python3 solver/rt/rt_shoot_check_hp.py STATE.rts [--bar=1e-29] [--cbar=1e-2] [--ends=1] [--bits=192] [--procs=4]
                  [--zmax=3] [--order=K] [--kc=K] [--ks=K] [--vary=1] [--only=centre,seg2,...] [--json=OUT]
                  [--vs=REF.json [--ratio=10]] [--mutate=o1|o2|o3|o4|end|dconst]
    python3 solver/rt/rt_shoot_check_hp.py --compare_eqs=1

The equations Omega_i^+- (i = 1..5) are typed from Eq. (5) of Ecker, Ecker and Grumiller, arXiv:2611.07007, in the fields
omega_i^+-, with D^+- = +- d_t + mu (1 +- xi) d_xi (not from rt_shoot_check.py, nor any line of solver/rt/shoot). The
state's file gives s_i = omega_i^+ + omega_i^-, d_i = omega_i^+ - omega_i^-, and every value as a sum of up to four
float64 parts; D is the exact sum of its two parts, the nodes the exact doubles of the file.

From each node's state the fields are carried to the next node by their Taylor series in xi (python-flint arb_series, 192
bits by default, balls kept), with the series taken to the order where the last term is below 1e-60 and the step
shortened until z = M h / (2 mu) <= zmax. d_t is the exact trigonometric derivative on the M points t_j = 2 pi j / M:
the matrix of the interpolant over the harmonics k = -M/2 + 1 .. M/2 - 1 for the periodic fields (omega_1, omega_2,3^+-:
the Nyquist harmonic M/2 has no derivative, since cos(M t / 2) is a real function on the points and its derivative
vanishes there), over k + 1/2 with k = -M/2 .. M/2 - 1 for the antiperiodic omega_4^+- (no Nyquist harmonic). That is the
convention of rt_shoot_check.py's `dt` and of the solver.

With --ends=1 the two series at xi = 0 and xi = 1 are found order by order from Omega_i^+- by probing (the rows at
order k are affine in the unknowns of order k; their matrix is read off by unit probes), in the same precision.

Printed per segment: the largest mismatch of omega_1 and of each s_i, d_i at the right end (the numbers `rtshoot
resid` prints per block: block 0 is the centre, the last the light cone); then the largest Omega_1^+ - Omega_1^- (the
constraint the solver does not impose) and Omega_5^+- at the nodes. Exit 1 when a block's mismatch is not below --bar, or
one of the last two is not below --cbar. A state's mismatch is how far its solve converged, so --bar has no one right
value: take ten times the |F| that `rtshoot` printed for the state. A fault of the solver's equations shows as a mismatch
far above that |F| (the constants of D rounded to double-double: 1.0e-33 against 1.4e-37, at the two ends only;
notes/RT_RESIDUAL_HP.md). A series' truncation is below 1e-60 by its
last terms. There are no error bars: the radii of arb balls grow with every step by far more than the rounding they
cover, so each value is kept as its midpoint. --vary=1 does each piece again with 64 more bits, half the step and, for
an end, 30 more orders, and prints the largest difference of the two results' values: the arithmetic's and the series'
error.
Mutations (each must exit 1): o1..o4 scale one coefficient of Omega_1..4 by 1 + 1e-3, end scales the end values by
1 + 1e-6, dconst puts D - 1, D - 2, D - 3 and (D - 3)(D - 2) off by 2^-107 of themselves, the largest error of a
rounding to double-double; it needs a state and a --bar well below 1e-33.
--vs=REF.json compares each block's mismatch with a stored run's and exits 1 above --ratio (10) times it, which is how a
state solved less far than another at the same D and M is told from it.
"""
import os
import sys
import json
import math
import struct
import time
import multiprocessing as mp
from flint import arb, arb_series, arb_mat, ctx

NAMES = ("w1", "s2", "d2", "s3", "d3", "s4", "d4")
KEYS = ("w1", "p2", "m2", "p3", "m3", "p4", "m4")        # the order of the seven fields
ANTI = (False, False, False, False, False, True, True)


# ------------------------------------------------------------------------------------------------ the state
def read_state(path, bits):
    """(D as arb, D's two parts, M, nodes (doubles), z: the values as arb, each the exact sum of its parts)"""
    ctx.prec = 400
    head, rows = {}, []
    with open(path) as f:
        assert f.readline().strip() == "rtshoot 1", path
        for line in f:
            w = line.split()
            if w[0] == "n":
                break
            head[w[0]] = w[1:]
        for line in f:
            rows.append([arb(struct.unpack(">d", bytes.fromhex(v))[0]) for v in line.split()])
    if "D" not in head:
        sys.exit(f"{path}: no D line (a state in W and eps is not read here)")
    z = []
    for r in rows:
        s = arb(0)
        for v in r:
            s = s + v
        z.append(s)
    ctx.prec = bits
    Dp = [float(v) for v in head["D"]]
    D = arb(Dp[0]) + arb(Dp[1])
    M = int(head["M"][0])
    nodes = [float(v) for v in head["nodes"]]
    assert len(z) == 3 * M + 7 * M * len(nodes) + 4 * M + 1, (len(z), M, len(nodes))
    return dict(D=D, Dparts=Dp, M=M, nodes=nodes, z=z, mu=z[-1])


def fields_at(st, i):
    """the 7 lists (over t) omega_1, omega_2^+, omega_2^-, ... at node i, from s_i and d_i"""
    M = st["M"]
    base = 3 * M + 7 * M * i
    g = lambda a: st["z"][base + a * M: base + (a + 1) * M]
    out = [g(0)]
    for j in range(3):
        s, d = g(1 + 2 * j), g(2 + 2 * j)
        out += [[(a + b) / 2 for a, b in zip(s, d)], [(a - b) / 2 for a, b in zip(s, d)]]
    return out


def centre_data(st):
    M = st["M"]
    return [st["z"][i * M:(i + 1) * M] for i in range(3)]          # d_i = omega_i^+ - omega_i^- at xi = 0


def cone_data(st):
    M, K = st["M"], len(st["nodes"])
    b = 3 * M + 7 * M * K
    return [st["z"][b + i * M: b + (i + 1) * M] for i in range(4)]  # omega_2^+, omega_2^-, omega_3^-, omega_4^-


# ------------------------------------------------------------------------------------------------ d_t
def dmatrix(M, anti):
    """D_jl = -(1/M) sum_k kappa sin(kappa (t_j - t_l)), the derivative of the interpolant on the points 2 pi j / M"""
    pi = arb.pi()
    if anti:
        ks = [arb(k) + arb(1) / 2 for k in range(-M // 2, M // 2)]
    else:
        ks = [arb(k) for k in range(-M // 2 + 1, M // 2)]
    g = {m: -sum((k * (2 * pi * m / M * k).sin() for k in ks), arb(0)) / M for m in range(-(M - 1), M)}
    return [[g[j - l] for l in range(M)] for j in range(M)]


def dd(x):
    """x rounded to double-double (two float64)"""
    hi = float(x.mid())
    lo = float((x - hi).mid())
    return arb(hi) + arb(lo)


class Eq:
    """The equations of Eq. (5), the constants of D and d_t"""

    def __init__(self, st, mut=None):
        self.M, self.D, self.mu, self.mut = st["M"], st["D"], st["mu"], mut
        D = self.D
        self.c1, self.c2, self.c3 = D - 1, D - 2, D - 3
        self.c32 = (D - 3) * (D - 2)
        if mut == "dconst":
            # A constant that needs more than the 106 bits of a double-double is off by up to 2^-107 of itself after the
            # rounding. D - 1, D - 2, D - 3 and (D - 3)(D - 2) of a D that is a double are exact in double-double, so
            # rounding them changes nothing; the four are put off by that largest error instead, alternating in sign.
            u = arb(2) ** -107
            self.c1, self.c2 = self.c1 * (1 + u), self.c2 * (1 - u)
            self.c3, self.c32 = self.c3 * (1 + u), self.c32 * (1 - u)
        if mut and mut.startswith("c32:"):                 # exploratory: (D - 3)(D - 2) times 1 + eps
            self.c32 = self.c32 * (1 + arb(mut[4:]))
        self.e = {k: (arb(1) + arb(1) / 1000 if mut == k else arb(1)) for k in ("o1", "o2", "o3", "o4")}
        self.Dp, self.Da = dmatrix(self.M, False), dmatrix(self.M, True)

    def dt(self, f, anti):
        Dm = self.Dp if not anti else self.Da
        return [sum((Dm[j][l] * f[l] for l in range(self.M)), 0 * f[0]) for j in range(self.M)]

    # ---- Eq. (5): Omega_i^s without xi (D^s + s mu) omega, written with w2[+-1], w3[+-1], w4[+-1]
    def rest(self, i, s, x, w1, w2, w3, w4):
        mu, c1, c2, c3, e = self.mu, self.c1, self.c2, self.c3, self.e
        q = -s
        if i == 1:
            return (mu * c2 * w1 + x / 4 * (c3 * (w1 * w1 + w2[1] * w2[1] + w2[-1] * w2[-1] - 2 * w2[q] * (w2[s] + w1))
                                            - 2 * c1 * e["o1"] * w1 * w2[s] + 4 * w3[s] * (w1 + w2[s] - w2[q])
                                            - 4 * w4[s] * w4[s]))
        if i == 2:
            return (mu * (c3 * w1 + w2[1] + w2[-1])
                    + x / 4 * (e["o2"] * c3 * (w1 * w1 + w2[1] * w2[1] + w2[-1] * w2[-1] - 2 * w1 * (w2[1] + w2[-1]))
                               - 2 * c1 * w2[1] * w2[-1]))
        if i == 3:
            return (-mu / 2 * e["o3"] * self.c32 * w1
                    + x / 4 * c2 * (c3 * ((w2[1] + w2[-1]) * w1 - w1 * w1 / 2 - (w2[1] - w2[-1]) * (w2[1] - w2[-1]) / 2)
                                    - 2 * w4[1] * w4[-1]))
        if i == 4:
            return (mu / 2 * e["o4"] * c2 * (w4[1] + w4[-1]) - x / 2 * c2 * (w4[1] * w2[-1] + w4[-1] * w2[1]))
        if i == 5:
            return 2 * mu * (w2[s] - w3[s]) + x * (2 * w3[s] * w2[s] - w2[s] * w2[s] - w4[s] * w4[s])

    def point(self, Y, j):
        w1, p2, m2, p3, m3, p4, m4 = (Y[k][j] for k in range(7))
        return w1, {1: p2, -1: m2}, {1: p3, -1: m3}, {1: p4, -1: m4}

    def rhs(self, x, Y):
        """d/dxi of the 7 fields from Omega_i^+- = 0: Omega_1^+ + Omega_1^- has d_xi omega_1 alone; Omega_i^+ holds
        D^+ omega_i^-, Omega_i^- holds D^- omega_i^+. x is a number or a series in the step's variable."""
        M, mu = self.M, self.mu
        DT = [self.dt(Y[k], ANTI[k]) if k else None for k in range(7)]
        xm, xp, x0 = 1 / (mu * (1 - x)), 1 / (mu * (1 + x)), 1 / (2 * mu * x)
        out = [[None] * M for _ in range(7)]
        for j in range(M):
            w1, w2, w3, w4 = self.point(Y, j)
            out[0][j] = -(self.rest(1, 1, x, w1, w2, w3, w4) + self.rest(1, -1, x, w1, w2, w3, w4)) * x0
            for i in (2, 3, 4):
                p, m = Y[2 * i - 3][j], Y[2 * i - 2][j]
                rp = self.rest(i, 1, x, w1, w2, w3, w4)               # in Omega_i^+, with D^+ omega_i^-
                rm = self.rest(i, -1, x, w1, w2, w3, w4)              # in Omega_i^-, with D^- omega_i^+
                out[2 * i - 3][j] = (-rm / x + mu * p + DT[2 * i - 3][j]) * xm
                out[2 * i - 2][j] = (-rp / x - mu * m - DT[2 * i - 2][j]) * xp
        return out

    def others(self, x, Y):
        """|Omega_1^+ - Omega_1^-| and |Omega_5^+-| of the state at xi = x (numbers)"""
        mu = self.mu
        d = self.rhs(x, Y)
        dtw = self.dt(Y[0], False)
        dt = {k: self.dt(Y[k], ANTI[k]) for k in range(1, 7)}
        c1m, o5m = arb(0), arb(0)
        for j in range(self.M):
            w1, w2, w3, w4 = self.point(Y, j)
            # Omega_1^+ - Omega_1^-: x (D^+ - D^-) omega_1 = x (2 d_t + 2 mu xi d_xi), x s mu omega_1 -> 2 x mu omega_1
            c = (x * (2 * dtw[j] + 2 * mu * x * d[0][j] + 2 * mu * w1)
                 + self.rest(1, 1, x, w1, w2, w3, w4) - self.rest(1, -1, x, w1, w2, w3, w4))
            c1m = max(c1m, abs(c.mid()))
            for s, k in ((1, 1), (-1, 2)):
                Dw = s * dt[k][j] + mu * (1 + s * x) * d[k][j]
                o5 = x * (Dw + s * mu * Y[k][j]) + self.rest(5, s, x, w1, w2, w3, w4)
                o5m = max(o5m, abs(o5.mid()))
        return c1m, o5m


# ------------------------------------------------------------------------------------------------ the integrator
def taylor_step(eq, x0, h, Y0, K, tol):
    """The fields at x0 + h from those at x0: Picard iteration on the series in s = xi - x0, one order per pass.
    Returns (fields, orders used, size of the last term)."""
    M = eq.M
    C = [[[y] for y in Yf] for Yf in Y0]
    last = None
    for it in range(K):
        n = it + 1
        x = arb_series([x0, 1], prec=n)
        Y = [[arb_series(c[:n], prec=n) for c in Cf] for Cf in C]
        F = eq.rhs(x, Y)
        for k in range(7):
            for j in range(M):
                co = F[k][j].coeffs()
                C[k][j].append(arb((co[it] if len(co) > it else arb(0)).mid()) / (it + 1))
        last = max(float(abs(C[k][j][-1].mid() * h ** (it + 1))) for k in range(7) for j in range(M))
        if tol is not None and last < tol and it > 4:
            break
    hp = [arb(1)]
    for k in range(1, len(C[0][0])):
        hp.append(hp[-1] * h)
    out = [[arb(sum((c[k] * hp[k] for k in range(len(c))), arb(0)).mid()) for c in Cf] for Cf in C]
    return out, len(C[0][0]) - 1, last


def segment(args):
    """integrate node i -> i + 1 of the state; returns the mismatch of the 7 fields and the steps, order and size"""
    path, bits, i, zmax, order, mut, keep = args
    ctx.prec = bits
    ctx.cap = 400
    st = read_state(path, bits)
    eq = Eq(st, mut)
    a, b = arb(st["nodes"][i]), arb(st["nodes"][i + 1])
    Y = fields_at(st, i)
    z = st["M"] * float((b - a).mid()) / (2 * float(st["mu"].mid()))
    nsub = max(1, math.ceil(z / zmax))
    h = (b - a) / nsub
    t0, kmax, lastmax = time.time(), 0, 0.0
    for s in range(nsub):
        x0 = a + s * h
        Y, k, last = taylor_step(eq, x0, h, Y, order or 400, None if order else 1e-62)
        kmax, lastmax = max(kmax, k), max(lastmax, last)
    info = dict(steps=nsub, order=kmax, last=lastmax, secs=time.time() - t0)
    return (mismatch(Y, fields_at(st, i + 1)), info) + ((Y,) if keep else ())


def mismatch(A, B):
    """the largest |difference| of omega_1 and of s_i, d_i (from the omega_i^+-) over t, and the largest ball radius"""
    def mx(v):
        return max(abs(x.mid()) for x in v)
    e = [[a - b for a, b in zip(A[k], B[k])] for k in range(7)]
    out = [mx(e[0])]
    for i in (1, 3, 5):
        out += [mx([p + m for p, m in zip(e[i], e[i + 1])]), mx([p - m for p, m in zip(e[i], e[i + 1])])]
    return [float(v) for v in out]


# ------------------------------------------------------------------------------------------------ the two ends
def coef(r, k):
    c = r.coeffs()
    return c[k] if len(c) > k else arb(0)


def make(C, n):
    """the series (prec n) of the coefficient lists C (7 fields, M points)"""
    return [[arb_series(c[:n] + [arb(0)] * (n - len(c)), prec=n) for c in Cf] for Cf in C]


def series_rows(eq, F, end, DT=None, ts=None):
    """The seven equations Omega_1^+ + Omega_1^-, Omega_i^+, Omega_i^- (i = 2, 3, 4) of the series F (7 lists over t, in h:
    xi = h at end 0, xi = 1 - h at end 1), as lists over t of series. DT: d_t of the six fields, when already known."""
    M, mu = eq.M, eq.mu
    n = F[0][0].prec
    x = arb_series([0, 1], prec=n) if end == 0 else arb_series([1, -1], prec=n)
    if DT is None:
        DT = [None] + [eq.dt(F[k], ANTI[k]) for k in range(1, 7)]
    dX = (lambda s: s.derivative()) if end == 0 else (lambda s: -s.derivative())
    rows = [[] for _ in range(7)]
    for j in (range(M) if ts is None else ts):
        w1, w2, w3, w4 = eq.point(F, j)
        rows[0].append(2 * mu * x * dX(w1) + eq.rest(1, 1, x, w1, w2, w3, w4) + eq.rest(1, -1, x, w1, w2, w3, w4))
        for i in (2, 3, 4):
            p, m = F[2 * i - 3][j], F[2 * i - 2][j]
            rows[2 * i - 3].append(x * (DT[2 * i - 2][j] + mu * (1 + x) * dX(m) + mu * m) + eq.rest(i, 1, x, w1, w2, w3, w4))
            rows[2 * i - 2].append(x * (-DT[2 * i - 3][j] + mu * (1 - x) * dX(p) - mu * p) + eq.rest(i, -1, x, w1, w2, w3, w4))
    return rows


def strip(a):
    return arb(a.mid())


def small(C, h, tol, k):
    """the largest |coefficient| h^k of the order k"""
    return max(float(abs(c[k].mid() * h ** k)) for Cf in C for c in Cf if len(c) > k)


def centre_series(eq, d, h, kc=None, tol=1e-62):
    """The fields at xi = h with omega_i^+ - omega_i^- = d_i at xi = 0 (and omega_1 = 0). The order-k part of the equations
    is affine in the seven unknowns of order k, with one 7 x 7 matrix for every t: read off by unit probes."""
    M = eq.M
    C = [[[arb(0)] for _ in range(M)] for _ in range(7)]
    for i in range(3):
        C[1 + 2 * i] = [[di / 2] for di in d[i]]
        C[2 + 2 * i] = [[-di / 2] for di in d[i]]
    quiet = 0
    k = 0
    while True:
        k += 1
        n = k + 2
        for Cf in C:
            for c in Cf:
                c.append(arb(0))
        F = make(C, n)
        DT = [None] + [eq.dt(F[q], ANTI[q]) for q in range(1, 7)]
        base = series_rows(eq, F, 0, DT)
        # the matrix does not depend on the fields: the d_t terms carry xi and the quadratic terms too, so probes on zero
        # fields; and it is the same at every t. (Probes on the fields would subtract numbers of the size of the series.)
        z0 = [arb_series([0], prec=n)] * M
        A0 = [[None] * 7 for _ in range(7)]
        for jf in range(7):
            Cp = [[[arb(0)] * k + [arb(1 if q == jf else 0)] for c in Cf[:1]] for q, Cf in enumerate(C)]
            rows = series_rows(eq, make(Cp, n), 0, [None] + [z0] * 6, ts=[0])
            for r in range(7):
                A0[r][jf] = coef(rows[r][0], k)
        A = [A0] * M
        for t in range(M):
            b = arb_mat(7, 1, [-coef(base[r][t], k) for r in range(7)])
            u = arb_mat(7, 7, [A[t][r][q] for r in range(7) for q in range(7)]).solve(b)
            for q in range(7):
                C[q][t][k] = strip(u[q, 0])
            if eq.mut == "dconst":
                # the reciprocal 1 / (k + D - 2) of omega_1's and omega_4^+ + omega_4^-'s diagonal, rounded to double-double
                r = 1 / (k + eq.D - 2)
                rho = (dd(r) - r) / r
                C[0][t][k] = strip(C[0][t][k] * (1 + rho))
                sh = rho * (C[5][t][k] + C[6][t][k]) / 2
                C[5][t][k], C[6][t][k] = strip(C[5][t][k] + sh), strip(C[6][t][k] + sh)
        if kc:
            if k >= kc:
                break
        else:
            quiet = quiet + 1 if small(C, h, tol, k) < tol else 0
            if quiet >= 3 and k > 8:
                break
    Y = [[arb(sum((c[q] * h ** q for q in range(len(c))), arb(0)).mid()) for c in Cf] for Cf in C]
    return Y, k


def cone_unknowns(k):
    """(field, order) of the seven unknowns at order k: omega_1 (omega_2^+ at k >= 1), omega_3^+, omega_4^+ at order k and
    omega_1, omega_2^-, omega_3^-, omega_4^- at order k + 1; omega_2^+ at k = 0 is given"""
    return [(0 if k == 0 else 1, k), (3, k), (5, k), (0, k + 1), (2, k + 1), (4, k + 1), (6, k + 1)]


def cone_matrix(eq, C, k, central):
    """d(order k of the seven rows) / d(unknowns of order k), from C's orders below k + 2, by unit probes. The d_t of a
    probe is the base's plus the probe's column of the matrix."""
    M = eq.M
    n = k + 2
    F = make(C, n)
    DT = [None] + [eq.dt(F[q], ANTI[q]) for q in range(1, 7)]
    base = series_rows(eq, F, 1, DT)
    b0 = [[coef(base[r][t], k) for t in range(M)] for r in range(7)]
    A = [[None] * (7 * M) for _ in range(7 * M)]
    for u, (jf, o) in enumerate(cone_unknowns(k)):
        for l in range(M):
            col = []
            for sg in ((1, -1) if central else (1,)):
                Cp = [[c if (q != jf or t != l) else c[:o] + [c[o] + sg] + c[o + 1:] for t, c in enumerate(Cf)]
                      for q, Cf in enumerate(C)]
                Fp = make(Cp, n)
                DTp = list(DT)
                if jf:
                    e = arb_series([0] * o + [sg], prec=n)
                    Dm = eq.Da if ANTI[jf] else eq.Dp
                    DTp[jf] = [DT[jf][j] + Dm[j][l] * e for j in range(M)]
                rows = series_rows(eq, Fp, 1, DTp)
                col.append([coef(rows[r][t], k) for r in range(7) for t in range(M)])
            for rt in range(7 * M):
                r, t = divmod(rt, M)
                A[rt][u * M + l] = (col[0][rt] - col[1][rt]) / 2 if central else col[0][rt] - b0[r][t]
    return A, b0


def solve_dense(A, b, M):
    """x with A x = b: approximate LU in the working precision, then one refinement with the residual"""
    N = len(b)
    Am = arb_mat(N, N, [strip(a) for row in A for a in row])
    bm = arb_mat(N, 1, b)
    x = Am.solve(bm, algorithm="approx")
    x = x + Am.solve(bm - Am * x, algorithm="approx")
    return [strip(x[i, 0]) for i in range(N)]


def cone_series(eq, e, h, ks=None, tol=1e-62):
    """The fields at xi = 1 - h with (omega_2^+, omega_2^-, omega_3^-, omega_4^-) = e at xi = 1, order by order. Order 0 is
    quadratic in omega_1: Newton on the unit-probe Jacobian; from order 1 the matrix is affine in k (three probes and an
    assertion), and each order solves one dense system."""
    M = eq.M
    C = [[[arb(0)] for _ in range(M)] for _ in range(7)]
    C[1], C[2], C[4], C[6] = ([[v] for v in e[0]], [[v] for v in e[1]], [[v] for v in e[2]], [[v] for v in e[3]])
    for Cf in C:
        for c in Cf:
            c.append(arb(0))                                    # room for order 1
    unk = cone_unknowns(0)
    for it in range(40):
        A, b0 = cone_matrix(eq, C, 0, True)
        res = max(abs(strip(v)) for r in b0 for v in r)
        if res < arb("1e-58") and it > 0:
            break
        dz = solve_dense(A, [-v for r in b0 for v in r], M)
        for u, (jf, o) in enumerate(unk):
            for t in range(M):
                C[jf][t][o] = C[jf][t][o] + dz[u * M + t]
    base0 = float(res)
    mats = []
    for k in (1, 2, 3):
        for Cf in C:
            for c in Cf:
                while len(c) < k + 2:
                    c.append(arb(0))
        mats.append(cone_matrix(eq, [[c[:1] + [arb(0)] * (len(c) - 1) for c in Cf] for Cf in C], k, False)[0])
    A1, A2, A3 = mats
    gap = max(abs(strip(A3[i][j] - 2 * A2[i][j] + A1[i][j])) for i in range(7 * M) for j in range(7 * M))
    sc = max(abs(strip(a)) for row in A3 for a in row)
    assert gap < 1e-40 * sc, f"the cone's matrix is not affine in k: {gap}"
    quiet, k = 0, 0
    while True:
        k += 1
        for Cf in C:
            for c in Cf:
                while len(c) < k + 2:
                    c.append(arb(0))
        F = make(C, k + 2)
        base = series_rows(eq, F, 1)
        b = [-coef(base[r][t], k) for r in range(7) for t in range(M)]
        Ak = [[A1[i][j] + (k - 1) * (A2[i][j] - A1[i][j]) for j in range(7 * M)] for i in range(7 * M)]
        dz = solve_dense(Ak, b, M)
        for u, (jf, o) in enumerate(cone_unknowns(k)):
            for t in range(M):
                C[jf][t][o] = C[jf][t][o] + dz[u * M + t]
        if ks:
            if k >= ks:
                break
        else:
            quiet = quiet + 1 if small(C, h, tol, k) < tol else 0
            if quiet >= 3 and k > 8:
                break
    Y = [[arb(sum((c[q] * h ** q for q in range(k + 1)), arb(0)).mid()) for c in Cf] for Cf in C]
    return Y, k


# ------------------------------------------------------------------------------------------------ the run
def piece(path, bits, zmax, order, kc, ks, mut, what):
    """(the fields at the right end of a segment or at the first or last node from an end series, the node's index in the
    state, info), carried out at `bits`"""
    ctx.prec = bits
    ctx.cap = 400
    t0 = time.time()
    if what[0] == "seg":
        r = segment((path, bits, what[1], zmax, order, mut, True))
        return r[2], what[1] + 1, r[1]
    st = read_state(path, bits)
    eq = Eq(st, mut)
    scale = arb(1) + arb(1) / 10**6 if mut == "end" else arb(1)
    if what[0] == "centre":
        d = [[v * scale for v in r] for r in centre_data(st)]
        Y, k = centre_series(eq, d, arb(st["nodes"][0]), kc)
        return Y, 0, dict(order=k, secs=time.time() - t0)
    e = [[v * scale for v in r] for r in cone_data(st)]
    Y, k = cone_series(eq, e, 1 - arb(st["nodes"][-1]), ks)
    return Y, len(st["nodes"]) - 1, dict(order=k, secs=time.time() - t0)


def task(args):
    """one piece of the check, in a worker: ('seg', i), ('node', i), ('centre',) or ('cone',). With vary the piece is done
    again at bits + 64 with the step halved (zmax / 2) and, for an end series, 30 more orders, and the largest
    difference of the two results' values is returned too."""
    path, bits, zmax, order, kc, ks, mut, what, vary = args
    ctx.prec = bits
    ctx.cap = 400
    if what[0] == "node":
        t0 = time.time()
        st = read_state(path, bits)
        c1, o5 = Eq(st, mut).others(arb(st["nodes"][what[1]]), fields_at(st, what[1]))
        return what, [float(c1), float(o5)], dict(secs=time.time() - t0)
    Y, i, info = piece(path, bits, zmax, order, kc, ks, mut, what)
    st = read_state(path, bits)
    mis = mismatch(Y, fields_at(st, i))
    if vary:
        k2 = info["order"] + 30
        Y2, _, info2 = piece(path, bits + 64, zmax / 2, None, k2 if what[0] == "centre" else None,
                             k2 if what[0] == "cone" else None, mut, what)
        ctx.prec = bits + 64
        info["vary"] = float(max(abs((x - y).mid()) for A, B in zip(Y, Y2) for x, y in zip(A, B)))
        info["secs"] += info2["secs"]
    return what, mis, info


def compare_eqs():
    """The terms of Eq. (5) typed here against rt_shoot_check.py's, at 50 random points each, with every coefficient's
    mutation: exit 1 when they differ by more than 1e-12 (float64 rounding of the other's terms is about 1e-14)."""
    import random
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from rt_shoot_check import Eqs as Other
    import numpy as np
    ctx.prec = 192
    rng, worst = np.random.default_rng(5), 0.0
    D, mu = 7.3, 0.37
    for mut in (None, "o1", "o2", "o3", "o4"):
        mine, other = Eq(dict(D=arb(D), M=8, mu=arb(mu)), mut), Other(D, mu, 8, mut)
        for _ in range(50):
            y, x = rng.standard_normal((7, 1)), float(rng.uniform(0.05, 0.95))
            w1, p2, m2, p3, m3, p4, m4 = [arb(float(v)) for v in y[:, 0]]
            a = [mine.rest(1, 1, arb(x), w1, {1: p2, -1: m2}, {1: p3, -1: m3}, {1: p4, -1: m4}),
                 mine.rest(1, -1, arb(x), w1, {1: p2, -1: m2}, {1: p3, -1: m3}, {1: p4, -1: m4})]
            a += [mine.rest(i, 1, arb(x), w1, {1: p2, -1: m2}, {1: p3, -1: m3}, {1: p4, -1: m4}) for i in (2, 3, 4)]
            worst = max(worst, max(abs(float(u[0]) - float(v.mid())) for u, v in zip(other.rest(x, y), a)))
    print(f"Omega_i^+- of Eq. (5) here against rt_shoot_check.py's, 5 coefficient settings, 50 points each: largest difference {worst:.1e}")
    sys.exit(0 if worst < 1e-12 else 1)


def main():
    if "--compare_eqs=1" in sys.argv:
        compare_eqs()
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    if len(pos) != 1 or set(kw) - {"bar", "ends", "bits", "procs", "zmax", "order", "kc", "ks", "mutate", "json", "vary", "cbar", "only", "vs", "ratio"}:
        sys.exit(__doc__)
    path, bar, mut = pos[0], float(kw.get("bar", 1e-29)), kw.get("mutate")
    if mut not in (None, "o1", "o2", "o3", "o4", "end", "dconst") and not (mut or "").startswith("c32:"):
        sys.exit(__doc__)
    bits, ends = int(kw.get("bits", 192)), kw.get("ends", "0") == "1"
    order = int(kw["order"]) if "order" in kw else None
    ctx.prec = bits
    st = read_state(path, bits)
    K = len(st["nodes"])
    print(f"{path}: D parts {st['Dparts']} M {st['M']} mu {st['mu'].str(30, radius=False)} nodes {st['nodes']} bits {bits}", flush=True)
    M = st["M"]
    nyq = max(abs(sum(((-1) ** j * v for j, v in enumerate(f)), arb(0)).mid()) / M
              for i in range(K) for f in fields_at(st, i)[:5])
    print(f"  Nyquist harmonic (k = M/2) of the periodic fields at the nodes: largest amplitude {float(nyq):.1e}; d_t drops it", flush=True)
    jobs = ([("centre",)] if ends else []) + ([("cone",)] if ends else []) + [("seg", i) for i in range(K - 1)] + \
        [("node", i) for i in range(K)]
    if "only" in kw:                                    # e.g. --only=centre,cone,seg2,node0 (a part of the run)
        want = kw["only"].split(",")
        jobs = [w for w in jobs if "".join(str(v) for v in w) in want]
    args = [(path, bits, float(kw.get("zmax", 3)), order, int(kw.get("kc", 0)) or None, int(kw.get("ks", 0)) or None, mut, w,
             kw.get("vary", "0") == "1") for w in jobs]
    t0 = time.time()
    with mp.get_context("spawn").Pool(int(kw.get("procs", 4))) as pool:
        out = {r[0]: r for r in pool.imap_unordered(task, args)}
    nodes = st["nodes"]
    print(f"  mismatch of {' '.join(NAMES)}")
    blocks, report = [], []
    names = ([("centre", f"0 .. {nodes[0]:g}")] if ends else []) + \
        [(("seg", i), f"{nodes[i]:g} .. {nodes[i + 1]:g}") for i in range(K - 1)] + \
        ([("cone", f"1 .. {nodes[-1]:g}")] if ends else [])
    for key, label in names:
        if (((key,) if isinstance(key, str) else key)) not in out:
            continue
        r = out[(key,) if isinstance(key, str) else key]
        blocks.append(max(r[1]))
        report.append(dict(block=label, mismatch=r[1], **r[2]))
        print(f"  {label:12s} " + " ".join(f"{v:.1e}" for v in r[1]) + f"   ({r[2].get('secs', 0):.0f} s, order {r[2].get('order', '-')}"
              + (f", re-run with 64 more bits, half the step, 30 more orders at an end: values differ by {r[2]['vary']:.1e}" if "vary" in r[2] else "") + ")")
    c1 = max([out[("node", i)][1][0] for i in range(K) if ("node", i) in out] or [0.0])
    o5 = max([out[("node", i)][1][1] for i in range(K) if ("node", i) in out] or [0.0])
    worst = max(blocks or [0.0])
    cbar = float(kw.get("cbar", 1e-2))
    ok = worst < bar and max(c1, o5) < cbar
    if "vs" in kw:
        ref = {b["block"]: max(b["mismatch"]) for b in json.load(open(kw["vs"]))["blocks"]}
        ratio, floor = float(kw.get("ratio", 10)), 1e-45
        now = {b["block"]: max(b["mismatch"]) for b in report}
        worse = {k: (now[k], ref[k]) for k in now if k in ref and now[k] > max(ratio * ref[k], floor)}
        top = max((now[k] / max(ref[k], floor) for k in now if k in ref), default=0)
        print(f"  against {os.path.basename(kw['vs'])}: largest ratio of a block's mismatch to the reference's {top:.1e}; "
              f"{len(worse)} blocks above {ratio:g} times the reference (and above 1e-45)")
        ok = ok and not worse
    print(f"  largest mismatch {worst:.1e}; at the nodes Omega_1^+ - Omega_1^- {c1:.1e}, Omega_5^+- {o5:.1e}; "
          f"{'ok' if ok else 'FAIL'} (bars {bar:g}, {cbar:g} for "
          f"the two at the nodes){' (mutation ' + mut + ')' if mut else ''}  [{time.time() - t0:.0f} s]")
    if "json" in kw:
        with open(kw["json"], "w") as f:
            json.dump(dict(state=os.path.basename(path), M=st["M"], D=st["Dparts"], nodes=nodes, bits=bits, ends=ends,
                           nyquist=float(nyq), blocks=report, largest=worst, constraint=c1, omega5=o5, bar=bar, mutate=mut, ok=ok), f, indent=1)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
