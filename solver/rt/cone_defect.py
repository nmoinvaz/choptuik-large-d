"""An echoing solution of the light-ray flow at D = 4 as polynomials with many digits, and an enclosure of its defect.

The flow is d_sigma x = d_s((1 - s) x) + N(x), x = (q, W) (cone_core.py; Hernanz's Eqs. (11), (12) and (15)). On each of
Nw windows of length T / Nw the stored function x_bar is a polynomial of degree K in the time u in [0, 1] of the window and of
degree N in s. It is made from its value x_0 at sigma = 0 and T by integer arithmetic (numbers scaled by 2^P), so the
file holds only those. (The cone functions at the start of each window come from an iteration that stops at 2^24 units, so two
machines agree to about P - 30 bits.) `verify` takes the polynomials as they come out: how they were made does not
enter its bounds.

    python3 cone_defect.py polish ORBIT.npz|OLD.json MAP.npz OUT.json [--stages N:K:passes:P,...] [--Nw 140]
        x_0 and T by Newton steps on J x(T) = x(0): the closing error in integers, the inverse from cone_linear.py's map (--save)
    python3 cone_defect.py verify OUT.json [--bar 1e-20] [--first 0 --last 140] [--csv OUT.csv] [--mutate=NAME]
        ball arithmetic (python-flint): for every window an upper bound, over the closed ellipse E with the foci -1/4 and 21/20
        and eta = 0.22 and over all times of the window, of |d_sigma x_bar - d_s((1 - s) x_bar) - N(x_bar)|; the jumps
        between windows and the closing error J x_bar(T) - x_bar(0) in the same norm. Exits 1 when a bound exceeds --bar.

        --profiles OUT.npz also writes, for each window and each quarter of it, upper bounds of every coefficient function of the
        linearized flow on 40 sets xi E, xi = 0.025 to 1 (class Shells), which cone_tail.py takes
        --ichi OUT.npz writes the same bounds, windows and quarters for 1/chi alone (the candidate `ichi` widened by its defect)

`data/exist2_orbit.json` is solution 2 (320:42, from window 105 on 400:52, 256 bits, 140 windows), `data/exist2_defect.csv` its
check window by window, the --csv tables of five runs one after another.

What `verify` proves, when it exits 0: x_bar solves the flow up to a residual below the bar on E, with jumps below the bar, and
its cone functions exist on E (a has no zero there). It proves no solution: the inverse of the linearized problem is
not enclosed here. It trusts FLINT's ball arithmetic and this file.

The cone functions are defined by equations along the rays from s = 0. Candidates for them are polynomials, and Lemma 1 of
notes/SECOND_EXISTENCE_D4.md turns the defect of a candidate into a bound of its error.

Mutations of `verify` (each must exit 1): coef (one coefficient of x_0 moved by 1e-15 in the residual's first window only), term
(the term -2 Z Psi of N_W scaled by 1 + 1e-15), time (T longer by 1e-15, the windows not recomputed), cone (the candidate of
c_hat moved by 1e-15 after its defect was taken).
"""
import argparse
import csv
import json
import os
import sys
import time
from fractions import Fraction

import numpy as np
from flint import arb, arb_mat, arb_poly, ctx, fmpz, fmpz_mat

ETA = Fraction(22, 100)
SA, SB = Fraction(-1, 4), Fraction(21, 20)
SC, H = (SA + SB) / 2, (SB - SA) / 2                     # 2/5 and 13/20
MUT = None


# ------------------------------------------------------------------------------------- integers scaled by 2^P
class Fix:
    """Operators on polynomials in s given by Chebyshev coefficients (ints scaled by 2^P), degree <= N."""

    def __init__(self, N, P):
        self.N, self.P, self.one = N, P, 1 << P
        q = lambda f: int(f.numerator * self.one // f.denominator)
        self.al, self.h, self.sc, self.hi = q(SC / H), q(H), q(SC), q(1 / H)

    def A(self, k, f):
        """A_k f = s^-(k+1) int_0^s t^k f dt: (s d/ds + k + 1) y = f, solved from the top degree down."""
        N, P, al = self.N, self.P, self.al
        y = [0] * (N + 1)
        d1 = d2 = 0                                       # d_n and d_(n+1) of dy/dt
        for n in range(N, 0, -1):
            y[n] = (f[n] - d2 - ((al * d1) >> P)) // (n + k + 1)
            d1, d2 = d2 + 2 * n * y[n], d1
        # now d1 = 2 d_0, d2 = d_1
        y[0] = (f[0] - d2 // 2 - ((al * d1) >> (P + 1))) // (k + 1)
        return y

    def transport(self, f):
        """d/ds((1 - s) f) = f' (1 - s) - f."""
        N, P = self.N, self.P
        d = [0] * (N + 3)
        for n in range(N, 0, -1):
            d[n - 1] = d[n + 1] + 2 * n * f[n]
        d[0] //= 2
        u = self.one - self.al                            # (1 - s) / h = 1/h - al - t
        v = self.hi - self.al
        del u
        out = [((v * d[0]) >> P) - d[1] // 2 - f[0]]
        out.append(((v * d[1]) >> P) - d[0] - d[2] // 2 - f[1])
        out += [((v * d[n]) >> P) - (d[n - 1] + d[n + 1]) // 2 - f[n] for n in range(2, N + 1)]
        return out


def float_start(fx, q, W, n=72):
    """The cone functions at the data (q, W) in double precision, as a start of the iteration."""
    from cone_closing import cheb_coef_matrix
    from cone_core import Cone
    n = min(n, fx.N)
    C = Cone(4.0, n, float(SA), float(SB))
    V = np.polynomial.chebyshev.chebvander((C.s - float(SC)) / float(H), n)
    f = C.cone_funcs(*(V @ np.array([v / fx.one for v in p[:n + 1]]) for p in (q, W)))
    Cm = cheb_coef_matrix(n)
    return [[int(Fraction(float(c)) * fx.one) for c in Cm @ v] + [0] * (fx.N - n)
            for v in (f["chat"].v, f["chi"].v, 1 / f["chi"].v, f["a"].v, 1 / f["a"].v)]


class Nodal:
    """The same functions as values at the Chebyshev points t_j = cos(pi j / N) (integers scaled by 2^P), products point by point.
    What a product has above degree N folds back, which is as small as the last coefficients."""

    def __init__(self, N, P):
        self.N, self.P, self.one = N, P, 1 << P
        fx = self.fx = Fix(N, P)
        pr = ctx.prec
        ctx.prec = P + 40
        sc = arb(fmpz(self.one))
        cs = [int(((arb(fmpz(k)) / N).cos_pi() * sc + arb(0.5)).floor().mid().unique_fmpz()) for k in range(2 * N + 1)]
        ctx.prec = pr
        n = self.n = N + 1
        V = [[cs[(j * m) % (2 * N)] for m in range(n)] for j in range(n)]
        half = lambda k: 2 if k in (0, N) else 1
        VI = [[2 * cs[(j * m) % (2 * N)] // (N * half(j) * half(m)) for j in range(n)] for m in range(n)]
        self.V, self.VI = fmpz_mat(V), fmpz_mat(VI)

        def nodal(op):
            cols = [op([self.one if i == m else 0 for i in range(n)]) for m in range(n)]
            return self.shift(self.shift(self.V * fmpz_mat([[c[i] for c in cols] for i in range(n)])) * self.VI)
        self.Am = [nodal(lambda f, k=k: fx.A(k, f)) for k in (0, 1, 2)]
        self.TR = nodal(fx.transport)
        self.s = np.array([(fx.sc * self.one + fx.h * cs[j]) >> P for j in range(n)], dtype=object)

    def shift(self, M):
        r, c, P = M.nrows(), M.ncols(), self.P
        return fmpz_mat(r, c, [v >> P for v in M.entries()])

    def mv(self, M, v):
        return np.array([int(x) >> self.P for x in (M * fmpz_mat(len(v), 1, list(v))).entries()], dtype=object)

    def A(self, k, v):
        return self.mv(self.Am[k], v)

    def to(self, c):
        return self.mv(self.V, c)

    def back(self, rows):
        """Chebyshev coefficients of a list of nodal arrays."""
        M = self.VI * fmpz_mat([[r[j] for r in rows] for j in range(self.n)])
        t = M.transpose().tolist() if hasattr(M, "tolist") else [[M[i, j] for i in range(self.n)] for j in range(len(rows))]
        return [[int(v) >> self.P for v in r] for r in t]


class Window:
    """Taylor coefficients in the time u of a window (length w) of x and of its cone functions, as nodal values."""
    NAMES = ("q", "W", "Psi", "ch", "Wmch", "kap", "chih", "chi", "ichi", "beta", "bh", "bch", "bPsi", "Z", "M", "P2", "P2i", "a", "ia", "bp",
             "cp", "br", "q2P")

    def __init__(self, nd, q0, W0, w, K, guess=None):
        self.nd, self.K, self.P, self.s = nd, K, nd.P, nd.s
        self.F = F = {k: [] for k in self.NAMES}
        F["q"].append(q0), F["W"].append(W0)
        self.start(guess)
        for m in range(K):
            if m:
                self.cone(m)
            nq, nw = self.N(m)
            F["q"].append((w * (nd.mv(nd.TR, F["q"][m]) + nq) // (m + 1)) >> nd.P)
            F["W"].append((w * (nd.mv(nd.TR, F["W"][m]) + nw) // (m + 1)) >> nd.P)

    @classmethod
    def of(cls, nd, q, W, K):
        """The cone functions to order K of a given polynomial x (lists of nodal arrays, one per power of the time)."""
        self = cls.__new__(cls)
        self.nd, self.K, self.P, self.s = nd, K, nd.P, nd.s
        self.F = {k: [] for k in cls.NAMES}
        zero = np.array([0] * nd.n, dtype=object)
        self.F["q"], self.F["W"] = (list(f) + [zero] * (K + 1 - len(f)) for f in (q, W))
        self.start(None)
        for m in range(1, K + 1):
            self.cone(m)
        return self

    def conv(self, a, b, i0, i1, m):
        """sum over i0 <= i <= i1 of a_i b_(m-i), before the shift."""
        A, B = self.F[a], self.F[b]
        t = A[i0] * B[m - i0]
        for i in range(i0 + 1, i1 + 1):
            t = t + A[i] * B[m - i]
        return t

    def full(self, a, b, m):
        return self.conv(a, b, 0, m, m) >> self.P

    def tail(self, a, b, m, x, y):
        """(sum over i, j >= 1, i + j = m, of a_i b_j, and x y)."""
        t = x * y
        return (t + self.conv(a, b, 1, m - 1, m) if m > 1 else t) >> self.P

    def mul(self, a, b):
        return (a * b) >> self.P

    def start(self, guess):
        nd, F, mul, A = self.nd, self.F, self.mul, self.nd.A
        one, s = nd.one, self.s
        q, W = F["q"][0], F["W"][0]
        Psi = A(1, q)
        P2 = mul(Psi, Psi)
        ch, chi, ichi, a, ia = guess or [nd.to(f) for f in float_start(nd.fx, *nd.back([q, W]))]
        size = lambda f: max(map(abs, f))
        last = None
        for it in range(60):
            kap = W - 2 * ch
            d = A(1, W + mul(s, mul(W - ch, ch) - P2)) - ch
            ch = ch + d + mul(chi, A(1, mul(ichi, mul(s, mul(kap, d)))))
            kap = W - 2 * ch
            d1 = one + mul(s, A(0, mul(kap, chi))) - chi
            chi = chi + d1 + mul(chi, mul(s, A(0, mul(ichi, mul(kap, d1)))))
            d2 = one - mul(s, A(0, mul(kap, ichi))) - ichi
            ichi = ichi + d2 - mul(ichi, mul(s, A(0, mul(chi, mul(kap, d2)))))
            d3 = one + mul(s, A(0, mul(ch, a))) - a
            a = a + d3 + mul(a, mul(s, A(0, mul(ia, mul(ch, d3)))))
            d4 = one - mul(s, A(0, mul(ch, ia))) - ia
            ia = ia + d4 - mul(ia, mul(s, A(0, mul(a, mul(ch, d4)))))
            big = max(map(size, (d, d1, d2, d3, d4)))
            if big < 1 << 24 or (last and big < 1 << 40 and big > last // 4):
                break
            last = big
        else:
            raise RuntimeError("the cone functions at the start of a window did not converge")
        kap = W - 2 * ch
        self.a2, self.ia2 = mul(a, a), mul(ia, ia)
        chih = A(0, mul(kap, chi))
        b = mul(self.ia2, A(0, mul(self.a2, chi)))
        bch, bPsi = mul(b, ch), mul(b, Psi)
        P2i = mul(P2, ichi)
        for n, f in (("Psi", Psi), ("P2", P2), ("ch", ch), ("Wmch", W - ch), ("kap", kap), ("chi", chi), ("ichi", ichi), ("chih", chih),
                     ("beta", b), ("bch", bch), ("bPsi", bPsi), ("bh", A(1, chih - 2 * bch)), ("Z", mul(ia, A(0, mul(a, bPsi)))), ("P2i", P2i),
                     ("M", mul(ia, A(2, mul(a, mul(P2i, b))))), ("a", a), ("ia", ia)):
            F[n].append(f)

    def cone(self, m):
        F, mul, A, s, tail, full = self.F, self.mul, self.nd.A, self.s, self.tail, self.full
        q, W = F["q"][m], F["W"][m]
        ch0, chi0, ic0, b0, Z0, M0, a0, ia0 = (F[k][0] for k in ("ch", "chi", "ichi", "beta", "Z", "M", "a", "ia"))
        F["Psi"].append(A(1, q))
        F["P2"].append(full("Psi", "Psi", m))
        # c_hat = A_1[g + s kap_0 c_hat]; the other cone functions solve equations of the same kind
        ch = mul(chi0, A(1, mul(ic0, W + mul(s, tail("Wmch", "ch", m, W, ch0) - F["P2"][m]))))
        F["ch"].append(ch)
        F["Wmch"].append(W - ch)
        kap = W - 2 * ch
        F["kap"].append(kap)
        F["chih"].append(mul(chi0, A(0, mul(ic0, tail("kap", "chi", m, kap, chi0)))))
        F["chi"].append(mul(s, F["chih"][m]))
        F["ichi"].append(-mul(ic0, mul(s, A(0, mul(chi0, tail("kap", "ichi", m, kap, ic0))))))
        F["a"].append(mul(a0, mul(s, A(0, mul(ia0, tail("ch", "a", m, ch, a0))))))
        F["ia"].append(-mul(ia0, mul(s, A(0, mul(a0, tail("ch", "ia", m, ch, ia0))))))
        F["beta"].append(mul(self.ia2, A(0, mul(self.a2, F["chi"][m] - 2 * mul(s, tail("ch", "beta", m, ch, b0))))))
        F["bch"].append(full("beta", "ch", m))
        F["bPsi"].append(full("beta", "Psi", m))
        F["bh"].append(A(1, F["chih"][m] - 2 * F["bch"][m]))
        F["Z"].append(mul(ia0, A(0, mul(a0, F["bPsi"][m] - mul(s, tail("ch", "Z", m, ch, Z0))))))
        F["P2i"].append(full("P2", "ichi", m))
        F["M"].append(mul(ia0, A(2, mul(a0, full("P2i", "beta", m) - mul(s, tail("ch", "M", m, ch, M0))))))

    def N(self, m):
        F, s, mul, full = self.F, self.s, self.mul, self.full
        F["bp"].append(F["chih"][m] - F["bh"][m] - 2 * F["bch"][m])
        F["cp"].append(F["Wmch"][m] + mul(s, full("Wmch", "ch", m) - F["P2"][m]))
        F["br"].append(F["bPsi"][m] - F["Z"][m] - mul(s, full("ch", "Z", m)))
        F["q2P"].append(F["q"][m] - 2 * F["Psi"][m])
        nq = self.conv("bp", "Psi", 0, m, m) + self.conv("bh", "q2P", 0, m, m) - self.conv("cp", "Z", 0, m, m) - self.conv("ch", "br", 0, m, m)
        nw = 2 * (self.conv("chi", "M", 0, m, m) - self.conv("Z", "Psi", 0, m, m))
        return nq >> self.P, nw >> self.P

    def end(self):
        """Values at u = 1: x, and the start of the next window's cone functions."""
        s = lambda k: sum(self.F[k][1:], self.F[k][0])
        return s("q"), s("W"), [s(k) for k in ("ch", "chi", "ichi", "a", "ia")]


def to_float(f, P):
    return np.array([int(v) / (1 << P) for v in f])


def rescale(f, P, P2, N2):
    f = [v << (P2 - P) if P2 >= P else v >> (P - P2) for v in f]
    return (f + [0] * (N2 + 1 - len(f)))[:N2 + 1]


def orbit(q, W, T, N, K, P, Nw, log=None):
    nd, t0 = Nodal(N, P), time.time()
    g, w = None, T // Nw
    q, W = nd.to(q), nd.to(W)
    for j in range(Nw):
        win = Window(nd, q, W, w, K, g)
        q, W, g = win.end()
        if log and j in (0, Nw // 2):
            log(f"    window {j + 1} of {Nw}: {time.time() - t0:.0f} s, last time coefficient {max(map(abs, win.F['q'][K])) / 2.0 ** P:.1e}, "
                f"last degree {max(abs(v) for v in nd.back([win.F['q'][0]])[0][-4:]) / 2.0 ** P:.1e}")
    return nd.back([q, W])


def walk(st, last):
    """The windows of a stored orbit: (index, Nodal, order K, Window, rows of q, rows of W), the rows as integer coefficients, each
    window's first row the exact value of the one before at its end. `plan` changes the degree and the order on the way."""
    N, K, P, w = st["N"], st["K"], st["P"], int(st["T"], 16) // st["Nw"]
    plan = {j: (n, k) for j, n, k in st.get("plan", [])}
    q, W = ([int(v, 16) for v in st[k]] for k in ("q", "W"))
    nd, g = Nodal(N, P), None
    vq, vW = nd.to(q), nd.to(W)
    for j in range(last):
        if j in plan:
            old, (N, K) = nd, plan[j]
            nd, pad = Nodal(N, P), lambda f: f + [0] * (N + 1 - len(f))
            q, W = pad(q), pad(W)
            vq, vW, g = nd.to(q), nd.to(W), [nd.to(pad(f)) for f in old.back(g)]
        win = Window(nd, vq, vW, w, K, g)
        rows = nd.back(win.F["q"] + win.F["W"])
        Fq, FW = rows[:K + 1], rows[K + 1:]
        Fq[0], FW[0] = q, W
        yield j, nd, K, win, Fq, FW
        vq, vW, g = win.end()
        q, W = ([sum(c) for c in zip(*F)] for F in (Fq, FW))


def polish(a):
    m = np.load(a.map)
    M, vc, psi = m["M"], m["vc"], m["psi"]
    n_c = M.shape[0] // 2 - 1
    eta_s = 0.215
    k1 = min(a.k1, n_c)
    idx = np.r_[np.arange(k1 + 1), n_c + 1 + np.arange(k1 + 1)]
    Mf = np.zeros((2 * k1 + 3, 2 * k1 + 3))
    Mf[:-1, :-1] = M[np.ix_(idx, idx)] - np.eye(2 * k1 + 2)
    Mf[:-1, -1], Mf[-1, :-1] = vc[idx], psi[idx]
    A = np.linalg.inv(Mf)
    ws = np.cosh(eta_s * np.arange(k1 + 1))
    st = [tuple(int(v) for v in s.split(":")) for s in a.stages.split(",")]
    N, K, passes, P = st[0]
    if a.orbit.endswith(".json"):
        with open(a.orbit) as f:
            d = json.load(f)
        N, P, T = d["N"], d["P"], int(d["T"], 16)
        q, W = ([int(v, 16) for v in d[k]] for k in ("q", "W"))
    else:
        from cone_closing import cheb_coef_matrix
        d = np.load(a.orbit)
        n = int(d["n"])
        Cm = cheb_coef_matrix(n)
        x0 = d["X"][0]
        cut = lambda c: [int(Fraction(float(v)) * (1 << P)) if i <= 60 else 0 for i, v in enumerate(c)]
        q, W = (rescale(cut(Cm @ x0[i * (n + 1):(i + 1) * (n + 1)]), P, P, N) for i in (0, 1))
        T = int(Fraction(a.T) * (1 << P))
    for N2, K, passes, P2 in st:
        q, W, T = rescale(q, P, P2, N2), rescale(W, P, P2, N2), (T << (P2 - P) if P2 >= P else T >> (P - P2))
        N, P = N2, P2
        for it in range(passes):
            t0 = time.time()
            eq, eW = orbit(q, W, T, N, K, P, a.Nw, log=print if it == 0 else None)
            dq, dW = [-u - v for u, v in zip(eq, q)], [u - v for u, v in zip(eW, W)]
            top = max(max(map(abs, dq)), max(map(abs, dW)))
            sh = max(top.bit_length() - 900, 0)                             # exact scaling before the conversion to doubles
            scale = 2.0 ** (top.bit_length() - sh) if top else 1.0
            r = np.zeros(2 * k1 + 3)
            for i, f in enumerate((dq, dW)):
                c = np.array([(v >> sh) / scale for v in f[:k1 + 1]])
                r[i * (k1 + 1):i * (k1 + 1) + len(c)] = c * ws[:len(c)]
            y = -A @ r
            e = top.bit_length() - sh
            conv = lambda v: int(Fraction(float(v)) * (Fraction(2) ** (e + sh)))
            nq = [u + (conv(y[i] / ws[i]) if i <= k1 else dq[i]) for i, u in enumerate(q)]
            nW = [u + (conv(y[k1 + 1 + i] / ws[i]) if i <= k1 else dW[i]) for i, u in enumerate(W)]
            dT = conv(y[-1])
            print(f"  N {N} K {K} P {P} pass {it + 1}: closing error {top / 2.0 ** P:.2e}  dT {dT / 2.0 ** P:+.2e}  T {arb_str(T, P)}  "
                  f"{time.time() - t0:.0f} s", flush=True)
            if it < passes - 1 or (N2, K, passes, P2) != st[-1]:
                q, W, T = nq, nW, T + dT
        with open(a.out, "w") as f:
            json.dump(dict(what="x_0 and T of an echoing solution of the light-ray flow, integers scaled by 2^P", D=4, N=N, K=K,
                           P=P, Nw=a.Nw, T=hex(T), q=[hex(v) for v in q], W=[hex(v) for v in W]), f)


def arb_str(T, P, n=32):
    p = ctx.prec
    ctx.prec = P + 64
    s = (arb(fmpz(T)) / arb(fmpz(1 << P))).str(n, radius=False)
    ctx.prec = p
    return s


# --------------------------------------------------------------------------------------------- ball arithmetic
def up(x):
    """An upper bound of |x| as an exact ball."""
    return arb(abs(x).upper())


class Space:
    """Functions of (u, s), u in [0, 1], s in E: a polynomial of degree (K, N) with ball coefficients, and a bound of the rest."""

    def __init__(self, N, K):
        self.N, self.K = N, K
        eta = arb(ETA.numerator) / arb(ETA.denominator)
        self.w = [up((eta * n).cosh()) for n in range(2 * N + 3)]
        self.h, self.sc = arb(H.numerator) / H.denominator, arb(SC.numerator) / SC.denominator
        self.al = self.sc / self.h
        self.sbar = up(self.sc + self.h * eta.cosh())                       # the largest |s| on E
        self.L = 2 * N + 1
        self.At = [self.average(k) for k in (0, 1, 2)]

    def average(self, k):
        """The matrix of A_k, transposed: (s d/ds + k + 1) y = f solved from the top degree down for each f = T_m. Balls grow by
        1.8 per degree in this recurrence, so it runs with 1.2 N more bits."""
        N, p = self.N, ctx.prec
        ctx.prec = p + 64 + 6 * N // 5
        al = arb(SC.numerator * H.denominator) / (SC.denominator * H.numerator)
        rows = []
        for m in range(N + 1):
            y = [arb(0)] * (N + 1)
            d1 = d2 = arb(0)
            for n in range(m, 0, -1):
                y[n] = (arb(1 if n == m else 0) - d2 - al * d1) / (n + k + 1)
                d1, d2 = d2 + 2 * n * y[n], d1
            y[0] = (arb(1 if m == 0 else 0) - d2 / 2 - al * d1 / 2) / (k + 1)
            rows.append(y)
        ctx.prec = p
        return arb_mat([[+v for v in y] for y in rows])

    def const(self, c):
        return Enc(self, [[arb(c)] + [arb(0)] * self.N] + [[arb(0)] * (self.N + 1) for _ in range(self.K)], arb(0))


class Enc:
    __slots__ = ("S", "c", "r", "_n")

    def __init__(self, S, c, r):
        self.S, self.c, self.r, self._n = S, c, r, None

    def norm(self):
        """Upper bound of the sup over u in [0, 1] and s in E."""
        if self._n is None:
            t = arb(0)
            for n in range(self.S.N + 1):
                col = arb(0)
                for row in self.c:
                    col += abs(row[n])
                t += col * self.S.w[n]
            self._n = up(t + self.r)
        return self._n

    def __add__(self, o):
        return Enc(self.S, [[a + b for a, b in zip(x, y)] for x, y in zip(self.c, o.c)], up(self.r + o.r))

    def __sub__(self, o):
        return Enc(self.S, [[a - b for a, b in zip(x, y)] for x, y in zip(self.c, o.c)], up(self.r + o.r))

    def scale(self, k):
        k = arb(k)
        return Enc(self.S, [[k * a for a in x] for x in self.c], up(abs(k) * self.r))

    def __mul__(self, o):
        """Exact product in balls; what lies above degree (K, N) goes into the rest with |T_n| <= cosh(n eta) on E, |u| <= 1."""
        S = self.S
        N, K, L = S.N, S.K, S.L
        pad = [arb(0)] * (L - N - 1)
        f, g, gr = [], [], []
        for x, y in zip(self.c, o.c):
            f += x + pad
            g += y + pad
            gr += y[::-1] + pad
        F = arb_poly(f)
        a = (F * arb_poly(g)).coeffs()
        b = (F * arb_poly(gr)).coeffs()
        need = (2 * K + 1) * L
        a += [arb(0)] * (need - len(a))
        b += [arb(0)] * (need - len(b))
        rows, tail = [], arb(0)
        half = arb(0.5)
        for k in range(2 * K + 1):
            A, B = a[k * L:(k + 1) * L], b[k * L:(k + 1) * L]
            row = [(A[0] + B[N]) * half] + [(A[n] + B[N + n] + B[N - n]) * half for n in range(1, N + 1)]
            if k <= K:
                rows.append(row)
            else:
                for n, v in enumerate(row):
                    tail += abs(v) * S.w[n]
            for n in range(N + 1, 2 * N + 1):
                tail += abs(A[n]) * half * S.w[n]
        r = up(tail + self.norm() * o.r + self.r * o.norm())
        return Enc(S, rows, r)

    def s(self):
        S, N = self.S, self.S.N
        half = S.h / 2
        rows, tail = [], arb(0)
        for x in self.c:
            row = [S.sc * x[0] + half * x[1], S.sc * x[1] + S.h * x[0] + half * x[2]]
            row += [S.sc * x[n] + half * (x[n - 1] + x[n + 1]) for n in range(2, N)]
            row.append(S.sc * x[N] + half * x[N - 1])
            tail += abs(half * x[N]) * S.w[N + 1]
            rows.append(row)
        return Enc(S, rows, up(tail + S.sbar * self.r))

    def A(self, k):
        """A_k keeps the degree; on the rest its norm is 1 / (k + 1)."""
        n = self.S.N + 1
        v = (arb_mat(self.c) * self.S.At[k]).entries()
        return Enc(self.S, [v[i:i + n] for i in range(0, len(v), n)], up(self.r / (k + 1)))

    def transport(self):
        """d/ds((1 - s) f) of the polynomial part (the rest must be 0)."""
        S, N = self.S, self.S.N
        assert self.r == 0
        v = 1 / S.h - S.al
        rows = []
        for x in self.c:
            d = [arb(0)] * (N + 3)
            for n in range(N, 0, -1):
                d[n - 1] = d[n + 1] + 2 * n * x[n]
            d[0] = d[0] / 2
            row = [v * d[0] - d[1] / 2 - x[0], v * d[1] - d[0] - d[2] / 2 - x[1]]
            row += [v * d[n] - (d[n - 1] + d[n + 1]) / 2 - x[n] for n in range(2, N + 1)]
            rows.append(row)
        return Enc(S, rows, arb(0))

    def widen(self, e):
        return Enc(self.S, self.c, up(self.r + e))


class Shells:
    """Upper bounds of |f| on the closed sets xi E, xi in `xi`, for the functions Enc, on each of `parts` parts of 0 <= u <= 1.

    By the maximum principle the boundary of xi E is enough. At `angles` points b of its upper half f is summed in double
    precision with the bound gamma sum |c_n| |T_n|. Between them |f(s) - f(b)| <= rho sup |f'|, rho the half length of an arc,
    with |f'| <= sum |c'_n| cosh(n eta_xi) on xi E, eta_xi the largest elliptic coordinate there. The time enters through
    the middle of each part and half its length times sup |df/du|. Every sum of nonnegative doubles is raised by 1e-9."""

    def __init__(self, S, xi, angles=1200, parts=4):
        from flint import acb
        self.S, self.xi, self.parts = S, xi, parts
        N = S.N
        p = ctx.prec
        ctx.prec = 200
        eta = arb(ETA.numerator) / ETA.denominator
        pts, re, im = [], [], []
        ch, sh = eta.cosh(), eta.sinh()
        self.hull = np.zeros((len(xi), N + 2))
        for a_, x in enumerate(xi):
            x = arb(fmpz(round(x * 1000))) / 1000
            big = arb(0)
            for j in range(angles):
                th = arb.pi() * (2 * j + 1) / (2 * angles)
                s = acb((S.sc + S.h * ch * th.cos()) * x, S.h * sh * th.sin() * x)
                t = (s - S.sc) / S.h
                big = up(max((abs(t - 1) + abs(t + 1)).upper(), big.upper()))
                T0, T1 = acb(1), t
                r_, i_ = [1.0, float(t.real)], [0.0, float(t.imag)]
                for n in range(2, N + 1):
                    T0, T1 = T1, 2 * t * T1 - T0
                    r_.append(float(T1.real))
                    i_.append(float(T1.imag))
                re.append(np.array(r_))
                im.append(np.array(i_))
            rho = x * S.h * ch * arb.pi() / (2 * angles)                     # |ds/dtheta| <= x h cosh(eta)
            c = up((big + 2 * rho / S.h) / 2)                                 # cosh of the largest elliptic coordinate on xi E
            e = up((c + (c * c - 1).sqrt()).log())
            self.hull[a_] = [float(up((e * n).cosh())) * (1 + 1e-12) for n in range(N + 2)]
            pts.append(float(up(rho)) * (1 + 1e-12))
        ctx.prec = p
        self.rho = np.array(pts)
        self.re, self.im, self.angles = np.array(re), np.array(im), angles
        self.ab = np.hypot(self.re, self.im)

    def bound(self, fs):
        """(part, function, shell)."""
        N, K = self.S.N, self.S.K
        sl, X = 1 + 1e-9, len(self.xi)
        C = np.array([[[float(v.mid()) for v in row] for row in f.c] for f in fs])           # (function, time power, degree)
        R = np.array([[[float(v.rad()) for v in row] for row in f.c] for f in fs]).sum(axis=1) * sl
        r = np.array([float(up(f.r)) for f in fs]) * sl
        A = np.abs(C)
        out = np.zeros((self.parts, len(fs), X))
        du = (np.arange(K + 1)[None, :, None] * A).sum(axis=1) * sl
        sumA = A.sum(axis=1) * sl
        D = np.zeros((N + 3, N + 1))                                         # |d/dt| of sum c_n T_n by degree: 2 n at n - 1, n - 3, ...
        for n in range(1, N + 1):
            D[np.arange(n - 1, -1, -2), n] = 2 * n
        D = D[:N + 1]
        dabs = (sumA @ D.T) / float(H) * sl                                  # coefficients of df/ds, all signs +
        g = 4.0 * (N + K + 8) * 2.0 ** -53
        for i in range(self.parts):
            u = (i + 0.5) / self.parts
            c = np.tensordot(C, u ** np.arange(K + 1), axes=(1, 0))
            V = np.hypot(c @ self.re.T, c @ self.im.T)
            err = (g * sumA + R) @ self.ab.T
            V = ((V + err) * sl).reshape(len(fs), X, self.angles).max(axis=2)
            V += (dabs @ self.hull[:, :N + 1].T) * self.rho[None, :] + (du @ self.hull[:, :N + 1].T) * (0.5 / self.parts)
            out[i] = np.maximum.accumulate((V + r[:, None]) * sl, axis=1)
        return out


PROFILE = ("Psi", "sPsi", "ch", "c", "c1", "skap", "kap", "chi", "beta", "sbeta", "Z", "sZ", "M", "sM", "bh", "bp", "cp", "q2P", "sWc",
           "bPcZ", "PboX", "P2oX", "P2boX2")


class Failure(Exception):
    pass


def below(a, b, what):
    if not a < b:
        raise Failure(f"{what}: {a.str(5)} is not below {b.str(5)}")


def growth(S, y, yi, d, di, k, what):
    """Lemma 1 (a): G >= |exp int k| |exp(-int k)| on E from the defects d, di of the candidates y, yi."""
    sk = S.sbar * k
    f = lambda G: up((y + d * (1 + sk * G)) * (yi + di * (1 + sk * G)))
    hi = up((2 * sk).exp())
    G = up(2 * y * yi + 1)
    below(f(hi), hi, what + ", the crude bound")
    below(f(G), G, what)
    return G


def check_window(S, cand, w, shells=False, mut=None):
    """Upper bounds of the residual of (q, W) on a window of length w."""
    e = {k: Enc(S, [[arb(v) for v in row] for row in cand[k]], arb(0)) for k in cand}
    q, W, one = e["q"], e["W"], S.const(1)
    Psi = q.A(1)
    P2 = Psi * Psi
    # c_hat, Lemma 1 (b): Gamma = exp int (W - 2 y) against the candidates chi, ichi
    y = e["ch"]
    Wch = W * y
    d = (W + (Wch - P2 - y * y).s()).A(1) - y
    if mut == "cone":
        y = y + S.const(arb(10) ** -15)
    kap = W - y.scale(2)
    X, Xi = e["chi"], e["ichi"]
    kX = kap * X
    dX = one + kX.A(0).s() - X
    dXi = one - (kap * Xi).A(0).s() - Xi
    k = kap.norm()
    nX, nXi = dX.norm(), dXi.norm()
    G = growth(S, X.norm(), Xi.norm(), nX, nXi, k, "exp int kappa")
    a_ = up(d.norm() * (1 + S.sbar * k * G / 3))
    b_ = up(S.sbar * G / 3)
    below(4 * a_ * b_, arb(1), "the Riccati equation")
    ch = y.widen(2 * a_)
    # chi = exp int (W - 2 c_hat): the candidate's defect with the enclosure of c_hat
    kap = W - ch.scale(2)
    dX = (one + (kap * X).A(0).s() - X).norm()
    dXi = (one - (kap * Xi).A(0).s() - Xi).norm()
    k = kap.norm()
    G = growth(S, X.norm(), Xi.norm(), dX, dXi, k, "chi")
    chi, ichi = X.widen(dX * (1 + S.sbar * k * G)), Xi.widen(dXi * (1 + S.sbar * k * G))
    # a = exp int c_hat
    a, ia = e["a"], e["ia"]
    da = (one + (ch * a).A(0).s() - a).norm()
    dai = (one - (ch * ia).A(0).s() - ia).norm()
    nc = ch.norm()
    Ga = growth(S, a.norm(), ia.norm(), da, dai, nc, "a")
    c = ch.s()
    nc = c.norm()

    def volterra(y, g, j, l):
        """Lemma 1 (c): y = A_j[g - l c y]."""
        dd = (g - (c * y).scale(l)).A(j) - y
        return y.widen(dd.norm() * (1 + l * nc * Ga ** l / (j + 1)))
    beta = volterra(e["beta"], chi, 0, 2)
    bP = beta * Psi
    Z = volterra(e["Z"], bP, 0, 1)
    P2i = P2 * ichi
    M = volterra(e["M"], P2i * beta, 2, 1)
    chih = (kap * chi).A(0)
    bch = beta * ch
    bh = (chih - bch.scale(2)).A(1)
    bp = chih - bh - bch.scale(2)
    cp = W - ch + (W * ch - ch * ch - P2).s()
    br = bP - Z - (c * Z)
    NW = (chi * M).scale(2) - (Z * Psi).scale(2 if mut != "term" else arb(2) * (1 + arb(10) ** -15))
    Nq = bp * Psi + bh * (q - Psi.scale(2)) - cp * Z - ch * br
    out = []
    for f, Nf in ((q, Nq), (W, NW)):
        rows = [[(m + 1) * v / w for v in f.c[m + 1]] for m in range(S.K)] + [[arb(0)] * (S.N + 1)]
        out.append((Enc(S, rows, arb(0)) - f.transport() - Nf).norm())
    coef = None
    if shells:
        sP = Psi.s()
        coef = [Psi, sP, ch, c, one + c, kap.s(), kap, chi, beta, beta.s(), Z, Z.s(), M, M.s(), bh, bp, cp, q - Psi.scale(2),
                (W - ch).s(), bP - Z - c * Z, bP * ichi, P2i, P2i * beta * ichi]
    return out, dict(coef=coef, ichi=ichi, c_hat=2 * a_, chi=chi.r, beta=beta.r, Z=Z.r, M=M.r, G=G, Ga=Ga, a_inv=up(ia.norm() + dai * (1 + S.sbar * ch.norm() * Ga)))


def verify(a):
    with open(a.out) as f:
        st = json.load(f)
    P, Nw, T = st["P"], st["Nw"], int(st["T"], 16)
    dN, dK, dP = (int(v) for v in a.extra.split(":"))                          # the cone functions of x_bar need more degrees than x_bar
    parts = [(0, st["N"], st["K"])] + [tuple(v) for v in st.get("plan", [])]
    N, K = [(n, k) for j, n, k in parts if j <= a.first][-1]
    if any(a.first < j < a.last for j, _, _ in parts):
        sys.exit("the degree changes between --first and --last: one run for each part")
    ctx.prec = P + dP + 32
    sc, sc2 = arb(fmpz(1)) / arb(fmpz(1 << P)), arb(fmpz(1)) / arb(fmpz(1 << (P + dP)))
    bar = arb(a.bar)
    S = Space(N + dN, K + dK)
    w_ball = (arb(fmpz(T)) / Nw) * sc                                        # the window's true length, T / Nw
    if MUT == "time":
        w_ball = (arb(fmpz(T)) * sc + arb(10) ** -15) / Nw
    worst, nd2 = [arb(0), arb(0)], Nodal(N + dN, P + dP)
    ser = lambda F: [[arb(fmpz(v)) * sc2 for v in row] for row in F]
    wide = lambda F: [[v << dP for v in row] + [0] * dN for row in F]
    t0 = time.time()
    if a.profiles or a.ichi:
        xi = np.arange(1, 41) * 0.025
        Sh, prof, pich = Shells(S, xi), [], []
        print(f"  tables for the sets xi E: {time.time() - t0:.0f} s", flush=True)
    jn = lambda f, h_: up(sum((abs(arb(fmpz(u - v)) * sc * S.w[n]) for n, (u, v) in enumerate(zip(f, h_))), arb(0)))
    info, table = None, []
    th = (-(arb(SC.numerator) * H.denominator) / (SC.denominator * H.numerator)).acos()
    at0 = [(th * n).cos() for n in range(max(n for _, n, _ in parts) + 1)]                                # T_n at the center s = 0
    area = arb(0)
    for j, _, _, _, Fq, FW in walk(st, a.last):                               # the closing error needs every window, so --last Nw
        if a.first <= j:
            keys = ("ch", "chi", "ichi", "beta", "Z", "M", "a", "ia")
            xq, xW = wide(Fq), wide(FW)
            cf = Window.of(nd2, [nd2.to(r) for r in xq], [nd2.to(r) for r in xW], K + dK)
            rows = nd2.back([r for k in keys for r in cf.F[k]])
            n = K + dK + 1
            cand = {k: ser(rows[i * n:(i + 1) * n]) for i, k in enumerate(keys)}
            zero = [[0] * (N + dN + 1)] * dK
            cand["q"], cand["W"] = ser(xq + zero), ser(xW + zero)
            if MUT == "coef" and j == a.first:
                cand["q"][0][3] += arb(10) ** -15
            try:
                (rq, rW), info = check_window(S, cand, w_ball, bool(a.profiles), MUT)
            except Failure as ex:
                print(f"FAIL: window {j + 1}: {ex}")
                sys.exit(1)
            worst = [max(worst[0], rq), max(worst[1], rW)]
            num = lambda v: f"{float(up(v)) * (1 + 1e-15):.4e}"
            table.append([j + 1, num(rq), num(rW)] + [num(info[k]) for k in ("c_hat", "chi", "beta", "Z", "M", "a_inv")])
            if a.profiles:
                prof.append(Sh.bound(info["coef"]))
            if a.ichi:
                pich.append(Sh.bound([info["ichi"].scale(1 if MUT != "ichiprof" else arb(99) / 100)]))
            if j in (a.first, a.last - 1) or (j + 1) % 10 == 0 or not max(rq, rW) < bar:
                print(f"  window {j + 1}: residual q {rq.str(3, radius=False)}  W {rW.str(3, radius=False)}  errors c_hat {info['c_hat'].str(2, radius=False)}"
                      f"  M {info['M'].str(2, radius=False)}  |1/a| {info['a_inv'].str(3, radius=False)}  {time.time() - t0:.0f} s", flush=True)
            if not max(rq, rW) < bar:
                print(f"FAIL: the residual on window {j + 1} exceeds {a.bar}")
                sys.exit(1)
        for m, row in enumerate(FW):
            area += w_ball * sum((arb(fmpz(v)) * t for v, t in zip(row, at0)), arb(0)) * sc / (m + 1)
    q0, W0 = ([int(v, 16) for v in st[k]] + [0] * (len(Fq[0]) - st["N"] - 1) for k in ("q", "W"))
    q, W = ([sum(c) for c in zip(*F)] for F in (Fq, FW))
    close = max(jn([-v for v in q], q0), jn(W, W0)) if a.last == Nw else arb(0)
    print(f"windows {a.first + 1} to {a.last} of {Nw}: residual on E at most q {worst[0].str(3, radius=False)}, W {worst[1].str(3, radius=False)}")
    print(f"closing error |J x(T) - x(0)| on E at most {close.str(3, radius=False)}" if a.last == Nw else "closing error: not taken (--last)",
          "; jumps between the windows: none (each starts at the end of the last)")
    print(f"T {arb_str(T, P, 36)}")
    if a.last == Nw:
        print(f"Delta of the stored orbit, 2 T - 2 int W(sigma, 0) dsigma: {(2 * arb(fmpz(T)) * sc - 2 * area).str(36, radius=False)}")
    if a.csv:
        with open(a.csv, "w", newline="") as f:
            wr = csv.writer(f, lineterminator="\n")
            wr.writerow("window,residual_q,residual_W,err_c_hat,err_chi,err_beta,err_Z,err_M,sup_1_over_a".split(","))
            wr.writerows(table)
    if a.profiles:
        np.savez(a.profiles, prof=np.concatenate(prof), xi=xi, first=a.first, last=a.last, Nw=Nw, parts=Sh.parts,
                 T=float(arb(fmpz(T)) * sc), names=np.array(PROFILE))
    if a.ichi:
        np.savez(a.ichi, prof=np.concatenate(pich), xi=xi, first=a.first, last=a.last, Nw=Nw, parts=Sh.parts,
                 T=float(arb(fmpz(T)) * sc), names=np.array(["ichi"]))
    if not close < bar:
        print(f"FAIL: the closing error exceeds {a.bar}")
        sys.exit(1)
    print("PASS")


def main():
    global MUT
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("polish")
    p.add_argument("orbit")
    p.add_argument("map")
    p.add_argument("out")
    p.add_argument("--T", default="1.304472371825087")
    p.add_argument("--Nw", type=int, default=140)
    p.add_argument("--k1", type=int, default=100)
    p.add_argument("--stages", default="100:16:3:128")
    v = sp.add_parser("verify")
    v.add_argument("out")
    v.add_argument("--bar", default="1e-20")
    v.add_argument("--first", type=int, default=0)
    v.add_argument("--last", type=int, default=10 ** 6)
    v.add_argument("--extra", default="120:12:60", help="degrees in s, orders in time and bits that the cone functions get beyond x_bar's")
    v.add_argument("--profiles")
    v.add_argument("--ichi")
    v.add_argument("--csv")
    v.add_argument("--mutate")
    a = ap.parse_args()
    if a.cmd == "polish":
        return polish(a)
    MUT = a.mutate
    with open(a.out) as f:
        a.last = min(a.last, json.load(f)["Nw"])
    verify(a)


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    main()
