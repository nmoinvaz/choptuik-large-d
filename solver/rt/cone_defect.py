"""An echoing solution of the light-ray flow at D = 4 as polynomials with many digits, and an enclosure of its defect.

The flow is d_sigma x = d_s((1 - s) x) + N(x), x = (q, W) (cone_core.py; Hernanz's Eqs. (11), (12) and (15)). On each of
Nw windows of length T / Nw the stored function x_bar is a polynomial of degree K in the time u in [0, 1] of the window and of
degree N in s. Everything follows from its value x_0 at sigma = 0 and T by integer arithmetic (numbers scaled by 2^P), so
the file holds only those, and every machine gets the same polynomials.

    python3 cone_defect.py polish ORBIT.npz|OLD.json MAP.npz OUT.json [--stages N:K:passes:P,...] [--Nw 140]
        x_0 and T by Newton steps on J x(T) = x(0): the closing error in integers, the inverse from cone_linear.py's map (--save)
    python3 cone_defect.py verify OUT.json [--bar 1e-20] [--first 0 --last 140] [--mutate=NAME]
        ball arithmetic (python-flint): for every window an upper bound, over the closed ellipse E with the foci -1/4 and 21/20
        and eta = 0.22 and over all times of the window, of |d_sigma x_bar - d_s((1 - s) x_bar) - N(x_bar)|; the jumps
        between windows and the closing error J x_bar(T) - x_bar(0) in the same norm. Exits 1 when a bound exceeds --bar.

        --profiles OUT.npz also writes, for each window and each quarter of it, upper bounds of every coefficient function of the
        linearized flow on 40 sets xi E, xi = 0.025 to 1 (class Shells), which cone_tail.py takes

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
import json
import os
import sys
import time
from fractions import Fraction

import numpy as np
from flint import arb, arb_poly, ctx, fmpz, fmpz_poly

ETA = Fraction(22, 100)
SA, SB = Fraction(-1, 4), Fraction(21, 20)
SC, H = (SA + SB) / 2, (SB - SA) / 2                     # 2/5 and 13/20
MUT = None


# ------------------------------------------------------------------------------------- integers scaled by 2^P
class Fix:
    """Polynomials in s as lists of Chebyshev coefficients (ints scaled by 2^P), degree <= N, cut after every product."""

    def __init__(self, N, P):
        self.N, self.P, self.one = N, P, 1 << P
        q = lambda f: int(f.numerator * self.one // f.denominator)
        self.al, self.h, self.sc, self.hi = q(SC / H), q(H), q(SC), q(1 / H)

    def poly(self, f):
        return fmpz_poly(f), fmpz_poly(f[::-1])

    def unpack(self, conv, corr):
        """Coefficients of a sum of products from the sums of f*g and of f*reversed(g)."""
        N, sh = self.N, self.P + 1
        a = [int(v) for v in conv.coeffs()]
        b = [int(v) for v in corr.coeffs()]
        a += [0] * (N + 1 - len(a))
        b += [0] * (2 * N + 1 - len(b))
        out = [(a[0] + b[N]) >> sh]
        out += [(a[n] + b[N + n] + b[N - n]) >> sh for n in range(1, N + 1)]
        return out

    def mul(self, f, g):
        return self.unpack(fmpz_poly(f) * fmpz_poly(g), fmpz_poly(f) * fmpz_poly(g[::-1]))

    def conv(self, F, G, i0, i1, k):
        """sum over i0 <= i <= i1 of F_i G_(k-i); F, G lists of (poly, reversed poly)."""
        a = b = fmpz_poly([])
        for i in range(i0, i1 + 1):
            a += F[i][0] * G[k - i][0]
            b += F[i][0] * G[k - i][1]
        return self.unpack(a, b)

    def s(self, f):
        """s f, cut at degree N."""
        N, P = self.N, self.P
        g = f + [0, 0]
        out = [(self.sc * f[0] + self.h * g[1] // 2) >> P, (self.sc * f[1] + self.h * (f[0] + g[2] // 2)) >> P]
        out += [(self.sc * f[n] + self.h * ((f[n - 1] + g[n + 1]) // 2)) >> P for n in range(2, N + 1)]
        return out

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


add = lambda *f: [sum(v) for v in zip(*f)]
sub = lambda f, g: [a - b for a, b in zip(f, g)]
sca = lambda c, f: [c * v for v in f]


def float_start(fx, q, W, n=72):
    """The cone functions at the data (q, W) in double precision, as a start of the iteration."""
    from cone_closing import cheb_coef_matrix
    from cone_core import Cone
    n = min(n, fx.N)
    C = Cone(4.0, n, float(SA), float(SB))
    V = np.polynomial.chebyshev.chebvander((C.s - float(SC)) / float(H), n)
    f = C.cone_funcs(*(V @ np.array([v / fx.one for v in p[:n + 1]]) for p in (q, W)))
    Cm = cheb_coef_matrix(n)
    out = {}
    for k, v in (("ch", f["chat"].v), ("chi", f["chi"].v), ("ichi", 1 / f["chi"].v), ("a", f["a"].v), ("ia", 1 / f["a"].v)):
        out[k] = [int(Fraction(float(c)) * fx.one) for c in Cm @ v] + [0] * (fx.N - n)
    return out


class Window:
    """Taylor coefficients in the time u of a window (length w) of x and of its cone functions."""

    def __init__(self, fx, q0, W0, w, K, guess=None):
        self.fx, self.K = fx, K
        self.F = {k: [] for k in ("q", "W", "Psi", "ch", "chi", "ichi", "chih", "beta", "bh", "Z", "M", "P2", "P2i")}
        self.pol = {k: [] for k in ("Psi", "ch", "Wmch", "kap", "chi", "ichi", "beta", "Z", "M", "P2", "P2i", "bp", "bh",
                                    "q2P", "cp", "br")}
        self.w = w
        self.put("q", q0), self.put("W", W0)
        self.start(guess)
        for m in range(K):
            if m:
                self.cone(m)
            nq, nw = self.N(m)
            lq, lw = fx.transport(self.F["q"][m]), fx.transport(self.F["W"][m])
            self.put("q", [(w * (a + b) // (m + 1)) >> fx.P for a, b in zip(lq, nq)])
            self.put("W", [(w * (a + b) // (m + 1)) >> fx.P for a, b in zip(lw, nw)])

    def put(self, name, f):
        self.F[name].append(f)
        if name in self.pol:
            self.pol[name].append(self.fx.poly(f))

    def tail(self, a, b, m):
        """sum over i, j >= 1, i + j = m of a_i b_j."""
        return self.fx.conv(self.pol[a], self.pol[b], 1, m - 1, m) if m > 1 else [0] * (self.fx.N + 1)

    def full(self, a, b, m):
        return self.fx.conv(self.pol[a], self.pol[b], 0, m, m)

    def start(self, guess):
        """The cone functions at the start of the window, by iteration with approximate integrating factors."""
        fx, one = self.fx, [self.fx.one] + [0] * self.fx.N
        q, W = self.F["q"][0], self.F["W"][0]
        Psi = fx.A(1, q)
        P2 = fx.mul(Psi, Psi)
        g = guess or float_start(fx, q, W)
        ch, chi, ichi, a, ia = (g[k] for k in ("ch", "chi", "ichi", "a", "ia"))
        tol = 1 << 24
        size = lambda f: max(map(abs, f))
        for it in range(200):
            kap = sub(W, sca(2, ch))
            d = sub(fx.A(1, add(W, fx.s(sub(fx.mul(sub(W, ch), ch), P2)))), ch)
            e = add(d, fx.mul(chi, fx.A(1, fx.mul(ichi, fx.s(fx.mul(kap, d))))))
            ch = add(ch, e)
            kap = sub(W, sca(2, ch))
            d1 = sub(add(one, fx.s(fx.A(0, fx.mul(kap, chi)))), chi)
            chi = add(chi, d1, fx.mul(chi, fx.s(fx.A(0, fx.mul(ichi, fx.mul(kap, d1))))))
            d2 = sub(sub(one, fx.s(fx.A(0, fx.mul(kap, ichi)))), ichi)
            ichi = add(ichi, sub(d2, fx.mul(ichi, fx.s(fx.A(0, fx.mul(chi, fx.mul(kap, d2)))))))
            d3 = sub(add(one, fx.s(fx.A(0, fx.mul(ch, a)))), a)
            a = add(a, d3, fx.mul(a, fx.s(fx.A(0, fx.mul(ia, fx.mul(ch, d3))))))
            d4 = sub(sub(one, fx.s(fx.A(0, fx.mul(ch, ia)))), ia)
            ia = add(ia, sub(d4, fx.mul(ia, fx.s(fx.A(0, fx.mul(a, fx.mul(ch, d4)))))))
            if max(map(size, (d, d1, d2, d3, d4))) < tol:
                break
        else:
            raise RuntimeError("the cone functions at the start of a window did not converge")
        self.a, self.ia, self.ia2, self.a2 = a, ia, fx.mul(ia, ia), fx.mul(a, a)
        kap = sub(W, sca(2, ch))
        chih = fx.A(0, fx.mul(kap, chi))
        b = fx.mul(self.ia2, fx.A(0, fx.mul(self.a2, chi)))
        bh = fx.A(1, sub(chih, sca(2, fx.mul(b, ch))))
        Z = fx.mul(ia, fx.A(0, fx.mul(a, fx.mul(b, Psi))))
        P2i = fx.mul(P2, ichi)
        M = fx.mul(ia, fx.A(2, fx.mul(a, fx.mul(P2i, b))))
        for n, f in (("Psi", Psi), ("P2", P2), ("ch", ch), ("chi", chi), ("ichi", ichi), ("chih", chih), ("beta", b), ("bh", bh),
                     ("Z", Z), ("P2i", P2i), ("M", M)):
            self.put(n, f)
        self.pol["Wmch"].append(fx.poly(sub(W, ch)))
        self.pol["kap"].append(fx.poly(kap))

    def cone(self, m):
        fx = self.fx
        q, W = self.F["q"][m], self.F["W"][m]
        ch0, chi0, ic0, b0, Z0, M0 = (self.F[k][0] for k in ("ch", "chi", "ichi", "beta", "Z", "M"))
        W0 = self.F["W"][0]
        self.put("Psi", fx.A(1, q))
        self.put("P2", self.full("Psi", "Psi", m))
        # c_hat: y = A_1[g + s kap_0 y]
        t = add(self.tail("Wmch", "ch", m), fx.mul(W, ch0))                # sum (W - ch)_i ch_j without the two terms in ch_m
        g = add(W, fx.s(sub(t, self.F["P2"][m])))
        self.put("ch", fx.mul(chi0, fx.A(1, fx.mul(ic0, g))))
        ch = self.F["ch"][m]
        self.pol["Wmch"].append(fx.poly(sub(W, ch)))
        kap = sub(W, sca(2, ch))
        self.pol["kap"].append(fx.poly(kap))
        # chi_hat = A_0[kap chi], chi = 1 + s chi_hat
        g = add(self.tail("kap", "chi", m), fx.mul(kap, chi0))
        y = fx.mul(chi0, fx.A(0, fx.mul(ic0, g)))
        self.put("chih", y)
        self.put("chi", fx.s(y))
        g = add(self.tail("kap", "ichi", m), fx.mul(kap, ic0))             # 1 / chi = 1 - s A_0[kap / chi]
        self.put("ichi", sca(-1, fx.mul(ic0, fx.s(fx.A(0, fx.mul(chi0, g))))))
        # beta = A_0[chi - 2 s ch beta]
        g = sub(self.F["chi"][m], sca(2, fx.s(add(self.tail("ch", "beta", m), fx.mul(ch, b0)))))
        self.put("beta", fx.mul(self.ia2, fx.A(0, fx.mul(self.a2, g))))
        self.put("bh", fx.A(1, sub(self.F["chih"][m], sca(2, self.full("beta", "ch", m)))))
        g = sub(self.full("beta", "Psi", m), fx.s(add(self.tail("ch", "Z", m), fx.mul(ch, Z0))))
        self.put("Z", fx.mul(self.ia, fx.A(0, fx.mul(self.a, g))))
        self.put("P2i", self.full("P2", "ichi", m))
        g = sub(self.full("P2i", "beta", m), fx.s(add(self.tail("ch", "M", m), fx.mul(ch, M0))))
        self.put("M", fx.mul(self.ia, fx.A(2, fx.mul(self.a, g))))

    def N(self, m):
        fx, F = self.fx, self.F
        bch = self.full("beta", "ch", m)
        bp = sub(sub(F["chih"][m], F["bh"][m]), sca(2, bch))
        t = self.full("Wmch", "ch", m)
        cp = add(sub(F["W"][m], F["ch"][m]), fx.s(sub(t, F["P2"][m])))
        br = sub(sub(self.full("beta", "Psi", m), F["Z"][m]), fx.s(self.full("ch", "Z", m)))
        q2P = sub(F["q"][m], sca(2, F["Psi"][m]))
        for n, f in (("bp", bp), ("cp", cp), ("br", br), ("q2P", q2P)):
            self.pol[n].append(fx.poly(f))
        nq = add(self.full("bp", "Psi", m), self.full("bh", "q2P", m), sca(-1, self.full("cp", "Z", m)), sca(-1, self.full("ch", "br", m)))
        nw = sca(2, sub(self.full("chi", "M", m), self.full("Z", "Psi", m)))
        return nq, nw

    def end(self):
        """Values at u = 1: x, and starts for the next window's cone functions."""
        s = {k: add(*self.F[k]) for k in ("q", "W", "ch", "chi", "ichi")}
        s["a"], s["ia"] = self.a, self.ia
        return s


def to_float(f, P):
    return np.array([int(v) / (1 << P) for v in f])


def rescale(f, P, P2, N2):
    f = [v << (P2 - P) if P2 >= P else v >> (P - P2) for v in f]
    return (f + [0] * (N2 + 1 - len(f)))[:N2 + 1]


def orbit(q, W, T, N, K, P, Nw, keep=None, log=None):
    fx = Fix(N, P)
    g, t0 = None, time.time()
    w = T // Nw
    for j in range(Nw):
        win = Window(fx, q, W, w, K, g)
        if keep:
            keep(j, win)
        g = win.end()
        q, W = g["q"], g["W"]
        if log and j in (0, Nw // 2):
            log(f"    window {j + 1} of {Nw}: {time.time() - t0:.0f} s, last time coefficient {max(map(abs, win.F['q'][K])) / 2.0 ** P:.1e}, "
                f"last degree {max(abs(v) for f in win.F['q'] for v in f[-4:]) / 2.0 ** P:.1e}")
    return q, W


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

    def __init__(self, N, K, mirror=False):
        self.N, self.K = N, K
        eta = arb(ETA.numerator) / arb(ETA.denominator)
        self.w = [up((eta * n).cosh()) for n in range(2 * N + 3)]
        self.h, self.sc = arb(H.numerator) / H.denominator, arb(SC.numerator) / SC.denominator
        self.al = self.sc / self.h
        self.sbar = up(self.sc + self.h * eta.cosh())                       # the largest |s| on E
        self.L = 2 * N + 1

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
        S, N = self.S, self.S.N
        rows = []
        for x in self.c:
            y = [None] * (N + 1)
            d1 = d2 = arb(0)
            for n in range(N, 0, -1):
                y[n] = (x[n] - d2 - S.al * d1) / (n + k + 1)
                d1, d2 = d2 + 2 * n * y[n], d1
            y[0] = (x[0] - d2 / 2 - S.al * d1 / 2) / (k + 1)
            rows.append(y)
        return Enc(S, rows, up(self.r / (k + 1)))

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
    return out, dict(coef=coef, c_hat=2 * a_, chi=chi.r, beta=beta.r, Z=Z.r, M=M.r, G=G, Ga=Ga, a_inv=up(ia.norm() + dai * (1 + S.sbar * ch.norm() * Ga)))


def verify(a):
    with open(a.out) as f:
        st = json.load(f)
    N, K, P, Nw = st["N"], st["K"], st["P"], st["Nw"]
    T = int(st["T"], 16)
    q, W = ([int(v, 16) for v in st[k]] for k in ("q", "W"))
    ctx.prec = P + 32
    sc = arb(fmpz(1)) / arb(fmpz(1 << P))
    bar = arb(a.bar)
    S = Space(N, K)
    w = T // Nw
    w_ball = (arb(fmpz(T)) / Nw) * sc                                        # the window's true length, T / Nw
    if MUT == "time":
        w_ball = (arb(fmpz(T)) * sc + arb(10) ** -15) / Nw
    worst, jump = [arb(0), arb(0)], arb(0)
    fx = Fix(N, P)
    ser = lambda F: [[arb(fmpz(v)) * sc for v in row] for row in F]
    g, t0 = None, time.time()
    if a.profiles:
        xi = np.arange(1, 41) * 0.025
        Sh, prof = Shells(S, xi), []
        print(f"  tables for the sets xi E: {time.time() - t0:.0f} s", flush=True)
    q0, W0 = q, W
    jn = lambda f, h_: up(sum((abs(arb(fmpz(u - v)) * sc * S.w[n]) for n, (u, v) in enumerate(zip(f, h_))), arb(0)))
    info = None
    for j in range(Nw):
        win = Window(fx, q, W, w, K, g)
        # a and 1/a as series in the time
        if a.first <= j < a.last:
            A_, iA = [win.a], [win.ia]
            pc = [fx.poly(f) for f in win.F["ch"]] if len(win.F["ch"]) > K else None
            if pc is None:
                win.cone(K)
                pc = [fx.poly(f) for f in win.F["ch"]]
            pa, pi = [fx.poly(win.a)], [fx.poly(win.ia)]
            for m in range(1, K + 1):
                t = fx.conv(pc, pa, 1, m, m)
                A_.append(fx.mul(win.a, fx.s(fx.A(0, fx.mul(win.ia, t)))))
                pa.append(fx.poly(A_[-1]))
                t = fx.conv(pc, pi, 1, m, m)
                iA.append(sca(-1, fx.mul(win.ia, fx.s(fx.A(0, fx.mul(win.a, t))))))
                pi.append(fx.poly(iA[-1]))
            cand = {k: ser(win.F[k]) for k in ("q", "W", "ch", "chi", "ichi", "beta", "Z", "M")}
            cand["a"], cand["ia"] = ser(A_), ser(iA)
            if MUT == "coef" and j == a.first:
                cand["q"][0][3] += arb(10) ** -15
            try:
                (rq, rW), info = check_window(S, cand, w_ball, bool(a.profiles), MUT)
            except Failure as ex:
                print(f"FAIL: window {j + 1}: {ex}")
                sys.exit(1)
            worst = [max(worst[0], rq), max(worst[1], rW)]
            if a.profiles:
                prof.append(Sh.bound(info["coef"]))
            if j in (a.first, a.last - 1) or (j + 1) % 10 == 0 or not max(rq, rW) < bar:
                print(f"  window {j + 1}: residual q {rq.str(3, radius=False)}  W {rW.str(3, radius=False)}  errors c_hat {info['c_hat'].str(2, radius=False)}"
                      f"  M {info['M'].str(2, radius=False)}  |1/a| {info['a_inv'].str(3, radius=False)}  {time.time() - t0:.0f} s", flush=True)
            if not max(rq, rW) < bar:
                print(f"FAIL: the residual on window {j + 1} exceeds {a.bar}")
                sys.exit(1)
        g = win.end()
        q, W = g["q"], g["W"]                                                # the next window starts at the value at u = 1: no jump
    close = max(jn([-v for v in q], q0), jn(W, W0))
    print(f"windows {a.first + 1} to {a.last} of {Nw}: residual on E at most q {worst[0].str(3, radius=False)}, W {worst[1].str(3, radius=False)}")
    print(f"closing error |J x(T) - x(0)| on E at most {close.str(3, radius=False)}; jumps between the windows: none (each starts at the end of the last)")
    print(f"T {arb_str(T, P, 36)}")
    if a.profiles:
        np.savez(a.profiles, prof=np.concatenate(prof), xi=xi, first=a.first, last=a.last, Nw=Nw, parts=Sh.parts,
                 T=float(arb(fmpz(T)) * sc), names=np.array(PROFILE))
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
    v.add_argument("--profiles")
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
