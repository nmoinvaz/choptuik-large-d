#!/usr/bin/env python3
"""A second implementation of the jump bound rho_6a from CAPD's log (#360), in python-flint balls. It shares no code with
jump.py, flow_io.py, review_189/stored.py or lemma6_jump_M.py (jump.py works in exact rationals). Exit 0 when the claim
holds, 1 when it does not, 2 on a malformed input.

    jump_second.py rho <run.log> <weights.json> [--tag=x0.0625] [--ref=V] [--mutate=S5]
        capd_flow's state is (P, V, c, w) and its derivative columns are the real directions Re S_mu and Re C_nu of the start
        set, with the factor 1/xi_1^2 of V = S/xi^2 - ... already in them. So G = d(P, V, c)(xi_a)/d(Re S, Re C): the
        complex entry of row k, column j is JAC[2k][j] + i JAC[2k+1][j], by holomorphy in the unknowns. G_slow = the P and c
        rows (2M + 3 square), G_fast = the V rows. G_slow^-1 is enclosed by a Neumann series around a point matrix R:
        E = I - R G_slow, delta = the largest row sum of |E| (upper bound) < 1, G_slow^-1 in (I + E + E^2 + E^3 + T) R with
        every entry of T of modulus at most delta^4/(1 - delta). Then
        rho = Lambda/(1 - Lambda) max_mu w_v,mu sum_j |H_mu,j| Z^(k_j - k) / w_j, H = G_fast G_slow^-1, k_j - k = 0 for a P
        row and 1 for a c row; every |.|, ratio and product is a ball and the result is rounded up.
        --mutate=S5: the S rows of B times 5 (v -> 5 v + 4 (1 + i mu w) p): rho >= 1, exit 1.
    jump_second.py start <hull.json> <c1.txt> [--b1=A_M2_6a_*.json] [--mutate=rem0|noshift|noconj]
        in exact fractions: the radii of c1.txt cover the hull's, the exact Jacobian of the change of variables at the hull's
        centre lies in C (and C lists nothing else), x contains T(centre) +- the second-order term, and D holds the exact
        derivative columns. With --b1: the hull contains B1 and its reflection sigma(B1) (y_mu -> conj(y_-mu)) and the range
        of omega. --mutate: rem0 shrinks x by the second-order term, noshift drops the shift of c_0, noconj reflects without
        the conjugation: each exits 1.
    jump_second.py flat <weights.json> <box.json> <stored.json> [--hbox=0] [--out=f.json] [--mutate=sign|dropcep]
        the formal series from the ODE, the majorant matrix L of the flat estimate and Lambda, with Perron weights of its own.
        Shared: lemma S's ball radius and weights and the truncation N (read from <stored.json>, the stored lemma S run).
    jump_second.py stored <box.json> <rp> <k> <xia> <hbox> <out.json>
        writes that file from the stored lemma S and flat estimate (shared code, python-flint, about a minute).
    jump_second.py cross <run.log> <B.json> [--tag=x0.0625] [--mutate=sign]
        CAPD's G against the stored B turned into capd's variables by this file's own formulas: all entries must overlap.
    jump_second.py invtest [--mutate=drop]
        planted truth for the inverse enclosure.
"""
import argparse
import json
import os
import re
import sys
from fractions import Fraction

from flint import acb, acb_mat, arb, ctx, fmpq

PREC = 320
ctx.prec = PREC
KEYS = ("p", "v", "c")


def ball(s):
    """a ball that contains the decimal string s"""
    return arb(s)


def interval(lo, hi):
    return ball(lo).union(ball(hi))


def read_log(path, tag, nc=25):
    jac, box = {}, {}
    steps = None
    done = False
    for ln in open(path):
        t = ln.split()
        if not t:
            continue
        if t[0] == "JAC" and t[1] == tag:
            jac[(int(t[2]), int(t[3]))] = interval(t[4], t[5])
        elif t[0] == "BOX" and t[1] == tag:
            box[int(t[2])] = interval(t[3], t[4])
        elif t[0] == "STOP" and t[1] == tag:
            steps = int(t[3])
        elif t[0] == "EXIT":
            done = t[1] == "0"
    return jac, box, steps, done


def hexw(s):
    return arb(fmpq(*float.fromhex(s).as_integer_ratio()))


def upper_exact(x):
    """an upper bound of the ball x as an exact fraction: (num, den)"""
    u = x.upper()
    m, e = u.mid().man_exp()
    m, e = int(m), int(e)
    return (m * 2 ** e, 1) if e >= 0 else (m, 2 ** (-e))


def decimal_up(x, digits=15):
    """x.upper() rounded up to `digits` decimals, as a string"""
    n, d = upper_exact(x)
    s = 10 ** digits
    q = -((-n * s) // d)
    return f"{q // s}.{q % s:0{digits}d}"


def neumann_inverse(G, m=4, drop=False):
    """a ball matrix that contains G^-1 for every matrix in the ball matrix G, and delta; or None if delta >= 1"""
    n = G.nrows()
    mid = acb_mat(n, n, [acb(G[i, j].real.mid(), G[i, j].imag.mid()) for i in range(n) for j in range(n)])
    R0 = mid.inv()
    R = acb_mat(n, n, [acb(R0[i, j].real.mid(), R0[i, j].imag.mid()) for i in range(n) for j in range(n)])
    I = acb_mat(n, n, [1 if i == j else 0 for i in range(n) for j in range(n)])
    E = I - R * G
    delta = max((sum((E[i, j].abs_upper() for j in range(n)), arb(0))).upper() for i in range(n))
    if not delta < 1:
        return None, delta
    S, P = I, I
    for _ in range(0 if drop else m - 1):
        P = P * E
        S = S + P
    tau = delta ** m / (1 - delta)
    tau = arb(0) if drop else tau.upper()
    T = acb_mat(n, n, [acb(arb(0, tau), arb(0, tau)) for _ in range(n * n)])
    return (S + T) * R, delta


def cmat(jac, rows, cols, scale=None):
    """complex ball matrix with entry (k, j) = JAC[2k][j] + i JAC[2k + 1][j] for k in rows, j in cols"""
    return acb_mat(len(rows), len(cols), [acb(jac[(2 * k, j)], jac[(2 * k + 1, j)]) for k in rows for j in cols])


def rho_cmd(a):
    w = json.load(open(a.weights))
    M = int(w["M"])
    odd, even = list(range(-M, M + 1, 2)), list(range(-M - 1, M + 2, 2))
    no, ne = len(odd), len(even)
    nc = 2 * no + ne
    comps = [tuple(c) for c in w["comps"]]
    want = [("p", mu) for mu in odd] + [("v", mu) for mu in odd] + [("c", nu) for nu in even]
    if comps != want:
        print("the weights record's labels are not (p, v, c) in ascending order", file=sys.stderr)
        return 2
    wts = [hexw(h) for h in w["wts"]]
    Zf = Fraction(w["Z"])
    Zq = fmpq(Zf.numerator, Zf.denominator)
    Z = arb(Zq)
    lam = arb(fmpq(*[int(t) for t in w["Lambda_mid"].split("/")])) + arb(fmpq(*[int(t) for t in w["Lambda_rad"].split("/")] if "/" in w["Lambda_rad"] else (int(w["Lambda_rad"]), 1)))
    lam = lam.upper()
    jac, box, steps, done = read_log(a.runlog, a.tag, nc)
    n = no + ne
    if len(jac) != (2 * nc + 1) * n or len(box) != 2 * nc + 1:
        print(f"stop {a.tag}: {len(jac)} JAC entries and {len(box)} BOX entries, not {(2 * nc + 1) * n} and {2 * nc + 1}", file=sys.stderr)
        return 2
    print(f"M = {M}, stop {a.tag}: steps {steps}, run finished with exit 0: {done}")
    slow = list(range(0, no)) + list(range(2 * no, nc))
    fast = list(range(no, 2 * no))
    cols = list(range(n))
    Gs = cmat(jac, slow, cols)
    Gf = cmat(jac, fast, cols)
    if a.mutate == "S5":
        om = box[2 * nc]
        Gf = acb_mat(no, n, [5 * Gf[i, j] + 4 * (1 + acb(0, 1) * odd[i] * om) * Gs[i, j] for i in range(no) for j in cols])
    Ginv, delta = neumann_inverse(Gs)
    print(f"delta = ||I - R G_slow||_inf <= {delta.str(8, radius=False)}")
    if Ginv is None:
        print("G_slow is not proved invertible")
        return 1
    H = Gf * Ginv
    gmax = max(Ginv[i, j].abs_upper().upper() for i in range(n) for j in range(n))
    hmax = max(H[i, j].abs_upper().upper() for i in range(no) for j in range(n))
    grad = max(max(Ginv[i, j].real.rad(), Ginv[i, j].imag.rad()) for i in range(n) for j in range(n))
    print(f"max |G_slow^-1| <= {gmax.str(8, radius=False)}, max radius {grad.str(3, radius=False)}, max |H| <= {hmax.str(8, radius=False)}")
    wp, wv, wc = wts[0:no], wts[no:2 * no], wts[2 * no:]
    wj = wp + wc
    zj = [arb(1)] * no + [Z] * ne
    best = arb(0)
    for mu in range(no):
        s = sum((H[mu, j].abs_upper() * zj[j] / wj[j] for j in range(n)), arb(0))
        best = max(best, (wv[mu] * s).upper())
    rho = (lam / (1 - lam) * best).upper()
    print(f"Lambda <= {decimal_up(lam, 15)}")
    print(f"rho_6a <= {decimal_up(rho, 15)}")
    if a.ref:
        print(f"reference {a.ref}; difference {float(rho.mid()) - float(a.ref):.3e}")
    if not rho < 1:
        print("rho_6a >= 1")
        return 1
    print("rho_6a < 1")
    return 0


# ---------------------------------------------------------------- the flat estimate, from its formulas (stage 2)

class FlatEstimate:
    """The formal series of the M-harmonic inner system at a parameter box, and Lambda and the weights of the flat estimate
    (proof/A_lemmas_M.md 4.2 step 1, A_certify.md 11.5) on 0 < z <= Z, with the "plain" splitting.

    Unknowns on the real segment: p_mu = P_mu, v_mu = V_mu (odd mu), c_nu = C_nu - delta_nu0 (even nu). The series are written
    from the system of A_lemmas_M.md 1 alone (order j of 2 z P' = V + [cQ], 2 z^2 V' = ..., 2 C' = [C E]), with the one input
    P_0 = 2 F_mu (F the harmonics of the profile), the normalization of D = xi P. The kernel bounds are those of 4.2:
    slow rows K Z^(q+1-k_i)/(q+1), fast rows K Z^(q+2-k_i)/a_r with a_r = 1/2 - k Z, for an integrand bounded by K t^q."""

    def __init__(self, M, x, k, Z, rho, wsS, N, mutate=None):
        self.M, self.k, self.Z, self.rho, self.N, self.mutate = M, k, Z, rho, N, mutate
        self.odd = list(range(-M, M + 1, 2))
        self.even = list(range(-M - 1, M + 2, 2))
        I = acb(0, 1)
        W0 = 2 * arb.pi() / arb(fmpq(164389375, 10 ** 8))
        self.w = W0 * x[1]
        self.s = {mu: I * mu * self.w for mu in self.odd}
        F = {1: -I * x[0] / 2, -1: I * x[0] / 2}
        for i, nu in enumerate(range(3, M + 1, 2)):
            F[nu] = -I * x[2 + 2 * i] / 2 + x[3 + 2 * i] / 2
            F[-nu] = I * x[2 + 2 * i] / 2 + x[3 + 2 * i] / 2
        self.F = F
        self.comps = [("p", m) for m in self.odd] + [("v", m) for m in self.odd] + [("c", n) for n in self.even]
        self.wsS = wsS

    def conv(self, A, B, keep):
        out = {n: acb(0) for n in keep}
        for a, va in A.items():
            for b, vb in B.items():
                if a + b in out:
                    out[a + b] += va * vb
        return out

    def series(self):
        odd, even, s, N = self.odd, self.even, self.s, self.N
        zero_o = {m: acb(0) for m in odd}
        zero_e = {n: acb(0) for n in even}
        P = [{m: 2 * self.F[m] if m in self.F else acb(0) for m in odd}]
        c = [dict(zero_e)]
        V = [dict(zero_o)]
        Q = [{m: (1 + s[m]) * P[0][m] for m in odd}]
        W = [dict(zero_o)]
        E = [{n: v / 2 for n, v in self.conv(P[0], P[0], even).items()}]
        CE = []           # [C E]_j, C = c + delta
        CEP = []
        for j in range(1, N):
            # [C E]_{j-1} and [[C E] P]_{j-1}
            t = {n: acb(0) for n in even}
            for i in range(0, j):
                Ci = dict(c[i])
                if i == 0:
                    Ci[0] = Ci[0] + 1
                for n, v in self.conv(Ci, E[j - 1 - i], even).items():
                    t[n] += v
            CE.append(t)
            u = {m: acb(0) for m in odd}
            for i in range(0, j):
                for m, v in self.conv(CE[i], P[j - 1 - i], odd).items():
                    u[m] += v
            CEP.append(u)
            c.append({n: CE[j - 1][n] / (2 * j) for n in even})
            cQ = {m: acb(0) for m in odd}
            cW = {m: acb(0) for m in odd}
            for i in range(1, j + 1):
                for m, v in self.conv(c[i], Q[j - i], odd).items():
                    cQ[m] += v
                for m, v in self.conv(c[i], W[j - i], odd).items():
                    cW[m] += v
            sg = -1 if self.mutate == "sign" else 1
            kc = 0 if self.mutate == "dropcep" else 1
            Vj = {m: 2 * (j - 1) * V[j - 1][m] - cQ[m] - cW[m] + sg * (2 + s[m]) * Q[j - 1][m] + (1 + s[m]) * W[j - 1][m]
                  - kc * CEP[j - 1][m] for m in odd}
            Wj = {m: Vj[m] + cQ[m] for m in odd}
            Pj = {m: Wj[m] / (2 * j) for m in odd}
            P.append(Pj)
            V.append(Vj)
            W.append(Wj)
            Q.append({m: Vj[m] + (1 + s[m]) * Pj[m] for m in odd})
            Ej = {n: acb(0) for n in even}
            for i in range(0, j + 1):
                for n, v in self.conv(P[i], P[j - i], even).items():
                    Ej[n] += v / 2
            E.append(Ej)
        self.P, self.Q, self.V, self.c = P, Q, V, c
        return P, Q, V, c


    def ode_residual(self, z0):
        """the three equations of A_lemmas_M.md 1 at z0 for the truncated series: 2 z P' - (V + [cQ]), 2 z^2 V' - (...),
        2 C' - [C E], largest modulus over all harmonics (an upper bound)"""
        odd, even, s, N = self.odd, self.even, self.s, self.N

        def ev(coefs, d=0):
            tot, zp = acb(0), acb(1)
            for j, cf in enumerate(coefs):
                if d == 0:
                    tot += cf * zp
                elif j >= 1:
                    tot += j * cf * (zp / z0)
                zp = zp * z0
            return tot
        Pv = {m: ev([self.P[j][m] for j in range(N)]) for m in odd}
        dP = {m: ev([self.P[j][m] for j in range(N)], 1) for m in odd}
        Vv = {m: ev([self.V[j][m] for j in range(N)]) for m in odd}
        dV = {m: ev([self.V[j][m] for j in range(N)], 1) for m in odd}
        cv_ = {n: ev([self.c[j][n] for j in range(N)]) for n in even}
        dc = {n: ev([self.c[j][n] for j in range(N)], 1) for n in even}
        Cv = {n: cv_[n] + (1 if n == 0 else 0) for n in even}
        Qv = {m: Vv[m] + (1 + s[m]) * Pv[m] for m in odd}
        cQ = self.conv(cv_, Qv, odd)
        Wv = {m: Vv[m] + cQ[m] for m in odd}
        cW = self.conv(cv_, Wv, odd)
        Ev = {n: v / 2 for n, v in self.conv(Pv, Pv, even).items()}
        CEv = self.conv(Cv, Ev, even)
        CEPv = self.conv(CEv, Pv, odd)
        res = []
        for m in odd:
            res.append(2 * z0 * dP[m] - (Vv[m] + cQ[m]))
            res.append(2 * z0 * z0 * dV[m] - (Vv[m] + cQ[m] + cW[m] + z0 * (-(2 + s[m]) * Qv[m] - (1 + s[m]) * Wv[m] + CEPv[m])))
        for n in even:
            res.append(2 * dc[n] - CEv[n])
        return max(arb(abs(r).upper()) for r in res)

    def pmaj(self, coefs):
        """sum |coef_j| Z^j as an upper bound, for the polynomial in z with these coefficients"""
        tot = arb(0)
        zj = arb(1)
        for cf in coefs:
            tot += arb(abs(cf).upper()) * zj
            zj *= self.Z
        return tot

    def lipschitz(self):
        odd, even, k, Z = self.odd, self.even, self.k, self.Z
        kw = {cp: (k + 1 if cp[0] == "c" else k) for cp in self.comps}
        ball = {cp: self.rho / arb(self.wsS[i]) * Z ** kw[cp] for i, cp in enumerate(self.comps)}
        s = self.s
        Pm = {m: ([arb(self.pmaj([self.P[j][m] for j in range(self.N)])) + ball[("p", m)], {("p", m): arb(1)}]) for m in odd}
        Vm = {m: ([self.pmaj([self.V[j][m] for j in range(self.N)]) + ball[("v", m)], {("v", m): arb(1)}]) for m in odd}
        C1 = {n: ([self.pmaj([self.c[j][n] for j in range(self.N)]) + ball[("c", n)], {("c", n): arb(1)}]) for n in even}
        # an MD is [value, derivatives]
        def add(a, b):
            keys = set(a[1]) | set(b[1])
            return [a[0] + b[0], {kk: a[1].get(kk, arb(0)) + b[1].get(kk, arb(0)) for kk in keys}]

        def mul(a, b):
            keys = set(a[1]) | set(b[1])
            return [a[0] * b[0], {kk: a[0] * b[1].get(kk, arb(0)) + a[1].get(kk, arb(0)) * b[0] for kk in keys}]

        def scale(a, f):
            return [a[0] * f, {kk: v * f for kk, v in a[1].items()}]

        def cv(A, B, keep):
            out = {}
            for i, a in A.items():
                for j, b in B.items():
                    if i + j in keep:
                        t = mul(a, b)
                        out[i + j] = t if i + j not in out else add(out[i + j], t)
            return out
        a1 = {m: arb(abs(1 + s[m]).upper()) for m in odd}
        a2 = {m: arb(abs(2 + s[m]).upper()) for m in odd}
        Qm = {m: add(Vm[m], scale(Pm[m], a1[m])) for m in odd}
        CQ = cv(C1, Qm, set(odd))
        Wm = {m: add(Vm[m], CQ[m]) for m in odd}
        CW = cv(C1, Wm, set(odd))
        Cm = {n: ([C1[n][0] + (1 if n == 0 else 0), C1[n][1]]) for n in even}
        Eh = {n: scale(v, arb(1) / 2) for n, v in cv(Pm, Pm, set(even)).items()}
        CE = cv(Cm, Eh, set(even))
        CEP = cv(CE, Pm, set(odd))
        a_r = arb((arb(1) / 2 - k * Z).lower())
        n = len(self.comps)
        L = [[arb(0)] * n for _ in range(n)]
        idx = {cp: i for i, cp in enumerate(self.comps)}
        half = arb(1) / 2
        for m in odd:
            i = idx[("p", m)]
            d = add(Vm[m], CQ[m])[1]
            for cj, K in d.items():
                L[i][idx[cj]] = half * K * Z ** (kw[cj] - k) / kw[cj]
            i = idx[("v", m)]
            d2 = add(CQ[m], CW[m])[1]
            G1 = add(add(scale(Qm[m], a2[m]), scale(Wm[m], a1[m])), CEP[m])[1]
            for cj in set(d2) | set(G1):
                K2, K1 = d2.get(cj, arb(0)), G1.get(cj, arb(0))
                L[i][idx[cj]] = half * (K2 * Z ** (kw[cj] - k) + K1 * Z ** (kw[cj] + 1 - k)) / a_r
        for nu in even:
            i = idx[("c", nu)]
            for cj, K in CE[nu][1].items():
                L[i][idx[cj]] = half * K * Z ** (kw[cj] - k) / (kw[cj] + 1)
        self.L = L
        return L

    def perron(self, iters=4000):
        n = len(self.L)
        Lf = [[float(v.upper()) + 1e-12 for v in row] for row in self.L]
        v = [1.0] * n
        for _ in range(iters):
            nv = [sum(Lf[i][j] * v[j] for j in range(n)) for i in range(n)]
            mx = max(nv)
            v = [t / mx for t in nv]
        u = [t + 1e-6 * max(v) for t in v]
        w = [1.0 / t for t in u]
        idx = {cp: i for i, cp in enumerate(self.comps)}
        sym = [idx[(t, -m)] for t, m in self.comps]
        self.wts = [min(w[a], w[b]) for a, b in enumerate(sym)]
        return self.wts

    def lam(self, wts=None):
        wts = self.wts if wts is None else wts
        n = len(self.L)
        ws = [hexw(float(t).hex()) if not isinstance(t, arb) else t for t in wts]
        return max((sum((ws[i] * self.L[i][j] / ws[j] for j in range(n)), arb(0))).upper() for i in range(n))


def frac(s):
    return Fraction(s)


def read_start(path):
    x, C, r0, D = {}, {}, {}, {}
    for ln in open(path):
        t = ln.split()
        if not t or t[0] == "#" or t[0].startswith("#"):
            continue
        if t[0] == "x":
            x[int(t[1])] = (frac(t[2]), frac(t[3]))
        elif t[0] == "r0":
            r0[int(t[1])] = (frac(t[2]), frac(t[3]))
        elif t[0] == "C":
            C[(int(t[1]), int(t[2]))] = (frac(t[3]), frac(t[4]))
        elif t[0] == "D":
            D[(int(t[1]), int(t[2]))] = (frac(t[3]), frac(t[4]))
    return x, C, r0, D


BALL = re.compile(r"\[\s*(-?[0-9.]+(?:e[+-]?[0-9]+)?)\s*\+/-\s*([0-9.]+(?:e[+-]?[0-9]+)?)\s*\]")


def parse_ball(s):
    m = BALL.fullmatch(s.strip())
    return (frac(m[1]) - frac(m[2]), frac(m[1]) + frac(m[2]))


def b1_cmd(h, b1path, mutate):
    """the hull box contains B1 and its reflection sigma(B1): y_mu -> conj(y_-mu), in every coordinate and in w"""
    b = json.load(open(b1path))
    y = [[parse_ball(z) for z in pair] for pair in b["yX_xi1"]]
    cen = [(frac(p[0]), frac(p[1])) for p in h["cen"]]
    rad = [(frac(p[0]), frac(p[1])) for p in h["rad"]]
    n, bad, worst = len(y), 0, None
    no = int(h["M"]) + 1
    groups = [range(0, no), range(no, 2 * no), range(2 * no, n)]
    refl = {}
    for g in groups:
        g = list(g)
        for pos, k in enumerate(g):
            refl[k] = g[len(g) - 1 - pos]
    for k in range(n):
        sk = refl[k]
        re_s, im_s = y[sk]
        if mutate != "noconj":
            im_s = (-im_s[1], -im_s[0])
        for part, boxes in ((0, (y[k][0], re_s)), (1, (y[k][1], im_s))):
            lo = min(bx[0] for bx in boxes)
            hi = max(bx[1] for bx in boxes)
            c, r = (cen[k][part], rad[k][part])
            mg = min(lo - (c - r), (c + r) - hi)
            worst = mg if worst is None else min(worst, mg)
            if mg < 0:
                bad += 1
    # omega: the box of the chart, omega/omega_inf in p1 +- 1e-14, omega_inf = 2 pi / 1.64389375
    winf = 2 * arb.pi() / arb(fmpq(164389375, 10 ** 8))
    p1 = ball(b["p"][1])
    hh = ball(b["h"])
    need_lo, need_hi = (winf * (p1 - hh)).lower(), (winf * (p1 + hh)).upper()
    wc, wr = frac(h["w"][0]), frac(h["w"][1])
    lo_ok = arb(fmpq((wc - wr).numerator, (wc - wr).denominator)) <= need_lo
    hi_ok = need_hi <= arb(fmpq((wc + wr).numerator, (wc + wr).denominator))
    print(f"B1 and sigma(B1) in the hull: {2 * n} real intervals, {bad} outside, smallest margin {float(worst):.3e}; "
          f"omega range contained: {bool(lo_ok and hi_ok)}")
    return bad == 0 and bool(lo_ok and hi_ok)


def start_cmd(a):
    """The start set (x + C r0, x an interval vector) contains the image of the hull under the exact change of variables."""
    h = json.load(open(a.hull))
    x, C, r0, D = read_start(a.c1)
    M = int(h["M"])
    no, nc = M + 1, 3 * M + 4
    dim = 2 * nc + 1
    if (len(x), len(r0), len(h["cen"])) != (dim, dim, nc):
        print("the start file and the hull disagree on M", file=sys.stderr)
        return 2
    xi = frac(h["xi1"])
    wc, wr = frac(h["w"][0]), frac(h["w"][1])
    cen = [(frac(p[0]), frac(p[1])) for p in h["cen"]]
    rad = [(frac(p[0]), frac(p[1])) for p in h["rad"]]
    mus = list(range(-M, M + 1, 2))
    nus = list(range(-M - 1, M + 2, 2))
    # the hull's coordinates, in proof order: D (8), S (8), C (9) complex, then w; real part at 2k, imaginary at 2k + 1
    hc = [v for p in cen for v in p] + [wc]
    hr = [v for p in rad for v in p] + [wr]
    # T(centre): (P, V, c, w) with the shift of c, and the exact Jacobian entries J[(i, j)]
    T = [Fraction(0)] * dim
    J = {}
    rem = [Fraction(0)] * dim
    for m, mu in enumerate(mus):
        Dr, Di = hc[2 * m], hc[2 * m + 1]
        Sr, Si = hc[2 * no + 2 * m], hc[2 * no + 1 + 2 * m]
        T[2 * m], T[2 * m + 1] = Dr / xi, Di / xi
        T[2 * no + 2 * m] = Sr / xi ** 2 - (Dr - mu * wc * Di) / xi
        T[2 * no + 1 + 2 * m] = Si / xi ** 2 - (Di + mu * wc * Dr) / xi
        J[(2 * m, 2 * m)] = J[(2 * m + 1, 2 * m + 1)] = 1 / xi
        J[(2 * no + 2 * m, 2 * no + 2 * m)] = J[(2 * no + 1 + 2 * m, 2 * no + 1 + 2 * m)] = 1 / xi ** 2
        J[(2 * no + 2 * m, 2 * m)] = J[(2 * no + 1 + 2 * m, 2 * m + 1)] = -1 / xi
        J[(2 * no + 2 * m, 2 * m + 1)] = mu * wc / xi
        J[(2 * no + 1 + 2 * m, 2 * m)] = -mu * wc / xi
        J[(2 * no + 2 * m, dim - 1)] = mu * Di / xi
        J[(2 * no + 1 + 2 * m, dim - 1)] = -mu * Dr / xi
        # second-order term -i mu dw dD / xi: real part mu dw dDi / xi, imaginary part -mu dw dDr / xi
        rem[2 * no + 2 * m] = abs(mu) * wr * hr[2 * m + 1] / xi
        rem[2 * no + 1 + 2 * m] = abs(mu) * wr * hr[2 * m] / xi
    for n, nu in enumerate(nus):
        shift = 0 if a.mutate == "noshift" else (1 if nu == 0 else 0)
        T[4 * no + 2 * n] = hc[4 * no + 2 * n] - shift
        T[4 * no + 1 + 2 * n] = hc[4 * no + 1 + 2 * n]
        J[(4 * no + 2 * n, 4 * no + 2 * n)] = J[(4 * no + 1 + 2 * n, 4 * no + 1 + 2 * n)] = Fraction(1)
    T[dim - 1] = wc
    J[(dim - 1, dim - 1)] = Fraction(1)
    if a.mutate == "rem0":
        # the start set built without the remainder: each centre interval loses the width that covers it
        x = {i: (lo + rem[i], hi - rem[i]) for i, (lo, hi) in x.items()}
    bad = 0

    def fail(msg):
        nonlocal bad
        bad += 1
        if bad <= 12:
            print("FAIL", msg)

    # (1) the hull's radii are within r0
    for i in range(dim):
        if not (r0[i][0] == -r0[i][1] and hr[i] <= r0[i][1]):
            fail(f"r0[{i}] = {float(r0[i][1])} does not cover the hull radius {float(hr[i])}")
    # (2) the exact Jacobian is inside C, and C has no other entry
    for (i, j), v in J.items():
        if (i, j) not in C or not C[(i, j)][0] <= v <= C[(i, j)][1]:
            fail(f"J[{i},{j}] = {float(v)} is not in C")
    for (i, j), (lo, hi) in C.items():
        if (i, j) not in J and not lo <= 0 <= hi:
            fail(f"C[{i},{j}] lists an entry of the exact Jacobian's zero")
    # (3) x covers T(centre) + remainder in every coordinate
    margin = []
    for i in range(dim):
        lo, hi = x[i]
        mg = min(T[i] - rem[i] - lo, hi - (T[i] + rem[i]))
        margin.append(mg)
        if mg < 0:
            fail(f"x[{i}] = [{float(lo)}, {float(hi)}] does not contain T(centre) = {float(T[i])} +- {float(rem[i])}")
    # (4) the initial derivative columns: S_mu (real direction) and C_nu (real direction)
    colmap = list(range(2 * no, 4 * no, 2)) + list(range(4 * no, 2 * nc, 2))
    nD = 0
    for (i, jp), (lo, hi) in D.items():
        jj = colmap[jp]
        v = J.get((i, jj), Fraction(0))
        nD += 1
        if not lo <= v <= hi:
            fail(f"D[{i},{jp}] does not contain the exact derivative {float(v)}")
    for (i, jj), v in J.items():
        if jj in colmap and v != 0 and (i, colmap.index(jj)) not in D:
            fail(f"the exact derivative in row {i}, column {jj} is missing from D")
    print(f"{sum(1 for i in range(dim) if rem[i] > 0)} coordinates have a remainder (largest {float(max(rem)):.3e}); "
          f"smallest margin of x over T(centre) + remainder {float(min(margin)):.3e}")
    print(f"checked: {dim} radii, {len(J)} Jacobian entries against {len(C)} listed, {dim} centre intervals, {nD} derivative entries")
    if bad:
        print(f"{bad} failures")
        if a.b1 and a.mutate == "noconj":
            b1_cmd(h, a.b1, a.mutate)
        return 1
    print(f"the start set contains the image of the hull in all {dim} coordinates")
    if a.b1 and not b1_cmd(h, a.b1, a.mutate):
        print("the hull does not contain B1 and its reflection")
        return 1
    return 0


def flat_cmd(a):
    """Lambda and the weights of the flat estimate from the code above; compares with the stored run's (a.stored)"""
    rec = json.load(open(a.weights))
    M = int(rec["M"])
    box = json.load(open(a.box))
    st = json.load(open(a.stored))
    hbox = a.hbox if a.hbox is not None else rec["hbox"]
    hb = arb(fmpq(1, 10 ** 6)) if hbox == "1e-6" else arb(0)
    x = [acb(ball(v), 0) + acb(arb(0, hb), 0) for v in box["p"]]
    Zf = Fraction(rec["Z"])
    Z = arb(fmpq(Zf.numerator, Zf.denominator))
    lo, hi = parse_ball(st["rho"])
    rho = arb(fmpq(hi.numerator, hi.denominator))
    wsS = [float.fromhex(t) for t in st["wts_S"]]
    wsS = [arb(fmpq(*float(t).as_integer_ratio())) for t in wsS]
    fe = FlatEstimate(M, x, int(rec["k"]), Z, rho, wsS, int(st["N"]), a.mutate)
    fe.series()
    fe0 = FlatEstimate(M, [acb(ball(v), 0) for v in box["p"]], int(rec["k"]), Z, rho, wsS, int(st["N"]), a.mutate)
    fe0.series()
    res = fe0.ode_residual(arb(fmpq(1, 500)))
    print(f"series of {fe.N} terms; ODE residual at z = 0.002: {res.str(3, radius=False)}")
    ok = res < arb("1e-40")
    fe.lipschitz()
    wts = fe.perron()
    lam = fe.lam()
    ref = Fraction(st["Lam"].split("+/-")[0].strip(" ["))
    stL = st["L"]
    n = len(wts)
    worst = max(abs(float(fe.L[i][j].upper()) - stL[i][j]) / max(stL[i][j], 1e-300) for i in range(n) for j in range(n) if stL[i][j] > 1e-30)
    print(f"Lambda <= {decimal_up(lam, 16)} (the stored run: {float(ref):.16f}); largest relative difference of an entry of L {worst:.2e}")
    close = abs(float(lam.mid()) - float(ref)) < float(a.tol) * float(ref)
    print(f"weights: largest relative difference to the stored run's {max(abs(wts[i] / float.fromhex(st['wts_R'][i]) - 1) for i in range(n)):.2e}")
    if a.out:
        n_, d_ = upper_exact(lam)
        out = dict(M=M, rp=rec["rp"], k=rec["k"], hbox=rec["hbox"], xia=rec["xia"], Z=rec["Z"], Lambda=decimal_up(lam, 15),
                   Lambda_mid=f"{n_}/{d_}", Lambda_rad="0", comps=[list(c) for c in fe.comps], wts=[float(t).hex() for t in wts])
        json.dump(out, open(a.out, "w"), indent=1)
        print("wrote", a.out)
    good = bool(ok) and bool(lam < 1) and close
    print("flat estimate: " + ("agrees with the stored run, ODE residual passes" if good else "FAILS"))
    return 0 if good else 1


def invtest_cmd(a):
    """planted truth: G = A + [-1e-9, 1e-9] noise (real and imaginary parts) for an integer matrix A with an exact rational
    inverse; every entry of A^-1 must lie in the enclosure. --mutate=drop leaves out the series and the tail: must lose it"""
    from flint import fmpq_mat
    n = 6
    seed = 7
    A = []
    for i in range(n):
        row = []
        for j in range(n):
            seed = (seed * 1103515245 + 12345) % 2 ** 31
            row.append((seed >> 8) % 7 - 3 + (4 if i == j else 0))
        A.append(row)
    Ai = fmpq_mat(n, n, [fmpq(v) for r in A for v in r]).inv()
    e = arb(0, fmpq(1, 10 ** 9))
    G = acb_mat(n, n, [acb(arb(A[i][j]) + e, e) for i in range(n) for j in range(n)])
    X, delta = neumann_inverse(G, drop=(a.mutate == "drop"))
    inside = X is not None and all(X[i, j].real.contains(Ai[i, j]) and X[i, j].imag.contains(0) for i in range(n) for j in range(n))
    print(f"planted {n} x {n} inverse: delta {delta.str(3, radius=False)}; the exact inverse is inside every entry: {inside}")
    return 0 if inside else 1


def stored_cmd(a):
    """the one input `flat` shares with the stored proof: lemma S's ball radius and weights and its truncation N, from the
    stored code (lemma6_sector_M.py), with the stored flat estimate's Lambda, weights and L for the comparison"""
    here = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, os.path.join(here, ".."))
    import lemma6_common
    lemma6_common.install()
    import lemma6_sector_M as L6SM
    import fixed_point_M as FPM
    from decimal import Decimal
    d = json.load(open(a.box))
    M = int(d["M"])
    FPM.ZEROS[M] = list(d["p"])
    ctx.prec = 320
    St = L6SM.lemma_S_M(M, a.rp, int(a.k), a.hbox, verbose=False)
    R = L6SM.flat_estimate_M(St, str(Decimal(a.xia) ** 2), diag=False, verbose=False)
    rec = dict(M=M, N=St["N"], k=int(a.k), rho=St["rho"].str(30), wts_S=[float(v).hex() for v in St["wts"]], ok=bool(St["ok"] and R["ok"]),
               comps=[[t, m] for t, m in St["comps"]], Lam=R["lam"].str(25), wts_R=[float(v).hex() for v in R["wts"]],
               L=[[float(v.upper()) for v in row] for row in R["L"]])
    json.dump(rec, open(a.out, "w"), indent=1)
    print(f"N = {rec['N']}, rho = {rec['rho']}, Lambda = {rec['Lam']} -> {a.out}")
    return 0 if rec["ok"] else 1


def cross_cmd(a):
    """CAPD's G against the stored B, through my own change of variables: the stored B is d(D, S, C)(xi_a)/d(D, S, C)(xi_1);
    its S and C columns turned into capd's rows are G_P = B_D/xi_a, G_V = B_S/xi_a^2 - (1 + i mu w) B_D/xi_a, G_c = B_C. Every
    complex entry of the log's G must overlap the stored one (both enclose the same set). --mutate=sign uses 1 - i mu w."""
    d = json.load(open(a.stored))
    M = int(d["M"])
    odd, even = list(range(-M, M + 1, 2)), list(range(-M - 1, M + 2, 2))
    no, ne = len(odd), len(even)
    nc, n = 2 * no + ne, no + ne
    xi = arb(fmpq(*[int(t) for t in str(Fraction(a.tag[1:])).split("/")])) if "/" in str(Fraction(a.tag[1:])) else arb(Fraction(a.tag[1:]).numerator)
    jac, box, steps, done = read_log(a.runlog, a.tag, nc)
    om = box[2 * nc]
    sg = -1 if a.mutate == "sign" else 1
    I = acb(0, 1)

    def st(i, j):
        (rm, rr), (im_, ir) = d["B"][i][j]
        return acb(arb(rm) + arb(0, arb(rr).upper()), arb(im_) + arb(0, arb(ir).upper()))
    n_ov = n_in = n_all = 0
    worst = 0.0
    for jj in range(n):
        col = no + jj if jj < no else 2 * no + (jj - no)
        for k in range(nc):
            if k < no:
                mine = st(k, col) / xi
            elif k < 2 * no:
                mu = odd[k - no]
                mine = st(k, col) / (xi * xi) - (1 + sg * I * mu * om) * st(k - no, col) / xi
            else:
                mine = st(k, col)
            cap = acb(jac[(2 * k, jj)], jac[(2 * k + 1, jj)])
            for p, q in ((mine.real, cap.real), (mine.imag, cap.imag)):
                n_all += 1
                n_ov += bool(p.overlaps(q))
                n_in += bool(q.lower() >= p.lower() and q.upper() <= p.upper())
    print(f"stored B against CAPD's G at {a.tag}: {n_ov} of {n_all} real entries overlap, {n_in} inside the stored ones")
    return 0 if n_ov == n_all else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("rho")
    r.add_argument("runlog")
    r.add_argument("weights")
    r.add_argument("--tag", default="x0.0625")
    r.add_argument("--mutate", default=None, choices=[None, "S5"])
    r.add_argument("--ref", default=None, help="a value to print the difference to")
    t = sub.add_parser("start")
    t.add_argument("hull")
    t.add_argument("c1")
    t.add_argument("--b1", default=None, help="A_M2_6a_M7_cert015.json: check that the hull contains B1 and sigma(B1) too")
    t.add_argument("--mutate", default=None, choices=[None, "rem0", "noshift", "noconj"])
    g = sub.add_parser("stored")
    for nm in ("box", "rp", "k", "xia", "hbox", "out"):
        g.add_argument(nm)
    x_ = sub.add_parser("cross")
    x_.add_argument("runlog")
    x_.add_argument("stored")
    x_.add_argument("--tag", default="x0.0625")
    x_.add_argument("--mutate", default=None, choices=[None, "sign"])
    v = sub.add_parser("invtest")
    v.add_argument("--mutate", default=None, choices=[None, "drop"])
    f = sub.add_parser("flat")
    f.add_argument("weights", help="a weights record (M, rp, k, hbox, xia, Z are read from it)")
    f.add_argument("box", help="A_M2_6a_*.json: its p is the centre of the parameter box")
    f.add_argument("stored", help="the stored lemma S run (rho, its weights, N) and flat estimate, scratch dump")
    f.add_argument("--out", default=None)
    f.add_argument("--tol", default="1e-6", help="relative agreement of Lambda with the stored run's (ball arithmetic of a box differs)")
    f.add_argument("--hbox", default=None, help="1e-6 (the record's) or 0, the centre only")
    f.add_argument("--mutate", default=None, choices=[None, "sign", "dropcep"])
    a = ap.parse_args()
    if a.cmd == "flat":
        return flat_cmd(a)
    if a.cmd == "cross":
        return cross_cmd(a)
    if a.cmd == "stored":
        return stored_cmd(a)
    if a.cmd == "invtest":
        return invtest_cmd(a)
    if a.cmd == "rho":
        return rho_cmd(a)
    if a.cmd == "start":
        return start_cmd(a)
    return 2


if __name__ == "__main__":
    sys.exit(main())
