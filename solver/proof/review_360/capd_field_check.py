#!/usr/bin/env python3
"""Review of capd_flow's vector field (#360, item 1). Two evaluations of the M-harmonic system in (P, V, c, w) and
tau = log u, compared at random points on the ray and the arc.

    python3 capd_field_check.py [--M=7,5] [--points=20] [--kv=0.125] [--kc=128] [--mutate=none|sign|eps|halfsq|cdelta]

side A (`derived`): written from proof/A_lemmas_M.md section 1 by hand, harmonics in dictionaries, products as sums
    over the pairs of labels that add up to the result's label,
        Q = V + (1 + s) P,  W = V + [c Q],  E = [P P] / 2,  G = -(2 + s) Q - (1 + s) W + [[C E] P],  C = 1 + c,
        P' = W / (2z),  V' = (W + [c W]) / (2 z^2) + G / (2z),  C' = [C E] / 2,   ' = d/dz,
    and z d/dz = -d/dtau gives dP/dtau = -W/2, dV/dtau = -(u (W + [c W]) + G)/2, dc/dtau = -z [C E] / 2.
side B (`transcribed`): capd_flow.cpp lines 112-224 (conv, evenOdd, evenEven, halfSquare, brackets, emit, rayVF, arcVF)
    copied statement by statement into mpmath, with its index arithmetic, its scaling by KV and KC and its path factors.
    This is a transcription of the C++, not the C++ itself: CAPD is not built here, so nothing below tests that the
    compiler or CAPD's autodiff reads the C++ the way this file does.
Exit 0 if every component at every point agrees to 1e-40 relative to the point's largest component, 3 otherwise.
--mutate acts on side B: sign (the sign of [[C E] P]), eps (the 2 of -(2 + s) Q becomes 2.000001), halfsq (mu = mu' uses
the full product, not half), cdelta (C = c, the 1 of C = 1 + c dropped). Each must exit 3.
"""
import random
import sys

import mpmath as mp

BAR = mp.mpf(10) ** -40


def opt(k, d=None):
    for a in sys.argv[1:]:
        if a.startswith(f"--{k}="):
            return a.split("=", 1)[1]
    return d


# ------------------------------------------------------------------------------------------------ side A
def derived(M, u, dtau, P, V, c, w):
    """d(P, V, c)/ds as dicts, from the (P, V, c) equations of section 1; dtau = d tau / ds"""
    odd, even = range(-M, M + 1, 2), range(-M - 1, M + 2, 2)
    z = 1 / u
    s = {m: 1j * m * w for m in odd}

    def bracket_eo(X, Y):                                    # [X Y]_mu, X on even labels, Y on odd labels
        return {m: sum(X[n] * Y[m - n] for n in even if m - n in Y) for m in odd}
    Q = {m: V[m] + (1 + s[m]) * P[m] for m in odd}
    W = {m: V[m] + t for m, t in bracket_eo(c, Q).items()}
    cW = bracket_eo(c, W)
    C = {n: c[n] + (1 if n == 0 else 0) for n in even}
    E = {n: sum(P[a] * P[n - a] for a in odd if n - a in P) / 2 for n in even}
    CE = {n: sum(C[a] * E[n - a] for a in even if n - a in E) for n in even}
    CEP = bracket_eo(CE, P)
    G = {m: -(2 + s[m]) * Q[m] - (1 + s[m]) * W[m] + CEP[m] for m in odd}
    dP = {m: -dtau * W[m] / 2 for m in odd}
    dV = {m: -dtau * (u * (W[m] + cW[m]) + G[m]) / 2 for m in odd}
    dc = {n: -dtau * z * CE[n] / 2 for n in even}
    return dP, dV, dc


# ------------------------------------------------------------------------------------------------ side B
class B:
    def __init__(self, M, kv, kc, sign=1, two=2, mut=None):
        self.M, self.NO, self.NE = M, M + 1, M + 2
        self.NC = 2 * self.NO + self.NE
        self.KV, self.KC, self.sign, self.two, self.mut = kv, kc, sign, two, mut

    def harmO(self, a):
        return 2 * a - self.M

    def harmE(self, b):
        return 2 * b - (self.M + 1)

    def conv(self, X, Y, yOdd, target):
        acc, anyv = None, False
        for b in range(self.NE):
            k = target - self.harmE(b)
            j = k + self.M if yOdd else k + self.M + 1
            if j < 0 or j > 2 * ((self.NO if yOdd else self.NE) - 1):
                continue
            t = X[b] * Y[j // 2]
            acc = acc + t if anyv else t
            anyv = True
        return acc

    def evenOdd(self, X, Y):
        return [self.conv(X, Y, True, self.harmO(a)) for a in range(self.NO)]

    def evenEven(self, X, Y):
        return [self.conv(X, Y, False, self.harmE(b)) for b in range(self.NE)]

    def halfSquare(self, P):
        r = []
        for b in range(self.NE):
            nu, acc = self.harmE(b), None
            for a in range(self.NO):
                mu = self.harmO(a)
                mv = nu - mu
                if mv < mu or mv > self.M:
                    continue
                x, y = P[a], P[(mv + self.M) // 2]
                if mu == mv:
                    t = x * x if self.mut == "halfsq" else mp.mpc((x.real ** 2 - x.imag ** 2) * 0.5, x.real * x.imag)
                else:
                    t = x * y
                acc = acc + t if acc is not None else t
            r.append(acc)
        return r

    def brackets(self, y, w_ignored=None):
        NO, NE, NC = self.NO, self.NE, self.NC
        P = [mp.mpc(y[2 * a], y[2 * a + 1]) for a in range(NO)]
        V = [mp.mpc(y[2 * (NO + a)], y[2 * (NO + a) + 1]) / self.KV for a in range(NO)]
        c = [mp.mpc(y[2 * (2 * NO + b)], y[2 * (2 * NO + b) + 1]) / self.KC for b in range(NE)]
        w = y[2 * NC]
        mw = [w * self.harmO(a) for a in range(NO)]
        Q = [mp.mpc(V[a].real + P[a].real - mw[a] * P[a].imag, V[a].imag + P[a].imag + mw[a] * P[a].real)
             for a in range(NO)]
        W = self.evenOdd(c, Q)
        W = [W[a] + V[a] for a in range(NO)]
        WcW = self.evenOdd(c, W)
        WcW = [WcW[a] + W[a] for a in range(NO)]
        E = self.halfSquare(P)
        CE = self.evenEven(c, E)
        if self.mut == "cdelta":
            CE = [CE[b] for b in range(NE)]
        else:
            CE = [CE[b] + E[b] for b in range(NE)]
        G = self.evenOdd(CE, P)
        sgn = self.sign
        for a in range(NO):
            qw = Q[a] + W[a]
            t = G[a] * sgn
            G[a] = mp.mpc(t.real - self.two * Q[a].real - W[a].real + mw[a] * qw.imag,
                          t.imag - self.two * Q[a].imag - W[a].imag - mw[a] * qw.real)
        return W, WcW, G, CE

    def emit(self, W, WcW, G, CE, dtauReal, dtau, dtu, dtz):
        NO, NE, NC = self.NO, self.NE, self.NC
        out = [mp.mpf(0)] * (2 * NC + 1)

        def mul(x):
            return mp.mpc(x.real * dtau, x.imag * dtau) if dtauReal else mp.mpc(-(x.imag * dtau), x.real * dtau)

        def put(k, x, kappa):
            out[2 * k] = x.real * (-0.5 * kappa)
            out[2 * k + 1] = x.imag * (-0.5 * kappa)
        for a in range(NO):
            put(a, mul(W[a]), 1)
        for a in range(NO):
            put(NO + a, WcW[a] * dtu + mul(G[a]), self.KV)
        for b in range(NE):
            put(2 * NO + b, CE[b] * dtz, self.KC)
        return out

    def ray(self, s, y, p):
        W, WcW, G, CE = self.brackets(y)
        dr = p[4] - p[3]
        r = p[3] + dr * s
        dtau = dr / r
        dz = dtau / r
        return self.emit(W, WcW, G, CE, True, dtau, mp.mpc(dr * p[0], -(dr * p[1])), mp.mpc(dz * p[0], dz * p[1]))

    def arc(self, s, y, p):
        W, WcW, G, CE = self.brackets(y)
        th = p[2] * (1 - s)
        co, si = mp.cos(th), mp.sin(th)
        a, b = p[2] * p[5], p[2] * p[8]
        return self.emit(W, WcW, G, CE, False, p[2], mp.mpc(a * si, a * co), mp.mpc(-(b * si), b * co))


def main():
    mp.mp.dps = 80
    Ms = [int(v) for v in opt("M", "7,5").split(",")]
    npts = int(opt("points", "20"))
    kv, kc = mp.mpf(opt("kv", "0.125")), mp.mpf(opt("kc", "128"))
    mut = opt("mutate", "none")
    rng = random.Random(360)
    phi0 = 10 * mp.pi / 16
    ok = True
    for M in Ms:
        sign = -1 if mut == "sign" else 1
        two = mp.mpf("2.000001") if mut == "eps" else 2
        b = B(M, kv, kc, sign, two, mut)
        NC, NO, NE = b.NC, b.NO, b.NE
        worst = mp.mpf(0)
        for n in range(npts):
            ray = n % 2 == 0
            ra, rb, rho = mp.mpf(4000000) / 11881, mp.mpf(400) / 9, mp.mpf(400) / 9
            s = mp.mpf(rng.randint(1, 1023)) / 1024
            y = [mp.mpf(rng.uniform(-1, 1)) / (1, 10, 100, 1000)[rng.randint(0, 3)] for _ in range(2 * NC)]
            y += [mp.mpf(rng.uniform(3.7, 3.9))]
            for k in range(NO, 2 * NO):                       # V and c carry the integrator's scales
                y[2 * k] *= kv
                y[2 * k + 1] *= kv
            for k in range(2 * NO, NC):
                y[2 * k] *= kc
                y[2 * k + 1] *= kc
            p = [mp.cos(phi0), mp.sin(phi0), phi0, ra, rb, rho, sign, two, 1 / rho]
            if ray:
                r = ra + (rb - ra) * s
                u, dtau = r * mp.expj(-phi0), (rb - ra) / r
                got = b.ray(s, y, p)
            else:
                u, dtau = rho * mp.expj(-phi0 * (1 - s)), 1j * phi0
                got = b.arc(s, y, p)
            z = [mp.mpc(y[2 * k], y[2 * k + 1]) for k in range(NC)]
            odd, even = list(range(-M, M + 1, 2)), list(range(-M - 1, M + 2, 2))
            P = dict(zip(odd, z[:NO]))
            V = dict(zip(odd, [v / kv for v in z[NO:2 * NO]]))
            c = dict(zip(even, [v / kc for v in z[2 * NO:]]))
            dP, dV, dc = derived(M, u, dtau, P, V, c, y[-1])
            ref = [v for v in dP.values()] + [kv * v for v in dV.values()] + [kc * v for v in dc.values()]
            size = max(abs(v) for v in ref)
            for k, v in enumerate(ref):
                d = abs(mp.mpc(got[2 * k], got[2 * k + 1]) - v) / size
                worst = max(worst, d)
            worst = max(worst, abs(got[2 * NC]))
        good = worst < BAR
        ok = ok and good
        print(f"M = {M}: {npts} points ({npts // 2} ray, {npts - npts // 2} arc), {2 * NC + 1} components each: "
              f"largest relative difference {mp.nstr(worst, 3)} ({'agree' if good else 'DIFFER'})")
    print(f"CAPD FIELD, derived vs transcribed{'' if mut == 'none' else ' [mutation ' + mut + ']'}: "
          f"{'PASS' if ok else 'FAIL'}")
    return 0 if ok else 3


if __name__ == "__main__":
    sys.exit(main())
