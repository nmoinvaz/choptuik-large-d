#!/usr/bin/env python3
"""conv.py: the echoing solution as a convergent power series at the center, all harmonics and powers solved together (#361).

In xi = x/sqrt(n), u = xi^2, with e = 1/n (variables: notes/CONVERGENT_SERIES.md):
    xi L y = c sigma + e c (xi sigma_xi + (eta - 1) sigma),   xi L sigma = c xi y_xi + c (eta - 1) y,   xi c_xi = c eta,   L = xi d_xi + omega d_theta
    eta (1 + 2 m e1) = P + e1 [eta (P - eta)]  at the power xi^(2m),   P = (y^2 + e sigma^2)/2,   e1 = e/(1 - e)
    y = sum_j D_j xi^(2j+1),  sigma = sum_j S_j xi^(2j+2),  c = sum_j G_j xi^(2j),  G_0 = 1  (the gauge; the period does not depend on it).
Unknowns: D_(j,mu) for j <= J and odd mu <= M, scaled by rho^j, and omega; D_(J+1) = 0; the phase is fixed by Re D_(0,1) = 0.
The light cone is at u = 1/n, so the series selects a solution only while 1/n is below its radius of convergence.

    conv.py zero NAME J RHO [M,M,...] --out=FILE [--csv=FILE]            from a stored zero (first1, first, second, third, fourth)
    conv.py go STATE M:J:RHO:D,... --out=PREFIX [--name=NAME --csv=FILE]  continue a state through (M, J, rho, D) steps
    conv.py check [--mutate=quasi|kinetic|jac]                 known zeros and the exact Jacobian; exit 1 when one fails"""
import os
import sys
import time

import numpy as np

W0 = 2 * np.pi / 1.64389375
ZEROS = {   # name: M, A, omega / W0, [(B_nu, C_nu)]: solver/proof/certify_M.py START, solver/proof/data/excited_echo_zeros_M3.csv
    "first1": (1, 2.5421480475, 0.7769940136, []),
    "first": (3, 2.7264758856199967, 1.0156030948470995, [(0.14441947847113112, 0.011087425888287268)]),
    "second": (3, 3.7705945805051283, 1.1285925044863989, [(0.28036654632493339, 0.01035351667408314)]),
    "third": (3, 4.3241997713042886, 1.1262555494684370, [(0.39059231255388427, 0.00925936150529627)]),
    "fourth": (3, 5.0036163536098381, 1.4036514920604870, [(0.40253518874339583, 0.00767167507625360)])}
DIRECT = {  # hp/data/delta_all.csv, kind direct, rounded to 15 digits
    "100": "1.74502648443282", "150": "1.71186702661391", "250": "1.68495520594156", "1000": "1.65424085414589", "2000": "1.64907431374529",
    "4000": "1.64648579420010", "10000": "1.64493098975030", "100000": "1.64399749514007"}
KNOWN = {("first1", 1): (2.5421480475, 0.7769940136), ("first", 3): (2.7264758856, 1.0156030948), ("first", 5): (2.7185791892, 0.9992284032),
         ("first", 7): (2.7192377412, 1.0000255632), ("second", 3): (3.7705945805, 1.1285925045), ("second", 5): (3.6619102406, 1.1029741827),
         ("second", 7): (3.6685430927, 1.0977175184), ("second", 9): (3.6686070589, 1.0989768110), ("third", 3): (4.3241997713, 1.1262555495),
         ("third", 7): (4.3591215184, 1.1855918358), ("fourth", 3): (5.0036163536, 1.4036514921), ("fourth", 7): (4.9352174079, 1.2669262207)}


class Conv:
    def __init__(s, M, J, rho, e=0.0, mutate=None):
        s.M, s.J, s.rho, s.e, s.mutate, s.L = M, J, rho, e, mutate, M + 1
        s.mu = np.arange(-s.L, s.L + 1); s.o, s.v = np.where(s.mu % 2 == 1)[0], np.where(s.mu % 2 == 0)[0]
        s.p = np.where(s.mu[s.o] > 0)[0]; s.q = len(s.o) - 1 - s.p      # rows of mu > 0 and of -mu among the odd harmonics
        s.K = len(s.p); s.n = 2 * s.K * (J + 1)
        k = s.mu[:, None] - s.mu[None, :]; s.idx = np.where(np.abs(k) <= s.L, k + s.L, 2 * s.L + 1)

    def unpack(s, x):
        z = x[:s.n].reshape(s.J + 1, s.K, 2); D = np.zeros((s.J + 2, 2 * s.L + 2), complex)
        D[:-1, s.o[s.p]] = z[..., 0] + 1j * z[..., 1]; D[:-1, s.o[s.q]] = z[..., 0] - 1j * z[..., 1]
        return D, x[s.n]

    def pack(s, P, w):
        x = np.empty(s.n + 1); x[:s.n:2], x[1:s.n:2], x[s.n] = P.real.ravel(), P.imag.ravel(), w
        return x

    def res(s, x, tangent=False):
        """the residual, and its exact Jacobian with tangent=True"""
        D, w = s.unpack(x); J, r, e, o, v = s.J, s.rho, s.e, s.o, s.v; e1 = e / (1 - e); N = 2 * s.L + 2; n = s.n + 1; T = tangent
        val = lambda: np.zeros((J + 2, N), complex); tan = lambda rows: np.zeros((J + 2, len(rows), n), complex) if T else None
        dD, S, dS, G, dG, C, dC, H, dH, P, dP = tan(o), val(), tan(o), val(), tan(v), val(), tan(v), val(), tan(v), val(), tan(v)
        G[0, s.L] = 1; imu = 1j * s.mu; R = np.zeros((J + 1, s.K), complex); Jm = np.zeros((n, n)) if T else None
        if T:
            for j in range(J + 1):
                c = 2 * (j * s.K + np.arange(s.K)); dD[j, s.p, c] = dD[j, s.q, c] = 1; dD[j, s.p, c + 1] = 1j; dD[j, s.q, c + 1] = -1j

        def mul(A, dA, ca, B, dB, cb, rows, la, k, wt):                 # sum over l in la of wt_l A_l B_(k - l)
            lb = k - la; tb = B[lb][:, s.idx[np.ix_(rows, ca)]] * wt[:, None, None]; out = np.einsum("lrc,lc->r", tb, A[la][:, ca]); d = None
            if T:
                ta = (A[la][:, s.idx[np.ix_(rows, cb)]] * wt[:, None, None])[::-1]; m = len(la); m1, m2 = la[0], lb[-1]
                d = tb.transpose(1, 0, 2).reshape(len(rows), -1) @ dA[m1:m1 + m].reshape(-1, n) + ta.transpose(1, 0, 2).reshape(len(rows), -1) @ dB[m2:m2 + m].reshape(-1, n)
            return out, d

        def order(m):                                                   # P, eta, c eta and c at xi^(2m)
            l = np.arange(m); a, da = mul(D, dD, o, D, dD, o, v, l, m - 1, np.full(m, r / 2))
            if m > 1 and e:
                l = np.arange(m - 1); b, db = mul(S, dS, o, S, dS, o, v, l, m - 2, np.full(m - 1, e * r * r / 2)); a = a + b; da = da + db if T else None
            P[m, v] = a; h, dh = a, da
            if T: dP[m] = da
            if m > 1 and e:
                l = np.arange(1, m); b, db = mul(H, dH, v, P - H, dP - dH if T else None, v, v, l, m, np.full(m - 1, e1)); h = h + b; dh = dh + db if T else None
            f = 1 / (1 + 2 * m * e1); H[m, v] = h * f
            if T: dH[m] = dh * f
            l = np.arange(m); a, da = mul(G, dG, v, H, dH, v, v, l, m, np.ones(m)); C[m, v] = a; G[m, v] = a / (2 * m)
            if T: dC[m] = da; dG[m] = da / (2 * m)

        for j in range(J + 1):
            if j: order(j)
            la = imu[o] * w + 2 * j + 1; t = la * D[j, o]; dt = None
            if T: dt = la[:, None] * dD[j]; dt[:, -1] += imu[o] * D[j, o]
            if j:
                l = np.arange(j); a, da = mul(S, dS, o, G, dG, v, o, l, j, (0.0 if s.mutate == "quasi" else 1.0) + e * (2.0 * l + 1)); t = t - a; dt = dt - da if T else None
                if e: a, da = mul(S, dS, o, C, dC, v, o, l, j, np.full(j, e)); t = t - a; dt = dt - da if T else None
            f = 1 / (1 + (0.0 if s.mutate == "kinetic" else e) * (2 * j + 1)); S[j, o] = t * f
            if T: dS[j] = dt * f
        order(J + 1)
        for j in range(J + 1):
            l = np.arange(1, j + 2); a, da = mul(D, dD, o, G, dG, v, o, l, j + 1, 2.0 * l)
            l = np.arange(j + 1); b, db = mul(D, dD, o, C, dC, v, o, l, j + 1, np.ones(j + 1)); a = a + b
            m = o[s.p]; la, lb = imu[m] * w + 2 * j + 1, imu[m] * w + 2 * j + 2; num = lb * S[j, m] - a[s.p] / r; R[j] = num / (la * lb)
            if T:
                dn = lb[:, None] * dS[j, s.p] - (da + db)[s.p] / r; dn[:, -1] += imu[m] * S[j, m]; dn = dn / (la * lb)[:, None]
                dn[:, -1] -= R[j] * imu[m] * (1 / la + 1 / lb); i = 2 * j * s.K + 2 * np.arange(s.K); Jm[i], Jm[i + 1] = dn.real, dn.imag
        f = s.pack(R, D[0, s.L + 1].real)
        s.S = S
        if not T: return f
        Jm[s.n, 0] = 0 if s.mutate == "jac" else 1
        return f, Jm

    def series_S(s, x):
        """the residual and the scaled coefficients of sigma"""
        f = s.res(x); return f, s.S

    def forward(s, A, w, H, grow=1e9):
        """a start from a zero: the formal series up to its smallest term"""
        P = np.zeros((s.J + 1, s.K), complex); P[0, 0] = -1j * A
        for i, (b, c) in enumerate(H): P[0, i + 1] = c - 1j * b
        P0 = np.abs(P[0]).max(); q = Conv(s.M, 0, s.rho, s.e); last = np.inf
        for j in range(s.J):
            t = Conv(s.M, j, s.rho, s.e); f = t.res(t.pack(P[:j + 1], w)); z = (f[:t.n:2] + 1j * f[1:t.n:2]).reshape(j + 1, -1)[j]; m = s.mu[s.o[s.p]]
            new = z * (2 * j + 1 + 1j * m * w) * (2 * j + 2 + 1j * m * w) * s.rho / (2 * (j + 1)); size = np.abs(new).max()
            if j > 3 and size > max(2 * last, 1e-3 * P0): break
            P[j + 1] = new; last = size
        return s.pack(P, w)

    def lift(s, t, x):
        """the state x of t on this truncation"""
        z = x[:t.n].reshape(t.J + 1, t.K, 2); a, b = min(s.J, t.J) + 1, min(s.K, t.K); P = np.zeros((s.J + 1, s.K), complex)
        P[:a, :b] = (z[:a, :b, 0] + 1j * z[:a, :b, 1]) * ((s.rho / t.rho) ** np.arange(a))[:, None]
        return s.pack(P, x[t.n])

    def newton(s, x, it=14, show=False):
        f, Jm = s.res(x, True); f0 = np.linalg.norm(f)
        for k in range(it):
            d = np.linalg.solve(Jm, -f); lam = 1.0
            while True:
                y = x + lam * d; g = np.linalg.norm(s.res(y))
                if g < (1 - 0.1 * lam) * f0 or lam < 1e-3: break
                lam /= 2
            step = np.abs(d).max(); floor = step < 1e-9
            if g < f0 or floor: x, f0 = y, g
            if show: print(f"    it {k}: |R| {f0:.1e}  step {step:.1e}  damping {lam:.2g}", flush=True)
            if floor or lam < 1e-3: break
            f, Jm = s.res(x, True)
        return x, f0, step

    def report(s, x):
        P = np.abs(s.unpack(x)[0][:-1, s.o[s.p]]); m = P.max(1); w = x[s.n]; k = s.J // 2; h = s.J - 1
        return dict(A=P[0, 0], w=w / W0, Delta=2 * np.pi / w, radius=s.rho * (m[k] / m[h]) ** (1 / (h - k)), tail_j=m[h] / m[0], tail_mu=P[:, -1].max() / m[0], ratios=P[0, 1:6] / P[0, 0])


def line(s, x, r, step, name=None, t0=None):
    q = s.report(x); k = KNOWN.get((name, s.M)) if not s.e else None; D = "inf" if not s.e else "%.10g" % (1 / s.e + 2)
    return (f"D {D} M {s.M} J {s.J} rho {s.rho}: |R| {r:.0e} step {step:.0e}  Delta {q['Delta']:.13f}  A {q['A']:.10f}  w/w0 {q['w']:.10f}  radius {q['radius']:.4f}  tail {q['tail_j']:.0e} {q['tail_mu']:.0e}"
            + (f"  minus known {q['A']-k[0]:+.0e} {q['w']-k[1]:+.0e}" if k else "") + (f"  {time.time()-t0:.0f} s" if t0 else ""))


def row(f, s, x, r, name):
    """one line of the table data/conv_solutions.csv"""
    q = s.report(x); D = "inf" if not s.e else "%.10g" % (1 / s.e + 2); ref = DIRECT.get(D) if name == "first" else None
    v = [name, D, s.M, s.J, s.rho, "%.0e" % r, "%.13f" % q["Delta"], "%.10f" % q["A"], "%.10f" % q["w"], "%.4f" % q["radius"], "%.0e" % q["tail_j"], ref or "", "%.1e" % (q["Delta"] - float(ref)) if ref else ""]
    new = not os.path.exists(f)
    with open(f, "a") as h: h.write(("solution,D,M,J,rho,residual,Delta,A,w_over_w0,radius_u,last_over_first_power,Delta_direct,difference\n" if new else "") + ",".join(map(str, v)) + "\n")


def save(f, s, x): np.savez(f, M=s.M, J=s.J, rho=s.rho, e=s.e, x=x)
def load(f): z = np.load(f); s = Conv(int(z["M"]), int(z["J"]), float(z["rho"]), float(z["e"])); return s, z["x"]


def check(mutate):
    bad = 0; rng = np.random.default_rng(1)
    for e in (0.0, 0.01):                                               # the Jacobian against central differences
        s = Conv(5, 6, 0.05, e, mutate if mutate == "jac" else None); x = np.concatenate([rng.normal(size=s.n) * 0.3, [3.8]]); f, Jm = s.res(x, True); h = 1e-5
        num = np.array([(s.res(x + h * v) - s.res(x - h * v)) / (2 * h) for v in np.eye(s.n + 1)]).T; d = np.abs(num - Jm).max(); ok = d < 1e-7; bad += not ok
        print(("ok  " if ok else "FAIL"), f"Jacobian at 1/n = {e}: largest difference from central differences {d:.1e}")
    for name, J, rho, D, want, tol in (("first1", 34, 0.1, None, KNOWN["first1", 1][1], 1e-9), ("second", 50, 0.045, None, KNOWN["second", 3][1], 3e-9)):
        M, A, w, H = ZEROS[name]; s = Conv(M, J, rho, 0.0, mutate if mutate == "quasi" else None); x, r, st = s.newton(s.forward(A, w * W0, H)); d = x[s.n] / W0 - want; ok = r < 1e-9 and abs(d) < tol; bad += not ok
        print(("ok  " if ok else "FAIL"), f"{name}, M {M}: |R| {r:.0e}, omega minus the stored zero's {d:+.1e}")
    s = Conv(3, 30, 0.06); M, A, w, H = ZEROS["first"]; x = s.newton(s.forward(A, w * W0, H))[0]
    for M, J, e in ((9, 32, 0.0), (11, 34, 1 / 998)): t = Conv(M, J, 0.05, e, mutate if mutate == "kinetic" else None); x, r, st = t.newton(t.lift(s, x)); s = t
    d = 2 * np.pi / x[s.n] - 1.654240854145891716; ok = r < 1e-9 and abs(d) < 1e-7; bad += not ok       # hp/data/delta_all.csv
    print(("ok  " if ok else "FAIL"), f"D 1000: Delta minus the direct solve at D 1000 {d:+.1e}")
    return bad


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--"))
    if a[0] == "check": bad = check(kw.get("mutate")); print("PASS" if not bad else f"{bad} FAILED"); sys.exit(1 if bad else 0)
    inv = lambda d: 0.0 if d == "inf" else 1 / (float(d) - 2)
    if a[0] == "zero":
        M0, A, w, H = ZEROS[a[1]]; J, rho = int(a[2]), float(a[3]); s = Conv(M0, J, rho); x = s.forward(A, w * W0, H); Ms = [M0] + [int(v) for v in a[4].split(",")] if len(a) > 4 else [M0]
        for M in Ms:
            t = Conv(M, J, rho); x = t.lift(s, x); s = t; t0 = time.time(); x, r, st = s.newton(x); print(a[1], line(s, x, r, st, a[1], t0), flush=True)
            if r > 1e-8: sys.exit(1)
            if "csv" in kw: row(kw["csv"], s, x, r, a[1])
        if "out" in kw: save(kw["out"], s, x)
    elif a[0] == "go":
        s, x = load(a[1])
        for v in a[2].split(","):
            M, J, rho, D = v.split(":"); t = Conv(int(M), int(J), float(rho), inv(D)); x = t.lift(s, x); s = t; t0 = time.time(); x, r, st = s.newton(x); print(line(s, x, r, st, kw.get("name"), t0), flush=True)
            if r > 1e-8: sys.exit(1)
            if "csv" in kw: row(kw["csv"], s, x, r, kw["name"])
            save(f"{kw['out']}_{M}_{J}_{D}.npz", s, x)
