#!/usr/bin/env python3
"""Independent check of an RT state (#1328). Shares no code with solver/rt/ (mpmath only).

    rt_indep.py STATE.rts [--dps=45] [--kc=70] [--ks=70] [--kt=80] [--mutate=NAME] [--json=OUT]

Reads the state (unknown layout of solver/rt/rt_shoot.py: d_i(t,0) i=2,3,4; per node w, s2, d2, s3, d3, s4, d4; then
omega_2^+, omega_2^-, omega_3^-, omega_4^- at xi = 1; mu), with the two parts summed exactly. From my own first-order
system in xi (notes in step1_derivation.md) it builds
  - the centre series from d_i(t,0), evaluated at the first node,
  - the cone series from the four functions at xi = 1, evaluated at the last node,
  - the Taylor series of the system about every node, evaluated at the next node,
and prints the largest difference of each against the state's field values. Then, at every node, the constraints
Om2#^+-, the tau-relation of E and C of the solver (not imposed by it), from the state and my xi-derivatives.

omega_4 of the state is scaled by KK = sqrt(n/2) to my normalization (n = D - 2); --mutate=kk1 uses KK = 1.
Time grid: M points t_j = 2 pi j / M, tau-derivative by Fourier collocation (periodic fields without the Nyquist mode,
omega_4 antiperiodic with wave numbers k + 1/2).
Mutations (each must make the residuals large): kk1, nolin (drops the linear term of G_4), dtau (derivative sign flipped
in the xi = 0 start), mu (mu * (1 + 1e-6)), shift (state read one grid point late).
"""
import json
import struct
import sys

import gmpy2
import numpy as np

opt = {a[2:].split("=")[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
pos = [a for a in sys.argv[1:] if not a.startswith("--")]
gmpy2.get_context().precision = int(int(opt.get("dps", 45)) * 3.33) + 30
KC, KS, KT, KP = int(opt.get("kc", 70)), int(opt.get("ks", 70)), int(opt.get("kt", 80)), int(opt.get("kp", 100))
MUT = opt.get("mutate", "")
mpf = gmpy2.mpfr


def nstr(x, d=3):
    return format(x, f'.{d - 1}e')


mp = gmpy2


def read_state(path):
    head = {}
    rows = []
    with open(path) as f:
        assert f.readline().strip() == "rtshoot 1"
        for line in f:
            w = line.split()
            if w[0] == "n":
                break
            head[w[0]] = w[1:]
        for line in f:
            rows.append([mpf(struct.unpack(">d", bytes.fromhex(v))[0]) for v in line.split()])
    z = [sum(r, mpf(0)) for r in rows]
    return float(head["D"][0]), int(head["M"][0]), [float(x) for x in head["nodes"]], z


def dmat(N, anti):
    """Fourier collocation derivative on t_j = 2 pi j / N: periodic (Nyquist mode dropped) or antiperiodic"""
    ks = [mpf(k) + (mpf(1) / 2 if anti else 0) for k in range(-N // 2 + (0 if anti else 1), N // 2 + (0 if anti else 0))]
    g = {}
    for m in range(-(N - 1), N):
        ang = 2 * gmpy2.const_pi() * m / N
        g[m] = -sum(k * mp.sin(k * ang) for k in ks) / N
    D = np.empty((N, N), dtype=object)
    for j in range(N):
        for l in range(N):
            D[j, l] = g[j - l]
    return D


def vec(lst):
    a = np.empty(len(lst), dtype=object)
    a[:] = lst
    return a


def zeros(N):
    return vec([mpf(0)] * N)


def main():
    path = pos[0]
    D, M, nodes, z = read_state(path)
    Dstr = open(path).readlines()[1].split()[1]
    dline = open(path).readlines()[1].split()
    Dm = mpf(float(dline[1])) + mpf(float(dline[2]))
    n = Dm - 2
    kk = mp.sqrt(n / 2) if MUT != "kk1" else mpf(1)
    nn = len(nodes)
    assert len(z) == 3 * M + 7 * M * nn + 4 * M + 1, (len(z), M, nn)
    mu = z[-1] * (1 + mpf("1e-6") if MUT == "mu" else 1)
    print(f"{path}: D {Dstr} M {M} nodes {nodes} mu {nstr(mu, 20)} dps {int(opt.get('dps', 45))} mutate '{MUT}'", flush=True)
    Dp, Da = dmat(M, False), dmat(M, True)
    sh = 1 if MUT == "shift" else 0

    def blk(a, scale=1):
        v = z[a * M:(a + 1) * M]
        if sh:
            v = v[sh:] + v[:sh]
        return vec([x * scale for x in v])

    def dt(v, anti):
        return (Da if anti else Dp).dot(v)

    # fields: 0 w, 1 s2, 2 d2, 3 s3, 4 d3, 5 s4, 6 d4 ; anti for 5, 6
    ANTI = [False, False, False, False, False, True, True]
    cen = [blk(0), blk(1), blk(2, kk)]
    node_f = []
    for q in range(nn):
        base = 3 + 7 * q
        node_f.append([blk(base + i, kk if i >= 5 else 1) for i in range(7)])
    base = 3 + 7 * nn
    cone = [blk(base), blk(base + 1), blk(base + 2), blk(base + 3, kk)]  # w2+, w2-, w3-, w4-

    # Delta = 2K, K = 2 pi mu - int_0^{2 pi} omega_3^-(t, 0) dt (RT eq. 15b), omega_3^- = -omega_3^+ at xi = 0 by parity
    w3m = [-cen[1][j] / 2 for j in range(M)]
    Kpap = 2 * gmpy2.const_pi() * mu - 2 * gmpy2.const_pi() * sum(w3m, mpf(0)) / M
    solver_form = 4 * gmpy2.const_pi() * mu + 2 * gmpy2.const_pi() * sum(cen[1], mpf(0)) / M
    print("Delta = 2K from the paper's K:", nstr(2 * Kpap, 28), " solver's 4 pi mu + 2 pi <d3>:", nstr(solver_form, 28),
          " diff", nstr(abs(2 * Kpap - solver_form), 3), flush=True)
    # D^- = -d/dt at xi = 1 as well, so omega_3^-(t, 1) = mu - d_t zeta(t, 1) and K = 2 pi mu - int omega_3^-(t, 1) dt from the cone data
    _bn = 3 + 7 * nn
    w3m_cone = z[(_bn + 2) * M:(_bn + 3) * M]
    Kcone = 2 * gmpy2.const_pi() * mu - 2 * gmpy2.const_pi() * sum(w3m_cone, mpf(0)) / M
    out_delta = {"centre": nstr(2 * Kpap, 28), "cone": nstr(2 * Kcone, 28), "diff": nstr(abs(2 * Kcone - 2 * Kpap), 3)}
    print("Delta = 2K from the cone data omega_3^-(t, 1):", nstr(2 * Kcone, 28), " minus the centre's:", nstr(2 * Kcone - 2 * Kpap, 3), flush=True)

    def mul(*a):
        r = a[0]
        for b in a[1:]:
            r = r * b
        return r

    def conv(A, B, k, lo=0):
        """sum_{j=lo}^{k-lo} A_j B_{k-j}, pointwise"""
        r = zeros(M)
        for j in range(lo, k - lo + 1):
            if A[j] is not None and B[k - j] is not None:
                r = r + A[j] * B[k - j]
        return r

    Z = zeros(M)

    # ---------------- centre series ----------------
    def centre(d0, kc):
        d = {0: [x for x in d0]}
        S = {}
        E = {0: mu}
        w = {}
        sgn = -1 if MUT == "dtau" else 1
        for m in range(0, kc, 2):
            def get(dct, i, k):
                return dct[i].get(k, Z) if isinstance(dct[i], dict) else Z
            S2 = lambda k: S[2].get(k, Z)
            S3 = lambda k: S[3].get(k, Z)
            S4 = lambda k: S[4].get(k, Z)
            # sums over odd j,k-j for odd-odd products of order m, even-even likewise
            def oo(f, g_):
                r = zeros(M)
                for j in range(1, m, 2):
                    r = r + f(j) * g_(m - j)
                return r
            def ee(f, g_):
                r = zeros(M)
                for j in range(0, m + 1, 2):
                    r = r + f(j) * g_(m - j)
                return r
            if m == 0:
                S[2], S[3], S[4] = {}, {}, {}
                d[2] = {0: d0[0]}
                d[3] = {0: d0[1]}
                d[4] = {0: d0[2]}
            e0 = zeros(M)
            for j in range(1, m, 2):
                e0 = e0 + (S2(j) - S3(j)) * E[m + 1 - j]
            e0 = e0 / (2 * mu * (m + 2))
            wf = lambda k: w.get(k, Z)
            vv = lambda k: wf(k) - S2(k)
            dd = lambda i: (lambda k: d[i].get(k, Z))
            q_vv = oo(vv, vv)
            q_ss = oo(S2, S2)
            q_d2d2 = ee(dd(2), dd(2))
            q_s4s4 = oo(S4, S4)
            q_d4d4 = ee(dd(4), dd(4))
            q_s4s2 = oo(S4, S2)
            q_d4d2 = ee(dd(4), dd(2))
            quad2 = -(((n - 1) * q_vv - n * (q_ss - q_d2d2)) / 4)
            quad3 = (n * (n - 1) / 2) * (-(q_ss - q_d2d2) / 4 + q_vv / 4) + (q_s4s4 - q_d4d4) / 4
            quad4 = (n / 4) * (q_s4s2 - q_d4d2)
            al, be = (m + 3) / mpf(m + 2), 1 / mpf(m + 2)
            rhs = [sgn * dt(d[i][m], i == 4) + mu * (1 + m) * d[i][m] for i in (2, 3, 4)]
            # G_rest
            gr2 = -mu * (n - 1) * 2 * e0 + quad2
            gr3 = (n * (n - 1) / 2) * mu * 2 * e0 + quad3
            gr4 = quad4
            r2, r3, r4 = rhs[0] + 2 * gr2, rhs[1] + 2 * gr3, rhs[2] + 2 * gr4
            # unknown X2, X3: mu(m+1) X2 + 2 mu [(n-1)(al X2 - be X3) + X2] = r2 ; mu(m+1) X3 - n(n-1) mu (al X2 - be X3) = r3
            a11 = mu * (m + 1) + 2 * mu * ((n - 1) * al + 1)
            a12 = -2 * mu * (n - 1) * be
            a21 = -n * (n - 1) * mu * al
            a22 = mu * (m + 1) + n * (n - 1) * mu * be
            det = a11 * a22 - a12 * a21
            X2 = (a22 * r2 - a12 * r3) / det
            X3 = (a11 * r3 - a21 * r2) / det
            lin4 = 2 * (n * mu / 2) if MUT != "nolin" else 0
            X4 = r4 / (mu * (m + 1) + lin4)
            S[2][m + 1], S[3][m + 1], S[4][m + 1] = X2, X3, X4
            E[m + 2] = e0 + (X2 - X3) / (2 * (m + 2))
            w[m + 1] = al * X2 - be * X3 + 2 * e0
            for i, X in ((2, X2), (3, X3), (4, X4)):
                d[i][m + 2] = X + sgn * dt(X, i == 4) / (mu * (m + 2))
        return S, d, E, w

    def horner_eval(dct, x, order):
        r = zeros(M)
        for k in range(order, -1, -1):
            r = r * x + dct.get(k, Z)
        return r

    def fields_from_centre(S, d, E, w, x, order):
        return [horner_eval(w, x, order), horner_eval(S[2], x, order), horner_eval(d[2], x, order),
                horner_eval(S[3], x, order), horner_eval(d[3], x, order), horner_eval(S[4], x, order),
                horner_eval(d[4], x, order)], horner_eval(E, x, order)

    out = {"D": Dstr, "M": M, "nodes": nodes, "mutate": MUT}
    ncomp = ["w", "s2", "d2", "s3", "d3", "s4", "d4"]

    def cmp(mine, ref):
        return [nstr(max(abs(a - b) for a, b in zip(mi, re)), 3) for mi, re in zip(mine, ref)]

    def cmpmax(mine, ref):
        return max(max(abs(a - b) for a, b in zip(mi, re)) for mi, re in zip(mine, ref))

    # planted check of my own Frobenius recursion at order 1 against the closed forms of step1_derivation.md
    if not MUT:
        tj = [2 * gmpy2.const_pi() * j / M for j in range(M)]
        g = vec([mpf("0.37") + mpf("0.1") * mp.cos(t) for t in tj])
        gt = vec([-mpf("0.1") * mp.sin(t) for t in tj])
        h = vec([mpf("0.21") * mp.cos(t / 2) + mpf("0.05") * mp.cos(3 * t / 2) for t in tj])
        ht = vec([-mpf("0.105") * mp.sin(t / 2) - mpf("0.075") * mp.sin(3 * t / 2) for t in tj])
        Sp, dp, Ep, wp = centre([g, g, h], 2)
        cf = {
            "w": -(n * n * g * g + n * g * g - 2 * h * h) / (4 * mu * n * (n + 1)),
            "S3": (mu * (n + 1) * g + (n + 1) * gt - h * h) / (mu * (n + 1)),
            "S4": (mu * h - n * h * g / 2 + ht) / (mu * (n + 1)),
            "S2": (2 * mu * n * n * g + 2 * mu * n * g - n * n * g * g + 2 * n * n * gt - 2 * n * h * h - n * g * g
                   + 2 * n * gt + 2 * h * h) / (6 * mu * n * (n + 1)),
        }
        mine = {"w": wp[1], "S3": Sp[3][1], "S4": Sp[4][1], "S2": Sp[2][1]}
        out["planted_frobenius_order1"] = {k: nstr(max(abs(a - b) for a, b in zip(mine[k], cf[k])), 3) for k in cf}
        print("planted Frobenius order 1, max |mine - closed form|:", out["planted_frobenius_order1"], flush=True)

    # ---------------- centre -> first node ----------------
    S, d, E, w = centre(cen, KC)
    f0, E0 = fields_from_centre(S, d, E, w, mpf(nodes[0]), KC)
    out["centre_to_node0"] = cmp(f0, node_f[0])
    print("centre series at xi =", nodes[0], "vs state, per field", ncomp, out["centre_to_node0"], flush=True)
    out["d3_minus_d2_at_centre"] = nstr(max(abs(a - b) for a, b in zip(cen[0], cen[1])), 3)
    print("max |d3(t,0) - d2(t,0)| =", out["d3_minus_d2_at_centre"], flush=True)

    # ---------------- first-order system pieces at a node ----------------
    def Gfun(xi, f, Ev):
        wv, s2, d2, s3, d3, s4, d4 = f
        a2p, a2m = (s2 + d2) / 2, (s2 - d2) / 2
        a4p, a4m = (s4 + d4) / 2, (s4 - d4) / 2
        G2 = -mu * ((n - 1) * wv + s2) - (xi / 4) * ((n - 1) * (wv - s2) ** 2 - 4 * n * a2p * a2m)
        G3 = (n * (n - 1) / 2) * (mu * wv - xi * a2p * a2m + (xi / 4) * (wv - s2) ** 2) + xi * a4p * a4m
        G4 = -(n * mu / 2) * s4 + (n * xi / 2) * (a4p * a2m + a4m * a2p)
        return G2, G3, G4

    def xi_derivs(xi, f, Ev):
        """d_xi of S_2,3,4 and d_2,3,4 and E from my system"""
        wv, s2, d2, s3, d3, s4, d4 = f
        G = Gfun(xi, f, Ev)
        res = {}
        for i, (S_, d_, Gi) in enumerate(((s2, d2, G[0]), (s3, d3, G[1]), (s4, d4, G[2]))):
            anti = i == 2
            a = (dt(d_, anti) + mu * d_) / mu + 2 * Gi / (mu * xi)
            b = -(dt(S_, anti) + mu * S_) / mu
            res[("S", i)] = (a - xi * b) / (1 - xi * xi)
            res[("d", i)] = (xi * a - b) / (1 - xi * xi)
        res["E"] = (s2 - s3) * Ev / (2 * mu)
        return res

    def Efrom(xi, f):
        return mu + xi * (f[0] - f[1]) / 2

    # ---------------- cone series ----------------
    def op_solve(Dm, shift, diag, rhs):
        """solve (Dm + shift + diag(diag)) x = rhs by Gaussian elimination with partial pivoting"""
        A = np.empty((M, M + 1), dtype=object)
        A[:, :M] = Dm
        for j in range(M):
            A[j, j] = A[j, j] + shift + diag[j]
            A[j, M] = rhs[j]
        for c_ in range(M):
            p = max(range(c_, M), key=lambda r_: abs(A[r_, c_]))
            if p != c_:
                A[[c_, p]] = A[[p, c_]]
            f_ = A[c_ + 1:, c_] / A[c_, c_]
            A[c_ + 1:, c_:] = A[c_ + 1:, c_:] - np.outer(f_, A[c_, c_:])
        x = zeros(M)
        for r_ in range(M - 1, -1, -1):
            x[r_] = (A[r_, M] - A[r_, r_ + 1:M].dot(x[r_ + 1:])) / A[r_, r_]
        return x

    def cone_series(ks):
        a2_0, m2_0, m3_0, m4_0 = cone
        mm = {2: {0: m2_0}, 3: {0: m3_0}, 4: {0: m4_0}}
        pp = {2: {}, 3: {}, 4: {}}
        Ek, v, Sd, wk = {}, {}, {2: {}, 3: {}, 4: {}}, {}
        lastf = node_f[-1]
        S2m = a2_0 + m2_0
        c = mu * n * S2m - n * a2_0 * m2_0 - (dt(a2_0, False) + mu * a2_0)
        xl = mpf(nodes[-1])
        v0 = []
        for j in range(M):
            disc = mp.sqrt(4 * mu * mu - 4 * c[j] / (n - 1))
            r1, r2 = -2 * mu + disc, -2 * mu - disc
            tgt = 2 * (Efrom(xl, [lastf[i][j] for i in range(7)]) - mu) / xl
            v0.append(r1 if abs(r1 - tgt) < abs(r2 - tgt) else r2)
        v[0] = vec(v0)
        Ek[0] = mu + v[0] / 2
        accA, accS4, accW, accE = zeros(M), zeros(M), zeros(M), zeros(M)
        for k in range(0, ks + 1):
            if k > 0:
                acc = zeros(M)
                for j in range(k):
                    acc = acc + (Sd[2][j] - Sd[3][j]) * Ek[k - 1 - j]
                Ek[k] = -acc / (2 * mu * k)
                v[k] = 2 * (accE + Ek[k])
            else:
                accE = zeros(M)
            vvk = sum((v[j] * v[k - j] for j in range(k + 1)), zeros(M))
            b2_0 = mm[2][0]
            if k == 0:
                pp[2][0] = a2_0
            else:
                a2b2 = sum((pp[2][j] * mm[2][k - j] for j in range(k)), zeros(M))
                H2 = -mu * (n * mm[2][k] + (n - 1) * v[k] + accA) - (n - 1) / 4 * vvk + n * a2b2
                pp[2][k] = op_solve(Dp, mu * (1 + k - n), n * b2_0, -H2)
            S2k = pp[2][k] + mm[2][k]
            a4b2 = sum((pp[4][j] * mm[2][k - j] for j in range(k)), zeros(M))
            b4a2 = sum((mm[4][k - j] * pp[2][j] for j in range(k + 1)), zeros(M))
            H4r = -(n * mu / 2) * (mm[4][k] + accS4) + (n / 2) * (a4b2 + b4a2)
            lin = (n * mu / 2) if MUT != "nolin" else 0
            pp[4][k] = op_solve(Da, mu * (1 + k) - lin, n / 2 * b2_0, -H4r)
            S4k = pp[4][k] + mm[4][k]
            a2b2f = sum((pp[2][j] * mm[2][k - j] for j in range(k + 1)), zeros(M))
            a4b4f = sum((pp[4][j] * mm[4][k - j] for j in range(k + 1)), zeros(M))
            H3 = (n * (n - 1) / 2) * (mu * (accW + S2k + v[k]) - a2b2f + vvk / 4) + a4b4f
            pp[3][k] = op_solve(Dp, mu * (1 + k), zeros(M), -H3)
            S3k = pp[3][k] + mm[3][k]
            Sd[2][k], Sd[3][k], Sd[4][k] = S2k, S3k, S4k
            wk[k] = S2k + v[k]
            a4b2f = a4b2 + pp[4][k] * mm[2][0]
            accA = accA + n * S2k + (n - 1) * v[k]
            accS4 = accS4 + S4k
            accW = accW + wk[k]
            accE = accE + (Ek[k] - (mu if k == 0 else 0)) if k > 0 else (Ek[0] - mu)
            H2f = -mu * accA - (n - 1) / 4 * vvk + n * a2b2f
            H4f = -(n * mu / 2) * accS4 + (n / 2) * (a4b2f + b4a2)
            if k < ks:
                for i, Hf, anti in ((2, H2f, False), (3, H3, False), (4, H4f, True)):
                    mk = mm[i][k]
                    mm[i][k + 1] = ((dt(mk, anti) + mu * (1 + k) * mk) - Hf) / (2 * mu * (k + 1))
        return pp, mm, Ek, Sd, wk, v

    pp, mm, Ek, Sd, wk, vk = cone_series(KS)

    def lastterm(dcts, x, order):
        return max(max(abs(v) for v in dct.get(order, Z)) for dct in dcts) * abs(x) ** order

    out["centre_last_term"] = nstr(lastterm([w, E] + [S[i] for i in (2, 3, 4)] + [d[i] for i in (2, 3, 4)], mpf(nodes[0]), KC), 3)
    out["cone_last_term"] = nstr(lastterm([pp[i] for i in (2, 3, 4)] + [mm[i] for i in (2, 3, 4)] + [Ek], 1 - mpf(nodes[-1]), KS), 3)
    print("last series terms: centre at", nodes[0], "order", KC, out["centre_last_term"], "; cone at", nodes[-1], "order", KS, out["cone_last_term"], flush=True)

    def cone_at(xi):
        e = 1 - xi
        P = {i: horner_eval(pp[i], e, KS) for i in (2, 3, 4)}
        Mn = {i: horner_eval(mm[i], e, KS) for i in (2, 3, 4)}
        Ev = horner_eval(Ek, e, KS)
        s2, s3, s4 = P[2] + Mn[2], P[3] + Mn[3], P[4] + Mn[4]
        return [2 * (Ev - mu) / xi + s2, s2, P[2] - Mn[2], s3, P[3] - Mn[3], s4, P[4] - Mn[4]]

    out["cone_to_last_node"] = cmp(cone_at(mpf(nodes[-1])), node_f[-1])
    print("cone series at xi =", nodes[-1], "vs state", out["cone_to_last_node"], flush=True)
    out["cone_to_node_m2"] = cmp(cone_at(mpf(nodes[-2])), node_f[-2])
    print("cone series at xi =", nodes[-2], "vs state", out["cone_to_node_m2"], flush=True)

    # ---------------- interior segments (Taylor) ----------------
    TERMS = []

    def taylor_step(xi0, f0v, E0v, xi1, kt):
        """my system, Taylor series about xi0 evaluated at xi1; unknowns S_2,3,4, d_2,3,4, E, with w from E"""
        c = [xi0 * (1 - xi0 ** 2), 1 - 3 * xi0 ** 2, -3 * xi0, mpf(-1)]
        T = {"w": [f0v[0]], "S2": [f0v[1]], "d2": [f0v[2]], "S3": [f0v[3]], "d3": [f0v[4]], "S4": [f0v[5]],
             "d4": [f0v[6]], "E": [E0v]}
        R = {nm: [dt(T[nm][0], nm[-1] == "4") + mu * T[nm][0]] for nm in ("S2", "S3", "S4", "d2", "d3", "d4")}
        Q = {2: [], 3: [], 4: []}
        G = {2: [], 3: [], 4: []}

        def ser(name, k):
            return T[name][k] if 0 <= k < len(T[name]) else Z

        def cs(a, b, k):
            r = zeros(M)
            for j in range(k + 1):
                r = r + a(j) * b(k - j)
            return r
        f = {nm: (lambda j, nm=nm: ser(nm, j)) for nm in T}
        vs = lambda j: ser("w", j) - ser("S2", j)

        def Gk(i, k):
            """order k of G_i: the linear part, then xi0 Q_k + Q_{k-1}"""
            if i == 2:
                q = -((n - 1) * cs(vs, vs, k) - n * (cs(f["S2"], f["S2"], k) - cs(f["d2"], f["d2"], k))) / 4
                lin = -mu * ((n - 1) * ser("w", k) + ser("S2", k))
            elif i == 3:
                q = ((n * (n - 1) / 2) * (-(cs(f["S2"], f["S2"], k) - cs(f["d2"], f["d2"], k)) / 4 + cs(vs, vs, k) / 4)
                     + (cs(f["S4"], f["S4"], k) - cs(f["d4"], f["d4"], k)) / 4)
                lin = (n * (n - 1) / 2) * mu * ser("w", k)
            else:
                q = (n / 4) * (cs(f["S4"], f["S2"], k) - cs(f["d4"], f["d2"], k))
                lin = -(n * mu / 2) * ser("S4", k)
            Q[i].append(q)
            return lin + xi0 * q + (Q[i][k - 1] if k > 0 else Z)

        for k in range(kt):
            for i in (2, 3, 4):
                G[i].append(Gk(i, k))
            for i, anti in ((2, False), (3, False), (4, True)):
                Sn, dn = f"S{i}", f"d{i}"
                rowd, rowS = R[dn], R[Sn]
                xd = xi0 * rowd[k] + (rowd[k - 1] if k > 0 else Z)
                xS = xi0 * rowS[k] + (rowS[k - 1] if k > 0 else Z)
                x2d = xi0 * xi0 * rowd[k] + (2 * xi0 * rowd[k - 1] if k > 0 else Z) + (rowd[k - 2] if k > 1 else Z)
                x2S = xi0 * xi0 * rowS[k] + (2 * xi0 * rowS[k - 1] if k > 0 else Z) + (rowS[k - 2] if k > 1 else Z)
                xG = xi0 * G[i][k] + (G[i][k - 1] if k > 0 else Z)
                rhs = {Sn: (xd + 2 * G[i][k] + x2S) / mu, dn: (x2d + 2 * xG + xS) / mu}
                for name in (Sn, dn):
                    acc = rhs[name]
                    for jj in range(1, 4):
                        idx = k - jj + 1
                        if idx >= 1:
                            acc = acc - c[jj] * idx * ser(name, idx)
                    T[name].append(acc / (c[0] * (k + 1)))
            for name, anti in (("S2", False), ("S3", False), ("S4", True), ("d2", False), ("d3", False), ("d4", True)):
                R[name].append(dt(T[name][-1], anti) + mu * T[name][-1])
            sm = lambda j: ser("S2", j) - ser("S3", j)
            T["E"].append(cs(sm, f["E"], k) / (2 * mu * (k + 1)))
            T["w"].append((2 * T["E"][k + 1] + xi0 * T["S2"][k + 1] + T["S2"][k] - T["w"][k]) / xi0)
        x = xi1 - xi0
        TERMS.append(max(max(abs(v) for v in arr[-1]) * abs(x) ** (len(arr) - 1) for arr in T.values()))
        res = {name: horner_eval({j: a for j, a in enumerate(arr)}, x, len(arr) - 1) for name, arr in T.items()}
        return [res["w"], res["S2"], res["d2"], res["S3"], res["d3"], res["S4"], res["d4"]], res["E"]

    if not MUT:
        tj = [2 * gmpy2.const_pi() * j / M for j in range(M)]
        g = vec([mpf("0.37") + mpf("0.1") * mp.cos(t) for t in tj])
        h = vec([mpf("0.21") * mp.cos(t / 2) + mpf("0.05") * mp.cos(3 * t / 2) for t in tj])
        Sp, dp, Ep, wp = centre([g, g, h], KP)
        pts = [mpf(x) * mpf(opt.get("pl", "0.1")) for x in range(1, 6)]
        fl = [fields_from_centre(Sp, dp, Ep, wp, x, KP) for x in pts]
        pl = []
        for q in range(len(pts) - 1):
            got, Eg = taylor_step(pts[q], fl[q][0], fl[q][1], pts[q + 1], KT)
            pl.append(nstr(cmpmax(got, fl[q + 1][0]), 3))
        out["planted_taylor_segments"] = pl
        print("planted truth (centre series, KP orders) vs my Taylor segments 0.1..0.5, max error:", pl, flush=True)

    PH = float(opt.get("ph", 6))
    seg = []
    for q in range(nn - 1):
        xi0, xi1 = mpf(nodes[q]), mpf(nodes[q + 1])
        phase = float((M // 2) * (xi1 - xi0) / (mu * (1 - xi1)))
        nsub = max(1, int(phase / PH) + 1)
        cur, Ecur = node_f[q], Efrom(xi0, node_f[q])
        n_terms0 = len(TERMS)
        for ss in range(nsub):
            a_ = xi0 + (xi1 - xi0) * ss / nsub
            b_ = xi0 + (xi1 - xi0) * (ss + 1) / nsub
            cur, Ecur = taylor_step(a_, cur, Ecur, b_, KT)
        e = cmp(cur, node_f[q + 1])
        seg.append(e)
        lt = max(TERMS[n_terms0:])
        out.setdefault("segment_last_term", []).append(nstr(lt, 3))
        print(f"segment {nodes[q]} -> {nodes[q + 1]} in {nsub}: last term {nstr(lt, 3)}", e, "E", nstr(max(abs(a - b) for a, b in zip(Ecur, Efrom(xi1, node_f[q + 1])))), flush=True)
    out["segments"] = seg

    # ---------------- constraints at the nodes ----------------
    cons = []
    for q in range(nn):
        xi = mpf(nodes[q])
        f = node_f[q]
        Ev = Efrom(xi, f)
        dv = xi_derivs(xi, f, Ev)
        wv, s2, d2, s3, d3, s4, d4 = f
        # omega_i^pm and their xi-derivatives
        dS = {2: dv[("S", 0)], 3: dv[("S", 1)], 4: dv[("S", 2)]}
        dd_ = {2: dv[("d", 0)], 3: dv[("d", 1)], 4: dv[("d", 2)]}
        w2 = {1: (s2 + d2) / 2, -1: (s2 - d2) / 2}
        w3 = {1: (s3 + d3) / 2, -1: (s3 - d3) / 2}
        w4 = {1: (s4 + d4) / 2, -1: (s4 - d4) / 2}
        dw2 = {1: (dS[2] + dd_[2]) / 2, -1: (dS[2] - dd_[2]) / 2}
        dt_w2 = {1: (dt(s2, False) + dt(d2, False)) / 2, -1: (dt(s2, False) - dt(d2, False)) / 2}
        csh = []
        for sg in (1, -1):
            # Om2#^s = xi (D^s + s mu) w2^s + 2 mu (w2^s - w3^s) - xi (w2^s)^2 + 2 xi w3^s w2^s - (2/n) xi (w4^s)^2
            Dw2 = sg * dt_w2[sg] + mu * (1 + sg * xi) * dw2[sg]
            val = xi * (Dw2 + sg * mu * w2[sg]) + 2 * mu * (w2[sg] - w3[sg]) - xi * w2[sg] ** 2 + 2 * xi * w3[sg] * w2[sg] - (2 / n) * xi * w4[sg] ** 2
            csh.append(max(abs(x) for x in val))
        # tau-relation of E
        Erel = dt(Ev, False) + mu * xi * dv["E"] - (d2 - d3) * Ev / 2
        cons.append([nstr(csh[0], 3), nstr(csh[1], 3), nstr(max(abs(x) for x in Erel), 3)])
        print(f"node {nodes[q]}: |Om2#+| {cons[-1][0]}  |Om2#-| {cons[-1][1]}  |E tau-relation| {cons[-1][2]}", flush=True)
    out["constraints"] = cons

    # constraints on the cone data, the minimum of E and the harmonic tails
    m2c, m3c, m4c = cone[1], cone[2], cone[3]
    mean_m = sum(m2c - m3c, mpf(0)) / M
    sharp0 = mu * m2c - 2 * mu * m3c - m2c ** 2 + 2 * m2c * m3c - dt(m2c, False) - (2 / n) * m4c ** 2
    out["cone_mean_m2_minus_m3"] = nstr(abs(mean_m))
    out["cone_sharp_minus_eps0"] = nstr(max(abs(x) for x in sharp0))
    Emin = min(min(Efrom(mpf(nodes[q]), node_f[q])) for q in range(nn))
    Econe = min(cone_at(mpf(nodes[-1]))[0] * 0 + horner_eval(Ek, 1 - mpf(nodes[-1]), KS))
    out["E_min_nodes"] = nstr(Emin)
    out["E_min_last_node_series"] = nstr(Econe)
    print("cone data: |mean(m2 - m3)|", out["cone_mean_m2_minus_m3"], " max |sharp^- at eps^0|", out["cone_sharp_minus_eps0"],
          " min E over nodes", out["E_min_nodes"], flush=True)

    def tail(v, anti):
        a = np.array([float(x) for x in v])
        k = np.fft.fftfreq(M, 1.0 / M)
        if anti:
            a = a * np.exp(-0.5j * 2 * np.pi * np.arange(M) / M)
        c = np.abs(np.fft.fft(a)) / M
        return float(c[np.abs(k) >= 3 * M // 8].max()), float(c.max())

    out["tails"] = {}
    for nm, v, an in (("d2(0)", cen[0], False), ("d3(0)", cen[1], False), ("d4(0)", cen[2], True)):
        out["tails"][nm] = tail(v, an)
    for q in range(nn):
        out["tails"][f"node{nodes[q]}"] = [tail(node_f[q][i], ANTI[i])[0] for i in range(7)]
    print("top-half harmonic amplitude (k >= 3M/8), centre:", {k: f"{v[0]:.1e}" for k, v in out["tails"].items() if "(0)" in k},
          " nodes max:", f"{max(max(v) for k, v in out['tails'].items() if k.startswith('node')):.1e}", flush=True)
    if "json" in opt:
        json.dump(out, open(opt["json"], "w"), indent=1)


main()
