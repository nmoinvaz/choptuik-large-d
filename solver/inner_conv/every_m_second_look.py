"""A second look at the M = 9 zero (#360 review), written without the reviewed programs.

Imports nothing of nk_cut_second.py, nk_point.py, conv*.py, lateral_np.py or every_m_compare.py. It reads a centre JSON
(integers on the grid 2^-S, a data file) and uses python-flint; the analysis of jac also uses numpy and mpmath (singular
values and least squares in mpmath, 40 digits).

    python3 every_m_second_look.py sum   --centre centre_M9.json --csv data/every_m_review_sum.csv [--mutate=NAME]
    python3 every_m_second_look.py recur --centre centre_M9.json --N 130 --shifts 1e-6 1e-12 --csv data/every_m_review_growth.csv [--mutate=NAME]
    python3 every_m_second_look.py jump  --centre centre_M9.json --delta "A:1e-6" [--conv]
    python3 every_m_second_look.py jac   --centre centre_M9.json --cache jac9_cache.json --max_jobs 9 --procs 3 --cols_cache jac9B2.json --h_cols 1e-16 \
        --compare_cache jac9B.json --h_compare 1e-20 --csv data/every_m_review_jac.csv [--mutate=NAME]
    python3 every_m_second_look.py jac   --centre centre_M9.json --fd_only --habs --h 1e-16 --cache jac9B2.json --max_jobs 9 --procs 3   (the columns)
    python3 every_m_second_look.py weak  --centre centre_M9.json --cols_cache jac9B2.json --h_cols 1e-16 --t 1e-16 --nweak 4 --cache jac9W2.json --csv data/every_m_review_weak.csv

centre_M9.json is the 2^-160 centre of the second program (raw-data repository, I360-everyM-dh610/fine/). jac runs its 29
jumps (the columns of DS, 21 more, are a run of their own: --fd_only) in invocations of --max_jobs each (a run is under 20 minutes), keeps them in --cache, and analyzes when all are done.
--only_s runs the centre and the three absolute kicks only. Controls: sum --mutate=swapcut|oneshot|omega|coef|drop|cswap;
recur --mutate=sign|shiftw; jac --mutate=shift|sign|dupcol|floor, and jac --only_s --mutate=shift.
sum:   sums the centre series at points inside its circle in every harmonic and evaluates the 9-harmonic equations of
       A_lemmas_M.md section 1 (the z-form in P, V, C; not the (Y, Z, c) form the programs solve) there.
recur: the formal series of the (Y, Z, c) system at the data of the centre, by my own recursion, against the stored
       coefficients, and the same at moved data, where the series diverges (growth of the late coefficients).
jump:  the lateral sum Z+ by Taylor stepping (order by order, 400-bit midpoints, no ball radii: they grow without bound)
       from the truncated formal series on the ray arg u = phis (1.67, just past pi / 2) at |u| = rs, out to |u| = r0, then
       along the arc |u| = r0 to the real axis; the jump Delta = Z+ - sigma(Z+) there, 31 real numbers (the reflection class).
jac:   the jump at the centre and at central differences in each of the ten data, and a few moved points.
Not rigorous: no enclosures of the integration. Mutations (--mutate) plant a fault; the check must exit 1.
Needs python-flint; no np.longdouble.
"""
import argparse, csv, json, math, sys, os
from flint import acb, arb, acb_poly, ctx


HALF = acb(0.5)


def odd_h(M): return [m for m in range(-M, M + 1) if m % 2]
def even_h(M): return [n for n in range(-(M + 1), M + 2) if n % 2 == 0]
def cut_ok(h, M): return abs(h) <= (M if h % 2 else M + 1)


def load_centre(path):
    d = json.load(open(path)); M, S = d["M"], d["S"]; sc = arb(2) ** (-S)
    rho = arb(d["rho"][0]) / d["rho"][1]            # the file holds the scaled coefficients Y_j rho^j
    Y = []; c = []
    for j, (re, im) in enumerate(zip(d["Yre"], d["Yim"])):
        f = sc / rho ** j
        Y.append({m: acb(arb(int(re[M + m])) * f, arb(int(im[M + m])) * f) for m in odd_h(M)})
    for p, (re, im) in enumerate(zip(d["cre"], d["cim"])):
        f = sc / rho ** p
        c.append({n: acb(arb(int(re[M + 1 + n])) * f, arb(int(im[M + 1 + n])) * f) for n in even_h(M)})
    return M, Y, c, arb(int(d["w"])) * sc, tuple(d["rho"])


def data_of(M, Y0, w):
    """a = (A, w, B3, C3, ..., BM, CM) from Y_(0,mu); Y_(0,1) = -iA, Y_(0,nu) = C - iB"""
    a = [-Y0[1].imag, w]
    for n in range(3, M + 1, 2): a += [-Y0[n].imag, Y0[n].real]
    return a


def Y0_of(M, a):
    Y0 = {1: acb(0, -a[0]), -1: acb(0, a[0])}
    for k, n in enumerate(range(3, M + 1, 2)):
        B, C = a[2 + 2 * k], a[3 + 2 * k]
        Y0[n] = acb(C, -B); Y0[-n] = acb(C, B)
    return Y0


def names(M): return ["A", "w"] + [f"{x}{n}" for n in range(3, M + 1, 2) for x in "BC"]


# ---- products of harmonic dictionaries, each cut to the harmonics of its result ----
def mulc(f, g, M, zero, trunc=None):
    out = {}
    for a, x in f.items():
        for b, y in g.items():
            h = a + b
            if cut_ok(h, M):
                t = x * y
                out[h] = out[h] + t if h in out else t
    if trunc is not None: out = {h: trunc(v) for h, v in out.items()}
    return out


# ---- the formal series of the (Y, Z, c) system, my own recursion ----
def formal_series(M, w, Y0, N, mutate=None):
    """Y[j], Z[j] (odd harmonics) and c[p] (even), j < N. (2j+1+i mu w) Y_j = [cZ]_j, (2j+2+i mu w) Z_j = 2(j+1) [cY]_{j+1},
    2 p c_p = 1/2 [c [YY]]_{p-1}; every product cut to the harmonics of its result."""
    zero = acb(0); Oh, Eh = odd_h(M), even_h(M)
    Y = [dict(Y0)]; Z = []; c = [{n: acb(1 if n == 0 else 0) for n in Eh}]
    YY = []                                    # YY[r] = sum_k [Y_k Y_{r-k}], cut to the even harmonics
    def addto(acc, t):
        for h, v in t.items(): acc[h] = acc[h] + v
    for j in range(N):
        yy = {n: zero for n in Eh}
        for k in range(j + 1): addto(yy, mulc(Y[k], Y[j - k], M, zero))
        YY.append(yy)
        p = j + 1                               # c_p from [c [YY]]_{p-1} = sum_q [c_q YY_{p-1-q}]
        S = {n: zero for n in Eh}
        for q in range(p): addto(S, mulc(c[q], YY[p - 1 - q], M, zero))
        c.append({n: S[n] / (4 * p) for n in Eh})
        acc = {m: zero for m in Oh}             # Z_j from the first equation at power j
        for q in range(1, j + 1): addto(acc, mulc(c[q], Z[j - q], M, zero))
        Zj = {m: (2 * j + 1 + acb(0, m * w)) * Y[j][m] - acc[m] for m in Oh}
        Z.append(Zj)
        acc = {m: zero for m in Oh}             # Y_{j+1} from the second equation at power j
        for q in range(1, j + 2): addto(acc, mulc(c[q], Y[j + 1 - q], M, zero))
        Y.append({m: (2 * j + 2 + acb(0, m * w)) / (2 * (j + 1)) * Zj[m] - acc[m] for m in Oh})
    return Y[:N], Z, c[:N]


# ---- the equations of A_lemmas_M section 1 at a point, for series given by coefficients ----
def z_form_residual(M, w, Pc, Qc, Cc, u0, mutate=None):
    """P' = W/(2z); V' = V/(2z^2) + ([(C-1)Q] + [(C-1)W])/(2z^2) + (-(2+s)Q - (1+s)W + [[C E]P])/(2z); C' = 1/2 [C E],
    E = [PP]/2, W = V + [(C-1)Q], V = Q - (1+s)P. The series are summed (and differentiated) termwise at u0."""
    Oh, Eh = odd_h(M), even_h(M); zero = acb(0)
    def ev(coefs, hs):
        val = {h: zero for h in hs}; der = {h: zero for h in hs}
        for k, row in enumerate(coefs):
            uk = u0 ** k; ukm = u0 ** (k - 1) if k else None
            for h in hs:
                val[h] = val[h] + row[h] * uk
                if k: der[h] = der[h] + k * row[h] * ukm
        return val, der
    P, dP = ev(Pc, Oh); Q, dQ = ev(Qc, Oh); C, dC = ev(Cc, Eh)
    s = {m: acb(0, m * w) for m in Oh}
    V = {m: Q[m] - (1 + s[m]) * P[m] for m in Oh}
    dV = {m: dQ[m] - (1 + s[m]) * dP[m] for m in Oh}
    Cm1 = dict(C); Cm1[0] = C[0] - 1
    t1 = mulc(Cm1, Q, M, zero)
    W = {m: V[m] + t1[m] for m in Oh}
    t2 = mulc(Cm1, W, M, zero)
    E = {h: v / 2 for h, v in mulc(P, P, M, zero).items()}
    CE = mulc(C, E, M, zero)
    if mutate == "swapcut":               # [C [E P]] instead of [[C E] P]
        CEP = mulc(C, mulc(E, P, M, zero), M, zero)
    elif mutate == "oneshot":             # one cut of the triple product: no cut of [CE] before the product with P
        CEP = mulc_nocut_inner(C, E, P, M)
    else:
        CEP = mulc(CE, P, M, zero)
    z = u0
    rP = {m: dP[m] - W[m] / (2 * z) for m in Oh}
    rV = {m: dV[m] - V[m] / (2 * z * z) - (t1[m] + t2[m]) / (2 * z * z)
          - (-(2 + s[m]) * Q[m] - (1 + s[m]) * W[m] + CEP[m]) / (2 * z) for m in Oh}
    rC = {n: dC[n] - CE[n] / 2 for n in Eh}
    scale = {"P": max(abs(P[m]) for m in Oh), "V": max(abs(V[m]) for m in Oh),
             "C": max(abs(C[n]) for n in Eh)}
    return rP, rV, rC, scale, (P, V, C)


def mulc_nocut_inner(C, E, P, M):
    """[C E P] with only the final cut"""
    out = {}
    for a, x in C.items():
        for b, y in E.items():
            for d, v in P.items():
                h = a + b + d
                if cut_ok(h, M):
                    t = x * y * v; out[h] = out[h] + t if h in out else t
    return out


def cmd_sum(a):
    ctx.prec = 600
    M, Y, c, w, rho = load_centre(a.centre)
    JB = len(Y) - 1; Oh = odd_h(M)
    Zs = z_formal_from_centre(M, w, Y, c)
    Yc = [dict(r) for r in Y]; cc = [dict(r) for r in c]
    if a.mutate == "omega": w = w * (1 + arb("1e-12"))
    elif a.mutate == "coef": Yc[5][3] = Yc[5][3] + arb("1e-12")
    elif a.mutate == "drop": Yc = Yc[:60]; Zs = Zs[:60]; cc = cc[:60]
    elif a.mutate == "cswap": cc[3][2], cc[3][4] = cc[3][4], cc[3][2]
    pts = [acb("0.039"), acb("0.0275", "0.0275"), acb(0, "0.038"), acb("-0.036", "0.012"), acb("0.01")]
    worst = 0; rows = []
    for u0 in pts:
        rP, rV, rC, sc, _ = z_form_residual(M, w, Yc, Zs, cc, u0, a.mutate)
        mP = max(abs(v) for v in rP.values()); mV = max(abs(v) for v in rV.values()); mC = max(abs(v) for v in rC.values())
        # size of the largest term of each equation, to read the residuals as relative
        big = max(1, sc["P"], sc["V"]) / abs(u0) ** 2
        worst = max(worst, float(max(mP, mV, mC).upper()) if hasattr(max(mP, mV, mC), "upper") else float(max(mP, mV, mC)))
        print(f"u0 = {u0.real.str(5, radius=False)}{'+' if float(u0.imag.mid()) >= 0 else ''}{u0.imag.str(5, radius=False)}i  |u0| = {abs(u0).str(5, radius=False)}: "
              f"max residual  P {float(mP.mid()):.2e}  V {float(mV.mid()):.2e}  C {float(mC.mid()):.2e}   (largest term ~ {float(big.mid()):.1e})")
        for m in Oh:
            if m > 0: rows.append([f"{float(u0.real.mid()):.6f}", f"{float(u0.imag.mid()):.6f}", m, f"{float(abs(rP[m]).mid()):.2e}", f"{float(abs(rV[m]).mid()):.2e}"])
    bad = worst > float(a.tol)
    print(f"worst residual {worst:.2e}, limit {a.tol}: {'FAIL' if bad else 'ok'}")
    if a.csv:
        with open(a.csv, "w", newline="") as h:
            wr = csv.writer(h, lineterminator="\n"); wr.writerow(["u_re", "u_im", "harmonic", "res_P", "res_V"]); wr.writerows(rows)
    return 1 if bad else 0


def z_formal_from_centre(M, w, Y, c):
    """Z_j = 2 (j+1) [cY]_{j+1} / (2 j + 2 + i mu w) from the stored coefficients (j < len - 1)"""
    zero = acb(0); Oh = odd_h(M); out = []
    for j in range(len(Y) - 1):
        acc = {m: zero for m in Oh}
        for q in range(0, min(j + 1, len(c) - 1) + 1):
            t = mulc(c[q], Y[j + 1 - q], M, zero)
            for h, v in t.items(): acc[h] = acc[h] + v
        out.append({m: 2 * (j + 1) * acc[m] / (2 * j + 2 + acb(0, m * w)) for m in Oh})
    out.append({m: zero for m in Oh})            # Z_JB needs Y_{JB+1}: not stored
    return out


# ---- series at the centre's data and at moved data ----
def cmd_recur(a):
    ctx.prec = 900
    M, Y, c, w, rho = load_centre(a.centre)
    rho_v = arb(rho[0]) / rho[1]
    a0 = data_of(M, Y[0], w)
    if a.mutate == "sign": a0[2] = -a0[2]
    elif a.mutate == "shiftw": a0[1] = a0[1] + arb("1e-20")
    N = a.N
    Ys, Zs, cs = formal_series(M, a0[1], Y0_of(M, a0), N)
    print("coefficients of my recursion at the centre's data against the stored Y_j (max over harmonics), relative to |Y_j|:")
    bad = 0; rows = []
    for j in range(0, N, 5):
        num = max(abs(Ys[j][m] - Y[j][m]) for m in Y[j]); den = max(abs(Y[j][m]) for m in Y[j])
        r = float((num / den).mid())
        print(f"  j = {j:3d}  |Y_j| = {float(den.mid()):.3e}  relative difference {r:.2e}")
        rows.append(["centre", j, f"{float(den.mid()):.6e}", f"{r:.3e}"])
        if j <= a.jcmp and r > 1e-25: bad += 1
    # divergence at moved data: B3 + delta
    for dl in a.shifts:
        a1 = list(a0); a1[2] = a1[2] + arb(dl)
        Ys1, _, _ = formal_series(M, a1[1], Y0_of(M, a1), N)
        print(f"data moved: B3 + {dl}: |Y_j(a) - Y_j(a*)| rho^j at rho = {rho[0]}/{rho[1]} (the ball of the program is at this scale):")
        for j in range(0, N, 10):
            e = max(abs(Ys1[j][m] - Ys[j][m]) for m in Y[j]) * rho_v ** j
            print(f"  j = {j:3d}  {float(e.mid()):.3e}")
            rows.append([f"B3+{dl}", j, "", f"{float(e.mid()):.3e}"])
    if a.csv:
        with open(a.csv, "w", newline="") as h:
            wr = csv.writer(h, lineterminator="\n"); wr.writerow(["data", "j", "max_abs_Y_j", "value"]); wr.writerows(rows)
    print("FAIL" if bad else "ok")
    return 1 if bad else 0


# ---- the lateral sum and the jump ----
def trunc_poly(p, n):
    return p.truncate(n) if p.length() > n else p


from operator import mul as _mul


def _pairs(M, fh, gh):
    return {h: [(a, b) for a in fh for b in gh if a + b == h] for h in sorted({a + b for a in fh for b in gh if cut_ok(a + b, M)})}


def taylor_step(Z0, u0, hstep, w, M, K, want_err=False):
    """advance (P, V, C) (dicts of acb) from u0 to u0 + hstep by the Taylor series of u^2 Z' = H(u, Z), order by order:
    u0^2 (k+1) z_{k+1} + 2 u0 k z_k + (k-1) z_{k-1} = H_k, with H_k from the coefficients up to k."""
    Oh, Eh = odd_h(M), even_h(M); zero = acb(0)
    s_ = {m: acb(0, m * w) for m in Oh}
    P = {m: [Z0[0][m]] for m in Oh}; V = {m: [Z0[1][m]] for m in Oh}; C = {n: [Z0[2][n]] for n in Eh}
    Q = {m: [] for m in Oh}; Cm1 = {n: [] for n in Eh}; t1 = {m: [] for m in Oh}; W = {m: [] for m in Oh}; t2 = {m: [] for m in Oh}
    E = {n: [] for n in Eh}; CE = {n: [] for n in Eh}; CEP = {m: [] for m in Oh}; B = {m: [] for m in Oh}
    pOE = _pairs(M, Oh, Eh); pEO = _pairs(M, Eh, Oh); pOO = _pairs(M, Oh, Oh); pEE = _pairs(M, Eh, Eh)
    u02 = u0 * u0
    def cv(F, G, pairs, k):                      # k-th coefficient of the cut product, per result harmonic
        out = {}
        for h, pr in pairs.items():
            acc = zero
            for a, b in pr:
                fa, gb = F[a], G[b]
                acc = acc + sum(map(_mul, fa[:k + 1], gb[k::-1]), zero)
            out[h] = acc
        return out
    last = None
    for k in range(K):
        for m in Oh: Q[m].append(V[m][k] + (1 + s_[m]) * P[m][k])
        for n in Eh: Cm1[n].append(C[n][k] - (1 if (n == 0 and k == 0) else 0))
        r = cv(Cm1, Q, pEO, k)                   # t1 = [(C-1) Q]: even x odd
        for m in Oh: t1[m].append(r[m]); W[m].append(V[m][k] + r[m])
        r = cv(Cm1, W, pEO, k)
        for m in Oh: t2[m].append(r[m])
        r = cv(P, P, pOO, k)
        for n in Eh: E[n].append(r[n] * HALF)
        r = cv(C, E, pEE, k)
        for n in Eh: CE[n].append(r[n])
        r = cv(CE, P, pEO, k)
        for m in Oh: CEP[m].append(r[m]); B[m].append(-(2 + s_[m]) * Q[m][k] - (1 + s_[m]) * W[m][k] + r[m])
        den = u02 * (k + 1)
        for m in Oh:
            rp = (u0 * W[m][k] + (W[m][k - 1] if k else zero)) * HALF
            rv = (V[m][k] + t1[m][k] + t2[m][k] + u0 * B[m][k] + (B[m][k - 1] if k else zero)) * HALF
            for arr, rhs in ((P[m], rp), (V[m], rv)):
                num = rhs - 2 * u0 * k * arr[k] - ((k - 1) * arr[k - 1] if k >= 1 else zero)
                arr.append(num / den)
        for n in Eh:
            rc = (u02 * CE[n][k] + (2 * u0 * CE[n][k - 1] if k >= 1 else zero) + (CE[n][k - 2] if k >= 2 else zero)) * HALF
            num = rc - 2 * u0 * k * C[n][k] - ((k - 1) * C[n][k - 1] if k >= 1 else zero)
            C[n].append(num / den)
    def ev(arr):
        v = zero
        for x in reversed(arr): v = v * hstep + x
        return v
    strip = lambda v: acb(v.real.mid(), v.imag.mid())          # midpoints only: no ball radii, which grow without bound here
    out = ({m: strip(ev(P[m])) for m in Oh}, {m: strip(ev(V[m])) for m in Oh}, {n: strip(ev(C[n])) for n in Eh})
    if want_err:
        tail = max(abs(P[m][-1] * hstep ** K) for m in Oh)
        return out, tail
    return out


def start_values(M, w, a_data, u, N, use_conv=None):
    """sum of the formal series of the data to order N at u, as (P, V, C)"""
    Y, Z, c = formal_series(M, w, Y0_of(M, a_data), N)
    Oh, Eh = odd_h(M), even_h(M)
    P = {m: sum((Y[j][m] * u ** j for j in range(N)), acb(0)) for m in Oh}
    Q = {m: sum((Z[j][m] * u ** j for j in range(N - 1)), acb(0)) for m in Oh}
    C = {h: sum((c[j][h] * u ** j for j in range(N)), acb(0)) for h in Eh}
    V = {m: Q[m] - (1 + acb(0, m * w)) * P[m] for m in Oh}
    return P, V, C


def jump_of(M, a_data, rs, r0, K, qr, dphi, N, mutate=None, start=None, info=None, phis=1.67):
    """Z+ on the ray arg u = phis (just past pi / 2: the slow modes of the high harmonics grow outward on rays well past it) from |u| = rs (truncated series, N terms, or the convergent sum) out to |u| = r0, then
    along the arc |u| = r0 to the real axis; the jump at u = r0 on the real axis (31 reals)."""
    w = a_data[1]
    phis = arb(phis)
    ph = acb(phis.cos(), phis.sin())
    u = rs * ph
    Zt = start(u) if start else start_values(M, w, a_data, u, N)
    path = []; r = arb(rs)
    nray = int(math.ceil(math.log(r0 / rs) / math.log(1 + qr)))
    for k in range(1, nray + 1): path.append(r0 / (arb(r0) / rs) ** (1 - arb(k) / nray) * ph if False else rs * (arb(r0) / rs) ** (arb(k) / nray) * ph)
    narc = int(math.ceil(float(phis) / dphi))
    for k in range(1, narc + 1):
        phi = phis * (1 - arb(k) / narc)
        path.append(acb(r0 * phi.cos(), r0 * phi.sin()))
    path[-1] = acb(r0)
    cur = u
    for i_, tgt in enumerate(path):
        Zt = taylor_step(Zt, cur, tgt - cur, w, M, K); cur = tgt
        if info is not None and info.get("trace") and i_ % info["trace"] == 0:
            print(f"step {i_} |u| = {float(abs(cur).mid()):.4f} arg = {float(arb.atan2(cur.imag.mid(), cur.real.mid())):.3f}  max|P| = {max(float(abs(v).mid()) for v in Zt[0].values()):.3e}  max|V| = {max(float(abs(v).mid()) for v in Zt[1].values()):.3e}", flush=True)
    if info is not None: info["steps"] = len(path)
    P, V, C = Zt
    sgn = -1 if mutate == "sign" else 1
    J = []
    for m in odd_h(M):
        if m > 0:
            for X in (P, V):
                d = X[m] - X[-m].conjugate() * sgn
                J += [d.real, d.imag]
    for n in even_h(M):
        if n > 0:
            d = C[n] - C[-n].conjugate() * sgn; J += [d.real, d.imag]
        elif n == 0:
            J.append((C[0] - C[0].conjugate() * sgn).imag)
    return J


def parse_delta(M, spec, base):
    d = [arb(0)] * len(base)
    nm = names(M)
    for item in filter(None, spec.split(",")):
        k, v = item.split(":"); d[nm.index(k)] = arb(v)
    return d


def conv_start(M, w, Y, c):
    """start values from the stored convergent series (valid at the centre's own data only)"""
    Zs = z_formal_from_centre(M, w, Y, c); Oh, Eh = odd_h(M), even_h(M)
    def f(u):
        P = {m: sum((Y[j][m] * u ** j for j in range(len(Y))), acb(0)) for m in Oh}
        Q = {m: sum((Zs[j][m] * u ** j for j in range(len(Y))), acb(0)) for m in Oh}
        C = {h: sum((c[j][h] * u ** j for j in range(len(c))), acb(0)) for h in Eh}
        return P, {m: Q[m] - (1 + acb(0, m * w)) * P[m] for m in Oh}, C
    return f


def cmd_jump(a):
    ctx.prec = a.prec
    M, Y, c, w, rho = load_centre(a.centre)
    a0 = data_of(M, Y[0], w)
    a1 = [x + y for x, y in zip(a0, parse_delta(M, a.delta, a0))]
    st = conv_start(M, w, Y, c) if a.conv else None
    info = {"trace": a.trace}
    J = jump_of(M, a1, arb(a.rs), arb(a.r0), a.K, a.qr, a.dphi, a.N or int(1 / (2 * a.rs)), start=st, info=info, phis=a.phis)
    print(f"{info['steps']} Taylor steps")
    print(" ".join(f"{float(x.mid()):.6e}" for x in J))
    print(f"max |J| = {max(abs(float(x.mid())) for x in J):.3e}")
    return 0


def _jump_job(args):
    path, vec, rs, r0, K, qr, dphi, N, prec, mutate, phis = args
    ctx.prec = prec
    M, Y, c, w, rho = load_centre(path)
    a1 = [arb(x) for x in vec]
    J = jump_of(M, a1, arb(rs), arb(r0), K, qr, dphi, N, mutate, phis=phis)
    return [x.mid().str(80, radius=False) for x in J]


def mp_sing(rows):
    """singular values (descending) of a matrix given as rows of floats, with mpmath at 40 digits"""
    import mpmath
    with mpmath.workdps(40):
        return [float(x) for x in mpmath.svd_r(mpmath.matrix([[mpmath.mpf(float(v)) for v in r] for r in rows]), compute_uv=False)]


def mp_sing_exact(rows_mp):
    import mpmath
    with mpmath.workdps(60):
        return [float(x) for x in mpmath.svd_r(mpmath.matrix(rows_mp), compute_uv=False)]


def equil_mp(rows_mp):
    """row, then column equilibration of a matrix of mpf, rows with a norm below 1e-30 of the largest dropped"""
    import mpmath
    with mpmath.workdps(60):
        rn = [mpmath.sqrt(sum(x * x for x in r)) for r in rows_mp]; keep = [i for i, v in enumerate(rn) if v > mpmath.mpf("1e-30") * max(rn)]
        B = [[x / rn[i] for x in rows_mp[i]] for i in keep]
        cn = [mpmath.sqrt(sum(B[i][k] ** 2 for i in range(len(B)))) for k in range(len(B[0]))]
        return [[B[i][k] / cn[k] for k in range(len(cn))] for i in range(len(B))]


def mp_lstsq(rows, b):
    import mpmath
    with mpmath.workdps(40):
        A = mpmath.matrix([[mpmath.mpf(float(v)) for v in r] for r in rows]); x, res = mpmath.qr_solve(A, mpmath.matrix([mpmath.mpf(float(v)) for v in b]))
        return [float(v) for v in x]


def cmd_jac(a):
    import multiprocessing as mp
    import numpy as np
    ctx.prec = a.prec
    M, Y, c, w, rho = load_centre(a.centre)
    a0 = data_of(M, Y[0], w); n = len(a0); nm = names(M)
    if a.mutate == "shift": a0[1] = a0[1] + arb("1e-6")
    sv = lambda v: [x.str(60, radius=False) for x in v]
    h = [arb(a.h) if (k < 4 or a.habs) else arb("1e-5") * abs(a0[k]) for k in range(n)]
    jobs = [("centre", sv(a0))]
    for k in range(n):
        for sgn in (1, -1):
            v = list(a0); v[k] = v[k] + sgn * h[k]; jobs.append((f"{nm[k]}{'+' if sgn > 0 else '-'}", sv(v)))
    rng = __import__("random").Random(7)
    moves = {}                                 # name -> move d (list of floats), in the data
    for t in range(3):                         # three random directions, |d| = kick (absolute)
        d = [rng.uniform(-1, 1) for _ in range(n)]; nrm = math.sqrt(sum(x * x for x in d)); moves[f"kick{t}"] = [x / nrm * a.kick for x in d]
    for k in range(min(3, n)):                 # three single data moved by kick
        d = [0.0] * n; d[k] = a.kick; moves[f"{nm[k]}+kick"] = d
    for lev in a.rel:                          # relative moves, each datum by lev |a_k| u, u in [-1, 1]
        d = [lev * float(abs(a0[k]).mid()) * rng.uniform(-1, 1) for k in range(n)]; moves[f"rel{lev:g}"] = d
    for name, d in moves.items(): jobs.append((name, sv([x + arb(y) for x, y in zip(a0, d)])))
    if a.only_s: jobs = [j for j in jobs if j[0] == "centre" or j[0].startswith("kick")]; moves = {k: v for k, v in moves.items() if k.startswith("kick")}
    if a.fd_only: jobs = [j for j in jobs if j[0] == "centre" or j[0].endswith("+") or j[0].endswith("-")]; moves = {}
    Nn = a.N or int(1 / (2 * a.rs))
    args = [(a.centre, v, a.rs, a.r0, a.K, a.qr, a.dphi, Nn, a.prec, "sign" if a.mutate == "sign" else None, a.phis) for _, v in jobs]
    params = dict(M=M, phis=a.phis, rs=a.rs, r0=a.r0, K=a.K, qr=a.qr, dphi=a.dphi, N=Nn, prec=a.prec, mutate=(a.mutate if a.mutate in ("shift", "sign") else None), kick=a.kick, rel=a.rel, h=a.h)
    cache = {"params": params, "J": {}}
    if a.cache and os.path.exists(a.cache):
        cache = json.load(open(a.cache))
        assert cache["params"] == json.loads(json.dumps(params)), "the cache was made with other parameters"
    todo = [(j, ar) for j, ar in zip(jobs, args) if j[0] not in cache["J"]][:a.max_jobs]
    if todo:
        with mp.get_context("spawn").Pool(a.procs) as pool:
            res = pool.map(_jump_job, [ar for _, ar in todo], chunksize=1)
        for (j, _), r in zip(todo, res): cache["J"][j[0]] = r
        if a.cache: json.dump(cache, open(a.cache, "w"))
    missing = [j[0] for j in jobs if j[0] not in cache["J"]]
    if missing:
        print(f"{len(missing)} of {len(jobs)} jumps still to do; run again"); return 2
    import mpmath
    mpmath.mp.dps = 90
    Jv = {name: [mpmath.mpf(x) for x in cache["J"][name]] for name, _ in jobs}
    base = np.array([float(x) for x in Jv["centre"]])
    if a.only_s:
        smin = min(np.linalg.norm(np.array([float(x) for x in Jv[k]])) for k in moves)
        ok = np.linalg.norm(base) < 1e-6 * smin
        print(f"S at the centre {np.linalg.norm(base):.3e}; smallest |S| at a moved point {smin:.3e}; " + ("ok" if ok else "FAIL"))
        return 0 if ok else 1
    cols = []; cols_mp = []
    for k in range(n):                          # central differences, columns = data
        hk = mpmath.mpf(h[k].str(30, radius=False))
        cm = [(p - m) / (2 * hk) for p, m in zip(Jv[nm[k] + "+"], Jv[nm[k] + "-"])]
        cols_mp.append(cm); cols.append([float(x) for x in cm])
    if a.cols_cache:                            # columns from a run with a smaller step (--habs --h 1e-20 --fd_only)
        cc_ = json.load(open(a.cols_cache)); Jcc = {kk: [mpmath.mpf(x) for x in vv] for kk, vv in cc_["J"].items()}; hc = mpmath.mpf(a.h_cols)
        cols_mp = [[(p - m) / (2 * hc) for p, m in zip(Jcc[nm[k] + "+"], Jcc[nm[k] + "-"])] for k in range(n)]
        cols = [[float(x) for x in cm] for cm in cols_mp]
    Jf = np.array(cols).T                       # 31 x 10
    if a.mutate == "dupcol": Jf[:, 1] = Jf[:, 0]
    if a.mutate == "floor": base = base + 1e-9 * np.linalg.norm(np.array([float(x) for x in Jv["kick0"]]))
    sc = np.linalg.norm(Jf, axis=0)
    import mpmath as _mp
    scm = [_mp.mpf(float(x)) for x in sc]
    Jmp = [[cols_mp[k][i] / scm[k] for k in range(n)] for i in range(31)]          # columns scaled to unit norm, in mpmath
    sing = np.array(mp_sing_exact(Jmp))
    out = [["quantity", "value"]]
    out_ = lambda k, v: out.append([k, v if isinstance(v, str) else f"{v:.4e}"])
    print(f"S at the centre (the jump at a*): max |J| = {np.max(np.abs(base)):.3e}, |J| = {np.linalg.norm(base):.3e}")
    print("column norms |dJ/d datum|: " + " ".join(f"{nm[k]}:{sc[k]:.2e}" for k in range(n)))
    print("singular values of the 31 x 10 Jacobian, columns scaled to 1: " + " ".join(f"{x:.3e}" for x in sing))
    print(f"smallest / largest {sing[-1] / sing[0]:.3e}")
    out_("S_centre_norm", float(np.linalg.norm(base))); out_("sigma_min_over_max", float(sing[-1] / sing[0]))
    for k in range(n): out_(f"colnorm_{nm[k]}", float(sc[k]))
    for i, x in enumerate(sing): out_(f"sigma_{i}", float(x))
    nh = (M + 1) // 2
    blocks = {"P rows (J_D of Theorem A)": [4 * i + t for i in range(nh) for t in (0, 1)], "V rows": [4 * i + t for i in range(nh) for t in (2, 3)], "C rows": list(range(4 * nh, Jf.shape[0]))}
    for bn, rows_ in blocks.items():
        sb = np.array(mp_sing_exact([Jmp[i] for i in rows_]))
        print(f"singular values of the {bn} alone (columns scaled as above): " + " ".join(f"{x:.3e}" for x in sb))
        out_(f"sigma_min_over_max_{bn.split()[0]}", float(sb[-1] / sb[0]))
    def equil(Jx):
        rn = np.linalg.norm(Jx, axis=1); keep = rn > 1e-30 * rn.max()
        Bm = Jx[keep] / rn[keep][:, None]; Bm = Bm / np.linalg.norm(Bm, axis=0)
        return Bm
    seq = np.array(mp_sing_exact(equil_mp([[cols_mp[k][i] for k in range(n)] for i in range(31)])))
    print("singular values after row and column equilibration: " + " ".join(f"{x:.3e}" for x in seq))
    for i, x in enumerate(seq): out_(f"sigma_eq_{i}", float(x))
    out_("sigma_eq_min_over_max", float(seq[-1] / seq[0]))
    if a.compare_cache:
        c2 = json.load(open(a.compare_cache)); J2 = {kk: [mpmath.mpf(x) for x in vv] for kk, vv in c2["J"].items()}
        cols2 = []; hk2 = [mpmath.mpf(a.h_compare) if a.h_compare else mpmath.mpf(h[k].str(30, radius=False)) for k in range(n)]
        for k in range(n):
            hk = hk2[k]
            cols2.append([float((p - m) / (2 * hk)) for p, m in zip(J2[nm[k] + "+"], J2[nm[k] + "-"])])
        Jf2 = np.array(cols2).T
        dcol = np.linalg.norm(Jf - Jf2, axis=0) / np.linalg.norm(Jf, axis=0)
        print("columns against the second run (other rs, K, step): relative differences " + " ".join(f"{nm[k]}:{dcol[k]:.1e}" for k in range(n)))
        cols2_mp = [[(p - m) / (2 * hk2[k]) for p, m in zip(J2[nm[k] + '+'], J2[nm[k] + '-'])] for k in range(n)]
        s2 = np.array(mp_sing_exact(equil_mp([[cols2_mp[k][i] for k in range(n)] for i in range(31)])))
        print("singular values of the second run: " + " ".join(f"{x:.3e}" for x in s2))
        out_("column_diff_max", float(dcol.max()))
        for i, x in enumerate(s2): out_(f"sigma_eq_second_{i}", float(x))
    if a.fd_only:
        if a.csv:
            with open(a.csv, "w", newline="") as hh:
                wr = csv.writer(hh, lineterminator="\n"); wr.writerows(out)
        return 0
    scale = np.array([max(abs(float(x.mid())), 1e-300) for x in a0])
    sig_rel = mp_sing_exact([[cols_mp[k][i] * _mp.mpf(float(scale[k])) for k in range(n)] for i in range(31)])[-1]       # in relative data coordinates
    out_("sigma_min_relcoords", float(sig_rel)); print(f"smallest singular value of DS in coordinates a_k / |a_k|: {sig_rel:.3e}")
    crit = [("S(a*) below 1e-6 of every moved |S|", True), (f"smallest equilibrated singular value above {a.sig_floor:g}", seq[-1] > a.sig_floor)]
    smin = np.inf
    for name, d in moves.items():
        S1 = np.array([float(x) for x in Jv[name]]); d = np.array(d); pred = Jf @ d
        rem = np.linalg.norm(S1 - pred)
        try: step = np.array(mp_lstsq(Jf, S1))
        except ValueError: step = np.full(n, np.nan); crit.append((f"{name}: Newton step defined (the Jacobian is numerically singular)", False))
        drel = np.linalg.norm(d / scale)
        Rk = sig_rel * drel ** 2 / max(rem, 1e-300)           # |S| >= sigma |d| - |rem|, so no zero closer than this
        print(f"{name:10s} |d| = {np.linalg.norm(d):.2e} (relative {drel:.2e}): |S| = {np.linalg.norm(S1):.3e}, |S|/|S(a*)| = {np.linalg.norm(S1) / np.linalg.norm(base):.1e}, "
              f"|S - DS d|/|S| = {rem / np.linalg.norm(S1):.2e}, |d - Newton step|/|d| = {np.linalg.norm(d - step) / np.linalg.norm(d):.2e}, radius from this move {Rk:.2e}")
        out_(f"{name}_norm_S", float(np.linalg.norm(S1))); out_(f"{name}_relerr_linear", float(rem / np.linalg.norm(S1)))
        out_(f"{name}_newton_residual", float(np.linalg.norm(d - step) / np.linalg.norm(d))); out_(f"{name}_radius_relcoords", float(Rk))
        rn_ = np.linalg.norm(Jf, axis=1); Be_ = Jf / rn_[:, None]; cn_ = np.linalg.norm(Be_, axis=0); Jt = Be_ / cn_
        sig_eq_min = seq[-1]
        dt = cn_ * d; rt = (S1 - pred) / rn_
        Rq = sig_eq_min * np.linalg.norm(dt) ** 2 / max(np.linalg.norm(rt), 1e-300)
        print(f"           equilibrated: |d~| = {np.linalg.norm(dt):.2e}, sigma~_min = {sig_eq_min:.2e}, |S~ - J~ d~| = {np.linalg.norm(rt):.2e}, radius sigma~ |d~|^2 / |remainder| = {Rq:.2e}")
        out_(f"{name}_radius_equilibrated", float(Rq))
        smin = min(smin, np.linalg.norm(S1))
        if name.startswith("kick") or name.endswith("+kick"):
            crit.append((f"{name}: S linear in the move to 10%", rem / np.linalg.norm(S1) < 0.1))
    crit[0] = ("S(a*) below 1e-6 of every moved |S|", bool(np.linalg.norm(base) < 1e-6 * smin))
    ok = True
    for c_, okc in crit:
        print(("ok   " if okc else "FAIL ") + c_); ok = ok and okc
    if a.csv:
        with open(a.csv, "w", newline="") as hh:
            wr = csv.writer(hh, lineterminator="\n"); wr.writerows(out)
    return 0 if ok else 1


def cmd_weak(a):
    """moves of size t (in the equilibrated response units) along the right singular vectors of the smallest singular values of
    the equilibrated Jacobian (columns from --cols_cache, central differences of step --h_cols): S at +t and -t gives the linear
    part (against sigma_k) and the quadratic part"""
    import multiprocessing as mp
    import numpy as np, mpmath
    mpmath.mp.dps = 90
    ctx.prec = a.prec
    M, Y, c, w, rho = load_centre(a.centre)
    a0 = data_of(M, Y[0], w); n = len(a0); nm = names(M)
    cc = json.load(open(a.cols_cache)); hk = mpmath.mpf(a.h_cols)
    Jc = {k: [mpmath.mpf(x) for x in v] for k, v in cc["J"].items()}
    A = mpmath.matrix(31, n)
    for k in range(n):
        for i in range(31): A[i, k] = (Jc[nm[k] + "+"][i] - Jc[nm[k] + "-"][i]) / (2 * hk)
    rn = [mpmath.sqrt(sum(A[i, k] ** 2 for k in range(n))) for i in range(31)]
    B = mpmath.matrix(31, n)
    for i in range(31):
        for k in range(n): B[i, k] = A[i, k] / rn[i]
    cn = [mpmath.sqrt(sum(B[i, k] ** 2 for i in range(31))) for k in range(n)]
    for i in range(31):
        for k in range(n): B[i, k] = B[i, k] / cn[k]
    U, S, V = mpmath.svd_r(B)
    sig = [S[i] for i in range(n)]
    t = mpmath.mpf(a.t)
    jobs = [("centre", [x.str(60, radius=False) for x in a0])]
    dirs = {}
    for r in range(a.nweak):
        kidx = n - 1 - r
        d_raw = [V[kidx, k] / cn[k] * t for k in range(n)]
        for sg, nmx in ((1, "p"), (-1, "m")):
            v = [a0[k] + arb(mpmath.nstr(sg * d_raw[k], 45)) for k in range(n)]
            jobs.append((f"weak{kidx}{nmx}", [x.str(60, radius=False) for x in v]))
    Nn = a.N or int(1 / (2 * a.rs))
    args = [(a.centre, v, a.rs, a.r0, a.K, a.qr, a.dphi, Nn, a.prec, None, a.phis) for _, v in jobs]
    params = dict(M=M, phis=a.phis, rs=a.rs, r0=a.r0, K=a.K, qr=a.qr, dphi=a.dphi, N=Nn, prec=a.prec, t=a.t, nweak=a.nweak)
    cache = {"params": params, "J": {}}
    if a.cache and os.path.exists(a.cache):
        cache = json.load(open(a.cache)); assert cache["params"] == json.loads(json.dumps(params)), "the cache was made with other parameters"
    todo = [(j, ar) for j, ar in zip(jobs, args) if j[0] not in cache["J"]][:a.max_jobs]
    if todo:
        with mp.get_context("spawn").Pool(a.procs) as pool:
            res = pool.map(_jump_job, [ar for _, ar in todo], chunksize=1)
        for (j, _), r in zip(todo, res): cache["J"][j[0]] = r
        if a.cache: json.dump(cache, open(a.cache, "w"))
    if [j[0] for j in jobs if j[0] not in cache["J"]]:
        print("jumps still to do; run again"); return 2
    Jv = {name: [mpmath.mpf(x) for x in cache["J"][name]] for name, _ in jobs}
    base = [Jv["centre"][i] / rn[i] for i in range(31)]
    print(f"singular values of the equilibrated Jacobian: " + " ".join(f"{float(x):.3e}" for x in sig))
    out = [["quantity", "value"]]; ok = True
    for r in range(a.nweak):
        kidx = n - 1 - r
        sp = [Jv[f"weak{kidx}p"][i] / rn[i] - base[i] for i in range(31)]; sm = [Jv[f"weak{kidx}m"][i] / rn[i] - base[i] for i in range(31)]
        lin = [(sp[i] - sm[i]) / (2 * t) for i in range(31)]; quad = [(sp[i] + sm[i]) / t ** 2 for i in range(31)]
        nl = float(mpmath.sqrt(sum(x ** 2 for x in lin))); nq = float(mpmath.sqrt(sum(x ** 2 for x in quad)))
        # the linear part should be sigma_k u_k: its norm is sigma_k
        rel = abs(nl - float(sig[kidx])) / float(sig[kidx])
        print(f"weak direction {kidx}: sigma = {float(sig[kidx]):.3e}; |linear part| from S(+t), S(-t) at t = {a.t}: {nl:.3e} (relative difference {rel:.2e}); "
              f"|quadratic part| = |S(t) + S(-t)| / t^2 = {nq:.3e}; so L along it is about {nq:.2e} and the zero-free radius of the quadratic model 2 sigma / L = {2 * float(sig[kidx]) / nq:.2e}")
        out += [[f"sigma_{kidx}", f"{float(sig[kidx]):.4e}"], [f"linear_part_{kidx}", f"{nl:.4e}"], [f"quadratic_part_{kidx}", f"{nq:.4e}"], [f"radius_quadratic_{kidx}", f"{2 * float(sig[kidx]) / nq:.4e}"]]
        ok = ok and rel < 0.05
    print("centre: |S| equilibrated = %.3e" % float(mpmath.sqrt(sum(x ** 2 for x in base))))
    print(("ok   " if ok else "FAIL ") + "the weak singular values agree with the linear parts of the probes to 5%")
    if a.csv:
        with open(a.csv, "w", newline="") as hh:
            csv.writer(hh, lineterminator="\n").writerows(out)
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("what", choices=["sum", "recur", "jump", "jac", "weak"])
    ap.add_argument("--centre", required=True); ap.add_argument("--csv"); ap.add_argument("--mutate", default=None)
    ap.add_argument("--tol", default="1e-30"); ap.add_argument("--N", type=int, default=60); ap.add_argument("--jcmp", type=int, default=25)
    ap.add_argument("--shifts", nargs="*", default=["1e-6"])
    ap.add_argument("--delta", default=""); ap.add_argument("--r0", type=float, default=0.008)
    ap.add_argument("--K", type=int, default=100); ap.add_argument("--rs", type=float, default=0.004); ap.add_argument("--phis", type=float, default=1.67); ap.add_argument("--qr", type=float, default=0.05); ap.add_argument("--dphi", type=float, default=0.05); ap.add_argument("--prec", type=int, default=400)
    ap.add_argument("--conv", action="store_true"); ap.add_argument("--cache"); ap.add_argument("--sig_floor", type=float, default=1e-21); ap.add_argument("--cols_cache"); ap.add_argument("--h_compare"); ap.add_argument("--h_cols", default="1e-20"); ap.add_argument("--t", default="1e-10"); ap.add_argument("--nweak", type=int, default=2); ap.add_argument("--habs", action="store_true"); ap.add_argument("--fd_only", action="store_true"); ap.add_argument("--compare_cache"); ap.add_argument("--trace", type=int, default=0); ap.add_argument("--only_s", action="store_true"); ap.add_argument("--max_jobs", type=int, default=1000); ap.add_argument("--rel", type=float, nargs="*", default=[1e-4, 1e-2]); ap.add_argument("--procs", type=int, default=3); ap.add_argument("--h", default="1e-7"); ap.add_argument("--kick", type=float, default=1e-6)
    a = ap.parse_args()
    if a.what in ("jump", "jac", "weak"): a.N = 0
    return {"sum": cmd_sum, "recur": cmd_recur, "jump": cmd_jump, "jac": cmd_jac, "weak": cmd_weak}[a.what](a)


if __name__ == "__main__":
    sys.exit(main())
