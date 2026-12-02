"""T2 of hp/trackb2/PLAN.md (#1148): a manufactured solution of form S through B2's system (M 8; D 10^3 and 4·10^3).

Y* and its source R* = E(Y*) come from t2_source.py (sympy). The path code (path.FormS, path.run) solves the forced
system E = R* along B2's path. With n = D - 2, x0 = xi1 n^(1/2) (xi1 0.2) and phi0 = 5 pi/8 (G0), the 2M + 1 rows are

  selection  Im u+(x0, theta_i), u = p + m (the fast mode's left eigenvector of form S's stiff (n/2) c (p + m) terms)
  gauge      c(theta_i, 1) - 1, from the centre series at x = 1
  phase      sum_i cos(theta_i) P_i

and the unknowns are P_i = n^(1/2) p1(theta_i), c0(theta_i) and Delta. Each Newton step evaluates the rows and their
exact-to-2^(-P/2) Jacobian in one pass: tangents carried along the path from per-order Jacobians at each step
(path.run(tangent=...)), the centre series' by forward differences. Newton starts from Delta* + s and P*, c0* with
relative noise s (seeded; --start=s, 1e-6 in PLAN's T2, 1e-20 in amendment (a), inside the basin its pre-check measured),
and stops at its floor (a step that cuts max|F| by less than 10x) or after 12 steps. Leg 2 starts at z = rc e^(i phi0),
with rc = 0.7 n/998 by default (fixed in xi^2 = z/n; PLAN.md amendment 2) or --rc. leg1_tail is the largest of leg 1's
last five terms at x_c (max over fields and lanes), against the bar 2^-(P - 40).

kappa (fixed before the run): the 2-norm condition number of the Jacobian whose selection rows are multiplied by
e^(-Pi(theta_i)), Pi = omega^-1 int_0^theta (P^2 - <P^2>) (INNER_STOKES's de-mixing, here at the lane theta_i, not at the
characteristic label theta_0), then turned into harmonics 1, 3, ..., M-1 (cos and sin parts) by the lanes' DFT, with each
harmonic level (2 rows), the gauge block and the phase row scaled to unit 2-norm. kappa_raw is that of the plain rows.
cost_s is one Newton step's wall time (rows and Jacobian), on one core; cost_cpu_s is its process CPU time, and work its
path steps, Taylor series and step Newton iterations. gain_Delta_harm is d Im u(x0)/dDelta by odd harmonic, the lanes'
DFT of the Jacobian's Delta column over the selection rows, at the last iterate.

Pass, at each D (PLAN.md T2): (i) |Delta - Delta*| <= 1e-30 and max|P - P*| <= 1e-30, the residual at least squaring
(r_(k+1) <= max(100 r_k^2, floor)) on every step that starts below 1e-8; (ii) and (iii) need two runs and are judged by
t2_verdict.py.

Controls (each must fire):
  --mutate=inside  rows read at the real x0' = 0.9: sigma_min/sigma_max of the Jacobian < 1e-40, and (i) not reached
  --mutate=source  R1 dropped (the c equation's source): |Delta - Delta*| stays above 1e-8
  --mutate=ray     phi0 = pi/4 (judged with --bits and --bits + 64 by t2_verdict.py: (ii) fails by more than 1e-10)

    python3 t2_mms.py --D=1000 [--bits=282] [--M=8] [--xi1=0.2] [--k=20] [--eta=0.15] [--K0=80] [--start=1e-6]
                      [--rc=0.7n/998] [--mutate=...] [--out=DIR]

Exit status 0 when (i) holds (a mutated run: when its control fires), 1 otherwise.
"""
import json
import random
import sys
import time

import mpmath as mp
from flint import acb, acb_mat, arb, ctx

import path as PA
import t2_source as T


def opts(argv):
    return dict(a[2:].partition("=")[::2] for a in argv if a.startswith("--"))


def tofloat(v):
    return float(v.mid()) if isinstance(v, arb) else float(v.real.mid())


def main():
    o = opts(sys.argv[1:])
    D, M, bits = int(o["D"]), int(o.get("M", "8")), int(o.get("bits", "282"))
    k, eta, K0 = int(o.get("k", "20")), float(o.get("eta", "0.15")), int(o.get("K0", "80"))
    mut = o.get("mutate", "")
    start = o.get("start", "1e-6")  # PLAN's T2: 1e-6; amendment (a): 1e-20, inside the basin
    rc = float(o["rc"]) if "rc" in o else 0.7 * (D - 2) / 998  # z of leg 2's start: fixed in xi^2 = z/n (amendment 2)
    ctx.prec = bits
    mp.mp.prec = bits
    S = T.make_source(arb)
    if mut == "source":
        S = dict(S, R1=lambda x, t, nn: x * 0)
    n = arb(D - 2)
    th = [arb.pi() * i / M for i in range(M)]
    Pst = [S["P"](arb(0), t, n) for t in th]
    c0st = [S["c0"](arb(0), t, n) for t in th]
    Dst = arb(T.CONSTS["Delta"])
    x0 = arb("0.9") if mut == "inside" else arb(o.get("xi1", "0.2")) * n.sqrt()
    phi0 = arb.pi() / 4 if mut == "ray" else 5 * arb.pi() / 8
    Nu = 2 * M + 1
    eps = arb(2) ** (-(bits // 2))
    one = acb(1)

    def evaluate(X):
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

        def csum(Cs, x):
            out = []
            for ser in Cs:
                v, xp = acb(0), acb(1)
                for kk in range(len(ser)):
                    v += ser[kk] * xp
                    xp *= x
                out.append(v)
            return out

        def C_t(x):
            b = csum(C, x)
            cols = []
            for Cu, e in Cp:
                cols.append([(a - c) / e for a, c in zip(csum(Cu, x), b)])
            return acb_mat(len(b), Nu, [PA.mid(cols[u][r]) for r in range(len(b)) for u in range(Nu)])

        def mk(mdl):
            dD = Dl * eps
            return PA.FormS(n, Dl + dD, M, P, c0, src=S), 2 * M, dD

        y, st, ex = PA.run(model, x0, phi0, sign=1, rc=rc, k=k, eta=eta, K0=K0, tangent=(C_t, mk))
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

    def kappas(J, X):
        A = mp.matrix([[mp.mpf(v.str(40, radius=False)) for v in row] for row in J])
        sv = mp.svd_r(A, compute_uv=False)
        k_raw = sv[0] / sv[sv.rows - 1]
        P = [mp.mpf(v.str(40, radius=False)) for v in X[:M]]
        thm = [mp.pi * i / M for i in range(M)]
        om = 2 * mp.pi / mp.mpf(X[2 * M].str(40, radius=False))
        # Pi(theta) = omega^-1 int_0^theta (P^2 - <P^2>): P^2 on the lanes is even, its DFT gives the integral
        P2 = [p * p for p in P]
        mean = sum(P2) / M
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
            for c in range(Nu):
                B[r, c] /= s
        sv2 = mp.svd_r(B, compute_uv=False)
        return float(sv2[0] / sv2[sv2.rows - 1]), float(k_raw), float(sv[sv.rows - 1] / sv[0])

    rnd = random.Random(1148)
    s0 = arb(start)
    X = [p * (1 + arb(rnd.uniform(-1, 1)) * s0) for p in Pst]
    X += [c * (1 + arb(rnd.uniform(-1, 1)) * s0) for c in c0st]
    X += [Dst + s0]
    hist = []
    t_all = time.time()
    for it in range(13):
        F, J, st = evaluate(X)
        fn = max(abs(f) for f in F)
        rec = dict(it=it, res=tofloat(fn), dDelta=tofloat(abs(X[2 * M] - Dst)),
                   dP=max(tofloat(abs(X[i] - Pst[i])) for i in range(M)),
                   dc0=max(tofloat(abs(X[M + i] - c0st[i])) for i in range(M)), cost_s=round(st["cost_s"], 1), cost_cpu_s=round(st["cost_cpu_s"], 1),
                   steps=st["steps"], series=st["series"], newton=st["newton"], floor=st.get("floor"),
                   unconverged=st.get("unconverged"), halvings=st.get("halvings", 0), leg1_tail=st.get("leg1_tail"))
        hist.append(rec)
        print(json.dumps(rec))
        sys.stdout.flush()
        if mut == "inside" and it == 0:
            kap, kraw, smin = kappas(J, X)
            rec.update(kappa=kap, kappa_raw=kraw, sigma_ratio=smin)
            print("inside: sigma_min/sigma_max %.3e" % smin)
        if it > 0 and hist[-1]["res"] > hist[-2]["res"] / 10:
            break  # the floor: a step that cut max|F| by less than 10x
        if rec["res"] <= 2.0 ** (-(bits - 40)):
            break
        Jm = acb_mat(Nu, Nu, [acb(J[r][c]) for r in range(Nu) for c in range(Nu)])
        dX = Jm.solve(acb_mat(Nu, 1, [acb(-f) for f in F]))
        X = [(X[u] + dX[u, 0].real).mid() for u in range(Nu)]
    kap, kraw, smin = kappas(J, X)
    # d Im u(x0)/dDelta by odd harmonic: the DFT of the Jacobian's Delta column over the selection rows
    thm = [mp.pi * i / M for i in range(M)]
    dcol = [mp.mpf(J[i][2 * M].str(30, radius=False)) for i in range(M)]
    gain = {}
    for h in range(1, M, 2):
        a = 2 * sum(dcol[i] * mp.cos(h * thm[i]) for i in range(M)) / M
        b = 2 * sum(dcol[i] * mp.sin(h * thm[i]) for i in range(M)) / M
        gain[str(h)] = float(mp.sqrt(a * a + b * b))
    last = hist[-1]
    sq = all(b["res"] <= max(100 * a["res"] ** 2, 2.0 ** (-(bits - 30))) for a, b in zip(hist, hist[1:])
             if a["res"] <= 1e-8)
    reach = min(h["dDelta"] for h in hist) <= 1e-30 and min(h["dP"] for h in hist) <= 1e-30
    ok_i = reach and sq
    out = dict(D=D, M=M, bits=bits, digits=round(bits * 0.30103, 1), mutate=mut, k=k, eta=eta, K0=K0, rc=rc,
               Delta=X[2 * M].str(45, radius=False), Delta_star=T.CONSTS["Delta"],
               dDelta=min(h["dDelta"] for h in hist), dP=min(h["dP"] for h in hist), squaring=sq, pass_i=ok_i,
               kappa=kap, kappa_raw=kraw, sigma_ratio=smin, cost_s=hist[-1]["cost_s"],
               cost_cpu_s=hist[-1]["cost_cpu_s"], work=dict((q, hist[-1][q]) for q in ("steps", "series", "newton")),
               gain_Delta_harm=gain, start=start, leg1_tail=hist[-1]["leg1_tail"],
               leg1_tail_ok=hist[-1]["leg1_tail"] <= 2.0 ** (-(bits - 40)), hist=hist,
               time_s=round(time.time() - t_all, 1))
    if mut == "inside":
        fired = smin < 1e-40 and not ok_i
    elif mut == "source":
        fired = min(h["dDelta"] for h in hist[1:]) > 1e-8 if len(hist) > 1 else hist[0]["dDelta"] > 1e-8
    else:
        fired = None
    out["control_fires"] = fired
    print(json.dumps({k_: v for k_, v in out.items() if k_ != "hist"}))
    print("T2 D %d bits %d%s: %s" % (D, bits, (" mutate=" + mut) if mut else "",
                                     ("control FIRES (as required)" if fired else "control DOES NOT FIRE")
                                     if fired is not None else ("(i) PASS" if ok_i else "(i) FAIL")))
    if "out" in o:
        with open("%s/t2_D%d_b%d%s.json" % (o["out"], D, bits, ("_" + mut) if mut else ""), "w") as fh:
            json.dump(out, fh, indent=1)
    sys.exit(0 if (fired if fired is not None else ok_i) else 1)


if __name__ == "__main__":
    main()
