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
import sys
import time

from flint import acb, acb_mat, arb

import t2_core as C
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
    pb = C.Problem(D, M=M, bits=bits, xi1=o.get("xi1", "0.2"), rc=float(o["rc"]) if "rc" in o else None, k=k, eta=eta,
                   K0=K0, mutate=mut)
    rc, Nu, Pst, c0st, Dst = pb.rc, pb.Nu, pb.Pst, pb.c0st, pb.Dst
    evaluate, kappas = pb.evaluate, pb.kappas

    X = pb.start(start)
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
    gain = pb.gains(J)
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
