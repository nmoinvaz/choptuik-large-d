#!/usr/bin/env python3
"""#668: the gate's residuals as pulls against k, for the best members of E6 on the real series and on a plant.

    python3 pulls.py OUTDIR [--mutate=err_x0.1] [--allow_unraw]

Why. The real series fails E6's gate in every member (smallest chi2/nu 34, I668-macm3/step1), while the plants pass. Either
the measured errors are underestimated (about sqrt(34) = 5.8x), or the members' form misses the real series. This splits the
two by showing where in k the misfit sits.

Pull. A member's equation n (n = lp+1..20) holds a_0..a_(n+2), a_k = k! sigma_k. Its residual r_n of the weighted fit has the
variance V_n propagated from the measured errors of the a_k it holds (pade_farend_w.row_var), and the gate's chi2 is the sum of
|r_n|^2 / V_n. The pull of equation n is |r_n| / sqrt(V_n), plotted against k = n + 2, the highest coefficient the equation
holds. Sum of pull^2 over n = the member's chi2 (checked here to 1e-30). Best members: the three of smallest chi2/nu with
nu >= 1 at each point (the gate's own order).

Reading, written before any pull was computed (t5's rule, with numbers added here):
  TOP    at a point, each of its three best members has at least half of its chi2 in the equations with k >= 21 (n = 19, 20,
         that is sigma_21, sigma_22 and the sigma_23, sigma_24 of the extended scan #549 would refine), and their pulls peak at
         the same k (within 1) -> the errors there are underestimated: #549 is the next task.
  SPREAD otherwise at a point -> the members' form misses the real series.
  The verdict is TOP if all four points are TOP, SPREAD if all four are SPREAD, MIXED otherwise (reported as such).
Control (must fail). D1, a plant with the measured-error noise (draws 547000+i, i < 10), its three best members per draw:
  the rms pull at each k is within 0.3..3 (O(1)). --mutate=err_x0.1 builds the weights from 0.1 x the measured errors, the draws
  still at the measured ones: the pulls then must leave that band (rms about 10 at k >= 5), so the control must fail.

Writes OUTDIR/pulls.csv (one row per series, member, equation), pulls_members.csv (one row per series and member: chi2, nu, the
share of chi2 at k >= 21, the k of the peak), pulls_control.csv (rms pull per k on D1), and the verdicts on stdout.
"""
import csv
import math
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "hp"))
import pade_farend as pf                                               # noqa: E402
import pade_farend_w as pw                                             # noqa: E402
import pade_geometry as pg                                             # noqa: E402

TOP_K = 21
SHARE = 0.5
BAND = (0.3, 3.0)
N_BEST = 3


def member_pulls(sig, eps, wscale=1.0):
    """[(degs, lp, nu, chi2, [(k, pull)])] of every E6 member with nu >= 1; the weights from wscale x eps"""
    mp.mp.dps = pw.DPS
    sig = [mp.mpc(z) for z in sig[:pw.N_COEF]]
    a = [mp.factorial(k) * sig[k] for k in range(pw.N_COEF)]
    ew = [mp.mpf(float(x)) * mp.mpf(wscale) for x in eps[:pw.N_COEF]]
    s = [ew[k] * abs(a[k]) for k in range(pw.N_COEF)]
    out = []
    for degs, lp, nmax in pw.members("E6"):
        f = pw.fit(a, s, degs, lp, nmax, "weighted")
        nu = (nmax - lp) - (sum(d + 1 for d in degs) - 1)
        if f is None or nu < 1:
            continue
        rows, cols, x, V, chi2 = f
        _, _, A, b = pw.eqs(a, degs, lp, nmax)
        r = A * x - b
        pulls = [(n + 2, float(abs(r[i]) / mp.sqrt(V[i]))) for i, n in enumerate(rows)]
        tot = mp.fsum(abs(r[i]) ** 2 / V[i] for i in range(len(rows)))
        if abs(tot - chi2) > mp.mpf("1e-30") * max(1, chi2):
            raise SystemExit(f"{degs} lp {lp}: sum of pull^2 {tot} differs from chi2 {chi2}")
        out.append((degs, lp, nu, float(chi2), pulls))
    return out


def best(ms):
    return sorted(ms, key=lambda m: m[3] / m[2])[:N_BEST]


def summary(m):
    degs, lp, nu, chi2, pulls = m
    top = sum(p * p for k, p in pulls if k >= TOP_K)
    kpk = max(pulls, key=lambda kp: kp[1])[0]
    return dict(degs="/".join(map(str, degs)), lp=lp, nu=nu, chi2=chi2, chi2_over_nu=chi2 / nu, share_k_ge_21=top / chi2 if chi2 else 0.0,
                k_of_peak=kpk, max_pull=max(p for _, p in pulls))


def point_verdict(ms):
    sm = [summary(m) for m in ms]
    top = all(s["share_k_ge_21"] >= SHARE for s in sm) and max(s["k_of_peak"] for s in sm) - min(s["k_of_peak"] for s in sm) <= 1
    return "TOP" if top else "SPREAD", sm


def main(argv):
    from raw_out import pop_allow, require_raw
    allow = pop_allow(argv)
    mut = next((a.split("=", 1)[1] for a in argv if a.startswith("--mutate=")), None)
    out = [a for a in argv if not a.startswith("--")][0]
    require_raw(os.path.join(out, "x.csv"), allow=allow)
    os.makedirs(out, exist_ok=True)
    pg.NOISE_MODE = "measured"
    tag = f"_mutate_{mut}" if mut else ""
    wscale = 0.1 if mut == "err_x0.1" else 1.0
    pr, mr, verdicts = [], [], {}
    if not mut:
        for lab, d in pg.REAL.items():
            for wf, sig in pg.load_scan(d).items():
                ms = member_pulls(sig, pw.eps_of(wf))
                v, sm = point_verdict(best(ms))
                verdicts[f"{lab} wf {wf}"] = v
                for rank, (m, s) in enumerate(zip(best(ms), sm), 1):
                    mr.append(dict(series=f"real {lab} wf {wf}", rank=rank, **s))
                    for k, p in m[4]:
                        pr.append(dict(series=f"real {lab} wf {wf}", rank=rank, degs=s["degs"], lp=m[1], k=k, pull=p))
                print(f"real {lab} wf {wf}: {v}; " + "; ".join(f"{s['degs']} lp {s['lp']} chi2/nu {s['chi2_over_nu']:.1f} share(k>=21) "
                                                              f"{s['share_k_ge_21']:.2f} peak k {s['k_of_peak']} max pull {s['max_pull']:.1f}" for s in sm))
                sys.stdout.flush()
    # the control: D1 with measured-error noise, rms pull per k over the draws' three best members
    real = pg.load_scan(pg.REAL["J1250"])
    kind, wf, R, dex, stretch, _ = pf.PLANTS["D1 chord2"]
    sig0 = [mp.mpc(z) for z in pf.FarPlant(wf, kind, real[wf], R, dex, stretch).sigma()[:pw.N_COEF]]
    eps = pw.eps_of(wf)
    acc = {}
    for i in range(pw.NSEED):
        mp.mp.dps = pw.DPS
        sig = [mp.mpc(z) for z in pg.noisy(sig0, pw.SEED_547 + i, eps)]
        for m in best(member_pulls(sig, eps, wscale)):
            for k, p in m[4]:
                acc.setdefault(k, []).append(p)
                pr.append(dict(series=f"D1 draw {i}" + tag, rank=0, degs="/".join(map(str, m[0])), lp=m[1], k=k, pull=p))
    ctl = [dict(k=k, rms_pull=math.sqrt(sum(p * p for p in v) / len(v)), n=len(v)) for k, v in sorted(acc.items())]
    inband = all(BAND[0] <= c["rms_pull"] <= BAND[1] for c in ctl)
    for name, rows in (("pulls" + tag + ".csv", pr), ("pulls_members" + tag + ".csv", mr), ("pulls_control" + tag + ".csv", ctl)):
        if rows:
            with open(os.path.join(out, name), "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0]))
                w.writeheader()
                w.writerows(rows)
    print("control D1: rms pull per k " + " ".join(f"{c['k']}:{c['rms_pull']:.2f}" for c in ctl))
    print(f"control D1 (weights at {wscale} x the measured errors): every rms pull within {BAND}: {inband}")
    if mut:
        print(f"mutation {mut}: {'FIRED' if not inband else 'DID NOT FIRE'}")
        return 0 if not inband else 2
    vs = list(verdicts.values())
    overall = "TOP" if all(v == "TOP" for v in vs) else ("SPREAD" if all(v == "SPREAD" for v in vs) else "MIXED")
    print(f"verdicts: {verdicts}  overall {overall}")
    return 0 if inband else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
