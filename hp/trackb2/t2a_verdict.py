"""T2 amendment (a)'s verdict (hp/trackb2/PLAN.md, "T2 amendment (a)", #1148), from t2_mms.py's output files.

  (i)    each run at D 10^3 and 4·10^3, at 282 and 346 bits: t2_mms.py's pass_i
  (ii)   at each D: |Delta(282) - Delta(346)| <= 1e-30
  stop   at 282 bits: kappa(4·10^3)/kappa(10^3) in [1/10, 10] and cost(4·10^3)/cost(10^3) <= 2.0, with cost the CPU
         seconds of the last Newton step (#1148's stop rule); the note's 1/3-3 and 1.4, the raw kappa's ratio and the
         ratio of the path's Taylor series counts are reported beside them
  gain   harmonic 7 of d Im u(x0)/dDelta (the Jacobian's Delta column, at the solution): ratio 4·10^3 / 10^3 <= 10
  controls  inside and source at D 10^3, 282 bits: t2_mms.py's control_fires; ray at D 4·10^3: (ii) fails by more than
         1e-10, or a run does not reach (i)
  cross-check  the Jacobian's harmonic-7 gain against the forward differences of t2gain2.py/t2gain4.py (--fd=D:value,...),
         to 1e-3 relative; reported, a miss is a discrepancy to report
  leg 1  each run's leg-1 tail against 2^-(P - 40) (amendment 2); reported

    python3 t2a_verdict.py DIR [--fd=1000:1.33e14,4000:...]

reads DIR/t2_D<D>_b<bits>[_<mutate>].json; writes DIR/t2a_verdict.json and appends the runs' rows to DIR/trackb2.csv
(D, M, P, kappa, kappa_raw, cost_s, Delta_M, Delta_record, diff, test). Prints one of: "(a) PASS" (go on to the harmonic
levels), "(a) STOP B2" (the stop rule or the gain bar broke) or "(a) FAIL" ((i), (ii) or a control failed). Exit status
0 for PASS, 1 for FAIL, 2 for STOP B2.
"""
import json
import os
import sys

import mpmath as mp

mp.mp.dps = 60


def load(d, D, b, mut=""):
    fn = "%s/t2_D%d_b%d%s.json" % (d, D, b, ("_" + mut) if mut else "")
    return json.load(open(fn)) if os.path.exists(fn) else None


def main():
    d = sys.argv[1]
    o = dict(a[2:].partition("=")[::2] for a in sys.argv[2:] if a.startswith("--"))
    fd = dict((int(k), float(v)) for k, v in (p.split(":") for p in o["fd"].split(","))) if o.get("fd") else {}
    res, fail, stop = {}, False, False
    runs = {(D, b): load(d, D, b) for D in (1000, 4000) for b in (282, 346)}
    for (D, b), r in runs.items():
        good = r is not None and r["pass_i"]
        res["i_D%d_b%d" % (D, b)] = good
        print("(i) D %d %d bits: %s" % (D, b, "missing" if r is None else ("PASS" if good else "FAIL")))
        fail |= not good
        if r is not None and r.get("leg1_tail") is not None:
            res["leg1_tail_D%d_b%d" % (D, b)] = r["leg1_tail"]
            print("    leg 1's tail at r_c %.4f: %.2e against 2^-(P-40) = %.2e -> %s (reported)" % (
                r["rc"], r["leg1_tail"], 2.0 ** (-(b - 40)), "below" if r["leg1_tail_ok"] else "ABOVE"))
    for D in (1000, 4000):
        r1, r2 = runs[(D, 282)], runs[(D, 346)]
        v = float(abs(mp.mpf(r1["Delta"]) - mp.mpf(r2["Delta"]))) if r1 and r2 else None
        good = v is not None and v <= 1e-30
        res["ii_D%d" % D] = v
        print("(ii) D %d: |Delta(282) - Delta(346)| = %s -> %s" % (D, v, "PASS" if good else "FAIL"))
        fail |= not good
    a, b = runs[(1000, 282)], runs[(4000, 282)]
    if a and b:
        kr, krr = b["kappa"] / a["kappa"], b["kappa_raw"] / a["kappa_raw"]
        cr, cw = b["cost_cpu_s"] / a["cost_cpu_s"], b["cost_s"] / a["cost_s"]
        sr = b["work"]["series"] / a["work"]["series"]
        g = b["gain_Delta_harm"]["7"] / a["gain_Delta_harm"]["7"]
        res.update(kappa_ratio=kr, kappa_raw_ratio=krr, cost_cpu_ratio=cr, cost_wall_ratio=cw, series_ratio=sr,
                   gain7_ratio=g, kappa=[a["kappa"], b["kappa"]], kappa_raw=[a["kappa_raw"], b["kappa_raw"]],
                   cost_cpu_s=[a["cost_cpu_s"], b["cost_cpu_s"]], gain7=[a["gain_Delta_harm"]["7"],
                                                                         b["gain_Delta_harm"]["7"]])
        k_ok, c_ok, g_ok = 0.1 <= kr <= 10, cr <= 2.0, g <= 10
        print("stop rule: kappa ratio %.3f (raw %.3f) -> %s; cost ratio %.3f CPU (wall %.3f, Taylor series %.3f) -> %s"
              % (kr, krr, "inside" if k_ok else "BROKEN", cr, cw, sr, "inside" if c_ok else "BROKEN"))
        print("note's predictions: kappa ratio in [1/3, 3] %s, cost ratio <= 1.4 %s" % (
            1 / 3 <= kr <= 3, cr <= 1.4))
        print("gain: harmonic 7 of dIm u(x0)/dDelta %.4e (D 1000), %.4e (D 4000), ratio %.3f -> %s" % (
            a["gain_Delta_harm"]["7"], b["gain_Delta_harm"]["7"], g, "inside" if g_ok else "BROKEN (> 10)"))
        stop = not (k_ok and c_ok and g_ok)
        for D, r in ((1000, a), (4000, b)):
            if D in fd:
                rel = abs(r["gain_Delta_harm"]["7"] / fd[D] - 1)
                res["fd_rel_D%d" % D] = rel
                print("cross-check D %d: Jacobian %.4e vs forward differences %.4e, rel %.1e -> %s" % (
                    D, r["gain_Delta_harm"]["7"], fd[D], rel, "agree" if rel <= 1e-3 else "DISCREPANCY"))
    else:
        print("stop-rule quantities: runs missing")
        fail = True
    for D, mut in ((1000, "inside"), (1000, "source")):
        r = load(d, D, 282, mut)
        fired = r is not None and bool(r["control_fires"])
        res["control_" + mut] = fired
        print("control %s (D %d): %s" % (mut, D, "FIRES (as required)" if fired else
                                         ("missing" if r is None else "DOES NOT FIRE")))
        fail |= not fired
    ra, rb = load(d, 4000, 282, "ray"), load(d, 4000, 346, "ray")
    if ra and rb:
        diff = float(abs(mp.mpf(ra["Delta"]) - mp.mpf(rb["Delta"])))
        fired = diff > 1e-10 or not (ra["pass_i"] and rb["pass_i"])
        res["ray_diff"] = diff
        print("control ray (D 4000): |Delta(282) - Delta(346)| = %.3e, (i) %s/%s -> %s" % (
            diff, ra["pass_i"], rb["pass_i"], "FIRES (as required)" if fired else "DOES NOT FIRE"))
    else:
        fired = False
        print("control ray: runs missing")
    res["control_ray"] = fired
    fail |= not fired
    verdict = "FAIL" if fail else ("STOP B2" if stop else "PASS")
    res["verdict"] = verdict
    print("(a) %s" % verdict)
    with open("%s/t2a_verdict.json" % d, "w") as fh:
        json.dump(res, fh, indent=1)
    with open("%s/trackb2.csv" % d, "a") as fh:
        for D in (1000, 4000):
            for b in (282, 346):
                for mut in ("", "inside", "source", "ray"):
                    r = load(d, D, b, mut)
                    if r:
                        fh.write("%d,%d,%.1f,%.6g,%.6g,%.1f,%s,%s,%.3e,%s\n" % (
                            D, r["M"], r["digits"], r["kappa"], r["kappa_raw"], r["cost_cpu_s"], r["Delta"][:40],
                            r["Delta_star"], r["dDelta"], "T2a" + ((" " + mut) if mut else "")))
    sys.exit({"PASS": 0, "FAIL": 1, "STOP B2": 2}[verdict])


if __name__ == "__main__":
    main()
