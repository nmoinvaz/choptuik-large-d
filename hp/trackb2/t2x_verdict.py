"""T2 amendment 3's verdict (hp/trackb2/PLAN.md, "Amendment 3", #1148), from t2_atstar.py's output files.

  checks    at D 10^3 and 4·10^3 (r_c = 0.7 n/998, 282 bits): max|F*| <= 1e-20 (10^-30 reported beside it), the Delta
            column against whole-path forward differences to 1e-3, q(2s)/q(s) in [3.6, 4.4]; the planted basin test
            passes (seeds 7, 8, 9: every estimate within 10x of Newton's ball radius over 10 directions)
  stop      kappa(4·10^3)/kappa(10^3) in [1/10, 10], CPU cost ratio of one residual plus Jacobian <= 2.0 (#1148's stop
            rule; the note's 1/3-3 and 1.4 reported), harmonic-7 gain ratio in [1/10, 10], basin ratio in [1/10, 10]
  controls  inside (D 10^3, x0' 0.9, read from leg 1's centre series, amendment 4; the series' tail at x0' below
            2^-(P-40)): sigma_min/sigma_max < 1e-40, and its gain-7 and basin ratios to D 10^3 each leave
            [1/10, 10]; r_c fixed at 0.7 (D 4·10^3, --only=cost, under a CPU cap of
            2.5 cost(10^3) + 60 s): its cost ratio > 2, or the cap kills it (exit 152, SIGXCPU); planted curv; and in
            each main run the Delta column x 1.01 (misses by more than 1e-3) and q without J d (ratio outside
            [3.6, 4.4])
  reported  x0 fixed in x at D 4·10^3 (xi1 0.09995, x0 = D 10^3's): its ratios to D 10^3

    python3 t2x_verdict.py DIR

Writes DIR/t2x_verdict.json, appends the rows not already there to DIR/../trackb2.csv (D, M, P, kappa, kappa_raw, cost_s, Delta_M,
Delta_record, diff, test; at X* Delta_M and Delta_record are both Delta*, and diff is max|F*|) and DIR/../trackb2_xstar.csv
(every quantity of the runs). Prints "(2) PASS" (go on to the harmonic levels), "(2) STOP B2" (a stop bar broke) or
"(2) FAIL" (a check failed or a control did not fire). Exit status 0, 2 and 1.
"""
import json
import os
import re
import sys

XI, RC = "0.09995", "0.7"


def load(d, name):
    fn = "%s/atstar_%s.json" % (d, name)
    return json.load(open(fn)) if os.path.exists(fn) else None


def inside(v, lo, hi):
    return v is not None and lo <= v <= hi


def main():
    d = sys.argv[1]
    res, fail, stop = {}, False, False

    def judge(name, ok, text):
        nonlocal fail
        res[name] = bool(ok)
        print("%s: %s -> %s" % (name, text, "ok" if ok else "FAIL"))
        fail |= not ok

    a, b = load(d, "D1000"), load(d, "D4000")
    for D, r in ((1000, a), (4000, b)):
        if r is None:
            judge("run_D%d" % D, False, "missing")
            continue
        judge("Fstar_D%d" % D, r["F_star"] <= 1e-20, "max|F*| %.2e (10^-30: %s)" % (r["F_star"], r["F_star"] <= 1e-30))
        judge("fd_D%d" % D, r["fd_Delta_rel"] <= 1e-3, "Delta column vs forward differences, rel %.2e" % r["fd_Delta_rel"])
        judge("quad_D%d" % D, inside(r["quad_ratio"], 3.6, 4.4), "q(2s)/q(s) %.4f" % r["quad_ratio"])
        judge("control_dcol_D%d" % D, r["fd_Delta_rel_control"] > 1e-3,
              "control: column x 1.01, rel %.2e must exceed 1e-3" % r["fd_Delta_rel_control"])
        judge("control_lin_D%d" % D, not inside(r["quad_ratio_control"], 3.6, 4.4),
              "control: q without J d, ratio %.4f must leave [3.6, 4.4]" % r["quad_ratio_control"])
    p, pc = load(d, "planted"), load(d, "planted_curv")
    judge("planted", p is not None and p["ok"], "missing" if p is None else "estimate / ball %s" % [
        "%.3g-%.3g" % (c["ratio_min"], c["ratio_max"]) for c in p["cases"]])
    judge("control_planted_curv", pc is not None and pc["control_fires"], "missing" if pc is None else
          "estimate / ball %.3g-%.3g must leave [1/10, 10]" % (pc["cases"][0]["ratio_min"],
                                                                pc["cases"][0]["ratio_max"]))
    cp = load(d, "D1000_inside")
    if cp is not None:  # amendment 4: recorded as invalid, judged neither way
        res["inside_path_invalid"] = dict(unconverged=cp["unconverged"], sigma_ratio=cp["sigma_ratio"])
        print("inside read through the path: INVALID (a step's Newton residual left at %.2e), not judged" %
              cp["unconverged"])
    ci = load(d, "D1000_inside_series")
    judge("control_inside_read", ci is not None and ci["x0_tail_ok"], "missing" if ci is None else
          "the centre series' tail at x0' %.2e must be below 2^-(P-40)" % ci["leg1_tail"])
    judge("control_inside", ci is not None and ci["control_fires"], "missing" if ci is None else
          "sigma_min/sigma_max %.3e must be < 1e-40" % ci["sigma_ratio"])
    if ci is not None and a is not None:
        gi, bi = ci["gain_Delta_harm"]["7"] / a["gain_Delta_harm"]["7"], ci["basin"] / a["basin"]
        res.update(control_inside_gain7_ratio=gi, control_inside_basin_ratio=bi)
        judge("control_inside_gain7", not inside(gi, 0.1, 10), "inside's gain-7 ratio to D 10^3 %.3g must leave "
              "[1/10, 10]" % gi)
        judge("control_inside_basin", not inside(bi, 0.1, 10), "inside's basin ratio to D 10^3 %.3g must leave "
              "[1/10, 10]" % bi)
    if a and b:
        kr, krr = b["kappa"] / a["kappa"], b["kappa_raw"] / a["kappa_raw"]
        cr, cw = b["cost_cpu_s"] / a["cost_cpu_s"], b["cost_s"] / a["cost_s"]
        sr = b["work"]["series"] / a["work"]["series"]
        g = b["gain_Delta_harm"]["7"] / a["gain_Delta_harm"]["7"]
        br = b["basin"] / a["basin"]
        res.update(kappa_ratio=kr, kappa_raw_ratio=krr, cost_cpu_ratio=cr, cost_wall_ratio=cw, series_ratio=sr,
                   gain7_ratio=g, basin_ratio=br)
        bars = dict(kappa=inside(kr, 0.1, 10), cost=cr <= 2.0, gain7=inside(g, 0.1, 10), basin=inside(br, 0.1, 10))
        print("stop rule: kappa %.4g -> %.4g, ratio %.3f (raw %.4g -> %.4g, ratio %.3f) -> %s" % (
            a["kappa"], b["kappa"], kr, a["kappa_raw"], b["kappa_raw"], krr, "inside" if bars["kappa"] else "BROKEN"))
        print("stop rule: cost %.1f -> %.1f s CPU, ratio %.3f (wall %.3f, Taylor series %.3f) -> %s" % (
            a["cost_cpu_s"], b["cost_cpu_s"], cr, cw, sr, "inside" if bars["cost"] else "BROKEN"))
        print("note's predictions: kappa ratio in [1/3, 3] %s, cost ratio <= 1.4 %s" % (1 / 3 <= kr <= 3, cr <= 1.4))
        print("gain: harmonic 7 %.4e -> %.4e, ratio %.3f -> %s" % (
            a["gain_Delta_harm"]["7"], b["gain_Delta_harm"]["7"], g, "inside" if bars["gain7"] else "BROKEN"))
        print("basin: %.3e -> %.3e, ratio %.3f -> %s; e^(-pi 7 omega) %.3e, basin/prediction %.3g and %.3g" % (
            a["basin"], b["basin"], br, "inside" if bars["basin"] else "BROKEN", a["basin_pred"],
            a["basin_over_pred"], b["basin_over_pred"]))
        res["bars"] = bars
        stop = not all(bars.values())
        cx = load(d, "D4000_xi1" + XI)
        if cx is not None:  # reported, not a control
            gx, bx = cx["gain_Delta_harm"]["7"] / a["gain_Delta_harm"]["7"], cx["basin"] / a["basin"]
            kx, cxr = cx["kappa"] / a["kappa"], cx["cost_cpu_s"] / a["cost_cpu_s"]
            res.update(x0_in_x=dict(gain7_ratio=gx, basin_ratio=bx, kappa_ratio=kx, cost_ratio=cxr))
            print("reported: x0 fixed in x at D 4·10^3 (xi1 %s), against D 10^3: gain-7 ratio %.3g, basin ratio %.3g, "
                  "kappa ratio %.3g, cost ratio %.3g" % (XI, gx, bx, kx, cxr))
        cr_ = load(d, "D4000_rc" + RC)
        log = "%s/atstar_D4000_rc%s.log" % (d, RC)
        killed = os.path.exists(log) and re.search(r"^exit 152$", open(log).read(), re.M) is not None
        if cr_ is not None:
            rr = cr_["cost_cpu_s"] / a["cost_cpu_s"]
            res["control_rc_cost_ratio"] = rr
            judge("control_rc_fixed", rr > 2.0, "r_c fixed at 0.7: cost ratio %.3f must exceed 2" % rr)
        else:
            judge("control_rc_fixed", killed, "r_c fixed at 0.7: %s" % (
                "killed by the CPU cap (exit 152)" if killed else "no output and not killed by the cap"))
    else:
        print("stop-rule quantities: runs missing")
    verdict = "FAIL" if fail else ("STOP B2" if stop else "PASS")
    res["verdict"] = verdict
    print("(2) %s" % verdict)
    with open("%s/t2x_verdict.json" % d, "w") as fh:
        json.dump(res, fh, indent=1)
    keys = ("D", "xi1", "rc", "mutate", "bits", "F_star", "kappa", "kappa_raw", "cost_cpu_s", "cost_s", "gain7",
            "fd_Delta_rel", "q", "d", "quad_ratio", "curvature", "sigma_min", "basin", "basin_pred", "basin_over_pred")
    xs = "%s/../trackb2_xstar.csv" % d
    new = not os.path.exists(xs)
    have = open("%s/../trackb2.csv" % d).read() + (open(xs).read() if not new else "")
    with open("%s/../trackb2.csv" % d, "a") as fh, open(xs, "a") as fx:
        if new:
            fx.write(",".join(keys) + "\n")
        for name, tag in (("D1000", "T2x"), ("D4000", "T2x"), ("D1000_inside_series", "T2x inside (series)"),
                          ("D4000_xi1" + XI, "T2x x0 in x"), ("D4000_rc" + RC, "T2x rc 0.7")):
            r = load(d, name)
            if r is None:
                continue
            row = "%d,%d,%.1f,%.6g,%.6g,%.1f,%s,%s,%.3e,%s\n" % (
                r["D"], r["M"], r["digits"], r["kappa"], r["kappa_raw"], r["cost_cpu_s"], r["Delta_star"],
                r["Delta_star"], r["F_star"], tag)
            if row not in have:
                fh.write(row)
            r = dict(r, gain7=r["gain_Delta_harm"]["7"])
            row = ",".join("" if r.get(k) is None else str(r[k]) for k in keys) + "\n"
            if row not in have:
                fx.write(row)
    sys.exit({"PASS": 0, "FAIL": 1, "STOP B2": 2}[verdict])


if __name__ == "__main__":
    main()
