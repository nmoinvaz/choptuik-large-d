"""Gate 1 of #1154 (hp/trackb2/PLAN_START.md): can an epsilon = 1/n continuation from D = infinity keep B2's
predictor error below the level basins, in at most 60 steps and 2 days of CPU?

    python3 gate1_eps.py [--csv=hp/data/delta_all.csv] [--out=FILE.json]

Inputs: the ladder records of delta_all.csv (kind direct, D >= 400, err <= 1e-24, M 32 and 48), the bars of
trackb2_levels.csv and trackb2_xstar.csv, and the stored start (eps0 2e-5, the M 5 -> fit differences of Delta_1 and
Delta_2). Exits 0 when every control behaves as registered, whatever gate 1's verdict; 1 when a control misbehaves.
Polynomial extrapolation error: the Newton remainder (Hildebrand, Introduction to Numerical Analysis, 1956, ch. 2).
"""
import csv
import json
import math
import os
import random
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
EPS_END = 1.0 / 998
EVAL_S = 275.0
MAX_STEPS, MAX_CPU_S = 60, 2 * 86400.0
PMAX = 12
RS = [1.05 * (4 / 1.05) ** (i / 56) for i in range(57)]
DINF, D1_M5, D1_FIT, D2_M5, D2_FIT = "1.643893745125357513722869", "10.4023", "10.3753", "-50.06", "-49.1685"


def opts(argv):
    return dict(a[2:].partition("=")[::2] for a in argv if a.startswith("--"))


def ladder(path):
    pts = []
    for r in csv.DictReader(open(path)):
        if r["kind"] != "direct" or r["M"] not in ("32", "48") or not r["err"]:
            continue
        D, err = mp.mpf(r["D"]), mp.mpf(r["err"])
        if D >= 400 and err <= mp.mpf("1e-24"):
            pts.append((1 / (D - 2), mp.mpf(r["Delta"]), err))
    return sorted(pts)


def wfit(pts, K):
    """weighted least squares of Delta(eps) = sum_k a_k eps^k, k <= K; eps scaled by its largest value"""
    em = max(p[0] for p in pts)
    A = mp.matrix([[(e / em) ** k / w for k in range(K + 1)] for e, _, w in pts])
    b = mp.matrix([v / w for _, v, w in pts])
    x = mp.qr_solve(A, b)[0]
    a = [x[k] / em ** k for k in range(K + 1)]
    res = [abs(sum(a[k] * e ** k for k in range(K + 1)) - v) / w for e, v, w in pts]
    return a, max(res)


def fit(pts):
    """smallest K whose residuals are within 10x err; the relative coefficients and the geometric envelope"""
    N, K, ok = len(pts), None, True
    for k in range(1, N - 1):
        a, rr = wfit(pts, k)
        if rr <= 10:
            K = k
            break
    if K is None:
        K, ok = N - 2, False
        a, rr = wfit(pts, K)
    rel = [x / a[0] for x in a]
    ks = list(range(1, K)) if K >= 3 else list(range(1, K + 1))
    y = [math.log(abs(float(rel[k]))) for k in ks]
    if len(ks) == 1:
        R = 1 / math.exp(y[0])
    else:
        kb, yb = sum(ks) / len(ks), sum(y) / len(y)
        R = math.exp(-sum((k - kb) * (v - yb) for k, v in zip(ks, y)) / sum((k - kb) ** 2 for k in ks))
    c = max(abs(float(rel[k])) * R ** k for k in range(1, K + 1))
    return dict(K=K, ok=ok, resid_over_err=float(rr), a=[mp.nstr(x, 40) for x in a],
                rel=[float(x) for x in rel], R=R, c=c)


def l10(x):
    return math.log10(x) if x > 0 else -math.inf


def schedule(eps_s, r, p, ET, la, bars, cap=700):
    """seeds and steps of one schedule: (list of (eps, log10 error, kind), why), the list None when a step exceeds the
    level bar ("bar") or the schedule passes cap steps ("long")"""
    lv = bars[0]
    eps = [eps_s * r ** -j for j in range(p, -1, -1)]
    out = [(e, l10(ET(e)), "seed") for e in eps]
    if any(v > lv for _, v, _ in out):
        return None, "bar"
    A = la(p + 1) + sum(math.log10(1 - r ** -i) for i in range(1, p + 2))
    while eps[-1] < EPS_END * (1 - 1e-12):
        if len(out) >= cap:
            return None, "long"
        en = r * eps[-1]
        if en < EPS_END:
            lg = A + (p + 1) * math.log10(en)
        else:
            en = EPS_END
            lg = la(p + 1) + sum(math.log10(en - e) for e in eps[-(p + 1):])
        if lg > lv:
            return None, "bar"
        out.append((en, lg, "step"))
        eps.append(en)
    return out, ""


def cost(sch, bars):
    ev = sum(3 if lg <= bars[1] else 150 for _, lg, _ in sch)
    return ev, ev * EVAL_S


def search(ET, la, bars):
    """best feasible schedule by CPU among those within the step cap; also the best overall and the fewest steps"""
    lv = 10 ** bars[0]
    if ET(0.0) > lv:
        return dict(feasible=False, reason="E_T(0) = %.2e is above the level bar %.2e" % (ET(0.0), lv))
    if ET(EPS_END) <= lv:
        hi = EPS_END
    else:
        lo, up = -300.0, math.log10(EPS_END)
        if ET(10 ** lo) > lv:
            return dict(feasible=False, reason="E_T is above the level bar down to eps 1e-300")
        while up - lo > 1e-6:
            m = (lo + up) / 2
            lo, up = (m, up) if ET(10 ** m) <= lv else (lo, m)
        hi = 10 ** lo
    best, best_any, fewest, whys = None, None, None, set()
    for i in range(161):
        es = hi * 10 ** (-0.25 * i)
        for p in range(PMAX + 1):
            for r in RS:
                sch, why = schedule(es, r, p, ET, la, bars)
                if sch is None:
                    whys.add(why)
                    continue
                ev, cs = cost(sch, bars)
                rec = dict(eps_s=es, r=r, p=p, steps=len(sch), evaluations=ev, cpu_s=cs,
                           nested=sum(1 for _, lg, _ in sch if lg > bars[1]))
                if best_any is None or cs < best_any["cpu_s"]:
                    best_any = rec
                if fewest is None or (rec["steps"], cs) < (fewest["steps"], fewest["cpu_s"]):
                    fewest = rec
                if rec["steps"] <= MAX_STEPS and (best is None or cs < best["cpu_s"]):
                    best = rec
    res = dict(eps_s_max=hi, best=best, best_any_steps=best_any, fewest_steps=fewest)
    res["feasible"] = best is not None and best["cpu_s"] <= MAX_CPU_S
    if not res["feasible"]:
        res["reason"] = ("no schedule meets the level bar within 700 steps (%s)" % ", ".join(sorted(whys))
                         if best_any is None else "no schedule within %d steps" % MAX_STEPS if best is None else
                         "the cheapest within %d steps needs %.2f days" % (MAX_STEPS, best["cpu_s"] / 86400))
    return res


def taylor(e0, d1, d2, a3):
    return lambda e: e0 + d1 * e + d2 * e * e + a3 * e ** 3


def envelope(c, R):
    return lambda k: math.log10(c) - k * math.log10(R)


def actual_errors(rec, ET_terms, Rtrue, bars):
    """planted f = sum_k R^-k eps^k = 1/(1 - eps/R): the actual Taylor and extrapolation errors along rec's schedule,
    by Lagrange interpolation at 30 digits beyond each error plus the digits its basis cancels, log10 sum |L_j|"""
    e0, d1, d2 = ET_terms
    sch = schedule(rec["eps_s"], rec["r"], rec["p"], taylor(e0, d1, d2, 1.0), envelope(1.0, 1.0), bars)[0]
    out, p = [], rec["p"]

    def basis(xs, E):
        return [mp.fprod((E - xm) / (xj - xm) for m_, xm in enumerate(xs) if m_ != j) for j, xj in enumerate(xs)]

    for i, (e, lg, kind) in enumerate(sch):
        lam = 0
        if kind == "step":
            mp.mp.dps = 30
            lam = int(mp.ceil(mp.log10(sum(abs(v) for v in basis([mp.mpf(x) for x, _, _ in sch[i - p - 1:i]],
                                                                    mp.mpf(e))))))
        mp.mp.dps = max(30, int(-lg) + 30 + max(lam, 0) + int(-math.log10(e)))
        E = mp.mpf(e)
        f = lambda x: 1 / (1 - x / Rtrue)
        if kind == "seed":
            act = abs(f(E) - (1 + E / Rtrue + E ** 2 / Rtrue ** 2))
        else:
            xs = [mp.mpf(x) for x, _, _ in sch[i - p - 1:i]]
            act = abs(sum(f(xj) * L for xj, L in zip(xs, basis(xs, E))) - f(E))
        out.append((kind, e, lg, float(mp.log10(act)) if act > 0 else -math.inf))
    mp.mp.dps = 80
    return out


def planted_ladder(pts, c, R, seed=1154):
    rnd = random.Random(seed)
    d0 = mp.mpf(DINF)
    return [(e, d0 * (1 + sum(c * mp.mpf(R) ** -k * e ** k for k in range(1, 80))) + w * mp.mpf(rnd.gauss(0, 1)), w)
            for e, _, w in pts]


def main():
    o = opts(sys.argv[1:])
    mp.mp.dps = 80
    root = os.path.normpath(os.path.join(HERE, "..", ".."))
    pts = ladder(o.get("csv", os.path.join(root, "hp", "data", "delta_all.csv")))
    lv_rows = [r for r in csv.DictReader(open(os.path.join(HERE, "trackb2_levels.csv")))
               if r["D"] == "1000" and r["test"] == "T2b probe xi 0.2" and r["basin_own_rel"]]
    xs = [r for r in csv.DictReader(open(os.path.join(HERE, "trackb2_xstar.csv")))
          if r["D"] == "1000" and r["xi1"] == "0.2" and not r["mutate"] and r["basin"]]
    level = min(float(r["basin_own_rel"]) for r in lv_rows) / 10
    plain = float(xs[0]["basin"]) / 10
    bars = (math.log10(level), math.log10(plain))
    out = dict(points=len(pts), D=[float(1 / e + 2) for e, _, _ in pts], level_bar=level, plain_bar=plain)
    print("ladder: %d points, D %.0f to %.0f; bars: level %.2e, plain %.2e" % (
        len(pts), 1 / float(pts[-1][0]) + 2, 1 / float(pts[0][0]) + 2, level, plain))
    fr = fit(pts)
    out["fit"] = fr
    d0 = mp.mpf(DINF)
    print("fit: K %d (%s), max residual/err %.2f; a0 - Dinf_README %.2e" % (
        fr["K"], "meets 10x" if fr["ok"] else "UNRELIABLE: no K meets 10x", fr["resid_over_err"],
        float(mp.mpf(fr["a"][0]) - d0)))
    print("  relative a_k: " + " ".join("%.3e" % x for x in fr["rel"][1:]))
    print("  a1, a2 times a0: %.6f, %.4f; stored fits %s, %s (consistency only)" % (
        fr["rel"][1] * float(mp.mpf(fr["a"][0])), fr["rel"][2] * float(mp.mpf(fr["a"][0])), D1_FIT, D2_FIT))
    print("  envelope |a_k| <= c R^-k: c %.3e, R %.4e" % (fr["c"], fr["R"]))
    la = envelope(fr["c"], fr["R"])
    a3 = 10 ** la(3)
    e0 = 2e-5
    d1 = abs(float((mp.mpf(D1_M5) - mp.mpf(D1_FIT)) / d0))
    d2 = abs(float((mp.mpf(D2_M5) - mp.mpf(D2_FIT)) / d0))
    out["start"] = dict(eps0=e0, d1=d1, d2=d2, a3=a3)
    print("start: eps0 %.1e, |dDelta1| %.3e, |dDelta2| %.3e, |a3| %.3e (relative)" % (e0, d1, d2, a3))
    real = search(taylor(e0, d1, d2, a3), la, bars)
    out["gate1"] = real
    verdict = "PASS" if real["feasible"] else "FAIL"
    print("GATE 1: %s%s" % (verdict, "" if real["feasible"] else " (%s)" % real["reason"]))
    for k in ("best", "best_any_steps", "fewest_steps"):
        if real.get(k):
            print("  %s: %s" % (k, json.dumps(real[k])))
    sys.stdout.flush()
    # the start that would pass, with the real growth
    exact = search(taylor(0.0, 0.0, 0.0, a3), la, bars)
    out["exact_start"] = exact
    print("start with eps0 = 0 and delta = 0: %s" % ("passes" if exact["feasible"] else "fails (%s)" % exact.get(
        "reason")))
    for k in ("best", "best_any_steps"):
        if exact.get(k):
            print("  %s: %s" % (k, json.dumps(exact[k])))
    for name, mk in (("eps0", lambda x: taylor(x, 0.0, 0.0, a3)), ("d1", lambda x: taylor(0.0, x, 0.0, a3))):
        lo, hi = -80.0, 1.0
        if not search(mk(10 ** lo), la, bars)["feasible"]:
            out["largest_" + name] = None
            print("largest %s that passes: none above 1e-80" % name)
            continue
        for _ in range(40):
            m = (lo + hi) / 2
            if search(mk(10 ** m), la, bars)["feasible"]:
                lo = m
            else:
                hi = m
            if hi - lo < 0.05:
                break
        out["largest_" + name] = 10 ** lo
        print("largest %s that passes: %.2e" % (name, 10 ** lo))
        sys.stdout.flush()
    # controls
    ok = True
    one = envelope(1.0, 1.0)
    cp = search(taylor(0.0, 0.0, 0.0, 1.0), one, bars)
    cf = search(taylor(2e-5, 0.0, 0.0, 1.0), one, bars)
    out["control_pass"], out["control_fail"] = cp, cf
    print("control, planted R 1, eps0 0: %s (must pass)" % ("passes" if cp["feasible"] else "FAILS"))
    print("control, planted R 1, eps0 2e-5: %s (must fail)" % ("fails" if not cf["feasible"] else "PASSES"))
    ok &= cp["feasible"] and not cf["feasible"]
    if cp["feasible"]:
        for Rt, must in ((1.0, True), (0.01, False)):
            ae = actual_errors(cp["best"], (0.0, 0.0, 0.0), Rt, bars)
            dev = max(abs(a - lg) for _, _, lg, a in ae)
            inside = dev <= 1.0
            print("estimates against actual errors, planted R %g: max |log10 ratio| %.3f over %d (%s; must %s)" % (
                Rt, dev, len(ae), "within 10x" if inside else "outside 10x", "be within" if must else "fire"))
            out["estimate_check_R%g" % Rt] = dict(max_log10_ratio=dev, n=len(ae))
            ok &= inside == must
    for Rp, must in ((fr["R"], True), (fr["R"] / 4, False)):
        pf = fit(planted_ladder(pts, fr["c"], Rp))
        rr = pf["R"] / fr["R"]
        lp = envelope(pf["c"], pf["R"])
        bound = max(abs(lp(p + 1) - la(p + 1)) for p in range(PMAX + 1))
        good = 0.5 <= rr <= 2 and bound <= 1.0
        print("fit planted at R %.3e: K %d (%s), recovered R/R_fit %.3f, envelope vs planted a_{p+1} max |log10| %.2f "
              "(%s; must %s)" % (Rp, pf["K"], "ok" if pf["ok"] else "no K", rr, bound, "recovers" if good else "fires",
                                 "recover" if must else "fire"))
        out["fit_planted_R%.3e" % Rp] = dict(K=pf["K"], ok=pf["ok"], R_ratio=rr, max_log10_envelope=bound)
        ok &= good == must
    out["controls_ok"] = bool(ok)
    print("controls: %s" % ("all as registered" if ok else "A CONTROL MISBEHAVES"))
    if "out" in o:
        json.dump(out, open(o["out"], "w"), indent=1, default=str)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
