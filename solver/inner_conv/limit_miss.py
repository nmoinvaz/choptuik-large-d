#!/usr/bin/env python3
"""limit_miss.py: what limit_next.py's period law still misses, as a function of k/n and omega, and which term it is (#1326, notes/LIMIT_CURVE_MISS.md).

n = D - 2, x = k/n, omega = 2 pi/Delta, nu = omega^2/n.  The law's two conditions are limit_next.balance: size Re L = a_k and phase Im L/2pi = k + b(omega).  Put a solved omega in them: the phase
condition fixes theta_0 (one root near the law's), and what is left of the size condition there is the size gap.  Where a stored state gives the solution's own theta_0 (L2 of its
center, limit_meas.py's reading), both gaps at that theta_0 are recorded (turns for the phase).  Nothing of limit_next.py or its tables is changed.

    limit_miss.py inputs --refined=refined.csv [--csv=data/limit_miss_inputs.csv]     solved periods of solutions 3 to 11 (hp/data/solutions_all_D.csv) and 15 to 50 (refined.csv) with errors
    limit_miss.py table [--states=DIR] [--csv=data/limit_miss_table.csv]               item 1: one row per period, x from 0.02 to 0.5
    limit_miss.py order [--csv=data/limit_miss_order.csv]                              item 2: fits at fixed x, after the planted test
    limit_miss.py collapse [--csv=data/limit_miss_collapse.csv]                        item 3
    limit_miss.py split --states=DIR [--csv=data/limit_miss_split.csv]                 item 4: the size integral over the state's own C^2(S), S < 0 and S >= 0 apart
    limit_miss.py forecast [--csv=data/limit_miss_forecast.csv]                        item 5
    limit_miss.py slope [--csv=data/limit_miss_slope.csv]                              the miss at fixed x against omega, with its local exponent
    limit_miss.py again [--csv=data/limit_miss_again.csv]                              the task's opening table of misses, made again
    limit_miss.py check [--mutate=NAME]                                                controls; NAME = law, gap, split, scale, offset, labels each exit 1

Data in data/, made by:
    limit_miss_inputs.csv    inputs --refined=<refined.csv of the task> --csv=data/limit_miss_inputs.csv
    limit_miss_table.csv     table --states=<folder of the text states> --csv=data/limit_miss_table.csv
    limit_miss_order.csv     order --csv=data/limit_miss_order.csv
    limit_miss_collapse.csv  collapse --csv=data/limit_miss_collapse.csv
    limit_miss_split.csv     split --states=<folder of the text states> --csv=data/limit_miss_split.csv
    limit_miss_forecast.csv  forecast --csv=data/limit_miss_forecast.csv
    limit_miss_again.csv     again --csv=data/limit_miss_again.csv
    limit_miss_slope.csv     slope --csv=data/limit_miss_slope.csv
Needs numpy, scipy and (for split) limit_center.py's State.  No long double.
"""
import csv
import glob
import math
import os
import re
import sys

import numpy as np
from scipy.optimize import brentq

import limit_next as N

HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
MUT = next((a.split("=")[1] for a in sys.argv if a.startswith("--mutate=")), "")
KW = {a[2:].split("=", 1)[0]: a.split("=", 1)[1] for a in sys.argv if a.startswith("--") and "=" in a}
XLO, XHI = 0.02, 0.5
REL_ERR = {15: 1e-5, 20: 2e-5, 30: 3e-5, 40: 4e-5, 50: 6e-5}
SUSPECT = {(15, 52.0867), (15, 50.3373), (15, 47.1812), (40, 514.738)}          # solved periods whose slope in D breaks the neighbors' pattern (note, section 1): kept in the _all table, left out of every fit


def _f(s):
    try: return float(s)
    except ValueError: return None


def inputs(refined, out):
    """solved periods with their own error (absolute, in Delta): the hp table's error column for solutions 3 to 11; for refined.csv the change with more harmonics where there is one (at least 1e-6), else
    REL_ERR[solution] of Delta (the task's 1e-5 to 6e-5, by solution)"""
    rows = []
    for r in csv.DictReader(open(HERE + "../../hp/data/solutions_all_D.csv")):
        k = int(r["solution"])
        if 3 <= k <= 11 and r["best"] == "1" and r["grade"] == "solved" and r["D"] != "inf":
            D, d, e = float(r["D"]), float(r["Delta"]), _f(r["error"])
            if e is not None and XLO <= k / (D - 2) <= XHI: rows.append([k, r["D"], r["Delta"], f"{e:.3g}", "hp/data/solutions_all_D.csv", r["method"]])
    for r in csv.DictReader(open(refined)):
        k = int(r["solution"]); D, d = float(r["D"]), float(r["Delta"]); ch = _f(r["change_with_more_harmonics"])
        if XLO <= k / (D - 2) <= XHI: rows.append([k, r["D"], r["Delta"], f"{max(abs(ch), 1e-6) if ch is not None else REL_ERR[k] * d:.3g}", "refined.csv", f"M{r['M']}" + (" two M" if ch is not None else " one M")])
    f = open(out, "w", newline="") if out else sys.stdout; c = csv.writer(f, lineterminator="\n"); c.writerow(["solution", "D", "Delta", "error", "source", "method"]); c.writerows(rows)
    if out: f.close()


def load_inputs(path=None):
    return [dict(solution=int(r["solution"]), D=float(r["D"]), Delta=float(r["Delta"]), error=float(r["error"]), source=r["source"], method=r["method"]) for r in csv.DictReader(open(path or HERE + "data/limit_miss_inputs.csv"))]


def law_points(rows):
    """{(k, D): (omega_law, theta0_law, Delta_law)} for the rows' periods, by limit_next.periods (D = infinity followed down); rows where the walk ends early are absent"""
    out = {}
    for k in sorted({r["solution"] for r in rows}):
        Ds = sorted({r["D"] for r in rows if r["solution"] == k}); T = N.periods(k, Ds)
        for D in Ds:
            if D in T: out[(k, D)] = T[D]
    return out


YS = np.linspace(-9.0, -0.3, 90)


def scan(w, n, k):
    """balance on the theta_0 grid: (size left, phase left in turns) arrays"""
    v = [N.balance(w, n, math.exp(y)) for y in YS]; return np.array([z.real for z in v]), np.array([z.imag / 2 / math.pi - k for z in v])


def roots(f, y, v, target=0.0):
    out = []
    for lo, hi, a, b in zip(y, y[1:], v, v[1:]):
        if (a - target) * (b - target) < 0: out.append(brentq(f, lo, hi, xtol=1e-12))
    return out


def theta_phase(w, n, k, near=None):
    """theta_0 of the phase condition at omega: the root nearest (in ln theta_0) to `near`, else the one with the least size gap"""
    sz, ph = scan(w, n, k); pl = N.phase_left(w); f = lambda y: N.balance(w, n, math.exp(y)).imag / 2 / math.pi - k - pl; r = roots(f, YS, ph - pl)
    if not r: return None
    if near is None: return math.exp(min(r, key=lambda y: abs(N.balance(w, n, math.exp(y)).real - N.SIZE[k])))
    return math.exp(min(r, key=lambda y: abs(y - math.log(near))))


def gaps(w, n, k, th):
    l = N.balance(w, n, th); return l.real - N.SIZE[k], l.imag / 2 / math.pi - k - N.phase_left(w)


def read_states(folder):
    """{(k, D): path} of the text states in folder, the largest M and J of each; theta_0 and omega by limit_meas.py's reading"""
    best = {}
    for p in glob.glob(folder + "/s*_D*.txt"):
        m = re.match(r"s(\d+)_D([\d.]+)_M(\d+)(?:_J(\d+))?", os.path.basename(p))
        if m:
            k, D, M, J = int(m[1]), float(m[2]), int(m[3]), int(m[4] or 0)
            if (k, D) not in best or (M, J) > best[(k, D)][0]: best[(k, D)] = ((M, J), p)
    return {key: v[1] for key, v in best.items()}


def state_light(path):
    """(omega, theta_0): theta_0 from <y^2> = G'(theta_0), as in limit_meas.py"""
    t = open(path).read(60000).split(); M = int(t[0]); w = float(t[3]); s = sum(float(v) ** 2 for v in t[4:4 + 2 * ((M + 1) // 2)])
    slope = lambda x, h=1e-5: float((N.G(x * (1 + h)) - N.G(x * (1 - h))).real / (2 * x * h))
    return w, brentq(lambda x: slope(x) - 2 * s / w ** 2, 1e-7, 3)


def table(out, states=None):
    rows = load_inputs(KW.get("inputs")); law = law_points(rows); st = read_states(states) if states else {}; lines = []; dropped = 0
    for r in sorted(rows, key=lambda r: (r["solution"], -r["D"])):
        k, D, d = r["solution"], r["D"], r["Delta"]
        if (k, D) not in law: dropped += 1; continue
        n = D - 2; w = 2 * math.pi / d; wl = 2 * math.pi / law[(k, D)]; th_l = theta_phase(wl, n, k); th = theta_phase(w, n, k, th_l)
        if th is None: dropped += 1; continue
        miss = 100 * (law[(k, D)] / d - 1); gs, gp = gaps(w, n, k, th); row = [k, f"{D:g}", f"{k / n:.5f}", f"{d:.10f}", f"{w:.6f}", f"{w * w / n:.5f}", f"{th:.6f}", f"{miss:+.4f}", f"{gs:+.4f}", f"{100 * r['error'] / d:.2g}", f"{law[(k, D)]:.10f}"]
        s = st.get((k, D))
        if s:
            ws, ts = state_light(s); a, b = gaps(ws, n, k, ts); row += [f"{ts:.6f}", f"{a:+.4f}", f"{b:+.5f}", f"{abs(ws - w) / w:.1e}"]
        else: row += ["", "", "", ""]
        lines.append(row + [r["source"], int((k, D) in SUSPECT)])
    head = ["solution", "D", "x", "Delta_solved", "omega", "nu", "theta0", "miss_percent", "size_gap", "error_percent", "Delta_law", "theta0_state", "size_gap_state", "phase_gap_state_turns", "omega_state_vs_solved", "source", "suspect"]
    keep = [r for r in lines if float(r[9]) <= 0.1 * abs(float(r[7])) and not r[-1]]
    for path, ls in ((out, keep), (out.replace(".csv", "_all.csv") if out else "", lines)):
        f = open(path, "w", newline="") if path else sys.stdout; c = csv.writer(f, lineterminator="\n"); c.writerow(head); c.writerows(ls)
        if path: f.close()
    print(f"{len(lines)} rows, {len(keep)} with the solve's error within a tenth of the miss and not suspect, {dropped} without a law point (the walk ends early or no phase root)", file=sys.stderr)


TABLE_ALL = HERE + "data/limit_miss_table_all.csv"
XS = (0.04, 0.06, 0.08, 0.1, 0.12, 0.15, 0.2, 0.25, 0.285)
MODELS = {"c0": (0,), "c1": (1,), "c2": (2,), "c0+c1": (0, 1), "c0+c2": (0, 2), "c1+c2": (1, 2), "c0+c1+c2": (0, 1, 2), "c1+c2+c3": (1, 2, 3), "c0+c1+c2+c3": (0, 1, 2, 3)}
# Bars of the planted test, written before it was run (a coefficient of the size below is planted at every x; each of these must hold):
#   selection: the single-term model of least chi^2 is the planted one at 80% of the x values, with the next one worse by at least 9 in chi^2 at half of them;
#   recovery:  the planted coefficients, in the fit of the planted terms alone (all three when nothing is planted), lie within 3 sigma at 80% of the x values;
#   zero:      with c0 planted as 0 (and c1 or c2 planted), the fitted c0 lies within 3 sigma of 0 at 80% of the x values; with nothing planted all three coefficients do.
PLANT = {"c0": (0.10, 0.0, 0.0, 0.0), "c1": (0.0, 0.5, 0.0, 0.0), "c2": (0.0, 0.0, 2.5, 0.0), "none": (0.0,) * 4, "c0zero_c1": (0.0, 0.5, 0.0, 0.0), "c0zero_c2": (0.0, 0.0, 2.5, 0.0), "c0_c1": (0.10, 0.5, 0.0, 0.0)}
TRUNC = "trunc"      # control, no bar: c0 = 0 and c1, c2, c3 of the data's own c1+c2+c3 fit (kmin 6, x = 0.1); what the three-term fit's c0 does when a fourth term is there
BARS = dict(select=0.8, dchi=9.0, margin=0.5, recover=0.8, nsig=3.0)


def load_table(path=None, kmin=3):
    out = []
    for r in csv.DictReader(open(path or TABLE_ALL)):
        if int(r["suspect"]) or int(r["solution"]) < kmin: continue
        out.append(dict(k=int(r["solution"]), D=float(r["D"]), x=float(r["x"]), d=float(r["Delta_solved"]), w=float(r["omega"]), nu=float(r["nu"]), th=float(r["theta0"]), miss=float(r["miss_percent"]),
                        gap=float(r["size_gap"]), err=float(r["error_percent"]), dl=float(r["Delta_law"])))
    return out


def thin(rows, tol=3e-3):
    keep = []
    for r in sorted(rows, key=lambda r: r["x"]):
        if keep and math.log(r["x"] / keep[-1]["x"]) < tol:
            if r["err"] < keep[-1]["err"]: keep[-1] = r
        else: keep.append(r)
    return keep


def smooth_at(v, x, key, deg=None):
    """value of rows' `key` at x by a polynomial of ln x (degree 2 to 5, the least leave-one-out error; `deg` fixes it), and its error: the leave-one-out rms of the 3 rows nearest x, with the nearest
    row's own error added in quadrature; None outside the range.  v is thin()'s output"""
    if len(v) < 5 or not (v[0]["x"] <= x <= v[-1]["x"]): return None
    t = np.log([r["x"] for r in v]) - math.log(x); y = np.array([r[key] for r in v]); near = np.argsort(abs(t))[:3]; best = None
    for d in ([deg] if deg else range(2, min(5, len(v) - 2) + 1)):
        A = np.vander(t, d + 1); q, _ = np.linalg.qr(A); h = np.sum(q * q, axis=1); c = np.linalg.lstsq(A, y, rcond=None)[0]; loo = (y - A @ c) / (1 - h); e = math.sqrt(np.mean(loo[near] ** 2))
        if best is None or e < best[0]: best = (e, c)
    return float(best[1][-1]), math.hypot(best[0], v[near[0]]["err"] if key == "miss" else 0.0)


def fit_models(w, y, sig):
    """weighted least squares of y = sum c_j w^-j for each model: {name: (chi2, dof, [(j, c, sigma)])}"""
    out = {}
    for name, js in MODELS.items():
        A = np.array([[wi ** -j for j in js] for wi in w]) / sig[:, None]; b = y / sig; cov = np.linalg.inv(A.T @ A); c = cov @ A.T @ b; chi = float(np.sum((A @ c - b) ** 2))
        out[name] = (chi, len(w) - len(js), [(j, float(ci), float(math.sqrt(cov[i, i]))) for i, (j, ci) in enumerate(zip(js, c))])
    return out


def fixed_x(rows, x, key, kmin=3):
    """per solution at x: omega (interpolated the same way, as ln omega) and the value with its error"""
    by = {}
    for r in rows:
        if r["k"] >= kmin: by.setdefault(r["k"], []).append(dict(r, lw=math.log(r["w"])))
    ks, ws, ys, es = [], [], [], []
    for k, v in sorted(by.items()):
        v = thin(v); a = smooth_at(v, x, key); b = smooth_at(v, x, "lw", 3)
        if a is None or b is None: continue
        ks.append(k); ws.append(math.exp(b[0])); ys.append(a[0]); es.append(max(a[1], SIG_FLOOR))
    return np.array(ks), np.array(ws), np.array(ys), np.array(es)


def order_rows(rows, key="miss", kmin=3, tag="real"):
    out = []
    for x in XS:
        ks, w, y, e = fixed_x(rows, x, key, kmin)
        if len(ks) < 6: continue
        if MUT == "scale": w = w * 1.5
        if MUT == "offset": y = y + 0.05
        fits = fit_models(w, y, e); single = {m: fits[m][0] for m in ("c0", "c1", "c2")}; order = sorted(single, key=single.get); best = order[0]
        out.append(dict(tag=tag, key=key, x=x, n=len(ks), kmin=int(ks.min()), kmax=int(ks.max()), wmin=float(w.min()), wmax=float(w.max()), best=best, dchi=single[order[1]] - single[best], fits=fits))
    return out


def plant(rows, c, rng, seed_noise=True):
    """the solves replaced by the law and a planted miss c0 + c1/omega + c2/omega^2 (percent) and the solves' own errors"""
    out = []
    for r in rows:
        d = r["dl"]
        for _ in range(12): d = r["dl"] / (1 + float(np.clip(sum(cj * (d / (2 * math.pi)) ** j for j, cj in enumerate(c)), -50, 50)) / 100)
        if seed_noise: d *= 1 + rng.normal() * r["err"] / 100
        w = 2 * math.pi / d; out.append(dict(r, d=d, w=w, miss=100 * (r["dl"] / d - 1), nu=w * w / (r["D"] - 2)))
    return out


def planted_test(rows, seeds=20, kmin=3, cases=None):
    """PLANT cases against BARS over several noise seeds: {case: dict}"""
    res = {}
    for case, c in (cases or PLANT).items():
        sel = rec = zero = tot = dec = 0; zj = [0] if case.startswith("c0zero") else [0, 1, 2] if case == "none" else []; c0s = []
        for sd in range(seeds):
            pr = plant(rows, c, np.random.default_rng(1000 + sd)); o = order_rows(pr, "miss", kmin, case)
            for q in o:
                want = [j for j in range(4) if c[j] != 0]; f = q["fits"]["c0+c1+c2"][2]; tot += 1; c0s.append((f[0][1], f[0][2])); g = q["fits"]["+".join(f"c{j}" for j in want) if want and max(want) < 3 else "c0+c1+c2"][2]
                if len(want) == 1: sel += q["best"] == f"c{want[0]}"; dec += q["best"] == f"c{want[0]}" and q["dchi"] >= BARS["dchi"]
                rec += all(abs(ci - c[j]) <= BARS["nsig"] * s for j, ci, s in g)
                zero += all(abs(f[j][1]) <= BARS["nsig"] * f[j][2] for j in zj)
        res[case] = dict(select=sel / tot, decisive=dec / tot, recover=rec / tot, zero=zero / tot, n=tot, planted=c, c0=float(np.median([a for a, _ in c0s])), c0err=float(np.median([b for _, b in c0s])))
    return res


def report_plant(res):
    ok = True
    for case, r in res.items():
        c = r["planted"]; want = [j for j in range(4) if c[j] != 0]; checks = []
        if case == TRUNC: print(f"control {case:10s} c = {tuple(round(v, 3) for v in c)}: the three-term fit's c0 is {r['c0']:+.3f} (median sigma {r['c0err']:.3f}), zero within 3 sigma in {r['zero']:.2f} of {r['n']} fits; no bar", flush=True); continue
        if len(want) == 1: checks += [("select", r["select"] >= BARS["select"]), ("decisive", r["decisive"] >= BARS["margin"])]
        checks.append(("recover", r["recover"] >= BARS["recover"]))
        if case.startswith("c0zero") or case == "none": checks.append(("zero", r["zero"] >= BARS["recover"]))
        bad = [n for n, v in checks if not v]; ok &= not bad
        print(f"plant {case:10s} c = {c}: selected {r['select']:.2f}, decisive {r['decisive']:.2f}, recovered {r['recover']:.2f}, zeros {r['zero']:.2f} of {r['n']} fits" + ("" if not bad else "  FAILS " + ",".join(bad)), flush=True)
    return ok


KMIN = 8
SIG_FLOOR = 0.005     # percentage points: the leave-one-out error of the interpolation is smaller than the rows' own scatter between sources (about 0.01 at D 127.92 and 186.7)


def trunc_case(rows):
    ks, w, y, e = fixed_x(rows, 0.1, "miss", 6); c = fit_models(w, y, e)["c1+c2+c3"][2]; return (0.0,) + tuple(ci for _, ci, _ in c)


def order(out, kmin=KMIN):
    rows = load_table(kmin=3); res = planted_test(rows, kmin=kmin, cases=dict(PLANT, **{TRUNC: trunc_case(rows)})); ok = report_plant(res); lines = []
    if not ok: print("the planted test fails: the fits of the data are not read"); return 1
    for key, km in [(k_, m_) for k_ in ("miss", "gap") for m_ in (6, 8, 10)]:
        for q in order_rows(rows, key, km):
            for name, (chi, dof, cs) in q["fits"].items():
                lines.append([key, km, f"{q['x']:g}", q["n"], q["kmin"], q["kmax"], f"{q['wmin']:.3f}", f"{q['wmax']:.3f}", name, f"{chi:.2f}", dof] + [f"{dict((j, (c, s)) for j, c, s in cs).get(j, (float('nan'),) * 2)[i]:.4g}" for j in range(4) for i in (0, 1)] + [q["best"], f"{q['dchi']:.1f}"])
    f = open(out, "w", newline="") if out else sys.stdout; c = csv.writer(f, lineterminator="\n")
    c.writerow(["quantity", "min_solution_asked", "x", "solutions", "kmin", "kmax", "omega_min", "omega_max", "model", "chi2", "dof", "c0", "c0_err", "c1", "c1_err", "c2", "c2_err", "c3", "c3_err", "best_single", "dchi_to_next"]); c.writerows(lines)
    return 0


# Item 3.  A candidate q collapses the gaps when one smooth curve g(q) describes every solution.  Statistic R: each solution in turn is left out, the others' rows (pooled, ten quantile bins in ln q) predict
# its gaps by interpolation, and R is the root mean square error over solutions, each solution counting once.  Null: the solutions' labels shuffled, that is, each solution keeps its gaps and takes the q of
# another solution (resampled to its number of rows): the same R with no link between q and the gap.  Bars, written before the test: a candidate collapses the gaps if R <= 0.5 sd(gap) and R <= 0.5 times the
# median shuffled R, with at most 1% of 400 shuffles at or below R.
PBAR = (0.1, 0.25)      # planted test: the planted candidate's R/sd at most the first, each other of nu, x, 1/n at least the second (theta_0 is a function of x here and is not asked to differ from it)
CBARS = dict(sd=0.5, shuffled=0.5, p=0.01, shuffles=400)
CANDS = {"nu": lambda r: r["nu"], "nu_over_theta0": lambda r: r["nu"] / r["th"], "x": lambda r: r["x"], "inv_n": lambda r: 1 / (r["D"] - 2), "omega": lambda r: r["w"]}


def groups(rows, cand, key, kmin, tol=0.05):
    out = {}
    for k in sorted({r["k"] for r in rows if r["k"] >= kmin}):
        v = thin([r for r in rows if r["k"] == k], tol)
        if len(v) >= 5: out[k] = (np.array([CANDS[cand](r) for r in v]), np.array([r[key] for r in v]))
    return out


def loso(q, g):
    """R of the docstring: q, g are {solution: array}"""
    err = []
    for k in q:
        pq = np.concatenate([np.log(q[j]) for j in q if j != k]); pg = np.concatenate([g[j] for j in q if j != k]); o = np.argsort(pq); pq, pg = pq[o], pg[o]
        edges = np.array_split(np.arange(len(pq)), 10); mq = np.array([pq[e].mean() for e in edges]); mg = np.array([pg[e].mean() for e in edges]); lq = np.log(q[k]); ok = (lq >= mq[0]) & (lq <= mq[-1])
        if ok.sum() >= 3: err.append(np.mean((g[k][ok] - np.interp(lq[ok], mq, mg)) ** 2))
    return math.sqrt(np.mean(err)) if err else float("nan")


def shuffled(q, g, rng):
    ks = list(q); perm = list(rng.permutation(len(ks))); sh = int(rng.integers(1, len(ks))); perm = [perm[(i + sh) % len(ks)] for i in range(len(ks))]; out = {}
    for i, k in enumerate(ks):
        src = q[ks[perm[i]]]; n = len(g[k]); out[k] = np.interp(np.linspace(0, 1, n), np.linspace(0, 1, len(src)), src)
    return out


def collapse_stat(q, g, shuffles, seed=7):
    rng = np.random.default_rng(seed); R = loso(q, g); allg = np.concatenate(list(g.values())); sd = float(np.std(allg)); rs = []
    for _ in range(shuffles):
        qs = shuffled(q, g, rng); rs.append(loso(qs, g))
    rs = np.array([v for v in rs if v == v])
    return dict(R=R, sd=sd, shuf_median=float(np.median(rs)), p=float(np.mean(rs <= R)), n=len(q), rows=len(allg), collapse=bool(R <= CBARS["sd"] * sd and R <= CBARS["shuffled"] * np.median(rs) and np.mean(rs <= R) <= CBARS["p"]))


def planted_collapse(rows, seed=3, kmin=6):
    """gaps made from a function of one candidate (g = 0.3 + 2 q, noise 1% of its spread): that candidate must collapse them and no other may.  Returns {planted: {candidate: stat}}"""
    out = {}
    rng = np.random.default_rng(seed)
    for pc in ("nu", "x", "inv_n"):
        fake = [dict(r, g=0.3 + 2 * CANDS[pc](r)) for r in rows]; sd = np.std([r["g"] for r in fake])
        for r in fake: r["g"] += 0.01 * sd * rng.normal()
        if MUT == "labels":
            gs = rng.permutation([r["g"] for r in fake])
            for r, g in zip(fake, gs): r["g"] = float(g)
        out[pc] = {c: collapse_stat(*(lambda gr: ({k: v[0] for k, v in gr.items()}, {k: v[1] for k, v in gr.items()}))(groups(fake, c, "g", kmin)), 100) for c in ("nu", "x", "inv_n", "nu_over_theta0")}
    return out


def state_rows():
    out = []
    for r in csv.DictReader(open(TABLE_ALL)):
        if r["theta0_state"]: out.append(dict(k=int(r["solution"]), D=float(r["D"]), x=float(r["x"]), w=float(r["omega"]), nu=float(r["nu"]), th=float(r["theta0_state"]), size=float(r["size_gap_state"]), phase=float(r["phase_gap_state_turns"])))
    return out


def linear_stat(q, y, shuffles, seed=11):
    """root mean square residual of y = a + b q, and the same with the pairing of q and y shuffled"""
    rms = lambda q_: float(np.sqrt(np.mean((y - np.polyval(np.polyfit(q_, y, 1), q_)) ** 2)))
    rng = np.random.default_rng(seed); R = rms(q); rs = np.array([rms(rng.permutation(q)) for _ in range(shuffles)]); sd = float(np.std(y))
    return dict(R=R, sd=sd, shuf_median=float(np.median(rs)), p=float(np.mean(rs <= R)), collapse=bool(R <= CBARS["sd"] * sd and np.mean(rs <= R) <= CBARS["p"]))


def state_collapse(lines):
    rows = state_rows(); cands = {"nu": lambda r: r["nu"], "nu_over_theta0": lambda r: r["nu"] / r["th"], "x": lambda r: r["x"], "inv_n": lambda r: 1 / (r["D"] - 2), "omega": lambda r: r["w"], "theta0": lambda r: r["th"]}
    for key in ("phase", "size"):
        y = np.array([r[key] for r in rows])
        if key == "size": y = y[[r["th"] > 0.005 for r in rows]]
        for c, fn in cands.items():
            q = np.array([fn(r) for r in rows if key == "phase" or r["th"] > 0.005]); st = linear_stat(q, y, 2000)
            lines.append([key + "_gap_state", c, "", len({r["k"] for r in rows}), len(y), f"{st['R']:.4f}", f"{st['sd']:.4f}", f"{st['R'] / st['sd']:.3f}", f"{st['shuf_median']:.4f}", f"{st['R'] / st['shuf_median']:.3f}", f"{st['p']:.4f}", int(st["collapse"])]); print(*lines[-1], flush=True)


def collapse(out, kmin=6):
    rows = load_table(kmin=3); lines = []; ok = True
    pl = planted_collapse(rows, kmin=kmin)
    for pc, res in pl.items():
        rs = {c: v["R"] / v["sd"] for c, v in res.items()}; good = rs[pc] <= PBAR[0] and all(rs[c] >= PBAR[1] for c in ("nu", "x", "inv_n") if c != pc); ok &= good
        print(f"planted g = f({pc}): R/sd " + ", ".join(f"{c} {v:.3f}" for c, v in rs.items()) + ("" if good else f"  FAILS (bar: {pc} <= {PBAR[0]}, the others of nu, x, inv_n >= {PBAR[1]})"), flush=True)
    if MUT == "nonull": ok = False
    if not ok: print("the planted collapse fails: the tests of the data are not read"); return 1
    for key in ("size_gap", "miss"):
        kk = "gap" if key == "size_gap" else "miss"
        for c in ("nu", "nu_over_theta0", "x", "inv_n", "omega"):
            gr = groups(rows, c, kk, kmin); st = collapse_stat({k: v[0] for k, v in gr.items()}, {k: v[1] for k, v in gr.items()}, CBARS["shuffles"])
            lines.append([key, c, kmin, st["n"], st["rows"], f"{st['R']:.4f}", f"{st['sd']:.4f}", f"{st['R'] / st['sd']:.3f}", f"{st['shuf_median']:.4f}", f"{st['R'] / st['shuf_median']:.3f}", f"{st['p']:.4f}", int(st["collapse"])])
            print(*lines[-1], flush=True)
    state_collapse(lines)
    f = open(out, "w", newline="") if out else sys.stdout; w_ = csv.writer(f, lineterminator="\n")
    w_.writerow(["quantity", "candidate", "min_solution", "solutions", "rows", "R", "sd_of_gap", "R_over_sd", "R_shuffled_median", "R_over_shuffled", "p_shuffled_at_or_below", "collapses"]); w_.writerows(lines)
    return 0


# Item 4.  The size integral over the state's own C^2(S).  With r(S) = (C^2_state - closed)/(closed - 1), closed = G(theta_0 + G_0 S)/G_0 and theta_0 the state's shape number, limit_center.Bal puts
# G_c = G_0 + (G - G_0)(1 + r(S)) into the two integrals of limit_next.balance.  r comes from the state on S >= 0 (S = 0.0005 to 3, where the series converges) and on S < 0 from -f S_0 up, S_0 = theta_0/G_0 and
# f the largest of 0.7, 0.6, .. 0.1 at which the series in v = u/(u + a) still converges (|v| < 1 and its tail insensitive); r = 0 below -f S_0.  Parts: S >= 0 only, S < 0 only, both.
SGRID = np.array([0.0005, 0.005, 0.01, 0.02, 0.035, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.45, 0.6, 0.8, 1, 1.5, 2, 3.0])
FRACS = (0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1)


def measure_state(path):
    """the state's C^2 into the two integrals: for the cut 0.7 S_0 (as far down as the series reaches, `reach`) and the cut 0.5 S_0: L0 and the changes of L by S >= 0 only, S < 0 only and both"""
    import limit_center as C
    from scipy.interpolate import CubicSpline
    st = C.State(path); th = st.theta0(); g0 = float(C.G(th)); S0 = th / g0; P = np.polynomial.polynomial.polyval
    ok = lambda S: (lambda d: abs(d["v"]) < 1 and abs(P(d["v"], st.c[:-30]).mean() / d["c"].mean() - 1) < 1e-6)(st.at(S))
    Sp = SGRID[[ok(S) for S in SGRID]]; reach = max([f for f in FRACS if ok(-f * S0)], default=0.0); n = (st.D - 2) if math.isfinite(st.D) else 1e5 * st.w ** 2
    closed = lambda S: float(C.G(th + g0 * S)) / g0
    out = dict(D=st.D, w=st.w, th=th, nu=st.nu, reach=reach, k=int(re.search(r"[sn](\d+)_?", os.path.basename(path)).group(1)), cuts={}, relvar={S: st.w ** 2 * (lambda c: c.var() / c.mean() ** 2)(st.at(S)["c"]) for S in (0.05, 0.3, 1.0)})
    for name, mean2 in (("", lambda c: c.mean() ** 2), ("var", lambda c: (c ** 2).mean())):
        rel = lambda S: (mean2(st.at(S)["c"]) - closed(S)) / (closed(S) - 1); rp = np.array([rel(S) for S in Sp])
        for cut in (0.7, 0.5):
            Sneg = -S0 * np.array([f for f in FRACS if f <= min(cut, reach)]); rn = np.array([rel(S) for S in Sneg]); sp = CubicSpline(np.concatenate([Sneg, [0.0], Sp]), np.concatenate([rn, [rp[0]], rp]))

            def L(use_neg, use_pos):
                B = C.Bal(th); lo = Sneg[0] if len(Sneg) and use_neg else 0.0
                B.r = lambda S, w_, n_: np.where(S >= lo, np.where(S > 0, sp(np.clip(S, 0, Sp[-1])) if use_pos else 0.0, sp(np.clip(S, sp.x[0], 0)) if use_neg else 0.0), 0.0)
                return B.L(st.w, n)
            L0 = L(False, False); out["cuts"][(name, cut)] = dict(L0=L0, pos=L(False, True) - L0, neg=L(True, False) - L0, both=L(True, True) - L0, lowest=float(Sneg[0] / -S0) if len(Sneg) else 0.0)
    return out


def split(states, out):
    inf = {}; fin = []
    sel = list(read_states(states).values()) + sorted(glob.glob(states + "/n*.txt"))
    for p in sorted(sel):
        try: m = measure_state(p)
        except ValueError as e: print(f"{os.path.basename(p)}: skipped, {e}", file=sys.stderr); continue
        (inf.__setitem__(m["k"], m) if os.path.basename(p).startswith("n") else fin.append(m))
    ref = {int(r["solution"]): float(r["delta_size"]) for r in csv.DictReader(open(HERE + "data/limit_center_left.csv"))}
    ks = sorted(inf); lines = []; tr = lambda c: np.array([inf[k]["cuts"][("", 0.5)][c] for k in ks])
    for m in sorted(fin, key=lambda m: (m["k"], -m["D"])):
        k = m["k"]; c7, c5 = m["cuts"][("", 0.7)], m["cuts"][("", 0.5)]; gs = c5["L0"].real - N.SIZE[k]; gp = c5["L0"].imag / 2 / math.pi - k - N.phase_left(m["w"]); tu = lambda a: a / 2 / math.pi
        rp_, rn_ = np.interp(k, ks, tr("pos").real), np.interp(k, ks, tr("neg").real); pp_, pn_ = np.interp(k, ks, tu(tr("pos").imag)), np.interp(k, ks, tu(tr("neg").imag))
        dp, dn = c5["pos"].real - rp_, c5["neg"].real - rn_; qp, qn = tu(c5["pos"].imag) - pp_, tu(c5["neg"].imag) - pn_
        lines.append([k, f"{m['D']:g}", f"{m['w']:.4f}", f"{m['th']:.5f}", f"{m['nu']:.4f}", f"{m['reach']:.1f}", f"{gs:+.4f}", f"{gp:+.5f}", f"{c5['pos'].real:+.4f}", f"{c5['neg'].real:+.4f}", f"{c7['neg'].real:+.4f}", f"{rp_:+.4f}", f"{rn_:+.4f}", f"{ref.get(k, float('nan')):+.4f}",
                      f"{dp:+.4f}", f"{dn:+.4f}", f"{gs + dp:+.4f}", f"{gs + dn:+.4f}", f"{gs + dp + dn:+.4f}", f"{tu(c5['pos'].imag):+.5f}", f"{tu(c5['neg'].imag):+.5f}", f"{gp + qp:+.5f}", f"{gp + qn:+.5f}", f"{gp + qp + qn:+.5f}", int(k > ks[-1]), f"{m['relvar'][0.05]:.3f}", f"{m['relvar'][0.3]:.3f}", f"{m['relvar'][1.0]:.3f}", f"{m['cuts'][('var', 0.5)]['both'].real - c5['both'].real:+.4f}", f"{(m['cuts'][('var', 0.5)]['both'].imag - c5['both'].imag) / 2 / math.pi:+.5f}"]); print(*lines[-1], flush=True)
    use = [r for r in lines if r[0] >= 9 and float(r[3]) > 0.005]; col = lambda i: np.array([float(r[i]) for r in use]); rms = lambda a: float(np.sqrt(np.mean(a ** 2)))
    print(f"{len(use)} states of solution 9 and up with theta_0 above 0.005: rms size gap {rms(col(6)):.3f}, after S >= 0 {rms(col(16)):.3f}, after S < 0 {rms(col(17)):.3f}, after both {rms(col(18)):.3f}; mean change by S >= 0 {col(14).mean():+.3f}, by S < 0 {col(15).mean():+.3f};"
          f" phase rms {rms(col(7)):.4f}, after S >= 0 {rms(col(21)):.4f}, after S < 0 {rms(col(22)):.4f}, after both {rms(col(23)):.4f}", file=sys.stderr)
    f = open(out, "w", newline="") if out else sys.stdout; w_ = csv.writer(f, lineterminator="\n")
    w_.writerow(["solution", "D", "omega", "theta0", "nu", "series_reaches_S0_fraction", "size_gap", "phase_gap_turns", "size_pos", "size_neg_to_0.5S0", "size_neg_to_0.7S0_or_reach", "ref_pos_inf_states_at_k", "ref_neg_inf_states_at_k", "ref_pos_hierarchy_at_k",
                 "d_pos_vs_inf", "d_neg_vs_inf", "size_gap_after_pos", "size_gap_after_neg", "size_gap_after_both", "phase_pos_turns", "phase_neg_turns", "phase_gap_after_pos", "phase_gap_after_neg", "phase_gap_after_both", "k_beyond_inf_states", "omega2_relvar_c_S0.05", "omega2_relvar_c_S0.3", "omega2_relvar_c_S1", "size_change_C2_to_mean_c2", "phase_change_C2_to_mean_c2_turns"]); w_.writerows(lines)
    w_.writerow([]); w_.writerow(["inf_state_solution", "omega", "theta0", "reach", "size_pos", "size_neg_0.5", "size_neg_0.7", "size_both_0.7", "phase_pos_turns", "phase_neg_0.5_turns"])
    for k in ks:
        m = inf[k]; c5, c7 = m["cuts"][("", 0.5)], m["cuts"][("", 0.7)]; w_.writerow([k, f"{m['w']:.4f}", f"{m['th']:.5f}", f"{m['reach']:.1f}", f"{c5['pos'].real:+.4f}", f"{c5['neg'].real:+.4f}", f"{c7['neg'].real:+.4f}", f"{c7['both'].real:+.4f}", f"{c5['pos'].imag / 2 / math.pi:+.5f}", f"{c5['neg'].imag / 2 / math.pi:+.5f}"])


# Item 5.  Periods not solved when this was written: solution 15 at D 39.5 (x 0.4), solution 50 at D 502 (x 0.1) and solution 20 at D 60 (x 0.345).  No term with nothing fitted came out of items 2 to 4, so the
# forecast is a fit everywhere: the law's own Delta divided by 1 + the fixed-x fit's miss at the omega of the forecast, for three models (the spread between them is the model uncertainty, not an error bar).
FORECAST = ((15, 39.5, 5), (50, 502.0, 8), (20, 60.0, 5))      # solution, D, smallest solution used in the fit at that x
FMODELS = ("c1+c2", "c1+c2+c3", "c0+c1+c2")


def forecast(out):
    rows = load_table(kmin=3); lines = []
    for k, D, kmin in FORECAST:
        x = k / (D - 2); T = N.periods(k, [D])
        if D not in T: print(f"solution {k} D {D:g}: the law's walk does not reach it", file=sys.stderr); lines.append([k, f"{D:g}", f"{x:.4f}", "", "", kmin, ""] + [""] * 2 * len(FMODELS) + ["fit"]); continue
        ks, w, y, e = fixed_x(rows, x, "miss", kmin); fits = fit_models(w, y, e); row = [k, f"{D:g}", f"{x:.4f}", f"{T[D]:.5f}", f"{2 * math.pi / T[D]:.4f}", kmin, len(ks)]
        for m in FMODELS:
            cs = {j: c for j, c, _ in fits[m][2]}; d = T[D]
            for _ in range(40): d = T[D] / (1 + sum(c * (d / (2 * math.pi)) ** j for j, c in cs.items()) / 100)
            row += [f"{100 * (T[D] / d - 1):+.3f}", f"{d:.5f}"]
        lines.append(row + ["fit"]); print(*row, flush=True)
    f = open(out, "w", newline="") if out else sys.stdout; c = csv.writer(f, lineterminator="\n")
    c.writerow(["solution", "D", "x", "Delta_law", "omega_law", "min_solution_in_fit", "solutions_in_fit"] + [f"{t}_{m.replace('+', '_')}" for m in FMODELS for t in ("miss_percent", "Delta")] + ["status"]); c.writerows(lines)


AGAIN = ((0.10, (40,)), (0.1875, (9, 11)), (0.20, (9, 11, 15)), (0.285, (9, 11, 15)))


def again(out):
    """the miss of the task's opening table (law over solve minus 1, percent), made again from the table of item 1 by smooth_at"""
    rows = load_table(kmin=3); by = {}
    for r in rows: by.setdefault(r["k"], []).append(r)
    lines = []
    for x, ks in AGAIN:
        for k in ks:
            a = smooth_at(thin(by[k]), x, "miss") if k in by else None
            lines.append([f"{x:g}", k, f"{a[0]:+.3f}" if a else "", f"{a[1]:.3f}" if a else ""])
    f = open(out, "w", newline="") if out else sys.stdout; c = csv.writer(f, lineterminator="\n"); c.writerow(["x", "solution", "miss_percent", "interpolation_error_percent"]); c.writerows(lines)


def check():
    bad = 0

    def say(ok, text):
        nonlocal bad; bad += not ok; print(("ok   " if ok else "FAIL ") + text, flush=True)
    off = 0.05 if MUT == "law" else 0.0
    res = []
    for k, D in ((10, 100.0), (15, 152.0), (40, 402.0)):
        T = N.periods(k, [D]); w = 2 * math.pi / T[D]; th = theta_phase(w, D - 2, k); gs, gp = gaps(w, D - 2, k, th); res.append((abs(gs) + off, abs(gp)))
    say(max(a for a, _ in res) < 1e-3 and max(b for _, b in res) < 1e-6, f"at the law's own period the phase condition is met (phase gap {max(b for _, b in res):.1e}) and the size gap is {max(a for a, _ in res):.1e} (bars 1e-6 and 1e-3: the law's Newton walk stops at 1e-10 in its own variables)")
    tab = [r for r in csv.DictReader(open(TABLE_ALL)) if r["theta0_state"] and float(r["theta0_state"]) > 0.005]; dif = max(abs(float(r["size_gap"]) - float(r["size_gap_state"])) for r in tab) + (0.2 if MUT == "gap" else 0.0)
    say(dif < 0.1, f"the size gap at the phase condition's theta_0 is within {dif:.3f} of the gap at the state's own theta_0 over {len(tab)} states (bar 0.1)")
    import limit_center as C
    th = 0.0147; w, n = 4.96, 150.0; e = abs(C.Bal(th).L(w, n) - N.balance(w, n, th)) + (1e-3 if MUT == "split" else 0.0)
    say(e < 1e-6, f"Bal without a correction equals limit_next.balance: {e:.1e} (bar 1e-6)")
    rows = load_table(kmin=3); ok = report_plant(planted_test(rows, seeds=4, kmin=KMIN))
    say(ok, "the planted test of the order fits passes on 4 seeds")
    pl = planted_collapse(rows); good = all(v[pc]["R"] / v[pc]["sd"] <= PBAR[0] and all(v[c]["R"] / v[c]["sd"] >= PBAR[1] for c in ("nu", "x", "inv_n") if c != pc) for pc, v in pl.items())
    say(good, "the planted collapse finds the planted candidate and no other of nu, x, 1/n")
    print("PASS" if not bad else f"{bad} FAILED"); return bad


def slope(out):
    """at fixed x, the miss and its local exponent -d ln miss/d ln omega between successive solutions, where both are positive"""
    rows = load_table(kmin=3); lines = []
    for x in (0.05, 0.1, 0.2, 0.285):
        ks, w, y, e = fixed_x(rows, x, "miss", 3)
        for i in range(len(ks)):
            a = (-math.log(y[i] / y[i - 1]) / math.log(w[i] / w[i - 1])) if i and y[i] > 0 and y[i - 1] > 0 else float("nan")
            lines.append([f"{x:g}", ks[i], f"{w[i]:.4f}", f"{y[i]:+.4f}", f"{e[i]:.4f}", f"{y[i] * w[i]:+.4f}", f"{y[i] * w[i] ** 2:+.4f}", f"{a:+.2f}"])
    f = open(out, "w", newline="") if out else sys.stdout; c = csv.writer(f, lineterminator="\n"); c.writerow(["x", "solution", "omega", "miss_percent", "error_percent", "miss_times_omega", "miss_times_omega2", "exponent_from_previous"]); c.writerows(lines)


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a[:1] == ["inputs"]: inputs(KW["refined"], KW.get("csv", ""))
    elif a[:1] == ["order"]: sys.exit(order(KW.get("csv", ""), int(KW.get("kmin", KMIN))))
    elif a[:1] == ["collapse"]: sys.exit(collapse(KW.get("csv", ""), int(KW.get("kmin", 6))))
    elif a[:1] == ["split"]: split(KW["states"], KW.get("csv", ""))
    elif a[:1] == ["forecast"]: forecast(KW.get("csv", ""))
    elif a[:1] == ["check"]: sys.exit(1 if check() else 0)
    elif a[:1] == ["again"]: again(KW.get("csv", ""))
    elif a[:1] == ["slope"]: slope(KW.get("csv", ""))
    elif a[:1] == ["table"]: table(KW.get("csv", ""), KW.get("states"))
    else: sys.exit(__doc__)
