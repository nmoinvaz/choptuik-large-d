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
    limit_miss.py check [--mutate=NAME]                                                controls; each NAME exits 1

Data in data/, made by:
    limit_miss_inputs.csv    inputs --refined=<refined.csv of the task> --csv=data/limit_miss_inputs.csv
    limit_miss_table.csv     table --states=<folder of the text states> --csv=data/limit_miss_table.csv
    limit_miss_order.csv     order --csv=data/limit_miss_order.csv
    limit_miss_collapse.csv  collapse --csv=data/limit_miss_collapse.csv
    limit_miss_split.csv     split --states=<folder of the text states> --csv=data/limit_miss_split.csv
    limit_miss_forecast.csv  forecast --csv=data/limit_miss_forecast.csv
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
XS = (0.04, 0.06, 0.08, 0.1, 0.12, 0.15, 0.2, 0.25)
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


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    if a[:1] == ["inputs"]: inputs(KW["refined"], KW.get("csv", ""))
    elif a[:1] == ["order"]: sys.exit(order(KW.get("csv", ""), int(KW.get("kmin", KMIN))))
    elif a[:1] == ["table"]: table(KW.get("csv", ""), KW.get("states"))
    else: sys.exit(__doc__)
