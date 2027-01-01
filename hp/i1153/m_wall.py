#!/usr/bin/env python3
"""How the M truncation error of Delta grows as D falls toward 3, and the M the low-D walk needs (#1153).

The data are the measured M changes c = Delta(M2) - Delta(M1) of main's tables: the tilted rows of delta_tilted_lowD.csv
and delta_mchange_floor_lowD.csv (M 320 -> 384, D 3.0145-3.043) and the M ladders of delta_dd_lowD.csv (D 3.04315-3.2,
M 128-512). D is read as the double float(D), as those solves were made (AGENTS.md, Stored D). beta, the decay rate of
the harmonics, is f1_beta_lowD.csv's; at a D the file lacks, beta/sqrt(D - 3) is interpolated linearly in D between
its two neighbours. The three forms (registered in raw I1153-mac-mwall/criteria.md before B384's result):

    F1 doubling:  |c| = s0 * 2^((D0 - D)/h) on the M 320 -> 384 changes (D0 = 3.0155)
    F2 beta:      e(M, D) = A exp(-kappa beta(D) M), c = e(M2) - e(M1), on every change it is given
    F3 M alone:   at one D, Delta(M) = Delta_inf + B exp(-a M) (or B M^-p) through three or more M of a ladder;
                  a / beta(D) is kappa at that D, and B its amplitude

Fits are Gauss-Newton steps whose linear solves are solver/proof/la.py's lstsq (multidouble's double-double), on ln|c|
with equal weights. Ladder Deltas are differenced in double-double. Subcommands (from hp/):

    python3 i1153/m_wall.py forecast [--json PATH] [--registered]
        each form's Delta(384) - Delta(320) at W56 and its spread; --registered rounds each ladder Delta to a double
        before differencing, as the forecast registered in raw I1153-mac-mwall (e0e2dda8) did
    python3 i1153/m_wall.py planted [--mutate=drop|beta|kappa]
        P1-P4 of criteria.md: planted changes at the real D and M must give back the planted parameters (exit 0);
        each --mutate control must fail (exit 1)
    python3 i1153/m_wall.py fit
        the real fits, the out-of-range and leave-low-out tests, and the preference by criteria.md's rule
    python3 i1153/m_wall.py wall [--csv data/m_wall_lowD.csv]
        from F2, the M that holds Delta's M error at 1e-9 and 5e-11 at W56 and D 3.008 .. 3.001, and the hours of a
        Newton call, a walk point and 0.001 in D at that M (cost_exponent and walk_calls say where the times come from)
    python3 i1153/m_wall.py plot [--svg data/m_wall_lowD.svg]        the graph (i1153/m_wall_plot.py)
    python3 i1153/m_wall.py score --b384 REC.json [--state5 S5.json] [--source TEXT] [--csv data/m_wall_score.csv]
    python3 i1153/m_wall.py score --selftest [--mutate=widen]
        B384 scored by criteria.md's rule against the registered forecast (forecast --registered): c_obs = Delta(B384)
        - Delta(W56, M 320 row of delta_tilted_lowD.csv). The rule scores only a record that passed the kit's bars, so a
        record that did not converge reads "not scored"; with --state5 (a state 4 + full step whose residual passed its
        own bars) the same rule is also applied as a stated deviation. The score's selftest plants c_obs at every branch of
        the rule (exit 0); its control, rule 1 without its 1.25 widening, must fail (exit 1)
"""
import csv
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
DATA = os.path.join(HP, "data")
sys.path.insert(0, os.path.join(os.path.dirname(HP), "solver", "proof"))
import la  # noqa: E402

W56 = 3.00915625
M_LO, M_HI = 320, 384
D0 = 3.0155


def arg(k, d=None):
    for a in sys.argv[1:]:
        if a.startswith(k + "="):
            return a.split("=", 1)[1]
        if a == k:
            i = sys.argv.index(a)
            if i + 1 < len(sys.argv):
                return sys.argv[i + 1]
    return d


def rows(name):
    return list(csv.DictReader(open(os.path.join(DATA, name))))


# ---- beta(D) ----

def beta_table():
    t = {}
    for r in rows("f1_beta_lowD.csv"):
        t[float(r["D"])] = float(r["beta"])
    return dict(sorted(t.items()))


BETA = None


def beta(D):
    """f1_beta_lowD.csv's beta at D; elsewhere beta/sqrt(D - 3) interpolated linearly in D (extrapolated flat below
    the file's lowest D, from its lowest two rows' slope if slope=True is wanted: see beta_ext)"""
    global BETA
    if BETA is None:
        BETA = beta_table()
    if D in BETA:
        return BETA[D]
    ds = list(BETA)
    q = [BETA[d] / math.sqrt(d - 3) for d in ds]
    if D < ds[0]:
        raise ValueError(f"beta below the file's lowest D {ds[0]}: use beta_ext")
    for i in range(len(ds) - 1):
        if ds[i] < D < ds[i + 1]:
            w = (D - ds[i]) / (ds[i + 1] - ds[i])
            return ((1 - w) * q[i] + w * q[i + 1]) * math.sqrt(D - 3)
    raise ValueError(f"beta above the file's range at {D}")


def beta_ext(D, mode="flat"):
    """beta below the file's lowest D: beta/sqrt(D - 3) held at the lowest row's (flat) or carried on the straight
    line in D through the lowest 8 rows (trend, a la.lstsq fit)"""
    global BETA
    if BETA is None:
        BETA = beta_table()
    ds = list(BETA)
    if D >= ds[0]:
        return beta(D)
    if mode == "flat":
        return BETA[ds[0]] / math.sqrt(ds[0] - 3) * math.sqrt(D - 3)
    x = np.array(ds[:8])
    y = np.array([BETA[d] / math.sqrt(d - 3) for d in ds[:8]])
    f = la.lstsq(np.column_stack([np.ones_like(x), x - 3]), y, cov=False).x
    return (f[0] + f[1] * (D - 3)) * math.sqrt(D - 3)


# ---- the measured changes ----

def changes():
    """[dict(D, M1, M2, c, src, chart)] every measured M change of the three tables"""
    out = []
    for r in rows("delta_tilted_lowD.csv"):
        if r["change_from_lower_M"]:
            out.append(dict(D=float(r["D"]), M1=320, M2=int(r["M"]), c=float(r["change_from_lower_M"]),
                            src="tilted", chart=r["chart"]))
    for r in rows("delta_mchange_floor_lowD.csv"):
        out.append(dict(D=float(r["D"]), M1=int(r["M_lower"]), M2=int(r["M"]), c=float(r["change_from_lower_M"]),
                        src="floor", chart="22-node"))
    by = {}
    for r in rows("delta_dd_lowD.csv"):
        by.setdefault(r["D"], []).append(r)
    for Ds, rr in by.items():
        ms = sorted({int(r["M"]) for r in rr})
        for r in rr:
            if not r["change_from_lower_M"]:
                continue
            M2 = int(r["M"])
            M1 = max(m for m in ms if m < M2)
            out.append(dict(D=float(Ds), M1=M1, M2=M2, c=float(r["change_from_lower_M"]), src="dd", chart="dd"))
    return out


def ladders():
    """{D: [(M, Delta)]} of delta_dd_lowD.csv, one Delta per M (the row whose change is stored), Delta = hi + lo"""
    by = {}
    for r in rows("delta_dd_lowD.csv"):
        by.setdefault(r["D"], {})
        M = int(r["M"])
        if M in by[r["D"]] and not r["change_from_lower_M"]:
            continue
        by[r["D"]][M] = (float(r["Delta_hi"]), float(r["Delta_lo"]))
    return {float(k): sorted(v.items()) for k, v in by.items()}


# ---- the forms ----

def f1_fit(pts):
    """ln|c| = p0 + p1 (D - D0): (s0, h, rms of ln residuals)"""
    x = np.array([p["D"] - D0 for p in pts])
    y = np.array([math.log(abs(p["c"])) for p in pts])
    A = np.column_stack([np.ones_like(x), x])
    f = la.lstsq(A, y, cov=False).x
    res = y - A @ f
    return dict(s0=math.exp(f[0]), h=-math.log(2) / f[1], rms=float(np.sqrt(np.mean(res ** 2))), res=res)


def f1_at(fit, D):
    return -fit["s0"] * 2 ** ((D0 - D) / fit["h"])


MUTATE = None                                    # the planted check's controls: drop, beta, kappa


def f2_model(lnA, kap, b, M1, M2):
    """ln|e(M1) - e(M2)| and its derivatives in (lnA, kappa)"""
    u1, u2 = kap * b * M1, kap * b * M2
    g = 1 - math.exp(-(u2 - u1))
    if MUTATE == "drop":                         # control: the factor 1 - exp(-kappa beta dM) is lost
        return lnA - u1, 1.0, -b * M1
    y = lnA - u1 + math.log(g)
    dk = -b * M1 + math.exp(-(u2 - u1)) * b * (M2 - M1) / g
    return y, 1.0, dk


def beta_up(D):
    """control: the beta of the file's next row above D"""
    beta(3.5)
    return BETA[min(d for d in BETA if d > D)]


def f2_fit(pts, bfun=None, kap0=2.0, it=60):
    """Gauss-Newton on ln|c| over (lnA, kappa): dict(A, kappa, rms, res)"""
    bfun = bfun or (beta_up if MUTATE == "beta" else beta)
    bs = [bfun(p["D"]) for p in pts]
    y = np.array([math.log(abs(p["c"])) for p in pts])
    lnA = float(np.mean(y + kap0 * np.array([b * p["M1"] for b, p in zip(bs, pts)])))
    kap = kap0
    for _ in range(it):
        J = np.zeros((len(pts), 2))
        r = np.zeros(len(pts))
        for i, (b, p) in enumerate(zip(bs, pts)):
            m, ja, jk = f2_model(lnA, kap, b, p["M1"], p["M2"])
            r[i] = y[i] - m
            J[i] = (ja, jk)
        d = la.lstsq(J, r, cov=False).x
        lnA += d[0]
        kap += d[1]
        if abs(d[1]) < 1e-13 * max(1, abs(kap)) and abs(d[0]) < 1e-13:
            break
    res = np.array([y[i] - f2_model(lnA, kap, bs[i], p["M1"], p["M2"])[0] for i, p in enumerate(pts)])
    J = np.array([f2_model(lnA, kap, b, p["M1"], p["M2"])[1:] for b, p in zip(bs, pts)])
    cov = la.lstsq(J, np.zeros(len(pts)), cov=True).cov
    s2 = float(np.sum(res ** 2)) / max(1, len(pts) - 2)
    return dict(A=math.exp(lnA), kappa=kap, rms=float(np.sqrt(np.mean(res ** 2))), res=res,
                sd_kappa=math.sqrt(s2 * cov[1, 1]), sd_lnA=math.sqrt(s2 * cov[0, 0]))


def f2_at(fit, D, M1=M_LO, M2=M_HI, bfun=None):
    b = (bfun or beta_ext)(D)
    return fit["A"] * (math.exp(-fit["kappa"] * b * M2) - math.exp(-fit["kappa"] * b * M1))


def f3_exp3(Ms, Ds):
    """Delta_inf + B exp(-a M) through three (M, Delta): (a, B, Delta_inf); bisection on a for the ratio of changes"""
    (m1, m2, m3), (y1, y2, y3) = Ms, Ds
    c1, c2 = y2 - y1, y3 - y2
    r = c1 / c2
    if r <= 0:
        return None

    def g(a):                                              # ln of the ratio of changes, less ln r
        return a * (m2 - m1) + math.log(-math.expm1(-a * (m2 - m1))) - math.log(-math.expm1(-a * (m3 - m2))) - math.log(r)
    lo, hi = 1e-6, 2.0
    if g(lo) * g(hi) > 0:
        return None
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(lo) * g(mid) <= 0:
            hi = mid
        else:
            lo = mid
    a = 0.5 * (lo + hi)
    B = c1 / (math.exp(-a * m2) - math.exp(-a * m1))
    return a, B, y1 - B * math.exp(-a * m1)


def f3_pow3(Ms, Ds):
    """Delta_inf + B M^-p through three (M, Delta): (p, B, Delta_inf)"""
    (m1, m2, m3), (y1, y2, y3) = Ms, Ds
    r = (y2 - y1) / (y3 - y2)
    if r <= 0:
        return None

    def g(p):
        return math.log(((m2 / m1) ** p - 1) / (1 - (m2 / m3) ** p)) - math.log(r)
    lo, hi = 1e-3, 200.0
    if g(lo) * g(hi) > 0:
        return None
    for _ in range(300):
        mid = 0.5 * (lo + hi)
        if g(lo) * g(mid) <= 0:
            hi = mid
        else:
            lo = mid
    p = 0.5 * (lo + hi)
    B = (y2 - y1) / (m2 ** -p - m1 ** -p)
    return p, B, y1 - B * m1 ** -p


def ladder_triples(lad, Mmin=256, cmin=1e-14, dd=True):
    """per ladder D: the triples (M1, M2, M3) of consecutive M >= Mmin whose two changes exceed cmin in size, with
    the three Delta as offsets from Delta(M1). dd: the offsets in double-double, (hi - hi1) + (lo - lo1), the hi
    difference exact (Sterbenz); dd=False: hi + lo rounded to a double first, as the registered forecast did"""
    out = []
    for D, mv in sorted(lad.items()):
        ms = [m for m, _ in mv if m >= Mmin]
        hv = dict(mv)
        for i in range(len(ms) - 2):
            t = ms[i:i + 3]
            if dd:
                off = [(hv[m][0] - hv[t[0]][0]) + (hv[m][1] - hv[t[0]][1]) for m in t]
            else:
                off = [(hv[m][0] + hv[m][1]) - (hv[t[0]][0] + hv[t[0]][1]) for m in t]
            c1, c2 = off[1] - off[0], off[2] - off[1]
            if abs(c1) > cmin and abs(c2) > cmin:
                out.append((D, tuple(t), tuple(off)))
    return out


def f3_table(lad=None, Mmin=256, cmin=1e-14, dd=True):
    lad = lad or ladders()
    out = []
    for D, t, y in ladder_triples(lad, Mmin, cmin, dd):
        e = f3_exp3(t, y)
        p = f3_pow3(t, y)
        out.append(dict(D=D, Ms=t, a=e[0] if e else None, B=e[1] if e else None, kappa=e[0] / beta(D) if e else None,
                        p=p[0] if p else None))
    return out


# ---- the fit sets ----

def sets(ch):
    lo = [p for p in ch if p["M1"] == 320 and p["M2"] == 384 and p["src"] in ("tilted", "floor")]
    nine = [p for p in lo if p["D"] <= 3.0285]
    pilot = [p for p in lo if p["D"] > 3.0285]
    dd384 = [p for p in ch if p["src"] == "dd" and p["M1"] == 320 and p["M2"] == 384]
    ddhi = [p for p in ch if p["src"] == "dd" and p["M1"] >= 256 and abs(p["c"]) > 1e-14]
    return dict(nine=nine, nine_pilot=nine + pilot, nine_pilot_dd384=nine + pilot + dd384,
                all256=nine + pilot + ddhi)


def f1_sd(pts, D):
    """formal 1 sigma of ln|c| at D of the F1 fit on pts: s^2 x^T (A^T A)^-1 x, s^2 = sum res^2 / (n - 2)"""
    x = np.array([p["D"] - D0 for p in pts])
    A = np.column_stack([np.ones_like(x), x])
    f = f1_fit(pts)
    cov = la.lstsq(A, np.array([math.log(abs(p["c"])) for p in pts]), cov=True).cov
    s2 = float(np.sum(f["res"] ** 2)) / (len(pts) - 2)
    v = np.array([1.0, D - D0])
    return math.sqrt(s2 * float(v @ cov @ v))


def f2_sd(pts, D, fit):
    """formal 1 sigma of ln|c(320 -> 384)| at D of the F2 fit on pts (its Jacobian at the solution)"""
    lnA, kap = math.log(fit["A"]), fit["kappa"]
    J = np.array([f2_model(lnA, kap, beta(p["D"]), p["M1"], p["M2"])[1:] for p in pts])
    cov = la.lstsq(J, np.zeros(len(pts)), cov=True).cov
    s2 = float(np.sum(fit["res"] ** 2)) / (len(pts) - 2)
    v = np.array(f2_model(lnA, kap, beta_ext(D), M_LO, M_HI)[1:])
    return math.sqrt(s2 * float(v @ cov @ v))


def f3_carry(kap, anchor, D, M1=M_LO, M2=M_HI):
    """the change at D from a measured change at anchor['D'] under e = A exp(-kap beta M) with A the same at both D"""
    def u(DD, m1, m2):
        b = beta_ext(DD)
        return math.exp(-kap * b * m2) - math.exp(-kap * b * m1)
    return anchor["c"] * u(D, M1, M2) / u(anchor["D"], anchor["M1"], anchor["M2"])


def forecast(D=W56, dd=True):
    ch = changes()
    S = sets(ch)
    out = dict(D=D, beta=beta_ext(D), forms={})
    f1 = {}
    for k in ("nine", "nine_pilot", "nine_pilot_dd384"):
        f = f1_fit(S[k])
        f1[k] = dict(s0=f["s0"], h=f["h"], rms=f["rms"], n=len(S[k]), c=f1_at(f, D))
    f1["scorer"] = dict(s0=3.447011e-7, h=0.002, c=-3.447011e-7 * 2 ** ((D0 - D) / 0.002))
    f1["nine"]["sd_ln"] = f1_sd(S["nine"], D)
    rng = [f1[k]["c"] for k in ("nine", "nine_pilot", "scorer")]
    out["forms"]["F1"] = dict(central=f1["nine"]["c"], lo=min(rng), hi=max(rng), variants=f1,
                              kind="spread over fit choices: nine, nine + pilot, the scorer's fixed s(D)")
    f2 = {}
    for k in ("nine", "nine_pilot", "nine_pilot_dd384", "all256"):
        f = f2_fit(S[k])
        f2[k] = dict(A=f["A"], kappa=f["kappa"], rms=f["rms"], n=len(S[k]), c=f2_at(f, D))
        if k == "nine":
            f2[k]["sd_ln"] = f2_sd(S[k], D, f)
    rng = [v["c"] for v in f2.values()]
    out["forms"]["F2"] = dict(central=f2["nine"]["c"], lo=min(rng), hi=max(rng), variants=f2,
                              kind="spread over fit choices: nine, nine + pilot, + dd 320 -> 384, all M >= 256")
    anchor = min(S["nine"], key=lambda p: p["D"])
    f3 = {}
    for t in f3_table(dd=dd):
        if t["a"] is None:
            continue
        f3[f"{t['D']}:{'-'.join(map(str, t['Ms']))}"] = dict(a=t["a"], kappa=t["kappa"], p=t["p"],
                                                             c=f3_carry(t["kappa"], anchor, D))
    ks = sorted(v["kappa"] for v in f3.values())
    kmed = float(np.median(ks))
    out["forms"]["F3"] = dict(central=f3_carry(kmed, anchor, D), lo=f3_carry(ks[-1], anchor, D),
                              hi=f3_carry(ks[0], anchor, D), kappa_median=kmed, kappa_lo=ks[0], kappa_hi=ks[-1],
                              anchor=anchor, variants=f3,
                              kind="estimator range over the ladder triples' kappa, amplitude from the lowest measured change")
    return out


def show_forecast(o):
    print(f"D {o['D']}  beta {o['beta']:.6f}")
    for F, d in o["forms"].items():
        print(f"{F}: central {d['central']:.3e}  range {d['lo']:.3e} .. {d['hi']:.3e}  ({d['kind']})")
        for k, v in d["variants"].items():
            print("   ", k, " ".join(f"{kk}={vv:.5g}" if isinstance(vv, float) else f"{kk}={vv}" for kk, vv in v.items()))


def f2b_fit(pts, kap0=2.0, it=80):
    """information, not registered: F2 with A(D) = A0 (beta / 0.02)^p, three parameters (ln A0, p, kappa)"""
    bs = [beta(p["D"]) for p in pts]
    y = np.array([math.log(abs(p["c"])) for p in pts])
    th = np.array([float(np.mean(y + kap0 * np.array([b * p["M1"] for b, p in zip(bs, pts)]))), 0.0, kap0])
    for _ in range(it):
        J = np.zeros((len(pts), 3))
        r = np.zeros(len(pts))
        for i, (b, p) in enumerate(zip(bs, pts)):
            m, ja, jk = f2_model(th[0], th[2], b, p["M1"], p["M2"])
            lb = math.log(b / 0.02)
            r[i] = y[i] - (m + th[1] * lb)
            J[i] = (ja, lb, jk)
        d = la.lstsq(J, r, cov=False).x
        th += d
        if np.max(np.abs(d)) < 1e-12:
            break
    res = r
    return dict(A0=math.exp(th[0]), p=th[1], kappa=th[2], rms=float(np.sqrt(np.mean(res ** 2))))


def f2b_at(fit, D, M1=M_LO, M2=M_HI):
    b = beta_ext(D)
    return fit["A0"] * (b / 0.02) ** fit["p"] * (math.exp(-fit["kappa"] * b * M2) - math.exp(-fit["kappa"] * b * M1))


# ---- the tests of the forms ----

def oor(form, fit, pts, factor=2.0):
    """the out-of-range test: (pass, [(D, M1, M2, predicted / measured)])"""
    out = []
    for p in pts:
        pr = f1_at(fit, p["D"]) if form == "F1" else f2_at(fit, p["D"], p["M1"], p["M2"], bfun=beta)
        out.append((p["D"], p["M1"], p["M2"], pr / p["c"]))
    return all(1 / factor <= r <= factor for *_, r in out), out


def outer(S):
    return [p for p in S["nine_pilot_dd384"] if p not in S["nine"]]


def f2_true(A, kap, b, M1, M2):
    """the planted change, written apart from f2_model so that a broken fit model cannot plant its own data"""
    return A * (math.exp(-kap * b * M2) - math.exp(-kap * b * M1))


def planted():
    """P1-P4 of criteria.md; returns the number of failed checks"""
    S = sets(changes())
    bad = 0
    rng = np.random.default_rng(1153)

    def report(name, ok, msg):
        nonlocal bad
        bad += 0 if ok else 1
        print(f"{name} {'yes' if ok else 'no'}  {msg}")

    def kap_out(k):
        return k * 1.01 if MUTATE == "kappa" else k

    # P1
    s0, h = 3.3e-7, 0.0019
    pts = [dict(p, c=-s0 * 2 ** ((D0 - p["D"]) / h)) for p in S["nine"]]
    f = f1_fit(pts)
    e = max(abs(f["s0"] / s0 - 1), abs(f["h"] / h - 1))
    report("P1", e < 1e-9, f"F1 planted s0 {s0} h {h}: back {f['s0']:.12g} {f['h']:.12g}, max rel err {e:.1e}")
    # P2
    A, kap = 0.2, 2.0
    base = S["all256"]
    pts = [dict(p, c=f2_true(A, kap, beta(p["D"]), p["M1"], p["M2"])) for p in base]
    f = f2_fit(pts)
    k = kap_out(f["kappa"])
    e = max(abs(f["A"] / A - 1), abs(k / kap - 1))
    report("P2", e < 1e-9, f"F2 planted A {A} kappa {kap} on {len(pts)} changes: back {f['A']:.12g} {k:.12g}, "
           f"max rel err {e:.1e}")
    hits, n = 0, 200
    for _ in range(n):
        noisy = [dict(p, c=p["c"] * math.exp(rng.normal(0, 0.05))) for p in pts]
        g = f2_fit(noisy)
        hits += abs(kap_out(g["kappa"]) - kap) <= 3 * g["sd_kappa"]
    report("P2n", hits >= 0.95 * n, f"noise 0.05 in ln|c|: kappa within 3 formal sigma in {hits}/{n} seeds "
           f"(sd_kappa about {g['sd_kappa']:.2g})")
    # P3
    worst = 0.0
    trip = ladder_triples(ladders())
    for D, t, _ in trip:
        a = kap * beta(D)
        off = tuple(0.2 * (math.exp(-a * m) - math.exp(-a * t[0])) for m in t)
        r = f3_exp3(t, off)
        k3 = kap_out(r[0] / beta(D)) if r else float("nan")
        worst = max(worst, abs(r[0] / a - 1) if r else 1.0, abs(k3 - kap))
    report("P3", worst < 1e-8, f"F3 planted kappa {kap}, B 0.2 at {len(trip)} ladder triples: worst error {worst:.1e}")
    # P4
    oo = outer(S)
    for name, planter in (("F1", lambda p: -s0 * 2 ** ((D0 - p["D"]) / h)),
                          ("F2", lambda p: f2_true(A, kap, beta(p["D"]), p["M1"], p["M2"]))):
        nine = [dict(p, c=planter(p)) for p in S["nine"]]
        far = [dict(p, c=planter(p)) for p in oo]
        p1, r1 = oor("F1", f1_fit(nine), far)
        p2, r2 = oor("F2", f2_fit(nine), far)
        want = (p1, not p2) if name == "F1" else (p2, not p1)
        report(f"P4.{name}", all(want), f"{name} planted, noise free: out-of-range F1 {'pass' if p1 else 'fail'} "
               f"(worst ratio {max(r1, key=lambda x: abs(math.log(x[3])))[3]:.3g}), F2 {'pass' if p2 else 'fail'} "
               f"(worst {max(r2, key=lambda x: abs(math.log(x[3])))[3]:.3g})")
        c1 = c2 = 0
        for _ in range(n):
            nz = [dict(p, c=p["c"] * math.exp(rng.normal(0, 0.05))) for p in nine]
            fz = [dict(p, c=p["c"] * math.exp(rng.normal(0, 0.05))) for p in far]
            c1 += oor("F1", f1_fit(nz), fz)[0]
            c2 += oor("F2", f2_fit(nz), fz)[0]
        print(f"P4.{name}n info  noise 0.05: out-of-range passes F1 {c1}/{n}, F2 {c2}/{n}")
    return bad


def real_fit():
    """step 3 of criteria.md on the real changes; returns a dict for the CSV and the report"""
    ch = changes()
    S = sets(ch)
    o = {}
    f1, f2 = f1_fit(S["nine"]), f2_fit(S["nine"])
    o["rms"] = (f1["rms"], f2["rms"])
    print(f"same-set rms of ln|c| on the nine: F1 {f1['rms']:.4f}, F2 {f2['rms']:.4f} (F1/F2 {f1['rms'] / f2['rms']:.2f})")
    print(f"  F1 s0 {f1['s0']:.5g} h {f1['h']:.6g};  F2 A {f2['A']:.5g} kappa {f2['kappa']:.5g} "
          f"+- {f2['sd_kappa']:.2g} (formal 1 sigma)")
    for p, r1, r2 in zip(S["nine"], f1["res"], f2["res"]):
        print(f"    D {p['D']:<8} {p['src']:<6} c {p['c']:.4e}  res F1 {r1:+.3f}  F2 {r2:+.3f}")
    oo = outer(S)
    p1, q1 = oor("F1", f1, oo)
    p2, q2 = oor("F2", f2, oo)
    o["oor"] = (p1, p2, q1, q2)
    w1 = max(q1, key=lambda x: abs(math.log(x[3])))
    w2 = max(q2, key=lambda x: abs(math.log(x[3])))
    print(f"out-of-range ({len(oo)} changes, D {min(p['D'] for p in oo)}-{max(p['D'] for p in oo)}): "
          f"F1 {'pass' if p1 else 'fail'} (worst predicted/measured {w1[3]:.3g} at D {w1[0]}), "
          f"F2 {'pass' if p2 else 'fail'} (worst {w2[3]:.3g} at D {w2[0]})")
    for a, b in zip(q1, q2):
        print(f"    D {a[0]:<9} F1 {a[3]:9.3g}  F2 {b[3]:6.3f}")
    six = [p for p in S["nine"] if p["D"] >= 3.0155]
    low = [p for p in S["nine"] if p["D"] < 3.0155]
    g1, g2 = f1_fit(six), f2_fit(six)
    lr1 = [f1_at(g1, p["D"]) / p["c"] for p in low]
    lr2 = [f2_at(g2, p["D"], bfun=beta) / p["c"] for p in low]
    o["llo"] = (lr1, lr2)
    print("leave-low-out (fit on the six at D >= 3.0155, predict the three 22-node rows):")
    for p, a, b in zip(low, lr1, lr2):
        print(f"    D {p['D']:<8} F1 {a:.3f}  F2 {b:.3f}")
    print(f"    F1 {'pass' if all(0.8 <= r <= 1.25 for r in lr1) else 'fail'}, "
          f"F2 {'pass' if all(0.8 <= r <= 1.25 for r in lr2) else 'fail'} (factor 1.25)")
    t3 = [t for t in f3_table() if t["a"]]
    ks = [t["kappa"] for t in t3]
    o["kap3"] = (min(ks), float(np.median(ks)), max(ks))
    print(f"F3 kappa over {len(ks)} ladder triples: {min(ks):.4f} .. {max(ks):.4f}, median {np.median(ks):.4f}; "
          f"F2's kappa {f2['kappa']:.4f} {'inside' if min(ks) <= f2['kappa'] <= max(ks) else 'outside'}")
    ps = [t["p"] for t in t3 if t["p"]]
    print(f"F3 power-law exponents p through the same triples: {min(ps):.1f} .. {max(ps):.1f}")
    for k in ("nine_pilot", "nine_pilot_dd384", "all256"):
        g = f2_fit(S[k])
        print(f"F2 on {k} ({len(S[k])}): A {g['A']:.5g} kappa {g['kappa']:.5g} +- {g['sd_kappa']:.2g}, rms {g['rms']:.3f}")
    for k in ("nine", "nine_pilot", "nine_pilot_dd384", "all256"):
        g = f2b_fit(S[k])
        print(f"information, not registered: F2b, A ~ beta^p, on {k} ({len(S[k])}): A0 {g['A0']:.4g} p {g['p']:.3f} "
              f"kappa {g['kappa']:.4f} rms {g['rms']:.3f}; at W56 {f2b_at(g, W56):.3e}")
    strong = [p2 and not p1, f2["rms"] <= 0.5 * f1["rms"]]
    weak1 = [p1 and not p2, f1["rms"] <= 0.5 * f2["rms"]]
    if all(strong):
        v = "F2 strongly"
    elif any(strong) and not any(weak1):
        v = "F2 weakly"
    elif all(weak1):
        v = "F1 strongly"
    elif any(weak1) and not any(strong):
        v = "F1 weakly"
    else:
        v = "neither"
    o["verdict"] = v
    print(f"preference (criteria.md): {v}")
    return o


# ---- step 4: the M the walk needs, and its cost ----

WALL_D = (3.00915625, 3.008, 3.005, 3.003, 3.001)
TOLS = (1e-9, 5e-11)
STEP_D = 3.125e-5                                  # the walk's step in D (W55 -> W56)


def cost_exponent():
    """q of a Newton call's time ~ M^q from raw I1033-win2/cost2.jsonl at 0bb04a7a (tau_map_gain.py cost: win2,
    8 threads, multishoot 1.2.1, the untilted D 3.0475 states at M 256, 320, 384, each on its own plan of 1557, 1619
    and 1623 steps; the slower of its two calls, as its c is): the la.lstsq slope of ln t on ln M, and the two local
    slopes. The call time includes the plan's growth with M."""
    t = {256: 265.016, 320: 536.746, 384: 874.735}
    x = np.array([math.log(m) for m in t])
    y = np.array([math.log(v) for v in t.values()])
    q = la.lstsq(np.column_stack([np.ones_like(x), x]), y, cov=False).x[1]
    return float(q), math.log(t[384] / t[320]) / math.log(384 / 320), math.log(t[320] / t[256]) / math.log(320 / 256)


def walk_calls():
    """W56's call seconds (median of its calls) and the median calls per point of the h22 walk's W points"""
    rr = [r for r in rows("walk_cost.csv") if r["call_s"]]
    w56 = next(r for r in rr if r["point"] == "W56")
    calls = sorted(int(r["newton_calls"]) for r in rr if r["point"].startswith("W"))
    cs = sorted(float(v) for v in w56["call_s"].split())
    return float(np.median(cs)), float(np.median(calls)), int(w56["plan_steps"]), w56["threads"], len(calls)


def m_needed(fit, D, tol, bmode):
    return math.log(fit["A"] / tol) / (fit["kappa"] * beta_ext(D, bmode))


def wall():
    S = sets(changes())
    fits = {k: f2_fit(S[k]) for k in ("nine", "nine_pilot", "nine_pilot_dd384", "all256")}
    q, q_loc, q_lo = cost_exponent()
    qs = (q, min(q_loc, q_lo), max(q_loc, q_lo))
    call320, calls, steps, threads, npts = walk_calls()
    print(f"cost: a call ~ M^q, q {q:.3f} (I1033-win2 fit over M 256-384; local {q_lo:.3f} for 256 -> 320, "
          f"{q_loc:.3f} for 320 -> 384); W56's call {call320:.0f} s at M 320 ({threads} threads, {steps} plan steps); "
          f"{calls:g} calls per point (median of {npts} W points); {1e-3 / STEP_D:.0f} points per 0.001 in D")
    out = []
    for D in WALL_D:
        e320 = [abs(f2_at(f, D, M_LO, 10 ** 9, bfun=lambda d, m=m: beta_ext(d, m))) for f in fits.values()
                for m in ("flat", "trend")]
        for tol in TOLS:
            Ms = [m_needed(f, D, tol, m) for f in fits.values() for m in ("flat", "trend")]
            Mc = m_needed(fits["nine"], D, tol, "flat")
            call = [call320 * (M / 320) ** qq / 3600 for M, qq in ((Mc, qs[0]), (min(Ms), qs[1]), (max(Ms), qs[2]))]
            row = dict(D=D, tol=tol, beta_flat=beta_ext(D, "flat"), beta_trend=beta_ext(D, "trend"),
                       e320=abs(f2_at(fits["nine"], D, M_LO, 10 ** 9, bfun=lambda d: beta_ext(d, "flat"))),
                       e320_lo=min(e320), e320_hi=max(e320), M=Mc, M_lo=min(Ms), M_hi=max(Ms),
                       call_h=call[0], call_h_lo=call[1], call_h_hi=call[2], q=qs[0], q_lo=qs[1], q_hi=qs[2],
                       calls_per_point=calls, point_h=calls * call[0], point_h_lo=calls * call[1],
                       point_h_hi=calls * call[2], per_0p001_h=calls * call[0] * 1e-3 / STEP_D,
                       per_0p001_h_lo=calls * call[1] * 1e-3 / STEP_D, per_0p001_h_hi=calls * call[2] * 1e-3 / STEP_D)
            out.append(row)
            print(f"D {D:<10} tol {tol:.0e}  e(320) {row['e320']:.2e}  M {Mc:6.0f} ({min(Ms):.0f}-{max(Ms):.0f})  "
                  f"call {call[0]:7.1f} h ({call[1]:.1f}-{call[2]:.1f})  point {row['point_h']:8.0f} h  "
                  f"per 0.001 {row['per_0p001_h']:9.0f} h")
    return out


WALL_COLS = ["D", "tol", "beta_flat", "beta_trend", "e320", "e320_lo", "e320_hi", "M", "M_lo", "M_hi", "q", "q_lo",
             "q_hi", "call_h", "call_h_lo", "call_h_hi", "calls_per_point", "point_h", "point_h_lo", "point_h_hi",
             "per_0p001_h", "per_0p001_h_lo", "per_0p001_h_hi"]


def write_csv(rws, path):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(WALL_COLS)
        for r in rws:
            w.writerow([repr(r[k]) if k == "D" else f"{r[k]:.6g}" if isinstance(r[k], float) else r[k]
                        for k in WALL_COLS])


def form_verdict(c, d):
    """criteria.md rule 1: inside the range widened by 1.25 on each side, near within a factor 2 of the central
    value, else miss (any c >= 0 misses)"""
    if c >= 0:
        return "miss", c / d["central"]
    a = sorted((abs(d["lo"]), abs(d["hi"])))
    r = c / d["central"]
    w = 1.0 if MUTATE == "widen" else 1.25
    if a[0] / w <= abs(c) <= a[1] * w:
        return "inside", r
    return ("near" if 0.5 <= r <= 2 else "miss"), r


def preference(c, c1, c2, v1, v2):
    """criteria.md rule 2: F1 against F2 at the quarter points (in ln) between their central values"""
    if v1 == "miss" and v2 == "miss":
        return "neither (both miss)"
    lo, hi = sorted((abs(c1), abs(c2)))
    q1, mid, q2 = lo ** 0.75 * hi ** 0.25, math.sqrt(lo * hi), lo ** 0.25 * hi ** 0.75
    x = abs(c)
    return ("F1, clearly" if x <= q1 else "F1, weakly" if x <= mid else "F2, weakly" if x < q2 else "F2, clearly")


def score_c(c, o):
    v = {F: form_verdict(c, o["forms"][F]) for F in ("F1", "F2", "F3")}
    pref = preference(c, o["forms"]["F1"]["central"], o["forms"]["F2"]["central"], v["F1"][0], v["F2"][0])
    return v, pref


def w56_m320():
    """Delta at W56, M 320, from delta_tilted_lowD.csv's row (parts read as doubles, hp/dd_parts.py)"""
    from mpmath import mp
    sys.path.insert(0, HP)
    import dd_parts
    for r in rows("delta_tilted_lowD.csv"):
        if float(r["D"]) == W56 and int(r["M"]) == M_LO:
            return dd_parts.part(r["Delta_hi"]) + dd_parts.part(r["Delta_lo"]), r
    raise SystemExit("score: no M 320 row at W56 in delta_tilted_lowD.csv")


SCORE_COLS = ["case", "record", "converged", "reason", "Delta_384", "Delta_320", "c_obs", "F1_r", "F1_verdict",
              "F2_r", "F2_verdict", "F3_r", "F3_verdict", "preference", "status", "source"]


def score():
    from mpmath import mp
    mp.dps = 50
    o = forecast(dd=False)
    d320, row = w56_m320()
    rec = json.load(open(arg("--b384")))
    out = []
    cases = [("B384", "kit record (state 4)", rec["Delta_str"], bool(rec["converged"]), rec["reason"])]
    s5 = arg("--state5")
    if s5:
        s = json.load(open(s5))
        cases.append(("B384", "state 5 = state 4 + full step", s["Delta5"], bool(s["bars_met"]), "residual bars"))
    for case, what, dstr, ok, reason in cases:
        c = mp.mpf(dstr) - d320
        v, pref = score_c(float(c), o)
        if what.startswith("kit"):
            status = "registered" if ok else "not scored: the record did not pass the kit's bars (B1)"
        else:
            status = ("deviation: the registered rule applied to a state whose residual passed its own bars"
                      if ok else "not scored: state 5 failed its bars")
        out.append(dict(case=case, record=what, converged=ok, reason=reason, Delta_384=dstr,
                        Delta_320=mp.nstr(d320, 40), c_obs=f"{float(c):.10e}",
                        F1_r=f"{v['F1'][1]:.4f}", F1_verdict=v["F1"][0], F2_r=f"{v['F2'][1]:.4f}",
                        F2_verdict=v["F2"][0], F3_r=f"{v['F3'][1]:.4f}", F3_verdict=v["F3"][0], preference=pref,
                        status=status, source=arg("--source", "")))
    for r in out:
        print(f"{r['record']}: c_obs {r['c_obs']}  F1 {r['F1_verdict']} (r {r['F1_r']})  F2 {r['F2_verdict']} "
              f"(r {r['F2_r']})  F3 {r['F3_verdict']} (r {r['F3_r']})  {r['preference']}  [{r['status']}]")
    p = arg("--csv")
    if p:
        with open(p, "w", newline="") as h:
            w = csv.DictWriter(h, fieldnames=SCORE_COLS)
            w.writeheader()
            w.writerows(out)
    return out


def score_selftest():
    """planted c_obs at each branch of rules 1 and 2, against the registered forecast;
    --mutate=widen (rule 1's range not widened) must fail"""
    o = forecast(dd=False)
    plants = [(-3.0e-6, "F1", "inside", "F1, clearly"), (-4.5e-6, "F1", None, "F1, weakly"),
              (-5.5e-6, "F2", "inside", "F2, weakly"), (-7.0e-6, "F2", "inside", "F2, clearly"),
              (-1.6e-5, "F2", "miss", "neither (both miss)"), (-1.3e-5, "F2", "near", "F2, clearly"),
              (2.0e-6, "F1", "miss", "neither (both miss)")]
    bad = 0
    for c, F, want_v, want_p in plants:
        v, pref = score_c(c, o)
        ok = pref == want_p and (want_v is None or v[F][0] == want_v)
        bad += not ok
        print(f"{'ok  ' if ok else 'FAIL'} c {c:+.2e}: {F} {v[F][0]} (want {want_v}), {pref} (want {want_p})")
    print(f"score selftest: {len(plants) - bad} of {len(plants)} planted values read as planted")
    return 1 if bad else 0


def main():
    global MUTATE
    cmd = sys.argv[1] if len(sys.argv) > 1 else "forecast"
    if cmd == "score":
        if "--selftest" in sys.argv:
            MUTATE = arg("--mutate")
            return score_selftest()
        score()
        return 0
    if cmd == "forecast":
        o = forecast(dd="--registered" not in sys.argv)
        show_forecast(o)
        p = arg("--json")
        if p:
            json.dump(o, open(p, "w"), indent=1)
        return 0
    if cmd == "planted":
        MUTATE = arg("--mutate")
        bad = planted()
        print(f"planted {'yes' if bad == 0 else 'no'}: {bad} failed" + (f" (control {MUTATE})" if MUTATE else ""))
        return 1 if bad else 0
    if cmd == "fit":
        real_fit()
        return 0
    if cmd == "wall":
        r = wall()
        p = arg("--csv")
        if p:
            write_csv(r, p)
        return 0
    if cmd == "plot":
        import m_wall_plot
        m_wall_plot.main(arg("--svg", os.path.join(DATA, "m_wall_lowD.svg")))
        return 0
    print("unknown command", cmd)
    return 2


if __name__ == "__main__":
    sys.exit(main())
