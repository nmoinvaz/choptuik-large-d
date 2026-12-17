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
with equal weights. Subcommands (from hp/):

    python3 i1153/m_wall.py forecast [--json PATH]   each form's Delta(384) - Delta(320) at W56 and its spread
    python3 i1153/m_wall.py planted [--mutate=kappa|shape|drop]   planted changes at the real D and M must give back
                                                     the planted parameters (exit 0); a --mutate run must fail (exit 1)
    python3 i1153/m_wall.py fit                     the real fits, residuals and leave-out tests
    python3 i1153/m_wall.py wall [--csv PATH]       M for 1e-9 and 5e-11 at D 3.008 .. 3.001 and the cost
    python3 i1153/m_wall.py plot [--svg PATH]       the graph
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


def f2_model(lnA, kap, b, M1, M2):
    """ln|e(M1) - e(M2)| and its derivatives in (lnA, kappa)"""
    u1, u2 = kap * b * M1, kap * b * M2
    g = 1 - math.exp(-(u2 - u1))
    y = lnA - u1 + math.log(g)
    dk = -b * M1 + math.exp(-(u2 - u1)) * b * (M2 - M1) / g
    return y, 1.0, dk


def f2_fit(pts, bfun=None, kap0=2.0, it=60):
    """Gauss-Newton on ln|c| over (lnA, kappa): dict(A, kappa, rms, res)"""
    bfun = bfun or beta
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
    return dict(A=math.exp(lnA), kappa=kap, rms=float(np.sqrt(np.mean(res ** 2))), res=res)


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


def ladder_triples(lad, Mmin=256, cmin=1e-14):
    """per ladder D: the triples (M1, M2, M3) of consecutive M >= Mmin whose two changes exceed cmin in size"""
    out = []
    for D, mv in sorted(lad.items()):
        ms = [m for m, _ in mv if m >= Mmin]
        dv = {m: v[0] + v[1] for m, v in mv}
        for i in range(len(ms) - 2):
            t = ms[i:i + 3]
            c1, c2 = dv[t[1]] - dv[t[0]], dv[t[2]] - dv[t[1]]
            if abs(c1) > cmin and abs(c2) > cmin:
                out.append((D, tuple(t), tuple(dv[m] for m in t)))
    return out


def f3_table(lad=None, Mmin=256, cmin=1e-14):
    lad = lad or ladders()
    out = []
    for D, t, y in ladder_triples(lad, Mmin, cmin):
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


def forecast(D=W56):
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
    for t in f3_table():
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


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else "forecast"
    if cmd == "forecast":
        o = forecast()
        show_forecast(o)
        p = arg("--json")
        if p:
            json.dump(o, open(p, "w"), indent=1)
        return 0
    print("unknown command", cmd)
    return 2


if __name__ == "__main__":
    sys.exit(main())
