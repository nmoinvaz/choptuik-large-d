#!/usr/bin/env python3
"""Form P, the cut formula of #1206 Amendment 10 (hp/data/formula_cut_refit_ns-18.2_K56_allrows.json and its 49-term
comparison fit _K48_), scored at the rows of main's tables it was not fitted on, by the rule written before the run
(raw I1206-mac-walk/criteria.md). Writes data/formula_cut_score.csv.

P's 1411 rows are formula_cut_refit.load_rows at the files' data_commit with the A10 tilted set (raw
I1206-dh610/step1/tilted_points_a7.csv), every row fitted. Step 0 reproduces the stored numbers from the coefficients
(Delta_inf, Delta_3, max |r|/sigma and chi2/dof over the 1411 rows, the misses at the six lowD D) and stops with exit 1
if one does not. Then each new row is scored:

    X  best rows of delta_tilted_lowD.csv below P's lowest fitted D (3.031): extrapolation
    R  best tilted rows at a fitted D whose solve is not P's input there
    I  kind direct rows of delta_all.csv that P did not fit (interpolation)
    H  dd rows whose value or sigma changed since P's data commit (higher-M re-solves)

z_err = (P - Delta) / err, err from the row's own table (tilted: |change_from_lower_M|, else the larger of newton_shift
and spread; dd and direct: delta_all.csv's err). On tilted rows also z_M = (P - Delta) / s, s the measured M 320 -> 384
change, or for a one-M row s(D) = 3.447011e-7 * 2^((3.0155 - D) / 0.002). Inside |z| <= 1, near miss <= 3, miss above.
Tilted and dd rows are read at the double float(D), direct rows at the decimal of their D string (AGENTS.md, Stored D).
sd_fit is P's formal 1 sigma at each row, sqrt(t^T N^-1 t) under the sigmas of its fit; it is context, not a verdict,
and the script also counts the rows of each class whose |P - Delta| is within 1 and 3 of it.

    git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw     (once, from the checkout's root)
    cd hp && python3 formula_cut_score.py [--raw ROOT]        ROOT: that clone (default ../../choptuik-large-d-raw); about 2 min
    cd hp && python3 formula_cut_score.py --verify            rebuilds the table and compares it cell by cell (exit 1 on a difference)
    cd hp && python3 formula_cut_score.py --verify --mutate=cell   one stored cell changed: --verify must fail (exit 1)
    cd hp && python3 formula_cut_score.py --mutate=coef       c_0 moved by 1e-30: step 0 must fail (exit 1)
    cd hp && python3 formula_cut_score.py --mutate=shift20[:D]   one new tilted row's Delta moved by 20 s away from P: it must
                                                              score a miss, and the script then exits 1 (exit 0: the control did not fire)
"""
import csv
import json
import os
import subprocess
import sys
from decimal import Decimal

import numpy as np
from flint import arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import formula_cut_refit as R  # noqa: E402

DATA = os.path.join(HERE, "data")
FILES = {K: os.path.join(DATA, f"formula_cut_refit_ns-18.2_K{K}_allrows.json") for K in (56, 48)}
OF_RECORD = 56                                   # the README's formula; K 48 is its comparison fit
TILTED_A7 = "I1206-dh610/step1/tilted_points_a7.csv"
A10_REAL = "I1206-dh610/a10/real/real_P.json"   # A10's solve values at the six lowD D
OUT = os.path.join(DATA, "formula_cut_score.csv")
BITS = 256
S_D, S_STEP = 3.0155, 0.002                     # the M scale's anchor D and its doubling step in D
S_ANCHOR = 3.447011e-7                           # criteria.md: |change_from_lower_M| at D 3.0155, M 384
INSIDE, NEAR = 1.0, 3.0
COLS = ["cls", "D", "M", "chart", "Delta", "P", "P48", "miss", "spread", "err", "err_kind", "z_err", "verdict_err",
        "s", "s_kind", "z_M", "verdict_M", "z_M0", "sd_fit", "fit_sigma", "a10", "source"]


def arg(k, d=None):
    for a in sys.argv[1:]:
        if a == k and sys.argv.index(a) + 1 < len(sys.argv):
            return sys.argv[sys.argv.index(a) + 1]
        if a.startswith(k + "="):
            return a.split("=", 1)[1]
    return d


def verdict(z):
    if z is None:
        return ""
    return "inside" if abs(z) <= INSIDE else "near miss" if abs(z) <= NEAR else "miss"


def m_scale(D):
    return S_ANCHOR * 2 ** ((S_D - D) / S_STEP)


def d_float(s):
    """a tilted or dd row's D: the double its solve was made at, exactly"""
    return arb(float(s))


def d_decimal(s):
    """a direct row's D: the decimal of its string, as the 1024-bit midpoint (formula_cut_refit.dexact)"""
    p, ctx.prec = ctx.prec, 1024
    x = arb(s).mid()
    ctx.prec = p
    return x


def cheb_at(D, ns, K):
    """T_0..T_K at 2 zeta(D) - 1, D an arb, as formula_cut_refit.zeta and basis form them"""
    ctx.prec = BITS
    n = D - 2
    u = (2 * n - (1 + arb(ns))) / (1 - arb(ns))
    x = 2 * (u - (u * u - 1).sqrt()) - 1
    T = [arb(1), x]
    for _ in range(K - 1):
        T.append(2 * x * T[-1] - T[-2])
    return T[:K + 1]


def value(c, T):
    ctx.prec = BITS
    return sum((ck * t for ck, t in zip(c, T)), arb(0))


def load_formula(K, mutate):
    J = json.load(open(FILES[K]))
    ns = float(J["n_s"])
    assert str(Decimal(ns)) == J["n_s_exact"], "n_s is not the double of n_s_exact"
    assert J["K"] == K and len(J["c"]) == K + 1
    ctx.prec = BITS
    c = [arb(x) for x in J["c"]]
    if mutate == "coef":
        c[0] += arb("1e-30")
    return J, ns, c


def ulps(a, b, n=2):
    """a and b equal as doubles, or within n units in the last place of b"""
    return a == b or abs(a - b) <= n * np.spacing(abs(b))


def fit_rows(commit, tilted_csv):
    """P's own rows, every one fitted (final_a7.py), with D read as P's reader read it"""
    R.set_roles = lambda rows: None
    rows = R.load_rows(commit, tilted_csv)
    for r in rows:
        r.role = "fit"
    return rows


def step0(K, J, ns, c, rows, a10):
    """the stored numbers from the coefficients; returns (failures, lines, System of the K fit on its rows)"""
    ctx.prec = BITS
    out = []
    dinf = sum((ck * (1 if k % 2 == 0 else -1) for k, ck in enumerate(c)), arb(0)).mid().str(25, radius=False)
    d3 = sum(c, arb(0)).mid().str(15, radius=False)
    T = R.basis(rows, ns, K, BITS)
    sy = R.System(rows, T, range(len(rows)), K, BITS)
    r = sy.resid(c, range(len(rows)))
    mx, chi = float(np.abs(r).max()), float(np.sum(r ** 2) / (len(rows) - K - 1))
    chk = [("R1 Delta_inf", dinf, J["Delta_inf"], dinf == J["Delta_inf"]),
           ("R2 Delta_3", d3, J["Delta_3"], d3 == J["Delta_3"]),
           ("R3 rows", len(rows), J["rows"], len(rows) == J["rows"]),
           ("R3 max |r|/sigma", mx, J["max_abs_residual_over_sigma"], ulps(mx, J["max_abs_residual_over_sigma"])),
           ("R3 chi2/dof", chi, J["chi2_per_dof"], ulps(chi, J["chi2_per_dof"]))]
    low = {x["D"]: x for x in a10[f"K{K}"]["low"]}
    ctx.prec = BITS
    Ni = sy.N.inv()
    for x in J["lowD"]["rows"]:
        T = cheb_at(d_decimal(x["D"]), ns, K)
        miss = float(value(c, T) - arb(low[x["D"]]["value"]))
        chk.append((f"R4 miss at D {x['D']}", miss, x["miss"], ulps(miss, x["miss"])))
        sd = sd_fit(sy, Ni, T)
        out.append(f"  R5 (context) sd_fit at D {x['D']}: {sd!r} against {x['sd_fit']!r}, relative {abs(sd / x['sd_fit'] - 1):.1e}")
    lines = [f"  K {K} {name}: {got!r} against {want!r}: {'ok' if ok else 'FAIL'}" for name, got, want, ok in chk]
    bad = [f"K {K} {name}" for name, _, _, ok in chk if not ok]
    return bad, lines + out, sy, Ni


def sd_fit(sy, Ni, T):
    """sqrt(t^T N^-1 t), t_k = T_k(D): the formal 1 sigma of the fit's value at D under its rows' sigmas"""
    ctx.prec = BITS
    t = T[:sy.K + 1]
    q = sum((t[a] * Ni[a, b].mid() * t[b] for a in range(sy.K + 1) for b in range(sy.K + 1)), arb(0))
    return float(abs(q).sqrt())


def reader_shift(rows, ns, c, K):
    """P's reader took the dd and tilted rows' D at the decimal of their strings; they were solved at the double.
    Largest |P(decimal) - P(double)| / sigma over those rows, and its D"""
    ctx.prec = BITS
    best = (0.0, None)
    for r in rows:
        if r.group in ("dd", "tilted"):
            v = float(abs(value(c, cheb_at(d_decimal(r.Ds), ns, K)) - value(c, cheb_at(d_float(r.Ds), ns, K)))) / r.sigma
            best = max(best, (v, r.Ds))
    return best


def tilted_rows():
    return [r for r in csv.DictReader(open(os.path.join(DATA, "delta_tilted_lowD.csv"))) if r["best"] == "1"]


def tilted_err(r):
    if r["change_from_lower_M"]:
        return abs(float(r["change_from_lower_M"])), "dM"
    terms = [abs(float(r[k])) for k in ("newton_shift", "spread") if r[k] != ""]
    return (max(terms), "convergence") if terms else (None, "none")


def new_rows(old, tilted_a7, a10_sources):
    """[dict] of the rows to score: Ds, D (arb), y (arb), cls, err, err_kind, M, chart, source, a10, fit_sigma"""
    out = []
    lo = min(float(r["D"]) for r in tilted_a7)
    fitted = {(float(r["D"]), r["source"]) for r in tilted_a7}
    fitted_D = {float(r["D"]) for r in tilted_a7}
    for r in tilted_rows():
        D = float(r["D"])
        if D < lo:
            cls = "X"
        elif D in fitted_D and (D, r["source"]) not in fitted:
            cls = "R"
        else:
            continue
        ctx.prec = BITS
        err, kind = tilted_err(r)
        out.append(dict(cls=cls, Ds=r["D"], D=d_float(r["D"]), y=arb(float(r["Delta_hi"])) + arb(float(r["Delta_lo"])),
                        err=err, err_kind=kind, M=r["M"], chart=r["chart"], source=r["source"], tilted=r,
                        a10="1" if r["source"] in a10_sources else "", fit_sigma=""))
    allr = list(csv.DictReader(open(os.path.join(DATA, "delta_all.csv"))))
    odirect = {r.Ds for r in old if r.group == "direct"}
    for r in allr:
        if r["kind"] == "direct" and r["D"] not in odirect:
            ctx.prec = BITS
            out.append(dict(cls="I", Ds=r["D"], D=d_decimal(r["D"]), y=arb(r["Delta"]), err=float(r["err"]) if r["err"] else None,
                            err_kind=r["err_kind"], M=r["M"], chart="", source=r["source"], a10="", fit_sigma=""))
    F = R.F
    F.DATA = DATA
    pts, drop = F.points(), set(F.dropped())
    odd = {r.D: r for r in old if r.group == "dd"}
    alld = {round(float(r["D"]), 6): r for r in allr if r["kind"] == "dd"}
    ctx.prec = BITS
    for d in sorted(pts):
        if d in drop:
            continue
        y = arb(pts[d][0]) + arb(pts[d][1])
        o = odd.get(d)
        if o is not None and o.y.mid() == y.mid() and o.sigma == pts[d][2]:
            continue
        a = alld.get(d, dict(err="", err_kind="not in delta_all.csv", M=""))
        out.append(dict(cls="H", Ds=repr(d), D=d_float(repr(d)), y=y, err=float(a["err"]) if a["err"] else None, err_kind=a["err_kind"],
                        M=a["M"], chart="", source=pts[d][3], a10="", fit_sigma="" if o is None else f"{o.sigma:.3g}"))
    return out


def score(row, P, P48, sd=None):
    """the CSV row of one new row (P, P48 the two fits' values there, arb)"""
    ctx.prec = BITS
    miss = float(P - row["y"])
    z_err = miss / row["err"] if row["err"] else None
    s = s_kind = z_M = z_M0 = None
    if "tilted" in row:
        t = row["tilted"]
        if t["change_from_lower_M"]:
            s, s_kind = abs(float(t["change_from_lower_M"])), "dM"
        else:
            s, s_kind = m_scale(float(row["Ds"])), "law"
            z_M0 = miss / S_ANCHOR
        z_M = miss / s
    g = lambda v, f=".4g": "" if v is None else format(v, f)  # noqa: E731
    return dict(cls=row["cls"], D=row["Ds"], M=row["M"], chart=row["chart"], Delta=row["y"].mid().str(30, radius=False),
                P=P.mid().str(30, radius=False), P48=P48.mid().str(30, radius=False), miss=g(miss), spread=g(float(P - P48)),
                err=g(row["err"], ".3g"), err_kind=row["err_kind"], z_err=g(z_err), verdict_err=verdict(z_err), s=g(s), s_kind=s_kind or "",
                z_M=g(z_M), verdict_M=verdict(z_M), z_M0=g(z_M0), sd_fit=g(sd), fit_sigma=row["fit_sigma"], a10=row["a10"], source=row["source"])


def headline(o):
    return o["verdict_M"] if o["cls"] in ("X", "R") else o["verdict_err"]


def main():
    mutate = arg("--mutate", "")
    raw = arg("--raw", os.path.join(HERE, "..", "..", "choptuik-large-d-raw"))
    tilted_csv = os.path.join(raw, TILTED_A7)
    a10 = json.load(open(os.path.join(raw, A10_REAL)))
    F = {K: load_formula(K, "coef" if mutate == "coef" else "") for K in FILES}
    commit = F[OF_RECORD][0]["data_commit"]
    assert all(F[K][0]["data_commit"] == commit for K in F)
    print(f"P: {os.path.basename(FILES[OF_RECORD])} (K 48 beside it), data commit {commit}, tilted set {TILTED_A7}")
    old = fit_rows(commit, tilted_csv)
    print(f"P's rows: {len(old)}, " + ", ".join(f"{g} {sum(1 for r in old if r.group == g)}" for g in ("dd", "direct", "tilted"))
          + f"; fitted D {min(r.D for r in old):g} to {max(r.D for r in old):g}")
    bad, sysN = [], {}
    print("Step 0, the stored numbers from the coefficients:")
    for K in FILES:
        J, ns, c = F[K]
        b, lines, sy, Ni = step0(K, J, ns, c, old, a10)
        print("\n".join(lines))
        bad += b
        sysN[K] = (sy, Ni)
    if bad:
        print(f"step 0 FAILED: {bad}; nothing scored")
        sys.exit(1)
    J, ns, c = F[OF_RECORD]
    v, at = reader_shift(old, ns, c, OF_RECORD)
    print(f"reader: P's reader took the dd and tilted rows' D at the decimal; the double moves P by up to {v:.3g} sigma (D {at})")
    a10_paths = set()
    for x in a10["K56"]["low"]:                  # A10 names a solve by folder and tag ("I1153-dh610/pilot p5y (...)")
        folder, tag = x["source"].split(" ")[0], x["source"].split(" ")[1].rstrip(",")
        a10_paths |= {r["source"] for r in tilted_rows() if float(r["D"]) == float(x["D"]) and r["M"] == str(x["M"])
                      and r["source"].startswith(f"{folder}/{tag}_D")}
    rows = new_rows(old, list(csv.DictReader(open(tilted_csv))), a10_paths)
    out = []
    sy, Ni = sysN[OF_RECORD]
    for row in rows:
        T = cheb_at(row["D"], ns, OF_RECORD)
        P = value(c, T)
        P48 = value(F[48][2], cheb_at(row["D"], F[48][1], 48))
        sd = sd_fit(sy, Ni, T)
        out.append(score(row, P, P48, sd))
        row["P"], row["sd"] = P, sd
    out.sort(key=lambda o: ("XRIH".index(o["cls"]), float(o["D"])))
    print("Verdicts (headline: z_M on tilted rows, z_err on dd and direct rows):")
    for cls in "XRIH":
        sel = [o for o in out if o["cls"] == cls]
        if not sel:
            continue
        cnt = {k: sum(1 for o in sel if headline(o) == k) for k in ("inside", "near miss", "miss")}
        ce = {k: sum(1 for o in sel if o["verdict_err"] == k) for k in ("inside", "near miss", "miss")}
        print(f"  {cls}: {len(sel)} rows, D {sel[0]['D']} to {sel[-1]['D']}: headline {cnt}; score 1 (err) {ce}")
    print("Against P's formal sd (context, not a verdict):")
    for cls in "XRIH":
        sel = [o for o in out if o["cls"] == cls]
        r = [abs(float(o["miss"])) / float(o["sd_fit"]) for o in sel]
        if r:
            w = max(sel, key=lambda o: abs(float(o["miss"])) / float(o["sd_fit"]))
            print(f"  {cls}: |P - Delta| <= sd {sum(1 for v in r if v <= INSIDE)}, <= 3 sd {sum(1 for v in r if INSIDE < v <= NEAR)}, "
                  f"above {sum(1 for v in r if v > NEAR)}; largest {max(r):.3g} at D {w['D']}")
    X = [o for o in out if o["cls"] == "X"]
    if X:
        miss_D = [float(o["D"]) for o in X if o["verdict_M"] == "miss"]
        top = max(miss_D) if miss_D else None
        below = [o for o in X if float(o["D"]) <= top] if top else []
        print(f"  X misses on z_M: {len(miss_D)}; the highest D with a miss {top}; rows at or below it that miss: "
              f"{sum(1 for o in below if o['verdict_M'] == 'miss')} of {len(below)}")
        print(f"  X max |z_M| {max(abs(float(o['z_M'])) for o in X):.3g} at D {max(X, key=lambda o: abs(float(o['z_M'])))['D']}; "
              f"sensitivity z_M0 (no growth): misses {sum(1 for o in X if o['z_M0'] and abs(float(o['z_M0'])) > NEAR)} "
              f"of {sum(1 for o in X if o['z_M0'])} one-M rows")
    if mutate.startswith("shift20"):
        Dm = mutate.split(":", 1)[1] if ":" in mutate else None
        by = {(o["cls"], o["D"]): o for o in out}
        cand = [r for r in rows if r["cls"] in ("X", "R") and (Dm is None or r["Ds"] == Dm)]
        if Dm is None:                           # the X row with the smallest |z_M|
            cand = sorted((r for r in cand if r["cls"] == "X"), key=lambda r: abs(float(by["X", r["Ds"]]["z_M"])))
        if not cand:
            sys.exit(f"--mutate=shift20: no new tilted row at D {Dm}")
        r = cand[0]
        o0 = by[r["cls"], r["Ds"]]
        s = float(o0["s"])
        ctx.prec = BITS
        sign = 1 if float(o0["miss"]) >= 0 else -1
        r2 = dict(r, y=r["y"] - sign * 20 * arb(s))
        P48 = value(F[48][2], cheb_at(r["D"], F[48][1], 48))
        o = score(r2, r["P"], P48, r["sd"])
        print(f"control shift20: D {r['Ds']} ({r['cls']}), z_M {o0['z_M']} ({o0['verdict_M']}) -> {o['z_M']} ({o['verdict_M']}) with Delta moved by "
              f"{-sign * 20 * s:.3g}")
        if o["verdict_M"] == "miss":
            print("control fired: the moved row scores a miss")
            sys.exit(1)
        print("CONTROL DID NOT FIRE")
        sys.exit(0)
    if "--verify" in sys.argv:
        old_csv = list(csv.DictReader(open(OUT)))
        if mutate == "cell":                     # the control: one stored cell changed, so the comparison must fail
            old_csv[0]["miss"] = "0"
        diff = [(i, k, a.get(k), b.get(k)) for i, (a, b) in enumerate(zip(old_csv, out)) for k in COLS if str(a.get(k)) != str(b.get(k))]
        if len(old_csv) != len(out) or diff:
            print(f"verify: {len(old_csv)} rows stored, {len(out)} rebuilt; {len(diff)} cells differ, first {diff[:3]}")
            sys.exit(1)
        print(f"verify: the {len(out)} rows equal {os.path.relpath(OUT, HERE)} cell by cell")
        return
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS, lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    head = subprocess.run(["git", "-C", HERE, "rev-parse", "--short=9", "HEAD"], capture_output=True, text=True).stdout.strip()
    print(f"written {os.path.relpath(OUT, HERE)} ({len(out)} rows; tables of the checkout at {head})")


if __name__ == "__main__":
    main()
