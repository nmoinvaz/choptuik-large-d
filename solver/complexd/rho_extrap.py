"""
Step 2 of #1232, the analysis: the jump rho(x) = Im Delta(x + i0) from solves at Im D = eps, by extrapolation in eps, and
the pass rule against the cut formula's jump. Criteria: raw I1232-dh370/criteria.md (Step 2, Pilot, and its amendments).

For each N the solves at x + i eps, eps in E = {1, 1/2, 1/4, 1/8, 1/16}, come from OUTDIR/march_N<N>_cut.jsonl (march_cut.py;
the last record with ok at that D). The degree d = 2, 3, 4 value is the polynomial through the d + 1 smallest eps read at 0.
rho_solve is the d = 3 value, the degree spread is max(|rho_2 - rho_3|, |rho_4 - rho_3|), and the pass rule is

    |rho_N48 - rho_f|  <=  3 max( |rho_N48 - rho_N32| , |rho_K56 - rho_K48| ),   rho_f = Im Delta_f^{K48}(x + i0).

vacuous: the band is not below |rho_f|. extrapolation-limited: the degree spread exceeds |rho_N48 - rho_f|. E1 (planted truth):
the same scheme applied to Im Delta_f^{K48}(x + i eps); its error e_x against the closed form is reported. The same-scheme
comparison extrapolates Im(Delta_solve - Delta_f^{K48}) and applies the rule with the N change of that quantity and the
extrapolated Im(Delta_f^{K56} - Delta_f^{K48}). The gate P2 is the rule at eps = 1 on the complex Delta.

--mutate: eps (E1 and the solves read at -eps), signflip (rho_f of the rule with its sign flipped). --selftest plants
Im Delta(eps) = rho0 + a eps + b eps^2 + c eps^3 and checks the d = 3 value, the rule inside and outside the band, and
that the mutations fail.

usage: python3 rho_extrap.py INPUTS MARCHDIR OUTDIR [--xs 2.9,2.5] [--mutate NAME] | --selftest
"""
import argparse, json, os, sys
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from cut_jump import DPS, load_inputs, closed, XS   # noqa: E402

EPS = ["1", "0.5", "0.25", "0.125", "0.0625"]


def lagrange0(eps, vals):
    """the interpolating polynomial through (eps_i, vals_i), read at 0"""
    tot = mp.mpf(0)
    for i, (ei, vi) in enumerate(zip(eps, vals)):
        w = mp.mpf(1)
        for j, ej in enumerate(eps):
            if j != i:
                w *= (0 - ej) / (ei - ej)
        tot += w * vi
    return tot


def extrap(eps, vals):
    """eps descending as in EPS; degrees 2, 3, 4 on the d + 1 smallest. Returns (rho_3, spread, {d: value})"""
    pts = sorted(zip([mp.mpf(e) for e in eps], vals))
    e = [p[0] for p in pts]
    v = [p[1] for p in pts]
    r = {d: lagrange0(e[:d + 1], v[:d + 1]) for d in (2, 3, 4)}
    return r[3], max(abs(r[2] - r[3]), abs(r[4] - r[3])), r


def rule(rho_solve, rho_other_N, rho_f, spread_K, spread_deg, flip=False):
    """the pass rule and its flags; spread_K is |rho_K56 - rho_K48|, rho_other_N the other N's rho"""
    rf = -rho_f if flip else rho_f
    n_change = abs(rho_solve - rho_other_N)
    band = 3 * max(n_change, spread_K)
    diff = abs(rho_solve - rf)
    return dict(diff=float(diff), n_change=float(n_change), spread_K=float(spread_K), band=float(band), ok=bool(diff <= band),
                vacuous=bool(band >= abs(rf)), extrapolation_limited=bool(spread_deg > diff), degree_spread=float(spread_deg))


def read_records(path):
    """last ok record per (D_re, D_im)"""
    out = {}
    if not os.path.exists(path):
        return out
    for line in open(path):
        try:
            r = json.loads(line)
        except ValueError:
            continue
        if r.get("ok"):
            out[(r["D_re"], r["D_im"])] = r
    return out


def formula_at(cc, J, rec_or_D, eps_sign=1):
    re, im = (rec_or_D["D_re"], rec_or_D["D_im"]) if isinstance(rec_or_D, dict) else rec_or_D
    return cc.Formula(J).value(cc.cplx(repr(re), repr(eps_sign * im)))


def solve_series(recs, x, eps_sign=1):
    """{eps string: Delta_solve (mpc)} for the eps of E present at x"""
    out = {}
    for e in EPS:
        r = recs.get((float(x), float(e)))
        if r is not None:
            out[e] = mp.mpc(r["Delta_re"], r["Delta_im"])
    return out


def e1(cc, J48, x, rho_f48, spread_K, s=1):
    """planted truth: the scheme on Im Delta_f^{K48}(x + i s eps) against the closed form; E1 (band 3 spread_K, vacuous where the
    band exceeds |rho_f|) and E1' (1e-2 |rho_f|, amendment A5)"""
    fe = [mp.im(formula_at(cc, J48, (float(x), float(e)), s)) for e in EPS]
    r3, sp, _ = extrap(EPS, fe)
    ex = abs(r3 - rho_f48)
    return dict(rho_scheme=mp.nstr(r3, 15), error=float(ex), rel_error=float(ex / abs(rho_f48)), degree_spread=float(sp),
                band_3x_spread_K=float(3 * spread_K), E1_ok=bool(ex <= 3 * spread_K), E1_vacuous=bool(3 * spread_K >= abs(rho_f48)),
                E1p_ok=bool(ex <= mp.mpf("1e-2") * abs(rho_f48)))


def analyse(cc, Js, recs32, recs48, x, mut=None):
    s = -1 if mut == "eps" else 1
    J48, J56 = Js[48], Js[56]
    rho_f48, rho_f56 = mp.im(closed(J48, x)[2]), mp.im(closed(J56, x)[2])
    spread_K = abs(rho_f56 - rho_f48)
    row = dict(x=x, rho_f_K48=mp.nstr(rho_f48, 15), rho_f_K56=mp.nstr(rho_f56, 15), spread_K=mp.nstr(spread_K, 8))
    row["E1"] = e1(cc, J48, x, rho_f48, spread_K, s)
    sers = {N: solve_series(recs, x, s) for N, recs in ((32, recs32), (48, recs48))}
    row["points"] = {N: sorted(sers[N]) for N in sers}
    if not all(len(sers[N]) == len(EPS) for N in sers):
        row["verdict"] = "not reached"
        return row
    res = {}
    for N in (32, 48):
        v = [mp.im(sers[N][e]) for e in EPS]
        r3N, spN, rN = extrap(EPS, v)
        res[N] = (r3N, spN)
        row[f"rho_N{N}"] = dict(d3=mp.nstr(r3N, 15), d2=mp.nstr(rN[2], 15), d4=mp.nstr(rN[4], 15), degree_spread=float(spN))
    row["rule"] = rule(res[48][0], res[32][0], rho_f48, spread_K, res[48][1], flip=(mut == "signflip"))
    # same scheme: Im(Delta_solve - Delta_f^{K48}) over E
    dd = {}
    for N in (32, 48):
        v = [mp.im(sers[N][e] - formula_at(cc, J48, (float(x), float(e)), s)) for e in EPS]
        dd[N] = extrap(EPS, v)
    kk = extrap(EPS, [mp.im(formula_at(cc, J56, (float(x), float(e)), s) - formula_at(cc, J48, (float(x), float(e)), s)) for e in EPS])
    band = 3 * max(abs(dd[48][0] - dd[32][0]), abs(kk[0]))
    row["same_scheme"] = dict(d3_N48=mp.nstr(dd[48][0], 15), d3_N32=mp.nstr(dd[32][0], 15), spread_K_ex=mp.nstr(abs(kk[0]), 8),
                              band=float(band), ok=bool(abs(dd[48][0]) <= band), vacuous=bool(band >= abs(rho_f48)))
    if row["rule"]["ok"]:
        row["verdict"] = "unresolved (vacuous band)" if row["rule"]["vacuous"] else "agrees"
    elif row["same_scheme"]["ok"]:
        row["verdict"] = "extrapolation-limited, formula consistent"
    else:
        row["verdict"] = "formula's cut is not where Delta's is, or a shared solve error the N change cannot show"
    return row


def e1_all(cc, Js, mut=None):
    """E1 and E1' at the eight x of step 1, with the sign-of-eps control run alongside"""
    s = -1 if mut == "eps" else 1
    rows = []
    for x in XS:
        rf48, rf56 = mp.im(closed(Js[48], x)[2]), mp.im(closed(Js[56], x)[2])
        r = e1(cc, Js[48], x, rf48, abs(rf56 - rf48), s)
        c = e1(cc, Js[48], x, rf48, abs(rf56 - rf48), -s)
        r["x"] = x
        r["control_moved"] = float(abs(mp.mpf(c["rho_scheme"]) - mp.mpf(r["rho_scheme"])))
        r["control_E1p_ok"] = c["E1p_ok"]
        rows.append(r)
    return rows


def gate_p2(cc, Js, recs32, recs48, x):
    """the rule at eps = 1 on the complex Delta"""
    r32, r48 = recs32.get((float(x), 1.0)), recs48.get((float(x), 1.0))
    if r32 is None or r48 is None:
        return dict(x=x, verdict="not reached", N32=r32 is not None, N48=r48 is not None)
    d32, d48 = mp.mpc(r32["Delta_re"], r32["Delta_im"]), mp.mpc(r48["Delta_re"], r48["Delta_im"])
    f48, f56 = formula_at(cc, Js[48], r48), formula_at(cc, Js[56], r48)
    n_change, spread = abs(d48 - d32), abs(f56 - f48)
    band = 3 * max(n_change, spread)
    diff = abs(d48 - f48)
    return dict(x=x, diff=float(diff), n_change=float(n_change), spread_K=float(spread), band=float(band), ok=bool(diff <= band),
                vacuous=bool(band >= abs(f48)), Delta_N48=str(d48), Delta_N32=str(d32), Delta_f_K48=mp.nstr(f48, 15))


def selftest():
    bad = []
    rho0, a, b, c = mp.mpf("-0.37"), mp.mpf("1.9"), mp.mpf("-4.2"), mp.mpf("7.5")
    vals = [rho0 + a * mp.mpf(e) + b * mp.mpf(e) ** 2 + c * mp.mpf(e) ** 3 for e in EPS]
    r3, sp, r = extrap(EPS, vals)
    if abs(r3 - rho0) > 1e-12 or abs(r[4] - rho0) > 1e-12 or abs(r[2] - rho0) < 1e-6:
        bad.append(f"planted cubic: d3 {mp.nstr(r3, 15)} d4 {mp.nstr(r[4], 15)} d2 {mp.nstr(r[2], 15)}")
    if abs(extrap(EPS, [-v for v in vals])[0] + rho0) > 1e-12:
        bad.append("sign of the data")
    def case(delta, n_change, spread_K, deg, flip=False):
        return rule(rho0 + delta, rho0 + delta - n_change, rho0, spread_K, deg, flip)
    t = mp.mpf("1e-4")
    inside, outside = case(2 * t, t, t, sp), case(100 * t, t, t, sp)           # band 3e-4
    flipped = case(2 * t, t, t, sp, flip=True)
    vac = case(0, 0, mp.mpf(10), sp)
    lim = case(mp.mpf("1e-3"), mp.mpf("1e-9"), mp.mpf("1e-9"), mp.mpf("1e-2"))
    if not inside["ok"] or outside["ok"]:
        bad.append(f"rule: inside {inside['ok']}, outside {outside['ok']}")
    if flipped["ok"]:
        bad.append("the sign-flipped rho_f still passes")
    if not (vac["ok"] and vac["vacuous"]):
        bad.append("a band above |rho_f| is not flagged vacuous")
    if lim["ok"] or not lim["extrapolation_limited"]:
        bad.append("extrapolation-limited flag")
    print("planted cubic: d3", mp.nstr(r3, 15), "d2", mp.nstr(r[2], 15), "d4", mp.nstr(r[4], 15))
    print("rule inside", inside["ok"], "outside", outside["ok"], "flipped", flipped["ok"], "vacuous", vac["vacuous"], "ext-limited", lim["extrapolation_limited"])
    print("SELFTEST", "FAIL: " + "; ".join(bad) if bad else "PASS")
    sys.exit(1 if bad else 0)


def main():
    mp.mp.dps = DPS
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs", nargs="?")
    ap.add_argument("march", nargs="?")
    ap.add_argument("out", nargs="?")
    ap.add_argument("--xs", default="2.9,2.5")
    ap.add_argument("--mutate", default=None, choices=["eps", "signflip"])
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--e1_only", action="store_true", help="E1 and E1' only; reads no solve record")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    cc, Js = load_inputs(a.inputs)
    if a.e1_only:
        os.makedirs(a.out, exist_ok=True)
        rows = e1_all(cc, Js, a.mutate)
        for r in rows:
            print("E1", r["x"], f"e_x {r['error']:.3e} rel {r['rel_error']:.3e} spread_d {r['degree_spread']:.2e} E1 {r['E1_ok']}"
                  f" (vacuous {r['E1_vacuous']}) E1' {r['E1p_ok']} control moved {r['control_moved']:.3e} control E1' {r['control_E1p_ok']}")
        tag = f"_mutate_{a.mutate}" if a.mutate else ""
        json.dump(dict(mutate=a.mutate, E1=rows), open(os.path.join(a.out, f"step2_E1{tag}.json"), "w"), indent=1)
        return
    recs32 = read_records(os.path.join(a.march, "march_N32_cut.jsonl"))
    recs48 = read_records(os.path.join(a.march, "march_N48_cut.jsonl"))
    os.makedirs(a.out, exist_ok=True)
    out = dict(mutate=a.mutate, E1=e1_all(cc, Js, a.mutate), P2=[], rows=[])
    for r in out["E1"]:
        print("E1", r["x"], f"e_x {r['error']:.3e} rel {r['rel_error']:.3e} spread_d {r['degree_spread']:.2e} E1 {r['E1_ok']}"
              f" (vacuous {r['E1_vacuous']}) E1' {r['E1p_ok']} control moved {r['control_moved']:.3e} control E1' {r['control_E1p_ok']}")
    for x in a.xs.split(","):
        out["P2"].append(gate_p2(cc, Js, recs32, recs48, x))
        out["rows"].append(analyse(cc, Js, recs32, recs48, x, a.mutate))
    for p in out["P2"]:
        print("P2", json.dumps(p))
    for r in out["rows"]:
        print(json.dumps(r, indent=1))
    tag = f"_mutate_{a.mutate}" if a.mutate else ""
    json.dump(out, open(os.path.join(a.out, f"step2_rho{tag}.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
