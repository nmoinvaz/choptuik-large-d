#!/usr/bin/env python3
"""near_second_scope.py: the numbers of notes/NEAR_SECOND.md, from stored files (#1331, step 1).

    python3 solver/matter/near_second_scope.py                 print the tables; exit 0 when every check holds
    python3 solver/matter/near_second_scope.py --map           also check the map from the echoing state's fields to the
                                                               evolution's variables symbolically (sympy; run it under a
                                                               memory cap)
    python3 solver/matter/near_second_scope.py --split         where solution 2's growing pair becomes two real rates, and its
                                                               rates at D_CTRL, from every stored D (numpy); exit 1 when
                                                               the pair's squared frequency does not rise with D
    python3 solver/matter/near_second_scope.py --split --mutate=order   the upper rates below D 17 taken as a pair; exit 1
    python3 solver/matter/near_second_scope.py --time          run ell_collapse.py once on two stored amplitudes (numba)
    python3 solver/matter/near_second_scope.py --time-dd       time ell_collapse_dd.py's evolve at three grids (numba)
    python3 solver/matter/near_second_scope.py --mutate=gamma  gamma of solution 1 times 1.01; the verdict number moves, exit 1
    python3 solver/matter/near_second_scope.py --map --mutate=map   a sign flipped in the equation of p; the map check fails, exit 1

Exit 1: a stored input is missing, the two stored sources of a number disagree, the verdict number differs from VERDICT_REF
(to 1e-6 relative) or a symbolic check fails. Exit 2: --time needs numba and it is not installed.
The growth of a mode over one echo is exp(Re lam * Delta), lam in the echo's own log time, Delta the period in it. A start
that is off the solution by eps along the fastest mode leaves it (size 0.1) after N = ln(0.1/eps)/(Re lam * Delta) echoes,
if the mode's prefactor is 1 (assumed). Uses only the standard library; --map needs sympy, --time needs numba.
"""
import csv
import json
import math
import os
import re
import statistics
import sys
from decimal import Decimal
from fractions import Fraction

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
HERE = os.path.dirname(os.path.abspath(__file__))
P = lambda *a: os.path.join(ROOT, *a)
FILES = dict(
    sols=P("hp", "data", "solutions_all_D.csv"),
    gam=P("hp", "data", "gamma_all.csv"),
    gam_local=P("hp", "data", "local", "gamma_dd.jsonl"),
    delta_dd=P("hp", "data", "delta_dd.csv"),
    modes=P("solver", "inner_conv", "data", "modes_by_solution.csv"),
    low_modes=P("hp", "data", "second_solution_low_modes.csv"),
    rates=P("hp", "data", "second_solution_rates.csv"),
    rt_modes=P("solver", "rt", "data", "rt_modes.csv"),
    limit=P("hp", "data", "second_solution_limit.csv"),
    bisect=P("solver", "matter", "data", "bisect_n2_l1_dx0.0006.jsonl"),
)
MUTATE = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
D_CTRL = "20.043653"  # the D of the control: F411's D 20.04, a stored state (up2_D20.0437.npz) and a stored gamma
VERDICT_REF = 86.15901237  # growth over one echo of solution 1 at D_CTRL, e^(Delta/gamma); set after the first clean run
SEED_ROUND = (1e-16, 1e-32)
EPS_FIELD = 0.1
TDD_REF = 3.8  # s, ell_collapse_dd.evolve at dx 1e-3, rmax 10, D 20.04 (--time-dd, 2026-12-26)
ok = True


def fail(msg):
    global ok
    ok = False
    print("FAIL:", msg)


def need():
    miss = [k for k, f in FILES.items() if not os.path.exists(f)]
    if miss:
        print("missing stored input:", ", ".join(FILES[k] for k in miss))
        sys.exit(1)


def exact(s):
    return Fraction(Decimal(s))


def rows(key):
    return list(csv.DictReader(open(FILES[key])))


def echoes(eps, rate, delta):
    return math.log(EPS_FIELD / eps) / (rate * delta)


def echoes_loop(eps, rate, delta):
    """the same count, one echo at a time: the amplitude is multiplied by exp(rate * delta) until it reaches 0.1"""
    g = math.exp(rate * delta)
    a, k = eps, 0
    while a * g < EPS_FIELD:
        a *= g
        k += 1
    return k + math.log(EPS_FIELD / a) / math.log(g)


def delta_of(sol):
    out = {}
    for r in rows("sols"):
        if r["solution"] == sol and r["grade"] == "solved":
            out[r["D"] if r["D"] == "inf" else exact(r["D"])] = r["Delta"]
    return out


def best_gamma():
    best = {}
    for r in rows("gam"):
        if r["kind"] in ("dd", "form_s", "lowD"):
            d = exact(r["D"])
            if d not in best or int(r["M"]) >= int(best[d]["M"]):
                best[d] = r
    return best


def parse_pair(s):
    m = re.match(r"\s*([\d.]+)\s*\+-\s*([\d.]+)i", s)
    return float(m.group(1)), float(m.group(2))


def sol2_modes():
    """{D: (real rate, Re pair, Im pair, how)} for solution 2, D finite from the low-D table, D = inf from the
    float64 spectrum of the inner operator (M 45, J 60)"""
    out = {}
    for r in rows("low_modes"):
        re_, im = parse_pair(r["complex_rates"])
        how = "count" if r["growing"] == "3" else "roots only"
        out[Fraction(Decimal(r["D"]))] = (float(r["real_rates"]), re_, im, how)
    inf = [r for r in rows("modes") if r["solution"] == "2" and r["precision"] == "f64" and r["M"] == "45"
           and r["role"] == "above"]
    pair = [r for r in inf if float(r["im"]) > 0.5]
    real = [r for r in inf if abs(float(r["re"]) - 2) < 1e-6]
    out["inf"] = (float(real[0]["re"]), float(pair[0]["re"]), float(pair[0]["im"]), "spectrum, M 45")
    return out


def split():
    """the pair m +- i w of solution 2: m and w^2 are smooth in D, w^2 < 0 where the pair is two real rates m +- sqrt(-w^2)"""
    import numpy as np
    pts = {(1e300 if d == "inf" else float(d)): (v[0], v[1], v[2] ** 2) for d, v in sol2_modes().items()}
    rt = [r for r in rows("rt_modes") if r["solution"] == "2" and r["kind"] == "physical" and float(r["D"]) > 5]
    for d in sorted({r["D"] for r in rt}, key=float):
        at_m = {M: sorted(float(r["lambda"]) for r in rt if r["D"] == d and r["M"] == M) for M in {r["M"] for r in rt if r["D"] == d}}
        v = next((at_m[M] for M in sorted(at_m, key=int, reverse=True) if len(at_m[M]) == 3), None)
        if v is None:
            print(f"D {float(d):g}: not all three rates, left out (rt_modes.csv)")
            continue
        print(f"D {float(d):g}: real rates " + ", ".join(f"{x:.4f}" for x in v) + f", ((upper - middle)/2)^2 {((v[2] - v[1]) / 2) ** 2:.4f} (rt_modes.csv)")
        pts[float(d)] = (v[0], (v[1] + v[2]) / 2, (1 if MUTATE == "order" else -1) * ((v[2] - v[1]) / 2) ** 2)
    ds = sorted(pts)
    if any(pts[a][2] >= pts[b][2] for a, b in zip(ds, ds[1:])):
        fail("the pair's squared frequency does not rise with D: the rates are paired wrongly")
    x, t, at, fast = np.array([1 / (d - 2) for d in ds]), 1 / (float(D_CTRL) - 2), [], []
    delta = lagrange_delta(float(D_CTRL))
    for deg in range(2, 6):
        low, m, w2 = (float(np.polyval(np.polyfit(x, [pts[d][k] for d in ds], deg), t)) for k in range(3))
        c = np.polyfit(x, [pts[d][2] for d in ds], deg)
        at += [2 + 1 / z.real for z in np.roots(c) if abs(z.imag) < 1e-9 and 1 / 48 < z.real < 1 / 10]
        fast.append(m + math.sqrt(max(-w2, 0)))
        kind = f"{m - math.sqrt(-w2):.3f}, {m + math.sqrt(-w2):.3f}" if w2 < 0 else f"{m:.3f} +- {math.sqrt(w2):.3f}i"
        print(f"degree {deg} in 1/(D - 2): at D {D_CTRL} the pair {kind}, the third rate {low:.3f}")
    if not at:
        return fail("no fit has the split between D 12 and 50")
    print(f"the split between D {min(at):.1f} and {max(at):.1f}; the fastest rate at D {D_CTRL} {min(fast):.2f} to {max(fast):.2f}, "
          f"so {math.exp(min(fast) * delta):.0f} to {math.exp(max(fast) * delta):.0f} per echo (a spread over fits)")


def lagrange_delta(d):
    sys.path.insert(0, P("hp"))
    import delta_nodes
    return float(delta_nodes.period(delta_nodes.rows()["2"]["node"], str(d)))


def lagrange(xs, ys, x):
    t = 0.0
    for i, xi in enumerate(xs):
        w = ys[i]
        for j, xj in enumerate(xs):
            if j != i:
                w *= (x - xj) / (xi - xj)
        t += w
    return t


def main():
    need()
    s1, s2 = delta_of("1"), delta_of("2")
    gam = best_gamma()
    mod2 = sol2_modes()
    d1 = float(s1["inf"]) if "inf" in s1 else None
    lim = [r for r in rows("limit") if r["solution"] == "known" and r["kind"] == "limit"][-1]
    d1_inf, d2_inf = float(lim["Delta"]), float(s2["inf"])
    gscale = 1.01 if MUTATE == "gamma" else 1.0

    print("== A. D = infinity (modes: proof/A_all_modes_second.md; Delta: second_solution_limit.csv, solutions_all_D.csv)")
    print("solution | Delta | modes (lam) | growth over one echo exp(Re lam Delta) | phase per echo of the pair, rad")
    r2, pr, pi_, how = mod2["inf"]
    tab = [("1", d1_inf, [(2.0, 0.0)]), ("2", d2_inf, [(r2, 0.0), (pr, pi_)])]
    for name, de, ms in tab:
        for (a, b) in ms:
            print(f"{name} | {de:.6f} | {a:.6f}{' +- %.6fi' % b if b else ''} | {math.exp(a * de):.2f} | "
                  f"{(b * de) % (2 * math.pi) if b else 0:.3f}")

    print("\n== B. finite D, solution 1 (Delta: solutions_all_D.csv; gamma: gamma_all.csv; lam = 1/gamma)")
    print("D | Delta | gamma | lam | exp(lam Delta) | echoes at 1e-16 | echoes at 1e-32")
    ctrl = None
    for d, g in sorted(gam.items()):
        if d not in s1:
            continue
        dd = float(d)
        if not (abs(dd - 4) < 1e-9 or abs(dd - 8) < 1e-9 or abs(dd - 11) < 1e-9 or 19 < dd < 20.1 or abs(dd - 27.042175) < 1e-6
                or abs(dd - 35.024756) < 1e-6 or abs(dd - 51.027023) < 1e-6 or dd in (250, 1000)):
            continue
        de, ga = float(s1[d]), float(g["gamma"]) * gscale
        lam = 1 / ga
        n16, n32 = echoes(1e-16, lam, de), echoes(1e-32, lam, de)
        if abs(n16 - echoes_loop(1e-16, lam, de)) > 1e-9:
            fail("echo count, formula against loop, D " + g["D"])
        print(f"{g['D']} | {de:.6f} | {ga:.6f} | {lam:.5f} | {math.exp(lam * de):.2f} | {n16:.2f} | {n32:.2f}")
        if g["D"] == D_CTRL:
            ctrl = (de, ga, lam)
    if ctrl is None:
        fail("no solution-1 row at D " + D_CTRL)
        return
    de, ga, lam = ctrl
    verdict = math.exp(lam * de)

    print("\n== C. second way for the control's D", D_CTRL, "(other files: delta_dd.csv, local gamma_dd.jsonl)")
    dd2 = [r for r in rows("delta_dd") if r["D"] == "20.043653"]
    g2 = [json.loads(l) for l in open(FILES["gam_local"]) if '"D": 20.043653' in l]
    if not dd2 or not g2:
        print("missing rows for D", D_CTRL)
        sys.exit(1)
    d_b, g_b = float(dd2[0]["Delta_hi"]), g2[0]["gamma"] * gscale
    print(f"Delta {de:.12f} against {d_b:.12f}; gamma {ga:.12f} against {g_b:.12f}")
    if abs(de - d_b) > 1e-12 or abs(ga - g_b) > 1e-9:
        fail("the two sources of Delta and gamma at D " + D_CTRL + " differ")
    v2 = math.exp(d_b / g_b)
    print(f"verdict number, growth over one echo of solution 1 at D {D_CTRL}: {verdict:.8f} (second way {v2:.8f})")
    if abs(verdict - VERDICT_REF) > 1e-6 * VERDICT_REF:
        fail(f"verdict number {verdict:.8f} differs from VERDICT_REF {VERDICT_REF}")
    print(f"window for the control's added amplitude a0: truncation seed < a0 < {EPS_FIELD / verdict:.2e} after one echo")

    print("\n== D. finite D, solution 2: Delta from solutions_all_D.csv; modes only at D 50, 55, 65, 80 (second_solution_low_modes.csv)")
    print("D | Delta | real rate | pair Re | pair Im | how | exp(pair Re Delta) | echoes at 1e-16 | at 1e-32 | pair phase per echo, rad")
    xs, ys = [], []
    for d in sorted(k for k in mod2 if k != "inf"):
        a, b, c, how = mod2[d]
        if d not in s2:
            print(f"{float(d)} | no solved Delta row")
            continue
        de2 = float(s2[d])
        rate = max(a, b)
        print(f"{float(d):g} | {de2:.6f} | {a:.5f} | {b:.5f} | {c:.5f} | {how} | {math.exp(b * de2):.2f} | "
              f"{echoes(1e-16, rate, de2):.2f} | {echoes(1e-32, rate, de2):.2f} | {(c * de2) % (2 * math.pi):.3f}")
        xs.append(1 / (float(d) - 2))
        ys.append(b)
    print(f"inf | {d2_inf:.6f} | {r2:.5f} | {pr:.5f} | {pi_:.5f} | {mod2['inf'][3]} | {math.exp(max(r2, pr) * d2_inf):.2f} | "
          f"{echoes(1e-16, max(r2, pr), d2_inf):.2f} | {echoes(1e-32, max(r2, pr), d2_inf):.2f} | {(pi_ * d2_inf) % (2 * math.pi):.3f}")
    # Re of the pair as a quadratic in x = 1/(D-2) through D = 50, 80 and infinity; D = 55 and 65 are held out
    nodes = {50: 0, 80: 0}
    for k in nodes:
        nodes[k] = mod2[Fraction(k)][1]
    qx = [1 / 48, 1 / 78, 0.0]
    qy = [nodes[50], nodes[80], pr]
    miss = [lagrange(qx, qy, 1 / 53) - mod2[Fraction(55)][1], lagrange(qx, qy, 1 / 63) - mod2[Fraction(65)][1]]
    print(f"quadratic in 1/(D-2) through D 50, 80, inf: misses at the held-out D 55, 65: {miss[0]:+.1e}, {miss[1]:+.1e}")
    print("extrapolated (assumed, not computed) pair Re and echo counts below D 50; Delta from the series nodes:")
    for d in (Fraction("20.4744"), Fraction("23.8003"), Fraction("28.5071"), Fraction("35.4278"), Fraction("46.1451")):
        if d not in s2:
            continue
        de2 = float(s2[d])
        re_pair = lagrange(qx, qy, 1 / (float(d) - 2))
        print(f"{float(d):g} | {de2:.6f} | pair Re {re_pair:.4f} | exp {math.exp(re_pair * de2):.1f} | echoes at 1e-16 "
              f"{echoes(1e-16, re_pair, de2):.2f} | at 1e-32 {echoes(1e-32, re_pair, de2):.2f}")

    import importlib.util
    spec = importlib.util.spec_from_file_location("delta_nodes", P("hp", "delta_nodes.py"))
    dn = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(dn)
    d2c = dn.period(dn.rows()["2"]["node"], D_CTRL)
    r2c = lagrange(qx, qy, 1 / (float(D_CTRL) - 2))
    print(f"solution 2 at the control's D {D_CTRL}: Delta {d2c:.7f} (hp/delta_nodes.py, the polynomial through its series nodes), "
          f"pair Re {r2c:.4f} (extrapolated), exp {math.exp(r2c * d2c):.1f}, echoes {echoes(1e-16, r2c, d2c):.2f} at 1e-16, "
          f"{echoes(1e-32, r2c, d2c):.2f} at 1e-32")

    print("\n== E. cells needed (assumed: truncation error (10/cells)^2, cells counted across the interior L = T* - t at the end of "
          "the window; 1e-5 is 1% of the largest amplitude 1e-3 that stays linear; cost 3.8 s x (L0/dx/1000)^2 in dd)")
    print("solution | D | echoes N | growth over N | cells across L at the end | L0/dx at the start | dd run time, s")
    eps_t = 1e-5
    cells_end = 10 / math.sqrt(eps_t)
    for name, dname, delta, rate in (("1", D_CTRL, de, lam), ("2 (extrapolated rate)", "20.4744", float(s2[Fraction("20.4744")]),
                                                           lagrange(qx, qy, 1 / (20.4744 - 2)))):
        for nn in (1.0, 1.5, 2.0):
            q = cells_end * math.exp(delta * nn)
            print(f"{name} | {dname} | {nn:g} | {math.exp(rate * delta * nn):.0f} | {cells_end:.0f} | {q:.3g} | {TDD_REF * (q / 1e3) ** 2:.0f}")
    print("echoes a fixed grid resolves (assumed: 200 cells across L at the last echo), solution 1 at D " + D_CTRL)
    for q in (1e3, 1e4, 1e5):
        print(f"L0/dx {q:g}: {math.log(q / 200) / de:.2f} echoes")

    print("\n== F. echo count against the prefactor C of the mode (eps -> C eps), solution 1 at D inf, eps 1e-16")
    for c in (1e-3, 1.0, 1e3):
        print(f"C {c:g}: {echoes(c * 1e-16, 2.0, d1_inf):.2f}")

    walls = [json.loads(l)["wall"] for l in open(FILES["bisect"])]
    print(f"\n== G. float64 evolution, l = 1, dx 6e-4 (bisect_n2_l1_dx0.0006.jsonl): {len(walls)} runs, "
          f"median {statistics.median(walls):.1f} s, max {max(walls):.1f} s (Mac)")

    if "--split" in sys.argv:
        split()
    if "--map" in sys.argv:
        map_check()
    if "--time" in sys.argv:
        time_float()
    if "--time-dd" in sys.argv:
        time_dd()
    print("\nexit", 0 if ok else 1)
    sys.exit(0 if ok else 1)


def map_check():
    import sympy as sp
    tau, x, n, T = sp.symbols("tau x n T", positive=True)
    Pf, Mf, Cf, Af = (sp.Function(s)(tau, x) for s in "PMCA")
    t_, r_ = T - sp.exp(-tau), x * sp.exp(-tau)
    J = sp.Matrix([[sp.diff(t_, tau), sp.diff(t_, x)], [sp.diff(r_, tau), sp.diff(r_, x)]])  # d(t, r)/d(tau, x)
    Ji = sp.simplify(J.inv())
    Dt = lambda f: Ji[0, 0] * sp.diff(f, tau) + Ji[1, 0] * sp.diff(f, x)  # d/dt at fixed r
    Dr = lambda f: Ji[0, 1] * sp.diff(f, tau) + Ji[1, 1] * sp.diff(f, x)  # d/dr at fixed t
    r = r_
    X, Pt = (Pf + Mf) / (2 * r), (Pf - Mf) / (2 * r)
    E1 = Dt(X) - Dr(Cf * Pt)
    E2 = Dt(Pt) - r ** (-n) * Dr(r ** n * Cf * X)
    sgn = -1 if MUTATE == "map" else 1
    G = x * sp.diff(Cf, x)
    Hp = x * (x - Cf) * sp.diff(Pf, x) + x * sp.diff(Pf, tau) - G * Pf + sgn * Cf * Pf - n / 2 * Cf * (Pf + Mf)
    Hm = x * (x + Cf) * sp.diff(Mf, x) + x * sp.diff(Mf, tau) + G * Mf - Cf * Mf + n / 2 * Cf * (Pf + Mf)
    dp = sp.expand(r * (E1 + E2) - sp.exp(tau) / x * Hp)
    dm = sp.expand(r * (E1 - E2) - sp.exp(tau) / x * Hm)
    # constraints: the evolution's 2 r a_r = (n-1)(a - a^3) + 2 r^2 a (X^2 + Pt^2) and r c_r = (n-1)(a^2 - 1) c
    da = sp.expand(2 * r * Dr(Af) - ((n - 1) * (Af - Af ** 3) + 2 * r ** 2 * Af * (X ** 2 + Pt ** 2))
                   - (2 * x * sp.diff(Af, x) - (Af * (Pf ** 2 + Mf ** 2) + (n - 1) * (Af - Af ** 3))))
    # metric: e^(-2 tau) a^2 ((x^2 - c^2) dtau^2 - 2 x dtau dx + dx^2) in (t, r)
    s = sp.Symbol("s", positive=True)
    dtau = sp.Matrix([1 / s, 0])
    dxv = sp.Matrix([x / s, 1 / s])
    g = s ** 2 * Af ** 2 * ((x ** 2 - Cf ** 2) * dtau * dtau.T - x * (dtau * dxv.T + dxv * dtau.T) + dxv * dxv.T)
    g = g.applyfunc(sp.expand)
    res = dict(Hp_combo=dp, Hm_combo=dm, a_constraint=da, g_tr=g[0, 1], g_tt_plus_a2c2=sp.expand(g[0, 0] + Af ** 2 * Cf ** 2),
               g_rr_minus_a2=sp.expand(g[1, 1] - Af ** 2))
    for k, v in res.items():
        v = sp.simplify(v) if v != 0 else v
        print(f"map check {k}: {'0' if v == 0 else 'NONZERO ' + str(v)[:80]}")
        if v != 0:
            fail("map check " + k)


def time_float():
    try:
        import numpy  # noqa: F401
        import numba  # noqa: F401
    except ImportError:
        print("--time needs numpy and numba")
        sys.exit(2)
    import time
    sys.path.insert(0, HERE)
    import ell_collapse as ec
    recs = [json.loads(l) for l in open(FILES["bisect"])][:2]
    for rec in recs:
        t0 = time.time()
        o = ec.run(rec["A"], n=2, l=1, dx=6e-4, t_end=15.0, disp_tmin=7.0, disp_frac=0.1, central_dt=0.01, rmax=30.0)
        wall = time.time() - t0
        same = o["status"] == rec["status"] and abs(o["t"] - rec["t"]) < 1e-9 * rec["t"] and abs(o["peak"] - rec["peak"]) < 1e-9
        print(f"ell_collapse.run A {rec['A']}: status {o['status']} (stored {rec['status']}), t {o['t']:.12f}, wall {wall:.1f} s "
              f"(stored {rec['wall']} s), same as stored record: {same}")
        if not same:
            fail("ell_collapse.run differs from the stored record")


def time_dd():
    try:
        import numpy  # noqa: F401
        import numba  # noqa: F401
    except ImportError:
        print("--time-dd needs numpy and numba")
        sys.exit(2)
    import time
    sys.path.insert(0, HERE)
    import ell_collapse_dd as ec

    def go(dx):
        t0 = time.time()
        r = ec.make_grid(dx, 0.05, 10.0)
        chi, X, Pt = ec.initial_data(r, 0.02)
        out = ec.evolve(r, chi, X, Pt, 18.043653, 0, 0.0, 4.0, 0.3, 0.5, 0.9999, 0.01, 1e9, 0.1, 1e9, 0.0, 1, None, 6.0,
                        1e-3 * dx * 0.3, 500, 0.0)
        print(f"dd evolve, D 20.043653, dx {dx:g}, {r.size} points: status {out[0]}, t {out[1]:.4f}, wall {time.time() - t0:.1f} s")
    go(4e-3)
    for dx in (2e-3, 1e-3, 5e-4):
        go(dx)


if __name__ == "__main__":
    main()
