#!/usr/bin/env python3
"""Extrapolate a far point's tail harmonics in 1/n from released values, planted test first (#1161, criteria in
comments 7370753802 and 7370999301 and the addendum that follows them).

c_k(n) = sqrt(n) (a_k, b_k), n = D - 2, u = 1/n. For each odd k in (13, 15, 17, 19) the pool P_k holds released values
only: every ladder row with D <= 8000 and the far rows a Newton step moved (moved_flags.csv, `moved_by_patch_test` = 1).
Six estimators (degree d in 1, 2, 3 through the m largest D, m = d + 1, d + 2; least squares in u at 60 digits). The
held-out error of one is its error at the pool's largest D, predicted from the m largest D below. The smallest held-out
error selects (below the 1e-28 floor counts as a tie, ties go to the lower degree, then the lower m). The stated error at
a target is eps = max(eps_ho max(1, W_t / W_ho), |c_sel - c_run| / |c_sel|, 1e-28), W(u) = (prod |u - u_i|)^((d+1)/m):
a held-out error combined with a spread over fit choices, not an enclosure.

    python3 extrap_tail.py planted --k23=CSV --main=CSV --main_limit=CSV --flags=CSV --out=DIR [--mutate]
    python3 extrap_tail.py predict --k23=CSV --main=CSV --flags=CSV --out=DIR

planted: the real-data limit check (this fit reproduces main's `_limit.csv`), part A (limit and spread), part B (pipeline
against exact truth, cubic), part B2 (truth plus a quartic term) and both controls. Exit 1 when a check fails or a
control does not fire, 2 when only part B2 has a miss. --mutate flips the sign of one sampled b_13 (the largest D of the
pool and of main's CSV): the run must exit 1. predict: the stated predictions at D 32000 and D 100000, the held-out
tables and, for every moved far row, the same pipeline run on the pool below it (retro) against the patch's error."""
import argparse
import csv
import os
import sys

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from moved_flags import cubic, rel  # noqa: E402  (the patch cubic and the relative vector distance)

mp.mp.dps = 60  # moved_flags imports harmonics_vs_D, which raises it to 160
KS = (13, 15, 17, 19)
EST = ((1, 2), (1, 3), (2, 3), (2, 4), (3, 4), (3, 5))
FLOOR = mp.mpf("1e-28")
TIGHT = mp.mpf("1e-20")
LADDER_MAX = 8000
TARGETS = {32000: (15, 17, 19), 100000: (13, 15, 17, 19)}
LIMIT_TOL = mp.mpf("1e-24")


def u_of(D):
    return 1 / (mp.mpf(D) - 2)


def fit(rows, nodes, d, ut):
    """least squares of degree d in u through `nodes` (D values), evaluated at u = ut"""
    us = [u_of(D) for D in nodes]
    sc = max(us)
    A = mp.matrix([[(u / sc) ** j for j in range(d + 1)] for u in us])
    AtA = A.T * A
    out = []
    for i in (0, 1):
        c = mp.lu_solve(AtA, A.T * mp.matrix([rows[D][i] for D in nodes]))
        out.append(sum(c[j] * (ut / sc) ** j for j in range(d + 1)))
    return out[0], out[1]


def node_w(nodes, d, ut):
    p = mp.mpf(1)
    for D in nodes:
        p *= abs(ut - u_of(D))
    return p ** (mp.mpf(d + 1) / len(nodes))


def pipeline(rows, Dt):
    """held-out table, selected and runner-up estimators, prediction and stated error at D = Dt"""
    Ds = sorted(rows)
    Dho, below = Ds[-1], Ds[:-1]
    uho, ut = u_of(Dho), u_of(Dt)
    table = []
    for d, m in EST:
        nodes = below[-m:]
        e = rel(fit(rows, nodes, d, uho), rows[Dho])
        table.append(dict(d=d, m=m, nodes=nodes, eps_ho=e, w_ho=node_w(nodes, d, uho)))
    order = sorted(table, key=lambda t: (max(t["eps_ho"], FLOOR), t["d"], t["m"]))
    sel, run = order[0], order[1]
    for t in table:
        t["c"] = fit(rows, Ds[-t["m"]:], t["d"], ut)
    nodes_sel = Ds[-sel["m"]:]
    ratio = max(mp.mpf(1), node_w(nodes_sel, sel["d"], ut) / sel["w_ho"])
    spread = rel(run["c"], sel["c"])
    eps = max(sel["eps_ho"] * ratio, spread, FLOOR)
    return dict(table=table, sel=sel, run=run, c=sel["c"], eps=eps, ratio=ratio, spread=spread, Dho=Dho)


def read_rows(path):
    return {(int(float(r["D"])), int(r["k"])): (r["a_k_sqrt_n"], r["b_k_sqrt_n"]) for r in csv.DictReader(open(path))}


def load_pool(k23, main, flags):
    raw = read_rows(k23)
    mainrows = read_rows(main)
    allrows = dict(raw)
    for key, v in mainrows.items():
        allrows.setdefault(key, v)
    moved = {(int(r["D"]), int(r["k"])): int(r["moved_by_patch_test"]) for r in csv.DictReader(open(flags))}
    pool_s = {k: {} for k in KS}
    for (D, k), v in allrows.items():
        if k in pool_s and (D <= LADDER_MAX or moved.get((D, k)) == 1):
            pool_s[k][D] = v
    # independent of main's own exclusion of the held rows: both must give the same rows for k <= 17
    for k in (13, 15, 17):
        main_k = {D: v for (D, kk), v in mainrows.items() if kk == k}
        if main_k != pool_s[k]:
            only = sorted(set(main_k) ^ set(pool_s[k]))
            sys.exit(f"pool P_{k} differs from main's CSV rows at D {only}")
    pool = {k: {D: (mp.mpf(a), mp.mpf(b)) for D, (a, b) in v.items()} for k, v in pool_s.items()}
    allmp = {key: (mp.mpf(a), mp.mpf(b)) for key, (a, b) in allrows.items()}
    return pool, allmp


def limit_check(main, main_limit, mutate):
    """this fit's quadratic through the 4 largest D, at u = 0, against main's _limit.csv for every k in it"""
    by_k = {}
    for (D, k), (a, b) in read_rows(main).items():
        by_k.setdefault(k, {})[D] = (mp.mpf(a), mp.mpf(b))
    if mutate:
        D13 = max(by_k[13])
        by_k[13][D13] = (by_k[13][D13][0], -by_k[13][D13][1])
    bad, worst = 0, mp.mpf(0)
    for r in csv.DictReader(open(main_limit)):
        k = int(r["k"])
        nodes = sorted(by_k[k])[-4:]
        c = fit(by_k[k], nodes, 2, mp.mpf(0))
        e = rel(c, (mp.mpf(r["a_inf_sqrt_n"]), mp.mpf(r["b_inf_sqrt_n"])))
        worst = max(worst, e)
        bad += e > LIMIT_TOL
        print(f"limit check k {k:>2}: nodes D {nodes}  |fit - _limit.csv| / |_limit.csv| {mp.nstr(e, 3)}"
              f"  {'ok' if e <= LIMIT_TOL else 'FAIL'}")
    return bad, worst


def truth_for(pool_k):
    """cubic in u through the four largest D, c4 from the quartic through the five largest (one (a, b) pair of each)"""
    Ds = sorted(pool_k)
    sc = max(u_of(D) for D in Ds[-5:])

    def solve(nodes):
        A = mp.matrix([[(u_of(D) / sc) ** j for j in range(len(nodes))] for D in nodes])
        return [mp.lu_solve(A, mp.matrix([pool_k[D][i] for D in nodes])) for i in (0, 1)]

    cub, qua = solve(Ds[-4:]), solve(Ds[-5:])
    return dict(sc=sc, cub=cub, c4=(qua[0][4], qua[1][4]))


def tv(tr, u, c2mul=1, quartic=False):
    x = u / tr["sc"]
    out = []
    for i in (0, 1):
        c = tr["cub"][i]
        v = c[0] + c[1] * x + c2mul * c[2] * x ** 2 + c[3] * x ** 3
        if quartic:
            v += tr["c4"][i] * x ** 4
        out.append(v)
    return out[0], out[1]


def flip_b(samples, D):
    s = dict(samples)
    s[D] = (s[D][0], -s[D][1])
    return s


def line_limit(samples, top):
    r1, r2 = samples[top[-2]], samples[top[-1]]
    u1, u2 = u_of(top[-2]), u_of(top[-1])
    return tuple(r2[i] - (r2[i] - r1[i]) / (u2 - u1) * u2 for i in (0, 1))


def part_a(pool, mutate, w):
    bad = 0
    for k in KS:
        top = sorted(pool[k])[-4:]
        tr = truth_for(pool[k])
        clean = {D: tv(tr, u_of(D)) for D in top}
        s_nom = rel(line_limit(clean, top), fit(clean, top, 2, mp.mpf(0)))
        cinf = tv(tr, 0)
        test = flip_b(clean, top[-1]) if (mutate and k == 13) else clean
        e = rel(line_limit(test, top), cinf)
        ctrl = {D: tv(tr, u_of(D), c2mul=2) for D in top}
        e_ctrl = rel(line_limit(ctrl, top), cinf)
        ok, fired = e <= mp.mpf("1.1") * s_nom, e_ctrl > mp.mpf("1.1") * s_nom
        bad += (not ok) + (not fired)
        print(f"A  k {k:>2} nodes D {top}: line error {mp.nstr(e, 3)} vs 1.1 x nominal spread {mp.nstr(1.1 * s_nom, 3)}"
              f"  {'pass' if ok else 'FAIL'};  control c2 x 2: error {mp.nstr(e_ctrl, 3)}  {'fires' if fired else 'DOES NOT FIRE'}")
        w.writerow(["A", k, "", "|".join(map(str, top)), mp.nstr(e, 6), mp.nstr(1.1 * s_nom, 6), int(ok),
                    mp.nstr(e_ctrl, 6), int(fired)])
    return bad


def part_b(pool, mutate, quartic, w):
    """returns (failures, misses): a failure is a check or control gone wrong, a B2 miss is only counted"""
    name = "B2" if quartic else "B"
    bad = miss = 0
    ctrl_miss = {Dt: 0 for Dt in TARGETS}
    for k in KS:
        Ds = sorted(pool[k])
        tr = truth_for(pool[k])
        samples = {D: tv(tr, u_of(D), quartic=quartic) for D in Ds}
        if mutate and k == 13:
            samples = flip_b(samples, Ds[-1])
        for Dt, ks in TARGETS.items():
            if k not in ks:
                continue
            p = pipeline(samples, Dt)
            err = rel(p["c"], tv(tr, u_of(Dt), quartic=quartic))
            err_ctrl = rel(p["c"], tv(tr, u_of(Dt), c2mul=2, quartic=quartic))
            hit, tight = err <= p["eps"], p["eps"] <= TIGHT
            fired = err_ctrl > p["eps"]
            ctrl_miss[Dt] += fired
            if quartic:
                miss += not hit
            else:
                bad += (not hit) + (not tight)
            s = p["sel"]
            print(f"{name:<2} k {k:>2} D {Dt:>6}: selected d {s['d']} m {s['m']}, error {mp.nstr(err, 3):>9} vs stated eps "
                  f"{mp.nstr(p['eps'], 3):>9}  {'within' if hit else 'MISS  '}"
                  + ("" if quartic else f"  tight {'ok' if tight else 'FAIL'}")
                  + (f"  eps/error {mp.nstr(p['eps'] / err, 3)}" if quartic and err > 0 else "")
                  + (f";  control c2 x 2 at the target: error {mp.nstr(err_ctrl, 3)} {'miss' if fired else 'no miss'}"
                     if not quartic else ""))
            w.writerow([name, k, Dt, f"d{s['d']}m{s['m']}", mp.nstr(err, 6), mp.nstr(p["eps"], 6), int(hit),
                        mp.nstr(err_ctrl, 6), int(fired)])
    if not quartic:
        for Dt, n in ctrl_miss.items():
            print(f"{name} control at D {Dt}: {n} miss(es) of {len(TARGETS[Dt])}  {'fires' if n else 'DOES NOT FIRE'}")
            bad += not n
    return bad, miss


def planted(args):
    pool, _ = load_pool(args.k23, args.main, args.flags)
    for k in KS:
        print(f"P_{k}: {len(pool[k])} rows, D {sorted(pool[k])[-6:]} (largest six)")
    bad, worst = limit_check(args.main, args.main_limit, args.mutate)
    print(f"limit check: {bad} failure(s), worst {mp.nstr(worst, 3)} against tolerance {mp.nstr(LIMIT_TOL, 1)}")
    os.makedirs(args.out, exist_ok=True)
    with open(os.path.join(args.out, "planted_extrap" + ("_mutate" if args.mutate else "") + ".csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["part", "k", "target_D", "nodes_or_estimator", "error", "bound", "pass", "control_error", "control_fires"])
        bad += part_a(pool, args.mutate, w)
        b, _ = part_b(pool, args.mutate, False, w)
        bad += b
        _, miss = part_b(pool, args.mutate, True, w)
    print(f"\nfailures {bad}, B2 misses {miss}")
    sys.exit(1 if bad else 2 if miss else 0)


def predict(args):
    pool, allmp = load_pool(args.k23, args.main, args.flags)
    os.makedirs(args.out, exist_ok=True)
    fe = open(os.path.join(args.out, "extrap_estimators.csv"), "w", newline="")
    fp = open(os.path.join(args.out, "extrap_predictions.csv"), "w", newline="")
    we, wp = csv.writer(fe), csv.writer(fp)
    we.writerow(["kind", "target_D", "k", "d", "m", "eps_ho", "a_hat", "b_hat"])
    wp.writerow(["kind", "target_D", "k", "sel_d", "sel_m", "run_d", "run_m", "eps_ho_sel", "w_ratio", "spread", "eps",
                 "a_hat", "b_hat", "patch_a", "patch_b", "patch_vs_hat", "truth_err", "patch_err"])

    def emit(kind, k, Dt, rows, truth=None):
        p = pipeline(rows, Dt)
        patch = cubic(allmp, k, Dt)
        s, r = p["sel"], p["run"]
        te = rel(p["c"], truth) if truth else None
        pe = rel(patch, truth) if truth else None
        wp.writerow([kind, Dt, k, s["d"], s["m"], r["d"], r["m"], mp.nstr(s["eps_ho"], 6), mp.nstr(p["ratio"], 6),
                     mp.nstr(p["spread"], 6), mp.nstr(p["eps"], 6), mp.nstr(p["c"][0], 30), mp.nstr(p["c"][1], 30),
                     mp.nstr(patch[0], 30), mp.nstr(patch[1], 30), mp.nstr(rel(patch, p["c"]), 6),
                     "" if te is None else mp.nstr(te, 6), "" if pe is None else mp.nstr(pe, 6)])
        for t in p["table"]:
            we.writerow([kind, Dt, k, t["d"], t["m"], mp.nstr(t["eps_ho"], 6), mp.nstr(t["c"][0], 30), mp.nstr(t["c"][1], 30)])
        print(f"{kind:<5} k {k:>2} D {Dt:>6}: d {s['d']} m {s['m']} (runner-up d {r['d']} m {r['m']})  eps_ho {mp.nstr(s['eps_ho'], 3):>9}"
              f"  W ratio {mp.nstr(p['ratio'], 3):>9}  spread {mp.nstr(p['spread'], 3):>9}  eps {mp.nstr(p['eps'], 3):>9}"
              f"  patch vs hat {mp.nstr(rel(patch, p['c']), 3):>9}"
              + ("" if te is None else f"  error {mp.nstr(te, 3):>9}  patch error {mp.nstr(pe, 3):>9}"))
        return p

    print("held-out error table (target = the pool's largest D)")
    for k in KS:
        p = pipeline(pool[k], 100000)
        print(f"k {k}: held-out D {p['Dho']}")
        for t in p["table"]:
            print(f"   d {t['d']} m {t['m']}  nodes D {t['nodes']}  eps_ho {mp.nstr(t['eps_ho'], 4)}"
                  + ("  <- selected" if t is p["sel"] else "  <- runner-up" if t is p["run"] else ""))
    print("\nfar predictions")
    for Dt, ks in TARGETS.items():
        for k in ks:
            emit("far", k, Dt, pool[k])
    print("\nretro: each moved far row from the pool below it")
    for k, Dts in ((13, (10000, 20000, 32000, 50000)), (15, (20000, 50000)), (17, (50000,))):
        for Dt in Dts:
            below = {D: v for D, v in pool[k].items() if D < Dt}
            emit("retro", k, Dt, below, truth=pool[k][Dt])
    fe.close()
    fp.close()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("planted", "predict"))
    ap.add_argument("--k23", required=True)
    ap.add_argument("--main", required=True)
    ap.add_argument("--main_limit")
    ap.add_argument("--flags", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--mutate", action="store_true")
    args = ap.parse_args()
    if args.mode == "planted":
        if not args.main_limit:
            ap.error("planted needs --main_limit")
        planted(args)
    else:
        predict(args)


if __name__ == "__main__":
    main()
