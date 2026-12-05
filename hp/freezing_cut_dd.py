#!/usr/bin/env python3
"""The freezing cut's size at the double-double rows' D, hp/data/freezing_cut_dd.csv, and its bars (#1192).

The dd rows of D 35.35 to 61.03 solve the full system with the p1 harmonics above 13 pinned to zero (kfreeze 13). Freeing them
moves Delta by c(13) = Delta(kfreeze 13) - Delta(no cut). hp/freezing_cut.py measures it at D 68 to 73 on the pinned family; here it
is measured at five nodes of the dd families, from their stored states, by the chain kf 13 -> 17 -> 21 -> no cut with every stage
started from the previous stage's polish (hp/qd_window.py --mode full, raw I1192-dh170/chain.sh).

    cd hp && python3 freezing_cut_dd.py RAWDIR                write data/freezing_cut_dd.csv from the records
    cd hp && python3 freezing_cut_dd.py RAWDIR --verify       rebuild every row from the records, exit 1 on any difference
    cd hp && python3 freezing_cut_dd.py RAWDIR --checks       the bars of I1192-dh170/PLAN.md (B0 to B6), exit 1 when one fails; a check
                                                              the plan does not name is printed with the plan's text, out of scope, not counted
    cd hp && python3 freezing_cut_dd.py RAWDIR --cover        the verdict of PLAN2.md on the dd rows' 2e-15: each node's offset against it
    cd hp && python3 freezing_cut_dd.py RAWDIR --mutate=point | --mutate=route | --mutate=plant    the controls, each must exit 1
    cd hp && python3 freezing_cut_dd.py --selftest

RAWDIR is a clone of the raw-data repository. A record counts only when it converged with |F| <= 1e-50. Delta is the exact sum of
the four parts.

Columns: D; c13, c17, c21, the exact differences Delta(kfreeze K) - Delta(no cut) to 8 digits (the no-cut Delta is the polish
chained from the kf 21 polish, which is within c21 of it); Delta13 and Delta_none, the exact sums to 30 digits; shift13, the sum of
the applied steps' dDelta of the kf 13 stage, Delta13 - Delta(stored row), so that the stored row's offset from the no-cut value is
c13 - shift13; source, the records.

at(D) is the piecewise-linear interpolation of c13 through the nodes, between the first and the last. bridge(D) continues it from
the last node to D 67.7, where freezing_cut.at takes over: there is no dd state between D 61.03 and D 67.77, so the bridge crosses
from the dd family (kc 420) to the pinned family and is an estimate, not a measurement. Between the nodes the cut is not computed.
"""
import csv
import json
import os
import sys

import mpmath as mp

import err_rules

mp.mp.dps = 80

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, "data", "freezing_cut_dd.csv")
FOLDER = "I1192-dh170"
NODES = ("D10", "D25", "D36", "D38", "D39", "D40", "D47", "D55", "D60")
KS = (13, 17, 21)
COLS = ["D", "c13", "c17", "c21", "Delta13", "Delta_none", "shift13", "source"]
ERR = 2e-15                   # hp/err_rules.py CHECK_FROM_35, the err the dd rows from D 35 carried before the step envelope
MUTATE_ENV = False            # --mutate=envelope: the 6e-15 step read as 5e-15, which must leave the D 36.0732 node uncovered
FROZEN_FROM = 35.353229       # the first row of up7, the first dd run with kfreeze 13
BAR_B0 = 1e-50
BAR_PLANT = mp.mpf("1e-24")   # |polish(planted) - polish| and the route's |diff|
PLANTS = {13: ("5e-15", "1e-15", "1e-17", "1e-18", "1e-21"), 21: ("1e-15", "1e-18", "1e-21")}   # per kf; only NEEDED gates
NEEDED = "1e-18"              # recovered at kf 13 and kf 21, or the table is not accepted
LOO_BAR = 0.2                 # leave-one-out |read - measured| / c13
B5_NODES = ("D10", "D25", "D40", "D55", "D60")   # the nodes when PLAN.md was written
B5_NAMED = ("D25", "D40", "D55")                 # PLAN.md B5: "the piecewise-linear c13(D) through the nodes without D 25, without D 40, without D 55"
# PLAN.md and PLAN2.md predictions: the band of c13 at each node
PRED = {"D60": (1.08e-15, 1.32e-15), "D55": (1.12e-15, 1.51e-15), "D40": (1.2e-15, 2.0e-15), "D25": (0.0, 2.0e-15),
        "D10": (-5e-16, 5e-16), "D36": (-6.0e-15, -2.3e-15), "D47": (-1.0e-15, 1.0e-15),
        "D38": (-3.0e-15, -2.0e-15), "D39": (-2.4e-15, -1.5e-15)}


def total(parts):
    return sum((mp.mpf(x) for x in parts), mp.mpf(0))


def split4(v):
    """the four f64 parts of v"""
    out = []
    for _ in range(4):
        out.append(float(v))
        v -= mp.mpf(out[-1])
    return out


def valid(r):
    """B0"""
    return bool(r["conv"]) and r["F"] <= BAR_B0


def read(raw, tag):
    f = os.path.join(raw, FOLDER, f"rec_{tag}.jsonl")
    return json.loads(open(f).readline()) if os.path.exists(f) else None


def record(raw, tag):
    """the record of a run that converged with |F| <= 1e-50; stops otherwise (also when the run was never made)"""
    r = read(raw, tag)
    if r is None or not valid(r):
        sys.exit(f"{os.path.join(raw, FOLDER, f'rec_{tag}.jsonl')}: not a measurement (missing, or no convergence to |F| 1e-50)")
    return r


def shift(r):
    """Delta(polished) - Delta(start): the applied steps' dDelta (lam times each)"""
    return sum((mp.mpf(h["lam"]) * mp.mpf(h["dDelta"]) for h in r["hist"] if "dDelta" in h), mp.mpf(0))


def rows_from(raw):
    out = []
    for n in NODES:
        r13, r17, r21, rn = (record(raw, f"k{k}_{n}") for k in (13, 17, 21, "n"))
        dn = total(rn["Delta_q"])
        row = dict(D=repr(r13["D"]), Delta13=mp.nstr(total(r13["Delta_q"]), 30), Delta_none=mp.nstr(dn, 30),
                   shift13=mp.nstr(shift(r13), 6),
                   source=f"{FOLDER}/rec_k13_{n}.jsonl, rec_k17_{n}.jsonl, rec_k21_{n}.jsonl, rec_kn_{n}.jsonl")
        for k, rk in zip(KS, (r13, r17, r21)):
            row[f"c{k}"] = mp.nstr(total(rk["Delta_q"]) - dn, 8)
        out.append(row)
    return out


def write(rows):
    with open(CSV, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS)
        w.writeheader()
        w.writerows(rows)


def load():
    with open(CSV, newline="") as fh:
        return list(csv.DictReader(fh))


def interp(xs, ys, D):
    """piecewise linear through (xs, ys); raises outside the first and last x"""
    if not xs[0] <= D <= xs[-1]:
        raise ValueError(f"no freezing cut measured at D {D} (nodes D {xs[0]} to {xs[-1]} only)")
    i = min(max(sum(x <= D for x in xs) - 1, 0), len(xs) - 2)
    return ys[i] + (ys[i + 1] - ys[i]) * (D - xs[i]) / (xs[i + 1] - xs[i])


_cache = {}


def _rows(rows=None):
    if rows is None:
        if "rows" not in _cache:
            _cache["rows"] = load()
        rows = _cache["rows"]
    return rows


def at(D, col="c13", rows=None):
    """c(K) at D (a float) between the nodes, from data/freezing_cut_dd.csv or the given rows"""
    rows = _rows(rows)
    return interp([float(r["D"]) for r in rows], [float(r[col]) for r in rows], D)


def bridge(D, rows=None, upper=None):
    """c13 from the last node to the first D of freezing_cut (67.7), a straight line between the dd family's last node and the pinned
    family's first value; an estimate. upper is (D, c13) of the pinned side, by default freezing_cut.at at its LO"""
    rows = _rows(rows)
    if upper is None:
        import freezing_cut
        upper = (freezing_cut.LO, freezing_cut.at(freezing_cut.LO))
    d0, c0 = float(rows[-1]["D"]), float(rows[-1]["c13"])
    return interp([d0, upper[0]], [c0, upper[1]], D)


def loo(xs, ys):
    """leave-one-out of the piecewise-linear c13: (D, read, measured, (read - measured) / measured) for each interior node"""
    out = []
    for i in range(1, len(xs) - 1):
        got = interp([xs[i - 1], xs[i + 1]], [ys[i - 1], ys[i + 1]], xs[i])
        out.append((xs[i], got, ys[i], (got - ys[i]) / ys[i]))
    return out


def b5(c13s, nodes):
    """B5 on the given nodes: (name, D, read, measured, deviation, named) per interior node; named iff PLAN.md names it"""
    xs = [c13s[n][0] for n in nodes]
    ys = [float(c13s[n][1][0]) for n in nodes]
    return [(n, *r, n in B5_NAMED) for n, r in zip(nodes[1:-1], loo(xs, ys))]


def recovered(rec, ref):
    """B3: the planted polish returns to the polished state's Delta ref within 1e-24, and B0; (bool, |diff|)"""
    d = abs(total(rec["Delta_q"]) - ref)
    return valid(rec) and d <= BAR_PLANT, d


def ordered(c13, c17, c21):
    """B2"""
    return abs(c13) > abs(c17) > abs(c21) and abs(c21) <= 1e-22


def covered(c13, shift13, err=ERR):
    """the err covers a node iff the stored row's offset from the no-cut value, c13 - shift13, is within it"""
    return abs(c13 - shift13) <= err


def rows_in(lo, hi):
    """the dd rows of data/delta_all.csv with a check err (the constant or its step envelope) and D in [lo, hi)"""
    with open(os.path.join(HERE, "data", "delta_all.csv"), newline="") as fh:
        return sum(1 for r in csv.DictReader(fh)
                   if r["source"].startswith("data/delta_dd.csv") and r["err_kind"].startswith("check") and lo <= float(r["D"]) < hi)


def envelope_err(D):
    """the err of the stored dd row at D under err_rules.CUT_STEPS, or ENV_MUTANT's step when --mutate=envelope shrinks the 6e-15 step"""
    kind, size = err_rules.check_term(D)
    return 5e-15 if MUTATE_ENV and size == 6e-15 else size


def cover(raw):
    """PLAN2.md's verdict on the constant err: each node's offset against ERR, and the rows below the first covered node above an
    uncovered one; between two nodes the cut is assumed not to leave its neighbors' range (not measured)"""
    nodes = []
    for n in NODES:
        r13, rn = read(raw, f"k13_{n}"), read(raw, f"kn_{n}")
        if r13 is None or rn is None or not (valid(r13) and valid(rn)):
            print(f"  {n}: not measured")
            continue
        c13 = total(r13["Delta_q"]) - total(rn["Delta_q"])
        sh = shift(r13)
        nodes.append((r13["D"], float(c13), float(sh), float(c13 - sh)))
    print(f"  {'D':>10} {'c13':>12} {'shift13':>12} {'offset':>12}  covered by {ERR:.0e}   step err   covered by the step")
    for D, c, s, o in nodes:
        e = envelope_err(D)
        print(f"  {D:10.4f} {c:12.4e} {s:12.4e} {o:12.4e}  {'yes' if covered(c, s) else 'NO':>3}"
              f"{'' if D >= FROZEN_FROM else '  (unfrozen row: offset 0 by construction)'}   {e:.0e}   {'yes' if covered(c, s, e) else 'NO'}")
    env_bad = [D for D, c, s, o in nodes if not covered(c, s, envelope_err(D))]
    print(f"envelope: {'every measured node is covered by the err of its stored row' if not env_bad else 'NOT covered at D ' + ', '.join(f'{D:.4f}' for D in env_bad)}"
          f" (the nodes only; between nodes the envelope assumes the cut is monotone)")
    bad = [D for D, c, s, o in nodes if D >= FROZEN_FROM and not covered(c, s)]
    if not bad:
        print(f"verdict: every measured node of D {FROZEN_FROM} to 61.03 is covered by {ERR:.0e}")
        return env_bad
    lo = max(bad)
    ok_above = [D for D, c, s, o in nodes if D > lo and covered(c, s)]
    hi = min(ok_above) if ok_above else None
    below = [D for D, c, s, o in nodes if D >= FROZEN_FROM and D < lo and covered(c, s)]
    print(f"verdict: not covered at D {', '.join(f'{D:.4f}' for D in bad)}; the offset leaves {ERR:.0e} between D {lo:.4f} and "
          f"{'no node' if hi is None else f'{hi:.4f}'}")
    print(f"  rows with a check err in [{FROZEN_FROM}, {lo:.4f}): {rows_in(FROZEN_FROM, lo)} (at least), "
          f"[{FROZEN_FROM}, {hi if hi else 99:.4f}): {rows_in(FROZEN_FROM, hi if hi else 99)} (at most)")
    if below:
        print(f"  a covered node below an uncovered one (D {below}): the offset is not monotone, the count is not a range")
    return env_bad


def verify(raw, mutate=""):
    want, have = rows_from(raw), load()
    if mutate == "point":
        have = [dict(r) for r in have]
        m, _, e = have[0]["c13"].partition("e")
        have[0]["c13"] = f"{m[:-1]}{(int(m[-1]) + 1) % 10}e{e}"
        print(f"mutated: the c13 of D {have[0]['D']} read as {have[0]['c13']}")
    bad = 0 if len(want) == len(have) else 1
    for w, h in zip(want, have):
        if w != h:
            bad += 1
            print(f"DIFFERS: D {w['D']}: {w} against {h}")
    print(f"verify: {len(have)} rows against {raw}: {'OK' if not bad else f'{bad} differ'}")
    return not bad


def checks(raw, mutate=""):
    """the bars of PLAN.md; True when none fails (a prediction's miss is printed, it is not a bar)"""
    import freezing_cut
    bad = 0
    print("B0 every stage converged, |F| <= 1e-50; B1 shift of the stored row (kf 13 stage, ks = kf -1 from the stored state)")
    c13s = {}
    for n in NODES:
        stages = {k: read(raw, f"k{k}_{n}") for k in (13, 17, 21, "n")}
        flags = {k: (r is not None and valid(r)) for k, r in stages.items()}
        ks = read(raw, f"ks_{n}")
        print(f"  {n}: B0 " + " ".join(f"k{k} {'ok' if f else 'FAIL' if stages[k] else 'not run'}" for k, f in flags.items()) +
              (f"; shift13 {mp.nstr(shift(stages[13]), 4)}" if stages[13] else "") +
              (f"; ks shift {mp.nstr(shift(ks), 4)} ({'ok' if valid(ks) else 'FAIL'})" if ks else ""))
        bad += not all(flags.values())
        if all(flags.values()):
            dn = total(stages["n"]["Delta_q"])
            c = [total(stages[k]["Delta_q"]) - dn for k in (13, 17, 21)]
            c13s[n] = (stages[13]["D"], c)
            ok = ordered(*c)
            print(f"      B2 c13 {mp.nstr(c[0], 6)} c17 {mp.nstr(c[1], 4)} c21 {mp.nstr(c[2], 4)}: {'ok' if ok else 'FAIL'}"
                  + ("" if ok else "  (PLAN.md B2: \"A node where c21 > 1e-22 stays in the table with the c21 as its error.\")"))
            bad += not ok
            lo, hi = PRED[n]
            print(f"      prediction band {lo:.2e} to {hi:.2e}: {'met' if lo < float(c[0]) < hi else 'MISSED'}")
    print("B3 plants at D 40 (the polished state + S, polished at the same kf): |polish - Delta(polished state)| <= 1e-24")
    for k in (13, 21):
        ref, r3 = read(raw, f"k{k}_D40"), read(raw, f"r3_{k}_D40")
        if ref is None or r3 is None:
            print(f"  kf {k}: not run")
            bad += 1
            continue
        refd = total(ref["Delta_q"])
        d3 = abs(total(r3["Delta_q"]) - refd)
        print(f"  kf {k} R3 (re-polish): {mp.nstr(d3, 3)} {'ok' if valid(r3) and d3 <= BAR_PLANT else 'FAIL'}")
        bad += not (valid(r3) and d3 <= BAR_PLANT)
        for s in PLANTS[k]:
            p = read(raw, f"pl{k}_{s}_D40")
            if p is None:
                print(f"  kf {k} plant {s}: not run")
                bad += s == NEEDED
                continue
            if mutate == "plant":
                p = dict(p, Delta_q=split4(refd + mp.mpf(s)))   # a polish that returns its input: the polished Delta + S
            ok, d = recovered(p, refd)
            print(f"  kf {k} plant {s}: {'recovered' if ok else 'NOT recovered'} (diff {mp.nstr(d, 3)}, |F| {p['F']:.1e}, "
                  f"{p['steps']} steps){'  [needed]' if s == NEEDED else ''}")
            bad += (not ok) and s == NEEDED
    print("B4 route at D 40: kf 21 from 13-15-17-21 against 13-17-21")
    a, b = read(raw, "k21_D40"), read(raw, "rt21b_D40")
    if a is None or b is None:
        print("  not run")
        bad += 1
    else:
        db = total(b["Delta_q"]) + (mp.mpf("2e-24") if mutate == "route" else 0)
        d = abs(db - total(a["Delta_q"]))
        ok = valid(a) and valid(b) and d <= BAR_PLANT
        print(f"  |diff| {mp.nstr(d, 3)} {'ok' if ok else 'FAIL'}{' (mutated: route 2 + 2e-24)' if mutate == 'route' else ''}")
        bad += not ok
        k17 = read(raw, "k17_D40")
        if k17 is not None:
            dd = abs(total(k17["Delta_q"]) - total(a["Delta_q"]))
            neg = dd > BAR_PLANT
            print(f"  control: kf 17 against kf 21 of D 40 differ by {mp.nstr(dd, 3)}: "
                  f"{'fails the bar, as it must' if neg else 'PASSES (control broken)'}")
            bad += not neg
    print("B5 leave one out, piecewise-linear c13 read at the left-out node; bar 0.2 c13")
    if len(c13s) == len(NODES):
        for title, nodes, count in (("the five nodes of PLAN.md (counted)", B5_NODES, True), ("all nodes (reported)", NODES, False)):
            print(f"  {title}")
            for n, D, got, m, rel, named in b5(c13s, nodes):
                ok = abs(rel) <= LOO_BAR
                note = ("  out of scope, PLAN.md B5 names D 25, D 40, D 55 only" if not named
                        else "" if count else "  (not counted: the five-node reading is the bar)")
                print(f"    D {D:9.4f}: read {got:.4e} measured {m:.4e} deviation {rel:+.3f} {'ok' if ok else 'FAIL'}{note}")
                bad += count and named and not ok
        xs = [c13s[n][0] for n in NODES]
        ys = [float(c13s[n][1][0]) for n in NODES]
        print("B6 the dd family's last node against the continuation of the pinned family's line (D 68 to 70.1146)")
        t = freezing_cut.load()
        slope = (float(t[1]["c13"]) - float(t[0]["c13"])) / (float(t[1]["D"]) - float(t[0]["D"]))
        cont = float(t[0]["c13"]) + slope * (xs[-1] - float(t[0]["D"]))
        rel = ys[-1] / cont - 1
        print(f"  D {xs[-1]:.4f}: measured {ys[-1]:.4e} continuation {cont:.4e} ({rel:+.3f}) {'ok' if abs(rel) <= 0.1 else 'FAIL'}")
        bad += abs(rel) > 0.1
    else:
        print("  not all nodes measured")
        bad += 1
    print(f"checks: {'all bars hold' if not bad else f'{bad} fail'}")
    return not bad


def selftest():
    rows = [dict(D="10.0", c13="1.0e-15"), dict(D="25.0", c13="2.0e-15"), dict(D="40.0", c13="1.0e-15")]
    f = lambda D: at(D, rows=rows)
    ok1 = all(abs(f(D) - c) < 1e-30 for D, c in ((10.0, 1e-15), (25.0, 2e-15), (40.0, 1e-15)))
    ok2 = abs(f(17.5) - 1.5e-15) < 1e-30 and abs(f(32.5) - 1.5e-15) < 1e-30
    try:
        f(9.0)
        ok3 = False
    except ValueError:
        ok3 = True
    ok4 = abs(bridge(50.0, rows=rows, upper=(60.0, 0.0)) - 0.5e-15) < 1e-30
    lin = loo([10.0, 25.0, 40.0, 55.0], [1.0, 2.0, 3.0, 4.0])
    cur = loo([10.0, 25.0, 40.0, 55.0], [1.0, 2.0, 2.5, 4.0])
    ok5 = all(abs(x[3]) < 1e-12 for x in lin) and max(abs(x[3]) for x in cur) > LOO_BAR / 2   # a line reads exactly, a bend does not
    ref = mp.mpf("1.8884516644906137") + mp.mpf("9.18e-17")
    mk = lambda d, conv=True, F=1e-60: dict(Delta_q=split4(d), conv=conv, F=F)
    ok6 = recovered(mk(ref), ref)[0] and not recovered(mk(ref + mp.mpf("1e-18")), ref)[0]      # returns its input: not recovered
    ok7 = not recovered(mk(ref, conv=False), ref)[0] and not recovered(mk(ref, F=1e-17), ref)[0]   # B0 fails
    ok8 = recovered(mk(ref + mp.mpf("1e-25")), ref)[0] and not recovered(mk(ref + mp.mpf("2e-24")), ref)[0]
    ok9 = ordered(1e-15, -6e-20, 4e-24) and not ordered(1e-15, 2e-15, 1e-24) and not ordered(1e-15, 1e-19, 1e-21)
    ok10 = abs(total(split4(ref + mp.mpf("1e-18"))) - ref - mp.mpf("1e-18")) < mp.mpf("1e-60") \
        and total([1.0, 1e-17, 1e-34, 1e-51]) - 1 == mp.mpf(1e-17) + mp.mpf(1e-34) + mp.mpf(1e-51)   # the parts' own binary values
    r = dict(hist=[dict(lam=1.0, dDelta=2e-21), dict(lam=0.5, dDelta=4e-30), dict(lam=1.0, F=1e-60)])
    ok11 = abs(shift(r) - (mp.mpf(2e-21) + mp.mpf(2e-30))) < 1e-40
    ok12 = covered(-1.9e-15, 0.0) and covered(-3e-15, -1.5e-15) and not covered(-3e-15, 0.0) and not covered(2.1e-15, 0.0) \
        and covered(-4.4e-14, -4.4e-14)   # the offset, not c13, is bounded; a no-cut row (shift = c13) is covered
    ok13 = rows_in(35.353229, 35.353230) == 1 and rows_in(35.353229, 36.073229) == 6 and rows_in(35.0, 35.353229) == 7 and rows_in(40.0, 40.0) == 0
    ok14 = err_rules.check_term(35.353228) == ("check", 2e-15) and err_rules.check_term(35.353229) == ("check envelope extrapolated", 7e-15) \
        and err_rules.check_term(36.073229) == ("check envelope", 6e-15) and err_rules.check_term(38.020417) == ("check envelope", 4e-15) \
        and err_rules.check_term(39.001863) == ("check envelope", 3e-15) and err_rules.check_term(40.020064) == ("check envelope", 3e-15) \
        and err_rules.check_term(40.020065) == ("check", 2e-15)
    ok15 = covered(-5.3092e-15, 0.0, 6e-15) and not covered(-5.3092e-15, 0.0, 5e-15) and covered(-3.0905e-15, 0.0, 4e-15) \
        and covered(-2.2607e-15, 0.0, 3e-15) and covered(-1.5571e-15, 0.0, 2e-15) and not covered(-5.3092e-15, 0.0, 2e-15)
    c13s = {"D10": (10.0, [1.0]), "D25": (25.0, [2.0]), "D36": (36.0, [5.0]), "D40": (40.0, [3.0]), "D55": (55.0, [4.0])}
    rd = {x[0]: x for x in b5(c13s, ("D10", "D25", "D36", "D40", "D55"))}
    ok16 = rd["D25"][5] and rd["D40"][5] and not rd["D36"][5] and all(abs(x[4]) > LOO_BAR for x in rd.values())   # failing, named or not
    print(f"controls: at the nodes {ok1}; linear between {ok2}; outside raises {ok3}; bridge {ok4}; leave-one-out {ok5}; plant recovered "
          f"and returned-input not {ok6}; B0 {ok7}; 1e-24 edge {ok8}; order {ok9}; exact sum {ok10}; shift {ok11}; covered {ok12}; "
          f"row count {ok13}; step edges {ok14}; step covers {ok15}; B5 scope {ok16}")
    return 0 if all((ok1, ok2, ok3, ok4, ok5, ok6, ok7, ok8, ok9, ok10, ok11, ok12, ok13, ok14, ok15, ok16)) else 1


if __name__ == "__main__":
    a = sys.argv[1:]
    if "--selftest" in a:
        sys.exit(selftest())
    raw = os.path.abspath(a[0])
    mut = next((x.partition("=")[2] for x in a if x.startswith("--mutate=")), "")
    if mut == "envelope":
        MUTATE_ENV = True
    if "--cover" in a or mut == "envelope":
        sys.exit(1 if cover(raw) else 0)
    if "--checks" in a or mut in ("route", "plant"):
        sys.exit(0 if checks(raw, mut) else 1)
    if "--verify" in a or mut:
        sys.exit(0 if verify(raw, mut) else 1)
    rows = rows_from(raw)
    write(rows)
    print(f"{len(rows)} rows -> {CSV}")
    for r in rows:
        print(f"  D {float(r['D']):10.6f} c13 {r['c13']} c17 {r['c17']} c21 {r['c21']} shift13 {r['shift13']}")
