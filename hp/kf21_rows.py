#!/usr/bin/env python3
"""The kfreeze 21 values of the quad-double rows of D 68.0 to 70.114552, and the move of the one-step rows,
hp/data/delta_kf21.csv (#1176).

The qd rows solve the system with the p1 harmonics above 13 pinned to zero (freezing_cut.py), which moves Delta by
c13(D), about 1e-15. Where the stored state was polished in quad-double at kfreeze 13, then 17, then 21
(hp/qd_window.py --mode full, raw I1176-dh170, BAR.md B9), the kfreeze 21 value replaces the row's Delta: it is within
c21 (4e-24) of the system with every harmonic free. Rows: the qd rows of D 68.0 to 70.114552 and the pinned row of D
70.114552 (a qd row of that D replaces it).

    cd hp && python3 kf21_rows.py RAWDIR [--verify] [--mutate=point]
    cd hp && python3 kf21_rows.py --selftest

RAWDIR is a clone of the raw-data repository. Without an option the script writes data/delta_kf21.csv; --verify
rebuilds every row from the records and exits 1 on any difference from the written file; --mutate=point moves the first
row's err by one unit in its last digit before the verification (the control, which must fail).

A row takes the kfreeze 21 value when each of its three stages converged with |F| <= 1e-50 (B0) and the value lies within
err_stored + 0.15 c13(D) of the stored one less the cut, |Delta21 - (Delta_stored - c13(D))| (B1, where a qd value was
stored; the pinned row's stored value is double-double, whose gap to the kfreeze 13 value is its err, so B1 is an identity
there and is not applied). A row that fails either keeps its stored value and is listed.

err = the kernel gap + |c21| + the route difference. The kernel gap is data/delta_qd.csv's (the largest measured
difference of two builds' solutions). c21 is data/freezing_cut.csv's at the nearest measured D (an estimate: the cut's
remainder at kfreeze 21, not an error bar on the no-cut Delta). The route difference is |Delta(kfreeze 21 straight from the
kfreeze 13 polish) - Delta(kfreeze 21 from the kfreeze 17 polish)| at the nearest of D 68.0, 70.114552 and 73.0, the two
routes sharing the code, the kernel and the stored state. The row's err_kind is "kernel + c21 + route".

The one-step rows (use onestep): the pinned rows whose stored Delta is a one-step Newton value with no |F| recorded after
the step, T84-mac's pinned7_dz states with dz 1.6e-9 to 6e-8 at it. The kfreeze 13 polish of each moves Delta by |Delta(polish)
- Delta_stored| = "move": D 72.0 stalls at |F| 2.7e-19, D 72.4 converges (|F| 1.9e-53, 5 steps), D 73.1 stops at 7.4e-18 after
10 steps. The stored Delta stays and err = max(kernel gap, move), labeled "one-step", with the freezing cut added to it as to
any row. Where the polish did not converge the move is a lower bound on the distance to the converged Delta: an estimate, not
a bound.

Columns: D; use (kf21 or onestep); Delta_q0..Delta_q3, the kfreeze 21 value (kf21 rows); err, err_kind; kgap; c21 and c21_D
(its D); route and route_D; dev, Delta21 - (Delta_stored - c13(D)); move; source, the records; state, the polished state.
"""
import csv
import glob
import json
import os
import sys

import mpmath as mp

import freezing_cut

mp.mp.dps = 80

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, "data", "delta_kf21.csv")
QD = os.path.join(HERE, "data", "delta_qd.csv")
FOLDER = freezing_cut.FOLDER
KIND = "kernel + c21 + route"
ONESTEP = "one-step"
LO, HI = 68.0, 70.114552          # the rows that take the kfreeze 21 value
B1_FRAC = 0.15                    # of c13(D), the interpolation of the cut between its three measured D
BAR_F = 1e-50
# the D 70.114552 row's records (kfreeze 21 straight from the kfreeze 13 polish), and the route's pairs by D
D70 = ("D70", "kf17_D70", "kf21_D70")
ROUTE = {68.0: ("kf21_D68", "rt21_D68"), 70.114552: ("kf21_D70", "rt21_D70"), 73.0: ("kf21_D73c", "rt21b_D73")}
# the stored one-step rows and the kfreeze 13 polish of each
ONESTEP_ROWS = {72.0: ("rwD72.0_k13", "T84-mac/pin7_D72.0000_pinned7_dz_fullcorr.jsonl"),
                72.4: ("rwD72.4_k13", "T84-mac/pin7_D72.4000_pinned7_dz_fullcorr.jsonl"),
                73.1: ("rwD73.1_k13", "T84-mac/pin7_D73.1000_pinned7_dz_fullcorr.jsonl")}
COLS = ["D", "use", "Delta_q0", "Delta_q1", "Delta_q2", "Delta_q3", "err", "err_kind", "kgap", "c21", "c21_D", "route",
        "route_D", "dev", "move", "source", "state"]


def total(parts):
    return sum((mp.mpf(float(x)) for x in parts), mp.mpf(0))


def valid(r):
    """B0: converged with |F| <= 1e-50"""
    return r is not None and bool(r["conv"]) and r["F"] <= BAR_F


def rec(raw, tag):
    f = os.path.join(raw, FOLDER, f"rec_{tag}.jsonl")
    return json.loads(open(f).readline()) if os.path.exists(f) else None


def kgap():
    """the largest kernel gap of data/delta_qd.csv's rows (export_qd.py kernel_gap), one value for every row"""
    return max(mp.mpf(r["err"]) for r in csv.DictReader(open(QD)) if r["err_kind"] == "kernel")


def route_diffs(raw):
    """{D: (|difference|, tags)} of the route pairs; a pair missing a valid record is left out"""
    out = {}
    for D, (a, b) in ROUTE.items():
        ra, rb = rec(raw, a), rec(raw, b)
        if valid(ra) and valid(rb):
            out[D] = (abs(total(ra["Delta_q"]) - total(rb["Delta_q"])), f"{a}, {b}")
    return out


def nearest(D, table):
    """the entry of a {D: value} table at the D nearest D, with its D"""
    k = min(table, key=lambda x: abs(x - D))
    return table[k], k


def b1(d21, stored, err_stored, c13):
    """B1: (ok, |Delta21 - (Delta_stored - c13)|, the bar)"""
    dev = abs(d21 - (stored - c13))
    bar = err_stored + B1_FRAC * c13
    return dev <= bar, dev, bar


def stage_tags(raw, D):
    """the three stage records' tags of a qd row of D (str, the row's key), or None"""
    t = f"rwD{D}"
    return [f"{t}_k{k}" for k in (13, 17, 21)]


def posix(path):
    """the table stores `/` whichever platform wrote it, as relpath gives `\\` on Windows"""
    return path.replace("\\", "/")


def state_of(raw, tag):
    """the polished state a run wrote, relative to RAWDIR (the run's folder holds that one file)"""
    fs = glob.glob(os.path.join(raw, FOLDER, "states_kf", tag, "*.npz"))
    if len(fs) != 1:
        sys.exit(f"{tag}: {len(fs)} states in states_kf/{tag}, one expected")
    return posix(os.path.relpath(fs[0], raw))


def fmt_parts(r):
    return [repr(float(x)) for x in r["Delta_q"]]


def rows_from(raw):
    """(rows, left out): the kf21 rows and one-step rows built from the records, and a line for each polish that fails"""
    qd = {r["D"]: r for r in csv.DictReader(open(QD))}
    gap, rt = kgap(), route_diffs(raw)
    c21 = {float(r["D"]): mp.mpf(r["c21"]) for r in freezing_cut.load()}
    out, left = [], []
    cands = [(D, stage_tags(raw, D), qd.get(D)) for D in sorted(
        (os.path.basename(f)[len("rec_rwD"):-len("_k21.jsonl")] for f in glob.glob(
            os.path.join(raw, FOLDER, "rec_rwD*_k21.jsonl"))), key=float)]
    cands.append(("70.114552", list(D70), None))
    for D, tags, stored in cands:
        recs = [rec(raw, t) for t in tags]
        Df = float(D)
        if not LO <= Df <= HI:
            left.append(f"D {D}: outside the rows that take kfreeze 21 ({LO} to {HI})")
            continue
        if not all(valid(r) for r in recs):
            left.append(f"D {D}: B0 fails at " + ", ".join(t for t, r in zip(tags, recs) if not valid(r)))
            continue
        if any(r["D"] != Df for r in recs):
            sys.exit(f"D {D}: the stage records' D differ: {[r['D'] for r in recs]}")
        d21, c13 = total(recs[2]["Delta_q"]), mp.mpf(freezing_cut.at(Df))
        dev = ""
        if stored is not None:
            ok, dv, bar = b1(d21, total([stored[f"Delta_q{i}"] for i in range(4)]), mp.mpf(stored["err"]), c13)
            if not ok:
                left.append(f"D {D}: B1 fails, |dev| {mp.nstr(dv, 3)} against {mp.nstr(bar, 3)}")
                continue
            dev = mp.nstr(d21 - (total([stored[f"Delta_q{i}"] for i in range(4)]) - c13), 6)
        c, cD = nearest(Df, c21)
        rd, rD = nearest(Df, {d: v[0] for d, v in rt.items()})
        err = gap + abs(c) + rd
        out.append(dict(D=D, use="kf21", **{f"Delta_q{i}": p for i, p in enumerate(fmt_parts(recs[2]))},
                        err=f"{float(err):.1e}", err_kind=KIND, kgap=mp.nstr(gap, 3), c21=mp.nstr(c, 8), c21_D=repr(cD),
                        route=mp.nstr(rd, 3), route_D=repr(rD), dev=dev, move="",
                        source=f"{FOLDER}/rec_{tags[2]}.jsonl:{recs[2]['state']}",
                        state=state_of(raw, tags[2])))
    for D, (tag, fc) in ONESTEP_ROWS.items():
        r = rec(raw, tag)
        if r is None:
            left.append(f"D {D}: no polish record {tag}")
            continue
        s = json.loads(open(os.path.join(raw, fc)).readline())
        stored = total(s["Delta_pinned_q"] + s["correction_q"])
        move = abs(total(r["Delta_q"]) - stored)
        err = max(gap, move)
        out.append(dict(D=repr(D), use="onestep", err=f"{float(err):.1e}", err_kind=ONESTEP, kgap=mp.nstr(gap, 3),
                        move=mp.nstr(move, 4), source=f"{fc}; {FOLDER}/rec_{tag}.jsonl",
                        state=f"conv {r['conv']}, |F| {r['F']:.1e}, {r['steps']} steps"))
    return out, left


def fill(r):
    return {c: r.get(c, "") for c in COLS}


def write(rows):
    with open(CSV, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS)
        w.writeheader()
        w.writerows(fill(r) for r in rows)


def load():
    with open(CSV, newline="") as fh:
        return list(csv.DictReader(fh))


def qd_rows():
    """the kfreeze 21 rows in the shape of data/delta_qd.csv's, by D string"""
    return {r["D"]: dict(r, n_solutions="1", spread="", plan="", spread_nov5="") for r in load() if r["use"] == "kf21"}


def moves():
    """{D rounded to 6: err before the cut} of the one-step rows"""
    return {round(float(r["D"]), 6): float(r["err"]) for r in load() if r["use"] == "onestep"}


def verify(raw, mutate=""):
    want, left = rows_from(raw)
    have = load()
    if mutate == "point":
        have = [dict(r) for r in have]
        m, _, e = have[0]["err"].partition("e")
        have[0]["err"] = f"{m[:-1]}{(int(m[-1]) + 1) % 10}e{e}"
        print(f"mutated: the err of D {have[0]['D']} read as {have[0]['err']}")
    want = [fill(r) for r in want]
    bad = 0 if len(want) == len(have) else 1
    for w, h in zip(want, have):
        if w != h:
            bad += 1
            print(f"DIFFERS: D {w['D']}: {w} against {h}")
    for x in left:
        print(f"  left out: {x}")
    n1 = sum(r["use"] == "kf21" for r in have)
    print(f"verify: {len(have)} rows ({n1} kf21, {len(have) - n1} onestep) against {raw}: "
          f"{'OK' if not bad else f'{bad} differ'}")
    return not bad


def selftest():
    c13 = mp.mpf("1.0e-15")
    stored = mp.mpf("1.79")
    good = stored - c13 + mp.mpf("3e-24")
    ok1 = b1(good, stored, mp.mpf("2.4e-23"), c13)[0]
    ok2 = not b1(good + mp.mpf("0.2e-15"), stored, mp.mpf("2.4e-23"), c13)[0]          # B1c: the stored value shifted by 0.2 c13
    ok3 = not b1(stored, stored, mp.mpf("2.4e-23"), c13)[0]                              # the uncut value is a miss
    ok4 = valid(dict(conv=True, F=5e-54)) and not valid(dict(conv=False, F=5e-54)) and not valid(dict(conv=True, F=1e-40)) \
        and not valid(None)
    ok5 = nearest(69.1, {68.0: 1, 70.114552: 2, 73.0: 3}) == (2, 70.114552) and nearest(68.5, {68.0: 1, 70.114552: 2}) == (1, 68.0)
    ok6 = posix("I1176-dh170\\states_kf\\t\\a.npz") == "I1176-dh170/states_kf/t/a.npz" and posix("a/b") == "a/b"
    print(f"controls: B1 passes the cut value {ok1}; B1c (+0.2 c13) fails {ok2}; the uncut value fails {ok3}; B0 {ok4}; "
          f"nearest {ok5}; Windows state path {ok6}")
    return 0 if ok1 and ok2 and ok3 and ok4 and ok5 and ok6 else 1


if __name__ == "__main__":
    a = sys.argv[1:]
    if "--selftest" in a:
        sys.exit(selftest())
    raw = os.path.abspath(a[0])
    mut = next((x.partition("=")[2] for x in a if x.startswith("--mutate=")), "")
    if "--verify" in a or mut:
        sys.exit(0 if verify(raw, mut) else 1)
    rows, left = rows_from(raw)
    write(rows)
    print(f"{len(rows)} rows -> {CSV}")
    for r in rows:
        print(f"  D {r['D']:>10} {r['use']:8} err {r['err']} dev {r.get('dev', '')} move {r.get('move', '')}")
    for x in left:
        print(f"  left out: {x}")
