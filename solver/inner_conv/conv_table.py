#!/usr/bin/env python3
"""conv_table.py: the echo periods of conv_v.py's series over a ladder in harmonics M and powers J, with the changes by each (#361).

    conv_table.py run first|second --out=DIR --start=STATE.npz A:D,D,... [...]   solve the ladder at each D, continuing from the D before
                                  [--ladder=M:J,...] [--tag=NAME]                records in DIR/NAME.jsonl, states in DIR/states/
    conv_table.py make DIR [DIR ...] --csv=data/conv_table.csv [--mp=DIR]        the table from the records (and conv_vmp.py's JSON files)
                                   [--full=no]                                    errors only: the full solves are not read
    conv_table.py check [--csv=data/conv_table.csv] [--mutate=e]                 recompute three rows from the stored zeros; exit 1 on a miss

STATE.npz is a state of conv_v.py. The table has one row per solution, D and a. In a row the final point is the largest M of
the ladder at its largest J. The change by M is its distance from M - 2 at the same J, the change by J from the J before at
the same M, and the quoted error is the larger of the two: an estimate from the ladder, not an enclosure. radius is that of
the series in v at the final point, from its coefficients. The difference from the full solve is Delta here minus Delta of
hp/data/delta_all.csv (first solution) or hp/data/second_solution_low.csv (second). Where delta_all.csv has no row at D, the
value is a Lagrange interpolation through the 8 nearest rows of kind dd, and ref_spread is its distance from the one
through 10."""
import csv
import glob
import json
import os
import sys
import time
from fractions import Fraction

import mpmath as mp
import numpy as np

import conv
from conv_v import ConvV, from_conv, newton

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.normpath(os.path.join(HERE, "..", "..", "hp"))
sys.path.insert(0, HP)
from dd_parts import D_exact, total  # noqa: E402

LADDER = "9:80,11:80,13:80,15:80,17:80,17:120,17:170,15:170"
FIELDS = ["solution", "D", "M", "J", "a", "Delta", "change_M", "change_J", "diff_full", "R", "radius", "error", "full_err", "full_source", "ref_spread",
          "diff_300bit"]


def inverse(D, mutate=None):
    return 0.0 if D == "inf" else 1 / (float(D) - (1 if mutate == "e" else 2))


def solve(M, J, a, D, start, x0, mutate=None):
    """the point (M, J, a, D) from the state (start, x0) of another truncation, variable or D"""
    s = ConvV(M, J, a, inverse(D, mutate)); x = s.lift(start, x0); t0 = time.time(); x, r, step = newton(s, x); calls = 1
    while r > 1e-11 and calls < 6:  # newton returns once omega's step is small, which can leave |R| far above its floor
        x, r2, step = newton(s, x); calls += 1; stuck = not r2 < r / 10; r = min(r, r2)
        if stuck: break
    q = s.report(x)
    rec = dict(D=D, M=M, J=J, a=a, Delta=float(q["Delta"]), R=float(r), step=float(step), A=float(q["A"]), radius=float(q["radius"]),
               calls=calls, sec=round(time.time() - t0, 1), ok=bool(np.isfinite(r) and r < 1e-8 and step < 1e-8))
    return s, x, rec


def load(path):
    z = np.load(path); return ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])), z["x"]


def run(sol, out, start, blocks, ladder, tag):
    os.makedirs(os.path.join(out, "states"), exist_ok=True); log = os.path.join(out, f"{tag}.jsonl"); prev = load(start)
    points = [tuple(int(v) for v in p.split(":")) for p in ladder.split(",")]
    for block in blocks:
        a, Ds = block.split(":"); a = float(a)
        for D in Ds.split(","):
            done, carry = {}, None
            for M, J in points:
                # start from the nearest point already solved at this D, else from the D before
                near = sorted(done, key=lambda p: (abs(p[0] - M), abs(p[1] - J)))
                s, x, rec = solve(M, J, a, D, *(done[near[0]] if near else prev)); rec["solution"] = sol
                with open(log, "a") as h: h.write(json.dumps(rec) + "\n")
                print(f"{sol} D {D} M {M} J {J} a {a}: Delta {rec['Delta']:.13f} R {rec['R']:.0e} step {rec['step']:.0e} radius {rec['radius']:.3f}"
                      f" {rec['sec']:.0f} s" + ("" if rec["ok"] else "  NOT CONVERGED"), flush=True)
                if not rec["ok"]: continue
                done[M, J] = (s, x)
                np.savez(os.path.join(out, "states", f"{sol}_{M}_{J}_{D}.npz"), M=M, J=J, a=a, e=s.e, x=x)
                if carry is None or (J == points[0][1] and M <= 13): carry = (s, x)
            if carry is None: sys.exit(f"{sol} D {D}: no point of the ladder converged")
            prev = carry


def rows_of(name):
    with open(os.path.join(HP, "data", name)) as h: return list(csv.DictReader(l for l in h if not l.startswith("#")))


def lagrange(nodes, values, t):
    out = mp.mpf(0)
    for i, (a, v) in enumerate(zip(nodes, values)):
        w = mp.mpf(v)
        for k, b in enumerate(nodes):
            if k != i: w *= (t - b) / (a - b)
        out += w
    return out


class Full:
    """the stored full solves: at(solution, D) is (Delta, err, source, spread) or None"""
    def __init__(s):
        mp.mp.dps = 40
        s.first = {}
        for r in rows_of("delta_all.csv"): s.first.setdefault(D_exact(r), r)
        s.dd = sorted((D, r) for D, r in s.first.items() if r["kind"] == "dd")
        s.second = {D_exact(r, "direct"): r for r in rows_of("second_solution_low.csv")}  # its D are whole numbers

    def at(s, sol, D):
        if D == "inf": return None
        d = Fraction(D)
        if sol == "second":
            r = s.second.get(d)
            return (mp.mpf(r["Delta"]), "", "second_solution_low.csv", "") if r else None
        r = s.first.get(d)
        if r: return total(r), r["err"], f"delta_all.csv:{r['kind']}", ""
        if not s.dd[0][0] <= d <= s.dd[-1][0]: return None
        near = sorted(s.dd, key=lambda p: abs(p[0] - d))
        mpf = lambda f: mp.mpf(f.numerator) / f.denominator
        v = [lagrange([mpf(p[0]) for p in near[:n]], [total(p[1]) for p in near[:n]], mpf(d)) for n in (8, 10)]
        return v[0], max(float(p[1]["err"]) for p in near[:8]), "delta_all.csv:dd interpolated", float(abs(v[1] - v[0]))


def ladder_errors(pts):
    """the final point of {(M, J): record} and its changes by M and by J (None where the ladder lacks the neighbor)"""
    M = max(p[0] for p in pts); J = max(p[1] for p in pts if p[0] == M); last = pts[M, J]
    below = [p[1] for p in pts if p[0] == M and p[1] < J]
    cm = abs(last["Delta"] - pts[M - 2, J]["Delta"]) if (M - 2, J) in pts else None
    cj = abs(last["Delta"] - pts[M, max(below)]["Delta"]) if below else None
    return last, cm, cj


def make(dirs, out, mpdir, compare=True):
    recs = {}
    for d in dirs:
        for f in sorted(glob.glob(os.path.join(d, "*.jsonl"))):
            for line in open(f):
                r = json.loads(line)
                if r["ok"]: recs.setdefault((r["solution"], r["D"], r["a"]), {})[r["M"], r["J"]] = r
    high = {}
    for f in glob.glob(os.path.join(mpdir, "*.json")) if mpdir else []:
        q = json.load(open(f)); high[os.path.basename(f).split("_")[0], q["D"], float(q["a"]), q["M"], q["J"]] = q["Delta"]
    full = Full() if compare else None; rows = []
    order = lambda k: (k[0], 0 if k[1] == "inf" else 1, -float(k[1]) if k[1] != "inf" else 0, -k[2])
    for sol, D, a in sorted(recs, key=order):
        last, cm, cj = ladder_errors(recs[sol, D, a]); err = None if cm is None or cj is None else max(cm, cj)
        ref = full.at(sol, D) if full else None; q = high.get((sol, D, a, last["M"], last["J"])); e2 = lambda v: "" if v is None else "%.1e" % v
        rows.append(dict(solution=sol, D=D, M=last["M"], J=last["J"], a=last["a"], Delta="%.15f" % last["Delta"], change_M=e2(cm), change_J=e2(cj),
                         diff_full=e2(None if ref is None else float(mp.mpf(last["Delta"]) - ref[0])), R=e2(last["R"]), radius="%.3f" % last["radius"], error=e2(err),
                         full_err="" if ref is None else ref[1], full_source="" if ref is None else ref[2],
                         ref_spread="" if ref is None or ref[3] == "" else e2(ref[3]), diff_300bit=e2(None if q is None else float(mp.mpf(last["Delta"]) - mp.mpf(q)))))
    with open(out, "w", newline="") as h:
        w = csv.DictWriter(h, FIELDS, lineterminator="\n"); w.writeheader(); w.writerows(rows)
    print(f"{len(rows)} rows in {out}")
    for r in rows:
        if r["diff_full"] and r["error"] and abs(float(r["diff_full"])) > 3 * float(r["error"]):
            print(f"  above 3 errors: {r['solution']} D {r['D']}: difference {r['diff_full']}, error {r['error']}, full solve's {r['full_err']}")


def origin(sol):
    """a state of conv_v.py at D = infinity, from the stored zero through conv.py"""
    M0, A, w, H = conv.ZEROS[sol]; J, rho, a = (36, 0.06, 0.08) if sol == "first" else (50, 0.045, 0.06)
    c = conv.Conv(M0, J, rho); x = c.forward(A, w * conv.W0, H); x = c.newton(x)[0]
    for M in (5, 7, 9):
        t = conv.Conv(M, J, rho); x = t.newton(t.lift(c, x))[0]; c = t
    s = ConvV(9, 20, a, 0.0); x = newton(s, from_conv(s, c, x))[0]
    for J in (36, 60, 80):
        t = ConvV(9, J, a, 0.0); x = newton(t, t.lift(s, x))[0]; s = t
    return s, x


CHECKED = [("first", "1000"), ("first", "12"), ("second", "100")]
# the D steps from infinity to each checked row, solved at M = 9, J = 80; a longer step, as from D 40 to 20, does not converge
PATH = {("first", "1000"): ["1000"], ("first", "12"): ["100", "50", "30", "24", "20", "16", "14", "12"], ("second", "100"): ["300", "100"]}


def check(path, mutate):
    table = {(r["solution"], r["D"]): r for r in csv.DictReader(open(path))}; bad = 0; base = {}
    for sol, D in CHECKED:
        row = table[sol, D]; M, J, a = int(row["M"]), int(row["J"]), float(row["a"])
        if sol not in base: base[sol] = origin(sol)
        s, x = base[sol]; name = f"{sol} D {D} M {M} J {J} a {a}"
        for step, m, j in [(v, 9, 80) for v in PATH[sol, D]] + [(D, 13, 80), (D, M, 80), (D, M, J)]:
            s, x, rec = solve(m, j, a, step, s, x, mutate)
            if not rec["ok"]: break
        if not rec["ok"]:
            bad += 1; print("FAIL", f"{name}: the solve at D {step} M {m} J {j} did not converge", flush=True); continue
        d = rec["Delta"] - float(row["Delta"]); tol = max(1e-11, float(row["error"]) / 10); ok = abs(d) < tol; bad += not ok
        print(("ok  " if ok else "FAIL"), f"{name}: Delta {rec['Delta']:.13f}, minus the table's {d:+.1e} (allowed {tol:.0e})", flush=True)
    return bad


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--"))
    if not a: sys.exit(__doc__)
    if a[0] == "run": run(a[1], kw["out"], kw["start"], a[2:], kw.get("ladder", LADDER), kw.get("tag", a[1]))
    elif a[0] == "make": make(a[1:], kw["csv"], kw.get("mp"), kw.get("full") != "no")
    elif a[0] == "check":
        bad = check(kw.get("csv", os.path.join(HERE, "data", "conv_table.csv")), kw.get("mutate"))
        print("PASS" if not bad else f"{bad} FAILED"); sys.exit(1 if bad else 0)
    else: sys.exit(__doc__)
