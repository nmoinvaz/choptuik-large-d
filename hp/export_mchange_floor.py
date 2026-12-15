#!/usr/bin/env python3
"""#1153: the change of Delta from M 320 to a higher M, measured by solves that end at a residual floor, into
data/delta_mchange_floor_lowD.csv.

    cd hp && python3 export_mchange_floor.py --raw CLONE [--verify] [--mutate=gate|interp|lower]
    cd hp && python3 export_mchange_floor.py selftest [--mutate=nogate]

The higher-M solves near the frontier (M 384 on 22 nodes, pilot.py --junk) stop at a floor of |F| about 3e-11. It is
set by the weak directions the step leaves out: each is frozen where the start put it, and leaves a residual of its
singular value times that error. They are not rows of data/delta_tilted_lowD.csv, whose admission (|F| <= 1e-25, or a
Newton shift <= 1e-13) a floor does not meet. What they give is the change from M 320, about 4e-7, which needs Delta to
about 1e-10. This file holds that change with its own gate and error.

Sources: the rows of data/raw_sources.csv with reader export_mchange_floor and role floor, each a folder of the
raw-data clone holding one pilot.py solve (the *_D*_M*.json with a "reason", and its .jsonl of states). A solve ended by
a signal after its last state has no such record; its folder's stopped.json gives D, M, the reason, junk_sigma_floor and
the .jsonl, and the source column names the .jsonl.

Gate (the floor gate v4 the runs were held to, written before the first row): G1 the last call cut |F| by less than 10;
G2 the last |F| below 1e-9; G3 the last |F| at most 1.1 times the run's lowest; G4 Delta moved less than 1e-10 between
the last two states. A solve that fails any is refused.

Columns: D, M, M_lower; Delta_hi, Delta_lo (the solve's Delta, double-double); F (its last |F|); floor_states (the
states with |F| at most 10 times the lowest) and floor_spread (the largest |Delta - the last Delta| over them: a spread
over the floor's states, not a bound); change_from_lower_M (Delta minus Delta at M_lower); lower: "row" when
delta_tilted_lowD.csv has the M_lower row at that D, else "interp", the degree-5 Lagrange interpolation in D of its six
nearest M_lower rows, with interp_err the largest leave-one-out error at the two rows bracketing D; sigma_floor
(pilot.py's --junk_sigma_floor, empty when not set); reason; source. Every D is read as its exact decimal.

--verify rebuilds the file and compares it cell for cell with the stored one (exit 1 on a difference). The controls,
each of which must make --verify fail: --mutate=gate (G4 at 1e-13, which refuses the D 3.01475 solve), --mutate=interp
(four nearest rows, degree 3) and --mutate=lower (the M_lower row of the next D above). selftest runs the gate on
planted state histories with the outcomes fixed here; --mutate=nogate admits every one, and the selftest must fail.
"""
import csv
import glob
import json
import os
import sys
from decimal import Decimal
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "delta_mchange_floor_lowD.csv")
TILTED = os.path.join(HERE, "data", "delta_tilted_lowD.csv")
REG = os.path.join(HERE, "data", "raw_sources.csv")
COLS = ("D", "M", "M_lower", "Delta_hi", "Delta_lo", "F", "floor_states", "floor_spread", "change_from_lower_M", "lower",
        "interp_err", "sigma_floor", "reason", "source")
M_LOWER = 320
G2_MAX, G3_FACTOR, CUT_MAX = 1e-9, 1.1, 10.0


def frac(s):
    return Fraction(Decimal(str(s)))


def dd(x):
    hi = float(x)
    return hi, float(x - Fraction(hi))


def gate(states, g4_max=1e-10):
    """the floor gate on a solve's states (dicts with F and Delta_str, in order); (passed, the failed parts)"""
    F = [s["F"] for s in states]
    D = [frac(s["Delta_str"]) for s in states]
    bad = []
    if len(F) < 2:
        return False, ["fewer than two states"]
    if not F[-2] / F[-1] < CUT_MAX:
        bad.append(f"G1 last cut {F[-2] / F[-1]:.3g}")
    if not F[-1] < G2_MAX:
        bad.append(f"G2 |F| {F[-1]:.2e}")
    if not F[-1] <= G3_FACTOR * min(F):
        bad.append(f"G3 |F| {F[-1]:.2e} against the lowest {min(F):.2e}")
    if not abs(float(D[-1] - D[-2])) < g4_max:
        bad.append(f"G4 Delta moved {float(D[-1] - D[-2]):.2e}")
    return not bad, bad


def lag(pts, x):
    s = Fraction(0)
    for i, (xi, yi) in enumerate(pts):
        t = yi
        for j, (xj, _) in enumerate(pts):
            if j != i:
                t *= (x - xj) / (xi - xj)
        s += t
    return s


def lower_value(rows, D, mutate):
    """Delta at M_LOWER and D from delta_tilted_lowD.csv: (value, "row" or "interp", interp_err)"""
    lo = sorted((frac(r["D"]), Fraction(float(r["Delta_hi"])) + Fraction(float(r["Delta_lo"])))
                for r in rows if int(r["M"]) == M_LOWER)
    if mutate == "lower":
        above = [p for p in lo if p[0] > D]
        return above[0][1], "row", None
    for d, v in lo:
        if d == D:
            return v, "row", None
    n = 4 if mutate == "interp" else 6
    near = sorted(sorted(lo, key=lambda p: abs(p[0] - D))[:n])
    v = lag(near, D)
    br = [p for p in near if p[0] < D][-1:] + [p for p in near if p[0] > D][:1]
    err = max(abs(float(lag([q for q in near if q != p], p[0]) - p[1])) for p in br)
    return v, "interp", err


def solve_record(folder):
    js = [p for p in sorted(glob.glob(os.path.join(folder, "*_D*_M*.json"))) if "reason" in json.load(open(p))]
    stop = os.path.join(folder, "stopped.json")
    if not js and os.path.exists(stop):
        # a solve ended by a signal after its last state writes no record; its runner's stopped.json gives D (as its
        # decimal string), M, the reason, junk_sigma_floor and the states' file
        rec = json.load(open(stop))
        path = os.path.join(folder, rec["states"])
        return path, rec, [json.loads(ln) for ln in open(path) if ln.strip()]
    if len(js) != 1:
        raise SystemExit(f"{folder}: {len(js)} solve records, want 1")
    rec = json.load(open(js[0]))
    states = [json.loads(ln) for ln in open(js[0][:-5] + ".jsonl") if ln.strip()]
    return js[0], rec, states


def build(raw, mutate=""):
    reg = [r for r in csv.DictReader(open(REG)) if r["reader"] == "export_mchange_floor" and r["role"] == "floor"]
    tilted = list(csv.DictReader(open(TILTED)))
    out = []
    for r in reg:
        path, rec, states = solve_record(os.path.join(raw, r["path"]))
        ok, bad = gate(states, 1e-13 if mutate == "gate" else 1e-10)
        if not ok:
            print(f"{r['path']}: refused ({'; '.join(bad)})")
            continue
        D = frac(rec["D"])
        Dl = frac(states[-1]["Delta_str"])
        Fmin = min(s["F"] for s in states)
        fl = [s for s in states if s["F"] <= 10 * Fmin]
        spread = max(abs(float(frac(s["Delta_str"]) - Dl)) for s in fl)
        v, how, ierr = lower_value(tilted, D, mutate)
        hi, lo = dd(Dl)
        out.append(dict(D=rec["D"], M=rec["M"], M_lower=M_LOWER, Delta_hi=repr(hi), Delta_lo=repr(lo),
                        F=repr(states[-1]["F"]), floor_states=len(fl), floor_spread=f"{spread:.3e}",
                        change_from_lower_M=f"{float(Dl - v):.6e}", lower=how,
                        interp_err="" if ierr is None else f"{ierr:.2e}",
                        sigma_floor="" if rec.get("junk_sigma_floor") is None else repr(rec["junk_sigma_floor"]),
                        reason=rec["reason"], source=os.path.relpath(path, raw)))
    return sorted(out, key=lambda x: frac(x["D"]))


def write(rows, f):
    w = csv.DictWriter(f, fieldnames=COLS, lineterminator="\n")
    w.writeheader()
    for r in rows:
        w.writerow({k: r[k] for k in COLS})


def selftest(mutate):
    def st(F, D):
        return [dict(F=f, Delta_str=str(d)) for f, d in zip(F, D)]
    cases = [("a floor", st([1e-6, 3e-11, 2.9e-11], ["2.1", "2.1000000000001", "2.10000000000011"]), True),
             ("above 1e-9", st([1e-6, 2e-9, 1.9e-9], ["2.1", "2.1", "2.1"]), False),
             ("still cutting", st([1e-6, 1e-8, 1e-10], ["2.1", "2.1", "2.1"]), False),
             ("risen from its lowest", st([1e-6, 2e-11, 3e-11], ["2.1", "2.1", "2.1"]), False),
             ("Delta moving", st([1e-6, 3e-11, 2.9e-11], ["2.1", "2.1", "2.1000000002"]), False)]
    ok = True
    for name, s, want in cases:
        got = True if mutate == "nogate" else gate(s)[0]
        print(f"  {name}: {'admitted' if got else 'refused'} ({'as required' if got == want else 'WRONG'})")
        ok &= got == want
    print("selftest: " + ("PASS" if ok else "FAIL") + (f" (mutate={mutate})" if mutate else ""))
    return 0 if ok else 1


def main():
    args = sys.argv[1:]
    mutate = next((x.split("=", 1)[1] for x in args if x.startswith("--mutate=")), "")
    known = ("nogate",) if args and args[0] == "selftest" else ("gate", "interp", "lower")
    if mutate and mutate not in known:
        sys.exit(f"unknown --mutate={mutate}; known: {', '.join(known)}")
    if args and args[0] == "selftest":
        return selftest(mutate)
    raw = next((x.split("=", 1)[1] for x in args if x.startswith("--raw=")), None)
    if raw is None and "--raw" in args:
        raw = args[args.index("--raw") + 1]
    if not raw:
        sys.exit("--raw CLONE is required")
    rows = build(raw, mutate)
    for r in rows:
        print(f"D {r['D']}, M {r['M']}: change from M {r['M_lower']} {r['change_from_lower_M']} ({r['lower']}"
              + (f", interpolation error {r['interp_err']}" if r["interp_err"] else "") + f"), |F| {float(r['F']):.2e}, "
              f"floor spread {r['floor_spread']} over {r['floor_states']} states")
    if "--verify" in args:
        import io
        buf = io.StringIO()
        write(rows, buf)
        old = open(OUT).read() if os.path.exists(OUT) else ""
        a, b = [ln.split(",") for ln in old.splitlines()], [ln.split(",") for ln in buf.getvalue().splitlines()]
        n = sum(len(x) for x in b)
        diff = sum(1 for x, y in zip(a, b) for p, q in zip(x, y) if p != q) + abs(len(a) - len(b)) * len(COLS)
        print(f"verify: {n - diff if diff <= n else 0} of {n} cells of {os.path.basename(OUT)} equal their sources"
              + (f"; {diff} differ" if diff else "") + (f" (mutate={mutate})" if mutate else ""))
        return 1 if diff else 0
    if mutate:
        sys.exit("--mutate is for --verify")
    with open(OUT, "w") as f:
        write(rows, f)
    print(f"wrote {OUT}: {len(rows)} rows")
    return 0


if __name__ == "__main__":
    sys.exit(main())
