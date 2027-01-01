#!/usr/bin/env python3
"""decay_rates.py: which decaying rates of solution 1 settle when the grid changes, D 4 to 12 (#1331; notes/DECAY_SOLUTION1.md).

    decay_rates.py collect OUT.csv CSV...     (rates CSVs of growth_low_d.py; the file stem SOLUTION_D_STATE_GRID names the source)
    decay_rates.py settle ALL.csv OUT.csv [--skip=_c,_d --bar=2e-3]   (real rates that every source of a D gives within the bar; cone class p of each;
                                                              --skip leaves out the sources whose stem ends in a suffix)
    decay_rates.py extrap SETTLED.csv         (the slowest settled decaying rate carried to D 12: polynomials in 1/D)
    decay_rates.py spread ALL.csv D [--skip=_c,_d]   (the slowest decaying rate of each source at D, their median, mean and sd)
    decay_rates.py spreadtable ALL.csv OUT.csv [--skip=_c,_d]   (the same for every D, one row each)
    decay_rates.py extrap_check [--mutate=truth]   (a planted polynomial through the same fit; --mutate=truth adds a wiggle the fit cannot follow; exit 1)
    decay_rates.py check ALL.csv [--rt=FILE] [--mutate=shift|sign|drop|bar]   (known cases at D 4; exit 1 on a miss)

A rate is read per unit of -ln T.  Its multiplier per half period is exp(rate h), negative when the phase is pi (the field's sign
symmetry, marked "-" in growth_low_d.py).  A rate *settles* at a D when every source (state file x quadrature grid) that ran at
that D has a real rate within BAR of it (relative above 1), a complex pair when both members are within BAR in real part and in
imaginary part.  At least MIN_SOURCES = 3 sources are required: two grids agree by chance at deep rates (D 8: -5.49 and -7.14).
Rates that do not settle are not reported as modes.

The cone class.  A perturbation (1 - X)^p at the outgoing cone grows at n/2 - lam_g (1 + p), lam_g the light cone's rate
(the ray X = 1 is a free choice, so lam_g is no mode).  A rate lam is therefore defined on functions with p of
P(lam) = (n/2 - lam)/lam_g - 1 derivatives at the cone: smooth up to the closed cone, or C^k with k above P.  Rough
functions decay at every rate below n/2 - lam_g, so no rate is defined for them.

`check` reads ALL.csv (the collected table) and tests at D 4: the growing rate 2.674078 (CASCADE_DD.md), the light cone's rate
0.613855, a double rate 0 (one of each sign), the slowest decaying rate against the independent program of solver/rt
(rt_modes.csv, solution 1, D 4, kind physical), and that exactly the settled decaying rates are the three of the table.
The tables data/decay1_settled_bar2e-3.csv and data/decay1_settled_bar5e-3.csv are written by
`decay_rates.py settle ALL.csv data/decay1_settled_bar2e-3.csv --skip=_c,_d` and the same with `--bar=5e-3` and
data/decay1_settled_bar5e-3.csv; ALL.csv is `decay_rates.py collect ALL.csv` of the rates CSVs of raw I1331-decay1-dh370 (grids a, b,
e, g at every D, h, i, j at D 9 to 12, c and d left out for D 8 and up: too coarse there, see notes/DECAY_SOLUTION1.md).
data/decay1_spread.csv is `decay_rates.py spreadtable ALL.csv data/decay1_spread.csv --skip=_c,_d`.
data/aim_fit_s1.csv is written by aim_fit.py (its docstring gives the command).
--mutate=shift adds 1e-2 to every rate of one source, sign turns every phase of one source, drop removes all but one source, and
bar sets BAR to 1e-12: each must exit 1."""
import csv
import math
import os
import sys

BAR = 2e-3
MIN_SOURCES = 3
ZERO = 1e-3
SPIKE = -0.5
KNOWN_GROW = 2.674078
KNOWN_CONE = 0.613855
KNOWN_RT = -0.8946910705
SETTLED_D4 = 3
HERE = os.path.dirname(os.path.abspath(__file__))
RT = os.path.join(HERE, "..", "..", "rt", "data", "rt_modes.csv")
COLS = ["source", "solution", "D", "grid", "rank", "rate", "phase", "period", "cone_rate", "joint_after"]


def source_of(path):
    return os.path.basename(path).rsplit(".", 1)[0]


def collect(out, paths):
    rows = []
    for p in sorted(paths):
        for r in csv.DictReader(open(p, newline="")):
            rows.append({"source": source_of(p), **{k: r[k] for k in COLS[1:]}})
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, COLS)
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} rows from {len(paths)} files -> {out}")


def read(path, skip=()):
    by = {}
    for r in csv.DictReader(open(path, newline="")):
        if any(r["source"].endswith(t) for t in skip):
            continue
        by.setdefault((float(r["D"]), r["source"]), []).append(
            dict(rank=int(r["rank"]), rate=float(r["rate"]), phase=float(r["phase"]), cone=float(r["cone_rate"]), D=float(r["D"]),
                 period=float(r["period"]), joint=float(r["joint_after"])))
    return by


def near(a, b, bar):
    return abs(a - b) <= bar * max(1.0, abs(a), abs(b))


def cone_class(rate, D, cone):
    return ((D - 2) / 2 - rate) / cone - 1


def kind(r):
    if abs(r["phase"]) < 1e-5:
        return "real"
    if abs(abs(r["phase"]) - math.pi) < 1e-5:
        return "real-"
    return "pair" if r["phase"] > 0 else "conj"


def settle_rows(by, bar=BAR):
    """one row per settled rate of each D: the rates of the first source that every other source reproduces."""
    out = []
    for D in sorted({d for d, _ in by}):
        srcs = sorted(s for d, s in by if d == D)
        base = by[(D, srcs[0])]
        for r in base:
            k = kind(r)
            if k == "conj":
                continue
            vals = [r["rate"]]
            ok = True
            for s in srcs[1:]:
                hit = [q for q in by[(D, s)] if kind(q) == k and near(q["rate"], r["rate"], bar)
                       and (k != "pair" or near(q["phase"], r["phase"], bar))]
                if not hit:
                    ok = False
                    break
                vals.append(hit[0]["rate"])
            if ok and len(srcs) >= MIN_SOURCES:
                cone = r["cone"]
                out.append(dict(D=D, kind=k, rate=sum(vals) / len(vals), spread=max(vals) - min(vals), sources=len(srcs),
                                imag=r["phase"] / r["period"] * 2 if k == "pair" else 0.0, cone=cone,
                                p=cone_class(sum(vals) / len(vals), D, cone), period=r["period"]))
    return out


def settle(all_csv, out, skip=(), bar=BAR):
    rows = settle_rows(read(all_csv, skip), bar)
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["D", "kind", "rate", "spread", "sources", "imag", "cone_rate", "cone_class_p", "period"])
        for r in rows:
            w.writerow([f"{r['D']:g}", r["kind"], f"{r['rate']:.6f}", f"{r['spread']:.1e}", r["sources"], f"{r['imag']:.6f}",
                        f"{r['cone']:.6f}", f"{r['p']:.3f}", f"{r['period']:.9f}"])
    for D in sorted({r["D"] for r in rows}):
        dec = [r for r in rows if r["D"] == D and r["rate"] < -ZERO]
        print(f"D {D:g}: settled decaying", ", ".join(f"{r['rate']:.4f}{'-' if r['kind'] == 'real-' else ''}(p {r['p']:.2f})" for r in dec))


def per_source(all_csv, D, skip=()):
    """(source, rate, kind) of the slowest decaying entry of each source at D that is real with a negative multiplier (the class
    of every settled slowest rate), or a pair when that comes first.  Entries above SPIKE are single-grid spikes that never settle
    (0.0868-, 0.0556-, -0.1321-, -0.2173-, -0.2036 at D 10 to 12); the cut is a choice made after seeing them."""
    by = read(all_csv, skip)
    out = []
    for (d, src), rows in sorted(by.items()):
        if d != D:
            continue
        dec = [r for r in rows if kind(r) in ("real-", "pair") and r["rate"] < SPIKE]
        if dec:
            r = max(dec, key=lambda q: q["rate"])
            out.append((src, r["rate"], kind(r)))
    return out


def print_spread(all_csv, D, skip=()):
    rows = per_source(all_csv, D, skip)
    for src, v, k in rows:
        print(f"  {src}: {v:.4f} {k}")
    v = sorted(x[1] for x in rows if x[2] != "pair")
    if len(v) >= 2:
        mean = sum(v) / len(v)
        sd = math.sqrt(sum((x - mean) ** 2 for x in v) / (len(v) - 1))
        print(f"D {D:g}: {len(v)} real slowest decaying rates ({len(rows) - len(v)} sources with a pair first): min {v[0]:.4f}, "
              f"median {v[len(v) // 2]:.4f}, mean {mean:.4f}, max {v[-1]:.4f}, sd {sd:.4f} (spread over grids, not an error bar)")


def spread_table(all_csv, out, skip=()):
    by = read(all_csv, skip)
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["D", "sources", "real", "min", "median", "mean", "max", "sd"])
        for D in sorted({d for d, _ in by}):
            rows = per_source(all_csv, D, skip)
            v = sorted(x[1] for x in rows if x[2] != "pair")
            if len(v) < 2:
                continue
            mean = sum(v) / len(v)
            sd = math.sqrt(sum((x - mean) ** 2 for x in v) / (len(v) - 1))
            w.writerow([f"{D:g}", len(rows), len(v), f"{v[0]:.4f}", f"{v[len(v) // 2]:.4f}", f"{mean:.4f}", f"{v[-1]:.4f}", f"{sd:.4f}"])


def slowest(settled_csv):
    """(D, rate) of the slowest settled decaying real rate of each D in a table written by settle."""
    best = {}
    for r in csv.DictReader(open(settled_csv, newline="")):
        v = float(r["rate"])
        if r["kind"] == "real" or v > -ZERO:
            continue
        D = float(r["D"])
        if D not in best or v > best[D]:
            best[D] = v
    return sorted(best.items())


def extrap_fit(pts, at, first, deg):
    """value at `at` of the least-squares polynomial of degree deg in 1/D through the points with D >= first."""
    sel = [(d, v) for d, v in pts if d >= first]
    a = [[d ** -j for j in range(deg + 1)] for d, _ in sel]
    y = [v for _, v in sel]
    n = deg + 1
    ata = [[sum(a[k][i] * a[k][j] for k in range(len(a))) for j in range(n)] for i in range(n)]
    aty = [sum(a[k][i] * y[k] for k in range(len(a))) for i in range(n)]
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(ata[r][i]))
        ata[i], ata[p], aty[i], aty[p] = ata[p], ata[i], aty[p], aty[i]
        for r in range(i + 1, n):
            f = ata[r][i] / ata[i][i]
            ata[r] = [x - f * z for x, z in zip(ata[r], ata[i])]
            aty[r] -= f * aty[i]
    c = [0.0] * n
    for i in reversed(range(n)):
        c[i] = (aty[i] - sum(ata[i][j] * c[j] for j in range(i + 1, n))) / ata[i][i]
    return sum(c[j] * at ** -j for j in range(n))


def extrap(settled_csv, at=12.0):
    """the slowest decaying rate at `at` from the settled ones, over polynomials of degree 2 and 3 in 1/D and first points 5, 6, 7."""
    pts = slowest(settled_csv)
    vals = [extrap_fit(pts, at, f, g) for f in (5.0, 6.0, 7.0) for g in (2, 3)]
    return pts, vals


def extrap_check(mutate):
    poly = lambda d: -0.98 + 0.6 / d - 2.0 / d ** 2 + 5.0 / d ** 3
    bump = (lambda d: 0.01 * math.sin(3 * d)) if mutate == "truth" else (lambda d: 0.0)
    pts = [(float(d), poly(d) + bump(d)) for d in (5, 5.5, 6, 6.5, 7, 7.5, 8, 8.5, 9, 9.5, 10)]
    want = poly(12.0)
    vals = [extrap_fit(pts, 12.0, f, 3) for f in (5.0, 6.0, 7.0)]
    ok = all(abs(v - want) < 1e-9 for v in vals)
    print("decay_rates extrap check:", "passed" if ok else "FAILED", f"(planted {want:.9f}, recovered {vals[0]:.9f})")
    return 0 if ok else 1


def check(all_csv, mutate, rt=RT, skip=()):
    global BAR
    by = read(all_csv, skip)
    if mutate == "bar":
        BAR = 1e-12
    if mutate == "drop":
        keep = sorted(s for d, s in by if d == 4.0)[0]
        by = {k: v for k, v in by.items() if k[0] != 4.0 or k[1] == keep}
    srcs = sorted(s for d, s in by if d == 4.0)
    if mutate == "shift":
        by[(4.0, srcs[-1])] = [dict(r, rate=r["rate"] + 1e-2) for r in by[(4.0, srcs[-1])]]
    if mutate == "sign":
        by[(4.0, srcs[-1])] = [dict(r, phase=r["phase"] + math.pi) for r in by[(4.0, srcs[-1])]]
    fails = []
    if len(srcs) < 3:
        fails.append(f"D 4 has {len(srcs)} sources, 3 needed")
    for s in srcs:
        rs = by[(4.0, s)]
        g = [r["rate"] for r in rs if r["rate"] > 1]
        if not g or abs(g[0] - KNOWN_GROW) > 1e-5:
            fails.append(f"{s}: growing rate {g[:1]} not {KNOWN_GROW}")
        if not any(abs(r["rate"] - KNOWN_CONE) < 1e-5 and kind(r) == "real" for r in rs):
            fails.append(f"{s}: no real rate {KNOWN_CONE}")
        z = sorted(kind(r) for r in rs if abs(r["rate"]) < ZERO)
        if z != ["real", "real-"]:
            fails.append(f"{s}: rate 0 kinds {z}, not one of each sign")
    rows = [r for r in settle_rows(by) if r["D"] == 4.0 and r["rate"] < -ZERO]
    if rows:
        if not near(rows[0]["rate"], KNOWN_RT, BAR) or rows[0]["kind"] != "real-":
            fails.append(f"slowest settled decaying {rows[0]['rate']:.6f} {rows[0]['kind']} not {KNOWN_RT} real-")
    if len(rows) != SETTLED_D4:
        fails.append(f"{len(rows)} decaying rates settle at D 4, not {SETTLED_D4}")
    rt_vals = [float(r["lambda"]) for r in csv.DictReader(open(rt)) if r["solution"] == "1" and abs(float(r["D"]) - 4) < 1e-9
               and r["kind"] == "physical" and r["M"] == "24"]
    if not rt_vals or not any(abs(v - KNOWN_RT) < 1e-8 for v in rt_vals):
        fails.append(f"rt_modes.csv has no D 4 physical rate {KNOWN_RT}: {rt_vals[:3]}")
    for f in fails:
        print("FAIL", f)
    print("decay_rates check:", "FAILED" if fails else "passed", f"({len(srcs)} sources at D 4, {len(rows)} settled decaying)")
    return 1 if fails else 0


def main(argv):
    mut = next((a[9:] for a in argv if a.startswith("--mutate=")), "")
    rt = next((a[5:] for a in argv if a.startswith("--rt=")), RT)
    bar = float(next((a[6:] for a in argv if a.startswith("--bar=")), BAR))
    skip = tuple(next((a[7:] for a in argv if a.startswith("--skip=")), "").split(",")) if any(a.startswith("--skip=") for a in argv) else ()
    args = [a for a in argv if not a.startswith("--")]
    if len(args) >= 3 and args[0] == "collect":
        collect(args[1], args[2:])
    elif len(args) == 3 and args[0] == "settle":
        settle(args[1], args[2], skip, bar)
    elif len(args) == 2 and args[0] == "extrap":
        pts, vals = extrap(args[1])
        print("slowest settled decaying rates:", ", ".join(f"{d:g}: {v:.4f}" for d, v in pts))
        print(f"at D 12: {min(vals):.4f} to {max(vals):.4f} over {len(vals)} fit choices (spread, not an error bar)")
    elif len(args) == 3 and args[0] == "spread":
        print_spread(args[1], float(args[2]), skip)
    elif len(args) == 3 and args[0] == "spreadtable":
        spread_table(args[1], args[2], skip)
    elif args == ["extrap_check"]:
        return extrap_check(mut)
    elif len(args) == 2 and args[0] == "check":
        return check(args[1], mut, rt, skip)
    else:
        print(__doc__)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
