#!/usr/bin/env python3
"""low_pair.py: the slowest growing pair of the test field on echoing solutions at D = infinity (#1326).

The pair is written lam +- i w: lam is the test field's rate (a spherical mode has L = lam + 2) and w its frequency.  The stored values are those of
solver/inner_conv/data/mode_field.csv (solutions 2 to 11) and solver/newmath/chain_high.csv (12 and 15).

    low_pair.py forecast [--check] [--mutate=data]    five fits through the stored values of solutions 6 to 15, evaluated at 16 to 30, to
                                                      solver/newmath/low_pair_forecast.csv; --check recomputes and compares, and must fail with --mutate=data
    low_pair.py solve STATE --solution=K --J= --M= --start=LAM,FREQ --out=DIR [--cache=DIR] [--tj=1.0] [--tj_check=0.93] [--pair2=LAM,FREQ] [--tag=] [--mutate=term]
                                                      one root of the determinant of solver/inner_conv/mode_field_dd.py's pencil, factorized in double-double,
                                                      by the secant method at two radial scalings, to a JSON record in DIR; the exact root 0 is found too and
                                                      the run fails if it is off by 1e-4; --mutate=term leaves a term out of the pencil
    low_pair.py roots STATE --J= --M= --start=CSV --out=DIR [--cache=DIR] [--line=0.003] [--top=1.0716] [--procs=N]
                                                      every root right of the line from the starts of a forecast (columns rate, swing), by the same secant, as
                                                      the list that `mode_field_dd.py walk STATE --list=` counts against; the walk says whether the list is whole
    low_pair.py table RECORDS... [--check] [--mutate=state]
                                                      the records of the folders RECORDS to low_pair_runs.csv (every root found), low_pair.csv (one row a
                                                      solution, beside the stored values), low_pair_limit.csv (fits carried to infinitely many bumps) and
                                                      low_pair_count.csv (each walk beside its root list);
                                                      --check compares, and must fail with --mutate=state
    low_pair.py plot [--check] [--mutate=state]       low_pair.svg from low_pair.csv

STATE is a state of the ladder; the block keeps the powers 0..J and the odd harmonics up to M of the field.  RECORDS are the record folders in the raw-data
repository choptuik-large-d-raw2, folder I1326-lowpair-mm5:

    git clone https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2
    python3 solver/newmath/low_pair.py table ../choptuik-large-d-raw2/I1326-lowpair-mm5/runs ../choptuik-large-d-raw2/I1326-lowpair-mm5/count --check

lam_spread and freq_spread in low_pair.csv are the largest difference between the finest block and every other block, state and scaling: a spread, not a
bound.  zero_root is how far from 0 the exact root 0 comes out on the same blocks.  The spread of fits is a spread over fit choices, not an error bar.
Numerical evidence, not a certificate.
"""
import cmath
import csv
import json
import math
import os
import re
import resource
import sys
import time
from decimal import Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path[:0] = [os.path.join(ROOT, "solver", "proof"), os.path.join(ROOT, "solver", "inner_conv")]
OPT = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPT.get("mutate", "")
FORECAST = os.path.join(HERE, "low_pair_forecast.csv")
TARGETS = (16, 18, 20, 22, 25, 30)
FORMS = dict(
    lnk=lambda k, w: [1.0, math.log(k), 1.0 / k],
    invk=lambda k, w: [1.0, 1.0 / k, 1.0 / k ** 2],
    invw=lambda k, w: [1.0, 1.0 / w, 1.0 / w ** 2],
    lnw=lambda k, w: [1.0, math.log(w), 1.0 / w],
    sqrtk=lambda k, w: [1.0, k ** -0.5, 1.0 / k],
)


def say(*a):
    print(*a, flush=True)


def table(*path):
    with open(os.path.join(ROOT, *path), newline="") as f:
        return list(csv.DictReader(f))


def omegas():
    return {int(r["solution"]): float(r["omega"]) for r in table("solver", "inner_conv", "data", "ladder_law_states.csv")}


def stored():
    """{solution: (lam, w)} of the slowest growing pair"""
    out = {}
    for r in table("solver", "inner_conv", "data", "mode_field.csv"):
        k, lam, w = int(r["solution"]), float(r["rate_re"]) - 2, float(r["rate_im"])
        if r["role"] == "spherical" and lam > 1e-3 and w > 1e-3 and (k not in out or lam < out[k][0]):
            out[k] = (lam, w)
    for r in table("solver", "newmath", "chain_high.csv"):
        if r["pair"] == "1":
            out[int(r["solution"])] = (float(r["rate"]) - 2, float(r["swing"]))
    return out


def forecast_rows():
    import la
    known, om = stored(), omegas()
    if MUT == "data":
        known[10] = (known[10][0] + 1e-3, known[10][1])
    use = sorted(k for k in known if k >= 6)
    rows = []
    for name, form in FORMS.items():
        design = [form(k, om[k]) for k in use]
        fits = [la.lstsq(design, [known[k][i] for k in use], cov=False).x for i in (0, 1)]
        miss = max(abs(sum(c * b for c, b in zip(fits[0], form(k, om[k]))) - known[k][0]) for k in use)
        for k in TARGETS:
            lam, w = (float(sum(c * b for c, b in zip(x, form(k, om[k])))) for x in fits)
            rows.append([name, str(k), f"{lam:.5f}", f"{w:.5f}", f"{miss:.1e}"])
        zero = next((k for k in range(16, 51) if sum(c * b for c, b in zip(fits[0], form(k, om[k]))) < 0), None)
        rows.append([name, "first_negative", "" if zero is None else str(zero), "", ""])
    return rows


def write(path, head, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)


def forecast():
    rows = forecast_rows()
    head = ["form", "solution", "lam", "freq", "largest_miss_on_6_to_15"]
    if "check" in OPT:
        with open(FORECAST, newline="") as f:
            old = list(csv.reader(f))
        ok = old == [head] + rows
        say("PASS" if ok else "FAIL", "forecast against", os.path.relpath(FORECAST, ROOT))
        return 0 if ok else 1
    write(FORECAST, head, rows)
    for r in rows:
        say(*r)
    return 0


def secant(logdet, z, cap=0.003, tol=1e-9, most=30):
    """a root of exp(logdet(z)) near z by the secant method: (root, last step, determinants).  It stops at a step below tol, or, below 1e-6, at the first step that
    is no smaller than the smallest before it (the floor of the determinant's rounding).  logdet may be known only modulo 2 pi i"""
    a, b = z, z + 1e-4
    la, lb = logdet(a), logdet(b)
    best = size = 1.0
    for it in range(most):
        step = (b - a) / (1 - cmath.exp(la - lb))
        size = abs(step)
        if size > cap:
            step *= cap / size
        a, la, b = b, lb, b - step
        lb = logdet(b)
        if size < tol or (best < 1e-6 and size >= best):
            break
        best = min(best, size)
    return b, size, it + 3


def solve(path):
    import mode_field_dd as mfd
    t0 = time.time()
    k, J, M = int(OPT["solution"]), int(OPT["J"]), int(OPT["M"])
    scales = [float(OPT.get("tj", 1.0)), float(OPT.get("tj_check", 0.93))]
    S = mfd.FieldDD(path, J, M, cache=OPT.get("cache"), factor_kind="dd")
    say(f"block ({J}, {M}), order {S.N}, omega {S.omega!r}, arrays in {time.time() - t0:.0f} s")
    pair = lambda text: complex(*(float(v) for v in text.split(",")))
    wanted = [("pair1", pair(OPT["start"]), scales), ("zero", 0.002 + 0.001j, scales[:1])]      # lam = 0 is exact: how far off it comes out is the block's own error
    if "pair2" in OPT:
        wanted.append(("pair2", pair(OPT["pair2"]), scales[:1]))
    runs = []
    for name, z, tjs in wanted:
        for tj in [s for s in tjs if s]:
            t = time.time()
            z, step, used = secant(lambda w: S.logdet(w, tj, MUT), z)
            lam, freq = repr(z.real), repr(z.imag)
            runs.append(dict(root=name, tj=tj, lam=lam, freq=freq, last_step=step, determinants=used, seconds=time.time() - t))
            say(f"{name} tj {tj}: lam {z.real:.12f} freq {z.imag:.12f}, step {step:.1e}, {used} determinants, {time.time() - t:.0f} s")
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)
    ok = all(r["last_step"] < 1e-6 for r in runs) and all(math.hypot(float(r["lam"]), float(r["freq"])) < 1e-4 for r in runs if r["root"] == "zero")
    res = dict(solution=k, state=os.path.basename(path), state_sha256=S.sha, J=J, M=M, omega=S.omega, a=S.a, bits=S.S.prec, radius=S.S.radius,
               start=OPT["start"], start_pair2=OPT.get("pair2"), mutate=MUT, runs=runs, seconds=time.time() - t0, peak_gb=rss, ok=ok)
    stem = f"n{k}_{os.path.splitext(res['state'])[0]}_J{J}_M{M}" + "".join("_" + v for v in (OPT.get("tag", ""), MUT) if v)
    os.makedirs(OPT["out"], exist_ok=True)
    with open(os.path.join(OPT["out"], stem + ".json"), "w") as f:
        json.dump(res, f, indent=1)
    say(("PASS " if ok else "FAIL ") + stem + f", {res['seconds']:.0f} s, {rss:.2f} GB")
    return 0 if ok else 1


FIELD = {}


def open_field(path, J, M, cache):
    import mode_field_dd as mfd
    FIELD["S"] = mfd.FieldDD(path, J, M, cache=cache, factor_kind="dd")


def refine(job):
    start, tj = job
    try:
        z, step, _ = secant(lambda w: FIELD["S"].logdet(w, tj), start, cap=0.05, most=40)
    except ZeroDivisionError:
        return start, start, 1.0
    return start, z, step


def roots(path):
    """every root right of --line and within --top omega of the real axis, from the starts of a forecast: the list mode_field_dd.py walk counts against"""
    import multiprocessing as mp
    import mode_field as mf
    import mode_field_dd as mfd
    t0 = time.time()
    J, M, procs = int(OPT["J"]), int(OPT["M"]), int(OPT.get("procs", 1))
    tj, tc = float(OPT.get("tj", 1.0)), float(OPT.get("tj_check", 0.93))
    line, top = float(OPT.get("line", 0.003)), float(OPT.get("top", 1.0716))
    S = mfd.FieldDD(path, J, M, cache=OPT.get("cache"), factor_kind="dd")
    jobs = []
    for z in sorted(mf.starts(OPT["start"], S.omega, top, line), key=lambda z: (-z.real, z.imag)):
        if z.imag > -1e-9 and not any(abs(z - w) < 0.05 for w, _ in jobs):
            jobs.append((z, tj))
    say(f"block ({J}, {M}), omega {S.omega!r}, {len(jobs)} starts, {procs} processes")
    found = []
    with mp.get_context("spawn").Pool(procs, initializer=open_field, initargs=(path, J, M, OPT.get("cache"))) as pool:
        for start, z, step in pool.imap(refine, jobs):
            new = step < 1e-6 and z.real > line and abs(z.imag) <= top * S.omega and not any(abs(z - w) < 1e-4 or abs(z.conjugate() - w) < 1e-4 for w, _ in found)
            say(f"start {start:.4f}: {z.real:+.9f} {z.imag:+.9f}i, step {step:.1e}" + ("" if new else ", not added"))
            if new:
                found.append((z, step))
    found += [(z.conjugate(), step) for z, step in found if z.imag > 1e-4]
    res = dict(state=os.path.basename(path), state_sha256=S.sha, J=J, M=M, tj=tj, tj_check=tc, line=line, top=top, right=mf.row_sum(S, tj) + 1, omega=S.omega,
               mutate="", start=os.path.basename(OPT["start"]), eigen=[dict(re=z.real, im=z.imag, step=step) for z, step in found], seconds=time.time() - t0)
    os.makedirs(OPT["out"], exist_ok=True)
    with open(os.path.join(OPT["out"], f"roots_J{J}_M{M}.json"), "w") as f:
        json.dump(res, f, indent=1)
    say(f"{len(found)} roots, {time.time() - t0:.0f} s")
    return 0


def second_stored():
    """{solution: (lam, w)} of the second slowest growing pair"""
    first, out = stored(), {}
    for r in table("solver", "inner_conv", "data", "mode_field.csv"):
        k, lam, w = int(r["solution"]), float(r["rate_re"]) - 2, float(r["rate_im"])
        if r["role"] == "spherical" and lam > first.get(k, (0, 0))[0] + 1e-3 and w > 1e-3 and (k not in out or lam < out[k][0]):
            out[k] = (lam, w)
    for r in table("solver", "newmath", "chain_high.csv"):
        if r["pair"] == "2":
            out[int(r["solution"])] = (float(r["rate"]) - 2, float(r["swing"]))
    return out


def records(folders):
    """the solve records of the folders that passed and were not mutated"""
    out = []
    for folder in folders:
        for name in sorted(os.listdir(folder)):
            if name.endswith(".json"):
                with open(os.path.join(folder, name)) as f:
                    r = json.load(f)
                if "runs" in r and r["ok"] and not r["mutate"]:
                    out.append(r)
    return sorted(out, key=lambda r: (r["solution"], r["M"], r["J"], r["state"]))


def runs_rows(found):
    return [[r["solution"], r["state"], r["state_sha256"][:16], r["J"], r["M"], r["bits"], x.get("root", "pair1"), x["tj"], x["lam"], x["freq"], f"{x['last_step']:.1e}"]
            for r in found for x in r["runs"]]


def table_rows(found):
    """one row a solution: the finest block's pair (most harmonics, then most powers), and the spread of all blocks and scalings about it"""
    om, first, second = omegas(), stored(), second_stored()
    rows = []
    for k in sorted(set(first) | {r["solution"] for r in found}):
        mine = [r for r in found if r["solution"] == k]
        have = first.get(k)
        old = [f"{have[0]:.9f}", f"{have[1]:.9f}"] if have else ["", ""]
        if not mine:
            two = second.get(k)
            rows.append([k, f"{om[k]:.6f}", "stored", old[0], "", old[1], "", "", f"{two[0]:.6f}" if two else "", f"{two[1]:.6f}" if two else "", *old, ""])
            continue
        best = max(mine, key=lambda r: (r["M"], r["J"]))
        of = lambda r, name: [x for x in r["runs"] if x.get("root", "pair1") == name]
        lam, w = float(of(best, "pair1")[0]["lam"]), float(of(best, "pair1")[0]["freq"])
        every = [x for r in mine for x in of(r, "pair1")]
        zero = max((math.hypot(float(x["lam"]), float(x["freq"])) for r in mine for x in of(r, "zero")), default=None)
        two = [x for r in sorted(mine, key=lambda r: (r["M"], r["J"])) for x in of(r, "pair2")]
        rows.append([k, f"{om[k]:.6f}", "solved", f"{lam:.9f}", f"{max(abs(float(x['lam']) - lam) for x in every):.1e}", f"{w:.9f}",
                     f"{max(abs(float(x['freq']) - w) for x in every):.1e}", "" if zero is None else f"{zero:.1e}",
                     f"{float(two[-1]['lam']):.6f}" if two else "", f"{float(two[-1]['freq']):.6f}" if two else "", *old,
                     "+".join(f"{r['J']}x{r['M']}" for r in mine)])
    return rows


def limit_rows(rows):
    """parabolas in 1/omega and in 1/k through the solved solutions, carried to infinity: a spread over fit choices"""
    import la
    got = {int(r[0]): (float(r[3]), float(r[5]), float(r[8]), float(r[9]), float(r[1])) for r in rows if r[2] == "solved" and r[8]}
    out = []
    for name, u in (("omega", lambda k, w: 1 / w), ("solution", lambda k, w: 1 / k)):
        for start in (16, 20):
            use = [k for k in sorted(got) if k >= start]
            for degree in (1, 2):
                if len(use) < degree + 3:
                    continue
                design = [[u(k, got[k][4]) ** p for p in range(degree + 1)] for k in use]
                for i, what in enumerate(("lam", "freq", "pair2_lam", "pair2_freq")):
                    x = la.lstsq(design, [got[k][i] for k in use], cov=False).x
                    miss = max(abs(sum(c * d for c, d in zip(x, row)) - got[k][i]) for row, k in zip(design, use))
                    out.append([what, name, str(degree), str(start), str(len(use)), f"{float(x[0]):.4f}", f"{miss:.1e}"])
    return out


def count_rows(folders):
    """one row a winding count: the walk's count beside the roots listed, and how many of the listed rates lie in one period, -omega < Im <= omega; a second
    copy of a rate, 2 i omega away, is then left out.  A pair grows when its rate is above 1e-4, which leaves out the exact roots"""
    lists, walks = {}, []
    for folder in folders:
        for name in sorted(os.listdir(folder)):
            if not name.endswith(".json"):
                continue
            with open(os.path.join(folder, name)) as f:
                r = json.load(f)
            if name.startswith("roots_"):
                lists[r["state_sha256"], r["J"], r["M"]] = r
            elif name.startswith("walk_") and name.endswith("_summary.json") and not r["mutate"]:
                walks.append(r)
    if MUT == "state":
        for w in walks[:1]:
            w["count"] += 1
    out = []
    for w in walks:
        have = lists[w["state_sha256"], w["J"], w["M"]]
        k, om = int(re.match(r"n(\d+)_", have["state"]).group(1)), have["omega"]
        right = [complex(e["re"], e["im"]) for e in have["eigen"] if e["re"] >= w["line"] and abs(e["im"]) <= have["top"] * om]
        period = [z for z in right if -om + 1e-6 < z.imag <= om + 1e-6]
        out.append([k, w["J"], w["M"], f"{w['line']:g}", w["count"], len(right), len(period), f"{sum(z.real > 1e-4 for z in period) / 2:g}", k - 1,
                    "yes" if w["ok"] and w["count"] == len(right) else "no"])
    return sorted(out)


def read_rows(path):
    with open(path, newline="") as f:
        return list(csv.reader(f))


def tables(folders):
    found = records(folders)
    if MUT == "state":
        found[-1]["runs"][0]["lam"] = str(Decimal(found[-1]["runs"][0]["lam"]) + Decimal("0.001"))
    runs = (os.path.join(HERE, "low_pair_runs.csv"), ["solution", "state", "state_sha256", "J", "M", "bits", "root", "tj", "lam", "freq", "last_step"],
            runs_rows(found))
    rows = table_rows(found)
    main_ = (os.path.join(HERE, "low_pair.csv"), ["solution", "omega", "source", "lam", "lam_spread", "freq", "freq_spread", "zero_root", "pair2_lam", "pair2_freq",
                                                  "stored_lam", "stored_freq", "blocks"], rows)
    limit = (os.path.join(HERE, "low_pair_limit.csv"), ["quantity", "in_one_over", "degree", "from_solution", "points", "at_infinity", "largest_miss"],
             limit_rows(rows))
    count = (os.path.join(HERE, "low_pair_count.csv"), ["solution", "J", "M", "line", "winding_count", "roots_listed", "rates_in_one_period", "growing_pairs",
                                                        "solution_less_1", "list_whole"], count_rows(folders))
    every = (runs, main_, limit, count)
    if "check" in OPT:
        bad = [os.path.basename(p) for p, head, body in every if read_rows(p) != [head] + [[str(v) for v in r] for r in body]]
        say("FAIL " + ", ".join(bad) if bad else "PASS the four tables")
        return 1 if bad else 0
    for path, head, body in every:
        write(path, head, body)
    for r in [main_[1]] + rows + [limit[1]] + limit[2] + [count[1]] + count[2]:
        say(*r)
    return 0


def figure(rows):
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    import data_graphs as G
    for r in rows:
        r["solution"] = int(r["solution"])
    if MUT == "state":
        rows[-1]["lam"] = str(float(rows[-1]["lam"]) + 0.01)
    svg = G.Svg(860)
    top = max(r["solution"] for r in rows)
    last = max((r for r in rows if float(r["lam"]) > 0), key=lambda r: r["solution"])
    below = [r for r in rows if float(r["lam"]) < 0]
    first = min(below, key=lambda r: r["solution"]) if below else None

    def panel(y0, h, field, span, ylabel, fmt):
        xm, ym = G.axes(svg, 88, y0, 700, h, (0, top + 2), span, "solution", ylabel, xfmt=lambda v: f"{v:g}", yfmt=fmt)
        for r in rows:
            if not r[field]:
                continue
            new = r["source"] == "solved"
            G.marker(svg, "circle", xm(r["solution"]), ym(float(r[field])), G.SERIES[1 if new else 0],
                     f"solution {r['solution']}: {float(r[field]):.6f}" + (" (solved here)" if new else " (stored)"))
        return xm, ym

    def key(y):
        for i, (c, text) in enumerate(((0, "stored values"), (1, "solved here, in double-double"))):
            G.marker(svg, "circle", 100 + 190 * i, y, G.SERIES[c], text)
            svg.text(112 + 190 * i, y + 4, text, size=12)

    title = (f"The slowest pair of a test field stops growing after solution {last['solution']}" if first else
             f"The slowest pair of a test field still grows at solution {top}")
    y0 = G.caption(svg, 16, 26, title, "Growth rate of the slowest pair. Above the line at zero it grows; below it, it dies out.") + 34
    key(y0 - 18)
    lams = [float(r["lam"]) for r in rows]
    xm, ym = panel(y0, 320, "lam", (min(-0.05, min(lams) - 0.01), max(lams) + 0.02), "growth rate", lambda v: f"{v:g}")
    svg.line(88, ym(0), 788, ym(0), G.INK, 1)
    if first:
        G.callout(svg, xm(first["solution"]), ym(float(first["lam"])), f"solution {first['solution']}: {float(first['lam']):+.4f}", dx=10, dy=34)
    y1 = G.caption(svg, 16, y0 + 320 + 70, "How fast it swings", "Frequency of the same pair. It falls slowly; the solution's own frequency is "
                   f"{min(float(r['omega']) for r in rows):.0f} to {max(float(r['omega']) for r in rows):.0f}.") + 14
    ws = [float(r["freq"]) for r in rows]
    panel(y1, 220, "freq", (1.0, max(ws) + 0.02), "frequency", lambda v: f"{v:g}")
    y2 = G.caption(svg, 16, y1 + 220 + 70, "The next pair stays far from zero", "Growth rate of the second slowest pair, on the same solutions.") + 14
    twos = [float(r["pair2_lam"]) for r in rows if r["pair2_lam"]]
    xm, ym = panel(y2, 220, "pair2_lam", (0, max(twos) + 0.05), "growth rate", lambda v: f"{v:g}")
    h = G.footnote(svg, ["Infinite D; solver/newmath/low_pair.csv"], None, [], y2 + 220 + 56, "https://github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(h)


def plot():
    path = os.path.join(HERE, "low_pair.svg")
    with open(os.path.join(HERE, "low_pair.csv"), newline="") as f:
        rows = list(csv.DictReader(f))
    text = figure(rows)
    if "check" in OPT:
        with open(path) as f:
            ok = f.read() == text
        say("PASS" if ok else "FAIL", "figure against low_pair.csv")
        return 0 if ok else 1
    with open(path, "w") as f:
        f.write(text)
    for r in rows:
        say(r["solution"], r["source"], r["lam"], r["freq"], r["pair2_lam"])
    return 0


def main():
    if ARGS[:1] == ["forecast"]:
        return forecast()
    if ARGS[:1] == ["solve"]:
        return solve(ARGS[1])
    if ARGS[:1] == ["roots"]:
        return roots(ARGS[1])
    if ARGS[:1] == ["table"]:
        return tables(ARGS[1:])
    if ARGS[:1] == ["plot"]:
        return plot()
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
