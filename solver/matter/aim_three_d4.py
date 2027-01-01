#!/usr/bin/env python3
"""aim_three_d4.py: where a collapse goes that starts next to solution 3 at D = 4, strength and aim tuned together (#1331;
notes/AIM_THREE_D4.md).  The collapse, the aim and the bisection are aim_tune.py's with aim_tune_d4.py's constants.  This file makes the
state of solution 3 in a frame wide enough for its past light cone.

    aim_three_d4.py refs --in=SOL --refs12=FILE --out=FILE --w=W [--J=480] [--Jstate=800] [--sol=3] [--modes=32] [--procs=5]
                        [--mutate=period|rates]
                        (the state of solution 3 at a zero, its fastest growing modes, stored beside solutions 1 and 2 of --refs12;
                        exit 1 unless the period and those modes' rates are the flow program's; --sol=1 is the planted test)
    aim_three_d4.py table --refs=FILE --dir=DIR,... [--out=data]
                        (data/aim_three_d4_runs.csv, data/aim_three_d4_zeros.csv and data/aim_three_d4_refs.csv from the border
                        runs; the stored ones with --refs=RAW/refs/refs_w3_J480.npz --dir=RAW/runs, RAW the folder
                        I1331-aim3d4-surface of choptuik-large-d-raw2)
    aim_three_d4.py check [--data=data] [--mutate=known|rate|swap|margin|false]    (exit 1 on a missed bar)
    aim_three_d4.py border --refs=FILE --name=NAME --out=DIR --sol=S --mode=M --eps=E --J=J --cut=C [--live=K] [...]
                        (as aim_tune_d4.py border; --live makes the domain between zeros K times as wide again)

SOL is the folder I1326-flow-low-mm5/sol of the raw data.  --w widens the domain the method cuts to by that factor (--cut = 0.55 W in
border): at w = 1 solution 3's domain is a fraction of its past light cone, which fixes its end point.

The state.  The stored slice five before a zero of the central d phi/dr is evolved to the zero on J 800.  Its data reach LEAD_MARGIN
cone radii, since a tuned run's own end point can lie past solution 3's: the series at the cone gives them to SERIES_TO, and past it a
rational approximant of the values below (approximants of the values up to 1.3 and up to 1.4 differ by 3e-6 at 3 cone radii).  Delta is
read from that zero and the next, in a run whose data reach SERIES_TO.  The modes are those of the half-period map at that state, brought to J.
"""
import csv
import json
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np                      # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE]
import aim_tune_d4 as D4                # noqa: E402

A = D4.A
D4.DELTA[3] = 11.324972345442           # solver/newmath/flow_period.csv, solution 3 at D 4
D4.FILES[3] = "s3_4_G3.txt"
LEAD_MARGIN = {1: 1.4, 2: 2.8, 3: 2.8}   # the slice's data in cone radii
SERIES_TO = 1.4                          # past this the slice is continued by a rational approximant
FD_STEP = {1: 1e-7, 2: 1e-9, 3: 1e-10}   # of the central differences
RESOLVED = {1: 1, 2: 3, 3: 3}            # growing modes above the derivative's noise
RATES_CSV = os.path.join(HERE, "..", "newmath", "growth_flow.csv")


def flow_rates(sol):
    """the growing rates of solution sol at D 4 from the flow program, fastest first (the gauge values 0 and rates under 0.5 left out)"""
    with open(RATES_CSV, encoding="utf-8") as h:
        rows = [v for v in csv.DictReader(h) if v["solution"] == str(sol) and v["D"] == "4"]
    return sorted((float(v["rate"]) for v in rows if float(v["rate"]) > 0.5), reverse=True)


def widen(w):
    """set the frame and the live domain to w times aim_tune_d4.py's (also in a fresh worker process)"""
    D4.setup()
    D4.FRAME, D4.LIVE = 20.0 * w, 24.0 * w


def evolved(folder, sol, J, margin=None):
    """the slice five before a zero, evolved on J to its first two zeros.  Returns the flow, the state at the first on all of the
    domain left there, the part frame() keeps, and Delta from the two domains"""
    f = A._flow(J)
    D4.FAR = SERIES_TO
    F = D4.data(folder, sol, f, margin or LEAD_MARGIN[sol], D4.before_zero(folder, sol, 5))
    one = A.evolve(f, F, A.CUT, stop_at=1, cutting=False)
    two = A.evolve(f, F, A.CUT, stop_at=2, always=True)
    if one["why"] != "zeros" or two["why"] != "zeros":
        raise SystemExit(f"solution {sol}: the slice's run ended in {one['why']} and {two['why']}")
    S = one["zeros"][0]["S"]
    lam = D4.frame(f, A.CUT, S, 0.0, 0.0)
    if not lam <= 1:
        raise SystemExit(f"solution {sol}: the frame is {lam:.3f} of the domain left at the zero: take a smaller --w")
    z = two["zeros"]
    return f, S - S[0], lam, -2 * np.log(z[1]["dom"] / z[0]["dom"])


def jacobian(J, C, S, ex, modes, h):
    """P DM B of the half-period map by central differences, P the least-squares projection on `modes` smooth functions B.  The map's
    own noise is about 1e-8, so h is chosen for h times the fastest factor (1e2 for solution 1, 4e7 for solution 3) to lie between
    1e-5 and 4e-3: factors under about 300 of solution 3 are lost in the noise.  The complex step of aim_tune.py is exact and costs 20
    times more."""
    B, P = A.basis(A._flow(J), modes)
    jobs = [(J, C, S + sign * h * B[:, k]) for k in range(modes) for sign in (1, -1)]
    out = [M for M, _ in ex.map(A.half_map, jobs)]
    return P @ np.array([(a - b) / (2 * h) for a, b in zip(out[::2], out[1::2])]).T


def refs(kw):
    """solution sol's state at a zero, its growing modes and their rates, added to the file of solutions 1 and 2"""
    from concurrent.futures import ProcessPoolExecutor
    J, sol, w, modes = int(kw.get("J", 480)), int(kw.get("sol", 3)), float(kw["w"]), int(kw.get("modes", 32))
    widen(w)
    C = A.CUT
    fine, uncut, keep, D = evolved(kw["in"], sol, int(kw.get("Jstate", 800)))
    f = A._flow(J)
    to = D4.OS.bary(fine.x, fine.bw, f.x)
    wide = to @ uncut                                   # on all of the domain left at the zero, 1 / keep frames
    S = D4.OS.bary(fine.x, fine.bw, keep * f.x) @ uncut     # the frame
    with ProcessPoolExecutor(int(kw.get("procs", 5)), initializer=widen, initargs=(w,)) as ex:
        jac = jacobian(J, C, S, ex, modes, FD_STEP[sol])
    period = D4.DELTA[sol] * (1.001 if kw.get("mutate") == "period" else 1)
    if LEAD_MARGIN[sol] > SERIES_TO:    # Delta from the data of the cone alone: the wider grid resolves the next zero less well
        D = evolved(kw["in"], sol, int(kw.get("Jstate", 800)), SERIES_TO)[3]
    gap = A.evolve(f, S, C, stop_at=1, always=True)["zeros"][0]["gap"]
    x = A.cone_x(f, S, C)
    ev, v = np.linalg.eig(jac)
    order = np.argsort(-np.abs(ev))
    ev, v = ev[order], v[:, order]
    n = RESOLVED[sol]
    want = flow_rates(sol) if sol > 1 else list(D4.RT_RATES[1])
    if kw.get("mutate") == "rates":
        want = [r * 1.02 for r in want]
    got = [2 * np.log(abs(e)) / D4.DELTA[sol] for e in ev[:len(want)]]
    print(f"solution {sol}, J {J}, w {w:g}: past light cone at x {x:.4f} (domain {1 / x:.3f} cone radii), data to {1 / keep:.3f} domains, "
          f"Delta from two zeros {D:.5f} against {period:.5f} ({D - period:+.1e}), largest phi {np.abs(S).max():.4f}")
    print("  rates " + " ".join(f"{r:.5f}" for r in got) + " | flow program " + " ".join(f"{r:.5f}" for r in want))
    off = max(abs(a / b - 1) for a, b in zip(got[:n], want[:n]))
    ok = abs(D - period) < 1e-3 and off < 0.01 and np.abs(ev[:n].imag).max() == 0
    print(f"{'pass' if ok else 'FAIL'}  solution {sol}: Delta within 1e-3 of the stored ({abs(D - period):.1e}) and the {n} fastest rates "
          f"real and within 1 % of the flow program's (largest difference {off:.2%})")
    with np.load(kw["refs12"]) as old:
        out = {k: old[k] for k in old.files}
    full = A.basis(f, modes)[0] @ v[:, :n]
    vectors = np.array([(full[:, i] / full[np.abs(full[:, i]).argmax(), i]).real for i in range(n)])
    if int(out["J"]) != J:      # the file holds one grid: bring solutions 1 and 2 to this one
        g = A._flow(int(out["J"]))
        move = D4.OS.bary(g.x, g.bw, f.x)
        for k in (1, 2):
            if f"S{k}" in out:
                for name in (f"S{k}", f"wide{k}"):
                    out[name] = move @ out[name]
                out[f"v{k}"] = out[f"v{k}"] @ move.T
        out["J"] = J
    out.update({f"S{sol}": S, f"C{sol}": keep / gap, f"x{sol}": x, f"D{sol}": D, f"mu{sol}": ev[:12], f"v{sol}": vectors,
                f"vec{sol}": v, f"w{sol}": w, f"keep{sol}": keep, f"wide{sol}": wide})
    os.makedirs(os.path.dirname(os.path.abspath(kw["out"])), exist_ok=True)
    np.savez(kw["out"], **out)
    return 0 if ok else 1


def distance(R, k, S):
    """a zero's state against solution k, inside the past light cone, relative to the largest phi of solution k: the state is read at the
    domain that frame() would cut for it at solution k's width.  nan when the run's domain does not reach the cone."""
    D4.FRAME = 20.0 * float(R[f"w{k}"]) if f"w{k}" in R else 20.0
    g, Sk, xr = A._flow(len(S) - 1), R[f"S{k}"], float(R[f"x{k}"])
    gr = A._flow(len(Sk) - 1)
    m = D4.frame(g, 0.0, S, 0.0, 0.0)
    inside = gr.x <= xr
    if not m * xr <= 1:
        return np.nan
    return float(np.abs(D4.OS.bary(g.x, g.bw, m * gr.x[inside]) @ S - Sk[inside]).max() / np.abs(Sk).max())


def read_rows(data, stem):
    with open(os.path.join(data, f"aim_three_d4_{stem}.csv"), encoding="utf-8") as h:
        return list(csv.DictReader(h))


def write_csv(path, rows):
    with open(path, "w", encoding="utf-8", newline="\n") as h:
        h.write("\n".join(rows) + "\n")
    print(f"{os.path.basename(path)}: {len(rows) - 1} rows")


def table(kw):
    """aim_three_d4_runs.csv (one row per border), aim_three_d4_zeros.csv (every zero of both ends, with its distance to solutions 1, 2
    and 3) and aim_three_d4_refs.csv (the modes of the three reference states) from the border runs in the folders of --dir"""
    D4.setup()
    R = dict(np.load(kw["refs"]))
    out = kw.get("out", os.path.join(HERE, "data"))
    os.makedirs(out, exist_ok=True)
    zr = ["run,end,zero,u,gap_ratio,peak,dist_solution1,dist_solution2,dist_solution3,lo_hi_difference,change_from_last_zero"]
    ru = ["run,sol,mode,eps,J,dd,cut,live,margin,aim,p_lo,p_hi,why_lo,why_hi,mu_max_lo,mu_max_hi,zeros_lo,zeros_hi,zeros_shared,"
          "difference_of_center_field,seconds,held,first_on_solution1,parting,parting_steps,parted,nearest_solution2,at_zero"]
    for root in kw["dir"].split(","):
        for name in sorted(os.listdir(root)):
            path = os.path.join(root, name, "border.json")
            if not os.path.exists(path):
                continue
            with open(path, encoding="utf-8") as h:
                j = json.load(h)
            head = (f"{name},{j['sol']},{j['mode']},{j['eps']},{j['J']},{int(j.get('dd', False))},{j['cut']},{j.get('live', 1):g},{j['margin']},"
                    f"{j['aim'] or ''}")
            if "failed" in j:
                ru.append(f"{head},,,{j['failed']}" + "," * 15)
                continue
            E = {t: A.load_end(root, name, t) for t in ("lo", "hi")}
            shared = j["bracket"][-1]["shared"]
            top = {v["p"]: v["top"] for v in j["steps"]}
            a, b = E["lo"]["record"], E["hi"]["record"]
            u = a[:, 0][a[:, 0] <= b[-1, 0]]
            center = np.abs(a[: len(u), 1] - np.interp(u, b[:, 0], b[:, 1])).max()
            ru.append(f"{head},{j['lo']},{j['hi']},{E['lo']['why']},{E['hi']['why']},{top[j['lo']]:.4f},{top[j['hi']]:.4f},"
                      f"{len(E['lo']['u'])},{len(E['hi']['u'])},{shared},{center:.3e},{j['seconds']:.0f}")
            for t, e in E.items():
                other = E["hi" if t == "lo" else "lo"]
                for i in range(len(e["u"])):
                    d = [distance(R, k, e["S"][i]) for k in (1, 2, 3)]
                    diff = np.abs(e["S"][i] - other["S"][i]).max() if i < len(other["u"]) else np.nan
                    change = np.abs(e["S"][i] - e["S"][i - 1]).max() if i else np.nan
                    ratio = f"{e['gap'][i] / e['gap'][i - 1]:.6f}" if i else ""
                    zr.append(f"{name},{t},{i + 1},{e['u'][i]:.12f},{ratio},{e['peak'][i]:.6f},{d[0]:.6e},{d[1]:.6e},{d[2]:.6e},"
                              f"{diff:.3e},{change:.4e}")
    read = list(csv.DictReader(zr))
    names = ru[0].split(",")
    for i in range(1, len(ru)):
        r = dict(zip(names, ru[i].split(",")))
        if not r["zeros_shared"]:
            continue
        p = path_of(r, read)
        ru[i] += f",{p['held']},{p['first']},{p['step']:.2f},{len(p['steps'])},{int(p['parted'])},{p['d2'][0]:.4f},{p['d2'][1]}"
    rf = ["solution,J,width,Delta,mode,factor_re,factor_im,rate,flow_rate,dist_to_solution1,dist_to_solution2"]
    for k in (1, 2, 3):
        D = float(R[f"D{k}"])
        apart = ["" if j == k else f"{distance(R, j, R[f'S{k}']):.4f}" for j in (1, 2)]
        want = flow_rates(k) if k > 1 else list(D4.RT_RATES[1])
        for i, e in enumerate(R[f"mu{k}"][:len(want)]):
            rf.append(f"{k},{int(R['J'])},{float(R[f'w{k}']) if f'w{k}' in R else 1.0:g},{D:.9f},{i + 1},{e.real:.6e},{e.imag:.6e},"
                      f"{2 * np.log(abs(e)) / D4.DELTA[k]:.6f},{want[i]:.6f},{apart[0]},{apart[1]}")
    for stem, rows in (("runs", ru), ("zeros", zr), ("refs", rf)):
        write_csv(os.path.join(out, f"aim_three_d4_{stem}.csv"), rows)
    return 0


ON1 = 0.05                                 # a zero is on solution 1 within this distance and NEAR_Q in the gap ratio
NEAR2 = 0.1                                # and passes solution 2 within this distance, nearer to it than to solution 3
# a difference of the two ends under this is round-off: in float64 it falls as often as it grows below 3e-9
FLOOR = {"0": 1e-8, "1": 1e-12}            # by the run's dd column


def factor(k):
    """the factor by which solution k's fastest mode grows per half period"""
    return float(np.exp(flow_rates(k)[0] * D4.DELTA[k] / 2)) if k > 1 else float(np.exp(D4.RT_RATES[1][0] * D4.DELTA[1] / 2))


def path_of(r, zeros):
    """one border, from the zeros both ends share: how long each end holds solution 1, the first zero there, the closest approach to
    solution 2 before it, and the median step of the difference between the ends while on solution 1"""
    q1 = np.exp(-D4.DELTA[1] / 2)
    n = int(r["zeros_shared"] or 0)
    z = {t: [v for v in zeros if v["run"] == r["run"] and v["end"] == t] for t in ("lo", "hi")}

    def on(v):
        return float(v["dist_solution1"]) < ON1 and v["gap_ratio"] != "" and abs(float(v["gap_ratio"]) - q1) < A.NEAR_Q
    held = min(A.longest([on(v) for v in z[t][:n]])[0] for t in z)
    first = next((i for i, v in enumerate(z["lo"][:n]) if on(v)), n)
    before = [(float(v["dist_solution2"]), int(v["zero"])) for v in z["lo"][:first]
              if float(v["dist_solution2"]) < float(v["dist_solution3"]) or np.isnan(float(v["dist_solution3"]))]
    before = [v for v in before if not np.isnan(v[0])]
    d = [float(v["lo_hi_difference"]) for v in z["lo"]]
    steps = [d[i] / d[i - 1] for i in range(1, len(d)) if on(z["lo"][i]) and FLOOR[r["dd"]] < d[i - 1] and d[i] < 1e-2]
    parted = max([v for v in d if not np.isnan(v)] + [float(r["difference_of_center_field"] or 0)]) >= 1e-2
    return dict(shared=n, held=held, first=first + 1 if first < n else 0, d2=min(before) if before else (np.nan, 0), steps=steps,
                step=float(np.median(steps)) if steps else np.nan, parted=bool(parted))


def check(kw):
    """exit 1 on a missed bar.  --mutate=known adds 1e-4 to the strength of the starts on solution 1; --mutate=rate takes solution
    1's growing rate 10 % high; --mutate=swap reads the distances to solutions 1 and 2 exchanged; --mutate=margin moves the p* of the
    margin-1.75 runs by 1 %; --mutate=false judges the searches whose ends never part as borders.  A bracket whose ends never
    part is where the domain closes, and no border.  A grid and width are judged only if solution 1 itself passes on them.  Each
    start needs one border that holds solution 1 and parts at its rate; every border judged must stay away from solution 2."""
    data, mutate = kw.get("data", os.path.join(HERE, "data")), kw.get("mutate", "")
    runs, zeros = read_rows(data, "runs"), read_rows(data, "zeros")
    if mutate == "swap":
        for v in zeros:
            v["dist_solution1"], v["dist_solution2"] = v["dist_solution2"], v["dist_solution1"]
    grow = factor(1) * (1.1 if mutate == "rate" else 1)
    bad = []

    def bar(ok, text):
        print(("pass  " if ok else "FAIL  ") + text)
        if not ok:
            bad.append(text)
    P = {r["run"]: path_of(r, zeros) for r in runs if r["zeros_shared"]}
    # the known case: solution 1 itself and next to it, on each grid and width.  A grid and width on which it does not hold and part
    # at its rate judges nothing.
    settings = {}
    known = [r for r in runs if r["sol"] == "1" and r["run"] in P and float(r["cut"]) > 1 and int(r["J"]) >= 240]
    print(f"      known-case searches whose ends never part, no borders: "
          f"{' '.join(r['run'] for r in known if not P[r['run']]['parted']) or 'none'}")
    for r in [r for r in known if P[r["run"]]["parted"] or mutate == "false"]:
        p = P[r["run"]]
        strength = float(r["p_lo"]) + (1e-4 if mutate == "known" else 0)
        ok = p["held"] >= 3 and abs(p["step"] / grow - 1) < 0.05 and (float(r["eps"]) != 0 or abs(strength) < 3e-5)
        settings.setdefault((r["J"], r["cut"]), []).append(ok)
        print(f"      {r['run']}: p* {strength:.2e}, solution 1 held for {p['held']} zeros, the ends part by {p['step']:.2f} per half "
              f"period ({p['step'] / grow - 1:+.2%}): {'passes' if ok else 'does not pass'}")
    good = {k for k, v in settings.items() if all(v)}
    bar(len(good) >= 3, f"the known case passes on {len(good)} of {len(settings)} grids and widths: "
        + ", ".join(f"J {j} w {float(c) / 0.55:g}" for j, c in sorted(good)) + " (bar 3)")
    mine = [r for r in runs if r["sol"] == "3"]
    none = [r["run"] for r in mine if r["run"] not in P]
    flat = [r["run"] for r in mine if r["run"] in P and not P[r["run"]]["parted"]]
    borders = [r for r in mine if r["run"] in P and (P[r["run"]]["parted"] or mutate == "false")]
    judged = [r for r in borders if (r["J"], r["cut"]) in good]
    print(f"      borders on grids and widths the known case does not pass, not judged: "
          f"{' '.join(r['run'] for r in borders if (r['J'], r['cut']) not in good) or 'none'}")
    print(f"      {len(mine)} border searches from solution 3: {len(judged)} borders judged, {len(flat)} whose ends never part "
          f"({' '.join(flat) or 'none'}), {len(none)} with no change of side ({' '.join(none) or 'none'})")
    for r in judged:
        p = P[r["run"]]
        print(f"      {r['run']}: p* {float(r['p_lo']):.9e}, {r['why_lo']}/{r['why_hi']}, ends share {p['shared']} zeros; closest to "
              f"solution 2 before solution 1 {p['d2'][0]:.3f} at zero {p['d2'][1]}; on solution 1 from zero {p['first']} for "
              f"{p['held']} in both ends; parting {p['step']:.2f} per half period over {len(p['steps'])} steps")
    # a start is answered by a border that passes the border test; one that ends before it can be read is listed, not counted
    moved = [r for r in judged if float(r["eps"]) != 0]
    starts = sorted({(r["mode"], r["eps"]) for r in mine if float(r["eps"]) != 0})
    for mode, eps in starts:
        here = [r for r in moved if r["mode"] == mode and r["eps"] == eps]
        passing = [r["run"] for r in here if P[r["run"]]["held"] >= 2 and abs(P[r["run"]]["step"] / grow - 1) < 0.05]
        for r in here:
            p = P[r["run"]]
            print(f"      {r['run']}: holds solution 1 at {p['held']} zeros, parting {p['step'] / grow - 1:+.2%} of {grow:.2f}: "
                  f"{'passes' if r['run'] in passing else 'does not pass'}")
        bar(len(passing) >= 1, f"mode {mode}, eps {float(eps):+g}: {len(passing)} of {len(here)} borders hold solution 1 at 2 zeros "
            f"in both ends and part within 5 % of its rate (bar 1)")
    bar(len(starts) >= 6, f"{len(starts)} starts moved off solution 3 (bar 6)")
    for r in moved:
        p = P[r["run"]]
        bar(not p["d2"][0] < NEAR2, f"{r['run']}: no zero within {NEAR2} of solution 2 before solution 1 (closest {p['d2'][0]:.3f})")

    def pairs(field, one, two, limit, scale):
        """the p* of a start at two values of one setting, everything else the same"""
        rest = [k for k in ("mode", "eps", "J", "margin", "cut", "live", "dd") if k != field]
        other = {tuple(r[k] for k in rest): float(r["p_lo"]) for r in moved if float(r[field]) == two}
        n = 0
        for r in moved:
            key = tuple(r[k] for k in rest)
            if float(r[field]) == one and key in other:
                off = abs(float(r["p_lo"]) / (other[key] * scale) - 1)
                n += 1
                bar(off < limit, f"{r['run']}: p* at {field} {one:g} and {two:g} differ by {off:.1e} (bar {limit:.0e})")
        return n
    n = pairs("margin", 2.5, 1.75, 5e-3, 1.01 if mutate == "margin" else 1)
    bar(n >= 3, f"data margins compared on {n} borders (bar 3)")
    n = pairs("J", 320, 240, 1e-2, 1)
    bar(n >= 3, f"grids compared on {n} borders (bar 3)")
    for r in judged:
        if float(r["eps"]) == 0:
            bar(abs(float(r["p_lo"])) < 1e-6, f"{r['run']}: the strength of a start on solution 3 itself is {float(r['p_lo']):.2e} "
                f"(bar 1e-6)")
    print("ok" if not bad else f"{len(bad)} missed")
    return 1 if bad else 0


def main(argv):
    kw = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in argv if a.startswith("--"))
    words = [a for a in argv if not a.startswith("--")]
    known = {"in", "refs12", "out", "w", "J", "Jstate", "sol", "procs", "modes", "mutate", "refs", "dir", "data"}
    if words[:1] == ["refs"]:
        if set(kw) - known:
            raise SystemExit(f"unknown option: {sorted(set(kw) - known)}")
        return refs(kw)
    if words[:1] == ["table"]:
        return table(kw)
    if words[:1] == ["check"]:
        return check(kw)
    if words[:1] == ["border"]:
        live = float(kw.get("live", 1))
        D4.LIVE *= live             # D4.main scales it with --cut
        code = D4.main([a for a in argv if not a.startswith("--live=")])
        path = os.path.join(kw["out"], kw["name"], "border.json")
        with open(path, encoding="utf-8") as h:
            j = json.load(h)
        with open(path, "w", encoding="utf-8") as h:
            json.dump(dict(j, live=live), h)
        return code
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
