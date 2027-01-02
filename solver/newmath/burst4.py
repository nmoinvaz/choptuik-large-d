#!/usr/bin/env python3
"""burst4.py: does solution 4 get a second burst at its center below D 3.15? (#1326; notes/BURST4.md)

    burst4.py read RAWDIR...                      burst4.csv (one row a state) and burst4_curves.csv (the rate over the rest)
    burst4.py score                               the forecast of notes/BURST4.md against burst4.csv
    burst4.py check [RAWDIR...] [--mutate=NAME]   planted rate with a step of known height, and, given states, the reading of
                                                 second_burst_pause.csv again (mutations: half, pause)
    burst4.py plot [--check]                      burst4.svg (needs no states)

RAWDIR holds the .rts states of solution 4 (I1326-s4low-win2/walk of choptuik-large-d-raw2, I1326-burst4-dh370 of raw3). A state
is read as second_burst.py reads it: at the center f = sqrt2 dphi/dln T against tau = -ln T (quiet_interval.center_rt), rate =
|f| = wave x clock. b is the median rate over half a period; the pause is the slowest fall of the rate between the two spikes
(positive: it turns up, a burst); share is the part of the half period, tau from the reversal to the pause, and rate_over_b the
rate there in units of b. A state solved on other nodes has setting "nodes"; only "main" rows go in the curves. Numpy, float64."""
import csv
import glob
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import second_burst as SB                                              # noqa: E402

ROWS, CURVES, SVG = (os.path.join(HERE, "burst4" + f) for f in (".csv", "_curves.csv", ".svg"))
MUT = SB.MUT
R2 = math.sqrt(2)
SKIP = ("start", "pre", "control", "ctl", "chk", "probe", "kick", "refused", "unfinished", "pred")
FIELDS = ("D", "M", "setting", "Delta", "half_mu_t", "b", "H1", "slope", "pause_mu_t", "share", "rate_over_b", "wave", "clock", "burst", "H2_over_b", "part2", "delay_mu_t")
# the forecast of notes/BURST4.md: (name, D, value, low, high)
FORECAST = (("onset", 0, 3.1257, 3.120, 3.130), ("slope", 3.14, -0.147, -0.155, -0.147), ("slope", 3.12, 0.064, 0.025, 0.069),
            ("slope", 3.10, 0.34, 0.23, 0.36), ("share", 3.10, 0.038, 0.036, 0.042), ("pause_mu_t", 3.10, 0.246, 0.245, 0.249),
            ("H2_over_b", 3.10, 3.8, 3.5, 4.3), ("Delta", 3.14, 20.34, 20.33, 20.35), ("Delta", 3.10, 20.60, 20.57, 20.62),
            ("Delta", 3.08, 20.72, 20.63, 20.76), ("half_mu_t", 3.10, 1.695, 1.693, 1.697))


def read_one(Q, st):
    """the row of a state"""
    c = Q.center_rt(st)
    h = c.Delta / 2 * (1.1 if MUT == "half" else 1.0)
    m = SB.measure_one(-c.u, R2 * c.V, h)
    x, rate, wave, clock, i = SB.between_spikes(Q, st, c, m)
    v = SB.pause(x, rate)
    rate = R2 * rate                       # between_spikes gives |V|; f = sqrt2 V, the unit of b and H2
    n = Q.NQ
    T = np.concatenate([-c.u - h, -c.u, -c.u + h, -c.u + 2 * h])
    j = int(np.argmin(abs(x - v[1]))) if v else None
    b = m["b"]
    row = dict(D=st["D"], M=st["M"], Delta=c.Delta, half_mu_t=2 * np.pi * st["mu"], b=b, H1=m["H1"], burst=int("H2" in m),
               slope=v[0] if v else "", pause_mu_t=v[1] if v else "", share=(T[i[j]] - m["t0"]) / h if v else "",
               rate_over_b=rate[j] / b if v else "", wave=wave[j] if v else "", clock=clock[j] if v else "")
    if "H2" in m:
        row.update(H2_over_b=m["H2"] / b, part2=m["part2"], delay_mu_t=st["mu"] * (m["i2"] + n * m["k2"] - m["i0"]) * 2 * np.pi / n)
    return row, (x, rate / b)


def paths(dirs):
    out = []
    for d in dirs:
        for p in sorted(glob.glob(os.path.join(d, "**", "*.rts"), recursive=True)):
            rel = os.path.relpath(p, d)
            if not any(part.lower().startswith(SKIP) for part in rel.split(os.sep)) and "unfinished" not in rel:
                out.append(p)
    return out


def read(dirs):
    Q, rt_limit = SB.modules()
    rows, best = [], {}
    for p in paths(dirs):
        try:
            st = rt_limit.load_state(p)
        except (AssertionError, ValueError, IndexError, KeyError):
            continue
        if not 3 < float(st["D"]) <= 3.5:
            continue
        r, curve = read_one(Q, st)
        r["setting"] = "nodes" if "nodes" in p.replace("\\", "/").split("/")[-2] else "main"
        r["path"] = p
        rows.append(r)
        key = (round(float(r["D"]), 9), r["setting"])
        if r["setting"] == "main" and st["M"] >= best.get(key, (0,))[0]:
            best[key] = (st["M"], curve)
    rows.sort(key=lambda r: (float(r["D"]), r["setting"], r["M"]))
    with open(ROWS, "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.10g}" if isinstance(v, float) else v) for k, v in r.items()})
    with open(CURVES, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(("D", "mu_t", "rate_over_b"))
        for (D, _), (M, (x, y)) in sorted(best.items()):
            for a, b in zip(x[::6], y[::6]):
                w.writerow((f"{D:.9g}", f"{a:.5f}", f"{b:.5f}"))
    print(f"read {len(rows)} states in {len(best)} D; wrote {os.path.basename(ROWS)} and {os.path.basename(CURVES)}")
    return 0


def table():
    return [{k: (float(v) if k not in ("setting", "burst") and v != "" else v) for k, v in r.items()} for r in csv.DictReader(open(ROWS))]


def onset_of(rows):
    """the D where the pause slope of the main rows changes sign, linear between the neighbours, None without a change"""
    pts = sorted((r["D"], r["slope"]) for r in rows if r["setting"] == "main" and r["slope"] != "")
    for (d1, s1), (d2, s2) in zip(pts, pts[1:]):
        if s1 > 0 >= s2:
            return d1 + (d2 - d1) * s1 / (s1 - s2)
    return None


def score():
    rows = table()
    main = [r for r in rows if r["setting"] == "main"]
    bad = 0
    print("name        D      forecast (low, high)        measured      inside")
    for name, D, v, lo, hi in FORECAST:
        if name == "onset":
            got = onset_of(main)
        else:
            q = [r for r in main if abs(r["D"] - D) < 1e-6]
            got = q[-1][name] if q and q[-1].get(name, "") != "" else None
        ok = got is not None and lo <= got <= hi
        bad += got is not None and not ok
        print(f"{name:11s} {D:<6g} {v:<8g} ({lo:g}, {hi:g})  {'not measured' if got is None else f'{got:.5g}':>14s}  {'yes' if ok else ('no' if got is not None else '-')}")
    return 1 if bad else 0


def planted():
    """a falling rate with a step of known height climbing at a known place: the pause reads the step's place and turns positive
    at the known height"""
    x = np.linspace(0, 1.6, 4001)
    rate = lambda s: np.exp(-4 * x + s * 0.05 * np.tanh((x - 0.4) / 0.05) + 200 * np.clip(x - 1.3, 0, None) ** 2)
    v = [SB.pause(x, rate(s)) for s in (2.0, 3.0, 6.0)]
    if MUT == "pause":
        return 1, v
    place = [abs(a[1] - 0.4) for a in v if a]
    turns = [a[0] > 0 for a in v if a]
    ok = len(place) == 3 and max(place) < 0.01 and turns == [False, False, True] and abs(v[0][0] + 2) < 0.02 and abs(v[2][0] - 2) < 0.02
    return (0 if ok else 1), v


def again(dirs):
    """the stored states give second_burst_pause.csv's slope and mu t, and second_burst.csv's rest rate and H1, again"""
    Q, rt_limit = SB.modules()
    pause = {round(float(r["D"]), 9): r for r in csv.DictReader(open(os.path.join(HERE, "second_burst_pause.csv"))) if r["solution"] == "4" and r["slope"]}
    first = {round(float(r["D"]), 9): r for r in csv.DictReader(open(SB.STATES)) if r["solution"] == "4"}
    best = {}
    for p in paths(dirs):
        st = rt_limit.load_state(p)
        key = round(float(st["D"]), 9)
        if key in pause and st["M"] >= best.get(key, (0,))[0]:
            best[key] = st["M"], st
    bad = []
    for key, (M, st) in sorted(best.items()):
        got, _ = read_one(Q, st)
        r, q = pause[key], first[key]
        off = [abs(got["slope"] - float(r["slope"])) > 2e-4, abs(got["half_mu_t"] - float(r["half_mu_t"])) > 2e-4, abs(got["pause_mu_t"] - float(r["mu_t"])) > 2e-4,
               abs(got["b"] - float(q["rest_rate"])) > 2e-5, abs(got["H1"] - float(q["H1"])) > 2e-4]
        if any(off):
            bad.append(st["D"])
    return len(best), bad


def check(dirs):
    code, v = planted()
    print(f"planted: pauses {[None if a is None else (round(a[0], 3), round(a[1], 3)) for a in v]}: {'ok' if code == 0 else 'FAIL'}")
    bad = code
    if dirs:
        n, off = again(dirs)
        print(f"stored states: {n} read again, {len(off)} differ from second_burst_pause.csv" + (f": {off}" if off else ""))
        bad |= bool(off) or n < 6
    if os.path.exists(ROWS):
        rows = table()
        wrong = [r["D"] for r in rows if r["setting"] == "main" and (int(r["burst"]) == 1) != (r["slope"] != "" and r["slope"] > 0)]
        print(f"{len(rows)} rows: a positive pause differs from a burst in {len(wrong)}" + (f": {wrong}" if wrong else ""))
        bad |= bool(wrong)
    return 1 if bad else 0


def plot(check_only):
    sys.path.insert(0, os.path.join(SB.ROOT, "hp"))
    import data_graphs as G
    curves = list(csv.DictReader(open(CURVES)))
    rows = [r for r in csv.DictReader(open(ROWS)) if r["setting"] == "main"]
    Ds = sorted({float(r["D"]) for r in curves}, reverse=True)
    svg = G.Svg(960)
    svg.text(16, 26, "The rate at the center of solution 4 over the rest, D 3.5 down", size=15, fill=G.INK, weight="bold")
    top = G.caption(svg, 16, 52, "|rate| over its median b, against μt after the reversal; one line a D",
                    "a line that climbs again after its first fall has a second burst; the dot marks the slowest fall (the pause)")
    xa, ya = G.axes(svg, 70, top + 14, 860, 330, (0.0, 0.9), (0.6, 8.0, "log"), "μt after the reversal", "rate / b (log)", lambda v: f"{v:g}", lambda v: f"{v:g}")
    colors = {}
    for k, D in enumerate(Ds):
        colors[D] = G.SERIES[k % (len(G.SERIES) - 1)]
        pts = " ".join(f"{xa(float(r['mu_t'])):.1f},{ya(min(max(float(r['rate_over_b']), 0.6), 8.0)):.1f}"
                       for r in curves if abs(float(r["D"]) - D) < 1e-9 and float(r["mu_t"]) <= 0.9)
        svg.add(f'<polyline points="{pts}" fill="none" stroke="{colors[D]}" stroke-width="1.8"/>')
    for r in rows:
        D = float(r["D"])
        if r["rate_over_b"] != "" and D in colors and float(r["pause_mu_t"]) <= 0.9:
            svg.add(f'<circle cx="{xa(float(r["pause_mu_t"])):.1f}" cy="{ya(float(r["rate_over_b"])):.1f}" r="3.5" fill="{colors[D]}" stroke="{G.INK}" stroke-width="1"/>')
    shown = [D for D in Ds if any(abs(D - d) < 1e-9 for d in (3.5, 3.4, 3.3, 3.2, 3.15, 3.14, 3.12, 3.1, 3.08))]
    G.legend(svg, 930, top + 30, [(f"D {D:g}", colors[D]) for D in shown[:5]])
    G.legend(svg, 930, top + 46, [(f"D {D:g}", colors[D]) for D in shown[5:]])
    h = G.footnote(svg, ["solver/newmath/burst4.py, burst4.csv, #1326", "all values computed from stored and new states"], None, [], top + 14 + 330 + 48)
    text = svg.finish(h)
    if check_only:
        same = os.path.exists(SVG) and open(SVG).read() == text
        print(f"{os.path.basename(SVG)}: {'matches' if same else 'DIFFERS'}")
        return 0 if same else 1
    if MUT:
        sys.exit("a mutated plot is not written")
    open(SVG, "w").write(text)
    return 0


def main():
    todo = sys.argv[1] if len(sys.argv) > 1 else ""
    args = [a for a in sys.argv[2:] if not a.startswith("--")]
    if todo == "read" and args:
        if MUT:
            sys.exit("a mutated read is not written")
        return read(args)
    if todo == "score":
        return score()
    if todo == "check":
        return check(args)
    if todo == "plot":
        return plot("--check" in sys.argv)
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
