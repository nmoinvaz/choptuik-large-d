#!/usr/bin/env python3
"""mode_drive.py: one line of mode_box.py, a disc at a time, with the radius chosen from the discs before (#361).

mode_box.py run multiplies the radius by 1.4 after an accepted disc and by 0.7 after a refused one, which settles into one refused disc for each accepted one. Here each disc is one call with --one=1, and its
radius is the one at which near, taken as a line in the radius through the last two discs, reaches --aim. The radius is a choice of the run: mode_box.py bounds each disc, its join and mode_path.py check the cover.

    mode_drive.py FIELDS.npz J M --re=-0.1 --from=S0 --to=S1 --r=R --out=NAME [--program=mode_box.py] [--aim=0.955] [--goal=0.99] [options of mode_box.py run]
        each disc has its files NAME_k001.jsonl and .log, .... The discs of NAME.jsonl and NAME_k*.jsonl are kept: the run goes on at the first point of S0 to S1 that they leave open, so it can be started again
        after a kill; --plan=1 only prints the next disc. Exit 0 when nothing is open. It refuses records of another program, field file, line or setting than its own.
    mode_drive.py test [--mutate=old]        both rules on a model of the line b1_m01_4 (its radii and values of near); exit 0 if the old rule gives about the log's counts and this one refuses at most one disc in ten"""
import glob
import hashlib
import json
import math
import os
import re
import signal
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__)); PAST = 1e-6
NUM = r"([\d.e+-]+)"; LINE = re.compile(rf"refused at \S+?\+{NUM}j, r {NUM}:.*?near {NUM}|{NUM} to {NUM}:.*?near {NUM}")


def discs(text):
    """(center, radius, near) of every disc in a log of mode_box.py run"""
    return [(float(m[1]), float(m[2]), float(m[3])) if m[1] else ((float(m[4]) + float(m[5])) / 2, (float(m[5]) - float(m[4])) / 2, float(m[6])) for m in LINE.finditer(text)]


def first_gap(rec, a, b):
    """the first part of [a, b] that no disc covers, by the rule of join: a disc counts from its lower end l - r on"""
    at = a
    for v in sorted(rec, key=lambda v: v["l"][1] - v["r"]):
        low, high = v["l"][1] - v["r"], v["l"][1] + v["r"] * (1 - 1e-7)
        if high <= at: continue
        if low > at: return at, min(low, b)
        at = max(min(v["to"], high), at)
    return at, b


class Radius:
    """near = zero + slope r, from the last disc and the one before it whose radius differs by 3 % or more"""
    def __init__(s, r, aim, most): s.r, s.aim, s.most, s.zero, s.seen = min(r, most), aim, most, 0.77, []
    def add(s, r, near):
        if r < 1e-4 or not near < 2: s.r = s.r if r < 1e-4 else 0.7 * r; return
        for q, v in reversed(s.seen[-3:]):
            if abs(q / r - 1) > 0.03:
                slope = (near - v) / (r - q)
                if slope > 0: s.zero = min(max(near - slope * r, 0.3), s.aim - 0.05)
                break
        s.seen.append((r, near)); s.r = min(r * min(max((s.aim - s.zero) / max(near - s.zero, 1e-3), 0.6), 1.6), s.most)
    def next(s, left):
        """the largest radius up to 2 % above s.r that covers what is left in equal discs"""
        return min(left / 2 / max(1, math.ceil(left / 2 / s.r - 0.02)), s.most)


def line(a, kw, rest):
    J, M, name = a[1], a[2], kw["out"]; name = name[:-6] if name.endswith(".jsonl") else name; start, end, box = float(kw["from"]), float(kw["to"]), os.path.abspath(kw.get("program", os.path.join(HERE, "mode_box.py")))
    sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()[:12]; own = dict(code=sha(box), fields=sha(a[0]), J=int(J), M=int(M), re=float(kw["re"]), mutate=kw.get("mutate")); child = None
    if "M2" in kw: own["M2"] = int(kw["M2"]) // 2 * 2 + 1; own["Lm"] = own["M2"] + int(kw.get("dm", 30)) // 2 * 2
    def stop(*_):
        if child: child.terminate()
        sys.exit(143)
    signal.signal(signal.SIGTERM, stop); pick = Radius(float(kw.get("r", 0.05)), float(kw.get("aim", 0.955)), min(float(kw.get("rmax", 0.2)), 0.29 + float(kw["re"])))
    def records():
        out = []
        for f in sorted(glob.glob(glob.escape(name) + ".jsonl") + glob.glob(glob.escape(name) + "_k*.jsonl")):
            for v in map(json.loads, open(f)):
                other = {k: v.get(k) for k in own if v.get(k) != own[k]}
                if other: sys.exit(f"{f}: a disc of another run, {other} against {({k: own[k] for k in other})}")
                out.append(v)
        return out
    t, to = first_gap(records(), start, end); before = [v for f in [name + ".log"] + sorted(glob.glob(glob.escape(name) + "_k*.log")) if os.path.exists(f) for v in discs(open(f, errors="replace").read())]
    for y, r, near in [v for v in before if v[0] <= t + 2 * v[1]][-6:]: pick.add(r, near)
    k = max([int(f.rsplit("_k", 1)[1].split(".")[0]) for f in glob.glob(glob.escape(name) + "_k*.*")] or [0])
    if "plan" in kw: print(f"{name}: {len(records())} discs so far; " + (f"next from {t:.6f} with r {pick.next(to + PAST - t):.5f}, open to {to:.6f}" if to > t else "nothing open")); return 0
    while to > t:
        # past the end by PAST: mode_box.py ends each disc 2e-6 r short, and would add a disc of radius 1e-8
        k += 1; out = f"{name}_k{k:03d}"; r = pick.next(to + PAST - t); call = [sys.executable, "-u", box, "run", a[0], J, M, f"--from={t!r}", f"--to={to + PAST!r}", f"--r={r!r}", f"--goal={kw.get('goal', '0.99')}", "--one=1", f"--out={out}.jsonl", *rest]
        print(f"{out}: from {t:.6f}, r {r:.5f}, open to {to:.6f}", flush=True)
        with open(out + ".log", "w") as g: child = subprocess.Popen(call, stdout=g, stderr=subprocess.STDOUT); code = child.wait(); child = None
        got = discs(open(out + ".log", errors="replace").read()); print("".join(f"    r {q:.5f}: near {near:.3f}\n" for _, q, near in got), end="", flush=True)
        if code or not os.path.exists(out + ".jsonl"): print(f"{out}: mode_box.py ended with {code}, see its log"); return 1
        for _, q, near in got: pick.add(q, near)
        last = t; t, to = first_gap(records(), start, end)
        if t == last and to > t: print(f"{out}: its disc does not cover {t!r}"); return 1
    print(f"line done: {len(records())} discs cover {start} to {end}"); return 0


def near_model(r, y):
    """near on the line b1_m01_4 (D 911 to 1113): 0.812 at r = 0, and about the log's 0.919 at 0.0096 and 0.982 at 0.0137 near y = 3.6; less steep at the line's start"""
    return 0.812 + (9.8 + 194 * r) * r * (1 + 1.3 * (y - 3.6))


def walk(rule, model=near_model, t=3.35, end=3.63, goal=0.97):
    yes = no = 0
    while t < end * (1 - 1e-13) and yes + no < 500:
        h = min(rule.next(end - t), (end - t) / 2); near = model(h, t + h); rule.add(h, near)
        if near < goal: t += 2 * h; yes += 1
        else: no += 1
    return yes, no


class Old:
    """mode_box.py's rule"""
    def __init__(s, r): s.r = r
    def add(s, r, near): s.r = 1.4 * r if near < 0.97 else 0.7 * r
    def next(s, left): return s.r


def test(mutate):
    new = lambda: Old(0.024) if mutate == "old" else Radius(0.024, 0.955, 0.13); rough = lambda r, y: near_model(r, y) + 0.03 * ((y - 3.35) // 0.07 % 2)
    old, one, two = walk(Old(0.024)), walk(new(), goal=0.99), walk(new(), rough, goal=0.99); cut = 100 * (sum(one) / sum(old) - 1)
    print(f"accepted and refused: mode_box.py's rule {old} (its log: 12 and 12), this one {one}, {cut:+.0f} % of the discs; with near jumping by 0.03 every 0.07 along the line {two}")
    rec = [dict(l=[-0.1, y], r=0.01, to=y + 0.01 * (1 - 1e-6)) for y in (1.01 - 1e-8, 1.03 - 4e-8, 1.05 - 7e-8)]; gaps = first_gap(rec, 1.0, 1.1), first_gap(rec[:1] + rec[2:], 1.0, 1.1), first_gap(rec, 1.0, 1.05); print("open:", gaps)
    ok = abs(old[0] - 12) <= 2 and abs(old[1] - 12) <= 2 and one[1] <= max(1, sum(one) // 10) and two[1] <= 2 and cut < -40 and abs(gaps[0][0] - 1.06) < 1e-6 and abs(gaps[1][0] - 1.02) < 1e-6 and abs(gaps[1][1] - 1.04) < 1e-6 and gaps[2][0] >= gaps[2][1]
    print("PASS" if ok else "FAIL"); return 0 if ok else 1


if __name__ == "__main__":
    opts = [v for v in sys.argv[1:] if v.startswith("--")]; kw = dict(v[2:].split("=", 1) for v in opts); a = [v for v in sys.argv[1:] if not v.startswith("--")]
    sys.exit(test(kw.get("mutate")) if a == ["test"] else line(a, kw, [v for v in opts if v[2:].split("=", 1)[0] not in ("from", "to", "r", "out", "aim", "goal", "program", "one", "plan")]))
