"""The compute seconds of each #1098 ladder point, from the stage logs that built its record (#1098, delta_all.csv's
seconds column for the ladder's direct rows).

A ladder point is built in stages, often on several machines and in several runs: the jump (form_s.py jump), the ks
gate, the releases to kfree 13 (release_ls h5-h11 and h13 at M 32; at D 300, 1000 and 2000 the re-converge of an
earlier kernel's state, from which the record's chain starts), the M 48 tail and the k* stage.
hp/data/ladder_stage_logs.csv names, for each point, the raw logs of the runs whose states its record descends from,
and where a log also holds releases the record superseded, the harmonics to count (its harms column). Each log
contributes the seconds its completed steps report:
- a jump log: each Newton step's "it N: ... <s> s (J and solves ...)" line;
- a release log: each outer step's closing line "  h<k> outer <o>: ... (<s> s)", or, for an outer step that ended at
  the release check ("released", "not released", no step taken), its target Jacobian's line "    h<k> outer <o>:
  target |F| ..., harmonic-<k> step ... (<s> s)";
- a gain log (kstar_gain.py): its "(<s> s)" line.
A step a run did not finish (a timeout, a stop, a machine's move) reports no seconds and is not counted. Neither are
the guess, the ks gate's residuals and the end checks, which log no durations (minutes against hours at D >= 1291).
So a point's seconds are the sum of its finished steps' wall times, each on its own machine and thread count: the cost
of the solve, not a time from start to finish.

    python3 hp/ladder_seconds.py RAWDIR [--write] [--mutate=drop]

prints each point's seconds by stage. --write writes hp/data/ladder_seconds.csv. Exits 1 when a listed log is missing or
reports no step, or when D 8000's total (its jump, M 32 releases, tail and k* stage on mm5) is outside 15-20 h; the
stage timestamps in its run.log files put it at about 18.7 h. --mutate=drop leaves D 8000's tail log out, which that
check must catch.
"""
import csv
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
MANIFEST = os.path.join(HERE, "data", "ladder_stage_logs.csv")
OUT = os.path.join(HERE, "data", "ladder_seconds.csv")
STAGES = ("jump", "h13", "tail", "kstar")
JUMP = re.compile(r"^\s+it \d+( \(chord\))?: .* ([0-9.]+) s \(J and solves")
OUTER = re.compile(r"^  h(\d+) outer (\d+): (.*)$")
TARGET = re.compile(r"^    h(\d+) outer (\d+): target \|F\| [^ ]+, harmonic-\d+ step [^ ]+ \(([0-9.]+) s\)$")
SECS = re.compile(r"\(([0-9.]+) s\)$")
GAIN = re.compile(r"first-order bound .*\(([0-9.]+) s\)$")


def log_seconds(path, harms=None):
    """(seconds, steps) of one stage log; with harms, only those harmonics' outer steps"""
    s, n, pending = 0.0, 0, {}
    for line in open(path, encoding="utf-8", errors="replace"):
        line = line.rstrip("\n")
        m = JUMP.match(line)
        if m:
            s, n = s + float(m.group(2)), n + 1
            continue
        m = TARGET.match(line)
        if m:
            pending[(m.group(1), m.group(2))] = float(m.group(3))
            continue
        m = OUTER.match(line)
        if m and harms and int(m.group(1)) not in harms:
            continue
        if m:
            t = SECS.search(m.group(3))
            if t:
                s, n = s + float(t.group(1)), n + 1
            elif (m.group(1), m.group(2)) in pending:
                s, n = s + pending[(m.group(1), m.group(2))], n + 1
            pending.pop((m.group(1), m.group(2)), None)
            continue
        m = GAIN.search(line)
        if m:
            s, n = s + float(m.group(1)), n + 1
    return s, n


def main(argv):
    raw = argv[0]
    mutate = next((a.split("=", 1)[1] for a in argv if a.startswith("--mutate=")), "")
    rows = list(csv.DictReader(open(MANIFEST)))
    if mutate == "drop":
        rows = [r for r in rows if not (r["D"] == "8000" and r["stage"] == "tail")]
    pts, ok = {}, True
    for r in rows:
        p = os.path.join(raw, r["log"])
        if not os.path.exists(p):
            print(f"MISSING: D {r['D']} {r['stage']} {r['log']}")
            ok = False
            continue
        hs = {int(x) for x in r.get("harms", "").split() if x} or None
        s, n = log_seconds(p, hs)
        if n == 0:
            print(f"NO STEPS: D {r['D']} {r['stage']} {r['log']}")
            ok = False
        pts.setdefault(r["D"], {k: 0.0 for k in STAGES})[r["stage"]] += s
    print(f"{'D':>6} {'jump h':>7} {'h13 h':>7} {'tail h':>7} {'k* h':>6} {'total h':>8} {'seconds':>8}")
    out = []
    for D in sorted(pts, key=float):
        v = pts[D]
        tot = sum(v.values())
        print(f"{D:>6} " + " ".join(f"{v[k] / 3600:>{w}.2f}" for k, w in zip(STAGES, (7, 7, 7, 6)))
              + f" {tot / 3600:>8.2f} {tot:>8.0f}")
        out.append(dict(D=D, seconds=f"{tot:.0f}", **{f"{k}_s": f"{v[k]:.0f}" for k in STAGES}))
    t8 = sum(pts.get("8000", {}).values()) / 3600
    c8 = 15 <= t8 <= 20
    print(f"check: D 8000's total {t8:.2f} h against 15-20 h: {'pass' if c8 else 'FAIL'}")
    ok = ok and c8
    if "--write" in argv and ok and not mutate:
        with open(OUT, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["D", "seconds"] + [f"{k}_s" for k in STAGES])
            w.writeheader()
            w.writerows(out)
        print(f"wrote {OUT}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
