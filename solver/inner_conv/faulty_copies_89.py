#!/usr/bin/env python3
"""faulty_copies_89.py --run=RUN --box=PARTS [--only=NAME,...] [--out=FILE.csv]

Review of #89.  Makes a copy of nk_box_second_point.py with one fault of the reviewer's, next to the original, runs it in
the mode of the documented check (--check) and without it, and prints which fault the run catches.  The copies are
deleted afterwards.  Each fault replaces one exact piece of the text; a piece that is not found stops the driver, so a
fault cannot silently be a copy of the original.

A run catches a fault when it exits 1.  --check compares every printed number with data/nk_box_second_point.csv, so it
catches any change of a printed value; the run without --check catches only what flips a verdict (PASS / FAIL).  A fault
that neither catches is reported as UNCAUGHT: it is a part of the script that the four D do not test.
Exit 0 when the unmodified copy passes and the faults named EXPECT_CAUGHT below are all caught, 1 otherwise.

The pieces are those of the script as reviewed: run it from a checkout of 523544d9. The present nk_box_second_point.py has
its own faults in --selftest."""
import argparse
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "nk_box_second_point.py")

# name, old, new, caught by the verdicts alone (expected), what it does
FAULTS = [
    ("join_flip", "a_in, b_in = d + rt <= r1, d + r0 <= rt", "a_in, b_in = d + rt >= r1, d + r0 >= rt", True,
     "both join inequalities reversed"),
    ("join_no_d", "a_in, b_in = d + rt <= r1, d + r0 <= rt", "a_in, b_in = rt <= r1, r0 <= rt", False,
     "the distance of the centres left out of the join test"),
    ("join_radii", "a_in, b_in = d + rt <= r1, d + r0 <= rt", "a_in, b_in = d + rt <= r0, d + r1 <= rt", False,
     "the radii of existence and of uniqueness exchanged in the join test"),
    ("join_d_1e4", "a_in, b_in = d + rt <= r1, d + r0 <= rt", "a_in, b_in = 1e4 * d + rt <= r1, 1e4 * d + r0 <= rt", True,
     "the distance of the centres times 1e4 in the join test (shows the test can fail on d)"),
    ("dist_power", "pa.append(pa[-1] * fa)", "pa.append(pa[-1] * fa * 2)", True,
     "the first centre's powers weighted 2^p too much in the distance"),
    ("dist_no_w", "return (total + float(abs(wa - wb)))", "return (total)", False,
     "the frequency's difference left out of the distance"),
    ("rt_small", "rt = float(tr) * 1.006", "rt = float(tr) * 0.9", False, "nk_point's printed radius cut by 10%"),
    ("delta_no_r", "Delta = 2 * arb.pi() / (wx + arb(0, r0))", "Delta = 2 * arb.pi() / wx", True,
     "the existence radius left out of the enclosure of the frequency"),
    ("stored_off", "return arb(row[\"Delta\"]), row[\"Delta\"]", "return arb(row[\"Delta\"]) * (1 + arb(1e-9)), row[\"Delta\"]",
     True, "the stored value times 1 + 1e-9"),
    ("cone_c2", "nc = norm_c(path) * (100 if mutate == \"cone\" else 1)", "nc = norm_c(path) * 2.4", True,
     "the norm of c 2.4 times too large (the cone test must fail at D 300 only if it has less than 2.4 to spare)"),
    ("cone_half", "nc = norm_c(path) * (100 if mutate == \"cone\" else 1)", "nc = norm_c(path) * 0.5", False,
     "the norm of c halved"),
    ("box_d", "in_box = db + r0 <= box[\"rmax\"]", "in_box = db <= box[\"rmax\"]", False,
     "the single-D radius left out of the box join"),
    ("box_d_1e14", "in_box = db + r0 <= box[\"rmax\"]", "in_box = 1e14 * db + r0 <= box[\"rmax\"]", True,
     "the distance to the box centre times 1e14 (shows the box join can fail on it)"),
    ("box_rmin", "in_box = db + r0 <= box[\"rmax\"]", "in_box = db + r0 <= box[\"rmin\"]", True,
     "the box join against the existence radius"),
    ("e_wrong", "e = Fraction(1, D - 2)", "e = Fraction(1, D - 1)", True, "e from D - 1"),
    ("rho_conv", "db = distance(Yb, wb, rhob, Y, w, rho, rhob)", "db = distance(Yb, wb, rhob, Y, w, rho, rho)", True,
     "the box join measured in the single-D norm (rho 41/1024) instead of the box norm (5/128): the distance() assertion stops it"),
]
EXPECT_CAUGHT = [f[0] for f in FAULTS if f[3]]


def run(path, run_dir, box, check, out):
    cmd = [sys.executable, path, f"--run={run_dir}", f"--box={box}"] + (["--check"] if check else [f"--out={out}"])
    p = subprocess.run(cmd, capture_output=True, text=True, cwd=HERE, env=dict(os.environ, OPENBLAS_NUM_THREADS="1"))
    lines = [l for l in (p.stdout + p.stderr).splitlines() if l.strip()]
    return p.returncode, lines[-1] if lines else ""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--box", required=True)
    ap.add_argument("--only")
    ap.add_argument("--out", default="/tmp/faulty_copies_89.csv")
    cfg = ap.parse_args()
    text = open(SRC).read()
    if "norm_c(path)" not in text: sys.exit("nk_box_second_point.py is not the reviewed one: run this from 523544d9")
    names = cfg.only.split(",") if cfg.only else None
    rows, ok = [], True
    scratch = cfg.out + ".scratch"
    for name, old, new, expected, what in [("none", None, None, False, "the unmodified copy")] + FAULTS:
        if names and name not in names and name != "none":
            continue
        t = text
        if old is not None:
            assert t.count(old) == 1, f"{name}: the piece to replace occurs {t.count(old)} times"
            t = t.replace(old, new)
        path = os.path.join(HERE, f"nk_box_second_point_f89_{name}.py")
        try:
            open(path, "w").write(t)
            rc_c, last_c = run(path, cfg.run, cfg.box, True, scratch)
            rc_v, last_v = run(path, cfg.run, cfg.box, False, scratch)
        finally:
            if os.path.exists(path): os.remove(path)
        rows.append((name, rc_v, rc_c, what, expected))
        print(f"{name:11s} verdicts: exit {rc_v} ({last_v[:60]}); with --check: exit {rc_c} ({last_c[:60]})  -- {what}", flush=True)
        if name == "none":
            ok &= rc_v == 0 and rc_c == 0
        elif expected:
            ok &= rc_v == 1
    print()
    print("| fault | verdicts alone | with --check | what it does |\n|---|---|---|---|")
    for name, rc_v, rc_c, what, expected in rows:
        f = lambda rc: "caught" if rc else "UNCAUGHT"
        print(f"| {name} | {f(rc_v) if name != 'none' else 'passes' if rc_v == 0 else 'FAILS'} | "
              f"{f(rc_c) if name != 'none' else 'passes' if rc_c == 0 else 'FAILS'} | {what} |")
    for p in (scratch,):
        if os.path.exists(p): os.remove(p)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
