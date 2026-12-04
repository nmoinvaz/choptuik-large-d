#!/usr/bin/env python3
"""Reproduces the gain of a stored ladder record with hp/gainq.py (#1178, E3).

    python3 hp/gainq_check.py RAWDIR [--threads 2] [--mutate=kfreeze]        exit 0 iff both gains equal the stored ones

RAWDIR is a clone of the raw-data repository. D 300's record (I1098-mac-a/ladder_records/D300/direct_s.jsonl) carries the gain of
its k* system, "gain 7.7459e27 (gainq.py at kfreeze 15)", and its note the gains of the final state at kfreeze 13 and 15 ("kfreeze 13
7.53e24, 15 7.75e27"). The script runs gainq.py on that final state (release_ls_h31_D300.0000.npz) at both and passes when each
quad-double gain equals the stored one to the digits the record carries (within half a unit of its last digit). The double-double
solve that gainq.py prints beside is not compared: at these gains it is not a check of the quad-double one (D 300: 4.07e25 and
5.33e23 against 7.53e24 and 7.75e27 on win2). The check takes about three minutes at 2 threads.
Control: --mutate=kfreeze runs the second row at kfreeze 13 against the stored kfreeze-15 gain (a 1000-fold gap): it must fail, exit 1."""
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def half_unit(s):
    """half a unit of the last digit of the decimal string s, e.g. '7.7459e27' -> 5e22"""
    m = re.fullmatch(r"(\d+)\.(\d+)e([+-]?\d+)", s)
    return 0.5 * 10 ** (int(m.group(3)) - len(m.group(2)))


def gain(state, kf, threads):
    r = subprocess.run([sys.executable, os.path.join(HERE, "gainq.py"), state, "--kfreeze", str(kf), "--threads", str(threads)],
                       capture_output=True, text=True, encoding="utf-8")
    m = re.search(r"^gain_qd (\S+) F_od (\S+)$", r.stdout, re.M)
    if r.returncode or not m:
        raise SystemExit(f"gainq.py exit {r.returncode}: {(r.stderr.strip().splitlines() or [''])[-1][:200]}")
    return float(m.group(1)), r.stdout.splitlines()[0]


def main():
    args = sys.argv[1:]
    threads = 2
    if "--threads" in args:
        i = args.index("--threads")
        threads = int(args[i + 1])
        del args[i:i + 2]
    mutate = "--mutate=kfreeze" in args
    pos = [x for x in args if not x.startswith("--")]
    if not pos:
        print(__doc__)
        return 2
    L = os.path.join(pos[0], "I1098-mac-a", "ladder_records", "D300")
    rec = [json.loads(x) for x in open(os.path.join(L, "direct_s.jsonl"), encoding="utf-8") if x.strip()][-1]
    state = os.path.join(L, "release_ls_h31_D300.0000.npz")
    g15 = re.search(r"gain ([0-9.]+e[+-]?\d+) \(gainq\.py at kfreeze 15\)", rec["err_resid_basis"]).group(1)
    g13 = re.search(r"kfreeze 13 ([0-9.]+e[+-]?\d+)", rec["note"]).group(1)
    ok = True
    for kf, stored, run_kf in ((13, g13, 13), (15, g15, 13 if mutate else 15)):
        g, line = gain(state, run_kf, threads)
        good = abs(g - float(stored)) <= half_unit(stored)
        ok &= good
        print(f"D 300 final state, kfreeze {run_kf}: gain {g:.6e} (qd) against the stored {stored} (the record's, at kfreeze {kf}): "
              f"{'equal to its digits' if good else 'DIFFERS'}\n    {line}", flush=True)
    print("PASS: both gains equal the stored ones" if ok else "FAIL: a gain differs from the stored one")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
