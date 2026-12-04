#!/usr/bin/env python3
"""Reproduces the gain of a stored k* stage with hp/kstar_gain.py, and compares it with hp/gainq.py on the same state (#1178).

    python3 hp/kstar_gain_check.py RAWDIR [--threads 2] [--mutate=kfreeze]        exit 0 iff both comparisons hold

RAWDIR is a clone of the raw-data repository. D 622's k* stage (I1098-mac-a/ladder_records/D622/kstar.json) took its gain, 1.0508e+28,
from kstar_gain.py at kfreeze 15 on the tail's final state (kstar_stage.sh: its highest release_ls_h<k>_D<D>.npz, here
release_ls_h23_D622.0000.npz). The script runs kstar_gain.py and gainq.py --kfreeze 15 on that state, two processes at once, and
passes when
  1. kstar_gain.py's gain equals the stored one to the digits kstar.json carries (within half a unit of its last digit), and
  2. gainq.py gives the same gain and the same |F| as kstar_gain.py: its values, rounded to the 6 decimals that kstar_gain.py prints,
     equal the printed ones.
Control: --mutate=kfreeze runs kstar_gain.py at kfreeze 13 against the stored kfreeze-15 gain and against gainq.py at 15: both
comparisons must fail, exit 1."""
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def start(script, state, kf, threads):
    return subprocess.Popen([sys.executable, os.path.join(HERE, script), state, "--kfreeze", str(kf), "--threads", str(threads)],
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, encoding="utf-8")


def finish(p, script):
    out, err = p.communicate()
    m = re.search(r"^gain_qd (\S+) F_od (\S+)$", out, re.M)
    if p.returncode or not m:
        raise SystemExit(f"{script} exit {p.returncode}: {(err.strip().splitlines() or [''])[-1][:200]}")
    return m.group(1), m.group(2), out.splitlines()[0]


def half_unit(s):
    m = re.fullmatch(r"(\d+)\.(\d+)e([+-]?\d+)", s)
    return 0.5 * 10 ** (int(m.group(3)) - len(m.group(2)))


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
    L = os.path.join(pos[0], "I1098-mac-a", "ladder_records", "D622")
    stored = re.search(r'"gain":\s*([0-9.]+e[+-]?\d+)', open(os.path.join(L, "kstar.json"), encoding="utf-8").read()).group(1)
    state = os.path.join(L, "release_ls_h23_D622.0000.npz")
    pk = start("kstar_gain.py", state, 13 if mutate else 15, threads)
    pg = start("gainq.py", state, 15, threads)
    gk, fk, lk = finish(pk, "kstar_gain.py")
    gg, fg, lg = finish(pg, "gainq.py")
    c1 = abs(float(gk) - float(stored)) <= half_unit(stored)
    c2 = f"{float(gg):.6e}" == gk and f"{float(fg):.6e}" == fk
    print(f"kstar_gain.py on D 622's final state, kfreeze {13 if mutate else 15}: gain {gk} against the stored {stored}: "
          f"{'equal to its digits' if c1 else 'DIFFERS'}\n    {lk}")
    print(f"gainq.py --kfreeze 15: gain {gg}, |F| {fg} against kstar_gain.py's {gk}, {fk}: {'the same' if c2 else 'DIFFERS'}\n    {lg}")
    ok = c1 and c2
    print("PASS: the stored gain is reproduced and the two scripts agree" if ok else "FAIL: a comparison does not hold")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
