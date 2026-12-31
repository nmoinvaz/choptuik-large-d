"""Bisects the amplitude of the data between dispersal and black hole with solver/matter/axi_collapse (#1335).

    python3 axi_bisect.py BIN OUT.csv LO HI [--rounds N] [--points K] [--procs P] -- run options of axi_collapse

LO must disperse and HI must collapse; each round runs K amplitudes between them at once and keeps the first
bracket.  Every run is appended to OUT.csv.  Exits 1 with a FAIL line when a run is neither, or when the ends
are not on their sides.  --mutate=swap exchanges the two verdicts, which must fail at the ends.
"""
import csv
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HEAD = ["p", "verdict", "u", "mass", "tmax", "utmax", "comp", "steps", "regrids", "aspherical", "zeros", "options"]


def run(binary, p, opts):
    out = subprocess.run([binary, "run", "--p", repr(p), *opts], capture_output=True, text=True, check=True).stdout
    d = {line.split()[0]: line.split()[1:] for line in out.splitlines() if line.strip()}
    return {"p": repr(p), "verdict": d["verdict"][0], "u": d["u"][0], "mass": d["mass"][0], "tmax": d["tmax"][0],
            "utmax": d["tmax"][2], "comp": d["comp"][0], "steps": d["steps"][0], "regrids": d["steps"][2],
            "aspherical": d["aspherical"][0], "zeros": " ".join(d["zeros"]), "options": " ".join(opts)}


def main():
    cut = sys.argv.index("--")
    args, opts = sys.argv[1:cut], sys.argv[cut + 1:]
    binary, table = args[0], args[1]
    lo, hi = float(args[2]), float(args[3])

    def flag(name, default):
        return int(args[args.index(name) + 1]) if name in args else default

    rounds, points, procs = flag("--rounds", 8), flag("--points", 7), flag("--procs", 7)
    swap = "--mutate=swap" in args

    def side(row):
        v = row["verdict"]
        if v not in ("dispersed", "black_hole", "black_hole_nan"):
            print(f"FAIL p = {row['p']}: verdict {v}")
            sys.exit(1)
        return (v == "dispersed") != swap  # True: below the threshold

    new = not os.path.exists(table)
    with open(table, "a", encoding="utf-8", newline="") as fh, ThreadPoolExecutor(procs) as pool:
        w = csv.DictWriter(fh, HEAD, lineterminator="\n")
        if new:
            w.writeheader()

        def batch(ps):
            rows = list(pool.map(lambda p: run(binary, p, opts), ps))
            w.writerows(rows)
            fh.flush()
            return rows

        a, b = batch([lo, hi])
        if not side(a) or side(b):
            print(f"FAIL ends: p = {lo} gave {a['verdict']}, p = {hi} gave {b['verdict']}")
            return 1
        for k in range(rounds):
            ps = [lo + (hi - lo) * i / (points + 1) for i in range(1, points + 1)]
            ps = sorted({p for p in ps if lo < p < hi})
            if not ps:
                break
            below = [side(r) for r in batch(ps)]
            i = below.index(False) if False in below else len(below)
            lo, hi = ([lo] + ps)[i], (ps + [hi])[i]
            print(f"round {k + 1}: p* in [{lo!r}, {hi!r}], width {(hi - lo) / lo:.2e}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
