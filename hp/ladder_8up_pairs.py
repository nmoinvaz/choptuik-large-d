#!/usr/bin/env python3
"""Delta and the harmonics of pairs of stored states, as a table (#1326).

    python3 ladder_8up_pairs.py LIST.csv OUT.csv STATES

LIST.csv has the columns solution,what,state_a,state_b and, if wanted, note, which is copied to the table: two states of one solution at one D, such as a state on M 32 and on M 48, or
a state before and after a restart, as paths under STATES. With STATES the folder I1326-win2-ladder of the raw-data repository,

    python3 ladder_8up_pairs.py STATES/pairs_restart.csv data/ladder_8up_restart.csv STATES
    python3 ladder_8up_pairs.py STATES/pairs_grid.csv data/ladder_8up_grid.csv STATES

write the two tables made with it. Each row of OUT.csv gives D, the two M, state_b's harmonics left free, both Delta from all the states'
parts, their difference, and the largest change of a harmonic both states have, over the largest harmonic of its block. The blocks
are p1, c0, then p, m and c at each shared node, then m_h; p, m and m_h have odd harmonics, c0 and c even ones.
"""
import csv
import sys
import os

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

from octo_corrector import load_o  # noqa: E402


def read(path):
    """(harmonics by block, meta, Delta) of a stored state"""
    z, m = load_o(path)
    M, nodes = int(m["M"]), list(m["nodes"])
    with mp.workdps(60):
        Delta = mp.fsum(mp.mpf(float(q[-1])) for q in z)
    v = sum(np.asarray(q) for q in z[::-1])
    names = [("p1", True), ("c0", False)] + [(f"{f}{x:g}", f != "c") for x in nodes for f in "pmc"] + [("mh", True)]
    th = np.pi * np.arange(M) / M
    out = {}
    for i, (name, odd) in enumerate(names):
        b = v[i * M:(i + 1) * M]
        out[name] = {n: (2.0 if n else 1.0) / M * complex(b @ np.cos(n * th), b @ np.sin(n * th)) for n in range(1 if odd else 0, M, 2)}
    return out, m, Delta


def change(a, b):
    worst = 0.0
    for name in set(a) & set(b):
        big = max(abs(q) for q in a[name].values())
        worst = max(worst, max(abs(a[name][n] - b[name][n]) for n in set(a[name]) & set(b[name])) / big)
    return worst


def main(argv):
    under = lambda p: os.path.join(argv[2], p)      # noqa: E731
    with open(argv[1], "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["solution", "D", "what", "M_a", "M_b", "kf", "Delta_a", "Delta_b", "change", "harmonic_change", "state_a", "state_b", "note"])
        for r in csv.DictReader(open(argv[0])):
            (a, ma, da), (b, mb, db) = read(under(r["state_a"])), read(under(r["state_b"]))
            if abs(ma["D"] - mb["D"]) > 1e-9:
                raise SystemExit(f"two D: {r['state_a']} at {ma['D']}, {r['state_b']} at {mb['D']}")
            w.writerow([r["solution"], f"{mb['D']:g}", r["what"], ma["M"], mb["M"], mb.get("kfreeze"), mp.nstr(da, 20), mp.nstr(db, 20),
                        mp.nstr(db - da, 3), f"{change(a, b):.1e}", r["state_a"], r["state_b"], r.get("note", "")])
    print(f"{argv[1]}: written")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
