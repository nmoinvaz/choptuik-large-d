#!/usr/bin/env python3
"""The constraint of solved states with its sign, along a walk: where it goes through zero, its size says nothing of the resolution.

    python3 solver/rt/rt_constraint_sign.py STATE.rts ... [-o solver/rt/rt_constraint_sign.csv] [--table=solver/rt/rt_low_end.csv] [--mutate=o1]

The states come in any order and are taken by M and then by mu. At each node the constraint C(t) (Omega_1^+ - Omega_1^- over 2 xi, by
rt_shoot_check.py's equations and not by the solver's) is a curve in t. The sign follows the shape: it changes where the curve at all nodes
together has a negative cosine with that of the state before, so the first state of each M is + by convention. Exit 1 when a size is off by more
than 5% from the table's, which rtshoot wrote; --mutate=o1 changes a coefficient of the equations by 0.1% and must do so.

The states of notes/RT_LOW_END.md are in the raw-data repository, I1328-dh170/states_dh610_dh370.tar.xz.
"""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from rt_shoot_check import Eqs, unpack  # noqa: E402


def curves(path, mut):
    D, mu, M, nodes, _, st, _ = unpack(path)
    q = Eqs(D, mu, M, mut)
    out = []
    for x, y in zip(nodes, st):
        a, b, *_ = q.rest(x, y)
        d = q.rhs(x, y.ravel()).reshape(7, M)
        out.append(q.dt(y[0]) + mu * x * d[0] + mu * y[0] + (a - b) / (2 * x))
    return M, mu, D, nodes, np.array(out)


def main(argv):
    kw = dict(a[2:].split("=", 1) for a in argv if a.startswith("--"))
    out = argv[argv.index("-o") + 1] if "-o" in argv else os.path.join(HERE, "rt_constraint_sign.csv")
    files = [a for a in argv if a.endswith(".rts")]
    table = {(int(r["M"]), round(float(r["mu"]), 12)): r for r in csv.DictReader(open(kw.get("table", os.path.join(HERE, "rt_low_end.csv")), newline=""))}
    rows, off, last, sign = [], 0, None, 1
    for M, mu, D, nodes, c in sorted((curves(f, kw.get("mutate")) for f in files), key=lambda r: r[:2]):
        same = last is not None and last[0] == M
        cos = float((c.ravel() @ last[1].ravel()) / np.linalg.norm(c) / np.linalg.norm(last[1])) if same else None
        sign = (sign if cos > 0 else -sign) if same else 1
        size, r = float(np.abs(c).max()), table.get((M, round(mu, 12)))
        ref = float(r["constraint"]) if r else None
        bad = ref is None or abs(size / ref - 1) > 0.05
        off += bad
        rows.append(dict(M=M, mu=repr(mu), D=repr(D), Delta=r["Delta"] if r else "", constraint=f"{sign * size:+.3e}", node=nodes[int(np.abs(c).max(axis=1).argmax())],
                         cosine="" if cos is None else f"{cos:+.4f}", table="" if ref is None else r["constraint"]))
        print(" ".join(str(v) for v in rows[-1].values()), "OFF" if bad else "ok")
        last = M, c
    if "mutate" not in kw:
        with open(out, "w", newline="") as f:
            w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    print(f"{len(rows)} states, {off} off by more than 5%")
    return 1 if off or not rows else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
