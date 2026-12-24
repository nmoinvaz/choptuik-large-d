#!/usr/bin/env python3
"""ladder_start.py index with x = 1/(n + c) in place of 1/(n + 1): c by the left-out misfit, then the start (#1326).

    python3 ladder_8up_c.py OUT.npz R.json --states=3:S3.npz,4:S4.npz,5:S5.npz,6:S6.npz --n=7 [--c=3:12] [--use=C] [--leave=N,..]
            [--table=OUT.csv] [--mutate=order]

index weighs the states by 1/(label + 1), so the state of solution n is given the label n + c - 1 and c stays an integer.
For each c every state is left out in turn and predicted from the others. The misfit is |guess - state| / |state| in the
scaled unknowns on the shared nodes, for the whole state and for the horizon block m_h alone, with Delta's error. The c
with the smallest root mean square of the whole-state misfits makes the start for --n, unless --use names one. --leave names
the states left out (all of them by default): the last one alone scores how far each c extrapolates. The table
of R.json is index's. --mutate=order is index's own (each state goes to the wrong number): the misfits must grow many
times over.
Exit 1 when the chosen c misfits by more than 1e-2 (index's bar).
"""
import contextlib
import csv
import io
import os
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

from form_s import scale_s  # noqa: E402
from ladder_start import index  # noqa: E402
from octo_corrector import load_o  # noqa: E402


def shared(path, nodes):
    """(scaled state, horizon slice) on the nodes alone; the others are leading ones"""
    z, m = load_o(path)
    M, own = int(m["M"]), list(m["nodes"])
    drop = len(own) - len(nodes)
    z = sum(np.asarray(q) for q in z[::-1])
    z = np.concatenate([z[:2 * M], z[2 * M + 3 * M * drop:]])
    at = 2 * M + 3 * M * len(nodes)
    return scale_s(z, float(m["D"]), M, len(nodes)), slice(at, at + M)


def run(out, table, states, n, c, mutate):
    o = dict(states=",".join(f"{k + c - 1}:{p}" for k, p in states.items()), n=str(n + c - 1))
    if mutate:
        o["mutate"] = mutate
    with contextlib.redirect_stdout(io.StringIO()) as said:
        try:
            index(out, table, o)
        except SystemExit as e:
            if "does not fit" not in str(e):
                raise
            print(e)
    return said.getvalue()


def main(argv):
    pos = [a for a in argv if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in argv if a.startswith("--"))
    states = {int(k): p for k, p in (s.split(":", 1) for s in opt["states"].split(","))}
    n, mutate = int(opt["n"]), opt.get("mutate", "")
    lo, hi = (int(v) for v in opt.get("c", "3:12").split(":"))
    lefts = [int(k) for k in opt["leave"].split(",")] if "leave" in opt else list(states)
    lists = [load_o(p)[1]["nodes"] for p in states.values()]
    nodes = [x for x in lists[0] if all(any(abs(x - y) < 1e-12 for y in other) for other in lists)]
    rows, score = [], {}
    with tempfile.TemporaryDirectory() as tmp:
        for c in range(lo, hi + 1):
            whole = []
            for left in lefts:
                guess = os.path.join(tmp, "g.npz")
                run(guess, os.path.join(tmp, "q.json"), {k: p for k, p in states.items() if k != left}, left, c, mutate)
                g, _ = shared(guess, nodes)
                z, h = shared(states[left], nodes)
                w = float(np.linalg.norm(g - z) / np.linalg.norm(z))
                hz = float(np.linalg.norm(g[h] - z[h]) / np.linalg.norm(z[h]))
                rows.append([c, left, f"{w:.3e}", f"{hz:.3e}", f"{g[-1] - z[-1]:+.3e}"])
                whole.append(w)
            score[c] = float(np.sqrt(np.mean(np.square(whole))))
            print(f"c {c:2d}: " + "; ".join(f"{r[1]} left out: state {r[2]}, m_h {r[3]}, Delta {r[4]}" for r in rows[-len(lefts):])
                  + f"; rms {score[c]:.3e}")
    best = int(opt.get("use", min(score, key=score.get)))
    if "table" in opt:
        with open(opt["table"], "w", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerows([["c", "left out", "state", "m_h", "Delta error"]] + rows)
    said = run(pos[0], pos[1], states, n, best, mutate)
    print(f"c {best} (rms {score[best]:.3e}) for solution {n}:")
    print(next(line for line in said.splitlines() if line.startswith("D ")).replace(f"solution {n + best - 1} from", f"solution {n}, labels"))
    return 0 if score.get(best, 0.0) < 1e-2 else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
