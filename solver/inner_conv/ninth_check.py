#!/usr/bin/env python3
"""ninth_check.py OUT.csv CAND_M1.npz CAND_M2.npz N=STATE.npz... [--mutate=known|parity]: is the candidate one of the solutions N (#1326)?

All states at one D. The center profile Y(0, .) of CAND_M2 is compared with that of each N at the same phase (Re Y_(0,1) = 0, the better of the two signs, which are
half a period apart), padded with zeros to the larger M. It differs when the distance is at least 10 times the candidate's own change from CAND_M1 to CAND_M2.
A known solution at half or a third of the period would leave the candidate's first harmonic small: it must be the largest. Exit 1 when one test fails.
data/conv_ninth_check.csv: CAND_M1 and CAND_M2 are the ninth at D 74, M 21 and 25, J 150.
--mutate=known: the candidate is replaced by the last N; parity: its first harmonic is divided by 100. Each must fail."""
import sys

import numpy as np

from conv_v import ConvV


def center(path):
    z = np.load(path); s = ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])); x = z["x"]; R = np.linalg.norm(s.res(x)); assert R < 1e-12, (path, R)
    return s.unpack(x)[0][0, s.o[s.p]], float(z["e"])


def dist(p, q):
    n = max(len(p), len(q)); p, q = np.pad(p, (0, n - len(p))), np.pad(q, (0, n - len(q))); return min(np.linalg.norm(p - q), np.linalg.norm(p + q))


def main():
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; mut = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--")).get("mutate")
    others = {int(k): center(p) for k, p in (v.split("=", 1) for v in a[3:])}; (p1, e1), (p2, e2) = center(a[1]), center(a[2])
    if mut == "known": p1 = p2 = others[max(others)][0]
    if mut == "parity": p1, p2 = p1.copy(), p2.copy(); p1[0] /= 100; p2[0] /= 100
    assert all(abs(e - e1) < 1e-12 for _, e in others.values()) and abs(e1 - e2) < 1e-12, "one D for all"
    own = dist(p1, p2); rows = ["against,distance,own_change_between_M,ratio,verdict"]; bad = 0
    for n, (p, _) in sorted(others.items()):
        d = dist(p2, p); ok = d >= 10 * own and d > 0; bad += not ok; rows.append(f"{n},{d:.4e},{own:.4e},{d / max(own, 1e-300):.3g},{'differs' if ok else 'SAME'}")
    top = np.abs(p2[1:]).max() / abs(p2[0]); ok = top < 1; bad += not ok; rows.append(f"harmonic,{top:.4e},,,{'first is largest' if ok else 'FIRST IS SMALL'}")
    open(a[0], "w", newline="").write("\r\n".join(rows) + "\r\n"); print("\n".join(rows)); print("PASS" if not bad else f"{bad} FAILED"); return 1 if bad else 0


if __name__ == "__main__": sys.exit(main())
