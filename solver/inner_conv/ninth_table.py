#!/usr/bin/env python3
"""ninth_table.py OUT.csv N=STATE.npz... [N+=STATE.npz...]: the rows of solutions 8 and 9 in D, with the columns of data/conv_weak2.csv (#1326).

The states of one solution at one D make one row, read from the file of the largest M, then J, at a = 0.030. jstep is weak2.py's for that state. A state given as N+= only enters step_M: jstep at M = 29 needs more memory than the
machine had. step_M is the largest
change of Delta between consecutive M at a = 0.030 (at each M the largest J), step_a the largest change from a = 0.030 at M 17 to another a. err is the largest of the
three: a spread over sizes and parameters, not a bound. A blank was not solved; err is blank where only one M was solved. A state with |R| of 1e-12 or more stops the run.
data/conv_ninth.csv is made by scripts/table.sh of the raw-data folder I1326-ninth-mm5, which names its states."""
import sys

import numpy as np

import weak2
from conv_fast import ConvF

START = {8: "blend of solutions 3 to 7 at D 74 (conv_weak2.csv); other D walked from it", 9: "blend of solutions 4 to 8 at D 74, reduced on three directions, then two"}


def main(out, specs):
    weak2.ConvV = ConvF; got = {}
    for spec in specs:
        n, path = spec.split("=", 1); only = n.endswith("+"); n = n.rstrip("+"); z = np.load(path); e = float(z["e"]); s = ConvF(int(z["M"]), int(z["J"]), float(z["a"]), e); x = z["x"]
        R = np.linalg.norm(s.res(x)); assert R < 1e-12, (path, R); got.setdefault((int(n), 0.0 if e == 0 else round(2 + 1 / e, 6)), []).append((s, x, R, 2 * np.pi / x[s.n], only))
    rows = ["D,solution,a,M,J,Delta,A,omega,h3_over_A,R,jstep,step_M,step_a,err,grade,start"]
    for (n, D), states in sorted(got.items(), key=lambda v: (v[0][0], v[0][1] or np.inf)):
        base = {}
        for t in sorted((t for t in states if t[0].a == 0.03), key=lambda t: (t[0].M, t[0].J)): base[t[0].M] = t
        Ms = sorted(base); s, x, R, Delta = [base[m] for m in Ms if not base[m][4]][-1][:4]; j = weak2.jstep(s, x); Y = s.unpack(x)[0][0, s.o[s.p]]
        sm = max((abs(base[b][3] - base[a][3]) for a, b in zip(Ms, Ms[1:])), default=None); sa = max((abs(t[3] - base[17][3]) for t in states if t[0].a != 0.03), default=None)
        f = lambda v: "" if v is None else f"{v:.1e}"
        rows.append(f"{'inf' if D == 0 else f'{D:.10g}'},{n},{s.a},{s.M},{s.J},{Delta:.10f},{abs(Y[0]):.7f},{x[s.n]:.9f},{abs(Y[1] / Y[0]):.5f},{R:.1e},{j:+.1e},{f(sm)},{f(sa)},"
                    f"{f(None if sm is None else max(v for v in (abs(j), sm, sa) if v is not None))},\"series, preliminary\",\"{START[n]}\"")
        print(rows[-1], flush=True)
    open(out, "w", newline="").write("\r\n".join(rows) + "\r\n"); return 0


if __name__ == "__main__": sys.exit(main(sys.argv[1], sys.argv[2:]))
