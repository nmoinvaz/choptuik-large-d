"""Is the squared swing of the lowest pair smooth through the meeting where the swing is not? Polynomials in e = 1/(D - 2)
through the stored rows of solver/newmath/chain_finite_pairs.csv (exact interpolation through degree + 1 rows, no
least squares), for the swing and for its square. Each reaches back from the lowest swinging row: its zero is the
predicted meeting, and its square (or itself) at the real-side row is compared with the stored value.

  large_d_rates_swing.py            write data/large_d_rates_swing.csv and print it
  large_d_rates_swing.py --check    the stored file equals a recomputation; exit 1 if not
  --mutate=shift                    moves one stored row by 1%: --check must exit 1
"""
import csv, os, sys
from mpmath import mp, mpf, matrix, lu_solve, polyroots, sqrt

HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "data", "large_d_rates_swing.csv")
SOLVED = {2: 19.2351, 3: 25.7068, 4: 32.2759}
MUT = next((a.split("=")[1] for a in sys.argv if a.startswith("--mutate=")), "")
mp.dps = 30


def rows():
    out = {}
    for r in csv.DictReader(open(os.path.join(HERE, "..", "newmath", "chain_finite_pairs.csv"))):
        s, D = int(r["solution"]), float(r["D"])
        if r["kind"] in ("pair", "real") and (s, D) not in out: out[s, D] = float(r["sq"])
    if MUT == "shift": out[2, 20.4744] *= 1.01
    return out


def interpolate(x, y):
    n = len(x); c = lu_solve(matrix([[xi ** k for k in range(n)] for xi in x]), matrix(y)); return [c[k] for k in range(n)]


def table():
    R = rows(); out = []
    for s in SOLVED:
        D = sorted((d for (t, d) in R if t == s), reverse=True); pair = [d for d in D if R[s, d] > 0]; real = [d for d in D if R[s, d] < 0][0]
        for var in ("swing", "sq"):
            for deg in range(1, len(pair)):
                use = pair[-(deg + 1):]; e = [mpf(1) / (mpf(d) - 2) for d in use]
                y = [sqrt(R[s, d]) if var == "swing" else mpf(R[s, d]) for d in use]; c = interpolate(e, y)
                roots = [z.real for z in polyroots(c[::-1], maxsteps=200, extraprec=60) if abs(z.imag) < 1e-12 and z.real > e[-1]] if deg else []
                m = 2 + 1 / min(roots) if roots else None
                p = sum(c[k] * (mpf(1) / (mpf(real) - 2)) ** k for k in range(len(c))); at = p ** 2 if var == "swing" else p
                out.append([s, var, deg, " ".join(str(d) for d in use), "" if m is None else f"{float(m):.4f}", SOLVED[s],
                            "" if m is None else f"{float(m) - SOLVED[s]:+.4f}", real, f"{float(at):+.6f}", f"{R[s, real]:+.6f}"])
    return [["solution", "variable", "degree", "rows_D", "meeting_D", "solved_D", "meeting_miss", "real_row_D", "real_row_predicted_sq", "real_row_stored_sq"]] + out


if __name__ == "__main__":
    T = table()
    if "--check" in sys.argv:
        old = [r for r in csv.reader(open(OUT))]; new = [[str(x) for x in r] for r in T]
        bad = [i for i, (a, b) in enumerate(zip(old, new)) if a != b] + ([-1] if len(old) != len(new) else [])
        print("FAIL: stored rows differ from the recomputation at rows", bad) if bad else print("PASS: large_d_rates_swing.csv reproduces")
        sys.exit(1 if bad else 0)
    w = csv.writer(open(OUT, "w", newline=""), lineterminator="\n"); w.writerows(T)
    for r in T: print(*r, sep="  ")
