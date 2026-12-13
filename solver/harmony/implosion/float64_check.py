"""Independent coarse check of the table's r^(n)(gamma): the float64 scipy DOP853 integrator of shoot_pilot.py, a separate
transcription of the same ODE and a separate integrator, must classify the right half-branch as D_W at r - delta and as D_Z
at r + delta, where r is the table's value. It cannot test digits beyond its own accuracy (about 3e-9 at gamma 7/5, n = 3),
so delta defaults to 1e-6. With --mutate it shifts r by 10 delta first: the check must then fail (exit 1).
Usage: float64_check.py table.jsonl [more.jsonl ...] [--delta 1e-6] [--mutate]
Run as: nice -n 10 python3 -I float64_check.py ..."""
import sys, os, argparse, importlib
from fractions import Fraction

ap = argparse.ArgumentParser()
ap.add_argument("files", nargs="+")
ap.add_argument("--delta", type=float, default=1e-6)
ap.add_argument("--mutate", action="store_true")
ap.add_argument("--offset", action="store_true", help="also bisect float64's own switch point")
ap.add_argument("--window", type=float, default=2e-3)
a = ap.parse_args()
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import implosion_table as it                       # its final_table() takes the later file's entry over a failed one

rows = [r for r in it.final_table(a.files)[0] if r["status"] == "OK"]
rows.sort(key=lambda r: (Fraction(r["gamma"]), r["n"]))
sp = None
fails = 0
for r in rows:
    sys.argv = ["x", str(float(Fraction(r["gamma"])))]       # shoot_pilot reads gamma when it is imported
    sp = importlib.import_module("shoot_pilot") if sp is None else importlib.reload(sp)
    v = float(r["B"]["lo"]) + (10*a.delta if a.mutate else 0.0)       # the decimal string, rounded once
    NT = 20 + 10*r["n"]
    lo = sp.run(v - a.delta, -1, NT=NT)[0]       # shoot_pilot's side -1 is shoot_mp's +1
    hi = sp.run(v + a.delta, -1, NT=NT)[0]
    ok = (lo, hi) == ("D_W", "D_Z")
    fails += not ok
    print(f"gamma {r['gamma']:>5} n {r['n']:>2}  r = {v:.15f}  at r - delta {lo}, at r + delta {hi}  {'ok' if ok else 'FAIL'}",
          flush=True)
if a.offset:
    print("float64 switch point against the table's value (bisection of shoot_pilot's classification in r +- window):")
    worst = {}
    for r in rows:
        sys.argv = ["x", str(float(Fraction(r["gamma"])))]
        sp = importlib.reload(sp)
        v = float(r["B"]["lo"])
        NT = 20 + 10*r["n"]
        lo, hi = v - a.window, v + a.window
        cl, ch = sp.run(lo, -1, NT=NT)[0], sp.run(hi, -1, NT=NT)[0]
        if (cl, ch) != ("D_W", "D_Z"):
            print(f"gamma {r['gamma']:>5} n {r['n']:>2}  no D_W to D_Z switch in the window: ends {cl}, {ch}")
            continue
        for _ in range(60):
            mid = (lo + hi)/2
            if sp.run(mid, -1, NT=NT)[0] == "D_W":
                lo = mid
            else:
                hi = mid
        d = abs((lo + hi)/2 - v)
        worst[r["n"]] = max(worst.get(r["n"], 0.0), d)
        print(f"gamma {r['gamma']:>5} n {r['n']:>2}  float64 switch {(lo + hi)/2:.15f}  |float64 - table| = {d:.2e}", flush=True)
    print("largest offset by n:", {n: f"{d:.1e}" for n, d in sorted(worst.items())})
print(f"delta {a.delta:g}{' (mutated: r shifted by 10 delta)' if a.mutate else ''}: {len(rows)} entries, {fails} failures")
sys.exit(1 if fails else 0)
