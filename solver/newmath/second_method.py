#!/usr/bin/env python3
"""second_method.py: solution 5's period from two programs that share no method (notes/FLOW_PERIOD.md, section 5; #1326).

    second_method.py table RAW/I1326-s5exact-win2     second_method.csv from the records of solver/inner_conv/log_chain.py (v5.jsonl, w5.jsonl), which solves the field equations by
                                                      collocation in ln r and a Fourier series in time
    second_method.py --check [--mutate=shift|swap]    each period against the one that flow_period.csv accepts at that D: within its stated error, the last Newton step below 1e-9 and the
                                                      residual below 1e-18; exit 1 on a miss"""
import csv
import json
import sys
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent; OUT = HERE / "second_method.csv"; MUT = next((a[9:] for a in sys.argv if a.startswith("--mutate=")), "")
COLS = ["solution", "D", "period", "harmonics", "radial_degrees", "newton_step", "residual", "start_off"]


def table(raw):
    R = [json.loads(l) for f in ("v5.jsonl", "w5.jsonl") for l in open(Path(raw) / f) if l.strip()]
    with open(OUT, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n"); w.writerow(COLS)
        w.writerows([5, r["D"], r["Delta"], r["M"], r["N"], f"{r['newton_step']:.1e}", f"{r['residual']:.1e}", f"{r['moved']:.1e}"] for r in sorted(R, key=lambda r: float(r["D"])))


def check():
    flow = {float(r["D"]): r for r in csv.DictReader(open(HERE / "flow_period.csv")) if r["solution"] == "5"}; rows = list(csv.DictReader(open(OUT))); bad = len(rows) != 3
    if MUT == "swap": rows[0]["period"], rows[1]["period"] = rows[1]["period"], rows[0]["period"]
    for r in rows:
        f = flow[float(r["D"])]; d = Decimal(r["period"]) + (Decimal("1e-9") if MUT == "shift" else 0) - Decimal(f["period"]); ok = abs(d) < Decimal(f["error"]) and float(r["newton_step"]) < 1e-9 and float(r["residual"]) < 1e-18
        bad += not ok; print("ok  " if ok else "FAIL", f"D {r['D']}: {r['period']} against {f['period']} +- {f['error']}, {d:+.1e} apart")
    print("PASS" if not bad else "FAIL"); return bool(bad)


if __name__ == "__main__":
    sys.exit(check() if "--check" in sys.argv else table(sys.argv[2]) if sys.argv[1:2] == ["table"] else __doc__)
