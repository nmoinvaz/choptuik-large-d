#!/usr/bin/env python3
"""low_pair.py: the slowest growing pair of the test field on echoing solutions at D = infinity (#1326).

The pair is written lam +- i w: lam is the test field's rate (a spherical mode has L = lam + 2) and w its frequency.  The stored values are those of
solver/inner_conv/data/mode_field.csv (solutions 2 to 11) and solver/newmath/chain_high.csv (12 and 15).

    low_pair.py forecast [--check] [--mutate=data]    five fits through the stored values of solutions 6 to 15, evaluated at 16 to 30, to
                                                      solver/newmath/low_pair_forecast.csv; --check recomputes and compares, and must fail with --mutate=data

The spread of the five fits is a spread over fit choices, not an error bar.
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path[:0] = [os.path.join(ROOT, "solver", "proof"), os.path.join(ROOT, "solver", "inner_conv")]
OPT = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPT.get("mutate", "")
FORECAST = os.path.join(HERE, "low_pair_forecast.csv")
TARGETS = (16, 18, 20, 22, 25, 30)
FORMS = dict(
    lnk=lambda k, w: [1.0, math.log(k), 1.0 / k],
    invk=lambda k, w: [1.0, 1.0 / k, 1.0 / k ** 2],
    invw=lambda k, w: [1.0, 1.0 / w, 1.0 / w ** 2],
    lnw=lambda k, w: [1.0, math.log(w), 1.0 / w],
    sqrtk=lambda k, w: [1.0, k ** -0.5, 1.0 / k],
)


def table(*path):
    with open(os.path.join(ROOT, *path), newline="") as f:
        return list(csv.DictReader(f))


def omegas():
    return {int(r["solution"]): float(r["omega"]) for r in table("solver", "inner_conv", "data", "ladder_law_states.csv")}


def stored():
    """{solution: (lam, w)} of the slowest growing pair"""
    out = {}
    for r in table("solver", "inner_conv", "data", "mode_field.csv"):
        k, lam, w = int(r["solution"]), float(r["rate_re"]) - 2, float(r["rate_im"])
        if r["role"] == "spherical" and lam > 1e-3 and w > 1e-3 and (k not in out or lam < out[k][0]):
            out[k] = (lam, w)
    for r in table("solver", "newmath", "chain_high.csv"):
        if r["pair"] == "1":
            out[int(r["solution"])] = (float(r["rate"]) - 2, float(r["swing"]))
    return out


def forecast_rows():
    import la
    known, om = stored(), omegas()
    if MUT == "data":
        known[10] = (known[10][0] + 1e-3, known[10][1])
    use = sorted(k for k in known if k >= 6)
    rows = []
    for name, form in FORMS.items():
        design = [form(k, om[k]) for k in use]
        fits = [la.lstsq(design, [known[k][i] for k in use], cov=False).x for i in (0, 1)]
        miss = max(abs(sum(c * b for c, b in zip(fits[0], form(k, om[k]))) - known[k][0]) for k in use)
        for k in TARGETS:
            lam, w = (float(sum(c * b for c, b in zip(x, form(k, om[k])))) for x in fits)
            rows.append([name, str(k), f"{lam:.5f}", f"{w:.5f}", f"{miss:.1e}"])
        zero = next((k for k in range(16, 51) if sum(c * b for c, b in zip(fits[0], form(k, om[k]))) < 0), None)
        rows.append([name, "first_negative", "" if zero is None else str(zero), "", ""])
    return rows


def write(path, head, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)


def forecast():
    rows = forecast_rows()
    head = ["form", "solution", "lam", "freq", "largest_miss_on_6_to_15"]
    if "check" in OPT:
        with open(FORECAST, newline="") as f:
            old = list(csv.reader(f))
        ok = old == [head] + rows
        print("PASS" if ok else "FAIL", "forecast against", os.path.relpath(FORECAST, ROOT))
        return 0 if ok else 1
    write(FORECAST, head, rows)
    for r in rows:
        print(*r)
    return 0


def main():
    if ARGS[:1] == ["forecast"]:
        return forecast()
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
