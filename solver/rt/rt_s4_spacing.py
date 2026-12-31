#!/usr/bin/env python3
"""rt_s4_spacing.py: the period of solution 4 against even spacing, 2 Delta_3 - Delta_2, at fixed D (#1326).

    rt_s4_spacing.py forecast [--write=CSV | --check=CSV] [--mutate=step]     before solving: from solutions 2, 3 and solution 4 down to D 3.9
    rt_s4_spacing.py score    [--write=CSV | --check=CSV] [--mutate=step]     every solved point of solution 4 against even spacing

Delta_2 and Delta_3 at a D are cubics through the four nearest solved rows of hp/data/solutions_all_D.csv, in 1/D from D 3.5 up and in
sqrt(D - 3) below; "interp" is how far the same cubic in D lands from it, a size and not a bound.  "even" is 2 Delta_3 - Delta_2.  "shifted" adds
the amount by which solution 4 misses "even", carried on as a straight line in D through its points at D 4 and 3.9.
--check compares with a stored CSV and exits 1 if a value differs by more than 2e-6; --mutate=step takes 3 Delta_3 - 2 Delta_2 and must fail.
hp/data/spacing_s4_forecast.csv is `rt_s4_spacing.py forecast --write=hp/data/spacing_s4_forecast.csv`, and hp/data/spacing_s4.csv is
`rt_s4_spacing.py score --write=hp/data/spacing_s4.csv`, both from the repository's root.
"""
import csv
import io
import math
import sys

ALL, FOURTH = "hp/data/solutions_all_D.csv", "hp/data/points_rt_fourth.csv"
TARGETS = [3.8, 3.7, 3.6, 3.5, 3.4, 3.3, 3.2]


def solved(sol):
    with open(ALL) as f:
        return sorted({float(r["D"]): float(r["Delta"]) for r in csv.DictReader(f) if r["solution"] == sol and r["best"] == "1" and r["grade"] == "solved" and r["D"] != "inf"}.items())


def cubic(points, D, var):
    x = var(D)
    near = sorted(points, key=lambda p: abs(var(p[0]) - x))[:4]
    return sum(v * math.prod((x - var(b)) / (var(d) - var(b)) for b, _ in near if b != d) for d, v in near)


def period(points, D):
    var = (lambda d: 1 / d) if D >= 3.5 else (lambda d: math.sqrt(d - 3))
    v = cubic(points, D, var)
    return v, abs(cubic(points, D, lambda d: d) - v)


def even(second, third, D, mutate):
    (a, ea), (b, eb) = period(second, D), period(third, D)
    return a, b, (3 * b - 2 * a if mutate == "step" else 2 * b - a), ea + 2 * eb


def rows(mode, mutate):
    second, third = solved("2"), solved("3")
    with open(FOURTH) as f: fourth = {float(r["D"]): float(r["Delta"]) for r in csv.DictReader(f)}
    miss = {D: fourth[D] - even(second, third, D, mutate)[2] for D in (4.0, 3.9)}
    head = ["D", "Delta_2", "Delta_3", "even", "interp"] + (["shifted"] if mode == "forecast" else ["Delta_4", "minus_even", "step_34_minus_step_23"])
    out = [head]
    for D in TARGETS if mode == "forecast" else sorted(fourth, reverse=True):
        a, b, e, err = even(second, third, D, mutate)
        line = [f"{D:g}", f"{a:.6f}", f"{b:.6f}", f"{e:.6f}", f"{err:.1e}"]
        if mode == "forecast": line.append(f"{e + miss[3.9] + (miss[3.9] - miss[4.0]) * (3.9 - D) / 0.1:.6f}")
        else: line += [f"{fourth[D]:.6f}", f"{fourth[D] - e:+.6f}", f"{(fourth[D] - b) - (b - a):+.6f}"]
        out.append(line)
    return out


def differs(new, old):
    if len(new) != len(old) or new[0] != old[0]: return True
    return any(abs(float(x) - float(y)) > 2e-6 for r, s in zip(new[1:], old[1:]) for i, (x, y) in enumerate(zip(r, s)) if new[0][i] != "interp")


def main():
    args = [v for v in sys.argv[1:] if not v.startswith("--")]
    kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if args not in (["forecast"], ["score"]): sys.exit(__doc__)
    table = rows(args[0], kw.get("mutate"))
    if "check" in kw:
        with open(kw["check"]) as f: old = list(csv.reader(f))
        bad = differs(table, old)
        print(f"{kw['check']}: {'FAIL, it differs from the values computed now' if bad else f'agrees, {len(old) - 1} rows'}")
        return 1 if bad else 0
    text = io.StringIO()
    csv.writer(text, lineterminator="\n").writerows(table)
    if "write" in kw:
        with open(kw["write"], "w", newline="") as f: f.write(text.getvalue())
    print(text.getvalue(), end="")
    if args[0] == "forecast":
        second, third = solved("2"), solved("3")
        value, D = max((even(second, third, k / 200, kw.get("mutate"))[2], k / 200) for k in range(601, 681))
        print(f"even spacing is largest at D {D:g}, {value:.2f} (read on D 3.005 to 3.4 in steps of 0.005)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
