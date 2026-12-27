#!/usr/bin/env python3
"""lambda = 1/gamma's limit and 1/n coefficients from the readings at D 250 and up (data/gamma_form_s.csv), n = D - 2.

Each fit is the polynomial in 1/n through its points, solved at 60 digits: as many powers as points, with the constant
free (its value at 1/n = 0 is lambda(infinity)) or fixed at 2. The fits are all points, and all but one of the ends (the
lowest D, the highest D, both). Their spread is a spread over fit choices, not a bound.

    cd hp && python3 gamma_form_s_fit.py                    prints the fits and writes data/gamma_form_s_fit.csv
    cd hp && python3 gamma_form_s_fit.py --verify           refits and compares with the committed table
    cd hp && python3 gamma_form_s_fit.py planted [--mutate=log|noise]
        the same fits on lambda values made from known coefficients: the readings' own, continued by six more powers that
        grow by the last ratio, with a constant of 2 + 1e-13 and rounding noise of 1e-21. The constant must come back
        within twice the spread and within 1e-17. The controls must fail it: log adds 1e-3 log(n)/n^2, noise is 1e-16
    cd hp && python3 gamma_form_s_fit.py terms [--verify] [--mutate=analytic]
        data/gamma_form_s_terms.csv: what a term of size 1 outside the series, such as log(n)/n^2, does to the four free
        constants, and the largest size whose spread still hides in the readings' own. The control puts 1/n^2 in its
        place, which the series holds, and must fail: it spreads nothing
    cd hp && python3 gamma_form_s_fit.py neighbors [--mutate=noisy]
        each reading at D 114 to 300 against the polynomial in 1/n through the 14 others nearest to it in log n. The largest
        miss must be 1e-20 or less. The control puts back the reading at D 170, which export_gamma_form_s.py leaves out
        because its determinant is noisy (state at M 64), and must fail
"""
import csv
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "data", "gamma_form_s.csv")
OUT = os.path.join(HERE, "data", "gamma_form_s_fit.csv")
TERMS = os.path.join(HERE, "data", "gamma_form_s_terms.csv")
COLS = ["points", "constant", "D_min", "D_max", "powers", "lam_inf_minus_2", "a1", "a2", "a3"]
mp.mp.dps = 60


def readings():
    with open(SRC, newline="") as fh:
        return [(mp.mpf(r["D"]), mp.mpf(r["lam"])) for r in csv.DictReader(fh) if float(r["D"]) >= 250]


def neighbors(mutate):
    with open(SRC, newline="") as fh:
        pts = [(mp.mpf(r["D"]), mp.mpf(r["lam"])) for r in csv.DictReader(fh)]
    if mutate:
        pts.append((mp.mpf(170), mp.mpf("2.01693367869185393184782158472")))
    worst = mp.mpf(0)
    for D, lam in sorted(p for p in pts if 114 <= p[0] <= 300):
        near = sorted((p for p in pts if p[0] != D), key=lambda p: abs(mp.log((p[0] - 2) / (D - 2))))[:14]
        x, xs = 1 / (D - 2), [1 / (d - 2) for d, _ in near]
        miss = mp.fsum(v * mp.fprod((x - b) / (a - b) for b in xs if b != a) for a, (_, v) in zip(xs, near)) - lam
        worst = max(worst, abs(miss))
        print(f"D {mp.nstr(D, 6).removesuffix('.0')}: {mp.nstr(miss, 2)}")
    ok = worst <= mp.mpf("1e-20")
    print(f"largest miss {mp.nstr(worst, 2)}: {'pass' if ok else 'FAIL'}" + (f" (mutate={mutate})" if mutate else ""))
    return 0 if ok else 1


def solve(pts, first):
    """the coefficients of n^-first, n^-(first + 1), ... of lambda - 2 through the points"""
    K = len(pts)
    A = mp.matrix(K, K)
    b = mp.matrix(K, 1)
    for i, (D, lam) in enumerate(pts):
        b[i] = lam - 2
        for j in range(K):
            A[i, j] = (D - 2) ** -(j + first)
    return list(mp.lu_solve(A, b))


def subsets(pts):
    return (("all", pts), ("without the lowest D", pts[1:]), ("without the highest D", pts[:-1]), ("without both", pts[1:-1]))


def fits(pts):
    out = []
    for name, sub in subsets(pts):
        for const in ("free", "2"):
            c = solve(sub, 0 if const == "free" else 1)
            inf, a = (c[0], c[1:]) if const == "free" else (mp.mpf(0), c)
            out.append(dict(points=name, constant=const, D_min=mp.nstr(sub[0][0], 6).removesuffix(".0"),
                            D_max=mp.nstr(sub[-1][0], 6).removesuffix(".0"), powers=str(len(sub)),
                            lam_inf_minus_2=mp.nstr(inf, 3) if const == "free" else "", a1=mp.nstr(a[0], 13), a2=mp.nstr(a[1], 10),
                            a3=mp.nstr(a[2], 8)))
    return out


def table(rows):
    print("| points | constant | D | powers | λ(∞) − 2 | a₁ | a₂ | a₃ |\n|---|---|---|---|---|---|---|---|")
    for r in rows:
        print(f"| {r['points']} | {r['constant']} | {r['D_min']}–{r['D_max']} | {r['powers']} | {r['lam_inf_minus_2'] or '-'} "
              f"| {r['a1']} | {r['a2']} | {r['a3']} |")


def planted(mutate):
    import random
    rng = random.Random(1323)
    pts = readings()
    c = solve(pts, 1)
    ratio = c[-1] / c[-2]
    for _ in range(6):
        c.append(c[-1] * ratio)
    plant = mp.mpf("1e-13")
    noise = mp.mpf("1e-16" if mutate == "noise" else "1e-21")
    made = []
    for D, _ in pts:
        n = D - 2
        lam = 2 + plant + mp.fsum(a / n ** (k + 1) for k, a in enumerate(c)) + noise * rng.uniform(-1, 1)
        if mutate == "log":
            lam += mp.mpf("1e-3") * mp.log(n) / n ** 2
        made.append((D, lam))
    free = [solve(sub, 0)[0] for _, sub in subsets(made)]
    spread = max(free) - min(free)
    miss = abs(free[0] - plant)
    ok = miss <= 2 * spread and miss <= mp.mpf("1e-17")
    print(f"planted constant 2 + {mp.nstr(plant, 2)}: read {mp.nstr(free[0], 4)}, miss {mp.nstr(miss, 2)}, spread {mp.nstr(spread, 2)} "
          f"over {len(free)} fits: {'pass' if ok else 'FAIL'}" + (f" (mutate={mutate})" if mutate else ""))
    return 0 if ok else 1


def term_rows(pts, mutate=""):
    """per outside term: the shift of the all-points constant and the spread of the four, at size 1; linear in the size"""
    terms = (("n^(-3/2)", lambda n: n ** mp.mpf("-1.5")), ("n^(-5/2)", lambda n: n ** mp.mpf("-2.5")),
             ("log(n)/n", lambda n: mp.log(n) / n), ("log(n)/n^2", lambda n: mp.log(n) / n ** 2),
             ("log(n)/n^3", lambda n: mp.log(n) / n ** 3))
    if mutate == "analytic":
        terms = (("1/n^2", lambda n: n ** -2),)
    own = [solve(sub, 0)[0] for _, sub in subsets(pts)]
    spread = max(own) - min(own)
    out = []
    for name, f in terms:
        c = [solve(sub, 0)[0] for _, sub in subsets([(D, 2 + f(D - 2)) for D, _ in pts])]
        wide = max(c) - min(c)
        out.append(dict(term=name, shift=mp.nstr(c[0], 3), spread=mp.nstr(wide, 3), readings_spread=mp.nstr(spread, 3),
                        size_hidden=mp.nstr(spread / wide, 2) if wide > mp.mpf("1e-40") else "any",
                        shift_hidden=mp.nstr(abs(c[0]) * spread / wide, 2) if wide > mp.mpf("1e-40") else ""))
    return out


def cmd_terms(verify, mutate):
    rows = term_rows(readings(), mutate)
    print("| term of size 1 | shift of λ(∞) | spread | size the readings hide | its shift |\n|---|---|---|---|---|")
    for r in rows:
        print(f"| {r['term']} | {r['shift']} | {r['spread']} | {r['size_hidden']} | {r['shift_hidden']} |")
    seen = all(r["size_hidden"] != "any" and mp.mpf(r["size_hidden"]) < mp.mpf("1e-6") for r in rows)
    print("terms: every one would show at size 1e-6" if seen else "terms: FAIL, one spreads nothing")
    if mutate or not seen:
        return 0 if seen else 1
    if verify:
        with open(TERMS, newline="") as fh:
            same = list(csv.DictReader(fh)) == rows
        print(f"verify: {len(rows)} terms, {'equal' if same else 'DIFFERENT'}")
        return 0 if same else 1
    with open(TERMS, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return 0


def main():
    args = sys.argv[1:]
    mutate = next((a.split("=", 1)[1] for a in args if a.startswith("--mutate=")), "")
    if mutate not in ("", "log", "noise", "analytic", "noisy"):
        print("--mutate takes log, noise, analytic or noisy")
        return 2
    if "terms" in args:
        return cmd_terms("--verify" in args, mutate)
    if "planted" in args:
        return planted(mutate)
    if "neighbors" in args:
        return neighbors(mutate)
    rows = fits(readings())
    if "--verify" in args:
        with open(OUT, newline="") as fh:
            same = list(csv.DictReader(fh)) == rows
        print(f"verify: {len(rows)} fits, {'equal' if same else 'DIFFERENT'}")
        return 0 if same else 1
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    table(rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
