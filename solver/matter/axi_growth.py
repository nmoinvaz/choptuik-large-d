"""Size of the distortion against tau in near-critical runs at D = 4, 3.9 and 3.8, and its picture (#1335).

    python3 solver/matter/axi_growth.py collect solver/matter/data/axi_growth.csv solver/matter/data/axi_growth_runs.csv
                          solver/matter/data/axi_growth_bisect.csv RUNDIR ...
    python3 solver/matter/axi_growth.py plot solver/matter/data/axi_growth.csv solver/matter/data/axi_growth.svg [--check]
    python3 solver/matter/axi_growth.py check solver/matter/data/axi_growth.csv solver/matter/data/axi_growth_runs.csv
                          [--mutate=shift|pstar]

RUNDIR is what axi_families.py left for one bisection (axi_bisect.py) of the pulse with eps = 0.75 ("prolate") or
-0.75 ("oblate"), named FAMILY_nN_perP_nlL, with N = D - 2, P nodes per e-folding and L even angular degrees:

    python3 axi_bisect.py BIN FAMILY_nN_perP_nlL.csv LO HI --rounds 26 --points 1 -- --n N --nl L --m L+L/2+1
                          --eps EPS --rmax 64 --bh 0.99 --cfl 0.4 --per P --local 1   (24 rounds at P = 80)
    python3 axi_families.py BIN FAMILY_nN_perP_nlL.csv RUNDIR RUNDIR/fits.csv RUNDIR/envelope.csv --min 3

At D = 3.8 the prolate runs that disperse reach a compactness of 0.990, so those bisections take --bh 0.999 and 18
rounds from a bracket 2e-5 wide.

`collect` takes, every 0.25 in tau = -ln(u* - u), the largest size over x = r / (u* - u) <= 1 and over a quarter echo
period to each side of psi_0, psi_2, psi_4, f_2 and f_4.  The first table holds those.  The second has one row per run:
the closest amplitudes on the two sides of the threshold, where the black hole of the one above forms (u, its mass, and
the radius r = (2 mass / 0.99)^(1 / (N - 1)) at which the compactness reached 0.99), and, if the two share enough extrema
of the central field, p*, u*, the echo periods and the last tau.  The third holds every run of every bisection, which
`collect` reads from RUNDIR.csv.

`check` compares the resolutions of each family and D.  p* must agree to 1e-3, and max |psi_2| / |psi_0| and max
|f_2| must agree to a tenth of their largest value over the tau both reach.  --mutate=shift moves one run by 1 in tau
and --mutate=pstar moves its p* by 0.01; both must fail.
"""
import csv
import os
import re
import sys

import numpy as np

# echo period of solution 1, hp/data/solutions_all_D.csv
PERIOD = {"2.0": 3.445452402, "1.9": 3.45848799765963, "1.8": 3.46589606153139}
FIELDS = ["psi0", "psi2", "psi4", "f2", "f4"]
STEP = 0.25


def rows_of(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def write(path, head, rows):
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)


def collect(out, runs_out, bisect_out, folders):
    table, runs, bisections = [], [], []
    for folder in folders:
        folder = folder.rstrip("/\\")
        name = os.path.basename(folder)
        family, n, per, nl = re.fullmatch(r"(\w+?)_n([\d.]+)_per(\d+)_nl(\d+)", name).groups()
        rows = rows_of(folder + ".csv")
        bisections += [[name] + list(r.values()) for r in rows]
        below = max((r for r in rows if r["verdict"] == "dispersed"), key=lambda r: float(r["p"]))
        above = min((r for r in rows if r["verdict"].startswith("black_hole") and float(r["p"]) > float(below["p"])),
                    key=lambda r: float(r["p"]))
        mass = float(above["mass"])
        radius = (2 * mass / 0.99) ** (1 / (float(n) - 1))
        row = [name, family, f"{float(n) + 2:g}", per, nl, below["p"], above["p"], f"{float(above['u']):.6f}",
               f"{mass:.5e}", f"{radius:.5e}"]
        fits = os.path.join(folder, "fits.csv")
        if not os.path.exists(fits):
            runs.append(row + ["", "", "", ""])
            continue
        fit = rows_of(fits)[0]
        end = float(fit["tau_end"])
        data = rows_of(os.path.join(folder, "profile.csv"))
        tau = np.array([float(r["tau"]) for r in data])
        values = {f: np.abs(np.array([float(r[f]) for r in data])) for f in FIELDS}
        half = PERIOD[n] / 4
        c = STEP * np.ceil(half / STEP)
        while c + half <= end:
            use = np.abs(tau - c) <= half
            table.append([name, f"{c:.2f}"] + [f"{values[f][use].max():.5e}" for f in FIELDS])
            c += STEP
        runs.append(row + [fit["pstar"], fit["ustar"], fit["deltas"], f"{end:.3f}"])
    write(out, ["run", "tau"] + FIELDS, table)
    write(runs_out, ["run", "family", "D", "per", "nl", "p_below", "p_above", "u_above", "mass_above", "r_above",
                     "pstar", "ustar", "deltas", "tau_end"], runs)
    write(bisect_out, ["run"] + list(rows[0]), bisections)
    return 0


def picture(source):
    data = {}
    for r in rows_of(source):
        data.setdefault(r["run"], []).append((float(r["tau"]), float(r["psi2"]) / float(r["psi0"]), float(r["f2"])))
    panels = [(k, fam, field) for k, field in enumerate(("psi2 / psi0", "f2")) for fam in ("prolate", "oblate")]
    wide, high, left, top = 430, 250, 60, 50
    tau_max = max(t for v in data.values() for t, _, _ in v)
    colour = {"2.0": "#555555", "1.9": "#1f77b4", "1.8": "#d62728"}
    dash = {("60", "9"): "", ("80", "9"): "6 3", ("60", "11"): "2 2"}
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{2 * (wide + left) + 20}" height="{2 * (high + 50) + top}"'
             f' font-family="sans-serif" font-size="12">', '<rect width="100%" height="100%" fill="white"/>',
             f'<text x="{left}" y="20" font-size="14">Size of the l = 2 distortion near the threshold, against '
             'tau.  Grey D = 4, blue 3.9, red 3.8</text>',
             f'<text x="{left}" y="36">Solid: 60 nodes per e-folding, l to 16.  Dashed: 80 nodes.  '
             'Dotted: l to 20.</text>']
    for k, fam, field in panels:
        x0 = left + (0 if fam == "prolate" else wide + left)
        y0 = top + k * (high + 50)
        column = 1 if k == 0 else 2
        size = 1.05 * max(p[column] for name, v in data.items() for p in v if name.startswith(fam))

        def px(t):
            return x0 + wide * t / tau_max

        def py(v):
            return y0 + high * (1 - v / size)

        parts.append(f'<rect x="{x0}" y="{y0}" width="{wide}" height="{high}" fill="none" stroke="black"/>')
        parts.append(f'<text x="{x0 + 8}" y="{y0 + 18}">{fam}: max |{field}|</text>')
        for i in range(5):
            v = size * i / 4
            parts.append(f'<text x="{x0 - 6}" y="{py(v) + 4:.1f}" text-anchor="end">{v:.3f}</text>')
        for t in range(0, int(tau_max) + 1, 2):
            parts.append(f'<text x="{px(t):.1f}" y="{y0 + high + 16}" text-anchor="middle">{t}</text>')
        for name in sorted(data):
            if not name.startswith(fam):
                continue
            n, per, nl = re.fullmatch(r"\w+?_n([\d.]+)_per(\d+)_nl(\d+)", name).groups()
            line = " ".join(f"{px(p[0]):.1f},{py(p[column]):.1f}" for p in data[name])
            parts.append(f'<polyline fill="none" stroke="{colour[n]}" stroke-dasharray="{dash[(per, nl)]}" '
                         f'points="{line}"/>')
    return "\n".join(parts + ["</svg>"]) + "\n"


def check(source, runs_source, mutate):
    data = {}
    for r in rows_of(source):
        data.setdefault(r["run"], {})[float(r["tau"])] = (float(r["psi2"]) / float(r["psi0"]), float(r["f2"]))
    runs = [r for r in rows_of(runs_source) if r["pstar"]]
    groups = {}
    for r in runs:
        groups.setdefault((r["family"], r["D"]), []).append(r)
    failed = compared = 0
    for (family, big_d), group in sorted(groups.items()):
        base = group[0]
        if len(group) < 2:
            print(f"     {family} D = {big_d}: one resolution only, not compared")
            continue
        for other in group[1:]:
            compared += 1
            a, b = data[base["run"]], data[other["run"]]
            if mutate == "shift":
                b = {round(t + 1.0, 2): v for t, v in b.items()}
            common = sorted(set(a) & set(b))
            gap_p = abs(float(base["pstar"]) - float(other["pstar"]) - (0.01 if mutate == "pstar" else 0))
            worst = [max(abs(a[t][k] - b[t][k]) for t in common) / max(max(abs(a[t][k]), abs(b[t][k]))
                                                                      for t in common) for k in (0, 1)]
            ok = gap_p < 1e-3 and max(worst) < 0.1
            failed += not ok
            print(f"{'ok  ' if ok else 'FAIL'} {family} D = {big_d}, {base['run'].split('_', 2)[2]} against "
                  f"{other['run'].split('_', 2)[2]}: p* differ by {gap_p:.1e}; to tau {common[-1]:.2f} psi2/psi0 "
                  f"by {worst[0]:.3f} and f2 by {worst[1]:.3f} of the largest")
    if not compared:
        print("FAIL no family has two resolutions")
        return 1
    print(f"{'FAIL' if failed else 'ok  '} {compared - failed} of {compared} comparisons agree")
    return 1 if failed else 0


def main():
    mutate = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
    assert mutate in ("", "shift", "pstar"), mutate
    argv = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(argv) >= 5 and argv[0] == "collect":
        return collect(argv[1], argv[2], argv[3], argv[4:])
    if len(argv) == 3 and argv[0] == "plot":
        svg = picture(argv[1])
        if "--check" in sys.argv:
            with open(argv[2], encoding="utf-8", newline="") as fh:
                same = fh.read() == svg
            print(f"{'ok  ' if same else 'FAIL'} stored picture")
            return 0 if same else 1
        with open(argv[2], "w", encoding="utf-8", newline="") as fh:
            fh.write(svg)
        return 0
    if len(argv) == 3 and argv[0] == "check":
        return check(argv[1], argv[2], mutate)
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
