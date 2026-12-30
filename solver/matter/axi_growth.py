"""Size of the distortion against tau in near-critical runs at D = 4, 3.9 and 3.8, and its picture (#1335).

    python3 axi_growth.py collect solver/matter/data/axi_growth.csv solver/matter/data/axi_growth_runs.csv RUNDIR ...
    python3 axi_growth.py plot solver/matter/data/axi_growth.csv solver/matter/data/axi_growth.svg [--check]

RUNDIR is what axi_families.py left for one bisection (axi_bisect.py) of the pulse with eps = 0.75 ("prolate") or
-0.75 ("oblate") or 0.5 ("mild"), named FAMILY_nN_perP_nlL, with N = D - 2, P nodes per e-folding and L even angular degrees:

    python3 axi_bisect.py BIN FAMILY_nN_perP_nlL.csv LO HI --rounds 30 --points 1 -- --n N --nl L --m L+L/2+1
                          --eps EPS --rmax 32 --bh 0.99 --cfl 0.4 --per P --local 1   (36 rounds at P = 60)
    python3 axi_families.py BIN FAMILY_nN_perP_nlL.csv RUNDIR RUNDIR/fits.csv RUNDIR/envelope.csv

`collect` takes, every 0.25 in tau = -ln(u* - u), the largest size over x = r / (u* - u) <= 1 and over a quarter echo
period to each side of psi_0, psi_2, psi_4, f_2 and f_4.  The first table holds those, the second one row per run with
p*, u*, the echo periods measured from the central field and the last tau.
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


def collect(out, runs_out, folders):
    table, runs = [], []
    for folder in folders:
        name = os.path.basename(folder.rstrip("/\\"))
        family, n, per, nl = re.fullmatch(r"(\w+?)_n([\d.]+)_per(\d+)_nl(\d+)", name).groups()
        fit = rows_of(os.path.join(folder, "fits.csv"))[0]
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
        runs.append([name, family, f"{float(n) + 2:g}", per, nl, fit["pstar"], fit["ustar"], fit["deltas"], f"{end:.3f}"])
    write(out, ["run", "tau"] + FIELDS, table)
    write(runs_out, ["run", "family", "D", "per", "nl", "pstar", "ustar", "deltas", "tau_end"], runs)
    return 0


def picture(source):
    data = {}
    for r in rows_of(source):
        data.setdefault(r["run"], []).append((float(r["tau"]), float(r["psi2"]) / float(r["psi0"]), float(r["f2"])))
    panels = [(k, fam, field) for k, field in enumerate(("psi2 / psi0", "f2")) for fam in ("prolate", "oblate")]
    wide, high, left, top = 430, 250, 60, 50
    tau_max = max(t for v in data.values() for t, _, _ in v)
    colour = {"2.0": "#555555", "1.9": "#1f77b4", "1.8": "#d62728"}
    dash = {("40", "5"): "", ("40", "7"): "6 3", ("60", "5"): "2 2"}
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{2 * (wide + left) + 20}" height="{2 * (high + 50) + top}"'
             f' font-family="sans-serif" font-size="12">', '<rect width="100%" height="100%" fill="white"/>',
             f'<text x="{left}" y="20" font-size="14">Size of the l = 2 distortion near the threshold, against '
             'tau.  Grey D = 4, blue 3.9, red 3.8; solid per 40 nl 5, dashed nl 7, dotted per 60</text>']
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


def main():
    argv = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(argv) >= 4 and argv[0] == "collect":
        return collect(argv[1], argv[2], argv[3:])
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
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
