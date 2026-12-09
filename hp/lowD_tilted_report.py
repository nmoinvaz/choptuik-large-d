#!/usr/bin/env python3
"""The numbers the low-D figures and README quote that the tilted march (#1153) and the M 384 changes moved (#1234;
notes/LOWD_FIGURES.md). Reads data/delta_dd_lowD.csv and data/delta_tilted_lowD.csv through lowD_rows.py, and
data/published_lowD_limits.json. Prints one line per number. check_numbers.py's `lowD_tilted` item calls numbers().

    cd hp && python3 lowD_tilted_report.py

The series sums are those of notes/LOW_D_CONTINUE.md section 5 (`p3/pilot_predictions.csv`, M 512, k <= 8, with the
tail estimate), read from that table: they are another computation's output, not ours to rerun.
"""
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lowD_logslope as LS  # noqa: E402
import plot_lowD_values as P  # noqa: E402
from lowD_rows import rows  # noqa: E402



def series(root=None):
    """{D: (sum, tail estimate)} from the table of notes/LOW_D_CONTINUE.md section 5"""
    txt = open(os.path.join(root or os.path.dirname(HERE), "notes", "LOW_D_CONTINUE.md"), encoding="utf-8").read()
    sec = txt[txt.index("## 5. The link to #1152"):]
    out = {}
    for m in re.finditer(r"^\| (3\.0[23]) \| ([0-9.]+) \| ([0-9.]+)×10⁻([⁰¹²³⁴⁵⁶⁷⁸⁹]+) \|", sec, re.M):
        e = int(m.group(4).translate(str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹", "0123456789")))
        out[float(m.group(1))] = (float(m.group(2)), float(m.group(3)) * 10.0 ** -e)
    if set(out) != {3.02, 3.03}:
        raise SystemExit("LOW_D_CONTINUE.md section 5: the series rows at D 3.02 and 3.03 are not found")
    return out


def numbers(shift=0.0, tilted_L=True):
    """{label: (value, script that prints it)}. shift adds that to the stored Delta of the row at D 3.02 and tilted_L=False
    leaves the tilted rows out of the local-exponent table: check_numbers.py --selftest reruns its item with each and
    demands that it fail"""
    lim = json.load(open(os.path.join(HERE, "data", "published_lowD_limits.json")))
    e, sc, p305 = lim["EEGJ2026_eq110"], lim["EEGJ2026_scaling"], lim["EEGJ2026_D3.05"]
    pw = e["a"] * (3.02 - 3) ** e["alpha"]
    sl = p305["Delta"] / (p305["D"] - 3) ** sc["alpha"] * (3.02 - 3) ** sc["alpha"]
    R = [dict(r) for r in rows() if r["status"] == "clean" and float(r["D"]) <= 4.0]
    for r in R:
        if shift and float(r["D"]) == 3.02:
            r["Delta_hi"] = repr(float(r["Delta_hi"]) + shift)
    best = {}
    for r in R:
        D, M = float(r["D"]), int(r["M"])
        if D not in best or M > best[D][0]:
            best[D] = (M, r, float(r["Delta_hi"]) + float(r["Delta_lo"] or 0))
    chg = {(float(r["D"]), int(r["M"])): float(r["change_from_lower_M"]) for r in R if r["chart"] != "dd" and r["change_from_lower_M"]}
    tilted = {D: v for D, v in best.items() if v[1]["chart"] != "dd"}
    miss = {D: P.formula(P.C_DELTA, D) - v[2] for D, v in best.items()}
    d0 = min(best)
    rest = [abs(m) for D, m in miss.items() if D >= 3.0475]
    out = {
        "double-double D values, D <= 4": (len(best) - len(tilted), "plot_lowD_values.py"),
        "double-double D values resolved": (sum(v[1]["resolved"] == "1" for D, v in best.items() if D not in tilted), "plot_lowD_values.py"),
        "tilted D values": (len(tilted), "plot_lowD_values.py"),
        "tilted D values resolved": (sum(v[1]["resolved"] == "1" for v in tilted.values()), "plot_lowD_values.py"),
        "lowest D": (d0, "plot_lowD_values.py"),
        **{f"tilted resolved D #{i + 1}": (D, "plot_lowD_values.py")
           for i, D in enumerate(sorted(D for D, v in tilted.items() if v[1]["resolved"] == "1"))},
        "Delta at the lowest D": (best[d0][2], "plot_lowD_limits.py"),
        "M of Delta at the lowest D": (best[d0][0], "plot_lowD_limits.py"),
        "Delta at 3.02": (best[3.02][2], "plot_lowD_limits.py"),
        "M of Delta at 3.02": (best[3.02][0], "plot_lowD_limits.py"),
        "formula - Delta at 3.02": (miss[3.02], "plot_lowD_values.py"),
        "formula - Delta at 3.03": (miss[3.03], "plot_lowD_values.py"),
        "formula - Delta at 3.04": (miss[3.04], "plot_lowD_values.py"),
        "formula - Delta at 3.043": (miss[3.043], "plot_lowD_values.py"),
        "largest |formula - Delta|, D >= 3.04315": (max(abs(m) for D, m in miss.items() if D >= 3.04315), "plot_lowD_values.py"),
        "smallest |formula - Delta|, D 3.04315-3.045": (min(abs(m) for D, m in miss.items() if 3.04315 <= D <= 3.045), "plot_lowD_values.py"),
        "largest |formula - Delta|, D >= 3.0475": (max(rest), "plot_lowD_values.py"),
        "Delta(3.02) - Eq. (110)": (best[3.02][2] - pw, "plot_lowD_limits.py"),
        "Delta(3.02) / Eq. (110) - 1": (best[3.02][2] / pw - 1, "plot_lowD_limits.py"),
        "Delta(3.02) / exponent 0.3 - 1": (best[3.02][2] / sl - 1, "plot_lowD_limits.py"),
        "Delta(3.02) - Bland": (best[3.02][2] - lim["Bland2007_D3.02"]["Delta"], "plot_lowD_limits.py"),
        "(Delta(3.02) - Bland) / his error": ((best[3.02][2] - lim["Bland2007_D3.02"]["Delta"]) / lim["Bland2007_D3.02"]["err"],
                                              "plot_lowD_limits.py"),
        "M 320 -> 384 at 3.028": (abs(chg[(3.028, 384)]), "plot_errors.py"),
        "M 320 -> 384 at 3.024": (abs(chg[(3.024, 384)]), "plot_errors.py"),
        "that change grows from 3.028 to 3.024 by": (chg[(3.024, 384)] / chg[(3.028, 384)], "plot_errors.py"),
        "M 320 -> 384 at 3.0425": (abs(chg[(3.0425, 384)]), "plot_errors.py"),
        "M 320 -> 384 at 3.043": (abs(chg[(3.043, 384)]), "plot_errors.py"),
    }
    for D, (s, tail) in series().items():
        out[f"series sum at {D}"] = (s, "notes/LOW_D_CONTINUE.md section 5")
        out[f"series sum - Delta at {D}"] = (s - best[D][2], "notes/LOW_D_CONTINUE.md section 5")
        out[f"series tail estimate at {D}"] = (tail, "notes/LOW_D_CONTINUE.md section 5")
    T = LS.table(3.3, tilted=tilted_L)
    peak, low = max(T, key=lambda r: r[1]), min(T, key=lambda r: r[0])
    worst = max(T, key=lambda r: abs(r[1] - r[2]))
    out.update({
        "L peak": (peak[1], "lowD_logslope.py"), "D of the L peak": (peak[0], "lowD_logslope.py"),
        "L at the lowest midpoint": (low[1], "lowD_logslope.py"), "D of the lowest midpoint": (low[0], "lowD_logslope.py"),
        "largest |L - formula|": (abs(worst[1] - worst[2]), "lowD_logslope.py"), "D of that": (worst[0], "lowD_logslope.py"),
        "L - formula at 3.04275": tuple_L(T, 3.04275), "L - formula at 3.039375": tuple_L(T, 3.039375),
        "L at 3.04275": (nearest(T, 3.04275)[1], "lowD_logslope.py"), "formula L at 3.04275": (nearest(T, 3.04275)[2], "lowD_logslope.py"),
        "L at 3.039375": (nearest(T, 3.039375)[1], "lowD_logslope.py"), "formula L at 3.039375": (nearest(T, 3.039375)[2], "lowD_logslope.py"),
        "L, dd table alone, at the lowest midpoint": (min(LS.table(3.3, tilted=False), key=lambda r: r[0])[1], "lowD_logslope.py"),
        "largest |L - formula|, dd table alone": (max(abs(L - Lf) for _, L, Lf in LS.table(3.3, tilted=False)), "lowD_logslope.py"),
        "L falls below 0.15 at midpoints D <=": (max(r[0] for r in T if r[0] < peak[0] and r[1] < 0.15), "lowD_logslope.py"),
    })
    return out


def nearest(T, Dm):
    return min(T, key=lambda r: abs(r[0] - Dm))


def tuple_L(T, Dm):
    r = nearest(T, Dm)
    return (r[1] - r[2], "lowD_logslope.py")


def main():
    print("| number | value | also printed by |")
    print("|---|---|---|")
    for k, (v, src) in numbers().items():
        print(f"| {k} | {v:.6g} | {src} |")


if __name__ == "__main__":
    main()
