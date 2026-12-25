#!/usr/bin/env python3
"""Every published Delta and gamma at D <= 3.1, with its error and source (#1195).

Writes hp/data/published_lowD_table.csv (columns D, quantity, value, err, err_kind, source, locator, note):

    python3 hp/published_lowD_table.py --eegj DeltaList.dat --gamma GammaList.dat \
        --bland bland_vs_ours.csv --delta_all hp/data/delta_all.csv --out hp/data/published_lowD_table.csv

--eegj and --gamma are complete_data/DeltaList.dat and GammaList.dat of github.com/EckerChristian/CriticalSpacetimeCrystal
(commit f002d0af1680abb967e694a121cb2a8de2984b5d, a clone beside the checkout). --bland is I1152-mac/bland_vs_ours.csv of
the raw-data repository, which transcribes Table 4.4 (p. 149) of Bland's thesis (notes/LOW_D_BELOW.md). The table
holds Bland's rows at D <= 3.1 (3.02, 3.05, 3.1), his extrapolation to D = 3, and EEGJ's rows at D <= 3.1.

Check: where a D of the EEGJ list is also a D of delta_all.csv, the two Delta agree to 1e-6, the error that
EEGJ quote for their values (applied to every row, since they state none per row). The check exits 1 on a miss.
--mutate=shift adds 1e-5 to the EEGJ values before the check and must exit 1. The numbers are float64 text, so no
extended precision is needed.
"""
import argparse
import csv
import sys

D_MAX = 3.1 + 1e-9
TOL = 1e-6


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--eegj", required=True)
    ap.add_argument("--gamma", required=True)
    ap.add_argument("--bland", required=True)
    ap.add_argument("--delta_all", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--mutate", default="")
    a = ap.parse_args()

    rows = []
    shift = 1e-5 if a.mutate == "shift" else 0.0
    eegj = {}
    with open(a.eegj) as fh:
        for line in fh:
            p = line.split()
            if len(p) == 2 and float(p[0]) <= D_MAX:
                eegj[p[0]] = float(p[1]) + shift
    for k in sorted(eegj, key=float):
        rows.append([k, "Delta", repr(eegj[k]), "1e-6", "precision EEGJ quote for their maximum and D=4; none stated per row",
                     "EEGJ arXiv:2602.10185", "complete_data/DeltaList.dat", "numerical, spectral method; D 3.046 is their lowest"])
    with open(a.gamma) as fh:
        for line in fh:
            p = line.split()
            if len(p) == 2 and float(p[0]) <= D_MAX:
                rows.append([p[0], "gamma", p[1], "none stated", "", "EEGJ arXiv:2602.10185",
                             "complete_data/GammaList.dat", "lowest row of the list"])
    rows.append(["3.05", "gamma", "0.16", "none stated", "", "EEGJ arXiv:2602.10185",
                 "Sec. 8 text (read via the arXiv HTML)", "two digits, not in GammaList.dat"])
    with open(a.bland, newline="") as fh:
        for r in csv.DictReader(fh):
            if float(r["d"]) <= D_MAX:
                loc = "thesis Table 4.4, p. 149 (PDF p. 162)"
                note = "double-null evolution; Delta by a sine fit to the central field, gamma by a line through log r_AH"
                rows.append([r["d"], "Delta", r["bland_Delta"], r["bland_Delta_err"], "fit error (R^2 within 1e-4 of maximum)",
                             "Bland thesis 2007", loc, note])
                rows.append([r["d"], "gamma", r["bland_gamma"], r["bland_gamma_err"], "fit error (R^2 within 1e-4 of maximum)",
                             "Bland thesis 2007", loc, note])
    rows.append(["3", "Delta", "1.5", "0.6", "fit error, best fit (Fit 9)", "Bland thesis 2007", "thesis p. 156",
                 "extrapolation to D = 3, not an evolution; Fit 10 diverges there"])

    ours = {}
    with open(a.delta_all) as fh:
        for r in csv.DictReader(fh):
            m = int(r["M"]) if r["M"] else 0
            if float(r["D"]) not in ours or m >= ours[float(r["D"])][1]:
                ours[float(r["D"])] = (float(r["Delta"]), m)
    worst, n = 0.0, 0
    for k, v in eegj.items():
        if float(k) in ours:
            d = abs(v - ours[float(k)][0])
            worst, n = max(worst, d), n + 1
            print("D %s  EEGJ %.10f  ours %.10f (M %d)  diff %.2e" % (k, v, ours[float(k)][0], ours[float(k)][1], d))
    print("EEGJ rows %d, compared with delta_all.csv %d, worst difference %.3e (bar %.0e)" % (len(eegj), n, worst, TOL))
    if n == 0 or worst > TOL:
        print("FAIL")
        sys.exit(1)
    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["D", "quantity", "value", "err", "err_kind", "source", "locator", "note"])
        w.writerows(rows)
    print("wrote %d rows to %s" % (len(rows), a.out))


if __name__ == "__main__":
    main()
