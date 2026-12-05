#!/usr/bin/env python3
"""data/ladder_fit_band.csv re-evaluated: the ladder fit's value at the D of each row, by predict.py's rule on the ladder records (#1219).

Each row's Delta is the fit's value at the exact decimal of its D string (60 digits), the point a direct solve at that string is made at.
A reader that parses D as the double float(D) is off by up to half an ulp of D: 1e-19 at D 2828 and 4e-18 at D 260, many E. --at=double
evaluates at that double, the control, which must differ on every row whose string is not a double.

    cd hp && python3 i1087/band_check.py RAW/I1098-mac-a/ladder_records [--band=data/ladder_fit_band.csv] [--rows=D,D,...] [--at=double]

--rows takes D strings of the band (default: every row, about 60 s). Prints DIFFERS for each row whose Delta moves by more than 1e-30 and
exits 1 if there is one.
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
TOL = 1e-30


def main():
    opt = dict(a.lstrip("-").split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) != 1 or opt.get("at", "decimal") not in ("decimal", "double"):
        raise SystemExit(__doc__)
    sys.argv = [sys.argv[0]]                        # predict.py and ladder_fit.py read argv when imported
    sys.path[:0] = [HP, HERE]
    import predict as P                              # sets ladder_fit's precision, so before it
    import ladder_fit as LF
    import mpmath as mp
    from flint import arb
    band = list(csv.DictReader(open(opt.get("band", os.path.join(HP, "data", "ladder_fit_band.csv")))))
    if "rows" in opt:
        want = opt["rows"].split(",")
        band = [r for r in band if r["D"] in want]
        if len(band) != len(want):
            raise SystemExit(f"rows not in the band: {sorted(set(want) - {r['D'] for r in band})}")
    P.TARGETS[:] = [mp.mpf(float(r["D"])) if opt.get("at") == "double" else mp.mpf(r["D"]) for r in band]
    pts = LF.full_points([args[0]])
    L = sorted(pts)
    ys = [LF.a(pts[d][0]) for d in L]
    sig = [pts[d][1] for d in L]
    O, OT = P.ops_all(L, [arb(1) / arb(x) for x in sig])
    real = P.predict_real(L, ys, sig, O, OT)
    if real is None:
        raise SystemExit("the rule quotes nothing")
    bad = 0
    for r, t in zip(band, P.TARGETS):
        d = float((real["at"][mp.nstr(t, 10)]["value"].mid() - arb(r["Delta"])))
        if abs(d) > TOL:
            bad += 1
            print(f"DIFFERS: ladder fit at D {r['D']} ({opt.get('at', 'decimal')}): Delta {d:+.2e} from the band's, {d / float(r['E']):+.3g} E")
    print(f"band_check: {len(band)} rows re-evaluated at the {opt.get('at', 'decimal')} of D, {bad} differ by more than {TOL:g}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
