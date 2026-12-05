#!/usr/bin/env python3
"""#668 step 1: E6's scale equivariance on plants, where E6 returns an estimate.

    python3 e6_scale_check.py OUTDIR [--mutate=abs_window] [--allow_unraw]

pade_farend_w.py real --mutate=scale1.03 needs an unmutated real estimate, and E6 returns none on the real series. This
runs the same transform (sigma_k -> c^k sigma_k, the Borel plane scaled by c) on plants through the gated preset E6:
the estimate must equal c x the unmutated estimate within 1e-6 and move by more than 0.03 (c = 1.03). Under
--mutate=abs_window (the window not scaled with the series) the check must fail. Writes OUTDIR/e6_scale_check[_mutate_X].csv.
Exit 0 when every row passes (no mutation) or a row fails (mutation); 1 otherwise; 2 when the mutation does not fire.
"""
import csv
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "hp"))
import pade_farend as pf                                               # noqa: E402
import pade_farend_w as pw                                             # noqa: E402
import pade_geometry as pg                                             # noqa: E402

PLANTS = ("D1 chord2", "D2 arcjump", "D3 chord2 R1.80", "D4 chord2 R1.85", "D5 arc R1.85")
CS = ("1.03", "1.9")


def main(argv):
    from raw_out import pop_allow, require_raw
    allow = pop_allow(argv)
    mut = next((a.split("=", 1)[1] for a in argv if a.startswith("--mutate=")), None)
    out = [a for a in argv if not a.startswith("--")][0]
    require_raw(os.path.join(out, "x.csv"), allow=allow)
    pg.NOISE_MODE = "measured"
    real = pg.load_scan(pg.REAL["J1250"])
    rows = []
    for name in PLANTS:
        kind, wf, R, dex, stretch, _ = pf.PLANTS[name]
        sig = pf.FarPlant(wf, kind, real[wf], R, dex, stretch).sigma()[:pw.N_COEF]
        mp.mp.dps = pw.DPS
        sg = [mp.mpc(z) for z in sig]
        eps = pw.eps_of(wf)
        e0 = pw.estimate(sg, eps, "E6")[0]
        for c in CS:
            cs = mp.mpf(c)
            e1 = pw.estimate([z * cs ** k for k, z in enumerate(sg)], eps, "E6", mut)[0]
            dev = abs(e1 - float(c) * e0) if e0 is not None and e1 is not None else float("inf")
            moved = abs(e1 - e0) if e0 is not None and e1 is not None else float("nan")
            ok = dev < 1e-6 and moved > 0.03 * (float(c) / 1.03 if c == "1.03" else 1)
            rows.append(dict(plant=name, c=c, estimate=e0, scaled=e1, dev_from_c_times=dev, moved=moved, passed=ok))
            print(f"{name:18s} c {c}: |E6(scaled) - c x E6| {dev:.1e} (pass < 1e-6), moved {moved:.4f} (c = 1.03: > 0.03)  "
                  f"{'pass' if ok else 'FAIL'}")
            sys.stdout.flush()
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "e6_scale_check" + (f"_mutate_{mut}" if mut else "") + ".csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    bad = [r for r in rows if not r["passed"]]
    if mut:
        print(f"mutation {mut}: {'FIRED' if bad else 'DID NOT FIRE'} ({len(bad)} of {len(rows)} rows fail)")
        return 0 if bad else 2
    print("e6_scale_check: all rows pass" if not bad else f"e6_scale_check: {len(bad)} rows FAIL")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
