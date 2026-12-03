#!/usr/bin/env python3
"""Planted check of loop_mono.domb_sykes, the locator of the real solution's branch point (#1154, PLAN_XI.md
amendment 5 (a)).

T1's free model (path.Free, y = (p, m)) has a branch point at x = 1, where p's exponent is n/2 - lam - 1 and m's is
n/2 - lam (m is driven by p through its own equation). In domb_sykes' convention a_j/a_(j+1) = s (1 + (1 - alpha)/j),
a term (s - x)^g gives alpha = -g. The locator is run from x = AT on the real axis, at distance 1 - AT from x = 1.

    python3 loc_check.py [--lam=0.3] [--n=3] [--at=0.85] [--K=40] [--truth_lam=LAM] --out=F.json

Passes when |s - 1| <= 1e-3 and alpha is within 0.05 of the exponent of the field it read, for the model with
--truth_lam (default: --lam). Exit 0 on a pass. The control, --lam=0.8 --truth_lam=0.3, must fail.
"""
import json
import sys

from flint import acb, arb, ctx

import loop_mono as LM
import path as PA

S_BAR, A_BAR = 1e-3, 0.05


def main():
    o = LM.opts(sys.argv[1:])
    ctx.prec = 282
    lam, n = arb(o.get("lam", "0.3")), arb(o.get("n", "3"))
    tl = arb(o.get("truth_lam", o.get("lam", "0.3")))
    model = PA.Free(lam, n)
    Cs = model.centre(int(o.get("K0", "240")))
    x = acb(arb(o.get("at", "0.85")))
    y = LM.csum(Cs, x)
    s, alpha, R, f = LM.domb_sykes(model, x, y, int(o.get("K", "40")))
    truth = [-(n / 2 - tl - 1), -(n / 2 - tl)][f]  # alpha = -g for p (field 0) and m (field 1)
    ds, da = LM.fl(s - 1), LM.fl(alpha - truth)
    ok = ds <= S_BAR and da <= A_BAR
    out = dict(lam=o.get("lam", "0.3"), n=o.get("n", "3"), truth_lam=o.get("truth_lam", o.get("lam", "0.3")),
               at=o.get("at", "0.85"), K=int(o.get("K", "40")), field=f, s=PA.mid(s).str(12),
               alpha=PA.mid(alpha).str(8), alpha_truth=float(truth.mid()), ds=ds, dalpha=da, radius=R, pass_=ok)
    print("free model lam %s from x %s: field %d, s %s (|s - 1| %.2e, bar %.0e), alpha %s against %.3f (%.2e, bar "
          "%.2f), radius %.4f: %s" % (out["lam"], out["at"], f, out["s"], ds, S_BAR, PA.mid(alpha).str(5),
                                       out["alpha_truth"], da, A_BAR, R, "PASS" if ok else "FAIL"))
    json.dump(out, open(o["out"], "w"), indent=1)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
