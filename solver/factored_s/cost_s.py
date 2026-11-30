"""Step 6 of #1126: the size of one residual against D, horizon and interior together, today and factored.

Today a residual forms the horizon series to order ks (the state's meta) and today's interior Taylor steps (meta segs,
each a series of order kt), plus the centre series to the first node. The factored residual forms A_0's series to
order k_0 (band0_s.py, bar 1e-64) and F0's centre series to x_l at order K_0 (interior_s.py, tol 1e-64; F1 = 0 by the
centre's exponents, derive_s.py check 14). The centre series to the first node is the same in both and is left out.

Two proxies, not timings, since hp's products are neither schoolbook nor uniform (#1121's profile):
  - orders formed: ks + steps (kt + 1) today, k_0 + K_0 factored;
  - schoolbook coefficient products: (ks^2 + steps (kt + 1)^2)/2 today, (k_0^2 + K_0^2)/2 factored.
Each counts one theta lane and one product per order; both scale the same way in M and in the number of products.

Pass criterion (Nathan's bar applied to the residual as a whole): each factored proxy grows by at most 2x from the
smallest D to the largest. --mutate=today puts today's sizes in the factored columns and must FAIL.

    python3 cost_s.py --interior DIR --band0 DIR --states DIR [--mutate=today] [--out OUT.json]

DIR (interior) holds interior_s.py's D*.json, DIR (band0) band0_s.py's D<D>_a1.json, DIR (states) the states those
name. Exit status 1 when the criterion fails.
"""
import glob
import json
import os
import sys

import numpy as np

from profile_s import opts


def main():
    o, _ = opts(sys.argv[1:])
    mut = o.get("mutate", "")
    rows = []
    for f in glob.glob(os.path.join(o["interior"], "D*.json")):
        it = json.load(open(f))
        if "taylor_steps" not in it or it.get("taylor_steps") is None:
            continue
        D = it["D"]
        b0 = json.load(open(os.path.join(o["band0"], "D%d_a1.json" % D)))
        st = os.path.join(o["states"], os.path.basename(it["state"]))
        mt = json.loads(str(np.load(st, allow_pickle=True)["meta"]))
        ks, kt = int(mt["ks"]), int(mt["kt"])
        steps = sum(it["taylor_steps"])
        k0, K0 = int(b0["k0"]), it["centre_order"]["1e-64"]
        f0 = it["counts"]["F0 (factored), tol 1e-64, hmax none"]["total"]
        r = dict(D=D, M=it["M"], ks=ks, kt=kt, steps=steps, k0=k0, K0=K0, F0_steps=f0,
                 today_orders=ks + steps * (kt + 1), today_products=(ks**2 + steps * (kt + 1) ** 2) / 2)
        if mut == "today":
            r["fact_orders"], r["fact_products"] = r["today_orders"], r["today_products"]
        else:
            r["fact_orders"], r["fact_products"] = k0 + K0, (k0**2 + K0**2) / 2
        rows.append(r)
    rows.sort(key=lambda r: r["D"])
    print("| D | M | ks | today's steps | k_0 | K_0 | F0 steps | orders today | orders factored | ratio | "
          "products today | products factored | ratio |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        print("| %g | %d | %d | %d | %d | %d | %d | %d | %d | %.0f | %.3g | %.3g | %.0f |" % (
            r["D"], r["M"], r["ks"], r["steps"], r["k0"], r["K0"], r["F0_steps"], r["today_orders"],
            r["fact_orders"], r["today_orders"] / r["fact_orders"], r["today_products"], r["fact_products"],
            r["today_products"] / r["fact_products"]))
    lo, hi = rows[0], rows[-1]
    ok = True
    growth = {}
    for k in ("orders", "products"):
        for w in ("today", "fact"):
            growth["%s_%s" % (w, k)] = hi["%s_%s" % (w, k)] / lo["%s_%s" % (w, k)]
        good = growth["fact_%s" % k] <= 2
        ok &= good
        print("%s from D %g to D %g: today x%.3g, factored x%.3g (bar 2) %s" % (
            k, lo["D"], hi["D"], growth["today_%s" % k], growth["fact_%s" % k], "PASS" if good else "FAIL"))
    if "out" in o:
        with open(o["out"], "w") as fh:
            json.dump(dict(rows=rows, growth=growth, mutate=mut, verdict="PASS" if ok else "FAIL"), fh)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
