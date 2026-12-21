#!/usr/bin/env python3
"""Review of #360: the C^2 box run's second derivatives along the outer axes against the corner points.

D2 (certify_M2.py d2check) cannot test the pairs with an outer index at M = 7: its finite differences are taken in the
first-order chart and converted with Gamma, and after Y their error (3 |Y| err) exceeds the entries by 1e10 to 1e20 in
the (outer, outer) pairs. Those pairs give up to 2.6e-2 of |K_i| / w_i in the harmonic-5 rows of the main box. The
corner points of certify_M2_fd.py (run --chart, x = +-h e_k on the second-order chart, k = 0, 1) resolve them: for
column j, Y (Dgt(+h e_k) - Dgt(-h e_k)) / (2 h) = Y D^2 gt(0)[., j, k] + O(h^2), with Dgt(x) = Dg(p(x)) Dp(x), and
Y = the certificate's preconditioner (certify_M2.assemble), so both sides are in the same units.

Shares with the certificate: the chart (p^, C, Gamma), certify_M_sys.SysM, certify_M_lohner's Taylor recursion (through
certify_M.numerics_point), the saved Lohner sets and the assembly of Y and Y l W(X) (certify_M2.assemble). Does not
share: secondvar, the C^2 step and its remainders, the start values' second derivatives.

    python3 review_360/corner_d2.py BOX.json CHART.json CORNER_PREFIX          from solver/proof

Pass (exit 0): every entry of the k = 0, 1 columns lies in the enclosure (|FD - mid| <= rad), and |FD - mid| <= 1e-8 |FD|
everywhere (the midpoint form: the radius left out). The bar 1e-8 was set after the clean run gave 3.5e-10. On the
stored M = 7 boxes (raw I360-dh610/ord28/, 2130d173a) the main and the fallback box pass, and the lin2, w0 and chart
boxes fail the midpoint form by 2e6 to 7e6 (the containment form alone passes them, as D2's does).
"""
import glob
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from flint import arb, arb_mat, ctx  # noqa: E402
import certify_M as CM  # noqa: E402
import certify_M2 as C2M  # noqa: E402
import certify_M2_fd as CFD  # noqa: E402

MID_BAR = 1e-8


def corner_Dgt(d, T, G, m):
    """Dgt(x) = Dg(p(x)) Dp(x) at a corner point x = s delta e_k, and delta"""
    ctx.prec = CM.KPREC
    x = arb(d["delta"]) * d["s"]
    x0, x1 = (x if d["k"] == 0 else arb(0)), (x if d["k"] == 1 else arb(0))
    Dp = arb_mat([[T[i][j] for j in range(m)] for i in range(m)])
    for i in range(2, m):
        g = G[i - 2]
        Dp[i, 0] = Dp[i, 0] + g[0] * x0 + g[1] * x1
        Dp[i, 1] = Dp[i, 1] + g[1] * x0 + g[2] * x1
    Dg = arb_mat([[arb(arb(v).mid()) for v in r] for r in d["Dg"]])
    return Dg * Dp, arb(d["delta"])


def main(box_file, chart_file, prefix):
    bx = json.load(open(box_file))
    M = bx["M"]
    m = M + 1
    A = C2M.assemble(bx)
    ctx.prec = CM.KPREC
    CM.refuse_other_path(CM.record_path(chart_file), bx["path"], f"the chart {chart_file}")
    _, T, G = CFD.chart2(chart_file, M)
    pts = {}
    for f in glob.glob(prefix + "*.json"):
        d = json.load(open(f))
        if d.get("chart") is not None and d["k"] <= 1:
            CM.refuse_other_path(d.get("path"), bx["path"], f)
            pts[(d["k"], d["s"])] = d
    if sorted(pts) != [(0, -1), (0, 1), (1, -1), (1, 1)]:
        raise SystemExit(f"need the four corner points x = +-h e_0, +-h e_1 (found {sorted(pts)})")
    pidx = C2M.C2.pair_index(m)
    h = float(bx["h"])
    w = [h, h] + [float(bx["w"][(i // 2) % len(bx["w"])]) for i in range(M - 1)]
    names = C2M.CM_names(M)
    worst_rad, worst_rel, nout = 0.0, 0.0, 0
    print(f"corner_d2 {os.path.basename(box_file)} (mutations {bx.get('mutate')}): Y D^2 gt(0)[., j, k] for k = 0, 1 from "
          f"the corner points x = +-{pts[(0, 1)]['delta']} e_k against Y l W(X)")
    print("   inner rows, outer pairs:  corner FD     enclosure mid  radius     |FD-mid|/rad  rad's share of |K_i|/w_i")
    for k in (0, 1):
        Dp_, dl = corner_Dgt(pts[(k, 1)], T, G, m)
        Dm_, _ = corner_Dgt(pts[(k, -1)], T, G, m)
        YD = A["Y"] * ((Dp_ - Dm_) * (1 / (2 * dl)))
        for i in range(m):
            for j in range(m):
                z = A["G2"][i][pidx[(j, k)]]
                fdv, mid, rad = float(YD[i, j].mid()), float(z.mid()), float(z.rad())
                r = abs(fdv - mid) / rad if rad > 0 else float("inf")
                nout += r > 1
                worst_rad = max(worst_rad, r)
                worst_rel = max(worst_rel, abs(fdv - mid) / max(abs(fdv), 1e-300))
                if i >= 2 and j < 2 and j <= k:
                    share = (1 if j == k else 2) * rad * w[j] * w[k] / w[i]
                    print(f"   ({names[i]:3s}, {j}{k})             {fdv:+.5e}  {mid:+.5e}  {rad:.3e}  {r:11.3e}  {share:.2e}")
    ok = nout == 0 and worst_rel <= MID_BAR
    print(f"corner_d2: {2 * m * m} entries; outside the enclosure {nout} (worst |FD - mid| / rad {worst_rad:.3e}); "
          f"midpoint form worst |FD - mid| / |FD| {worst_rel:.3e} (bar {MID_BAR:g}): {'PASS' if ok else 'FAIL'}")
    return ok


if __name__ == "__main__":
    if len(sys.argv) != 4:
        print(__doc__)
        sys.exit(2)
    sys.exit(0 if main(*sys.argv[1:4]) else 1)
