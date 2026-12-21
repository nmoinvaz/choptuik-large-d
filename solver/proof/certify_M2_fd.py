#!/usr/bin/env python3
"""Second derivatives of the D-jump function by central differences of the C^1 numerics (proof/A_M.md section 10).
NOT rigorous, and independent of the second-order (C^2) code: it calls only certify_M.numerics_point (the plain
256-bit Taylor integrator of certify_M_lohner.numerics_run, with the derivative columns of the first variational
equation) at points p^ + s delta_k T_k of the first-order chart. Used for three things:
  * the curvature Gamma of the second-order chart (any Gamma is allowed: the test is what is rigorous);
  * the scale estimates of the design (the size of Y D^2 gt);
  * the control D2 of the C^2 run (certify_M2.py d2check): the rigorous enclosure of D^2 gt over the box must contain
    this independent estimate of D^2 gt(0).

    python3 certify_M2_fd.py run M --centre=refine.json --use_out --k=K --s=S --delta=D --out=f.json
        one numerics point at p^ + S D T_K (K = 0..M; S = +1, -1, +2, -2): g and Dg in raw p-coordinates
    python3 certify_M2_fd.py run M --chart=chart.json --k=K --s=S --delta=D --out=f.json
        the same at p(x) of the second-order chart, x = S D e_K (for corner)
    python3 certify_M2_fd.py corner M --chart=chart.json --glob=PREFIX --box=h,w3,.. [--target=0.12]
                              [--mutate=narrow|nochart]
        the variation of Y Dgt over the box along the outer axes, from run --chart points at x = +-h e_0, +-h e_1:
        V_i = sum_j |Y (Dgt(x) - Dgt(0))|_ij w_j / w_i (corner's docstring); exit 1 if some V_i > target;
        --mutate=narrow must fail
    python3 certify_M2_fd.py combine M --centre=refine.json --use_out --glob=PREFIX [--out=f.json]
        the central differences D2[i][j][k] = d^2 gt_i / dx_j dx_k at 0 (first-order chart), from the +-delta points
        (second order) and the +-2 delta points (Richardson); the error estimate is |D2(delta) - D2(2 delta)| / 3.
        M >= 7: also D2_str, D2 as 45-digit decimals (the float64 D2 loses the cancellation of the inner blocks)
    python3 certify_M2_fd.py structure M --centre=refine.json --fd=f.json [--chart=chart.json] [--mp=0|1]
        the scale estimates (below); --mp=1 (the default at M >= 7) forms Dgt(0) from the centre record's digits and
        Y D^2 gt in arb at KPREC, from D2_str; --mp=0 is the float64 path of M <= 5
    python3 certify_M2_fd.py widths M --centre=refine.json --fd=f.json --chart=chart.json [--target=0.12] [--h=H,..]
                              [--box=h,w3,..]
        the box from the structure: the second-order part of |K_i| / w_i if the enclosures were exact,
        P_i = sum_jk |Y D^2 gt|_{i,jk} w_j w_k / w_i, for --box; or, for the largest h (of --h, else decades 1e-6 to
        1e-18) that admits one, the inner widths on a grid of decades (1e-10 to 1e-40) with the largest volume and
        max_i P_i <= T;
        --mutate=x10 scales Y D^2 gt by 10 (at M = 5, --h=1e-10 must then miss the certified box (1e-18, 1e-19))
"""
import glob as globmod
import json
import os
import sys
import time

import numpy as np
from flint import arb, arb_mat, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import certify_M as CM  # noqa: E402
import la  # noqa: E402

DATA = os.path.join(HERE, "data")


def chart1(centre_file, use_out, M):
    """p^ (strings) and T (exact arb rows) of the first-order chart, from a refinement record (or, for a file whose
    name contains '_point_', a point run: certify_M.centre_and_tilt's --point)"""
    o = {"point": centre_file} if "_point_" in os.path.basename(centre_file) else {"centre": centre_file}
    if use_out:
        o["use_out"] = True
    pstr, Cm = CM.centre_and_tilt(o, M)
    return pstr, CM.T_matrix(Cm, M)


def chart2(chart_file, M):
    """p^ (strings), T (exact arb rows) and Gamma (rows [g_00, g_01, g_11], exact arb) of a second-order chart"""
    with open(chart_file) as fh:
        d = json.load(fh)
    ctx.prec = CM.KPREC
    Cm = [[arb(x) for x in r] for r in d["C"]]
    G = [[arb(x) for x in r] for r in d["Gamma"]]
    return d["p"], CM.T_matrix(Cm, M), G


def gamma_xx(G, x0, x1):
    """Gamma[x_o, x_o] (one entry per inner coordinate)"""
    return [g[0] * x0 * x0 + 2 * g[1] * x0 * x1 + g[2] * x1 * x1 for g in G]


def run_point(M, centre_file, use_out, k, s, delta, out, chart=None):
    CM.refuse_other_path(CM.record_path(chart or centre_file), CM.path_rec(M), chart or centre_file)
    ctx.prec = CM.KPREC
    if chart:
        pstr, T, G = chart2(chart, M)
    else:
        pstr, T = chart1(centre_file, use_out, M)
    p = CM.exact_p(pstr)
    ctx.prec = CM.KPREC
    d = arb(delta) * s
    pp = [p[i] + d * T[i][k] for i in range(M + 1)]
    if chart:
        # the second-order chart p(x) = p^ + T x + (0, Gamma[x_o, x_o] / 2), x = s delta e_k
        x0, x1 = (d if k == 0 else arb(0)), (d if k == 1 else arb(0))
        gx = gamma_xx(G, x0, x1)
        pp = pp[:2] + [pp[i] + gx[i - 2] / 2 for i in range(2, M + 1)]
    ps = [x.mid().str(60, radius=False) for x in pp]
    t0 = time.time()
    g, Dg, steps = CM.numerics_point(M, ps)
    nd = 40 if M <= 5 else 60      # M = 7: the differences over delta 1e-25 need the extra digits of Dg (up to 1e22)
    res = {"M": M, "k": k, "s": s, "delta": delta, "path": CM.path_rec(M), "p": ps, "p_hat": pstr, "chart": chart,
           "g": [x.str(nd) for x in g],
           "Dg": [[x.str(nd) for x in r] for r in Dg], "steps": steps, "sec": time.time() - t0,
           "note": "numerics (certify_M.numerics_point), not rigorous"}
    with open(out, "w") as fh:
        json.dump(res, fh, indent=1)
    print(f"fd point M = {M} k = {k} s = {s:+d} delta = {delta}: {sum(steps)} steps, {time.time() - t0:.0f} s -> {out}")


def combine(M, centre_file, use_out, prefix, out=None, verbose=True):
    """D2 (m x m x m, numpy float) and its error estimate from the saved points; D1 = Dgt(0) estimate"""
    m = M + 1
    ctx.prec = CM.KPREC
    _, T = chart1(centre_file, use_out, M)
    Tn = np.array([[float(T[i][j].mid()) for j in range(m)] for i in range(m)])
    # the differences are taken in arb at KPREC (Dgt has entries up to 1e14 and the inner steps are 1e-22: in double
    # precision the rounding of Dgt alone would be 1e19 in D2); only the results are converted to floats
    Tm = arb_mat(T)
    pts = {}
    path = CM.record_path(centre_file)
    for f in globmod.glob(prefix + "*.json"):
        d = json.load(open(f))
        CM.refuse_other_path(d.get("path"), path, f)
        path = path or d.get("path")
        Dg = arb_mat([[arb(arb(x).mid()) for x in r] for r in d["Dg"]])
        pts[(d["k"], d["s"])] = (arb(d["delta"]), Dg * Tm)

    def tonp(A):
        return np.array([[float(A[i, j].mid()) for j in range(m)] for i in range(m)])
    D2 = np.full((m, m, m), np.nan)
    err = np.full((m, m, m), np.nan)
    D2s = [[[None] * m for _ in range(m)] for _ in range(m)] if M >= 7 else None
    for k in range(m):
        if (k, 1) not in pts or (k, -1) not in pts:
            continue
        dl, Gp = pts[(k, 1)]
        _, Gm = pts[(k, -1)]
        c1 = (Gp - Gm) * (1 / (2 * dl))
        if (k, 2) in pts and (k, -2) in pts:
            _, Gp2 = pts[(k, 2)]
            _, Gm2 = pts[(k, -2)]
            c2 = (Gp2 - Gm2) * (1 / (4 * dl))
            R = (4 * c1 - c2) * arb(1) / 3
            D2[:, :, k] = tonp(R)                               # Richardson: fourth order
            err[:, :, k] = np.abs(tonp(c1 - c2)) / 3            # the size of the second-order term (estimate)
        else:
            R = c1
            D2[:, :, k] = tonp(c1)
        if D2s is not None:
            for i in range(m):
                for j in range(m):
                    D2s[i][j][k] = R[i, j].mid().str(45, radius=False)
    res = {"M": M, "centre": centre_file, "path": path, "D2": D2.tolist(), "err": err.tolist(), "T": Tn.tolist(),
           "points": sorted([list(k) for k in pts]), "note": "numerics (central differences), not rigorous"}
    if D2s is not None:
        res["D2_str"] = D2s
    if out:
        with open(out, "w") as fh:
            json.dump(res, fh, indent=1)
    if verbose:
        np.set_printoptions(precision=3, linewidth=160)
        for k in range(m):
            print(f"D2[:, :, {k}] (d/dx_{k} of Dgt, first-order chart):\n{D2[:, :, k]}")
            print(f"   error estimate (max) {np.nanmax(err[:, :, k]) if not np.all(np.isnan(err[:, :, k])) else float('nan'):.2e}")
    return D2, err


def d2_arb(fd):
    """D2 of a combine record as nested lists [i][j][k] of exact arb (at the current precision): from D2_str when
    present (M >= 7), else the stored floats (exact in binary)"""
    m = fd["M"] + 1
    if "D2_str" in fd:
        return [[[arb(arb(fd["D2_str"][i][j][k]).mid()) for k in range(m)] for j in range(m)] for i in range(m)]
    D2 = fd["D2"]
    if any(x != x for a in D2 for b in a for x in b):
        raise SystemExit("the finite differences miss a direction (NaN in D2): run its points first")
    return [[[arb(D2[i][j][k]) for k in range(m)] for j in range(m)] for i in range(m)]


def centre_D1(centre_file, T, M):
    """Dgt(0) = Dg T as an arb_mat at KPREC: Dg from the centre record's decimals (60 digits in a record of
    m7_zero_mp.py check --out, 20 in certify_M.refine's), T exact (chart1)"""
    ctx.prec = CM.KPREC
    with open(centre_file) as fh:
        rec = json.load(fh)
    rows = rec["history"][-1]["Dg"] if "history" in rec else rec["Dg"]
    Dg = arb_mat([[arb(arb(x).mid()) for x in r] for r in rows])
    return Dg * arb_mat(T)


def chart_D2_arb(D2, D1, G, M):
    """D^2 gt in the second-order chart: D2[., j, k] + sum_i Dgt1[., i] Gamma_{i, jk} for j, k outer (arb)"""
    m = M + 1
    out = [[[D2[i][j][k] for k in range(m)] for j in range(m)] for i in range(m)]
    for j in range(2):
        for k in range(2):
            for i in range(m):
                out[i][j][k] = out[i][j][k] + sum((D1[i, q] * G[q - 2][j + k] for q in range(2, m)), arb(0))
    return out


def yd2_mp(M, centre_file, fdfile, chart_file=None, use_out=False):
    """Y D^2 gt at 0 (Y = Dgt(0)^-1) in arb at KPREC, from the centre record's Dg and the finite differences' D2_str,
    in the first-order chart or the second-order chart of chart_file; returned as a float array (m, m, m)"""
    m = M + 1
    fd = json.load(open(fdfile))
    ctx.prec = CM.KPREC
    _, T = chart1(centre_file, use_out, M)
    D1 = centre_D1(centre_file, T, M)
    ctx.prec = CM.KPREC
    D2 = d2_arb(fd)
    if chart_file:
        G = [[arb(x) for x in r] for r in json.load(open(chart_file))["Gamma"]]
        D2 = chart_D2_arb(D2, D1, G, M)
    Y = D1.inv()
    YD2 = np.zeros((m, m, m))
    for j in range(m):
        for k in range(m):
            v = Y * arb_mat([[D2[i][j][k]] for i in range(m)])
            for i in range(m):
                YD2[i, j, k] = float(v[i, 0].mid())
    return YD2


def blocks_of(M):
    blocks = {"o": [0, 1]}
    for nu in range(3, M + 1, 2):
        blocks[f"z{nu}"] = [2 + (nu - 3), 3 + (nu - 3)]
    return blocks


def structure(M, centre_file, fdfile, chart_file=None, mp=None, use_out=False):
    """the scale estimates of the design (proof/A_M.md 10.4), numerics: Y D^2 gt at 0 (Y = Dgt(0)^-1, Dgt from the
    refinement's Dg times T), in the first-order chart, or in the second-order chart of chart_file, as the largest
    entry per (row block, pair block); and the box limits they imply if the enclosures were exact: an outer
    half-width h needs |Y D^2|_(o,oo) h < 1 (outer rows) and 2 |Y D^2|_(z,oz) h < 1 (inner rows); an inner width
    needs 2 |Y D^2|_(o,oH) w < 1 and |Y D^2|_(z,HH) w < 1."""
    m = M + 1
    if mp is None:
        mp = M >= 7
    if mp:
        YD2 = yd2_mp(M, centre_file, fdfile, chart_file, use_out)
    else:
        fd = json.load(open(fdfile))
        D2 = np.array(fd["D2"])
        T = np.array(fd["T"])
        with open(centre_file) as fh:
            rec = json.load(fh)
        Dg = np.array([[float(arb(x).mid()) for x in r] for r in (rec["history"][-1]["Dg"] if "history" in rec else rec["Dg"])])
        D1 = la.matmul(Dg, T)
        if chart_file:
            G = [[float(x) for x in r] for r in json.load(open(chart_file))["Gamma"]]
            for j in range(2):
                for k in range(2):
                    for i in range(2, m):
                        D2[:, j, k] += D1[:, i] * G[i - 2][j + k]
        Y = la.inv(D1, rtol=1.0)      # scale estimates printed to 3 digits, from the matrix as given: cond(D1) is 3.5e15 for M = 5 (the default 1e-8 refuses it)
        YD2 = la.matmul(Y, D2.reshape(m, m * m)).reshape(m, m, m)
    blocks = blocks_of(M)
    names = list(blocks)
    print(f"M = {M}: max |Y D^2 gt| per (row block, pair block) at 0 ({'second' if chart_file else 'first'}-order chart"
          f"{'; in arb at KPREC' if mp else ''})")
    print("   rows / pairs  " + "  ".join(f"{a + b:>9s}" for ai, a in enumerate(names) for b in names[ai:]))
    for r in names:
        vals = [np.fabs(YD2[np.ix_(blocks[r], blocks[a], blocks[b])]).max()
                for ai, a in enumerate(names) for b in names[ai:]]
        print(f"   {r:13s} " + "  ".join(f"{v:9.2e}" for v in vals))
    oo = np.fabs(YD2[np.ix_([0, 1], [0, 1], [0, 1])]).max()
    zoz = 0.0
    for z in names[1:]:
        for zz in names[1:]:
            zoz = max(zoz, np.fabs(YD2[np.ix_(blocks[z], [0, 1], blocks[zz])]).max())
    print(f"   outer rows: h < 1/|Y D^2|_(o,oo) = {1 / oo:.2e}; inner rows: h < 1/(2 max |Y D^2|_(z,oz)) = "
          f"{(1 / (2 * zoz)) if zoz else float('inf'):.2e}")
    for zz in names[1:]:
        a = np.fabs(YD2[np.ix_([0, 1], [0, 1], blocks[zz])]).max()
        b = max(np.fabs(YD2[np.ix_(blocks[z], blocks[zz], blocks[zz])]).max() for z in names[1:])
        print(f"   inner width {zz}: w < 1/(2 |Y D^2|_(o,o{zz})) = {1 / (2 * a):.2e} and < 1/|Y D^2|_(z,{zz}{zz}) = "
              f"{1 / b:.2e}")
    return YD2


def predicted(YD2, widths):
    """P_i = sum_jk |Y D^2 gt|_{i,jk} w_j w_k / w_i: the second-order part of |K_i| / w_i if the enclosure of D^2 gt over
    the box were exact (the C^2 test's pair terms, certify_M2.contributions, with |Y l W(X)| replaced by the numerics)"""
    A = np.fabs(YD2)
    m = len(widths)
    return [sum(A[i, j, k] * widths[j] * widths[k] for j in range(m) for k in range(m)) / widths[i] for i in range(m)]


def widths_of(M, h, ws):
    return [h, h] + [ws[(i // 2) % len(ws)] for i in range(M - 1)]


def choose_widths(M, YD2, target, hs=None, wexp=None):
    """the box on a grid of decades: for the largest h in hs that admits one, the inner widths (w3, w5, ...) of largest
    volume (product), ties to the smaller max P, with max_i P_i <= target and every inner width below h. Returns
    (h, ws, P) or None. At M = 5, h = 1e-10 and target 0.12 give the certified box (1e-18, 1e-19), whose largest P_i,
    0.111, matches its test (proof/A_M2.md 6.4)"""
    hs = hs or [float(f"1e-{e}") for e in range(6, 19)]
    wexp = wexp or list(range(10, 41))
    nz = (M - 1) // 2
    import itertools
    for h in hs:
        best = None
        for combo in itertools.product(wexp, repeat=nz):
            ws = [float(f"1e-{e}") for e in combo]
            if any(w >= h for w in ws):
                continue
            P = predicted(YD2, widths_of(M, h, ws))
            if max(P) > target:
                continue
            key = (-sum(combo), -max(P))
            if best is None or key > best[0]:
                best = (key, ws, P)
        if best is not None:
            return h, best[1], best[2]
    return None


def corner(M, chart_file, prefix, box, target, mutate=None):
    """the variation of Y Dgt over the box along the outer axes, measured at the points of run --chart (x = s delta
    e_k, k = 0, 1; delta = h for the box's corners): V_i(x) = sum_j |Y (Dgt(x) - Dgt(0))|_ij w_j / w_i and
    |Y gt(x) - x|_i / w_i, with Dgt(x) = Dg(p(x)) Dp(x), Dp(x) = T + (0, Gamma[x_o, .]) and Y = Dgt(0)^-1 (the centre
    record's Dg). Numerics, not rigorous. If V_i(x) >= 1 for an x in the box the test fails (the interval product
    (I - Y J(X)) X has radius at least V_i w_i in row i), so this is a necessary condition, measured along the outer
    axes, to all orders; P_i gives the second-order part from the centre alone. Pass: max V_i <= target at every
    point. Controls: --mutate=narrow divides the inner rows' widths by 1e4 (V_i of those rows times 1e4), must fail;
    --mutate=nochart drops Gamma from Dp(x), the first-order chart's Jacobian at the same points (it fails when the
    chart matters at this box: at M = 7, not at M = 5's box)"""
    ctx.prec = CM.KPREC
    m = M + 1
    with open(chart_file) as fh:
        centre = json.load(fh)["centre"]
    pstr, T, G = chart2(chart_file, M)
    D1 = centre_D1(centre, T, M)
    ctx.prec = CM.KPREC
    Y = D1.inv()
    wd = widths_of(M, box[0], box[1:])
    names = ["A", "w/w_inf"] + [f"{b}{nu}" for nu in range(3, M + 1, 2) for b in ("B", "C")]
    print(f"corner M = {M}{' [mutated: ' + mutate + ']' if mutate else ''}: chart {chart_file}, box h = {box[0]:g}, "
          f"w = {', '.join(f'{x:g}' for x in box[1:])}; V_i = sum_j |Y (Dgt(x) - Dgt(0))|_ij w_j / w_i, "
          f"then |Y gt(x) - x|_i / w_i")
    ok, n = True, 0
    cpath = CM.record_path(chart_file)
    for f in sorted(globmod.glob(prefix + "*.json")):
        with open(f) as fh:
            d = json.load(fh)
        if d.get("chart") is None or d["k"] > 1:
            continue
        CM.refuse_other_path(d.get("path"), cpath, f)
        n += 1
        ctx.prec = CM.KPREC
        x = arb(d["delta"]) * d["s"]
        x0, x1 = (x if d["k"] == 0 else arb(0)), (x if d["k"] == 1 else arb(0))
        Dp = arb_mat([[T[i][j] for j in range(m)] for i in range(m)])
        if mutate != "nochart":
            for i in range(2, m):
                g = G[i - 2]
                Dp[i, 0] = Dp[i, 0] + g[0] * x0 + g[1] * x1
                Dp[i, 1] = Dp[i, 1] + g[1] * x0 + g[2] * x1
        Dg = arb_mat([[arb(arb(v).mid()) for v in r] for r in d["Dg"]])
        YD = Y * (Dg * Dp - D1)
        gv = arb_mat([[arb(arb(v).mid())] for v in d["g"]])
        Yg = Y * gv
        Yg[d["k"], 0] = Yg[d["k"], 0] - x          # Y gt(x) - x: the part of gt beyond its linear term
        V = [sum(abs(float(YD[i, j].mid())) * wd[j] for j in range(m)) / wd[i] for i in range(m)]
        if mutate == "narrow":
            V = [v * (1e4 if i >= 2 else 1) for i, v in enumerate(V)]
        R = [abs(float(Yg[i, 0].mid())) / wd[i] for i in range(m)]
        ok &= max(V) <= target
        print(f"   x = {float(x.mid()):+.0e} e_{d['k']}: V " + " ".join(f"{v:.1e}" for v in V) + "  |Yg - x|/w "
              + " ".join(f"{r:.1e}" for r in R) + f"   max V {max(V):.2e} ({names[V.index(max(V))]})")
    ok &= n > 0
    print(f"corner M = {M}: {n} points, max V_i <= {target:g} at all: {ok}")
    return ok


def opts_of(argv):
    return {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else True) for a in argv if a.startswith("--")}


if __name__ == "__main__":
    argv = sys.argv[1:]
    o = opts_of(argv)
    pos = [a for a in argv[1:] if not a.startswith("--")]
    M = int(pos[0])
    if argv[0] == "run":
        run_point(M, o.get("centre"), "use_out" in o, int(o["k"]), int(o["s"]), o["delta"], o["out"], chart=o.get("chart"))
    elif argv[0] == "corner":
        b = [float(x) for x in o["box"].split(",")]
        sys.exit(0 if corner(M, o["chart"], o["glob"], b, float(o.get("target", "0.12")), o.get("mutate")) else 1)
    elif argv[0] == "combine":
        combine(M, o["centre"], "use_out" in o, o["glob"], o.get("out"))
    elif argv[0] == "structure":
        mp = None if "mp" not in o else o["mp"] in ("1", True)
        structure(M, o["centre"], o["fd"], o.get("chart"), mp=mp, use_out="use_out" in o)
    elif argv[0] == "widths":
        mp = None if "mp" not in o else o["mp"] in ("1", True)
        YD2 = structure(M, o["centre"], o["fd"], o.get("chart"), mp=mp, use_out="use_out" in o)
        if o.get("mutate") == "x10":
            YD2 = 10 * YD2          # control: the M = 5 rule must then not return the certified box
            print("[mutated: Y D^2 gt times 10]")
        names = ["A", "w/w_inf"] + [f"{b}{nu}" for nu in range(3, M + 1, 2) for b in ("B", "C")]
        if "box" in o:
            b = [float(x) for x in o["box"].split(",")]
            P = predicted(YD2, widths_of(M, b[0], b[1:]))
            print(f"box h = {b[0]:g}, w = {', '.join(f'{x:g}' for x in b[1:])}: P_i = "
                  + ", ".join(f"{nm} {p:.2e}" for nm, p in zip(names, P)) + f"; max {max(P):.2e}")
        else:
            t = float(o.get("target", "0.12"))
            r = choose_widths(M, YD2, t, hs=[float(x) for x in o["h"].split(",")] if "h" in o else None)
            if r is None:
                print(f"no box on the grid has max P_i <= {t:g}")
                sys.exit(1)
            h, ws, P = r
            print(f"largest box with max P_i <= {t:g}: h = {h:g}, w = {', '.join(f'{x:g}' for x in ws)}; P_i = "
                  + ", ".join(f"{nm} {p:.2e}" for nm, p in zip(names, P)))
