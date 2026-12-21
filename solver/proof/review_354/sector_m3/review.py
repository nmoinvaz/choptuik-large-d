"""Independent review of lemma S(3) and lemma 6b0(3) (issue #354, notes/P2_remaining.md 9).

A second implementation, in mpmath interval arithmetic (iv, 256 bits), of the majorant contraction of lemma S at
M = 3 (proof/A_lemmas_M.md 3, proof/A_certify.md 11.3) and of the old sector lemma it leans on, and the geometry of
lemma 6b0 (A_certify.md 11.4). It reads no code of the certificate (lemma6_sector_M.py, fixed_point*.py); the system
is checked against solver/inner_stokes/inner_np.py.

Checks (exit 1 if any fails):
    (P0) the system: my right-hand side against inner_np.Inner.rhs at 20 random points, and my truncated series at
         xi0 = 0.1 e^{3 i pi/8} against Inner.series_at, relative 1e-12;
    (P1) the residual numerators vanish below their structural orders: at x^ each coefficient contains 0 and is below
         1e-45 of its order's scale, over the box each contains 0;
    (P2) lemma S(3) over x^ +- 1e-6, R+ = 0.01, k = 20, N = 53, plain splitting: Lambda < 1 and F + Lambda rho < rho;
    (P3) the old sector lemma over the box, rays |arg xi - 3pi/8| <= 0.2, r0 = 0.1, diag, k = 20, 30, 40: at least
         one k contracts;
    (P4) lemma 6b0's geometry: D in polar form, the radius (R+ sin 0.4)^{1/2} >= 0.0624, g0 = 257 >= 1/(R+ sin 0.4);
    (P5) term audit: every group's operator on t^{k_j} at sample points (double precision) <= its majorant entry;
    (P5b) the groups add up to the derivative of the right-hand side, relative 1e-6.

    python3 review.py [--mutate=coef|drop|rp|sector|series] [--json=out.json] [--scan]

Controls, each must exit 1: --mutate=coef ((2 + s) in -(2 + s) Q times 1.1 everywhere: P0), --mutate=drop (the group
[[C E] P] dropped from the v rows' majorant: P5), --mutate=rp (R+ = 0.13^2: P2), --mutate=sector (half-angle 0.45:
P3), --mutate=series (P_{+3}'s order-5 coefficient times 1 + 1e-6: P1).
"""

import json
import os
import sys
import time

import numpy as np
from mpmath import iv, mpf

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import audit as au      # noqa: E402
from common import use_precision  # noqa: E402
use_precision()
import common as cm     # noqa: E402
import geom             # noqa: E402
import maj as mj        # noqa: E402
import series as se     # noqa: E402

N, K_S, BOX = 53, 20, "1e-6"
QUOTED = {"radius_xi": mpf("0.0624"), "radius_xi_log": mpf("0.06240"), "real_xi_doc": mpf("0.0841"),
          "real_xi_log": mpf("0.08409"), "g0": mpf("257")}
TOL_SYS, TOL_ID, TOL_AUDIT, TOL_GROUP = 1e-12, 1e-45, 1e-9, 1e-6


def f(x):
    return float(cm.hi(x))


def summary(tag, r, R, k):
    lines = [f"{tag}: ok {r['ok']}, contraction <= {f(r['lam']):.6f} (at eta = 0: {f(r['lam0']):.6f}), "
             f"forcing F <= {f(r['F']):.4e}"]
    if r["rho"] is not None:
        lines.append(f"  ball rho = {f(r['rho']):.4e}: F + Lambda rho = {f(r['lhs']):.4e} < rho: "
                     f"{cm.hi(r['lhs']) < cm.lo(r['rho'])}; |eta| <= {float(r['eta']):.3e} at |z| = R (p, v, c)")
    lines.append("  weights (norm max w_i ||eta_i||, scaled to min 1): " + ", ".join(f"{x:.4f}" for x in r["w"]))
    lines.append("  largest entries (unweighted): " + ", ".join(f"{a} {v:.4g}" for a, v in mj.largest_entries(r["L"])))
    return "\n".join(lines)


def rec(r):
    out = {k: r[k] for k in ("ok",)}
    for k in ("lam", "lam0", "F", "rho", "lhs"):
        out[k] = None if r.get(k) is None else f(r[k])
    out["eta"] = float(r["eta"]) if r.get("eta") is not None else None
    out["w"] = [float(x) for x in r["w"]]
    out["L"] = [[f(x) for x in row] for row in r["L"]]
    out["Fi"] = [f(x) for x in r["Fi"]]
    if r.get("Lg"):
        out["Lg"] = {g: [[f(x) for x in row] for row in M] for g, M in r["Lg"].items()}
    if r.get("rows"):
        out["rows"] = [f(x) for x in r["rows"]]
    return out


def main(argv):
    opts = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), "1") for a in argv)
    mut = opts.get("mutate")
    if mut:
        cm.MUT.add(mut)
    iv.prec = 256
    R_S = iv.mpf("0.0169") if mut == "rp" else iv.mpf("0.01")
    half = "0.45" if mut == "sector" else "0.2"
    out = {"mutate": mut, "N": N, "k_S": K_S, "box": BOX, "x_hat": list(cm.X_HAT), "R_S": f(R_S), "half_angle": half}
    fails = []
    t0 = time.time()
    print(f"review of lemma S(3), lemma 6b0(3) (#354); mutation: {mut}; iv.prec {iv.prec}")

    # (P0) the system
    sys_rel = se.check_system()
    xs0, w0 = cm.iv_params(None)
    P0, V0, C0 = se.recursion(xs0, w0, N)
    ser_rel, jt = se.check_series(P0, V0, C0, N, float(w0.mid))
    p0 = sys_rel <= TOL_SYS and ser_rel <= TOL_SYS
    print(f"(P0) rhs against inner_np.Inner.rhs: {sys_rel:.2e}; series at xi0 = 0.1 e^(3 i pi/8) against "
          f"series_at (its truncation {jt}): {ser_rel:.2e}; bar {TOL_SYS:g}: {'PASS' if p0 else 'FAIL'}")
    out["P0"] = dict(rhs=sys_rel, series=ser_rel, jt=jt, ok=p0)
    fails += [] if p0 else ["P0"]

    # (P1) the identity at the centre and over the box
    num0 = se.residual(P0, V0, C0, N, w0)
    bad0, worst0, first0 = se.identity_check(num0, P0, V0, C0, N, tol=TOL_ID)
    xs, w = cm.iv_params(BOX)
    P, V, C = se.recursion(xs, w, N)
    num = se.residual(P, V, C, N, w)
    badb, worstb, firstb = se.identity_check(num, P, V, C, N)
    p1 = not bad0 and not badb
    print(f"(P1) centre: {len(bad0)} coefficients below the structural orders fail (worst {worst0:.2e} of scale, bar "
          f"{TOL_ID:g}), first nonzero orders {first0}; box: {len(badb)} do not contain 0: {'PASS' if p1 else 'FAIL'}")
    if bad0:
        print("     first failures at the centre:", bad0[:4])
    out["P1"] = dict(centre_bad=len(bad0), centre_worst=worst0, first_centre=first0, box_bad=len(badb), ok=p1)
    fails += [] if p1 else ["P1"]
    print(f"     largest |P_52|: {max(f(abs(x)) for x in P[52].values()):.4e}; widths over the box at order 52: "
          f"{max(f(x.real.delta) for x in P[52].values()):.3e}")

    # (P2) lemma S
    try:
        kS = mj.kern_S(K_S, R_S)
        rS = mj.prove(P, V, C, num, N, K_S, R_S, kS, "plain", w)
    except ValueError as e:
        rS = None
        print(f"(P2) lemma S refused: {e}")
    if rS is not None:
        print(f"(P2) lemma S on D, R+ = {float(R_S.mid):g}, U0 = sqrt2/R+, k = {K_S}, N = {N}, a_eff = "
              f"{f(kS['a']):.6f}, plain, over x^ +- {BOX}")
        print(summary("     lemma S", rS, R_S, K_S))
    p2 = rS is not None and rS["ok"]
    print(f"(P2) {'PASS' if p2 else 'FAIL'}")
    out["P2"] = dict(ok=p2, a_eff=f(kS["a"]) if rS else None, run=rec(rS) if rS else None)
    fails += [] if p2 else ["P2"]

    if "scan" in opts:
        out["scan_point"] = {}
        for kk in (10, 20, 30):
            r = mj.prove(P0, V0, C0, num0, N, kk, iv.mpf("0.01"), mj.kern_S(kk, iv.mpf("0.01")), "plain", w0)
            print(f"     scan at the point x^: k = {kk}: contraction {f(r['lam']):.4f}, ok {r['ok']}, "
                  f"|eta| <= {float(r['eta']):.2e}")
            out["scan_point"][kk] = dict(lam=f(r["lam"]), ok=r["ok"], eta=float(r["eta"]), F=f(r["F"]))

    # (P3) the old sector lemma
    R_O = iv.mpf("0.1") ** 2
    out["P3"] = {}
    any_ok = False
    rO = {}
    try:
        kO = mj.kern_ray(half)
        print(f"(P3) old sector lemma: rays |arg xi - 3pi/8| <= {half}, |xi| <= 0.1, diag, a = min -cos(arg z)/2 = "
              f"{float(cm.lo(kO['a'])):.6f}, over x^ +- {BOX}")
        for kk in (20, 30, 40):
            r = mj.prove(P, V, C, num, N, kk, R_O, kO, "diag", w)
            rO[kk] = r
            print(summary(f"     k = {kk}", r, R_O, kk))
            out["P3"][kk] = rec(r)
            any_ok = any_ok or r["ok"]
    except ValueError as e:
        print(f"(P3) old sector lemma refused: {e}")
    print(f"(P3) {'PASS' if any_ok else 'FAIL'}")
    out["P3"]["ok"] = any_ok
    fails += [] if any_ok else ["P3"]

    # (P4) geometry
    res, gf, rep = geom.check("0.0169" if mut == "rp" else "0.01", half, "0.1", QUOTED)
    print(f"(P4) D = {{r e^(i th): 0 <= th < 3pi/4, r <= R+ sin(th + pi/4)}} (random points disagreeing: "
          f"{res['polar_mismatches']}); radius in xi (R+ sin 2d)^(1/2) = [{float(cm.lo(res['radius_xi'])):.10f}, "
          f"{float(cm.hi(res['radius_xi'])):.10f}]; real reach (R+/sqrt2)^(1/2) = "
          f"[{float(cm.lo(res['real_xi'])):.10f}, {float(cm.hi(res['real_xi'])):.10f}]; 1/(R+ sin 2d) = "
          f"{float(cm.hi(res['g0'])):.6f}; min radius by subdivision {float(cm.lo(res['min_radius_z_subdiv'])):.6e}")
    for x in rep:
        print("     REPORT:", x)
    for x in gf:
        print("     FAIL:", x)
    p4 = not gf
    print(f"(P4) {'PASS' if p4 else 'FAIL'}")
    out["P4"] = dict(ok=p4, radius_xi=[float(cm.lo(res["radius_xi"])), float(cm.hi(res["radius_xi"]))],
                     real_xi=[float(cm.lo(res["real_xi"])), float(cm.hi(res["real_xi"]))],
                     g0=float(cm.hi(res["g0"])), reports=rep, fails=gf)
    fails += [] if p4 else ["P4"]

    # (P5) term audit, (P5b) group check
    wf = float(w0.mid)
    p5 = True
    out["P5"] = {}
    Rf = 0.01 if mut != "rp" else 0.0169
    zS = [0.999 * Rf * np.exp(1j * np.pi / 4), 0.999 * Rf / np.sqrt(2),
          0.999 * Rf * np.sin(0.4) * np.exp(1j * (3 * np.pi / 4 - 0.4)), 0.5 * Rf * np.exp(1j * np.pi / 2)]
    if rS is not None and rS.get("Lg"):
        worst, where = au.audit(P0, V0, C0, N, K_S, wf, rS["Lg"], "plain", zS, "S")
        mx = max(worst.values())
        print(f"(P5) lemma S, 4 points of D: largest actual / majorant per group: "
              + ", ".join(f"{g} {v:.4f}" for g, v in worst.items()))
        if mx > 1 + TOL_AUDIT:
            p5 = False
            print("     over the bar:", {g: where.get(g) for g, v in worst.items() if v > 1 + TOL_AUDIT})
        out["P5"]["S"] = worst
    zO = [0.999e-2 * np.exp(1j * (3 * np.pi / 4 + dd)) for dd in (-0.4, 0.0, 0.4)] + [0.5e-2 * np.exp(3j * np.pi / 4)]
    for kk, r in rO.items():
        if not r.get("Lg"):
            continue
        worst, where = au.audit(P0, V0, C0, N, kk, wf, r["Lg"], "diag", zO, "ray")
        mx = max(worst.values())
        print(f"(P5) old sector lemma k = {kk}, 4 points: " + ", ".join(f"{g} {v:.4f}" for g, v in worst.items()))
        if mx > 1 + TOL_AUDIT:
            p5 = False
            print("     over the bar:", {g: where.get(g) for g, v in worst.items() if v > 1 + TOL_AUDIT})
        out["P5"][f"sector_k{kk}"] = worst
    gc = au.group_check(P0, V0, C0, N, wf, [0.006 * np.exp(0.7j), 0.004, 0.008 * np.exp(2.1j)])
    print(f"(P5b) groups against the derivative of the right-hand side: {gc:.2e} (bar {TOL_GROUP:g})")
    p5b = gc <= TOL_GROUP
    print(f"(P5) {'PASS' if p5 else 'FAIL'}; (P5b) {'PASS' if p5b else 'FAIL'}")
    out["P5"]["ok"] = p5
    out["P5b"] = dict(rel=gc, ok=p5b)
    fails += ([] if p5 else ["P5"]) + ([] if p5b else ["P5b"])

    out["fails"] = fails
    out["seconds"] = round(time.time() - t0, 1)
    print(f"REVIEW {'PASS' if not fails else 'FAIL: ' + ', '.join(fails)} ({out['seconds']} s)")
    if "json" in opts:
        with open(opts["json"], "w") as fh:
            json.dump(out, fh, indent=1, default=str)
    return 0 if not fails else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
