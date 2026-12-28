#!/usr/bin/env python3
"""far_box_cone.py: the light cone over the whole new box, e in [1/173, 1/98] (#89, proof/A_far_box_ends.md section B)

    far_box_cone.py run POLY.json --record=REC.json [--sub=8 --maxdepth=6 --N=100 --L=64 --procs=4 --out=FILE.json] [--mutate=nochange|nodes|cone|three]
    far_box_cone.py check POLY.json [--tmp=DIR] [--mutate=nochange|nodes]    planted: a center whose c is too large only with the ball's part, and one whose peak lies between the nodes (POLY.json: any center of rho 41/1024, e.g. box 5's)
    far_box_cone.py nkpoly OUT.json --box=A,B NODE0.json NODE1.json ...      the Chebyshev polynomial (nk_box.py's poly.json layout) through nk_point.py's saved centers at the box's nodes, in balls
    far_box_cone.py topoly OUT.json CHEB.npz                                 far_box_ends.py mkcheb's conv_cheb file as a poly.json at rho 41/1024

The box, J, M, lambda, J0 and r_new are the box record's (far_box_record.py, written by far_box_job.py merge), and POLY.json must be the file whose sha256 the record holds: there are no defaults, and
--box, --rnew, --J, --M, --lam or --J0 on the command line that differ from the record are refused. The selection equation's defect is checked at 2 K + 1 points of the box.
POLY.json is nk_box.py's poly.json: the Chebyshev coefficients in s = (2 e - A - B)/(B - A) of omega and of Y_(p,mu) rho^p, rho = 41/1024. The box's own center goes here when it exists.
For every e in the box and every x in the ball |x - xbar(e)|_* <= r_new of the box's proof, with r_t = kappa_l1 r_new (|dY|_1 + |d omega| <= r_t, kappa_l1 of far_box_join.py):
  e (sup |c|_1)^2 < rho   and   |Y(0, 1)| > 0                          (proposition 3b and section 7 item 3 of proof/A_all_spacetime.md)
cone_range.py's `certify_interval` does it on one interval of e (the center as a polynomial on a ball of e; the four rows of proof/A_finite_D_review.md section 3 for the change
in the ball); this program splits the box until every piece closes and prints the number of pieces. Exit 0 when every piece closes, the pieces cover the box exactly and the
selection equation's defect at the sample points is small. Balls of 100 bits; no 80-bit type is used (ARM Macs run it). Run from solver/inner_conv."""
import argparse
import json
import math
import multiprocessing as mp
import os
import sys
from fractions import Fraction

import numpy as np
from flint import acb, arb, arb_mat, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv = sys.argv; sys.argv = sys.argv[:1]
import cone_range as cr  # noqa: E402
import far_box_join as fj  # noqa: E402
import far_box_record as fr  # noqa: E402
sys.argv = _argv
FAILS = []


def say(ok, msg):
    if not ok: FAILS.append(msg)
    print(("ok   " if ok else "FAIL ") + msg, flush=True)
    return ok


def tofrac(x):
    return Fraction(float(arb(x).upper())) * (1 + Fraction(1, 10 ** 15))


def radius_t(rnew, J, M, lam, J0):
    """r_t = kappa_l1 r_new, an exact Fraction above it"""
    ctx.prec = 200
    return tofrac(fj.kappa_l1(dict(J=J, M=M, lam=lam, J0=J0))) * Fraction(rnew)


def split(lo, hi, k): return cr.split(lo, hi, k)


def pieces_run(poly, lo, hi, rt, N, L, sub, maxdepth, procs, mut=None, reach=True):
    """the pieces of [lo, hi] that close and the first ones that do not at maxdepth: each failing piece is cut in two"""
    todo = split(lo, hi, sub); done = []; depth = 0; bad = []
    with mp.get_context("spawn").Pool(procs, initializer=cr.worker_init, initargs=({"c": poly},)) as pool:
        while todo:
            res = pool.map(cr.interval_job, [("c", a, b, lo, hi, rt, N, L, mut, reach) for a, b in todo], chunksize=1)
            nxt = []
            for (a, b), R in zip(todo, res):
                if R["ok"]: done.append(R)
                elif depth < maxdepth: nxt += split(a, b, 2)
                else: bad.append((a, b, R))
            print(f"  depth {depth}: {len(todo)} pieces tried, {len(nxt) // 2} do not close and are cut in two", flush=True); todo = nxt; depth += 1
    return done, bad, depth


def nodes_run(poly, lo, hi, rt, N, L, K, procs, mut=None):
    """the fault: e m^2 at the K Chebyshev nodes only (zero width), as cone_range.py's `nodes` takes them"""
    es = [(lo + hi) / 2 + (hi - lo) / 2 * cr.node_x(i, K) for i in range(K)]
    with mp.get_context("spawn").Pool(procs, initializer=cr.worker_init, initargs=({"c": poly},)) as pool:
        res = pool.map(cr.interval_job, [("c", e, e, lo, hi, rt, N, L, mut, False) for e in es], chunksize=1)
    return res


def summarize(done, bad):
    allp = done + [x[2] for x in bad if "m" in x[2]]
    if not allp: return {}
    m = max(allp, key=lambda R: R["m"]); c = max(allp, key=lambda R: R["cone"]); y = min(allp, key=lambda R: R["y01"])
    return dict(pieces=len(done) + len(bad), m=float(m["m"]), e_m2=float(c["cone"]), e_m2_at=[float(c["lo"]), float(c["hi"])], rho_over=float(min(R["ratio"] for R in allp)), y01=float(y["y01"]),
                a=float(max(R["a"] for R in allp)), reach=float(min(R["reach"] for R in allp)))


def from_record(path, record, declared):
    """(record, its box, r_new, J, M, lam, J0 as a dict) of the box record, whose center file is path; a declared value that differs is refused"""
    try: rec = fr.load(record, poly=path)
    except fr.Refused as err: raise fr.Refused(f"the box record: {err}")
    got = dict(box=",".join(rec["e_box"]), rnew=repr(rec["r"]), J=rec["J"], M=rec["M"], lam=rec["lam"], J0=rec["J0"])
    for k, v in declared.items():
        if v is None: continue
        same = Fraction(v) == Fraction(got[k]) if k == "rnew" else (tuple(Fraction(x) for x in str(v).split(",")) == tuple(Fraction(x) for x in got[k].split(","))) if k == "box" else v == got[k]
        if not same: raise fr.Refused(f"--{k} {v} is not the box record's {got[k]}")
    return rec, got


def defect_points(lo, hi, K):
    """the 2 K + 1 Chebyshev extrema of the box (the ends among them) as exact dyadic numbers: a polynomial of the box's degree that is small at them is small on the box"""
    return [lo + (hi - lo) * (1 + Fraction(round(math.cos(math.pi * j / (2 * K)) * 2 ** 30), 2 ** 30)) / 2 for j in range(2 * K + 1)]


def run(path, record, declared, N, L, sub, maxdepth, procs, mut, out):
    try: rec, got = from_record(path, record, declared)
    except fr.Refused as err: print(f"FAIL REFUSED: {err}"); return 1
    box, rnew, J, M, lam, J0 = got["box"], got["rnew"], got["J"], got["M"], got["lam"], got["J0"]
    lo, hi = (Fraction(v) for v in box.split(","))
    P = cr.read_poly(path); rho = Fraction(P["rho"])
    if rho != Fraction(41, 1024) or rec["rho_l1"] != "41/1024": print(f"FAIL REFUSED: the center's rho is {rho}, the box's is 41/1024"); return 1
    rt = radius_t(Fraction(rnew), J, M, lam, J0)
    print(f"box [{lo}, {hi}] (D {float(2 + 1 / hi):.2f} to {float(2 + 1 / lo):.2f}), center {os.path.basename(path)}: K {P['K']} terms, powers to {P['JY']}, harmonics to {P['lay'].L}; r_new {float(Fraction(rnew)):.3e}, kappa_l1 {float(rt / Fraction(rnew)):.4f}, r_t {float(rt):.4e}", flush=True)
    if mut == "nodes":
        res = nodes_run(path, lo, hi, rt, N, L, int(sub), procs); done = [R for R in res]; bad = []; cov = True
        print(f"(--mutate=nodes) e m^2 at {len(res)} nodes only")
    else:
        done, bad, depth = pieces_run(path, lo, hi, rt, N, L, sub, maxdepth, procs, mut)
        cov = cr.covers(sorted([(R["lo"], R["hi"]) for R in done] + [(a, b) for a, b, _ in bad]), lo, hi)
    S = summarize(done, bad)
    if not S: print("FAIL no piece closes"); return 1
    ds = [(lo + (hi - lo) * (i + 1) / 4) for i in range(3)] if mut == "three" else defect_points(lo, hi, int(P["K"]))
    with mp.get_context("spawn").Pool(min(procs, len(ds)), initializer=cr.worker_init, initargs=({"c": path},)) as pool:
        dres = pool.map(cr.defect_job, [("c", lo, hi, e, N, L) for e in ds], chunksize=1)
    worst = max(float(d) for _, d in dres)
    ok = not bad and cov and worst < 1e-5
    print(f"{S['pieces']} pieces (covering the box exactly: {cov}); largest m {S['m']:.8g}; largest e m^2 {S['e_m2']:.8g} on [{S['e_m2_at'][0]:.6g}, {S['e_m2_at'][1]:.6g}] against rho {float(rho):.6g} (rho/(e m^2) >= {S['rho_over']:.4f}); "
          f"least |Y(0,1)| {S['y01']:.8g}; largest allowed |dc|_1 {S['a']:.3e}; every piece also closes up to r_t = {S['reach']:.3e}; defect of the selection equation at {len(ds)} points {worst:.2e} (< 1e-5)")
    if bad: print("pieces that do not close at the last depth:", [(float(a), float(b), R.get("why", "e m^2 or Y(0,1)")) for a, b, R in bad[:5]])
    print(("PASS" if ok else "FAIL") + f": {'every piece closes' if not bad else str(len(bad)) + ' pieces do not close'}")
    if out:
        json.dump(dict(S, box=[str(lo), str(hi)], rnew=float(Fraction(rnew)), r_t=float(rt), N=N, L=L, covers=cov, defect=worst, defect_points=len(ds), poly_sha256=rec["poly_sha256"], ok=ok, mutate=mut), open(out, "w"), indent=1)
    return 0 if ok else 1


# ---------------------------------------------------------------------------------------------------------------- polynomials
def nodes_exact(K): return [cr.node_x(k, K) for k in range(K)]


def cheb_T(x, K):
    t = [arb(1), x]
    while len(t) < K: t.append(2 * x * t[-1] - t[-2])
    return t[:K]


def pack(v):
    """[p, mu, re, im, re rest, im rest]"""
    re, im = v.real.mid(), v.imag.mid(); fr, fi = float(re), float(im)
    return fr, fi, float(re - fr), float(im - fi)


def nkpoly(out, box, files):
    """nk_box.py's poly: K saved centers at the nodes s_k (exact dyadic rationals, k = 0 .. K - 1, descending in s) -> Chebyshev coefficients, T^-1 in balls. The files are given in node order k = 0 ..."""
    ctx.prec = 200
    lo, hi = (Fraction(v) for v in box.split(",")); K = len(files); xs = nodes_exact(K); sk = [cr.fq(x) for x in xs]
    Tm = arb_mat([[v for v in cheb_T(s, K)] for s in sk]).inv()
    cs = [json.load(open(f)) for f in files]
    for k, (c, x) in enumerate(zip(cs, xs)):
        e = (lo + hi) / 2 + (hi - lo) / 2 * x; D = Fraction(c["D"]) if "/" in str(c["D"]) or str(c["D"]).replace(".", "").isdigit() else None
        assert D is not None and abs(1 / (D - 2) - e) < Fraction(1, 10 ** 12), f"file {files[k]} is at D {c['D']}, not the node {k}'s e = {float(e)!r} (D {float(2 + 1 / e)})"
    rho = cs[0]["rho"]; assert all(c["rho"] == rho for c in cs)
    keys = sorted({(v[0], v[1]) for c in cs for v in c["Y"]}); vals = [{(v[0], v[1]): acb(arb(v[2]) + v[4], arb(v[3]) + v[5]) for v in c["Y"]} for c in cs]
    Yc = [[] for _ in range(K)]
    for key in keys:
        col = [d.get(key, acb(0)) for d in vals]
        for m in range(K):
            z = sum((col[k] * Tm[m, k] for k in range(K)), acb(0)).mid()
            if abs(complex(z)) > 1e-40: Yc[m].append([key[0], key[1], *pack(z)])
    wc = [sum((arb(c["omega"]) * Tm[m, k] for k, c in enumerate(cs)), arb(0)).mid().str(45, radius=False) for m in range(K)]
    json.dump(dict(rho=rho, w=wc, Y=Yc, Eh=[]), open(out, "w")); print(f"wrote {out}: K {K}, box [{lo}, {hi}], {sum(len(y) for y in Yc)} coefficients; coefficient sizes |w_m| " + " ".join(f"{abs(float(arb(v))):.1e}" for v in wc))
    return 0


def topoly(out, npz):
    ctx.prec = 200
    z = np.load(npz); C = z["C"]; J, M = int(z["J"]), int(z["M"]); rho0 = float(z["rho"]); q = cr.fq(Fraction(41, 1024)) / arb(rho0); K = (M + 1) // 2; n = 2 * K * (J + 1)
    Y = []; w = []
    for m in range(C.shape[0]):
        ys = []
        for p in range(J + 1):
            f = q ** p
            for i in range(K):
                j = (p * K + i) * 2; re, im = arb(float(C[m, j])) * f, arb(float(C[m, j + 1])) * f; mu = 2 * i + 1
                a, b, c_, d = pack(acb(re, im)); ys.append([p, mu, a, b, c_, d]); a, b, c_, d = pack(acb(re, -im)); ys.append([p, -mu, a, b, c_, d])
        Y.append(ys); w.append(arb(float(C[m, n])).str(45, radius=False))
    json.dump(dict(rho="41/1024", w=w, Y=Y, Eh=[]), open(out, "w")); print(f"wrote {out}: {C.shape[0]} terms, J {J}, M {M}")
    return 0


# ---------------------------------------------------------------------------------------------------------------- checks
def planted_poly(base, out, scale=1.0, bump=0.0, K=None, rho=None):
    """the base poly with every Y coefficient of term 0 times scale, plus bump * (term 0) T_K: T_K vanishes at the K nodes, so a center with a bump has the base's values there"""
    o = json.load(open(base)); Y = o["Y"]; K = K or len(Y)
    Y0 = [[v[0], v[1], v[2] * scale, v[3] * scale, v[4] * scale, v[5] * scale] for v in Y[0]]
    Yn = [Y0] + [[[v[0], v[1], v[2] * scale, v[3] * scale, v[4] * scale, v[5] * scale] for v in y] for y in Y[1:]]
    if bump:
        while len(Yn) <= K: Yn.append([])
        Yn[K] = [[v[0], v[1], v[2] * bump, v[3] * bump, v[4] * bump, v[5] * bump] for v in Y0]
    w = list(o["w"])
    while len(w) < len(Yn): w.append("0")
    json.dump(dict(rho=str(rho) if rho else o["rho"], w=w, Y=Yn, Eh=[]), open(out, "w"))


def cone_piece(poly, a, b, box_lo, box_hi, rt, N, L):
    """e m^2, nc and the verdict of the piece [a, b] of a box (honest: `certify_interval`); (None, None) when the rows do not close"""
    ctx.prec = 100; P = cr.read_poly(poly); R = cr.certify_interval(P, cr.Cheb(box_lo, box_hi), a, b, cr.fq(rt), N, L, None, False)
    return (float(R["cone"]), float(R["nc"] ** 2 * float(b))) if R else (None, None)


def check(base, tmp, mut):
    """Two planted faults the run must refuse, on the base center at e = 1/98 with its coefficients read at a planted rho' (the same numbers at another scale: another center) tuned so that
    (1) the ball's part decides: e nc^2 < rho' <= e (nc + a)^2 at the ball r_t = 3e-3 (the roots of e m^2 = rho' for m = nc and for m = nc + a bracket rho'); --mutate=nochange takes m = nc and accepts it;
    (2) a peak between the nodes decides: Y (1 + 0.01 T_8(s)) equals the base at the 8 Chebyshev nodes; --mutate=nodes takes e m^2 at the nodes only and accepts it."""
    N, L = 40, 32; procs = 4; Kn = 8; rt = Fraction(3, 1000); tiny = Fraction(1, 10 ** 12); e = Fraction(1, 98)
    lo, hi = e * (1 - Fraction(1, 4096)), e; Fc = lambda c: c
    def g(rho, r, what):
        planted_poly(base, f"{tmp}/p_r.json", rho=rho); c, nc2 = cone_piece(f"{tmp}/p_r.json", lo, hi, lo, hi, r, N, L)
        return None if c is None else (c if what == "m" else nc2) - float(rho)

    def root(r, what):
        a, b = Fraction(5, 1000), Fraction(41, 1024)
        for _ in range(26):
            mid = (a + b) / 2; v = g(mid, r, what)
            if v is None or v < 0: b = mid
            else: a = mid
        return a
    rh, rn = root(rt, "m"), root(rt, "n"); r0 = root(tiny, "m")
    rho = (rh + rn) / 2; print(f"planted rho' {float(rho):.6f} between the roots {float(rn):.6f} (m = nc) and {float(rh):.6f} (m = nc + a) at e = 1/98, r_t = {float(rt)}; root without a ball {float(r0):.6f}", flush=True)
    c0 = f"{tmp}/p_base.json"; planted_poly(base, c0, rho=rho); pk = f"{tmp}/p_peak.json"; planted_poly(base, pk, bump=0.01, K=Kn, rho=rho)

    wide = e * (1 - Fraction(1, 32))

    def verdict(poly, r, sub=1):
        """(accepted, largest e m^2, why refused): sub pieces of the box as run takes them (sub 1: the narrow box [lo, hi]; else the box [e (1 - 1/32), e] cut in sub), or --mutate=nodes: e m^2 at the 8 nodes of that box only"""
        b0 = lo if sub == 1 else wide
        if mut == "nodes": res = nodes_run(poly, b0, hi, r, N, L, Kn, procs); done, bad = [R for R in res if R["ok"]], [(R["lo"], R["hi"], R) for R in res if not R["ok"]]
        else: done, bad, _ = pieces_run(poly, b0, hi, r, N, L, sub, 0, procs, "nochange" if mut == "nochange" else None, False)
        cones = [float(R["cone"]) for R in done] + [float(x[2]["cone"]) for x in bad if "cone" in x[2]]
        nc_, nr_ = sum(1 for x in bad if "cone" in x[2] and float(x[2]["cone"]) >= float(rho)), sum(1 for x in bad if "cone" not in x[2]); why = "e m^2 >= rho" if nc_ else "the rows or the contraction do not close"; why += f" ({nc_} pieces by the cone, {nr_} by the rows)" if bad else ""
        return (not bad), max(cones + [0.0]), why
    a, c, _ = verdict(c0, tiny); say(a, f"the planted center, no ball (r_t {float(tiny):.0e}): accepted (e m^2 {c:.6f} < rho' {float(rho):.6f})")
    a, c, why = verdict(c0, rt); say(not a and why.startswith("e m^2 >= rho"), f"the same center with the ball r_t = {float(rt)}: {'refused' if not a else 'ACCEPTED, it must be refused'} ({why}; e m^2 {c:.6f} against rho' {float(rho):.6f}; with m = nc it would be {g(rho, rt, 'n') + float(rho):.6f})")
    a, c, _ = verdict(c0, tiny, 8); say(a, f"the planted center on the box [e (1 - 1/32), e] in 8 pieces, no ball: accepted (e m^2 {c:.6f} < rho' {float(rho):.6f})")
    a, c, why = verdict(pk, tiny, 8); say(not a and why.startswith("e m^2 >= rho"), f"a planted peak between the {Kn} nodes (Y times 1 + 0.01 T_{Kn}(s), the base at the nodes): {'refused' if not a else 'ACCEPTED, it must be refused'} ({why}; e m^2 {c:.6f} against rho' {float(rho):.6f})")
    print("exit", 1 if FAILS else 0)
    return 1 if FAILS else 0


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("cmd"); ap.add_argument("args", nargs="*"); ap.add_argument("--box"); ap.add_argument("--rnew"); ap.add_argument("--record"); ap.add_argument("--J", type=int)
    ap.add_argument("--M", type=int); ap.add_argument("--lam", type=float); ap.add_argument("--J0", type=int); ap.add_argument("--N", type=int, default=100); ap.add_argument("--L", type=int, default=64)
    ap.add_argument("--sub", type=int, default=8); ap.add_argument("--maxdepth", type=int, default=6); ap.add_argument("--procs", type=int, default=4); ap.add_argument("--out"); ap.add_argument("--mutate"); ap.add_argument("--tmp", default="/tmp")
    a = ap.parse_intermixed_args()
    if a.mutate not in (None, "nochange", "nodes", "cone", "three"): print("unknown mutation", a.mutate); return 2
    if a.cmd == "run":
        if not a.record: print("FAIL REFUSED: run needs --record=REC.json, the box proof's record"); return 1
        return run(a.args[0], a.record, dict(box=a.box, rnew=a.rnew, J=a.J, M=a.M, lam=a.lam, J0=a.J0), a.N, a.L, a.sub, a.maxdepth, a.procs, a.mutate, a.out)
    if a.cmd == "check": return check(a.args[0], a.tmp, a.mutate)
    if a.cmd == "nkpoly": return nkpoly(a.out or a.args[0], a.box, a.args[1:] if not a.out else a.args)
    if a.cmd == "topoly": return topoly(a.args[0], a.args[1])
    print(__doc__); return 2


if __name__ == "__main__":
    sys.exit(main())
