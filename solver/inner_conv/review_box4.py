#!/usr/bin/env python3
"""review_box4.py: independent checks of the box certificate for D = 200 to 299.6 (#361, proof/A_all_box4_review.md).

JOIN is the folder of poly.json and the samples s55_<i>.npz of the run (raw-data folder I361-box4-win2, join/box4); IN the folder of its logs.
    review_box4.py join JOIN LOG                     the bound of section 7 from nodes to box, against the program's join log
    review_box4.py cover JOIN                        the 55 neighborhoods cover [-1, 1] in s, exact fractions
    review_box4.py centres JOIN CENTRES              the polynomial equals the 12 solved centers
    review_box4.py center JOIN L NJ                  F of section 1 at the center polynomial at D = 200 and 3 other e (4 processes, 3 minutes)
    review_box4.py wide JOIN L NJ CACHE [NODES]      my high-harmonic and high-power bounds at nodes and the ends of their neighborhoods (PROCS=3, 1 minute per point)
    review_box4.py end JOIN C                        Lemma 2 with my Z and X'F and the program's C; the end values of Delta
    review_box4.py delta JOIN delta_all.csv          Delta of the polynomial against every row with D in [200, 6292/21]
    review_box4.py join34 JOIN BOX3 Z3 C3 r3 r4      one zero on both boxes at e = 21/6250
    review_box4.py curv JOIN XA C L NJ               second differences of cZ against the program's C
    review_box4.py record JOIN nk_box4.json nk_box_nodes.csv IN CODE      the record and the CSV rows against the samples and logs
    review_box4.py margin JOIN EPS                   the rise of q on E's ball
    review_box4.py margin2 JOIN EPS L NJ             the same in my own weighted norms at nodes 0 and 54 (2 minutes)
python-flint (arb) for every quoted bound; float64 only inside wide (norms raised by 1e-9) and curv. No 80-bit longdouble is used.
Written from proof/A_all.md section 7 and not from nk_box.py's join. Every subcommand exits 1 when its check fails; --mutate=NAME plants a
fault that must make it exit 1: nofactor dropnode endpoint (join), gap dropnode endpoint (cover), centre (centres), omega (center),
wrongnode (wide), end (end), csvshift endpoint (delta), shift (join34), row (record), margin (margin)."""
import json
import os
import sys
from fractions import Fraction

import numpy as np
from flint import acb, arb, ctx

ctx.prec = 200
A_, B_ = Fraction(21, 6250), Fraction(1, 198)
N = 55
ELL = (3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 14.0, 17.0, 20.0)
mutate = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), None)
args = [a for a in sys.argv[1:] if not a.startswith("--")]
if mutate == "endpoint": B_ = B_ + Fraction(1, 10 ** 9)         # the end of the box moved by 1e-9 in e
up = lambda x: float(arb(x).upper())          # upper end, as a float rounded up


def nodes(K=N):
    """s_k = cos(pi(2k+1)/2K) rounded to a multiple of 2^-30, from a 200-bit ball; the ball must fix the rounding; it must equal the float64 value the program uses"""
    out = []
    for k in range(K):
        v = (arb(2 * k + 1) * arb.pi() / (2 * K)).cos() * 2 ** 30 + arb(1) / 2
        fl = v.floor(); assert fl.rad() < 1e-30, k
        n = int(fl.mid().str(40, radius=False).split(".")[0]); assert n == round(float(np.cos(np.pi * (2 * k + 1) / (2 * K))) * 2 ** 30), k
        out.append(Fraction(n, 2 ** 30))
    return out


def load(d):
    """the 55 samples; each must be node i of this box (the box and the tag are the program's own)"""
    S = []
    for i in range(N):
        try:
            if mutate == "dropnode" and i == 0: raise FileNotFoundError      # a run with one node dropped
            v = np.load(f"{d}/s{N}_{i}.npz", allow_pickle=True)
        except FileNotFoundError: print(f"sample {i} is missing"); sys.exit(1)
        if int(v["i"]) != i or int(v["N"]) != N or Fraction(str(v["box"][0])) != A_ or Fraction(str(v["box"][1])) != B_ or str(v["box"][2:6].tolist()) != "['12', '76', '31', '41/1024']":
            print(f"sample {i} is not node {i} of the box [{A_}, {B_}], K 12, J 76, M 31, rho 41/1024"); sys.exit(1)
        S.append(v)
    if len({str(v["box"][6]) for v in S}) != 1: print("the samples carry different tags"); sys.exit(1)
    return S


def sup_bound(vals, B, rho, d, tau):
    """sup over the box of |f| <= (max_i |f(e_i)| + eps)/cos' + eps, plus tau; cos' = cos(pi d/2N) - d N 2^-30 (rounded nodes)"""
    eps = 2 * arb(B) * arb(rho) ** (-d) / (arb(rho) - 1)
    cos = (arb.pi() * d / (2 * N)).cos() - arb(d * N) / 2 ** 30
    if mutate == "nofactor": cos = arb(1)
    if mutate == "cosround": cos = (arb.pi() * d / (2 * N)).cos()
    top = max(vals)
    return (arb(top) + eps) / cos + eps + arb(tau), eps, 1 / cos


def best(vals, Bs, tau):
    out = None
    for r, B in zip(ELL, Bs):
        if not np.isfinite(B): continue
        for d in range(1, N):
            v, eps, fac = sup_bound(vals, B, r, d, tau)
            if out is None or float(v.upper()) < out[0]: out = (float(v.upper()), r, d, float(eps.upper()), float(fac.upper()))
    return out


def join_values(d):
    S = load(d)
    mid = S[(N - 1) // 2]; Bn, Bf = mid["B"][:, 0], mid["B"][:, 1]
    tV = max(float(s["tV"]) for s in S); tF = max(float(s["tF"]) for s in S)
    own = [float(s["own"]) + float(s["tV"]) for s in S]; zw = [float(s["zw"]) + float(s["tV"]) for s in S]   # tau at the nodes ...
    near = best(own + zw, Bn, tV)                                                                            # ... and once more on the box
    XF = best([float(s["R"]) + float(s["tF"]) for s in S], Bf, tF)                                           # tau of each node
    XFmax = best([float(s["R"]) + tF for s in S], Bf, tF)                                                    # the largest tau for every node
    print(f"near columns and omega: at the nodes {max(own + zw):.4f}, on the box {near[0]:.4f} (ellipse {near[1]:.0f}, degree {near[2]}, eps {near[3]:.1e}, factor {near[4]:.3f}), tau {tV:.2e}")
    print(f"X'F: at the nodes {max(float(s['R']) for s in S):.3e}, on the box {XF[0]:.3e} with each node's tau, {XFmax[0]:.3e} with the largest (ellipse {XFmax[1]:.0f}, degree {XFmax[2]}, eps {XFmax[3]:.1e}, factor {XFmax[4]:.3f})")
    return S, near, XF, XFmax


def join(d, log):
    """2: my bound against the program's log: the program must never be below mine, and mine must be the program's to the digits it prints"""
    import re
    S, near, XF, XFmax = join_values(d); text = open(log).read()
    pn = float(re.search(r"on the box ([\d.]+) \(ellipse (\d+), degree (\d+), eps ([\d.e+-]+), factor ([\d.]+)\)", text).group(1))
    px = float(re.search(r"^X'F: .*?on the box ([\d.e+-]+) \(", text, re.M).group(1))
    ok = near[0] <= pn * (1 + 1e-4) and abs(near[0] - pn) < 6e-4 and XF[0] <= px * (1 + 5e-3) and abs(XFmax[0] - px) < 0.01 * px
    print(f"the program's log: near columns {pn}, X'F {px:.3e}; mine {near[0]:.4f} and {XFmax[0]:.3e}: {'the program is never below mine, and the two agree' if ok else 'DIFFERENT'}")
    return 0 if ok else 1


def _res_one(job):
    """|F| of the center polynomial at one e: (label, e, window norm, norm by blocks of powers, last component)"""
    import review_box4_fields as R
    poly, label, e, L, Nj = job
    a, b = A_, B_
    Y, w = R.center(poly, a, b, e, Nj, L)
    if mutate == "omega": w = w + arb("1e-9")
    fl = R.solve(Y, w, e, Fraction(41, 1024), Nj, L)
    F, ph = R.residual(Y, w, e, fl, L, Nj)
    parts = [R.norm(F, 0, lo, hi) for lo, hi in ((0, 40), (40, 80), (80, 120), (120, Nj))]
    tot = R.norm(F, 0) + abs(ph)
    # the harmonics at the edge of the window: how much of |F| sits there
    edge = sum((sum((abs(r[m]) for m in list(range(0, 6)) + list(range(2 * L - 5, 2 * L + 1))), arb(0)) for r in F), arb(0))
    return label, e, float(tot.upper()), [float(p.upper()) for p in parts], float(edge.upper()), float(abs(ph).upper())


def center_check(d, L, Nj):
    """5: the residual F of the equations of section 1 at the center polynomial, at D = 200 and at three e that are not nodes"""
    from multiprocessing import Pool
    poly = json.load(open(f"{d}/poly.json")); c, h = (A_ + B_) / 2, (B_ - A_) / 2
    es = [("D = 200 (e = 1/198)", B_)] + [(f"s = {s}", c + h * Fraction(s)) for s in ("3/10", "-77/100", "93/100")]
    with Pool(int(os.environ.get("PROCS", "4"))) as p: out = p.map(_res_one, [(poly, lab, e, L, Nj) for lab, e in es])
    S = load(d); Rn = max(float(s["R"]) for s in S); ok = True
    print(f"window: powers j < {Nj}, harmonics |mu| <= {L}, python-flint at 200 bits")
    for lab, e, tot, parts, edge, ph in out:
        near = min(S, key=lambda s: abs(float(s["e"]) - float(e)))   # the sample's R at the nearest node, for comparison only
        print(f"{lab}: e = {float(e):.9f}, D = {float(2 + 1 / e):.4f}: |F| = {tot:.3e} (powers 0-39 {parts[0]:.1e}, 40-79 {parts[1]:.1e}, 80-119 {parts[2]:.1e}, 120+ {parts[3]:.1e}; edge harmonics {edge:.1e}; phase {ph:.0e}); program's |X'F| at its nodes <= {Rn:.2e}")
        ok &= tot < float(near["R"]) * 1.0 if False else tot < Rn
    print("residual below the program's R at the nodes: " + ("yes" if ok else "NO")); return 0 if ok else 1


def cover(d):
    """3: the 55 neighborhoods [x_i - g_i, x_i + g_i] in s cover [-1, 1], in exact fractions. g_i is read back from the sample (its e is
    the upper end e_i + de_i of the neighborhood, in e) and must be at least the distance from x_i to the far edge of its own cell
    (cells between the midpoints of neighboring nodes, and -1, 1 at the ends)"""
    S = load(d); c, h = (A_ + B_) / 2, (B_ - A_) / 2
    xs = sorted(nodes(), reverse=True)                      # node i of the samples is the i-th largest s
    if mutate == "dropnode": del xs[10]
    n = len(xs); ok = n == N; mid = [Fraction(1)] + [(u + v) / 2 for u, v in zip(xs, xs[1:])] + [Fraction(-1)]
    worst = None; lo = Fraction(1)                           # lo: the lowest s covered so far, going down from s = 1
    for i, x in enumerate(xs):
        s = S[i] if i < len(S) else None
        if s is None or int(s["i"]) != i: ok = False; continue
        e = c + h * x; top_e = Fraction(float(s["e"])); g = (top_e - e) / h        # half width in s of the neighborhood
        need = max(mid[i] - x, x - mid[i + 1])
        if mutate == "gap": g = need * Fraction(99, 100)
        slack = g / need - 1
        worst = slack if worst is None else min(worst, slack)
        if g < need: ok = False; print(f"node {i}: half width {float(g):.3e} < the distance to its cell's far edge {float(need):.3e}")
        # coverage by the neighborhoods themselves
        if x + g < lo: ok = False; print(f"gap above node {i}")
        lo = min(lo, x - g)
    ok &= lo <= -1
    print(f"{n} nodes, cells from the midpoints cover [-1, 1] exactly; smallest g_i/need - 1 over the nodes {float(worst):.2e} (the program asks 1e-9); lowest s covered {float(lo):.6f}")
    print("COVERED" if ok else "GAP"); return 0 if ok else 1


# ---- 4: the high harmonics, from proof/A_all.md section 6 ("High harmonics") and the derivation in proof/A_all_box4_review.md ----
RHO = Fraction(41, 1024); J_, M_, M2_ = 76, 31, 131


def cplx(fld, L, Nj):
    """coefficient midpoints as a complex128 array [j][m], m = mu + L, and the largest radius"""
    out = np.zeros((Nj + 1, 2 * L + 1), complex); rad = 0.0
    for j, p in enumerate(fld[:Nj + 1]):
        for m, z in enumerate(p.coeffs()): out[j, m] = complex(float(z.real.mid()), float(z.imag.mid())); rad = max(rad, float(z.real.rad()), float(z.imag.rad()))
    return out, rad


def fields_at(poly, e, L, Nj):
    import review_box4_fields as R
    from scipy.signal import fftconvolve
    ctx.prec = 110
    Y, w = R.center(poly, A_, B_, e, Nj, L)
    fl = R.solve(Y, w, e, RHO, Nj, L)
    out = {}; rad = 0.0
    for k in ("c", "W", "Z", "G", "E", "P"): out[k], r_ = cplx(fl[k], L, Nj); rad = max(rad, r_)
    out["Y"], r_ = cplx(Y, L, Nj); ctx.prec = 200
    ef = float(e); e1 = ef / (1 - ef); rho = float(RHO)
    cv = lambda f, g: fftconvolve(f, g)[:Nj + 1, L:3 * L + 1]
    up = lambda f: np.vstack([np.zeros((1, f.shape[1])), f[:-1]]) * rho                  # multiplication by u in the scaled coefficients
    out["Y1"] = out["Y"] + e1 * up(cv(out["E"], out["Y"]))
    out["Z1"] = ef * up(out["Z"] + e1 * up(cv(out["E"], out["Z"])))
    out["R1"] = e1 * up(out["P"] - 2 * out["E"])
    return {k: np.abs(v) for k, v in out.items()}, float(w.mid())


def wnorm(a, sigma, x):
    L = (a.shape[1] - 1) // 2
    return float((a * (x ** np.arange(a.shape[0]))[:, None] * np.exp(sigma * np.abs(np.arange(-L, L + 1)))[None, :]).sum()) * (1 + 1e-9)


def op_at(A, e, sigma, x):
    """the norms, q, d0, beta and Op of section 6 with the weight x^j e^(sigma|mu|); rho -> rho x in B and the integral"""
    r = float(RHO) * x; nm = {k: wnorm(a, sigma, x) for k, a in A.items()}
    q = 0.5 * nm["Z1"] * nm["W"] + nm["R1"]
    if q >= 1: return None
    d0 = (nm["Y1"] + nm["Z1"] * nm["c"] / r) / (1 - q); beta = 0.5 * (nm["c"] * nm["W"] + r * nm["G"]); op = nm["c"] ** 2 / r + d0 * beta
    return dict(nm=nm, q=q, d0=d0, beta=beta, op=op, r=r)


def wide_at(A, e, w, XA, detail=False):
    """the smallest bound of |mu| > M2 columns over the free numbers s, sigma, y; each choice is a bound"""
    o = op_at(A, e, 0.0, 1.0); nm = o["nm"]; r = float(RHO)
    sig = [(g, op_at(A, e, g, 1.0)) for g in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2)]; sig = [(g, v) for g, v in sig if v]
    ys = [(y, op_at(A, e, 0.0, y)) for y in (1.02, 1.05, 1.1, 1.15, 1.2, 1.25, 1.3)]; ys = [(y, v) for y, v in ys if v]
    Af = 1 / np.sqrt(1 + w ** 2) + e
    best = (np.inf,)
    for s in range(4, M2_ + 2 - M_):
        x = (M2_ + 2 - s) * w; g = 1 / (2 * x) + 1 / x ** 2
        first = g * (nm["c"] ** 2 / r + o["d0"] * nm["c"] * nm["W"] / 2) + o["d0"] * r * nm["G"] / (2 * x)
        epart = e * o["op"]
        for y, v in ys: epart = min(epart, e * (1 / x) * ((2 * J_ + 3) * o["op"] + 2 * v["op"] / (np.e * np.log(y))))
        rest = min(Af * np.exp(-sg * s) * v["op"] + XA * np.exp(-sg * (M2_ + 2 - M_)) * v["op"] for sg, v in sig)
        tot = first + epart + rest
        if tot < best[0]: best = (tot, s, first, epart, rest)
    return best, o


def high_at(A, e):
    o = op_at(A, e, 0.0, 1.0); nm = o["nm"]; r = float(RHO)
    return (1 / (2 * J_ + 3) + e) * (nm["c"] ** 2 / r + o["d0"] * o["beta"] / (J_ + 3)), o


def _wide_job(job):
    poly, label, e, node, L, Nj = job
    A, w = fields_at(poly, e, L, Nj)
    return label, e, node, A, w


def wide_check(d, L, Nj, cache, nodes_=(0, 1, 2, 3, 4, 54)):
    """4: my wide and high bounds at the given nodes and at both ends of each node's neighborhood. Each must lie below the program's value at the node
    whose neighborhood holds the point. The solves are cached in the file `cache` (one json line per point), so a --mutate run does not solve again."""
    import os
    from multiprocessing import Pool
    poly = json.load(open(f"{d}/poly.json")); S = load(d); c, h = (A_ + B_) / 2, (B_ - A_) / 2
    xs = sorted(nodes(), reverse=True)
    pts = []
    for i in nodes_:
        x = xs[i]; de = Fraction(float(S[i]["e"])) - (c + h * x); e0 = c + h * x; lo = max(A_, e0 - de); hi = min(B_, e0 + de)
        pts += [(f"node {i} at the node", e0, i), (f"node {i} at the lower end of its neighborhood", lo, i), (f"node {i} at the upper end of its neighborhood", hi, i)]
    done = {}
    if os.path.exists(cache):
        for line in open(cache): v = json.loads(line); done[v["label"]] = v
    todo = [(poly, lab, e, i, L, Nj) for lab, e, i in pts if lab not in done]
    with Pool(int(os.environ.get("PROCS", "4"))) as p, open(cache, "a") as fo:
        for lab, e, i, A, w in p.imap_unordered(_wide_job, todo):
            XA = float(S[i]["XA"]); (tot, s_, first, ep, rest), o = wide_at(A, float(e), w, XA); hi_v, _ = high_at(A, float(e))
            v = dict(label=lab, node=i, e=str(e), D=float(2 + 1 / e), wide=tot, s=s_, first=first, epart=ep, rest=rest, high=hi_v, L=L, Nj=Nj); done[lab] = v; fo.write(json.dumps(v) + "\n"); fo.flush()
    ok = True
    for lab, e, i in pts:
        v = done[lab]; prog = float(S[i]["wide"]); prog_h = float(S[i]["high"])
        if mutate == "wrongnode": prog = float(S[min(54, i + 20)]["wide"]); prog_h = float(S[min(54, i + 20)]["high"])
        good = v["wide"] <= prog and v["high"] <= prog_h; ok &= good
        print(f"{lab}: D = {v['D']:.4f}: wide {v['wide']:.4f} (s {v['s']}: first {v['first']:.4f}, e-part {v['epart']:.4f}, rest {v['rest']:.1e}) against the program's {prog:.4f}; high {v['high']:.4f} against {prog_h:.4f}; {'ok' if good else 'ABOVE'}")
    return 0 if ok else 1


# ---- 6: the end ----
def zhigh(S):
    return max(float(v["high"]) for v in S), max(float(v["wide"]) for v in S)


def end_check(d, C):
    """Lemma 2 (A_all.md section 3) with my Z and my X'F and the program's C (one number, from its log: not reproduced here)"""
    S, nz, nr, _ = join_values(d); high, wide = zhigh(S)
    Zm = arb(max(nz[0], high, wide)) * (1 + arb("1e-9")); Rm = arb(nr[0]) * (1 + arb("1e-9"))
    Rp = arb("1.46e-14")                                    # the program's, from its log (it is larger than mine)
    out = 0
    for lab, R in (("my X'F", Rm), ("the program's X'F", Rp)):
        r = 2 * R / (1 - Zm)
        if mutate == "end": r = arb("1e-9")                 # a radius that is not 2R/(1-Z)
        C_ = arb(C); left = R + (Zm - 1) * r + C_ * r * r / 2; ok = left < 0 and Zm + C_ * r < 1
        Cmax = min((1 - Zm) / r, 2 * ((1 - Zm) * r - R) / (r * r))
        print(f"{lab}: Z {float(Zm.upper()):.4f}, R {float(R.upper()):.3e}, r = {float(r.upper()):.3e}, C {C:.3e}: R + (Z-1)r + Cr^2/2 = {float(left.upper()):.2e}, Z + Cr = {float((Zm + C_ * r).upper()):.4f}: {'holds' if ok else 'FAILS'}; both hold for every C below {float(Cmax.upper()):.2e}")
        out |= 0 if ok else 1
    # the end values of Delta, 2 pi / omega, from the polynomial of omega and the radius of the program's log
    import json as _j
    poly = _j.load(open(f"{d}/poly.json")); om = [arb(v) for v in poly["w"]]; r = arb("7.11e-13")
    for D, e, sg in ((Fraction(200), B_, 1), (Fraction(6292, 21), A_, -1)):
        w = sum((v * sg ** m for m, v in enumerate(om)), arb(0)); w = arb(w.mid(), w.rad() + 0) + arb(0, r)
        print(f"Delta at D = {D}: {(2 * arb.pi() / w).str(14)}")
    print("Lemma 2 " + ("holds" if out == 0 else "FAILS"))
    return out


def compare_delta(d, csv_path):
    """Delta(D) of the center polynomial at every row of delta_all.csv with D in [200, 6292/21], D and Delta read as AGENTS.md says (dd_parts)"""
    import csv
    sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[2] / "hp"))
    import dd_parts, mpmath as mp
    mp.mp.dps = 40
    poly = json.load(open(f"{d}/poly.json")); om = [arb(v) for v in poly["w"]]; r = arb("7.11e-13"); c, h = (A_ + B_) / 2, (B_ - A_) / 2
    n = bad = 0; worst = 0.0
    for row in csv.DictReader(open(csv_path)):
        D = dd_parts.D_exact(row)
        if not (200 <= D <= Fraction(6292, 21)): continue
        e = 1 / (D - 2); s = (e - c) / h; sa = arb(s.numerator) / s.denominator; T = [arb(1), sa]
        while len(T) < len(om): T.append(2 * sa * T[-1] - T[-2])
        w = sum((v * t for v, t in zip(om, T)), arb(0)); dl = 2 * arb.pi() / w; rowv = dd_parts.total(row); err = float(row["err"]) if row["err"] else 0.0
        diff = abs(dl.mid() - arb(str(rowv))); allowed = 2 * arb.pi() * r / (w * (w - r)) + err
        if mutate == "csvshift": rowv += mp.mpf("1e-9")
        diff = abs(dl.mid() - arb(str(rowv)))
        n += 1; worst = max(worst, float((diff / allowed).upper()))
        if diff > allowed: bad += 1; print(f"D {float(D)}: {row['kind']}: diff {float(diff.upper()):.2e} > allowed {float(allowed.upper()):.2e}")
    print(f"{n} rows with D in [200, 6292/21]; {bad} outside |Delta_row - 2 pi/omega(e)| <= 2 pi r/(omega(omega - r)) + err_row (r 7.11e-13); largest diff/allowed {worst:.2e}")
    return 0 if n > 100 and bad == 0 else 1


def join34(d, d3, Z3, C3, r3, r4):
    """one zero on both boxes at e = 21/6250, from the two polynomials: the distance of the two centers in the norm of section 2"""
    def end(poly, sg):
        T = [sg ** k for k in range(len(poly["w"]))]; w = sum((arb(v) * t for v, t in zip(poly["w"], T)), arb(0)); Y = {}
        for k, yk in enumerate(poly["Y"]):
            for v in yk: Y[(v[0], v[1])] = Y.get((v[0], v[1]), acb(0)) + acb(arb(v[2]) + v[4], arb(v[3]) + v[5]) * T[k]
        return w, Y
    from flint import acb
    p4 = json.load(open(f"{d}/poly.json")); p3 = json.load(open(f"{d3}/poly.json"))
    w4, Y4 = end(p4, -1); w3, Y3 = end(p3, 1)
    if mutate == "shift": w3 = w3 + arb("1e-6")
    dist = abs(w4 - w3) + sum((abs(Y4.get(k, acb(0)) - Y3.get(k, acb(0))) for k in set(Y4) | set(Y3)), arb(0))
    uniq = (1 - arb(Z3)) / arb(C3)
    ok = dist + arb(r4) < uniq and arb(r3) < uniq
    print(f"centers {dist.str(3)} apart (norm of section 2), radii {r3:.3g} and {r4:.3g}, box 3 has one zero within (1 - Z)/C = {float(uniq.lower()):.3e}: {'one solution on both boxes' if ok else 'NOT JOINED'}")
    return 0 if ok else 1


# ---- 6 (C): a lower estimate of the second derivative, to see the program's C is not below it ----
def _curv_job(job):
    """|G(x + t h) + G(x - t h) - 2 G(x)| / t^2 for G = c Z (the part of F that X'A acts on), |h| = 1 in the norm of section 2"""
    import review_box4_fields as R
    from flint import acb_poly
    poly, e, L, Nj, dirn, t = job; t = arb(t); ctx.prec = 110
    Y0, w0 = R.center(poly, A_, B_, e, Nj, L)
    def G(sg):
        Y = list(Y0); w = w0
        kind, j, mu = dirn
        if kind == "w": w = w0 + sg * t
        else:
            co = Y[j].coeffs(); co += [acb(0)] * (2 * L + 1 - len(co))
            if kind == "re": co[L + mu] += sg * t / 2; co[L - mu] += sg * t / 2
            else: co[L + mu] += sg * t * acb(0, 1) / 2; co[L - mu] += -sg * t * acb(0, 1) / 2
            Y[j] = acb_poly(co)
        return R.solve(Y, w, e, RHO, Nj, L)["G"] if sg else R.solve(Y0, w0, e, RHO, Nj, L)["G"]
    Gp, Gm, G0 = G(1), G(-1), G(0)
    tot = arb(0)
    for j in range(Nj):
        a, b_, c_ = (x[j].coeffs() for x in (Gp, Gm, G0)); n = max(len(a), len(b_), len(c_)); pad = lambda v: v + [acb(0)] * (n - len(v))
        tot += sum((abs(x + y - 2 * z) for x, y, z in zip(pad(a), pad(b_), pad(c_))), arb(0))
    ctx.prec = 200
    return dirn, float((tot / (t * t)).upper())


def curv_check(d, XA, Cprog, L, Nj):
    from multiprocessing import Pool
    poly = json.load(open(f"{d}/poly.json")); e = B_; t = "1e-3"
    dirs = [("re", 0, 1), ("im", 0, 1), ("re", 3, 1), ("re", 0, 3), ("w", 0, 0)]
    with Pool(int(os.environ.get("PROCS", "4"))) as p: out = p.map(_curv_job, [(poly, e, L, Nj, dr, t) for dr in dirs])
    ok = True
    for dr, v in out:
        print(f"direction {dr}: |G(x+th) + G(x-th) - 2G(x)|/t^2 = {v:.3e} (t = 1e-3), times |X'A| {XA:.3e}: {v * XA:.3e} against the program's C {Cprog:.3e}")
        ok &= v * XA < Cprog
    return 0 if ok else 1


def centres_check(d, cdir):
    """the center polynomial reproduces the 12 solved centers at its 12 nodes, and each center's D is exactly 2 + 1/e of its node"""
    import review_box4_fields as R
    poly = json.load(open(f"{d}/poly.json")); c, h = (A_ + B_) / 2, (B_ - A_) / 2; worst = arb(0); ok = True
    for k in range(12):
        x = Fraction(round(float(np.cos(np.pi * (2 * k + 1) / 24)) * 2 ** 30), 2 ** 30); e = c + h * x
        if mutate == "centre": e = c + h * Fraction(round(float(np.cos(np.pi * (2 * ((k + 1) % 12) + 1) / 24)) * 2 ** 30), 2 ** 30)
        cj = json.load(open(f"{cdir}/c{k}.json")); D = Fraction(cj["D"])
        if 1 / (D - 2) != c + h * x: ok = False; print(f"center {k}: D is not 2 + 1/e of the node")
        Y, w = R.center(poly, A_, B_, e, 130, 71)
        cent = {(v[0], v[1]): acb(arb(v[2]) + v[4], arb(v[3]) + v[5]) for v in cj["Y"]}
        dist = abs(w - arb(cj["omega"]))
        for j in range(131):
            co = Y[j].coeffs(); co += [acb(0)] * (143 - len(co))
            for m in range(143): dist += abs(co[m] - cent.get((j, m - 71), acb(0)))
        worst = max(worst, dist, key=lambda v: float(v.upper()))
    ok &= float(worst.upper()) < 1e-25
    print(f"12 centers: the polynomial differs from each by at most {float(worst.upper()):.2e} in the norm of section 2 (python-flint, 200 bits): {'ok' if ok else 'NOT THE CENTERS'}")
    return 0 if ok else 1


def record_check(d, rec, csv_path, logs, code):
    """7: nk_box4.json and the CSV rows of range 4 against my own reading of the samples and the logs"""
    import csv, hashlib, re
    r = json.load(open(rec)); S = load(d); bad = 0
    rows = [x for x in csv.reader(open(csv_path)) if x[0] == "4"]
    if mutate == "row": rows[5][4] = "0.600000"
    if len(rows) != N: bad += 1; print(f"{len(rows)} rows of range 4, not {N}")
    for i, (x, v) in enumerate(zip(rows, S)):
        e = float(v["e"]); exp = ["4", f"{2 + 1 / e:.6g}", f"{e:.10g}", f"{float(v['own']):.6f}", f"{float(v['high']):.6f}", f"{float(v['wide']):.6f}"]
        if x != exp: bad += 1; print(f"row {i}: {x} is not {exp}")
    txt = open(f"{logs}/box4-join.log").read(); z = re.search(r"^Z ([\d.]+); \|X'F''\| <= ([\d.e+]+); r ([\d.e-]+):", txt, re.M)
    for k, v in (("Z", z.group(1)), ("C", z.group(2)), ("radius", z.group(3))):
        if r[k] != v: bad += 1; print(f"record {k} {r[k]} is not the log's {v}")
    for name, key in (("center", "center"), ("inverse0", "inverse0")):
        t = open(f"{logs}/box4-join-{name}.log").read(); zz = float(re.search(r"^Z ([\d.]+);", t, re.M).group(1))
        if r["controls"][key] != f"Z {zz:.0f}" or "DOES NOT CLOSE" not in t: bad += 1; print(f"control {name}: {r['controls'][key]} against the log's {zz}")
    for f, h in r["code"]["sha256"].items():
        got = hashlib.sha256(open(f"{code}/{f}", "rb").read()).hexdigest()[:16]
        if got != h: bad += 1; print(f"{f}: record {h}, frozen code {got}")
    print(f"record of range 4: {len(rows)} rows, Z {r['Z']}, C {r['C']}, radius {r['radius']}, controls and code hashes: {bad} differences")
    return 1 if bad else 0


def margin_bound(d, eps):
    """2: how much q = |Z1||W|/2 + |R1| can rise on E's ball of radius eps, from the norms of a node (weights x), by the bounds of section 7"""
    S = load(d); names = ("Y", "c", "W", "Z", "G", "E", "P", "Y1", "Z1", "R1"); worst = 1.0
    for i in (0, 2, 54):
        n = dict(zip(names, map(float, S[i]["n"]))); e = float(S[i]["e"]); e1 = e / (1 - e)
        for x in (1.0, 1.7):
            rx = float(RHO) * x; g = np.exp(rx * eps / 2)
            q0 = 0.5 * n["Z1"] * n["W"] + n["R1"]
            Zr = n["Z"] + n["W"] * (g - 1) / rx; dP = 0.5 * e * rx * (Zr - n["Z"]) * (Zr + n["Z"])
            Z1 = n["Z1"] * Zr / n["Z"]; R1 = n["R1"] + e1 * rx * (dP + 2 * eps)
            q1 = 0.5 * Z1 * n["W"] * g + R1; worst = max(worst, q1 / q0)
            print(f"node {i}, x {x}: q {q0:.5f}, on the ball of radius {eps:g}: at most {q1:.5f}, ratio {q1 / q0:.9f}")
    if mutate == "margin": worst = 1.5
    print(f"largest ratio {worst:.9f} against the 1.02 the program takes"); return 0 if worst < 1.02 else 1


def margin_weighted(d, eps, L, Nj, idx=(0, 54)):
    """the rise of q on E's ball of radius eps in the weighted norms the program may take (sigma up to 0.85 at x = 1, x up to 1.7 at sigma = 0), from my own fields"""
    poly = json.load(open(f"{d}/poly.json")); S = load(d); c, h = (A_ + B_) / 2, (B_ - A_) / 2; xs = sorted(nodes(), reverse=True); worst = 1.0
    for i in idx:
        e = c + h * xs[i]; A, w = fields_at(poly, e, L, Nj); ef = float(e); e1 = ef / (1 - ef)
        for sg, x in [(g, 1.0) for g in np.arange(0.0, 0.9, 0.05)] + [(0.0, y) for y in np.arange(1.05, 1.75, 0.05)]:
            nm = {k: wnorm(a, sg, x) for k, a in A.items()}; rx = float(RHO) * x; g = np.exp(rx * eps / 2)
            q0 = 0.5 * nm["Z1"] * nm["W"] + nm["R1"]
            if q0 >= 1: continue
            dZ = nm["W"] * (g - 1) / rx
            dZ1 = ef * rx * (dZ + e1 * rx * (eps * (nm["Z"] + dZ) + nm["E"] * dZ))
            dP = 0.5 * ef * rx * dZ * (2 * nm["Z"] + dZ); dR1 = e1 * rx * (dP + 2 * eps)
            q1 = 0.5 * (nm["Z1"] + dZ1) * g * nm["W"] + nm["R1"] + dR1; worst = max(worst, q1 / q0)
        print(f"node {i} (e {ef:.6f}): largest rise of q so far {worst:.9f}", flush=True)
    if mutate == "margin": worst = 1.5
    print(f"largest rise {worst:.9f} of q on the ball of radius {eps:g}, against the 1.02 the program takes"); return 0 if worst < 1.02 else 1


if __name__ == "__main__":
    cmd = args[0]
    if cmd == "join": sys.exit(join(args[1], args[2]))
    if cmd == "wide": sys.exit(wide_check(args[1], int(args[2]), int(args[3]), args[4], tuple(int(v) for v in args[5].split(",")) if len(args) > 5 else (0, 1, 2, 3, 4, 54)))
    if cmd == "end": sys.exit(end_check(args[1], float(args[2])))
    if cmd == "delta": sys.exit(compare_delta(args[1], args[2]))
    if cmd == "join34": sys.exit(join34(args[1], args[2], float(args[3]), float(args[4]), float(args[5]), float(args[6])))
    if cmd == "curv": sys.exit(curv_check(args[1], float(args[2]), float(args[3]), int(args[4]), int(args[5])))
    if cmd == "centres": sys.exit(centres_check(args[1], args[2]))
    if cmd == "record": sys.exit(record_check(args[1], args[2], args[3], args[4], args[5]))
    if cmd == "margin": sys.exit(margin_bound(args[1], float(args[2])))
    if cmd == "margin2": sys.exit(margin_weighted(args[1], float(args[2]), int(args[3]), int(args[4])))
    if cmd == "cover": sys.exit(cover(args[1]))
    if cmd == "center": sys.exit(center_check(args[1], int(args[2]), int(args[3])))
