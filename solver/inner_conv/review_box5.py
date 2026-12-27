#!/usr/bin/env python3
"""review_box5.py: independent checks of the box certificate for D = 175 to 200 (#361, proof/A_all_box5_review.md).

BOX is the folder of poly.json and the samples s61_<i>.npz of the run (raw-data folder of the run, box5/), LOGS the folder of its logs.
    review_box5.py join BOX LOGS                    the step from nodes to box, from proof/A_all.md section 7, against the program's join log; the room in B and eps
    review_box5.py cover BOX                        the 61 neighborhoods cover [-1, 1] in s, exact fractions
    review_box5.py tau BOX LOGS                     tV and tF of every sample against the closing condition: their rounding part and the room before the box fails
    review_box5.py tauweights BOX CACHE L NJ NODES  my own tV, tF at some nodes from the fields (the weights x; 3 processes)
    review_box5.py centres BOX CENTRES              the polynomial equals the 10 solved centers; each center's D is 2 + 1/e of its node
    review_box5.py center BOX L NJ                  F of section 1 at the center polynomial at D = 175, 200 and two other e (4 processes)
    review_box5.py wide BOX L NJ CACHE NODES        my own bound of the high harmonics beyond M2 = 161 and of the high powers at the nodes and the ends of their neighborhoods
    review_box5.py curv BOX LOGS L NJ               second differences of G = cZ at D = 175 along 5 directions against the program's C (a lower estimate)
    review_box5.py ellipse BOX LOGS L NJ            sanity check of the ellipse bounds B: my Op at the real tip of the ellipse against what B implies (a plausibility check)
    review_box5.py end BOX LOGS                     Lemma 2 with my Z and X'F and the program's C; how much larger C may be; the end values of Delta
    review_box5.py delta BOX delta_all.csv          Delta of the polynomial against every row of delta_all.csv with D in [175, 200]
    review_box5.py join45 BOX BOX4 r4               one zero on both boxes at e = 1/198: the two polynomials' centers, my sums
    review_box5.py record BOX LOGS CODE             nk_box5.json and the 61 CSV rows against the samples and the logs (CODE: folder with the frozen copies of the three programs)
python-flint (arb) at 200 bits for every quoted bound; float64 only inside wide and tauweights (norms raised by 1e-9). No 80-bit longdouble is used.
The step from nodes to box and the bound of the high harmonics are written from proof/A_all.md sections 6 and 7 and not from nk_box.py's join or nk_point.py's bounds.
Every subcommand exits 1 when its check fails; --mutate=NAME plants a fault that must make it exit 1: nofactor dropnode endpoint cosround (join),
gap dropnode endpoint (cover), tauF tauV (tau), centre (centres), omega (center), wrongnode (wide), end (end), csvshift endpoint (delta), shift (join45),
row (record)."""
import csv
import hashlib
import json
import os
import re
import sys
from fractions import Fraction

import numpy as np
from flint import acb, arb, ctx

ctx.prec = 200
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
A_, B_ = Fraction(1, 198), Fraction(1, 173)
N, K = 61, 10
RHO = Fraction(41, 1024); J_, M_, M2_ = 76, 31, 161
ELL = (3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 14.0, 17.0, 20.0)
mutate = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), None)
args = [a for a in sys.argv[1:] if not a.startswith("--")]
if mutate == "endpoint": B_ = B_ + Fraction(1, 10 ** 9)         # the end of the box moved by 1e-9 in e
up = lambda x: float(arb(x).upper())


def nodes(n=N):
    """s_k = cos(pi(2k+1)/2n) rounded to a multiple of 2^-30, from a 200-bit ball (it must fix the rounding); equal to the float64 value the program uses"""
    out = []
    for k in range(n):
        v = (arb(2 * k + 1) * arb.pi() / (2 * n)).cos() * 2 ** 30 + arb(1) / 2
        fl = v.floor(); assert fl.rad() < 1e-30, k
        m = int(fl.mid().str(40, radius=False).split(".")[0]); assert m == round(float(np.cos(np.pi * (2 * k + 1) / (2 * n))) * 2 ** 30), k
        out.append(Fraction(m, 2 ** 30))
    return out


def load(d):
    """the 61 samples; each must be node i of this box"""
    S = []
    for i in range(N):
        if mutate == "dropnode" and i == 0: print("sample 0 is missing"); sys.exit(1)
        try: v = np.load(f"{d}/s{N}_{i}.npz", allow_pickle=True)
        except FileNotFoundError: print(f"sample {i} is missing"); sys.exit(1)
        if int(v["i"]) != i or int(v["N"]) != N or Fraction(str(v["box"][0])) != Fraction(1, 198) or Fraction(str(v["box"][1])) != B_ \
                or str(v["box"][2:6].tolist()) != "['10', '76', '31', '41/1024']":
            print(f"sample {i} is not node {i} of the box [1/198, 1/173], K 10, J 76, M 31, rho 41/1024"); sys.exit(1)
        S.append(v)
    if len({str(v["box"][6]) for v in S}) != 1: print("the samples carry different tags"); sys.exit(1)
    return S


def sup_bound(top, B, rho, d, tau, factor=1.0):
    """sup over the box of |f| <= (max_i |f(e_i)| + eps)/cos' + eps, plus tau; cos' = cos(pi d/2N) - d N 2^-30 (rounded nodes)"""
    eps = 2 * arb(B) * factor * arb(rho) ** (-d) / (arb(rho) - 1)
    cos = (arb.pi() * d / (2 * N)).cos() - arb(d * N) / 2 ** 30
    if mutate == "nofactor": cos = arb(1)
    if mutate == "cosround": cos = (arb.pi() * d / (2 * N)).cos()
    return (arb(top) + eps) / cos + eps + arb(tau), eps, 1 / cos


def best(top, Bs, tau, factor=1.0):
    out = None
    for r, B in zip(ELL, Bs):
        if not np.isfinite(B): continue
        for d in range(1, N):
            v, eps, fac = sup_bound(top, B, r, d, tau, factor)
            if out is None or float(v.upper()) < out[0]: out = (float(v.upper()), r, d, float(eps.upper()), float(fac.upper()))
    return out


def join_values(S, ftV=1.0, ftF=1.0, fB=1.0):
    """the near columns and omega, and X'F, on the box; tau added at the nodes (with each node's own value, then the largest) and once more on the box.
    ftV, ftF, fB scale tV, tF and the ellipse bounds B (for the room)"""
    mid = S[(N - 1) // 2]; Bn, Bf = mid["B"][:, 0], mid["B"][:, 1]
    tV = max(float(s["tV"]) for s in S) * ftV; tF = max(float(s["tF"]) for s in S) * ftF
    top = max(max(float(s["own"]), float(s["zw"])) + tV for s in S)          # tau of the nodes, the largest for every node (at least each node's own)
    near = best(top, Bn, tV, fB)
    XF = best(max(float(s["R"]) + tF for s in S), Bf, tF, fB)
    return near, XF, tV, tF


def joinZ(S, ftV=1.0, ftF=1.0, fB=1.0):
    near, XF, tV, tF = join_values(S, ftV, ftF, fB)
    high = max(float(s["high"]) for s in S); wide = max(float(s["wide"]) for s in S)
    return max(near[0], high, wide) * (1 + 1e-9), XF[0] * (1 + 1e-9), near, XF, high, wide


def lemma2(Z, R, C):
    """R + (Z-1) r + C r^2/2 < 0 and Z + C r < 1, r = 2R/(1-Z); the largest C for which both hold"""
    Z, R = arb(Z), arb(R); r = 2 * R / (1 - Z); C_ = arb(C)
    if mutate == "end": r = arb("1e-9")
    left = R + (Z - 1) * r + C_ * r * r / 2; ok = left < 0 and Z + C_ * r < 1
    Cmax = min((1 - Z) / r, 2 * ((1 - Z) * r - R) / (r * r))
    return bool(ok), r, left, Z + C_ * r, Cmax


def parse_join(path):
    t = open(path).read()
    near = re.search(r"on the box ([\d.]+) \(ellipse (\d+), degree (\d+), eps ([\d.e+-]+), factor ([\d.]+)\); high powers ([\d.]+); high harmonics ([\d.]+); tau ([\d.e+-]+)", t)
    xf = re.search(r"^X'F: at the nodes ([\d.e+-]+), on the box ([\d.e+-]+) \(ellipse (\d+), degree (\d+), eps ([\d.e+-]+), factor ([\d.]+)\)", t, re.M)
    z = re.search(r"^Z ([\d.]+); \|X'F''\| <= ([\d.e+]+); r ([\d.e-]+): R \+ \(Z - 1\) r \+ C r\^2/2 = ([\d.e+-]+), Z \+ C r = ([\d.]+)", t, re.M)
    return near, xf, z


def join(box, logs):
    S = load(box); Z, R, near, XF, high, wide = joinZ(S); pn, px, pz = parse_join(f"{logs}/box5-join.log")
    print(f"near columns and omega: at the nodes {max(max(float(s['own']), float(s['zw'])) for s in S):.4f}, on the box {near[0]:.4f} (ellipse {near[1]:.0f}, degree {near[2]}, eps {near[3]:.1e}, factor {near[4]:.4f}), tau {max(float(s['tV']) for s in S):.2e}")
    print(f"high powers {high:.4f}, high harmonics {wide:.4f} (largest over the nodes); Z = max * (1 + 1e-9) = {Z:.4f}")
    print(f"X'F: at the nodes {max(float(s['R']) for s in S):.3e}, on the box {XF[0]:.3e} (ellipse {XF[1]:.0f}, degree {XF[2]}, eps {XF[3]:.1e}, factor {XF[4]:.4f})")
    pnb = float(pn.group(1)); pxb = float(px.group(2))
    ok = near[0] <= pnb * (1 + 1e-4) and abs(near[0] - pnb) < 6e-4 and XF[0] <= pxb * (1 + 5e-3) and abs(XF[0] - pxb) < 0.01 * pxb
    print(f"the program's log: near columns {pnb}, high {pn.group(6)}, wide {pn.group(7)}, X'F {pxb:.3e}; mine {near[0]:.4f} and {XF[0]:.3e}: {'the program is never below mine, and the two agree' if ok else 'DIFFERENT'}")
    ok &= float(pn.group(6)) >= high * (1 - 1e-4) and float(pn.group(7)) >= wide * (1 - 1e-4) and float(pz.group(1)) >= Z * (1 - 1e-4)
    # room: the largest factor on B (and eps) for which the box still closes (with the program's C)
    C = float(pz.group(2)); lo, hi = 1.0, 1e6
    for _ in range(60):
        m = (lo * hi) ** 0.5; z, r_, *_ = joinZ(S, fB=m)
        if z < 1 and lemma2(z, r_, C)[0]: lo = m
        else: hi = m
    print(f"room: with B (both bounds) {lo:.0f} times larger the box still closes (best ellipse and degree taken again); program's B at ellipse 10 is {float(S[30]['B'][5, 0]):.3e}")
    return 0 if ok and lo > 1 else 1


def cover(box):
    """the 61 neighborhoods [x_i - g_i, x_i + g_i] in s cover [-1, 1], in exact fractions. g_i is read back from the sample (its e is the upper end e_i + de_i
    of the neighborhood, in e) and must be at least the distance from x_i to the far edge of its own cell (cells between the midpoints of neighboring nodes, and -1, 1 at the ends)"""
    S = load(box); c, h = (A_ + B_) / 2, (B_ - A_) / 2
    xs = sorted(nodes(), reverse=True)
    if mutate == "dropnode": del xs[10]
    n = len(xs); ok = n == N; mid = [Fraction(1)] + [(u + v) / 2 for u, v in zip(xs, xs[1:])] + [Fraction(-1)]
    worst = None; lo = Fraction(1)
    for i, x in enumerate(xs):
        s = S[i] if i < len(S) else None
        if s is None or int(s["i"]) != i: ok = False; continue
        e = c + h * x; top_e = Fraction(float(s["e"])); g = (top_e - e) / h
        need = max(mid[i] - x, x - mid[i + 1])
        if mutate == "gap": g = need * Fraction(99, 100)
        slack = g / need - 1; worst = slack if worst is None else min(worst, slack)
        if g < need: ok = False; print(f"node {i}: half width {float(g):.3e} < the distance to its cell's far edge {float(need):.3e}")
        if x + g < lo: ok = False; print(f"gap above node {i}")
        lo = min(lo, x - g)
    ok &= lo <= -1
    om = [arb(v) for v in json.load(open(f"{box}/poly.json"))["w"]]; worst_w = None
    for i, x in enumerate(xs[:len(S)]):
        top_e = Fraction(float(S[i]["e"])); g = (top_e - (c + h * x)) / h
        for sa in (x + g, x - g):                                   # omega at the two ends of the neighborhood (s past 1 or -1 is still the polynomial)
            T = [arb(1), arb(sa.numerator) / sa.denominator]
            while len(T) < len(om): T.append(2 * T[1] * T[-1] - T[-2])
            w = sum((v * t for v, t in zip(om, T)), arb(0)); r_ = float((w / arb(float(S[i]["w0"]))).lower()) - 1
            worst_w = r_ if worst_w is None else min(worst_w, r_)
    if mutate == "gap": worst_w = -0.01
    ok &= worst_w >= -1e-12
    print(f"the stored w0 (the program's lower bound of omega on the neighborhood) is at most omega of the polynomial at both ends of every neighborhood: smallest omega/w0 - 1 = {worst_w:.2e}")
    print(f"{n} nodes, cells from the midpoints cover [-1, 1] exactly; smallest g_i/need - 1 over the nodes {float(worst):.2e} (the program asks 1e-9); lowest s covered {float(lo):.6f}")
    print("COVERED" if ok else "GAP"); return 0 if ok else 1


# ---- tau ----
def op_of(n, rho=float(RHO)):
    """Op of section 6 from the norms n = (Y, c, W, Z, G, E, P, Y1, Z1, R1): q, d0, beta, Op"""
    Y, c, W, Z, G, E, P, Y1, Z1, R1 = n; q = Z1 * W / 2 + R1; d0 = (Y1 + Z1 * c / rho) / (1 - q); beta = (c * W + rho * G) / 2
    return q, d0, beta, c * c / rho + d0 * beta


def nXsum(logs):
    """sum of the printed |X_m| (two digits each) of the polynomial log: the program's s.nX.sum() up to the rounding of the print"""
    t = open(f"{logs}/b5-poly.log").read(); v = re.search(r"^\|X_m\| (.*)$", t, re.M).group(1).split()
    return sum(float(x) for x in v)


def tau_check(box, logs):
    """the stored tV and tF of every sample: tV is the rounding of X' (float64 sum of K terms) times F' plus the part from freezing H; tF likewise.
    A sample's value must be what the neighbors' are (within a factor 10 for tF), tV must be its rounding part to 5%, and the box must close with 30 times tV and 1000 times tF"""
    S = [dict((k, v[k]) for k in ("own", "zw", "high", "wide", "R", "tV", "tF", "n", "B") if k in v.files) for v in load(box)]; nx = nXsum(logs); print(f"sum of |X_m| (printed, two digits): {nx:.3e}")
    if mutate == "tauF": S[17]["tF"] = float(S[17]["tF"]) * 1e4
    if mutate == "tauV": S[17]["tV"] = float(S[17]["tV"]) * 1e4
    tV = np.array([float(s["tV"]) for s in S]); tF = np.array([float(s["tF"]) for s in S])
    rnd = np.array([20 * K * 2.3e-16 * nx * (2 + op_of(s["n"])[3]) for s in S])
    print(f"tV per node: smallest {tV.min():.3e} (node {tV.argmin()}), largest {tV.max():.3e} (node {tV.argmax()}); the rounding part 20 K 2.3e-16 sum|X_m| (2 + Op) from the node's n: {rnd.min():.3e} to {rnd.max():.3e}; tV/rounding {np.min(tV / rnd):.4f} to {np.max(tV / rnd):.4f}")
    print(f"tF per node: smallest {tF.min():.3e} (node {tF.argmin()}), largest {tF.max():.3e} (node {tF.argmax()}), median {np.median(tF):.3e}; R at the nodes {min(float(s['R']) for s in S):.2e} to {max(float(s['R']) for s in S):.2e}")
    Cprog = float(parse_join(f"{logs}/box5-join.log")[2].group(2)); room = {}
    for name, kw in (("tV", "ftV"), ("tF", "ftF")):
        lo, hi = 1.0, 1e30
        for _ in range(200):
            m = (lo * hi) ** 0.5; z, r_, *_ = joinZ(S, **{kw: m})
            if z < 1 and lemma2(z, r_, Cprog)[0]: lo = m
            else: hi = m
        room[name] = lo
    print(f"room: tV may be {room['tV']:.3g} times larger (to {room['tV'] * tV.max():.2e}), tF {room['tF']:.3g} times larger (to {room['tF'] * tF.max():.2e}), each alone, with the program's C")
    ok = tV.min() > 0 and room["tV"] > 30 and room["tF"] > 1e3 and np.all((tV / rnd > 0.95) & (tV / rnd < 1.05)) and np.all((tF < 10 * np.median(tF)) & (tF > np.median(tF) / 10))
    print(f"tau: every tV is its rounding part (to 5%) with room {room['tV']:.0f}, every tF is within a factor 10 of the median with room {room['tF']:.2e}" if ok else "tau: A VALUE IS OUT OF RANGE")
    return 0 if ok else 1


# ---- the fields, from section 1 (review_box4_fields.py: written from the equations, not from nk_point.py) ----
def cplx(fld, L, Nj):
    out = np.zeros((Nj + 1, 2 * L + 1), complex); rad = 0.0
    for j, p in enumerate(fld[:Nj + 1]):
        for m, z in enumerate(p.coeffs()): out[j, m] = complex(float(z.real.mid()), float(z.imag.mid())); rad = max(rad, float(z.real.rad()), float(z.imag.rad()))
    return out, rad


def fields_at(poly, e, L, Nj):
    """|fields| as float64 arrays [j][mu + L] at the exact fraction e, and omega"""
    import review_box4_fields as R
    from scipy.signal import fftconvolve
    ctx.prec = 110
    Y, w = R.center(poly, A_, B_, e, Nj, L); fl = R.solve(Y, w, e, RHO, Nj, L)
    out = {}
    for k in ("c", "W", "Z", "G", "E", "P"): out[k], _ = cplx(fl[k], L, Nj)
    out["Y"], _ = cplx(Y, L, Nj); ctx.prec = 200
    ef = float(e); e1 = ef / (1 - ef); rho = float(RHO)
    cv = lambda f, g: fftconvolve(f, g)[:Nj + 1, L:3 * L + 1]
    upo = lambda f: np.vstack([np.zeros((1, f.shape[1])), f[:-1]]) * rho
    out["Y1"] = out["Y"] + e1 * upo(cv(out["E"], out["Y"]))
    out["Z1"] = ef * upo(out["Z"] + e1 * upo(cv(out["E"], out["Z"])))
    out["R1"] = e1 * upo(out["P"] - 2 * out["E"])
    return {k: np.abs(v) for k, v in out.items()}, float(w.mid())


def wnorm(a, sigma, x):
    L = (a.shape[1] - 1) // 2
    return float((a * (x ** np.arange(a.shape[0]))[:, None] * np.exp(sigma * np.abs(np.arange(-L, L + 1)))[None, :]).sum()) * (1 + 1e-9)


def op_at(A, sigma, x):
    """the norms, q, d0, beta and Op of section 6 with the weight x^j e^(sigma |mu|): rho -> rho x in B and the integral"""
    r = float(RHO) * x; nm = {k: wnorm(a, sigma, x) for k, a in A.items()}
    q = 0.5 * nm["Z1"] * nm["W"] + nm["R1"]
    if q >= 1: return None
    d0 = (nm["Y1"] + nm["Z1"] * nm["c"] / r) / (1 - q); beta = 0.5 * (nm["c"] * nm["W"] + r * nm["G"]); op = nm["c"] ** 2 / r + d0 * beta
    return dict(nm=nm, q=q, d0=d0, beta=beta, op=op, r=r)


def wide_bound(A, e, w, XA):
    """the high harmonics j <= J+1, |mu| > M2, from section 6 (first part, e-part, the rest), the smallest over the free numbers s, sigma, y; every choice is a bound.
    Paths that stay within s of mu: x = (M2+2-s) w, A B <= 1/(2x) + 1/x^2, A alone 1/x; the part e(2p+1)/(2p+1+i mu w) of A_e is at most e min(1, (2p+1)/x),
    p <= J+1+q for a rise of q powers, q <= y^q/(exp(1) ln y); paths that move by more than s carry e^(-sigma s) Op_sigma |A_e|, and those that land in the block
    have moved at least M2+2-M and carry the weight |X'A|"""
    o = op_at(A, 0.0, 1.0); nm = o["nm"]; r = float(RHO)
    sig = [(g, op_at(A, g, 1.0)) for g in np.arange(0.05, 1.3, 0.05)]; sig = [(g, v) for g, v in sig if v]
    ys = [(y, op_at(A, 0.0, y)) for y in np.arange(1.02, 1.7, 0.01)]; ys = [(y, v) for y, v in ys if v]
    Af = 1 / np.sqrt(1 + w ** 2) + e; best_ = (np.inf,)
    for s in range(4, M2_ + 2 - M_):
        x = (M2_ + 2 - s) * w; g = 1 / (2 * x) + 1 / x ** 2
        first = g * (nm["c"] ** 2 / r + o["d0"] * nm["c"] * nm["W"] / 2) + o["d0"] * r * nm["G"] / (2 * x)
        epart = e * o["op"]
        for y, v in ys: epart = min(epart, e / x * ((2 * J_ + 3) * o["op"] + 2 * v["op"] / (np.e * np.log(y))))
        rest = min(Af * np.exp(-sg * s) * v["op"] + XA * np.exp(-sg * (M2_ + 2 - M_)) * v["op"] for sg, v in sig)
        tot = first + epart + rest
        if tot < best_[0]: best_ = (tot, s, first, epart, rest)
    return best_, o


def high_bound(A, e):
    """the high powers j >= J+2 (section 6): (1/(2J+3) + e)(|c|^2/rho + d0 beta/(J+3))"""
    o = op_at(A, 0.0, 1.0)
    return (1 / (2 * J_ + 3) + e) * (o["nm"]["c"] ** 2 / float(RHO) + o["d0"] * o["beta"] / (J_ + 3)), o


def _wide_job(job):
    poly, label, e, node, L, Nj = job
    A, w = fields_at(poly, e, L, Nj)
    return label, e, node, A, w


def wide_check(box, L, Nj, cache, node_list):
    """my wide and high bounds at the nodes and at both ends of each node's neighborhood. Each must lie below the program's value at the node
    whose neighborhood holds the point. The solves are cached in the file `cache` (one json line per point)"""
    from multiprocessing import Pool
    poly = json.load(open(f"{box}/poly.json")); S = load(box); c, h = (A_ + B_) / 2, (B_ - A_) / 2; xs = sorted(nodes(), reverse=True); pts = []
    for i in node_list:
        x = xs[i]; e0 = c + h * x; de = Fraction(float(S[i]["e"])) - e0; lo = max(A_, e0 - de); hi = min(B_, e0 + de)
        pts += [(f"node {i} at the node", e0, i), (f"node {i} at the lower end of its neighborhood", lo, i), (f"node {i} at the upper end of its neighborhood", hi, i)]
    done = {}
    if os.path.exists(cache):
        for line in open(cache): v = json.loads(line); done[v["label"]] = v
    todo = [(poly, lab, e, i, L, Nj) for lab, e, i in pts if lab not in done]
    with Pool(int(os.environ.get("PROCS", "3"))) as p, open(cache, "a") as fo:
        for lab, e, i, A, w in p.imap_unordered(_wide_job, todo):
            XA = float(S[i]["XA"]); (tot, s_, first, ep, rest), o = wide_bound(A, float(e), w, XA); hv, _ = high_bound(A, float(e))
            v = dict(label=lab, node=i, e=str(e), D=float(2 + 1 / e), wide=tot, s=s_, first=first, epart=ep, rest=rest, high=hv, L=L, Nj=Nj, q=o["q"], op=o["op"], d0=o["d0"], n=[o["nm"][k] for k in ("Y", "c", "W", "Z", "G", "E", "P", "Y1", "Z1", "R1")], w=w)
            v["wts"] = {}
            for x in np.arange(1.1, 1.75, 0.05):
                ox = op_at(A, 0.0, float(x))
                if ox: v["wts"][f"{x:.2f}"] = dict(q=ox["q"], d0=ox["d0"], n=ox["nm"])
            done[lab] = v; fo.write(json.dumps(v) + "\n"); fo.flush()
    ok = True; worst = 0.0
    for lab, e, i in pts:
        v = done[lab]; prog = float(S[i]["wide"]); prog_h = float(S[i]["high"])
        if mutate == "wrongnode": prog = float(S[min(N - 1, i + 20)]["wide"]); prog_h = float(S[min(N - 1, i + 20)]["high"])
        good = v["wide"] <= prog and v["high"] <= prog_h; ok &= good; worst = max(worst, v["wide"] / prog)
        print(f"{lab}: D = {v['D']:.4f}: wide {v['wide']:.4f} (s {v['s']}: first {v['first']:.4f}, e-part {v['epart']:.4f}, rest {v['rest']:.1e}) against the program's {prog:.4f}; high {v['high']:.4f} against {prog_h:.4f}; {'ok' if good else 'ABOVE'}")
    print(f"largest wide/program's over the {len(pts)} points: {worst:.4f}"); return 0 if ok else 1


def tau_weights(box, L, Nj, cache, node_list, logs):
    """my own tV and tF at some nodes from section 7's 'small terms' and my node norms with the weights x (1.10 .. 1.70); the program's rule takes the weights with q < 0.5 and
    tries the last, third last and fifth last; each of TE, Td, Tw takes the best of them. Mine uses the node's own norms (no raise for the neighborhood), so mine is at most the program's"""
    S = load(box); nx = nXsum(logs); N0 = 300; rho = float(RHO); done = {}
    for line in open(cache):
        v = json.loads(line)
        if v["label"].endswith("at the node"): done[v["node"]] = dict(i=v["node"], e=v["e"], w=v["w"], wts=v["wts"], n=v["n"])
    ok = True
    for i in node_list:
        v = done[i]; s = S[i]; wts = {float(k): d for k, d in v["wts"].items()}
        ratio = np.array(s["n"], float) / np.array(v["n"]); good_n = bool(np.all(ratio >= 1 - 1e-9) and np.all(ratio < 1.01)); ok &= good_n
        print(f"node {i}: the program's norms (Y, c, W, Z, G, E, P, Y1, Z1, R1) over mine: " + " ".join(f"{r_:.5f}" for r_ in ratio) + f" {'ok' if good_n else 'OUTSIDE [1, 1.01]'}")
        good = [x for x in sorted(wts) if wts[x]["q"] < 0.5]; pick = good[-1:-6:-2]
        n = dict(zip(("Y", "c", "W", "Z", "G", "E", "P", "Y1", "Z1", "R1"), map(float, s["n"]))); e = float(v["e"] if False else Fraction(v["e"])); b = float(s["e"]); t = b / (1 - b)
        k = v["w"] / float(s["w0"]); w0 = v["w"]; XA = float(s["XA"]); q, d0, beta, op = op_of(s["n"]); rf = rho
        def small(pick):
            """TE, Td, Tw of the weights in pick, then my tau of section 7 (non-rounding part of tV, and tF)"""
            TE = Td = Tw = np.inf
            for x in pick:
                u = wts[x]["n"]; rx = rho * x; d0x = wts[x]["d0"]
                TE = min(TE, x ** -float(N0 + 1) * (u["P"] + t * rx * u["E"] * (u["P"] + u["E"])))
                arg = lambda src, d: u["Z1"] * (u["W"] * d / 2 + src) + u["R1"] * d
                Td = min(Td, x ** -float(N0 - J_) * (u["Y1"] + arg(u["c"] / rx, d0x))); zs = u["Z"] * k / w0
                Tw = min(Tw, x ** -float(N0 + 1) * arg(zs, u["Z1"] * zs / (1 - wts[x]["q"])))
            d0f = max(d0, n["Z1"] * n["Z"] * k / w0 / (1 - q)); src = max(n["c"] / rf, n["Z"] * k / w0)
            tE = 1.01 * TE / (1 - q); dc = 1.01 * n["c"] * rf * tE / 2; dW = dc * n["Y"]; dZ = 1.01 * k * dW / rf; ds = max(dc / rf, dZ * k / w0); dG = 1.01 * (dc * n["Z"] + n["c"] * dZ); dP = 1.01 * b * rf * n["Z"] * dZ
            dd = (max(Td, Tw) + t * rf * tE * n["Y"] + 1.01 * b * rf * ((1 + t * rf * n["E"]) * dZ + t * rf * tE * n["Z"]) * (n["W"] * d0f / 2 + src) + n["Z1"] * (dW * d0f / 2 + ds) + t * rf * (dP + 2 * tE) * d0f) / (1 - q) * 1.01
            tVn = 1.01 * XA * (rf * n["G"] * dd / 2 + dG * rf * d0f / 2 + dc * (n["W"] * d0f / 2 + src) + n["c"] * (dW * d0f / 2 + n["W"] * dd / 2 + ds) + dG * k / w0)
            return TE, Td, Tw, tVn, 1.01 * XA * dG
        TE, Td, Tw, tVn, tFn = small(pick); rndV = 20 * K * 2.3e-16 * nx * (2 + op)
        tV_s, tF_s = float(s["tV"]), float(s["tF"])
        if mutate == "tauF": tF_s *= 1e4
        good_ = tF_s >= tFn * 0.99 and tF_s <= tFn * 3 + 1e-30 and tV_s >= (tVn + rndV) * 0.95 and tV_s <= (tVn + rndV) * 1.1; ok &= good_
        print(f"node {i}: weights with q < 0.5: {good[-3:]} ... tried {pick}; TE {TE:.2e}, Td {Td:.2e}, Tw {Tw:.2e}; my non-rounding part of tV {tVn:.2e} and rounding {rndV:.3e} (stored tV {tV_s:.3e}); my tF {tFn:.2e} (stored {tF_s:.2e}, ratio {tF_s / tFn:.2f}) {'ok' if good_ else 'DIFFERENT'}")
        if i in (0, 30, 60):
            print("   q of my node norms at the weights x = " + " ".join(f"{x:.2f}: {wts[x]['q']:.3f}" for x in sorted(wts) if x < 1.5))
            for x in pick: r5 = small([x]); print(f"   weight {x:.2f} alone: TE {r5[0]:.2e}, Td {r5[1]:.2e}, Tw {r5[2]:.2e}, tF {r5[4]:.2e}")
            r6 = small([x for x in good if x <= 1.15][-1:]); print(f"   with the weight 1.15 and below only: tF would be {r6[4]:.2e} (room before the box fails: see `tau`), tV's non-rounding part {r6[3]:.2e}")
    return 0 if ok else 1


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


def curv_check(box, logs, L, Nj):
    """a lower estimate of the second derivative: second differences of G = cZ along 5 directions at D = 175, times the largest |X'A| of the samples, against the program's C.
    Not a bound: it shows that no direction tried has more curvature than C allows"""
    from multiprocessing import Pool
    poly = json.load(open(f"{box}/poly.json")); S = load(box); XA = max(float(s["XA"]) for s in S); C = float(parse_join(f"{logs}/box5-join.log")[2].group(2))
    dirs = [("re", 0, 1), ("im", 0, 1), ("re", 3, 1), ("re", 0, 3), ("w", 0, 0)]
    with Pool(int(os.environ.get("PROCS", "3"))) as p: out = p.map(_curv_job, [(poly, B_, L, Nj, dr, "1e-3") for dr in dirs])
    ok = True
    for dr, v in out:
        print(f"direction {dr}: |G(x+th) + G(x-th) - 2G(x)|/t^2 = {v:.3e} (t = 1e-3), times the largest |X'A| {XA:.3e}: {v * XA:.3e} against the program's C {C:.3e}"); ok &= v * XA < C
    return 0 if ok else 1


def _tip_job(job):
    poly, rv, L, Nj = job; c, h = (A_ + B_) / 2, (B_ - A_) / 2; al = (rv + 1 / rv) / 2
    e = c + h * Fraction(al).limit_denominator(10 ** 9); A, w = fields_at(poly, e, L, Nj); o = op_at(A, 0.0, 1.0)
    return rv, float(e), w, (o["q"], o["op"]) if o else None


def ellipse_check(box, logs, L, Nj):
    """a sanity check of the ellipse bounds B (not a bound): on the ellipse of parameter R, B = 1 + |X'| (2 + k Op'), |X'| <= sum |X_m| t_m with t_m = (R^m + R^-m)/2 (from the printed |X_m|).
    B is an upper bound of the sup over the ellipse, so (B - 1)/|X'| - 2 must be at least k Op at the real tip of the ellipse, e = e_c + h (R + 1/R)/2, where my own fields give Op there"""
    from multiprocessing import Pool
    poly = json.load(open(f"{box}/poly.json")); S = load(box); Bn = S[(N - 1) // 2]["B"][:, 0]
    t = open(f"{logs}/b5-poly.log").read(); xm = [float(v) for v in re.search(r"^\|X_m\| (.*)$", t, re.M).group(1).split()]
    rs = (3.0, 5.0, 10.0)
    with Pool(int(os.environ.get("PROCS", "3"))) as p: out = p.map(_tip_job, [(poly, r_, L, Nj) for r_ in rs])
    ok = True
    for (rv, e, w, v), B in zip(out, [Bn[ELL.index(r_)] for r_ in rs]):
        XO = sum(x * (rv ** m + rv ** -m) / 2 for m, x in enumerate(xm)); implied = (B - 1) / XO - 2
        om = [abs(float(arb(x))) for x in poly["w"]]; w1 = sum(a * ((rv ** m + rv ** -m) / 2 + 1) for m, a in enumerate(om) if m > 0); kk = 1 / (1 - w1 / w)
        good = v is not None and v[1] * kk < implied; ok &= good
        print(f"ellipse {rv:.0f}: the program's B {B:.3e}; |X'| on it about {XO:.3e} (from the printed |X_m|); implied k Op' {implied:.1f}; at the real tip e = {e:.6f} (D {2 + 1 / e:.1f}) my Op {v[1] if v else float('nan'):.1f}, k {kk:.4f}, q {v[0] if v else float('nan'):.3f}: {'consistent' if good else 'B TOO SMALL'}")
    return 0 if ok else 1


def centres_check(box, cdir):
    """the center polynomial reproduces the 10 solved centers at its 10 nodes, and each center's D is exactly 2 + 1/e of its node"""
    import review_box4_fields as R
    poly = json.load(open(f"{box}/poly.json")); c, h = (A_ + B_) / 2, (B_ - A_) / 2; worst = arb(0); ok = True
    for k in range(K):
        x = nodes(K)[k]
        if mutate == "centre": x = nodes(K)[(k + 1) % K]
        e = c + h * x
        cj = json.load(open(f"{cdir}/c{k}.json")); D = Fraction(cj["D"])
        if 1 / (D - 2) != c + h * nodes(K)[k]: ok = False; print(f"center {k}: D is not 2 + 1/e of the node")
        Y, w = R.center(poly, A_, B_, e, 130, 71)
        cent = {(v[0], v[1]): acb(arb(v[2]) + v[4], arb(v[3]) + v[5]) for v in cj["Y"]}
        dist = abs(w - arb(cj["omega"]))
        for j in range(131):
            co = Y[j].coeffs(); co += [acb(0)] * (143 - len(co))
            for m in range(143): dist += abs(co[m] - cent.get((j, m - 71), acb(0)))
        worst = max(worst, dist, key=lambda v: float(v.upper()))
    ok &= float(worst.upper()) < 1e-25
    print(f"{K} centers: the polynomial differs from each by at most {float(worst.upper()):.2e} in the norm of section 2 (python-flint, 200 bits): {'ok' if ok else 'NOT THE CENTERS'}")
    return 0 if ok else 1


def _res_one(job):
    import review_box4_fields as R
    poly, label, e, L, Nj = job
    Y, w = R.center(poly, A_, B_, e, Nj, L)
    if mutate == "omega": w = w + arb("1e-9")
    fl = R.solve(Y, w, e, RHO, Nj, L); F, ph = R.residual(Y, w, e, fl, L, Nj)
    parts = [R.norm(F, 0, lo, hi) for lo, hi in ((0, 40), (40, 80), (80, 120), (120, Nj))]
    tot = R.norm(F, 0) + abs(ph)
    edge = sum((sum((abs(r[m]) for m in list(range(0, 6)) + list(range(2 * L - 5, 2 * L + 1))), arb(0)) for r in F), arb(0))
    return label, e, float(tot.upper()), [float(p.upper()) for p in parts], float(edge.upper()), float(abs(ph).upper())


def center_check(box, L, Nj):
    """the residual F of the equations of section 1 at the center polynomial, at D = 175, D = 200 and two e that are not nodes"""
    from multiprocessing import Pool
    poly = json.load(open(f"{box}/poly.json")); c, h = (A_ + B_) / 2, (B_ - A_) / 2
    es = [("D = 175 (e = 1/173)", B_), ("D = 200 (e = 1/198)", Fraction(1, 198)), ("s = 0.37", c + h * Fraction("0.37")), ("s = -0.61", c + h * Fraction("-0.61"))]
    with Pool(int(os.environ.get("PROCS", "4"))) as p: out = p.map(_res_one, [(poly, lab, e, L, Nj) for lab, e in es])
    S = load(box); Rn = max(float(s["R"]) for s in S); ok = True
    print(f"window: powers j < {Nj}, harmonics |mu| <= {L}, python-flint at 200 bits")
    for lab, e, tot, parts, edge, ph in out:
        print(f"{lab}: e = {float(e):.9f}, D = {float(2 + 1 / e):.4f}: |F| = {tot:.3e} (powers 0-39 {parts[0]:.1e}, 40-79 {parts[1]:.1e}, 80-119 {parts[2]:.1e}, 120+ {parts[3]:.1e}; edge harmonics {edge:.1e}; phase {ph:.0e}); program's |X'F| at its nodes <= {Rn:.2e}")
        ok &= tot < Rn
    print("residual below the program's R at the nodes: " + ("yes" if ok else "NO")); return 0 if ok else 1


def end_check(box, logs):
    """Lemma 2 (A_all.md section 3) with my Z and X'F and the program's C (one number, from its log); how much larger C may be; the end values of Delta"""
    S = load(box); Z, R, *_ = joinZ(S); pz = parse_join(f"{logs}/box5-join.log")[2]; C = float(pz.group(2)); out = 0
    Rp = arb("1.13e-14")
    for lab, R_ in (("my X'F", arb(R)), ("the program's X'F", Rp)):
        ok, r, left, zc, Cmax = lemma2(Z, R_, C)
        print(f"{lab}: Z {Z:.4f}, R {float(R_.upper()):.3e}, r = {float(r.upper()):.3e}, C {C:.3e}: R + (Z-1)r + Cr^2/2 = {float(left.upper()):.2e}, Z + Cr = {float(zc.upper()):.4f}: {'holds' if ok else 'FAILS'}; both hold for every C below {float(Cmax.upper()):.2e} ({float(Cmax.upper()) / C:.1f} times)")
        out |= 0 if ok else 1
    lo, hi = 0.5, 1.0                                                  # the largest Z for which Lemma 2 still holds with the program's C and my R
    for _ in range(100):
        m = (lo + hi) / 2
        if lemma2(m, R, C)[0]: lo = m
        else: hi = m
    near = joinZ(S)[2]; vmax = (lo - near[3] - float(max(float(v["tV"]) for v in S))) * (1 / near[4]) - near[3] - float(max(float(v["tV"]) for v in S))
    print(f"Lemma 2 holds with the program's C and my R up to Z = {lo:.4f} (not 1: Z + C r < 1 with r = 2R/(1 - Z) needs (1 - Z)^2 > 2 C R); the nodes' near columns could be {vmax:.4f} instead of {max(max(float(v['own']), float(v['zw'])) for v in S):.4f}")
    poly = json.load(open(f"{box}/poly.json")); om = [arb(v) for v in poly["w"]]; r = arb("6.03e-13")
    for D, sg in ((Fraction(175), 1), (Fraction(200), -1)):
        w = sum((v * sg ** m for m, v in enumerate(om)), arb(0)); w = arb(w.mid(), w.rad()) + arb(0, r)
        print(f"Delta at D = {D}: {(2 * arb.pi() / w).str(14)}")
    print("Lemma 2 " + ("holds" if out == 0 else "FAILS")); return out


def compare_delta(box, csv_path):
    """Delta(D) of the center polynomial at every row of delta_all.csv with D in [175, 200], D and Delta read as AGENTS.md says (dd_parts)"""
    sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[2] / "hp"))
    import dd_parts, mpmath as mp
    mp.mp.dps = 40
    poly = json.load(open(f"{box}/poly.json")); om = [arb(v) for v in poly["w"]]; r = arb("6.03e-13"); c, h = (A_ + B_) / 2, (B_ - A_) / 2
    n = bad = 0; worst = 0.0; kinds = {}
    for row in csv.DictReader(open(csv_path)):
        D = dd_parts.D_exact(row)
        if not (175 <= D <= 200): continue
        e = 1 / (D - 2); s = (e - c) / h; sa = arb(s.numerator) / s.denominator; T = [arb(1), sa]
        while len(T) < len(om): T.append(2 * sa * T[-1] - T[-2])
        w = sum((v * t for v, t in zip(om, T)), arb(0)); dl = 2 * arb.pi() / w; rowv = dd_parts.total(row); err = float(row["err"]) if row["err"] else 0.0
        if mutate == "csvshift": rowv += mp.mpf("1e-9")
        diff = abs(dl.mid() - arb(str(rowv))); allowed = 2 * arb.pi() * r / (w * (w - r)) + err
        n += 1; worst = max(worst, float((diff / allowed).upper())); kinds[row["kind"]] = kinds.get(row["kind"], 0) + 1
        if diff > allowed: bad += 1; print(f"D {float(D)}: {row['kind']}: diff {float(diff.upper()):.2e} > allowed {float(allowed.upper()):.2e}")
    print(f"{n} rows with D in [175, 200] ({kinds}); {bad} outside |Delta_row - 2 pi/omega(e)| <= 2 pi r/(omega(omega - r)) + err_row (r 6.03e-13); largest diff/allowed {worst:.2e}")
    return 0 if n > 20 and bad == 0 else 1


def join45(box, box4, r4, r5):
    """one zero on both boxes at e = 1/198, from the two polynomials: the distance of the two centers in the norm of section 2, my sums of the Chebyshev coefficients at s = -1 (box 5), +1 (box 4)"""
    def end(poly, sg):
        T = [sg ** k for k in range(len(poly["w"]))]; w = sum((arb(v) * t for v, t in zip(poly["w"], T)), arb(0)); Y = {}
        for k, yk in enumerate(poly["Y"]):
            for v in yk: Y[(v[0], v[1])] = Y.get((v[0], v[1]), acb(0)) + acb(arb(v[2]) + v[4], arb(v[3]) + v[5]) * T[k]
        return w, Y
    p5 = json.load(open(f"{box}/poly.json")); p4 = json.load(open(f"{box4}/poly.json"))
    w5, Y5 = end(p5, -1); w4, Y4 = end(p4, 1)
    if mutate == "shift": w4 = w4 + arb("1e-6")
    dist = abs(w5 - w4) + sum((abs(Y5.get(k, acb(0)) - Y4.get(k, acb(0))) for k in set(Y5) | set(Y4)), arb(0))
    ok = dist + arb(r5) < arb(r4)
    print(f"centers {dist.str(3)} apart (norm of section 2), radii {r4:.3g} (box 4) and {r5:.3g} (box 5): {'box 5 ball lies in the box 4 ball, one solution on both boxes' if ok else 'NOT JOINED'}")
    return 0 if ok else 1


def record_check(box, logs, code):
    """nk_box5.json and the CSV rows of range 5 against my own reading of the samples and the logs; CODE holds nk_box.py, nk_point.py, nk_fixed.py of the run"""
    d = os.path.dirname(os.path.abspath(__file__)) + "/data"; r = json.load(open(f"{d}/nk_box5.json")); S = load(box); bad = 0
    rows = [x for x in csv.reader(open(f"{d}/nk_box_nodes.csv")) if x[0] == "5"]
    if mutate == "row": rows[5][4] = "0.600000"
    if len(rows) != N: bad += 1; print(f"{len(rows)} rows of range 5, not {N}")
    for i, (x, v) in enumerate(zip(rows, S)):
        e = float(v["e"]); exp = ["5", f"{2 + 1 / e:.6g}", f"{e:.10g}", f"{float(v['own']):.6f}", f"{float(v['high']):.6f}", f"{float(v['wide']):.6f}"]
        if x != exp: bad += 1; print(f"row {i}: {x} is not {exp}")
    txt = open(f"{logs}/box5-join.log").read(); z = re.search(r"^Z ([\d.]+); \|X'F''\| <= ([\d.e+]+); r ([\d.e-]+):", txt, re.M)
    for k, v in (("Z", z.group(1)), ("C", z.group(2)), ("radius", z.group(3))):
        if r[k] != v: bad += 1; print(f"record {k} {r[k]} is not the log's {v}")
    nm = re.search(r"near columns: at the nodes ([\d.]+), on the box ([\d.]+) .* high powers ([\d.]+); high harmonics ([\d.]+); tau ([\d.e+-]+)", txt)
    for k, v in zip(("at_nodes", "near", "high", "wide", "tau"), nm.groups()):
        if r[k] != v: bad += 1; print(f"record {k} {r[k]} is not the log's {v}")
    for name in ("center", "inverse0"):
        t = open(f"{logs}/box5-join-{name}.log").read(); zz = float(re.search(r"^Z ([\d.]+);", t, re.M).group(1))
        if r["controls"][name] != f"Z {zz:.0f}" or "DOES NOT CLOSE" not in t: bad += 1; print(f"control {name}: {r['controls'][name]} against the log's {zz}")
    for f, h in r["code"]["sha256"].items():
        got = hashlib.sha256(open(f"{code}/{f}", "rb").read()).hexdigest()[:16]
        if got != h: bad += 1; print(f"{f}: record {h}, frozen code {got}")
    if open(f"{code}/COMMIT").read().strip()[:9] != r["code"]["commit"]: bad += 1; print("commit")
    w = json.load(open(f"{box}/poly.json"))["w"]
    if w != r["w"]: bad += 1; print("record w is not poly.json's")
    for k, v in (("K", 10), ("J", 76), ("M", 31), ("Jc", 130), ("Mc", 71), ("M2", 161), ("dN", 170), ("d1", 28), ("nodes", 61), ("degree", 9)):
        if k in r and r[k] != v: bad += 1; print(f"record {k} {r[k]} is not {v}")
    print(f"record of range 5: {len(rows)} rows, Z {r['Z']}, C {r['C']}, radius {r['radius']}, w, controls and code hashes: {bad} differences")
    return 1 if bad else 0


if __name__ == "__main__":
    cmd = args[0]
    if cmd == "join": sys.exit(join(args[1], args[2]))
    if cmd == "cover": sys.exit(cover(args[1]))
    if cmd == "tau": sys.exit(tau_check(args[1], args[2]))
    if cmd == "tauweights": sys.exit(tau_weights(args[1], int(args[2]), int(args[3]), args[4], [int(v) for v in args[5].split(",")], args[6]))
    if cmd == "wide": sys.exit(wide_check(args[1], int(args[2]), int(args[3]), args[4], [int(v) for v in args[5].split(",")]))
    if cmd == "curv": sys.exit(curv_check(args[1], args[2], int(args[3]), int(args[4])))
    if cmd == "ellipse": sys.exit(ellipse_check(args[1], args[2], int(args[3]), int(args[4])))
    if cmd == "centres": sys.exit(centres_check(args[1], args[2]))
    if cmd == "center": sys.exit(center_check(args[1], int(args[2]), int(args[3])))
    if cmd == "end": sys.exit(end_check(args[1], args[2]))
    if cmd == "delta": sys.exit(compare_delta(args[1], args[2]))
    if cmd == "join45": sys.exit(join45(args[1], args[2], float(args[3]), float(args[4]) if len(args) > 4 else 6.03e-13))
    if cmd == "record": sys.exit(record_check(args[1], args[2], args[3]))
    sys.exit("unknown subcommand")
