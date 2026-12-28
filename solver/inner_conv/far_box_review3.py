#!/usr/bin/env python3
"""far_box_review3.py: checks of the third independent review of the D 100 to 175 box proof (#89, proof/A_far_box_review3.md)

    far_box_review3.py margins --n0=NODE.json --n40=NODE.json [--rn= --rr= --kc= --tau=]   closing margins recomputed from the nodes' numbers; imports no far_box_* file
    far_box_review3.py sens   --n0=NODE.json --n40=NODE.json                                                  growth of each input that takes the margin to 1
    far_box_review3.py tau --dir=DIR [--prefix=r --N=41 --kc=12 --J=90 --M=37 --J0=90 --n0= --n40=]            tau of the refined centre files r0..r40 (needs an 80-bit np.longdouble: on ARM it stops with a message)
    far_box_review3.py check [--mutate=NAME] [--gate=1]                                                       the planted checks of the review; exit 1 when a check fails (--gate=1: or when there is a FINDING)

`margins`, `sens` and `tau` use numpy and the standard library only: Lemma 2 of proof/A_all.md in the star norm is written out again here from the statement of proof/A_far_box.md 4.1 and 5.1.
The other commands import the author's programs to plant faults in them. Run from solver/inner_conv."""
import json
import math
import sys

import numpy as np

KW = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
POS = [v for v in sys.argv[1:] if not v.startswith("--")]
MUTATE = KW.get("mutate")

def mut(name):
    return MUTATE == name


# ---------------------------------------------------------------------------------------------- the closing test, written out again
E_LO, E_HI = 1 / 173, 1 / 98
H_BOX = (E_HI - E_LO) / 2
H1, QF = 2.211867405921906e-3, 0.0182
CK = [4.982, 6.385e-2, 8.811e-4, 1.430e-5, 2.472e-7, 4.385e-9, 7.906e-11, 1.430e-12]          # the author's stand-in centre coefficient norms (closeC2.py)
E3 = np.array([1 / 173, 1 / 135, 1 / 98]); DH3 = np.array([0.438527, 0.502111, 0.611440]); KZ3 = np.array([4923.39, 5834.36, 7673.82]) * 8444.49 / 7673.82   # closeC2.py


def sup_factor(most, bg, rho, n, nsim=None):
    """smallest over the cut d of (most + eps) / cs + eps, eps = 2 B rho^-d / (rho - 1), B = bg most, cs = cos(pi d / 2N) - d N 2^-30; (value, d, eps)"""
    best = (math.inf, None, None)
    for d in range(1, n):
        cs = math.cos(math.pi * d / (2 * n)) - d * n * 2.0 ** -30
        if cs <= 0: continue
        eps = 2 * bg * most * rho ** (-float(d)) / (rho - 1); v = (most + eps) / cs + eps
        if v < best[0]: best = (v, d, eps)
    return best


def g2(lam):
    return (1 + 1 / lam) ** 2 if lam <= 1 else 2 * (1 + 1 / lam ** 2)


def centre_norms(lam, kc, n, ks=7, tail_extra=0.0):
    """tau = sum over the dropped terms k = kc .. n-1 of max(nB_k, lam nF_k) in the author's model: the measured terms to ks, then a geometric continuation (ratio QF h / H1); tail_extra
    is added to tau (the measured size of the dropped terms: what the model leaves out)"""
    q = QF * H_BOX / H1; nk = list(CK[:ks + 1]); nk += [nk[-1] * q ** j for j in range(1, 200 - ks)]
    return float(sum(max(v, lam * v) for v in nk[kc:n])) + tail_extra


def margin_at(q, lam, rn, rr, kc, n, bg, rho, tau_extra=0.0, sup_r=True):
    """Lemma 2 at one lambda: Z, C, R, margin = (1 - Z)^2 / (2 C R); q holds a, adag, bN, bQ, c, dN, d2, dH, kz2 (the box's constants, already past the sup step)"""
    b = math.hypot(q["bN"], q["bQ"]); d = math.sqrt(q["dN"] ** 2 + q["d2"] ** 2 + q["dH"] ** 2); Z = max(q["a"] + b / lam, lam * q["c"] + d)
    if not Z < 1: return None
    C = max(q["adag"], lam) * q["kz2"] * g2(lam); R0 = max((1 + q["a"]) * rn, lam * rr); tau = centre_norms(lam, kc, n, tail_extra=tau_extra); fac = 1 + Z + C * tau; M = R0 + fac * tau
    if sup_r:
        best = math.inf
        for dd in range(1, n):
            cs = math.cos(math.pi * dd / (2 * n)) - dd * n * 2.0 ** -30
            if cs <= 0: continue
            eps = 2 * bg * M * rho ** (-float(dd)) / (rho - 1); best = min(best, (M + eps) / cs + eps)
        R = best
    else: R = M
    return dict(lam=lam, Z=Z, C=C, R=R, M=M, R0=R0, tau=tau, margin=(1 - Z) ** 2 / (2 * C * R), radius=2 * R / (1 - Z))


def best_margin(q, rn, rr, kc=16, n=41, bg=1e4, rho=3.0, tau_extra=0.0, sup_r=True):
    best = None
    for lam in np.geomspace(0.05, 20, 2401):
        t = margin_at(q, float(lam), rn, rr, kc, n, bg, rho, tau_extra, sup_r)
        if t is not None and (best is None or t["margin"] > best["margin"]): best = t
    return best


def inputs(n0, n40, bq="stand-in", dh_scale=1.0, bg=1e4, rho=3.0, n=41):
    """the box constants as closeC2.py forms them: the largest certified a, a_dag, bN, c, dN of the two nodes, bQ, d2, dH and kz2 stand-ins, every one times the sup factor f"""
    nd = [json.load(open(p)) for p in (n0, n40)]; v = {k: max(c["cert"][k] for c in nd) for k in ("a", "a_dag", "bN", "c", "dN")}
    bqv = 0.1077441 if bq == "stand-in" else max(c["bQ_cert"][0] for c in nd) if bq == "node" else float(bq)
    f, dd, _ = sup_factor(1.0, bg, rho, n); dh = max(np.interp([E_LO, E_HI], E3, DH3)); kz = max(np.interp([E_LO, E_HI], E3, KZ3))
    q = dict(a=v["a"], adag=v["a_dag"], bN=v["bN"], bQ=bqv, c=v["c"], dN=v["dN"], d2=0.16192); q = {k: x * f for k, x in q.items()}; q["dH"] = dh * dh_scale * f; q["kz2"] = kz * f
    return q, f, v


def margins():
    out = {}
    for tag, bq in (("stand-in bQ 0.1077441", "stand-in"), ("bQ of the node file", "node")):
        for dx in (1.0, 1.05):
            q, f, v = inputs(KW["n0"], KW["n40"], bq, dx); t = best_margin(q, float(KW.get("rn", 2.7198e-16)), float(KW.get("rr", 3.4286e-16)), int(KW.get("kc", 16)), tau_extra=float(KW.get("tau", 0.0)))
            out[(tag, dx)] = t; print(f"{tag:24s} dH x{dx:<4}: f {f:.5f}, bQ {q['bQ'] / f:.7f}, " + ("Z >= 1 at every lambda" if t is None else f"margin {t['margin']:.4f}, Z {t['Z']:.6f}, lambda {t['lam']:.4f}, R {t['R']:.4e}, radius {t['radius']:.4e}"))
    return out


# ---------------------------------------------------------------------------------------------- the centre's tail: what BoxR uses against what the nodes carry
def planted_nodes(kc, nvec=300, seed=3, noise=True):
    """41 node vectors of a smooth centre x*(s) = sum_k c_k T_k(s) with the norms of the author's stand-in (CK, then the ratio QF h / H1), each stored as float64 as a real centre file is.
    Returns (x_nodes ascending in e as far_box_close.bar_vectors takes them, the exact x* at the nodes as mpf arrays, the rounding noise norm per node). Needs mpmath."""
    import mpmath as mp
    mp.mp.dps = 60; rng = np.random.default_rng(seed); N = 41; q = QF * H_BOX / H1; nk = list(CK) + [CK[-1] * q ** j for j in range(1, N - len(CK) + 1)]
    U = [rng.normal(size=nvec) for _ in range(N)]; U = [u / np.linalg.norm(u) for u in U]; c = [[mp.mpf(float(nk[k] * U[k][j])) for j in range(nvec)] for k in range(N)]
    s = [mp.cos(mp.pi * (2 * i + 1) / (2 * N)) for i in range(N)]; xs, ex, nz = [], [], []
    for i in range(N):                                                                                  # i: s descending, e descending
        T = [mp.chebyt(k, s[i]) for k in range(N)]; v = [sum(c[k][j] * T[k] for k in range(N)) for j in range(nvec)]
        x = np.array([float(a) for a in v]) if noise else None; ex.append(v); xs.append(x); nz.append(float(mp.sqrt(sum((mp.mpf(float(a)) - b) ** 2 for a, b in zip(x, v)))) if noise else 0.0)
    return xs[::-1], ex[::-1], nz[::-1]


def tau_exact(xs, kc, mode="float"):
    """max over the nodes of |x_bar(e_i) - x_i|_2, x_bar the polynomial of kc terms whose coefficients are, by mode, those of far_box_close.bar_vectors (float64 sums: "float"), the exact
    coefficients rounded once to float64 ("rounded") or the exact ones ("exact"); evaluated exactly (mpmath, 60 digits). Returns (the list of node values, the float coefficients)"""
    import mpmath as mp
    _a = sys.argv; sys.argv = ["x", "--Bg=1e4", "--rhog=3", "--Nsim=41"]
    try: import far_box_close as fc
    finally: sys.argv = _a
    mp.mp.dps = 60; N = len(xs); bars, C = fc.bar_vectors(xs, kc); nv = len(xs[0]); sd = [mp.cos(mp.pi * (2 * i + 1) / (2 * N)) for i in range(N)]       # sd[i]: node i, s descending
    Tn = [[mp.chebyt(k, sd[i]) for k in range(max(kc, 1))] for i in range(N)]; Tk = [[mp.chebyt(k, sd[i]) for k in range(N)] for i in range(N)]; xd = xs[::-1]    # xd[i]: the node of sd[i]
    if mode == "float": Cm = [[mp.mpf(float(C[k][j])) for j in range(nv)] for k in range(kc)]
    else:
        Cm = [[(mp.mpf(2) / N) * sum(Tk[i][k] * mp.mpf(float(xd[i][j])) for i in range(N)) / (2 if k == 0 else 1) for j in range(nv)] for k in range(kc)]
        if mode == "rounded": Cm = [[mp.mpf(float(v)) for v in row] for row in Cm]
    out = []
    for i in range(N):
        d = 0
        for j in range(nv): d += (sum(Cm[k][j] * Tn[i][k] for k in range(kc)) - mp.mpf(float(xd[i][j]))) ** 2
        out.append(float(mp.sqrt(d)))
    return out[::-1], C


def model_tau(xs, kc, lam=1.0):
    """BoxR's tau for these node vectors, the lines of far_box_close.box that make it (measured terms above 5 x the noise floor of the later terms, then the geometric continuation)"""
    _a = sys.argv; sys.argv = ["x", "--Bg=1e4", "--rhog=3", "--Nsim=41"]
    try: import far_box_close as fc, far_box_plan as bp
    finally: sys.argv = _a
    N = len(xs); Cx = bp.cheb_coeffs(xs[::-1]); xn = [float(np.linalg.norm(c)) for c in Cx]; floor = float(np.median(xn[len(xn) // 2:])); clean = [k for k in range(len(xn)) if xn[k] > 5 * floor]
    ks = max(clean) if clean else 0; rat = [xn[k + 1] / xn[k] for k in range(1, ks)] or [0.1]; q = float(np.exp(np.mean(np.log(rat[-3:]))))
    out = list(xn[:ks + 1]); out += [out[-1] * q ** j for j in range(1, fc.KMAX - ks)]
    return float(sum(out[kc:N])), dict(ks=ks, q=q, floor=floor, xn=xn, model=out, Cx=Cx)


_PN = {}


def planted_cached():
    if "v" not in _PN: _PN["v"] = planted_nodes(0)
    return _PN["v"]


def noise_coefficients(xs, ex):
    """the Chebyshev coefficients (exact, mpmath) of the nodes' rounding noise x_i - x*(e_i): their 2-norms, k = 0 .. N-1"""
    import mpmath as mp
    mp.mp.dps = 60; N = len(xs); nv = len(xs[0]); sd = [mp.cos(mp.pi * (2 * i + 1) / (2 * N)) for i in range(N)]; xd, ed = xs[::-1], ex[::-1]
    nz = [[mp.mpf(float(xd[i][j])) - ed[i][j] for j in range(nv)] for i in range(N)]; out = []
    for k in range(N):
        T = [mp.chebyt(k, sd[i]) for i in range(N)]; v = [(mp.mpf(2) / N) * sum(T[i] * nz[i][j] for i in range(N)) / (2 if k == 0 else 1) for j in range(nv)]; out.append(float(mp.sqrt(sum(a * a for a in v))))
    return out


def check_margins(n0, n40):
    """the independent closing against the numbers the author printed (margins_C.txt of the inbox: new_r40_with_r0, 3.5961990960 at dH x 1 and 1.8854511746 at dH x 1.05)"""
    for dx, want, tol in ((1.0, 3.5961990960446366, 1e-3), (1.05, 1.8854511746968248, 3e-3)):
        q, f, v = inputs(n0, n40, "stand-in", dx); t = best_margin(q, 2.7198e-16, 3.4286e-16, sup_r=not mut("nosup")); got = t["margin"]
        say(abs(got / want - 1) < tol, f"my margin at dH x {dx}: {got:.4f} against the author's {want:.4f} (relative difference {got / want - 1:+.1e}; mine scans lambda on 2401 points, the author's on a coarser grid)")


def check_tail(n0=None, n40=None):
    """T: the centre's tail in R. BoxR's tau (the model) against the measured |x_bar(e_i) - x_i| of the stored float64 vectors. With the coefficients formed as bar_vectors forms them (float64
    sums) and with the exact coefficients rounded once; the planted noise is the rounding of float64 centre files (measured on the three real centres: 2.46e-16 in the block norm)"""
    xs, ex, nz = planted_cached(); rows = []
    for kc in (12, 16):
        tf = max(tau_exact(xs, kc, "float")[0]); tr = max(tau_exact(xs, kc, "rounded")[0]); tm, info = model_tau(xs, kc); rows.append((kc, tf, tr, tm))
        print(f"kc {kc:2d}: node rounding noise {max(nz):.2e}; measured |x_bar_i - x_i|: float64 coefficients {tf:.2e}, exact coefficients rounded once {tr:.2e}; BoxR's tau {tm:.2e}")
        if tm < tf: finding("T", f"kc {kc}: BoxR's tau {tm:.1e} is below the measured |x_bar_i - x_i| {tf:.1e} (R0 is 2.7e-16)")
        used = tm if mut("notau") else max(tm, tr)
        say(used >= tr, f"kc {kc}: with exact coefficients and tau = max(model, measured), tau {used:.2e} >= the measured {tr:.2e}")
    if n0 and n40:
        for bq in ("stand-in", "node"):
            for dx in (1.0, 1.05):
                q, f, v = inputs(n0, n40, bq, dx); t0 = margin_of(q, 2.7198e-16, 3.4286e-16); tau = max(r[2] for r in rows); t1 = margin_of(q, 2.7198e-16, 3.4286e-16, tau_extra=tau)
                print(f"   margin, bQ {bq}, dH x{dx}: author's tau {t0:.3f}; with the measured tau {tau:.2e} (exact coefficients): {t1:.3f}")
    return rows


def check_hg(n0, n40):
    """H_g (|g| <= Bg M on the ellipse rho 3, Bg 1e4) against the node noise: g is (1 - E)(x_bar - x*), and the noise of the kept Chebyshev terms is part of x_bar - x*. Cauchy: B >= |g_k| rho^k / 2.
    The check fires when the planted noise needs more than H_g gives (kc 16 does); with the noise removed (--mutate=nohg) it must not fire there, and then the assertion fails"""
    xs, ex, nz = planted_cached(); eta = noise_coefficients(xs, ex)
    if mut("nohg"): eta = [0.0] * len(eta)
    q, f, v = inputs(n0, n40, "stand-in", 1.0); tau = max(tau_exact(xs, 16, "rounded")[0]); t = best_margin(q, 2.7198e-16, 3.4286e-16, tau_extra=tau)
    M = t["M"]; om = 1 - t["Z"]; print(f"   M at the nodes {M:.2e}, Bg M {1e4 * M:.2e}, 1 - Z {om:.3f}; noise coefficient norms k = 8, 12, 16, 24: " + ", ".join(f"{eta[k]:.1e}" for k in (8, 12, 16, 24)))
    blb = {kc: max(eta[k] * 3.0 ** k / 2 for k in range(1, kc)) * om for kc in (8, 10, 12, 14, 16)}
    for kc, b in blb.items():
        print(f"   kc {kc:2d}: B >= {b:.2e} against Bg M {1e4 * M:.2e}: " + ("holds" if b <= 1e4 * M else "VIOLATED"))
        if b > 1e4 * M: finding("H", f"kc {kc}: the noise in the kept terms alone needs B >= {b:.1e} on the rho 3 ellipse; H_g gives {1e4 * M:.1e}")
    say(blb[16] > 1e4 * M, "the H_g check fires at kc 16 on the planted node noise (and is silent at kc 8)" if blb[8] <= 1e4 * M else "the H_g check fires at kc 16")
    return blb


# ---------------------------------------------------------------------------------------------- the carried loss terms, bQ, d2 against the node files
def check_losses(n0, n40):
    import re
    src = open(__file__.replace("far_box_review3.py", "far_box_close.py")).read(); planp = open(__file__.replace("far_box_review3.py", "far_box_plan.py")).read()
    la = float(re.search(r"adag \* ([0-9.e-]+)", src).group(1)); lb = float(re.search(r"adag \* ([0-9.e-]+)", src[src.index("bN = sup"):]).group(1))
    dadd = float(re.search(r"d_add=([0-9.]+)", planp).group(1)); cadd = float(re.search(r"c_add=([0-9.e-]+)", planp).group(1)); carried = dict(e_bb=la, e_N=lb, e_c=cadd, e_d=dadd)
    print(f"   carried in far_box_close / far_box_plan: a {la:g} a_dag, b_N {lb:g} a_dag, c +{cadd:g}, d_N +{dadd:g}")
    for nm, path in (("n0", n0), ("n40", n40)):
        nd = json.load(open(path)); e = nd["errs_used"]; f = nd["fft"]
        for k, fk in (("e_bb", "rounding_blockrows"), ("e_N", "rounding_blockrows"), ("e_c", "rounding_allrows"), ("e_d", "rounding_allrows")):
            low = carried[k] < e[k]
            if low: finding("L", f"{nm}: the closing carries {k} {carried[k]:.3e}, the node's own is {e[k]:.3e} (x {e[k] / carried[k]:.2f}); the node's FFT rounding bound is {f[fk]:.3e}")
            used = carried[k] if mut("noloss") else max(carried[k], e[k])
            say(used >= e[k], f"{nm} {k}: with the node's own term per node, the loss used {used:.3e} >= the node's {e[k]:.3e}")


def check_bq_d2(n0, n40):
    import re
    src = open(__file__.replace("far_box_review3.py", "far_box_close.py")).read(); m2q = int(re.search(r'KW.get\("M2q", (\d+)\)', src).group(1)); d2 = float(re.search(r'KW.get\("d2", ([0-9.]+)\)', src).group(1))
    nd = json.load(open(n0)); M2, M = nd["M2"], nd["M"]; v0, sg, op = nd["bQ_cert"]; vd = v0 * math.exp(-sg * (m2q - M2)); vf = v0 * math.exp(-sg * ((m2q if mut("nom2q") else M2) - M2))
    print(f"   defaults of far_box_close.box: M2q {m2q} (the nodes' M2 is {M2}), d2 {d2}; the node's bQ_cert {v0:.4f} (sigma {sg}); the closing's formula at the default M2q: {vd:.4f}")
    if vd < v0 * (1 - 1e-6): finding("B", f"the default M2q {m2q} gives bQ {vd:.4f}, {100 * (1 - vd / v0):.0f}% below the node's certified {v0:.4f}; nothing compares the closing's bQ with the nodes'")
    say(vf >= v0 * (1 - 1e-6), f"bQ at M2q = the nodes' M2 ({M2}) is {vf:.4f} against the node's bQ_cert {v0:.4f}")
    finding("D2", f"d2 is a command-line number (default {d2}); the notes give D2 0.0752 (D100 certificate), 0.0819 (nu1 161), 0.216 (nu1 91) and the author's stand-in 0.16192; no file carries it")


# ---------------------------------------------------------------------------------------------- the constants of the chain (item 3)
SITES = {("far_weighted_block.py", "__init__"): "patched by far_box_efix (4 x 1/98)", ("far_weighted_block.py", "near_op"): "patched by far_box_efix (1/98, 1/97)", ("far_weighted_block.py", "y0_cert"): "patched by far_box_efix",
         ("far_weighted_defect.py", "diag_mod"): "patched by far_box_defect (3 x 1/98)", ("far_weighted_defect.py", "outside_in_balls"): "patched by far_box_defect", ("far_weighted_defect.py", "defect"): "patched by far_box_defect",
         ("far_weighted_cert.py", "__init__"): "Center: e replaced by CenterE (D=100 is the constructor's default)",
         ("far_weighted_cert.py", "bounds_main"): "guarded by far_box_literals (when armed)", ("far_weighted_cert.py", "say"): "guarded by far_box_literals (check_main, when armed)",
         ("far_weighted_block_join.py", "quadratic"): "guarded by far_box_literals (when armed)", ("far_weighted_cert.py", "lipschitz"): "NOT PATCHED: 97/99 = sup |H| at e1 = 1/97, called by solve_fields at the node's e",
         ("far_weighted_cert.py", "Psi"): "d2_column: run once at the corner e = 1/98 (section 3)", ("far_box_pilot.py", "check"): "a test's input", ("far_box_node.py", "run"): "a default of the e written into the node file",
         ("far_box_job.py", "run"): "the branch that makes the 1/98 enclosure with far_weighted_cert (never taken: no node has e = 1/98 exactly)", ("far_box_job.py", "check"): "a test's input", ("far_box_job.py", "ok"): "a test's input"}


def scan_constants(root, files):
    import re
    pat = re.compile(r"(?<![\w.])(1\s*/\s*9[78]\b|/\s*9[78]\b|97\.0\s*/\s*99|\bD\s*=\s*100\b|1\s*/\s*98\.0|Fraction\(1, 98\))"); out = []
    for f in files:
        fn = "<module>"
        for i, l in enumerate(open(f"{root}/{f}").read().split("\n"), 1):
            m = re.match(r"\s*(def|class)\s+(\w+)", l)
            if m and not l.startswith(" " * 8): fn = m.group(2)
            if l.lstrip().startswith(("#", '"""')) or (fn == "<module>" and ("`" in l or "far_" in l)): continue
            if pat.search(l) and fn not in ("Center",): out.append((f, fn, i, l.strip()[:90]))
    return out


def check_constants(root=None):
    import os
    import tempfile
    root = root or os.path.dirname(os.path.abspath(__file__)); files = ["far_weighted_block.py", "far_weighted_cert.py", "far_weighted_defect.py", "far_weighted_whole.py", "far_weighted.py", "far_weighted_block_join.py", "far_box_pilot.py",
                                                                         "far_box_node.py", "far_box_job.py", "far_box_fft.py", "far_box_bn.py", "far_box_lean.py"]
    if mut("extra"):
        tmp = tempfile.mkdtemp()
        for f in files: open(f"{tmp}/{f}", "w").write(open(f"{root}/{f}").read())
        open(f"{tmp}/far_weighted_whole.py", "a").write("\n\ndef zz(x):\n    return x * (1 / 98.0)\n"); root = tmp
    sites = scan_constants(root, files); unknown = [x for x in sites if (x[0], x[1]) not in SITES]
    for f, fn, i, l in sites: print(f"   {f}:{i} {fn}: {SITES.get((f, fn), 'UNCLASSIFIED')}")
    say(not unknown, f"every site of 1/98, 1/97, 97/99 and D=100 in the chain's modules is classified ({len(sites)} sites, {len(unknown)} unclassified)")
    for f, fn, i, l in sites:
        if SITES.get((f, fn), "").startswith("NOT PATCHED"): finding("97/99", f"{f}:{i} `{l}`: far_weighted_defect.rows_in_balls reaches it through far_weighted_cert.solve_fields at every node's e")
    return sites


def check_h_sup():
    """sup_p |1/(1 + e1 (2 p + 2))| = 1/(1 + 2 e1) at e = 1/173 against the constant 97/99 of far_weighted_cert.lipschitz; the fix is d0 = 1/(1 + 2 e1) at the node's e"""
    e = 1 / 173; e1 = e / (1 - e); h = 1 / (1 + 2 * e1); r = h / (97 / 99)
    print(f"   1/(1 + 2 e1) at e = 1/173 is {h:.5f}; 97/99 is {97 / 99:.5f}: the constant is {100 * (r - 1):.2f}% low there")
    if r > 1: finding("97/99", f"the constant is {100 * (r - 1):.2f}% below sup|H| at e = 1/173; harmless only while the enclosure's q <= 0.53 (eps has a factor 1.01), and q is not in the output")
    d0 = 97 / 99 if mut("nod0") else h
    say(d0 >= h, f"with d0 = 1/(1 + 2 e1) at the node's e the constant bounds sup|H| ({d0:.5f} >= {h:.5f})")
    return r


# ---------------------------------------------------------------------------------------------- the merge: planted faults against far_box_job, far_box_record, far_box_close_files
def _import_quiet(name, argv=("x",)):
    old = sys.argv; sys.argv = list(argv)
    try: return __import__(name)
    finally: sys.argv = old


def cheb_es(n, a=1 / 173, b=1 / 98):
    """the box's Chebyshev nodes as exact fractions of the doubles, k = 0 at the top (the formula of far_box_centre.nodes, written again)"""
    from fractions import Fraction
    s = np.cos(np.pi * (2 * np.arange(n) + 1) / (2 * n))[::-1]; ea, eb = float(a), float(b)
    return [str(Fraction(float(v))) for v in ((ea + eb) / 2 + (eb - ea) / 2 * s)[::-1]]


def body_hash(n):
    import hashlib
    return hashlib.sha256(json.dumps({k: v for k, v in n.items() if k != "body_sha256"}, sort_keys=True, default=float).encode()).hexdigest()


def strict_nodes(nodes, plan, n_expected, pinned, off=()):
    """the merge's missing refusals, as one function: a content hash on each node file, finite positive bounds, the plan's size and e, the enclosure's N, L and lean fixed, the sources of the nodes pinned
    to given hashes (blobs of a commit). A rule in `off` is skipped (the controls). Returns None or the first error"""
    from fractions import Fraction
    if "size" not in off and (len(plan["nodes"]) != n_expected or plan["nodes"] != [f"n{k}" for k in range(n_expected)]): return f"the plan names {len(plan['nodes'])} nodes, the box needs n0..n{n_expected - 1}"
    if "cheb" not in off and any(str(Fraction(plan["e"][i])) != cheb_es(n_expected)[int(i[1:])] for i in plan["nodes"]): return "the plan's e are not the box's Chebyshev nodes"
    for n in nodes:
        i = n["job"]["spec"]["id"]
        if "body" not in off and n.get("body_sha256") != body_hash(n): return f"node {i}: its content hash does not match (an edited file)"
        if "pos" not in off and any(not (isinstance(v, float) and 0 < v < float("inf")) for v in n["cert"].values()): return f"node {i}: a bound is not a finite positive number"
        if "enc" not in off and (n["job"]["spec"].get("N", 200), n["job"]["spec"].get("L", 160), n["job"]["spec"].get("lean", 1)) != (200, 160, 1): return f"node {i}: enclosure N, L or lean differ from the plan's 200, 160, 1"
        if "pin" not in off and n["meta"]["sources"] != pinned: return f"node {i}: its sources are not the pinned commit's"
    return None


def strict_record(plan, close, defects, poly_terms, nodes_bq, off=()):
    """the record's missing refusals: the defects' centres are the plan's, a plain or planted DEFECTS is refused, K and Kc are in the closing and Kc is the polynomial's number of terms, and bQ is
    at least the nodes' own"""
    if "link" not in off and defects.get("centers") != plan["centers"]: return "the DEFECTS file names other centre files than the plan's nodes"
    if "plain" not in off and not (defects.get("commit") and defects.get("hosts") and defects.get("code")): return "the DEFECTS file is a plain (unjoined) one"
    if "kc" not in off and close.get("Kc") != poly_terms: return f"the closing's Kc {close.get('Kc')} is not the polynomial's {poly_terms} terms"
    if "bq" not in off and close["bQ"] < nodes_bq: return f"bQ {close['bQ']} is below the nodes' bQ_cert {nodes_bq}"
    if "bg" not in off and not (close.get("Bg") and close.get("rhog") and close.get("Nsim", 0) >= 41): return "the closing does not say which B (Bg, rhog, Nsim) its sup step used, or used the interpolant's"
    return None


def merge_faults():
    """each planted fault is run through the author's merge (far_box_job.merge_nodes), record (far_box_record.make) and defect gate (far_box_close_files.defects_gate), then through the same
    plus the refusals of strict_nodes / strict_record. Returns rows (fault, author's outcome, text, outcome with the changes)"""
    import copy
    import os
    import tempfile
    fj = _import_quiet("far_box_job"); fr = _import_quiet("far_box_record"); fcf = _import_quiet("far_box_close_files"); fd = _import_quiet("far_box_defect")
    n_ = 5; es_l = cheb_es(n_); es = {f"n{k}": es_l[k] for k in range(n_)}; cs = {i: f"c{k}" for k, i in enumerate(es)}; pinned = {"m": "h"}
    base = dict(cert=dict(a=0.05, a_dag=9e7, bN=0.59, c=0.07, dN=0.39), meta=dict(center="c0", sources=dict(pinned), versions=dict(python_flint="0.9.0", flint="3.6.0")),
                job=dict(spec=dict(id="x", e="1/98", rho="1/25", J=90, M=37, M2=158, Lm=216, N1=140, J0=90, N=200, L=160, lean=1), center_sha256="c0"))
    fixed = {k: base["job"]["spec"][k] for k in fj.FIXED}; plan = dict(nodes=list(es), e=es, centers=cs, fixed=fixed, box=["1/173", "1/98"])
    def good():
        out = [fj.fake(i, es[i], cs[i], base) for i in es]
        for n in out: n["body_sha256"] = body_hash(n)
        return out
    rows = []; off = [o for o in KW.get("off", "").split(",") if o] + ([MUTATE[4:]] if MUTATE and MUTATE.startswith("off_") else [])
    def run(name, nodes, pl=plan, after=None):
        try: t, lg, err = fj.merge_nodes(pl, nodes, False, None); o, txt = ("refused", err) if err else ("PASSED", "merged")
        except Exception as ex: o, txt = "refused", f"crash {type(ex).__name__}"
        st = strict_nodes(nodes, pl, n_, pinned, off) if o == "PASSED" else "already refused"; rows.append((name, o, txt, "refused" if st else "PASSED", st))
    run("control: five good nodes", good())
    w = good(); run("a node missing", w[:4])
    w = good(); run("a node twice", w + [w[1]])
    w = good(); w[2]["job"]["spec"]["e"] = "1/150"; run("a node at another e", w)
    w = good(); w[3]["job"]["spec"]["N"] = 60; w[3]["job"]["spec"]["L"] = 40; w[3]["body_sha256"] = body_hash(w[3]); run("a node whose enclosure has other N, L", w)
    w = good(); w[1]["job"]["spec"]["lean"] = 0; w[1]["body_sha256"] = body_hash(w[1]); run("a node with lean 0 against lean 1", w)
    for nm, key, val in (("one number changed: dN lowered to 1e-4 after the run", "dN", 1e-4), ("one number changed: a_dag divided by 10", "a_dag", 9e6), ("a NaN bound", "bN", float("nan")), ("a +inf bound", "bN", float("inf")),
                         ("a -inf bound", "bN", float("-inf")), ("a negative bound", "bN", -1.0), ("a null bound", "bN", None)):
        w = good(); w[0]["cert"][key] = val; run(nm, w)
    for nm, key, val in (("a -inf bound written by the run itself (content hash valid)", "bN", float("-inf")), ("a negative bound written by the run itself (content hash valid)", "bN", -1.0), ("a zero bound written by the run itself", "dN", 0.0)):
        w = good(); w[0]["cert"][key] = val; w[0]["body_sha256"] = body_hash(w[0]); run(nm, w)
    w = good(); w[0]["cert"].pop("c"); run("a bound missing from the cert", w)
    w = [fj.fake(i, es[i], cs[i], base) for i in es]
    for n in w: n["meta"]["sources"] = {"m": "stale"}; n["body_sha256"] = body_hash(n)
    run("all five nodes ran stale code (the same in each)", w)
    w = good(); w[1]["meta"]["versions"] = dict(python_flint="0.9.0", flint="3.5.0"); run("a node with another FLINT", w)
    short = dict(plan, nodes=list(es)[:4], e={k: v for k, v in es.items() if k in list(es)[:4]}, centers={k: v for k, v in cs.items() if k in list(es)[:4]}); run("a plan that names 4 nodes where the box has 5", good()[:4], short)
    odd = dict(plan, e={k: "1/98" for k in es}); w = good()
    for n in w: n["job"]["spec"]["e"] = "1/98"; n["body_sha256"] = body_hash(n)
    run("five nodes that all sit at e = 1/98 (the plan says so too)", w, odd)
    # the record
    d = tempfile.mkdtemp(); table = {k: max(n["cert"][k] for n in good()) for k in fj.QUANTITIES}; mg = dict(largest=table); pf = os.path.join(d, "poly.json"); open(pf, "w").write("{}")
    close = dict(a=0.051, adag=9.1e7, bN=0.6, c=0.071, dN=0.4, d2=0.16, dH=0.64, bQ=0.5, kz2=7000.0, closes=True, R_unmeasured=False, defects_sha256="d" * 64, K=12, Kc=12, Bg=1e4, rhog=3.0, Nsim=41,
                 test=dict(lam=0.8, Z=0.7, C=1.0e9, R=1.0e-17, radius=6.7e-17, margin=2.0, ok=True))
    cd = tempfile.mkdtemp()
    for k in range(n_): np.savez(os.path.join(cd, f"r{k}.npz"), M=3, J=2, rho=0.05, e=float(__import__("fractions").Fraction(es_l[k])), x=np.full(3, float(k)))
    set_a = {f"n{k}": fd.sha(os.path.join(cd, f"r{k}.npz")) for k in range(n_)}; planA = dict(plan, centers=set_a)
    dp = os.path.join(cd, "DEFECTS_planted.json"); fcf.planted(cd, n_, "r", 1e-25, 1e-25, dp); dplain = json.load(open(dp)); sha_plain = fd.sha(dp)
    djoin = dict(dplain, commit="0" * 40, code={"defect": "a"}, hosts={"h": {}}); dother = dict(djoin, centers={k: "e" * 64 for k in set_a})
    def rec(name, pl=planA, mgd=mg, cl=close, defects=djoin, poly_terms=12):
        try: fr.make(pl, mgd, cl, pf); o, txt = "PASSED", "record made"
        except fr.Refused as ex: o, txt = "refused", str(ex)[:80]
        st = strict_record(pl, cl, defects, poly_terms, 0.49, off) if o == "PASSED" else "already refused"; rows.append((name, o, txt, "refused" if st else "PASSED", st))
    rec("record: the control closing")
    rec("record: R from the forecast (R_unmeasured)", cl=dict(close, R_unmeasured=True, defects_sha256=None))
    rec("record: a plan of 4 nodes, a closing of 5", pl=dict(planA, nodes=list(es)[:4], centers={k: v for k, v in set_a.items() if k in list(es)[:4]}, e={k: v for k, v in es.items() if k in list(es)[:4]}))
    rec("record: defects made for another set of centre files than the nodes' plan", defects=dother, cl=dict(close, defects_sha256="f" * 64))
    rec("record: planted defects (1e-25) joined by --plain=1 (no commit, code or hosts)", defects=dplain, cl=dict(close, defects_sha256=sha_plain))
    rec("record: a closing with bQ 0.001 (the nodes' bQ_cert is 0.49)", cl=dict(close, bQ=0.001))
    rec("record: a closing whose Kc is not the polynomial file's terms", poly_terms=7)
    rec("record: a closing run without --Bg (the sup step took B from the interpolant)", cl=dict({k: v for k, v in close.items() if k not in ("Bg", "rhog", "Nsim")}))
    rec("record: a closing with dH 0.01 and d2 0.001 (no node carries them)", cl=dict(close, dH=0.01, d2=0.001))
    return rows


def margin_of(q, rn, rr, tau_extra=0.0, kc=16):
    t = best_margin(q, rn, rr, kc, tau_extra=tau_extra); return 0.0 if t is None else t["margin"]


def growth_to_one(q, key, rn, rr, tau_extra, hi=1e6):
    """the factor g >= 1 on one input (a constant of q, or "rn", "rr", "tau") at which the margin falls to 1; inf when it never does below hi"""
    def m(g):
        if key == "rn": return margin_of(q, rn * g, rr, tau_extra)
        if key == "rr": return margin_of(q, rn, rr * g, tau_extra)
        if key == "tau": return margin_of(q, rn, rr, tau_extra * g)
        return margin_of(dict(q, **{key: q[key] * g}), rn, rr, tau_extra)
    if m(1.0) <= 1: return 1.0
    lo, up = 1.0, 1.0
    while m(up) > 1 and up < hi: lo, up = up, up * 2
    if m(up) > 1: return math.inf
    for _ in range(30):
        mid = (lo + up) / 2; lo, up = (mid, up) if m(mid) > 1 else (lo, mid)
    return up


def sens():
    keys = ("a", "adag", "bN", "bQ", "c", "dN", "d2", "dH", "kz2", "rn", "rr")
    rn, rr = float(KW.get("rn", 2.7198e-16)), float(KW.get("rr", 3.4286e-16)); rows = []
    for bq in ("stand-in", "node"):
        for dx in (1.0, 1.05):
            q, f, v = inputs(KW["n0"], KW["n40"], bq, dx); base = margin_of(q, rn, rr); row = dict(case=f"bQ {bq}, dH x{dx}", margin=base, el={}, grow={})
            for k in keys:
                up = dict(q, **{k: q[k] * 1.01}) if k not in ("rn", "rr") else q; m1 = margin_of(up, rn * (1.01 if k == "rn" else 1), rr * (1.01 if k == "rr" else 1))
                row["el"][k] = math.log(m1 / base) / math.log(1.01); row["grow"][k] = growth_to_one(q, k, rn, rr, 0.0)
            rows.append(row)
    print("elasticity d ln(margin) / d ln(input), and the factor on the input that takes the margin to 1 (the other inputs fixed)")
    print(f"{'input':8s}" + "".join(f"{r['case']:>34s}" for r in rows)); print(f"{'margin':8s}" + "".join(f"{r['margin']:>34.4f}" for r in rows))
    for k in keys: print(f"{k:8s}" + "".join(f"{r['el'][k]:>+18.3f}{r['grow'][k]:>16.4g}" for r in rows))
    return rows



# ---------------------------------------------------------------------------------------------- tau of the real centre files, imports no far_box_* file
def star_parts(x, J, M, J0, weighted=True):
    """the centre vector x of a conv state file (Y(p, mu = 2i + 1) = a + i b stored as x[:-1].reshape(J + 1, K, 2), omega last, already scaled to r = 0.04) as its two star-norm parts: the block
    (p <= J, mu <= M, both signs, and omega) and the rest, each weighted by (1 + (p + |mu|)/J0)^2; returns the two vectors"""
    LD = np.longdouble; K = (len(x) - 1) // (2 * (J + 1)); Y = np.asarray(x[:-1], dtype=LD).reshape(J + 1, K, 2); p = np.arange(J + 1)[:, None]; mu = 2 * np.arange(K)[None, :] + 1
    w = (1 + (p + mu) / LD(J0)) ** 2 if weighted else np.ones((J + 1, K), dtype=LD); blk = np.broadcast_to((mu <= M) & (p <= J), (J + 1, K)); Yw = Y * w[:, :, None] * np.sqrt(LD(2))
    return np.concatenate([Yw[blk].ravel(), np.asarray([x[-1]], dtype=LD)]), Yw[~blk].ravel()


def tau_files(xs, J, M, J0, kc, weighted=True):
    """tau for the centre vectors xs (float64 arrays of conv states scaled to r = 0.04, ascending in e), in the star norm at lambda 1 (the larger of the block and rest parts): BoxR's model tau (the
    terms above 5 x the floor of the later ones measured, then a geometric continuation), the measured |x_bar_i - x_i| for the coefficients formed in float64 sums (as bar_vectors forms them) and for the
    exact ones rounded once to float64, and the sum of the dropped terms' norms. Needs an np.longdouble with a 64-bit significand"""
    if np.finfo(np.longdouble).eps > 2e-19: raise SystemExit("this command needs an 80-bit np.longdouble (x86-64); this machine's has eps " + str(np.finfo(np.longdouble).eps))
    N = len(xs); LD = np.longdouble; th = (2 * np.arange(N) + 1) * (LD(np.pi) if mut("pidouble") else np.arccos(LD(-1))) / (2 * N); T = np.cos(np.arange(N)[None, :] * th[:, None]); xd = [np.asarray(x, dtype=LD) for x in xs[::-1]]    # row i: s descending
    nrm = lambda v: float(np.sqrt((v * v).sum())); star = lambda v: max(nrm(a) for a in star_parts(v, J, M, J0, weighted))
    Cx = [(LD(2) / N) * sum(T[i, k] * xd[i] for i in range(N)) / (2 if k == 0 else 1) for k in range(N)]
    nB = np.array([nrm(star_parts(c, J, M, J0, weighted)[0]) for c in Cx]); nF = np.array([nrm(star_parts(c, J, M, J0, weighted)[1]) for c in Cx]); xn = np.hypot(nB, nF)
    floor = float(np.median(xn[N // 2:])); clean = [k for k in range(N) if xn[k] > 5 * floor]; ks = max(clean) if clean else 0; rat = [xn[k + 1] / xn[k] for k in range(1, ks)] or [0.1]; q = float(np.exp(np.mean(np.log(rat[-3:]))))
    mod = list(np.maximum(nB, nF)[:ks + 1]); mod += [mod[-1] * q ** j for j in range(1, 200 - ks)]
    Tf = np.polynomial.chebyshev.chebvander(np.cos(np.pi * (2 * np.arange(N) + 1) / (2 * N)), N - 1); Cf = [2.0 / N * sum(Tf[i, k] * np.asarray(xs[::-1][i], dtype=np.float64) for i in range(N)) for k in range(kc)]; Cf[0] = Cf[0] / 2
    Cr = [np.asarray(c, dtype=np.float64) for c in Cx[:kc]]
    def tau(C): return max(star(sum(T[i, k] * np.asarray(C[k], dtype=LD) for k in range(kc)) - xd[i]) for i in range(N))
    return dict(model=float(sum(mod[kc:N])), float=tau(Cf), rounded=tau(Cr), dropped=float(sum(np.maximum(nB, nF)[kc:N])), ks=ks, q=q, floor=floor)


def tau_run(d, pre="r", N=41, J=90, M=37, J0=90, kc=12):
    """the files DIR/<pre>0.npz .. <pre>(N-1).npz (k = 0 at the largest e), the vectors scaled to r = 0.04, then tau_files"""
    import os
    zs = [np.load(os.path.join(d, f"{pre}{k}.npz")) for k in range(N)]; es = [float(z["e"]) for z in zs]
    if not all(a > b for a, b in zip(es, es[1:])): raise SystemExit("the files' e are not descending in k")
    sc = lambda z: (0.04 / float(z["rho"])) ** np.arange(int(z["J"]) + 1)[:, None, None]
    xs = [np.append((z["x"][:-1].reshape(int(z["J"]) + 1, -1, 2) * sc(z))[:J + 1].ravel(), z["x"][-1]) for z in zs][::-1]
    return tau_files(xs, J, M, J0, kc)


def tau_cmd():
    import os
    kc = int(KW.get("kc", 12)); r = tau_run(os.path.expanduser(KW["dir"]), KW.get("prefix", "r"), int(KW.get("N", 41)), int(KW.get("J", 90)), int(KW.get("M", 37)), int(KW.get("J0", 90)), kc)
    print(f"kc {kc}: tau of BoxR's model {r['model']:.3e}; measured |x_bar_i - x_i|: float64 coefficients {r['float']:.3e}, exact coefficients rounded once {r['rounded']:.3e}; sum of the dropped terms {r['dropped']:.3e}; ks {r['ks']}, floor {r['floor']:.2e}")
    if "n0" in KW:
        for bq in ("stand-in", "node"):
            for dx in (1.0, 1.05):
                q, f, v = inputs(os.path.expanduser(KW["n0"]), os.path.expanduser(KW["n40"]), bq, dx); rn, rr = float(KW.get("rn", 2.7198e-16)), float(KW.get("rr", 3.4286e-16))
                print(f"   margin, bQ {bq}, dH x{dx}: tau 0 {margin_of(q, rn, rr):.3f}, tau float64 {margin_of(q, rn, rr, tau_extra=r['float']):.3f}, tau exact {margin_of(q, rn, rr, tau_extra=r['rounded']):.3f}")
    return 0


# ---------------------------------------------------------------------------------------------- reporting
FINDINGS = []; FAILS = []


def say(ok, msg):
    print(("ok   " if ok else "FAIL ") + msg, flush=True)
    if not ok: FAILS.append(msg)


def finding(tag, msg):
    print(f"FINDING {tag}: {msg}", flush=True); FINDINGS.append((tag, msg))


# ---------------------------------------------------------------------------------------------- Lemma 2, G^2 (item 1): right
def check_lemma2():
    """margin > 1 (Z < 1 and 2 C R < (1 - Z)^2) holds exactly when some r has R + (Z - 1) r + C r^2 / 2 < 0 and Z + C r < 1; r = 2R / (1 - Z) is one of them"""
    rng = np.random.default_rng(1); bad = 0; n = 20000
    for _ in range(n):
        Z = rng.uniform(0, 1.2); C = 10 ** rng.uniform(-3, 3); R = 10 ** rng.uniform(-6, 0); m = Z < 1 and 2 * C * R < (1 - Z) ** 2
        rs = np.concatenate([[(1.0 if mut("halfr") else 2.0) * R / (1 - Z)] if Z < 1 else [], np.geomspace(1e-9, 1e3, 4000)]); okr = (R + (Z - 1) * rs + C * rs ** 2 / 2 < 0) & (Z + C * rs < 1)
        bad += bool(okr.any()) != bool(m)
        if m and not okr[0]: bad += 1
    say(bad == 0, f"Lemma 2's two inequalities have a solution r exactly when Z < 1 and 2CR < (1 - Z)^2, and r = 2R/(1 - Z) is one ({n} random cases, {bad} wrong)")


def check_g2():
    y = np.linspace(0, 1, 400001); worst = 0.0
    for lam in (0.05, 0.3, 0.8, 1.0, 1.5, 4.0, 20.0):
        top = float((np.sqrt(y * y + 1 / lam ** 2) + np.sqrt(1 - y * y)).max()) ** 2; code = (1 + 1 / lam ** 2) if mut("noG") else g2(lam); worst = max(worst, abs(code / top - 1))
    say(worst < 1e-6, f"G^2 against the maximum over y of (sqrt(y^2 + 1/lambda^2) + sqrt(1 - y^2))^2 at 7 lambda: worst relative difference {worst:.1e}")


# ---------------------------------------------------------------------------------------------- the defect statement (item 2)
def check_defect_statement():
    """|X' v| <= (1 + a1) / (1 - a_s) |X'' v| for every X' with |1 - X' A| <= a1 and X'' with |1 - X'' A| <= a_s (the step of far_weighted_defect.bound). Random A, X', X'', v; then the
    real files: block / value of the node-40 and node-20 logs against (1 + 0.02) / (1 - a_section)"""
    rng = np.random.default_rng(2); worst = 0.0; n = 40
    for t in range(300):
        A = rng.normal(size=(n, n)) * 10 ** rng.uniform(-3, 0, size=n)[None, :]; Ai = np.linalg.inv(A); a1, a_s = rng.uniform(0.001, 0.02), rng.uniform(0.001, 0.4)
        def near(a):
            E = rng.normal(size=(n, n)); E *= a / np.linalg.norm(E, 2); return (np.eye(n) - E) @ Ai
        X1, X2 = near(a1), near(a_s); v = rng.normal(size=n) * 10 ** rng.uniform(-8, 0, size=n); lhs = np.linalg.norm(X1 @ v); rhs = (1 + a1) / (1 - a_s if not mut("nodiv") else 1.0) * np.linalg.norm(X2 @ v)
        worst = max(worst, lhs / rhs)
    say(worst <= 1.0, f"|X'v| <= (1 + a1)/(1 - a_s) |X''v| on 300 random cases: largest ratio {worst:.4f}")
    import os
    base = os.path.expanduser(KW["defects"]) if KW.get("defects") else None; rows = []
    if base is None: print("   (no --defects=DIR: the real defect logs are skipped)"); return
    for name, log, js in (("node40", "node40/node.log", "node40/defect.json"), ("node20", "node20/node.log", "node20/defect.json")):
        try:
            txt = open(os.path.join(base, log)).read(); d = json.load(open(os.path.join(base, js)))
            import re
            val = float(re.search(r"value ([0-9.e+-]+), rounding ([0-9.e+-]+), remainder ([0-9.e+-]+)", txt).group(1)); fa = (1 + d["a"]) / (1 - d["a_section"])
            rows.append((name, d["block"] / val, fa))
        except OSError: pass
    for name, got, want in rows: say(abs(got / want - 1) < 5e-3, f"{name}: block / value {got:.5f} against (1 + 0.02)/(1 - a_section) {want:.5f}")


# ---------------------------------------------------------------------------------------------- Lemma S by linear programmes (item 6)
def lemma_s_worst(d, N, ps, factor=True, ngrid=121):
    """the largest sup_s sum_j p_j |P_j(s)| over scalar real polynomials of degree d with max_i sum_j p_j |P_j(s_i)| <= 1 at the zeros of T_N (a linear programme for each s): the exact
    worst case of Lemma S for scalars; compared with 1 / cos(pi d / 2N)"""
    from scipy.optimize import linprog
    s_i = np.cos(np.pi * (2 * np.arange(N) + 1) / (2 * N)); V = np.polynomial.chebyshev.chebvander(s_i, d); m = len(ps); nv = m * (d + 1); best = 0.0
    # variables: coefficients of P_1..P_m, then t_ij >= |P_j(s_i)|; sum_j p_j t_ij <= 1
    nt = N * m; c_rows = []; A = []; b = []
    for j in range(m):
        for i in range(N):
            r = np.zeros(nv + nt); r[j * (d + 1):(j + 1) * (d + 1)] = V[i]; r[nv + i * m + j] = -1; A.append(r); b.append(0.0)
            r = np.zeros(nv + nt); r[j * (d + 1):(j + 1) * (d + 1)] = -V[i]; r[nv + i * m + j] = -1; A.append(r); b.append(0.0)
    for i in range(N):
        r = np.zeros(nv + nt)
        for j in range(m): r[nv + i * m + j] = ps[j]
        A.append(r); b.append(1.0)
    A = np.array(A); b = np.array(b)
    for s0 in np.concatenate([np.linspace(0.0, 1.0, ngrid)]):
        v0 = np.polynomial.chebyshev.chebvander(np.array([s0]), d)[0]; c = np.zeros(nv + nt)
        for j in range(m): c[j * (d + 1):(j + 1) * (d + 1)] = -ps[j] * v0
        r = linprog(c, A_ub=A, b_ub=b, bounds=[(None, None)] * nv + [(0, None)] * nt, method="highs")
        if r.status == 0: best = max(best, -r.fun)
    return best


def check_lemma_s():
    d, N = 11, 41; fac = 1 / math.cos(math.pi * d / (2 * N)); bad = []
    for ps in ((1.0, 1.0), (1.0, 0.3)):
        w = lemma_s_worst(d, N, ps); lim = 1.0 if mut("nofactor") else fac
        ok = w <= lim * (1 + 1e-7); say(ok, f"Lemma S, d {d}, N {N}, p {ps}: the largest sup/node-maximum over scalar polynomials (LP) {w:.5f} <= 1/cos {fac:.5f}" + (" (factor dropped)" if mut("nofactor") else "")); bad += [] if ok else [ps]
        say(w >= 0.97 * fac or mut("nofactor"), f"  and it reaches {w / fac:.4f} of the factor, so the check is not slack")


# ---------------------------------------------------------------------------------------------- far_box_lean against exact norms (item 6)
def check_lean():
    import mpmath as mp
    _a = sys.argv; sys.argv = ["x"]
    try: import far_box_lean as ln, far_weighted_block as fb
    finally: sys.argv = _a
    mp.mp.dps = 50; rng = np.random.default_rng(5); cases = []
    def logcols(r, c, cond): M = rng.standard_normal((r, c)) + 1j * rng.standard_normal((r, c)); return M * np.logspace(0, -math.log10(cond), c)
    cases.append(("random 70x40 cond 1e12", logcols(70, 40, 1e12)))
    u = rng.standard_normal(70) + 1j * rng.standard_normal(70); v = rng.standard_normal(40) + 1j * rng.standard_normal(40); cases.append(("rank one 70x40 plus 1e-9 noise", np.outer(u, v) + 1e-9 * logcols(70, 40, 1.0)))
    D = np.zeros((60, 30), complex); D[np.arange(30), np.arange(30)] = 1.0; D[30 + np.arange(30), np.arange(30)] = 1.0; cases.append(("two equal singular values (exactly 2 and 0)", D))
    cases.append(("entries 1e-30 to 1e30", logcols(50, 30, 1.0) * np.logspace(-30, 30, 30)))
    worst = 0.0
    for name, M in cases:
        H = mp.matrix(M.shape[1], M.shape[1]); Mm = mp.matrix([[mp.mpc(float(z.real), float(z.imag)) for z in row] for row in M]); H = Mm.H * Mm
        true = mp.sqrt(max(mp.eigh(H, eigvals_only=True)))
        new, fl, rung = ln.op_upper_lean(lambda: M.copy(), "nogram" if mut("nogram") else None); rel = float(new / true - 1); worst = max(worst, rel)
        say(new >= float(true) * (1 - 1e-15) * (1 if rel >= 0 else 0) + 0.0 and rel >= 0, f"lean bound {new:.12g} >= the norm of {name} (mpmath {mp.nstr(true, 14)}); relative excess {rel:.2e}, rung {rung}")
    say(worst < 1e-6, f"the bound's relative excess over the exact norm is at most {worst:.1e} (the ladder's first rung is 1e-9)")
    old = [(fb.op_upper(M)[0] + fb.wround(M)) for _, M in cases]; new = [ln.op_upper_lean(lambda M=M: M.copy())[0] for _, M in cases]
    say(all(a == b for a, b in zip(old, new)), "the lean routine returns the old routine's number to the bit on the four cases")


def check_tau_cmd():
    """the `tau` command's longdouble arithmetic against the mpmath evaluation of the same planted nodes (weights off, 33 components)"""
    xs, ex, nz = planted_nodes(0, nvec=33); worst = 0.0
    for kc in (12, 16):
        t = tau_files(xs, 3, 7, 90, kc, weighted=False); a = t["rounded"] / math.sqrt(2); b = max(tau_exact(xs, kc, "rounded")[0]); c = t["float"] / math.sqrt(2); d = max(tau_exact(xs, kc, "float")[0]); worst = max(worst, abs(a / b - 1), abs(c / d - 1))
    say(worst < 0.03, f"tau_files (longdouble) against the mpmath evaluation of the same planted nodes, kc 12 and 16: worst relative difference {worst:.1e}")


def check_real_defects():
    """the join on the three real defect files (d0.json, node20, node40 of the inbox) at commit 1510c3c2f: d0.json was made by an older far_box_defect.py and is refused, the other two are accepted"""
    import os
    import shutil
    import subprocess
    import tempfile
    base = os.path.expanduser(KW["defects"]) if KW.get("defects") else None
    if base is None or not os.path.isdir(base): print("   (no --defects=DIR: skipped)"); return
    fj_ = _import_quiet("far_box_defect_join"); fd_ = _import_quiet("far_box_defect"); commit = subprocess.run(["git", "rev-parse", "0e86e5775" if mut("wrongcommit") else "1510c3c2f"], capture_output=True, text=True).stdout.strip()
    host = {"dh610-fedora": dict(python="3.14.10", numpy="2.5.4", scipy="1.18.1", python_flint="0.9.0", flint="3.6.0", multidouble="7")}; res = {}
    for fn, i in (("d0.json", "n0"), ("node20/defect.json", "n20"), ("node40/defect.json", "n40")):
        z = json.load(open(os.path.join(base, fn))); dd = tempfile.mkdtemp(); shutil.copy(os.path.join(base, fn), os.path.join(dd, f"d{i[1:]}.json"))
        plan = dict(nodes=[i], centers={i: z["center_sha256"]}, e={i: z["e"]}, fixed=dict(J=90, M=37, J0=90))
        try: fj_.merge(plan, dd, commit, host); res[i] = "accepted"
        except fd_.Refused as ex: res[i] = "refused"
    say(res == {"n0": "refused", "n20": "accepted", "n40": "accepted"}, f"the join at {commit[:9]} on the real defect files: {res}")


def check_tau_files():
    """the command end to end on 41 planted centre files in the layout of conv states (J 3, M 7), weights as for J0 90: the float64 coefficients put x_bar far from the nodes, the exact ones do not"""
    import os
    import tempfile
    xs, ex, nz = planted_nodes(0, nvec=33); d = tempfile.mkdtemp(); N = 41; es = np.linspace(1 / 98, 1 / 173, N)
    for k in range(N): np.savez(os.path.join(d, f"r{k}.npz"), M=7, J=3, rho=0.05, e=es[k], x=xs[N - 1 - k])
    r = tau_run(d, "r", N, 3, 7, 90, 12); ratio = r["float"] / r["rounded"]
    print(f"   tau command on planted files: model {r['model']:.2e}, float64 coefficients {r['float']:.2e}, exact coefficients {r['rounded']:.2e}")
    say(ratio > (20 if not mut("notaucmd") else 1e9) and r["model"] < 0.01 * r["rounded"], f"the tau command separates the float64 polynomial ({r['float']:.1e}) from the exact one ({r['rounded']:.1e}) by {ratio:.0f}; the model is {r['model']:.1e}")


def check_poly():
    """the polynomial of the box: far_box_ends.mkcheb and far_box_close.bar_vectors give the same coefficients to the bit from the same files in the same order; mkcheb does not look at the order of
    the files or at their e; the record holds neither K nor Kc"""
    import os
    import tempfile
    fe = _import_quiet("far_box_ends"); fr = _import_quiet("far_box_record"); _a = sys.argv; sys.argv = ["x", "--Bg=1e4", "--rhog=3", "--Nsim=41"]
    try: import far_box_close as fc
    finally: sys.argv = _a
    d = tempfile.mkdtemp(); rng = np.random.default_rng(1); N = 41; xs = [rng.normal(size=33) * 5 for _ in range(N)]; fl = []
    for i, x in enumerate(xs): f = os.path.join(d, f"c{i}.npz"); np.savez(f, M=3, J=2, rho=0.05, e=1 / 173 + i * 1e-4, x=x); fl.append(f)
    out = os.path.join(d, "C.npz"); fe.mkcheb(out, "1/173,1/98", 12, fl[::-1] if mut("nopoly") else fl); C = np.load(out)["C"]; bars, C2 = fc.bar_vectors(xs, 12); eq = np.array_equal(C, np.array(C2[:12]))
    say(eq, "mkcheb's coefficients equal bar_vectors' to the bit for the same files in the same order")
    out2 = os.path.join(d, "C2.npz"); fe.mkcheb(out2, "1/173,1/98", 12, fl[::-1]); C3 = np.load(out2)["C"]
    if not np.array_equal(C, C3): finding("P", "mkcheb takes the files in the order given and does not read their e: the files in descending e make a mirrored polynomial without a word")
    if "K" not in fr.FIELDS and "Kc" not in fr.FIELDS: finding("P", "the box record holds neither K (terms of X') nor Kc (terms of the centre), so nothing ties POLY.json's term count to the closing that ran")


def check_job_check():
    """the author's own `far_box_job.py check` at this commit: its planted closing has no defect fields (since the record refuses those), so one line fails and its dN-below-the-nodes line passes for the wrong reason"""
    import os
    import subprocess
    r = subprocess.run([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "far_box_job.py"), "check"], capture_output=True, text=True, cwd=os.path.dirname(os.path.abspath(__file__)))
    bad = [v.strip() for v in r.stdout.splitlines() if "FAIL" in v]
    if r.returncode != 0: finding("J", f"far_box_job.py check exits {r.returncode}: {bad[0][:110] if bad else r.stderr.strip()[-100:]}")
    wrong = [v for v in r.stdout.splitlines() if "dN below the nodes' is refused" in v and "R_NODE and R_REST" in v]
    if wrong: finding("J", "its line `a closing with a dN below the nodes' is refused` passes because R_unmeasured is refused first, so the guard of dN is not tested there")
    say(r.returncode in (0, 1) and ("ok" in r.stdout), "the author's job check ran")


def main_check():
    import os
    n0 = os.path.expanduser(KW["n0"]) if KW.get("n0") else None; n40 = os.path.expanduser(KW["n40"]) if KW.get("n40") else None
    if not (n0 and n40): print("no --n0= and --n40= (the two node files): the checks that read them are skipped")
    print("== item 1: the closing test itself"); check_lemma2(); check_g2(); (check_margins(n0, n40) if n0 and n40 else None)
    print("== item 2: the defect statement"); check_defect_statement()
    print("== R: the centre's tail"); check_tail(n0, n40); (check_hg(n0, n40) if n0 and n40 else None)
    print("== the constants the closing carries or is given"); (check_losses(n0, n40), check_bq_d2(n0, n40)) if n0 and n40 else None
    print("== item 3: constants of the chain, the polynomial"); check_constants(); check_h_sup(); check_poly(); check_tau_cmd(); check_tau_files(); check_real_defects()
    print("== item 4: the merge"); check_job_check()
    for name, o, txt, o2, why in merge_faults():
        fault = "control" not in name
        if fault and o == "PASSED": finding("M", f"{name}: the author's merge lets it through")
        if "no node carries them" in name: print(f"NOT COVERED {name}: no file holds dH or d2, so no program can refuse it"); continue
        say((o2 == "refused") if fault else (o2 == "PASSED"), f"{name}: with the added refusals {o2}" + (f" ({why})" if why and fault else ""))
    print("== item 6: Lemma S and the lean bound"); check_lemma_s(); check_lean()
    print(f"{len(FINDINGS)} findings; {len(FAILS)} failed checks"); return 1 if FAILS or (KW.get("gate") == "1" and FINDINGS) else 0


if __name__ == "__main__":
    cmd = POS[0] if POS else "check"
    if cmd == "margins": margins(); sys.exit(0)
    if cmd == "sens": sens(); sys.exit(0)
    if cmd == "tau": sys.exit(tau_cmd())
    if cmd == "check": sys.exit(main_check())
    print(__doc__); sys.exit(2)
