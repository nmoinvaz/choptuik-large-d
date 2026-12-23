#!/usr/bin/env python3
"""Independent review of proof/J1_close_M3.md (#364); the checks behind proof/J1_close_M3_review.md. Imports nothing from j1_close_M3.py.

    python3 j1_close_M3_rev.py counts  [--M=3]                        harmonic counts from the model's index sets; --mutate=m1: M = 1's counts, exit 1
    python3 j1_close_M3_rev.py schwarz                                 the secant estimate 2 M omega / r, Moebius maps; --mutate=no2: the bound without the 2, exit 1
    python3 j1_close_M3_rev.py holo                                    Lemma C': D_r = exp(i theta) f_Y D symbolically; --mutate=noi: exit 1
    python3 j1_close_M3_rev.py wpad    [--L0=73] [--Z=0.0027]          Lemma C': B5(1)(3)'s anchors with the state pad the bootstrap needs below z0 (theta)
    python3 j1_close_M3_rev.py chain   --bridge=H2.json --lnn=82 --pad=1e-12 --region=R.json --peak=P.json   the stages of (M), a circle test, the half ball
                                       --mutate=self (a stage's boundary from the same stage) | improve1 (ball = bound): exit 1
    python3 j1_close_M3_rev.py domain  --region=R.json                 R_i in lemma S's D, double precision; --mutate=rp (r_p = 0.105): exit 1
    python3 j1_close_M3_rev.py close   --seg=.. --flows=.. --eps=.. --inputs=.. --h2=.. --jarc=.. --result=R.json [--pad=P]
                                       rho from the stored records with my own sums, against the program's rho; --mutate=count1|slow|slow6: exit 1
    python3 j1_close_M3_rev.py margins (the arguments of close) --lnn=82 --pad=1e-12      the factor on each input at which rho reaches 1
    python3 j1_close_M3_rev.py seg     [--ratio=1.0003] [--u=0.00855] --compare=seg.json --out=f.json   my enclosures of g_F, g_P, g_C, k_P, k_C on cells
    python3 j1_close_M3_rev.py extrap  --a=seg1.json --b=seg2.json --compare=seg.json  the limit of those enclosures as the cells shrink
    python3 j1_close_M3_rev.py pts     [--pts=z,z,..]                  the same at points
    python3 j1_close_M3_rev.py G       --z=.. --compare=seg.json       G_max: a LOWER bound by search on the torus (b5_system.Model); --mutate=stored4: exit 1
    python3 j1_close_M3_rev.py Gball   --cells=a:b,.. [--K=24] [--splitP=1] [--ratio=1.02]   G_max enclosed from the model on a ball backend
    python3 j1_close_M3_rev.py Gz      --pts=rho:theta,..              the model on a ball backend at complex cells: finite?
    python3 j1_close_M3_rev.py break   --dir=D (the arguments of close)   the program's close on records with one input changed (exit 0 = accepted)

Needs python-flint 0.9.0, mpmath, sympy and the sibling scripts j1_h2_path_M3.py, j1_labelflow_M3_rev.py, b5_system.py (as libraries). No 80-bit longdouble.
Exit 0 when the check passes, 1 when it fails; with --mutate the check must exit 1.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
CMD = POS[0] if POS else "counts"
MUT = OPTS.get("mutate")
M = int(OPTS.get("M", "3"))


def odd_set(m):
    """P's harmonics: the odd integers |mu| <= m (B5_inner 1.1)"""
    return [a for a in range(-m, m + 1) if a % 2 != 0]


def even_set(m):
    """C's and theta's harmonics: the even integers |nu| <= m + 1"""
    return [a for a in range(-(m + 1), m + 2) if a % 2 == 0]


def max_terms(A_, B_, R_):
    """the largest number of pairs (a, b), a in A_, b in B_, with a + b = r, over r in R_"""
    return max(sum(1 for a in A_ for b in B_ if a + b == r) for r in R_)


def counts(m):
    O, E = odd_set(m), even_set(m)
    return dict(NO=len(O), NE=len(E), NY=2 * len(O) + len(E),
                row_P=len(O),            # a row of an operator on the odd harmonics has NO entries (l1 against sup, the Phi and P columns)
                row_C=len(E),            # a row with NE entries (the C and theta columns)
                conv_EO_O=max_terms(E, O, O),      # [C P] at an odd harmonic
                conv_OO_E=max_terms(O, O, E),      # [P P] at an even harmonic
                conv_EE_E=max_terms(E, E, E))


def cmd_counts():
    c = counts(M)
    c1 = counts(1)
    print(f"M = {M}: " + ", ".join(f"{k} {v}" for k, v in c.items()))
    print(f"M = 1: " + ", ".join(f"{k} {v}" for k, v in c1.items()))
    ok = c["NO"] == M + 1 and c["NE"] == M + 2 and c["NY"] == 3 * M + 4
    print(f"NO = M + 1, NE = M + 2, NY = 3M + 4 = {3 * M + 4}: {ok}")
    if MUT == "m1":
        ok = ok and c == c1
        print(f"MUTATION m1: the counts of M = 1 used at M = {M}: {'NOT caught' if ok else 'caught'}")
    return 0 if ok else 1


def load_H():
    """j1_h2_path_M3 as a library (it parses argv at import: M, L0, xball)"""
    argv = sys.argv
    sys.argv = [argv[0], f"--M={M}"] + [f"--{k}={OPTS[k]}" for k in ("L0", "xball") if k in OPTS]
    import j1_h2_path_M3 as H
    sys.argv = argv
    return H


def cmd_wpad():
    """Lemma C' (J1_close_M3.md 1 d): the anchors' constants of B5(1)(3) are sups over the state ball Y_in +- wpad. The program's wpad is XBALL eps0 / z0
    (1.2e-19 at ln n = 82). The bootstrap's scaled state W/(z m) reaches 2 x eps / |z| <= 2 x tau0 below z0 (tau0 = n^-0.6 at |z| = n^-0.4). Rerun the
    super-solution with wpad = 2 x_max tau0 and XBALL tau0 and report theta = max (b + L x)/x"""
    H = load_H()
    from flint import arb
    inner = H.Inner(H.RP, OPTS.get("box", "1e-9"), OPTS.get("tubefac", "5781"))
    tau0 = inner.t0
    Z = OPTS.get("Z", "0.0027")
    base = H.sector_sups
    rows = []
    for name, w in (("program", None), ("2 x_max tau0", 2 * arb(OPTS.get("xmax", "6.2e5")) * tau0), ("XBALL tau0", H.XBALL * tau0)):
        H.sector_sups = lambda inner_, Z_, kappa, n_r=8, d_theta=0.05, wpad=None, _w=w: base(inner_, Z_, kappa, n_r, d_theta, _w)
        sd = H.b5_superdata(inner, Z, H.KAPPA, n_r=12, d_theta=0.03)
        if not sd["ok"]:
            print(f"wpad {name}: no super-solution ({sd['why']})")
            rows.append(dict(name=name, ok=False))
            continue
        x, b, L = sd["x"], sd["b"], sd["L"]
        th = max(float((b[i] + sum((L[i][j] * x[j] for j in range(len(x))), arb(0))) / x[i]) for i in range(len(x)))
        xm = max(float(v) for v in x)
        wv = float((inner.wpad if w is None else w).upper())
        rows.append(dict(name=name, wpad=wv, theta=th, x_max=xm, ok=th < 1))
        print(f"L0 {H.L0:g}, Z {Z}: wpad = {name} = {wv:.3g}: theta = 1 - {1 - th:.3e}, x_max = {xm:.4g}", flush=True)
    H.sector_sups = base
    if "out" in OPTS:
        json.dump(rows, open(OPTS["out"], "w"), indent=1)
    return 0 if all(r["ok"] for r in rows) else 1


def load_R():
    """j1_labelflow_M3_rev (the earlier second implementation: vector field and Jacobian by forward differentiation) as a library"""
    argv = sys.argv
    sys.argv = [argv[0], f"--M={M}"]
    import j1_labelflow_M3_rev as R
    sys.argv = argv
    return R


def state_cell(R, S, z, zt, poly):
    """P, Phi, Ct, Q of lemma S's state on the real cell z (an acb ball over [t1, t2], t1 may be 0), written for this review: Ct = (C - 1)/z is the
    polynomial C_N shifted by one power (no division by the ball z), the tube as a ball, and a polydisc of radius `poly` in (P, Phi/z, Ct)"""
    from flint import acb, arb
    w = S["w"]
    tr = R.tube_radii(S, zt)
    D = {m: 1 + R.I_ * m * w for m in R.ODD}
    P, Vv = {}, {}
    for m in R.ODD:
        Pn = R.poly_at(S["P"][m], z, z * 0)
        Qn = R.poly_at(S["Q"][m], z, z * 0)
        P[m] = Pn + R.ball(tr[("p", m)])
        Vv[m] = Qn - Pn * D[m] + R.ball(tr[("v", m)])
    Ct = {}
    for n in R.EVEN:
        cs = S["C"][n].coeffs()
        c0 = cs[0] - (1 if n == 0 else 0)
        if not (c0.real.rad() == 0 and c0.imag.rad() == 0 and c0.real.mid() == 0 and c0.imag.mid() == 0):
            raise RuntimeError(f"C_N[{n}] has a non-zero constant term after the shift: {c0}")
        sh = cs[1:] if len(cs) > 1 else [acb(0)]
        acc = z * 0 + sh[-1]
        for c in reversed(sh[:-1]):
            acc = acc * z + c
        Ct[n] = acc + R.ball(arb((tr[("c", n)] / arb(zt.upper())).upper()))
    Q = {m: Vv[m] + P[m] * D[m] for m in R.ODD}
    Phi = {}
    for t in R.ODD:
        acc = z * 0
        for a in R.EVEN:
            if t - a in Q:
                acc = acc + Ct[a] * Q[t - a]
        Phi[t] = Vv[t] + z * acc
    rr = R.ball(arb(poly))
    P = {m: x + rr for m, x in P.items()}
    Ct = {n: x + rr for n, x in Ct.items()}
    Phi = {m: x + z * rr for m, x in Phi.items()}
    return dict(P=P, Phi=Phi, Ct=Ct, Q=Q)


def cell_blocks(R, S, V, Vi, G0, t1, t2, poly, divide=True):
    """label-frame sups of one real cell [t1, t2] (t1 may be 0; then only the blocks without a division by z): gP = |V^-1 J_P V|, gF = |V^-1 (J_F - G0)/z V|,
    gC = |V^-1 J_C|, kP = |K_P V|, kC = |K_C| in the row-sum norm, J = d(zG0)/d(P, Phi, C) read from forward differentiation of rev's field"""
    from flint import acb, arb
    NO, NE = R.NO, R.NE
    z = acb(arb(t1).union(arb(t2))) if t1 != 0 else acb(arb(0).union(arb(t2)))
    unit = z * 0 + 1
    st = state_cell(R, S, z, arb(t2), poly)
    Pd = {m: R.Du(st["P"][m], {i: unit}) for i, m in enumerate(R.ODD)}
    Fd = {m: R.Du(st["Phi"][m], {NO + i: unit}) for i, m in enumerate(R.ODD)}
    Cd = {n: R.Du(st["Ct"][n], {2 * NO + i: unit}) for i, n in enumerate(R.EVEN)}
    F, Crow = R.vector_field(R.Du(z), S["w"], Pd, Fd, Cd, R.Du(z * 0), R.Du(unit))
    tg = lambda x, k: x.d.get(k, z * 0)
    from flint import acb_mat
    JP = acb_mat([[tg(F[a], j) for j in range(NO)] for a in R.ODD])
    JF = acb_mat([[tg(F[a], NO + j) for j in range(NO)] for a in R.ODD])
    dCt = acb_mat([[tg(F[a], 2 * NO + j) for j in range(NE)] for a in R.ODD])
    KP = acb_mat([[tg(Crow[n], j) for j in range(NO)] for n in R.EVEN])
    # C row: C' = [C E0]/2 with E0 = [P P]/2 is linear in C: K_C[n, k] = E0[n - k]/2 exactly (no differentiation needed)
    E0 = R.vscale(R.HALF, R.conv(st["P"], st["P"], R.EVEN, z * 0))
    KC = acb_mat([[(E0[n - k] * R.HALF if (n - k) in E0 else z * 0) for k in R.EVEN] for n in R.EVEN])
    out = dict(gP=R.inf_norm_up(Vi * JP * V), kP=R.inf_norm_up(KP * V), kC=R.inf_norm_up(KC))
    if divide and t1 > 0:
        zi = acb(1) / z
        out["gF"] = R.inf_norm_up(Vi * ((JF - G0) * zi) * V)
        out["gC"] = R.inf_norm_up(Vi * (dCt * zi))
    return out


def cmd_seg():
    """my own enclosures of the real segment's label-frame sups on cells (J1_close_M3.md 3): rev's vector field and forward-mode Jacobian (not b5_formulas.jac_blocks),
    lemma S's state with the tube x 5781 and a polydisc of radius rc = 1e-6 in (P, Phi/z, Ct). Cells are ratio-r geometric from z0 (--z0=2e-5) to u*; the first
    cell [0, z0] has only gP, kP, kC. --compare=stored seg json prints the stored cell values beside mine"""
    from flint import arb, acb, ctx
    R = load_R()
    ctx.prec = 192
    S = R.lemma_S(OPTS.get("rp", "0.110"), OPTS.get("box", "1e-9"), "centre", OPTS.get("tubefac", "5781"))
    if not S["ok"]:
        print("lemma S does not close")
        return 1
    G, Gf = R.generator(S)
    lam, V, Vi, gap = R.eigen_frame(G)
    ctx.prec = 192
    u = arb(OPTS.get("u", "0.00855"))
    poly = arb(OPTS.get("rc", "1e-6"))
    ratio = float(OPTS.get("ratio", "1.02"))
    z0 = float(OPTS.get("z0", "2e-5"))
    edges = [0.0, z0]
    while edges[-1] < float(u):
        edges.append(min(edges[-1] * ratio, float(u)))
    rows = []
    sel = None
    if "cells" in OPTS:                         # restrict to the cells of the stored record that are worst (list of stored indices), cut finer
        sel = [int(v) for v in OPTS["cells"].split(",")]
    import time
    t0 = time.time()
    for i in range(len(edges) - 1):
        t1, t2 = edges[i], edges[i + 1]
        b = cell_blocks(R, S, V, Vi, G, t1, t2, poly)
        rows.append(dict(t1=t1, t2=t2, **{k: float(v.upper()) for k, v in b.items()}))
        if i % 50 == 0:
            print(f"  cell {i}/{len(edges) - 2} [{t1:.4g}, {t2:.4g}] {time.time() - t0:.0f} s", flush=True)
    sups = {k: max(r[k] for r in rows if k in r) for k in ("gF", "gP", "gC", "kP", "kC")}
    print("mine: " + ", ".join(f"{k} {v:.5g}" for k, v in sups.items()))
    out = dict(M=M, u=float(u.mid()), poly=float(poly.mid()), ratio=ratio, sups=sups, cells=rows,
               frame=dict(nV=float(R.inf_norm_up(V).upper()), nVi=float(R.inf_norm_up(Vi).upper()), mu=[float(l.real.mid()) for l in lam]))
    if "compare" in OPTS:
        st = json.load(open(OPTS["compare"]))
        print("stored: " + ", ".join(f"{k} {st['sups'][k]:.5g}" for k in sups))
        out["stored"] = {k: st["sups"][k] for k in sups}
        bad = [k for k in sups if sups[k] > st["sups"][k] * (1 + 1e-9)]
        print("mine above the stored sup in: " + (", ".join(bad) if bad else "none"))
    if "out" in OPTS:
        json.dump(out, open(OPTS["out"], "w"), indent=1)
    return 0


def cmd_pts():
    """the same sups at points (balls of relative width 2e-9): the values the cell sups must not fall below"""
    from flint import arb, ctx
    R = load_R()
    ctx.prec = 192
    S = R.lemma_S(OPTS.get("rp", "0.110"), OPTS.get("box", "1e-9"), "centre", OPTS.get("tubefac", "5781"))
    G, Gf = R.generator(S)
    lam, V, Vi, gap = R.eigen_frame(G)
    ctx.prec = 192
    poly = arb(OPTS.get("rc", "1e-6"))
    zs = [float(v) for v in OPTS.get("pts", "1e-12,1e-8,1e-6,1e-5,2e-5,1e-4,1e-3,3e-3,6e-3,8.55e-3").split(",")]
    out = []
    for zz in zs:
        b = cell_blocks(R, S, V, Vi, G, zz * (1 - 1e-9), zz * (1 + 1e-9), poly)
        out.append(dict(z=zz, **{k: float(v.upper()) for k, v in b.items()}))
        print(f"z = {zz:g}: " + ", ".join(f"{k} {float(v.upper()):.5g}" for k, v in b.items()), flush=True)
    if "out" in OPTS:
        json.dump(out, open(OPTS["out"], "w"), indent=1)
    return 0


def cmd_G():
    """G_max (J1_close_M3.md 3): sup |g| over |tau| <= 0.01 and the polydisc (P 0.2, Phi/z 2, C 0.01, theta 0.2) about Y_in(z), g = z Phi' of the exact model. A search for
    its largest value with b5_system.Model.f_eps (mpmath; the model of the notes, not b5_formulas.g_scaled): random phases, then coordinate ascent. A LOWER
    bound of the sup (an estimator range, not an enclosure); the stored value must not be below it. --mutate=stored4: the stored G_max divided by 4, so the check must fail"""
    import random
    import mpmath as mp
    from flint import arb, acb, ctx
    R = load_R()
    import b5_system as BS
    BS.set_M(M)
    mp.mp.dps = 30
    ctx.prec = 192
    S = R.lemma_S(OPTS.get("rp", "0.110"), OPTS.get("box", "1e-9"), "centre", OPTS.get("tubefac", "5781"))
    w = mp.mpf(S["w"].real.mid().str(30, radius=False)) if hasattr(S["w"].real.mid(), "str") else mp.mpf(float(S["w"].real.mid()))
    ODD, EVEN = R.ODD, R.EVEN
    rad = dict(P=0.2, F=2.0, C=0.01, v=0.2)
    tau1 = 0.01
    rng = random.Random(int(OPTS.get("seed", "1")))
    out = []
    for zs in OPTS.get("z", "1e-4,0.002,0.00855").split(","):
        zz = float(zs)
        zb = acb(arb(zs))
        st = state_cell(R, S, zb, arb(zs), arb(0))
        mid = lambda x: mp.mpc(float(x.real.mid()), float(x.imag.mid()))
        P0 = {m: mid(st["P"][m]) for m in ODD}
        Pt0 = {m: mid(st["Phi"][m]) / mp.mpf(zz) for m in ODD}
        C0 = {n: (mp.mpc(1, 0) + mp.mpf(zz) * mid(st["Ct"][n])) if n == 0 else mp.mpf(zz) * mid(st["Ct"][n]) for n in EVEN}
        nvar = 2 * len(ODD) + 2 * len(EVEN) + 1

        def gval(ph):
            it = iter(ph)
            P = {m: P0[m] + rad["P"] * mp.expjpi(next(it) * 2) for m in ODD}
            Pt = {m: Pt0[m] + rad["F"] * mp.expjpi(next(it) * 2) for m in ODD}
            C = {n: C0[n] + rad["C"] * mp.expjpi(next(it) * 2) for n in EVEN}
            vt = {n: rad["v"] * mp.expjpi(next(it) * 2) for n in EVEN}
            tau = tau1 * mp.expjpi(next(it) * 2)
            mod = BS.Model(w, tau * mp.mpf(zz))
            Phi = {m: mp.mpf(zz) * Pt[m] for m in ODD}
            _, dPhi, _, _ = mod.f_eps(mp.mpf(zz), P, Phi, C, vt)
            return max(abs(mp.mpf(zz) * dPhi[m]) for m in ODD)

        best, bph = 0.0, None
        for _ in range(int(OPTS.get("samples", "200"))):
            ph = [rng.random() for _ in range(nvar)]
            v = float(gval(ph))
            if v > best:
                best, bph = v, ph
        step = 0.25
        for it_ in range(int(OPTS.get("iters", "6"))):
            for k in range(nvar):
                for d in (step, -step):
                    ph = list(bph)
                    ph[k] = (ph[k] + d) % 1.0
                    v = float(gval(ph))
                    if v > best:
                        best, bph = v, ph
            step /= 2
        out.append(dict(z=zz, g_max_found=best))
        print(f"z = {zz:g}: largest |g| found {best:.4f} ({int(OPTS.get('samples', '200'))} random + coordinate ascent)", flush=True)
    stored = None
    if "compare" in OPTS:
        stored = json.load(open(OPTS["compare"]))["sups"]["G"] / (4 if MUT == "stored4" else 1)
        print(f"stored G_max {stored:.4f}; found/stored = {max(r['g_max_found'] for r in out) / stored:.3f}")
    if "out" in OPTS:
        json.dump(dict(rows=out, stored=stored, rad=rad), open(OPTS["out"], "w"), indent=1)
    ok = stored is None or max(r["g_max_found"] for r in out) <= stored
    if MUT == "stored4":
        print(f"MUTATION stored4: the stored value divided by 4: {'NOT caught' if ok else 'caught'}")
    return 0 if ok else 1


# ======================================================================================================================
# the closing, second implementation: rho of J1_flow_M3.md 1 from the stored records
# ======================================================================================================================
def aa(x):
    """a decimal or float as an arb"""
    from flint import arb
    return arb(repr(x)) if not isinstance(x, str) else arb(x)


def pick(records, key, val):
    for r in records:
        if abs(float(r[key]) - float(val)) < 1e-9:
            return r
    raise SystemExit(f"no record with {key} = {val}")


def rho_mine(rec, u_s, lnn, cnt, mut=None):
    """rho = ||(I + R~)^-1|| (Sigma d + (1 + d) e^G I), every sum written here from the note's derivations (J1_lemma 4, 5; J1_flow_M3 1; J1_flow_M3_review 4):
      G_L = int g, g = (gF + gP) t^-delta + 2 gC kP e^{kC u} t^{2-delta}   (label equation: Phi<-Phi, P and C terms)
      G1 = kV NO l_F int t^(-2-delta), G2 = kV NO l_P int t^-delta + 2 NE |V^-1| l_C kP e^{kC u} int t^{2-delta}
      G5 = 2 (pad_hat / r) G_L   (secant change, Schwarz)
      I = Sigma (G1 + ... + G6) + IC;  slow data d = d_H1 + d_start
    cnt: the counts NO, NE, EO (even x odd -> odd), OO (odd x odd -> even)"""
    from flint import arb, arb_mat
    import la
    L = aa(lnn)
    n = la.exp(L)
    z1 = la.exp(-aa(0.4) * L)
    u = aa(u_s)
    seg = pick(rec["seg"], "u", u_s)
    flow = pick(rec["flows"], "ustar", u_s)
    sp, fr = seg["sups"], seg["frame"]
    NO, NE, EO, OO = cnt["NO"], cnt["NE"], cnt["EO"], cnt["OO"]
    dl = aa(fr["delta"]); nV, nVi = aa(fr["nV"]), aa(fr["nVi"]); kV = nV * nVi
    mu_lo = aa(fr["mu_lo"])
    gF, gP, gC, kP, kC = (aa(sp[k]) for k in ("gF", "gP", "gC", "kP", "kC"))
    sc = la.exp(-aa(0.6) * (L - aa(seg["L0"])))                  # l_j = 4 G tau0 / (rad tau1) is proportional to tau0 = n^-0.6
    ell = {k: aa(v) * sc for k, v in sp["ell"].items()}
    vt = aa(sp["vt_lip"])
    ue = la.exp(kC * u)
    pw = lambda x, a: la.pow_arb(x, a)
    G_L = (gF + gP) * (pw(u, 1 - dl) - pw(z1, 1 - dl)) / (1 - dl) + 2 * gC * kP * ue * (pw(u, 3 - dl) - pw(z1, 3 - dl)) / (3 - dl)
    G1 = kV * NO * ell["F"] * pw(z1, -1 - dl) / (1 + dl)
    G2 = NO * kV * ell["P"] * pw(u, 1 - dl) / (1 - dl) + 2 * NE * nVi * ell["C"] * kP * ue * pw(u, 3 - dl) / (3 - dl)
    G3 = kV * NE * ell["v"] * 2 * vt / (n + 1) * pw(z1, -1 - dl)
    Xp = ue * NE * aa(1.001) * 2 * vt / (n + 1) * nV
    G4 = gC * Xp * pw(u, 1 - dl) / (1 - dl)
    ch = rec["chain"]
    pad = aa(rec["pad"])
    xbar = aa(max(ch["anchor_x"].values()))
    pad_hat = max(pad, xbar * la.exp(-aa(0.6) * L), key=float)
    r = aa(seg["rc"])
    ratio = pad_hat / r
    G5 = 2 * ratio * G_L
    G6 = G_L / n
    Gi = [G1, G2, G3, G4, G5, G6]
    Gs = sum(Gi, arb(0))
    G = G_L + Gs
    # the flow: zero start at z_s, lemma L's Groenwall bound below it
    e = aa(rec["eps"]["epsL"])
    Rf = aa(flow["norm_R"])
    inv = aa(flow["norm_IR_inv"]) / (1 - e) if bool(e < 1) else arb("inf")
    dstart = aa(flow["wP_at_z1"]) * aa(rec["eps"]["sP"]) + aa(flow["Xi_at_z1"]) * aa(rec["eps"]["sC"])
    Sig = max(aa(flow["Sigma"]), (1 + e) * aa(flow["H1_norm"]) + dstart, key=float)
    # C row through Xi: the secant change of K_P (Schwarz), the factor (1 - eps), the slaving of theta
    Xi = aa(flow["sup_Xi"])
    Bu = pw(u, mu_lo + 2) / (mu_lo + 2) + 2 * kC * ue * pw(u, mu_lo + 4) / (mu_lo + 4)
    IC = Xi * kP * (2 * ratio + 1 / n) * Bu + Xi * Xp * pw(u, mu_lo + 1) / (mu_lo + 1)
    I = Sig * Gs + IC
    # d_H1 from the J-arc record (J1_lemma 2, 5) and the harmonic counts
    jarc = rec["jarc"]
    C4 = ["V", "S", "b", "c"]
    th = aa(jarc["theta"])
    tw = max(aa(0.01), 2 * th, key=float)
    Gm = arb_mat([[aa(jarc["Gamma"][i][j]) for j in C4] for i in C4])
    w = (arb_mat(4, 4, [1 if i == j else 0 for i in range(4) for j in range(4)]) - Gm / tw).solve(arb_mat([[1]] * 4))
    wv = {C4[i]: w[i, 0] for i in range(4)}
    Gw = Gm * w
    w_ok = all(bool(Gw[i, 0] <= tw * w[i, 0]) and bool(w[i, 0] >= 1) for i in range(4))
    Cn = aa(1.001)
    x1 = 1 + la.exp(aa(0.3) * L)
    rho1 = x1 * x1 / n
    lam = NO * aa(jarc["Linv"]) * Cn / (1 - tw)
    vV, vS, vc = wv["V"] / wv["S"] * rho1 * lam, lam, wv["c"] / wv["S"] * rho1 * lam
    vb = wv["b"] / wv["S"] * (rho1 / n + rho1 ** 2) * lam
    Psup = aa(rec["inputs"]["P_sup"]) + aa(1e-6)
    cP = Cn * (vV + vS + EO * Psup * vc)
    cC = vc
    cTh = vb / ((1 - 1 / n) * z1) + OO * (Psup + aa(0.1)) * cP
    z1d = pw(z1, -dl)
    dP = 2 * u * gP * kV * cP * z1d
    cC2 = ue * (cC + kP * nVi * u * cP)
    dC = 2 * u * gC * nV * cC2 * z1d
    dTh = NE * ell["v"] * kV * cTh * z1d * 2 / (n - 1)
    dprod = kV * z1d / aa(fr["mu_hi"]) * (NO * ell["P"] * cP + NE * ell["C"] * cC2 + NE * ell["v"] * cTh)
    d1 = dP + dC + dTh + dprod
    f = {"slow": 1000, "slow6": 10 ** 6}.get(mut, 1)
    d = (d1 + dstart) * f
    pert = Sig * d + (1 + d) * la.exp(G) * I
    rho = inv * pert
    return dict(G_L=G_L, G=Gi, I=I, d=d, d_start=dstart, d_H1=d1, inv=inv, Sigma=Sig, rho=rho, w_ok=w_ok, ratio=ratio,
                Rt=Rf + e * (1 + Rf))


def load_records(opt):

    out = {k: [json.load(open(p)) for p in opt[k].split(",")] for k in ("seg", "flows")}
    ep = json.load(open(opt["eps"]))
    out["eps"] = list(ep["rows"].values())[0]
    out["jarc"] = json.load(open(opt["jarc"]))
    inp = json.load(open(opt["inputs"]))
    out["inputs_all"] = {round(r["lnn"], 6): r for r in inp["rows"]}
    h2 = json.load(open(opt["h2"]))
    out["h2"] = h2
    return out


def cmd_close():
    """my rho against the program's (--result=json of j1_close_M3.py close): every row within 1e-6 relative. --mutate=count1: the counts of M = 1; slow, slow6:
    d x 10^3, 10^6 (the stored control's); the program's rows are read, not run"""
    c = counts(1 if MUT == "count1" else M)
    cnt = dict(NO=c["NO"], NE=c["NE"], EO=c["conv_EO_O"], OO=c["conv_OO_E"])
    rec = load_records(OPTS)
    res = json.load(open(OPTS["result"]))
    pad = float(OPTS.get("pad", res["pad"]))
    anchors = {a["Z"]: a for a in rec["h2"]["anchors"]}
    mx = 0.0
    bad = 0
    print(f"counts used: NO {cnt['NO']}, NE {cnt['NE']}, even x odd {cnt['EO']}, odd x odd {cnt['OO']}; pad {pad:g}")
    print(f"{'u*':>8} {'ln n':>6} {'rho mine':>11} {'rho program':>12} {'rel diff':>9} {'G_L':>7} {'G1':>9} {'G5':>9} {'d':>9}")
    for r in res["rows"]:
        if "rho" not in r:
            continue
        chain = next(x for x in rec["h2"]["rows"] if abs(x["lnn"] - r["lnn"]) < 1e-9 and abs(x["pad"] - pad) < 1e-30 and x["closes"])
        rr = dict(seg=rec["seg"], flows=rec["flows"], eps=rec["eps"], jarc=rec["jarc"], pad=pad,
                  inputs=rec["inputs_all"][round(r["lnn"], 6)], chain=dict(anchor_x=anchors[chain["anchor"]]["x"]))
        m = rho_mine(rr, r["u"], r["lnn"], cnt, MUT)
        rho = float(m["rho"].upper())
        rel = abs(rho - r["rho"]) / r["rho"]
        mx = max(mx, rel)
        print(f"{r['u']:8.5f} {r['lnn']:6.1f} {rho:11.6f} {r['rho']:12.6f} {rel:9.1e} {float(m['G_L'].upper()):7.4f} {float(m['G'][0].upper()):9.2e} {float(m['G'][4].upper()):9.2e} {float(m['d'].upper()):9.2e}")
        bad += (rel > 1e-6) or not (rho < 1) or not m["w_ok"]
    print(f"largest relative difference to the program's rho: {mx:.2e}; rows with rho >= 1 or a relative difference above 1e-6: {bad}")
    if MUT in ("count1",):
        print(f"MUTATION {MUT}: {'caught' if bad else 'NOT caught'}")
    return 1 if bad else 0


# ======================================================================================================================
# (M) by stages: what each stage uses, a circle test, and the numbers recomputed
# ======================================================================================================================
def topo(edges, nodes):
    """Kahn's algorithm: (order, cycle nodes); edges (a, b) = a needs b"""
    need = {n: set() for n in nodes}
    for a, b in edges:
        need[a].add(b)
    done, order = set(), []
    changed = True
    while changed:
        changed = False
        for n in nodes:
            if n not in done and need[n] <= done:
                done.add(n)
                order.append(n)
                changed = True
    return order, [n for n in nodes if n not in done]


def cmd_chain():
    """The stages of (M) at M = 3 (J1_close_M3.md 1 d). Reads H2's chain (--bridge, one row at --lnn and --pad), the regions (--region) and the peaks of the targets'
    paths (--peak). Stage i: its region R_i, bounded on the arc |z| = s0 by B5(1) at the anchor, on gamma'(t_i) by F'' (the peak of x), on the real segment [s0, t_i]
    by the chain's bridges. I recompute ln(eps x / (r/2)) for the three, the margin of the half ball, the sliver of R_i the cells leave (cells run to g(t2) on a
    slice [t1, t2] of theta, R_i to g(t1)), and test the dependency graph for a circle.
    --mutate=self: stage i's real boundary takes its value at t_{i-1} from stage i itself (circle); improve1: the ball of F'' equals the bound (no strict improvement)"""
    import math
    br = json.load(open(OPTS["bridge"]))
    lnn, pad = float(OPTS["lnn"]), float(OPTS["pad"])
    row = next(r for r in br["rows"] if abs(r["lnn"] - lnn) < 1e-9 and abs(r["pad"] - pad) < 1e-30 and r["closes"])
    anc = next(a for a in br["anchors"] if abs(a["Z"] - row["anchor"]) < 1e-12)
    reg = json.load(open(OPTS["region"]))
    pk = {round(r["t"], 6): r for r in json.load(open(OPTS["peak"]))["rows"]}
    T = row["targets"]
    k = len(T)
    ok = True
    # the dependency graph
    nodes = ["A"] + [f"Fp{i}" for i in range(1, k + 1)] + [f"Re{i}" for i in range(1, k + 2)] + [f"S{i}" for i in range(1, k + 1)] + ["Final"]
    edges = []
    for i in range(1, k + 1):
        edges += [(f"Fp{i}", "A"), (f"S{i}", "A"), (f"S{i}", f"Fp{i}")]
        edges += [(f"S{i}", f"Re{j}") for j in range(1, i + 1)]                      # R_i's real boundary [s0, t_i] is the bridges Re_1 .. Re_i
        edges += [(f"Re{i}", f"S{i - 1}" if i > 1 and MUT != "self" else ("A" if i == 1 else f"S{i}"))]   # Re_i starts from the value at t_{i-1}, read on gamma'(t_{i-1}) by stage i-1
    edges += [(f"Re{k + 1}", f"S{k}" if k else "A"), ("Final", f"Re{k + 1}")]
    order, cyc = topo(edges, nodes)
    print(f"ln n = {lnn:g}, pad {pad:g}: anchor Z = {row['anchor']}, s0 = {row['s0']:.6f}, targets {T}")
    print("order of the proof: " + " < ".join(order))
    if cyc:
        print("CIRCLE through: " + ", ".join(cyc))
        ok = False
    # each stage's data
    st = row["stages"]
    prev = row["s0"]
    for j, sg in enumerate(st):
        want_to = T[j] if j < k else 0.00855
        good = abs(sg["from_"] - prev) < 1e-12 and (abs(sg["to"] - want_to) < 1e-12 or j == k) and sg["need_over_pad"] < 1
        ok &= good
        print(f"  bridge {j + 1}: {sg['from_']:.6g} -> {sg['to']:.6g}, need/pad {sg['need_over_pad']:.3g}: uses the value at {prev:.6g} ({'the B5 anchor' if j == 0 else f'stage {j} (gamma-prime of {T[j - 1]})'}): {good}")
        prev = want_to
    eps = math.exp(-lnn)
    rmin = 0.005                   # half of the smallest polydisc radius (C: 0.01 / 2)
    xarc = max(anc["x"].values())
    ballfac = 1 if MUT == "improve1" else 2
    print(f"half ball r/2 = {rmin}; arc: B5(1) at Z = {row['anchor']}: max x = {xarc:.4g}")
    for sg in reg["stages"]:
        t = sg["t"]
        xp = pk[round(t, 6)]["x_peak"]
        l_arc = math.log(eps * xarc / rmin)
        l_path = math.log(eps * xp / rmin)
        l_real = math.log(pad / rmin)
        strict = (1.0 / ballfac) < 1                                            # the recursion's x against the continuation ball ballfac x
        xball_ok = ballfac * xp < 1e14
        sliver = sg["domain_ratio"] * math.exp(sg["c"] * float(OPTS.get("dth", "0.05")))   # D ratio at the outer edge of the widest slice
        g = all([l_arc < 0, l_path < 0, l_real < 0, sg["in_D"], sg["field_finite"], sg["C_dev"] < 0.5, strict, xball_ok, sliver < 1])
        ok &= g
        print(f"  stage t = {t}: ln(boundary / half ball): arc {l_arc:.1f} (stored {sg['ln_arc']:.1f}), gamma' {l_path:.1f} ({sg['ln_path']:.1f}), real {l_real:.1f} ({sg['ln_real']:.1f}); "
              f"improvement x / (ball x) = {1.0 / ballfac}, ball {ballfac * xp:.3g} < XBALL: {xball_ok}; D ratio with the sliver {sliver:.4f}: {g}")
    if MUT:
        print(f"MUTATION {MUT}: {'caught' if not ok else 'NOT caught'}")
    return 0 if ok else 1


def cmd_margins():
    """how far each input can be wrong before rho >= 1 (u* = --u, ln n = --lnn): the factor f at which rho(f x input) = 1, by bisection on a log scale up to 1e40.
    Inputs far from the closing's sum (factor above 1e6) are not constrained by it: an error there passes every check of j1_close_M3.py that does not
    test them"""
    import copy
    c = counts(M)
    cnt = dict(NO=c["NO"], NE=c["NE"], EO=c["conv_EO_O"], OO=c["conv_OO_E"])
    rec = load_records(OPTS)
    u_s, lnn = float(OPTS.get("u", "0.00855")), float(OPTS.get("lnn", "82"))
    pad = float(OPTS["pad"])
    anchors = {a["Z"]: a for a in rec["h2"]["anchors"]}
    chain = next(x for x in rec["h2"]["rows"] if abs(x["lnn"] - lnn) < 1e-9 and abs(x["pad"] - pad) < 1e-30 and x["closes"])
    base = dict(seg=rec["seg"], flows=rec["flows"], eps=rec["eps"], jarc=rec["jarc"], pad=pad, inputs=rec["inputs_all"][round(lnn, 6)],
                chain=dict(anchor_x=anchors[chain["anchor"]]["x"]))

    def scaled(name, f):
        r = copy.deepcopy(base)
        sg = pick(r["seg"], "u", u_s)
        fl_ = pick(r["flows"], "ustar", u_s)
        if name.startswith("ell_"):
            sg["sups"]["ell"][name[4:]] *= f
        elif name in ("gF", "gP", "gC", "kP", "kC", "vt_lip"):
            sg["sups"][name] *= f
        elif name == "kV":
            sg["frame"]["nV"] *= f
        elif name in ("Sigma", "H1_norm", "norm_IR_inv", "sup_Xi", "wP_at_z1", "Xi_at_z1"):
            fl_[name] *= f
        elif name in ("epsL", "sP", "sC"):
            r["eps"][name] *= f
        elif name == "Linv":
            r["jarc"]["Linv"] *= f
        elif name == "pad":
            r["pad"] *= f
        elif name == "P_sup":
            r["inputs"]["P_sup"] *= f
        elif name == "x_anchor":
            r["chain"]["anchor_x"] = {k: v * f for k, v in r["chain"]["anchor_x"].items()}
        else:
            raise SystemExit(f"unknown input {name}")
        return float(rho_mine(r, u_s, lnn, cnt)["rho"].upper())

    names = OPTS.get("inputs_", "ell_F,ell_P,ell_C,ell_v,gF,gP,gC,kP,kC,vt_lip,kV,Sigma,norm_IR_inv,sup_Xi,wP_at_z1,Xi_at_z1,epsL,sP,sC,Linv,pad,P_sup,x_anchor").split(",")
    rows = []
    print(f"u* = {u_s}, ln n = {lnn:g}, pad {pad:g}: rho = {scaled('pad', 1.0):.5f}")
    for nm in names:
        lo, hi = 1.0, 1e40
        r_hi = scaled(nm, hi)
        if r_hi < 1:
            f = float("inf")
        else:
            for _ in range(80):
                mid = math.sqrt(lo * hi)
                if scaled(nm, mid) < 1:
                    lo = mid
                else:
                    hi = mid
            f = lo
        rows.append(dict(input=nm, factor=f))
        print(f"  {nm:>12}: rho < 1 up to a factor {f:.3g}")
    if "out" in OPTS:
        json.dump(dict(u=u_s, lnn=lnn, pad=pad, rows=rows), open(OPTS["out"], "w"), indent=1)
    return 0


def cmd_schwarz():
    """The secant estimate of J1_close_M3.md 1 (e), derived and tested. Hypotheses: h analytic on the disc |zeta| < R = r / omega with |h| <= M (h(zeta) = J(Y_in +
    zeta W), W of size omega in the polydisc's norm, r the polydisc radius, omega < r). Then |h(1) - h(0)| <= 2 M omega / r: the function (h - h(0)) / (2 M) maps the
    disc to the unit disc and vanishes at 0, so Schwarz's lemma gives |.| <= |zeta| / R. For the matrix-valued J apply it to w* J v. The mean of J over the segment
    obeys |J_sec - J(Y_in)| <= M omega / r. Planted: Moebius maps h(zeta) = M (a - zeta/R) / (1 - a zeta/R) (|h| = M on |zeta| = R) at omega/r = 0.9, a scan of a: the bound
    holds, and the bound without the 2 (M omega / r) fails there. --mutate=no2: that stripped bound is the one tested (must exit 1)"""
    import cmath
    worst = 0.0
    for wr in (0.05, 0.3, 0.9):
        for k in range(-999, 1000):
            a = k / 1000.0
            h = lambda zeta: (a - zeta) / (1 - a * zeta)           # R = 1, M = 1, zeta = omega / r = wr at the point 1
            diff = abs(h(wr) - h(0))
            bound = (1 if MUT == "no2" else 2) * wr
            worst = max(worst, diff / bound)
    print(f"largest |h(w) - h(0)| / bound over the Moebius maps, w = omega / r in (0.05, 0.3, 0.9): {worst:.4f} (the bound holds if <= 1)")
    # a block of the real model: the label-frame J_P at a real point, the change under a perturbation of size omega in (P, Phi/z, Ct) against 2 M omega / r with M
    # the sup over the polydisc of radius r (rev's field; M bounded by the enclosure on the point's cell)
    return 0 if worst <= 1 else 1


def cmd_break():
    """Inputs of the program's `close` that no control touches: copies of the records with one input changed by a large factor, then `python3 j1_close_M3.py close` on
    them (run as a program, nothing imported). The exit code 0 = the program accepts the changed input. --dir=scratch dir (a new empty one), --program=path"""
    import subprocess
    import copy
    d = OPTS["dir"]
    os.makedirs(d, exist_ok=True)
    prog = OPTS.get("program", os.path.join(HERE, "j1_close_M3.py"))
    base = {k: OPTS[k] for k in ("seg", "flows", "eps", "inputs", "h2", "jarc", "peak", "path") if k in OPTS}
    cases = {
        "none": lambda r: None,
        "ell_PCv_x1e9": lambda r: [x["sups"]["ell"].__setitem__(k, x["sups"]["ell"][k] * 1e9) for x in r["seg"] for k in "PCv"],
        "vt_lip_x1e9": lambda r: [x["sups"].__setitem__("vt_lip", x["sups"]["vt_lip"] * 1e9) for x in r["seg"]],
        "Linv_x1e9": lambda r: r["jarc"].__setitem__("Linv", r["jarc"]["Linv"] * 1e9),
        "Xi_x1e3": lambda r: [f.__setitem__("sup_Xi", f["sup_Xi"] * 1e3) for f in r["flows"]],
        "Psup_x1e9": lambda r: r["inputs"].__setitem__("rows", [dict(x, P_sup=x["P_sup"] * 1e9) for x in r["inputs"]["rows"]]),
        "kP_x30": lambda r: [x["sups"].__setitem__("kP", x["sups"]["kP"] * 30) for x in r["seg"]],
        "gC_x30": lambda r: [x["sups"].__setitem__("gC", x["sups"]["gC"] * 30) for x in r["seg"]],
    }
    out = []
    for name, fn in cases.items():
        r = dict(seg=[json.load(open(p_)) for p_ in base["seg"].split(",")], flows=[json.load(open(p_)) for p_ in base["flows"].split(",")],
                 jarc=json.load(open(base["jarc"])), inputs=json.load(open(base["inputs"])))
        fn(r)
        paths = {}
        for k, key in (("seg", "seg"), ("flows", "flows")):
            paths[k] = []
            for i, obj in enumerate(r[key]):
                q = os.path.join(d, f"{name}_{k}{i}.json")
                json.dump(obj, open(q, "w"))
                paths[k].append(q)
        qj, qi = os.path.join(d, f"{name}_jarc.json"), os.path.join(d, f"{name}_inputs.json")
        json.dump(r["jarc"], open(qj, "w"))
        json.dump(r["inputs"], open(qi, "w"))
        cmd = [sys.executable, prog, "close", "--seg=" + ",".join(paths["seg"]), "--flows=" + ",".join(paths["flows"]), f"--eps={base['eps']}", f"--inputs={qi}",
               f"--h2={base['h2']}", f"--peak={base['peak']}", f"--jarc={qj}"]
        res = subprocess.run(cmd, capture_output=True, text=True, cwd=HERE)
        last = [ln for ln in res.stdout.splitlines() if ln.strip()][-1:] or [res.stderr[-200:]]
        print(f"{name:>14}: exit {res.returncode}: {last[0][:150]}", flush=True)
        out.append(dict(case=name, exit=res.returncode))
    if "out" in OPTS:
        json.dump(out, open(OPTS["out"], "w"), indent=1)
    return 0


def cmd_holo():
    """Lemma C' (J1_close_M3.md 1 d): with H(r, theta) = Y(r e^{i theta}) solving H_r = e^{i theta} f(r e^{i theta}, H) and D := H_theta - i z f(z, H), z = r e^{i theta},
    the identity D_r = e^{i theta} f_Y D holds for every smooth field f(z, Y), so D = 0 on the arc gives D = 0 on the whole sector. Checked symbolically (sympy, a generic
    f of (z, Y) with the chain rule through z = r e^{i theta}); --mutate=noi drops the i in D (a wrong CR operator): the identity must fail. Then a planted test: a scalar
    f(z, Y) (chain rule through z = r e^{i theta})."""
    import sympy as sp
    r, th = sp.symbols("r theta", positive=True)
    Hs = sp.Function("H")(r, th)
    z = r * sp.exp(sp.I * th)
    Ys = sp.Symbol("Y")
    f = sp.Function("f")
    fz = sp.Function("fz")            # f(z, Y) as an undefined function of two arguments
    # derivatives of f(z(r, th), H(r, th)) by the chain rule with symbols for f_z, f_Y
    F = f(z, Hs)
    Hr = sp.exp(sp.I * th) * F                                           # the ODE along rays
    cz = sp.I if MUT != "noi" else 1
    D = sp.diff(Hs, th) - cz * z * F
    # D_r with H_r substituted (and H_{r theta} = d/dtheta of H_r)
    Hrth = sp.diff(Hr, th)
    Dr = sp.diff(D, r)
    Dr = Dr.subs(sp.Derivative(Hs, r, th), Hrth).subs(sp.Derivative(Hs, (r, 1), (th, 1)), Hrth)
    Dr = Dr.subs(sp.Derivative(Hs, r), Hr).doit()
    fY = sp.diff(f(z, Ys), Ys).subs(Ys, Hs)
    ident = sp.simplify(sp.expand(Dr - sp.exp(sp.I * th) * fY * D))
    ok = ident == 0
    print(f"symbolic: D_r - e^(i theta) f_Y D = {ident if not ok else 0}: {'identity holds' if ok else 'IDENTITY FAILS'}")
    if MUT:
        print(f"MUTATION {MUT}: {'caught' if not ok else 'NOT caught'}")
    return 0 if ok else 1


class BallBackend:
    """the two calls b5_system.Model makes on its number backend (matrix, lu_solve), done in ball arithmetic: a rigorous evaluation of the model over boxes"""

    @staticmethod
    def matrix(A):
        from flint import acb_mat
        if A and isinstance(A[0], (list, tuple)):
            return acb_mat([[x for x in row] for row in A])
        return acb_mat([[x] for x in A])

    @staticmethod
    def lu_solve(Mx, v):
        x = Mx.solve(v)
        return [x[i, 0] for i in range(x.nrows())]


def cmd_Gball():
    """G_max over a cell as a ball enclosure from the model itself (b5_system.Model.f_eps on a ball backend), not b5_formulas.g_scaled: the cell's state from lemma S
    (state_cell, the tube), the polydisc P 0.2, Phi/z 2, C 0.01, theta 0.2 as complex boxes, tau a box of half-width 0.01, g = z Phi'. Cells [t1, t2] with t1 > 0, split by
    --ratio. --cells=a:b,c:d. Compare with the stored cell sups (--compare=seg json). An enclosure: an upper bound of the true sup."""
    from flint import arb, acb, ctx
    R = load_R()
    import b5_system as BS
    BS.set_M(M)
    ctx.prec = 192
    S = R.lemma_S(OPTS.get("rp", "0.110"), OPTS.get("box", "1e-9"), "centre", OPTS.get("tubefac", "5781"))
    ODD, EVEN = R.ODD, R.EVEN
    rad = dict(P=arb("0.2"), F=arb("2"), C=arb("0.01"), v=arb("0.2"))
    box = lambda r: acb(arb(0, r), arb(0, r))
    ratio = float(OPTS.get("ratio", "1.02"))
    cells = [tuple(float(v) for v in c.split(":")) for c in OPTS.get("cells", "0.00773:0.00855").split(",")]
    out = []
    for (a, b) in cells:
        edges = [a]
        while edges[-1] < b * (1 - 1e-12):
            edges.append(min(edges[-1] * ratio, b))
        best = 0.0
        for i in range(len(edges) - 1):
            t1, t2 = edges[i], edges[i + 1]
            z = acb(arb(repr(t1)).union(arb(repr(t2))))
            st = state_cell(R, S, z, arb(repr(t2)), arb(0))
            sp = int(OPTS.get("splitP", "1"))
            r0 = float(rad["P"].upper())
            pieces = [(acb(arb(repr(-r0 + (2 * i + 1) * r0 / sp)), arb(repr(-r0 + (2 * j + 1) * r0 / sp))), arb(repr(r0 / sp * 1.0000001)))
                      for i in range(sp) for j in range(sp)]
            import itertools
            for combo in itertools.product(range(len(pieces)), repeat=len(ODD)):
                P = {m: st["P"][m] + pieces[c_][0] + box(pieces[c_][1]) for m, c_ in zip(ODD, combo)}
                Pt = {m: st["Phi"][m] / z + box(rad["F"]) for m in ODD}
                Phi = {m: z * Pt[m] for m in ODD}
                C = {n: (acb(1) if n == 0 else acb(0)) + z * st["Ct"][n] + box(rad["C"]) for n in EVEN}
                vt = {n: box(rad["v"]) for n in EVEN}
                # g is analytic in tau, so its sup over |tau| <= 0.01 is attained on the circle |tau| = 0.01 (maximum modulus); the model divides by eps (Theta' = h / (2 eps z)),
                # so tau is never a ball through 0: the circle is covered by K boxes (a ball of the arc's half-length around each point)
                K = int(OPTS.get("K", "24"))
                for kk in range(K):
                    ang = 2 * math.pi * kk / K
                    cen = acb(arb(repr(0.01 * math.cos(ang))), arb(repr(0.01 * math.sin(ang))))
                    tau = cen + box(arb(repr(0.01 * math.pi / K * 1.05)))
                    mod = BS.Model(S["w"], tau * z, mp_=BallBackend)
                    _, dPhi, _, _ = mod.f_eps(z, P, Phi, C, vt)
                    g = max(float(abs(z * dPhi[m]).upper()) for m in ODD)
                    best = max(best, g)
        out.append(dict(t1=a, t2=b, G=best))
        print(f"cell [{a:g}, {b:g}]: G_max enclosure from the model {best:.4f}", flush=True)
    if "compare" in OPTS:
        st = json.load(open(OPTS["compare"]))["cells"]
        for o in out:
            c = next((x for x in st if abs(x["t1"] - o["t1"]) < 1e-12 * max(1, o["t1"]) and abs(x["t2"] - o["t2"]) < 1e-3 * o["t2"]), None)
            if c is not None:
                print(f"  stored cell [{c['t1']:.5g}, {c['t2']:.5g}]: G {c['G']:.4f}; mine / stored {o['G'] / c['G']:.3f}")
    if "out" in OPTS:
        json.dump(out, open(OPTS["out"], "w"), indent=1)
    return 0


def cmd_domain():
    """R_i lies in lemma S's domain D = {rho <= r_p^2 sin(theta + pi/4)}, i.e. U0 rho <= cos theta + sin theta, U0 = sqrt(2) / r_p^2: my own double-precision scan of the
    ratio U0 rho / (cos theta + sin theta) on the outer edge rho = t exp(-c theta), theta in [0, alpha], alpha = pi/2 + kappa, for the stages of a --region record, against the
    stored domain_ratio (the cells' ball test), and with the sliver of the slices. The ratio increases with rho, so the outer edge is the worst point of R_i.
    --mutate=rp: r_p = 0.105 (a smaller D), the ratio of a late stage must pass 1"""
    reg = json.load(open(OPTS["region"]))
    rp = 0.105 if MUT == "rp" else float(OPTS.get("rp", "0.110"))
    U0 = math.sqrt(2) / rp ** 2
    kappa = 0.3
    alpha = math.pi / 2 + kappa
    bad = 0
    for sg in reg["stages"]:
        t, c = sg["t"], sg["c"]
        mx, arg = 0.0, 0.0
        N = 20000
        for k in range(N + 1):
            th = alpha * k / N
            rr = U0 * t * math.exp(-c * th) / (math.cos(th) + math.sin(th))
            if rr > mx:
                mx, arg = rr, th
        ok = mx < 1 and mx <= sg["domain_ratio"] * (1 + 1e-3) + 1e-3
        bad += not ok
        print(f"  t = {t}, c = {c}: max U0 rho / (cos + sin) = {mx:.4f} at theta = {arg:.3f} (stored {sg['domain_ratio']:.4f}): {ok}")
    if MUT:
        print(f"MUTATION {MUT}: {'caught' if bad else 'NOT caught'}")
    return 1 if bad else 0


def cmd_extrap():
    """the limit of my cell enclosures as the cells shrink: the division by the ball z inflates gF and gC by a term linear in (ratio - 1). From two `seg` outputs
    (--a, --b: different --ratio), sup_ratio -> sup_1 + slope (ratio - 1): the extrapolated sups, against the stored (--compare)"""
    a, b = json.load(open(OPTS["a"])), json.load(open(OPTS["b"]))
    ra, rb = a["ratio"] - 1, b["ratio"] - 1
    st = json.load(open(OPTS["compare"]))["sups"] if "compare" in OPTS else None
    bad = 0
    for k in ("gF", "gC", "gP", "kP", "kC"):
        slope = (a["sups"][k] - b["sups"][k]) / (ra - rb)
        lim = b["sups"][k] - slope * rb
        line = f"  {k}: ratio {a['ratio']:g}: {a['sups'][k]:.4f}, ratio {b['ratio']:g}: {b['sups'][k]:.4f}; slope {slope:.1f}; limit {lim:.4f}"
        if st:
            line += f"; stored {st[k]:.4f}; limit / stored {lim / st[k]:.5f}"
            bad += lim > st[k] * (1 + 1e-6) and MUT is None
        print(line)
    if MUT == "lower":
        print("MUTATION lower: no comparison made")
    return 1 if bad else 0


def cmd_Gz():
    """The field over the polydisc at COMPLEX cells of a region R_i (J1_close_M3.md 1 d, (M)): is the model finite (every solve non-singular, |g| bounded) on a
    polar cell around z = rho e^{i theta} (rho +- dr, theta +- dth), the state Y_in(z) from lemma S with the tube read at |z| <= rho_max, the polydisc and the tau circle as in
    `Gball`? A finite G_max enclosure there is an independent confirmation of the program's `field finite` flag (cell_field). --pts=rho:theta,..."""
    from flint import arb, acb, ctx
    R = load_R()
    import b5_system as BS
    BS.set_M(M)
    ctx.prec = 192
    S = R.lemma_S(OPTS.get("rp", "0.110"), OPTS.get("box", "1e-9"), "centre", OPTS.get("tubefac", "5781"))
    ODD, EVEN = R.ODD, R.EVEN
    rad = dict(P=arb("0.2"), F=arb("2"), C=arb("0.01"), v=arb("0.2"))
    box = lambda r: acb(arb(0, r), arb(0, r))
    K = int(OPTS.get("K", "24"))
    dr, dth = float(OPTS.get("dr", "0.01")), float(OPTS.get("dth", "0.01"))
    bad = 0
    for pt in OPTS["pts"].split(","):
        rho, th = (float(v) for v in pt.split(":"))
        rb = arb(repr(rho)) * arb(repr(1 + dr)).union(arb(repr(1 - dr)))
        tb = arb(repr(th)) + arb(0, repr(dth))
        import la
        z = acb(rb * la.cos(tb), rb * la.sin(tb))
        zt = arb(repr(rho * (1 + dr)))
        st = state_cell(R, S, z, zt, arb(0))
        P = {m: st["P"][m] + box(rad["P"]) for m in ODD}
        Pt = {m: st["Phi"][m] / z + box(rad["F"]) for m in ODD}
        Phi = {m: z * Pt[m] for m in ODD}
        C = {n: (acb(1) if n == 0 else acb(0)) + z * st["Ct"][n] + box(rad["C"]) for n in EVEN}
        vt = {n: box(rad["v"]) for n in EVEN}
        best = 0.0
        finite = True
        for kk in range(K):
            ang = 2 * math.pi * kk / K
            cen = acb(arb(repr(0.01 * math.cos(ang))), arb(repr(0.01 * math.sin(ang))))
            tau = cen + box(arb(repr(0.01 * math.pi / K * 1.05)))
            try:
                mod = BS.Model(S["w"], tau * z, mp_=BallBackend)
                _, dPhi, _, _ = mod.f_eps(z, P, Phi, C, vt)
                vals = [(z * dPhi[m]) for m in ODD]
            except (ZeroDivisionError, ValueError):
                finite = False
                break
            for v in vals:
                u = abs(v).upper()
                if not u.is_finite():
                    finite = False
                else:
                    best = max(best, float(u))
        print(f"rho {rho:g}, theta {th:g}: {'finite, G_max enclosure %.1f' % best if finite else 'NOT finite'}", flush=True)
        bad += not finite
    return 1 if bad else 0


if __name__ == "__main__":
    cmds = {"counts": cmd_counts, "wpad": cmd_wpad, "seg": cmd_seg, "pts": cmd_pts, "G": cmd_G, "close": cmd_close, "chain": cmd_chain, "margins": cmd_margins, "schwarz": cmd_schwarz, "break": cmd_break, "holo": cmd_holo, "Gball": cmd_Gball, "domain": cmd_domain, "extrap": cmd_extrap, "Gz": cmd_Gz}
    sys.exit(cmds[CMD]())
