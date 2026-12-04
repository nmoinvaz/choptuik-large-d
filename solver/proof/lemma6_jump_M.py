#!/usr/bin/env python3
"""Lemma 6a for M harmonics (proof/A_lemmas_M.md section 4): if every D-component of the jump vanishes at xi1,
    J_{D,mu}(xi1) = D+_mu(xi1) - conj(D+_{-mu}(xi1)) = 0   for mu = 1, 3, .., M,
then the whole jump vanishes, psi = y+ - y- = 0, i.e. every Stokes multiplier S_1, .., S_M is zero. Rigorous (arb),
given a box B1 that contains y+(xi1; x) for every x in the parameter box X.

psi = y+ - sigma(y+) on the real axis (sigma: mu -> -mu with complex conjugation). If all J_{D,mu}(xi1) = 0 then
psi(xi1) = (0, u), u = (psi_S, psi_C) in C^{(M+1) + (M+2)}.
1. Backward flow: the C^1 Lohner integrator of validated_int.py (unchanged), on lemma6_usys_M.SysXiM, along the real
   axis from xi1 to xi_a, from the hull of B1 and sigma(B1), with the identity as variational columns: B encloses
   D Phi(y) for every y in the hull (convex, so it contains the segment from y- to y+), and psi(xi_a) in B psi(xi1).
2. Coordinates at xi_a: p = D/xi, v = S/xi^2 - (1 + i mu w) D/xi, c = C; G = T_a B on the u-columns, split into the
   2M + 3 slow rows (p, c) and the M + 1 fast rows (v). G_slow is square, (2M+3) x (2M+3).
3. The flat estimate (lemma6_sector_M.py, part R) at Z = xi_a^2: with beta = v_psi(Z),
       rho_6a = Lambda/(1 - Lambda) max_mu w_{v,mu} sum_j |H_{mu j}| Z^(k_j - k) / w_j,   H = G_fast G_slow^-1,
   and rho_6a < 1 forces beta = 0, then psi = 0 on (0, Z], so y+ = y-.
What changes with M: only the dimensions. On the real axis the fast modes of every label decay alike, |xi^{-2 s_mu}| = 1.
What does not carry over: the number of conditions. One complex D-component suffices at M = 1; at M harmonics all
M + 1 complex D-components (the J_{D,mu}, mu > 0) are needed, because u must have as many entries as the slow rows
(--mutate=partial drops J_{D,3} and must fail).

Input (from the point certificate's box run, the analogue of lemma6_path_box_1e-9.json):
    --box=f.json with keys "M", "h", "xi1", "yX_xi1" (the nd = 2(M+1) + (M+2) state components at xi1 as [re, im]
    arb strings, in lateral_np's order [D_mu ascending, S_mu, C_nu]) and the box centre, explicit: the file's "x"
    (decimal strings) or --x=A,wf,.. (which also moves the lemma's centre x^ there), never the stored hier.py zero. A
    file with neither is refused, and so is a centre that is not the file's "p" (the point certificate's p^, which
    certify_M2.py export6a writes; certify_M.py's exports have "x" alone). The parameter box is x +- h (the axis-aligned
    hull of a tilted box is fine); lemma S and the flat estimate are proved over x^ +- hbox (--hbox, default 1e-6),
    x^ the stored zero or --x, which must contain it.
PILOT (NOT rigorous): --pilot=1e-10 builds B1 from a double-precision y+(xi1) at the hier.py zero (lateral_np's path:
    the ray arg xi = 3pi/8 from 0.085 to rho, the arc |xi| = rho to the real axis, then the real axis to xi1),
    inflated by the given radius. It measures the cost and rho_6a; it proves nothing.

    python3 lemma6_jump_M.py --M=3 --box=f.json [--x=A,wf,..] [--xia=0.067] [--rp=0.1] [--k=20] [--json=out.json]
                             [--check-centre]
    python3 lemma6_jump_M.py --centre-selftest       the centre guard on the stored box files, with its controls
        --check-centre stops after the centre guard (exit 0: accepted, 1: refused)
    python3 lemma6_jump_M.py --M=3 --pilot=1e-10 [--xi1=0.2] [--rho=0.2] [--save-B=b.json | --load-B=b.json]
        --save-B stores the backward enclosure B (and the final state box) and the Lohner order; --load-B reuses it, for
        the mutations that change only the post-processing (partial, coords), and refuses a B that records no order
    mutations: --mutate=swap    y- = conj(y+) without the reflection mu -> -mu: must fail
               --mutate=partial only J_{D,1} = 0 assumed (psi_{D,+-3} free): G_slow is not square, must fail
               --mutate=coords  (1 - i mu w) in the change of variables at xi_a: at M = 1 not caught (second order,
                                A_certify.md 11.6); reported
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import validated_int as VI  # noqa: E402
import la  # noqa: E402
import lemma6_common  # noqa: E402
lemma6_common.install()            # a-priori inflation with a common floor (see lemma6_common.py)
import lemma6_sector_M as L6SM  # noqa: E402
import lemma6_usys_M as UM  # noqa: E402
import fixed_point_M as FPM  # noqa: E402
from flint import arb, acb, acb_mat, ctx  # noqa: E402


def enc_arb(a):
    """a ball as [midpoint, radius] strings that reload to the same midpoint and a radius larger by about 1e-9"""
    n = int(ctx.prec * 0.302) + 10
    return [a.mid().str(n, radius=False, more=True), a.rad().str(25, radius=False, more=True)]


def enc(z):
    return [enc_arb(z.real), enc_arb(z.imag)]


def parse(p):
    """a stored complex ball: [[mid, rad], [mid, rad]], or the older arb short form, whose rounded midpoints widen it"""
    if isinstance(p[0], list):
        return acb(arb(*p[0]), arb(*p[1]))
    return acb(arb(p[0]), arb(p[1]))


def box_centre(d, x_opt):
    """the parameter box's centre as decimal strings: the box file's "x", else --x (x_opt, a list or None). It is never
    the stored zero: lemma 6a(5) once ran at x^ = FPM.ZEROS[5] because a file with only "p" fell back to it (#39). The two
    sources must agree, and the file's "p" (the point certificate's p^), if present, must equal the centre to every
    digit. Returns (centre, None) or (None, the reason for refusing)."""
    from decimal import Decimal
    same = lambda a, b: len(a) == len(b) and all(Decimal(str(u)) == Decimal(str(v)) for u, v in zip(a, b))  # noqa: E731
    fx, fp = d.get("x"), d.get("p")
    if fx is None and x_opt is None:
        return None, ("the box file has no centre \"x\" and --x is not given: the centre would fall back to the stored zero "
                      "(pass --x=<the file's p>)")
    if fx is not None and x_opt is not None and not same(fx, x_opt):
        return None, "the box file's \"x\" and --x differ"
    xs = list(fx if fx is not None else x_opt)
    if fp is not None and not same(xs, fp):
        return None, "the centre is not the box file's \"p\" (the point certificate's p^)"
    return xs, None


def centre_selftest():
    """the guard on the stored box files, each with its verdict: refused without a centre, accepted at p (given as --x) or
    with x = p, refused for a centre one digit off (--x, or the file's x) or for two centres that disagree"""
    D = os.path.join(HERE, "data")
    m5 = json.load(open(os.path.join(D, "A_M2_6a_M5_1e-10.json")))
    m3 = json.load(open(os.path.join(D, "A_M_6a_M3_1e-10_in.json")))
    m3p = {k: v for k, v in m3.items() if k != "x"}
    off = lambda xs: xs[:-1] + [xs[-1][:-1] + str((int(xs[-1][-1]) + 1) % 10)]  # noqa: E731
    cases = [("M = 5 export, no x, no --x (the I103 file)", m5, None, False),
             ("M = 5 export, --x = its p", m5, list(m5["p"]), True),
             ("M = 5 export, --x one digit off its p", m5, off(list(m5["p"])), False),
             ("M = 3 file with x = p", m3, None, True),
             ("M = 3 file with x = p, --x the same", m3, list(m3["x"]), True),
             ("M = 3 file with x = p, --x one digit off", m3, off(list(m3["x"])), False),
             ("M = 3 file without x, no --x", m3p, None, False),
             ("M = 3 file, x one digit off its p", dict(m3, x=off(list(m3["x"]))), None, False)]
    allok = True
    for name, d, xo, want in cases:
        xs, why = box_centre(d, xo)
        ok = (xs is not None) == want
        allok &= ok
        print(f"   {name}: {'accepted' if xs is not None else 'refused (' + why + ')'}; expected "
              f"{'accepted' if want else 'refused'}  {'OK' if ok else 'UNEXPECTED'}")
    print("CENTRE GUARD " + ("ALL AS EXPECTED" if allok else "SOME UNEXPECTED"))
    return allok


def sigma_index(M):
    odd, even = UM.harmonics(M)
    no = len(odd)
    idx = []
    for m in odd:
        idx.append(odd.index(-m))
    for m in odd:
        idx.append(no + odd.index(-m))
    for n in even:
        idx.append(2 * no + even.index(-n))
    return idx


def start_box(M, y, w_box, A_box, mutate=None):
    """hull of y and sigma(y), plus w and A"""
    sig = sigma_index(M)
    nd = len(sig)
    ys = [y[sig[i]].conjugate() for i in range(nd)]
    if mutate == "swap":
        ys = [y[i].conjugate() for i in range(nd)]
    return [y[i].union(ys[i]) for i in range(nd)] + [acb(w_box), acb(A_box)]


def lohner_order():
    """the Taylor order of the backward flow: LOHNER_ORDER from the environment, default 24"""
    return int(os.environ.get("LOHNER_ORDER", "24"))


def backward(M, H, xi1, xia, verbose=False):
    s = UM.SysXiM(M)
    n, m = s.n, s.nd
    c = [acb(z.mid()) for z in H]
    q = [H[i] - c[i] for i in range(n)]
    Q = acb_mat([[1 if i == j else 0 for j in range(n)] for i in range(n)])
    cV = acb_mat([[1 if i == j else 0 for j in range(m)] for i in range(n)])
    qV = acb_mat(n, m)
    lo = VI.Lohner(s, c, Q, q, lohner_order(), var=(cV, Q, qV))
    t0 = time.time()
    steps = lo.run(VI.Leg("real", xi1, xia), 1e-3, verbose)
    return lo.var_box(), lo.box(), steps, time.time() - t0


POST_PREC = 320     # the post-processing's precision (G = T_a B, G_slow^-1, H)


def load_B(path):
    """a stored backward enclosure (--save-B): (the file's dict, B as an acb_mat, the final state box), parsed at the
    current ctx.prec (main loads it at VI.PREC)"""
    with open(path) as fh:
        sb = json.load(fh)
    nd = len(sb["B"])
    V = acb_mat([[parse(sb["B"][i][j]) for j in range(nd)] for i in range(nd)])
    return sb, V, [parse(p) for p in sb["X"]]


def slow_fast(M, V, xia, w, mutate=None):
    """step 2 of the docstring: G = T_a B, and its u-columns split into G_slow (the slow rows p, c) and G_fast (the
    fast rows v), at the current ctx.prec (main uses POST_PREC). w enters only T's fast rows, so G_slow does not depend
    on it. V is backward()'s variational box (nd + 2 rows: the state, then w and A) or a reloaded B (nd rows); only its
    leading nd x nd block enters. Returns (G_slow, G_fast, ucols, slow_rows): ucols and slow_rows index the state
    [D_mu, S_mu, C_nu]"""
    odd, even = UM.harmonics(M)
    no, ne = len(odd), len(even)
    nd = 2 * no + ne
    xa = acb(arb(xia))
    I = acb(0, 1)
    T = acb_mat(nd, nd)
    for r, mu in enumerate(odd):
        sgn = -1 if mutate == "coords" else 1
        T[r, r] = 1 / xa
        T[no + r, no + r] = 1 / (xa * xa)
        T[no + r, r] = -(1 + sgn * I * mu * acb(w)) / xa
    for r in range(ne):
        T[2 * no + r, 2 * no + r] = acb(1)
    B = acb_mat([[V[i, j] for j in range(nd)] for i in range(nd)])
    G = T * B
    ucols = list(range(no, nd))
    if mutate == "partial":
        # only J_{D,+-1} = 0 assumed: psi_{D,mu}(xi1) with |mu| >= 3 is free and joins u
        ucols = [i for i, m in enumerate(odd) if abs(m) >= 3] + ucols
    slow_rows = list(range(no)) + list(range(2 * no, nd))
    fast_rows = list(range(no, 2 * no))
    Gs = acb_mat([[G[i, j] for j in ucols] for i in slow_rows])
    Gf = acb_mat([[G[i, j] for j in ucols] for i in fast_rows])
    return Gs, Gf, ucols, slow_rows


def pilot_start(M, xi1, rho):
    """NOT rigorous: y+(xi1) at the hier.py zero in double precision (lateral_np), as a list of complex.
    la flint mode (the default): det_ivp's DOP853 on Python floats, the same bits on every platform; numpy mode: scipy's, whose
    bits depend on the OpenBLAS kernel and the numpy SIMD level (#1164)"""
    sys.path.insert(0, os.path.join(HERE, "..", "inner_stokes"))
    import lateral_np as LNP
    import inner_np
    x = np.array([float(v) for v in FPM.ZEROS[M]])
    Fh = inner_np.Fh_from(x, M)
    w = LNP.W0 * x[1]
    r0 = 0.085
    phi0 = 3 * np.pi / 8
    segs = [("ray", phi0, r0, rho), ("arc", rho, phi0, 0.0)]
    if xi1 > rho:
        segs.append(("real", rho, xi1))
    if la.MODE == "flint":
        import det_ivp
        c, s = det_ivp.cis(phi0)
        Y0, jt, err = LNP.series_data(Fh, w, M, complex(r0 * c, r0 * s))
        return [complex(*v) for v in det_ivp.path(M, w, Y0, segs, rtol=1e-13, atol=1e-16)]
    Y0, jt, err = LNP.series_data(Fh, w, M, r0 * np.exp(1j * phi0))
    return list(LNP.NP(M, w).path(Y0, segs, rtol=1e-13, atol=1e-16))


def pilot_state(M, xi1, rho, rad):
    """pilot_start inflated by rad"""
    return [acb(arb(v.real, rad), arb(v.imag, rad)) for v in pilot_start(M, xi1, rho)]


def main():
    opts = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
    if "centre-selftest" in opts:
        return 0 if centre_selftest() else 1
    M = int(opts.get("M", "3"))
    xia = opts.get("xia", "0.067")
    mutate = opts.get("mutate")
    rp, k = opts.get("rp", "0.1"), int(opts.get("k", "20"))
    ctx.prec = 320
    from decimal import Decimal
    Z = str(Decimal(xia) ** 2)
    pilot = "pilot" in opts
    if "x" in opts:
        # another centre (decimal strings), e.g. the point certificate's p^, which is closer to the zero than the stored
        # double-precision zero; lemma S and the flat estimate are then over that centre +- hbox
        FPM.ZEROS[M] = opts["x"].split(",")
    if pilot:
        xi1 = opts.get("xi1", "0.2")
        rho = float(opts.get("rho", "0.2"))
        y = pilot_state(M, float(xi1), rho, float(opts["pilot"]))
        box = opts.get("hbox", "1e-6")
        print(f"PILOT (not rigorous): B1 = double-precision y+({xi1}) at the hier.py zero (path: ray 3pi/8 to {rho}, "
              f"arc, real axis to {xi1}) inflated by {opts['pilot']}; lemma S and the flat estimate over x^ +- {box}")
        xs = FPM.ZEROS[M]
        hpar = box
    else:
        with open(opts["box"]) as fh:
            d = json.load(fh)
        assert int(d.get("M", M)) == M, "box file is for another M"
        y = [parse(p) for p in d["yX_xi1"]]
        xi1 = str(d.get("xi1", "0.3"))
        # the certificate's box: centre d["x"] or --x (never the stored zero) +- d["h"] in every parameter (the
        # axis-aligned hull of a tilted box is fine). Lemma S and the flat estimate are over x^ +- hbox (default 1e-6), x^
        # = FPM.ZEROS[M] (the stored zero, or --x), which must contain it.
        xs, why = box_centre(d, opts["x"].split(",") if "x" in opts else None)
        if xs is None:
            print(f"the box file's centre is refused: {why}")
            return 1
        hpar = d["h"]
        box = opts.get("hbox", "1e-6")
        ctx.prec = 320
        inside = all(bool(abs(arb(a) - arb(b)) + arb(hpar) <= arb(box)) for a, b in zip(xs, FPM.ZEROS[M]))
        print(f"box centre x = {','.join(xs)} (the file's {'x' if 'x' in d else 'p, given as --x'}); lemma centre x^ = "
              f"{','.join(FPM.ZEROS[M])}; half-width h = {hpar}")
        if not inside:
            print(f"the certificate's box is not inside x^ +- {box}: rerun with a larger --hbox")
            return 1
        if "check-centre" in opts:
            print("centre accepted")
            return 0
    S = L6SM.lemma_S_M(M, rp, k, box, verbose=False)
    R = L6SM.flat_estimate_M(S, Z, diag=False, verbose=False)
    if not (S["ok"] and R["ok"]):
        print("lemma S or the flat estimate failed")
        return 1
    lam, wts, comps = R["lam"], R["wts"], R["comps"]
    print(f"lemma S (M = {M}, rp = {rp}, k = {k}): contraction {float(S['lip'].upper()):.4f}; flat estimate on "
          f"0 < z <= Z = {Z}: Lambda = {float(lam.upper()):.4f}")
    ctx.prec = 320
    wf = arb(xs[1], arb(hpar)) if float(hpar) > 0 else arb(xs[1])
    w = FPM.W0() * wf
    A_box = arb(xs[0], arb(hpar)) if float(hpar) > 0 else arb(xs[0])
    ctx.prec = VI.PREC
    H = start_box(M, y, w, A_box, mutate)
    nd = len(y)
    print(f"start box at xi1 = {xi1} (y+ and sigma(y+)): radius {max(VI.rad_of(z) for z in H[:nd]):.2e}", flush=True)
    try:
        if "load-B" in opts:
            # the saved enclosure of a clean run with the same start box (the post-processing mutations reuse it)
            sb, V, X = load_B(opts["load-B"])
            assert sb["M"] == M and sb["xi1"] == xi1 and sb["xia"] == xia and mutate != "swap" and V.nrows() == nd
            # files saved since #1155 carry the order that made B: without it the output would go unlabeled, and an
            # LOHNER_ORDER that differs from it would label the output with an order that did not make B
            border = sb.get("lohner_order")
            if border is None:
                print("the saved B records no Lohner order (saved before #1155): refused; save it again with --save-B")
                return 1
            if "LOHNER_ORDER" in os.environ and lohner_order() != border:
                print(f"LOHNER_ORDER = {lohner_order()} differs from the order {border} that made the saved B: refused")
                return 1
            steps, sec = sb["steps"], 0.0
        else:
            V, X, steps, sec = backward(M, H, xi1, xia, verbose="verbose" in opts)
            if "save-B" in opts:
                with open(opts["save-B"], "w") as fh:
                    json.dump({"M": M, "xi1": xi1, "xia": xia, "lohner_order": lohner_order(), "steps": steps, "sec": sec,
                               "X": [enc(z) for z in X[:nd]],
                               "B": [[enc(V[i, j]) for j in range(nd)] for i in range(nd)]}, fh)
    except VI.LohnerGuardError as e:                # a guard, not the failure that --mutate=swap expects
        print(f"a Lohner guard fired ({e}): lemma 6a NOT established"
              + (f"   [MUTATION {mutate}: not its expected failure]" if mutate else ""))
        return 2
    except RuntimeError as e:
        print(f"backward integration failed ({e}): lemma 6a NOT established"
              + (f"   [MUTATION {mutate}: failure expected]" if mutate else ""))
        return 2 if not mutate else (0 if mutate == "swap" else 2)
    print(f"backward along the real axis {xi1} -> {xia}: {steps} steps, {sec:.0f} s; final state radius "
          f"{max(VI.rad_of(z) for z in X[:nd]):.2e}; max radius of B "
          f"{max(VI.rad_of(V[i, j]) for i in range(nd) for j in range(nd)):.2e}", flush=True)
    ctx.prec = POST_PREC
    odd, even = UM.harmonics(M)
    no = len(odd)
    Gs, Gf, _, _ = slow_fast(M, V, xia, w, mutate)
    if Gs.nrows() != Gs.ncols():
        print(f"G_slow is {Gs.nrows()} x {Gs.ncols()}: not square, beta is not determined by the slow data; lemma 6a "
              f"NOT established" + (f"   [MUTATION {mutate}: failure expected]" if mutate else ""))
        return 0 if mutate == "partial" else 2
    try:
        Gsi = Gs.inv()
    except ZeroDivisionError:
        print("G_slow: invertibility not proved; lemma 6a NOT established")
        return 2
    Hm = Gf * Gsi
    # weight exponents of the slow rows: p -> k, c -> k + 1; weights of the flat estimate
    cidx = {cp: i for i, cp in enumerate(comps)}
    slow_comps = [("p", m) for m in odd] + [("c", n) for n in even]
    kj = [k if t == "p" else k + 1 for (t, _) in slow_comps]
    ws = [wts[cidx[cp]] for cp in slow_comps]
    wv = [wts[cidx[("v", m)]] for m in odd]
    Za = arb(Z)
    rowv = []
    for r in range(no):
        acc = arb(0)
        for j in range(len(slow_comps)):
            acc = acc + abs(Hm[r, j]) * Za ** (kj[j] - k) / arb(ws[j])
        rowv.append(arb(wv[r]) * acc)
    rho6a = lam / (1 - lam) * arb(max(x.upper() for x in rowv))
    hmax = max(float(abs(Hm[r, j]).upper()) for r in range(no) for j in range(len(slow_comps)))
    gsi = max(float(abs(Gsi[i, j]).upper()) for i in range(Gsi.nrows()) for j in range(Gsi.ncols()))
    ok = bool(rho6a < 1)
    print(f"|H| = |G_fast G_slow^-1| entries <= {hmax:.2e}; G_slow^-1 entries <= {gsi:.2e}")
    print(f"rho_6a = {float(rho6a.upper()):.3e} < 1: {ok}  => all J_D,mu({xi1}) = 0 implies psi = 0 (whole jump): {ok}"
          + (f"   [MUTATION {mutate}]" if mutate else "") + ("   [PILOT: not rigorous]" if pilot else ""))
    out = {"M": M, "xi1": xi1, "xia": xia, "Z": Z, "box": box, "pilot": opts.get("pilot"), "Lambda": lam.str(10),
           "x_box": list(xs), "lohner_order": border if "load-B" in opts else lohner_order(),
           "rho6a": rho6a.str(10), "ok": ok, "steps": steps, "sec": sec, "H_max": hmax, "Gslow_inv_max": gsi,
           "mutate": mutate}
    if "json" in opts:
        if "x" in opts:                             # the centre of a run at another zero (review of #1079, finding 20)
            out["x"] = list(FPM.ZEROS[M])
        with open(opts["json"], "w") as fh:
            json.dump(out, fh, indent=1)
    if mutate == "swap":
        return 0 if not ok else 3
    return 0 if ok else 2


if __name__ == "__main__":
    sys.exit(main())
