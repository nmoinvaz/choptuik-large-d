#!/usr/bin/env python3
"""The label side of B7(3) over a complex polydisc of parameters (proof/B7_M3_complex.md, #364). python-flint 0.9.0; no 80-bit longdouble.

The existing programs of Lemma J1(3) (lemma6_tube_box, j1_labelflow_M3_rev, j1_h2_path_M3, j1_close_M3, b7_M3) are real-p only in
three places (B7_M3_complex.md 1): the box of lemma S's series over the parameters (`lemma6_sector_M.xs_of`), the corners of the
tube's first-degree part, and the integer tube factor. This driver replaces the first, calls the tube with `--corners=0`, and
passes the factor. Everything else is the stored program, run as it is (`exec`).

    python3 b7_M3_complex.py cover [--M=3]                        the b that puts the complex X_C (outer 1e-9, inner 4e-15) inside x^ +- b
    python3 b7_M3_complex.py tube --box=1.5e-9 [--M=3] [--K=3] [--json=f] [--npts=24]
        lemma S's tube over the COMPLEX box (|Re|, |Im| <= b): sums of absolute values, the Lipschitz matrix of the complex box, and lemma S's
        own rho at complex points (phases on the corners, random interior): all below rho_box (exit 0/1)
    python3 b7_M3_complex.py exec SCRIPT.py [args]                SCRIPT with xs_of complex (the box argument is then a complex square)
    python3 b7_M3_complex.py factor RHO_BOX                       ceil(rho_box / rho_centre) for --tubefac
    python3 b7_M3_complex.py reflect [--M=3] [--mutate=conj]      Y^-(p) = conj Y^+(conj p): the series coefficients at a complex point (exit 1 with conj)
    python3 b7_M3_complex.py growth [--eta=5.7e-9] [--mutate=nogrowth]   the label's modulus z^(-mu eta): the frame's bound against the direct value
"""
import itertools
import json
import math
import os
import random
import runpy
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
CMD = POS[0] if POS else "tube"
M = int(OPTS.get("M", "3"))
MUT = OPTS.get("mutate")


def patch_complex(xc=None):
    """lemma6_sector_M.xs_of with the imaginary radius too: x +- b becomes the square |Re|, |Im| <= b about each parameter. xc = (re, im) offsets
    (decimal strings, one pair per parameter) of a complex POINT x^ + re + i im that replaces the centre when the box is 0 (--xc=re:im,re:im,..)"""
    import lemma6_sector_M as L6
    import fixed_point_M as FPM
    from flint import acb, arb, ctx
    if xc is None and "xc" in OPTS:
        xc = [tuple(t.split(":")) for t in OPTS["xc"].split(",")]

    def xs_of_c(M_, box="0"):
        ctx.prec = 320
        xs = FPM.ZEROS[M_]
        if box and float(box) > 0:
            return [acb(arb(v, arb(box)), arb(0, arb(box))) for v in xs]
        if xc is not None:
            return [acb(arb(v) + arb(re), arb(im)) for v, (re, im) in zip(xs, xc)]
        return [acb(v) for v in xs]
    L6.xs_of = xs_of_c
    return L6


def cmd_exec():
    script = POS[1]
    patch_complex()
    sys.argv = [script] + [a for a in sys.argv[1:] if a not in (CMD, script)]
    runpy.run_path(os.path.join(HERE, script) if not os.path.isabs(script) else script, run_name="__main__")
    return 0


def cmd_cover():
    from flint import arb, ctx
    import fixed_point_M as FPM
    ctx.prec = 320
    rec = json.load(open(os.path.join(HERE, "data", f"A_M_box_M{M}_1e-10.json")))
    p, w = rec["p"], arb(rec["w"][0])
    scale = arb(OPTS.get("scale", "10"))                       # X_C is 10 times the certificate's box
    ho, hi = arb(rec["h"]) * scale, w * scale
    cr = [(abs(arb(r[0])), abs(arb(r[1]))) for r in rec["C"]]
    names = ("A", "w/w_inf", "B3", "C3")
    out = {}
    for shape in ("disc", "square"):
        f = arb(1) if shape == "disc" else arb(2).sqrt()
        half = [ho * f, ho * f] + [ho * f * (a + b_) + hi * f for a, b_ in cr]
        need = [abs(arb(x) - arb(pi)) + h for x, pi, h in zip(FPM.ZEROS[M], p, half)]
        out[shape] = dict(offset=[float(abs(arb(x) - arb(pi)).upper()) for x, pi in zip(FPM.ZEROS[M], p)], half=[float(h.upper()) for h in half],
                          b_needed=[float(n.upper()) for n in need], b_max=float(max(need, key=float).upper()))
        print(f"{shape:6s} X_C (outer {float(ho.upper()):.1e} as |z| <= or |Re|,|Im| <=; inner {float(hi.upper()):.1e}): "
              + ", ".join(f"{nm} {float(n.upper()):.3e}" for nm, n in zip(names, need)) + f"   -> b = {out[shape]['b_max']:.4e}")
    if "json" in OPTS:
        json.dump(out, open(OPTS["json"], "w"), indent=1)
    return 0


def decimal_c(x, d):
    from flint import arb, acb
    return acb((arb(x) + d.real).str(60, radius=False), d.imag.str(60, radius=False))


def sample_points_c(M_, b, n, seed):
    """shifts delta_i, |delta_i| <= b: phases 0, pi/2, pi, 3pi/2 on every corner pattern (|delta_i| = b), then random radius and phase"""
    from flint import arb, acb
    random.seed(seed)
    ph = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    pts = []
    for sg in itertools.product(range(4), repeat=M + 1):
        if len(pts) < n // 2 and (sum(sg) % 3 == 0):
            pts.append([acb(arb(ph[s][0]) * b, arb(ph[s][1]) * b) for s in sg])
    while len(pts) < n:
        row = []
        for _ in range(M + 1):
            while True:                                          # a random point of the unit disc, not too small
                u, v = random.uniform(-1, 1), random.uniform(-1, 1)
                if 0.04 <= u * u + v * v <= 1:
                    break
            row.append(acb(arb(u) * b, arb(v) * b))
        pts.append(row)
    return pts[:n]


def cmd_tube():
    import lemma6_tube_box as LT
    import lemma6_sector as L6S
    import fixed_point as FP
    import fixed_point_M as FPM
    from flint import arb, acb, ctx
    patch_complex()
    rp = OPTS.get("rp", "0.110" if M == 3 else "0.141")
    k = int(OPTS.get("k", "12"))
    bstr = OPTS.get("box", "1.5e-9")
    K = int(OPTS.get("K", "3"))
    t0 = time.time()
    out = LT.box_tube(M, rp, k, bstr, K, OPTS.get("tmut"), corners=(MUT == "corners"))    # --mutate=corners: the real corners of lemma6_tube_box, at complex points
    b = out["b"]
    ok = bool(out["ok"])
    x = list(FPM.ZEROS[M])
    ctx.prec = LT.PREC
    Rp = arb(rp) ** 2
    a_eff = arb((arb(2).sqrt() / 4 - k * Rp / 2).lower())
    rows, worst = [], 0.0
    for dl in sample_points_c(M, b, int(OPTS.get("npts", "24")), int(OPTS.get("seed", "7"))):
        FP.Maj.BOX = False
        xs = [decimal_c(v, d) for v, d in zip(x, dl)]
        o = FPM.run_M(xs, M, rp, verbose=False, a_in=a_eff, intbound=L6S.intbound_strict, k_in=k, sym=True, N_in=out["N"])
        good = bool(o["ok"]) and bool(o["rho"] <= out["rho"])
        rows.append(dict(delta=[[float(d.real.mid()), float(d.imag.mid())] for d in dl], rho=float(o["rho"].upper()), ok_pt=bool(o["ok"]), below=bool(o["rho"] <= out["rho"])))
        worst = max(worst, float(o["rho"].upper()))
        ok &= good
    print(f"  lemma S's own rho at {len(rows)} complex points: largest {worst:.6g}, smallest {min(r['rho'] for r in rows):.6g}; rho_box {float(out['rho'].upper()):.6g}; "
          f"all below: {all(r['below'] for r in rows)}, all ok: {all(r['ok_pt'] for r in rows)}")
    print(f"COMPLEX TUBE x +- {bstr}(1+i): {ok}   rho_box / centre {float((out['rho'] / out['rho_centre']).upper()):.6g}   [{time.time() - t0:.0f} s]")
    if "json" in OPTS:
        rec = dict(M=M, rp=rp, k=k, box=bstr, K=K, complex=True, corners=False, N=out["N"], ok=bool(ok), rho_box=out["rho"].str(12), rho_centre=out["rho_centre"].str(12),
                   lip0=out["lip0"].str(10), lip=out["lip"].str(10), F_box=out["F"].str(10), R1=out["R1"].str(10), R2=out["R2"].str(10),
                   factor=float((out["rho"] / out["rho_centre"]).upper()), tubefac=int(math.ceil(float((out["rho"] / out["rho_centre"]).upper()) * (1 + 1e-12))),
                   worst_sampled=worst, ratio_to_sampled=float(out["rho"].upper()) / worst, sampled=rows, sec=time.time() - t0)
        json.dump(rec, open(OPTS["json"], "w"), indent=1)
    if MUT or OPTS.get("tmut"):
        print(f"MUTATION {MUT or OPTS.get('tmut')}: the tube must FAIL: {'caught' if not ok else 'NOT caught'}")
        return 1 if not ok else 3
    return 0 if ok else 1


def cmd_m1start():
    """planted truth: M = 1 at the complex polydisc of b1_ustar_chain.sh's start_box (chain C: rp 0.139, ln n0 65, Z = 0.0020936, delta 1,2000,10,20,
    box 1.01e-6 + i 1e-6): this code's sups and super-solution against the stored record. The cells and the super-solution are b5_bounds'
    through j1_h2_path_M3; the tube is lemma6_tube_box's over the COMPLEX box (factor --tubefac), where the record has the plain ball"""
    patch_complex()
    rec = json.load(open(os.path.join(HERE, OPTS.get("rec", "b1_ustar_C_b5_start_box.json"))))[0]
    sys.argv = [sys.argv[0], "--M=1", f"--rp={rec['rp']}", f"--L0={rec['n0exp']}", "--delta=" + ",".join(str(rec["delta_ref"][c]) for c in "PFCv")]
    import j1_h2_path_M3 as H
    from flint import arb
    box = OPTS.get("box", "1.01e-6")
    inner = H.Inner(str(rec["rp"]), box, OPTS["tubefac"])
    if "like_record" in OPTS or True:                            # the record's cells (b5_bounds.run: n_r 6, d_theta 0.08) and its pad rhoW eps
        inner.wpad = arb(rec["rhoW"]) * max(inner.eps0, inner.t0)
    sd = H.b5_superdata(inner, str(rec["Z"]), str(rec["kappa"]), n_r=6, d_theta=0.08, delta=H.DELTA)
    sups = sd["sups"]
    mine = dict(R_phi=float(sups["R_phi"].upper()), R_C=float(sups["R_C"].upper()), TF=float(sups["TF"].upper()))
    stored = dict(R_phi=rec["R_phi"], R_C=rec["R_C"], TF=rec["TF"])
    print(f"M = 1, complex box {box}(1+i), tubefac {OPTS['tubefac']}: lemma S ok {inner.rep['ok']}, lip {float(inner.rep['lip'].upper()):.6f} (record {rec['lemmaS_lip']:.6f}), super-solution ok {sd['ok']}")
    ratios = {}
    for k in mine:
        ratios[k] = mine[k] / stored[k]
        print(f"  {k:6s} mine {mine[k]:.6g}  record {stored[k]:.6g}  ratio {ratios[k]:.6f}")
    keys = list(rec["supersolution"]["data"]["x"])
    names = [f"{c[0]}{c[1]:+d}" for c in H.COMPS]
    xm = dict(zip(names, [float(v.upper()) for v in sd["x"]]))
    for kk in keys:
        r = xm[kk] / rec["supersolution"]["data"]["x"][kk]
        ratios["x" + kk] = r
        print(f"  x[{kk:5s}] mine {xm[kk]:.6g}  record {rec['supersolution']['data']['x'][kk]:.6g}  ratio {r:.6f}")
    fac = float(OPTS.get("bar", "1.01"))
    ok = bool(sd["ok"]) and all(r <= fac for r in ratios.values())
    if MUT == "polydisc1000":
        pass
    print(f"M = 1 PLANTED: every ratio <= {fac}: {ok}   (largest {max(ratios.values()):.6f}, smallest {min(ratios.values()):.6f})")
    if "json" in OPTS:
        json.dump(dict(box=box, tubefac=OPTS["tubefac"], ratios=ratios, mine=mine, stored=stored, ok=ok, bar=fac), open(OPTS["json"], "w"), indent=1)
    return 0 if ok else 1


def cmd_mkwork():
    """a folder that b7_M3.py reads in place of solver/proof: the complex records under the names b7_M3.py opens, `data` linked.
    --dir=D --seg= --flow= --eps= --h2= --paths=a,b (merged into j1_close_M3_path.json: their rows)"""
    d = OPTS["dir"]
    os.makedirs(d, exist_ok=True)
    for key, name in (("seg", "j1_close_M3_seg_0.00855.json"), ("flow", "j1_close_M3_flow_0.00855.json"), ("eps", "j1_close_M3_eps.json"), ("h2", "j1_close_M3_h2.json")):
        if key in OPTS:
            with open(OPTS[key]) as fh:
                txt = fh.read()
            with open(os.path.join(d, name), "w") as fo:
                fo.write(txt)
    if "paths" in OPTS:
        rows, first = [], None
        for pth in OPTS["paths"].split(","):
            rec = json.load(open(pth))
            first = first or rec
            rows += rec["rows"]
        first = dict(first)
        first["rows"] = rows
        json.dump(first, open(os.path.join(d, "j1_close_M3_path.json"), "w"))
    link = os.path.join(d, "data")
    if not os.path.exists(link):
        os.symlink(os.path.join(HERE, "data"), link)
    print(f"work folder {d}: {sorted(os.listdir(d))}")
    return 0


def b7_env(work):
    """b7_M3 with its data folder replaced by `work` and ell_bound_M3's Inner(1e-9, 5781) by the box and factor of the records in `work`"""
    sys.argv = [sys.argv[0], "--M=3"]
    import b7_M3 as B
    import j1_close_M3 as J
    sys.argv = [sys.argv[0]] + [a for a in sys.argv[1:]]
    return B, J


def cmd_b7cx():
    """B7(3)'s Q-bound with the real records and with the complex ones: kappa = (sup over the polydisc) / (real bound) per quantity, and ln n0, ln C7 with
    the measured kappa. --work=D (complex records, from `mkwork`), --box= --tubefac= of those records, --adj=, --kappa= (default: measured product),
    --chain=.. --chain_lnn=.. --chain_anchor=.. (a chain other than the J1 record's), --out=f"""
    B, J = b7_env(OPTS["work"])
    from flint import arb
    import la
    H = J.H
    adj = OPTS.get("adj", os.path.join(HERE, "b7_M3_adj_M3_0.00855.json"))
    real_here = B.HERE
    Orig = H.Inner
    res = {}
    chain = {}
    if "chain" in OPTS:
        chain = dict(chain=OPTS["chain"], chain_lnn=OPTS.get("chain_lnn", "100"), chain_anchor=OPTS.get("chain_anchor", "0.0026"))
        if "paths_real" in OPTS:
            chain["paths"] = OPTS["paths_real"]
    for tag, here, box, fac in (("real", real_here, "1e-9", "5781"), ("complex", OPTS["work"], OPTS["box"], OPTS["tubefac"])):
        B.HERE = here
        B.OPTS.clear()
        B.OPTS.update(chain)
        H.Inner = lambda rp, b_, f_, box=box, fac=fac: Orig(rp, box, fac)
        if tag == "complex":
            patch_complex()                                  # after the real pass, whose box stays real
            if "chain" in OPTS:
                B.OPTS.pop("paths", None)
        r = B.cmd_b7(adj, os.path.join(real_here, "data/A_M_box_M3_1e-10.json"), "0.00855", 1.0, float(OPTS.get("lnmin", "100")), mutate=MUT,
                     lnn_only=float(OPTS["lnn"]) if "lnn" in OPTS else None)
        res[tag] = r
        print(f"{tag:8s}: ln C_E {r['lnCE']:.4f}  N_l {r['Nl']:.6e}  ||(I+R)^-1|| {r['inv']:.6f}  rho_Rk {r['rho_Rk']:.6f}  ln n0 (Krawczyk {r['ln_n0_krawczyk']}, degree {r['ln_n0_degree']})  ln C7 {r.get('lnC7')}")
    H.Inner = Orig
    kE = float(la.exp(arb(res["complex"]["lnCE"] - res["real"]["lnCE"])).upper())
    kl = res["complex"]["Nl"] / res["real"]["Nl"]
    kR = res["complex"]["inv"] / res["real"]["inv"]
    kRk = res["complex"]["rho_Rk"] / res["real"]["rho_Rk"]
    kap = {"E": kE, "l": kl, "inv": kR, "rho_Rk": kRk, "Q": kE * kl * kR}
    print("kappa (complex bound / real bound): " + ", ".join(f"{k} {v:.8g}" for k, v in kap.items()))
    out = dict(box=OPTS["box"], tubefac=OPTS["tubefac"], real=res["real"], complex=res["complex"], kappa=kap, chain=chain)
    if "out" in OPTS:
        json.dump(out, open(OPTS["out"], "w"), indent=1)
    if MUT:
        caught = res["complex"]["ln_n0"] is None
        print(f"MUTATION {MUT}: no ln n may pass: {'caught' if caught else 'NOT caught'}")
        return 1 if caught else 3
    return 0


def cmd_reflect():
    """Y^-(p) = conj Y^+(conj p), not conj Y^+(p): the series coefficients P_(-mu)(p), Q_(-mu)(p), C_(-nu)(p) of lemma S's Y_N at a point p of the
    polydisc against the conjugate of those at mu, nu and conj p (identity: exit 0) or at p itself (--mutate=conj: exit 1 for complex p)"""
    import fixed_point_M as FPM
    from flint import acb, arb, ctx
    ctx.prec = 320
    b = arb(OPTS.get("box", "1.5e-9"))
    rp = OPTS.get("rp", "0.110" if M == 3 else "0.141")
    x = FPM.ZEROS[M]
    ph = [(1, 1), (-1, 1), (1, -1), (0, 1)]
    dl = [acb(arb(ph[i % 4][0]) * b / 2, arb(ph[i % 4][1]) * b / 2) for i in range(M + 1)]
    if OPTS.get("real") == "1":
        dl = [acb(d.real) for d in dl]
    xs = [acb(arb(v) + d.real, d.imag) for v, d in zip(x, dl)]
    xc = [acb(v.real, -v.imag) for v in xs]
    ctx.prec = 320
    FPM.Maj.BOX = False
    sa, N, P, Q, C, R = FPM.setup_M(xs, M, rp, 320, None)
    _, _, Pc, Qc, Cc, _ = FPM.setup_M(xc, M, rp, 320, N)
    worst, where = 0.0, None
    for nm, A_, Ac_, idx in (("P", P, Pc, sa.odd), ("Q", Q, Qc, sa.odd), ("C", C, Cc, sa.even)):
        for m in idx:
            src = A_[m] if MUT == "conj" else Ac_[m]                     # conj Y^+(p) kept (the mutation) or conj Y^+(conj p)
            a, c_ = A_[-m].coeffs(), src.coeffs()
            for j in range(min(len(a), len(c_))):
                ref = max(float(abs(a[j]).upper()), 1e-300)
                rel = float(abs(a[j] - acb(c_[j].real, -c_[j].imag)).upper()) / ref
                if rel > worst:
                    worst, where = rel, (nm, m, j)
    ok = worst < 1e-60
    print(f"M = {M}, point x^ + delta, |Im delta| up to {float(b.upper()) / 2:.2e}: largest relative |Y_(-mu)(p) - conj Y_mu({'p' if MUT == 'conj' else 'conj p'})| = {worst:.3e} at {where}")
    print("PASS" if ok else "FAIL")
    if MUT:
        print(f"MUTATION {MUT}: must FAIL: {'caught' if not ok else 'NOT caught'}")
        return 1 if not ok else 3
    return 0 if ok else 1


def cmd_growth():
    """the label's modulus over complex omega: for real z, |z^lambda| = z^(Re lambda), and Re lambda of the generator moves by mu Im omega. The frame of
    lemma S's state with omega -> omega + i eta (the state held fixed: this isolates the explicit omega of the label 3/2 + i mu omega): mu_lo, mu_hi, and
    the largest |z^lambda_j| at z = z_s, t0, eps0 directly (acb pow) against the bound z^(mu_lo) of the frame. --eta=, --mutate=nogrowth (the frame's
    mu_lo of the real omega is used: exit 1 when the bound falls below the direct value)"""
    sys.argv = [sys.argv[0], "--M=3"]
    import j1_h2_path_M3 as H
    import j1_labelflow_M3_rev as R
    import la
    from flint import acb, arb, ctx
    patch_complex()
    eta = arb(OPTS.get("eta", "5.7e-9"))
    inner = H.Inner(H.RP, OPTS.get("box", "1.5e-9"), OPTS.get("tubefac", "12060"))
    ctx.prec = 192
    S0 = inner.S
    fr0 = H.label_frame(inner)
    S1 = dict(S0)
    S1["w"] = S0["w"] + acb(0, eta)
    G, _ = R.generator(S1)
    lam, V, Vi, gap = R.eigen_frame(G)
    mu_lo = arb(min((l.real.lower() for l in lam), key=float))
    mu_hi = arb(max((l.real.upper() for l in lam), key=float))
    ctx.prec = 192
    pts = dict(z_s=arb("5.042898757493765e-4"), t0=la.exp(arb(-2 * 0.3 * 82)), eps0=la.exp(arb(-82)))
    mu_use = fr0["mu_lo"] if MUT == "nogrowth" else mu_lo
    ok = True
    import mpmath as mp
    mp.mp.dps = 40
    Gm = mp.matrix([[mp.mpc(float(G[i, j].real.mid()), float(G[i, j].imag.mid())) for j in range(G.ncols())] for i in range(G.nrows())])
    ev = mp.eig(Gm)[0]
    print(f"|Im omega| = {float(eta.upper()):.2e} (polydisc b {OPTS.get('box', '1.5e-9')}: W0 b = {float((arb(3.822) * arb(OPTS.get('box', '1.5e-9'))).upper()):.2e}); "
          f"mu_lo, mu_hi at the real centre: {float(fr0['mu_lo'].lower()):.10f}, {float(fr0['mu_hi'].upper()):.10f}; with eta: {float(mu_lo.lower()):.10f}, {float(mu_hi.upper()):.10f}"
          f" (shifts {float((mu_lo - fr0['mu_lo']).mid()) / float(eta.mid()):.3f} eta, {float((mu_hi - fr0['mu_hi']).mid()) / float(eta.mid()):.3f} eta)")
    for nm, z in pts.items():
        zz = mp.mpf(z.mid().str(30, radius=False))
        direct = max(abs(mp.power(zz, l)) for l in ev)                       # mpmath, the midpoint matrix: independent of the ball frame
        bound = mp.mpf(la.pow_arb(z, mu_use).upper().str(30, radius=False))
        good = bound >= direct * (1 - mp.mpf("1e-6"))
        ok &= bool(good)
        g_lo = float((la.pow_arb(z, mu_lo) / la.pow_arb(z, fr0["mu_lo"])).upper())
        g_hi = float((la.pow_arb(z, -mu_hi) / la.pow_arb(z, -fr0["mu_hi"])).upper())
        print(f"  z = {nm} = {float(z.upper()):.3e}: max_j |z^lambda_j| = {mp.nstr(direct, 9)} (mpmath), bound z^mu_lo = {mp.nstr(bound, 9)}, bound/direct {mp.nstr(bound / direct, 9)}: {bool(good)}; "
              f"growth of z^mu_lo {g_lo:.8g}, of z^(-mu_hi) {g_hi:.8g}")
    print("PASS" if ok else "FAIL")
    if MUT:
        print(f"MUTATION {MUT}: must FAIL: {'caught' if not ok else 'NOT caught'}")
        return 1 if not ok else 3
    return 0 if ok else 1


def cmd_h2cx():
    """j1_close_M3.py h2 with the box and the tube factor handed to j1_h2_path_M3's bridge: `j1_close_M3.py h2` passes only path, pad, lnn and out to it,
    so its bridge reads the default real box 1e-9 / 5781 whatever --box says. --path=a,b --box= --tubefac= --pad= --lnn= --out="""
    patch_complex()
    sys.argv = [sys.argv[0], "--M=3"]
    import j1_close_M3 as J
    J.OPTS.update(path=OPTS["path"], pad=OPTS.get("pad", "1e-12"), lnn=OPTS.get("lnn", "82,100"), out=OPTS["out"])
    J.H.OPTS.update(box=OPTS["box"], tubefac=OPTS["tubefac"])
    return J.cmd_h2()


def cmd_chainreccx():
    """b7_M3.py chainrec on the complex records of --work: a h2-format record of the chain --chain=t1,t2,.. (ln n --lnn, pad, anchor) for `region` and `close`"""
    B, J = b7_env(OPTS["work"])
    H = J.H
    Orig = H.Inner
    H.Inner = lambda rp, b_, f_: Orig(rp, OPTS["box"], OPTS["tubefac"])
    B.HERE = OPTS["work"]
    row = B.chainrec([float(t) for t in OPTS["chain"].split(",")], float(OPTS.get("lnn", "100")), float(OPTS.get("pad", "1e-12")), float(OPTS.get("anchor", "0.0026")),
                     ["j1_close_M3_path.json"], OPTS["out"])
    print(f"chain {row['targets']} at ln n = {row['lnn']}, pad {row['pad']}: stages need/pad " + ", ".join(f"{s_['need_over_pad']:.3g}" for s_ in row["stages"]))
    return 0


def cmd_pointcmp():
    """the segment sups and the label frame at complex POINTS of the polydisc (`seg --box=0 --xc=..`, files --pts=a,b,..) against a record --rec: every
    point value must be below (mu_lo: above) the record's. With --rec = the REAL box record of J1_close_M3 the same check is the control: points off
    the real axis may exceed it (exit 1 = caught)"""
    rec = json.load(open(OPTS["rec"]))
    keys = ("gF", "gP", "gC", "kP", "kC", "R_phi", "R_C", "TF", "G", "vt_lip")
    worst, bad = {}, []
    for pf in OPTS["pts"].split(","):
        pt = json.load(open(pf))
        for k in keys:
            r = pt["sups"][k] / rec["sups"][k]
            worst[k] = max(worst.get(k, 0), r)
            if r > 1 + 1e-12:
                bad.append((pf, k, r))
        for k in ("P", "F", "C", "v"):
            r = pt["sups"]["ell"][k] / rec["sups"]["ell"][k]
            worst["ell" + k] = max(worst.get("ell" + k, 0), r)
            if r > 1 + 1e-12:
                bad.append((pf, "ell" + k, r))
        for k in ("mu_hi", "nV", "nVi", "delta"):
            r = pt["frame"][k] / rec["frame"][k]
            worst["frame_" + k] = max(worst.get("frame_" + k, 0), r)
            if r > 1 + 1e-12:
                bad.append((pf, "frame_" + k, r))
        r = rec["frame"]["mu_lo"] / pt["frame"]["mu_lo"]
        worst["frame_mu_lo"] = max(worst.get("frame_mu_lo", 0), r)
        if r > 1 + 1e-12:
            bad.append((pf, "frame_mu_lo", r))
    print("largest point / record: " + ", ".join(f"{k} {v:.9f}" for k, v in worst.items()))
    print(f"{len(bad)} violations" + (": " + ", ".join(f"{os.path.basename(a)}:{b} {c:.9f}" for a, b, c in bad[:6]) if bad else ""))
    return 1 if bad else 0


def cmd_flowcmp():
    """the label flow at complex POINTS (`flow --box=0 --xc=..`, --pts=a,b) against the polydisc record --rec: every entry of the raw 4 x 4 matrix of a point
    lies in the record's ball (centre distance <= radius_rec + radius_point, per entry, radius = max(Re rad, Im rad) stored: times sqrt 2), and
    ||R~||, ||(I+R~)^-1||, Sigma of the point are below the record's. --shrink=f multiplies the record's radii by f (the control: f = 1e-3 must fail)"""
    rec = json.load(open(OPTS["rec"]))
    f = float(OPTS.get("shrink", "1"))
    worst_ratio, bad = 0.0, []
    for pf in OPTS["pts"].split(","):
        pt = json.load(open(pf))
        for i in range(4):
            for j in range(4):
                a, b = pt["raw_mid"][i][j], rec["raw_mid"][i][j]
                dist = abs(complex(*a) - complex(*b))
                rad = (pt["raw_rad"][i][j] + rec["raw_rad"][i][j] * f) * 1.4142135623730951
                worst_ratio = max(worst_ratio, dist / rad)
                if dist > rad:
                    bad.append((os.path.basename(pf), i, j, dist / rad))
        for k in ("norm_R", "norm_IR_inv", "Sigma"):
            if pt[k] > rec[k] * (1 + 1e-12):
                bad.append((os.path.basename(pf), k, pt[k] / rec[k]))
        print(f"{os.path.basename(pf)}: ||R~|| {pt['norm_R']:.8f} (record {rec['norm_R']:.8f}), inv {pt['norm_IR_inv']:.8f} ({rec['norm_IR_inv']:.8f}), Sigma {pt['Sigma']:.6f} ({rec['Sigma']:.6f})")
    pts = [json.load(open(pf)) for pf in OPTS["pts"].split(",")]
    spread = max((abs(complex(*a["raw_mid"][i][j]) - complex(*b["raw_mid"][i][j])) for a in pts for b in pts for i in range(4) for j in range(4)), default=0.0)
    rr = max(max(r) for r in rec["raw_rad"])
    print(f"largest entry distance / (sum of radii) = {worst_ratio:.4g}; spread of the points' raw matrices {spread:.2e} against the record's radius {rr:.2e}; {len(bad)} violations"
          + (": " + str(bad[:4]) if bad else ""))
    return 1 if bad else 0


def cmd_jarc():
    """b8m3_lcj.py's J-arc over the complex box --box: the program refuses a box that is not one of its certified ones (CERT_BOXES: uniq, zero), which exist so
    that the box contains Theorem A(3)'s zero. The polydisc contains `uniq`, so the guard is widened to it here and nowhere else. --log=lc lip record
    (b8m3_lc.py lip 82 --box=B --outer=arc --out=) --L0=82 --json=out"""
    sys.argv = [sys.argv[0], "--outer=arc", f"--log={OPTS['log']}", f"--L0={OPTS.get('L0', '82')}", f"--json={OPTS['json']}"]
    import b8m3_lcj as LJ
    LJ.CERT_BOXES[3] = LJ.CERT_BOXES[3] + (OPTS["box"],)
    return LJ.main()


def cmd_summary():
    """the numbers of proof/B7_M3_complex.md 3 from the records of b7_M3_complex.sh: per box b the tube, the label flow, the closing and kappa. --raw=D --boxes=b1,b2,.. --out=f"""
    raw = OPTS["raw"]
    real = json.load(open(os.path.join(HERE, "j1_close_M3_flow_0.00855.json")))
    rows = []
    for b in OPTS["boxes"].split(","):
        def ld(name):
            pth = os.path.join(raw, name)
            return json.load(open(pth)) if os.path.exists(pth) else None
        t, f, cl, cu = ld(f"tube_cx_{b}.json"), ld(f"flow_cx_{b}_0.00855.json"), ld(f"close_cx_{b}.json"), ld(f"close_cx_{b}_U.json")
        kj, ku = ld(f"b7cx_{b}_J1chain.json"), ld(f"b7cx_{b}_Uchain.json")
        row = dict(box=b, tube_ok=t and t["ok"], rho_box=t and t["rho_box"], tubefac=t and t["tubefac"], lip=t and t["lip"], ratio_to_sampled=t and t["ratio_to_sampled"])
        if f:
            row.update(norm_R=f["norm_R"], inv=f["norm_IR_inv"], Sigma=f["Sigma"], Xi=f["sup_Xi"], wP=f["sup_wP"], radius=max(max(r) for r in f["IR_rad"]),
                       kR=f["norm_R"] / real["norm_R"], kinv=f["norm_IR_inv"] / real["norm_IR_inv"], kSigma=f["Sigma"] / real["Sigma"], kXi=f["sup_Xi"] / real["sup_Xi"], kwP=f["sup_wP"] / real["sup_wP"])
        for tag, c in (("close_J1", cl), ("close_U", cu)):
            if c:
                row[tag] = dict(rho=[r["rho"] for r in c["rows"]], lnn=[r["lnn"] for r in c["rows"]], ok=all(r["ok"] for r in c["rows"]))
        for tag, k in (("J1", kj), ("U", ku)):
            if k:
                row["b7_" + tag] = dict(kappa=k["kappa"], ln_n0_krawczyk=k["complex"]["ln_n0_krawczyk"], ln_n0_degree=k["complex"]["ln_n0_degree"], lnC7=k["complex"]["lnC7"],
                                        lnCE=k["complex"]["lnCE"], Nl=k["complex"]["Nl"])
        rows.append(row)
        print(json.dumps(row)[:600])
    if "out" in OPTS:
        json.dump(dict(real_flow=dict(norm_R=real["norm_R"], inv=real["norm_IR_inv"], Sigma=real["Sigma"], Xi=real["sup_Xi"], wP=real["sup_wP"]), rows=rows), open(OPTS["out"], "w"), indent=1)
    return 0


def _leaves(x, path=""):
    if isinstance(x, dict):
        for k, v in x.items():
            if k not in ("sec", "time_utc"):
                yield from _leaves(v, f"{path}/{k}")
    elif isinstance(x, list):
        for i, v in enumerate(x):
            yield from _leaves(v, f"{path}[{i}]")
    elif isinstance(x, (int, float)) and not isinstance(x, bool):
        yield path, float(x)


def cmd_rowcmp():
    """path records (H2 on gamma') at complex POINTS (`path --box=0 --xc=..`, --pts=a,b) against the polydisc records --rec=a,b, row by row (same t): every
    numeric leaf of the point's row (x_end, sums, sups, gains, ell) must be <= the record's (1 + 1e-12). --shrink=f scales the record by f (control: f < 1 fails)"""
    rec = {round(r["t"], 6): r for rf in OPTS["rec"].split(",") for r in json.load(open(rf))["rows"]}
    f = float(OPTS.get("shrink", "1"))
    worst, bad, n = 0.0, [], 0
    for pf in OPTS["pts"].split(","):
        for r in json.load(open(pf))["rows"]:
            q = rec[round(r["t"], 6)]
            a, b = dict(_leaves(r)), dict(_leaves(q))
            for k, v in a.items():
                if k.endswith("/t") or k.endswith("/c") or not abs(b.get(k, 0.0)) > 0:
                    continue
                n += 1
                ratio = v / (b[k] * f)
                worst = max(worst, ratio)
                if ratio > 1 + 1e-12:
                    bad.append((os.path.basename(pf), r["t"], k, ratio))
    print(f"{n} leaves compared; largest point / record = {worst:.9f}; {len(bad)} violations" + (": " + str(bad[:3]) if bad else ""))
    return 1 if bad else 0


def main():
    return dict(rowcmp=cmd_rowcmp, summary=cmd_summary, jarc=cmd_jarc, flowcmp=cmd_flowcmp, pointcmp=cmd_pointcmp, chainreccx=cmd_chainreccx, h2cx=cmd_h2cx, cover=cmd_cover, tube=cmd_tube, exec=cmd_exec, m1start=cmd_m1start, mkwork=cmd_mkwork, b7cx=cmd_b7cx, reflect=cmd_reflect, growth=cmd_growth)[CMD]()


if __name__ == "__main__":
    sys.exit(main())
