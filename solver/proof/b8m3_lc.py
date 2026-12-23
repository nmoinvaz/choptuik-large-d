#!/usr/bin/env python3
"""Lemma LC with three harmonics: B8 continued to the light cone in the gauge c(1) = 1, arc or full mode (#364, proof/B3_scope.md 16, 17).

A driver on b8m_lc.py (GeoLC, closure, lipschitz, contraction_check: imported, not copied) with b8_gain.atoms_M over b8m3_cert's
parameter boxes. The statement it serves: K = 4, kappa = 0.3, delta = 0.05, x_F = 20, r_1 = 0.05, gamma = 0.3; for every
parameter in the box and every n >= e^L the centre-regular solution in the gauge c(1) = 1 (every harmonic of c) exists, is unique
in the class K_h of b8m_lc.py, is holomorphic in the parameters, continues to the closed upper light-cone disc, and has
d = c(0) - c^K(0), |d|_1 <= d0 n^-5.  M = 1 goes through the same functions with b8m_atoms' box (--box=m1:2e-6) and must give
b8m_lc.py's constants (`m1check`).  Arc mode by default; `--outer=full` with `--zb=Z` or `--kappa1=A/B` is the full
mode of Lemma J's segment (B3_scope.md 17), over the sector |x|^2 <= Z_B n.

    python3 b8m3_lc.py scan L0,L0,... [--M=3] [--box=zero|uniq|point|m1:R|R] [--out=records.jsonl] [--gamma0=0.3]
                           [--outer=arc|full [--zb=Z | --kappa1=A/B]]
        --outer=full is b8m_lc.py's full mode (Lemma J's segment); --zb=Z (R_out^2 = Z n_0, B_chain.md 1 Lemma D') or --kappa1=A/B
        (kappa_1 = A ln n_0/B) set its radius as in b8m_lc.py, and the record carries kappa1_spec, kappa1, Z_B. Without them kappa_1 = 0.6.
        The same options work for lip, monotone and m1check.
        one closure per ln n (decimal strings); a line of JSON per ln n (closes, h, P(h)/h, d0, r4, kernel constants N_L, ...)
    python3 b8m3_lc.py lip L0 --lipout=f.json [--out=...]      closure, then b8m_lc.lipschitz and the contraction check
    python3 b8m3_lc.py monotone L0 [--grid=0.5,1,2,5,10,30,100,1000] [--lipgrid=...]
        P_n(h) < h at larger n with the closing h of L0, and the preconditions of the monotone argument (B3_scope.md 15.5, 16)
    python3 b8m3_lc.py exponents L0 [--M=3]      the exponents at x = 1 as ball enclosures over the box and n >= e^L0: Re > N_L, spread, non-resonance
    python3 b8m3_lc.py check [--M=3]       the gauge c^K(1) = 1 on every harmonic, atoms against b8m3_ref.py (M = 3), the exponents against
        Galerkin T = -omega d/dtheta - 1 + F^2 of lightcone_exponents.py's form
    python3 b8m3_lc.py m1check [L0] [--outer=arc|full] [--stored=b8m_lc_K4.log]   M = 1 through this path against b8m_lc.py's own and the stored log
        (`m1check 73.89 --outer=full --stored=b8m_lc_K4.log` is the certified M = 1 run, exit 0)
    python3 b8m3_lc.py c5 [--M=3]          |c_5(0)|_1 and |c_6(0)|_1, |c_7(0)|_1 of the first implementation's series (b8m_formal), M = 1 and 3
    python3 b8m3_lc.py d0check L0 --rec=records.jsonl [--M=3] [--d0max=6.1e7]    d0 against the series value and against d0max
    python3 b8m3_lc.py csv OUT.csv IN.jsonl [...]      the rows of data/b8m3_lc.csv, from raw I364-sprite/lc3: b8m3_lc_lip_K4_arc_uniq, scan_K4_arc_uniq, scan_mut_rho2L, exponents
    python3 b8m3_lc.py direct L0,... --rec=records.jsonl [--kp=9]   the series remainder in the light-cone gauge on the sector and on L, against h
    controls (exit 1): --mutate=rho2L (b8m_lc's: the residual dropped on L; `direct` must fail), det_sign, drop_harmonic (atoms_M's;
    `check`, `exponents`), nl (N_L with exponent n - 1 instead of (n - 1)/2: `exponents`), d0req (d0 required 100 times smaller: `d0check`),
    gauge (c^K(1) shifted by 1e-3: `check`)

--rec is `scan`'s --out (the stored ones are in raw I364-sprite/lc3, b8m3_lc_scan_K4_arc_uniq.jsonl; for --mutate=rho2L b8m3_lc_scan_mut_rho2L.jsonl).
Needs python-flint 0.9.0 (acb_mat.eig). The series commands need mpmath and sympy (b8m3_review_direct); no 80-bit longdouble.
"""
import csv
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPTS.get("mutate", "")
sys.argv = [sys.argv[0]]                       # the imported scripts parse argv at import
from flint import acb, arb, acb_mat, ctx       # noqa: E402
import b8_gain as BG                           # noqa: E402
import b8m3_cert as C3                         # noqa: E402
import b8m_atoms as AT                         # noqa: E402
import b8m_formal as MF                        # noqa: E402
import b8m_lc as LC                            # noqa: E402
import la                                      # noqa: E402

D0MAX = "6.1e7"          # the d0 at which B8 and (H8)(ii) close at M = 3 (B3_scope.md 15.1)


def setup_mut():
    if MUT in ("det_sign", "drop_harmonic"):
        BG.MUT = MUT
    LC.MUT = MUT if MUT in ("rho2L", "d0") else ""


def atoms_for(M, K, box):
    """(D, C), the box's polys for the exponents, and the box radii. M = 3: b8m3_cert's boxes; M = 1: `m1:R` (b8m_atoms' box, half-width R in A, omega)"""
    ctx.prec = AT.BF.PREC
    PO = {}
    if M == 1:
        r = box.split(":", 1)[1] if ":" in box else "0"
        F, om = MF.params(r, r, M=1)
        at = BG.atoms_M(K, 1, F, om, polys_out=PO)
        return at, PO, [r, r], (F, om)
    F, om, rs = C3.box_params(box)
    at = BG.atoms_M(K, 3, F, om, polys_out=PO)
    return at, PO, rs, (F, om)


def outer_mode():
    """(outer, spec): --outer=arc|full (default arc) and the full mode's radius option as b8m_lc.py reads it (--kappa1=A/B | --zb=Z)"""
    outer = OPTS.get("outer", "arc")
    spec = LC.radius_spec(OPTS)
    if spec is not None and outer != "full":
        raise SystemExit("--kappa1 and --zb set the full mode's outer radius: use --outer=full")
    return outer, spec


def geo_for(K, L0, at, gamma0="0.3", outer=None, spec="-"):
    """GeoLC in the mode of the command line; spec None = GeoLC's own kappa_1 = 0.6 in full mode"""
    if outer is None:
        outer, spec = outer_mode()
    kw = dict(kappa1=LC.radius_kappa1(spec, L0)) if (outer == "full" and spec not in (None, "-")) else {}
    return LC.GeoLC(K, L0, atoms=at, outer=outer, gamma0=gamma0, **kw)


def closure_at(M, K, L0, box, gamma0="0.3", atoms=None, iters=200):
    at = atoms or atoms_for(M, K, box)[0]
    g = geo_for(K, L0, at, gamma0)
    ok, h, Ph, k, kc, rec = LC.closure(g, iters=iters)
    return ok, h, Ph, k, kc, rec, g


def record(M, K, L0, box, rs, ok, rec, g, t0):
    rec = dict(rec)
    rec.update(M=M, K=K, L0=L0, box=box, box_radii=rs, outer=g.outer, mutate=MUT or None,
               rho_max=float(g.rho_max), time=round(time.time() - t0, 1))
    if g.outer == "arc":
        rec["gamma0"] = OPTS.get("gamma0", "0.3")
    else:
        spec = LC.radius_spec(OPTS)
        rec.update(kappa1_spec=spec, kappa1=float(g.kappa1), Z_B=float((g.Rout ** 2 / g.n0).upper()))
    if ok:
        rec["d0_bound"] = rec["diag"]["d0"]
    return rec


def cmd_scan(M):
    K = int(OPTS.get("K", "4"))
    box = OPTS.get("box", "uniq" if M == 3 else "m1:2e-6")
    at, PO, rs, _ = atoms_for(M, K, box)
    ok0, rc = BG.centre_zeros_M(K, M)
    if not ok0:
        print("structural zeros of Lemma F fail at the centre: " + str(rc))
        return 1
    allok = True
    for L0 in POS[1].split(","):
        t0 = time.time()
        ok, h, Ph, k, kc, rec, g = closure_at(M, K, L0, box, OPTS.get("gamma0", "0.3"), at)
        rec = record(M, K, L0, box, rs, ok, rec, g, t0)
        line = json.dumps(rec)
        print(line, flush=True)
        if OPTS.get("out"):
            with open(OPTS["out"], "a") as fh:
                fh.write(line + "\n")
        allok &= bool(ok)
    return 0 if allok else 1


def cmd_lip(M):
    K = int(OPTS.get("K", "4"))
    box = OPTS.get("box", "uniq" if M == 3 else "m1:2e-6")
    L0 = POS[1]
    at, PO, rs, _ = atoms_for(M, K, box)
    t0 = time.time()
    ok, h, Ph, k, kc, rec, g = closure_at(M, K, L0, box, OPTS.get("gamma0", "0.3"), at)
    rec = record(M, K, L0, box, rs, ok, rec, g, t0)
    if not ok:
        print(json.dumps(rec))
        return 1
    t1 = time.time()
    floor = OPTS.get("lipfloor", LC.LIP_FLOOR)
    rows, cols, Mx, hp = LC.lipschitz(g, k, kc, h, eta=OPTS.get("eta", "1e-6"), verbose=False, floor=floor)
    fl = LC.lip_floor(floor)
    nfl = sum(1 for c in cols for r in rows if fl is not None and not Mx[c][r] > fl)
    Mj = {f"{'/'.join(r)}<-{'/'.join(c)}": float(Mx[c][r].upper()) for c in cols for r in rows}
    if OPTS.get("lipout"):
        with open(OPTS["lipout"], "w") as fh:
            json.dump(dict(M=Mj, hprime={f"{a}.{b}": float(c) for (a, b), c in hp.items()}, floor=float(floor), floored=nfl,
                           eta=float(OPTS.get("eta", "1e-6")), L0=L0, box=box, Mharm=M,
                           note="upper bounds of the secant slopes; an entry below floor is written as floor"), fh)
    lam, theta, v = LC.contraction_check(rows, cols, Mx)
    print(f"Lipschitz matrix at ln n = {L0}, M = {M}: {nfl} of {len(rows) * len(cols)} entries at the floor; Perron root (float) "
          f"{lam:.4f}; certified theta = {float(theta.upper()):.4f} (< 1: {bool(theta < 1)})", flush=True)
    rec["lip"] = dict(perron_float=lam, theta=float(theta.upper()), contraction=bool(theta < 1), floored=nfl, floor=float(floor),
                      time=round(time.time() - t1, 1), weights=v)
    line = json.dumps(rec)
    print(line, flush=True)
    if OPTS.get("out"):
        with open(OPTS["out"], "a") as fh:
            fh.write(line + "\n")
    return 0 if theta < 1 else 1


def cmd_m1check():
    """M = 1 through atoms_M, GeoLC and closure against b8m_lc.py's own path (b8m_atoms.atoms): the same constants"""
    K = int(OPTS.get("K", "4"))
    L0 = POS[1] if len(POS) > 1 else "45"
    at1, _, _, _ = atoms_for(1, K, "m1:2e-6")
    at0 = AT.atoms(K, "2e-6", "2e-6")
    # the descriptor tables of the two atom routes
    _, msg = BG.desc_equal(at0[0], at1[0])
    dworst = float(msg.rsplit(" ", 1)[1])
    ok = dworst < 1e-6                 # the two routes differ in the last digits of tiny coefficients; the constants below are the test
    print(f"M = 1 atoms: b8m_atoms.atoms against atoms_M over the box m1:2e-6: {msg}")
    res = []
    for name, at in (("b8m_lc path", at0), ("b8m3_lc path (atoms_M)", at1)):
        g = geo_for(K, L0, at, "0.3")
        okc, h, Ph, k, kc, rec = LC.closure(g)
        res.append((name, okc, rec))
        print(f"{name}: closes {rec.get('closes')}, d0 = {rec.get('diag', {}).get('d0')}, N_L = {rec['kernel'].get('NL')}")
    ra, rb = res[0][2], res[1][2]
    worst = 0.0
    for key in ("hyp", "P_hyp", "ratio", "diag", "kernel"):
        for a, v in ra.get(key, {}).items():
            w = rb[key][a]
            worst = max(worst, abs(v - w) / (abs(v) + 1e-300))
    print(f"largest relative difference over the records' numbers: {worst:.2e}")
    if OPTS.get("stored"):
        st = json.loads(open(OPTS["stored"] if os.path.isabs(OPTS["stored"]) else os.path.join(HERE, OPTS["stored"])).readline())
        w2, n2 = 0.0, 0
        for key in ("hyp", "P_hyp", "ratio", "diag", "kernel", "h_fixed"):
            for a, v in st.get(key, {}).items():
                w2 = max(w2, abs(v - rb[key][a]) / (abs(v) + 1e-300))
                n2 += 1
        print(f"against the stored record {OPTS['stored']}: {n2} numbers, largest relative difference {w2:.2e}")
        worst = max(worst, w2)
    return 0 if (ok and res[0][1] and res[1][1] and worst < 1e-9) else 1


# ----------------------------------------------------------------------------------------------- the gauge and the exponents
def at_one(bp, j_range=None):
    """{j: acb} of a bivariate poly {j: acb_poly} at x = 1"""
    return {j: p(acb(1)) for j, p in bp.items()}


def vec_gauge(PO, M):
    """the largest |coefficient at x = 1| of c^K - 1 over harmonics and e-orders: 0 iff c^K(1) = 1 on every harmonic"""
    kind, vv = PO["c-1"]
    worst = arb(0)
    for nu, bp in vv.items():
        for j, v in at_one(bp).items():
            worst = max(worst, abs(v).upper())
    return worst


def eps_ball(L0):
    """the ball [0, e^-L0] for eps = 1/n, n >= e^L0 (L0 a decimal string)"""
    top = la.exp(-arb(L0))
    return arb(top / 2, top / 2)


def mat_at_one(PO, name, M, e, shift=0):
    """the matrix of PO[name] (a {(mu, nu): {j: poly}}) at x = 1, summed over e-orders at eps = e (an arb ball)"""
    kind, Mx = PO[name]
    O, _ = MF.harm(M)
    out = acb_mat(len(O), len(O))
    for i, mu in enumerate(O):
        for jn, nu in enumerate(O):
            bp = Mx.get((mu, nu), {})
            s = acb(0)
            for j, p in bp.items():
                s += p(acb(1)) * e ** int(j)
            out[i, jn] = s
    return out


def exponents_ball(PO, M, L0):
    """The exponents at x = 1 of the S equation: xR_S' = Lambda (R_S + G), Lambda = (D^K)^-1 A^K, D^K = (x^2 - 1)(I - Gamma),
    A^K = (n - 1)(I - Gamma) + eta, eta = x^2 Neta/det C, det C(1) = 1 (C^K(1) = I). The residue of Lambda at x = 1 is
    R1 = (1/2)(I - Gamma(1))^-1 A^K(1) = (n - 1)/2 + Q, Q = (1/2)(I - Gamma(1))^-1 Neta(1); the exponents are the eigenvalues of R1.
    Over eps in [0, e^-L0] (a ball). Returns the eigenvalues of Q as acb enclosures and the matrix Q."""
    e = eps_ball(L0)
    O, _ = MF.harm(M)
    n = len(O)
    G1 = mat_at_one(PO, "Gamma", M, e)
    N1 = mat_at_one(PO, "Neta", M, e)
    I = acb_mat(n, n)
    for i in range(n):
        I[i, i] = 1
    Q = (I - G1).solve(N1) * acb(0.5)
    return Q, G1, N1


def galerkin_T(F, om, M):
    """the leading part of 2 Q: T = -omega d/dtheta - 1 + F^2 on the odd harmonics (lightcone_exponents.py's form), in B8's convention
    (F_{+-1} = A/2). The exponents are n/2 + eig(T)/2 ... compared below with eig(Q) + (n - 1)/2 at eps -> 0."""
    O, _ = MF.harm(M)
    n = len(O)
    F2 = {}
    for a in F:
        for b in F:
            F2[a + b] = F2.get(a + b, acb(0)) + F[a] * F[b]
    T = acb_mat(n, n)
    for i, mu in enumerate(O):
        for j, nu in enumerate(O):
            s = F2.get(mu - nu, acb(0))
            if i == j:
                s += -acb(0, 1) * mu * om - 1
            T[i, j] = s
    return T


def cmd_exponents(M, quiet=False):
    K = int(OPTS.get("K", "4"))
    box = OPTS.get("box", "uniq" if M == 3 else "m1:2e-6")
    L0 = POS[1]
    at, PO, rs, (F, om) = atoms_for(M, K, box)
    Q, G1, N1 = exponents_ball(PO, M, L0)
    ev = Q.eig()
    ev = list(ev) if not isinstance(ev, tuple) else list(ev[0])
    n0 = la.exp(arb(L0))
    half = (n0 - 1) / 2
    g = LC.GeoLC(K, L0, atoms=at, outer="arc", gamma0=OPTS.get("gamma0", "0.3"))
    k = LC.known_lc(g)
    kc = LC.kernel_lc(g, k)
    NL = kc["NL"]
    if MUT == "nl":                             # the control: exponent n - 1 for (n - 1)/2
        NL = NL * 2
    print(f"M = {M}, box {box}, ln n >= {L0}: eigenvalues of Q = nu - (n - 1)/2 (enclosures over the box and eps in [0, e^-L0]):")
    reals, spread, non_res = [], arb(0), True
    for i, v in enumerate(ev):
        print(f"  nu_{i} - (n-1)/2 = {v.real.str(8, radius=False)} + {v.imag.str(8, radius=False)} i   (radius {float(v.real.rad()):.1e}, {float(v.imag.rad()):.1e})")
    # the real parts and the exponent condition Re nu_j >= N_L for the n0 end (Re nu - (n-1)/2 does not depend on n beyond eps)
    minre = min(float(v.real.lower()) for v in ev)
    print(f"  smallest Re of the exponents: (n0 - 1)/2 + {minre:.6f};  N_L (b8m_lc.kernel_lc) = {float(NL):.6e};  (n0 - 1)/2 = {float(half):.6e}")
    ok = True
    cond1 = all(bool((v.real + half) > NL) for v in ev)
    print(f"  Re nu_j > N_L for every j (the kernel's exponent is below every exponent): {cond1}")
    ok &= cond1
    # non-resonance: nu_i - nu_j is never a non-zero integer: the imaginary part of every difference is non-zero (ball excludes 0)
    mind = None
    for i in range(len(ev)):
        for j in range(i + 1, len(ev)):
            d = ev[i] - ev[j]
            im = abs(d.imag)
            sep = float(im.lower())
            mind = sep if mind is None else min(mind, sep)
            if not bool(im > 0):
                non_res = False
    print(f"  non-resonance: smallest lower bound of |Im(nu_i - nu_j)| over pairs = {mind:.4f}; no difference is a non-zero integer: {non_res}")
    ok &= non_res
    # the cross-check against the Galerkin form (leading order): eig(T)/... compared at the centre
    Tm = galerkin_T(F, om, M)
    evT = Tm.eig()
    evT = list(evT) if not isinstance(evT, tuple) else list(evT[0])
    # nu = n/2 - 1/2 + Q_0 and Q_0 = (1/2) Neta_0(1); T-form: nu = n/2 + eig(T)/... recorded for comparison only
    out = dict(M=M, box=box, L0=L0, NL=float(NL), half=float(half), min_re_shift=minre, nonres_sep=mind, cond_NL=bool(cond1),
               nonres=bool(non_res), eig_Q=[[float(v.real.mid()), float(v.imag.mid())] for v in ev],
               eig_T=[[float(v.real.mid()), float(v.imag.mid())] for v in evT], mutate=MUT or None)
    print(json.dumps(out))
    if OPTS.get("out"):
        with open(OPTS["out"], "a") as fh:
            fh.write(json.dumps(out) + "\n")
    return 0 if ok else 1


def cmd_check(M):
    K = int(OPTS.get("K", "4"))
    box = OPTS.get("box", "uniq" if M == 3 else "m1:2e-6")
    at, PO, rs, (F, om) = atoms_for(M, K, box)
    ok = True
    # (1) the gauge: c^K(1) = 1 on every harmonic, to every e-order of the series. The series is built with c_k(1) = 0, so it holds
    # at every parameter point: 0 to rounding at the centre, and the box's balls contain 0 (their radius is the box's dependency
    # loss: the coefficients cancel at x = 1)
    shift = arb("1e-3") if MUT == "gauge" else arb(0)
    atc, POc, _, _ = atoms_for(M, K, "point" if M == 3 else "m1:0")
    w0 = vec_gauge(POc, M) + shift
    kind, vv = PO["c-1"]
    inbox = all(bool(v.contains(0)) or bool(abs(v) < arb("1e-60")) for bp in vv.values() for v in at_one(bp).values())
    print(f"(1) gauge: largest |c^K_nu,j(1) - delta_nu0| at the centre: {float(w0):.3e}; the box's balls contain 0: {inbox}")
    ok &= bool(w0 < arb("1e-60")) and inbox
    # (2) the centre structural zeros
    ok0, rc = BG.centre_zeros_M(K, M)
    print(f"(2) Lemma F's structural zeros at the centre: {ok0}")
    ok &= bool(ok0)
    # (3) the residue matrix at x = 1 against the Galerkin form: R1 = (n-1)/2 + Q, 2 Q_0 + 1 = eig(T) + ... compared at the centre
    Qm, G1, N1 = exponents_ball(PO, M, "40")
    Tm = galerkin_T(F, om, M)
    evQ = sorted((complex(float(v.real.mid()), float(v.imag.mid())) for v in (list(Qm.eig()) if not isinstance(Qm.eig(), tuple) else list(Qm.eig()[0]))),
                 key=lambda z: z.imag)
    evT = sorted((complex(float(v.real.mid()), float(v.imag.mid())) for v in (list(Tm.eig()) if not isinstance(Tm.eig(), tuple) else list(Tm.eig()[0]))),
                 key=lambda z: z.imag)
    # Q = (1/2) Neta(1) + O(eps) and the exponents are n/2 + eig(T) (lightcone_exponents.py): eig(Q) - 1/2 = eig(T) up to the model's
    # truncation of the products (exact at M = 1, 6e-5 at M = 3)
    shifts = [(q - 0.5) - t for q, t in zip(evQ, evT)]
    print("(3) eigenvalues of Q (box, eps = e^-40):", ["%.5f%+.5fi" % (z.real, z.imag) for z in evQ])
    print("    eigenvalues of T + 1/2 (Galerkin): ", ["%.5f%+.5fi" % (z.real + 0.5, z.imag) for z in evT])
    sp = max(abs(s) for s in shifts)
    tol = 1e-9 if M == 1 else 2e-4
    print(f"    largest |eig(Q) - 1/2 - eig(T)|: {sp:.2e} (bar {tol:g})")
    ok &= sp < tol
    # (4) the atoms against the second implementation (b8m3_ref): b8m3_cert's own check, M = 3
    if M == 3:
        C3.MUT = MUT if MUT in ("box_shrink", "forcing", "drop_harmonic", "det_sign") else ""
        r = C3.cmd_check()
        print(f"(4) b8m3_cert.py check (atoms against b8m3_ref.py): exit {r}")
        ok &= (r == 0)
    print("CHECK OK" if ok else "CHECK FAILED")
    return 0 if ok else 1


# ----------------------------------------------------------------------------------------------- the monotone argument
def cmd_monotone(M):
    K = int(OPTS.get("K", "4"))
    box = OPTS.get("box", "uniq" if M == 3 else "m1:2e-6")
    L0 = POS[1]
    at, PO, rs, _ = atoms_for(M, K, box)
    D = at[0]
    pre = {}
    for nm in ("Neta", "det-1", "Gamma", "xNeta'", "x(xNeta')'", "xdet'", "x(xdet')'", "xGamma'", "x(xGamma')'"):
        pre[nm] = min(j for (j, m) in D[nm]["coef"])
    # the explicit rho_4's e-orders: n^(K+1-j) with j >= K + 1, so r4 does not grow with n
    pre["rho4"] = min(j for (j, m) in D["rho4"]["coef"])
    print("smallest e-order j of the atoms the closure evaluates at n_0:", pre, flush=True)
    ok, h, Ph, k, kc, rec, g = closure_at(M, K, L0, box, OPTS.get("gamma0", "0.3"), at)
    if not ok:
        print("no closure at", L0)
        return 1
    grid = [v for v in OPTS.get("grid", "0.5,1,2,5,10,30,100,1000").split(",")]
    if MUT == "nmono":
        grid = ["-" + v for v in grid[:3]]
    out, allok = [], True
    for dl in grid:
        L = str(arb(L0) + arb(dl))
        L = (arb(L0) + arb(dl)).str(20, radius=False)
        try:
            g2 = geo_for(K, L, at, OPTS.get("gamma0", "0.3"))
            k2 = LC.known_lc(g2)
            kc2 = LC.kernel_lc(g2, k2)
            Pt, dg = LC.improve_lc(g2, k2, kc2, h)
            fP, fh = LC.flat(Pt), LC.flat(h)
            good = all(fP[s] < fh[s] for s in fh)
            ratio = max(float(fP[s] / fh[s]) for s in fh if fh[s] > 0)
            d0 = float(dg["d0"])
        except ValueError as ex:
            good, ratio, d0 = False, str(ex), None
        print(f"h of ln n = {L0} at ln n = {L}: largest P(h)/h = {ratio}, d0 = {d0}: {'< h' if good else 'NOT < h'}", flush=True)
        out.append(dict(L=L, ratio=ratio, d0=d0, ok=bool(good)))
        allok &= bool(good)
    pre_ok = all(v >= 0 for v in pre.values()) and pre["rho4"] >= K + 1
    print(f"monotonicity: preconditions {'hold' if pre_ok else 'FAIL'}; P_n(h) < h at all {len(grid)} larger n: {allok}")
    if OPTS.get("json"):
        json.dump(dict(M=M, L0=L0, box=box, precondition=pre, checks=out, ok=bool(allok and pre_ok)), open(OPTS["json"], "w"), indent=1)
    return 0 if allok and pre_ok else 1


# ----------------------------------------------------------------------------------------------- the offset against the series
def series_c(M, kmax=7):
    """|c_k(0)|_1, k = 1..kmax, of b8m_formal's series (the gauge c_k(1) = 0 for every k) at the centre of the M = 3 box / of M = 1"""
    ctx.prec = AT.BF.PREC
    if M == 1:
        F, om = MF.params("0", "0", M=1)
    else:
        F, om, _ = C3.box_params("point")
    fs = MF.formal(kmax, F, om, M=M)
    out = {}
    for kk in range(1, kmax + 1):
        s = arb(0)
        for nu, p in fs["c"][kk].items():
            co = p.coeffs()
            s += abs(co[0]) if co else arb(0)
        out[kk] = float(s.mid())
    return out


def cmd_c5(M_list):
    res = {}
    for M in M_list:
        res[M] = series_c(M)
        print(f"M = {M}: |c_k(0)|_1, k = 1..7: " + ", ".join(f"{v:.5g}" for v in res[M].values()))
    for M in M_list:
        print(f"M = {M}: |c_5(0)|_1 = {res[M][5]:.5e}; ratios c6/c5 = {res[M][6] / res[M][5]:.2f}, c7/c6 = {res[M][7] / res[M][6]:.2f}")
    if len(M_list) == 2:
        print(f"|c_5(0)|_1(M = 3) / |c_5(0)|_1(M = 1) = {res[3][5] / res[1][5]:.3f}")
    if OPTS.get("out"):
        json.dump({str(M): res[M] for M in res}, open(OPTS["out"], "w"), indent=1)
    return 0


def load_recs(path):
    return [json.loads(l) for l in open(path) if l.strip()]


def cmd_d0check(M):
    L0 = POS[1]
    dmax = float(OPTS.get("d0max", D0MAX))
    if MUT == "d0req":
        dmax = dmax / 100
    recs = [r for r in load_recs(OPTS["rec"]) if r["L0"] == L0 and r.get("M", 3) == M and r.get("closes") and not r.get("mutate")]
    if not recs:
        print(f"no closing record at ln n = {L0}")
        return 2
    r = recs[-1]
    d0 = r["diag"]["d0"]
    c5 = series_c(M)
    n = float(la.exp(arb(L0)))
    series = c5[5] * (1 + c5[6] / c5[5] / n + c5[7] / c5[5] / n ** 2)       # |c_5| + the next terms, as the review's estimate
    ok = True
    print(f"M = {M}, ln n = {L0}: certified d0 = {d0:.5e}; series |c_5(0)|_1 = {c5[5]:.5e} (with the next two orders {series:.5e})")
    print(f"  d0 / series = {d0 / series:.2f}  (a value below 1 would be an error)")
    ok &= d0 >= series
    print(f"  d0 <= {dmax:.3g} (required): {d0 <= dmax}")
    ok &= d0 <= dmax
    print(f"  r4 (explicit rho_4 part) = {r['diag']['r4']:.5e}")
    return 0 if ok else 1


# ----------------------------------------------------------------------------------------------- csv
def cmd_csv():
    out, ins = POS[1], POS[2:]
    rows, seen = [], {}
    for p in ins:
        for r in load_recs(p):
            key = (r.get("M", 1), r["L0"], r.get("mutate") or "")
            if key in seen and ("lip" in r or "lip" not in seen[key]):   # one row per (M, ln n, mutation); the record with the Lipschitz result wins
                rows.remove(seen[key]["row"])
            elif key in seen:
                continue
            row = dict(M=r.get("M", 1), L0=r["L0"], box=r.get("box", ""), closes=r.get("closes"), d0=r.get("diag", {}).get("d0", ""),
                       r4=r.get("diag", {}).get("r4", ""), NL=r["kernel"].get("NL", ""), etaL=r["kernel"].get("etaL", ""),
                       sstar=r["kernel"].get("sstar", ""), gN0=r["kernel"].get("gN0", ""), gF=r["kernel"].get("gF", ""),
                       theta=r.get("lip", {}).get("theta", ""), mutate=r.get("mutate") or "")
            for s in ("V", "S", "b", "c"):
                for b in ("N0", "Na", "L", "Nb", "F"):
                    row[f"h_{s}.{b}"] = r.get("hyp", {}).get(f"{s}.{b}", "")
            row["h_Sp"] = r.get("hyp", {}).get("Sp", "")
            row["ratio_max"] = max(r["ratio"].values()) if r.get("ratio") else ""
            rows.append(row)
            seen[key] = dict(row=row, **({"lip": 1} if "lip" in r else {}))
    rows.sort(key=lambda x: (x["M"], x["mutate"], float(x["L0"])))
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{out}: {len(rows)} rows")
    return 0


# ----------------------------------------------------------------------------------------------- the series remainder against h
def cmd_direct():
    """The series remainder in the gauge c_k(1) = 0 (the light-cone gauge, every order) at points of the sector and of the disc L, against
    the closing h of the record: numerical evidence that the bounds are not below the true remainder (b8m3_review_direct.py's check, with L)"""
    import mpmath as mp
    import b8m3_review_direct as DR
    mp.mp.dps = 50
    Ls = POS[1].split(",")
    recs = {r["L0"]: r for r in load_recs(OPTS["rec"]) if r.get("closes") and r.get("M", 3) == 3 and (r.get("mutate") or "") == (MUT if MUT == "rho2L" else "")}
    kp = int(OPTS.get("kp", "9"))
    P, Mm, be, c, mod, omg = DR.series(kp, lightcone_all=True)
    VF, SF, bF, cF, DF = DR.reduced(P, Mm, be, c, kp)
    VT, ST, bT, cT, DT = DR.reduced(P, Mm, be, c, DR.K)
    O, E = DR.O, DR.E
    RV = {m: VF[m] - VT[m] for m in O}
    RS = {m: SF[m] - ST[m] for m in O}
    Rb = {k_: bF[k_] - bT[k_] for k_ in E}
    Rc = {k_: cF[k_] - cT[k_] for k_ in E}
    om = mp.mpf((DR.W0 * DR.WF).numerator) / (DR.W0 * DR.WF).denominator
    over = 0
    allrows = []
    for L in Ls:
        if L not in recs:
            print(f"no closing record at ln n = {L}")
            return 2
        hy = recs[L]["hyp"]
        n, ep = mp.exp(mp.mpf(L)), mp.exp(-mp.mpf(L))
        pts = DR.points(mp.mpf(L))
        # the disc: x = 1 + t e^{i phi}, t in {0.0125, 0.0249}, phi in (0, pi), and x = 1 + 0.0249 on the axis
        for t in ("0.0125", "0.0249"):
            for phi in ("0.0", "0.5", "1.0", "1.57", "2.1", "2.8", "3.14159"):
                xv = 1 + mp.mpf(t) * mp.expj(mp.mpf(phi))
                pts.append((abs(xv), mp.arg(xv), xv))
        worst = {}
        for pt in pts:
            if len(pt) == 3:
                r, a, xv = pt
            else:
                r, a = pt
                xv = r * mp.expj(a)
            # every band whose closed region holds the point (the radii 0.05, 1.5, 20 belong to two bands)
            bands = []
            if abs(xv - 1) <= mp.mpf("0.025"):
                bands = ["L"]
            else:
                tol = mp.mpf("1e-12")
                if r <= mp.mpf("0.05") + tol:
                    bands.append("N0")
                if mp.mpf("0.05") - tol <= r <= mp.mpf("1.5") + tol:
                    bands.append("Na")
                if mp.mpf("1.5") - tol <= r <= 20 + tol:
                    bands.append("Nb")
                if r >= 20 - tol:
                    bands.append("F")
            rho = (1 + r) ** 2 / n
            th = r / (1 + r)
            vV, vS, vb, vc = (DR.evv(d, ep, xv, k_) for d, k_ in ((RV, O), (RS, O), (Rb, E), (Rc, E)))
            VK, SK, bK, cK = (DR.evv(d, ep, xv, k_) for d, k_ in ((VT, O), (ST, O), (bT, E), (cT, E)))
            q = DR.qop(ep, xv, om, VK, SK, bK, cK)
            rbh = vb - q * vS
            for band in bands:
                rt = dict(V=DR.l1(vV) / (hy[f"V.{band}"] * rho ** 5), S=DR.l1(vS) / (hy[f"S.{band}"] * th * rho ** 5),
                          b=DR.l1(rbh) / (hy[f"b.{band}"] * th * rho ** 5), c=DR.l1(vc) / (hy[f"c.{band}"] * rho ** 5))
                for key, v in rt.items():
                    kk = (band, key)
                    worst[kk] = max(worst.get(kk, 0), float(v))
        for kk, v in sorted(worst.items()):
            over += v >= 1
            allrows.append((L, kk, v))
        print(f"ln n = {L}: largest |R|/bound per band and component: " + ", ".join(f"{b}.{c} {v:.3e}" for (b, c), v in sorted(worst.items())), flush=True)
    print("ALL RATIOS BELOW 1" if not over else f"{over} (band, component) pairs at or above 1")
    return 1 if over else 0


def main():
    ctx.prec = AT.BF.PREC          # set when run, not on import
    setup_mut()
    cmd = POS[0] if POS else ""
    M = int(OPTS.get("M", "3"))
    if cmd == "scan":
        return cmd_scan(M)
    if cmd == "lip":
        return cmd_lip(M)
    if cmd == "m1check":
        return cmd_m1check()
    if cmd == "exponents":
        return cmd_exponents(M)
    if cmd == "check":
        return cmd_check(M)
    if cmd == "monotone":
        return cmd_monotone(M)
    if cmd == "c5":
        return cmd_c5([1, 3])
    if cmd == "d0check":
        return cmd_d0check(M)
    if cmd == "csv":
        return cmd_csv()
    if cmd == "direct":
        return cmd_direct()
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
