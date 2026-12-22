#!/usr/bin/env python3
"""B8's bootstrap in arc mode at M = 3 over the parameter box of A(3)'s certified zero (#364, proof/B3_scope.md 15).

The statement certified (arc mode only, K = 4, kappa = 0.3, delta = 0.05, x_F = 20, r_1 = 0.05, gamma = 0.3): for every
(A, omega/omega_inf, B_3, C_3) in the complex polydisc BOX and every n >= e^L, the centre-regular solution of the M = 3 model
(p, m on {+-1, +-3}; b, c on {0, +-2, +-4}), normalized by c(0) = c^K(0) + d with |d|_1 <= d0 n^-(K+1), continues analytically to
D_n^arc = {|x| <= n^gamma, 0 <= arg x <= pi/4 + kappa/2} minus the disc |x - 1| < delta/2, with |R_V| <= h_V rho^(K+1),
|R_S| <= h_S theta rho^(K+1), |R_beta - q R_S| <= h_b theta rho^(K+1), |R_c| <= h_c rho^(K+1).  The code is b8m_scan.py's loop on
b8m_bounds.py's bound algebra, with the atoms of b8_gain.atoms_M over the box (the first implementation; b8m3_ref.py is the second).

    python3 b8m3_cert.py scan L0,L0,... --box=NAME|R [--d0=0] [--K=4] [--json=f] [--out=f]
        BOX: `zero` (the enclosure of A(3)'s zero, A_M.md), `uniq` (the hull of the Krawczyk parallelepiped, half-widths
        1e-10, 1e-10, 3.9e-11, 2.5e-12), `point` (the centre), or a number R (half-width R in every parameter, real and
        imaginary part).  Writes one record per L0 (closing h, P(h)/h, kernel constants, the box).
    python3 b8m3_cert.py monotone --json=f [--grid=...]     P_n(h) < h at larger n with the closing h of each record
    python3 b8m3_cert.py widths L0 --radii=1e-10,... [--json=f]    the closure at L0 over boxes of growing width
    python3 b8m3_cert.py check                              the box contains the zero, the profile equals b8_gain's; controls
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPTS.get("mutate", "")
sys.argv = [a for a in sys.argv if not a.startswith("--mutate=")]       # b8_gain refuses names it does not know
from flint import acb, arb, fmpq, ctx                                     # noqa: E402
import b8_gain as BG                                                      # noqa: E402
import b8m_atoms as AT                                                    # noqa: E402
import b8m_bounds as MB                                                   # noqa: E402
import b8m_formal as MF                                                   # noqa: E402
if MUT in ("drop_harmonic", "det_sign"):
    BG.MUT = MUT
ctx.prec = AT.BF.PREC

CENTRE = BG.CENTRES[3]                       # A, omega/omega_inf, B_3, C_3 (b5_numeric.CENTRES, A(3)'s refined zero)
# the enclosure of A(3)'s zero and the hull of its uniqueness parallelepiped (proof/A_M.md 6.4, `data/A_M_box_M3_1e-10.json`)
ZERO = [("2.72647588563034", "2.72647588563142"), ("1.01560309485744", "1.01560309485803"),
        ("0.144419478469929", "0.144419478470225"), ("0.0110874258881082", "0.0110874258881252")]
UNIQ = ["1.0e-10", "1.0e-10", "3.9e-11", "2.5e-12"]


def q(s):
    """an exact rational from a decimal string"""
    from fractions import Fraction
    f = Fraction(s)
    return fmpq(f.numerator, f.denominator)


def radii(spec):
    """half-widths (r_A, r_w, r_B, r_C) of a box name, as decimal strings rounded up"""
    if spec == "point":
        return ["0"] * 4
    if spec == "uniq":
        return list(UNIQ)
    if spec == "zero":
        out = []
        for c, (lo, hi) in zip(CENTRE, ZERO):
            d = max(q(c) - q(lo), q(hi) - q(c))
            out.append(_up(d))
        return out
    return [spec] * 4


def _up(d):
    """a decimal string >= the rational d (4 significant digits, rounded up)"""
    from fractions import Fraction
    f = Fraction(int(d.p), int(d.q))
    e = 0
    while f < 1000:
        f *= 10
        e += 1
    return f"{int(f) + 1}e-{e}"


def box_params(spec, scale=1.0):
    """(F, omega, radii) of the box in B8's convention (F_{+-1} = A/2, F_{+-3} = (-B -+ i C)/2, omega = omega_inf (omega/omega_inf))"""
    rs = [str(float(r) * scale) if scale != 1.0 else r for r in radii(spec)]

    def sq(c, r):
        return acb(arb(c, 0) if r == "0" else arb(arb(c).mid(), arb(r)), arb(0) if r == "0" else arb(0, arb(r)))
    A, w, B, C = (sq(c, r) for c, r in zip(CENTRE, rs))
    I = acb(0, 1)
    h = acb(1) / 2
    F = {1: A * h, -1: A * h, 3: (-B - I * C) * h, -3: (-B + I * C) * h}
    om = acb(MF.W0()) * w
    return F, om, rs


def scan_one(at, K, L, outer, kw, slacks, eps, down, iters, d0, b0=None):
    """one L0 of b8m_scan.py's loop; returns (record, fixed point)"""
    MB.OPTS["d0"] = str(d0)
    g = MB.Geo(K, repr(L), atoms=at, outer=outer, **kw)
    rec = dict(K=K, L0=L, outer=g.outer, rho_max=float(g.rho_max), d0=str(d0))
    b = b0 or dict(V=arb(0), S=arb(0), b=arb(0), c=arb(0))
    try:
        k = MB.known(g)
        kc = MB.kernel_consts(g, k)
        rec["kernel"] = {a: float(v) for a, v in kc.items()}
        diffs = []
        for it in range(iters):
            nb, _ = MB.improve(g, k, kc, b)
            rel = max(abs(float(nb[s]) - float(b[s])) / (1e-30 + float(nb[s])) for s in b)
            diffs.append(rel)
            b = nb
            if rel < 1e-5 or any(float(v) > 1e40 for v in b.values()):
                break
        rec["iters"] = it + 1
        rec["last_rel_changes"] = diffs[-3:]
        rec["b_fixed"] = {s: float(v) for s, v in b.items()}
        rec["closes"] = None
        for sl in slacks:
            h = {s: MB.up(b[s] * sl) for s in b}
            ok = False
            try:
                for st in range(down):
                    Pt, dg = MB.improve(g, k, kc, h, verbose=True)
                    Th = {s: MB.up(Pt[s] * (1 + eps)) for s in b}
                    if all(Th[s] <= h[s] for s in b):
                        ok = all(Pt[s] < h[s] for s in b)
                        break
                    h = Th
            except ValueError:
                continue
            if ok:
                rec["closes"] = float(sl)
                rec["down_steps"] = st
                rec["hyp"] = {s: float(v) for s, v in h.items()}
                rec["hyp_exact"] = {s: v.str(30, radius=False) for s, v in h.items()}
                rec["P_hyp"] = {s: float(v) for s, v in Pt.items()}
                rec["ratio"] = {s: float(Pt[s] / h[s]) for s in b}
                rec["diag"] = {a: float(v) for a, v in dg.items()}
                break
    except ValueError as ex:
        rec["fail"] = str(ex)
        b = dict(V=arb(0), S=arb(0), b=arb(0), c=arb(0))
    rec["_h"] = h if rec.get("closes") else None
    rec["_g"] = g
    return rec, b


def make_atoms(K, spec, scale=1.0):
    F, om, rs = box_params(spec, scale)
    t0 = time.time()
    at = BG.atoms_M(K, 3, F, om)
    ok0, rc = BG.centre_zeros_M(K, 3)
    if not ok0:
        sys.exit("structural zeros of Lemma F fail at the centre: " + str(rc))
    return at, rs, time.time() - t0


def write_json(path, recs):
    if path:
        import flint
        meta = dict(python_flint=flint.__version__, flint=getattr(flint, "__FLINT_VERSION__", None), prec=ctx.prec,
                    utc=time.strftime("%Y-%m-%d %H:%M", time.gmtime()), argv=sys.argv[1:])
        with open(path, "w") as fh:
            json.dump(dict(meta=meta, records=recs), fh, indent=1)


def cmd_scan():
    K = int(OPTS.get("K", "4"))
    Ls = [float(v) for v in POS[1].split(",")]
    spec = OPTS.get("box", "uniq")
    d0 = OPTS.get("d0", "0")
    outer = OPTS.get("outer", "arc")
    kw = {k: OPTS[k] for k in ("kappa", "kappa1", "gamma0", "delta", "xF", "r1") if k in OPTS}
    slacks = [arb(s) for s in OPTS.get("slacks", "1.1,1.5").split(",")]
    at, rs, tat = make_atoms(K, spec, float(OPTS.get("scale", "1")))
    recs, b, t0 = [], None, time.time()
    for L in Ls:
        # cold start at every L0: a warm start from a non-closing iterate (b8m_scan.py does that) can fail at an L0 that closes
        rec, _b = scan_one(at, K, L, outer, kw, slacks, arb(OPTS.get("eps", "0.01")), int(OPTS.get("down", "25")),
                           int(OPTS.get("iters", "120")), d0, None)
        rec.pop("_h", None)
        rec.pop("_g", None)
        rec.update(M=3, box=spec, box_radii=rs, atoms_time=round(tat, 1), time=round(time.time() - t0, 1))
        print(json.dumps(rec), flush=True)
        if OPTS.get("out"):
            with open(OPTS["out"], "a") as fh:
                fh.write(json.dumps(rec) + "\n")
        recs.append(rec)
    write_json(OPTS.get("json"), recs)
    return 0 if all(r.get("closes") for r in recs) else 1


def kw_of():
    return {k: OPTS[k] for k in ("kappa", "kappa1", "gamma0", "delta", "xF", "r1") if k in OPTS}


def cmd_monotone():
    """P_n(h) < h at larger n with the closing h of L0: the preconditions of the monotonicity argument, then the sampled check"""
    K = int(OPTS.get("K", "4"))
    L0 = float(POS[1])
    spec = OPTS.get("box", "uniq")
    d0 = OPTS.get("d0", "0")
    outer = OPTS.get("outer", "arc")
    at, rs, _ = make_atoms(K, spec)
    D = at[0]
    # (1) every atom the algebra evaluates at n_0 has e-order j >= 0 (a term c n^-j with j < 0 would grow with n)
    pre = {}
    for nm in ("Neta", "det-1", "Gamma", "xNeta'", "x(xNeta')'", "xdet'", "x(xdet')'", "xGamma'", "x(xGamma')'"):
        pre[nm] = min(j for (j, m) in D[nm]["coef"])
    print("precondition: smallest e-order j of the atoms whose region cells are evaluated at n_0:", pre, flush=True)
    rec, _ = scan_one(at, K, L0, outer, kw_of(), [arb(1.1), arb(1.5)], arb("0.01"), 25, 120, d0)
    h = rec.pop("_h")
    rec.pop("_g")
    if h is None:
        print("no closure at L0", rec.get("fail"))
        return 1
    grid = [float(v) for v in OPTS.get("grid", "0.5,1,2,5,10,30,100,1000").split(",")]
    if MUT == "nmono":                                   # control: LOWER n than the one the closure was proved at
        grid = [-g for g in grid[:3]]
    out, ok = [], True
    for dl in grid:
        L = L0 + dl
        try:
            g = MB.Geo(K, repr(L), atoms=at, outer=outer, **kw_of())
            k = MB.known(g)
            kc = MB.kernel_consts(g, k)
            Pt, _ = MB.improve(g, k, kc, h)
            good = all(Pt[s] < h[s] for s in h)
            ratio = {s: float(Pt[s] / h[s]) for s in h}
        except ValueError as ex:
            good, ratio = False, str(ex)
        print(f"L0 = {L0}, h of L0; at ln n = {L}: P(h)/h = {ratio}: {'< h' if good else 'NOT < h'}", flush=True)
        out.append(dict(L=L, ratio=ratio, ok=good))
        ok &= good
    pre_ok = all(v >= 0 for v in pre.values())
    print(f"monotonicity: preconditions {'hold' if pre_ok else 'FAIL'}, P_n(h) < h at all {len(grid)} larger n: {ok}")
    write_json(OPTS.get("json"), dict(L0=L0, box=spec, d0=d0, precondition=pre, checks=out, ok=bool(ok and pre_ok)))
    return 0 if ok and pre_ok else 1


def cmd_widths():
    K = int(OPTS.get("K", "4"))
    L0 = float(POS[1])
    d0 = OPTS.get("d0", "0")
    outer = OPTS.get("outer", "arc")
    recs = []
    for r in OPTS["radii"].split(","):
        at, rs, tat = make_atoms(K, r)
        rec, _ = scan_one(at, K, L0, outer, kw_of(), [arb(1.1), arb(1.5)], arb("0.01"), 25, 120, d0)
        rec.pop("_h", None)
        rec.pop("_g", None)
        rec.update(M=3, box=r, box_radii=rs, atoms_time=round(tat, 1))
        print(json.dumps(rec), flush=True)
        recs.append(rec)
    write_json(OPTS.get("json"), recs)
    return 0 if all(r.get("closes") for r in recs) else 1


def cmd_check():
    """(1) the box contains A(3)'s zero enclosure; (2) its centre profile is b8_gain's; (3) the atoms over the box enclose the
    exact atoms of b8m3_ref.py at a rational point of the box and are within 1% of them.  Controls: --mutate=
    box_shrink (radii / 10^3: the zero is no longer inside), drop_harmonic, det_sign (atoms_M mutated), forcing (tau_D x 1.1)."""
    import mpmath as mp
    import b8m3_ref as REF
    from fractions import Fraction
    K = int(OPTS.get("K", "4"))
    spec = OPTS.get("box", "uniq")
    ok = True
    # (1) the zero enclosure inside the box, exactly
    rs = radii(spec)
    if MUT == "box_shrink":
        rs = [f"{float(r) / 1e3:.6e}" for r in rs]
    inside = []
    for c, (lo, hi), r in zip(CENTRE, ZERO, rs):
        rr = q(r)
        inside.append(bool(q(c) - rr <= q(lo) and q(hi) <= q(c) + rr))
    print(f"(1) the box {spec} (half-widths {rs}) contains the enclosure of A(3)'s zero in each parameter: {inside}")
    ok &= all(inside)
    # (2) the profile at the centre against b8_gain.profile
    F0, om0, _ = box_params("point")
    Fb, omb = BG.profile(3)
    d = max([float(abs(F0[m] - Fb[m]).upper()) for m in F0] + [float(abs(om0 - omb).upper())])
    print(f"(2) centre profile against b8_gain.profile(3): {d:.2e}")
    ok &= d < 1e-60
    # (3) the box atoms enclose the exact atoms at a rational point of the box, and are tight
    mp.mp.dps = 80
    wf = mp.mpf(CENTRE[1])
    omc = MF.W0()
    om_dec = (omc * arb(CENTRE[1])).str(30, radius=False)
    fr = lambda s_: Fraction(str(s_))
    pt = dict(A=(fr("2.72647588563"), Fraction(0)), B=(fr("0.14441947847"), Fraction(0)), C=(fr("0.011087425888"), Fraction(0)),
              om=(fr(om_dec), Fraction(0)))
    Fq = REF.point_F(3, pt)
    D2, C2, info = REF.atoms_ref(3, Fq, pt["om"], K)
    at, _, _ = make_atoms(K, spec)
    D1 = at[0]
    if MUT == "forcing":
        D1["tauD"]["coef"] = {k: v * arb("1.1") for k, v in D1["tauD"]["coef"].items()}
    worst_lo, worst_hi, bad, where_hi = mp.mpf(1), mp.mpf(1), "", ""
    for name, t2 in D2.items():
        a = D1.get(name)
        t1 = a["coef"] if a is not None else {}
        top = max(list(t2.values()) + [mp.mpf(0)])
        for k, v in t2.items():
            if v < top * mp.mpf("1e-40"):
                continue
            if k not in t1:
                bad = f"{name}{k} missing in the box atoms"
                worst_lo = mp.mpf(0)
                continue
            u = mp.mpf(t1[k].upper().str(40, radius=False))
            r_ = u / v
            if r_ < worst_lo:
                worst_lo, bad = r_, f"{name}{k}: box upper end / exact = {mp.nstr(r_, 6)}"
            if r_ > worst_hi:
                worst_hi, where_hi = r_, f"{name}{k} (exact {mp.nstr(v, 3)}, {mp.nstr(v / top, 2)} of the table's largest)"
        for k, w in t1.items():
            if k not in t2 and w > top * arb("1e-6"):          # smaller extras are ball noise of an identically zero entry
                bad = f"{name}{k} in the box atoms only"
                worst_hi = mp.inf
    enc = worst_lo >= 1
    tight = worst_hi < mp.mpf("1.01")
    print(f"(3) box atoms against b8m3_ref.py at a rational point of the box: smallest upper end / exact {mp.nstr(worst_lo, 8)} "
          f"({'encloses' if enc else 'DOES NOT ENCLOSE'} {bad}), largest {mp.nstr(worst_hi, 8)} ({'within 1%' if tight else 'NOT within 1%'}; at {where_hi})")
    ok &= bool(enc and tight)
    print("CHECK OK" if ok else "CHECK FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    cmd = POS[0] if POS else ""
    if cmd == "check":
        sys.exit(cmd_check())
    if cmd == "monotone":
        sys.exit(cmd_monotone())
    if cmd == "widths":
        sys.exit(cmd_widths())
    if cmd == "scan":
        sys.exit(cmd_scan())
    print(__doc__)
    sys.exit(2)
