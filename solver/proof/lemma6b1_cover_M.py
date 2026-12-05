#!/usr/bin/env python3
"""Lemma 6b_1 for M harmonics (proof/A_lemmas_M.md section 5): y+ is analytic on the annular sector
    A1 = { u_in <= |u| <= u_out, -3pi/4 <= arg u <= 0 }   (u = 1/xi^2; default 25 <= |u| <= 260, 0.062 <= |xi| <= 0.2)
for every x in the parameter box X, by the covering of proof/A_certify.md section 12 with validated Taylor discs.
Rigorous (ball arithmetic) where the runs and the check pass.

What carries over verbatim from M = 1 (lemma6b1_cover.py): the geometry (rows of polar tiles, the disc-in-tile and
overlap conditions C2-C8), lemma G (gluing) and the check code itself: `check` here calls lemma6b1_cover.check
unchanged, with its design and run directory pointed at this module's. What changes: the system (lemma6_usys_M.SysUM,
nd = 2(M + 1) + (M + 2) components), the disc lemma (lemma6b1_disc_M.certify, the same lemma), the start box (the
old sector lemma of fixed_point_M over X, diag splitting) and G0, whose radius comes from lemma S at M harmonics
(lemma6_sector_M.py): G0 = { |u| > g0, -3pi/4 - 0.4 < arg u < 0 } with g0 = 1/(R+ sin 0.4) (257 for R+ = 0.01), and
the disc radii and orders, set by the distance to the singularities of y+ (lemma6b1_estimate_M.py).

    python3 lemma6b1_cover_M.py design --M=3                  rows and tiles (no computation)
    python3 lemma6b1_cover_M.py probe --M=3                   NOT rigorous: discs at double-precision centre values
                                                              (inflated boxes), to choose disc radii and orders
    python3 lemma6b1_cover_M.py ray --M=3 [--h=1e-6]          start box and the Lohner run along the start ray
    python3 lemma6b1_cover_M.py row --M=3 --j=J [--h=1e-6]    arc j: Lohner run and its disc certificates
    python3 lemma6b1_cover_M.py rows --M=3 [--from=J] [--only=J1,J2]   every row not yet saved
    python3 lemma6b1_cover_M.py check --M=3 [--h=1e-6] [--json=f.json] [--drop=j,k]
    python3 lemma6b1_cover_M.py mutate --M=3 [--j=J]          the fast term with the wrong sign in every disc of row j:
                                                              no disc may be certified
    python3 lemma6b1_cover_M.py ray --c1 ...                 the C^1 (mean-value) ray run: centre trajectory plus the
                                                              parameter-derivative columns; the rows continue from its
                                                              saved Lohner states (use this mode at M >= 3)
    python3 lemma6b1_cover_M.py c1check --M=3 [--mutate=nov]   planted truth for the C^1 sets (double precision): y+ at
                                                              x^ and x^ +- h e_i must lie in the saved sets; with nov
                                                              (derivative columns dropped) the off-centre points must not
                                                              lie in them. The sets are inflated by c1_tol(h); --c1tol=T
                                                              replaces it (1e-11, the earlier fixed value, fails the
                                                              control at h <= 1e-11)
Runs are saved in lemma6b1_runs_M<M><tag>/ (ray.json, row_JJ.json).
check also fails, exit 3, if G0's radius is not justified by lemma S (g0 >= 1/(R+ sin 0.4) at R+ = rp^2, and lemma S
holding at rp over the centre +- 1e-6; --mutate=g0 takes 0.99 g0, --rp=0.3 another rp) or if the runs were made with
different Lohner orders (ray.json and the rows record lohner_order). #1155.
Every command takes --x=A,wf,B3,C3,.. (the box centre, decimal strings; default the stored hier.py zero, recorded in
ray.json and checked by the rows and by `check`, which fails, exit 3, if ray.json's centre is not the centre in force
digit for digit) and --tag=_name (a separate run directory), for running on the point certificate's own box: e.g.
--x=<its p^> --h=1e-9 --tag=_cert (an axis-aligned box containing its tilted box).
"""
import json
import math
import os
import sys
import time
from decimal import Decimal

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import validated_int as VI  # noqa: E402
import lemma6_common  # noqa: E402
lemma6_common.install()            # a-priori inflation with a common floor (see lemma6_common.py)
import lemma6b1_cover as LC  # noqa: E402
import lemma6_usys_M as UM  # noqa: E402
import lemma6b1_disc_M as LDM  # noqa: E402
import lemma6_sector_M as L6SM  # noqa: E402
import fixed_point_M as FPM  # noqa: E402
from flint import arb, acb, acb_mat, ctx  # noqa: E402
import la  # noqa: E402

STORED_ZERO = {k: list(v) for k, v in FPM.ZEROS.items()}   # the centre when --x is not given

ORDER = 12
DISC_PREC = 128
GRID = 2.0 ** -30
# per M: the first row radius rho0 (> g0), the annulus, G0's radius (from lemma S), the parameter box half-width
CONF = {
    1: dict(rho0=262, u_in=25, u_out=260, g0="257", rp="0.1"),
    3: dict(rho0=262, u_in=25, u_out=260, g0="257", rp="0.1"),     # lemma S at R+ = 0.01 holds at M = 3 (lemma6_sector_M.py)
    5: dict(rho0=405, u_in=25, u_out=260, g0="402", rp="0.08"),    # R+ = rp^2 = 0.0064 at M = 5 (g0 >= 401.2)
}


TAG = ""                            # --tag: a separate run directory (e.g. for the point certificate's own box)
RUNSDIR = None                      # --runsdir=PATH: the run directory itself (copies of runs, for the controls)


def ray_centre_problem(M, ray):
    """None if ray.json's centre is the centre in force (FPM.ZEROS[M]: the stored zero, or --x = the certificate's p^),
    else the reason it is not. The centre is compared digit for digit as the decimal strings the run recorded; a ray.json
    that records none (runs saved before it did) is accepted only for the stored zero, never for another --x."""
    xs = list(FPM.ZEROS[M])
    if "x" not in ray:
        return None if xs == STORED_ZERO[M] else \
            "ray.json records no centre, so it was made at the stored zero, and --x is another centre"
    if list(ray["x"]) != xs:
        return f"ray.json's centre {','.join(ray['x'])} is not the centre in force {','.join(xs)}"
    return None


def g0_problem(M, h, g0=None, rp=None):
    """None if G0's radius is justified by lemma S, else the reason it is not (#1155). G0 = {|u| > g0, ...} is covered by
    lemma S on D at R+ = rp^2 only if g0 >= 1/(R+ sin a), a = lemma6b1_cover.G0_ANG (the SSH annulus: g0 = 401.2 for
    R+ = 0.0064, a = 0.4), and lemma S holds
    at rp in k = 20 powers over a box that contains the cover's own (the centre in force +- h, inside the centre +- 10^-6
    that lemma 6a uses). g0 and rp default to CONF's; the arguments are for the mutations."""
    cf = CONF[M]
    g0 = arb(cf["g0"] if g0 is None else g0)
    rp = cf["rp"] if rp is None else rp
    ctx.prec = 320
    ang = LC.G0_ANG
    need = 1 / (arb(rp) ** 2 * la.sin(arb(ang)))
    if not (g0 - need).lower() >= 0:
        return f"G0's radius {g0.str(6)} is below 1 / (R+ sin {ang}) = {need.str(8)} for R+ = {rp}^2"
    # the half-widths as the decimals given: a box radius is a 30-bit mag rounded up, so decimals 1e-10 apart share one,
    # and the two mags would call h = 1.0000000001e-6 inside lemma S's 1e-6 (lemma6_sector_M.xs_of: arb(v, arb("1e-6")))
    if not Decimal(h) <= Decimal("1e-6"):
        return f"the cover's half-width {h} is not inside lemma S's box centre +- 1e-6"
    try:
        S = L6SM.lemma_S_M(M, rp, 20, "1e-6", verbose=False)
    except ValueError as e:
        return f"lemma S at rp = {rp} is not established ({e})"
    if not S["ok"]:
        return f"lemma S at rp = {rp}, k = 20, over the centre +- 1e-6 does not hold"
    return None


def run_orders(M, ray):
    """{file: its recorded Lohner order, or None} for ray.json and each row file that exists (#1155)"""
    seen = {"ray.json": ray.get("lohner_order")}
    for rw in design(M):
        f = os.path.join(runs_dir(M), f"row_{rw['j']:02d}.json")
        if os.path.exists(f):
            seen[f"row_{rw['j']:02d}.json"] = json.load(open(f)).get("lohner_order")
    return seen


def orders_problem(M, ray):
    """None if every run used the same Lohner order, else the reason (#1155). ray.json and the row files made since
    then carry lohner_order; a stored run that does not was made at ORDER, so it differs from a run at another order."""
    seen = run_orders(M, ray)
    used = {k: ORDER if v is None else v for k, v in seen.items()}
    if len(set(used.values())) > 1:
        return "the runs were made with different Lohner orders: " + ", ".join(
            f"{k} {used[k]}" if seen[k] is not None else f"{k} not recorded (made at ORDER = {ORDER})" for k in seen)
    return None


def runs_dir(M):
    return RUNSDIR or os.path.join(HERE, f"lemma6b1_runs_M{M}{TAG}")


def disc_params(M, rho):
    """(disc radius r, Taylor order n) by row radius; M = 1 is lemma6b1_cover.disc_params. M >= 3: y+ is larger and
    its singularities nearer at the inner rows (lemma6b1_estimate_M.py: 12.7 against 15 at 25 e^{-3 i pi/4}), so the
    inner rows use smaller discs (chosen with `probe`, lemmas_M_runs/probe_M3.log)."""
    if M == 1:
        return LC.disc_params(rho)
    if rho >= 100:
        return 24, 70
    if rho >= 50:
        return 16, 60
    if rho >= 32:
        return 10, 50
    return 6, 50                     # probe: r = 8 fails at 25.96 e^{-3 i pi/4} (Lam 1.34), r = 6 passes (Lam 0.20)


def design(M):
    """lemma6b1_cover.design with this M's disc parameters and first row (the same construction, verbatim)"""
    cf = CONF[M]
    rows = []
    rho = float(cf["rho0"])
    pi34 = 3 * math.pi / 4
    while True:
        r, n = disc_params(M, rho)
        dl = 0.6 * r
        ca = 1 - ((0.92 * r) * (0.92 * r) - dl * dl) / (2 * rho * (rho + dl))
        amax = la.acos(ca)
        K = math.ceil(pi34 / (1.6 * amax))
        dphi = pi34 / K
        alpha = 0.6 * dphi
        tks = [round(k / K / GRID) * GRID for k in range(K + 1)]
        rows.append(dict(j=len(rows), rho=rho, r=r, n=n, a=rho - dl, b=rho + dl, K=K, alpha=alpha, t=tks))
        if rho - dl < cf["u_in"] - 0.5:
            break
        rn = rho - dl
        for _ in range(50):
            rr, _n = disc_params(M, rn)
            dn = 0.6 * rr
            rn_new = (rho - dl) + 0.15 * min(dl, dn) - dn
            if abs(rn_new - rn) < 1e-9:
                break
            rn = rn_new
        rho = round(rn, 3)
    return rows


class patched_check:
    """point lemma6b1_cover.check at this M's design, run directory and G0 (its code is used unchanged)"""

    def __init__(self, M):
        self.M = M

    def __enter__(self):
        cf = CONF[self.M]
        self.saved = (LC.design, LC.RUNS, LC.U_IN, LC.U_OUT, LC.G0_RAD, LC.RHO0)
        LC.design = lambda: design(self.M)
        LC.RUNS = runs_dir(self.M)
        LC.U_IN, LC.U_OUT, LC.G0_RAD, LC.RHO0 = cf["u_in"], cf["u_out"], cf["g0"], cf["rho0"]
        return self

    def __exit__(self, *exc):
        (LC.design, LC.RUNS, LC.U_IN, LC.U_OUT, LC.G0_RAD, LC.RHO0) = self.saved


def maxrad(X, nd):
    return max(VI.rad_of(z) for z in X[:nd])


def params(M, h):
    ctx.prec = 320
    xs = FPM.ZEROS[M]
    xb = [arb(v, arb(h)) if float(h) > 0 else arb(v) for v in xs]
    return xb, FPM.W0() * xb[1]


def start_box(M, old, w, A, u0):
    """box (SysUM variables) containing y+(u0) for every x in X, from the old sector lemma over X"""
    P, Q, C, k, rho, wts, comps = (old[x] for x in ("P", "Q", "C", "k", "rho", "wts", "comps"))
    z = 1 / u0
    umin = abs(u0).lower()
    if not arb(umin) >= arb(100):
        raise ValueError("start point outside |u| >= 100 (the old sector lemma's radius 0.1)")
    zr = 1 / arb(umin)
    eb = {cp: rho / arb(wts[i]) for i, cp in enumerate(comps)}
    odd, even = UM.harmonics(M)

    def disc(e):
        r = arb(0, e.upper())
        return acb(r, r)
    H = [P[mu](z) + disc(eb[("p", mu)] * zr ** k) for mu in odd]
    for mu in odd:
        H.append(Q[mu](z) - (1 + acb(0, 1) * mu * acb(w)) * P[mu](z) + disc(eb[("v", mu)] * zr ** k))
    for nu in even:
        H.append(UM.KAPPA * (C[nu](z) - (1 if nu == 0 else 0) + disc(eb[("c", nu)] * zr ** (k + 1))))
    return H + [acb(w), acb(A)]


def lohner_from_box(M, H):
    s = UM.SysUM(M)
    n = s.n
    c = [acb(z.mid()) for z in H]
    q = [H[i] - c[i] for i in range(n)]
    Q = acb_mat([[1 if i == j else 0 for j in range(n)] for i in range(n)])
    return VI.Lohner(s, c, Q, q, ORDER)


def ray_run(M, h):
    t00 = time.time()
    rows = design(M)
    xb, w = params(M, h)
    old = L6SM.sector_old_M(M, h, d="0.2", r0="0.1", diag=True, verbose=False)
    if not old["ok"]:
        raise RuntimeError("sector start-value lemma failed")
    nd = UM.SysUM(M).nd
    E3 = la.cexp(acb(0, -1) * UM.PHI_U)
    ctx.prec = 320
    H = start_box(M, old, w, xb[0], acb(arb(rows[0]["rho"])) * E3)
    out = {"M": M, "h": h, "x": list(FPM.ZEROS[M]), "lohner_order": ORDER, "rho": [rw["rho"] for rw in rows],
           "starts": {"0": [LC.s_acb(z) for z in H]}, "start_rad": maxrad(H, nd), "legs": [],
           "lip_old": float(old["lip"].upper())}
    print(f"M = {M}: start box at |u| = {rows[0]['rho']} on the start ray (old sector lemma over X = x^ +- {h}, "
          f"contraction {float(old['lip'].upper()):.4f}): radius {maxrad(H, nd):.2e}", flush=True)
    ctx.prec = VI.PREC
    lo = lohner_from_box(M, H)
    os.makedirs(runs_dir(M), exist_ok=True)
    for j in range(1, len(rows)):
        t0 = time.time()
        leg = UM.URay(str(rows[j - 1]["rho"]), str(rows[j]["rho"]))
        n = lo.run(leg, 1e-2)
        X = lo.box()
        out["starts"][str(j)] = [LC.s_acb(z) for z in X]
        out["legs"].append({"to": rows[j]["rho"], "steps": n, "sec": time.time() - t0, "rad": maxrad(X, nd)})
        print(f"ray |u| {rows[j - 1]['rho']} -> {rows[j]['rho']}: {n} steps, {time.time() - t0:.0f} s, state radius "
              f"{maxrad(X, nd):.2e}", flush=True)
        out["sec"] = time.time() - t00
        with open(os.path.join(runs_dir(M), "ray_partial.json"), "w") as fh:
            json.dump(out, fh, indent=1)
    out["sec"] = time.time() - t00
    with open(os.path.join(runs_dir(M), "ray.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    return out


# ---------------------------------------------------------------- C^1 (mean-value) mode, --c1
# The state set over X is y(t; x^) + V(t; X)(x - x^): the single trajectory from the box centre as a Lohner set, and
# the M + 1 parameter-derivative columns as Lohner sets of their own (validated_int.Lohner's var and dx; the box runs of
# A_certify.md section 9). The step Jacobian is enclosed over that set, which is a valid enclosure of every trajectory
# from X (mean value theorem). The arcs continue from the ray's Lohner state, not from its hull.
START_R0 = {1: "0.1", 3: "0.1", 5: "0.07"}     # radius of the old sector lemma used for the C^1 start data


def start_data_u(M, h, u0, cauchy="1e-3"):
    """SysUM state at u0 on the start ray, at the centre x^ (tight) and its derivatives in all M + 1 parameters over
    X = x^ +- h, from the old sector lemma (Lemma FP(M), diag, rays |arg xi - 3pi/8| <= 0.2, |xi| <= START_R0):
    Y_N(z0) + eta with |eta_j(z0)| <= (rho/w_j)|z0|^{k_j}; derivatives of Y_N by jets over X, of eta by Cauchy's estimate
    over X + c(1 + i). Returns (point values, derivative columns [M + 1 lists of nd acb])."""
    from fixed_point import Maj
    ctx.prec = 320
    r0 = START_R0[M]
    xs = FPM.ZEROS[M]
    xp = [acb(v) for v in xs]
    xb = [acb(arb(v, arb(h))) for v in xs]
    c = arb(cauchy)
    xc = [acb(arb(v, arb(h) + c), arb(0, c)) for v in xs]
    Maj.BOX = False
    outP = FPM.run_M(xp, M, r0, "3pi/8", "0.2", verbose=False, diag=True)
    Maj.BOX = True
    outC = FPM.run_M(xc, M, r0, "3pi/8", "0.2", verbose=False, diag=True, kmins_in=outP["kmins"], N_in=outP["N"],
                     k_in=outP["k"])
    Maj.BOX = False
    if not (outP["ok"] and outC["ok"]):
        raise RuntimeError("old sector lemma failed (point or Cauchy box)")
    z0 = 1 / u0
    az = arb(abs(z0).upper())
    if not az < outP["R"]:
        raise ValueError("u0 outside the lemma's radius")

    def ebs(out):
        k, rho, wts, comps = out["k"], out["rho"], out["wts"], out["comps"]
        return {cp: rho / arb(wts[i]) * az ** (k + 1 if cp[0] == "c" else k) for i, cp in enumerate(comps)}
    ebP, ebC = ebs(outP), ebs(outC)

    def disc(e):
        r = arb(0, e.upper())
        return acb(r, r)
    odd, even = UM.harmonics(M)
    kap = acb(UM.KAPPA)
    P, Q, C = outP["P"], outP["Q"], outP["C"]
    w = FPM.W0() * acb(xs[1])
    vals = [P[m](z0) + disc(ebP[("p", m)]) for m in odd]
    vals += [Q[m](z0) - (1 + acb(0, 1) * m * w) * P[m](z0) + disc(ebP[("v", m)]) for m in odd]
    vals += [kap * (C[n](z0) - (1 if n == 0 else 0) + disc(ebP[("c", n)])) for n in even]
    N = outP["N"]
    oddj, evenj, d, s, g = FPM.series_jet_M(xb, M, N)
    PM = M + 1
    zp = [acb(1)]
    for _ in range(N):
        zp.append(zp[-1] * z0)

    def jsum(coefs, m):
        acc = FPM.JetN.const(0, PM)
        for j in range(N):
            acc = acc + coefs[j][m] * zp[j]
        return acc
    wj = FPM.JetN(FPM.W0() * acb(xb[1]), [acb(0), FPM.W0()] + [acb(0)] * (PM - 2))
    cols = [[] for _ in range(PM)]
    Pj = {m: jsum(d, m) for m in odd}
    for m in odd:
        for i in range(PM):
            cols[i].append(Pj[m].d[i] + disc(ebC[("p", m)] / c))
    for m in odd:
        Vj = jsum(s, m) - Pj[m] * (wj * (acb(0, 1) * m) + FPM.JetN.const(1, PM))
        for i in range(PM):
            cols[i].append(Vj.d[i] + disc(ebC[("v", m)] / c))
    for n in even:
        Cj = jsum(g, n)
        for i in range(PM):
            cols[i].append(kap * (Cj.d[i] + disc(ebC[("c", n)] / c)))
    return vals, cols


def lohner_c1(M, vals, cols, h):
    """the C^1 Lohner set: centre trajectory from the point values, derivative columns (rows y; w; A), dx = +-h"""
    s = UM.SysUM(M)
    n, nd, m = s.n, s.nd, M + 1
    ctx.prec = VI.PREC
    xs = FPM.ZEROS[M]
    full = list(vals) + [acb(FPM.W0() * arb(xs[1])), acb(arb(xs[0]))]
    c = [acb(z.mid()) for z in full]
    q = [full[i] - c[i] for i in range(n)]
    Q = acb_mat([[1 if i == j else 0 for j in range(n)] for i in range(n)])
    Vb = acb_mat(n, m)
    for jj in range(m):
        for i in range(nd):
            Vb[i, jj] = cols[jj][i]
    Vb[nd, 1] = acb(FPM.W0())          # w = W0 wf
    Vb[nd + 1, 0] = acb(1)             # the A state
    cV = acb_mat([[acb(Vb[i, jj].mid()) for jj in range(m)] for i in range(n)])
    qV = Vb - cV
    lo = VI.Lohner(s, c, Q, q, ORDER, var=(cV, Q, qV))
    lo.dx = [acb(arb(0, arb(h))) for _ in range(m)]
    return lo


def _sa(x):
    return x.str(40, radius=True, more=True)


def lohner_state(lo):
    """the exact Lohner state (c, Q, q, var, dx) as strings: every ball reparses to a ball containing it"""
    Q = lo.Q
    cV, QV, qV = lo.var
    return {"c": [LC.s_acb(z) for z in lo.c], "Q": [[_sa(Q[i, j]) for j in range(Q.ncols())] for i in range(Q.nrows())],
            "q": [_sa(x) for x in lo.q],
            "cV": [[LC.s_acb(cV[i, j]) for j in range(cV.ncols())] for i in range(cV.nrows())],
            "QV": [[_sa(QV[i, j]) for j in range(QV.ncols())] for i in range(QV.nrows())],
            "qV": [[_sa(qV[i, j]) for j in range(qV.ncols())] for i in range(qV.nrows())],
            "dx": [LC.s_acb(z) for z in lo.dx]}


def lohner_restore(M, st):
    from flint import arb_mat
    s = UM.SysUM(M)
    ctx.prec = VI.PREC
    c = [LC.p_acb(p) for p in st["c"]]
    Q = arb_mat([[arb(v) for v in row] for row in st["Q"]])
    q = [arb(v) for v in st["q"]]
    cV = acb_mat([[LC.p_acb(p) for p in row] for row in st["cV"]])
    QV = arb_mat([[arb(v) for v in row] for row in st["QV"]])
    qV = arb_mat([[arb(v) for v in row] for row in st["qV"]])
    lo = VI.Lohner(s, c, Q, q, ORDER, var=(cV, QV, qV))
    lo.dx = [LC.p_acb(p) for p in st["dx"]]
    return lo


def ray_run_c1(M, h, resume=False):
    t00 = time.time()
    rows = design(M)
    nd = UM.SysUM(M).nd
    part = os.path.join(runs_dir(M), "ray_partial.json")
    j0 = 1
    if resume and os.path.exists(part):
        # continue from the last saved exact Lohner state (written after every leg); the saved sets are enclosures, so
        # a resumed run is as rigorous as an uninterrupted one
        with open(part) as fh:
            out = json.load(fh)
        assert out.get("c1") and out["h"] == h and out["x"] == list(FPM.ZEROS[M]) and \
            out["rho"] == [rw["rho"] for rw in rows], "ray_partial.json made with another box, centre or design"
        last = max(int(k) for k in out["sets"])
        lo = lohner_restore(M, out["sets"][str(last)])
        j0 = last + 1
        out.setdefault("resumed_at", []).append(last)
        print(f"M = {M} (C^1): resumed at row {last} (|u| = {rows[last]['rho']}), set radius {maxrad(lo.box(), nd):.2e}",
              flush=True)
    else:
        E3 = la.cexp(acb(0, -1) * UM.PHI_U)
        ctx.prec = 320
        u0 = acb(arb(rows[0]["rho"])) * E3
        vals, cols = start_data_u(M, h, u0)
        lo = lohner_c1(M, vals, cols, h)
        X = lo.box()
        out = {"M": M, "h": h, "x": list(FPM.ZEROS[M]), "lohner_order": ORDER, "c1": True, "rho": [rw["rho"] for rw in rows],
               "starts": {"0": [LC.s_acb(z) for z in X]}, "sets": {"0": lohner_state(lo)}, "start_rad": maxrad(X, nd),
               "start_point_rad": max(VI.rad_of(z) for z in vals), "legs": []}
        print(f"M = {M} (C^1): start data at |u| = {rows[0]['rho']} from the old sector lemma (r0 = {START_R0[M]}): "
              f"centre radius {out['start_point_rad']:.2e}, state set over X = x^ +- {h}: radius {maxrad(X, nd):.2e}",
              flush=True)
    os.makedirs(runs_dir(M), exist_ok=True)
    for j in range(j0, len(rows)):
        t0 = time.time()
        leg = UM.URay(str(rows[j - 1]["rho"]), str(rows[j]["rho"]))
        n = lo.run(leg, 1e-2)
        X = lo.box()
        out["starts"][str(j)] = [LC.s_acb(z) for z in X]
        out["sets"][str(j)] = lohner_state(lo)
        cV, QV, qV = lo.var
        out["legs"].append({"to": rows[j]["rho"], "steps": n, "sec": time.time() - t0, "rad": maxrad(X, nd),
                            "point_rad": max(VI.rad_of(lo.c[i] + 0 * lo.c[i]) for i in range(nd))})
        print(f"ray |u| {rows[j - 1]['rho']} -> {rows[j]['rho']}: {n} steps, {time.time() - t0:.0f} s, state set over X "
              f"radius {maxrad(X, nd):.2e}", flush=True)
        out["sec"] = time.time() - t00
        with open(os.path.join(runs_dir(M), "ray_partial.json"), "w") as fh:
            json.dump(out, fh)
    out["sec"] = time.time() - t00
    with open(os.path.join(runs_dir(M), "ray.json"), "w") as fh:
        json.dump(out, fh)
    return out


C1_TOL = 1e-11       # inflation of c1check's sets for the double-precision error; also where no mutation can fire
C1_TOL_REL = 0.1     # for C1_HMIN <= h <= 10 C1_TOL: C1_TOL_REL * h
C1_HMIN = 1e-13      # below it 0.1 h is within 1.5 of M = 5's double-precision error (6.5e-15): no mutation can fire


def c1_tol(h):
    """c1check's inflation for the half-width h. With the derivative columns dropped (nov), a moved point lies h |dy/dx_i|
    from the midpoint of the centre set, at least 0.335 h at the fundamental centre, 0.309 h at excited 1 and 0.213 h at
    excited 2 (all at row 1), and leaves the set only if that exceeds the set's radius r_c, which does not shrink with h. So
    nov fires at the fundamental centre for h = 1e-13 to 1.1e-9 (smallest excess 0.32 to 0.335 h) and at the excited centres
    for h = 1e-9 and 1e-11 (0.31 h and 0.21 h), but not at h = 1e-13 (both) or 1e-12 (excited 2): there a moved point lies
    inside the uninflated set, and no inflation fires it. The double-precision error of y+ over the clean sets is at most
    6.5e-15 (M = 5, row 11). So the inflation is 0.1 h, 2.1 to 3.4 times below the excess where nov fires, capped at
    C1_TOL: a fixed 1e-11 equals h = 1e-11 and hid the omega column at rows 1 and 6 (#1081). It is C1_TOL at the
    fundamental zero (h = 1.1e-9) and at M = 5 (h = 1e-18, where x^ +- h e_i equal x^ in doubles). The nov verdict does
    not test that the centre is inside: at h = 1e-13 at the fundamental centre it is out at row 11 by 1.9e-13, which
    0.1 h absorbs only from h = 1.9e-12 (the logs and numbers: proof/A_lemmas_M.md, controls for the C^1 mode)."""
    h = float(h)
    return C1_TOL if h < C1_HMIN else min(C1_TOL, C1_TOL_REL * h)


def c1_values(M, h, rows_to):
    """y+ at x^ and at x^ +- h e_i, in double precision (series at rho0, then the ray, lemma6b1_estimate_M): the points
    (name, x) and vals[name][j] for the rows j in rows_to."""
    import lemma6b1_estimate_M as EST
    design_rows = design(M)
    xs0 = list(FPM.ZEROS[M])
    hh = float(h)
    pts = [("centre", [float(v) for v in xs0])]
    for i in range(M + 1):
        for sg in (+1, -1):
            x = [float(v) for v in xs0]
            x[i] += sg * hh * (1 - 1e-6)
            pts.append((f"x{i}{'+' if sg > 0 else '-'}h", x))
    E3 = np.exp(-3j * np.pi / 4)
    rho0 = float(design_rows[0]["rho"])
    vals = {}
    for name, x in pts:
        FPM.ZEROS[M] = [repr(v) for v in x]
        try:
            y0, w, N = EST.start(M, rho0)
        finally:
            FPM.ZEROS[M] = xs0
        sr = EST.integrate(lambda t: (t * E3, E3), y0, rho0, float(design_rows[max(rows_to)]["rho"]) - 1, M, w)
        vals[name] = {j: EST.val(sr, float(design_rows[j]["rho"])) for j in rows_to}
    return pts, vals


def c1_excess(Xb, y):
    """the smallest inflation of the set Xb (balls) that contains the double-precision point y, as a float"""
    ex = 0.0
    for z, v in zip(Xb, y):
        for ball, t in ((z.real, v.real), (z.imag, v.imag)):
            ex = max(ex, float((abs(arb(t) - ball.mid()) - ball.rad()).upper()))
    return ex


def c1check(M, h, rows_to=(1, 6, 9, 11), mutate=None, tol=None):
    """planted truth for the C^1 sets (double precision, NOT rigorous, a control): y+(s_j; x) for x = x^ and
    x = x^ +- h e_i (each parameter), computed by the double-precision path of lemma6b1_estimate_M (series at rho0, the
    ray), must lie in the saved set over X at s_j, inflated by tol (c1_tol(h)) for the double-precision error.
    mutate='nov': the derivative columns dropped (the centre set only, inflated by tol): the off-centre points must
    fall outside."""
    tol = c1_tol(h) if tol is None else tol
    from flint import arb_mat
    with open(os.path.join(runs_dir(M), "ray.json")) as fh:
        ray = json.load(fh)
    assert ray.get("c1"), "c1check needs a --c1 ray run"
    design_rows = design(M)
    pts, vals = c1_values(M, h, rows_to)
    nd = UM.SysUM(M).nd
    allin, offout = True, True
    worst, least = 0.0, float("inf")      # the largest excess of a point over its set, the smallest of an off-centre one
    for j in rows_to:
        lo = lohner_restore(M, ray["sets"][str(j)])
        if mutate == "nov":
            n = lo.s.n
            Qq = lo.Q * arb_mat([[x] for x in lo.q])
            Xb = [lo.c[i] + acb(Qq[i, 0], Qq[n + i, 0]) for i in range(nd)]
        else:
            Xb = lo.box()[:nd]
        for name, _ in pts:
            ex = c1_excess(Xb, vals[name][j])
            worst = max(worst, ex)
            if name != "centre":
                least = min(least, ex)
        Xb = [acb(arb(z.real.mid(), z.real.rad() + tol), arb(z.imag.mid(), z.imag.rad() + tol)) for z in Xb]
        for name, _ in pts:
            y = vals[name][j]
            inside = all(Xb[i].contains(acb(y[i].real, y[i].imag)) for i in range(nd))
            if name == "centre":
                allin = allin and inside
            else:
                allin = allin and (inside or mutate == "nov")
                offout = offout and not inside
        print(f"row {j} (|u| = {design_rows[j]['rho']}): set radius {maxrad(Xb, nd):.2e}; "
              + ", ".join(f"{name} {'in' if all(Xb[i].contains(acb(vals[name][j][i].real, vals[name][j][i].imag)) for i in range(nd)) else 'OUT'}"
                          for name, _ in pts), flush=True)
    if mutate == "nov":
        print(f"smallest excess of an off-centre point over the centre set: {least:.1e}, inflation {tol:.1e}")
        print(f"MUTATION nov (derivative columns dropped): every off-centre point outside: {offout} (must be True)")
        return offout
    print(f"largest excess of a point over its set: {worst:.1e}, inflation {tol:.1e}")
    print(f"C1 PLANTED TRUTH: every point inside its set: {allin}")
    return allin


def row_run(M, j, h, mutate=None):
    t00 = time.time()
    rows = design(M)
    rw = rows[j]
    with open(os.path.join(runs_dir(M), "ray.json")) as fh:
        ray = json.load(fh)
    assert ray["h"] == h and ray["rho"] == [x["rho"] for x in rows], "ray.json made with another design or box"
    why = ray_centre_problem(M, ray)
    assert why is None, why
    nd = UM.SysUM(M).nd
    ctx.prec = VI.PREC
    if ray.get("c1"):
        lo = lohner_restore(M, ray["sets"][str(j)])        # continue from the ray's Lohner state (C^1)
    else:
        H = [LC.p_acb(p) for p in ray["starts"][str(j)]]
        lo = lohner_from_box(M, H)
    leg = UM.UArc(str(rw["rho"]))
    out = {"M": M, "j": j, "h": h, "lohner_order": ORDER, "rho": rw["rho"], "r": rw["r"], "n": rw["n"], "discs": [],
           "mutate": mutate}
    hstep, steps = 1e-3, 0
    for k, tk in enumerate(rw["t"]):
        t0 = time.time()
        if k > 0:
            ns, hstep = LC.run_to(lo, leg, rw["t"][k - 1], tk, hstep)
            steps += ns
        X = lo.box()
        ctx.prec = DISC_PREC
        c = leg.xi(acb(arb(tk)))
        res = LDM.certify(M, c, X[:nd], X[nd], str(rw["r"]), rw["n"], mutate=mutate)
        ctx.prec = VI.PREC
        d = {"k": k, "t": tk, "ok": res["ok"], "Lam": float(res["Lam"].upper()), "F0": float(res["F0"].upper()),
             "box_rad": maxrad(X, nd), "sup": max(float(m.upper()) for m in res["Msup"]) if "Msup" in res else None,
             "low_ok": res.get("low_ok"), "steps_to": steps, "sec": time.time() - t0}
        out["discs"].append(d)
        print(f"M = {M} row {j} (|u| = {rw['rho']}, r = {rw['r']}, n = {rw['n']}) disc {k}/{rw['K']}: ok {d['ok']}, "
              f"Lam {d['Lam']:.3f}, box radius {d['box_rad']:.1e}, sup|y - y0| "
              f"{d['sup'] if d['sup'] is None else round(d['sup'], 3)}, {steps} Lohner steps [{time.time() - t00:.0f} s]"
              + (f"; defect coefficients below order n contain 0: {d['low_ok']}" if mutate else ""), flush=True)
    out["steps"] = steps
    out["ok"] = all(d["ok"] for d in out["discs"])
    out["sec"] = time.time() - t00
    if not mutate:
        with open(os.path.join(runs_dir(M), f"row_{j:02d}.json"), "w") as fh:
            json.dump(out, fh, indent=1)
    return out


def probe(M, rad="1e-7", only=None):
    """NOT rigorous: certify discs of the design (and alternatives) around double-precision values of y+ at the start
    ray and real-axis centres of chosen rows, with the boxes inflated by rad; for choosing disc radii and orders"""
    import lemma6b1_estimate_M as EST
    y0, w, N = EST.start(M, CONF[M]["rho0"])
    E3 = np.exp(-3j * np.pi / 4)
    sr = EST.integrate(lambda t: (t * E3, E3), y0, CONF[M]["rho0"], 20.0, M, w)
    ctx.prec = DISC_PREC
    wb = acb(arb(w.real, 1e-9), arb(w.imag, 1e-12))
    rows = design(M)
    for rw in rows:
        if only is not None and rw["j"] not in only:
            continue
        if only is None and rw["rho"] > 110 and rw["j"] not in (0,):
            continue
        rho = rw["rho"]
        sa = EST.integrate(lambda t, r=rho: (r * np.exp(1j * t), 1j * r * np.exp(1j * t)), EST.val(sr, rho),
                           -3 * np.pi / 4, 0.0, M, w)
        for tag, t in (("ray", -3 * np.pi / 4), ("axis", 0.0)):
            yv = EST.val(sa, t)
            Y0 = [acb(arb(v.real, float(rad)), arb(v.imag, float(rad))) for v in yv]
            c = acb(rho * np.cos(t), rho * np.sin(t))
            for (r, n) in sorted({(rw["r"], rw["n"]), (rw["r"], rw["n"] + 10), (max(rw["r"] - 2, 4), rw["n"])}):
                t0 = time.time()
                res = LDM.certify(M, c, Y0, wb, str(r), n)
                print(f"probe M = {M} row {rw['j']} |u| = {rho} ({tag}): r = {r}, n = {n}: ok {res['ok']}, Lam "
                      f"{float(res['Lam'].upper()):.3f}" + (f", sup {max(float(m.upper()) for m in res['Msup']):.3g}"
                                                             if 'Msup' in res else f" ({res.get('why')})")
                      + f"  [{time.time() - t0:.0f} s]", flush=True)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
    cmd = args[0] if args else "design"
    M = int(opts.get("M", "3"))
    h = opts.get("h", "1e-6")
    global TAG, RUNSDIR
    TAG = opts.get("tag", "")
    RUNSDIR = opts.get("runsdir")
    if "x" in opts:
        # the box centre (decimal strings, M + 1 of them), e.g. the point certificate's p^; it replaces the stored
        # hier.py zero everywhere downstream (start box, w and A balls) and is recorded in ray.json
        xs = opts["x"].split(",")
        assert len(xs) == M + 1
        FPM.ZEROS[M] = xs
    if cmd == "design":
        tot = 0.0
        for rw in design(M):
            L = 3 * math.pi / 4 * rw["rho"]
            tot += L
            print(f"row {rw['j']:2d}: |u| = {rw['rho']:8.3f} (|xi| = {1 / math.sqrt(rw['rho']):.4f}), tiles {rw['a']:.2f} < |u| < "
                  f"{rw['b']:.2f}, disc radius {rw['r']}, n = {rw['n']}, {rw['K'] + 1} discs, tile half-angle "
                  f"{rw['alpha']:.4f}, arc length {L:.0f}")
        print(f"M = {M}: total arc length {tot:.0f}; discs {sum(rw['K'] + 1 for rw in design(M))}")
    elif cmd == "probe":
        probe(M, opts.get("rad", "1e-7"), [int(v) for v in opts["rows"].split(",")] if "rows" in opts else None)
    elif cmd == "ray":
        if "c1" in opts:
            ray_run_c1(M, h, resume="resume" in opts)
        else:
            ray_run(M, h)
    elif cmd == "row":
        row_run(M, int(opts["j"]), h)
    elif cmd == "rows":
        only = [int(v) for v in opts["only"].split(",")] if "only" in opts else None
        for rw in design(M):
            if rw["j"] < int(opts.get("from", "0")) or (only is not None and rw["j"] not in only):
                continue
            if os.path.exists(os.path.join(runs_dir(M), f"row_{rw['j']:02d}.json")):
                continue
            row_run(M, rw["j"], h)
    elif cmd == "check":
        drop = tuple(int(v) for v in opts["drop"].split(",")) if "drop" in opts else None
        with open(os.path.join(runs_dir(M), "ray.json")) as fh:
            why = ray_centre_problem(M, json.load(fh))
        if why:
            print(f"C1 centre: FAIL: {why}")
            sys.exit(3)
        print(f"C1 centre: ray.json's centre is the centre in force ({','.join(FPM.ZEROS[M])})")
        g0 = str(float(CONF[M]["g0"]) * 0.99) if opts.get("mutate") == "g0" else CONF[M]["g0"]
        why = g0_problem(M, h, g0=g0, rp=opts.get("rp"))
        if why:
            print(f"G0: FAIL: {why}")
            sys.exit(3)
        print(f"G0: g0 = {g0} is at least 1 / (R+ sin {LC.G0_ANG}), R+ = {CONF[M]['rp']}^2, and lemma S holds at "
              f"rp = {opts.get('rp') or CONF[M]['rp']} over the centre +- 1e-6, which contains the cover's box")
        with open(os.path.join(runs_dir(M), "ray.json")) as fh:
            ray = json.load(fh)
        why = orders_problem(M, ray)
        if why:
            print(f"Lohner order: FAIL: {why}")
            sys.exit(3)
        seen = run_orders(M, ray)
        order = next(iter({ORDER if v is None else v for v in seen.values()}))
        nrec = sum(v is not None for v in seen.values())
        others = "" if nrec == len(seen) else f"; the others were made at ORDER = {ORDER}"
        print(f"Lohner order: {order}, {nrec} of {len(seen)} runs record it{others}")
        with patched_check(M):
            res = LC.check(h, drop)
        if "json" in opts:
            with open(opts["json"], "w") as fh:
                json.dump(res, fh, indent=1)
        sys.exit(0 if res["ok"] else 3)
    elif cmd == "c1check":
        ok = c1check(M, h, mutate=opts.get("mutate"), tol=float(opts["c1tol"]) if "c1tol" in opts else None)
        sys.exit(0 if ok else 3)
    elif cmd == "mutate":
        j = int(opts.get("j", str(len(design(M)) - 1)))
        res = row_run(M, j, h, mutate="sign")
        nok = sum(d["ok"] for d in res["discs"])
        print(f"MUTATION sign (V_u = +V/2 in the defect), M = {M}: {nok} of {len(res['discs'])} discs of row {j} "
              f"certified (must be 0)")
        sys.exit(0 if nok == 0 else 3)


if __name__ == "__main__":
    main()
