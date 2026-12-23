#!/usr/bin/env python3
"""Lemma L with the exact flow (proof/B_chain.md section 17; #366): the label map of fast-type solutions of the inner secant
equation on the Stokes line, M = 1, certified in ball arithmetic (python-flint) over the complex parameter box K of B5(1).

What is computed. psi = Y+ - Y- solves the secant equation psi' = J(z) psi (b5_label.py: the 7 x 7 system in (P, Phi, C)),
J(z) = int_0^1 dF_0(Y- + s psi) ds. On the real axis z in [z1, u*] the scaled state phi = e^{1/(2z)} psi has the stiff term
only on the P and C rows (-1/(2z^2)), the Phi row is of size 1/z. The solutions of fast type are labelled by a0 = a~(0) =
V^-1 k (b5_label.py, Lemma L part 1).
  (1) From 0 to z1: Groenwall (b5_label.run at Z_L = z1): |a~(z1) - a0| <= eps1 |a0|, and the slow components of phi(z1)
      are bounded per unit |a0| by sP (P rows) and sC (C rows).
  (2) From z1 to u*: the transport Phi_N(u* <- z1) of the scaled 7 x 7 system, by Taylor series on panels of the variable U = 1/z
      (exact series arithmetic for the formal series Y_N; the tube of lemma S and the series tail as ball coefficients of
      radius r/Rc^m at order m, Cauchy on a disc of radius Rc in U that stays inside lemma S's domain |z| <= cover).
  (3) The label at u*: a~(u*) = H1 a~(z1) + H2 s1, H1 = V^-1 u*^-Lambda T_PhiPhi V z1^Lambda, H2 = V^-1 u*^-Lambda T_Phi,(P,C).
          ||R~(u*)||_inf <= ||H1 - I|| + ||H1|| eps1 + ||H2 s||  =: eps_flow.
  Also the slow components at u*: ||V^-1 phi_P(u*)|| <= pt, ||phi_C(u*)|| <= psC, per unit |a0|; b7_ift.py uses them in place of
  the Groenwall estimates (--label of a record with "flow": true).

    python3 b5_labelflow.py [--ustar=0.00850084] [--z1=0.0005] [--dU=6] [--box=1.2e-9 | --box=re,im] [--ratio=0.6] [--L=100] [--rY=0.2] [--pp=640]
                            [--ncell=60] [--json=out.json] [--nocheck]
    --mutate=dropP    drops the P <- Phi coupling of the generator: the check against the double-precision flow must fail
    --mutate=sign     wrong sign of the stiff exponent: the same check must fail
    --mutate=cover    disc radius 2 h whatever the domain of lemma S: the run refuses (exit 1)
    --mutate=eps1     eps1 taken as 0 (the Groenwall start error dropped): the check of eps_flow against the numerical
                      variation from z0 = z1 must fail
    exit 0 when the certified bound passes the checks, 1 when a check fails.
    python3 b5_labelflow.py --numeric_far=0.0085,0.0091,0.0115,0.02,0.03,0.04 --json=b5_label_numeric_far.json
        the double-precision label variation (b5_label.numeric_label_variation, not a bound) at those z, written to the json

The chain at u* = 0.00919681 (B_chain.md section 17; C there), from this directory; every link exits 0 but b5_bounds.py, which exits 1
(its super-solution is not certified at Z = 0.0092; Theorem F' takes only its constants, and b5_flow.py and b5_jump.py check lemma S in its record):
    python3 b8m_scan.py 4 73.89 --d0=1e7 --rA=2e-6 --rW=2e-6 --kappa1=0.6494265 --log=b8m_scan_K4_d0_1e7_zb0.0092.json
    python3 b8m_h8.py 4 73.89 --log=b8m_scan_K4_d0_1e7_zb0.0092.json --d0=1e7 --rA=2e-6 --rW=2e-6 > b8m_h8_K4_L73.89_d0_1e7_zb0.0092.json
    python3 b5_bounds.py --kappa=0.3 --Z=0.0092 --rp=0.141 --kappa1=0.6494265 --n0exp=73.88999561125631 --box=2e-6,1e-6 --vtlip \
        --json=b5_bounds_k0.3_Z0.0092_rp0.141.json
    python3 b8m_lc.py 4 73.89 --rA=2e-6 --rW=2e-6 --zb=0.0092 --lip --log=b8m_lc_K4_zb0.0092.json --lipout=b8m_lc_lip_zb0.0092.json
    python3 b8m_lcj.py --log=b8m_lc_K4_zb0.0092.json --L0=73.89 --zb=0.0092 --ustar=0.00919681 --json=b8m_lcj_zb0.0092_u0.00919681.json
    python3 b5_labelflow.py --ustar=0.00919681 --z1=0.0005 --dU=6 --box=1.2e-9 --rp=0.141 --json=b5_labelflow_u0.00919681.json    # 2 min
    python3 b7_adjoint.py adjoint --box=b7_box.json --xil=0.0959 --out=b7_adjoint_u0.00919681.json
    python3 b5_flow.py --cont --rp=0.141 --L0=79 --r1=0.008695 --ustar=0.00919681 --dU=4 --node=0.1 --nodearc=0.002 --boxre=1.2e-9 \
        --boxim=1.2e-9 --b5=b5_bounds_k0.3_Z0.0092_rp0.141.json --h8log=b8m_h8_K4_L73.89_d0_1e7_zb0.0092.json \
        --b5p=b5_bounds_k0.3_Z0.0020936_L79_Kf_rp0.141.json --json=b5_flow_cont_Kf_L79_u0.00919681.json                            # 5 min
    (the same with --boxre=1.01e-6 --boxim=1e-6, --b5p=..._L79_box_rp0.141.json, --json=b5_flow_cont_L79_u0.00919681.json)
    python3 b5_jump.py --cont --b5=b5_bounds_k0.3_Z0.0092_rp0.141.json --label=b5_labelflow_u0.00919681.json --ustar=0.00919681 \
        --h8log=b8m_h8_K4_L73.89_d0_1e7_zb0.0092.json --flow=b5_flow_cont_Kf_L79_u0.00919681.json --json=b5_jump_cont_Kf_L79_u0.00919681.json
    (the same with the polydisc flow and --json=b5_jump_cont_L79_u0.00919681.json)
    python3 b7_ift.py --rp=0.141 --adj=b7_adjoint_u0.00919681.json --label=b5_labelflow_u0.00919681.json \
        --jump=b5_jump_cont_Kf_L79_u0.00919681.json --ce_deriv=b5_jump_cont_L79_u0.00919681.json --step=5 --json=b7_ift_cont_Kf_L79_u0.00919681.json
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate")
if MUT not in (None, "dropP", "sign", "cover", "eps1"):
    print(f"unknown mutation {MUT}")
    sys.exit(2)
_argv = sys.argv
sys.argv = [_argv[0]]                     # the imported scripts read their own options at import
import numpy as np  # noqa: E402
from flint import arb, acb, acb_mat, acb_series, ctx  # noqa: E402
from flint import __version__ as FLINT_VERSION  # noqa: E402
import la  # noqa: E402
import b5_bounds as BB  # noqa: E402
import b5_flow as F  # noqa: E402
import b5_label as LB  # noqa: E402
sys.argv = _argv
RPV = OPTS.get("rp", "0.14")                # lemma S's radius r_p (b5_bounds.py --rp); the Groenwall part reads it from b5_label
LB.RP = RPV

PREC = 192
NY = F.NY
IDX = F.IDX
STIFF = [1, 1, 0, 0, 1, 1, 1]            # rows with the scaled stiff term: P and C
up = BB.up


def cover_radius():
    """lemma S's domain D covers |z| <= R'^2 sin(pi/4 - kappa) in 0 <= arg z <= pi/2 + kappa (b5_bounds.run)"""
    return arb(RPV) ** 2 * la.sin(arb.pi() / 4 - arb("0.3"))


def make_panels(z1, ustar, dU, ratio, Ucov):
    """edges in U = 1/z from 1/z1 down to 1/u*: from the end, h = min(dU, ratio * Rc_max) with Rc_max = U_e - Ucov (the disc
    of the series must stay inside lemma S's domain). Returns [(U_start, U_end)] in the order of the path (U decreasing)."""
    Ua, Uu = 1 / arb(z1), 1 / arb(ustar)
    if not Uu > Ucov:
        raise RuntimeError(f"u* = {ustar} is not inside lemma S's domain (|z| <= {float(1 / Ucov):.6f})")
    edges = [Uu]
    while edges[-1] < Ua:
        room = edges[-1] - Ucov
        h = min(float(dU), float(ratio) * float(room.lower()))
        if h < 1e-6:
            raise RuntimeError("panel size below 1e-6")
        edges.append(edges[-1] + arb(h))
    edges[-1] = Ua                                  # the last panel is cut at 1/z1 (it is shorter)
    edges = edges[::-1]
    return [(edges[k], edges[k + 1]) for k in range(len(edges) - 1)]


def zser_real(ve, L):
    """z = 1/U and dz/ds = 1/U^2 as series in sigma, U = ve + sigma (s = -U increases along the path)"""
    ctx.cap = L
    Ui = acb_series([acb(ve), acb(1)], prec=L).inv()
    return Ui, Ui * Ui


def panel_T(Bser, rr_tube, tail_abs, Rc, h):
    """transition matrix T = X(h) = Phi(end <- start) of the scaled system X' = X (D + B(sigma)), D = stiff diagonal -1/2 on the
    P, C rows (+1/2 under --mutate=sign), B = sum_m (Bser_m + ball(rr_tube / Rc^m)) sigma^m for m < L, and for m >= L the
    majorant lump 7 * tail_abs * h of the series tail (Cauchy: |B_m| <= Mc / Rc^m for every m). Taylor in sigma about the end,
    the recursion X_{k+1} = (1/(k+1)) sum_m X_{k-m} A_m, remainder by the majorant exp(int beta) with beta_m = ||A_m||_inf.
    Needs K <= L (the recursion then uses every coefficient that exists). Returns T, int||A|| (the exponent) and K."""
    hb = arb(h.abs_upper())
    L = len(Bser)
    sgn = 1 if MUT == "sign" else -1
    Am = []
    for m in range(L):
        M = acb_mat(NY, NY)
        for i in range(NY):
            for j in range(NY):
                M[i, j] = Bser[m][i, j]
        if m == 0:
            for i in range(NY):
                if STIFF[i]:
                    M[i, i] = M[i, i] + acb(sgn) / 2
        rm = rr_tube / (Rc ** m) if m > 0 else rr_tube
        rm = arb(rm.upper())
        for i in range(NY):
            for j in range(NY):
                M[i, j] = M[i, j] + acb(arb(0, rm), arb(0, rm))
        Am.append(M)
    beta = [F.mnorm(M) for M in Am]
    Htot0 = sum((beta[m] * la.pow_arb(hb, arb(m + 1)) / (m + 1) for m in range(L)), arb(0))
    Htot = Htot0 + 7 * tail_abs * hb
    Xi = [F.ident()]
    psi = [arb(1)]
    K = 0
    while True:
        k = K
        acc = acb_mat(NY, NY)
        pacc = arb(0)
        for m in range(0, min(k, L - 1) + 1):
            acc = acc + Xi[k - m] * Am[m]
            pacc = pacc + psi[k - m] * beta[m]
        Xi.append(acc * acb(arb(1) / (k + 1)))
        psi.append(pacc / (k + 1))
        K += 1
        if K >= 8:
            part = sum((psi[j] * la.pow_arb(hb, arb(j)) for j in range(K + 1)), arb(0))
            tail0 = la.exp(Htot0) - part                    # the remainder of the series with the coefficients that exist
            if tail0 < arb("1e-22") or K > 400:
                break
    if K > L:
        raise RuntimeError(f"Taylor order K = {K} exceeds the number of series coefficients L = {L}")
    tail = la.exp(Htot) - part                              # with the lump of the series tail (m >= L) in the exponent
    if not tail < arb("1e-12"):
        raise RuntimeError(f"Taylor solution did not converge: int|A| = {float(Htot.upper()):.3g}")
    acc = acb_mat(NY, NY)
    c = arb(1)
    for k in range(K + 1):
        acc = acc + Xi[k] * acb(c)
        c = c * hb
    return F.with_rad(acc, tail), Htot, K


def label_blocks(T, V, Vi, lam, z1, ustar):
    """H1 (2 x 2), H2 (2 x 5), and the slow blocks, from the 7 x 7 transport T of the scaled system"""
    def dg(f):
        return acb_mat([[f(j) if i == j else acb(0) for j in range(2)] for i in range(2)])
    Zs = dg(lambda j: la.exp(lam[j] * la.log(arb(z1))))
    Us = dg(lambda j: la.exp(-lam[j] * la.log(arb(ustar))))
    rF, rP, rC = [2, 3], [0, 1], [4, 5, 6]
    sub = lambda rows, cols: acb_mat([[T[i, j] for j in cols] for i in rows])
    TFF, TFS = sub(rF, rF), sub(rF, rP + rC)
    H1 = Us * Vi * TFF * V * Zs
    H2 = Us * Vi * TFS
    PF, PS = sub(rP, rF), sub(rP, rP + rC)
    CF, CS = sub(rC, rF), sub(rC, rP + rC)
    return H1, H2, Vi * PF * V * Zs, Vi * PS, CF * V * Zs, CS


def norm_inf(M):
    return arb(max(sum((up(M[i, j]) for j in range(M.ncols())), arb(0)).upper() for i in range(M.nrows())))


def run(ustar="0.00850084", z1="0.0005", dU=6, ratio=0.6, Lser=100, rY="0.2", pp=640, ncell=60, box="1.2e-9", verbose=True):
    t0 = time.time()
    ctx.prec = PREC
    # (1) Groenwall from 0 to z1
    g_out, gk = LB.run(ZL=str(z1), Zf="0.004489", ncell=ncell, verbose=False)
    ctx.prec = PREC
    V, Vi, lam = gk["V"], gk["Vi"], gk["lam"]                      # enclosures over the box K of B5(1) (2e-6): contain V(p) for p in the small box
    bre, _, bim = box.partition(",")
    rep = BB.inner_rep(RPV, 12, bre, bim or bre)                # lemma S over the box (half-widths re,im) of the flow
    ctx.prec = PREC
    dp = BB.derived_polys(rep)
    ctx.prec = PREC
    eps1 = arb(g_out["epsL"]) if MUT != "eps1" else arb(0)
    I1 = arb(g_out["int_g"])
    z1a = arb(z1)
    mu_lo = arb(g_out["mu_lo"]) - arb("1e-12")
    kP, kC = arb(g_out["coef_sup"]["kP"]), arb(g_out["coef_sup"]["kC"])
    A1 = la.exp(I1)
    Vn = arb(g_out["V_norm"])
    sP = Vn * A1 * la.pow_arb(z1a, mu_lo + 1)                       # |phi_P|_inf per unit |a0|_inf at z1
    sC = 2 * la.exp(kC * z1a) * kP * A1 * la.pow_arb(z1a, mu_lo + 3)  # |phi_C|_inf
    if verbose:
        print(f"Groenwall on (0, {z1}]: eps1 = {float(eps1.upper()):.5f}, |phi_P| <= {float(sP.upper()):.3e}, "
              f"|phi_C| <= {float(sC.upper()):.3e} per unit |a0|  [{time.time() - t0:.0f} s]", flush=True)
    # (2) transport
    cover = cover_radius()
    Ucov = 1 / arb(cover.lower())
    panels = make_panels(z1, ustar, dU, ratio, Ucov)
    ob = BB.acb_ops(rep["w"])
    rep_t = BB.inner_rep(RPV, 12, "1e-30", "1e-30")
    ctx.prec = PREC
    dp_t = BB.derived_polys(rep_t)
    ctx.prec = PREC
    so = F.series_ops(rep["w"], Lser)
    rYa = arb(rY)
    Ttot = F.ident()
    maxH, maxK, maxrr, maxtail, minratio = arb(0), 0, arb(0), arb(0), 1e9
    for kk, (Us_, Ue_) in enumerate(panels):
        h = arb(abs(Us_ - Ue_).upper())
        ve = Ue_
        room = ve - Ucov
        Rc = arb(min(float(2 * h.upper()), float(room.lower()) * 0.999999))
        if MUT == "cover":
            Rc = 2 * h
        # the disc of the series, in U: |sigma| <= Rc, as a complex square ball; z = 1/U
        rb = acb(arb(0, Rc.upper()), arb(0, Rc.upper()))
        U = acb(ve) + rb
        zd = 1 / U
        dzd = zd * zd
        zmax = arb((1 / (ve - Rc)).upper())                  # |z| <= 1/min|U| = 1/(ve - Rc) on the square
        if not zmax <= cover or not ratio_ok(h, Rc):
            raise RuntimeError(f"panel {kk}: the series disc leaves lemma S's domain (|z| up to {float(zmax.upper()):.6f} > "
                               f"{float(cover.lower()):.6f}) or does not contain the panel")
        zser_, dzser_ = zser_real(ve, Lser)
        Aser, _ = F.A_series(rep, dp, so, zser_, Lser)
        Bser = F.B_coeffs(Aser, dzser_, Lser)
        if MUT == "dropP":
            for m in range(Lser):
                for j in (0, 1):
                    Bser[m][j, j + 2] = acb(0)
        qd = BB.cell_inner(rep, dp, zd, zmax, rYa)
        Ad, Csum = build_A_no_mut(ob, qd)
        Bd = Ad * dzd
        Mc = [[up(Bd[i, j]) for j in range(NY)] for i in range(NY)]
        q0 = BB.cell_inner(rep_t, dp_t, 1 / acb(ve), zmax, arb(0))            # the tube alone (a point z, so that the radii are the tube's), at the largest |z| of the disc
        rads = [arb(max(v.real.rad(), v.imag.rad())) for d in (q0["P"], q0["Pt"], q0["C"], q0["Ct"]) for v in d.values()]
        t_ = max(rads, key=float) / rYa
        if not t_ < arb("0.5"):
            raise RuntimeError("tube radius not small against the polydisc radius")
        rho = sum(rads, arb(0)) / rYa / (1 - t_)
        ratio_ = h / Rc
        tailr = ratio_ ** int(Lser) / (1 - ratio_)
        Mmax = max((Mc[i][j] for i in range(NY) for j in range(NY)), key=float)
        rr_tube = Mmax * rho
        tail_abs = Mmax * tailr
        ctx.prec = pp
        T, Ht, K = panel_T(Bser, rr_tube, tail_abs, Rc, h)
        ctx.prec = PREC
        Ttot = T * Ttot
        maxH, maxK = max(maxH, Ht, key=float), max(maxK, K)
        maxrr, maxtail = max(maxrr, rr_tube, key=float), max(maxtail, tail_abs, key=float)
        minratio = min(minratio, float((Rc / h).lower()))
        if verbose and kk % 10 == 0:
            print(f"panel {kk}/{len(panels)}  U = {float(Ue_.mid()):.2f}  h = {float(h.upper()):.2f}  Rc/h = {float((Rc / h).mid()):.2f}  "
                  f"int|A| = {float(Ht.upper()):.2f}  K = {K}  tube radius {float(rr_tube.upper()):.1e}  [{time.time() - t0:.0f} s]",
                  flush=True)
    # (3) the label
    H1, H2, GPF, GPS, GCF, GCS = label_blocks(Ttot, V, Vi, lam, z1, ustar)
    I2 = acb_mat([[1 if i == j else 0 for j in range(2)] for i in range(2)])
    s_vec = [sP, sP, sC, sC, sC]                    # the order of the columns P, P, C, C, C of H2
    nH1m = norm_inf(H1 - I2)
    nH1 = norm_inf(H1)
    nH2s = arb(max(sum((up(H2[i, j]) * s_vec[j] for j in range(5)), arb(0)).upper() for i in range(2)))
    eps = nH1m + nH1 * eps1 + nH2s
    ptb = norm_inf(GPF) * (1 + eps1) + arb(max(sum((up(GPS[i, j]) * s_vec[j] for j in range(5)), arb(0)).upper() for i in range(2)))
    pcb = arb(max(sum((up(GCF[i, j]) * 1 for j in range(2)), arb(0)).upper() for i in range(3))) * (1 + eps1) + \
        arb(max(sum((up(GCS[i, j]) * s_vec[j] for j in range(5)), arb(0)).upper() for i in range(3)))
    out = dict(ustar=ustar, z1=z1, eps_flow=float(eps.upper()), eps1=float(eps1.upper()), H1m_norm=float(nH1m.upper()),
               H1_norm=float(nH1.upper()), H2s=float(nH2s.upper()), pt=float(ptb.upper()), psC=float(pcb.upper()),
               sP=float(sP.upper()), sC=float(sC.upper()), eps_groenwall_at_ustar=None, panels=len(panels), Lser=Lser, ratio=ratio,
               minRc_over_h=minratio, dU=dU, box=box, rY=rY, pp=pp, maxK=maxK, max_int_A=float(maxH.upper()), max_tube=float(maxrr.upper()),
               max_tail=float(maxtail.upper()), cover=float(cover.lower()), flint=FLINT_VERSION,
               time_utc=time.strftime("%Y-%m-%d %H:%M", time.gmtime()), mutate=MUT, sec=round(time.time() - t0, 1))
    H1mid = [[complex(float(H1[i, j].real.mid()), float(H1[i, j].imag.mid())) for j in range(2)] for i in range(2)]
    # the raw label matrix I + R at the box centre, V H1 V^-1, for the comparison with the double-precision flow
    Rraw = V * H1 * Vi
    out["raw_label_mid"] = [[[float(Rraw[i, j].real.mid()), float(Rraw[i, j].imag.mid())] for j in range(2)] for i in range(2)]
    out["raw_label_rad"] = [[float(max(Rraw[i, j].real.rad(), Rraw[i, j].imag.rad())) for j in range(2)] for i in range(2)]
    out["H1_mid"] = [[[z.real, z.imag] for z in row] for row in H1mid]
    if verbose:
        print(f"flow {z1} -> {ustar}: {len(panels)} panels, max int|A| = {out['max_int_A']:.2f}, max K = {maxK}, min Rc/h = {minratio:.2f}, "
              f"tube radius <= {out['max_tube']:.1e}, tail <= {out['max_tail']:.1e}")
        print(f"||H1 - I|| = {out['H1m_norm']:.5f}, ||H1|| = {out['H1_norm']:.5f}, eps1 = {out['eps1']:.5f}, ||H2 s|| = {out['H2s']:.3e}")
        print(f"=> ||R~(u*)||_inf <= eps_flow = {out['eps_flow']:.5f}; slow: ||V^-1 phi_P|| <= {out['pt']:.4e}, ||phi_C|| <= {out['psC']:.4e}  "
              f"[{out['sec']} s]")
    return out, dict(g_out=g_out, gk=gk, V=V, Vi=Vi, lam=lam, Ttot=Ttot)


def ratio_ok(h, Rc):
    """the disc contains the panel with room: h / Rc < 1"""
    return bool(h / Rc < 1)


def build_A_no_mut(ob, qd):
    return F.build_A(ob, qd)


# ----------------------------------------------------------------------------------------------------------------------
# the check: the double-precision flow of the same system, by an adaptive integrator
# ----------------------------------------------------------------------------------------------------------------------
def numeric_transport(z1, ustar):
    """double precision, NOT rigorous: the 2 x 2 label matrix I + R in raw coordinates, M = u*^-G T_PhiPhi z1^G, of the scaled
    linearized inner system along the real axis at x^ (b5_label.numeric_label_variation's equations), with the slow components of
    the initial state zero; and the same from z0 = 1e-4 (the label variation of Lemma L's own check)"""
    import b5_numeric as BN
    import b5_system as BS
    from scipy.integrate import solve_ivp
    from scipy.linalg import expm
    ODD, EVEN = LB.ODD, LB.EVEN
    w = BN.omega()
    inner = BN.Inner()
    A = float(BN.A_STAR)
    Fh = {1: -0.5j * A, -1: 0.5j * A}
    F2 = BS.proj(Fh, Fh, EVEN)
    Gn = np.array([[F2.get(a - b, 0) - ((1.5 + 1j * a * w) if a == b else 0) for b in ODD] for a in ODD])
    npm = BN.NP(w)
    keys = [("P", m) for m in ODD] + [("F", m) for m in ODD] + [("C", k) for k in EVEN]

    def jac_at(z):
        Y, _ = BN.state_in(inner, z, w)
        J = np.zeros((7, 7), complex)
        h = 1e-7
        for j, cj in enumerate(keys):
            Yp, Ym = dict(Y), dict(Y)
            Yp[cj] = Y[cj] + h
            Ym[cj] = Y[cj] - h
            fp, fm = npm.rhs0(z, Yp), npm.rhs0(z, Ym)
            for i, ci in enumerate(keys):
                J[i, j] = (fp[ci] - fm[ci]) / (2 * h)
        return J

    def rhs(z, u):
        du = jac_at(z) @ u
        out = du.copy()
        out[0:2] = du[0:2] - u[0:2] / (2 * z * z)
        out[4:7] = du[4:7] - u[4:7] / (2 * z * z)
        return out

    res = {}
    for z0 in (z1, 1e-4):
        M = np.zeros((2, 2), complex)
        Mz1 = np.zeros((2, 2), complex)
        for i in range(2):
            uF = expm(Gn * np.log(z0)) @ np.eye(2)[:, i]
            u0 = np.concatenate([np.zeros(2), uF, np.zeros(3)]) if z0 == z1 else np.concatenate([z0 * uF, uF, np.zeros(3, complex)])
            sol = solve_ivp(rhs, (z0, ustar), u0.astype(complex), method="BDF", rtol=1e-11, atol=1e-16, t_eval=[z1, ustar] if z0 != z1 else [ustar])
            M[:, i] = expm(-Gn * np.log(ustar)) @ sol.y[2:4, -1]
            if z0 != z1:
                Mz1[:, i] = expm(-Gn * np.log(z1)) @ sol.y[2:4, 0]
        res[z0] = M
        if z0 != z1:
            res["z1"] = Mz1
    return res


def check(out):
    """(a) the raw label matrix of the certified transport (box centre, from z1 with zero slow start) against the double-precision
    flow from z1, entry by entry, within the ball radius plus 1e-6 (the box is 2e-6 wide, the centre differs from the box midpoint
    by at most that times the sensitivity); (b) eps_flow >= the numerical label variation ||R~|| from z0 = 1e-4 (b5_label's check, in
    the eigen-coordinates of the box centre, taken here in the raw coordinates scaled by ||V||, ||V^-1||: the bound is
    ||V|| ||V^-1|| times the eigen-coordinate one, so this is the weaker form: eps_flow * ||V|| ||V^-1|| >= ||(M - I)||_inf)"""
    ok = True
    num = numeric_transport(float(out["z1"]), float(out["ustar"]))
    M = num[float(out["z1"])]
    worst, wdiff, wrad = -1.0, 0.0, 0.0
    for i in range(2):
        for j in range(2):
            c = complex(*out["raw_label_mid"][i][j])
            d_ = abs(c - M[i, j])
            wdiff, wrad = max(wdiff, d_), max(wrad, out["raw_label_rad"][i][j])
            worst = max(worst, d_ - out["raw_label_rad"][i][j])
    a_ok = worst < 1e-5 and wdiff < 1e-6              # inside the ball, and the centre equal to the double-precision flow to 1e-6
    print(f"check (a): raw label matrix of the certified transport vs the double-precision flow from z1 (box centre): largest entry "
          f"difference {wdiff:.2e}, ball radius up to {wrad:.2e}, excess over the radius {worst:.2e}: {'PASS' if a_ok else 'FAIL'} "
          f"(bars 1e-5 beyond the radius, 1e-6 for the centre)")
    ok &= a_ok
    M0 = num[1e-4]
    Rn = float(np.max(np.sum(np.abs(M0 - np.eye(2)), axis=1)))
    Vn, Vin = out["V_norm"], out["Vinv_norm"]
    b_ok = out["eps_flow"] * Vn * Vin >= Rn
    print(f"check (b): ||V|| ||V^-1|| eps_flow = {out['eps_flow'] * Vn * Vin:.5f} >= numerical raw label variation from 1e-4 {Rn:.5f}: "
          f"{'PASS' if b_ok else 'FAIL'}")
    ok &= b_ok
    # (c) the start: the label variation of the double-precision flow from 1e-4 to z1 must lie below the Groenwall bound eps1
    Rz = float(np.max(np.sum(np.abs(num["z1"] - np.eye(2)), axis=1)))
    c_ok = out["eps1"] * Vn * Vin >= Rz
    print(f"check (c): ||V|| ||V^-1|| eps1 = {out['eps1'] * Vn * Vin:.5f} >= numerical raw label variation to z1 = {out['z1']}: {Rz:.5f}: "
          f"{'PASS' if c_ok else 'FAIL'}")
    ok &= c_ok
    return ok


def main():
    if "numeric_far" in OPTS:                 # the double-precision label variation of b5_label.py at the given z (not a bound)
        zs = [float(v) for v in OPTS["numeric_far"].split(",")]
        res = LB.numeric_label_variation(zs)
        for z in zs:
            print(f"z = {z}: ||R~|| = {res[z]:.4f} (double precision, from z0 = 1e-4)")
        if "json" in OPTS:
            with open(os.path.join(HERE, OPTS["json"]) if not os.path.isabs(OPTS["json"]) else OPTS["json"], "w") as fh:
                json.dump({"note": "double precision, not a bound: b5_label.numeric_label_variation from z0 = 1e-4", "z": zs,
                           "R": [res[z] for z in zs]}, fh, indent=1)
        return 0
    ustar = OPTS.get("ustar", "0.00850084")
    z1 = OPTS.get("z1", "0.0005")
    try:
        out, ctxd = run(ustar=ustar, z1=z1, dU=float(OPTS.get("dU", "6")), ratio=float(OPTS.get("ratio", "0.6")),
                        Lser=int(OPTS.get("L", "100")), rY=OPTS.get("rY", "0.2"), pp=int(OPTS.get("pp", "640")),
                        ncell=int(OPTS.get("ncell", "60")), box=OPTS.get("box", "1.2e-9"))
    except RuntimeError as ex:
        print(f"FAIL: {ex}")
        print(f"MUTATION {MUT}: caught (exit 1)" if MUT else "checks: FAIL")
        return 1
    ok = out["eps_flow"] < 1
    lab_g, _ = LB.run(ZL=ustar, Zf="0.004489", ncell=60, verbose=False)         # the Groenwall bound at u*, for the record
    out["eps_groenwall_at_ustar"] = lab_g["epsL"]
    out["V_norm"], out["Vinv_norm"] = lab_g["V_norm"], lab_g["Vinv_norm"]
    out["R_harm"] = out["eps_flow"] * lab_g["V_norm"] * lab_g["Vinv_norm"]
    print(f"Groenwall at u*: eps_L = {lab_g['epsL']:.5f}; harmonic ||R|| <= {out['R_harm']:.5f} (B7 needs < 1)")
    if "nocheck" not in OPTS:
        ok &= check(out)
    # a record readable as b5_label.json (b5_jump.py, b7_ift.py): the Groenwall record with the flow's epsL
    rec = dict(lab_g)
    bre_, _, bim_ = OPTS.get("box", "1.2e-9").partition(",")
    covers_polydisc = bool(bim_) and float(bre_) >= 1.001e-6 and float(bim_) >= 1e-6   # the box holds the polydisc of radius 1e-6 about X
    out["box_holds_cauchy_polydisc"] = covers_polydisc
    rec.update(flow=True, epsL=out["eps_flow"], epsL_groenwall=lab_g["epsL"],
               epsL_deriv=(out["eps_flow"] if covers_polydisc else lab_g["epsL"]), flow_pt=out["pt"], flow_psC=out["psC"], flow_z1=z1,
               flow_record=out, ok=bool(lab_g["ok"] and ok))
    if "json" in OPTS:
        with open(os.path.join(HERE, OPTS["json"]) if not os.path.isabs(OPTS["json"]) else OPTS["json"], "w") as fh:
            json.dump(rec, fh, indent=1, default=str)
    if MUT:
        print(f"MUTATION {MUT}: a check must FAIL: {'caught (exit 1)' if not ok else 'NOT caught'}")
        return 1 if not ok else 3
    print("checks: PASS" if ok else "checks: FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
