#!/usr/bin/env python3
"""Lemma P and B7 at M harmonics (proof/B7_M3.md, #364). Needs python-flint 0.9.0; no 80-bit longdouble.

Lemma P(M): chi_nu(p), nu = 1, 3, .., M, rows of the backward transfer of the inner variational flow along the real axis from
xi1 = 0.3 to xi_L = sqrt(u*), over a COMPLEX polydisc X_C around the tilted box P of Theorem A(M) (so that Cauchy's estimate
bounds derivatives on P), in ball arithmetic. J_nu(p) = D+_nu(xi1) - conj D+_{-nu}(xi1) = chi_nu(p)^T psi(xi_L; p), psi = y+ - y-.
It is b7_adjoint.py's argument (proof/B_chain.md 8.2) ported to certify_M's SysM / LohnerM (any M, tilted columns), with
nu = 1, 3, .. as m columns of one adjoint Lohner set.

    python3 b7_M3.py box    --M=3 --out=box.json [--Ro=1e-9] [--Ri=4e-15] [--centre=data/A_M_box_M3_1e-10.json] [--max_steps=N] [--log=f.log]
                            lower-path run over the complex polydisc (ray, arc, real to 0.3): the state set at xi1; --M=1 --Ro=1.1e-8:1e-8 is chain C's box
    python3 b7_M3.py adjoint --M=3 --box=box.json (--ustar=0.00855 | --xil=0.114) --out=adj.json [--max_steps=N] [--log=f.log]
                            the backward run xi1 -> sqrt(u*); chi^(nu) for nu = 1, 3, .. as m columns
    python3 b7_M3.py check --M=3 --adj=b7_M3_adj_M3_0.00855.json --box=b7_M3_box_M3.json
                            chi against n0_margin.py's scipy adjoint at the centre (not rigorous; exit 1 if a ball misses it)
    python3 b7_M3.py E      --M=3                          x_F(u*) and C_E from the H2 chain of j1_close_M3_h2.json (records only)
    python3 b7_M3.py ell    --M=3 --adj=adj.json           sup ||l~_nu||_1: l~0 (I + R~) and the rest
    python3 b7_M3.py b7     --M=3 --adj=adj.json [--kappa=1] [--lnmin=100] [--lnn=L] [--out=f.json] [--chain=t1,t2,.. --chain_lnn=100 --chain_anchor=0.0026
                            --paths=a.json,b.json]       Krawczyk and the degree test for F = J_D + Q on Theorem A(3)'s box; ln n0 and C7
    python3 b7_M3.py chainrec --chain=.. --lnn=100 --out=h2.json   a j1_close_M3_h2.json-format record of that chain, for j1_close_M3.py region / close
    python3 b7_M3.py counts --M=3 | m1ift --M=1             the counts of the sums; the planted M = 1 assembly against chain C's ift record
Mutations (exit 1 = caught): `adjoint --mutate=transpose` and `rowswap` (then `check` exits 1); `check --mutate=nudge`; `m1ift --mutate=lnorm`;
`b7 --mutate=JD|E1e6`; `counts --mutate=counts`. Gates: `check` passes when no ball misses scipy's value (1e-12 of the row's
largest entry) and every midpoint is within 1e-8 of it (the balls are 8.6e-5 and 0.15 wide, so their own test cannot see less);
`m1ift` when ln n0 is within 0.3 and ln C7 within 0.05 of the stored values and the Krawczyk margin ratio is within 0.7 to 0.85.
`ell` and `b7` take `--sbox=1e-9 --tubefac=5781` (lemma S's box and tube factor) and `--amp=1` (a factor on the start amplitude).
"""
import json
import os
import sys
import time

import numpy as np
from flint import acb, arb, acb_mat, arb_mat, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
POS = [a for a in sys.argv[1:] if not a.startswith("--")]
MUT = OPTS.get("mutate")
M = int(OPTS.get("M", "3"))
import validated_int as VI  # noqa: E402
import certify_M as CM  # noqa: E402
import certify_M_sys as CS  # noqa: E402
import certify_M_lohner as CL  # noqa: E402
import fixed_point_M as FPM  # noqa: E402
import la  # noqa: E402

PREC = CM.PREC
I = acb(0, 1)


def s_acb(z):
    return [z.real.str(60, radius=True, more=True), z.imag.str(60, radius=True, more=True)]


def p_acb(p):
    return acb(arb(p[0]), arb(p[1]))


def cb(re, im=None):
    """a complex ball: the square [-re, re] + i [-im, im] (im defaults to re)"""
    return acb(arb(0, arb(re)), arb(0, arb(re if im is None else im)))


# ----------------------------------------------------------------------------------------------------------------------
# start data over a complex box (fixed_point_M.start_data_M with complex x)
# ----------------------------------------------------------------------------------------------------------------------
def start_data_Mc(x, M, r0, arg, theta_sign=+1, cauchy="1e-3", centre=None, kcap=40):
    """fixed_point_M.start_data_M for a COMPLEX parameter box x (list of acb). Same Y_N jets, same fixed point over x and over
    x widened by c(1 + i) (the Cauchy box), derivatives of eta by Cauchy's estimate on the widened box. For real x it is the
    same code as start_data_M (checked by `startcheck`)."""
    ctx.prec = 320
    x = [acb(v) for v in x]
    c = arb(cauchy)
    xc = [acb(v.real + arb(0, c), v.imag + arb(0, c)) for v in x]
    isbox = any(v.real.rad() > 0 or v.imag.rad() > 0 for v in x)
    Maj = FPM.Maj
    if centre is None:
        Maj.BOX = False
        centre = FPM.run_M([acb(v.mid()) for v in x], M, r0, arg, None, verbose=False, kcap=kcap, diag=True)
    Maj.BOX = isbox
    outX = FPM.run_M([acb(v) for v in x], M, r0, arg, None, verbose=False, kmins_in=centre["kmins"], N_in=centre["N"],
                     k_in=centre["k"], diag=True)
    Maj.BOX = True
    outC = FPM.run_M(xc, M, r0, arg, None, verbose=False, kmins_in=centre["kmins"], N_in=centre["N"], k_in=centre["k"],
                     diag=True)
    Maj.BOX = False
    if not (outX["ok"] and outC["ok"]):
        raise RuntimeError(f"fixed point not verified (box {outX['ok']}, Cauchy box {outC['ok']})")
    N, R = centre["N"], outX["R"]
    eb, ebC = FPM.eta_bounds(outX), FPM.eta_bounds(outC)
    odd, even, d, s, g = FPM.series_jet_M(x, M, N)
    xi0 = FPM.xi_start(outX, theta_sign)
    z0 = xi0 * xi0
    zp = [acb(1)]
    for _ in range(N):
        zp.append(zp[-1] * z0)
    P = M + 1
    sm_up = {mu: FPM.up(1 + I * mu * FPM.W0() * xc[1]) for mu in odd}
    r0a = arb(r0)

    def ball(e):
        r = arb(0, e.upper())
        return acb(r, r)
    vals, ders = [], [[] for _ in range(P)]

    def add(jet, e, eC):
        vals.append(jet.v + ball(e))
        for i in range(P):
            ders[i].append(jet.d[i] + ball(eC / c))

    def jsum(coefs, mu):
        acc = FPM.JetN.const(0, P)
        for j in range(N):
            acc = acc + coefs[j][mu] * zp[j]
        return acc
    for mu in odd:
        add(jsum(d, mu) * xi0, r0a * eb[("p", mu)], r0a * ebC[("p", mu)])
    for mu in odd:
        add(jsum(s, mu) * z0, R * (eb[("v", mu)] + sm_up[mu] * eb[("p", mu)]), R * (ebC[("v", mu)] + sm_up[mu] * ebC[("p", mu)]))
    for nu in even:
        add(jsum(g, nu), eb[("c", nu)], ebC[("c", nu)])
    etab = max(eb.values(), key=lambda v: float(v.upper()))
    etabC = max(ebC.values(), key=lambda v: float(v.upper()))
    return xi0, vals, ders, (etab, etabC / c), centre


# ----------------------------------------------------------------------------------------------------------------------
# the lower-path box run over X_C
# ----------------------------------------------------------------------------------------------------------------------
def box_run_c(M, pstr, Cm, widths, out=None, log=None, verbose=False, max_steps=None):
    """certify_M.box_run with a complex polydisc: p = p^ + T x, x_j in the square [-widths_j, widths_j] + i[-widths_j, widths_j]
    (widths: M + 1 numbers, outer first). Returns the dict of the state set at xi1 (the hull) and the run's data."""
    t0 = time.time()
    ctx.prec = CM.KPREC
    s = CS.SysM(M)
    m = M + 1
    Cm = [[arb(x) for x in r] for r in Cm]
    T = CM.T_matrix(Cm, M)
    p = CM.exact_p(pstr)
    dx = [cb(*[x for x in str(w).split(":")]) for w in widths]
    pbox = [p[i] + dx[i] if i < 2 else p[i] + sum((T[i][j] * dx[j] for j in range(2)), acb(0)) + dx[i] for i in range(m)]
    path = CM.path_for(M)
    ctx.prec = PREC
    xi0, vals_c0, ders_c0, eta_c, centre = start_data_Mc([acb(v) for v in p], M, path[0], CM.ARG[M])
    _, vals_x, ders_x, eta_x, _ = start_data_Mc(pbox, M, path[0], CM.ARG[M], centre=centre)
    ctx.prec = PREC
    W0 = CS.W0()
    dirs = [[T[i][k] for i in range(m)] for k in range(m)]
    cols = [[sum((acb(dv[i]) * ders_x[i][k] for i in range(m)), acb(0)) for k in range(len(vals_c0))] for dv in dirs]
    wcol = [W0 * dv[1] for dv in dirs]
    NT, NJ = CM.orders(M)
    lo = CL.start_set(s, vals_c0, W0 * p[1], cols, wcol, dx=dx, N=NT, NJ=NJ)
    lo.max_steps = max_steps
    if log:
        with open(log, "a") as fh:
            fh.write(f"complex box run M = {M} at p^ = {pstr}, widths {list(widths)}, start eta {float(eta_c[0].upper()):.2e}\n")
    steps = CL.integrate(lo, path, verbose=verbose, log=log)[0]
    X = lo.box()
    res = {"M": M, "p": list(pstr), "C": [[CL.s_arb(x) for x in r] for r in Cm], "widths": [str(w) for w in widths],
           "path": [path[0], CM.ARG[M], path[2], path[3]], "steps": steps, "sec": time.time() - t0, "prec": PREC,
           "yX_xi1": [s_acb(x) for x in X[:s.nd]], "w": s_acb(X[s.nd]),
           "state_rad": max(VI.rad_of(x) for x in X[:s.nd]),
           "eta_start": [float(eta_c[0].upper()), float(eta_c[1].upper()), float(eta_x[1].upper())]}
    if out:
        json.dump(res, open(out, "w"), indent=1)
    return res


# ----------------------------------------------------------------------------------------------------------------------
# the adjoint run
# ----------------------------------------------------------------------------------------------------------------------
class AdjLohnerM(CL.LohnerM):
    """CL.LohnerM with an adjoint matrix carried along: columns chi^(nu) (nd x m), chi_{k+1} in [J_k]^-T chi_k, J_k the enclosure
    of the step Jacobian over the whole set (dynamic nd x nd block). Same Lohner update as the derivative columns."""

    def set_adjoint(self, cols):
        nd, m = self.s.nd, len(cols)
        cA = acb_mat([[cols[j][i] for j in range(m)] for i in range(nd)])
        self.adj = (cA, arb_mat([[1 if i == j else 0 for j in range(2 * nd)] for i in range(2 * nd)]), arb_mat(2 * nd, m))

    def adj_box(self):
        cA, QA, qA = self.adj
        return cA + VI.unstack(QA * qA)

    def _step(self, leg, t0, h):
        s, N, n = self.s, self.N, self.s.n
        VI.require_zero_in_q(self.q)
        X = self.box()
        Yt, T = CL.lemma6_common.apriori(s, leg, t0, h, X)
        if Yt is None:
            return False
        Vt = CL.lemma6_common.apriori_V(s, leg, T, Yt, h)
        if Vt is None:
            return False
        hh = acb(h)
        hN1 = hh ** (N + 1)
        Yc, _ = CL.taylor_Y(s, leg, acb(t0), self.c, N)
        Yr, ctr = CL.taylor_Y(s, leg, T, Yt, N + 1)
        nd = s.nd
        phic = [VI.evalpoly(Yc[i], hh, N) + hN1 * VI.coef(Yr[i], N + 1) for i in range(nd)] + self.c[nd:]
        NJ = self.NJ or N
        assert NJ <= N
        _, ctxX = CL.taylor_Y(s, leg, acb(t0), X, NJ)
        Vk = CL.taylor_V(s, ctxX, NJ)
        ctrJ = CL.truncate_ctx(ctr, NJ + 2) if NJ < N else ctr
        VR = CL.taylor_V(s, ctrJ, NJ + 1)
        J = Vk[NJ]
        for k in range(NJ - 1, -1, -1):
            J = J * hh + Vk[k]
        J = J + hh ** (NJ + 1) * (VR[NJ + 1] * Vt)
        JR = VI.realify(J)
        cnew = [acb(v.mid()) for v in phic]
        e = VI.stack(acb_mat([[phic[i] - cnew[i]] for i in range(n)]))
        A = JR * self.Q
        Qn = VI.from_np_r(VI.qr_pivot(VI.to_np_r(A), [float(abs(x).upper()) for x in self.q]))
        Qi = Qn.inv()
        qn = (Qi * A) * arb_mat([[x] for x in self.q]) + Qi * e
        # ---- adjoint block ----
        Jyy = acb_mat([[J[i, j] for j in range(nd)] for i in range(nd)])
        Jinv = Jyy.inv()
        Mt = Jinv if MUT == "transpose" else Jinv.transpose()
        cA, QA, qA = self.adj
        m = cA.ncols()
        MC = Mt * cA
        cAn = acb_mat([[acb(MC[i, j].mid()) for j in range(m)] for i in range(nd)])
        AV = VI.realify(Mt) * QA
        QAn = VI.from_np_r(VI.qr_pivot(VI.to_np_r(AV), [max(float(abs(qA[i, j]).upper()) for j in range(m)) for i in range(2 * nd)]))
        QAi = QAn.inv()
        newadj = (cAn, QAn, (QAi * AV) * qA + QAi * VI.stack(MC - cAn))
        self.c, self.Q, self.q = cnew, Qn, [qn[i, 0] for i in range(2 * n)]
        self.adj = newadj
        return True


def sigma_perm(s):
    """sigma on the state index: (D, mu) <-> (D, -mu), (S, mu) <-> (S, -mu), (C, nu) <-> (C, -nu)"""
    inv = {v: k for k, v in s.idx.items()}
    return [s.idx[(inv[i][0], -inv[i][1])] for i in range(s.nd)]


def adjoint_run(bx, xil, max_steps=None, log=None, verbose=False, ustar=None):
    """xil: the end point (a decimal string) or, with ustar, sqrt(u*) as a ball at PREC bits (u* exactly the decimal given)"""
    ctx.prec = PREC
    if ustar is not None:
        xil = arb(ustar).sqrt()
    s = CS.SysM(bx["M"])
    nd = s.nd
    perm = sigma_perm(s)
    yb = [p_acb(p) for p in bx["yX_xi1"]]
    ys = [yb[perm[i]].conjugate() for i in range(nd)]
    H = [yb[i].union(ys[i]) for i in range(nd)] + [p_acb(bx["w"])]
    n = s.n
    c = [acb(z.mid()) for z in H]
    q = [H[i] - c[i] for i in range(n)]
    Q = acb_mat([[1 if i == j else 0 for j in range(n)] for i in range(n)])
    lo = AdjLohnerM(s, c, Q, q, CM.orders(bx["M"])[0], None)
    lo.NJ = CM.orders(bx["M"])[1]
    lo.max_steps = max_steps
    cols = []
    for nu in range(1, bx["M"] + 1, 2):
        e = [acb(0)] * nd
        e[s.idx[("D", nu)]] = acb(1)                 # chi^(nu)(xi1) = e_{D, +nu}
        cols.append(e)
    if MUT == "rowswap" and len(cols) > 1:
        cols[1] = cols[0]
    lo.set_adjoint(cols)
    t0 = time.time()
    leg = CS.LegM("real", "0.3", xil, 0)
    xil = str(ustar) if ustar is not None else str(xil)
    steps = lo.run(leg, 1e-3, verbose, log)
    chi = lo.adj_box()
    X = lo.box()
    rel = [max(VI.rad_of(chi[i, j]) for i in range(nd)) / max(float(abs(chi[i, j]).upper()) for i in range(nd)) for j in range(chi.ncols())]
    return {"M": bx["M"], "xil": xil, "ustar": ustar, "steps": steps, "sec": time.time() - t0, "mutate": MUT,
            "chi": [[s_acb(chi[i, j]) for i in range(nd)] for j in range(chi.ncols())],
            "y_xiL": [s_acb(x) for x in X[:nd]], "state_rad": max(VI.rad_of(x) for x in X[:nd]), "chi_rad_rel": rel,
            "order": [f"{k[0]}{k[1]:+d}" for k, _ in sorted(s.idx.items(), key=lambda kv: kv[1])]}


# ----------------------------------------------------------------------------------------------------------------------
# a double-precision check (NOT rigorous, shares no integration code): n0_margin.py's scipy adjoint at the centre
# ----------------------------------------------------------------------------------------------------------------------
def check(adj, bx):
    sys.argv = [sys.argv[0], f"--M={adj['M']}"]
    import n0_margin as NM
    p = [float(arb(x).mid()) for x in bx["p"]]
    r = NM.path_run(p, cols=False)
    sysm = r["sysm"]
    xl = float(adj["ustar"]) ** 0.5 if adj.get("ustar") else float(adj["xil"])
    Y, _ = NM.real_axis(r, xil=xl)
    chi, nst = NM.adjoint(sysm, Y, xil=xl)
    odd = [int(sysm.k[i]) for i in sysm.io]
    even = [int(sysm.k[i]) for i in sysm.ie]
    names = [f"D{m:+d}" for m in odd] + [f"S{m:+d}" for m in odd] + [f"C{m:+d}" for m in even]
    pos = {nm: i for i, nm in enumerate(names)}
    worst = 0.0
    midd = 0.0
    radmax = 0.0
    for a, nu in enumerate(range(1, adj["M"] + 1, 2)):
        for j, nm in enumerate(adj["order"]):
            ref = p_acb(adj["chi"][a][j])
            num = chi[a, pos[nm]]
            if MUT == "nudge":                                  # scipy's value moved by 1e-7 of the row's largest entry: under the old gate of 1e-6
                num = num + 1e-7 * max(abs(chi[a, k]) for k in range(chi.shape[1]))
            err = abs(complex(float(ref.real.mid()), float(ref.imag.mid())) - num)
            rad = VI.rad_of(ref)
            scale = max(abs(chi[a, k]) for k in range(chi.shape[1]))
            rel = max(err - rad, 0) / scale
            worst = max(worst, rel)
            midd = max(midd, abs(complex(float(ref.real.mid()), float(ref.imag.mid())) - num) / scale)
            radmax = max(radmax, rad / scale)
    print(f"midpoints against scipy: worst |mid - scipy| / max|chi_nu| = {midd:.2e}; max|chi| scipy {float(np.abs(chi).max()):.4e}")
    print(f"adjoint against scipy DOP853 (n0_margin.py, {nst} steps): worst excess beyond the ball, relative to max|chi_nu| = {worst:.2e}")
    print(f"widest ball radius, relative to max|chi_nu|: {radmax:.2e}")
    return worst, midd, radmax


# ----------------------------------------------------------------------------------------------------------------------
# B5(2) at M = 3: E~ at u* from the real-axis bridge of J1_close_M3 (records only)
# ----------------------------------------------------------------------------------------------------------------------
def load_j1():
    sys_argv = sys.argv
    sys.argv = [sys.argv[0], "--M=3"]
    import j1_close_M3 as J
    sys.argv = sys_argv
    return J


def xstar(ustar="0.00855", lnn=82.0, pad=1e-12, targets=(0.003, 0.0036, 0.0045, 0.0058), seg=None, paths=None, infl="1e-12", anchor=0.0027):
    """x at u* (per unit eps, in the units of the H2 bridge: |W_P|, |W_C| <= x eps, |W_Phi| <= x eps z) of the chain of
    j1_close_M3_h2.json (ln n = 82, pad 1e-12: targets 0.003, 0.0036, 0.0045, 0.0058), by j1_close_M3.bridge_M from the last target to
    u*, with the sups of the real segment at L0 = 82 (j1_close_M3_seg_*.json: cells widened by 1e-6) and the frame of lemma S's G.
    Every stage of the chain is rechecked: the bridge from each target to the next must keep max x eps / z below the pad."""
    J = load_j1()
    H = J.H
    A, la_ = J.A, J.la
    seg = json.load(open(os.path.join(HERE, seg or f"j1_close_M3_seg_{ustar}.json")))
    rows = []
    for pth in (paths or ["j1_close_M3_path.json"]):
        rows += [r for r in json.load(open(os.path.join(HERE, pth)))["rows"] if r["ok"]]
    fr = seg["frame"]
    eps_ = arb(infl)
    frame = dict(nV=A(repr(fr["nV"])) * (1 + eps_), nVi=A(repr(fr["nVi"])) * (1 + eps_), mu_hi=A(repr(fr["mu_hi"])) + eps_,
                 mu_lo=A(repr(fr["mu_lo"])) - eps_, delta=A(repr(fr["delta"])) * (1 + eps_) + eps_)
    cells = [dict(t1=A(repr(c["t1"])), t2=A(repr(c["t2"])), gF=A(repr(c["gF"])), gP=A(repr(c["gP"])), gC=A(repr(c["gC"])), kP=A(repr(c["kP"])),
                  kC=A(repr(c["kC"])), R_phi=A(repr(seg["sups"]["R_phi"])), R_C=A(repr(seg["sups"]["R_C"])), TF=A(repr(seg["sups"]["TF"])),
                  ell={k: A(repr(v)) for k, v in c["ell"].items()}) for c in seg["cells"]]
    # the stored floats are upper bounds already (float of arb.upper()); a relative inflation covers the rounding of the decimal
    def infl_up(v):
        return v * (1 + eps_)
    for c in cells:
        for k in ("gF", "gP", "gC", "kP", "kC", "R_phi", "R_C", "TF"):
            c[k] = infl_up(c[k])
        c["ell"] = {k: infl_up(v) for k, v in c["ell"].items()}
    u = A(ustar)
    eps = la.exp(A(-lnn))
    padA = A(repr(pad))
    h2 = json.load(open(os.path.join(HERE, "j1_close_M3_h2.json")))
    anc = next(a for a in h2["anchors"] if abs(a["Z"] - anchor) < 1e-9)
    state = dict(t=A(repr(anc["s0"])), x={k: A(repr(v)) for k, v in anc["x"].items()})
    trace = []
    for tg in list(targets) + [None]:
        t0, xs0 = state["t"], state["x"]
        if tg is None and abs(float(t0.mid()) - float(u.mid())) < 1e-15:      # the last target is u*: nothing to bridge
            fin = dict(xs0)
            continue
        zend = A(repr(tg)) if tg is not None else u
        grid = H.geo_grid(t0, zend, 0.0002)
        br = J.bridge_M(frame, H.sups_from(cells, t0), t0, xs0, zend, grid, eps)
        need = max(float(b["need"].upper()) for b in br)
        trace.append(dict(from_=float(t0.mid()), to=float(zend.mid()), need_over_pad=need / pad,
                          x_end={k: float(br[-1][k].upper()) for k in "PFCv"}))
        if need > pad:
            raise RuntimeError(f"the bridge from {float(t0.mid())} to {float(zend.mid())} leaves the pad: {need / pad:.3g}")
        if tg is not None:
            row = next(r for r in rows if abs(r["t"] - tg) < 1e-12)
            if float(max(row["x_end"].values())) * float(eps.upper()) / tg > pad:
                raise RuntimeError(f"target {tg}: x_end eps / t above the pad")
            state = dict(t=A(repr(tg)), x={k: A(repr(v)) for k, v in row["x_end"].items()})
        else:
            fin = br[-1]
    if targets and abs(targets[-1] - float(arb(ustar).mid())) < 1e-12:       # the last target is u* itself: its own x_end, no bridge
        fin = state["x"]
    return dict(x={k: fin[k] for k in "PFCv"}, trace=trace, frame=frame, targets=list(targets), lnn=lnn, pad=pad)


def CE_of(xr, ustar="0.00855", mu_hi=None, nVi=None):
    """C_E = e^{1/(2u*)} u*^{1 - mu_hi} ||V^-1|| 2 x_F (the sum x_{Phi,mu} + x_{Phi,-mu} of B_chain 3 by the single bound x_F of every harmonic)"""
    fr = xr["frame"]
    u = arb(ustar)
    ce = la.exp(1 / (2 * u)) * la.pow_arb(u, 1 - fr["mu_hi"]) * fr["nVi"] * 2 * xr["x"]["F"]
    return ce


def rowabs1(v):
    """l1 norm of a row; with --mutate=counts only the first entries M = 1's counts (NO = 2, NE = 3) would have summed"""
    v = list(v)
    if MUT == "counts":
        v = v[:2] if len(v) == M + 1 else v[:3] if len(v) == M + 2 else v
    return sum((VI_up(x) for x in v), arb(0))


def used_counts():
    """the counts this script's sums run over: NO, NE (entries of a harmonic row), N (unknowns of the (P, Phi, C) system)"""
    if MUT == "counts":
        return dict(NO=2, NE=3, N=7)
    s = CS.SysM(M)
    return dict(NO=len(range(-M, M + 1, 2)), NE=len(range(-(M + 1), M + 2, 2)), N=s.nd)


def cmd_counts():
    want = dict(NO=M + 1, NE=M + 2, N=3 * M + 4)
    got = used_counts()
    print(f"M = {M}: counts used {got}, by enumeration (NO = M + 1, NE = M + 2, N = 3M + 4) {want}")
    return 0 if got == want else 1


def VI_up(x):
    return arb(abs(x).upper())


def ell_bound_M3(adj, xr, ustar="0.00855", flow=None, z1="5.042898757493765e-4", eps_rec=None, sbox="1e-9", tubefac="5781", amp=1):
    """sup of ||l~_nu||_1 (rows nu = 1, 3; the row acting on |S~|_inf) over the box that Lemma P's enclosure and lemma S(3)'s real box
    cover: l~ = l~0 (I + R~) + rest, l~0 = u* e^{-1/(2u*)} chi_S C^-1 V u*^Lambda (b7_ift.ell_bound at M = 3), ||R~||_inf from the label flow
    (record), rest = the P and C parts of the fast-type solutions at u* from the homogeneous bridge (the H2 bridge with its forcing and
    eps-part terms set to zero, started at z1 with unit label amplitude). Returns balls."""
    J = load_j1()
    H = J.H
    BB = H.BB
    A = J.A
    ctx.prec = 192
    inner = H.Inner(H.RP, sbox, tubefac)
    fr = H.label_frame(inner)
    u = A(ustar)
    xi = u.sqrt()
    q = inner.cell(acb(u), H.up(u), arb(0))
    ODD, EVEN = H.ODD, H.EVEN
    NO = len(ODD)
    C = q["C"]
    Cm = acb_mat([[C.get(a - b, acb(0)) for b in ODD] for a in ODD])
    Ci = Cm.inv()
    w = inner.rep["w"]
    Dg = acb_mat([[(1 + I * a * w) if a == b else acb(0) for b in ODD] for a in ODD])
    lam, V = fr["lam"], fr["V"]
    upl = acb_mat([[la.exp(lam[j] * la.log(u)) if i == j else acb(0) for j in range(NO)] for i in range(NO)])
    ef = la.exp(-1 / (2 * u))
    order = adj["order"]
    pos = {nm: i for i, nm in enumerate(order)}
    out = dict(rows=[])
    # the bridge for the slow parts
    seg = json.load(open(os.path.join(HERE, f"j1_close_M3_seg_{ustar}.json")))
    t0 = A(z1)
    nV, nVi, mu_lo, mu_hi = fr["nV"], fr["nVi"], fr["mu_lo"], fr["mu_hi"]
    Phi0 = nV * la.pow_arb(t0, mu_lo) * la.exp(-1 / (2 * t0)) * A(repr(amp))        # |Phi(z1)| per unit |S~|_inf
    er = (eps_rec or {}).get("sP", 3.8e-11), (eps_rec or {}).get("sC", 4.5e-17)
    xs0 = dict(P=(t0 + A(repr(er[0])) * 10) * Phi0, F=Phi0 / t0, C=A(repr(er[1])) * 10 * Phi0, v=arb(0))
    cells = []
    for c in seg["cells"]:
        cells.append(dict(t2=A(repr(c["t2"])), **{k: A(repr(c[k])) * (1 + arb("1e-12")) for k in ("gF", "gP", "gC", "kP", "kC")},
                          R_phi=arb(0), R_C=arb(0), TF=arb(0), ell={k: arb(0) for k in "PFCv"}))
    frame = dict(nV=nV, nVi=nVi, mu_hi=mu_hi, mu_lo=mu_lo, delta=fr["delta"])
    br = J.bridge_M(frame, H.sups_from(cells, t0), t0, xs0, u, [u], arb(1))[0]
    pt, psC = br["P"], br["C"]
    sQ = sum((VI_up(q["Q"][m]) for m in ODD), arb(0))
    Rn = arb(repr(flow["norm_R"])) * (1 + arb("1e-12"))
    for a, nu in enumerate(range(1, adj["M"] + 1, 2)):
        ch = [p_acb(x) for x in adj["chi"][a]]
        chD = [ch[pos[f"D{m:+d}"]] for m in ODD]
        chS = [ch[pos[f"S{m:+d}"]] for m in ODD]
        chC = [ch[pos[f"C{m:+d}"]] for m in EVEN]
        rowS = acb_mat([chS])
        l0 = (rowS * Ci * V * upl) * acb(u * ef)
        l0n = rowabs1([l0[0, j] for j in range(NO)])
        rhoP = [xi * chD[j] + (rowS * Ci * Dg)[0, j] * u for j in range(NO)]          # the P part of l~: D = xi P, S = z C^-1 (Phi + Dg P - [psi_C Q])
        SC = rowS * Ci
        rhoC = [chC[k] - u * sum((SC[0, a] * q["Q"][ODD[a] - EVEN[k]] for a in range(NO) if (ODD[a] - EVEN[k]) in ODD), acb(0)) for k in range(len(EVEN))]
        t1 = rowabs1(rhoP) * pt
        t2 = arb(0)
        t3 = arb(0)
        t4 = rowabs1(rhoC) * psC
        rest = t1 + t4
        t1n = xi * rowabs1(chD) * pt + u * rowabs1([(rowS * Ci * Dg)[0, j] for j in range(NO)]) * pt        # without the cancellation, for the record
        out.setdefault("nocancel", []).append(t1n)
        out["rows"].append(dict(nu=nu, l0=l0, l0norm=l0n, rest=rest, tot=l0n * (1 + Rn) + rest, terms=(t1, t2, t3, t4)))
    out.update(pt=pt, psC=psC, Rn=Rn, sQ=sQ, frame=frame, fr=fr)
    return out


# ----------------------------------------------------------------------------------------------------------------------
# B7 at M harmonics: Krawczyk's test and the degree test for F = J_D + Q on Theorem A(M)'s box
# ----------------------------------------------------------------------------------------------------------------------
def kdata(boxfile):
    """from Theorem A(M)'s box run (certify_M.krawczyk_test's assembly): Y, the Lohner-set products Y g(p^) and Y Dg(X), the widths"""
    bx = json.load(open(boxfile))
    Mx = bx["M"]
    m = Mx + 1
    ctx.prec = CM.KPREC
    s = CS.SysM(Mx)
    ell = CM.jump_rows(s, None)
    Cm = [[arb(x) for x in r] for r in bx["C"]]
    T = CM.T_matrix(Cm, Mx)
    cb_, Qb, qb, varb = CL.load_lohner(bx["sets"])
    Dg0 = arb_mat(CM.apply_var(ell, varb))
    Dmid = arb_mat([[arb(Dg0[i, j].mid()) for j in range(m)] for i in range(m)])
    Yb = Dmid.inv()
    Y = arb_mat([[arb(Yb[i, j].mid()) for j in range(m)] for i in range(m)])
    Yl = Y * ell
    Yg = CM.apply_set(Yl, cb_, Qb, qb)
    YJ = CM.apply_var(Yl, varb)
    g = CM.apply_set(ell, cb_, Qb, qb)
    h = arb(bx["h"])
    widths = [h, h] + [arb(bx["w"][(i // 2) % len(bx["w"])]) for i in range(Mx - 1)]
    return dict(M=Mx, m=m, Y=Y, Yg=Yg, YJ=YJ, g=g, widths=widths, T=T, Dg=Dg0)


def up_(x):
    return arb(abs(x).upper())


def b7_core(kd, NQ, NQ_deriv_factor, N_ell, nV, nVi, rho_R, CE_over_n, polyR):
    """Krawczyk's test for F = g + Q (|Q_k| <= NQ at every real p of X, sup over the polydisc kappa NQ, |dQ/dx_j| <= kappa NQ / (R_j - w_j) by
    Cauchy) and the degree test: returns (krawczyk margins, degree margin ratio)"""
    m, Y, YJ, Yg, w = kd["m"], kd["Y"], kd["YJ"], kd["Yg"], kd["widths"]
    Ynorm = [sum((up_(Y[i, k]) for k in range(m)), arb(0)) for i in range(m)]          # ||Y_i||_1
    Esum, c = [], []
    for i in range(m):
        e = arb(0)
        for j in range(m):
            Mij = (arb(1) if i == j else arb(0)) - YJ[i][j]
            e += up_(Mij) * w[j]
        Esum.append(e)
        c.append(up_(Yg[i]))
    relmar = [1 - (c[i] + Esum[i]) / w[i] for i in range(m)]                  # the test without Q: A(M)'s relative margins
    # with Q
    dq = sum((w[j] / (polyR[j] - w[j]) for j in range(m)), arb(0)) * NQ_deriv_factor      # sum_j w_j / r_j kappa
    kr = []
    for i in range(m):
        tot = c[i] + Esum[i] + Ynorm[i] * NQ * (1 + dq)
        kr.append(1 - tot / w[i])
    # degree: min over the boundary of |g|_inf >= min_i w_i relmar_i / ||Y_i||_1
    mbd = min((w[i] * relmar[i] / Ynorm[i] for i in range(m)), key=lambda x: float(x.lower()))
    return dict(relmar=relmar, kr=kr, mbd=mbd, Ynorm=Ynorm, Esum=Esum, c=c)


def vnorm_plus(fr):
    """||V||_inf over the rows nu = +1, +3 (the harmonics > 0): V's row sums"""
    V = fr["V"]
    ODD = list(range(-M, M + 1, 2))
    return max(sum((up_(V[i, j]) for j in range(V.ncols())), arb(0)) for i, mu in enumerate(ODD) if mu > 0)


def rho_Rk(flow):
    """max over the + rows of the row sums of |R_k| = |V R~ V^-1| from the flow record's raw = V (I + R~) V^-1 (midpoints and radii)"""
    raw = flow["raw_mid"]
    rad = flow["raw_rad"]
    ODD = list(range(-M, M + 1, 2))
    best = arb(0)
    for i, mu in enumerate(ODD):
        if mu < 0:
            continue
        sm = arb(0)
        for j in range(len(ODD)):
            z = acb(arb(repr(raw[i][j][0])), arb(repr(raw[i][j][1]))) - (1 if i == j else 0)
            sm += up_(z) + arb(repr(rad[i][j])) * 2          # the stored radius is max(Re rad, Im rad): |error| <= sqrt 2 rad
        best = sm if sm > best else best
    return best * (1 + arb("1e-9"))


def ell_opts():
    """lemma S's box and tube factor for the homogeneous bridge, and a factor on its start amplitude (all as the J1 record took them
    unless given: --sbox=1e-9 --tubefac=5781 --amp=1)"""
    return dict(sbox=OPTS.get("sbox", "1e-9"), tubefac=OPTS.get("tubefac", "5781"), amp=float(OPTS.get("amp", "1")))


def cmd_b7(adjf, boxf, ustar="0.00855", kappa=1.0, lnmin=100.0, polyR=None, mutate=None, lnn_only=None):
    J = load_j1()
    ctx.prec = 192
    adj = json.load(open(adjf))
    flow = json.load(open(os.path.join(HERE, f"j1_close_M3_flow_{ustar}.json")))
    eps = json.load(open(os.path.join(HERE, "j1_close_M3_eps.json")))["rows"]
    epsr = next(iter(eps.values()))
    if "chain" in OPTS:                                    # a chain other than the J1 record's: its targets, ln n, anchor and extra path records
        xr = xstar(ustar, lnn=float(OPTS.get("chain_lnn", "100")), targets=tuple(float(t) for t in OPTS["chain"].split(",")),
                   anchor=float(OPTS.get("chain_anchor", "0.0026")), paths=["j1_close_M3_path.json"] + [x for x in OPTS.get("paths", "").split(",") if x])
    else:
        xr = xstar(ustar)
    CE = CE_of(xr, ustar)
    ev = ell_bound_M3(adj, xr, ustar, flow, eps_rec=epsr, **ell_opts())
    rows = list(ev["rows"])
    Nl = max((r["tot"] for r in rows), key=lambda x: float(x.upper()))
    fr = xr["frame"]
    nV, nVi = fr["nV"], fr["nVi"]
    inv = arb(repr(flow["norm_IR_inv"])) * (1 + arb("1e-9"))
    rho = rho_Rk(flow)
    kd = kdata(boxf)
    if mutate == "JD":                                  # Theorem A's centre value shifted by 5e-11 (1 + i)
        sh = arb_mat([[arb("5e-11")] for _ in range(kd["m"])])
        Ysh = kd["Y"] * sh
        kd["Yg"] = [kd["Yg"][i] + Ysh[i, 0] for i in range(kd["m"])]
    if mutate == "E1e6":
        CE = CE * 1000000
    Rrad = polyR or [arb("1e-9")] * 2 + [arb("4e-15")] * (M - 1)
    w = kd["widths"]
    NQ_over_E = Nl * inv                                   # |Q_k| <= N_l ||(I + R~)^-1|| |E~|
    out = dict(lnCE=float(la.log(CE).upper()), Nl=float(Nl.upper()), Nl_rows=[float(r["tot"].upper()) for r in rows], inv=float(inv.upper()),
               rho_Rk=float(rho.upper()), nV=float(nV.upper()), nVi=float(nVi.upper()), kappa=kappa, polyR=[float(x.upper()) for x in Rrad],
               x_F=float(xr["x"]["F"].upper()))
    first, scan, firstK, firstD = None, [], None, None
    lns = [lnn_only] if lnn_only is not None else [lnmin + k * 0.05 for k in range(0, 1201)]
    for ln in lns:
        En = CE * la.exp(arb(-ln))
        NQ = NQ_over_E * En
        core = b7_core(kd, NQ, arb(repr(kappa)), None, None, None, None, None, Rrad)
        okK = all(bool(x > 0) for x in core["kr"])
        lhs = (1 - rho) * core["mbd"] / (Nl * nVi)
        rhs = vnorm_plus(ev["fr"]) * En
        okD = bool(lhs > rhs)
        scan.append((ln, okK, okD, [float(x.lower()) for x in core["kr"]], float(lhs.lower()) / max(float(rhs.upper()), 1e-300)))
        firstK = ln if (okK and firstK is None) else firstK
        firstD = ln if (okD and firstD is None) else firstD
        if okK and okD and first is None:
            first = ln
    res = dict(out, ln_n0_krawczyk=firstK, ln_n0_degree=firstD, ln_n0=first, scan_first=[s_ for s_ in scan[:1]], relmar=[float(x.lower()) for x in core["relmar"]], mbd=float(core["mbd"].lower()),
               Ynorm=[float(x.upper()) for x in core["Ynorm"]])
    # C7: |p_n - p*|_inf <= C7 / n
    if first is not None:
        e = max(core["Esum"][i] / w[i] for i in range(kd["m"]))              # row sums of |E| in scaled coordinates (with the Q part it is bounded by 1 - margin)
        sf = max((core["Ynorm"][k] / w[k] for k in range(kd["m"])), key=float)
        T = kd["T"]
        tw = max((sum((up_(T[i][j]) * w[j] for j in range(kd["m"])), arb(0)) for i in range(kd["m"])), key=float)
        C7 = tw * sf * NQ_over_E * CE / (1 - e)
        res["C7"] = float(C7.upper())
        res["lnC7"] = float(la.log(C7).upper())
        res["Esum_max"] = float(e.upper())
    # monotone: every ln n above the first passes
    if first is not None and lnn_only is None:
        res["monotone"] = all(r[1] and r[2] for r in scan if r[0] >= first)
    res["last_scan"] = scan[-1] if lnn_only is None else scan[0]
    return res


def cmd_m1ift(chain="C"):
    """the planted check at M = 1: this file's Krawczyk/degree assembly (kdata, b7_core) on Theorem A(1)'s box run by certify_M, with chain C's
    stored l~, C_E, eps_L, ||V||, ||V^-1|| (b1_ustar_C_ift.json, _jump_Kf.json, _labelchain.json), against the stored ln n0 and ln C7.
    The degree test is b7_ift.py's literal one: (1 - ||V|| ||V^-1|| eps_L) m / (l ||V^-1||) > ||V|| |E|; m = this file's lower bound of |J_D| on the
    boundary (the Krawczyk margins), C7 from Y. Prints how close."""
    ctx.prec = 192
    ift = json.load(open(os.path.join(HERE, f"b1_ustar_{chain}_ift.json")))
    jump = json.load(open(os.path.join(HERE, f"b1_ustar_{chain}_jump_Kf.json")))
    lab = json.load(open(os.path.join(HERE, f"b1_ustar_{chain}_labelchain.json")))
    kd = kdata(os.path.join(HERE, "data/A_M_box_M1_1e-9.json"))
    L = arb(repr(ift["lnorm"])) * (arb("1.15") if MUT == "lnorm" else 1)       # the mutation: l~ 15 % too large
    CE = arb(repr(jump["CE"]))
    epsL = arb(repr(jump["epsL"]))
    Vn, Vin = arb(repr(lab["V_norm"])), arb(repr(lab["Vinv_norm"]))
    core = b7_core(kd, arb(0), arb(1), None, None, None, None, None, [arb("1e-8")] * 2)
    mbd = core["mbd"]
    Rh = Vn * Vin * epsL
    first = None
    for L10 in range(5500, 11001, 5):
        lnn = arb(L10) / 100
        En = CE * la.exp(-lnn)
        if bool((1 - Rh) * mbd / (L * Vin) > Vn * En):
            first = float(lnn.mid())
            break
    e = max(core["Esum"][i] / kd["widths"][i] for i in range(kd["m"]))
    sf = max((core["Ynorm"][k] / kd["widths"][k] for k in range(kd["m"])), key=float)
    tw = max((sum((up_(kd["T"][i][j]) * kd["widths"][j] for j in range(kd["m"])), arb(0)) for i in range(kd["m"])), key=float)
    C7 = tw * sf * L / (1 - epsL) * CE / (1 - e)
    print(f"M = 1, chain {chain}: min |J_D| on the boundary: here {float(mbd.lower()):.4e} (Krawczyk margins), stored {ift['minbd']:.4e} (ratio {float(mbd.lower()) / ift['minbd']:.4f})")
    print(f"ln n0 (degree test): here {first}, stored {ift['ln_n0']} (the stored value is the larger of the Krawczyk and degree thresholds)")
    print(f"ln C7: here {float(la.log(C7).upper()):.3f}, stored {ift['lnC7']:.3f}")
    return dict(mbd=float(mbd.lower()), minbd_stored=ift["minbd"], ln_n0=first, ln_n0_stored=ift["ln_n0"], lnC7=float(la.log(C7).upper()), lnC7_stored=ift["lnC7"])


def chainrec(targets, lnn, pad, anchor, paths, out):
    """a j1_close_M3_h2.json-format record of one chain that this file builds (the targets in order, each stage's bridge checked against the pad by
    xstar), so that j1_close_M3.py region and close can be run on a chain the BFS of j1_h2_path_M3.run_chain would not pick"""
    h2 = json.load(open(os.path.join(HERE, "j1_close_M3_h2.json")))
    xr = xstar("0.00855", lnn=lnn, pad=pad, targets=tuple(targets), anchor=anchor, paths=paths)
    stages = [dict(from_=t["from_"], to=t["to"], need_over_pad=t["need_over_pad"]) for t in xr["trace"]]
    anc = next(a for a in h2["anchors"] if abs(a["Z"] - anchor) < 1e-9)
    row = dict(lnn=lnn, pad=pad, closes=True, anchor=anchor, s0=anc["s0"], targets=list(targets), stages=stages)
    json.dump(dict(h2, rows=[row]), open(out, "w"), indent=1)
    return row


def main():
    cmd = POS[0] if POS else "adjoint"
    if cmd == "box":
        if M == 1:
            pstr, Cm = ["2.5421480475", "0.7769940136"], []
        else:
            cen = json.load(open(os.path.join(HERE, OPTS.get("centre", "data/A_M_box_M3_1e-10.json"))))
            pstr, Cm = cen["p"], [[arb(x) for x in r] for r in cen["C"]]
        wd = [OPTS.get("Ro", "1e-9")] * 2 + [OPTS.get("Ri", "4e-15")] * (M - 1)
        res = box_run_c(M, pstr, Cm, wd, out=OPTS.get("out"), log=OPTS.get("log"), verbose=bool(OPTS.get("verbose")),
                        max_steps=int(OPTS["max_steps"]) if "max_steps" in OPTS else None)
        print(f"box run M = {M}: steps {res['steps']}, state radius at xi1 {res['state_rad']:.2e}, {res['sec']:.0f} s")
        return 0
    if cmd == "adjoint":
        bx = json.load(open(OPTS["box"]))
        res = adjoint_run(bx, OPTS.get("xil"), ustar=OPTS.get("ustar"), max_steps=int(OPTS["max_steps"]) if "max_steps" in OPTS else None,
                          log=OPTS.get("log"), verbose=bool(OPTS.get("verbose")))
        if "out" in OPTS:
            json.dump(res, open(OPTS["out"], "w"), indent=1)
        print(f"adjoint {bx['M']} xi1 -> {res['xil']}: {res['steps']} steps, {res['sec']:.0f} s; state radius {res['state_rad']:.2e}; "
              f"chi relative radius {res['chi_rad_rel']}")
        return 0
    if cmd == "check":
        adj, bx = json.load(open(OPTS["adj"])), json.load(open(OPTS["box"]))
        w, midd, radmax = check(adj, bx)
        ok = w < 1e-12 and midd < 1e-8                    # measured: excess 0, midpoints 5.7e-10 (M = 3), 1.6e-11 (M = 1)
        print("PASS" if ok else "FAIL")
        if MUT:
            print(f"MUTATION {MUT}: the check must FAIL: {'caught' if not ok else 'NOT caught'}")
            return 1 if not ok else 3
        return 0 if ok else 1
    if cmd == "m1ift":
        r = cmd_m1ift(OPTS.get("chain", "C"))
        # measured: ln n0 65.05 against 64.8 (this file's margin is 0.769 of b7_ift's, ln(1/0.769) = 0.26), ln C7 within 0.017
        ok = abs(r["ln_n0"] - r["ln_n0_stored"]) < 0.3 and abs(r["lnC7"] - r["lnC7_stored"]) < 0.05 and 0.7 < r["mbd"] / r["minbd_stored"] < 0.85
        if "out" in OPTS:
            json.dump(r, open(OPTS["out"], "w"), indent=1)
        print("PASS" if ok else "FAIL")
        if MUT:
            print(f"MUTATION {MUT}: the check must FAIL: {'caught' if not ok else 'NOT caught'}")
            return 1 if not ok else 3
        return 0 if ok else 1
    if cmd == "chainrec":
        row = chainrec([float(t) for t in OPTS["chain"].split(",")], float(OPTS.get("lnn", "100")), float(OPTS.get("pad", "1e-12")), float(OPTS.get("anchor", "0.0026")),
                       ["j1_close_M3_path.json"] + [x for x in OPTS.get("paths", "").split(",") if x], OPTS["out"])
        print(f"chain {row['targets']} at ln n = {row['lnn']}, pad {row['pad']}: stages need/pad " + ", ".join(f"{s_['need_over_pad']:.3g}" for s_ in row["stages"]))
        return 0
    if cmd == "counts":
        return cmd_counts()
    if cmd == "b7":
        kp = float(OPTS.get("kappa", "1"))
        res = cmd_b7(OPTS["adj"], os.path.join(HERE, OPTS.get("abox", "data/A_M_box_M3_1e-10.json")), OPTS.get("u", "0.00855"), kp,
                     float(OPTS.get("lnmin", "100")), mutate=MUT, lnn_only=float(OPTS["lnn"]) if "lnn" in OPTS else None)
        if "out" in OPTS:
            json.dump(res, open(OPTS["out"], "w"), indent=1)
        print(json.dumps({k: v for k, v in res.items() if k not in ("scan_first",)}, indent=1))
        passed = res["ln_n0"] is not None
        if MUT in ("JD", "E1e6"):
            print(f"MUTATION {MUT}: the test must FAIL: {'caught' if not passed else 'NOT caught'}")
            return 1 if not passed else 3
        return 0 if passed else 1
    if cmd == "ell":
        adj = json.load(open(OPTS["adj"]))
        flow = json.load(open(os.path.join(HERE, "j1_close_M3_flow_0.00855.json")))
        eps = json.load(open(os.path.join(HERE, "j1_close_M3_eps.json")))["rows"]
        epsr = next(iter(eps.values())) if isinstance(eps, dict) else eps[0]
        ev = ell_bound_M3(adj, None, "0.00855", flow, eps_rec=epsr, **ell_opts())
        print(f"homogeneous bridge at u*: |P| <= {float(ev['pt'].upper()):.4e}, |psi_C| <= {float(ev['psC'].upper()):.4e} per unit |S~| (e^-1/(2u*) = {float(la.exp(-1/(2*arb('0.00855'))).upper()):.3e})")
        for r in ev["rows"]:
            print(f"nu = {r['nu']}: ||l~0||_1 = {float(r['l0norm'].upper()):.4e}, rest = {float(r['rest'].upper()):.3e} (t1..t4 " + ", ".join(f"{float(t.upper()):.2e}" for t in r["terms"]) + f"), sup ||l~||_1 <= {float(r['tot'].upper()):.4e}")
        return 0
    if cmd == "E":
        xr = xstar(OPTS.get("u", "0.00855"))
        ce = CE_of(xr, OPTS.get("u", "0.00855"))
        print("bridge trace:")
        for t in xr["trace"]:
            print(f"   {t['from_']:.5f} -> {t['to']:.5f}: need/pad {t['need_over_pad']:.3g}, x_end " + ", ".join(f"{k} {v:.4g}" for k, v in t["x_end"].items()))
        print(f"x_F(u*) <= {float(xr['x']['F'].upper()):.5g} = e^{float(la.log(xr['x']['F']).upper()):.3f}; C_E = e^{float(la.log(ce).upper()):.3f}")
        return 0
    print("unknown command")
    return 2


if __name__ == "__main__":
    sys.exit(main())
