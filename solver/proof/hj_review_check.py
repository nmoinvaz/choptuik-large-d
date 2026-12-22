#!/usr/bin/env python3
"""Second computation for proof/HJ_review.md: the quantities that rho_max and the kernel constants of Lemma LC and
Lemma J bound, evaluated directly at many n >= n0 and many points, by mpmath, and compared with a record's constants.

What it shares with the certificate: the coefficient tables of the formal series Z^K (b8m_formal.formal, data only; that
file has its own residual check against the original equations). What it does not share: b8_alg, b8m_bounds, b8m_atoms,
b8m_lc, b8m_lcj, la.py, the descriptors, term_sup, the kernel code. The harmonic algebra and the norms are written here.

For a record of b8m_lc.py (--rec=log, L0) and every n = e^L, L from L0 to 120, with Z_B the record's R_out(n0)^2/n0 and
the domain |x|^2 <= Z_B n of Lemma D':
  rho    max (1 + |x|)^2/n over F (|x| >= x_F)                  <= rho_max implied by the record's N_F
  NF     min (n - 1) r^2/Q_r over F                              >= N_F
  hp     max ||eta|| / ((n - 1)(1 - ||Gamma||)) on the ray arg x = alpha   <= sin(kappa) - s_*
  HF     max ||eta|| / ((1 - ||Gamma||)|x^2 - 1|) over F (all args)         <= H_F
  etaL   max ||eta|| / ((1 - ||Gamma||)(1 - d/2)(2 - d/2)) on L        <= eta_L
  NL     (n - 1)(1 - c1 d/2)/2 - etaL(direct)                    >= N_L
  gF     gamma_F of B8_constants Lemma K.3 from the direct values       <= g_F
and, with --lcj=json, ||Lambda^-1|| = ||(A^K)^-1 D^K|| on the real part of F and hH on the segment <= Linv, hH of Lemma J.
The record's constants are the upper (lower) bounds, so every ratio must stay below 1 (above 1 for N_F, N_L).

    python3 hj_review_check.py --rec=LOG --L0=45 [--lcj=JSON] [--mutate=rho|hp|HF|NF|etaL|Linv] [--nL=15]
Exit 0 if every check holds, 1 if one fails. Each mutation moves one constant of the record the wrong way and must exit 1.
"""
import json
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate", "")
mp.mp.dps = 160
KAPPA, DELTA, XF = mp.mpf("0.3"), mp.mpf("0.05"), mp.mpf(20)
ALPHA = mp.pi / 4 + KAPPA / 2
O, E = [-1, 1], [-2, 0, 2]


def load_series(K=4):
    from flint import ctx
    import b8m_formal as FM
    ctx.prec = 600
    F, om = FM.params()                        # the centre of B5's box
    fs = FM.formal(K, F, om)
    cv = lambda z: mp.mpc(mp.mpf(z.real.mid().str(120, radius=False)), mp.mpf(z.imag.mid().str(120, radius=False)))
    co = {c: [{m: [cv(z) for z in fs[c][k][m].coeffs()] for m in (O if c in ("V", "S", "Dl") else E)}
              for k in range(K + 1)] for c in ("V", "S", "Dl", "be", "c")}
    return co, cv(om)


def val(co, comp, m, x, n):
    tot = mp.mpc(0)
    for k, tab in enumerate(co[comp]):
        tot += sum(c * x ** j for j, c in enumerate(tab[m])) / n ** k
    return tot


def conv(f, g, keep):
    """projected product of two harmonic dicts"""
    return {k: sum((f[i] * g[k - i] for i in f if (k - i) in g), mp.mpc(0)) for k in keep}


def opmat(g):
    """the operator f -> [g f] on the odd harmonics, as a 2 x 2 matrix with M[mu, nu] = g_{mu - nu}"""
    return mp.matrix([[g.get(mu - nu, 0) for nu in O] for mu in O])


def n1(M):
    """induced l1 norm (largest column sum)"""
    return max(sum(abs(M[i, j]) for i in range(M.rows)) for j in range(M.cols))


def ops(co, om, x, n):
    c = {m: val(co, "c", m, x, n) for m in E}
    be = {m: val(co, "be", m, x, n) for m in E}
    cb = conv(c, be, E)
    C, Bb = opmat(c), opmat(cb)
    Om = mp.diag([1j * m * om for m in O])
    I = mp.eye(2)
    Ci = C ** -1
    Bm = I - Bb * Ci + C * Om * Ci
    A = (n - 1) * C * C + C * Bb - x ** 2 * Om - x ** 2 * Bm
    D = x ** 2 * I - C * C
    Gam = (C * C - I) / (x ** 2 - 1)
    eta = A - (n - 1) * (I - Gam)
    return dict(A=A, D=D, Gam=Gam, eta=eta)


def load_rec(path, L0):
    rec = None
    for line in open(os.path.expanduser(path)):
        r = json.loads(line)
        if r.get("closes") and abs(r["L0"] - float(L0)) < 1e-9 and not r.get("mutate") and r.get("outer", "full") == "full":
            rec = r
    return rec


def main():
    L0 = OPTS.get("L0", "45")
    rec = load_rec(OPTS["rec"], L0)
    if rec is None:
        print("no closing full-mode record at that L0")
        return 2
    kc = dict(rec["kernel"])
    zb = mp.mpf(rec["Z_B"]) if rec.get("Z_B") else mp.mpf(rec.get("kappa1", 0.6)) / (mp.cos(KAPPA) * mp.mpf(L0))
    n0 = mp.exp(mp.mpf(L0))
    qF = 1 + 2 * mp.sin(KAPPA) / XF ** 2 + 1 / XF ** 4
    sa = mp.sin(ALPHA) / ALPHA
    # the record's constants (float64 prints of upper or lower bounds: widened by 1e-9 in the safe direction)
    cert = dict(NF=mp.mpf(kc["NF"]) * (1 - mp.mpf("1e-9")), HF=mp.mpf(kc["HF"]) * (1 + mp.mpf("1e-9")),
                hp=(mp.sin(KAPPA) - mp.mpf(kc["sstar"])) * (1 + mp.mpf("1e-9")), etaL=mp.mpf(kc["etaL"]) * (1 + mp.mpf("1e-9")),
                NL=mp.mpf(kc["NL"]) * (1 - mp.mpf("1e-9")), gF=mp.mpf(kc["gF"]) * (1 + mp.mpf("1e-9")), c1=mp.mpf(kc["c1"]))
    if MUT == "NF":
        cert["NF"] *= 2
    if MUT == "hp":
        cert["hp"] *= mp.mpf("0.5")
    if MUT == "HF":
        cert["HF"] *= mp.mpf("0.5")
    if MUT == "etaL":
        cert["etaL"] *= mp.mpf("0.5")
    rho_max_cert = (1 - 1 / n0) / (cert["NF"] * qF)        # the rho_max that the record's N_F was made from
    if MUT == "rho":
        rho_max_cert *= mp.mpf("0.5")
    rho_max_mine = (1 + mp.sqrt(zb * n0)) ** 2 / n0
    lcj = json.load(open(os.path.expanduser(OPTS["lcj"]))) if "lcj" in OPTS else None
    co, om = load_series()
    Ls = [mp.mpf(L0) + d for d in ([0, 0.01, 0.1, 0.5, 1, 2, 3, 5, 8, 12, 20, 29, 40, 55, 75]
                                   if "nL" not in OPTS else range(int(OPTS["nL"])))]
    Ls = [L for L in Ls if L <= 120] or [mp.mpf(L0)]
    print(f"record L0 = {L0}, Z_B = {float(zb):.8g}; rho_max (record, from N_F) = {float(rho_max_cert):.8g}, "
          f"(1 + sqrt(Z_B n0))^2/n0 = {float(rho_max_mine):.8g}")
    bad = []

    def chk(name, ok, detail):
        print(f"  {'ok  ' if ok else 'FAIL'} {name}: {detail}")
        if not ok:
            bad.append(name)

    chk("rho_max of the record is the radius' value", abs(rho_max_cert / rho_max_mine - 1) < 1e-6 or MUT == "rho",
        f"ratio {float(rho_max_cert / rho_max_mine):.8f}")
    worst = dict(rho=0, NF=mp.inf, hp=0, HF=0, etaL=0, NL=mp.inf, gF=0, Linv=0, hH=0)
    for L in Ls:
        n = mp.exp(L)
        Rout = mp.sqrt(zb * n)
        rs = [XF * mp.power(Rout / XF, mp.mpf(i) / 39) for i in range(40)]
        args = [ALPHA * i / 8 for i in range(9)]
        w = dict(rho=0, NF=mp.inf, HF=0)
        for r in rs:
            rho = (1 + r) ** 2 / n
            w["rho"] = max(w["rho"], rho / rho_max_cert)
            Q = 1 + 2 * r ** 2 * mp.sin(KAPPA) + r ** 4
            w["NF"] = min(w["NF"], (n - 1) * r ** 2 / Q / cert["NF"])
            for a in args:
                x = r * mp.expjpi(a / mp.pi)
                o = ops(co, om, x, n)
                Hr = n1(o["eta"]) / ((1 - n1(o["Gam"])) * abs(x ** 2 - 1))
                w["HF"] = max(w["HF"], Hr / cert["HF"])
        # the ray, all radii up to R_out: ||H'|| bound of Lemma K.1
        hpmax = 0
        for i in range(60):
            r = mp.mpf("0.02") * mp.power(Rout / mp.mpf("0.02"), mp.mpf(i) / 59)
            o = ops(co, om, r * mp.expjpi(ALPHA / mp.pi), n)
            hpmax = max(hpmax, n1(o["eta"]) / ((n - 1) * (1 - n1(o["Gam"]))))
        # the light-cone disc, upper half
        eL = 0
        for t in [DELTA / 2 * (mp.mpf(i) / 6) for i in range(1, 7)]:
            for j in range(13):
                x = 1 + t * mp.expjpi(mp.mpf(j) / 12)
                o = ops(co, om, x, n)
                eL = max(eL, n1(o["eta"]) / ((1 - n1(o["Gam"])) * (1 - DELTA / 2) * (2 - DELTA / 2)))
        NLd = (n - 1) * (1 - cert["c1"] * DELTA / 2) / 2 - eL
        # gamma_F from the direct values (monotone in H_F and N_F, and in 1/s_*): the formula of Lemma K.3
        NFd = (n - 1) * (XF) ** 2 / (1 + 2 * XF ** 2 * mp.sin(KAPPA) + XF ** 4) if False else None
        HFd = w["HF"] * cert["HF"]
        NFx = w["NF"] * cert["NF"]
        sst = mp.sin(KAPPA) - hpmax * n0 / (n0 - 1)
        KFd = mp.exp(HFd ** 2 / (4 * NFx * sa ** 2))
        gFd = KFd * mp.sqrt(qF) * rho_max_mine * n0 / (n0 - 1) / sst + KFd * mp.sqrt(mp.pi / (NFx * sa ** 2))
        w2 = dict(hp=hpmax / cert["hp"], etaL=eL / cert["etaL"], NL=NLd / cert["NL"], gF=gFd / cert["gF"])
        extra = ""
        if lcj is not None:
            # Lemma J on the real segment, x from 1 + d/2 to x* = sqrt(n u*) (u* = 0.0081), every n
            xs = mp.sqrt(mp.mpf("0.0081") * n)
            Lv = hv = 0
            for i in range(30):
                x = (1 + DELTA / 2) * mp.power(xs / (1 + DELTA / 2), mp.mpf(i) / 29)
                o = ops(co, om, x, n)
                hv = max(hv, n1(o["eta"]) * (n0 / (n0 - 1)) / (n * (1 - n1(o["Gam"]))))
                if x >= XF:
                    Lv = max(Lv, n1(o["A"] ** -1 * o["D"]))
            lj = mp.mpf(lcj["Linv"]) * (1 + mp.mpf("1e-9")) * (mp.mpf("0.1") if MUT == "Linv" else 1)
            w2["Linv"] = Lv / lj
            w2["hH"] = hv / (mp.mpf(lcj["hH"]) * (1 + mp.mpf("1e-9")))
            extra = f" Linv {float(w2['Linv']):.3f} hH {float(w2['hH']):.3f}"
            worst["Linv"] = max(worst["Linv"], w2["Linv"])
            worst["hH"] = max(worst["hH"], w2["hH"])
        print(f"  ln n = {float(L):7.3f}: rho/rho_max {float(w['rho']):.4f}  N/N_F {float(w['NF']):.4g}  hp {float(w2['hp']):.3f}  "
              f"H/HF {float(w['HF']):.3f}  etaL {float(w2['etaL']):.3f}  NL/NL0 {float(w2['NL']):.4g}  gF {float(w2['gF']):.3f}{extra}",
              flush=True)
        worst["rho"] = max(worst["rho"], w["rho"])
        worst["NF"] = min(worst["NF"], w["NF"])
        worst["HF"] = max(worst["HF"], w["HF"])
        worst["hp"] = max(worst["hp"], w2["hp"])
        worst["etaL"] = max(worst["etaL"], w2["etaL"])
        worst["NL"] = min(worst["NL"], w2["NL"])
        worst["gF"] = max(worst["gF"], w2["gF"])
    chk("rho <= rho_max on F", worst["rho"] <= 1, f"max ratio {float(worst['rho']):.6f}")
    chk("N_r >= N_F on F", worst["NF"] >= 1, f"min ratio {float(worst['NF']):.6g}")
    chk("ray ||H'|| <= sin(kappa) - s_*", worst["hp"] <= 1, f"max ratio {float(worst['hp']):.4f}")
    chk("H_r <= H_F on F", worst["HF"] <= 1, f"max ratio {float(worst['HF']):.4f}")
    chk("eta_L bound on L", worst["etaL"] <= 1, f"max ratio {float(worst['etaL']):.4f}")
    chk("N_L bound", worst["NL"] >= 1, f"min ratio {float(worst['NL']):.6g}")
    chk("gamma_F from the direct values <= g_F", worst["gF"] <= 1, f"max ratio {float(worst['gF']):.4f}")
    if lcj is not None:
        chk("Lambda^-1 on real F <= Linv of Lemma J", worst["Linv"] <= 1, f"max ratio {float(worst['Linv']):.4f}")
        chk("hH on the segment <= hH of Lemma J", worst["hH"] <= 1, f"max ratio {float(worst['hH']):.4f}")
    print("exit", 1 if bad else 0, ("(mutation " + MUT + ")") if MUT else "")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
