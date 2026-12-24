#!/usr/bin/env python3
"""Lemma J1, hypothesis H2 on the gap (s0, u*] of the real segment (proof/J1_lemma.md 3): a crude bound for W = Y_out - Y_in.

B5(1) at Z = 0.0089 (b5_bounds_k0.3_Z0.0089.json, lambda = 0.9969) bounds |W_j| <= x_j m_j / n on the real segment up to
s0 = Z cos(kappa) = 0.0085025; at Z >= 0.0090 its Perron norm is above 1. On [s0, u*], u* = 0.00919681, the same linear
system (the inner secant equation in the state (P, Phi, C, theta), B_chain.md 2) is integrated by the Groenwall estimate of
Lemma L with the data at s0 and the forcing of B5(1): with a~_W = (V z^Lambda)^-1 e^{1/(2z)} W_Phi,
    A_W(u*) <= (A0 + D) e^{G},  A0 = |a~_W(s0)|,  D = int (forcing + slow data),  G = int g over the gap,
the Jacobian blocks being enclosed over the cells of the gap with the state widened by `pad` (the bootstrap ball). The result
is |W_j| / (eps m_j) at u*, to be compared with the pad that the enclosures assume: the bootstrap closes if it is below.

    python3 j1_h2.py [--lnn=79.55] [--pad=1e-12] [--json=out.json] [--mutate=NAME]
        --mutate=growth  drops e^{G} from A_W: the cross-check against the first-order inner correction Z1 (n0_inner.py at u* =
                         0.0092, the raw-data repository beside this one, I364-sprite/lcj/inner; --z1file=PATH overrides) is then expected to still pass (a bound is allowed to be loose): reported
        --mutate=pad     pad = 1e-30 (smaller than the actual |W| / z): the bootstrap check must refuse, exit 1
    exit 0 when the bootstrap closes (x' <= pad / eps) and the cross-check of the Phi amplitude passes.
Needs python-flint 0.9.0.
"""
import json
import os
import sys

from flint import acb, arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate")
sys.argv = [sys.argv[0], "--rp=0.141"] + ([f"--ball={OPTS['ball']}"] if "ball" in OPTS else [])     # b5_label parses argv at import: lemma S at r_p = 0.141, as chain C; --ball goes on to lemma S
import la  # noqa: E402
import b5_bounds as BB  # noqa: E402
import b5_label as BL  # noqa: E402
import j1_close as J1  # noqa: E402

up = BB.up


def main():
    lnn = OPTS.get("lnn", "79.55")
    pad = arb("1e-30" if MUT == "pad" else OPTS.get("pad", "1e-12"))
    c = J1.consts()
    b5x = J1.load(J1.FILES["b5x"])[0]
    xd = b5x["supersolution"]["data"]["x"]
    xP, xF, xC, xT = (max(v for k, v in xd.items() if k[0] == t) for t in "PFCv")
    xs = {"P": xP, "F": xF, "C": xC, "v": xT}
    b5 = J1.load(J1.FILES["b5"])[0]
    RPhi, RC, TF = J1.A(b5["R_phi"]), J1.A(b5["R_C"]), J1.A(b5["TF"])
    L = arb(lnn)
    eps = la.exp(-L)
    s0 = arb(repr(b5x["Z"])) * la.cos(arb("0.3"))                    # B5's real edge Z cos(kappa) at Z = 0.0089 (rounded down below)
    s0 = arb(repr(float(s0.lower())))
    u = c["u"]
    # --- the Jacobian blocks over the cells of the gap, state widened by pad (|W_P|, |W_C|, |W_C|/z, |W_Phi|/z <= pad)
    rep, dp = BL.setup()
    ctx.prec = BL.PREC
    o = BB.acb_ops(rep["w"])
    Ct0 = {k: dp["Ct"][k].coeffs()[0] if dp["Ct"][k].degree() >= 0 else acb(0) for k in BL.EVEN}
    lam, V, Vi, delta, mu_lo, mu_hi = BL.eigen(BL.G_of(o, Ct0))
    nc = 7
    edges = [s0 + (u - s0) * j / nc for j in range(nc + 1)]
    worst = {k: arb(0) for k in ("gF", "gP", "gC", "kP", "kC")}
    G = arb(0)
    for i in range(nc):
        t1, t2 = edges[i], edges[i + 1]
        zb = acb(arb(((t1 + t2) / 2).mid(), ((t2 - t1) / 2 + ((t1 + t2) / 2).rad()).upper()))
        q = BB.cell_inner(rep, dp, zb, up(t2), pad)
        eta = rep["eta"]
        q["Ct2"] = {k: BB.shift_down(dp["Ct"][k], 1)[0](zb) + BB.ball(
            eta[("c", k)][0] * up(t2) ** int(eta[("c", k)][1] - 2)) + BB.ball(pad / t1) for k in BL.EVEN}
        cf, _ = BL.cell_coefs(o, q, V, Vi)
        for k_, v in cf.items():
            worst[k_] = max(worst[k_], v, key=float)
    dl = delta
    G = (worst["gF"] + worst["gP"]) * (u - s0) * la.pow_arb(s0, -dl) + 2 * worst["gC"] * worst["kP"] * la.exp(worst["kC"] * u) * (la.pow_arb(u, 3 - dl) - la.pow_arb(s0, 3 - dl)) / (3 - dl)
    kV = c["kV"]
    tau_n = la.exp(-arb("0.6") * L)
    ell = {k: v * min(1, float((tau_n / (la.exp(-2 * c["gamma"] * c["n0exp"]))).upper())) for k, v in c["ell"].items()}
    G = G + 2 * kV * (ell["F"] * (1 / s0 - 1 / u) + ell["P"] * (u - s0)) + 2 * c["nVi"] * 3 * ell["C"] * worst["kP"] * (u - s0) ** 3
    # --- the data at s0 and the forcing
    nVi, nV = c["nVi"], c["nV"]
    A0 = la.exp(1 / (2 * s0)) * nVi * la.pow_arb(s0, -c["mu_hi"]) * xs["F"] * eps * s0
    Wth = (xs["v"] + 2 * TF) * eps                                  # |W_theta| on the gap: data and the b-mode forcing 2 T_F / (n + 1)
    SC = la.exp(worst["kC"] * u) * (xs["C"] * eps + (u - s0) * (RC * eps + worst["kP"] * nVi * xs["P"] * eps + 3 * Wth * arb("1.001") / 2))
    Fmax = nVi * RPhi * eps + worst["gP"] * nVi * xs["P"] * eps + worst["gC"] * SC
    D = (u - s0) * la.pow_arb(s0, -c["mu_hi"] - 1) * la.exp(1 / (2 * s0)) * Fmax
    AW = (A0 + D) * la.exp(G)
    if MUT == "growth":
        AW = A0 + D
    # --- amplitudes at u* (all increase with z): W_Phi from a~_W; the Phi feedback into W_P and then W_C
    eU = la.exp(-1 / (2 * u))
    xF_new = nV * la.pow_arb(u, c["mu_lo"] - 1) * eU * AW / eps
    fbP = nV * la.pow_arb(u, c["mu_lo"] + 1) * eU * AW
    xP_new = xs["P"] + fbP / eps
    xC_new = SC / eps + la.exp(worst["kC"] * u) * (u - s0) * worst["kP"] * nVi * fbP / eps
    x_new = {"P": xP_new, "F": xF_new, "C": xC_new, "v": xs["v"] + 2 * TF}
    xmax = max(x_new.values(), key=lambda v: float(v.upper()))
    # the pad must cover |W_j| / m_j and |W_C| / z (the Ct entries) and |W_Phi| / z^2 (Phi/z): all at most xmax eps / s0 here
    need = xmax * eps / s0
    ok = bool(need < pad)
    # cross-check: the actual W is eps Z1 to leading order; n0_inner.py's Z1 at u* = 0.0092 (M = 1) must lie below the bound
    z1f = os.path.join(HERE, "..", "..", "..", "choptuik-large-d-raw", "I364-sprite", "lcj", "inner", "inner_M1_u0.0092.json")
    if "z1file" in OPTS:
        z1f = OPTS["z1file"]
    row = json.load(open(z1f))["rows"][0]
    Z1 = [complex(*v) for v in row["Z1"]]
    act = {"P": max(abs(Z1[0]), abs(Z1[1])), "F": max(abs(Z1[2]), abs(Z1[3])) / 0.0092, "C": max(abs(Z1[4]), abs(Z1[5]), abs(Z1[6]))}
    okx = all(float(x_new[k].lower()) >= act[k] for k in act)
    print(f"  cross-check, actual eps Z1 at u* = 0.0092 (n0_inner.py): " + ", ".join(f"{k} {v:.4g}" for k, v in act.items()) +
          f"; the bound is above it: {okx}")
    ok = ok and okx
    print(f"H2 gap [{float(s0.lower()):.7f}, {float(u.upper()):.8f}], ln n = {lnn}, pad = {float(pad.upper()):.1e}")
    print(f"  Jacobian sups over the gap with pad: gF {float(worst['gF'].upper()):.4f} gP {float(worst['gP'].upper()):.4f} gC "
          f"{float(worst['gC'].upper()):.4f} kP {float(worst['kP'].upper()):.4f} kC {float(worst['kC'].upper()):.4f}  (record, whole segment: "
          f"{float(c['gF'].upper()):.4f} {float(c['gP'].upper()):.4f} {float(c['gC'].upper()):.4f} {float(c['kP'].upper()):.4f} "
          f"{float(c['kC'].upper()):.4f}); int g over the gap = {float(G.upper()):.5f}")
    print(f"  data a~_W(s0) <= {float(A0.upper()):.3e}, forcing and slow data D <= {float(D.upper()):.3e}, A_W(u*) <= {float(AW.upper()):.3e}")
    print("  |W_j| / (eps m_j) at u*: " + ", ".join(f"{k} {float(v.upper()):.4g}" for k, v in x_new.items()) +
          "   B5(1) at s0: " + ", ".join(f"{k} {float(v):.4g}" for k, v in xs.items()))
    print(f"  the pad must hold |W|/z: {float(need.upper()):.3e} <= pad {float(pad.upper()):.1e}: {ok}")
    out = dict(lnn=float(L.mid()), pad=float(pad.upper()), s0=float(s0.lower()), A0=float(A0.upper()), D=float(D.upper()),
               G=float(G.upper()), A_W=float(AW.upper()), x_new={k: float(v.upper()) for k, v in x_new.items()},
               x_b5={k: float(v) for k, v in xs.items()}, need=float(need.upper()), ok=ok, mutate=MUT)
    if "json" in OPTS:
        json.dump(out, open(OPTS["json"], "w"), indent=1)
    if MUT:
        print(f"MUTATION {MUT}: the check must fail: {'caught' if not ok else 'NOT caught'}")
        return 1 if not ok else 0
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
