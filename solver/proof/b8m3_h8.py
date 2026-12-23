#!/usr/bin/env python3
"""Lemma B8 -> hypothesis (H8)(ii) of B5 at M = 3, arc mode, over the box of A(3)'s zero (#364, proof/B3_scope.md 15).

b8m_h8.py's two parts, with M = 3 in place of M = 1 (b8m_h8.py hard-codes M = 1 in part T and takes eta from B5(1)'s lemma S):
 (R) Y_out - T: b8m_h8.part_R, unchanged (it reads only the atoms and the closing h), on the arc region A of Geo(arc);
 (T) T - Z_in: b8m_h8's Taylor-model classes, with the M = 3 formal series (b8m_formal.formal, M = 3) and the M = 3 inner series
     (series_arb.SeriesArb, M = 3, N = 53 terms, the N of lemma S(3)); T_Phi is its leading eps z coefficient;
 (eta) lemma S(3)'s remainder (proof/A_lemmas_M.md 3.3, lemmas_M_runs/lemma6_sector_M3_rp0.1_1e-6.json: N = 53, k = 20, weighted
     ball radius rho_S = 2.6281e35, smallest weight 1.5002), |eta_j(z)| <= (rho_S/w_j) |z|^20 on D, which contains the arc
     (arg z <= 2 alpha = 1.87 < 3 pi/4 - 0.4).  The conversion to B5's variables (P, Phi, C, theta) is NOT redone at M = 3: B5(1)
     uses a factor 100 for Phi; here a factor 1e6 on every component stands for it, and the result is insensitive to it
     (eta < 4e-31 at every ln n_0 >= 25).  That is a named assumption (item A2 of B3_scope 15).

    python3 b8m3_h8.py L0,L0,... [--box=uniq|zero|point|R] [--d0=0] [--K=4] [--gamma=0.3] [--W=2.6] [--out=f] [--json=f]
    python3 b8m3_h8.py selftest [--mutate=A1001]    M = 1 series part against b8m_h8.py's log
    --mutate=dref_low   delta_ref of Phi below T_Phi: the verdict must be NOT PROVED (exit 1)
    exit status 0 iff (H8)(ii) is proved at every L0 with delta_Phi <= --dref (default 200) and the other deltas under DREF.
"""
import json
import sys
import time
from fractions import Fraction as Fr

import b8m3_cert as C
from flint import arb, acb, ctx
import b8m_h8 as H8
import b8m_formal as FM
import b8_alg as E
from series_arb import SeriesArb
import la

OPTS, POS, MUT = C.OPTS, C.POS, C.MUT
up = E.up
RHO_S, WMIN_S, K_S = arb("2.6282e35"), arb("1.5001"), 20          # lemma S(3), see the docstring
ETA_FAC = 1e6


def part_T_M(K, F, om, M, N):
    """b8m_h8.part_T for odd M with the inner series of N terms"""
    H = H8
    fs = FM.formal(K, F, om, M)
    O, Ev = fs["O"], fs["E"]
    V, S = H.tm_series(fs["V"], O, K), H.tm_series(fs["S"], O, K)
    xY = H.tm_add(H.tm_series(fs["V"], O, K, "zdz2"), H.tm_series(fs["S"], O, K, "zdz2"))
    c = H.tm_series(fs["c"], Ev, K)
    xc = H.tm_series(fs["c"], Ev, K, "zdz2")
    Ec = H.tm_add(c, H.TM({(0, 0): {0: acb(1)}}), -1)
    P = H.tm_cinv(Ec, H.tm_add(V, S), O)
    Phi = H.tm_cinv(Ec, H.tm_add(xY, H.tm_mul(xc, P, O), -1), O)
    Th = H.tm_mul(H.tm_series(fs["be"], Ev, K, "divz"), H.tm_geom(), Ev)
    th = H.tm_add(Th, H.tm_scale(H.tm_mul(P, P, Ev), acb("0.5")), -1)
    T = dict(P=P, Phi=Phi, C=c, th=th)
    sa = SeriesArb(F, om, M=M, prec=ctx.prec)
    d, s, g = sa.series(N)
    inner = dict(P=lambda j, h: d[j][h], Phi=lambda j, h: 2 * j * d[j][h], C=lambda j, h: g[j][h], th=lambda j, h: acb(0))
    keep = dict(P=O, Phi=O, C=Ev, th=Ev)
    jmatch = dict(P=K, Phi=K, C=K, th=K - 1)
    sexp = dict(P=Fr(1), Phi=2 - 2 * H.CT["g"], C=Fr(1), th=Fr(1))
    out, info = {}, {}
    for f, A in T.items():
        t = {k: dict(v) for k, v in A.t.items()}
        rem = A.rem
        worst = 0.0
        for j in range(N):
            for h in keep[f]:
                a = inner[f](j, h)
                if j <= jmatch[f]:
                    tv = t.get((0, j), {}).get(h, acb(0))
                    worst = max(worst, float(abs(tv - a).upper()))
                    if not (tv - a).contains(0):
                        raise ValueError(f"{f}: eps^0 z^{j} coefficient differs from the inner series")
                elif H.wt(0, j) <= H.CT["W"]:
                    H.put(t, (0, j), h, -a)
                else:
                    rem += abs(a) * H.nsc(H.wt(0, j))
            if j <= jmatch[f]:
                t.pop((0, j), None)
        rem = up(rem)
        sx = sexp[f]
        if not H.CT["W"] >= sx:
            raise ValueError("W_cut below the required order")
        per, lead = {}, {}
        for h in keep[f]:
            tot = rem * H.nsc(-sx)
            for k, v in t.items():
                cc = v.get(h)
                if cc is None or cc.is_zero():
                    continue
                if H.wt(*k) < sx:
                    raise ValueError(f"{f}: term eps^{k[0]} z^{k[1]} of weight {H.wt(*k)} < {sx} does not cancel")
                tot += abs(cc) * H.nsc(H.wt(*k) - sx)
                if H.wt(*k) == sx:
                    lead[(k, h)] = cc
            per[h] = up(tot)
        out[f] = max(per.values())
        info[f] = dict(per={h: float(v) for h, v in per.items()}, rem=float(rem), match=worst,
                       lead={f"eps^{k[0]} z^{k[1]} [{h}]": (float(c.real.mid()), float(c.imag.mid()), float(abs(c)))
                             for (k, h), c in lead.items()})
    return out, info


def eta_part(L0, gam):
    n0 = la.exp(arb(L0))
    res = {}
    for f, s in (("P", arb(1)), ("Phi", 2 - 2 * gam), ("C", arb(1)), ("th", arb(1))):
        e = (2 * gam - 1) * K_S + s
        if not e <= 0:
            raise ValueError("eta not small enough")
        res[f] = up(ETA_FAC * RHO_S / WMIN_S * la.pow_arb(n0, e))
    return res


def one(at, F, om, K, L, d0, gamma, N, trec):
    """delta of (H8)(ii) at ln n_0 = L: record"""
    t0 = time.time()
    rec, _ = C.scan_one(at, K, L, "arc", C.kw_of(), [arb(1.1), arb(1.5)], arb("0.01"), 25, 120, d0)
    h = rec.pop("_h")
    rec.pop("_g")
    if h is None:
        return dict(L0=L, closes=None, fail=rec.get("fail"))
    H8.CT.update(g=Fr(gamma), s=1 - 2 * Fr(gamma), W=Fr(OPTS.get("W", "2.6")), L0=arb(repr(L)))
    kw = dict(outer="arc")
    closes, Pb, dR, kc = H8.part_R(K, repr(L), h, kw, at, arb(gamma))
    dT, info = part_T_M(K, F, om, 3, N)
    dE = eta_part(L, arb(gamma))
    tot = {f: up(dR[f] + dT[f] + dE[f]) for f in dT}
    return dict(L0=L, closes=closes, d0=str(d0), hyp={s_: float(v) for s_, v in h.items()},
                delta={f: float(v) for f, v in tot.items()}, delta_R={f: float(v) for f, v in dR.items()},
                delta_T={f: float(v) for f, v in dT.items()}, delta_eta={f: float(v) for f, v in dE.items()},
                lead=info["Phi"]["lead"], match={f: v["match"] for f, v in info.items()},
                kernel=rec.get("kernel"), time=round(time.time() - t0, 1))


def selftest():
    """planted check: part_T_M at M = 1 over B5(1)'s box reproduces b8m_h8.py's series part at ln n_0 = 73.89 (b8m_h8_K4_L73.89.log:
    Phi 76.568, C 3.2313, theta 6.4632, P 8.23e-5).  --mutate=A1001 multiplies A by 1.001: must fail."""
    H8.CT.update(g=Fr("0.3"), s=1 - 2 * Fr("0.3"), W=Fr("2.6"), L0=arb("73.89"))
    F, om = FM.params("2e-6", "2e-6")
    if MUT == "A1001":
        F = {m: v * arb("1.001") for m, v in F.items()}
    out, info = part_T_M(4, F, om, 1, 31)
    ref = dict(Phi=76.568, C=3.2313, th=6.4632)
    ok = True
    for f, v in ref.items():
        rel = abs(float(out[f]) - v) / v
        print(f"  M = 1 series part {f}: {float(out[f]):.6g} against {v} (b8m_h8): relative {rel:.1e}")
        ok &= rel < 1e-4
    print("SELFTEST OK" if ok else "SELFTEST FAILED")
    return 0 if ok else 1


def main():
    if POS and POS[0] == "selftest":
        return selftest()
    K = int(OPTS.get("K", "4"))
    Ls = [float(v) for v in POS[0].split(",")]
    spec = OPTS.get("box", "uniq")
    d0 = OPTS.get("d0", "0")
    gamma = OPTS.get("gamma", "0.3")
    N = int(OPTS.get("N", "53"))
    dref = float(OPTS.get("dref", "200"))
    if MUT == "dref_low":
        dref = 100.0                                    # below T_Phi = 181: must not be proved
    F, om, rs = C.box_params(spec)
    at, _, _ = C.make_atoms(K, spec)
    recs, ok = [], True
    for L in Ls:
        r = one(at, F, om, K, L, d0, gamma, N, None)
        if r.get("closes") is None:
            print(json.dumps(r), flush=True)
            ok = False
            recs.append(r)
            continue
        rf = dict(P=1.0, C=10.0, th=20.0, Phi=dref)
        r["dref"] = dref
        r["proved"] = bool(r["closes"] and all(r["delta"][f] <= rf[f] for f in rf))
        r["proved_at_dref"] = {str(dr): bool(r["closes"] and all(r["delta"][f] <= (dr if f == "Phi" else rf[f]) for f in rf))
                               for dr in (200, 400, 1000)}
        r.update(M=3, box=spec, box_radii=rs)
        ok &= r["proved"]
        print(json.dumps(r), flush=True)
        if OPTS.get("out"):
            with open(OPTS["out"], "a") as fh:
                fh.write(json.dumps(r) + "\n")
        recs.append(r)
    C.write_json(OPTS.get("json"), recs)
    print("(H8)(ii) PROVED at every L0" if ok else "(H8)(ii) NOT PROVED at some L0")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
