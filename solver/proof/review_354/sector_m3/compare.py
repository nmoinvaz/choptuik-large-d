"""Comparison of this review's lemma S(3) and old sector lemma with the certificate's (#354, notes/P2_remaining.md 9.3).

Written after the review's own numbers were committed (3705c0e6). It imports the certificate's modules
(lemma6_sector_M, fixed_point_M, fixed_point; python-flint) as a library and this review's (mpmath iv), runs both at
the certificate's settings over x^ +- 1e-6, and compares:
    (T1) the Lipschitz matrices entry by entry (unweighted), each code on its own series and ball;
    (T1b) mine on the certificate's ball and weights; (T1c) the old sector lemma's v rows with R^{m+2-k}/a only;
    (T1d) mine on the certificate's own series, ball and weights: there the certificate's entries must equal or
          exceed mine; with the forcing from the same series, and (T2c) the residual numerators of both codes;
    (T2) the forcing per component, the weights, the contraction constants, each matrix in the other's weights;
    (T2b) the forcing at the point x^;
    (T3) the series over the box: the widths of P_j at a few orders, the source of the forcing's difference;
    (T4) my point series against the certificate's point and box series;
    (T5) the certificate's one-monomial majorants emulated in this review's algebra, against its matrices;
    (T6) the certificate's control (R+ = 0.13^2, k = 10, at x^) in both codes;
    (T7) the old sector lemma at k = 20, 30 and 40 in both codes.
It prints the comparison and exits 0; the verdicts are read from its log (notes/P2_remaining.md 9.3).

    python3 compare.py [--json=out.json]
"""

import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PROOF = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)

from mpmath import iv, mpf              # noqa: E402

import common as cm                     # noqa: E402
cm.use_precision()
import maj as mj                        # noqa: E402
import series as se                     # noqa: E402

sys.path.insert(0, PROOF)
import fixed_point as FP                # noqa: E402
import fixed_point_M as FPM             # noqa: E402
import lemma6_sector as L6S             # noqa: E402
import lemma6_sector_M as L6SM          # noqa: E402
from flint import arb                   # noqa: E402

N, BOX = 53, "1e-6"


def cert_forcing(out, intbound, a):
    """the certificate's per-component forcing, as run_M forms it (its lines after residual_numerators)"""
    sa, P, Q, C = out["sa"], out["P"], out["Q"], out["C"]
    FP.Maj.R = out["R"]
    Np, Nv, Nc, V = FP.residual_numerators(sa, P, Q, C)
    kin = iter(out["kmins"])
    res = {}
    for mu in sa.odd:
        res[("p", mu)] = FP.tail_maj(Np[mu], 1, arb(0.5), next(kin))[0]
        res[("v", mu)] = FP.tail_maj(Nv[mu], 2, arb(0.5), next(kin))[0]
    for nu in sa.even:
        res[("c", nu)] = FP.tail_maj(Nc[nu], 0, arb(1), next(kin))[0]
    with FPM.rate(a, intbound):
        return [float(FP.intbound(res[cp], "fast" if cp[0] == "v" else "slow", out["kw"][cp]).upper())
                for cp in out["comps"]]


def wnorm(L, w):
    L = np.asarray(L)
    w = np.asarray(w)
    return float(max(sum(w[i] * L[i][j] / w[j] for j in range(len(w))) for i in range(len(w))))


def compare_matrices(Lc, Lm, comps):
    rows = []
    for i in range(len(comps)):
        for j in range(len(comps)):
            c, m = Lc[i][j], Lm[i][j]
            if c == 0 and m == 0:
                continue
            rows.append((c / m if m > 0 else np.inf, c, m, comps[i], comps[j]))
    return rows


def from_acb(c):
    """an acb ball as an iv.mpc: its exact arb endpoints, then rounded outward to iv.prec"""
    def part(x):
        lo_, hi_ = x.lower().man_exp(), x.upper().man_exp()
        return iv.mpf([mpf(int(lo_[0])) * mpf(2) ** int(lo_[1]), mpf(int(hi_[0])) * mpf(2) ** int(hi_[1])])
    return iv.mpc(part(c.real), part(c.imag))


def from_cert(out, w):
    """the certificate's truncated series P, Q, C (acb_poly per harmonic) as this review's lists of dicts, with
    V = Q - (1 + s) P formed here"""
    def lists(polys, space):
        L = [dict() for _ in range(N)]
        for h in space:
            cs = polys[h].coeffs()
            for j in range(N):
                L[j][h] = from_acb(cs[j]) if j < len(cs) else iv.mpc(0)
        return L
    P, Q, C = lists(out["P"], cm.ODD), lists(out["Q"], cm.ODD), lists(out["C"], cm.EVEN)
    V = [{h: Q[j][h] - (1 + iv.mpc(0, h * w)) * P[j][h] for h in cm.ODD} for j in range(N)]
    return P, V, C


def lipschitz_collapsed(P, V, C, k, e, R, kern, split, w):
    """this review's Lipschitz matrix with the certificate's majorant representation emulated: every series (and its
    ball part) is one constant sum_j |X_j| R^j + e R^{k_i} at power 0 (fixed_point.poly_maj, Maj.__add__), and each
    entry's integrand is one monomial at its lowest power with K = sum_m c_m R^{m - q0} before the kernel bound"""
    alg = cm.Maj(w)
    KB = mj.KB

    def vec(L, space, kind, drop_one=False):
        out = {}
        for h in space:
            K = iv.mpf(0)
            for j in range(N):
                if h in L[j] and not (drop_one and h == 0 and j == 0):
                    K += abs(L[j][h]) * R ** j
            K += e[cm.IDX[(kind, h)]] * R ** (k + KB[kind])
            out[h] = (0, [K])
        return out
    st = {"P": vec(P, cm.ODD, "p"), "V": vec(V, cm.ODD, "v"), "C": vec(C, cm.EVEN, "c"),
          "C1": vec(C, cm.EVEN, "c", True)}
    cm.derived(alg, st)
    half = iv.mpf("0.5")
    L = [[iv.mpf(0)] * cm.NC for _ in range(cm.NC)]
    for j, comp in enumerate(cm.COMPS):
        d = cm.unit_d(alg, comp, (k + KB[comp[0]], [iv.mpf(1)]))
        acc = {}
        for gname, row, a, fn in cm.groups_for(split):
            for h, poly in fn(alg, st, d).items():
                if poly is None:
                    continue
                i = cm.IDX[(row, h)]
                acc[i] = (row, alg.add(acc[i][1] if i in acc else None, alg.shift(alg.scal(half, poly), -a)))
        for i, (row, poly) in acc.items():
            lo_, cs = poly
            nz = [m for m, c in enumerate(cs) if c is not None]
            q0 = lo_ + nz[0]
            K = iv.mpf(0)
            for m in nz:
                K += cs[m] * R ** (lo_ + m - q0)
            L[i][j] = mj.inv_bound((q0, [K]), row, k, R, kern)
    return L


def kinds(rows):
    out = {}
    for r in rows:
        key = (r[3][0], r[4][0])
        out[key] = out.get(key, 0) + 1
    return out


def name(cp):
    return f"{cp[0]}{cp[1]:+d}"


def main(argv):
    opts = dict(a.lstrip("-").split("=", 1) if "=" in a else (a.lstrip("-"), "1") for a in argv)
    out = {}
    t0 = time.time()
    # ---------------- the certificate, as lemma6_sector_M.py runs it
    S = L6SM.lemma_S_M(3, "0.1", 20, BOX, verbose=False)
    O = L6SM.sector_old_M(3, BOX, verbose=False)
    comps = S["comps"]
    assert [tuple(c) for c in comps] == cm.COMPS, comps
    LcS = [[float(x.upper()) for x in row] for row in S["L"]]
    LcO = [[float(x.upper()) for x in row] for row in O["L"]]
    FcS = cert_forcing(S, L6S.intbound_strict, S["a_eff"])
    FcO = cert_forcing(O, None, O["a"])
    print(f"certificate: lemma S N {S['N']} k {S['k']} contraction {float(S['lip'].upper()):.6f} F "
          f"{float(S['F'].upper()):.4e} rho {float(S['rho'].upper()):.4e} ok {S['ok']}")
    print(f"certificate: old sector N {O['N']} k {O['k']} a {float(O['a']):.6f} contraction {float(O['lip'].upper()):.6f} "
          f"F {float(O['F'].upper()):.4e} ok {O['ok']}")
    # ---------------- this review at the same settings
    iv.prec = 256
    xs, w = cm.iv_params(BOX)
    P, V, C = se.recursion(xs, w, N)
    num = se.residual(P, V, C, N, w)
    R = iv.mpf("0.01")
    mS = mj.prove(P, V, C, num, N, 20, R, mj.kern_S(20, R), "plain", w)
    mO = mj.prove(P, V, C, num, N, O["k"], R, mj.kern_ray("0.2"), "diag", w)
    # the same, in the certificate's weights
    mSw = mj.prove(P, V, C, num, N, 20, R, mj.kern_S(20, R), "plain", w, weights=S["wts"], rho_factor=4)
    mOw = mj.prove(P, V, C, num, N, O["k"], R, mj.kern_ray("0.2"), "diag", w, weights=O["wts"], rho_factor=4)
    f = lambda x: float(cm.hi(x))                                     # noqa: E731
    for tag, cert, mine, mine_w, Fc in (("S", S, mS, mSw, FcS), ("O", O, mO, mOw, FcO)):
        Lc = LcS if tag == "S" else LcO
        Lm = [[f(x) for x in row] for row in mine["L"]]
        Lmw = [[f(x) for x in row] for row in mine_w["L"]]
        rows = compare_matrices(Lc, Lm, comps)
        below = [r for r in rows if r[0] < 1 - 1e-9]
        ratios = sorted(rows, key=lambda r: r[0])
        print(f"\n== {tag}: {len(rows)} nonzero entries; certificate below mine at {len(below)}")
        print("   smallest ratios certificate / mine: " + ", ".join(
            f"{name(r[3])}<-{name(r[4])} {r[0]:.5f} ({r[1]:.4g} / {r[2]:.4g})" for r in ratios[:6]))
        print("   largest ratios: " + ", ".join(
            f"{name(r[3])}<-{name(r[4])} {r[0]:.4f} ({r[1]:.4g} / {r[2]:.4g})" for r in ratios[-6:]))
        big = sorted(rows, key=lambda r: -r[1])[:8]
        print("   largest certificate entries, with mine: " + ", ".join(
            f"{name(r[3])}<-{name(r[4])} {r[1]:.5g} / {r[2]:.5g}" for r in big))
        Fm = [f(x) for x in mine["Fi"]]
        print("   forcing per component, certificate / mine: " + ", ".join(
            f"{name(cp)} {Fc[i]:.3e}/{Fm[i]:.3e}" for i, cp in enumerate(comps)))
        wc = np.array(cert["wts"], float)
        wm = np.array(mine["w"], float)
        print("   weights scaled to min 1, certificate: " + ", ".join(f"{x:.4f}" for x in wc / wc.min()))
        print("   weights scaled to min 1, mine:        " + ", ".join(f"{x:.4f}" for x in wm / wm.min()))
        cross = dict(cert_L_cert_w=float(cert["lip"].upper()), mine_L_mine_w=f(mine["lam"]),
                     cert_L_mine_w=wnorm(Lc, wm), mine_L_cert_w=wnorm(Lmw, wc), mine_L0_cert_w=wnorm(Lm, wc),
                     spectral_cert=float(max(abs(np.linalg.eigvals(np.array(Lc))))),
                     spectral_mine=float(max(abs(np.linalg.eigvals(np.array(Lm))))))
        print("   contraction: " + ", ".join(f"{k} {v:.6f}" for k, v in cross.items()))
        out[tag] = dict(Lc=Lc, Lm=Lm, Fc=Fc, Fm=Fm, wc=list(wc), wm=list(wm), cross=cross,
                        below=[(name(r[3]), name(r[4]), r[1], r[2]) for r in below],
                        k=int(cert["k"]), N=int(cert["N"]))
    # ---------------- (T1b) my L on the certificate's own ball and weights; (T1c) my sector L with the ray bound
    # R^{m+2-k} / a only (no slow-type alternative); (T2b) the forcing at the point x^
    for tag, cert, kern, split in (("S", S, mj.kern_S(20, R), "plain"), ("O", O, mj.kern_ray("0.2"), "diag")):
        kk = int(cert["k"])
        e = [iv.mpf(float(cert["rho"].upper())) / iv.mpf(float(x)) for x in cert["wts"]]
        alg, st = mj.maj_state(P, V, C, N, kk, e, w)
        Lb, _ = mj.lipschitz(alg, st, kk, R, kern, split)
        Lb = [[f(x) for x in row] for row in Lb]
        Lc = LcS if tag == "S" else LcO
        rows = compare_matrices(Lc, Lb, comps)
        below = [r for r in rows if r[0] < 1 - 1e-9]
        rmin = min(rows, key=lambda r: r[0])
        print(f"\n== (T1b) {tag}: my L on the certificate's ball (rho {float(cert['rho'].upper()):.4e}, its weights): "
              f"certificate below mine at {len(below)} of {len(rows)} entries; smallest ratio {rmin[0]:.8f} at "
              f"{name(rmin[3])}<-{name(rmin[4])}")
        out[tag]["T1b"] = dict(below=len(below), min_ratio=rmin[0], at=(name(rmin[3]), name(rmin[4])))
        if tag == "O":
            kS_like = {"type": "S", "a": kern["a"]}
            alg, st = mj.maj_state(P, V, C, N, kk, e, w)
            Lr, _ = mj.lipschitz(alg, st, kk, R, kS_like, split)
            Lr = [[f(x) for x in row] for row in Lr]
            rows = compare_matrices(Lc, Lr, comps)
            vr = [r for r in rows if r[3][0] == "v"]
            lo_, hi_ = min(r[0] for r in vr), max(r[0] for r in vr)
            print(f"== (T1c) O: my v rows with R^(m+2-k)/a only: certificate / mine on the v rows {lo_:.5f} to {hi_:.5f}; "
                  f"contraction of that matrix in the certificate's weights {wnorm(Lr, np.array(cert['wts'], float)):.6f}")
            out["O"]["T1c"] = dict(v_ratio=[lo_, hi_], lam_cert_w=wnorm(Lr, np.array(cert["wts"], float)))

    xs0, w0 = cm.iv_params(None)
    P0, V0, C0 = se.recursion(xs0, w0, N)
    num0 = se.residual(P0, V0, C0, N, w0)
    S0 = L6SM.lemma_S_M(3, "0.1", 20, "0", verbose=False)
    Fc0 = cert_forcing(S0, L6S.intbound_strict, S0["a_eff"])
    Fm0 = [f(x) for x in mj.forcing(num0, N, 20, R, mj.kern_S(20, R))]
    rat = [Fc0[i] / Fm0[i] for i in range(cm.NC)]
    print(f"== (T2b) S at the point x^: forcing per component, certificate / mine: {min(rat):.6f} to {max(rat):.6f}")
    out["S"]["T2b"] = dict(Fc0=Fc0, Fm0=Fm0, ratio=[min(rat), max(rat)])

    # ---------------- (T1d) this review's majorants and forcing on the certificate's own series (converted to iv
    # exactly, then rounded outward), ball and weights: isolates the majorant code from the two series enclosures
    Fc0 = cert_forcing(S0, L6S.intbound_strict, S0["a_eff"])
    for tag, cert, kern, split, Fc, wpar in (("S", S, mj.kern_S(20, R), "plain", FcS, w),
                                             ("O", O, mj.kern_ray("0.2"), "diag", FcO, w),
                                             ("S0", S0, mj.kern_S(20, R), "plain", Fc0, w0)):
        kk = int(cert["k"])
        Pc_, Vc_, Cc_ = from_cert(cert, wpar)
        e = [iv.mpf(float(cert["rho"].upper())) / iv.mpf(float(x)) for x in cert["wts"]]
        alg, st = mj.maj_state(Pc_, Vc_, Cc_, N, kk, e, wpar)
        Ld, _ = mj.lipschitz(alg, st, kk, R, kern, split)
        Ld = [[f(x) for x in row] for row in Ld]
        Lc = [[float(x.upper()) for x in row] for row in cert["L"]]
        rows = compare_matrices(Lc, Ld, comps)
        below = [r for r in rows if r[0] < 1 - 1e-12]
        rmin = min(rows, key=lambda r: r[0])
        numd = se.residual(Pc_, Vc_, Cc_, N, wpar)
        Fd = [f(x) for x in mj.forcing(numd, N, kk, R, kern)]
        fr = [Fc[i] / Fd[i] for i in range(cm.NC)]
        lam_d = wnorm(Ld, np.array(cert["wts"], float))
        print(f"== (T1d) {tag}: my majorants on the certificate's series, ball and weights: certificate below mine at "
              f"{len(below)} of {len(rows)} entries, smallest ratio {rmin[0]:.10f} at {name(rmin[3])}<-{name(rmin[4])}; "
              f"contraction {lam_d:.6f} (certificate {float(cert['lip'].upper()):.6f}); forcing certificate / mine "
              f"{min(fr):.6f} to {max(fr):.6f}")
        print("   forcing per component, certificate / mine: " + ", ".join(
            f"{name(cp)} {fr[i]:.4f}" for i, cp in enumerate(comps)))
        if tag in ("S", "S0"):
            # (T2c) the residual numerators of both codes from the same series: their enclosures must intersect at
            # every coefficient of order >= the structural one, and their sizes are compared
            FP.Maj.R = cert["R"]
            Np, Nv, Nc, _ = FP.residual_numerators(cert["sa"], cert["P"], cert["Q"], cert["C"])
            disjoint, ratios = 0, {"p": [], "v": [], "c": []}
            # the certificate's c numerator is [C E^]/2 - C' (rho_c itself), this review's [C E^] - 2C' (2 rho_c)
            for kind, polys, space, lo_ord, sc in (("p", Np, cm.ODD, N, 1), ("v", Nv, cm.ODD, N, 1),
                                                   ("c", Nc, cm.EVEN, N - 1, 2)):
                for h in space:
                    cs = [c * sc for c in polys[h].coeffs()]
                    mine_cs = numd[kind][h]
                    for n in range(lo_ord, min(len(cs), len(mine_cs))):
                        cb, mb = from_acb(cs[n]), mine_cs[n]
                        for a, b in ((cb.real, mb.real), (cb.imag, mb.imag)):
                            if cm.hi(a) < cm.lo(b) or cm.lo(a) > cm.hi(b):
                                disjoint += 1
                        mm = f(abs(mb))
                        if mm > 0:
                            ratios[kind].append(float(abs(cs[n]).upper()) / mm)
            rr = {k: (min(v), max(v)) for k, v in ratios.items()}
            print(f"   (T2c) residual numerator coefficients, certificate against mine from the same series: disjoint "
                  f"at {disjoint}; |certificate| / |mine| " + ", ".join(f"{k} {a:.3f} to {b:.3f}" for k, (a, b) in rr.items()))
            out.setdefault(tag, {})["T2c"] = dict(disjoint=disjoint, ratios=rr)
        out.setdefault(tag, {})["T1d"] = dict(below=len(below), min_ratio=rmin[0], at=(name(rmin[3]), name(rmin[4])), lam=lam_d,
                               F_ratio=[min(fr), max(fr)], over_1pct=sorted(
                                   [(name(r[3]), name(r[4]), r[0]) for r in rows if r[0] > 1.01], key=lambda t: -t[2]))
        big = sorted([r for r in rows if r[0] > 1.01], key=lambda r: -r[0])
        if big:
            print(f"   entries where the certificate exceeds mine by more than 1%: {len(big)}; by row and column kind: "
                  + ", ".join(f"{a}<-{b} {n}" for (a, b), n in kinds(big).items())
                  + f"; largest {big[0][0]:.4f} at {name(big[0][3])}<-{name(big[0][4])}")
    # ---------------- (T5) the certificate's majorant representation emulated in this review's algebra, on its own
    # series, ball and weights: if it reproduces the certificate's entries, the representation explains every entry
    # difference of (T1d)
    for tag, cert, kern, split, wpar in (("S", S, mj.kern_S(20, R), "plain", w), ("O", O, mj.kern_ray("0.2"), "diag", w),
                                         ("S0", S0, mj.kern_S(20, R), "plain", w0)):
        kk = int(cert["k"])
        Pc_, Vc_, Cc_ = from_cert(cert, wpar)
        e = [iv.mpf(float(cert["rho"].upper())) / iv.mpf(float(x)) for x in cert["wts"]]
        Le = [[f(x) for x in row] for row in lipschitz_collapsed(Pc_, Vc_, Cc_, kk, e, R, kern, split, wpar)]
        Lc = [[float(x.upper()) for x in row] for row in cert["L"]]
        rows = compare_matrices(Lc, Le, comps)
        dev = max(abs(r[0] - 1) for r in rows)
        zero_mismatch = sum(1 for i in range(cm.NC) for j in range(cm.NC) if (Lc[i][j] == 0) != (Le[i][j] == 0))
        rmax = max(rows, key=lambda r: abs(r[0] - 1))
        print(f"== (T5) {tag}: emulated representation against the certificate: largest |ratio - 1| {dev:.2e} at "
              f"{name(rmax[3])}<-{name(rmax[4])} ({rmax[1]:.6g} / {rmax[2]:.6g}); zero patterns differ at {zero_mismatch}; "
              f"contraction {wnorm(Le, np.array(cert['wts'], float)):.6f} (certificate {float(cert['lip'].upper()):.6f})")
        off = [r for r in rows if abs(r[0] - 1) > 1e-6]
        print(f"   entries off by more than 1e-6: {len(off)}: " + ", ".join(
            f"{name(r[3])}<-{name(r[4])} {r[0]:.6f}" for r in sorted(off, key=lambda r: -abs(r[0] - 1))))
        out[tag]["T5"] = dict(max_rel_dev=dev, off=[(name(r[3]), name(r[4]), r[0]) for r in off], at=(name(rmax[3]), name(rmax[4])), zero_mismatch=zero_mismatch,
                              lam=wnorm(Le, np.array(cert["wts"], float)))

    # ---------------- (T4) the two series: my point series inside the certificate's box series, and the point series
    # of both against each other
    S0P = S0["P"]
    worst_in, worst_pt = 0.0, 0.0
    bad = 0
    for j in range(N):
        for h in cm.ODD:
            cb = from_acb(S["P"][h].coeffs()[j]) if j < len(S["P"][h].coeffs()) else iv.mpc(0)
            cp = from_acb(S0P[h].coeffs()[j]) if j < len(S0P[h].coeffs()) else iv.mpc(0)
            m = P0[j].get(h, iv.mpc(0))
            for a, b in ((m.real, cb.real), (m.imag, cb.imag)):
                if cm.hi(a) < cm.lo(b) or cm.lo(a) > cm.hi(b):
                    bad += 1
            d = f(abs(m - cp))
            sc = f(abs(m))
            if sc > 0:
                worst_pt = max(worst_pt, d / sc)
    print(f"== (T4) P_j, j < {N}: my point series outside the certificate's box series at {bad} real parts; "
          f"largest |mine - certificate| / |P_j| at the point {worst_pt:.2e}")
    out["T4"] = dict(outside=bad, rel_point=worst_pt)

    # ---------------- (T6) the certificate's control (rp 0.13, k = 10, at x^, N = 30) in both codes
    Sc = L6SM.lemma_S_M(3, "0.13", 10, "0", verbose=False)
    Rc6 = iv.mpf("0.13") ** 2
    P6, V6, C6 = se.recursion(xs0, w0, int(Sc["N"]))
    num6 = se.residual(P6, V6, C6, int(Sc["N"]), w0)
    m6 = mj.prove(P6, V6, C6, num6, int(Sc["N"]), 10, Rc6, mj.kern_S(10, Rc6), "plain", w0)
    print(f"\n== (T6) control rp 0.13, k = 10, at x^, N {Sc['N']}: certificate contraction {float(Sc['lip'].upper()):.4f} "
          f"ok {Sc['ok']}; mine {f(m6['lam']):.4f} ok {m6['ok']}")
    out["T6"] = dict(N=int(Sc["N"]), cert=float(Sc["lip"].upper()), mine=f(m6["lam"]), cert_ok=bool(Sc["ok"]),
                     mine_ok=bool(m6["ok"]))

    # ---------------- (T7) the old sector lemma at k = 20, 30, 40 in both codes (the certificate runs it at k = 40,
    # run_M's kcap, whatever lemma S's k)
    t7 = []
    for kk in (20, 30, 40):
        FP.Maj.BOX = False
        c0 = FPM.run_M(L6SM.xs_of(3), 3, "0.1", "3pi/8", "0.2", verbose=False, diag=True)
        FP.Maj.BOX = True
        ok_ = FPM.run_M(L6SM.xs_of(3, BOX), 3, "0.1", "3pi/8", "0.2", verbose=False, kmins_in=c0["kmins"],
                        N_in=c0["N"], k_in=kk, diag=True)
        FP.Maj.BOX = False
        mk = mO if kk == int(O["k"]) else mj.prove(P, V, C, num, N, kk, R, mj.kern_ray("0.2"), "diag", w)
        t7.append(dict(k=kk, cert=float(ok_["lip"].upper()), cert_ok=bool(ok_["ok"]), mine=f(mk["lam"]),
                       mine_ok=bool(mk["ok"])))
    print("\n== (T7) old sector lemma over the box, contraction certificate / mine: " + ", ".join(
        f"k {t['k']} {t['cert']:.4f} ({t['cert_ok']}) / {t['mine']:.4f} ({t['mine_ok']})" for t in t7))
    out["T7"] = t7

    # ---------------- (T3) the series over the box
    sa, Nc_, Pc, Qc, Cc, Rc = FPM.setup_M(L6SM.xs_of(3, BOX), 3, "0.1", N_in=N)
    print("\n== series over the box: |P_j| (upper) and half-width of Re P_j, harmonic +3, certificate / mine")
    t3 = []
    for j in (5, 10, 20, 30, 40, 52):
        c = Pc[3].coeffs()[j]
        cmag, crad = float(abs(c).upper()), float(c.real.rad())
        m = P[j][3]
        mmag, mrad = f(abs(m)), float(m.real.delta) / 2
        t3.append(dict(j=j, cert_mag=cmag, cert_rad=crad, mine_mag=mmag, mine_rad=mrad))
        print(f"   j {j:2d}: |P_j| {cmag:.4e} / {mmag:.4e}; radius {crad:.3e} / {mrad:.3e}")
    out["T3"] = t3
    out["seconds"] = round(time.time() - t0, 1)
    print(f"\n({out['seconds']} s)")
    if "json" in opts:
        with open(opts["json"], "w") as fh:
            json.dump(out, fh, indent=1, default=str)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
