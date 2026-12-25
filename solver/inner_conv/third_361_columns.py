#!/usr/bin/env python3
"""third_361_columns.py CENTRE.json V.npz --blk=J,M,N [--kappa=5,4,16] [--Jw=130] [--Mw=1000] [--fill=2] [--col=j,mu]
The forecast for a block of nk_second.py --dd that is too large to build (proof/A_all_third.md): the column classes of
its bound that do not need the block's inverse, one column at a time.  Exit 0 when the largest of them is below 1.

The sums are those of Bounds.window and far_and_total in nk_second.py, with the centre's products formed by direct sums
(second_forecast_361.py forms them by FFT, whose noise times |A| near 1e18 swamps the columns at high harmonics).  The
weights v of the block's rows come from V.npz (v_profile_361.py, merge_v_361.py), `fill` on block rows it does not have.
Not rigorous and not the certificate: v is from smaller blocks, and the rounding of the block class is an estimate."""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nk_second as ns

SECOND = (2.457051e-6, 7.5307e13)     # rounding part and |A| of solution 2's run (proof/A_all_second_nk.md section 8)


class Columns:
    def __init__(s, path, vfile, blk, kap, Mw, fill):
        d = json.load(open(path)); ns.S = d["S"]; ns.RHO = tuple(d["rho"]); cen = ns.load_centre(path)
        s.JB, s.MB, s.NB = blk; s.kb, s.ko, s.kf = kap
        Y, c, s.w = cen.floats(); s.rho = cen.rho_num / cen.rho_den; fl = ns.Float(s.rho, s.w)
        P1 = ns.conv_direct(c, Y)
        s.c, s.Y, s.Z, s.P, s.Y2 = (np.abs(a) for a in (c, Y, fl.B(P1), P1, ns.conv_direct(Y, Y)))
        s.Jc, s.Mc = s.c.shape[0], ns.hw(s.c)
        JB, MB, NB = blk; R = JB + 6 + 2 * s.Jc + 4; s.Mg = Mw + 4 * s.Mc + 4; s.Mw = Mw
        j = np.arange(R)[:, None]; m = np.arange(-s.Mg, s.Mg + 1)[None, :]
        al = 1 / np.hypot(2 * j + 1, m * s.w)
        be = np.where(j > 0, 2 * j / np.hypot(2 * np.maximum(j, 1), m * s.w) / s.rho, 0)
        z = np.load(vfile); nY = len(z["yj"]); v = z["v"]; s.Aop = float(v.max())
        WY = np.ones((R, 2 * s.Mg + 1)); Wc = np.full((R, 2 * s.Mg + 1), s.ko); Wc[JB + 1:] = s.kf
        mid = s.Mg
        Wo = (WY.copy(), Wc.copy())                                    # a block column has nothing on the block's rows
        Wo[0][:JB + 1, mid - MB:mid + MB + 1] = 0; Wo[1][:JB + 1, mid - NB:mid + NB + 1] = 0
        WY[:JB + 1, mid - MB:mid + MB + 1] = fill; Wc[:JB + 1, mid - NB:mid + NB + 1] = s.kb * fill
        for y, mu, x in zip(z["yj"], z["ym"], v[:nY]):
            if y <= JB and abs(mu) <= MB: WY[y, mid + mu] = x
        for y, mu, x in zip(z["cj"], z["cm"], v[nY:-1]):
            if y <= JB and abs(mu) <= NB: Wc[y, mid + mu] = s.kb * x
        rows, half = JB + 6 + s.Jc, Mw + 2 * s.Mc
        jp = np.arange(R)[:, None]; pp = np.maximum(jp, 1)
        s.sets = []
        for wy, wc in ((WY, Wc), Wo):
            S2 = ns.corr(s.c, al * wy, 0, rows, half)
            R1 = np.zeros((rows + 1, 2 * half + 1)); R1[1:] = be[1:rows + 1, mid - half:mid + half + 1] * S2
            H1 = np.where(jp > 0, 0.5 * s.rho / pp * wc, 0); H2 = np.where(jp > 0, 0.25 * s.rho / pp * wc, 0)
            s.sets.append((al * wy, R1, H1, H2))

    def column(s, j0, m0, inside=False):
        """(total, parts) of the column (j0, m0): a Y column for odd m0, a c column for even; inside: a block column"""
        alW, R1, H1, H2 = s.sets[inside]

        def dot(kern, g, sh):
            mk, mg = ns.hw(kern), ns.hw(g)
            return float((kern * g[j0 + sh:j0 + sh + kern.shape[0], mg + m0 - mk:mg + m0 + mk + 1]).sum())
        if m0 % 2:
            parts = dict(YtoY=dot(s.c, R1, 0), Ytoc=dot(s.P, H1, 1))
        else:
            k = s.kb if inside else s.ko if j0 <= s.JB else s.kf
            parts = dict(cY_byZ=dot(s.Z, alW, 0) / k, cY_byY=dot(s.Y, R1, 0) / k, ctoc=dot(s.Y2, H2, 1) / k)
        return sum(parts.values()), parts


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    t0 = time.time(); blk = JB, MB, NB = tuple(int(x) for x in kw["blk"].split(","))
    kap = tuple(float(x) for x in kw.get("kappa", "5,4,16").split(","))
    Jw, Mw, fill = int(kw.get("Jw", 130)), int(kw.get("Mw", 1000)), float(kw.get("fill", 2))
    s = Columns(args[0], args[1], blk, kap, Mw, fill)
    if "col" in kw:
        j0, m0 = (int(x) for x in kw["col"].split(",")); t, p = s.column(j0, m0, j0 <= JB and abs(m0) <= (MB if m0 % 2 else NB))
        print(f"column ({j0}, {m0}): {t:.6g}  " + "  ".join(f"{k} {x:.4g}" for k, x in p.items())); return 0
    rho, w, (kb, ko, kf) = s.rho, s.w, kap
    print(f"block {JB},{MB},{NB} kappa {kb},{ko},{kf} rho {ns.RHO[0]}/{ns.RHO[1]} Jw {Jw} Mw {Mw} fill {fill:g}; |A| {s.Aop:.3e} from {os.path.basename(args[1])}")
    cls = {}

    def report(name, values):
        t, j0, m0 = max(values); cls[name] = t
        print(f"  {name:12s} {t:.4f} at (j, mu) ({j0}, {m0})  ({time.time() - t0:.0f} s)", flush=True)
    for parity, lab, top in ((1, "Y", MB), (0, "c", NB)):
        # leaving the block: the block's edge columns
        edge = [(j0, m0) for j0 in range(JB + 1) for m0 in (-top, -top + 2, top - 2, top)]
        edge += [(JB, m0) for m0 in range(-top, top + 1, 2)]
        report(f"leave_{lab}", [(s.column(j0, m0, True)[0], j0, m0) for j0, m0 in edge])
        report(f"past_mu_{lab}", [(s.column(j0, sg * m0)[0], j0, sg * m0) for m0 in range(top + 2, Mw + 1, 2) for sg in (1, -1)
                                  for j0 in (range(JB + 1) if m0 <= top + 20 else (0, 1, JB // 2, JB))])
        report(f"past_j_{lab}", [(s.column(j0, m0)[0], j0, m0) for j0 in range(JB + 1, JB + 6) for m0 in range(-Mw + (Mw % 2 != parity), Mw + 1, 2)
                                 if j0 == JB + 1 or abs(m0) <= top + 20])
    nc, nY, nZ, nP, nY2 = (float(x.sum()) for x in (s.c, s.Y, s.Z, s.P, s.Y2))
    cls["farj_Y"] = nc * nc / (rho * (2 * Jw + 1)) + 0.5 * rho * kf * nP / (Jw + 2)
    cls["farj_c"] = (nZ / (2 * Jw + 3) + nY * nc / (rho * (2 * Jw + 1)) + 0.25 * rho * kf * nY2 / (Jw + 2)) / kf
    ends = [sg * m0 for sg in (1, -1) for m0 in (Mw, Mw - 1)]
    NYc = max(s.column(j0, m0)[1]["Ytoc"] for j0 in range(JB + 6) for m0 in ends if m0 % 2)
    Ncc = max(s.column(j0, m0)[1]["ctoc"] for j0 in range(JB + 6) for m0 in ends if not m0 % 2)
    cls["farm_Y"] = nc * nc / (rho * w * (Mw + 1 - 2 * s.Mc)) + NYc
    cls["farm_c"] = (nZ / (w * (Mw + 1 - ns.hw(s.Z))) + nY * nc / (rho * w * (Mw + 1 - ns.hw(s.Y) - s.Mc))) / ko + Ncc
    for k in ("farj_Y", "farj_c", "farm_Y", "farm_c"): print(f"  {k:12s} {cls[k]:.4f}")
    Z = max(cls.values())
    # nk_second.py's Kbound at r -> 0
    k, kM = min(kap), max(kap); a, b, a1, b1, a2, b2 = 1, 1 / rho, 1 / w, 1 / (rho * w), 2 / w ** 2, 2 / (rho * w ** 2)
    K = (4 * a * b * nc / k + 2 * a * b * nY / k ** 2 + 2 * (a1 * b + a * b1) * nc ** 2 + 4 * (a1 * b + a * b1) * nc * nY / k
         + (a2 * b + 2 * a1 * b1 + a * b2) * nc ** 2 * nY) + kM * 0.25 * rho * (2 * nc + 4 * nY / k)
    rounding = SECOND[0] * s.Aop / SECOND[1]
    n = (JB + 1) * ((MB + 1) + (NB + 1)) + 1
    print(f"Z {Z:.4f} (rounding part of the block class, scaled from solution 2 by |A|: {rounding:.4f}); K {K:.1f}; "
          f"Y0 must be below {max(1 - Z, 0) ** 2 / (4 * s.Aop * K):.2e}; n {n}, one float64 matrix {8 * n * n / 1e9:.2f} GB  ({time.time() - t0:.0f} s)")
    return 0 if Z < 1 else 1


if __name__ == "__main__":
    sys.exit(main())
