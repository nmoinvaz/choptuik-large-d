#!/usr/bin/env python3
"""second_forecast_361.py CENTRE.json --blk=J,M,N [--kappa=kb,ko,kf] [--Jw=130] [--Mw=300] [--v=7.17e10 | --vfile=V.npz [--fill=F]] [--mutate=NAME]

A forecast of nk_second.py's classes without its block inverse.  It builds nk_second.Bounds with the centre's products in
floats (nk_second's own are balls) and a weight v on the block's rows in place of |A_B^-1|'s column sums: flat at the
largest one the runs found (|A|op 7.17e10 at blocks 90,41,40 and 90,51,50), or with --vfile from a smaller block's inverse
(`v_profile_361.py`; v does not change between blocks 50,31,30 and 60,41,40).  A row outside that block gets the largest v
of its j or its |mu| in it (v falls with both, so this is an upper bound), and at least 1; `--fill=F` sets that v by hand
(an extrapolation: v - 1 falls about 6 times per 10 in j, so F is 1.02 to 1.1 at j 80 to 90 and |mu| 80).  The classes it prints:

  block   the mass of the block's columns that leaves the block (the run adds I - A DF, which is ~1e-10, and its rounding
          term gam(n) v |DF|, which this does not have)
  win_Y, win_c, farj_*, farm_*   as in nk_second.verify; the window classes use v as above, so they are an upper bound

`--mutate=v` takes v 100 times smaller (the window classes must fall); the exit is 0 when every class prints below 1.
Memory is a few GB at Mw 300 and does not depend on the block."""
import sys, os, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nk_second as ns

args = [a for a in sys.argv[1:] if not a.startswith("--")]; kw = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
JB, MB, NB = (int(x) for x in kw.get("blk", "90,51,50").split(",")); kb, ko, kf = (float(x) for x in kw.get("kappa", "4,4,16").split(","))
Jw, Mw = int(kw.get("Jw", "130")), int(kw.get("Mw", "300")); V = float(kw.get("v", "7.17e10")) / (100 if kw.get("mutate") == "v" else 1)
d = json.load(open(args[0])); ns.RHO = tuple(d["rho"]); cen = ns.load_centre(args[0]); t0 = time.time()
Yf, cf, wf = cen.floats(); rho = cen.rho_num / cen.rho_den; fl = ns.Float(rho, wf); q = fl.products(Yf, cf)
b = object.__new__(ns.Bounds); b.ko, b.kf = ko, kf; b.cen, b.JB, b.MB, b.NB, b.kappa, b.Jw, b.Mw, b.mut = cen, JB, MB, NB, kb, Jw, Mw, None
b.rho, b.w = rho, wf; b.cA, b.YA = np.abs(cf), np.abs(Yf); b.ZA, b.PA, b.Y2A = np.abs(q["Z"]), np.abs(q["P1"]), np.abs(q["Y2"])
b.B = ns.Block(fl, Yf, cf, JB, MB, NB, kb); b.n, b.nY, b.nC = b.B.n, b.B.nY, b.B.nC; b.d = b.B.weights()
if "vfile" in kw:
    z = np.load(kw["vfile"]); pj, pm, pcj, pcm, pv = z["yj"], z["ym"], z["cj"], z["cm"], z["v"]; nY0 = len(pj)
    tab = {("Y", j, m): x for j, m, x in zip(pj, pm, pv[:nY0])}; tab.update({("c", j, m): x for j, m, x in zip(pcj, pcm, pv[nY0:-1])})
    jmax = {k: max(x for (kk, j, m), x in tab.items() if kk == k and j == pj.max()) for k in "Yc"}; mmax = {k: max(x for (kk, j, m), x in tab.items() if kk == k and abs(m) == abs(pm if k == "Y" else pcm).max() - (k == "c" and 0)) for k in "Yc"}
    fill = max(1.0, max(jmax.values()), max(mmax.values()))
    if "fill" in kw: fill = float(kw["fill"])
    vv = [tab.get(("Y", j, m), fill) for j, m in zip(b.B.yj, b.B.ym)] + [tab.get(("c", j, m), fill) for j, m in zip(b.B.cj, b.B.cm)] + [pv[-1]]
    b.v = np.array(vv) * (1 / 100 if kw.get("mutate") == "v" else 1); V = float(b.v.max()); print(f"v from {kw['vfile']}: fill {fill:.3g}, max {V:.3g}")
else: b.v = np.full(b.n, V)


def classes():
    B = b.B; wY, wC, partsW = b.window(False); bY, bC, partsB = b.window(True); out = {}
    out["leave"] = max(bY[B.yj, Mw + B.ym].max(), bC[B.cj, Mw + B.cm].max())
    out["leave_Y"], out["leave_c"] = bY[B.yj, Mw + B.ym].max(), bC[B.cj, Mw + B.cm].max()
    if "detail" in kw:
        for lab, a, jj, mm, names in (("Y", bY, B.yj, B.ym, ("Y->Y", "Y->c")), ("c", bC, B.cj, B.cm, ("c->Y by Z", "c->Y by Y", "c->c"))):
            i = np.argmax(a[jj, Mw + mm]); parts = partsB[0:2] if lab == "Y" else partsB[2:]
            print(f"  leaving block, worst {lab} column j {jj[i]} mu {mm[i]}: " + ", ".join(f"{nm} {p[jj[i], Mw + mm[i]]:.4g}" for nm, p in zip(names, parts)))
            print("   by j:", " ".join(f"{j}:{a[jj, Mw + mm][jj == j].max():.3f}" for j in (0, 1, 5, 20, 45, 60, 80, 85, 88, 90) if j <= JB))
    jw = np.arange(Jw + 1)[:, None]; mw = np.arange(-Mw, Mw + 1)[None, :]
    inY = (jw <= JB) & (abs(mw) <= MB); inC = (jw <= JB) & (abs(mw) <= NB)
    out["win_Y"] = np.where((mw % 2 == 1) & ~inY, wY, 0).max(); out["win_c"] = np.where((mw % 2 == 0) & ~inC, wC, 0).max()
    if "detail" in kw:
        for lab, a in (("Y", np.where((mw % 2 == 1) & ~inY, wY, 0)), ("c", np.where((mw % 2 == 0) & ~inC, wC, 0))):
            i = np.unravel_index(a.argmax(), a.shape); print(f"  window, worst {lab} column j {i[0]} mu {i[1] - Mw}: {a[i]:.4g}")
            print("   its parts: " + ", ".join(f"{nm} {p[i]:.4g}" for nm, p in zip(("Y->Y", "Y->c") if lab == "Y" else ("c->Y by Z", "c->Y by Y", "c->c"), partsW[0:2] if lab == "Y" else partsW[2:])))
            print("   by j (columns past the block's j):", " ".join(f"{j}:{a[j].max():.3g}" for j in range(JB + 1, JB + 6)), "; by |mu| past the block (j <= JB):",
                  " ".join(f"{m}:{a[:JB + 1, Mw + m].max():.3g}" for m in range((MB if lab == 'Y' else NB) + 1, (MB if lab == 'Y' else NB) + 7)))
    nc, nY1, nZ, nP, nY2 = b.cA.sum(), b.YA.sum(), b.ZA.sum(), b.PA.sum(), b.Y2A.sum(); qc = b.qc(); Jc, Mc = b.cA.shape[0], ns.hw(b.cA)
    out["farj_Y"] = nc * nc / (rho * (2 * Jw + 1)) + 0.5 * rho * kf * nP / (Jw + 2)
    out["farj_c"] = (nZ / (2 * Jw + 3) + nY1 * nc / (rho * (2 * Jw + 1)) + qc * rho * kf * nY2 / (Jw + 2)) / kf
    NYc = partsW[1][:, [2 * Mw - 1, 2 * Mw, 0, 1]].max(); Ncc = partsW[4][:, [2 * Mw - 1, 2 * Mw, 0, 1]].max(); gm = Mw + 1 - 2 * Mc
    out["farm_Y"] = nc * nc / (rho * wf * gm) + NYc; out["farm_Y_cc"] = NYc
    out["farm_c"] = (nZ / (wf * (Mw + 1 - ns.hw(b.ZA))) + nY1 * nc / (rho * wf * (Mw + 1 - ns.hw(b.YA) - Mc))) / ko + Ncc; out["farm_c_cc"] = Ncc
    return out


o = classes()
print(f"forecast block {JB},{MB},{NB} kappa {kb},{ko},{kf} Jw {Jw} Mw {Mw} v {V:.3g} ({time.time() - t0:.0f} s)")
print("  " + "  ".join(f"{k} {v:.4g}" for k, v in o.items()))
sys.exit(0 if max(o[k] for k in ("leave", "win_Y", "win_c", "farj_Y", "farj_c", "farm_Y", "farm_c")) < 1 else 1)
