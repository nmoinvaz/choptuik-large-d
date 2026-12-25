#!/usr/bin/env python3
"""second_361_run.py: the centre of nk_point.py (a center .json of the second echoing solution) through nk_second.py,
at the centre's rho.  nk_second.py shares no code with nk_point.py: its unknowns include c, its bounds are path sums on
a window, its block holds Y, c and omega.

  second_361_run.py centre CENTRE.json OUT.json [--blk=J,M,N] [--steps=3]
  second_361_run.py polish OUT.json OUT2.json [--blk=J,M,N] [--steps=26]
  second_361_run.py verify OUT.json [--blk=J,M,N] [--kappa=4,4,16] [--Jw=130] [--Mw=300] [--mutate=NAME] [--probe=N] [--dd]
                       [--out=RECORD.json] [--keep=DIR]

Exit 0 when the radii polynomial closes, 1 when it does not.  --mutate takes nk_second's names (ainv, cexp, tail, wshift,
tabs, tailw) and `shift` (the centre's omega moved by 1e-6 before the verdict), each of which must fail.  --dd takes the
block in double-double (nk_second.py), with dfent, norefine and noterm as its own mutations."""
import argparse, json, sys
from fractions import Fraction
import numpy as np
from scipy.signal import fftconvolve
import nk_second as ns


def setup(rho):
    f = Fraction(rho); ns.RHO = (f.numerator, f.denominator)


def centre(src, out, blk, steps, show=True):
    o = json.load(open(src)); setup(o["rho"]); rho = ns.RHO[0] / ns.RHO[1]
    J = max(v[0] for v in o["Y"]) + 1; M = max(abs(v[1]) for v in o["Y"]); ns.SHAPE = (J, M)
    Y = np.zeros((J, 2 * M + 1), complex); grid = Fraction(2) ** ns.S
    Yi = [np.zeros((J, 2 * M + 1), dtype=object) for _ in range(2)]
    for a in Yi: a[:] = 0
    q = lambda x: int(round(Fraction(x) * grid))
    for v in o["Y"]:
        re, im = (v[2], v[3]) if len(v) < 5 else (Fraction(v[2]) + Fraction(v[4]), Fraction(v[3]) + Fraction(v[5]))
        Y[v[0], M + v[1]] = complex(float(re), float(im)); Yi[0][v[0], M + v[1]] = q(re); Yi[1][v[0], M + v[1]] = q(im)
    from decimal import Decimal
    wi = q(Fraction(Decimal(o["omega"]))); w = wi / float(grid)
    fl = ns.Float(rho, w); c = np.zeros((J, 2 * M + 1), complex); c[0, M] = 1
    for it in range(400):
        Gc = ns.pad(fl.C(fftconvolve(fftconvolve(Y, Y), c)) / 4, J, M); Gc[0, M] += 1; d = np.abs(Gc - c).sum(); c = Gc
        if d < 1e-17: break
    c[:, (np.arange(-M, M + 1) % 2 != 0)] = 0; c[:, :M] = np.conj(c[:, M + 1:][:, ::-1]); c[:, M] = c[:, M].real
    Yi[1][:, M] = 0; Yi[0][:, M] = 0
    cen = ns.Centre((Yi[0], Yi[1]), ns.to_int(c), wi, *ns.RHO)
    cen = ns.polish(cen, blk[0], blk[1], blk[2], 4.0, steps, show)
    ns.save_centre(cen, out)


def polish(src, out, blk, steps):
    """Newton on the whole stored box with exact F: the block by its float64 inverse, every entry outside it by the
    identity (x -= F_x).  centre's steps move the block alone, and the F they leave outside it is too large for the
    radii polynomial when |A| is near 1e14"""
    d = json.load(open(src)); ns.RHO = tuple(d["rho"]); cen = ns.load_centre(src); S, M, J = ns.S, cen.M, cen.J
    B, DF, w = ns.float_block(cen, *blk, 4.0); Aw = np.linalg.inv(w[:, None] * DF / w[None, :]); del DF
    down = lambda x: int((x.mid() * 2 ** S).floor().unique_fmpz()); near = lambda x: int(round(float(x) * 2.0 ** S))
    for it in range(steps + 1):
        e = cen.exact(); r = ns.block_residual(B, e); rest = []
        for name, lim in (("FY", B.MB), ("Fc", B.NB)):
            F = ns.upper(e[name]); j = np.arange(F.shape[0])[:, None]; m = np.abs(np.arange(-ns.hw(F), ns.hw(F) + 1))[None, :]
            rest.append(float(F[~((j <= B.JB) & (m <= lim))].sum()))
        print(f"  polish {it}: block |F| {np.abs(r).sum():.3e}  outside the block F_Y {rest[0]:.3e}  F_c {rest[1]:.3e}", flush=True)
        if it == steps: break
        dl = (Aw @ (w * r)) / w
        Yi, ci = [list(map(np.copy, p)) for p in (cen.Yi, cen.ci)]; wi = cen.wi - near(dl[-1].real); done = set()
        for k in range(B.nY):
            j, m = int(B.yj[k]), int(B.ym[k])
            if m > 0: done.add(("Y", j, m)); Yi[0][j, M + m] -= near(dl[k].real); Yi[1][j, M + m] -= near(dl[k].imag)
        for k in range(B.nC):
            j, m, z = int(B.cj[k]), int(B.cm[k]), dl[B.nY + k]
            if m >= 0:
                done.add(("c", j, m)); ci[0][j, M + m] -= near(z.real)
                if m: ci[1][j, M + m] -= near(z.imag)
        for kind, T, F in (("Y", Yi, e["FY"]), ("c", ci, e["Fc"])):
            h = ns.hw(F)
            for j in range(min(J, F.shape[0])):
                for m in range(1 if kind == "Y" else 0, min(M, h) + 1, 2):
                    if (kind, j, m) not in done:
                        T[0][j, M + m] -= down(F[j, h + m].real)
                        if m: T[1][j, M + m] -= down(F[j, h + m].imag)
        for T in (Yi, ci):                                       # mu -> -mu, kept exactly
            T[0][:, :M] = T[0][:, M + 1:][:, ::-1]; T[1][:, :M] = -T[1][:, M + 1:][:, ::-1]
        cen = ns.Centre((Yi[0], Yi[1]), (ci[0], ci[1]), wi, cen.rho_num, cen.rho_den)
    ns.save_centre(cen, out)


def verify(path, blk, kap, Jw, Mw, mutate, probe, dd=False, out=None, keep=None):
    d = json.load(open(path)); ns.RHO = tuple(d["rho"])
    if mutate == "shift":
        cen = ns.load_centre(path); cen = ns.Centre(cen.Yi, cen.ci, cen.wi + int(round(1e-6 * 2.0 ** ns.S)), *ns.RHO)
        ns.load_centre = lambda p, cen=cen: cen; mutate = None
    return ns.verify(path, blk, kap, Jw, Mw, mutate, probe, out, dd, keep)


def main():
    p = argparse.ArgumentParser(); sub = p.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("centre"); c.add_argument("src"); c.add_argument("out"); c.add_argument("--blk", default="90,41,40"); c.add_argument("--steps", type=int, default=3)
    o = sub.add_parser("polish"); o.add_argument("src"); o.add_argument("out"); o.add_argument("--blk", default="90,41,40"); o.add_argument("--steps", type=int, default=26)
    v = sub.add_parser("verify"); v.add_argument("path"); v.add_argument("--blk", default="90,41,40"); v.add_argument("--kappa", default="4,4,16")
    v.add_argument("--Jw", type=int, default=130); v.add_argument("--Mw", type=int, default=300); v.add_argument("--mutate", default=None)
    v.add_argument("--probe", type=int, default=0); v.add_argument("--dd", action="store_true")
    v.add_argument("--out", default=None); v.add_argument("--keep", default=None)
    a = p.parse_args(); ints = lambda s: tuple(int(x) for x in s.split(","))
    if a.cmd == "centre": centre(a.src, a.out, ints(a.blk), a.steps); return 0
    if a.cmd == "polish": polish(a.src, a.out, ints(a.blk), a.steps); return 0
    return 0 if verify(a.path, ints(a.blk), tuple(float(x) for x in a.kappa.split(",")), a.Jw, a.Mw, a.mutate, a.probe, a.dd, a.out, a.keep) else 1


if __name__ == "__main__": sys.exit(main())
