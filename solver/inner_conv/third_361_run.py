#!/usr/bin/env python3
"""third_361_run.py: the third echoing solution at D = infinity through nk_point.py and nk_second.py --dd (proof/A_all_third.md).
Both programs run unchanged; this driver sets their precision, keeps every bit of the center, and gives nk_second.py's
peak-memory report a source on Windows, which has no `resource` module.

  third_361_run.py sharpen BITS OUT.exact.json NK_POINT_ARGS...
      nk_point.py NK_POINT_ARGS with fields at BITS bits; its `--centre=1 --save=FILE.json` also writes OUT.exact.json,
      the center as integers on the 2^-BITS grid
  third_361_run.py centre SRC OUT.json --rho=1/56 [--grid=192] [--mutate=c]
      SRC: an exact center of `sharpen` or a center .json of nk_point.py.  nk_second.py's center at rho: Y rescaled, and c
      solved power by power from c = 1 + C(Y^2 c)/4 in integers.  Exit 1 when |F_c| on the box is above 2^(20-grid);
      --mutate=c moves one coefficient of c by 2^(40-grid) and must exit 1
  third_361_run.py verify CENTRE.json --blk=J,M,N [--kappa=5,4,16] [--Jw=130] [--Mw=1000] [--keep=DIR] [--out=R.json]
                         [--probe=N] [--mutate=NAME]
      nk_second.py verify --dd (NAME one of its mutations: wshift and ainv are the controls shift and inverse), then
      Delta against 1.385298615 (within 1e-7).  Exit 0 when the certificate closes and Delta is in range
  third_361_run.py inverse CENTRE.json --blk=J,M,N --keep=DIR [--kappa=5,4,16]
      the block's approximate inverse as a pair of float64 matrices, A.npy and Al.npy in DIR, which `verify --keep=DIR` reads.
      nk_second.py rounds its first refinement step to one float64 matrix, which leaves |I - A DF| near 1e-16 |A| |DF|, and
      gives up when that step does not halve it (at |A| near 1e18).  Here every step is kept as a pair.  Exit 1 above 1e-6
  third_361_run.py block CENTRE.json --blk=J,M,N [...]     nk_second.py block: the block class alone
  third_361_run.py polish CENTRE.json OUT.json --blk=J,M,N --keep=DIR [--steps=6]
      Newton with the exact residual: the block's step from the inverse that `verify --keep=DIR` left (refined at the
      current center first), every Y outside the block by x -= F_x, c solved again.  Prints Y0's block and outer parts"""
import argparse
import ctypes
import json
import os
import sys
import time
import types
from fractions import Fraction

import numpy as np

DELTA = "1.385298615"


def peak_bytes():
    from ctypes import wintypes

    class PMC(ctypes.Structure):
        _fields_ = [("cb", wintypes.DWORD), ("faults", wintypes.DWORD)] + [(f"f{i}", ctypes.c_size_t) for i in range(8)]
    k = ctypes.WinDLL("kernel32"); k.GetCurrentProcess.restype = wintypes.HANDLE; ps = ctypes.WinDLL("psapi")
    ps.GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.c_void_p, wintypes.DWORD]
    c = PMC(); c.cb = ctypes.sizeof(c); ps.GetProcessMemoryInfo(k.GetCurrentProcess(), ctypes.byref(c), c.cb)
    return c.f0                                                             # PeakWorkingSetSize


if sys.platform == "win32":                                                 # nk_second.peak_GB: ru_maxrss in kB
    sys.modules["resource"] = types.SimpleNamespace(RUSAGE_SELF=0, getrusage=lambda who: types.SimpleNamespace(ru_maxrss=peak_bytes() / 1000))


def sharpen(bits, out, args):
    sys.argv = ["nk_point.py"] + args
    import nk_fixed as F
    import nk_point as P
    F.P, F.ONE, F.ULP, F.TINY = bits, F.fmpz(1) << bits, 2.0 ** -bits, F.arb(2) ** -bits; P.ctx.prec = bits + 16
    stored = P.Point.save

    def exact(x): return str(int((x.mid() * F.arb(2) ** bits).floor().unique_fmpz()))

    def save(s, name, D):
        stored(s, name, D)
        rows = [[j, i - s.Mc, exact(v.real), exact(v.imag)] for j, p in enumerate(s.Ya) for i, v in enumerate(p) if v != 0]
        json.dump(dict(S=bits, rho=str(s.fr), D=D, omega=exact(s.w), Y=rows), open(out, "w"))
    P.Point.save = save
    print(f"precision {bits} bits", flush=True)
    return P.main()


def read_source(path, S):
    """{(j, mu): (re, im)} and omega as exact rationals, the rho they are scaled by, from either center format"""
    o = json.load(open(path)); rows = {}
    if "S" in o:
        unit = Fraction(1, 2 ** o["S"])
        for j, m, a, b in o["Y"]: rows[j, m] = (int(a) * unit, int(b) * unit)
        w = int(o["omega"]) * unit
    else:
        from decimal import Decimal
        for v in o["Y"]:
            re, im = Fraction(v[2]), Fraction(v[3])
            if len(v) > 4: re, im = re + Fraction(v[4]), im + Fraction(v[5])
            rows[v[0], v[1]] = (re, im)
        w = Fraction(Decimal(o["omega"]))
    return rows, w, Fraction(o["rho"])


def volterra(ns, Yr, Yi, rho):
    """c on the box of Y from c_p = rho/(4 p) (Y^2 c)_(p-1), integers on the grid 2^-S, harmonics as fmpz_poly"""
    from flint import fmpz, fmpz_poly
    J, W = Yr.shape; M = (W - 1) // 2; S = ns.S
    Y = [(fmpz_poly([int(x) for x in Yr[j]]), fmpz_poly([int(x) for x in Yi[j]])) for j in range(J)]
    mul = lambda a, b: (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])
    Y2 = []
    for k in range(J):
        r, i = fmpz_poly([]), fmpz_poly([])
        for a in range(k + 1):
            x, y = mul(Y[a], Y[k - a]); r += x; i += y
        Y2.append((r, i))                                                   # harmonic mu at index mu + 2 M, scale 2^-2S
    zero = [0] * W; c = [(fmpz_poly([0] * M + [fmpz(1) << S]), fmpz_poly([]))]; out = [[list(zero), list(zero)]]
    out[0][0][M] = 1 << S
    for p in range(1, J):
        r, i = fmpz_poly([]), fmpz_poly([])
        for k in range(p):
            x, y = mul(Y2[k], c[p - 1 - k]); r += x; i += y                 # harmonic mu at index mu + 3 M, scale 2^-3S
        den = 4 * p * rho.denominator << 2 * S
        part = []
        for poly in (r, i):
            cf = poly.coeffs(); cf += [fmpz(0)] * (6 * M + 1 - len(cf))
            part.append([int((2 * v * rho.numerator + den) // (2 * den)) for v in cf[2 * M:4 * M + 1]])
        out.append(part); c.append((fmpz_poly(part[0]), fmpz_poly(part[1])))
    f = lambda k: np.array([[v for v in out[p][k]] for p in range(J)], dtype=object)
    cr, ci = f(0), f(1)
    odd = np.arange(-M, M + 1) % 2 != 0; cr[:, odd] = 0; ci[:, odd] = 0; ci[:, M] = 0
    cr[:, :M] = cr[:, M + 1:][:, ::-1]; ci[:, :M] = -ci[:, M + 1:][:, ::-1]                  # mu -> -mu, exactly
    return cr, ci


def fc_norm(cen):
    """sum |F_c| on the rows of the center's box, from the exact products"""
    e = cen.exact(); Fc = e["Fc"]; h = (Fc.shape[1] - 1) // 2
    return float(sum(abs(complex(float(z.real.mid()), float(z.imag.mid()))) for z in Fc[:cen.J, h - cen.M:h + cen.M + 1].ravel()))


def centre(src, out, rho, grid, mutate=None):
    import nk_second as ns
    ns.S = grid; ns.RHO = (rho.numerator, rho.denominator); t0 = time.time()
    rows, w, old = read_source(src, grid); q = rho / old; one = 2 ** grid
    J = max(j for j, _ in rows) + 1; M = max(abs(m) for _, m in rows); M += 1 - M % 2
    Yr, Yi = np.zeros((J, 2 * M + 1), dtype=object), np.zeros((J, 2 * M + 1), dtype=object)
    qj = [q ** j for j in range(J)]
    for (j, m), (re, im) in rows.items():
        if m > 0 and m % 2:
            a, b = round(re * qj[j] * one), round(im * qj[j] * one)
            Yr[j, M + m], Yi[j, M + m], Yr[j, M - m], Yi[j, M - m] = a, b, a, -b
    Yr[0, M + 1] = Yr[0, M - 1] = 0                                          # the time shift: Y(0,1) imaginary
    cr, ci = volterra(ns, Yr, Yi, rho)
    if mutate == "c": cr[3, M] += 1 << 40
    cen = ns.Centre((Yr, Yi), (cr, ci), round(w * one), *ns.RHO)
    res = fc_norm(cen); good = res < 2.0 ** (20 - grid)
    ns.save_centre(cen, out)
    print(f"centre: rho {rho}, J {J} rows, |mu| <= {M}, grid 2^-{grid}; |F_c| on the box {res:.3e} (limit {2.0 ** (20 - grid):.3e}) {'ok' if good else 'FAIL'}; "
          f"Delta {2 * np.pi / float(w):.15f}  ({time.time() - t0:.0f} s)", flush=True)
    return 0 if good else 1


def load(path):
    import nk_second as ns
    d = json.load(open(path)); ns.S = d["S"]; ns.RHO = tuple(d["rho"])
    return ns


def polish(src, out, blk, keep, steps):
    """one approximate inverse for all steps: A = the pair in KEEP, which `verify --keep=KEEP` or an earlier polish made"""
    ns = load(src); cen = ns.load_centre(src); S, M, J = ns.S, cen.M, cen.J; rho = Fraction(cen.rho_num, cen.rho_den)
    B = ns.Block(ns.Float(cen.rho_num / cen.rho_den, cen.floats()[2]), *cen.floats()[:2], *blk, 4.0); d = B.weights()
    C = ns.Coords(B)
    A = np.load(os.path.join(keep, "A.npy")); assert A.shape == (B.n, B.n), "KEEP holds another block"
    al = os.path.join(keep, "Al.npy"); Al = np.load(al) if os.path.exists(al) else np.zeros_like(A)
    inv = ns.RealInverse(A, Al, C)
    down = lambda x: int((x.mid() * 2 ** S).floor().unique_fmpz())
    for it in range(steps + 1):
        e = cen.exact(); FY = e["FY"]; h = (FY.shape[1] - 1) // 2
        Fw = e["Fw"].real
        r = ns.block_residual(B, e); mags = ns.upper(FY); jj = np.arange(mags.shape[0])[:, None]; mm = np.abs(np.arange(-h, h + 1))[None, :]
        inside = (jj <= B.JB) & (mm <= B.MB)
        print(f"  polish {it}: block |F| {np.abs(r).sum():.3e}, outer |F_Y| {float(mags[~inside].sum()):.3e}, |F_w| {abs(float(Fw.mid())):.1e}; "
              f"Delta {2 * np.pi / (cen.wi / 2 ** S):.15f}", flush=True)
        if it == steps: break
        dl = (inv @ (d * r)) / d
        Yr, Yi = [np.array(cen.Yi[k], dtype=object) for k in (0, 1)]; wi = cen.wi - int(round(Fraction(float(dl[-1].real)) * 2 ** S)); done = set()
        for k in range(B.nY):
            j, m = int(B.yj[k]), int(B.ym[k])
            if m > 0:
                done.add((j, m)); Yr[j, M + m] -= int(round(Fraction(float(dl[k].real)) * 2 ** S)); Yi[j, M + m] -= int(round(Fraction(float(dl[k].imag)) * 2 ** S))
        for j in range(min(J, FY.shape[0])):
            for m in range(1, min(M, h) + 1, 2):
                if (j, m) not in done:
                    Yr[j, M + m] -= down(FY[j, h + m].real); Yi[j, M + m] -= down(FY[j, h + m].imag)
        Yr[:, :M] = Yr[:, M + 1:][:, ::-1]; Yi[:, :M] = -Yi[:, M + 1:][:, ::-1]
        cr, ci = volterra(ns, Yr, Yi, rho)
        cen = ns.Centre((Yr, Yi), (cr, ci), wi, cen.rho_num, cen.rho_den)
        ns.save_centre(cen, out)
    return 0


def inverse(path, blk, kap, keep, show=True):
    """A from nk_second.py's own DF and residual; the steps are x = (I - R)^-1 R A while |R| > 1/2, then R A, R = I - A DF"""
    ns = load(path); cen = ns.load_centre(path); t0 = time.time()
    Yf, cf, wf = cen.floats(); B = ns.Block(ns.Float(cen.rho_num / cen.rho_den, wf), Yf, cf, *blk, kap[0])
    D = object.__new__(ns.BlockDD); D.b = types.SimpleNamespace(cen=cen, e=cen.exact(), B=B); D.C = ns.Coords(B); D.show, D.mut, D.t0 = show, None, t0
    D.tables(); D.assemble(cen.wi); D.say("DF formed")
    md = ns.md(); n = D.C.n; A = np.linalg.inv(D.Dh); Al = np.zeros_like(A); D.say("float64 inverse")
    for it in range(8):
        R, _, worst = D.residual_all(A, Al); D.say(f"step {it}: largest column of I - A DF {worst:.3e}")
        if worst < 1e-6: break
        X = R @ A
        if worst > 0.5:
            R *= -1; R[np.diag_indices(n)] += 1; X = np.linalg.solve(R, X)
        R = None
        for i0 in range(0, n, ns.ROWS):                                       # A + Al += X, renormalized, in place
            rows = slice(i0, i0 + ns.ROWS); hi, lo = md.two_sum(A[rows], X[rows])
            A[rows], Al[rows] = md.two_sum(hi, lo + Al[rows])
    os.makedirs(keep, exist_ok=True); np.save(os.path.join(keep, "A.npy"), A); np.save(os.path.join(keep, "Al.npy"), Al)
    cols = [D.C.norms(A[:, c], p) for _, c, p in D.blocks()]; v = np.concatenate(cols)[D.C.of]        # |A e_k| per complex column
    np.savez(os.path.join(keep, "v.npz"), v=v, yj=B.yj, ym=B.ym, cj=B.cj, cm=B.cm, n=B.n)          # second_forecast_361.py --vfile
    print(f"inverse: n {n}, |A| {v.max():.3e}, largest column of I - A DF {worst:.3e} {'ok' if worst < 1e-6 else 'FAIL'}  "
          f"({time.time() - t0:.0f} s, peak {ns.peak_GB():.2f} GB)", flush=True)
    return 0 if worst < 1e-6 else 1


def check_delta(record, mutate_delta=None):
    r = json.load(open(record))
    if "Delta_mid" not in r: print("Delta: no enclosure, the radii polynomial did not close"); return False
    gap = abs(r["Delta_mid"] - float(mutate_delta or DELTA)) + r["Delta_rad"]
    print(f"Delta = {r['Delta']}; distance from {mutate_delta or DELTA} at most {gap:.3e} (limit 1e-7): {'ok' if gap < 1e-7 else 'FAIL'}")
    return gap < 1e-7


def main():
    if sys.argv[1:2] == ["sharpen"]: return sharpen(int(sys.argv[2]), sys.argv[3], sys.argv[4:])
    p = argparse.ArgumentParser(); sub = p.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("centre"); c.add_argument("src"); c.add_argument("out"); c.add_argument("--rho", required=True)
    c.add_argument("--grid", type=int, default=192); c.add_argument("--mutate", default=None, choices=["c"])
    for name in ("verify", "block"):
        v = sub.add_parser(name); v.add_argument("path"); v.add_argument("--blk", required=True); v.add_argument("--kappa", default="5,4,16")
        v.add_argument("--Jw", type=int, default=130); v.add_argument("--Mw", type=int, default=1000); v.add_argument("--mutate", default=None)
        v.add_argument("--out", default=None)
        if name == "verify":
            v.add_argument("--probe", type=int, default=0); v.add_argument("--keep", default=None); v.add_argument("--delta", default=None)
    o = sub.add_parser("polish"); o.add_argument("src"); o.add_argument("out"); o.add_argument("--blk", required=True)
    o.add_argument("--keep", required=True); o.add_argument("--steps", type=int, default=6)
    i = sub.add_parser("inverse"); i.add_argument("path"); i.add_argument("--blk", required=True); i.add_argument("--keep", required=True)
    i.add_argument("--kappa", default="5,4,16")
    a = p.parse_args(); ints = lambda s: tuple(int(x) for x in s.split(",")); floats = lambda s: tuple(float(x) for x in s.split(","))
    if a.cmd == "centre": return centre(a.src, a.out, Fraction(a.rho), a.grid, a.mutate)
    if a.cmd == "polish": return polish(a.src, a.out, ints(a.blk), a.keep, a.steps)
    if a.cmd == "inverse": return inverse(a.path, ints(a.blk), floats(a.kappa), a.keep)
    ns = load(a.path)
    if a.cmd == "block": return 0 if ns.block_only(a.path, ints(a.blk), floats(a.kappa), a.Jw, a.Mw, a.mutate, a.out) else 1
    out = a.out or os.path.splitext(a.path)[0] + "_record.json"
    if os.path.exists(out): os.remove(out)
    ok = ns.verify(a.path, ints(a.blk), floats(a.kappa), a.Jw, a.Mw, a.mutate, a.probe, out, True, a.keep)
    near = check_delta(out, a.delta)
    print("CLOSES" if ok and near else "DOES NOT CLOSE", flush=True)
    return 0 if ok and near else 1


if __name__ == "__main__":
    sys.exit(main())
