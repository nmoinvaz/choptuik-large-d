#!/usr/bin/env python3
"""third_361_run.py: the third echoing solution at D = infinity through nk_point.py and nk_second.py --dd (proof/A_all_third.md).
Both programs run unchanged; this driver sets their precision, keeps every bit of the center, and gives nk_second.py's
peak-memory report a source on Windows, which has no `resource` module.

  third_361_run.py sharpen BITS OUT.exact.json NK_POINT_ARGS... [--series=1e-55]
      nk_point.py NK_POINT_ARGS with fields at BITS bits; its `--centre=1 --save=FILE.json` also writes OUT.exact.json,
      the center as integers on the 2^-BITS grid.  nk_point.py cuts the series for c at a tail of 1e-38, whatever BITS,
      which holds the certificate's Y0 near 1e-38 |A|; --series moves that cut
  third_361_run.py centre SRC OUT.json --rho=1/56 [--grid=192] [--mutate=c]
      SRC: an exact center of `sharpen` or a center .json of nk_point.py.  nk_second.py's center at rho: Y rescaled, and c
      solved power by power from c = 1 + C(Y^2 c)/4 in integers.  Exit 1 when |F_c| on the box is above 2^(20-grid);
      --mutate=c moves one coefficient of c by 2^(40-grid) and must exit 1
  third_361_run.py verify CENTRE.json --blk=J,M,N [--kappa=5,4,16] [--Jw=130] [--Mw=1000] [--keep=DIR] [--out=R.json]
                         [--probe=N] [--delta=D] [--mutate=NAME]
      nk_second.py verify --dd, then Delta against D (default 1.385298615, within 1e-7).  Exit 0 when the certificate
      closes and Delta is in range.  The two controls read the inverse in DIR and must exit 1: --mutate=shift forms Y0
      from the residual at omega + 1e-6, --mutate=inverse takes 2.1 A unrefined.  Other names go to nk_second.py, which
      drops DIR for them
  third_361_run.py inverse CENTRE.json --blk=J,M,N --keep=DIR [--kappa=5,4,16] [--mutate=norefine]
      the block's approximate inverse as a pair of float64 matrices, A.npy and Al.npy in DIR, which `verify --keep=DIR` reads.
      nk_second.py rounds its first refinement step to one float64 matrix, which leaves |I - A DF| near 1e-16 |A| |DF|, and
      gives up when that step does not halve it (at |A| near 1e18).  Here every step is kept as a pair.  Exit 1 above 1e-6;
      --mutate=norefine stops at the float64 inverse, saves nothing and must exit 1.  DF, A, R and X are six matrices
      of n^2 doubles, and its peak is near 30 GB at n 21,115 (proof/A_all_third.md section 5)
  third_361_run.py solve [--n=3000] [--mutate=entry]
      `inverse`'s in-place solve against np.linalg.solve on a random system.  Exit 0 when the bits agree; --mutate=entry
      moves one entry of the matrix by a part in 1e10 and must exit 1
  third_361_run.py block CENTRE.json --blk=J,M,N [...]     nk_second.py block: the block class alone
  third_361_run.py close RECORD.json CENTRE.json [--out=R2.json] [--mutate=grid|Y0|probe|center]
      the last step of `verify` again, from a record's Z, Y0 and |A| and the center, in exact fractions, with radii down to
      1e-30.  Exit 0 when the radii polynomial closes.  A record without a passed probe, of a control or of another center
      is refused.  The records of the two controls must exit 1, and so must --mutate=grid (radii above 1e-20 only), Y0
      (Y0 times 30), probe (the record without its probe) and center (the record of another center)
  third_361_run.py delta R.json [--delta=D]
      `verify`'s test of Delta alone, on a record it wrote.  Exit 0 within 1e-7 of D, else 1"""
import argparse
import ctypes
import glob
import hashlib
import inspect
import json
import math
import os
import sys
import time
import types
from fractions import Fraction

import mpmath as mp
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
    tail = next((a[9:] for a in args if a.startswith("--series=")), None)
    if tail:
        src = inspect.getsource(P.cut_exponential); assert src.count("1e-38") == 3, "nk_point.cut_exponential has changed"
        exec(src.replace("1e-38", tail), P.__dict__); print(f"series for c taken to {tail}", flush=True)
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


def transpose_in_place(M, b=1024):
    for i in range(0, len(M), b):
        for j in range(i, len(M), b):
            upper = M[i:i + b, j:j + b].copy()
            M[i:i + b, j:j + b] = M[j:j + b, i:i + b].T
            M[j:j + b, i:i + b] = upper.T


def solve_in_place(M, B):
    """B <- M^-1 B for square C-ordered float64 M and B, destroying M: the dgesv of numpy's own OpenBLAS, which
    np.linalg.solve calls on copies of both.  Where numpy has no such library, np.linalg.solve itself"""
    found = glob.glob(os.path.join(os.path.dirname(np.__file__), "..", "numpy.libs", "*openblas64*"))
    if not found:
        print("  no OpenBLAS beside numpy: np.linalg.solve, three more matrices of memory", flush=True)
        B[...] = np.linalg.solve(M, B); return
    assert M.shape == B.shape and M.flags.c_contiguous and B.flags.c_contiguous and M.dtype == B.dtype == float
    transpose_in_place(M); transpose_in_place(B)                             # LAPACK reads columns
    n, info = ctypes.c_int64(len(M)), ctypes.c_int64(0); pivots = np.zeros(len(M), np.int64)
    data = lambda a: a.ctypes.data_as(ctypes.c_void_p)
    ctypes.CDLL(found[0]).scipy_dgesv_64_(ctypes.byref(n), ctypes.byref(n), data(M), ctypes.byref(n), data(pivots), data(B),
                                          ctypes.byref(n), ctypes.byref(info))
    assert info.value == 0, f"dgesv: info {info.value}"
    transpose_in_place(B)


def check_solve(n, mutate=None):
    rng = np.random.default_rng(3); M = rng.standard_normal((n, n)); B = rng.standard_normal((n, n))
    want = np.linalg.solve(M, B)
    if mutate == "entry": M[n // 2, n // 3] *= 1 + 1e-10
    solve_in_place(M, B)
    differ = int((want != B).sum())
    print(f"solve: n {n}, entries that differ from np.linalg.solve in any bit: {differ} {'ok' if not differ else 'FAIL'}", flush=True)
    return 0 if not differ else 1


def inverse(path, blk, kap, keep, mutate=None, show=True):
    """A from nk_second.py's own DF and residual; the steps are x = (I - R)^-1 R A while |R| > 1/2, then R A, R = I - A DF"""
    ns = load(path); cen = ns.load_centre(path); t0 = time.time()
    Yf, cf, wf = cen.floats(); B = ns.Block(ns.Float(cen.rho_num / cen.rho_den, wf), Yf, cf, *blk, kap[0])
    D = object.__new__(ns.BlockDD); D.b = types.SimpleNamespace(cen=cen, e=cen.exact(), B=B); D.C = ns.Coords(B); D.show, D.mut, D.t0 = show, None, t0
    D.tables(); D.assemble(cen.wi); D.say("DF formed")
    md = ns.md(); n = D.C.n; A = np.linalg.inv(D.Dh); Al = np.zeros_like(A); D.say("float64 inverse")
    for it in range(8):
        R, _, worst = D.residual_all(A, Al); D.say(f"step {it}: largest column of I - A DF {worst:.3e}")
        if worst < 1e-6 or mutate: break
        X = R @ A
        if worst > 0.5:
            R *= -1; R[np.diag_indices(n)] += 1; solve_in_place(R, X)
        R = None
        for i0 in range(0, n, ns.ROWS):                                       # A + Al += X, renormalized, in place
            rows = slice(i0, i0 + ns.ROWS); hi, lo = md.two_sum(A[rows], X[rows])
            A[rows], Al[rows] = md.two_sum(hi, lo + Al[rows])
        X = None                                                              # not held beside the next residual
    cols = [D.C.norms(A[:, c], p) for _, c, p in D.blocks()]; v = np.concatenate(cols)[D.C.of]        # |A e_k| per complex column
    if not mutate:
        os.makedirs(keep, exist_ok=True); np.save(os.path.join(keep, "A.npy"), A); np.save(os.path.join(keep, "Al.npy"), Al)
        np.savez(os.path.join(keep, "v.npz"), v=v, yj=B.yj, ym=B.ym, cj=B.cj, cm=B.cm, n=B.n)      # second_forecast_361.py --vfile
    print(f"inverse: n {n}, |A| {v.max():.3e}, largest column of I - A DF {worst:.3e} {'ok' if worst < 1e-6 else 'FAIL'}  "
          f"({time.time() - t0:.0f} s, peak {ns.peak_GB():.2f} GB)", flush=True)
    return 0 if worst < 1e-6 else 1


def check_delta(record, delta=None):
    r = json.load(open(record))
    if "Delta_mid" not in r: print("Delta: no enclosure, the radii polynomial did not close"); return False
    gap = abs(r["Delta_mid"] - float(delta or DELTA)) + r["Delta_rad"]
    print(f"Delta = {r['Delta']}; distance from {delta or DELTA} at most {gap:.3e} (limit 1e-7): {'ok' if gap < 1e-7 else 'FAIL'}")
    return gap < 1e-7


def close(record, path, out=None, mutate=None):
    """the last step of verify again, from a stored record's Z, Y0 and |A| and the center, in exact fractions: the radii polynomial of proof/A_all_second.md sections 3 and 6"""
    mp.mp.dps = 60; ns = load(path); rec = json.load(open(record)); cen = ns.load_centre(path); one = 2 ** ns.S
    def norm(F):
        t = 0
        for row in zip(*F):
            for x, y in zip(*row): v = int(x) ** 2 + int(y) ** 2; q = math.isqrt(v); t += q + (q * q < v)
        return Fraction(t, one)
    Yn, cn, w, rho = norm(cen.Yi), norm(cen.ci), Fraction(cen.wi, one), Fraction(*ns.RHO); ks = [Fraction(k) for k in rec["kappa"]]; k = min(ks)
    up = 1 + Fraction(1, 10 ** 12)
    Z, Y0, A = Fraction(rec["Z"]["Z"]) * up, Fraction(rec["Y0"]) * up * (30 if mutate == "Y0" else 1), max(Fraction(rec["Aop"]) * up, 1)
    sha = hashlib.sha256(open(path, "rb").read()).hexdigest(); of = "0" * 64 if mutate == "center" else rec.get("center_sha256")
    if mutate == "probe": rec.pop("probe_ok", None)
    no = [t for t, bad in ((f"the record of the control {rec.get('control')}", rec.get("control")), ("a check of the run failed or is missing", not (rec.get("probe_ok") is True and rec["dd"]["check_ok"])),
                           (f"the record is of center {str(of)[:8]}, not of {sha[:8]}", of not in (None, sha))) if bad]
    if of is None: print("the record names no center; it is taken to be of the file given")
    def K(r):
        g = 1 / (1 - r / w); a, b, a1, b1, a2, b2 = g, g / rho, g ** 2 / w, g ** 2 / (rho * w), 2 * g ** 3 / w ** 2, 2 * g ** 3 / (rho * w ** 2); Ym, cm = Yn + r, cn + r / k
        KY = 4 * a * b * cm / k + 2 * a * b * Ym / k ** 2 + 2 * (a1 * b + a * b1) * cm ** 2 + 4 * (a1 * b + a * b1) * cm * Ym / k + (a2 * b + 2 * a1 * b1 + a * b2) * cm ** 2 * Ym
        return KY + max(ks) * rho * (2 * cm + 4 * Ym / k) / 4
    grid = [Fraction(10.0 ** (-e / 40)) for e in (range(80, 800) if mutate == "grid" else range(80, 1200))]
    good = [r for r in grid if A * K(r) * (1 + Fraction(1, 10 ** 9)) * r * r - (1 - Z) * r + Y0 < 0] if Z < 1 else []
    print(f"Z {float(Z):.6f}  Y0 {float(Y0):.4e}  |A| {float(A):.4e}  K {float(K(Fraction(0))):.3f}")
    if not good: no.append("no radius")
    if no: print("DOES NOT CLOSE: " + "; ".join(no)); return 1
    lo, hi = min(good), max(good); D, Dl, Dh = (2 * mp.pi / mp.mpf(x.numerator) * x.denominator for x in (w, w + lo, w - lo)); D0 = mp.nstr(D, 28); rad = (max(D - Dl, Dh - D) + abs(D - mp.mpf(D0))) * (1 + mp.mpf(10) ** -9); up3 = mp.nstr(rad * mp.mpf("1.005"), 3)
    print(f"radii polynomial holds on [{float(lo):.4e}, {float(hi):.4e}]; Delta {D0} +- {up3}\nCLOSES")
    if out: json.dump({**rec, "ok": True, "ok_all": True, "center_sha256": sha, "rmin": float(lo), "rmax": float(hi), "Delta": f"[{D0} +/- {up3}]", "Delta_mid": float(D), "Delta_rad": float(mp.nstr(rad * (1 + mp.mpf(10) ** -2), 3)), "closed_by": "third_361_run.py close"}, open(out, "w"), indent=1)
    return 0


def control(ns, name, keep, path):
    """make the certificate of the kept inverse wrong in one place"""
    assert keep and os.path.exists(os.path.join(keep, "A.npy")), f"--mutate={name} needs the inverse of --keep"
    if name == "shift":
        cen = ns.load_centre(path); moved = ns.Centre(cen.Yi, cen.ci, cen.wi + int(round(1e-6 * 2.0 ** ns.S)), *ns.RHO)
        e, y0 = moved.exact(), ns.Bounds.y0

        def shifted(b):
            held = b.e; b.e = e
            try: return y0(b)
            finally: b.e = held
        ns.Bounds.y0 = shifted
    else:
        load_ = np.load; ns.REFINE_MAX = 1                                   # a read A is used as it is, and stays on disk
        np.load = lambda f, *a, **k: load_(f, *a, **k) * 2.1 if os.path.basename(str(f)) in ("A.npy", "Al.npy") else load_(f, *a, **k)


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
    i = sub.add_parser("inverse"); i.add_argument("path"); i.add_argument("--blk", required=True); i.add_argument("--keep", required=True)
    i.add_argument("--kappa", default="5,4,16"); i.add_argument("--mutate", default=None, choices=["norefine"])
    q = sub.add_parser("solve"); q.add_argument("--n", type=int, default=3000); q.add_argument("--mutate", default=None, choices=["entry"])
    t = sub.add_parser("delta"); t.add_argument("record"); t.add_argument("--delta", default=None)
    r = sub.add_parser("close"); r.add_argument("record"); r.add_argument("path"); r.add_argument("--out", default=None); r.add_argument("--mutate", default=None, choices=["grid", "Y0", "probe", "center"])
    a = p.parse_args(); ints = lambda s: tuple(int(x) for x in s.split(",")); floats = lambda s: tuple(float(x) for x in s.split(","))
    if a.cmd == "solve": return check_solve(a.n, a.mutate)
    if a.cmd == "close": return close(a.record, a.path, a.out, a.mutate)
    if a.cmd == "delta": return 0 if check_delta(a.record, a.delta) else 1
    if a.cmd == "centre": return centre(a.src, a.out, Fraction(a.rho), a.grid, a.mutate)
    if a.cmd == "inverse": return inverse(a.path, ints(a.blk), floats(a.kappa), a.keep, a.mutate)
    ns = load(a.path)
    if a.cmd == "block": return 0 if ns.block_only(a.path, ints(a.blk), floats(a.kappa), a.Jw, a.Mw, a.mutate, a.out) else 1
    out = a.out or os.path.splitext(a.path)[0] + "_record" + (f"_{a.mutate}" if a.mutate else "") + ".json"
    if os.path.exists(out): os.remove(out)
    mutate = a.mutate
    if mutate in ("shift", "inverse"): control(ns, mutate, a.keep, a.path); mutate = None
    ok = ns.verify(a.path, ints(a.blk), floats(a.kappa), a.Jw, a.Mw, mutate, a.probe, out, True, a.keep)
    if os.path.exists(out):
        r = json.load(open(out)); r["center_sha256"] = hashlib.sha256(open(a.path, "rb").read()).hexdigest()
        if a.mutate: r["control"] = a.mutate
        json.dump(r, open(out, "w"), indent=1)
    near = check_delta(out, a.delta)
    print("CLOSES" if ok and near else "DOES NOT CLOSE", flush=True)
    return 0 if ok and near else 1


if __name__ == "__main__":
    sys.exit(main())
