"""Check of hpkernel.driver.resample_z's exact path against truth that shares no code with it.

    python resample_check.py [--only=p1a,p1b,p2,stored,bound,det] [--method=numpy] [--mutate=table|weight|topk|parity] [--bits=N]
                             [--Ms=8,16,32,96,128] [--out=F.json]

The bar is written in the raw-data repository (I1169-dh170/resample/BAR.md) before the first run. Per case, every output
entry is judged against the truth t, with b the block's largest |t|:
  above the floor (|t| >= 2^-80 b)   |new - t| <= 1/2 ulp(t): the stored f64 is a correct rounding of the truth
  below the floor                    |new| <= 2^-80 b
The error is an exact difference (mpmath, 400 bits); the maxima quoted are exact maxima over entries, not spreads or
enclosures. Units: ulp(t) = math.ulp(t), u_b = 2^-53 b.
cases:
  p1a     planted, by hand: even blocks of a few harmonics with dyadic coefficients whose samples are exact in f64 (cos of
          multiples of pi/3 and pi/2); the truth is the harmonic sum at the new nodes (mpmath cos, 100 digits)
  p1b     the interpolation property, exact for any input: the value at node c m of the new grid is the input at node m
          (M_new = c M_old); random dyadic blocks of both parities, bit for bit
  p2      random f64 blocks of widely different size against a direct evaluation of the formula (full-circle DFT from
          mpmath roots of unity, 60 digits, the weighted real sum), both parities
  stored  the stored D = 3.7 states (zh + zl as highm_check.solver_at forms it), all blocks and Delta, against the same
          direct evaluation; and the new path against numpy's on them (the size of the change). Each pair prints the sha256
          of the resampled state: every entry is a correct rounding of the truth, so the hash is the same on every platform
  bound   the integer bound: for every output entry of the stored states and of P2's blocks, the interval A / D +- E / D (E
          from the kernel's table error, one unit per table entry, and the exact sum of |input|) rounds to one f64 at both
          ends; the number of entries where it does not is reported, and must be 0 here
  det     the exact path twice, and with np.fft.rfft, np.exp, math.cos and math.sin replaced by functions that raise: the
          same bits, no raise; the numpy path under the same patch must raise
--method=numpy judges the old path (it must fail the bar). --mutate runs a control on the new path (table: entries of the
cosine table off at bit 48; weight: Nyquist weight 2; topk: top harmonic dropped; parity: the parities swapped): the
check must fail. --bits=N sets the table's fixed-point bits (default 256) to N: with N = 60 the integer bound is too wide to fix
the rounding of some entries, which the bound case must report (its control). Exit 0 when every bar holds, 1 otherwise.
"""
import hashlib
import json
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mpmath as mp  # noqa: E402
import hpkernel.driver as drv  # noqa: E402
from hpkernel.driver import load, resample_z, resample_z_numpy  # noqa: E402

STATES = os.path.join(HERE, "data", "lowD_states")
PARITY0 = ["odd", "even", "odd", "even"]  # the layout of a K = 0 state: the blocks of resample_z's parity list
FLOOR_BITS = 80
METHOD = "exact"


def opts_of(argv):
    opts = {}
    for a in argv:
        if a.startswith("--"):
            k, _, v = a[2:].partition("=")
            opts[k] = v if v else True
    return opts


def resample(state, M_old, M_new, K):
    return resample_z_numpy(state, M_old, M_new, K)[0] if METHOD == "numpy" else resample_z(state, M_old, M_new, K)[0]


def judge(label, new, truth, tally):
    """new: f64 values of one block; truth: mpf values. Appends to tally and returns the entries' number of failures"""
    with mp.workprec(400):
        tmax = max(abs(t) for t in truth)
        floor, ub = mp.ldexp(tmax, -FLOOR_BITS), mp.ldexp(tmax, -53)
        bad = above = below = notrn = 0
        r_max = u_max = mp.mpf(0)
        for x, t in zip(new, truth):
            e = abs(mp.mpf(float(x)) - t)
            if abs(t) >= floor:
                above += 1
                r = e / mp.mpf(math.ulp(float(t)))
                r_max = max(r_max, r)
                bad += r > 0.5
                notrn += float(x) != float(t)
            else:
                below += 1
                bad += abs(mp.mpf(float(x))) > floor
            u_max = max(u_max, e / ub if ub else mp.mpf(0))
        tally.append(dict(case=label, n=len(new), above=above, below=below, bad=int(bad), not_rn=notrn,
                          max_ulp=float(r_max), max_ub=float(u_max)))
    return int(bad)


def dyadic(rng, n, scale_bits=30):
    """n f64 values, integer / 2^20 times 10^U(-3, 3) rounded to scale_bits bits: exact dyadic rationals of both signs"""
    v = rng.integers(-2**20, 2**20, n) / 2.0**20 * 10.0 ** rng.uniform(-3, 3, n)
    return np.array([math.ldexp(round(math.ldexp(x, scale_bits - math.frexp(x)[1])), math.frexp(x)[1] - scale_bits) for x in v])


def wide(rng, n):
    return rng.standard_normal(n) * 10.0 ** rng.uniform(-3, 3, n)


# ------------------------------------------------------------------ truth
COS_PI = {Fraction(0): Fraction(1), Fraction(1, 3): Fraction(1, 2), Fraction(1, 2): Fraction(0), Fraction(2, 3): Fraction(-1, 2),
          Fraction(1): Fraction(-1), Fraction(4, 3): Fraction(-1, 2), Fraction(3, 2): Fraction(0), Fraction(5, 3): Fraction(1, 2)}
PLANTED = {48: {0: Fraction(3, 8), 16: Fraction(-5, 16), 24: Fraction(7, 32), 32: Fraction(-9, 64), 48: Fraction(11, 128)},
           80: {0: Fraction(3, 8), 40: Fraction(-5, 16), 80: Fraction(7, 32)}}


def planted_block(M_old, coeffs):
    """the exact f64 samples of sum a_k cos(k tau) at tau = pi m / M_old (every cos(pi k m / M_old) is 0, +-1/2 or +-1)"""
    f = []
    for m in range(M_old):
        v = sum(a * COS_PI[Fraction(k * m, M_old) % 2] for k, a in coeffs.items())
        assert Fraction(float(v)) == v
        f.append(float(v))
    return np.array(f)


def planted_truth(M_old, M_new, coeffs):
    with mp.workprec(400):
        return [sum(mp.mpf(a.numerator) / a.denominator * mp.cos(k * n * mp.pi / M_new) for k, a in coeffs.items()
                    if k <= min(M_old, M_new)) for n in range(M_new)]


def direct(f, M_old, M_new, odd, dps=60):
    """the interpolation of the f64 samples f by the formula itself (full circle, DFT coefficients, weighted real sum), by
    complex roots of unity from mpmath: nothing of the integer kernel, the folding or the table"""
    with mp.workdps(dps):
        full = [mp.mpf(float(v)) for v in f]
        full = full + ([-v for v in full] if odd else list(full))
        ra = [mp.expjpi(-mp.mpf(j) / M_old) for j in range(2 * M_old)]
        rb = [mp.expjpi(mp.mpf(j) / M_new) for j in range(2 * M_new)]
        kmax = M_new if M_new < M_old else M_old
        c = [sum(full[m] * ra[(k * m) % (2 * M_old)] for m in range(2 * M_old)) / (2 * M_old) for k in range(kmax + 1)]
        w = [1 if k in (0, M_old) else 2 for k in range(kmax + 1)]
        return [sum(w[k] * (c[k] * rb[(k * n) % (2 * M_new)]).real for k in range(kmax + 1)) for n in range(M_new)]


def blocks_of(zn, M, parity):
    return [(zn[j * M:(j + 1) * M], parity[j] == "odd") for j in range(len(parity))]


# ------------------------------------------------------------------ cases
def case_p1a(tally):
    bad = 0
    rng = np.random.default_rng(1)
    for M_old, news in ((48, (8, 16, 32, 48, 64, 96, 128)), (80, (48, 80, 96, 128))):
        co = PLANTED[M_old]
        co2 = {k: -Fraction(7, 16) * a for k, a in co.items()}
        z = np.concatenate([dyadic(rng, M_old), planted_block(M_old, co), dyadic(rng, M_old), planted_block(M_old, co2), [0.375]])
        for M_new in news:
            zn = resample(z, M_old, M_new, 0)
            for (blk, odd), cf in zip(blocks_of(zn, M_new, PARITY0), (None, co, None, co2)):
                if cf is not None:
                    bad += judge(f"p1a {M_old}->{M_new}", blk, planted_truth(M_old, M_new, cf), tally)
            if zn[-1] != 0.375:
                bad += 1
                print(f"  p1a {M_old}->{M_new}: Delta not carried")
    return bad


def case_p1b(tally):
    bad = 0
    for M_old in (48, 80):
        for seed in (1, 2, 3):
            z = np.concatenate([dyadic(np.random.default_rng(seed * 10 + j), M_old) for j in range(4)] + [[0.375]])
            for c in (1, 2, 3):
                zn = resample(z, M_old, c * M_old, 0)
                nbad = 0
                for j, ((new, odd), (old, _)) in enumerate(zip(blocks_of(zn, c * M_old, PARITY0), blocks_of(z, M_old, PARITY0))):
                    nbad += int((new[::c] != old).sum())
                tally.append(dict(case=f"p1b {M_old}->{c * M_old} seed {seed}", n=4 * M_old, bad=nbad))
                bad += nbad
    return bad


def case_p2(tally):
    bad = 0
    for M_old, news in ((48, (8, 32, 48, 96, 128)), (80, (48, 96, 128, 160))):
        for seed in (1, 2, 3):
            z = np.concatenate([wide(np.random.default_rng(seed * 10 + j), M_old) for j in range(4)] + [[0.375]])
            for M_new in news:
                zn = resample(z, M_old, M_new, 0)
                for (blk, odd), (src, _) in zip(blocks_of(zn, M_new, PARITY0), blocks_of(z, M_old, PARITY0)):
                    bad += judge(f"p2 {M_old}->{M_new} seed {seed} {'odd' if odd else 'even'}", blk, direct(src, M_old, M_new, odd), tally)
    return bad


def case_stored(tally, Ms, sizes):
    bad = 0
    for M_old, news in ((48, [M for M in Ms if M < 64]), (80, [M for M in Ms if M > 80])):
        zh, zl, m = load(os.path.join(STATES, f"lowDv_D3.7000_M{M_old}.npz"))
        K = len(m["nodes"])
        z = zh + zl
        parity = ["odd", "even"] + ["odd", "odd", "even", "even"] * K + ["odd", "even"]
        for M_new in news:
            t0 = time.time()
            zn = resample(z, M_old, M_new, K)
            t1 = time.time()
            other = resample_z_numpy(z, M_old, M_new, K)[0] if METHOD == "exact" else resample_z(z, M_old, M_new, K)[0]
            tl = []
            for (blk, odd), (src, _) in zip(blocks_of(zn, M_new, parity), blocks_of(z, M_old, parity)):
                bad += judge(f"stored {M_old}->{M_new}", blk, direct(src, M_old, M_new, odd), tl)
            bad += int(zn[-1] != z[-1])
            tally.append(dict(case=f"stored {M_old}->{M_new}", n=sum(t["n"] for t in tl), above=sum(t["above"] for t in tl),
                              below=sum(t["below"] for t in tl), bad=sum(t["bad"] for t in tl), not_rn=sum(t["not_rn"] for t in tl),
                              max_ulp=max(t["max_ulp"] for t in tl), max_ub=max(t["max_ub"] for t in tl), seconds=t1 - t0,
                              sha=hashlib.sha256(np.ascontiguousarray(zn).tobytes()).hexdigest()[:16]))
            # the size of the change: this path against the other, exact differences, in ulp of this path's value and in
            # u_b of its block
            with mp.workprec(400):
                d_ulp, d_ub, nd, ds = mp.mpf(0), mp.mpf(0), 0, []
                for j in range(len(parity)):
                    a, b = zn[j * M_new:(j + 1) * M_new], other[j * M_new:(j + 1) * M_new]
                    ub = mp.ldexp(mp.mpf(float(np.abs(a).max())), -53)
                    for x, y in zip(a, b):
                        if x != y:
                            e = abs(mp.mpf(float(x)) - mp.mpf(float(y)))
                            nd += 1
                            ds.append(float(e / mp.mpf(math.ulp(float(x)))))
                            d_ulp = max(d_ulp, e / mp.mpf(math.ulp(float(x))))
                            d_ub = max(d_ub, e / ub)
                sizes.append(dict(pair=f"{M_old}->{M_new}", n=len(zn), differ=nd, max_ulp=float(d_ulp), median_ulp=float(np.median(ds)) if ds else 0.0,
                                  max_ub=float(d_ub)))
    return bad


def case_bound(tally):
    """entries whose rounding the integer bound does not fix: RN((A - E) / D) != RN((A + E) / D)"""
    bad = n = 0
    blocks = []
    for M_old, news in ((48, (8, 16, 32, 96, 128)), (80, (48, 96, 128))):
        zh, zl, m = load(os.path.join(STATES, f"lowDv_D3.7000_M{M_old}.npz"))
        K = len(m["nodes"])
        z = zh + zl
        parity = ["odd", "even"] + ["odd", "odd", "even", "even"] * K + ["odd", "even"]
        for M_new in news:
            blocks += [(src, M_old, M_new, odd) for (src, odd) in blocks_of(z, M_old, parity)]
    for seed in (1, 2, 3):
        z = np.concatenate([wide(np.random.default_rng(seed * 10 + j), 48) for j in range(4)])
        blocks += [(z[j * 48:(j + 1) * 48], 48, M_new, odd) for j, odd in ((0, True), (1, False)) for M_new in (8, 32, 96)]
    for src, M_old, M_new, odd in blocks:
        A, D, E = drv._resample_sums(src, M_old, M_new, odd)
        n += len(A)
        bad += sum((a - E) / D != (a + E) / D for a in A)
    tally.append(dict(case="bound", n=n, bad=int(bad)))
    return int(bad)


def case_det():
    zh, zl, m = load(os.path.join(STATES, "lowDv_D3.7000_M48.npz"))
    K = len(m["nodes"])
    z = zh + zl
    a = resample_z(z, 48, 32, K)[0]
    b = resample_z(z, 48, 32, K)[0]
    drv._resample_kernel.cache_clear()  # the patched call must build the table, not read the cached one
    saved = (np.fft.rfft, np.exp, math.cos, math.sin)

    def boom(*args, **kw):
        raise RuntimeError("called")

    np.fft.rfft, np.exp, math.cos, math.sin = boom, boom, boom, boom
    try:
        try:
            c = resample_z(z, 48, 32, K)[0]
            exact_ok = True
        except RuntimeError:
            c, exact_ok = None, False
        try:
            resample_z_numpy(z, 48, 32, K)
            numpy_raises = False
        except RuntimeError:
            numpy_raises = True
    finally:
        np.fft.rfft, np.exp, math.cos, math.sin = saved
    same = bool(exact_ok and (a == b).all() and (a == c).all())
    print(f"  det: twice the same {bool((a == b).all())}; with rfft, exp, cos, sin patched to raise: exact path runs {exact_ok} and "
          f"gives the same bits {same}; numpy path raises {numpy_raises}")
    return int(not (same and numpy_raises))


def main():
    global METHOD
    opts = opts_of(sys.argv[1:])
    METHOD = opts.get("method", "exact")
    if METHOD not in ("exact", "numpy"):
        sys.exit(f"resample_check: --method must be exact or numpy, not {METHOD!r}")
    mut = {"table": 1, "weight": 2, "topk": 3, "parity": 4}[opts["mutate"]] if "mutate" in opts else 0
    drv._RS_MUT = mut
    if "bits" in opts:
        drv._RS_BITS = int(opts["bits"])
    names = ("p1a", "p1b", "p2", "stored", "bound", "det")
    only = set(str(opts.get("only", ",".join(names))).split(","))
    if only - set(names):
        sys.exit(f"resample_check: --only names unknown cases {sorted(only - set(names))}, the cases are {','.join(names)}")
    Ms = [int(v) for v in str(opts.get("Ms", "8,16,32,96,128")).split(",")]
    print(f"resample_check: method {METHOD}, mutation {opts.get('mutate', 'none')}, cases {sorted(only)}", flush=True)
    tally, sizes, res = [], [], {}
    t0 = time.time()
    for name, fn in (("p1a", lambda: case_p1a(tally)), ("p1b", lambda: case_p1b(tally)), ("p2", lambda: case_p2(tally)),
                     ("stored", lambda: case_stored(tally, Ms, sizes)), ("bound", lambda: case_bound(tally)), ("det", case_det)):
        if name in only:
            n0 = len(tally)
            res[name] = fn()
            rows = tally[n0:]
            print(f"{name}: {res[name]} failing entries in {sum(r['n'] for r in rows)} judged, {time.time() - t0:.0f} s elapsed", flush=True)
            for r in rows:
                if "above" in r:
                    print(f"    {r['case']:34s} n {r['n']:5d} above {r['above']:5d} below {r['below']:4d} bad {r['bad']:4d} not correctly rounded "
                          f"{r['not_rn']:5d} max {r['max_ulp']:.3g} ulp, {r['max_ub']:.3g} u_b" + (f", {r['seconds']:.2f} s, sha256 {r['sha']}" if "seconds" in r else ""))
                elif r["bad"] or r["case"] == "bound":
                    what = "not fixed by the bound" if r["case"] == "bound" else "differ from the input"
                    print(f"    {r['case']:34s} {r['bad']} of {r['n']} entries {what}")
    for s in sizes:
        print(f"  size {'new' if METHOD == 'exact' else 'numpy'} against {'numpy' if METHOD == 'exact' else 'new'}, {s['pair']}: {s['differ']} of {s['n']} "
              f"entries differ, max {s['max_ulp']:.4g} ulp, median {s['median_ulp']:.3g} ulp, max {s['max_ub']:.4g} u_b")
    bad = sum(res.values())
    if "out" in opts:
        json.dump(dict(method=METHOD, mutate=opts.get("mutate"), results=res, tally=tally, sizes=sizes), open(opts["out"], "w"), indent=1)
    print("PASS: every bar holds" if not bad else f"FAIL: {bad} failing entries or checks")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
