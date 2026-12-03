#!/usr/bin/env python3
"""The octo-double mode matrix at a complex rate (Solver.mode_matrix_o) and its LU (Solver.mode_solve_o) on a stored
state, against the double-double build (Solver.mode_matrix) and against itself (#1157, for #542's Beyn residues):

    python3 hp/mode_o_check.py STATE OUTDIR [--kf 23] [--threads 15] [--lam 0] [--es=-100,-99,-98] [--only NAME]

Each check has its control, and the script exits 1 when a check fails or a control passes:

  agree  At the real rate lam the real part of mode_matrix_o, rounded to double-double, against mode_matrix: max |dM| /
         max |M| at most 1e-18, the double-double build's own noise (#542: 1.4e-19 relative on its largest entry), and
         the imaginary part zero. Control: JAC_MUT_TANGENT_ORDER (the two tangents read in reverse order) must move the
         gap above 1e-3.
  curve  The second difference S(lam + h) + S(lam - h) - 2 S(lam) along the real axis in octo-double at h = 2^e, e in
         --es: its Frobenius norm grows by 4 per doubling of h (ratios within 1e-6 of 4), so the build's noise is below
         h^2 S'' at the smallest h. Control: the same second differences of the double-double build, whose noise (#542:
         2.3e-20 per matrix) is far above h^2 S'' there, must miss 4 by more than 1e-6 in a ratio.
  solve  x = M(lam_c)^-1 b by mode_solve_o at lam_c = lam + 0.25 i, b a vector of f64 values: max |M x - b| / max |b| at
         most 1e-90, formed in 600-bit arithmetic (mpmath) from the octo-double parts: about 3 times octo-double's unit
         roundoff (about 1.5e-126) times max |M| max |x| / max |b| (2.5e35 at 0.25 i on the D 55 state: max |M| 2.3e8,
         max |x| 3.7e27, max |b| 3.4); the LU leaves 8e-104 there. Control: x from the LU of the matrix built with
         JAC_MUT_TANGENT_ORDER must leave more than 1e-6. The backward error max |M x - b| / (max |M| max |x| n) is
         logged but tests nothing: x is dominated by directions that M nearly annihilates (max |x| 3.7e27 for max |b|
         3.4 at 0.25 i on the D 55 state), so a wrong x of the same kind, from the LU at the conjugate rate or with the
         tangents swapped, leaves a backward error near 1e-15.

Every sum of parts is exact (math.fsum), and every build's seconds are logged: the cost of the Beyn residues follows
from them. The record goes to OUTDIR/mode_o_check.json (mode_o_check_NAME.json with --only); OUTDIR is a task folder
of the raw-data repository (hp/raw_out.py; --allow_unraw for scratch).
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from raw_out import require_raw  # noqa: E402

# model.rs: JAC_MUT_TANGENT_ORDER, the tangents read in reverse order (multishoot's Control::TangentOrder)
JAC_MUT_TANGENT_ORDER = 25


def log(*a):
    print(time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()), *a, flush=True)


_BUILT = {}


def dd_sum(a, b):
    """a + b as a normalized double-double pair (Knuth's two-sum): lam + h with lam = 0 is (h, 0), not (0, h)"""
    s = a + b
    bb = s - a
    return s, (a - (s - bb)) + (b - bb)


def build_o(s, z8, lr, li, mutate=0, rec=None, what=""):
    """mode_matrix_o at lr + i li (double-double pairs): (re parts, im parts) as (8, n, n) arrays, timed; each rate and
    mutation built once"""
    key = (tuple(lr), tuple(li), mutate)
    if key in _BUILT:
        return _BUILT[key]
    t = time.time()
    re, im = s.mode_matrix_o(z8, lr, li, mutate)
    dt = time.time() - t
    log(f"  octo build {what} at {lr} + i {li}: {dt:.1f} s")
    if rec is not None:
        rec.setdefault("builds_o", []).append(dict(what=what, lr=lr, li=li, mutate=mutate, seconds=dt))
    _BUILT[key] = np.array([np.asarray(p) for p in re]), np.array([np.asarray(p) for p in im])
    return _BUILT[key]


def build_d(s, zh, zl, lr, rec=None, what=""):
    """mode_matrix in double-double at the real rate lr (a pair): (hi, lo) as a (2, n, n) array, timed; each rate built
    once"""
    if tuple(lr) in _BUILT:
        return _BUILT[tuple(lr)]
    t = time.time()
    h, l = s.mode_matrix(zh, zl, lr[0], lr[1])
    dt = time.time() - t
    log(f"  double-double build {what} at {lr}: {dt:.1f} s")
    if rec is not None:
        rec.setdefault("builds_d", []).append(dict(what=what, lr=lr, seconds=dt))
    _BUILT[tuple(lr)] = np.array([np.asarray(h), np.asarray(l)])
    return _BUILT[tuple(lr)]


def nonzero(*mats):
    """the flat indices of the entries that are nonzero in any part of any matrix"""
    m = np.zeros(mats[0][0].size, dtype=bool)
    for a in mats:
        for p in a:
            m |= p.ravel() != 0.0
    return np.flatnonzero(m)


def exact_sums(terms, idx):
    """at each flat index of idx, fsum over (weight, parts array) of weight times every part: exact, rounded once"""
    flat = [(w, a.reshape(a.shape[0], -1)) for w, a in terms]
    return np.array([math.fsum(w * float(p[k]) for w, a in flat for p in a) for k in idx])


def check_agree(s, z8, zh, zl, lam, rec):
    """(gap, im max, control gap): the octo-double real part against double-double at the real rate lam"""
    lr = (lam, 0.0)
    d = build_d(s, zh, zl, lr, rec, "agree")
    o_re, o_im = build_o(s, z8, lr, (0.0, 0.0), 0, rec, "agree")
    c_re, c_im = build_o(s, z8, lr, (0.0, 0.0), JAC_MUT_TANGENT_ORDER, rec, "agree control")
    idx = nonzero(d, o_re, c_re)
    big = np.abs(exact_sums([(1.0, d)], idx)).max()
    gap = np.abs(exact_sums([(1.0, o_re), (-1.0, d)], idx)).max() / big
    im_max = float(np.abs(o_im).max())
    gap_c = np.abs(exact_sums([(1.0, c_re), (-1.0, d)], idx)).max() / big
    return gap, im_max, gap_c


def second_differences(build, lam, es):
    """Frobenius norms of S(lam + h) + S(lam - h) - 2 S(lam), h = 2^e, from build(d) -> list of part arrays (every
    part of the real and the imaginary matrix), the sums exact"""
    c = build(0.0)
    out = []
    for e in es:
        h = 2.0 ** e
        p, m = build(h), build(-h)
        f2 = 0.0
        for a, b, cc in zip(p, m, c):
            idx = nonzero(a, b, cc)
            v = exact_sums([(1.0, a), (1.0, b), (-2.0, cc)], idx)
            f2 += float(np.sum(v * v))
        out.append(math.sqrt(f2))
    return out


def check_curve(s, z8, zh, zl, lam, es, rec):
    """(octo norms, octo ratios, double-double norms, double-double ratios)"""
    def octo(d):
        re, im = build_o(s, z8, dd_sum(lam, d), (0.0, 0.0), 0, rec, "curve")
        return [re, im]

    def dd(d):
        return [build_d(s, zh, zl, dd_sum(lam, d), rec, "curve control")]

    fo = second_differences(octo, lam, es)
    fd = second_differences(dd, lam, es)
    ratio = lambda f: [f[i + 1] / f[i] if f[i] else float("nan") for i in range(len(f) - 1)]
    return fo, ratio(fo), fd, ratio(fd)


def check_solve(s, z8, lam, rec):
    """(residual, control residual, pivots), the residuals max |M x - b| / max |b|: x = M^-1 b by the octo-double LU,
    the residual in 600-bit arithmetic"""
    import mpmath as mp
    mp.mp.prec = 600
    lc = 0.25
    re, im = build_o(s, z8, (lam, 0.0), (lc, 0.0), 0, rec, "solve")
    n = re.shape[1]
    rng = np.random.default_rng(1157)
    b = rng.standard_normal(2 * n)
    bparts = [b] + [np.zeros(2 * n)] * 7
    xs = []
    for mutate in (0, JAC_MUT_TANGENT_ORDER):
        t = time.time()
        x8, pmin, pmax = s.mode_solve_o(z8, (lam, 0.0), (lc, 0.0), [bparts], mutate)
        dt = time.time() - t
        xs.append([mp.fsum(mp.mpf(float(p[i])) for p in x8[0]) for i in range(2 * n)])
        xr, xi = max(abs(v) for v in xs[-1][:n]), max(abs(v) for v in xs[-1][n:])
        log(f"  octo build, LU and solve at {lam} + i {lc}, mutate {mutate}: {dt:.1f} s, |u_kk| in [{pmin:.3e}, "
            f"{pmax:.3e}], max |Re x| {float(xr):.3e}, max |Im x| {float(xi):.3e}")
        rec.setdefault("lu", []).append(dict(li=lc, mutate=mutate, seconds=dt, pmin=pmin, pmax=pmax,
                                             re_x=float(xr), im_x=float(xi)))
        if mutate == 0:
            piv = (pmin, pmax)
    t = time.time()
    mpart = lambda a, i, j: mp.fsum(mp.mpf(float(a[q][i, j])) for q in range(8))
    worst, mmax = [mp.mpf(0)] * 2, mp.mpf(0)
    for i in range(n):
        r = [[-mp.mpf(float(b[i])), -mp.mpf(float(b[i + n]))] for _ in xs]
        for j in np.flatnonzero((re[0][i] != 0) | (im[0][i] != 0)):
            ar, ai = mpart(re, i, j), mpart(im, i, j)
            mmax = max(mmax, abs(ar), abs(ai))
            for rk, x in zip(r, xs):
                rk[0] += ar * x[j] - ai * x[j + n]
                rk[1] += ai * x[j] + ar * x[j + n]
        worst = [max(w, abs(rk[0]), abs(rk[1])) for w, rk in zip(worst, r)]
    bmax = float(np.abs(b).max())
    back = [float(w / (mmax * max(abs(v) for v in x) * n)) for w, x in zip(worst, xs)]
    log(f"  600-bit residuals: {time.time() - t:.1f} s; max |M| {float(mmax):.3e}, max |b| {bmax:.3e}, backward errors "
        f"{back[0]:.3e} and, with the tangents swapped, {back[1]:.3e}")
    rec["solve_scales"] = dict(m_max=float(mmax), b_max=bmax, backward=back)
    out = [float(w) / bmax for w in worst]
    return out[0], out[1], piv


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("state")
    ap.add_argument("outdir")
    ap.add_argument("--kf", type=int, default=23)
    ap.add_argument("--threads", type=int, default=15)
    ap.add_argument("--lam", type=float, default=0.0)
    ap.add_argument("--es", default="-100,-99,-98")
    ap.add_argument("--only", choices=["agree", "curve", "solve"])
    ap.add_argument("--allow_unraw", action="store_true", help="write outside the raw-data repository (scratch)")
    a = ap.parse_args()
    out = os.path.join(a.outdir, f"mode_o_check{'_' + a.only if a.only else ''}.json")
    require_raw(out, allow=a.allow_unraw)
    from hpkernel.driver import load
    from modecount_common import build_solver, resid
    zh, zl, meta = load(a.state)
    M = meta["M"]
    s = build_solver(meta, zh, zl, M, a.kf, a.threads)
    F = resid(s, zh, zl)
    log(f"state {os.path.basename(a.state)}: D {meta['D']}, M {M}, nodes {len(meta['nodes'])}, L {len(zh)}, |F| {F:.2e}")
    zh, zl = np.ascontiguousarray(zh), np.ascontiguousarray(zl)
    z8 = [zh, zl] + [np.zeros_like(zh)] * 6
    rec = dict(state=a.state, D=meta["D"], M=M, kf=a.kf, lam=a.lam, F=F, threads=a.threads)
    ok = True
    if a.only in (None, "agree"):
        gap, im_max, gap_c = check_agree(s, z8, zh, zl, a.lam, rec)
        p, c = gap <= 1e-18 and im_max == 0.0, gap_c > 1e-3
        log(f"agree: octo against double-double {gap:.3e}, max |Im| {im_max:.1e}: {'pass' if p else 'FAIL'}; "
            f"control (tangents swapped) {gap_c:.3e}: {'fires' if c else 'DOES NOT FIRE'}")
        rec["agree"] = dict(gap=gap, im_max=im_max, control=gap_c, passed=p, control_fired=c)
        ok &= p and c
    if a.only in (None, "curve"):
        es = [int(e) for e in a.es.split(",")]
        fo, ro, fd, rd = check_curve(s, z8, zh, zl, a.lam, es, rec)
        p = all(abs(r - 4) <= 1e-6 for r in ro)
        c = any(not abs(r - 4) <= 1e-6 for r in rd)
        log(f"curve: octo second differences {', '.join(f'{f:.4e}' for f in fo)}, ratios "
            f"{', '.join(f'{r:.10f}' for r in ro)}: {'pass' if p else 'FAIL'}")
        log(f"       control, double-double {', '.join(f'{f:.4e}' for f in fd)}, ratios "
            f"{', '.join(f'{r:.4f}' for r in rd)}: {'fires' if c else 'DOES NOT FIRE'}")
        rec["curve"] = dict(es=es, octo=fo, octo_ratios=ro, dd=fd, dd_ratios=rd, passed=p, control_fired=c)
        ok &= p and c
    if a.only in (None, "solve"):
        r, rc, piv = check_solve(s, z8, a.lam, rec)
        p, c = r <= 1e-90, rc > 1e-6
        log(f"solve: residual {r:.3e}: {'pass' if p else 'FAIL'}; control (LU with the tangents swapped) {rc:.3e}: "
            f"{'fires' if c else 'DOES NOT FIRE'}")
        rec["solve"] = dict(residual=r, control=rc, pivots=piv, passed=p, control_fired=c)
        ok &= p and c
    rec["ok"] = ok
    with open(out, "w") as f:
        json.dump(rec, f, indent=1, default=lambda v: v.item())  # numpy scalars (np.float64, np.bool_)
    log(f"{'all checks pass and every control fires' if ok else 'FAILED'}; {out}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
