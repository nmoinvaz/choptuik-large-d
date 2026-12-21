#!/usr/bin/env python3
"""D's FFT form (HP_FFT_DMAT=1, multidouble's DMat::use_fft) against the dense products, in the f64 Jacobian of hp's
mixed-precision Newton (Solver.newton_mixed).

The FFT form's error bound is normwise where the dense product's is entrywise, and it sends the value and the first
tangent of each lane through as one complex field, so a tangent much smaller than its value keeps only the value's
absolute accuracy.

  jac STATE   (M <= 128) the f64 Jacobian of each form (Solver.jacobian_f64 with 4 tangents, as newton_mixed) against
              the double-double one (Solver.jacobian): per column j, e_j = max_i |J64 - J| / max_i |J|, the largest
              over all columns and over each class j mod 4.
  rate STATE  (any M; the state set up as i1274/rii.py does, --tilt, --match, --plan) the contraction of the chord steps
              on each form's f64 LU, rho, the spectral radius of I - J J64^-1, by --its steps of the power iteration
              r <- r - J J64^-1 r from a random r (J v exact, Solver.jvp; rho the mean rate after two steps), and the
              seconds of each form's Jacobian in newton_mixed.
  speed STATE (any M; set up as rate) the seconds of newton_mixed (block storage, as the walks) on each form in --reps
              pairs, the order alternating from pair to pair so that a change in the machine's load falls on both.

Pass criteria (written before the first run):
  - the FFT form is in use: its Jacobian (jac) or its first solve (rate) differs from the dense form's in bits;
  - rate: the exact products J v are the same bits on both solvers;
  - jac: e of the FFT form at most 4 times the dense form's, over all columns and in each class;
  - rate: rho of the FFT form at most 1.5 times the dense form's;
  - --strict (less error): jac's e over all columns and rate's rho of the FFT form at most the dense form's;
  - speed (faster): the FFT form's median call below the dense form's, and faster in all pairs but at most one.
The control (on unless --no_control) is the FFT form with Ctx::mutate 2 on its f64 Jacobian (omega scaled by 1 + 1e-9),
which must fail the same bound. Exit 1 if a bound fails or the control passes.

    cd hp && python3 fft_dmat_check.py jac data/lowD_states/lowDhm_D3.2500_M96.npz
    cd hp && python3 fft_dmat_check.py rate STATE --tilt --match out --plan stored --threads 4
    cd hp && python3 fft_dmat_check.py speed STATE --tilt --match out --plan stored --threads 4 --reps 5

The runs made so far are in data/fft_dmat_checks.csv (export_fft_checks.py, from the logs in the raw-data repository).
"""
import argparse
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "i1274"))
import numpy as np  # noqa: E402

KEY = "HP_FFT_DMAT"


def both(build):
    """build() with dense products and with the FFT form (dmat_rows reads HP_FFT_DMAT as each solver is made)"""
    os.environ.pop(KEY, None)
    dense = build()
    os.environ[KEY] = "1"
    try:
        fft = build()
    finally:
        os.environ.pop(KEY, None)
    return dense, fft


def verdict(name, ok):
    print(f"{'OK ' if ok else 'BAD'} {name}", flush=True)
    return ok


def jac(a):
    import mode_matched as MMD
    from hpkernel.driver import load
    zh, zl, meta = load(a.state)

    def build():
        s = MMD.make(meta, a.threads)
        s.set_segs(meta["segs"])
        return s

    s0, s1 = both(build)
    print(f"{os.path.basename(a.state)}: D {meta['D']} M {meta['M']} n {len(zh)}; |F| {MMD.residual_max(s0, zh, zl):.3e}"
          f" (dense), {MMD.residual_max(s1, zh, zl):.3e} (FFT)", flush=True)
    Jh, Jl = (np.asarray(v) for v in s0.jacobian(zh, zl))
    scale = np.abs(Jh).max(axis=0)
    live = scale > 0
    rows = [("dense", s0, 0), ("FFT", s1, 0)] + ([] if a.no_control else [("control", s1, 2)])
    e, J64 = {}, {}
    for name, s, mut in rows:
        t = time.time()
        J64[name] = np.asarray(s.jacobian_f64(zh, zl, mutate=mut, tangents=4))
        # the difference to J = Jh + Jl in two roundings: J64 - Jh is exact where they are within a factor 2
        e[name] = np.abs((J64[name] - Jh) - Jl).max(axis=0)[live] / scale[live]
        print(f"  {name}: {time.time() - t:.1f} s", flush=True)
    cls = np.arange(len(zh))[live] % 4
    cols = np.arange(len(zh))[live]
    print(f"\n{'form':8} {'max e':>10} {'at j':>6} " + " ".join(f"{f'j%4={c}':>10}" for c in range(4))
          + f" {'median e':>10}")
    for name in e:
        print(f"{name:8} {e[name].max():10.3e} {cols[e[name].argmax()]:6d} "
              + " ".join(f"{e[name][cls == c].max():10.3e}" for c in range(4)) + f" {np.median(e[name]):10.3e}")
    print()

    def within(name):
        return e[name].max() <= 4 * e["dense"].max() and all(
            e[name][cls == c].max() <= 4 * e["dense"][cls == c].max() for c in range(4))

    def strict(name):
        return e[name].max() <= e["dense"].max()

    ok = verdict("the FFT form is in use (its Jacobian differs from the dense one's bits)",
                 not np.array_equal(J64["FFT"], J64["dense"]))
    ok &= verdict("FFT within 4 times the dense form's e, over all columns and per class", within("FFT"))
    if a.strict:
        ok &= verdict("strict: FFT e over all columns at most the dense form's", strict("FFT"))
    if not a.no_control:
        ok &= verdict("control (mutate 2) fails that bound", not within("control"))
        if a.strict:
            ok &= verdict("control (mutate 2) fails the strict bound", not strict("control"))
    return ok


def log(msg):
    print(msg, flush=True)


def solvers(a):
    """the dense and the FFT solver of a.state, set up as i1274/rii.py's main does, and the state"""
    import mpmath as mp
    import rii
    mp.mp.dps = rii.DPS
    ra = argparse.Namespace(state=a.state, tilt=a.tilt, match=a.match, threads=a.threads, mutate="", A=1.45e-3,
                            kappa=5.5, plan=a.plan, hmax=0.05, sigma="", tol=0.0)
    (s0, zh, zl, *_), (s1, *_) = both(lambda: rii.build(ra, log))
    return s0, s1, zh, zl


def rate(a):
    s0, s1, zh, zl = solvers(a)
    n = len(zh)
    rows = [("dense", s0, 0), ("FFT", s1, 0)] + ([] if a.no_control else [("control", s1, 2)])
    r0 = np.random.default_rng(a.seed).standard_normal(n)
    out, first, prods = {}, {}, {}
    for name, s, mut in rows:
        t = time.time()
        s.newton_mixed(zh, zl, block=True, jac_mutate=mut)
        tc = time.time() - t
        tr, tj, tf, ts = s.step_timing()
        rh, rl, norms = r0.copy(), np.zeros(n), [1.0]
        for k in range(a.its):
            xh, xl = (np.asarray(v) for v in s.lu_solve(rh, rl))
            jh, jl = (np.asarray(v) for v in s.jvp(zh, zl, xh, xl))
            if k == 0:
                first[name], prods[name] = xh.copy(), jh.copy()
            # r - J x: the hi parts cancel to about rho r, exactly where they are within a factor 2
            r = (rh - jh) + (rl - jl)
            norms.append(norms[-1] * np.abs(r).max() / np.abs(rh + rl).max())
            rh, rl = r / np.abs(r).max(), np.zeros(n)
        steps = [norms[k + 1] / norms[k] for k in range(a.its)]
        rho = (norms[-1] / norms[2]) ** (1 / (a.its - 2))
        out[name] = dict(rho=rho, steps=steps, t_jac=tc - tr - tf - ts, t_call=tc)
        log(f"  {name}: newton_mixed {tc:.1f} s (Jacobian {tc - tr - tf - ts:.1f} s, LU {tf:.1f} s); rho {rho:.3e};"
            f" steps " + " ".join(f"{x:.2e}" for x in steps))
    print(f"\n{'form':8} {'rho':>10} {'Jacobian s':>11} {'call s':>8}")
    for name, v in out.items():
        print(f"{name:8} {v['rho']:10.3e} {v['t_jac']:11.1f} {v['t_call']:8.1f}")
    d = 100 * (out["FFT"]["t_jac"] / out["dense"]["t_jac"] - 1)
    print(f"FFT Jacobian time against dense: {d:+.1f}%\n")
    ok = verdict("the FFT form is in use (its first solve differs from the dense one's bits)",
                 not np.array_equal(first["FFT"], first["dense"]))
    # the products J x differ with x, so compare J at one x on both solvers
    jx0 = np.asarray(s0.jvp(zh, zl, first["dense"], np.zeros(n))[0])
    jx1 = np.asarray(s1.jvp(zh, zl, first["dense"], np.zeros(n))[0])
    ok &= verdict("the exact products J v are the same bits on both solvers", np.array_equal(jx0, jx1))
    ok &= verdict("FFT rho at most 1.5 times the dense form's", out["FFT"]["rho"] <= 1.5 * out["dense"]["rho"])
    if a.strict:
        ok &= verdict("strict: FFT rho at most the dense form's", out["FFT"]["rho"] <= out["dense"]["rho"])
    if not a.no_control:
        ok &= verdict("control (mutate 2) fails that bound", not out["control"]["rho"] <= 1.5 * out["dense"]["rho"])
        if a.strict:
            ok &= verdict("control (mutate 2) fails the strict bound", not out["control"]["rho"] <= out["dense"]["rho"])
    return ok


def speed(a):
    s0, s1, zh, zl = solvers(a)
    forms = (("dense", s0), ("FFT", s1))
    t, tj = {"dense": [], "FFT": []}, {"dense": [], "FFT": []}
    for r in range(a.reps):
        for name, s in forms if r % 2 == 0 else forms[::-1]:
            t0 = time.time()
            s.newton_mixed(zh, zl, block=True)
            tc = time.time() - t0
            tr, _, tf, ts = s.step_timing()
            t[name].append(tc)
            tj[name].append(tc - tr - tf - ts)
        log(f"  pair {r + 1}: dense {t['dense'][-1]:.1f} s (Jacobian {tj['dense'][-1]:.1f} s), FFT {t['FFT'][-1]:.1f} s"
            f" (Jacobian {tj['FFT'][-1]:.1f} s)")
    med = {k: float(np.median(v)) for k, v in t.items()}
    medj = {k: float(np.median(v)) for k, v in tj.items()}
    wins = sum(f < d for d, f in zip(t["dense"], t["FFT"]))
    def pct(m):
        return f"{100 * (m['FFT'] / m['dense'] - 1):+.1f}%"

    print(f"\nmedian call: dense {med['dense']:.1f} s, FFT {med['FFT']:.1f} s ({pct(med)}); Jacobian: dense"
          f" {medj['dense']:.1f} s, FFT {medj['FFT']:.1f} s ({pct(medj)}); FFT faster in {wins} of {a.reps} pairs\n")
    ok = verdict("the FFT form's median call below the dense form's", med["FFT"] < med["dense"])
    ok &= verdict(f"FFT faster in at least {a.reps - 1} of {a.reps} pairs", wins >= a.reps - 1)
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("which", choices=["jac", "rate", "speed"])
    ap.add_argument("state")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--no_control", action="store_true")
    ap.add_argument("--its", type=int, default=8, help="rate: power iteration steps (at least 3)")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--strict", action="store_true",
                    help="jac, rate: also require the FFT form's error at most the dense one's")
    ap.add_argument("--reps", type=int, default=5, help="speed: pairs of calls")
    ap.add_argument("--tilt", action="store_true", help="rate: as rii.py's")
    ap.add_argument("--match", default="valley", help="rate: as rii.py's (out: the walk solver's)")
    ap.add_argument("--plan", default="own", choices=["own", "stored"], help="rate: as rii.py's")
    a = ap.parse_args()
    ok = {"jac": jac, "rate": rate, "speed": speed}[a.which](a)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
