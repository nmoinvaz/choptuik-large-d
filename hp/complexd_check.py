#!/usr/bin/env python3
"""Checks of the driver's complex-D layer (hp/complexd.py, #1236) on a real state at D = 4, M = 32.

    python3 hp/complexd_check.py [--M=32] [--tests=rot,real,cr,pred,newton] [--out=DIR]

The fixture is modecount_lowD.py's: the f64 solution solver/data/neB_kc39_D4.0000.npy seeded at M, Newton to 1e-29 (cached
in --out). Every check has a control that must fail, written before the run in the stage's criteria.md:

  rot     rotate(i^4) is the identity, i^2 is the negation, and a rotated state differs from the state (control: a
          rotation that does not swap the halves)
  real    n_im = 0 at the lifted state: the doubled coefficients along D are the real driver's `coefficients`, lifted
          (control: the series in the imaginary direction is not that lift)
  cr      F is holomorphic in D, so the series along D + i h has coefficients i^k times those along D + h (control:
          CX_MUT_CONJ_N, which conjugates n, breaks it along D; and the unrotated comparison)
  pred    F(z_pred(a), D + a) - F(z_0, D) falls as a^(N+1) at a, a/2 (control: the series truncated by one order falls as
          a^N)
  newton  complex Newton from the lifted state at n_im = eta converges in a few steps to |dz|/|z| < 1e-28
  cont    continuation in Im D (0.01 -> 0.03 -> 0.0625): the D-series predictor and Newton from the predicted state
"""
import os
import signal
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.environ.setdefault("DSS_SOLVER_DIR", os.path.normpath(os.path.join(HERE, "..", "solver")))
from hpkernel.driver import make_solver, newton_solve, seed_from_f64, save  # noqa: E402
from multidouble import dd_add, dd_norm  # noqa: E402

import complexd as cd  # noqa: E402

NL = [0.02, 0.05, 0.1, 0.16, 0.23, 0.3, 0.4, 0.5, 0.6]
CX_MUT_DROP_IM = 1
CX_MUT_CONJ_N = 2
CX_MUT_SOLVE_COUPLING = 9
LEGS = ((0.01, 0.03), (0.03, 0.0625))  # --legs=e0:e1,e0:e1
TEST_CAP = 2400  # s per test (stop rule)
D0 = 4.0
ETA = 0.01  # Im D of the cr, pred and newton checks (--eta)
OUT = "."


def fixture(M, out):
    path = os.path.join(out, f"complexd_state_D4_M{M}.npz")
    if os.path.exists(path):
        d = np.load(path)
        s = make_solver(D0, M, nodes=NL, kt=36, kc=60, ks=100)
        s.set_segs(s.plan(d["zh"], d["zl"], 1e-32, 0.05))
        return s, d["zh"], d["zl"]
    D, zh, zl = seed_from_f64(os.path.join(HERE, "..", "solver", "data", "neB_kc39_D4.0000.npy"), M, kc=39, nodes=NL)
    s = make_solver(D, M, nodes=NL, kt=36, kc=60, ks=100)
    s.set_segs(s.plan(zh, zl, 1e-32, 0.05))
    zh, zl, hist = newton_solve(s, zh, zl, tol=1e-29, it_max=12, verbose=False)
    print(f"fixture D {D} M {M}: {len(hist)} Newton steps, |F| {hist[-1]['F']:.2e}", flush=True)
    np.savez(path, zh=zh, zl=zl)
    return s, zh, zl


def rel(ah, al, bh, bl):
    """|a - b| / |b| in double-double"""
    dh, dl = dd_add(ah, al, -np.asarray(bh), -np.asarray(bl))
    return float(dd_norm(dh, dl) / max(float(dd_norm(bh, bl)), 1e-300))


def check(name, ok, detail):
    print(f"{'PASS' if ok else 'FAIL'} {name}: {detail}", flush=True)
    return ok


def real_coefficients(s, zh, zl, N):
    """the real driver's series (anm_run.coefficients without refinement), the stored LU of s.newton at (zh, zl)"""
    s.newton(zh, zl)
    Zh, Zl = [np.asarray(zh)], [np.asarray(zl)]
    for k in range(1, N + 1):
        Hs, Ls = s.residual_jet(Zh, Zl, k + 1, 0)
        xh, xl = s.lu_solve(-np.asarray(Hs[k]), -np.asarray(Ls[k]))
        Zh.append(np.asarray(xh))
        Zl.append(np.asarray(xl))
    return Zh, Zl


def as_complex(zh, s, M):
    """the state as complex numpy arrays, one per block, from the [re | im] layout (a second reading of the layout)"""
    bl, tail = cd.blocks(s, M)
    out = [zh[a:a + (b - a) // 2] + 1j * zh[a + (b - a) // 2:b] for a, b in bl]
    return out + [np.array([zh[tail] + 1j * zh[tail + 1]])]


def t_rot(s, M, zh, zl):
    ch, cl = cd.lift(s, zh, zl)
    ch = ch + 0.125 * np.sin(np.arange(len(ch)))  # a state with imaginary parts
    cl = np.zeros_like(ch)
    r4h, _ = cd.rotate(ch, cl, s, M, 4)
    r2h, _ = cd.rotate(ch, cl, s, M, 2)
    r1h, _ = cd.rotate(ch, cl, s, M, 1)
    want = [1j * c for c in as_complex(ch, s, M)]
    got = as_complex(r1h, s, M)
    err = max(float(np.max(np.abs(g - w))) for g, w in zip(got, want))
    # control: a rotation that returns its argument must fail the i^2 = -1 and the complex-product readings
    nop_fails = not np.array_equal(ch, -ch) and max(float(np.max(np.abs(g - w))) for g, w in zip(as_complex(ch, s, M), want)) > 1e-3
    ok = np.array_equal(r4h, ch) and np.array_equal(r2h, -ch) and err == 0.0 and nop_fails
    return check("rot", ok, f"i^4 = 1 bitwise {np.array_equal(r4h, ch)}, i^2 = -1 {np.array_equal(r2h, -ch)}, i z against complex product {err:.1e}, control fires {nop_fails}")


def t_real(s, M, zh, zl, N=6):
    Rh, Rl = real_coefficients(s, zh, zl, N)
    ch, cl = cd.lift(s, zh, zl)
    o = cd.factor_ordered(s, ch, cl, (0.0, 0.0), M)
    Ch, Cl, _ = cd.coefficients_c(s, ch, cl, (0.0, 0.0), N, 0, 0, o)
    worst, wk = 0.0, 0
    for k in range(1, N + 1):
        lh, ll = cd.lift(s, Rh[k], Rl[k])
        e = rel(Ch[k], Cl[k], lh, ll)
        if e > worst:
            worst, wk = e, k
    # control: the imaginary-direction series is i^k times that, not the lift itself
    Ih, Il, _ = cd.coefficients_c(s, ch, cl, (0.0, 0.0), N, 1, 0, o)
    lh, ll = cd.lift(s, Rh[1], Rl[1])
    ctl = rel(Ih[1], Il[1], lh, ll)
    # control: a factor whose rows are ordered otherwise than the solve's (two rows exchanged) solves another system
    rows, cols = o
    bad_rows = rows[:]
    bad_rows[0], bad_rows[1] = bad_rows[1], bad_rows[0]
    s.factor_c(ch, cl, 0.0, 0.0, 0, (bad_rows, cols))
    Bh, Bl, _ = cd.coefficients_c(s, ch, cl, (0.0, 0.0), 1, 0, 0, o)
    ctl2 = rel(Bh[1], Bl[1], lh, ll)
    print(f"  real: worst relative difference {worst:.3e} (order {wk}); controls: imaginary direction vs the lift {ctl:.3e}, "
          f"a mismatched ordering {ctl2:.3e}", flush=True)
    return check("real", worst < 1e-25 and ctl > 1e-3 and ctl2 > 1e-3, f"worst {worst:.3e} < 1e-25, controls {ctl:.3e}, {ctl2:.3e} > 1e-3")


_CSTATE = {}


def complex_state(s, M, zh, zl, eta):
    """the lifted state moved to D = D0 + i eta by Newton on the doubled system, once per eta (each step is a dense
    double-double factorization); (zh, zl, history)"""
    if eta not in _CSTATE:
        path = os.path.join(OUT, f"complexd_cstate_M{M}_eta{eta}.npz")
        if os.path.exists(path):
            d = np.load(path)
            _CSTATE[eta] = (d["zh"], d["zl"], [tuple(h) for h in d["hist"]])
        else:
            ch, cl = cd.lift(s, zh, zl)
            _CSTATE[eta] = cd.newton_c(s, ch, cl, (float(eta), 0.0), tol=1e-28, max_it=10)
            np.savez(path, zh=_CSTATE[eta][0], zl=_CSTATE[eta][1], hist=np.array(_CSTATE[eta][2]))
    return _CSTATE[eta]


def t_cr(s, M, zh, zl, eta=None, N=5):
    eta = ETA if eta is None else eta
    ch, cl, hist = complex_state(s, M, zh, zl, eta)
    print(f"  cr: complex state at eta {eta}: {len(hist)} steps, last |dz|/|z| {hist[-1][1]:.2e}", flush=True)
    n_im = (float(eta), 0.0)
    s.factor_c(ch, cl, *n_im)
    Rh, Rl, _ = cd.coefficients_c(s, ch, cl, n_im, N, 0)
    Ih, Il, _ = cd.coefficients_c(s, ch, cl, n_im, N, 1)
    worst = 0.0
    for k in range(1, N + 1):
        rh, rl = cd.rotate(Rh[k], Rl[k], s, M, k)
        worst = max(worst, rel(Ih[k], Il[k], rh, rl))
    unrot = rel(Ih[1], Il[1], Rh[1], Rl[1])
    s.factor_c(ch, cl, *n_im, CX_MUT_CONJ_N)
    Mh, Ml, _ = cd.coefficients_c(s, ch, cl, n_im, N, 1, CX_MUT_CONJ_N)
    Nh, Nl, _ = cd.coefficients_c(s, ch, cl, n_im, N, 0, CX_MUT_CONJ_N)
    conj = max(rel(Mh[k], Ml[k], *cd.rotate(Nh[k], Nl[k], s, M, k)) for k in range(1, N + 1))
    print(f"  cr: worst {worst:.3e}; controls: unrotated {unrot:.3e}, CONJ_N {conj:.3e}", flush=True)
    return check("cr", worst < 1e-25 and unrot > 1e-3 and conj > 1e-6, f"worst {worst:.3e} < 1e-25, controls {unrot:.3e}, {conj:.3e}")


def t_pred(s, M, zh, zl, eta=None, N=5):
    eta = ETA if eta is None else eta
    ch, cl, _ = complex_state(s, M, zh, zl, eta)
    n_im = (float(eta), 0.0)
    s.factor_c(ch, cl, *n_im)
    Zh, Zl, _ = cd.coefficients_c(s, ch, cl, n_im, N, 1)
    f0h, f0l = s.residual_c(ch, cl, *n_im)

    def defect(a, orders):
        ph, pl = cd.predict(Zh[:orders + 1], Zl[:orders + 1], a)
        fh, fl = s.residual_c(ph, pl, float(eta) + a, 0.0)
        dh, dl = dd_add(fh, fl, -np.asarray(f0h), -np.asarray(f0l))
        return float(dd_norm(dh, dl))
    a = 2.0 ** -6
    d1, d2 = defect(a, N), defect(a / 2, N)
    c1, c2 = defect(a, N - 1), defect(a / 2, N - 1)
    r, rc = d1 / d2, c1 / c2
    print(f"  pred: order {N}: {d1:.3e}, {d2:.3e}, ratio {r:.2f} (predicted {2 ** (N + 1)}); control order {N - 1}: ratio {rc:.2f} (predicted {2 ** N})", flush=True)
    return check("pred", abs(np.log2(r) - (N + 1)) < 0.5 and abs(np.log2(rc) - N) < 0.5, f"log2 ratios {np.log2(r):.2f}, {np.log2(rc):.2f}")


def ratios(hist):
    """successive |dz|/|z| ratios of a Newton history"""
    r = [h[1] for h in hist]
    return [r[i + 1] / r[i] for i in range(len(r) - 1)]


def t_newton(s, M, zh, zl):
    ok = True
    eta = ETA
    t0 = time.time()
    _, _, hist = complex_state(s, M, zh, zl, eta)
    ok &= hist[-1][1] < 1e-28 and len(hist) <= 10
    print(f"  newton: eta {eta}: {len(hist)} steps, |F| {hist[0][0]:.2e} -> {hist[-1][0]:.2e}, last |dz|/|z| {hist[-1][1]:.2e}, {time.time() - t0:.0f} s", flush=True)
    _, _, hist = complex_state(s, M, zh, zl, eta)
    true_min = min(ratios(hist))
    print(f"  newton: true contraction ratios {['%.1e' % r for r in ratios(hist)]}, smallest {true_min:.1e} (rule: < 1e-3)", flush=True)
    ok &= true_min < 1e-3
    ch, cl = cd.lift(s, zh, zl)
    for name, mut, gate in (("PeriodicCoupling", CX_MUT_SOLVE_COUPLING, True), ("DROP_IM", CX_MUT_DROP_IM, False)):
        t0 = time.time()
        mh, ml, mhist = cd.newton_c(s, ch, cl, (eta, 0.0), tol=0.0, max_it=4, mutate=mut)
        rs = ratios(mhist)
        fires = all(r > 1e-3 for r in rs)
        fh, fl = s.residual_c(mh, ml, eta, 0.0)
        ftrue = float(dd_norm(fh, fl))
        print(f"  newton control {name}: ratios {['%.1e' % r for r in rs]}, fires by t5's rule {fires}; |F| of the unmutated system at its end {ftrue:.2e}, {time.time() - t0:.0f} s", flush=True)
        if gate:
            ok &= fires
    return check("newton", ok, "true Newton quadratic and converged; the PeriodicCoupling control is linear")


def t_cont(s, M, zh, zl, N=6):
    """continuation in Im D: each leg takes the series along D + i h at the base state, predicts the state at the target
    and runs Newton from it; the first |dz|/|z| is predicted from the base's norms before the Newton starts. A leg that does
    not reach its floor (a step cutting |dz| by less than 10x, with |F| at most 1e-29) in 6 steps is halved once (the midpoint, then on to the target); a second failure stops."""
    legs = LEGS
    halvings = 0

    def leg(e0, e1):
        ch, cl, _ = complex_state(s, M, zh, zl, e0)
        s.factor_c(ch, cl, e0, 0.0)
        Zh, Zl, norms = cd.coefficients_c(s, ch, cl, (e0, 0.0), N, 1)
        a = e1 - e0
        r = norms[N] / norms[N - 1]
        pred = r * norms[N] * a ** (N + 1) / (norms[0] * (1 - a * r))
        print(f"  cont: {e0} -> {e1}: norms {['%.2e' % x for x in norms]}, ratio of the last two {r:.3f}, predicted first |dz|/|z| {pred:.2e}", flush=True)
        ph, pl = cd.predict(Zh, Zl, a)
        t0 = time.time()
        zh1, zl1, hist = ph, pl, []
        for _ in range(6):
            dh, dl, fh, fl = s.newton_c(zh1, zl1, e1, 0.0, 0)
            rel = float(dd_norm(dh, dl) / dd_norm(zh1, zl1))
            hist.append((float(dd_norm(fh, fl)), rel))
            zh1, zl1 = dd_add(zh1, zl1, dh, dl)
            if len(hist) > 1 and rel > hist[-2][1] / 10:
                break  # the floor: a step that cuts |dz| by less than 10x
        floor = len(hist) > 1 and hist[-1][1] > hist[-2][1] / 10
        ok = floor and hist[-1][0] <= 1e-29
        print(f"  cont: {e0} -> {e1}: {len(hist)} steps, |dz|/|z| {['%.2e' % h[1] for h in hist]}, |F| {['%.1e' % h[0] for h in hist]}, first/predicted {hist[0][1] / pred:.2g}, {time.time() - t0:.0f} s", flush=True)
        return ok, (zh1, zl1, hist)

    ok_all = True
    for e0, e1 in legs:
        ok, st = leg(e0, e1)
        if not ok:
            halvings += 1
            if halvings > 1:
                return check("cont", False, f"leg {e0} -> {e1} failed after a halving: stop rule")
            mid = round((e0 + e1) / 2, 6)
            print(f"  cont: leg {e0} -> {e1} did not converge in 6 steps; halved, via {mid}", flush=True)
            for a0, a1 in ((e0, mid), (mid, e1)):
                ok, st = leg(a0, a1)
                if not ok:
                    return check("cont", False, f"leg {a0} -> {a1} failed after a halving: stop rule")
                _CSTATE[a1] = (st[0], st[1], st[2])
                np.savez(os.path.join(OUT, f"complexd_cstate_M{M}_eta{a1}.npz"), zh=st[0], zl=st[1], hist=np.array(st[2]))
        else:
            _CSTATE[e1] = (st[0], st[1], st[2])
            np.savez(os.path.join(OUT, f"complexd_cstate_M{M}_eta{e1}.npz"), zh=st[0], zl=st[1], hist=np.array(st[2]))
    return check("cont", ok_all, "every leg reached its floor with |F| <= 1e-29 in 6 steps")


def main():
    global ETA, OUT, LEGS
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    M = int(opts.get("M", 32))
    tests = opts.get("tests", "rot,real,cr,pred,newton").split(",")
    out = opts.get("out", ".")
    ETA = float(opts.get("eta", ETA))
    OUT = out
    if "legs" in opts:
        LEGS = tuple(tuple(float(x) for x in l.split(":")) for l in opts["legs"].split(","))
    s, zh, zl = fixture(M, out)
    print(f"complex_len {s.complex_len()}", flush=True)
    res = {}
    for t in tests:
        t0 = time.time()
        signal.signal(signal.SIGALRM, lambda *a: (_ for _ in ()).throw(TimeoutError("per-test cap")))
        signal.alarm(TEST_CAP)
        try:
            res[t] = {"rot": t_rot, "real": t_real, "cr": t_cr, "pred": t_pred, "newton": t_newton, "cont": t_cont}[t](s, M, zh, zl)
        except TimeoutError:
            res[t] = check(t, False, f"stop rule: over {TEST_CAP} s")
        signal.alarm(0)
        print(f"  ({t}: {time.time() - t0:.0f} s)", flush=True)
    sys.exit(0 if all(res.values()) else 1)


if __name__ == "__main__":
    main()
