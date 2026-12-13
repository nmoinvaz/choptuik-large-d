#!/usr/bin/env python3
"""The predictors on multisolver (engine "rust": hpkernel.lagrange and hermite, Solver.tangent and tangent_q) against
their Python forms (engine "py") and against references that share neither: mpmath for the predictors, the jet's
exactness for the tangents.

    cd hp && python3 predict_check.py [--cases=lagrange,hermite,lagrange_q,tangent,tangent_q] [--threads=4]
                                      [--mutate=ulp|kappa]

The check is sized, not bit for bit: multisolver forms the predictors' weights in the states' precision from the exact
differences of the parameters, and the Python forms round them to f64; the tangents' dF/dD is the jet's exact one
there and a central difference here. A case passes when:
  lagrange, hermite (f64 states): with E the value of the predictor in exact arithmetic on the same f64 inputs (mpmath,
    60 digits), every component of rust is within u |E| + 2^-100 S of E and of py within c u S, where u = 2^-53, S is
    sum_i |W_i| |z_i| over the predictor's terms (|weight| times |state|, the weights' terms in absolute value for
    hermite) and c the rounding count of the Python form: 5n - 3 for Lagrange through n points (4(n - 1) in each weight,
    1 in each product, n - 1 in the sum), 20 for hermite (13 in each weight, 2 for h and the product with it, 1 for the
    product with z, 3 in the sum, 1 to spare);
  lagrange_q (four-part states): rust within 4 n 2^-208 S of E (quad-double's rounding at each of its 2n operations)
    and py within 4 (n - 1) u S (the f64 weights);
  tangent: the central difference's error e(h) = max |t_py(h) - t_rust| over max |t_rust| at h = 1e-4 and 5e-5 falls
    by 4 within 2.5% (the difference's error is h^2 D^3 z / 6 + O(h^4), so its ratio is 4 when rust has no error of
    that size and 1 when rust is off by more), with e(1e-4) below 1e-6;
  tangent_q: the same test on dF/dD itself, not on the tangent: e(h) = max |g(h) - g_jet| over max |g_jet|, g(h) the
    central difference of Solver.residual_q that driver.tangent_q's Python path forms and g_jet the order-1
    coefficient of Solver.residual_jet_q, which Solver.tangent_q solves with, at h = 1e-11 and 5e-12 (where the
    difference converges as h^2 on this state), ratio 4 within 2.5% and e(1e-11) below 1e-6; and Solver.tangent_q is
    -qlu_solve(g_jet), the stored quad-double LU's solve of that dF/dD, bit for bit. The tangent itself is not
    compared: the state's Jacobian has singular values down to 1.8e-24, so a difference's error of 1e-9 in dF/dD
    gives a tangent off by orders of magnitude.
States: lagrange and hermite on n = 4 (lagrange) or 2 (hermite) f64 states z(D_i) = z0 + (D_i - D0) a + (D_i - D0)^2 b,
D_i = D0 + 0.01 i, with z0 hp/data/lowD_states/lowD_D4.0000_M48.npz's state (hi + lo), a = z0 / 10, b the components'
indices over n, at D0 + 0.04, and the tangents (exact for hermite at those states); lagrange_q likewise on four-part
states (z0 + (D_i - D0) a / 3 + (D_i - D0)^2 b / 7 at 90 digits, split into four normalized parts); tangent at that
state (planned from itself) with the LU of Solver.newton there; tangent_q at T81/conv_pin7_D72.8000_D72.800000.npz
of the raw-data repository (--qd_state, M 32) with that of Solver.newton_q. The two engines share the Solver
(residual, LU); the jets are rust's alone.
Controls (--mutate, each must make the check fail): ulp gives the rust predictors the last D one ulp up; kappa runs
the tangents' jets with model::JET_MUT_KAPPA (kappa's n frozen, so dF/dD misses its horizon terms).
"""
import argparse
import sys
import time

import mpmath as mp
import numpy as np

from hpkernel import driver as drv
from multidouble import qd_axpy

DD_STATE = "data/lowD_states/lowD_D4.0000_M48.npz"
QD_STATE = "../../choptuik-large-d-raw/T81/conv_pin7_D72.8000_D72.800000.npz"
CASES = ("lagrange", "hermite", "lagrange_q", "tangent", "tangent_q")
U = 2.0 ** -53
JET_MUT_KAPPA = 22


def states(path):
    """(D0, z0, a, b) of the f64 states: z0 the stored state (hi + lo), a = z0 / 10, b the indices over n"""
    zh, zl, meta = drv.load(path)
    z0 = zh + zl
    return float(meta["D"]), z0, z0 / 10, np.arange(len(z0)) / len(z0)


def mp_vec(parts):
    """the exact values of states given as part arrays"""
    return [sum((mp.mpf(float(p[i])) for p in parts), mp.mpf(0)) for i in range(len(parts[0]))]


def lagrange_weights(Ds, D):
    return [mp.fprod((mp.mpf(D) - mp.mpf(Dj)) / (mp.mpf(Di) - mp.mpf(Dj)) for j, Dj in enumerate(Ds) if j != i)
            for i, Di in enumerate(Ds)]


def compare(rs, py, E, S, c_rs, c_py, rs_rel=True):
    """the differences of rust and py from the exact E (lists of mpf), componentwise against the bounds"""
    out, worst = [], [0.0, 0.0]
    for i in range(len(E)):
        e = E[i]
        b_rs = (U * abs(e) if rs_rel else 0) + c_rs * S[i]
        b_py = c_py * S[i]
        d_rs, d_py = abs(rs[i] - e), abs(py[i] - e)
        if b_rs > 0:
            worst[0] = max(worst[0], float(d_rs / b_rs))
        if b_py > 0:
            worst[1] = max(worst[1], float(d_py / b_py))
        if d_rs > b_rs and len(out) < 5:
            out.append(f"component {i}: rust off by {float(d_rs):.2e}, bound {float(b_rs):.2e}")
        if d_py > b_py and len(out) < 5:
            out.append(f"component {i}: py off by {float(d_py):.2e}, bound {float(b_py):.2e}")
    return out, f"worst error over bound: rust {worst[0]:.2g}, py {worst[1]:.2g}"


def case_lagrange(mutate):
    D0, z0, a, b = states(DD_STATE)
    Ds = [D0 + 0.01 * i for i in range(4)]
    zs = [z0 + (Di - D0) * a + (Di - D0) ** 2 * b for Di in Ds]
    D = D0 + 0.04
    py = drv.predict(list(zip(Ds, zs)), D, engine="py")
    Dr = Ds[:-1] + [np.nextafter(Ds[-1], np.inf)] if mutate == "ulp" else Ds
    rs = drv.predict(list(zip(Dr, zs)), D, engine="rust")
    w = lagrange_weights(Ds, D)
    E = [mp.fsum(w[k] * mp.mpf(float(zs[k][i])) for k in range(4)) for i in range(len(z0))]
    S = [mp.fsum(abs(w[k]) * abs(mp.mpf(float(zs[k][i]))) for k in range(4)) for i in range(len(z0))]
    return compare([mp.mpf(float(x)) for x in rs], [mp.mpf(float(x)) for x in py], E, S, 2.0 ** -100, (5 * 4 - 3) * U)


def case_hermite(mutate):
    D0, z0, a, b = states(DD_STATE)
    D1 = D0 + 0.01
    z = [z0, z0 + 0.01 * a + 0.01 ** 2 * b]
    t = [a, a + 2 * 0.01 * b]
    D = D0 + 0.04
    py = drv.hermite(D0, z[0], t[0], D1, z[1], t[1], D, engine="py")
    D1r = np.nextafter(D1, np.inf) if mutate == "ulp" else D1
    rs = drv.hermite(D0, z[0], t[0], D1r, z[1], t[1], D, engine="rust")
    h = mp.mpf(D1) - mp.mpf(D0)
    u = (mp.mpf(D) - mp.mpf(D0)) / h
    w = [2 * u ** 3 - 3 * u ** 2 + 1, (u ** 3 - 2 * u ** 2 + u) * h, 3 * u ** 2 - 2 * u ** 3, (u ** 3 - u ** 2) * h]
    W = [2 * abs(u) ** 3 + 3 * u ** 2 + 1, (abs(u) ** 3 + 2 * u ** 2 + abs(u)) * h, 3 * u ** 2 + 2 * abs(u) ** 3,
         (abs(u) ** 3 + u ** 2) * h]
    vs = [z[0], t[0], z[1], t[1]]
    E = [mp.fsum(w[k] * mp.mpf(float(vs[k][i])) for k in range(4)) for i in range(len(z0))]
    S = [mp.fsum(W[k] * abs(mp.mpf(float(vs[k][i]))) for k in range(4)) for i in range(len(z0))]
    return compare([mp.mpf(float(x)) for x in rs], [mp.mpf(float(x)) for x in py], E, S, 2.0 ** -100, 20 * U)


def qd_split(v):
    """the four normalized parts of the mpf values v (each part the nearest f64 of what the earlier ones leave)"""
    parts = []
    r = list(v)
    for _ in range(4):
        p = np.array([float(x) for x in r])
        parts.append(p)
        r = [x - mp.mpf(float(q)) for x, q in zip(r, p)]
    return drv.qparts(*parts)


def case_lagrange_q(mutate):
    D0, z0, a, b = states(DD_STATE)
    zh, zl, _ = drv.load(DD_STATE)
    n = 4
    Ds = [D0 + 0.01 * i for i in range(n)]
    base = [mp.mpf(float(x)) + mp.mpf(float(y)) for x, y in zip(zh, zl)]
    zs = []
    for Di in Ds:
        dD = mp.mpf(Di) - mp.mpf(D0)
        # a quad-double branch with lower parts of its own: a / 3 and b / 7 are not f64 values
        zs.append(qd_split([c + dD * mp.mpf(float(x)) / 3 + dD ** 2 * mp.mpf(float(y)) / 7
                            for c, x, y in zip(base, a, b)]))
    D = D0 + 0.04
    py = drv.predict_q(list(zip(Ds, zs)), D, engine="py")
    Dr = Ds[:-1] + [np.nextafter(Ds[-1], np.inf)] if mutate == "ulp" else Ds
    rs = drv.predict_q(list(zip(Dr, zs)), D, engine="rust")
    w = lagrange_weights(Ds, D)
    zv = [mp_vec(z) for z in zs]
    L = len(z0)
    E = [mp.fsum(w[k] * zv[k][i] for k in range(n)) for i in range(L)]
    S = [mp.fsum(abs(w[k]) * abs(zv[k][i]) for k in range(n)) for i in range(L)]
    return compare(mp_vec(rs), mp_vec(py), E, S, 4 * n * 2.0 ** -208, 4 * (n - 1) * U, rs_rel=False)


def tangent_ratio(t_rs, t_of_h):
    """(e(1e-4), e(5e-5)) of the central differences against rust, relative to max |t_rust|"""
    scale = float(np.abs(t_rs).max())
    return [float(np.abs(t_of_h(h) - t_rs).max()) / scale for h in (1e-4, 5e-5)]


def judge_ratio(e):
    out = []
    r = e[0] / e[1] if e[1] > 0 else float("inf")
    if not (abs(r / 4 - 1) <= 0.025 and e[0] <= 1e-6):
        out.append(f"e(1e-4) {e[0]:.3e}, e(5e-5) {e[1]:.3e}: ratio {r:.4f}, not 4 within 2.5% with e(1e-4) <= 1e-6")
    return out, f"e(1e-4) {e[0]:.3e}, e(5e-5) {e[1]:.3e}, ratio {r:.4f}"


def solver_for(meta, zp, threads, D=None):
    s = drv.make_solver(meta["D"] if D is None else D, meta["M"], nodes=list(meta["nodes"]), kt=meta["kt"],
                        kc=meta["kc"], ks=meta["ks"], segs=meta.get("segs"), threads=threads,
                        kfreeze=meta.get("kfreeze"))
    if not meta.get("segs"):
        s.set_segs(s.plan(zp[0], zp[1], 1e-32, 0.05))
    return s


def case_tangent(mutate, threads):
    zh, zl, meta = drv.load(DD_STATE)
    s = solver_for(meta, (zh, zl), threads)
    D = float(meta["D"])
    s_of = lambda Dx: solver_for(meta, (zh, zl), threads, D=Dx)  # noqa: E731
    s.newton(zh, zl)
    th, tl = s.tangent(zh, zl, mutate=JET_MUT_KAPPA if mutate == "kappa" else 0)
    t_rs = np.asarray(th) + np.asarray(tl)
    e = tangent_ratio(t_rs, lambda h: drv.tangent(s_of, s, D, zh, zl, h=h, engine="py"))
    out, line = judge_ratio(e)
    r1 = drv.tangent(s_of, s, D, zh, zl, engine="rust", refine=1)
    return out, line + f"; refine 1 moves it by {float(np.abs(r1 - t_rs).max() / np.abs(t_rs).max()):.1e}"


def case_tangent_q(mutate, threads, path):
    z, meta = drv.load_q(path)
    s = solver_for(meta, z, threads)
    D = float(meta["D"])
    mut = JET_MUT_KAPPA if mutate == "kappa" else 0
    s.newton_q(*z)
    zc = tuple(np.ascontiguousarray(p) for p in z)
    jet = s.residual_jet_q([zc], 2, mutate=mut)
    g_jet = np.asarray(jet[1][0]) + np.asarray(jet[1][1])
    t = s.tangent_q(*z, mutate=mut)
    ts = s.qlu_solve(*(np.ascontiguousarray(np.asarray(p)) for p in jet[1]))
    segs = s.get_segs()

    def g_cd(h):
        """driver.tangent_q's central difference of residual_q at D +- h (hi + lo)"""
        fs = []
        for Dx in (D + h, D - h):
            sx = solver_for(meta, z, threads, D=Dx)
            sx.set_segs(segs)
            fs.append(sx.residual_q(*z))
        g = qd_axpy(-1.0, *fs[1], *fs[0])
        return (np.asarray(g[0]) + np.asarray(g[1])) / ((D + h) - (D - h))
    scale = float(np.abs(g_jet).max())
    e = [float(np.abs(g_cd(h) - g_jet).max()) / scale for h in (1e-11, 5e-12)]
    r = e[0] / e[1] if e[1] > 0 else float("inf")
    out = []
    if not (abs(r / 4 - 1) <= 0.025 and e[0] <= 1e-6):
        out.append(f"dF/dD: e(1e-11) {e[0]:.3e}, e(5e-12) {e[1]:.3e}: ratio {r:.4f}, not 4 within 2.5% with "
                   "e(1e-11) <= 1e-6")
    same = all(np.asarray(a).tobytes() == (-np.asarray(b)).tobytes() for a, b in zip(t, ts))
    if not same:
        d = float(np.abs((np.asarray(t[0]) + np.asarray(t[1])) + (np.asarray(ts[0]) + np.asarray(ts[1]))).max())
        out.append(f"tangent_q is not -qlu_solve(dF/dD of the jet) bit for bit (max difference {d:.1e})")
    t_rs = np.asarray(t[0]) + np.asarray(t[1])
    return out, (f"dF/dD e(1e-11) {e[0]:.3e}, e(5e-12) {e[1]:.3e}, ratio {r:.4f}; tangent_q "
                 f"{'=' if same else '!='} -qlu_solve(g_jet) (max |t| {float(np.abs(t_rs).max()):.3e})")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--cases", default=",".join(CASES))
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--qd_state", default=QD_STATE)
    ap.add_argument("--mutate", default="", choices=["", "ulp", "kappa"])
    a = ap.parse_args()
    mp.mp.dps = 60 if "lagrange_q" not in a.cases else 90
    s0 = drv.make_solver(4.0, 8, threads=1)
    if not (hasattr(s0, "tangent") and hasattr(drv._hpkernel, "lagrange")):
        sys.exit("predict_check: this hpkernel has no Solver.tangent or hpkernel.lagrange")
    bad = 0
    for name in a.cases.split(","):
        if name not in CASES:
            sys.exit(f"predict_check: no case {name!r}")
        t0 = time.time()
        if name == "tangent":
            diff, line = case_tangent(a.mutate, a.threads)
        elif name == "tangent_q":
            diff, line = case_tangent_q(a.mutate, a.threads, a.qd_state)
        else:
            f = {"lagrange": case_lagrange, "hermite": case_hermite, "lagrange_q": case_lagrange_q}[name]
            diff, line = f(a.mutate)
        print(f"{name:10s}: {line}: {'within the bounds' if not diff else 'DIFFERS'} ({time.time() - t0:.0f} s)",
              flush=True)
        for x in diff:
            print("    " + x)
        bad += bool(diff)
    if bad:
        print(f"FAIL: {bad} case(s) differ" + (f" (control {a.mutate}: fires)" if a.mutate else ""))
        sys.exit(1)
    print("PASS: every case within its bounds" + (f" (control {a.mutate} did NOT fire)" if a.mutate else ""))
    sys.exit(0)


if __name__ == "__main__":
    main()
