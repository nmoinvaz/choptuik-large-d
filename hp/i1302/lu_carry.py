#!/usr/bin/env python3
"""#1302: does one Jacobian of the low-D walk serve the next points? (notes/LOW_D_SPEEDUP.md, step 3, the part not yet
measured: a stale LU from another D.)

On the walk a Newton call's Jacobian takes 97 of a point's 100 minutes and a chord step 15 s. Here the f64 LU is formed
once, at the converged state of a base point k0, and the points below it, whose converged states are stored, are solved
again from the walk's own start (the parabola through k + 2, k + 3, k + 4) with that LU and no other:

  chord    z -= J0^-1 F(z)
  broyden  the same with Broyden's good rank-one updates in the limited-memory form (C. T. Kelley, Iterative Methods for
           Linear and Nonlinear Equations, SIAM 1995, section 7.3; one residual and one solve a step)
  nk       Newton steps whose linear systems are solved by GCR with the exact products Solver.jvp, preconditioned by J0^-1

A method stops converged at max |F| < TOL, or when a step leaves max |F| above STALL times the one before (chord), above
GROW times the start's (broyden), or at its cap. Pass, per point and method: converged, and |Delta - the stored Delta| <=
BAR. The unknowns, nodes, chart and plan are the stored state's, so both solve the same equations.

    python3 i1302/lu_carry.py --walk DIR --base 205 --targets 204,203,201,199 --out OUT.csv [--threads 4]
    python3 i1302/lu_carry.py --walk DIR --base 205 --targets 204 --gate_only        the product gate alone, no Jacobian
    python3 i1302/lu_carry.py --selftest [--mutate sign|wrongD|jvp]                   D 4, M 48, about a minute

The product gate comes before the Jacobian: jvp(z, v) against (F(z + e v) - F(z)) / e at the first target, relative
difference at most 1e-6. Controls: sign (the LU's step flipped), wrongD (the residual of the base's D: it converges, to the
base's Delta) and jvp (the state tangent dropped, the kernel's mutation 2) must each make the selftest exit 1.
"""
import argparse
import csv
import glob
import os
import sys
import time
from decimal import Decimal, getcontext

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
sys.path[:0] = [HP, os.path.join(HP, "i1153")]
import numpy as np  # noqa: E402
from hpkernel.driver import dd_add, gcr, load, newton_solve  # noqa: E402
import lowD_dd  # noqa: E402

getcontext().prec = 50
TOL, BAR = 1e-26, Decimal("1e-20")
STALL, GROW = 0.7, 100.0
CAPS = dict(chord=30, broyden=40, nk=5)
PRODUCTS = 40


def fmax(h, l):
    v = float(np.abs(np.asarray(h) + np.asarray(l)).max())
    return v if np.isfinite(v) else float("inf")


def dec(h, l):
    return Decimal(float(h)) + Decimal(float(l))


class System:
    """residual and products of one target, steps by the base's LU; counts and times both"""

    def __init__(self, target, base, mutate=""):
        self.t, self.b, self.mutate = target, base, mutate
        self.n_res = self.n_prod = 0
        self.t_res = self.t_prod = 0.0

    def F(self, zh, zl):
        t0 = time.time()
        r = (self.b if self.mutate == "wrongD" else self.t).residual(zh, zl)
        self.n_res += 1
        self.t_res += time.time() - t0
        return np.asarray(r[0]), np.asarray(r[1])

    def step(self, rh, rl):
        """-J0^-1 r"""
        h, l = self.b.lu_solve(np.asarray(rh), np.asarray(rl))
        s = 1.0 if self.mutate == "sign" else -1.0
        return s * np.asarray(h), s * np.asarray(l)

    def J(self, zh, zl, vh, vl):
        t0 = time.time()
        r = self.t.jvp(zh, zl, np.asarray(vh), np.asarray(vl), mutate=2 if self.mutate == "jvp" else 0, cut=True)
        self.n_prod += 1
        self.t_prod += time.time() - t0
        return np.asarray(r[0]), np.asarray(r[1])


def chord(sy, zh, zl, log):
    Fh, Fl = sy.F(zh, zl)
    Fs = [fmax(Fh, Fl)]
    for _ in range(CAPS["chord"]):
        dh, dl = sy.step(Fh, Fl)
        th, tl = dd_add(zh, zl, dh, dl)
        Fh, Fl = sy.F(th, tl)
        Fs.append(fmax(Fh, Fl))
        log(f"    chord {len(Fs) - 1}: max|F| {Fs[-2]:.2e} -> {Fs[-1]:.2e}")
        if not Fs[-1] <= STALL * Fs[-2]:
            return zh, zl, Fs, False
        zh, zl = th, tl
        if Fs[-1] < TOL:
            return zh, zl, Fs, True
    return zh, zl, Fs, False


def broyden(sy, zh, zl, log):
    """Kelley's brsol: s_{n+1} = z / (1 - s_n.z / |s_n|^2), z = -B0^-1 F updated by the stored steps"""
    Fh, Fl = sy.F(zh, zl)
    Fs = [fmax(Fh, Fl)]
    sh, sl = sy.step(Fh, Fl)
    S, N = [], []
    best = (zh, zl)
    for _ in range(CAPS["broyden"]):
        s = np.asarray(sh) + np.asarray(sl)
        S.append(s)
        N.append(float(s @ s))
        zh, zl = dd_add(zh, zl, sh, sl)
        Fh, Fl = sy.F(zh, zl)
        Fs.append(fmax(Fh, Fl))
        log(f"    broyden {len(Fs) - 1}: max|F| {Fs[-2]:.2e} -> {Fs[-1]:.2e}")
        if Fs[-1] <= min(Fs):
            best = (zh, zl)
        if Fs[-1] < TOL:
            return zh, zl, Fs, True
        if not Fs[-1] <= GROW * Fs[0] or (len(Fs) > 12 and min(Fs[-8:]) > 0.5 * min(Fs[:-8])):
            break
        wh, wl = sy.step(Fh, Fl)
        for j in range(len(S) - 1):
            c = float(S[j] @ (np.asarray(wh) + np.asarray(wl))) / N[j]
            wh, wl = dd_add(wh, wl, c * S[j + 1], np.zeros_like(S[j]))
        q = 1.0 - float(S[-1] @ (np.asarray(wh) + np.asarray(wl))) / N[-1]
        sh, sl = np.asarray(wh) / q, np.asarray(wl) / q
    return (*best, Fs, False)


def nk(sy, zh, zl, log):
    Fh, Fl = sy.F(zh, zl)
    Fs = [fmax(Fh, Fl)]
    for _ in range(CAPS["nk"]):
        minus = lambda uh, ul: tuple(-x for x in sy.step(uh, ul))  # noqa: E731
        dh, dl, info = gcr(lambda uh, ul: sy.J(zh, zl, uh, ul), minus, -Fh, -Fl, max_products=PRODUCTS,
                           step_tol=1e-9, confirm=1, coef="f64")
        th, tl = dd_add(zh, zl, dh, dl)
        Fh2, Fl2 = sy.F(th, tl)
        Fs.append(fmax(Fh2, Fl2))
        ch = [float(f"{c:.1e}") for c in info["changes"]]
        log(f"    nk {len(Fs) - 1}: max|F| {Fs[-2]:.2e} -> {Fs[-1]:.2e}, {info['products']} products, gcr "
            f"{'converged' if info['converged'] else 'NOT converged'}, changes {ch}")
        if not Fs[-1] <= STALL * Fs[-2]:
            return zh, zl, Fs, False
        zh, zl, Fh, Fl = th, tl, Fh2, Fl2
        if Fs[-1] < TOL:
            return zh, zl, Fs, True
    return zh, zl, Fs, False


METHODS = dict(chord=chord, broyden=broyden, nk=nk)


def product_gate(s, zh, zl, log, mutate=""):
    rng = np.random.default_rng(1302)
    v = rng.standard_normal(len(zh)) * np.maximum(np.abs(np.asarray(zh)), 1e-6)
    e, o = 1e-12, np.zeros(len(zh))
    t0 = time.time()
    J = np.asarray(s.jvp(zh, zl, v, o, mutate=2 if mutate == "jvp" else 0, cut=True)[0])
    t1 = time.time()
    Fh, Fl = s.residual(zh, zl)
    t2 = time.time()
    Gh, Gl = s.residual(*(np.asarray(x) for x in dd_add(zh, zl, e * v, o)))
    dh, dl = dd_add(Gh, Gl, -np.asarray(Fh), -np.asarray(Fl))
    d = (np.asarray(dh) + np.asarray(dl)) / e
    rel = float(np.abs(J - d).max() / np.abs(d).max())
    ok = rel <= 1e-6
    log(f"product gate: jvp against the difference quotient {rel:.2e} (bar 1e-6): {'ok' if ok else 'FAIL'}; "
        f"product {t1 - t0:.1f} s, residual {t2 - t1:.1f} s")
    return ok


def run_point(label, base, target, start, ref, methods, log, mutate="", stop_at_first=False):
    rows = []
    for m in methods:
        sy = System(target, base, mutate)
        t0 = time.time()
        zh, zl, Fs, conv = METHODS[m](sy, np.array(start[0]), np.array(start[1]), log)
        miss = dec(zh[-1], zl[-1]) - ref
        ok = conv and abs(miss) <= BAR
        rate = (Fs[-1] / Fs[0]) ** (1 / max(len(Fs) - 1, 1)) if Fs[0] else float("nan")
        rows.append(dict(point=label, method=m, converged=conv, steps=len(Fs) - 1, F_start=f"{Fs[0]:.3e}", F_end=f"{min(Fs):.3e}",
                         mean_cut=f"{rate:.3e}", residuals=sy.n_res, products=sy.n_prod, wall_s=round(time.time() - t0, 1),
                         Delta_minus_stored=f"{miss:.3e}", verdict="PASS" if ok else "FAIL"))
        r = rows[-1]
        log(f"  {label} {m}: {r['verdict']}, |F| {r['F_start']} -> {r['F_end']} in {r['steps']} steps (mean cut {r['mean_cut']}), "
            f"{sy.n_res} residuals, {sy.n_prod} products, {r['wall_s']} s; Delta - stored {r['Delta_minus_stored']}")
        if stop_at_first and ok:
            break
    return rows


def selftest(a, log):
    """D 4, M 48: base D 4, targets D 4.001 and 4.02, each solved by Newton with its own Jacobians for the reference. Every
    start is a copy of the base. At 4.001 all three must pass; 4.02 is outside undamped Newton's reach from a copy, and
    all three must be reported as failed there"""
    f = os.path.join(HP, "data/lowD_states/lowD_D4.0000_M48.npz")
    zh, zl, meta = load(f)
    mk = lambda D: lowD_dd.make_solver(D, int(meta["M"]), nodes=list(meta["nodes"]), kt=int(meta.get("kt", 36)),  # noqa: E731
                                       kc=int(meta.get("kc", 60)), ks=int(meta.get("ks", 100)), threads=a.threads)
    base = mk(4.0)
    segs = [list(g) for g in base.plan(zh, zl, 1e-30, 0.05)]
    base.set_segs(segs)
    base.newton_mixed(zh, zl)
    good, seen = True, {}
    for D in (4.001, 4.02):
        t = mk(D)
        t.set_segs(segs)
        good &= product_gate(t, zh, zl, log, a.mutate)
        z = newton_solve(t, zh, zl, tol=1e-27, it_max=12, verbose=False, jac="f64", dd_finish=False)
        ref = dec(z[0][-1], z[1][-1])
        rows = run_point(f"D {D}", base, t, (zh, zl), ref, list(METHODS), log, a.mutate)
        seen[D] = {r["method"]: r["verdict"] for r in rows}
    good &= set(seen[4.001].values()) == {"PASS"} and set(seen[4.02].values()) == {"FAIL"}
    log(f"selftest: {'PASS' if good else 'FAIL'}")
    return 0 if good else 1


def walk_state(d, k):
    hits = [p for p in glob.glob(os.path.join(d, f"w{349 - k}s*_D*_M320.npz")) if not p.endswith("_ckpt.npz")
            and "r_D" not in os.path.basename(p)]
    if len(hits) != 1:
        raise SystemExit(f"k {k}: {len(hits)} states in {d}")
    return hits[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--walk")
    ap.add_argument("--base", type=int)
    ap.add_argument("--targets")
    ap.add_argument("--out")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--methods", default="chord,broyden,nk")
    ap.add_argument("--gate_only", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--mutate", default="", choices=["", "sign", "wrongD", "jvp"])
    a = ap.parse_args()
    log = lambda m: print(f"{time.strftime('%H:%M:%S', time.gmtime())} {m}", flush=True)  # noqa: E731
    if a.selftest:
        return selftest(a, log)
    import pilot
    from decimal import Decimal as Dc
    dk = lambda k: Dc(3) + Dc(k) / Dc(32000)  # noqa: E731
    chart = lambda z, m: pilot.Chart(*z, m, a.threads, 1.45e-3, 5.5, 0, 1e-30, 0.05, [list(g) for g in m["segs"]], None, log)  # noqa: E731
    ks = [int(k) for k in a.targets.split(",")]
    targets = {}
    for k in ks:
        zh, zl, m = load(walk_state(a.walk, k))
        assert Dc(repr(float(m["D"]))) == dk(k), (k, m["D"])
        ref = dec(zh[-1], zl[-1])
        t = chart((zh, zl), m)
        s2, s3, s4 = (load(walk_state(a.walk, k + j)) for j in (2, 3, 4))
        sh, sl, _ = pilot.extrapolate_quad(s2[0], s2[1], float(s2[2]["D"]), s3[0], s3[1], float(s3[2]["D"]), s4[0], s4[1],
                                           float(s4[2]["D"]), float(m["D"]))
        log(f"k {k}, D {m['D']}: stored |F| {fmax(*t.s.residual(zh, zl)):.2e}, start |F| {fmax(*t.s.residual(sh, sl)):.2e}")
        targets[k] = (t, (sh, sl), ref)
    k0 = ks[0]
    if not product_gate(targets[k0][0].s, *targets[k0][1], log):
        return 1
    if a.gate_only:
        return 0
    zh, zl, m = load(walk_state(a.walk, a.base))
    b = chart((zh, zl), m)
    for k in ks:
        log(f"copy start: the base's state at k {k} has |F| {fmax(*targets[k][0].s.residual(zh, zl)):.2e}")
    t0 = time.time()
    b.s.newton_mixed(zh, zl)
    log(f"base k {a.base}, D {m['D']}: Jacobian and LU in {time.time() - t0:.0f} s")
    rows = []
    for k in ks:
        t, start, ref = targets[k]
        rows += [dict(base=a.base, k=k, D=str(dk(k)), distance=a.base - k, **r) for r in
                 run_point(f"k {k}", b.s, t.s, start, ref, a.methods.split(","), log)]
        with open(a.out, "w", newline="") as f:
            w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    log(f"wrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
