#!/usr/bin/env python3
"""rest_kick.py: does a small pulse from the center move the reversal that ends a rest (#1326; notes/REST_KICK.md)?

    rest_kick.py run   --in=SOL --out=DIR --J=120 [--sol=2] [--piece=0] [--amp=1e-6] [--t0=0:10] [--step=2]
    rest_kick.py table --dir=DIR [--out=data]                 (data/rest_kick.csv, rest_kick_profile.csv)
    rest_kick.py check [--data=data] [--mutate=sign|linear|grid|plant|late|step]      (exit 1 on a missed bar)

SOL is the folder sol/ of the raw data I1326-flow-low-mm5 (choptuik-large-d-raw).  A stored solution is given on an outgoing null
cone from the center to the past light cone of the singularity, at r = R.  So aim_tune.py's flow (aim_tune_d4.py at D = 4), started
with its edge s = 1, has the past light cone as its edge: the edge is an ingoing light ray, no domain is cut, and

    g = sqrt 2 d phi / d ln r  on the edge = sqrt 2 (d phi_edge/d tau') / (d ln s/d tau')

is the cone's rate of the field.  Its zeros are the reversals.  tau = -ln s is the place on the cone, and the run's central time u
is the time: the light that leaves the center at u reaches the cone at tau(u).

A pulse amp exp(-((x - x0)/sigma)^2), x = r/s, is added to phi on the cone u = u0 where the edge is at tau0, and the zero of g that
comes next is compared with the run without it.  phi0 = (tau0 - z1)/(z2 - z1) is the place of tau0 between the reversal before and
the reversal after.  The linear coefficient d(shift)/d(amp) comes from an imaginary amplitude (Squire and Trapp 1998).  The planted
case replaces the state by the state a short time kappa later, which moves every later reversal by exactly ln s(u0 + ...) - ln s(u0).
"""
import csv
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np                      # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import aim_tune as A                    # noqa: E402
import aim_tune_d4 as B                 # noqa: E402

N = A.N
S3 = np.sqrt(3.0)
GROW = 2 * (S3 - 1)                     # the rate in tau of the part that ends a rest (notes/REST_PARTS.md)
SIGMA = 0.05
PLACES = (0.1, 0.5, 0.9)                # pulse near the center, half way, just inside the cone
TIMES = 10
CI = 1e-30                              # the imaginary amplitude
FIELDS = ("sol", "J", "kind", "k", "phi0", "x0", "amp", "tau0", "u0", "g0", "z1", "z2", "shift", "dshift_damp",
          "light_lo", "light", "light_hi", "seen", "du_center", "expected")


def gval(f, F, ls):
    k, b, _ = f.rhs(F)
    return np.sqrt(2) * k[-1] / (-b)


def part(f, st, t):
    """the state a fraction t of a step on"""
    F, ls, u = st
    return f.step(F, ls, u, t * f.dt)[:3]


def secant(fun, f0, f1):
    a, fa, b, fb = 0.0, f0, 1.0, f1
    for _ in range(40):
        t = b - fb * (b - a) / (fb - fa)
        ft = fun(t)
        a, fa, b, fb = b, fb, t, ft
        if abs(b - a) < 1e-12 or fa == fb:
            break
    return b


def to_tau(f, st, tau):
    """run to the place tau on the cone"""
    while True:
        new = part(f, st, 1.0)
        if -new[1].real >= tau:
            t = secant(lambda t: -part(f, st, t)[1].real - tau, -st[1].real - tau, -new[1].real - tau)
            return part(f, st, t)
        st = new


def zero_of_g(f, st, g0, g1):
    """the state at the zero of g inside the next step, and dg/dtau there"""
    t = secant(lambda t: gval(f, *part(f, st, t)[:2]).real, g0.real, g1.real)
    at, lo, hi = part(f, st, t), part(f, st, t - 0.02), part(f, st, t + 0.02)
    slope = (gval(f, *hi[:2]).real - gval(f, *lo[:2]).real) / (lo[1].real - hi[1].real)
    return at, gval(f, *at[:2]), slope


def speed(f, F):
    """w(x) - b x on the grid: a light ray toward the center has dx/dtau' = -(w - b x)"""
    Fx = f.D @ F
    w = (N - 1) / 2 * (f.Aw @ np.exp(f.x2 * (f.A1 @ (Fx * Fx))))
    return (w - w[-1] * f.x).real


def run_on(f, st, stop_after=0.0, rays=(), trace=False):
    """from st to the next zero of g (and stop_after in tau past it).  Returns the zero (tau, u, dg/dtau, Im tau, Im g), the places
    on the cone where each ray from x in rays reaches the center, the trace (tau, g, Im ls, Im g) and the central times of the zeros of
    d phi/dx at the center."""
    g = gval(f, *st[:2])
    c = f.cen(st[0])
    zero, out, cen = None, [], []
    x = np.array(rays, float)
    hit = np.full(len(x), np.nan)
    start = -st[1].real
    while True:
        if trace:
            out.append((-st[1].real, g.real, st[1].imag, g.imag))
        new = part(f, st, 1.0)
        gn, cn = gval(f, *new[:2]), f.cen(new[0])
        if zero is None and np.sign(gn.real) != np.sign(g.real):
            at, ga, slope = zero_of_g(f, st, g, gn)
            zero = (-at[1].real, at[2].real, slope, -at[1].imag, ga.imag)
        if np.sign(cn.real) != np.sign(c.real):
            cen.append((st[2].real + (new[2].real - st[2].real) * c.real / (c.real - cn.real),
                        (st[2].imag + (new[2].imag - st[2].imag) * c.real / (c.real - cn.real))
                        - (cn.imag * c.real - c.imag * cn.real) / (c.real - cn.real) ** 2 * (new[2].real - st[2].real)))
        if len(x):
            v = speed(f, st[0])
            mid = np.clip(x - f.dt / 2 * np.interp(x, f.x, v), 0, 1)
            nx = x - f.dt * np.interp(mid, f.x, v)
            done = (nx <= 0) & np.isnan(hit)
            hit[done] = -new[1].real
            x = np.maximum(nx, 0)
        st, g, c = new, gn, cn
        if not np.isfinite(g.real) or -st[1].real > start + 12:
            break
        if zero is not None and -st[1].real > zero[0] + stop_after and not np.isnan(hit).any():
            break
    return zero, hit, np.array(out), cen


def bump(f, x0, amp):
    return amp * np.exp(-((f.x - x0) / SIGMA) ** 2)


def reversals(f, F):
    """tau of the first two zeros of g on the cone"""
    st = (F, 0.0, 0.0)
    z1 = run_on(f, st)[0][0]
    st = to_tau(f, st, z1 + 0.05)
    return z1, run_on(f, st)[0][0]


def run(folder, out, J, sol=2, piece=0, amp=1e-6, ks=range(TIMES), step=B.STEP):
    f = A.Flow(J, step)
    F = B.data(folder, sol, f, 1.0, piece)
    z1, z2 = reversals(f, F)
    print(f"solution {sol}, J {J}: reversals at tau {z1:.6f} and {z2:.6f}, apart {z2 - z1:.6f} (half period {B.DELTA[sol] / 2:.6f})",
          flush=True)
    path = os.path.join(out, f"kick_s{sol}_J{J}{'' if ks == range(TIMES) else f'_k{ks[0]}'}.csv")
    prof = path[:-4] + "_profile.csv"
    rows, profiles = [], []
    st = (F, 0.0, 0.0)

    def row(**kw):
        rows.append({n: kw.get(n, "") for n in FIELDS} | dict(sol=sol, J=J, z1=f"{z1:.9f}"))
        with open(path, "w", newline="", encoding="utf-8") as h:
            w = csv.DictWriter(h, FIELDS, lineterminator="\n")
            w.writeheader()
            w.writerows(rows)

    for k in ks:
        phi0 = (k + 0.5) / TIMES
        st = to_tau(f, st, z1 + phi0 * (z2 - z1))
        Fk, ls, u = st
        g0 = gval(f, Fk, ls)
        base = dict(k=k, phi0=f"{phi0:.3f}", tau0=f"{-ls:.9f}", u0=f"{u:.12f}", g0=f"{g0:.6f}")
        rays = [min(max(x + d, 0), 0.999) for x in PLACES for d in (-SIGMA, 0.0, SIGMA)]
        zero, hit, tr, cen = run_on(f, st, 1.0, rays, trace=True)
        tau, uz, slope = zero[:3]
        base["z2"] = f"{tau:.9f}"
        dg = np.gradient(tr[:, 1], tr[:, 0])
        for i, x0 in enumerate(PLACES):
            zc, _, trc, cc = run_on(f, (Fk + bump(f, x0, 1j * CI), ls + 0j, u + 0j), 1.0, trace=True)
            d = (zc[3] - zc[4] / zc[2]) / CI
            n = min(len(tr), len(trc))
            D = (trc[:n, 3] + dg[:n] * trc[:n, 2]) / CI
            upto = tr[:n, 0] <= tau
            seen = tr[:n, 0][upto][np.argmax(np.abs(D[upto]) > 0.1 * np.abs(D[upto]).max())]
            moved = [(c[0], c[1] / CI) for c in cc if c[0] > u]
            row(**base, kind="linear", x0=x0, amp=0, dshift_damp=f"{d:.9e}", light_lo=f"{hit[3 * i]:.6f}",
                light=f"{hit[3 * i + 1]:.6f}", light_hi=f"{hit[3 * i + 2]:.6f}", seen=f"{seen:.6f}",
                du_center=f"{moved[-1][1]:.6e}" if moved else "")
            for j in range(0, n, 20):
                profiles.append((sol, J, k, x0, f"{tr[j, 0]:.6f}", f"{D[j]:.6e}"))
            for m in (1, 2, 4, -1):
                z = run_on(f, (Fk + bump(f, x0, m * amp), ls, u))[0]
                row(**base, kind="pulse", x0=x0, amp=f"{m * amp:.3e}", shift=f"{z[0] - tau:.9e}")
        kappa = f.dt / 4
        Fp, lsp, _ = part(f, st, 0.25)
        z = run_on(f, (Fp, ls, u))[0]
        row(**base, kind="plant", amp=f"{kappa:.3e}", shift=f"{z[0] - tau:.9e}", expected=f"{lsp - ls:.9e}")
        print(f"  t0 {k}: tau {-ls:.4f}, g {g0:+.3f}, d shift/d amp "
              + " ".join(f"{float(r['dshift_damp']):+.3f}" for r in rows if r["kind"] == "linear" and r["k"] == k), flush=True)
    # the control: a pulse just before the next reversal, whose light cannot reach the center in time
    for lead in (0.05,):
        st = to_tau(f, (F, 0.0, 0.0), z2 - lead)
        Fk, ls, u = st
        ref = run_on(f, st)[0][0]
        for x0 in PLACES:
            z = run_on(f, (Fk + bump(f, x0, amp), ls, u))[0]
            row(kind="late", k=-1, phi0=f"{1 - lead / (z2 - z1):.3f}", x0=x0, amp=f"{amp:.3e}", tau0=f"{-ls:.9f}", u0=f"{u:.12f}",
                z2=f"{ref:.9f}", shift=f"{z[0] - ref:.9e}")
    with open(prof, "w", newline="", encoding="utf-8") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(("sol", "J", "k", "x0", "tau", "dg_damp"))
        w.writerows(profiles)


def main(argv):
    opt = dict(a[2:].split("=", 1) for a in argv[1:] if a.startswith("--") and "=" in a)
    cmd = argv[0] if argv else ""
    if cmd == "run":
        lo, hi = (int(v) for v in opt.get("t0", f"0:{TIMES}").split(":"))
        os.makedirs(opt["out"], exist_ok=True)
        run(opt["in"], opt["out"], int(opt.get("J", 120)), int(opt.get("sol", 2)), int(opt.get("piece", 0)),
            float(opt.get("amp", 1e-6)), range(lo, hi), float(opt.get("step", B.STEP)))
        return 0
    raise SystemExit(__doc__)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
