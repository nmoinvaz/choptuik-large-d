#!/usr/bin/env python3
"""rest_kick.py: does a small pulse from the center move the reversal that ends a rest (#1326; notes/REST_KICK.md)?

    rest_kick.py run   --in=SOL --out=DIR --J=120 [--sol=2] [--piece=0] [--amp=1e-6] [--t0=0:10] [--step=0.5]
                      [--amps=1,2,4,-1|none] [--stop=MINUTES]
    rest_kick.py places --in=SOL --out=DIR --J=120          (more places, the pulses' own mass, a width fixed in r)
    rest_kick.py push  --in=SOL [--forecast]                 (one long push, against the pulses' curve)
    rest_kick.py table --dir=DIR [--out=data]                 (data/rest_kick*.csv)
    rest_kick.py check [--data=data] [--mutate=sign|linear|grid|plant|late|push]      (exit 1 on a missed bar)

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
import glob
import os
import sys
import time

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
STEP = 0.5                              # the time step over the least node spacing times 4
AMPS = (1, 2, 4, -1)                    # the finite pulses, in units of --amp
CI = 1e-30                              # the imaginary amplitude
FIELDS = ("sol", "J", "kind", "k", "phi0", "x0", "amp", "tau0", "u0", "g0", "z1", "z2", "shift", "dshift_damp",
          "light_lo", "light", "light_hi", "seen", "du_center", "expected", "z1")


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


def bump(f, x0, amp, sigma=SIGMA):
    return amp * np.exp(-((f.x - x0) / sigma) ** 2)


def energy(f, st, x0, sigma):
    """the mass the pulse has of its own, over the cone's radius and amp^2: the even part of half of 2m/r at the edge"""
    F, ls, _ = st
    a = 1e-4
    half = [f.rhs(F + bump(f, x0, m * a, sigma))[2][-1] / 2 for m in (1, -1, 0)]
    return ((half[0] + half[1]) / 2 - half[2]) / a ** 2


def places(folder, out, J, sol=2, piece=0, ks=range(TIMES), step=STEP):
    """the linear shift per amp, the pulse's own mass and the arrival at the center for more places, and for a width fixed in r"""
    f = A.Flow(J, step)
    F = B.data(folder, sol, f, 1.0, piece)
    z1, z2 = reversals(f, F)
    st, rows = (F, 0.0, 0.0), []
    path = os.path.join(out, f"places_s{sol}_J{J}.csv")
    names = ("sol", "J", "k", "phi0", "tau0", "x0", "sigma", "width", "z2", "dshift_damp", "light", "energy")
    middle = z1 + 2.5 / TIMES * (z2 - z1)           # where the width fixed in r equals the width fixed in x
    for k in ks:
        phi0 = (k + 0.5) / TIMES
        st = to_tau(f, st, z1 + phi0 * (z2 - z1))
        Fk, ls, u = st
        cases = [(x0, SIGMA, "x") for x0 in (0.1, 0.15, 0.2, 0.3, 0.5, 0.9)]
        wide = SIGMA * np.exp(-ls - middle)
        if 0.015 <= wide <= 0.15:
            cases += [(x0, wide, "r") for x0 in (0.1, 0.5, 0.9)]
        _, hit, tr, _ = run_on(f, st, 1.0, [c[0] for c in cases], trace=True)
        for (x0, sigma, width), light in zip(cases, hit):
            zc = run_on(f, (Fk + bump(f, x0, 1j * CI, sigma), ls + 0j, u + 0j))[0]
            rows.append(dict(sol=sol, J=J, k=k, phi0=f"{phi0:.3f}", tau0=f"{-ls:.9f}", x0=x0, sigma=f"{sigma:.6f}", width=width,
                             z2=f"{zc[0]:.9f}", dshift_damp=f"{(zc[3] - zc[4] / zc[2]) / CI:.9e}", light=f"{light:.6f}",
                             energy=f"{energy(f, st, x0, sigma):.6e}"))
        with open(path, "w", newline="", encoding="utf-8") as h:
            w = csv.DictWriter(h, names, lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print(f"  t0 {k} done", flush=True)


def reversals(f, F, ls=0.0):
    """tau of the first two zeros of g on the cone"""
    st = (F, float(ls), 0.0)
    z1 = run_on(f, st)[0][0]
    st = to_tau(f, st, z1 + 0.05)
    return z1, run_on(f, st)[0][0]


def run(folder, out, J, sol=2, piece=0, amp=1e-6, ks=range(TIMES), step=STEP, amps=AMPS, stop=90.0):
    f = A.Flow(J, step)
    began = time.time()
    F = B.data(folder, sol, f, 1.0, piece)
    z1, z2 = reversals(f, F)
    print(f"solution {sol}, J {J}: reversals at tau {z1:.6f} and {z2:.6f}, apart {z2 - z1:.6f} (half period {B.Stored(os.path.join(folder, B.FILES[sol])).half:.6f})",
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

    # the edge a little off the cone: how far the next reversal moves when the cone is taken wrong
    d = 1e-6
    z = reversals(f, B.data(folder, sol, f, 1 + d, piece), np.log1p(d))[1] if amps else np.nan
    row(kind="ray", k=-1, amp=f"{d:.1e}", z2=f"{z2:.9f}", shift=f"{z - z2:.9e}") if amps else None
    for k in ks:
        if time.time() - began > 60 * stop:
            raise SystemExit(f"stopped by --stop={stop} minutes before t0 {k}")
        phi0 = (k + 0.5) / TIMES
        st = to_tau(f, st, z1 + phi0 * (z2 - z1))
        Fk, ls, u = st
        g0 = gval(f, Fk, ls)
        base = dict(k=k, phi0=f"{phi0:.3f}", tau0=f"{-ls:.9f}", u0=f"{u:.12f}", g0=f"{g0:.6f}")
        rays = [min(max(x + d, 0), 0.999) for x in PLACES for d in (-SIGMA, 0.0, SIGMA)]
        zero, hit, tr, cen = run_on(f, st, 1.0 if amps else 0.1, rays if amps else (), trace=True)
        hit = hit if amps else np.full(len(rays), np.nan)
        tau, uz, slope = zero[:3]
        base["z2"] = f"{tau:.9f}"
        dg = np.gradient(tr[:, 1], tr[:, 0])
        for i, x0 in enumerate(PLACES):
            zc, _, trc, cc = run_on(f, (Fk + bump(f, x0, 1j * CI), ls + 0j, u + 0j), 1.0 if amps else 0.1, trace=True)
            d = (zc[3] - zc[4] / zc[2]) / CI
            n = min(len(tr), len(trc))
            D = (trc[:n, 3] + dg[:n] * trc[:n, 2]) / CI
            made = np.abs(D) * np.exp(-GROW * (tr[:n, 0] - tau))     # the growing part this change of g would be
            upto = tr[:n, 0] <= tau - 0.5
            seen = tr[:n, 0][upto][np.argmax(made[upto] > 0.1 * made[upto].max())] if upto.sum() > 20 else np.nan
            moved = [(c[0], c[1] / CI) for c in cc if c[0] > u]
            row(**base, kind="linear", x0=x0, amp=0, dshift_damp=f"{d:.9e}", light_lo=f"{hit[3 * i]:.6f}",
                light=f"{hit[3 * i + 1]:.6f}", light_hi=f"{hit[3 * i + 2]:.6f}", seen=f"{seen:.6f}",
                du_center=f"{moved[-1][1]:.6e}" if moved else "")
            for j in range(0, n, 20):
                profiles.append((sol, J, k, x0, f"{tr[j, 0]:.6f}", f"{D[j]:.6e}"))
            for m in amps:
                z = run_on(f, (Fk + bump(f, x0, m * amp), ls, u))[0]
                row(**base, kind="pulse", x0=x0, amp=f"{m * amp:.3e}", shift=f"{z[0] - tau:.9e}")
        if not amps:                      # the grid comparison needs the slopes only
            print(f"  t0 {k}: d shift/d amp "
                  + " ".join(f"{float(r['dshift_damp']):+.3f}" for r in rows if r["kind"] == "linear" and r["k"] == k), flush=True)
            continue
        kappa = f.dt / 4
        Fp, lsp, _ = part(f, st, 0.25)
        z = run_on(f, (Fp, ls, u))[0]
        row(**base, kind="plant", amp=f"{kappa:.3e}", shift=f"{z[0] - tau:.9e}", expected=f"{lsp - ls:.9e}")
        print(f"  t0 {k}: tau {-ls:.4f}, g {g0:+.3f}, d shift/d amp "
              + " ".join(f"{float(r['dshift_damp']):+.3f}" for r in rows if r["kind"] == "linear" and r["k"] == k), flush=True)
    # the control: a pulse just before the next reversal, whose light cannot reach the center in time
    for lead in (0.05,) if amps else ():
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


RATES = {2: 2.877418, 3: 3.092527}      # the fastest growing mode in tau (notes/CASCADE_DD.md; the flow program's table)
PAIRS = {2: (120, 160), 3: (240, 320)}  # the two grids of each solution
LARGE = 0.01                            # a finite pulse whose shift passes this is not small
FLOOR = {2: 1e-9, 3: 1e-6}              # a smaller shift is round-off that has grown with the mode
DATA = os.path.join(HERE, "data")


def read(path):
    with open(path, encoding="utf-8") as h:
        return list(csv.DictReader(h))


def write(path, names, rows):
    with open(path, "w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, names, lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {os.path.basename(path)}: {len(rows)} rows")


def table(folder, out):
    """data/rest_kick.csv, rest_kick_places.csv and rest_kick_profile.csv from a folder of runs"""
    rows, seen, places_, prof = [], set(), [], []
    for path in sorted(glob.glob(os.path.join(folder, "kick_*.csv"))):
        if path.endswith("_profile.csv"):
            # one place in time for each solution's finer grid
            prof += [r for r in read(path) if r["k"] == "2" and int(r["J"]) == PAIRS[int(r["sol"])][1]]
            continue
        for r in read(path):
            key = tuple(r[n] for n in ("sol", "J", "kind", "k", "x0", "amp"))
            if key not in seen:
                seen.add(key)
                rows.append(r)
    for path in sorted(glob.glob(os.path.join(folder, "places_*.csv"))):
        places_ += read(path)
    order = ("linear", "pulse", "plant", "late", "ray")
    rows.sort(key=lambda r: (int(r["sol"]), int(r["J"]), int(r["k"]), order.index(r["kind"]), float(r["x0"] or 0),
                             float(r["amp"] or 0)))
    write(os.path.join(out, "rest_kick.csv"), FIELDS, rows)
    if places_:
        write(os.path.join(out, "rest_kick_places.csv"), list(places_[0]), places_)
    write(os.path.join(out, "rest_kick_profile.csv"), ("sol", "J", "k", "x0", "tau", "dg_damp"), prof)


def check(data, mutate=""):
    rows = read(os.path.join(data, "rest_kick.csv"))
    for r in rows:
        for n in ("sol", "J", "k"):
            r[n] = int(r[n])
    missed = []

    def judge(name, values, bar):
        bad = [(v, key) for v, key in values if not v <= bar]
        worst = max(values, key=lambda v: v[0]) if values else (float("nan"), None)
        print(f"{'FAIL' if bad or not values else 'pass'} {name}: {len(values) - len(bad)} of {len(values)} within {bar:g}, "
              f"worst {worst[0]:.2g} at {worst[1]}")
        if bad or not values:
            missed.append(name)

    lin = {(r["sol"], r["J"], r["k"], r["x0"]): float(r["dshift_damp"]) for r in rows if r["kind"] == "linear"}
    pulse = {}                                  # (sol, J, k, x0) -> {amp: shift}
    for r in rows:
        if r["kind"] == "pulse":
            pulse.setdefault((r["sol"], r["J"], r["k"], r["x0"]), {})[float(r["amp"])] = float(r["shift"])
    linear, odd, slope, unjudged, large = [], [], [], [], 0
    for key, got in pulse.items():
        judged = False
        for a in sorted(v for v in got if v > 0):
            if not (2 * a in got or 4 * a in got or -a in got):
                continue
            family = {m: got[m * a] for m in (1, 2, 4, -1) if m * a in got}
            if not all(abs(v) <= LARGE for v in family.values()):       # nan: the reversal is gone
                large += 1
                continue
            if abs(family[1]) < FLOOR[key[0]]:
                continue
            if mutate == "sign" and -1 in family:
                family[-1] = -family[-1]
            if mutate == "linear" and 4 in family:
                family[4] *= 1.1
            linear += [(abs(family[m] / (m * family[1]) - 1), key + (m,)) for m in (2, 4) if m in family]
            odd += [(abs(family[-1] / family[1] + 1), key)] if -1 in family else []
            slope.append((abs(lin[key] * a / family[1] - 1), key))
            judged = True
        if not judged and max(got) > 0:
            unjudged.append(key)
    print(f"{large} sets of pulses move the reversal by more than {LARGE} and are not judged; a set below {FLOOR} is not judged")
    judge("linear over a factor 2 and 4 in size", linear, 0.05)
    judge("the opposite pulse gives the opposite shift", odd, 0.05)
    judge("the imaginary amplitude gives the finite pulse's slope", slope, 0.05)
    judge("every place and time with |d shift/d amp| of 1 or more has a set of small pulses",
          [(float(key in unjudged), key) for key in pulse if len(pulse[key]) > 1 and abs(lin[key]) >= 1], 0.5)
    for sol, (lo, hi) in PAIRS.items():
        pairs = []
        for (s_, J, k, x0), d in lin.items():
            if s_ == sol and J == hi and (sol, lo, k, x0) in lin:
                d = d * (1.1 if mutate == "grid" else 1.0)
                pairs.append((abs(lin[sol, lo, k, x0] / d - 1), (sol, k, x0)))
        judge(f"solution {sol}: J {lo} and {hi} agree", pairs, 0.05)
    judge("the planted shift comes back", [(abs(float(r["shift"]) / (float(r["expected"]) * (1.01 if mutate == "plant" else 1))
                                                - 1), (r["sol"], r["J"], r["k"])) for r in rows if r["kind"] == "plant"], 1e-3)
    late = []
    for r in rows:
        if r["kind"] == "late":
            same = [abs(v[float(r["amp"])]) for key, v in pulse.items()
                    if key[:2] == (r["sol"], r["J"]) and key[3] == r["x0"] and float(r["amp"]) in v]
            if same:
                got = max(same) if mutate == "late" else abs(float(r["shift"]))
                late.append((got / max(same), (r["sol"], r["J"], r["x0"])))
    judge("a pulse just before the reversal gives almost none (of the largest shift)", late, 0.05)
    got = read(os.path.join(data, "rest_kick_push.csv"))
    judge("one long push moves the reversal by the integral of the short pulses' curve",
          [(abs(float(r["shift"]) / (float(r["forecast"]) * (1.2 if mutate == "push" else 1)) - 1), ("J", r["J"])) for r in got],
          0.10)
    print("PASS" if not missed else f"FAIL: {len(missed)} bars missed")
    return 1 if missed else 0


def numbers(data):
    """data/rest_kick_numbers.csv: what the note quotes"""
    rows = read(os.path.join(data, "rest_kick.csv"))
    plc = read(os.path.join(data, "rest_kick_places.csv"))
    out = []
    for sol, (lo, hi) in PAIRS.items():
        lin = {(int(r["k"]), float(r["x0"])): r for r in rows if r["kind"] == "linear" and r["sol"] == str(sol) and r["J"] == str(hi)}
        for (k, x0), r in sorted(lin.items()):
            d, z2, tau0 = float(r["dshift_damp"]), float(r["z2"]), float(r["tau0"])
            z1 = float(next(v["z1"] for v in rows if v["sol"] == str(sol) and v["J"] == str(hi)))
            light = float(r["light"]) if r["light"] != "nan" else np.nan
            centre = float(lin[k, PLACES[0]]["dshift_damp"])
            out.append(dict(sol=sol, J=hi, k=k, phi0=r["phi0"], x0=x0, dshift_damp=f"{d:.6e}",
                            part_damp=f"{np.expm1(-GROW * d * 1e-9) / 1e-9:.6e}", light=f"{light:.4f}",
                            phi_light=f"{(light - z1) / (z2 - z1):.4f}", over_rest_rate=f"{d * np.exp(-GROW * (z2 - tau0)):.6e}",
                            over_mode_rate=f"{d * np.exp(-RATES[sol] * (z2 - tau0)):.6e}",
                            centre_over_this=f"{abs(centre / d):.4g}"))
    write(os.path.join(data, "rest_kick_numbers.csv"), list(out[0]), out)
    ratios = []
    at = {(r["J"], r["k"], r["x0"], r["width"]): r for r in plc}
    for (J, k, x0, width), r in at.items():
        centre = at[J, k, "0.1", width]
        d, dc = float(r["dshift_damp"]), float(centre["dshift_damp"])
        mass = np.sqrt(abs(float(r["energy"]) / float(centre["energy"])))
        ratios.append(dict(sol=r["sol"], J=J, k=k, phi0=r["phi0"], x0=x0, width=width, sigma=r["sigma"], dshift_damp=f"{d:.6e}",
                           energy=r["energy"], centre_over_this_height=f"{abs(dc / d):.4g}",
                           centre_over_this_mass=f"{abs(dc / d) * mass:.4g}", light=r["light"]))
    ratios.sort(key=lambda r: (int(r["J"]), int(r["k"]), r["width"], float(r["x0"])))
    write(os.path.join(data, "rest_kick_ratios.csv"), list(ratios[0]), ratios)
    # how the change of g grows along the cone, and what of it is there at once
    prof, growth = read(os.path.join(data, "rest_kick_profile.csv")), []
    for sol in sorted({r["sol"] for r in prof}):
        for x0 in sorted({r["x0"] for r in prof if r["sol"] == sol}):
            p_ = np.array([(float(r["tau"]), float(r["dg_damp"])) for r in prof if r["sol"] == sol and r["x0"] == x0])
            mine = next(r for r in out if r["sol"] == int(sol) and r["k"] == 2 and r["x0"] == float(x0))
            z2 = float(next(v["z2"] for v in rows if v["sol"] == sol and v["J"] == str(PAIRS[int(sol)][1]) and v["k"] == "2"))
            i = np.searchsorted(p_[:, 0], z2 - 1.0)
            growth.append(dict(sol=sol, k=2, x0=x0, tau0=f"{p_[0, 0]:.4f}", dg_at_once=f"{p_[0, 1]:.4e}", tau=f"{p_[i, 0]:.4f}",
                               dg_later=f"{p_[i, 1]:.4e}", rate=f"{np.log(abs(p_[i, 1] / p_[0, 1])) / (p_[i, 0] - p_[0, 0]):.4f}",
                               light=mine["light"]))
    write(os.path.join(data, "rest_kick_growth.csv"), list(growth[0]), growth)


PUSH = (1.5, 3.5, 1e-5)                 # a long push at the center: from tau, to tau, its whole size


def window(tau):
    """the push per unit tau, of integral 1: sin^2 over PUSH's two units"""
    a, b, _ = PUSH
    return np.where((tau > a) & (tau < b), 2 / (b - a) * np.sin(np.pi * (np.clip(tau, a, b) - a) / (b - a)) ** 2, 0.0)


def forecast_push(data, J=160, kind="cubic"):
    """the shift by the long push as the integral of the short pulses' curve d shift/d amp against tau0 (an impulse sensitivity
    function; Hajimiri and Lee 1998), solution 2, x0 = 0.1: ln|d| interpolated between the times where d has one sign"""
    from scipy.interpolate import CubicSpline, PchipInterpolator
    rows = [r for r in read(os.path.join(data, "rest_kick.csv"))
            if r["kind"] == "linear" and r["sol"] == "2" and r["J"] == str(J) and r["x0"] == "0.1" and 1 <= int(r["k"]) <= 8]
    t = np.array([float(r["tau0"]) for r in rows])
    d = np.array([float(r["dshift_damp"]) for r in rows])
    assert np.all(d < 0) and t[0] < PUSH[0] and t[-1] > PUSH[1]
    ln = np.log(-d)
    fit = {"cubic": CubicSpline(t, ln), "pchip": PchipInterpolator(t, ln), "linear": lambda v: np.interp(v, t, ln)}[kind]
    v = np.linspace(PUSH[0], PUSH[1], 20001)
    y = -np.exp(fit(v)) * window(v)
    return PUSH[2] * float(((y[1:] + y[:-1]) / 2 * np.diff(v)).sum())


def push(folder, data, J=160, step=STEP):
    """run the long push: at every step phi gets PUSH's size times window(tau) d tau times the center pulse's shape"""
    f = A.Flow(J, step)
    F = B.data(folder, 2, f, 1.0, 0)
    z1, z2 = reversals(f, F)
    st = (F, 0.0, 0.0)
    g, zeros = gval(f, F, 0.0), 0
    while zeros < 2:
        new = part(f, st, 1.0)
        tau, dtau = -(st[1] + new[1]) / 2, st[1] - new[1]
        new = (new[0] + bump(f, PLACES[0], PUSH[2] * float(window(tau)) * dtau), new[1], new[2])
        gn = gval(f, *new[:2])
        if np.sign(gn) != np.sign(g):
            zeros += 1
            if zeros == 2:
                # the push is over, so the step to the zero is the flow's own
                assert tau > PUSH[1]
                z = -zero_of_g(f, st, g, gval(f, *part(f, st, 1.0)[:2]))[0][1]
        st, g = new, gn
    row = dict(J=J, tau_from=PUSH[0], tau_to=PUSH[1], amp=PUSH[2], z2=f"{z2:.9f}", shift=f"{z - z2:.9e}",
               forecast=f"{forecast_push(data, J):.9e}")
    write(os.path.join(data, "rest_kick_push.csv"), list(row), [row])


def main(argv):
    opt = dict(a[2:].split("=", 1) for a in argv[1:] if a.startswith("--") and "=" in a)
    cmd = argv[0] if argv else ""
    if cmd == "run":
        lo, hi = (int(v) for v in opt.get("t0", f"0:{TIMES}").split(":"))
        os.makedirs(opt["out"], exist_ok=True)
        run(opt["in"], opt["out"], int(opt.get("J", 120)), int(opt.get("sol", 2)), int(opt.get("piece", 0)),
            float(opt.get("amp", 1e-6)), range(lo, hi), float(opt.get("step", STEP)),
            tuple(float(v) for v in opt["amps"].split(",") if v != "none") if "amps" in opt else AMPS, float(opt.get("stop", 90)))
        return 0
    if cmd == "places":
        lo, hi = (int(v) for v in opt.get("t0", f"0:{TIMES}").split(":"))
        os.makedirs(opt["out"], exist_ok=True)
        places(opt["in"], opt["out"], int(opt.get("J", 120)), int(opt.get("sol", 2)), int(opt.get("piece", 0)), range(lo, hi),
               float(opt.get("step", STEP)))
        return 0
    if cmd == "table":
        out = opt.get("out", DATA)
        os.makedirs(out, exist_ok=True)
        table(opt["dir"], out)
        numbers(out)
        return 0
    if cmd == "push":
        if "--forecast" in argv:
            for J in (120, 160):
                print(f"J {J}: " + ", ".join(f"{k} {forecast_push(DATA, J, k):+.6e}" for k in ("cubic", "pchip", "linear")))
        else:
            push(opt["in"], opt.get("data", DATA), int(opt.get("J", 160)))
        return 0
    if cmd == "check":
        return check(opt.get("data", DATA), opt.get("mutate", ""))
    raise SystemExit(__doc__)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
