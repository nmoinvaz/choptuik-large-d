#!/usr/bin/env python3
"""rest_unequal.py: what does the center carry through a reversal: does a pulse in the rest before change the course after it, or only
the size of the reversal (#1326; notes/REST_UNEQUAL.md)?

    rest_unequal.py base   --in=SOL --sol=2 --J=200 --out=DIR [--step=1] [--procs=7]
    rest_unequal.py free   --in=SOL --sol=2 --J=200 --out=DIR [--step=1]            (three reversals from a stored slice)
    rest_unequal.py pulses --base=NPZ --out=DIR [--procs=7] [--times=10]            (pulses, pure modes, planted rescaling)
    rest_unequal.py finite --base=NPZ --out=DIR                                     (real pulses against the derivative)
    rest_unequal.py scan   --base=NPZ --out=DIR [--procs=7]                         (pulses through rest 1 and past reversal 2)
    rest_unequal.py table  --dir=DIR[,DIR] [--out=data]                             (data/rest_unequal.csv)
    rest_unequal.py plot   [--data=data] [--check [--mutate=drop]]                  (data/rest_unequal.svg)
    rest_unequal.py check  [--data=data] [--mutate=peak|rest|course|moved|agree|finite|grid|late|summary]   (exit 1 on a miss)

SOL is a folder with the files sol/s2_4_G3.txt, s3_4_G3.txt of the raw data I1326-flow-low-mm5.  The flow is aim_tune.py's at D = 4
with the edge on the past light cone of the singularity (rest_kick.py): x = r over the radius of that cone, u the central proper
time.  The field at the center has F = sqrt 2 T |d phi/du| with T = u_end - u.  A reversal is a zero of d phi/du at the center.

The unit of a reversal is its own length l = (sqrt 2 |d2 phi/du2|)^(-1/2), a proper time.  The course of a reversal is
r(x) = l sqrt 2 |d phi/du| at u = u_reversal + x l.  Neither needs the zero of T.

The base state is the state at a reversal of a run from a stored slice just ahead of it, which keeps to the solution for three
reversals (command free).  Its half-period map's Jacobian is taken by the complex step (Squire and Trapp 1998).  Reversal 1 is at
u = 0, reversals 2 and 3 end the rest before and the rest after.

A pulse amp exp(-((x - x0)/0.05)^2) is added to phi on the cone u = u0, and every number is the derivative in amp (an imaginary
amplitude).  phi0 = ln(T(0)/T(u0))/h places u0, with h half a period: 0 is reversal 1 and 1 is reversal 2.  The columns:

    dlnl2, dlnl3           the change of ln l at reversals 2 and 3 (l of reversal 1 is before the pulse)
    dlnr_m4 ... dlnr_p3    the change of ln r(x) of reversal 2 at x = -4 ... 3
    dlng1, dlng2           the change of ln(g1/l1) and ln(g2/l2), g the central times between reversals: the rests without a zero of T
    dbefore, dafter        the change of the rest before and after in ln T, with the end time moved (shift) or not (fixed)

The end time u_end of a run with a pulse.  A run that has left the solution has no end time of its own.  Let s be the radius of the
edge.  u + u_end s is u_end at every reversal of the unperturbed run.  Its change grows from one reversal to the next by s times a
linear function L of the change of the state, so summed over all later half periods with the half-period map J it is

    d u_end = du + u_end ds + s L (1 - q J)^-1 dS,     q = exp(-half period),

which follows every dying part out and traces every growing part back to nothing (the sum's continuation).  The "shift" columns use
this u_end.  It does not depend on the reversal it is read at, and for a state whose edge is moved off the light cone it gives a
rescaled solution with the same rests and course.
"""
import csv
import glob
import math
import os
import sys
from concurrent.futures import ProcessPoolExecutor

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np                      # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import rest_kick as K                   # noqa: E402
import aim_tune as A                    # noqa: E402
import aim_tune_d4 as B                 # noqa: E402

DATA = os.path.join(HERE, "data")
HARMONICS = os.path.join(HERE, "..", "newmath", "solution_harmonics.csv")
CI = 1e-30                              # the imaginary amplitude
STEP = 1.0                              # the time step over the least node spacing times 4
PLACES = (0.1, 0.5, 0.9)
SIGMA = K.SIGMA
PEAKS = {2: 3.631, 3: 4.106}            # the first peak of F after a reversal, solutions 2 and 3 (solver/newmath/center_rate.csv)
AFTER, BEFORE = (1, 2, 3), (-4, -3, -2, -1)
XS = BEFORE + AFTER


def tag(x):
    return f"dlnr_{'m' if x < 0 else 'p'}{abs(x)}"


CHANGES = ("dlnl2", "dlnl3") + tuple(tag(x) for x in XS) + ("dlng1", "dlng2", "dbefore_shift", "dafter_shift", "dbefore_fixed",
                                                            "dafter_fixed")
FIELDS = ("sol", "J", "step", "kind", "name", "x0", "phi0", "amp", "arrive", "arrive_inner", "arrive_outer") + CHANGES + (
    "dend", "dend_check", "value", "stored", "low", "high", "n")

_FLOW = {}


def flow(J, step):
    if (J, step) not in _FLOW:
        _FLOW[J, step] = A.Flow(J, step)
    return _FLOW[J, step]


def put(rows, path):
    with open(path, "w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, FIELDS, lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(rows)


def read(path):
    with open(path, encoding="utf-8") as h:
        return list(csv.DictReader(h))


def half(f, F, pulse=None, rays=(), keep=True, until=None):
    """from a state at a reversal (u = 0, edge s = 1) to the next reversal.  pulse = (u0, values) is added to phi at u = u0.  rays are
    places x that fly toward the center, from the pulse's time if there is one and from the start if not.  Returns the state, ln s and u
    at the reversal, d2 phi/du2 there, the record (u, d phi/du at the center), the central times at which the rays arrive (nan if they
    have not) and the places of those still on their way.  With `until` the run stops at that central time, short of the reversal."""
    st = (F, 0.0, 0.0)
    rec, n, sign = [], 0, 0.0
    x = np.array(rays, float)
    arrive = np.full(len(x), np.nan)
    flying = pulse is None

    def move(st, new, part):
        """the rays over the fraction `part` of a step"""
        nonlocal x
        v = K.speed(f, st[0].real)
        dt = part * f.dt
        mid = np.clip(x - dt / 2 * np.interp(x, f.x, v), 0, 1)
        nx = x - dt * np.interp(mid, f.x, v)
        done = (nx <= 0) & np.isnan(arrive)
        arrive[done] = st[2].real + (new[2].real - st[2].real) * x[done] / np.maximum(x[done] - nx[done], 1e-300)
        x = np.maximum(nx, 0)

    while True:
        new = K.part(f, st, 1.0)
        if pulse is not None and new[2].real >= pulse[0]:
            u0, values = pulse
            t = K.secant(lambda t: K.part(f, st, t)[2].real - u0, st[2].real - u0, new[2].real - u0)
            at = K.part(f, st, t)
            if flying and len(x):
                move(st, at, t)
            st = (at[0] + values, at[1], at[2])
            pulse, flying = None, True
            if keep:
                rec.append((st[2], f.cen(st[0]) * np.exp(-st[1])))
            continue
        c = f.cen(new[0])
        if not np.isfinite(c):
            raise RuntimeError("the run broke down before the next reversal")
        n += 1
        if not sign:
            if n > 20 and -new[1].real > 0.05:
                sign = np.sign(c.real)
        elif np.sign(c.real) != sign:
            break
        if flying and len(x):
            move(st, new, 1.0)
        st = new
        if keep:
            rec.append((st[2], c * np.exp(-st[1])))
        if until is not None and st[2].real > until:
            return st[0], st[1], st[2], None, np.array(rec), arrive, x
    t = K.secant(lambda t: f.cen(K.part(f, st, t)[0]).real, f.cen(st[0]).real, f.cen(new[0]).real)
    at = K.part(f, st, t)
    t = t - f.cen(at[0]) / (f.dt * (f.D0 @ f.rhs(at[0])[0]))       # the reversal's own derivative
    at = K.part(f, st, t)
    if flying and len(x):
        move(st, at, t.real)
    if pulse is not None:
        raise RuntimeError("the pulse is past the next reversal")
    uu = (f.D0 @ f.rhs(at[0])[0]) * np.exp(-2 * at[1])
    rec.append((at[2], f.cen(at[0]) * np.exp(-at[1])))
    return at[0], at[1], at[2], uu, np.array(rec), arrive, x


def canonical(F):
    """the state at the next reversal in the sign of the one before: the map's value"""
    return -(F - F[0])


def half_map(args):
    J, step, S = args
    F, ls, u = half(flow(J, step), S, keep=False)[:3]
    return canonical(F), ls, u


def column(args):
    """one column of the Jacobian and of the derivatives of the next reversal's time and edge radius"""
    J, step, S, k = args
    e = S.astype(complex)
    e[k] += 1j * CI
    M, ls, u = half_map((J, step, e))
    return M.imag[1:] / CI, np.imag(u) / CI, np.imag(np.exp(ls)) / CI


def start_state(folder, sol, f):
    """the state at the first reversal of a run from the slice just ahead of it"""
    path = os.path.join(folder, B.FILES[sol])
    piece = B.before_zero(folder, sol, 1)
    F = B.data(folder, sol, f, 1.0, piece)
    st, sign, n = (F, 0.0, 0.0), np.sign(f.cen(F)), 0
    while True:
        new = K.part(f, st, 1.0)
        if np.sign(f.cen(new[0])) != sign:
            break
        st = new
        n += 1
    t = K.secant(lambda t: f.cen(K.part(f, st, t)[0]), f.cen(st[0]), f.cen(new[0]))
    F = K.part(f, st, t)[0]
    S = F - F[0]
    return S, B.Stored(path).half


def base(folder, sol, J, step, out, procs):
    f = flow(J, step)
    S, stored = start_state(folder, sol, f)
    M, ls, u = half_map((J, step, S))
    q, u2 = float(np.exp(ls)), float(u)
    res = float(np.abs(M - S).max() / np.abs(S).max())
    with ProcessPoolExecutor(procs) as ex:
        out_ = list(ex.map(column, [(J, step, S, k) for k in range(1, J + 1)]))
    Jm = np.array([o[0] for o in out_]).T
    du, ds = np.array([o[1] for o in out_]), np.array([o[2] for o in out_])
    os.makedirs(out, exist_ok=True)
    path = os.path.join(out, f"base_s{sol}_J{J}{'' if step == STEP else f'_step{step:g}'}.npz")
    np.savez(path, S=S, Jm=Jm, du=du, ds=ds, q=q, u2=u2, res=res, sol=sol, J=J, step=step, stored=stored)
    b = Base(path)
    print(f"solution {sol}, J {J}: h {b.h:.10f} (stored {stored:.10f}), |M(S) - S|/|S| {res:.1e}, condition of 1 - qJ {b.cond:.1e}, "
          f"moved edge: d u_end / -u_end = {b.y @ b.edge[1:] / -b.end:.8f}")
    for w, _ in b.modes():
        print(f"  growing mode: factor {w.real:.6g}{f'{w.imag:+.4g}i' if w.imag else ''}, rate {np.log(abs(w)) / b.h:.6f}")
    print(f"wrote {path}")


class Base:
    def __init__(self, path):
        z = np.load(path)
        self.sol, self.J, self.step = int(z["sol"]), int(z["J"]), float(z["step"])
        self.S, self.Jm, self.q, self.u2 = z["S"], z["Jm"], float(z["q"]), float(z["u2"])
        self.res, self.stored = float(z["res"]), float(z["stored"])
        self.f = flow(self.J, self.step)
        self.short = self.sol != 2          # only solution 2's run from a stored slice holds up to reversal 3
        self.h = -np.log(self.q)
        self.end = self.u2 / (1 - self.q)
        M = np.eye(self.J) - self.q * self.Jm
        self.cond = float(np.linalg.cond(M))
        self.y = np.linalg.solve(M.T, z["du"] + self.end * z["ds"])         # the row L (1 - q J)^-1
        v = self.f.x * (self.f.D @ self.S)
        self.edge = v - v[0]                                                # the state with its edge moved

    def end_shift(self, du, ds, s, dS):
        """the move of u_end read at a reversal where the edge's radius is s"""
        return du + self.end * ds + s * (self.y @ dS[1:])

    def modes(self):
        """the growing modes on the smooth functions of aim_tune.py: (factor, grid values) of the eigenvalues of modulus above 3 that
        60 and 70 functions share, less the moved edge's own.  A complex pair gives its real and imaginary part."""
        found = []
        for K_ in (60, 70):
            Bs, P = A.basis(self.f, K_)
            w, v = np.linalg.eig(P[:, 1:] @ self.Jm @ Bs[1:])
            found.append((w, Bs @ v))
        (w, v), (other, _) = found
        out = []
        for i in np.argsort(-np.abs(w)):
            if abs(w[i]) < 3 or w[i].imag < 0 or np.abs(other / w[i] - 1).min() > 1e-3:
                continue
            full = v[:, i] / v[np.abs(v[:, i]).argmax(), i]
            cos = abs(np.vdot(full, self.edge)) / np.linalg.norm(full) / np.linalg.norm(self.edge)
            if cos > 0.999:
                continue
            parts = [full.real] if w[i].imag == 0 else [full.real, full.imag]
            out += [(w[i], p * np.abs(self.S).max()) for p in parts]
        return out

    def time(self, phi0):
        """the central time at phi0"""
        return self.end * -np.expm1(-phi0 * self.h)

    def phase(self, u):
        return np.log(self.end / (self.end - u)) / self.h if u < self.end else np.nan


def vertex(u, g, i):
    """the maximum of the parabola through three points: its place and value"""
    d1 = (g[i + 1] - g[i]) / (u[i + 1] - u[i])
    d2 = ((g[i + 2] - g[i + 1]) / (u[i + 2] - u[i + 1]) - d1) / (u[i + 2] - u[i])
    at = (u[i] + u[i + 1]) / 2 - d1 / (2 * d2)
    return at, g[i] + d1 * (at - u[i]) + d2 * (at - u[i]) * (at - u[i + 1])


def first_peak(u, p, end):
    """the first maximum of F = sqrt 2 (end - u) |p| on an unperturbed record, and its time"""
    g = np.sqrt(2) * (end - u) * np.abs(p)
    n = np.nonzero((g[1:-1] > g[:-2]) & (g[1:-1] >= g[2:]) & (g[1:-1] > 0.5))[0][0] + 1
    return vertex(u, g, n - 1)


def value_at(rec, t, jump=None):
    """d phi/du at the central time t from the record (u, d phi/du), by the cubic through four points, in complex arithmetic so that an
    imaginary part of t or of the record is carried exactly.  jump is the time of a pulse: the four points stay on t's side of it."""
    u = rec[:, 0].real
    if not u[0] - 1e-12 <= t.real <= u[-1] + 1e-12:
        raise RuntimeError(f"time {t.real} is not on the record")
    i = min(max(int(np.searchsorted(u, t.real)) - 2, 0), len(u) - 4)
    if jump is not None and u[i] < jump - 1e-15 and u[i + 3] > jump - 1e-15:
        first = int(np.searchsorted(u, jump - 1e-15))
        i = first if t.real >= jump else first - 4
    v, p = rec[i:i + 4, 0], rec[i:i + 4, 1]
    return sum(p[j] * np.prod([(t - v[k]) / (v[j] - v[k]) for k in range(4) if k != j]) for j in range(4))


def plus(z):
    """z with the sign of its real part taken off"""
    return z * np.sign(z.real)


def run(base_, pulse=None, x0=None, start=None):
    """one case: rest 1 and rest 2 with a pulse at the central time pulse = (u0, values) or a change `start` of the state at reversal 1.
    Returns the parts that measure() reads."""
    f, S = base_.f, base_.S
    rays = [min(max(x0 + d, 0.0), 0.999) for d in (0.0, -3 * SIGMA, 3 * SIGMA)] if x0 is not None else []
    first = pulse is not None and pulse[0] < base_.u2
    S1 = S.astype(complex) if start is None else S + start
    F2, ls2, u2, uu, r1, ar, left = half(f, S1, pulse if first else None, rays if first else ())
    s2 = np.exp(ls2)
    S2 = canonical(F2)
    later, flying = None, []
    if pulse is not None and not first:
        later, flying = ((pulse[0] - u2.real) / s2.real, pulse[1]), rays
    elif first:
        flying = left                     # x = r over the edge, which is one ray through both rests
    # a run that does not hold up to reversal 3 stops shortly after the last point of the course of reversal 2
    until = (AFTER[-1] + 1) * float(plus(uu).real * np.sqrt(2)) ** -0.5 / s2.real if base_.short else None
    F3, ls3, u3, uu3, r2, ar2, _ = half(f, S + 1j * S2.imag, later, flying, until=until)
    rec2 = np.stack((u2 + s2 * r2[:, 0], r2[:, 1] / s2), axis=1)
    if first and len(rays):
        ar = np.where(np.isnan(ar), u2.real + s2.real * ar2, ar)
    elif later:
        ar = u2.real + s2.real * ar2
    out = dict(u2=u2, s2=s2, uu=uu, r1=r1, r2=rec2, S2=S2, arrive=ar, jump=None if pulse is None else pulse[0])
    if not base_.short:
        out.update(u3=u2 + s2 * u3, s3=s2 * np.exp(ls3), uu3=uu3 / s2 ** 2, S3=canonical(F3))
    return out


def shape(c):
    """l of reversals 2 and 3 and ln r(x) of reversal 2, for a case"""
    l2 = (np.sqrt(2) * plus(c["uu"])) ** -0.5
    out = dict(lnl2=np.log(l2), lnl3=np.log((np.sqrt(2) * plus(c["uu3"])) ** -0.5) if "uu3" in c else np.nan + 0j)
    for x in XS:
        rec = c["r1"] if x < 0 else c["r2"]
        out[x] = np.log(l2 * np.sqrt(2) * plus(value_at(rec, c["u2"] + x * l2, c["jump"])))
    return out


def measure(base_, c, scale=1.0):
    """the derivatives of one case, per unit of `scale` (the imaginary amplitude)"""
    end, q = base_.end, base_.q
    d = lambda z: float(np.imag(z) / scale)
    # the end time's move, read at reversal 3, and at reversal 2 as a check for a pulse before it
    check = base_.end_shift(d(c["u2"]), d(c["s2"]), q, c["S2"].imag / scale)
    dend = base_.end_shift(d(c["u3"]), d(c["s3"]), q * q, c["S3"].imag / scale) if "u3" in c else check
    got = shape(c)
    g1 = c["u2"]
    out = dict(dend=dend, dend_check=check if "u3" in c else np.nan, dlnl2=d(got["lnl2"]), dlng1=d(np.log(g1)))
    if "u3" in c:
        out.update(dlnl3=d(got["lnl3"]), dlng2=d(np.log(c["u3"] - c["u2"]) - got["lnl2"]))
    out.update({tag(x): d(got[x]) for x in XS})
    for choice, e in (("shift", end + 1j * scale * dend), ("fixed", end + 0j)):
        out[f"dbefore_{choice}"] = d(np.log(e / (e - c["u2"])))
        if "u3" in c:
            out[f"dafter_{choice}"] = d(np.log((e - c["u2"]) / (e - c["u3"])))
    return out


def plain(base_, c):
    """the unperturbed values"""
    end = base_.end
    got = shape(c)
    ta, pa = first_peak(c["r2"][:, 0].real, c["r2"][:, 1].real, end)
    l2 = float(np.exp(got["lnl2"].real))
    out = {"first peak": float(pa), "peak at phi": base_.phase(ta), "l2": l2, "T over l": float((end - c["u2"].real) / l2),
           "rest before": float(np.log(end / (end - c["u2"].real)))}
    if "u3" in c:
        out["ln l2 over l3"] = float(got["lnl2"].real - got["lnl3"].real)
        out["rest after"] = float(np.log((end - c["u2"].real) / (end - c["u3"].real)))
    out.update({f"r({x})": float(np.exp(got[x].real)) for x in XS})
    return out


def row(base_, **kw):
    return dict(sol=base_.sol, J=base_.J, step=f"{base_.step:g}", **kw)


def fmt(m):
    return {k: f"{v:.9e}" for k, v in m.items()}


_BASE = {}


def load(path):
    if path not in _BASE:
        _BASE[path] = Base(path)
    return _BASE[path]


def case(args):
    """one row: a pulse, or a change of the state at reversal 1"""
    path, kind, name, x0, phi0, vec = args
    b = load(path)
    if kind in ("pulse", "scan"):
        u0 = b.time(phi0)
        c = run(b, (u0, 1j * CI * K.bump(b.f, x0, 1.0)), x0)
        m = measure(b, c, CI)
        extra = dict(x0=x0, phi0=f"{phi0:.4f}")
        for key, i in (("arrive", 0), ("arrive_inner", 1), ("arrive_outer", 2)):
            extra[key] = f"{b.phase(c['arrive'][i]):.5f}"
    else:
        c = run(b, start=1j * CI * vec)
        m = measure(b, c, CI)
        extra = dict(amp=name.split()[-1])
    return row(b, kind=kind, name=name, **extra, **fmt(m))


def pulses(path, out, procs, times):
    b = load(path)
    zero = plain(b, run(b))
    rows = [row(b, kind="base", name=k, value=f"{v:.10f}") for k, v in zero.items()]
    rows[0].update(stored=f"{PEAKS.get(b.sol, np.nan)}")
    stored = {r["name"]: r["value"] for r in family() if r["sol"] == str(b.sol)}
    for r in rows:
        if r["name"].startswith("r(") or r["name"] == "T over l":
            r["stored"] = stored[r["name"]]
    rows += [row(b, kind="base", name="h", value=f"{b.h:.10f}", stored=f"{b.stored:.10f}"),
             row(b, kind="base", name="map residual", value=f"{b.res:.3e}"),
             row(b, kind="base", name="condition of 1 - qJ", value=f"{b.cond:.3e}"),
             row(b, kind="base", name="moved edge over -u_end", value=f"{b.y @ b.edge[1:] / -b.end:.10f}", stored="1")]
    jobs = [(path, "pulse", f"x0 {x0} phi0 {(k + 0.5) / times:.3f}", x0, (k + 0.5) / times, None)
            for x0 in PLACES for k in range(times)]
    for i, (w, vec) in enumerate(b.modes()):
        jobs.append((path, "mode", f"mode {i + 1} rate {np.log(abs(w)) / b.h:.5f}", None, None, vec / np.abs(vec).max()))
    jobs.append((path, "planted", "rescaled 1", None, None, b.edge))
    with ProcessPoolExecutor(procs) as ex:
        for r in ex.map(case, jobs):
            rows.append(r)
            put(rows, os.path.join(out, f"pulses_s{b.sol}_J{b.J}.csv"))
            print(f"  {r['name']}: dlnl2 {float(r['dlnl2']):+.4e} dlnr " + " ".join(f"{float(r[tag(x)]):+.3e}" for x in AFTER)
                  + f" dbefore {float(r['dbefore_shift']):+.4e}", flush=True)
    for k, v in zero.items():
        print(f"{k} {v:.6f}")


FINITE = ("dlnl2", "dlnl3", "dlnr_m2", "dlnr_p1", "dlnr_p3", "dbefore_fixed", "dafter_fixed", "dbefore_shift", "dafter_shift")
LATER = ("dlnl3", "dafter_fixed", "dafter_shift")            # what reversal 3 sets


def finite(path, out):
    """real pulses of both signs against the imaginary amplitude.  The two reversals answer some 10^5 apart, so each takes its own
    size of pulse.  Reversal 3: its largest quantity changes by about 1e-4.  Reversal 2: as large as leaves reversal 3 within 0.05,
    since smaller changes of ln l2 drown in round-off near 1e-9.  The end time is read at reversal 2."""
    b = load(path)
    rows = []
    end, q = b.end, b.q
    for x0, phi0 in ((0.1, 0.25), (0.5, 0.05), (0.9, 0.05), (0.1, 0.85)):
        u0 = b.time(phi0)
        m = measure(b, run(b, (u0, 1j * CI * K.bump(b.f, x0, 1.0)), x0), CI)
        top = {part: max(abs(m[n]) for n in FINITE if (n in LATER) == part) for part in (False, True)}
        amps = {False: min(1e-4 / top[False], 0.05 / top[True]), True: 1e-4 / top[True]}
        got = {}
        for part, amp in amps.items():
            for sign in (1, -1):
                F2, ls2, u2, uu, r1 = half(b.f, b.S, (u0, sign * amp * K.bump(b.f, x0, 1.0)))[:5]
                S2, s2 = canonical(F2), np.exp(ls2)
                F3, ls3, u3, uu3, r2 = half(b.f, S2)[:5]
                u3 = u2 + s2 * u3
                c = dict(uu=uu, uu3=uu3 / s2 ** 2, u2=u2, r1=r1, r2=np.stack((u2 + s2 * r2[:, 0], r2[:, 1] / s2), axis=1), jump=u0)
                sh = shape(c)
                shifted = b.end_shift(u2 - b.u2, s2 - q, q, S2 - b.S)
                v = dict(dlnl2=sh["lnl2"], dlnl3=sh["lnl3"], dlnr_m2=sh[-2], dlnr_p1=sh[1], dlnr_p3=sh[3])
                for choice, e in (("shift", end + shifted), ("fixed", end)):
                    v[f"dbefore_{choice}"] = np.log(e / (e - u2))
                    v[f"dafter_{choice}"] = np.log((e - u2) / (e - u3))
                got[part, sign] = v
        name = f"x0 {x0} phi0 {phi0}"
        where = dict(name=name, x0=x0, phi0=f"{phi0:.4f}")
        diff = {n: (got[n in LATER, 1][n].real - got[n in LATER, -1][n].real) / (2 * amps[n in LATER]) for n in FINITE}
        rows.append(row(b, kind="finite", amp=f"{amps[False]:.3e}", **where, **{n: f"{v:.9e}" for n, v in diff.items()}))
        rows.append(row(b, kind="derivative", **where, **{n: f"{m[n]:.9e}" for n in FINITE}))
        put(rows, os.path.join(out, f"finite_s{b.sol}_J{b.J}.csv"))
        print(f"  {name}: amp {amps[False]:.2e} and {amps[True]:.2e}", flush=True)


SCAN_PLACES = (0.1, 0.25, 0.5, 0.75, 0.9)
SCAN_TIMES = (0.02, 0.1, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.83, 0.86, 0.89, 0.92, 0.94,
              0.96, 0.975, 0.99, 0.997, 1.003, 1.01, 1.02, 1.035, 1.05, 1.07, 1.09, 1.11, 1.14, 1.17, 1.2, 1.25)


def scan(path, out, procs):
    """pulses from the start of rest 1 past the last point of the course after reversal 2"""
    b = load(path)
    zero = run(b)
    l2 = np.exp(shape(zero)["lnl2"].real)
    where = [row(b, kind="point", name=f"x {x}", value=f"{b.phase(zero['u2'].real + x * l2):.5f}") for x in (0,) + AFTER]
    jobs = [(path, "scan", f"x0 {x0} phi0 {t:.4f}", x0, t, None) for x0 in SCAN_PLACES for t in SCAN_TIMES]
    rows = list(where)
    with ProcessPoolExecutor(procs) as ex:
        for r in ex.map(case, jobs):
            rows.append(r)
            put(rows, os.path.join(out, f"scan_s{b.sol}_J{b.J}.csv"))
    print(f"wrote {len(rows)} rows; the reversal and the points 1, 2, 3 l after it at phi0 "
          + " ".join(r["value"] for r in where))


def free(folder, sol, J, step, out):
    """no Newton step: from a slice just ahead of a reversal the run keeps to the solution long enough for three of them"""
    f = flow(J, step)
    F = B.data(folder, sol, f, 1.0, B.before_zero(folder, sol, 1))
    st, c, zeros = (F, 0.0, 0.0), f.cen(F), []
    with np.errstate(all="ignore"):
        while len(zeros) < 3:
            new = K.part(f, st, 1.0)
            cn = f.cen(new[0])
            if not np.isfinite(cn):
                break
            if np.sign(cn) != np.sign(c):
                t = K.secant(lambda t: f.cen(K.part(f, st, t)[0]), c, cn)
                zeros.append(K.part(f, st, t)[2])
            st, c = new, cn
    stored = B.Stored(os.path.join(folder, B.FILES[sol])).half
    if len(zeros) < 3 or not np.all(np.isfinite(zeros)):
        raise SystemExit(f"the run does not hold for three reversals: {np.isfinite(zeros).sum()}")
    ratio = float(np.log((zeros[1] - zeros[0]) / (zeros[2] - zeros[1])))
    r = dict(sol=sol, J=J, step=f"{step:g}", kind="free", name="ln of the ratio of two gaps", value=f"{ratio:.10f}", stored=f"{stored:.10f}")
    os.makedirs(out, exist_ok=True)
    put([r], os.path.join(out, f"free_s{sol}_J{J}.csv"))
    print(f"solution {sol}, J {J}: gaps {zeros[1] - zeros[0]:.6e} {zeros[2] - zeros[1]:.6e}, ln ratio {ratio:.8f}, half period "
          f"{stored:.8f}, off {ratio - stored:+.1e}")


def family():
    """solutions 1 to 6 from solver/newmath/solution_harmonics.csv: half period, first peak of F after a reversal, T over l at the
    reversal and the course r(x)"""
    rows = read_commented(HARMONICS)
    out = []
    for k in "123456":
        c = [(int(r["n"]), float(r["cos_part"]), float(r["sin_part"])) for r in rows if r["solution"] == k and r["function"] == "center"]
        P = float(next(r["period"] for r in rows if r["solution"] == k))
        w = 2 * np.pi / P
        d1 = lambda s: sum(n * w * (b * np.cos(n * w * s) - a * np.sin(n * w * s)) for n, a, b in c)
        d2 = lambda s: sum(-(n * w) ** 2 * (b * np.sin(n * w * s) + a * np.cos(n * w * s)) for n, a, b in c)
        s = np.linspace(0, P, 20001)
        v = d1(s)
        i = np.nonzero(np.diff(np.sign(v)))[0][0]
        lo, hi = s[i], s[i + 1]
        for _ in range(60):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if np.sign(d1(mid)) == np.sign(d1(lo)) else (lo, mid)
        z = (lo + hi) / 2
        T = np.exp(-z)                                               # u = -exp(-s), the end at u = 0
        l = (np.sqrt(2) * abs(d2(z) + d1(z)) / T ** 2) ** -0.5
        t = np.linspace(z + 1e-3, z + P / 2, 200001)
        F = np.sqrt(2) * np.abs(d1(t))
        top = np.nonzero((F[1:-1] > F[:-2]) & (F[1:-1] >= F[2:]) & (F[1:-1] > 0.5))[0][0] + 1
        values = [("h", P / 2), ("first peak", F[top]), ("T over l", T / l)]
        for x in XS:
            u = -T + x * l
            values.append((f"r({x})", np.sqrt(2) * abs(d1(-np.log(-u))) / -u * l))
        out += [dict(sol=k, kind="family", name=name, value=f"{value:.8f}") for name, value in values]
    return out


def read_commented(path):
    with open(path, encoding="utf-8") as h:
        return list(csv.DictReader(l for l in h if l[0] != "#"))


def summary(rows):
    """over a set of pulses, the middle, least and largest of: the change of the course per change of the size, and of ln l per rest"""
    out = []
    for sol, J, step in sorted({(r["sol"], r["J"], r["step"]) for r in rows if r["kind"] == "pulse"}):
        mine = [r for r in rows if (r["sol"], r["J"], r["step"]) == (sol, J, step)]
        pulse = [r for r in mine if r["kind"] == "pulse"]
        sets = {"all pulses": pulse}
        for x0 in sorted({r["x0"] for r in pulse}, key=float):
            sets[f"x0 {x0}"] = [r for r in pulse if r["x0"] == x0]
        sets["phi0 below 0.5"] = [r for r in pulse if float(r["phi0"]) < 0.5]
        sets["phi0 above 0.5"] = [r for r in pulse if float(r["phi0"]) > 0.5]
        for r in mine:
            if r["kind"] == "mode":
                sets[r["name"]] = [r]
        what = {f"r({x}) per ln l2": (lambda r, x=x: abs(float(r[tag(x)]) / float(r["dlnl2"]))) for x in XS}
        what["-ln l2 per rest before"] = lambda r: -float(r["dlnl2"]) / float(r["dbefore_shift"])
        what["-ln l3 over l2 per rest after"] = lambda r: -(float(r["dlnl3"]) - float(r["dlnl2"])) / float(r["dafter_shift"])
        what["-ln l2 per rest before, times"] = lambda r: -float(r["dlnl2"]) / float(r["dlng1"])
        for name, part in sets.items():
            for label, f in what.items():
                if "l3" in label and not part[0]["dlnl3"]:
                    continue
                v = np.array([f(r) for r in part])
                out.append(dict(sol=sol, J=J, step=step, kind="summary", name=f"{name}: {label}", value=f"{np.median(v):.8e}",
                                low=f"{v.min():.8e}", high=f"{v.max():.8e}", n=len(v)))
    return out


def table(folders, out):
    rows = []
    for folder in folders:
        for pattern in ("pulses_*.csv", "finite_*.csv", "free_*.csv", "scan_*.csv"):
            for path in sorted(glob.glob(os.path.join(folder, pattern))):
                rows += read(path)
    rows.sort(key=lambda r: (int(r["sol"]), int(r["J"]), float(r["step"])))
    rows += summary(rows) + family()
    os.makedirs(out, exist_ok=True)
    put(rows, os.path.join(out, "rest_unequal.csv"))
    print(f"rest_unequal.csv: {len(rows)} rows")


def check(data, mutate=""):
    rows = read(os.path.join(data, "rest_unequal.csv"))
    missed = []

    def judge(name, values, bar):
        bad = [v for v in values if not v[0] <= bar]
        worst = max(values, key=lambda v: v[0]) if values else (float("nan"), None)
        print(f"{'FAIL' if bad or not values else 'pass'} {name}: {len(values) - len(bad)} of {len(values)} within {bar:g}, "
              f"worst {worst[0]:.2g} at {worst[1]}")
        if bad or not values:
            missed.append(name)

    key = lambda r: (r["sol"], r["J"], r["step"])
    base_ = {key(r) + (r["name"],): r for r in rows if r["kind"] == "base"}
    judge("the first peak of F after a reversal without a pulse, against 3.631 and 4.106",
          [(abs(float(r["value"]) * (1.01 if mutate == "peak" else 1) / float(r["stored"]) - 1), k[:2])
           for k, r in base_.items() if k[3] == "first peak"], 0.005)
    judge("two rests in a row are equal on a run from a stored slice (ln of the gap ratio against half a period)",
          [(abs(float(r["value"]) + (0.01 if mutate == "rest" else 0) - float(r["stored"])), key(r)[:2])
           for r in rows if r["kind"] == "free"], 1e-3)
    judge("the course and T over l of the run are those of solution_harmonics.csv",
          [(abs(float(r["value"]) * (1.01 if mutate == "course" else 1) / float(r["stored"]) - 1), k[:2] + (k[3],))
           for k, r in base_.items() if k[3].startswith("r(") or k[3] == "T over l"], 2e-3)
    finest = {sol: str(max(int(r["J"]) for r in rows if r["kind"] == "planted" and r["sol"] == sol))
              for sol in {r["sol"] for r in rows if r["kind"] == "planted"}}
    planted = [r for r in rows if r["kind"] == "planted" and r["J"] == finest[r["sol"]]]
    end = "fixed" if mutate == "moved" else "shift"
    judge("planted, a rescaled solution, finest grid: ln l2 moves by -1 and the course and the rest before do not",
          [(max([abs(float(r["dlnl2"]) + 1), abs(float(r[f"dbefore_{end}"]))] + [abs(float(r[tag(x)])) for x in XS]), key(r))
           for r in planted], 1e-3)
    judge("the end time's move read at reversal 2 and at reversal 3 is one",
          [(abs(float(r["dend_check"]) * (1.01 if mutate == "agree" else 1) - float(r["dend"]))
            / (abs(float(r["dend"])) + 1e-3 * abs(float(r["dlnl2"]))), key(r) + (r["name"],))
           for r in rows if r["kind"] == "pulse" and r["dend_check"] not in ("", "nan")], 1e-3)
    finite_ = []
    for r in rows:
        if r["kind"] == "finite":
            twin = next(v for v in rows if v["kind"] == "derivative" and key(v) == key(r) and v["name"] == r["name"])
            for n in (n for n in FINITE if twin[n]):
                size = max(abs(float(twin[v])) for v in FINITE if twin[v] and (v in LATER) == (n in LATER))
                finite_.append((abs(float(r[n]) * (1.1 if mutate == "finite" else 1) - float(twin[n])) / size,
                                key(r)[:2] + (r["name"], n)))
    judge("real pulses of both signs give the derivative (over the largest of that reversal's)", finite_, 0.02)
    grids = []
    groups = (["dlnl2"] + [tag(x) for x in XS] + ["dbefore_shift"], list(LATER[:1]) + ["dafter_shift"])
    for sol in sorted({r["sol"] for r in rows if r["kind"] == "pulse"}):
        js = sorted({int(r["J"]) for r in rows if r["kind"] == "pulse" and r["sol"] == sol})
        if len(js) < 2:
            continue
        lo = {r["name"]: r for r in rows if r["kind"] in ("pulse", "mode") and r["sol"] == sol and int(r["J"]) == js[-2]}
        for r in rows:
            if r["kind"] in ("pulse", "mode") and r["sol"] == sol and int(r["J"]) == js[-1] and r["name"] in lo:
                o = lo[r["name"]]
                for names in (g for g in groups if r[g[0]]):
                    size = np.linalg.norm([float(r[n]) for n in names])
                    d = np.linalg.norm([float(r[n]) * (1.1 if mutate == "grid" else 1) - float(o[n]) for n in names])
                    grids.append((d / size, (sol, r["name"], names[0])))
    judge("two grids give the same changes, at reversal 2 and at reversal 3", grids, 0.05)
    # causality: a pulse whose light reaches the center after a point of the course cannot change the course there
    point = {key(r) + (r["name"],): float(r["value"]) for r in rows if r["kind"] == "point"}
    late = []
    most = {}
    for r in rows:
        if r["kind"] == "scan":
            for x in AFTER:
                most[key(r) + (x,)] = max(most.get(key(r) + (x,), 0), abs(float(r[tag(x)])))
    for r in rows:
        if r["kind"] == "scan" and float(r["x0"]) >= 0.5:
            arrive = float(r["arrive_inner"])
            for x in AFTER:
                if np.isnan(arrive) or arrive > point[key(r) + (f"x {x}",)] + 0.01:
                    got = most[key(r) + (x,)] if mutate == "late" else abs(float(r[tag(x)]))
                    late.append((got / most[key(r) + (x,)], key(r)[:2] + (r["x0"], r["phi0"], x)))
    judge("a pulse whose light comes after a point of the course does not change it (of the largest change of that point)", late, 1e-3)
    again = {(r["sol"], r["J"], r["step"], r["name"]): r for r in summary(rows)}
    judge("the stored summaries are those of the stored pulses",
          [(max(abs(float(r[c]) * (1.001 if mutate == "summary" else 1) - float(again[key(r) + (r["name"],)][c]))
                / (abs(float(again[key(r) + (r["name"],)][c])) + 1e-9) for c in ("value", "low", "high")), key(r)[:2] + (r["name"],))
           for r in rows if r["kind"] == "summary"], 1e-6)
    print("PASS" if not missed else f"FAIL: {len(missed)} bars missed")
    return 1 if missed else 0


PICKED = (("fastest growing mode", "mode", "mode 1 rate", "circle"), ("second mode", "mode", "mode 2 rate", "square"),
          ("third mode", "mode", "mode 3 rate", "diamond"), ("pulse at x0 = 0.1, early", "pulse", "x0 0.1 phi0 0.250", "triangle"),
          ("pulse at x0 = 0.1, late", "pulse", "x0 0.1 phi0 0.750", "triangle-down"))
PANEL_B = ("0.1", "0.25", "0.5", "0.75", "0.9")


def decade(v):
    e = math.log10(v)
    return f"1e{round(e)}" if abs(e - round(e)) < 1e-9 and round(e) % 4 == 0 else ""


def draw(data):
    import data_graphs as G
    rows = read(os.path.join(data, "rest_unequal.csv"))
    J = str(max(int(r["J"]) for r in rows if r["kind"] == "scan" and r["sol"] == "2"))
    mine = [r for r in rows if r["sol"] == "2" and r["J"] == J]
    svg = G.Svg(1060)
    svg.text(16, 24, "A pulse in the rest before a reversal changes the course after it, not only its size (D = 4, solution 2)",
             size=15, fill=G.INK, weight="bold")
    svg.text(16, 44, "course r(x) = rate at the center in units of the reversal's own length l, at x lengths from the reversal",
             size=11)
    X, Y, W_, H_ = 80, 112, 400, 320
    G.caption(svg, X, 70, "Change of the course per change of the size", "hollow: the course and the size move opposite ways")
    xa, ya = G.axes(svg, X, Y, W_, H_, (-4.5, 3.5), (1e-2, 1e2, "log"), "x, lengths l from the reversal",
                    "|d ln r(x) / d ln l|", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.line(xa(0), Y, xa(0), Y + H_, G.INK_SOFT)
    svg.text(xa(0) + 4, Y + 12, "reversal", size=10)
    items = []
    for i, (label, kind, name, shape) in enumerate(PICKED):
        r = next(v for v in mine if v["kind"] == kind and v["name"].startswith(name))
        color = G.SERIES[i]
        items.append((label, color))
        pts = [(x, float(r[tag(x)]) / float(r["dlnl2"])) for x in XS]
        for part in (pts[:len(BEFORE)], pts[len(BEFORE):]):
            path = " ".join(f"{xa(x):.1f},{ya(min(max(abs(v), 1e-2), 1e2)):.1f}" for x, v in part)
            svg.add(f'<polyline points="{path}" fill="none" stroke="{color}" stroke-width="1.5"/>')
        for x, v in pts:
            px, py = xa(x), ya(min(max(abs(v), 1e-2), 1e2))
            G.marker(svg, shape, px, py, color, f"{label}, x = {x}: {v:.4g}")
            if v <= 0:
                svg.add(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="2.5" fill="{G.SURFACE}"/>')
    for i, (label, color) in enumerate(items):
        svg.add(f'<circle cx="{X + 12:.1f}" cy="{Y + 16 + 15 * i:.1f}" r="4.5" fill="{color}"/>')
        svg.text(X + 22, Y + 20 + 15 * i, label, size=11, fill=G.INK)

    X2 = 600
    G.caption(svg, X2, 70, "Which pulses still change the course 3 l after",
              "x0 = 0.75 and 0.9: their light does not arrive, what is left is the bump's tail")
    scan = [r for r in mine if r["kind"] == "scan"]
    point = {r["name"]: float(r["value"]) for r in mine if r["kind"] == "point"}
    xb, yb = G.axes(svg, X2, Y, W_, H_, (0.0, 1.3), (1e-10, 1e6, "log"), "pulse time φ0 (0: reversal before, 1: this reversal)",
                    "|d ln r(3)| per unit pulse", xfmt=lambda v: f"{v:g}",
                    yfmt=decade)
    for name, label in (("x 0", "reversal"), ("x 3", "3 l after")):
        svg.line(xb(point[name]), Y, xb(point[name]), Y + H_, G.INK_SOFT)
    svg.text(xb(point["x 0"]) - 4, Y + 12, "reversal", size=10, anchor="end")
    svg.text(xb(point["x 3"]) + 4, Y + 12, "3 l after", size=10)
    for i, x0 in enumerate(PANEL_B):
        pts = sorted((float(r["phi0"]), abs(float(r["dlnr_p3"]))) for r in scan if r["x0"] == x0)
        pts = [(a, b) for a, b in pts if b > 1e-10]
        color = G.SERIES[i]
        path = " ".join(f"{xb(a):.1f},{yb(min(b, 1e6)):.1f}" for a, b in pts)
        svg.add(f'<polyline points="{path}" fill="none" stroke="{color}" stroke-width="1.5"/>')
        for a, b in pts:
            svg.add(f'<circle class="pt" cx="{xb(a):.1f}" cy="{yb(min(b, 1e6)):.1f}" r="2.5" fill="{color}"><title>x0 = {x0}, '
                    f'φ0 = {a:g}: {b:.3g}</title></circle>')
        svg.add(f'<circle cx="{X2 + 12:.1f}" cy="{Y + H_ - 92 + 15 * i:.1f}" r="4.5" fill="{color}"/>')
        svg.text(X2 + 22, Y + H_ - 88 + 15 * i, f"x0 = {x0}", size=11, fill=G.INK)
    r = next(v for v in mine if v["kind"] == "mode" and v["name"].startswith("mode 1 rate"))
    v = float(r["dlnr_p3"]) / float(r["dlnl2"])
    G.callout(svg, xa(3), ya(abs(v)), f"{abs(v):.1f} times the size", dx=-96, dy=-34)
    height = G.footnote(svg, ["rest_unequal.py", f"data/rest_unequal.csv, grid J = {J}"], "", [], Y + H_ + 40,
                        "https://github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(height)


def plot(data, check_only, mutate):
    path = os.path.join(data, "rest_unequal.svg")
    svg = draw(data)
    if check_only:
        if mutate == "drop":
            i = svg.index('<circle class="pt"')
            svg = svg[:i] + svg[svg.index("\n", i) + 1:]
        with open(path, encoding="utf-8") as h:
            stored = h.read()
        same = stored == svg
        mark = 'class="pt"'
        print(f"{'PASS' if same else 'FAIL'}: {stored.count(mark)} points of the scan stored, {svg.count(mark)} in the table's graph")
        return 0 if same else 1
    with open(path, "w", encoding="utf-8", newline="\n") as h:
        h.write(svg)
    print(f"wrote {path}")
    return 0


def main(argv):
    opt = dict(a[2:].split("=", 1) for a in argv[1:] if a.startswith("--") and "=" in a)
    cmd = argv[0] if argv else ""
    step = float(opt.get("step", STEP))
    procs = int(opt.get("procs", 7))
    if cmd == "base":
        base(opt["in"], int(opt["sol"]), int(opt["J"]), step, opt["out"], procs)
    elif cmd == "free":
        free(opt["in"], int(opt["sol"]), int(opt["J"]), step, opt["out"])
    elif cmd == "pulses":
        pulses(opt["base"], opt["out"], procs, int(opt.get("times", 10)))
    elif cmd == "finite":
        finite(opt["base"], opt["out"])
    elif cmd == "scan":
        scan(opt["base"], opt["out"], procs)
    elif cmd == "table":
        table(opt["dir"].split(","), opt.get("out", DATA))
    elif cmd == "plot":
        return plot(opt.get("data", DATA), "--check" in argv, opt.get("mutate", ""))
    elif cmd == "check":
        return check(opt.get("data", DATA), opt.get("mutate", ""))
    else:
        raise SystemExit(__doc__)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
