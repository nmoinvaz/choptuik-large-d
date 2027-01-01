#!/usr/bin/env python3
"""aim_three.py: where a collapse goes that starts next to solution 3 at D = 12, strength and aim tuned together (#1331; notes/AIM_THREE.md).
The collapse, the aim and the bisection are aim_tune.py's.  This file makes the data of solution 3 and reads the distance to solutions
1, 2 and 3.

    aim_three.py cone  --state=FILE --out=FILE [--D=12] [--like=FILE] [--steps=2000] [--zero] [--xe=1.01] [--mutate=omega]
                                      (phi(r) of a series solution on an outgoing null cone, out to its end point's past light cone;
                                      --zero: the cone that starts at a zero of d phi/du at the center)
    aim_three.py compare --cone=FILE --stored=FILE [--bar=1e-7]                   (exit 1 when the two cones differ by more)
    aim_three.py refs  --cone=FILE --refs12=FILE --out=FILE [--J=80] [--run=CONE] [--sol=3] [--procs=3] [--mutate=period]
                                      (the state of solution 3 at a zero (from cone --zero) and its half-echo map, stored beside
                                      solutions 1 and 2; --sol=1 or 2 is the planted test of this route, against the stored state)
    aim_three.py table --refs=FILE,FILE --dir=DIR,... [--out=data]                  (CSV files from the DIRs' runs)
    aim_three.py exterior --cone=FILE --refs=REFS3 [--out=data] [--mutate=radius]   (aim_tune's start data against the series'; exit 1)
    aim_three.py check [--data=data] [--mutate=swap|aim|rate|margin|known|second|border|grow]                  (exit 1 on a missed bar)

    aim_three.py border --cone=FILE --refs=REFS3 --name=NAME --out=DIR --mode=M --eps=E --J=J [--margin=1.4] [--deg=6]
                                      (the runs: aim_tune.border with solution 3's start from the series; cone --zero --xe=1.4)

A --state file is the series solver's text (gzipped or not) or the
npz of conv_v.py.  The stored CSV files in solver/matter/data come from,
with RAW the folder I1331-aim3-surface of choptuik-large-d-raw2:
    aim_three.py table --refs=RAW/refs/refs3_J80.npz,RAW/refs/refs3_J60.npz
                       --dir=RAW/runs,RAW/runs_f64,RAW/runs_f64_m12,RAW/ctrl,RAW/ctrl12,RAW/q,RAW/q12,RAW/known
        writes aim_three_runs.csv, aim_three_zeros.csv, aim_three_borders.csv and aim_three_refs.csv
    aim_three.py exterior --cone=RAW/cone/s3_zero14.txt --refs=RAW/refs/refs3_J80.npz
        writes aim_three_exterior.csv

The cone.  With theta' = -w ln(T - t) and x = r/(T - t), the past light cone of the end point is x = 1, and series_to_grid.py gives
p, m and the speed of light c of the series at any (theta', x).  The outgoing ray from the center has dx/dtau = x + c, and along it
d phi/dr = p/r (the metric of one_strength.py, phi(0) = 0).  p/x is written without a division by x.
"""
import csv
import gzip
import json
import os
import sys
import tempfile

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np                      # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "inner_conv")]
import aim_tune as AT                   # noqa: E402

DELTA3 = 3.396245950236                 # hp/data/points_series_low.csv, solution 3 at D 12
MARGIN3 = 1.4                           # how far past solution 3's light cone the start data reaches
DEG = 6                                 # of the mode's polynomial: off by 8e-4 inside the cone, no larger outside it to 1.4
AT.DELTA[3] = DELTA3


def series_npz(state, D, out):
    """the npz of conv_v.py for a state written as text by the series solver"""
    from conv_v import ConvV
    import ladder_n as L
    opener = gzip.open if state.endswith(".gz") else open
    with opener(state, "rt") as h, tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False, dir=os.path.dirname(out) or ".") as t:
        t.write(h.read())
    M, J, a, w, Y, Z = L.read(t.name)
    os.remove(t.name)
    e = 1 / (D - 2)
    np.savez(out, M=M, J=J, a=a, e=e, x=ConvV(M, J, a, e).pack(Y, Z, w))


class Series:
    """p/x and c of a series state at (tau, x); tau's origin has the first harmonic of p1 in --like's phase (series_to_grid.convert)"""

    def __init__(self, path, like=None, omega=1.0, M=128):
        import series_to_grid as sg
        f = sg.Fields(path)
        f.w *= omega
        self.f = f
        self.X, self.wX, self.cone_step = sg.cone(f)
        self.shift = 0.0
        if like:
            z = np.load(like)
            first = lambda g: np.sum(g * np.exp(-1j * np.pi * np.arange(g.size) / g.size))
            g = np.pi * np.arange(2 * M) / (2 * M)
            t = self.back(g)
            p1 = f.at(f.Y, 0 * t, t) * self.X(t) / (2 * np.sqrt(f.n))
            self.shift = float(np.angle(first(z["zh"][:json.loads(str(z["meta"]))["M"]])) - np.angle(first(p1)))

    def back(self, tp):
        """theta at theta' = theta - w ln X(theta)"""
        t = tp.copy()
        for _ in range(100):
            new = tp + self.f.w * np.log(self.X(t))
            done = np.abs(new - t).max() < 2e-15 * max(1.0, np.abs(new).max())
            t = new
            if done:
                break
        return t

    def at(self, tau, x):
        f = self.f
        t = self.back(np.array([f.w * tau + self.shift]))
        Xt = self.X(t)
        u = (x * Xt) ** 2 / f.n
        y, z = f.at(f.Y, u, t), f.at(f.Z, u, t)
        px = (Xt * y / np.sqrt(f.n) + x * Xt ** 2 * z / f.n ** 1.5) / 2
        c = f.lapse_at(u, t) / (Xt - self.wX(t))
        return float(px[0]), float(c[0])


def rk4(rhs, t0, y0, h, n):
    """y at t0 + k h, k = 0 .. n"""
    out = np.empty((n + 1, len(y0)))
    out[0] = y = np.array(y0, float)
    for k in range(n):
        t = t0 + k * h
        k1 = rhs(t, y)
        k2 = rhs(t + h / 2, y + h / 2 * k1)
        k3 = rhs(t + h / 2, y + h / 2 * k2)
        k4 = rhs(t + h, y + h * k3)
        out[k + 1] = y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return out


def cone_of(s, steps, xe=1.01, tau0=0.0):
    """r, phi on the outgoing cone from the center at tau0 out to xe R1, R1 where it meets x = 1; and what x and c are at R1"""
    def along_x(x, y):
        return np.array([1 / (x + s.at(y[0], x)[1])])
    tau1 = rk4(along_x, 0.0, [tau0], 1.0 / steps, steps)[-1, 0]
    R1 = float(np.exp(-(tau1 - tau0)))

    def along_r(r, y):
        g = np.exp(y[0] - tau0)
        px, c = s.at(y[0], r * g)
        return np.array([g / c, px * g])
    n = int(np.ceil(xe * steps))
    h = R1 / steps
    y = rk4(along_r, 0.0, [tau0, 0.0], h, n)
    r = h * np.arange(n + 1)
    x1 = float(R1 * np.exp(y[steps, 0] - tau0))
    return r, y[:, 1], R1, x1, s.at(y[steps, 0], x1)[1]


def central_zero(s, delta):
    """the first tau in [0, delta) at which d phi/du at the center, that is p/x at x = 0, changes sign"""
    ts = np.linspace(0, delta, 65)
    v = [s.at(t, 0.0)[0] for t in ts]
    a, b, va = next((a, b, va) for a, b, va, vb in zip(ts, ts[1:], v, v[1:]) if va * vb < 0)
    for _ in range(52):
        m = (a + b) / 2
        vm = s.at(m, 0.0)[0]
        a, b, va = (m, b, vm) if vm * va > 0 else (a, m, va)
    return float(a)


def cone(kw):
    D, out = float(kw.get("D", 12)), kw["out"]
    state = kw["state"]
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    npz = state
    if not state.endswith(".npz"):
        npz = out + ".series.npz"
        series_npz(state, D, npz)
    s = Series(npz, kw.get("like"), 1.0001 if kw.get("mutate") == "omega" else 1.0)
    z = np.load(npz)
    steps = int(kw.get("steps", 2000))
    delta = float(2 * np.pi / s.f.w)
    tau0 = float(kw["tau0"]) if "tau0" in kw else 53 * delta / 256
    more = ""
    if "zero" in kw:
        tau0 = central_zero(s, delta)
        # the central proper time left at the cone's start, in the units of r
        more = f"# T {1 / float(s.X(s.back(np.array([s.f.w * tau0 + s.shift])))[0])!r}\n"
    r, phi, R1, x1, c1 = cone_of(s, steps, xe=float(kw.get("xe", 1.01)), tau0=tau0)
    with open(out, "w", encoding="utf-8", newline="\n") as h:
        h.write(f"# R1 {R1!r}\n{more}# Delta {delta!r}\n# state {os.path.basename(state)} D {D:g} M {int(z['M'])} J {int(z['J'])} tau0 {tau0!r}\n")
        for a, b in zip(r, phi):
            h.write(f"{a:.17e} {b:.17e}\n")
    print(f"cone: R1 {R1!r}, Delta {delta!r}, x at R1 {x1:.14f}, c there {c1:.12f}, largest |phi| {np.abs(phi).max():.6f}, "
          f"cone's Newton step {s.cone_step:.1e}, lapse tail {s.f.tail:.1e}")
    return 0 if abs(x1 - 1) < 1e-8 else 1


def read_head(path):
    """the numbers of a cone file's header lines"""
    out = {}
    for line in open(path, encoding="utf-8"):
        t = line.split()
        if line.startswith("#") and len(t) == 3:
            out[t[1]] = float(t[2])
        elif not line.startswith("#"):
            return out
    return out


def read_cone(path):
    R1 = float(next(l for l in open(path, encoding="utf-8") if l.startswith("# R1")).split()[2])
    return np.loadtxt(path, comments="#").T, R1


def two_step_R1(s, tau0):
    """R1 as the stored cones of solutions 1 and 2 have it: a bisection that takes 2 RK4 steps over all of [0, r]"""
    def rhs(r, y):
        return np.array([np.exp(y[0] - tau0) / s.at(y[0], r * np.exp(y[0] - tau0))[1]])
    lo, hi = 0.3, 0.6
    for _ in range(40):
        mid = (lo + hi) / 2
        t = rk4(rhs, 0.0, [tau0], mid / 2, 2)[-1, 0]
        lo, hi = (mid, hi) if mid * np.exp(t - tau0) < 1 else (lo, mid)
    return mid


def compare(kw):
    """phi of a stored cone against this one at the stored radii up to R1, relative to the largest phi.  The stored R1 is too
    large, and --state shows why: it is two_step_R1."""
    (A, R1), (B, S1) = read_cone(kw["cone"]), read_cone(kw["stored"])
    i = np.nonzero(B[0] <= min(R1, S1))[0]
    i = i[::max(len(i) // 400, 1)]
    off = float(np.abs(AT.OS.at(A, A[1], B[0][i]) - B[1][i]).max() / np.abs(B[1][i]).max())
    bar = float(kw.get("bar", 1e-7))
    ok = off < bar
    print(f"{'pass' if ok else 'FAIL'}  phi differs by {off:.1e} of its largest value at {len(i)} radii up to R1 (bar {bar:.0e}); "
          f"R1 {R1:.15f}, stored {S1:.15f} (stored too large by {S1 / R1 - 1:+.3%})")
    if "state" in kw:
        s = Series(kw["state"], kw.get("like"), 1.0001 if kw.get("mutate") == "omega" else 1.0)
        two = two_step_R1(s, 53 * (2 * np.pi / s.f.w) / 256)
        same = abs(two / S1 - 1) < 1e-10
        print(f"{'pass' if same else 'FAIL'}  the stored R1 is the two-step one, {two:.15f}, to {two / S1 - 1:+.1e} (bar 1e-10)")
        ok = ok and same
    return 0 if ok else 1


def refs(kw):
    """--sol's (3) state at a zero of d phi/du at the center, and its half-echo map.  The state comes straight from the series:
    it is the cone that starts at a zero (cone --zero), out to the past light cone, and C = R1 / (the last half echo's length).
    It is not evolved, unlike aim_tune.refs' states of solutions 1 and 2, because the run's own error at a zero (1e-6) is 200
    times larger half an echo later.  --run=CONE compares it with the state a run from an ordinary cone has at its second zero."""
    from concurrent.futures import ProcessPoolExecutor
    J, sol = int(kw.get("J", 80)), int(kw.get("sol", 3))
    f = AT._flow(J)
    out = dict(np.load(kw["refs12"]))
    if int(out["J"]) != J:
        raise SystemExit(f"{kw['refs12']} is on J = {int(out['J'])}, not {J}")
    os.makedirs(os.path.dirname(os.path.abspath(kw["out"])), exist_ok=True)
    head = read_head(kw["cone"])
    if "T" not in head:
        raise SystemExit(f"{kw['cone']} does not start at a zero: make it with cone --zero")
    H = AT.data(kw["cone"], f)
    H = H - H[0]
    S = np.sign(f.D20 @ H) * H
    q = np.exp(-head["Delta"] / 2)
    C = float(head["R1"] * q / (head["T"] * (1 - q)))
    target = AT.DELTA[sol] * (1.001 if kw.get("mutate") == "period" else 1)
    planted = None
    if sol < 3:
        # the state aim_tune.refs stored, on its wider domain, against this one: a check of this route on a known state
        A = AT.OS.bary(f.x, f.bw, C / float(out[f"C{sol}"]) * f.x) @ out[f"S{sol}"]
        planted = float(np.abs(A - S).max() / np.abs(S).max())
    M, lam = AT.half_map((J, C, S))
    D = float(-2 * np.log(lam))
    off = float(np.abs(M - S).max())
    x = AT.cone_x(f, S, C)
    r = AT.evolve(f, S, C, stop_at=1, always=True, sample=1)
    out[f"amp{sol}"] = max((q / (1 - q) / C - row[0]) * abs(row[2]) for row in r["record"])
    ok = abs(D - target) < 1e-6 and off < 1e-6 and abs(x - 1) < 1e-6
    print(f"{'pass' if ok else 'FAIL'}  solution {sol}, J {J}: C {C:.6f}, light cone at x {x:.7f} (bar 1 +- 1e-6), max |M(S) - S| {off:.1e} "
          f"(bar 1e-6), Delta {D:.9f} against {target:.9f} stored ({D - target:+.1e}, bar 1e-6), largest phi {np.abs(S).max():.5f}, "
          f"largest (T - u) |d phi/du| at the center {out[f'amp{sol}']:.5f}", flush=True)
    if planted is not None:
        print(f"{'pass' if planted < 1e-4 else 'FAIL'}  differs from the stored state of solution {sol} by {planted:.1e} of the largest "
              f"phi (bar 1e-4)")
        ok = ok and planted < 1e-4
    if "run" in kw:
        z = AT.evolve(f, AT.data(kw["run"], f), stop_at=2, cutting=False)["zeros"][1]
        A = AT.OS.bary(f.x, f.bw, C * z["gap"] / np.exp(z["ls"]) * f.x) @ z["S"]
        d = float(np.abs(A - S).max() / np.abs(S).max())
        print(f"{'pass' if d < 1e-4 else 'FAIL'}  the state of a run at its second zero differs by {d:.1e} of the largest phi (bar 1e-4)")
        ok = ok and d < 1e-4
    with ProcessPoolExecutor(int(kw.get("procs", 3))) as ex:
        for modes in (AT.MODES, AT.MODES + 4, AT.MODES + 10):
            A = AT.jacobian(J, C, S, ex, modes)
            w, v = np.linalg.eig(A)
            order = np.argsort(-np.abs(w))
            w, v = w[order], v[:, order]
            print(f"  map on {modes} smooth functions: largest factors "
                  + " ".join(f"{e.real:.4g}" + (f"{e.imag:+.4g}i" if e.imag else "") for e in w[:8])
                  + " | rates " + " ".join(f"{2 * np.log(abs(e)) / AT.DELTA[sol]:.4f}" for e in w[:6]), flush=True)
            if modes == AT.MODES:
                V = AT.basis(f, modes)[0] @ v[:, :2 * sol - 1]
                out[f"mu{sol}"] = w
                out[f"v{sol}"] = np.array([V[:, i].real / V[np.abs(V[:, i].real).argmax(), i].real for i in range(2 * sol - 1)])
                # how nearly the first two are eigenvectors of the map on the whole grid
                for i in range(min(2 * sol - 1, 2)):
                    e = w[i]
                    u = V[:, i] / np.abs(V[:, i]).max()
                    Mu = sum(k * AT.half_map((J, C, S + 1e-30j * g))[0].imag / 1e-30 for k, g in ((1, u.real), (1j, u.imag)))
                    print(f"    mode {i + 1}: factor {e.real:.5g}{e.imag:+.3g}i, |DM v - factor v| / |factor v| on the grid "
                          f"{np.abs(Mu - e * u).max() / np.abs(e * u).max():.1e}", flush=True)
            elif modes == AT.MODES + 4:
                out[f"mu{sol}_more"], out[f"vec{sol}"] = w, v
    out[f"S{sol}"], out[f"C{sol}"], out[f"x{sol}"], out[f"D{sol}"] = S, C, x, D
    np.savez(kw["out"], **out)
    return 0 if ok else 1


def state_out(f, A, R1, margin):
    """the series' data at a zero (a cone --zero file) on a domain that passes the past light cone by the factor margin"""
    if margin * R1 > A[0][-1] * (1 + 1e-12):
        raise SystemExit(f"the cone file ends at {A[0][-1] / R1:.3f} R1, before the margin {margin}: make it with cone --xe")
    H = AT.OS.at(A, A[1], margin * R1 * f.x)
    H = H - H[0]
    return np.sign(f.D20 @ H) * H


def mode_out(f, R, sol, mode, margin, deg):
    """growing mode number mode of the reference, beyond the light cone too, as its least-squares polynomial of degree deg"""
    g = AT._flow(int(R["J"]))
    c = np.polynomial.chebyshev.chebfit(2 * g.x / float(R[f"x{sol}"]) - 1, R[f"v{sol}"][mode - 1], deg)
    return np.polynomial.chebyshev.chebval(2 * margin * f.x - 1, c)


def series_start(cone, deg=DEG, scale=1.0):
    """aim_tune.start for solution 3 from the series' data at a zero (a cone --zero file; scale: the cone's radius times this)"""
    A, R1 = read_cone(cone)
    R1 *= scale

    def start(R, f, sol, mode, eps, margin):
        F = state_out(f, A, R1, margin)
        if eps:
            F = F + eps * np.abs(R[f"S{sol}"]).max() * mode_out(f, R, sol, mode, margin, deg)
        return F - F[0]
    return start


def border(kw):
    """aim_tune.border with solution 3's start made from the series: the state inside the past light cone and beyond it is the
    series' own (--cone), the mode a polynomial of degree --deg (6).  At D = 12 small features beyond the cone focus into black
    holes: a mode continued at degree 12 makes them beyond 1.1 times the cone (notes/AIM_THREE.md).  Exits 1 before the run when
    the start differs from the reference inside the cone (--mutate=radius: the cone's radius short by 1e-3)."""
    kw = dict(kw, margin=kw.get("margin", str(MARGIN3)), sol="3")
    margin = float(kw["margin"])
    start = series_start(kw["cone"], int(kw.get("deg", DEG)), 0.999 if kw.get("mutate") == "radius" else 1.0)
    R = np.load(kw["refs"])
    g = AT._flow(int(R["J"]))
    H = start(R, g, 3, 1, 0.0, margin)
    back = AT.OS.bary(g.x, g.bw, g.x / margin) @ H
    off = float(np.abs(back - R["S3"]).max() / np.abs(R["S3"]).max())
    print(f"{'pass' if off < 1e-6 else 'FAIL'}  the start inside the light cone differs from the reference state by {off:.1e} (bar 1e-6)")
    if not off < 1e-6:
        return 1
    AT.start = start
    return AT.border(kw)


def exterior(kw):
    """aim_three_exterior.csv: solution 3 itself (p = 0, no aim given) from two kinds of start data, aim_tune.start's rational
    continuation of the state and the series' own data, on domains of several margins over the past light cone: how far the data
    are from the series' inside and outside the cone, how the run ends (u in units of the cone's radius) and the distance to
    solution 3 at its first zeros.  Exits 1 unless the series' data at the margin used end at the end point, 1.22, and the
    rational ones at aim_tune's margin of 1.6 end more than 0.1 before it (--mutate=radius: the cone's radius short by 1e-2)."""
    A, R1 = read_cone(kw["cone"])
    if kw.get("mutate") == "radius":
        R1 *= 0.99
    R = dict(np.load(kw["refs"]))
    f = AT._flow(int(R["J"]))
    rows = ["data,margin,diff_inside_cone,diff_outside_cone,why,end_over_R1,zeros,dist_solution3_zero1,dist_solution3_zero2,"
            "dist_solution3_zero3"]
    end = {}
    for kind, margins in (("series", (1.02, 1.05, 1.1, 1.2, MARGIN3)), ("rational", (1.02, 1.05, 1.1, 1.2, MARGIN3, AT.MARGIN))):
        for margin in margins:
            F = state_out(f, A, R1, margin) if kind == "series" else AT.start(R, f, 3, 1, 0.0, margin)
            inside = outside = ""
            if margin * R1 <= A[0][-1]:
                d = np.abs(F - state_out(f, A, R1, margin))
                inside = f"{d[f.x * margin <= 1].max():.1e}"
                outside = f"{d[f.x * margin > 1].max():.1e}"
            r = AT.evolve(f, F, AT.CUT)
            dist = [AT.aligned(R, 3, (z["S"], np.exp(z["ls"]), z["gap"]))[0] for z in r["zeros"][:3]]
            end[kind, margin] = r["end"] * margin
            rows.append(f"{kind},{margin},{inside},{outside},{r['why']},{r['end'] * margin:.5f},{len(r['zeros'])},"
                        + ",".join(f"{dist[i]:.2e}" if i < len(dist) else "" for i in range(3)))
    out = kw.get("out", os.path.join(HERE, "data"))
    os.makedirs(out, exist_ok=True)
    write_csv(os.path.join(out, "aim_three_exterior.csv"), rows)
    ok = abs(end["series", MARGIN3] - 1.22) < 0.005 and end["rational", AT.MARGIN] < 1.12
    print(f"{'pass' if ok else 'FAIL'}  series data at margin {MARGIN3} end at u = {end['series', MARGIN3]:.4f} (1.22 +- 0.005), "
          f"rational data at margin {AT.MARGIN} at {end['rational', AT.MARGIN]:.4f} (bar below 1.12)")
    return 0 if ok else 1


def write_csv(path, rows):
    with open(path, "w", encoding="utf-8", newline="\n") as h:
        h.write("\n".join(rows) + "\n")
    print(f"{os.path.basename(path)}: {len(rows) - 1} rows")


PARTED = 1e-2   # a border's two ends have parted when their fields differ by this


def parting(R, E):
    """how the two ends of a border come apart: the difference of their fields at every zero both have, its factor per half period while
    the lower end is on solution 1 and the difference is between the rounding and 0.1, and the largest difference of the field at the
    center before the first of them ends.  Ends that stay one trajectory and are told apart only by how the run stops are no border
    (notes/AIM_FLOW.md)."""
    lo, hi = E["lo"], E["hi"]
    d = [float(np.abs(x - y).max()) for x, y in zip(lo["S"], hi["S"])]
    a, b = lo["record"], hi["record"]
    u = a[:, 0][a[:, 0] <= b[-1, 0]]
    rec = float(np.abs(a[: len(u), 1] - np.interp(u, b[:, 0], b[:, 1])).max())
    on = [AT.aligned(R, 1, (lo["S"][i], lo["s"][i], lo["gap"][i]))[0] < AT.NEAR for i in range(len(d))]
    ratios = [d[i] / d[i - 1] for i in range(1, len(d)) if on[i] and d[i - 1] > 1e-13 and d[i] < 0.1]
    factor = float(np.exp(np.mean(np.log(ratios)))) if ratios else np.nan
    off = max(abs(r / factor - 1) for r in ratios) if ratios else np.nan
    return dict(zeros=len(d), first=d[0] if d else np.nan, last=d[-1] if d else np.nan, factor=factor, off=off,
                fit=len(ratios), record=rec, parted=bool(max(d + [rec]) >= PARTED))


def table(kw):
    """aim_three_runs.csv (one row per border), aim_three_zeros.csv (every zero of both ends, with its distance to solutions 1, 2
    and 3) and aim_three_refs.csv (the three reference states) from the
    border runs in the folders of --dir"""
    paths = kw["refs"].split(",")
    refs_ = dict(np.load(paths[0]))
    out = kw.get("out", os.path.join(HERE, "data"))
    os.makedirs(out, exist_ok=True)
    zr = ["run,end,zero,u,T_minus_u,gap_ratio,peak,domain_over_gap,dist_solution1,dist_solution2,dist_solution3,amp_center,"
          "lo_hi_difference,change_from_last_zero"]
    ru = ["run,sol,mode,eps,J,dd,cut,margin,aim,p_lo,p_hi,why_lo,why_hi,mu_max_lo,mu_max_hi,zeros_lo,zeros_hi,zeros_shared,seconds"]
    bo = ["run,why_lo,why_hi,zeros_both,difference_first_zero,difference_last_zero,factor_on_solution1,largest_step_off,"
          "steps_in_factor,difference_of_center_field,parted"]
    for root in kw["dir"].split(","):
        for name in sorted(os.listdir(root)):
            path = os.path.join(root, name, "border.json")
            if not os.path.exists(path):
                continue
            j = json.load(open(path, encoding="utf-8"))
            # the float64 runs of a start carry their margin: the same name is a double-double run's too
            rid = name + ("" if j.get("dd") else f"_f64_m{j['margin']:g}") + ("_aim" if j["aim"] else "")
            if "failed" in j:
                ru.append(f"{rid},{j['sol']},{j['mode']},{j['eps']},{j['J']},{int(j.get('dd', False))},{j['cut']},{j['margin']},"
                          f"{j['aim'] or ''},,,{j['failed']},,,,,,,")
                continue
            E = {t: AT.load_end(root, name, t) for t in ("lo", "hi")}
            shared = j["bracket"][-1]["shared"]
            top = {v["p"]: v["top"] for v in j["steps"]}
            ru.append(f"{rid},{j['sol']},{j['mode']},{j['eps']},{j['J']},{int(j.get('dd', False))},{j['cut']},{j['margin']},"
                      f"{j['aim'] or ''},{j['lo']},{j['hi']},{E['lo']['why']},{E['hi']['why']},{top[j['lo']]:.4f},{top[j['hi']]:.4f},"
                      f"{len(E['lo']['u'])},{len(E['hi']['u'])},{shared},{j['seconds']:.0f}")
            g = parting(refs_, E)
            bo.append(f"{rid},{E['lo']['why']},{E['hi']['why']},{g['zeros']},{g['first']:.3e},{g['last']:.3e},{g['factor']:.4g},"
                      f"{g['off']:.3f},{g['fit']},{g['record']:.3e},{int(g['parted'])}")
            # the end point from the run itself, as in aim_tune.table
            n = max(shared - 1, 1)
            for t, e in E.items():
                other = E["hi" if t == "lo" else "lo"]
                if len(e["u"]) > n:
                    ratio = min(max(e["gap"][n] / e["gap"][n - 1], 0.1), 0.5)
                    T = e["u"][n] + e["gap"][n] * ratio / (1 - ratio)
                else:
                    T = float(e["end"])
                rec = e["record"]
                for i in range(len(e["u"])):
                    dom, gap = e["s"][i], e["gap"][i]
                    d = [AT.aligned(refs_, k, (e["S"][i], dom, gap))[0] for k in (1, 2, 3)]
                    seg = rec[(rec[:, 0] >= (e["u"][i - 1] if i else 0.0)) & (rec[:, 0] <= e["u"][i])]
                    amp = (np.abs(seg[:, 2]) * np.maximum(T - seg[:, 0], 0)).max() if len(seg) else np.nan
                    diff = np.abs(e["S"][i] - other["S"][i]).max() if i < len(other["u"]) else np.nan
                    change = np.abs(e["S"][i] - e["S"][i - 1]).max() if i else np.nan
                    ratio = f"{gap / e['gap'][i - 1]:.6f}" if i else ""
                    zr.append(f"{rid},{t},{i + 1},{e['u'][i]:.12f},{T - e['u'][i]:.6e},{ratio},{e['peak'][i]:.6f},{dom / gap:.4f},"
                              f"{d[0]:.6e},{d[1]:.6e},{d[2]:.6e},{amp:.5f},{diff:.3e},{change:.4e}")
    rf = ["solution,J,Delta,domain_over_gap,amp_center,mode,factor_re,factor_im,rate,from_first_grid,dist_to_solution1,"
          "dist_to_solution2"]
    first = _states(refs_)
    for path in paths:
        other = dict(np.load(path))
        J = int(other["J"])
        for k, (S, C) in _states(other).items():
            g, h = AT._flow(int(refs_["J"])), AT._flow(J)
            d = AT.OS.bary(h.x, h.bw, g.x) @ S - first[k][0]
            off = float(np.abs(d[g.x <= float(refs_[f"x{k}"])]).max() / np.abs(first[k][0]).max())
            # the distance between two solutions, in the frame of the one with the smaller domain
            apart = ["" if j >= k else f"{AT.aligned(other, k, (other[f'S{j}'], float(other[f'C{j}']), 1.0))[0]:.4f}" for j in (1, 2)]
            for i, e in enumerate(other[f"mu{k}_more" if k < 3 else f"mu{k}"][:4]):
                rf.append(f"{k},{J},{float(other[f'D{k}']):.9f},{C:.6f},{float(other[f'amp{k}']):.5f},{i + 1},{e.real:.6f},{e.imag:.6f},"
                          f"{2 * np.log(abs(e)) / float(other[f'D{k}']):.6f},{off:.2e},{apart[0]},{apart[1]}")
    for stem, rows in (("runs", ru), ("zeros", zr), ("borders", bo), ("refs", rf)):
        write_csv(os.path.join(out, f"aim_three_{stem}.csv"), rows)
    return 0


def read_rows(data, stem):
    with open(os.path.join(data, f"aim_three_{stem}.csv"), encoding="utf-8") as h:
        return list(csv.DictReader(h))


def on_solution1(z):
    """which zeros are on solution 1: close in the field and in the gap ratio"""
    q1 = np.exp(-AT.DELTA[1] / 2)
    return [float(v["dist_solution1"]) < AT.NEAR and v["gap_ratio"] != "" and abs(float(v["gap_ratio"]) - q1) < AT.NEAR_Q for v in z]


def paths(runs, zeros):
    """for each run, from its lower end over the zeros both ends share: the zeros both ends hold on solution 1, the first of them,
    and the closest approach to solution 2 before it"""
    out = {}
    for r in runs:
        n = int(r["zeros_shared"] or 0)
        z = {t: [v for v in zeros if v["run"] == r["run"] and v["end"] == t][:n] for t in ("lo", "hi")}
        held = min(AT.longest(on_solution1(z[t]))[0] for t in ("lo", "hi"))
        length, at = AT.longest(on_solution1(z["lo"]))
        before = z["lo"][:at] if length else z["lo"]
        d2 = [(float(v["dist_solution2"]), int(v["zero"])) for v in before if v["dist_solution2"] != "nan"]
        d3 = float(z["lo"][0]["dist_solution3"]) if z["lo"] else np.nan
        out[r["run"]] = dict(shared=n, held=held, first=at + 1 if length else 0, d2=min(d2) if d2 else (np.nan, 0), d3=d3, z=z["lo"])
    return out


def check(kw):
    """exit 1 on a missed bar.  Judged: the double-double runs from solution 3 at the margin of 1.4 with eps up to 1e-3.
    --mutate=swap reads solution 2's distance as solution 1's; --mutate=aim judges the runs with a held end point in the place of
    the tuned ones; --mutate=rate takes solution 1's growing rate 2 % high; --mutate=margin moves the p* of the margin-1.2 runs
    by 1 %; --mutate=known moves AIM_TUNE's p* by 1e-4; --mutate=second leaves
    the second number's small values out; --mutate=border judges the runs whose ends never part as well;
    --mutate=grow exchanges the differences of the fourth and fifth zero."""
    data = kw.get("data", os.path.join(HERE, "data"))
    mutate = kw.get("mutate", "")
    runs, zeros = read_rows(data, "runs"), read_rows(data, "zeros")
    if mutate == "swap":
        for v in zeros:
            v["dist_solution1"], v["dist_solution2"] = v["dist_solution2"], v["dist_solution1"]
    near = [r for r in runs if r["sol"] == "3" and r["p_lo"] and abs(float(r["eps"])) <= 1e-3]
    tuned = [r for r in near if r["dd"] == "1" and float(r["margin"]) == MARGIN3 and (bool(r["aim"]) == (mutate == "aim"))]
    if mutate == "aim":
        tuned = [r for r in near if r["aim"]]
    bad = []

    def bar(ok, text):
        print(("pass  " if ok else "FAIL  ") + text)
        if not ok:
            bad.append(text)
    B = {v["run"]: v for v in read_rows(data, "borders")}
    # solution 1's growing mode, per half period
    grow = float(np.exp(AT.RT_RATES[1][0] * (1.02 if mutate == "rate" else 1) * AT.DELTA[1] / 2))
    for r in [r for r in tuned if B[r["run"]]["parted"] != "1"]:
        print(f"      {r['run']}: no border shown: the ends differ by {float(B[r['run']]['difference_last_zero']):.1e} at their last zero "
              f"and {float(B[r['run']]['difference_of_center_field']):.1e} at the center ({r['why_lo']} and {r['why_hi']}); not judged")
    if mutate != "border":
        tuned = [r for r in tuned if B[r["run"]]["parted"] == "1"]
    P = paths(tuned, zeros)
    bar(len(tuned) >= 5, f"{len(tuned)} double-double runs with a border (bar: 5)")
    for r in tuned:
        v = B[r["run"]]
        f, off, n = float(v["factor_on_solution1"]), float(v["largest_step_off"]), int(v["steps_in_factor"])
        room = 0.02 if r["J"] == "80" else 0.15
        bar(v["parted"] == "1" and n >= 3 and abs(f / grow - 1) < room,
            f"{r['run']}: the ends part from {float(v['difference_first_zero']):.1e} to {float(v['difference_last_zero']):.1e} over "
            f"{v['zeros_both']} zeros, on solution 1 by {f:.2f} per half period over {n} steps (solution 1's mode {grow:.2f}, bar "
            f"{room:.0%}), one step at most {off:.0%} off")
    measured = 0
    for r in tuned:
        p = P[r["run"]]
        print(f"      {r['run']}: J {r['J']}, p* {float(r['p_lo']):.9e}, ends share {p['shared']} zeros; distance to solution 3 at zero 1 "
              f"{p['d3']:.2e}; closest to solution 2 before solution 1 {p['d2'][0]:.3f} at zero {p['d2'][1]}; on solution 1 from zero "
              f"{p['first']}, {p['held']} half periods in both ends")
        bar(p["held"] >= AT.HELD, f"{r['run']}: solution 1 held for {AT.HELD} half periods by both ends")
        bar(p["d2"][0] > AT.NEAR, f"{r['run']}: no zero within {AT.NEAR} of solution 2 before solution 1")
        first, at = AT.longest([float(v["dist_solution1"]) < AT.NEAR for v in p["z"]])[::-1]
        d = [float(v["lo_hi_difference"]) for v in p["z"][first:first + at] if 1e-13 < float(v["lo_hi_difference"]) < 1e-2]
        if len(d) >= 4:
            # the median step: the first steps still hold the approach to solution 1, which a line through all of them takes in
            g, line = float(np.median(np.divide(d[1:], d[:-1]))), AT.rate(d)[0]
            text = (f"{r['run']}: the ends separate by {g:.2f} per half period, the median step over {len(d)} zeros on solution 1 "
                    f"(a line through them gives {line:.2f}; its growing mode {grow:.2f}, {g / grow - 1:+.2%})")
            if int(r["J"]) >= 80:
                measured += 1
                bar(abs(g / grow - 1) < 0.01, text + ", bar 1 %")
            else:
                print("      " + text)
    bar(measured >= 3, f"leaving factor measured on {measured} runs of J 80 (bar: 3)")
    # the data beyond the light cone: the float64 borders at margins 1.2 and 1.4
    other = {(r["mode"], r["eps"], r["J"]): float(r["p_lo"]) for r in near if r["dd"] == "0" and float(r["margin"]) == 1.2 and not r["aim"]}
    n = 0
    for r in near:
        key = (r["mode"], r["eps"], r["J"])
        if r["dd"] == "0" and float(r["margin"]) == MARGIN3 and not r["aim"] and key in other:
            a, b = float(r["p_lo"]), other[key] * (1.01 if mutate == "margin" else 1)
            # a start on solution 3 has p* = 0, so its two are compared absolutely
            off, limit = (abs(a - b), 1e-7) if float(r["eps"]) == 0 else (abs(b / a - 1), 5e-3)
            n += 1
            bar(off < limit, f"{r['run']}: p* at margins {MARGIN3} and 1.2 differ by {off:.1e} (bar {limit:.0e})")
    bar(n >= 5, f"margins compared on {n} starts (bar: 5)")
    # every border that parts: its difference grows at each zero until it reaches the threshold
    shrunk, parted = [], [k for k, v in B.items() if v["parted"] == "1"]
    for k in parted:
        d = [float(v["lo_hi_difference"]) for v in zeros if v["run"] == k and v["end"] == "lo" and v["lo_hi_difference"] != "nan"]
        if mutate == "grow" and len(d) > 4:
            d[3], d[4] = d[4], d[3]
        stop = next((i for i, v in enumerate(d) if v >= PARTED), len(d))
        if any(d[i] <= d[i - 1] for i in range(1, min(stop + 1, len(d))) if d[i - 1] > 1e-13):
            shrunk.append(k)
    bar(len(parted) >= 20 and not shrunk,
        f"{len(parted)} borders whose ends part: the difference grows at every zero until it reaches {PARTED:g} in all but {len(shrunk)}")
    # every start, and the borders that are none
    mine = [r for r in runs if r["sol"] == "3"]
    starts = {(r["mode"] if float(r["eps"]) else "0", float(r["eps"])) for r in mine}
    none = [r["run"] for r in mine if r["run"] not in B]
    flat = [r["run"] for r in mine if r["run"] in B and B[r["run"]]["parted"] != "1"]
    print(f"      {len(starts)} starts from solution 3 in {len(mine)} border searches: {len(mine) - len(none) - len(flat)} borders whose ends "
          f"part, {len(flat)} whose ends do not ({' '.join(flat)}), {len(none)} searches with no change of side ({' '.join(none)})")
    # a second tuned number: the share of mode 2, with p bisected at each (float64, J 60)
    scan = [r for r in near if r["dd"] == "0" and float(r["margin"]) == MARGIN3 and not r["aim"] and r["mode"] == "2" and r["J"] == "60"
            and not (mutate == "second" and abs(float(r["eps"])) < 1e-4)]
    closest = sorted((float(r["eps"]), p["d2"][0], p["d2"][1]) for r, p in zip(scan, paths(scan, zeros).values()))
    for eps, d, at in closest:
        print(f"      eps {eps:+.2e} of mode 2: closest to solution 2 before solution 1 {d:.3f} at zero {at}")
    best = min(closest, key=lambda v: v[1] if np.isfinite(v[1]) else 9, default=(0, 9, 0))
    bar(best[1] < AT.NEAR, f"with a second tuned number the closest pass to solution 2 is {best[1]:.3f}, at eps {best[0]:+.2e} (bar: under {AT.NEAR})")
    # the known case: AIM_TUNE's start from solution 2, its p* made again here
    with open(os.path.join(data, "aim_tune_runs.csv"), encoding="utf-8") as h:
        note = float(next(v for v in csv.DictReader(h) if v["run"] == "s2_m2_e1e-3_J80")["p_lo"]) * (1.0001 if mutate == "known" else 1)
    for name, limit, what in (("s2_m2_e1e-3_J80", 2e-5, "from data rebuilt here"), ("s2_m2_e1e-3_storedF0_f64_m1.6", 1e-6, "from the stored data, float64")):
        v = next((v for v in runs if v["run"] == name), None)
        bar(v is not None and abs(float(v["p_lo"]) / note - 1) < limit,
            f"known case {what}: p* {float(v['p_lo']) if v else np.nan:.9e}, AIM_TUNE's {note:.9e}, off {abs(float(v['p_lo']) / note - 1) if v else np.nan:.1e} "
            f"(bar {limit:.0e})")
    print("ok" if not bad else f"{len(bad)} missed")
    return 1 if bad else 0


def _states(refs_):
    return {k: (refs_[f"S{k}"], float(refs_[f"C{k}"])) for k in (1, 2, 3)}


def main(argv):
    kw, A = AT.OS.args(argv)
    A = [v for v in A if not v.startswith('--')]
    kw.update({v[2:]: '1' for v in argv if v.startswith('--') and '=' not in v})
    known = {'state', 'out', 'D', 'like', 'steps', 'tau0', 'mutate', 'cone', 'stored', 'bar', 'refs12', 'J', 'zero', 'run', 'sol', 'procs', 'refs',
             'dir', 'data', 'xe', 'name', 'mode', 'eps', 'dd', 'mid', 'width', 'step', 'cut', 'bh', 'tol', 'aim', 'margin', 'deg'}
    if set(kw) - known:
        raise SystemExit(f'unknown option: {sorted(set(kw) - known)}')
    commands = {"cone": cone, "compare": compare, "refs": refs, "table": table, "border": border, "exterior": exterior, "check": check}
    if not A or A[0] not in commands:
        print(__doc__)
        return 2
    return commands[A[0]](kw)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
