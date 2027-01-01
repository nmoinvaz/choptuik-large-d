#!/usr/bin/env python3
"""aim_three.py: where a collapse goes that starts next to solution 3 at D = 12, strength and aim tuned together (#1331; notes/AIM_THREE.md).
The collapse, the aim and the bisection are aim_tune.py's.  This file makes the data of solution 3 and reads the distance to solutions
1, 2 and 3.

    aim_three.py cone  --state=FILE --out=FILE [--D=12] [--like=FILE] [--steps=2000] [--mutate=omega]
                                      (phi(r) of a series solution on an outgoing null cone, out to its end point's past light cone)
    aim_three.py compare --cone=FILE --stored=FILE [--bar=1e-7]                   (exit 1 when the two cones differ by more)
    aim_three.py refs  --cone=FILE --refs12=FILE --out=FILE [--J=80] [--zero=0] [--newton=6] [--procs=3] [--mutate=period]
                                      (the state of solution 3 at a zero and its half-echo map, stored beside solutions 1 and 2)
    aim_three.py table --refs=FILE,FILE --dir=DIR [--out=data] [--field=NAME,...]     (CSV files from DIR's runs)
    aim_three.py check [--data=data] [--mutate=swap|aim|rate|known|period]            (exit 1 on a missed bar)

The runs themselves are `aim_tune.py border --sol=3 --refs=REFS3`.  A --state file is the series solver's text (gzipped or not) or the
npz of conv_v.py.  The stored CSV files come from, with RAW the folder I1331-aim3-surface of choptuik-large-d-raw2:
    aim_three.py table --refs=RAW/refs/refs3_J80.npz,RAW/refs/refs3_J60.npz --dir=RAW/runs --field=s3_m1_e1e-3_J80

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
AT.DELTA[3] = DELTA3
SOLS = (1, 2, 3)
GROWING = 5                             # solution n has 2n - 1 growing modes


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
    tau0 = float(kw["tau0"]) if "tau0" in kw else 53 * (2 * np.pi / s.f.w) / 256
    r, phi, R1, x1, c1 = cone_of(s, steps, tau0=tau0)
    delta = float(2 * np.pi / s.f.w)
    with open(out, "w", encoding="utf-8", newline="\n") as h:
        h.write(f"# R1 {R1!r}\n# state {os.path.basename(state)} D {D:g} M {int(z['M'])} J {int(z['J'])} Delta {delta!r} tau0 {tau0!r}\n")
        for a, b in zip(r, phi):
            h.write(f"{a:.17e} {b:.17e}\n")
    print(f"cone: R1 {R1!r}, Delta {delta!r}, x at R1 {x1:.14f}, c there {c1:.12f}, largest |phi| {np.abs(phi).max():.6f}, "
          f"cone's Newton step {s.cone_step:.1e}, lapse tail {s.f.tail:.1e}")
    return 0 if abs(x1 - 1) < 1e-8 else 1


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


def main(argv):
    kw, A = AT.OS.args(argv)
    A = [v for v in A if not v.startswith('--')]
    known = {'state', 'out', 'D', 'like', 'steps', 'tau0', 'mutate', 'cone', 'stored', 'bar', 'refs12', 'J', 'zero', 'newton', 'procs', 'refs',
             'dir', 'field', 'data'}
    if set(kw) - known:
        raise SystemExit(f'unknown option: {sorted(set(kw) - known)}')
    commands = {"cone": cone, "compare": compare}
    if not A or A[0] not in commands:
        print(__doc__)
        return 2
    return commands[A[0]](kw)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
