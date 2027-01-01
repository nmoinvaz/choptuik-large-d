"""Where growth ends for waves with many lobes on solution 1, on a third discretization: fifth-order upwind finite
differences on [x_in, 1] in r = Pi + W_x, s = Pi - W_x [Jiang-Shu's linear stencil], RK4 in time, and the largest
eigenvalues of the half-echo map by block Arnoldi.

    python3 solver/newmath/wave_lobes.py forecast --out=solver/newmath/wave_lobes_forecast.csv
    python3 solver/newmath/wave_lobes.py check --out=solver/newmath/wave_lobes_checks.csv [--mutate=mass|phase]
    python3 solver/newmath/wave_lobes.py zeros --out=solver/newmath/wave_lobes_zeros.csv [--l=8,16,32,64,128]
    python3 solver/newmath/wave_lobes.py zeros --l=64 --mutate=edge   (the inner edge twice as far out: must exit 1)
    python3 solver/newmath/wave_lobes.py above --out=solver/newmath/wave_lobes_above.csv [--mutate=below]

zeros also writes wave_lobes_rates.csv, every rate it computed.  forecast reads where growth ends at l = 2, 4, 8, 16
(wave_second_zeros.csv) and writes what two laws give at l = 32, 64, 128.  Both end at D = 3.4625, where the two light
rings merge.

    power   D_end - 3.4625 = A (l + (n - 1)/2)^-p, n = D_end - 2; A and p from l = 8 and 16
    log     sqrt(D_end - 3.4625) ln l = K; K from l = 16
"""
import argparse
import csv
import math
import os
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np

import wave_second as second

HERE = os.path.dirname(os.path.abspath(__file__))
MERGE = 3.4625
XS = 0.25        # the grid is uniform in u = ln x + x / XS
GAMMA = 10.0     # damping of Phi - W_x
KTHETA = 2048    # values of c and a kept per half echo
CFL = 1.0
TOL = 1e-8


# ---------------------------------------------------------------- finite differences and the half-echo map
def grid(x_in, N):
    """N points up to x = 1, uniform in u, the first one step above x_in; x, dx/du, the step in u."""
    u0, u1 = math.log(x_in) + x_in / XS, 1.0 / XS
    h = (u1 - u0) / N
    u = u0 + h * np.arange(1, N + 1)
    x = np.where(u < 1.0, np.exp(np.minimum(u, 1.0)), XS * u)
    for _ in range(60):
        x = np.maximum(x - (np.log(x) + x / XS - u) / (1.0 / x + 1.0 / XS), 0.3 * x)
    x[-1] = 1.0
    return x, x * XS / (x + XS), h


EXTRAPOLATE = np.array([[1.0, -5.0, 10.0, -10.0, 5.0], [5.0, -24.0, 45.0, -40.0, 15.0], [15.0, -70.0, 126.0, -105.0, 35.0]])


def pad(f, P):
    """three ghost values each side: zero below x_in, extrapolated above x = 1."""
    P[:, 3:-3] = f
    P[:, :3] = 0.0
    P[:, -3:] = f[:, -5:] @ EXTRAPOLATE.T


class Grid:
    """W, r = Pi + W_x, s = Pi - W_x of a block of waves on the grid:
        W_t = -x Phi + c Pi,
        r_t = -(x - c) r_x - r + c_x Pi + (c_x + n c / x) Phi - c L a^2 W / x^2 - GAMMA (Phi - W_x),
        s_t = -(x + c) s_x - s - c_x Pi + (c_x + n c / x) Phi - c L a^2 W / x^2 + GAMMA (Phi - W_x),
    with Phi = (r - s) / 2, Pi = (r + s) / 2, L = l (l + n - 1) and c_x = c (n - 1) (a^2 - 1) / x."""

    def __init__(self, bg, l, n, x_in, N, cfl=CFL, mass=1.0):
        """bg: a stored state, or None for flat space."""
        self.x, xu, self.h = grid(x_in, N)
        self.N, self.n, self.L = N, n, mass * l * (l + n - 1.0)
        self.ixu = 1.0 / xu
        if bg is None:
            self.T, self.omega = 0.5, 1.0
            self.c = self.a = np.ones((1, N))
        else:
            self.T, self.omega = bg.T, bg.omega
            table = bg.table(self.x)
            theta = math.pi * np.arange(KTHETA) / KTHETA
            self.c = np.ascontiguousarray(second.trig(table[:, 3], theta, 1.0).T)
            self.a = np.ascontiguousarray(second.trig(table[:, 2], theta, 1.0).T)
        c, a = self.c.max(axis=0), self.a.max(axis=0)
        dt = min(cfl * np.min(self.h * xu / (self.x + c)), 2.0 * cfl / (math.sqrt(self.L) * np.max(c * a / self.x)))
        self.nt = int(math.ceil(self.T / dt))

    def coefficients(self, t):
        """c, a at time t by cubic interpolation in theta."""
        K = len(self.c)
        if K == 1:
            return self.c[0], self.a[0]
        j = self.omega * t / math.pi * K
        i = math.floor(j)
        f = j - i
        w = (-f * (f - 1) * (f - 2) / 6, (f + 1) * (f - 1) * (f - 2) / 2, -(f + 1) * f * (f - 2) / 2, (f + 1) * f * (f - 1) / 6)
        k = [(i + d) % K for d in (-1, 0, 1, 2)]
        return (w[0] * self.c[k[0]] + w[1] * self.c[k[1]] + w[2] * self.c[k[2]] + w[3] * self.c[k[3]],
                w[0] * self.a[k[0]] + w[1] * self.a[k[1]] + w[2] * self.a[k[2]] + w[3] * self.a[k[3]])

    def rhs(self, t, Y, P):
        W, r, s = Y
        c, a = self.coefficients(t)
        x, h = self.x, self.h
        cx = c * (self.n - 1.0) * (a * a - 1.0) / x
        Phi, Pi = 0.5 * (r - s), 0.5 * (r + s)
        source = (cx + self.n * c / x) * Phi - (self.L * c * a * a / x ** 2) * W
        pad(W, P)
        DW = (P[:, 6:] - P[:, :-6] - 9.0 * (P[:, 5:-1] - P[:, 1:-5]) + 45.0 * (P[:, 4:-2] - P[:, 2:-4])) * (self.ixu / (60 * h))
        damp = GAMMA * (Phi - DW)
        pad(r, P)          # upwind from above: r moves inward
        Dr = (3.0 * P[:, 1:-5] - 30.0 * P[:, 2:-4] - 20.0 * P[:, 3:-3] + 60.0 * P[:, 4:-2] - 15.0 * P[:, 5:-1]
              + 2.0 * P[:, 6:]) * (self.ixu / (60 * h))
        pad(s, P)          # upwind from below: s moves outward
        Ds = (-2.0 * P[:, :-6] + 15.0 * P[:, 1:-5] - 60.0 * P[:, 2:-4] + 20.0 * P[:, 3:-3] + 30.0 * P[:, 4:-2]
              - 3.0 * P[:, 5:-1]) * (self.ixu / (60 * h))
        return np.stack([c * Pi - x * Phi,
                         (c - x) * Dr - r + cx * Pi + source - damp,
                         -(c + x) * Ds - s - cx * Pi + source + damp])

    def half_echo(self, V):
        """the block V, shape (3 N, k), after half an echo (RK4)."""
        k = V.shape[1]
        Y = np.ascontiguousarray(V.T.reshape(k, 3, self.N).swapaxes(0, 1))
        P = np.empty((k, self.N + 6))
        dt = self.T / self.nt
        for step in range(self.nt):
            t = step * dt
            k1 = self.rhs(t, Y, P)
            k2 = self.rhs(t + dt / 2, Y + dt / 2 * k1, P)
            k3 = self.rhs(t + dt / 2, Y + dt / 2 * k2, P)
            k4 = self.rhs(t + dt, Y + dt * k3, P)
            Y = Y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        return np.ascontiguousarray(Y.swapaxes(0, 1).reshape(k, 3 * self.N).T)

    def start(self, k, seed=1):
        """k waves W and Pi made of bumps at random places."""
        rng = np.random.default_rng(seed)
        u = np.log(self.x) + self.x / XS
        out = np.empty((3 * self.N, k))
        for i in range(k):
            f = np.zeros((2, self.N))
            for row in f:
                for _ in range(4):
                    centre = rng.uniform(u[0] + 0.5, u[-1] - 0.5)
                    row += rng.standard_normal() * np.exp(-((u - centre) / rng.uniform(0.08, 0.3)) ** 2)
            Wx = np.gradient(f[0], self.x)
            out[:, i] = np.concatenate([f[0], f[1] + Wx, f[1] - Wx])
        return out


def leading(g, block=4, most=60, tol=TOL, want=2, log=None):
    """the eigenvalues of the half-echo map of largest modulus by block Arnoldi: (rows of (Re lambda, |Im lambda|,
    residual) for the first want pairs, blocks used)."""
    Q = np.linalg.qr(g.start(block))[0]
    basis, H, last = Q, np.zeros((0, 0)), None
    for m in range(1, most + 1):
        Z = g.half_echo(basis[:, -block:])
        C = np.zeros((basis.shape[1], block))
        for _ in range(2):
            co = basis.T @ Z
            Z = Z - basis @ co
            C += co
        Q, R = np.linalg.qr(Z)
        size = m * block
        grown = np.zeros((size, size))
        grown[:H.shape[0], :H.shape[1]] = H
        grown[:, -block:] = C
        if m > 1:
            grown[-block:, -2 * block:-block] = last
        H, last = grown, R
        mu, V = np.linalg.eig(H)
        rows = []
        for i in np.argsort(-np.abs(mu)):
            if mu[i].imag < -1e-9 * abs(mu[i]) or mu[i] == 0:
                continue
            lam = np.log(mu[i]) / g.T
            res = np.linalg.norm(R @ V[-block:, i]) / np.linalg.norm(V[:, i]) / abs(mu[i])
            rows.append((float(lam.real), float(abs(lam.imag)), float(res)))
            if len(rows) == want:
                break
        if log:
            log("  block %d  " % m + "  ".join("re %+.6f im %.5f res %.1e" % r for r in rows))
        if m >= 6 and rows and rows[0][2] <= tol:
            return rows, m
        basis = np.hstack([basis, Q])
    return rows, most


# ---------------------------------------------------------------- the background between stored states
STATE_AT = {D: "lowDmac15_D%.4f_M160" % D for D in (3.425, 3.45, 3.475, 3.5, 3.55)}


class Between:
    """solution 1 at any D from 3.425 to 3.55: c, a, p, m and the echo by the cubic in D through the four nearest
    stored states, which keep one phase in the echo."""

    def __init__(self, D, leave_out=None, shift=0):
        have = sorted(d for d in STATE_AT if d != leave_out)
        near = sorted(sorted(have, key=lambda d: abs(d - D))[:4])
        if D in near:
            near = [D]
        self.weights = [np.prod([(D - e) / (d - e) for e in near if e != d]) for d in near]
        self.states = [second.Background(STATE_AT[d]) for d in near]
        self.shift = shift
        self.D, self.n = D, D - 2.0
        self.T = float(sum(w * b.T for w, b in zip(self.weights, self.states)))
        self.omega = math.pi / self.T
        self.name = "+".join(b.name for b in self.states)

    def table(self, xs):
        out = 0.0
        for i, (w, b) in enumerate(zip(self.weights, self.states)):
            t = b.table(xs)
            out = out + w * (np.roll(t, self.shift, axis=2) if i == 0 else t)
        return out


# ---------------------------------------------------------------- rates and where growth ends
# l: the inner edge of the grid and two numbers of points
SETUP = {8: (0.004, 400, 800), 16: (0.012, 800, 1600), 32: (0.025, 1600, 3200), 64: (0.04, 3200, 6400),
         128: (0.035, 6400, 9600)}
NEAR = (3.45, 3.475, 3.5)


def rate(l, D, N, x_in, mass=1.0, leave_out=None, shift=0):
    bg = Between(D, leave_out, shift)
    g = Grid(bg, l, bg.n, x_in, N, mass=mass)
    rows, blocks = leading(g)
    return {"re": rows[0][0], "im": rows[0][1], "res": rows[0][2], "nt": g.nt, "blocks": blocks}


def rate_row(l, D, N, x_in, got):
    return {"l": l, "D": "%.6f" % D, "N": N, "x_in": "%g" % x_in, "Nt": got["nt"], "re": "%.6f" % got["re"],
            "im_folded": "%.6f" % got["im"], "residual": "%.1e" % got["res"], "blocks": got["blocks"]}


def zero_job(job):
    """secant in D for Re lambda = 0, from 3.475 and 3.5."""
    l, N, x_in, start = job
    D0, D1 = start
    rows = []

    def f(D):
        got = rate(l, D, N, x_in)
        rows.append(rate_row(l, D, N, x_in, got))
        print("l=%-3d N=%-5d x_in=%g D=%.6f re %+.6f im %.5f res %.1e" %
              (l, N, x_in, D, got["re"], got["im"], got["res"]), flush=True)
        return got["re"]

    f0, f1 = f(D0), f(D1)
    for _ in range(12):
        D2 = D1 - f1 * (D1 - D0) / (f1 - f0)
        D2 = min(max(D2, 3.44), 3.54)
        if abs(D2 - D1) < 2e-5:
            break
        D0, f0 = D1, f1
        D1, f1 = D2, f(D2)
    return l, N, x_in, D2, (f1 - f0) / (D1 - D0), rows


def cmd_zeros(args):
    """where growth ends, at two numbers of points, and the shift when the inner edge is halved."""
    ls = [int(v) for v in args.l.split(",")]
    jobs = []
    for l in ls:
        x_in, N, N2 = SETUP[l]
        if args.mutate == "edge":
            x_in *= 2.0
        jobs += [(l, N, x_in, (3.475, 3.5)), (l, N2, x_in, (3.475, 3.5))]
    zeros, rates, got = [], [], {}
    for l, N, x_in, D, slope, rows in second.run(zero_job, jobs, args.procs):
        got[l, N] = (D, slope)
        rates += rows
        if args.out:
            write_csv(args.out.replace("zeros", "rates"), rates)
        print("l=%-3d N=%-5d growth ends at D = %.5f (dRe/dD %.2f)" % (l, N, D, slope), flush=True)
    used = {l: SETUP[l][0] * (2.0 if args.mutate == "edge" else 1.0) for l in ls}
    halved = [(l, SETUP[l][1], used[l] / 2, got[l, SETUP[l][1]][0]) for l in ls]
    edge = {}
    for l, N, x_in, D, r in second.run(edge_job, halved, args.procs):
        rates.append(rate_row(l, D, N, x_in, r))
        edge[l] = -r["re"] / got[l, N][1]
    for l in ls:
        x_in, N, N2 = SETUP[l]
        zeros.append({"l": l, "D_end": "%.5f" % got[l, N2][0], "N": N2, "D_end_coarse": "%.5f" % got[l, N][0], "N_coarse": N,
                      "x_in": "%g" % used[l], "shift_x_in_halved": "%.1e" % edge[l], "slope": "%.2f" % got[l, N2][1]})
        print(zeros[-1])
    if args.out:
        write_csv(args.out, zeros)
        write_csv(args.out.replace("zeros", "rates"), rates)
    bad = [z for z in zeros if abs(float(z["D_end"]) - float(z["D_end_coarse"])) > RESOLVED or
           abs(float(z["shift_x_in_halved"])) > RESOLVED]
    print("largest change of D_end with resolution or inner edge %.1e (bar %.0e)" %
          (max(max(abs(float(z["D_end"]) - float(z["D_end_coarse"])), abs(float(z["shift_x_in_halved"]))) for z in zeros),
           RESOLVED))
    return 1 if bad else 0


RESOLVED = 5e-5


def edge_job(job):
    l, N, x_in, D = job
    return l, N, x_in, D, rate(l, D, N, x_in)


# ---------------------------------------------------------------- the checks
def static_job(job):
    """flat space: W = x^l, Pi = 0 is static, so half an echo multiplies it by e^{-l T}."""
    l, N, x_in, mass = job
    g = Grid(None, l, 1.5, x_in, N, mass=mass)
    W = g.x ** l
    Wx = l * g.x ** (l - 1)
    V = np.concatenate([W, Wx, -Wx])[:, None]
    out = g.half_echo(V)[:, 0]
    error = np.abs(out[:N] - math.exp(-l * g.T) * W).max() / W.max()
    return "flat static solution, l = %d, error in W over its largest initial value" % l, float(error), 1e-6


def versus_job(job):
    D, l, mass, want = job
    x_in, N, _ = SETUP[l]
    bg = second.Background(second.STATE_OF_D[D])
    rows, _ = leading(Grid(bg, l, bg.n, x_in, N, mass=mass))
    return "D = %s, l = %d, |Re| difference from wave_second_rates.csv" % (D, l), abs(rows[0][0] - want), 2e-3


def between_job(job):
    l, shift = job
    x_in, N, _ = SETUP[l]
    held = rate(l, 3.475, N, x_in, leave_out=3.475, shift=shift)["re"]
    stored = rate(l, 3.475, N, x_in)["re"]
    return "D = 3.475, l = %d, background from its neighbours against the stored state" % l, abs(held - stored), 2e-3


def check_job(job):
    return globals()[job[0]](job[1])


def cmd_check(args):
    mass = 1.02 if args.mutate == "mass" else 1.0
    with open(os.path.join(HERE, "wave_second_rates.csv")) as f:
        theirs = {(r["D"], int(r["l"])): float(r["re"]) for r in csv.DictReader(f) if r["rank"] == "1"}
    jobs = [("static_job", (l, SETUP[l][1], SETUP[l][0], mass)) for l in (8, 32)]
    jobs += [("versus_job", (D, l, mass, theirs[D, l])) for D, l in (("3.45", 8), ("3.5", 8), ("3.55", 8), ("3.5", 16))]
    jobs += [("between_job", (l, 3 if args.mutate == "phase" else 0)) for l in (16, 32)]
    if args.mutate == "mass":
        jobs = jobs[:6]
    if args.mutate == "phase":
        jobs = jobs[6:]
    rows, ok = [], True
    for name, value, bar in second.run(check_job, jobs, args.procs):
        good = value <= bar
        ok &= good
        print("%s %s %.3e (bar %.0e)" % ("ok  " if good else "FAIL", name, value, bar), flush=True)
        rows.append({"check": name, "value": "%.3e" % value, "bar": "%.0e" % bar, "ok": "yes" if good else "no"})
    if args.out:
        write_csv(args.out, rows)
    return 0 if ok else 1


# ---------------------------------------------------------------- nothing grows above the end
ABOVE = (0.002, 0.005, 0.01)     # steps above where growth ends; D = 3.5 is added when it lies higher


def above_job(job):
    l, N, x_in, D = job
    return l, N, x_in, D, rate(l, D, N, x_in)


def cmd_above(args):
    """the secant finds one sign change; another branch must not grow above it.  Every leading rate there is negative."""
    with open(os.path.join(HERE, "wave_lobes_zeros.csv")) as f:
        ends = [(int(r["l"]), float(r["D_end"])) for r in csv.DictReader(f) if r["l"] in args.l.split(",")]
    jobs = []
    for l, end in ends:
        x_in, N, N2 = SETUP[l]
        steps = [-d for d in ABOVE] if args.mutate == "below" else list(ABOVE)
        Ds = [end + d for d in steps] + ([3.5] if end + max(ABOVE) < 3.5 and args.mutate != "below" else [])
        jobs += [(l, N, x_in, round(D, 6)) for D in Ds]
    rows, ok = [], True
    for l, N, x_in, D, r in second.run(above_job, jobs, args.procs):
        good = r["re"] < 0 and r["res"] <= TOL
        ok &= good
        rows.append(dict(rate_row(l, D, N, x_in, r), ok="yes" if good else "no"))
        print("%s l=%-3d D=%.6f leading re %+.6f" % ("ok  " if good else "FAIL", l, D, r["re"]), flush=True)
    if args.out:
        write_csv(args.out, rows)
    return 0 if ok else 1


# ---------------------------------------------------------------- the forecasts
def ends_below_32():
    with open(os.path.join(HERE, "wave_second_zeros.csv")) as f:
        return {int(r["l"]): float(r["D"]) for r in csv.DictReader(f) if r["quantity"] == "growth ends"}


def lobes(l, D):
    return l + (D - 3.0) / 2.0


def forecasts():
    known = ends_below_32()
    d8, d16 = known[8] - MERGE, known[16] - MERGE
    p = math.log(d8 / d16) / math.log(lobes(16, known[16]) / lobes(8, known[8]))
    A = d16 * lobes(16, known[16]) ** p
    K = math.sqrt(d16) * math.log(16)
    out = []
    for l in (32, 64, 128):
        D = MERGE + d16
        for _ in range(50):
            D = MERGE + A * lobes(l, D) ** -p
        out.append({"law": "power", "l": l, "D_end": "%.4f" % D, "constants": "A=%.4f p=%.4f" % (A, p), "fitted_to": "l=8 and 16"})
        out.append({"law": "log", "l": l, "D_end": "%.4f" % (MERGE + (K / math.log(l)) ** 2), "constants": "K=%.4f" % K,
                    "fitted_to": "l=16"})
    for l, D in sorted(known.items()):
        out.append({"law": "log constant at known l", "l": l, "D_end": "%.4f" % D,
                    "constants": "K=%.4f" % (math.sqrt(D - MERGE) * math.log(l)), "fitted_to": ""})
    return out


def write_csv(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def cmd_forecast(args):
    rows = forecasts()
    for r in rows:
        print("  ".join("%s %s" % (k, v) for k, v in r.items() if v != ""))
    if args.out:
        write_csv(args.out, rows)
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("forecast", "check", "zeros", "above"))
    ap.add_argument("--out")
    ap.add_argument("--l", default="8,16,32,64,128")
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--mutate", choices=("mass", "phase", "below", "edge"))
    args = ap.parse_args()
    return globals()["cmd_" + args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
