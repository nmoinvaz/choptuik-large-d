#!/usr/bin/env python3
"""An echoing solution from its past light cone to its future light cone (the Cauchy horizon), notes/CAUCHY_HORIZON.md.

Outgoing cones u = const, s = ln(r/(-u)), tau = -ln(-u), n = D - 2. p and m are r d(phi) along the outgoing and the
ingoing ray, b = a^2, g = (n - 1)(b - 1), K = r/(u dr/du), 1 on the past light cone
and infinite on the future one (equations.py checks these against the covariant ones):
  b_s = b (2 p^2 - g),  m_s = m - g m - (n/2)(p + m),  K_s = K (1 - g),  (1 - K) p_s = K p_tau + p - g p - (n/2)(p + m).
Data: m and Delta on the past light cone (b there solves -b_tau = b (2 m^2 - g)). p is the solution smooth at K = 1, by its
power series in s, then Taylor steps in s. Left as a check at every step: b_s - K (b_tau + b_s) = b (2 m^2 - g).

usage: outer_patch.py run D:M|D:M:SOLUTION|STATE.npz ... [--bits=160] [--J=40] [--Jc=80] [--s0=0.1] [--send=40] [--tol=1e-30] [--csv=FILE]
           [--points=N]                    N points of the half period instead of M: the pulse is steeper at large D
                                           [--mutate=delta|half|sign]   data/cauchy_horizon.csv holds the options of each row
                                           [--solution=1]   the number written into the row of a STATE.npz
                                           [--fast] [--threads=1]   the loop in outer_fast (cargo build --release --locked there)
       outer_patch.py cone STATE.npz ... [--solution=1]   puts the data on the cone into data/cone_data.csv, for `run D:M:SOLUTION`
       outer_patch.py table FILE.csv ...   puts the rows of --csv files together as data/cauchy_horizon.csv; a file's column harmonics is the
                                           number of harmonics of the state the run started from
       outer_patch.py check [--mutate=delta|half|sign] [--fast]   D 4 (10 s) against the published exponent, and D 10 from two starts
       outer_patch.py compare D:M:SOLUTION [run's options] [--noise] [--mutate=fast]   both loops with the same options: the step sizes and
                                           x, eps, the harmonics and the left-out equation of the end state against the bar of notes/CAUCHY_HORIZON.md;
                                           --noise also runs the Python loop 64 bits wider and judges the step sizes against that
OUTER_CONE=FILE reads the data on the cone from FILE, OUTER_FAST=FILE runs that outer_fast.
Mutations: delta, the period off by 1e-3; half, n/2 in m's equation off by 1e-6; sign, p started 1e-6 off the smooth solution;
fast (with --fast), one coefficient of one product in outer_fast off by 1e-40."""
import csv
import json
import os
import struct
import subprocess
import sys
import tempfile
import time

import gmpy2
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CONE = os.environ.get("OUTER_CONE") or os.path.join(HERE, "data", "cone_data.csv")
MGG = (1.4710439e-6, 8e-13)  # Martin-Garcia and Gundlach, gr-qc/0304070, Eq. (63), at D = 4
BROKEN = 1e-3  # a run whose left-out equation misses by this much is noise: it stops there, in outer_fast too
FAST = os.environ.get("OUTER_FAST") or os.path.join(HERE, "outer_fast", "target", "release", "outerfast")
PARTS = ("zh", "zl", "z2", "z3", "z4", "z5", "z6", "z7")


def mp(x):
    return gmpy2.mpfr(x)


arr = np.frompyfunc(gmpy2.mpfr, 1, 1)


def big(a):
    return float(max(abs(x) for x in np.asarray(a).ravel()))


def lg(a):
    """log10 of the largest entry: a high coefficient of a series can pass 1e308, the largest double"""
    x = max(abs(x) for x in np.asarray(a).ravel())
    return float(gmpy2.log10(x)) if x else -1e9


def deriv(M, w):
    """d/dtau on M points of half a period: (of antiperiodic functions, of periodic ones), from the 2 M point matrix"""
    N = 2 * M
    pi = gmpy2.const_pi()
    c = np.array([mp(0)] + [w / 2 * (-1) ** k / gmpy2.tan(pi * k / N) for k in range(1, N)], dtype=object)
    full = np.array([[c[(i - j) % N] for j in range(N)] for i in range(M)], dtype=object)
    return full[:, :M] - full[:, M:], full[:, :M] + full[:, M:]


def refine(f, N):
    """an antiperiodic function given on M points, on N > M points of the same half period (M and N even)"""
    M, pi = len(f), gmpy2.const_pi()
    odd = range(1, M, 2)
    c = [sum((f[j] * gmpy2.cos(pi * k * j / M) for j in range(M)), mp(0)) * 2 / M for k in odd]
    d = [sum((f[j] * gmpy2.sin(pi * k * j / M) for j in range(M)), mp(0)) * 2 / M for k in odd]
    return np.array([sum((a * gmpy2.cos(pi * k * j / N) + b * gmpy2.sin(pi * k * j / N) for k, a, b in zip(odd, c, d)), mp(0)) for j in range(N)], dtype=object)


def solve(A, y):
    A, y = A.copy(), y.copy()
    n = len(y)
    for i in range(n):
        k = i + int(np.argmax([abs(float(v)) for v in A[i:, i]]))
        if k != i:
            A[[i, k]], y[[i, k]] = A[[k, i]], y[[k, i]]
        f = A[i + 1:, i] / A[i, i]
        A[i + 1:, i:] -= f[:, None] * A[i, i:]
        y[i + 1:] -= f * y[i]
    for i in range(n - 1, -1, -1):
        y[i] = (y[i] - (A[i, i + 1:] * y[i + 1:]).sum()) / A[i, i]
    return y


def tok(x):
    """a number as `[-]<hex>p<exp>`, its exact value hex * 2^exp, the text outer_fast reads"""
    m, e = gmpy2.mpfr(x).as_mantissa_exp()
    return f"{'-' if m < 0 else ''}{abs(int(m)):x}p{int(e) if m else 0}"


def untok(t, prec):
    h, e = t.lstrip("-").split("p")
    v = gmpy2.mul_2exp(gmpy2.mpfr(gmpy2.mpz(h, 16), prec), int(e))
    return -v if t[0] == "-" else v


def conv(a, b, k):
    return (a[:k + 1] * b[k::-1]).sum(0)


def horner(A, h):
    y = A[-1]
    for c in A[-2::-1]:
        y = y * h + c
    return y


def from_state(path):
    """D, M, Delta, m and (where the state holds it) a on the past light cone, from a solver's state"""
    d = np.load(path)
    meta = json.loads(str(d["meta"]))
    z = sum((arr(d[k].astype(float)) for k in PARTS if k in d.files), arr(np.zeros(d["zh"].size)))
    M = meta["M"]
    stored = z.size == 4 * M * (len(meta["nodes"]) + 1) + 1
    return mp(meta.get("D_str") or repr(float(meta["D"]))), M, z[-1], z[-1 - 2 * M:-1 - M] if stored else z[-1 - M:-1], z[-1 - M:-1] if stored else None


def from_cone(name):
    D, M, sol = (name + ":1").split(":")[:3]
    r = [r for r in csv.DictReader(open(CONE)) if (r["solution"], r["D"], r["M"]) == (sol, D, M)]
    if len(r) != int(M):
        raise SystemExit(f"{CONE} has no data for solution {sol}, D {D}, M {M}")
    return mp(D), int(M), mp(r[0]["Delta"]), np.array([mp(v["m"]) for v in r], dtype=object), None


def write_cone(paths, sol):
    gmpy2.get_context().precision = 200
    out = []
    for p in paths:
        D, M, Delta, m, _ = from_state(p)
        D = f"{D:.6f}".rstrip("0").rstrip(".")
        out += [[sol, D, str(M), f"{Delta:.32f}", str(k), f"{v:.32f}"] for k, v in enumerate(m)]
    new = {tuple(r[:3]) for r in out}
    out += [r for r in list(csv.reader(open(CONE)))[1:] if tuple(r[:3]) not in new] if os.path.exists(CONE) else []
    with open(CONE, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["solution", "D", "M", "Delta", "k", "m"])
        w.writerows(sorted(out, key=lambda r: (int(r[0]), float(r[1]), int(r[2]), int(r[4]))))
    print(len(paths), "states,", len(out), "rows")
    return 0


class Outer:
    def __init__(self, path, bits, mutate=None, points=None, fast=False, threads=1):
        gmpy2.get_context().precision = bits
        if mutate == "fast" and not fast:
            raise SystemExit("--mutate=fast needs --fast")
        self.fast, self.threads, self.hs, self.final = fast, threads, [], None
        self.D, M, self.Delta, m, a = from_cone(path) if ":" in path else from_state(path)
        if points and points > M:
            m, a, M = refine(m, points), None, points
        self.M, self.n = M, self.D - 2
        self.Delta *= 1 + mp("1e-3") if mutate == "delta" else 1
        self.half = self.n / 2 + (mp("1e-6") if mutate == "half" else 0)
        self.mutate = mutate
        self.A, self.P = deriv(M, 2 * gmpy2.const_pi() / self.Delta)
        n1 = self.n - 1
        B = solve(self.P - np.diag(2 * m * m + n1), -n1 * arr(np.ones(M)))
        self.b0, self.m0 = 1 / B, m
        self.cone_gap = None if a is None else big(self.b0 - a ** 2)

    def rhs(self, b, m, K, p, g, p2, k):
        b[k + 1] = (2 * conv(b, p2, k) - conv(b, g, k)) / (k + 1)
        m[k + 1] = (m[k] - conv(g, m, k) - self.half * (p[k] + m[k])) / (k + 1)
        K[k + 1] = (K[k] - conv(K, g, k)) / (k + 1)

    def fields(self, J, count):
        return [np.full((J + 1, self.M), mp(0), dtype=object) for _ in range(count)]

    def cone_series(self, J):
        """b, m, K, p in powers of s at the past light cone: p's k-th coefficient from a linear system"""
        n, M = self.n, self.M
        b, m, K, p, g, p2, pt = self.fields(J, 7)
        b[0], m[0], K[0] = self.b0, self.m0, arr(np.ones(M))
        for k in range(J + 1):
            if k:
                self.rhs(b, m, K, p, g, p2, k - 1)
            g[k] = (n - 1) * (b[k] - (k == 0))
            r = -n / 2 * m[k]
            if k:
                r = r + (K[1:k + 1] * pt[k - 1::-1]).sum(0) - (g[1:k + 1] * p[k - 1::-1]).sum(0)
                r = r + sum((K[i] * (k - i + 1) * p[k - i + 1] for i in range(2, k + 1)), arr(np.zeros(M)))
            p[k] = solve(self.A + np.diag((1 - g[0]) * (1 + k) - n / 2), -r)
            p2[k], pt[k] = conv(p, p, k), self.A @ p[k]
        return b, m, K, p

    def step_series(self, b0, m0, K0, p0, J):
        n = self.n
        b, m, K, p, g, p2, q, pt = self.fields(J, 8)
        b[0], m[0], K[0], p[0] = b0, m0, K0, p0
        for k in range(J):
            g[k] = (n - 1) * (b[k] - (k == 0))
            p2[k] = conv(p, p, k)
            self.rhs(b, m, K, p, g, p2, k)
            pt[k] = self.A @ p[k]
            r = conv(K, pt, k) + p[k] - conv(g, p, k) - n / 2 * (p[k] + m[k])
            q[k] = (r + (K[1:k + 1] * q[k - 1::-1]).sum(0) if k else r) / (1 - K[0])
            p[k + 1] = q[k] / (k + 1)
        return b, m, K, p

    def check(self, b, m, K, b_s):
        g = (self.n - 1) * (b - 1)
        return big(b_s - K * (self.P @ b + b_s) - b * (2 * m * m - g)) / max(1.0, big(K))

    def eps(self, b, p):
        """(mean of 2 p^2, mean of g, eps): m falls like e^{-(n/2 - 1 + g) s} and 1/K like e^{-(1 - g) s}, so m ~ K^{-eps}"""
        x = 2 * (p * p).sum() / self.M
        return x, (self.n - 1) * (b - 1).sum() / self.M, (self.n / 2 - 1 + x) / (1 - x)

    def harmonics(self, p):
        """sizes of p's harmonics 1, 3, 5, ... (coefficient of the cosine and sine together)"""
        f = p.astype(float)
        return 2 * np.abs(np.fft.fft(np.r_[f, -f])[1:self.M:2]) / (2 * self.M)

    def row(self, state, worst, steps, last, t, J, Jc, s0, send, tol):
        b, m, K, p = state
        self.final = (b, m, K, p, worst)
        x, g, e = self.eps(b, p)
        a = self.harmonics(p)
        return dict(D=f"{self.D:.6f}".rstrip("0").rstrip("."), M=self.M, Delta=f"{self.Delta:.18f}", two_p2=f"{x:.15e}", mean_g=f"{g:.15e}",
                    eps=f"{e:.18f}", max_p=f"{big(p):.6e}", max_m=f"{big(m):.6e}", K=f"{big(K):.3e}", constraint=f"{worst:.1e}",
                    series_last=f"{last:.0e}", steps=steps, bits=gmpy2.get_context().precision, J=J, Jc=Jc, s0=s0, send=send, tol=tol,
                    **{f"p{2 * i + 1}": f"{a[i]:.3e}" for i in range(6)}, p_tail=f"{a[-4:].max():.0e}", seconds=f"{time.time() - t:.0f}")

    def run_fast(self, J, Jc, s0, send, tol, log):
        t = time.time()
        bits = gmpy2.get_context().precision
        if not os.path.exists(FAST):
            raise SystemExit(f"{FAST} is not built: cargo build --release --locked, in {os.path.dirname(os.path.dirname(os.path.dirname(FAST)))}")
        lines = [f"bits {bits}", f"M {self.M}", f"J {J}", f"Jc {Jc}", f"s0 {s0!r}", f"send {send!r}", f"ltol {float(np.log10(tol))!r}",
                 f"n {tok(self.n)}", f"half {tok(self.half)}"]
        lines += [f"{k} " + " ".join(tok(x) for x in v.ravel()) for k, v in (("A", self.A), ("P", self.P), ("b0", self.b0), ("m0", self.m0))]
        if self.mutate == "sign":
            lines.append(f"psign {tok(1 + mp('1e-6'))}")
        if self.mutate == "fast":
            if bits < 192:
                raise SystemExit("--mutate=fast needs --bits of at least 192")
            lines.append(f"bump {tok(1 + mp('1e-40'))}")
        prec, last, worst, steps = 64 * -(-bits // 64), 0.0, 0.0, 0
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "input.txt")
            with open(path, "w") as f:
                f.write("\n".join(lines) + "\n")
            proc = subprocess.Popen([FAST, path, f"--threads={self.threads}"], stdout=subprocess.PIPE, text=True)
            for ln in proc.stdout:
                f = ln.split()
                if f[0] == "CONE":
                    last, maxp = (float(v.split("=")[1]) for v in f[1:3])
                    log(f"D {self.D:.6f} M {self.M} Delta {self.Delta:.16f} cone series at s0 {s0}: last term {last:.0e}, "
                        f"max|p| on the cone {maxp:.6f}" + (f", b solved minus stored {self.cone_gap:.0e}" if self.cone_gap is not None else ""))
                elif f[0] == "STOP":
                    proc.wait()
                    raise SystemExit(broke(float(f[1]), float(f[2])))
                elif f[0] == "H":
                    self.hs.append(struct.unpack(">d", bytes.fromhex(f[1]))[0])
                elif f[0] in ("SHOW", "FINAL"):
                    hd = dict(v.split("=") for v in f[1:])
                    state = tuple(np.array([untok(x, prec) for x in next(proc.stdout).split()[1:]], dtype=object) for _ in range(4))
                    steps, worst = int(hd["steps"]), float(hd["worst"])
                    if f[0] == "SHOW":
                        b, m, K, p = state
                        x, g, e = self.eps(b, p)
                        log(f"  s {float(hd['s']):6.2f} steps {steps:4d} K {big(K):.2e} 2<p^2> {float(x):.12e} mean g {float(g):.12e} "
                            f"max|m| {big(m):.4e} max|p| {big(p):.4e} constraint {worst:.0e} {time.time() - t:.0f} s")
            if proc.wait():
                raise SystemExit(f"outerfast exited with {proc.returncode}")
        return self.row(state, worst, steps, last, t, J, Jc, s0, send, tol)

    def run(self, J, Jc, s0, send, tol, log=lambda t: print(t, flush=True)):
        if self.fast:
            return self.run_fast(J, Jc, s0, send, tol, log)
        t = time.time()
        S = self.cone_series(Jc)
        s = mp(s0)
        last = 10 ** max(lg(A[-1] * s ** Jc) for A in S)
        log(f"D {self.D:.6f} M {self.M} Delta {self.Delta:.16f} cone series at s0 {s0}: last term {last:.0e}, "
            f"max|p| on the cone {big(S[3][0]):.6f}" + (f", b solved minus stored {self.cone_gap:.0e}" if self.cone_gap is not None else ""))
        b, m, K, p = (horner(A, s) for A in S)
        if self.mutate == "sign":
            p = p * (1 + mp("1e-6"))
        worst, steps, show = 0.0, 0, min(1.0, 2 * s0)
        while s < send:
            A = self.step_series(b, m, K, p, J)
            h = float(min(mp(send), mp(show)) - s)
            for X in (A[0] - np.eye(J + 1, 1), A[1], A[3]):
                h = min([h] + [10 ** ((np.log10(tol) + lg(X[0]) - lg(X[k])) / k) for k in (J, J - 1)])
            self.hs.append(float(h))
            now = self.check(b, m, K, A[0][1])
            if not now < BROKEN:
                raise SystemExit(broke(float(s), now))
            worst = max(worst, now)
            b, m, K, p = (horner(X, mp(h)) for X in A)
            s, steps = s + mp(h), steps + 1
            if s >= show - 1e-12 or s >= send:
                x, g, e = self.eps(b, p)
                log(f"  s {float(s):6.2f} steps {steps:4d} K {big(K):.2e} 2<p^2> {float(x):.12e} mean g {float(g):.12e} "
                    f"max|m| {big(m):.4e} max|p| {big(p):.4e} constraint {worst:.0e} {time.time() - t:.0f} s")
                show *= 2
        return self.row((b, m, K, p), worst, steps, last, t, J, Jc, s0, send, tol)


def table(paths):
    rows = [{"solution": "1", "harmonics": "", **r} for p in paths for r in csv.DictReader(open(p))]
    with open(os.path.join(HERE, "data", "cauchy_horizon.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(rows, key=lambda r: (int(r["solution"]), float(r["D"]), int(r["M"]), int(r["harmonics"] or 0))))
    print(len(rows), "rows, the largest constraint", max(float(r["constraint"]) for r in rows))
    return 0


def broke(s, miss):
    return f"stopped at s {s:.3f}: the equation left out misses by {miss:.0e}. Give the run more digits (--tol, --bits, --J, --Jc) or more points"


def quiet(*_):
    pass


def bar(tol):
    """10^-(digits - 10), digits = -log10(tol): a run keeps its tol's digits, and bits = 3.33 (digits + 85) lets it lose 85"""
    return 10.0 ** (10 + np.log10(tol))


def compare(path, kw):
    """both loops with the same options, then the step sizes and the end state side by side. The fast loop works in whole 64-bit
    limbs, so both run at bits rounded up to a multiple of 64. A step size is a double from the logs of tail coefficients, and
    a run's last digits are noise: with --noise the Python path also runs at 64 more bits, and the differences between those two
    runs are the floor under every comparison: the fast loop must be no further from the wider run than three times the Python path is,
    in its step sizes, and in x unless that is within the bar. x and eps must also stay within the bar of the same-width Python run."""
    bits = -(-int(kw.get("bits", 160)) // 64) * 64
    opts = (int(kw.get("J", 40)), int(kw.get("Jc", 80)), float(kw.get("s0", 0.1)), float(kw.get("send", 40)), float(kw.get("tol", 1e-30)))
    mut = kw.get("mutate")
    points = int(kw.get("points", 0))
    runs = [("py", bits, False), ("fast", bits, True)] + ([("py+64", bits + 64, False)] if "noise" in kw else [])
    out = []
    for name, bt, fast in runs:
        o = Outer(path, bt, mut if fast or mut != "fast" else None, points, fast, int(kw.get("threads", 1)))
        out.append((o, o.run(*opts, log=lambda t, n=name: print(f"{n:5}", t, flush=True))))
    (a, ra), (b, rb) = out[:2]
    bad, lim = 0, bar(opts[4])

    def say(ok, text):
        nonlocal bad
        bad += not ok
        print(f"{'ok  ' if ok else 'FAIL'} {text}")

    def dhs(u, v):
        d = [abs(x - y) / x for x, y in zip(u.hs, v.hs) if x != y]
        return len(d), max(d, default=0.0), next((i for i, (x, y) in enumerate(zip(u.hs, v.hs)) if x != y), None)

    def rel(u, v):
        d = max(abs(x - y) for x, y in zip(np.asarray(u).ravel(), np.asarray(v).ravel()))
        return float(d / max(abs(x) for x in np.asarray(u).ravel()))

    def xdiff(u, v):
        eu, ev = u.eps(u.final[0], u.final[3]), v.eps(v.final[0], v.final[3])
        return float(abs(eu[0] - ev[0]) / abs(eu[0]))
    n, dmax, first = dhs(a, b)
    ok = ra["steps"] == rb["steps"] and not n
    floor = ""
    if len(out) == 3:
        c = out[2][0]
        fa, fb = dhs(c, a), dhs(c, b)
        floor = (f"; against python at {bits + 64} bits: python {fa[0]} differ by at most {fa[1]:.1e} (x {xdiff(c, a):.1e}), "
                 f"fast {fb[0]} differ by at most {fb[1]:.1e} (x {xdiff(c, b):.1e})")
        ok = ra["steps"] == rb["steps"] and fb[1] <= 3 * fa[1] and xdiff(c, b) <= max(3 * xdiff(c, a), lim)
    say(ok, f"{ra['steps']} steps and {rb['steps']} steps, {n} step sizes differ, by at most {dmax:.1e} of the step (first at step {first}){floor}")
    ea, eb = a.eps(a.final[0], a.final[3]), b.eps(b.final[0], b.final[3])
    for name, u, v in (("2<p^2>", ea[0], eb[0]), ("mean g", ea[1], eb[1]), ("eps", ea[2], eb[2])):
        r = abs(u - v) / abs(u)
        say(float(r) <= lim, f"{name} {float(u):.15e}: relative difference {float(r):.1e}, bar {lim:.0e}")
    for k, name in enumerate("bmKp"):
        print(f"info {name} over the points: largest difference over the largest entry {rel(a.final[k], b.final[k]):.1e}")
    ha, hb = a.harmonics(a.final[3]), b.harmonics(b.final[3])
    r = float(np.max(np.abs(ha - hb)) / np.max(ha))
    say(r <= 1e-13, f"harmonics (doubles): largest difference over the largest {r:.1e}, bar 1e-13")
    wa, wb = a.final[4], b.final[4]
    r = abs(wa - wb) / max(wa, wb, 1e-300)
    say(r <= 1e-3, f"left-out equation {wa:.3e} and {wb:.3e}: relative difference {r:.1e}, bar 1e-3")
    print(f"seconds: python {ra['seconds']}, fast {rb['seconds']}")
    print("PASS" if not bad else f"{bad} FAILED")
    return int(bad > 0)


def check(mutate=None, fast=False, threads=1):
    bad = 0

    def say(ok, text):
        nonlocal bad
        bad += not ok
        print(f"{'ok  ' if ok else 'FAIL'} {text}")
    r = Outer("4:64", 128, mutate, fast=fast, threads=threads).run(30, 60, 0.1, 30, 1e-24, quiet)
    d = float(r["eps"]) - MGG[0]
    say(abs(d) <= MGG[1] + 1e-12, f"D 4, M 64: exponent {float(r['eps']):.7e}, {d:+.1e} from the published 1.4710439(8)e-6")
    say(float(r["constraint"]) < 1e-8, f"D 4: the equation left out holds to {r['constraint']}")
    a, b = (Outer("10:48", 160, mutate, fast=fast, threads=threads).run(40, 80, s0, 12, 1e-30, quiet) for s0 in (0.1, 0.15))
    d = float(a["two_p2"]) / float(b["two_p2"]) - 1
    say(abs(d) < 1e-9, f"D 10, M 48: 2<p^2> {float(a['two_p2']):.9e} at s 12, started at s 0.1 and at 0.15: {d:+.0e} apart")
    say(float(a["constraint"]) < 1e-12, f"D 10: the equation left out holds to {a['constraint']}")
    print("PASS" if not bad else f"{bad} FAILED")
    return int(bad > 0)


def main(a):
    kw = {k: v for k, _, v in (x[2:].partition("=") for x in a if x.startswith("--"))}
    cmd, args = a[0], [v for v in a[1:] if not v.startswith("--")]
    if cmd == "cone":
        return write_cone(args, kw.get("solution", "1"))
    if cmd == "table":
        return table(args)
    if cmd == "check":
        return check(kw.get("mutate"), "fast" in kw, int(kw.get("threads", 1)))
    if cmd == "compare":
        return compare(args[0], kw)
    for path in args:
        o = Outer(path, int(kw.get("bits", 160)), kw.get("mutate"), int(kw.get("points", 0)), "fast" in kw, int(kw.get("threads", 1)))
        row = o.run(int(kw.get("J", 40)), int(kw.get("Jc", 80)), float(kw.get("s0", 0.1)), float(kw.get("send", 40)), float(kw.get("tol", 1e-30)))
        row = {"solution": (path + ":1").split(":")[2] if ":" in path else kw.get("solution", "1"), **row}
        print("ROW", json.dumps(row), flush=True)
        if "csv" in kw:
            new = not os.path.exists(kw["csv"])
            with open(kw["csv"], "a", newline="") as f:
                w = csv.DictWriter(f, list(row), lineterminator="\n")
                if new:
                    w.writeheader()
                w.writerow(row)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
