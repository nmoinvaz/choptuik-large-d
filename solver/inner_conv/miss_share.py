#!/usr/bin/env python3
"""The backward share of the misfit at a solution of D = infinity, from the two derivatives of the misfit there, with no fit.

Near solution k the misfit of the map (miss_map.py) is read as g = E (z0 + z + b conj(z)), z = exp(l + 2 pi i n), n the number and
l the ln size.  At the solution g = 0, so the smooth factor E drops out of the derivatives: z = (g_l - i g_n / 2 pi) / 2 and
b conj(z) = (g_l + i g_n / 2 pi) / 2.  The share is |b|.  g is harmonic 1 of the coefficient Y_N, with the center's harmonics 3..M
held so that harmonics 3..M of Y_N stay zero; its derivatives in A and omega come from the recursion linearized on the stored
solution, so one pass gives every order N up to the state's J + 1.

formula is the share that the center alone predicts: a lost part of the series grows with K = exp((1 / 2 omega) int (E0 - mean E0)),
E0 = Y_0^2 / 2 in the phase theta, and the share is |harmonic 2 of 1/K| over the mean of 1/K.

STATES holds n1.txt .. n20.txt and n30.txt (M, J, a, omega, then Y_j and Z_j): miss_branch.py pick chooses the first twenty from
law_states.tar.xz (first raw-data repository, I1326-law-mm5) and states/n18_24.tar.xz (I1326-law2-mm5); n30.txt is
up/n30_M65.txt of states/n25_30.tar.xz (I1326-law2-mm5).  python-flint at 400 bits, or twice the highest order read if that is more.

  miss_share.py run STATES data/miss_share.csv [--procs=3] [--keep=DIR]
  miss_share.py check STATES data/miss_share.csv [--mutate=conj|order|half]

run writes one row per solution, M and order N, with N from the state's J + 1 to 1.2 times it (lower orders can read high: 0.07
at solution 20 with 0.85 times).  With --keep=DIR several run processes share the work, and --procs=0 computes nothing
and writes the table from the parts that are there.
share_plain is the same pair of derivatives read in coordinates that keep the size over the law and the rest of the phase at the
solution's own values, instead of interpolating them between solutions.
check needs the planted shares 0 and 0.5, the derivatives against finite differences of the recursion, stored rows again, and the
formula within 0.03 of every settled share."""

import csv
import multiprocessing
import os
import sys

import numpy as np
from flint import acb, acb_poly, arb, arb_mat, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
ARGV, sys.argv = sys.argv, sys.argv[:1]  # the modules below read the options
import ladder_climb  # noqa: E402
import ladder_law_tail as tail  # noqa: E402
from scipy.optimize import fsolve  # noqa: E402

sys.argv = ARGV
ARGS = [a for a in ARGV[1:] if not a.startswith("--")]
OPT = dict(a[2:].split("=", 1) for a in ARGV[1:] if a.startswith("--"))
MUTATE = OPT.get("mutate")

SOLUTIONS = tuple(range(1, 21)) + (30,)
PARTS = (1.0, 1.1, 1.2)  # orders read, over the state's J + 1; past it the background is zero
SETTLED = 0.03


def mid(x):
    return acb(x.real.mid(), x.imag.mid())


# ---- the recursion in v = u / (u + a) on series in the harmonics, and its linearization
class Harmonics:
    """odd fields hold harmonics -M, -M+2 .. M and even ones -(M-1) .. M-1, each as a polynomial in exp(2 i theta)"""

    def __init__(self, M):
        self.M, self.K = M, (M + 1) // 2
        self.h = list(range(-M, M + 1, 2))
        self.zero = acb_poly([])

    def cut(self, p, start, n):
        c = p.coeffs()
        return acb_poly([mid(c[i]) if i < len(c) else acb(0) for i in range(start, start + n)])

    def oo(self, p):  # odd x odd, kept as even
        return self.cut(p, self.K, self.M)

    def eo(self, p):  # even x odd, kept as odd
        return self.cut(p, self.K - 1, self.M + 1)

    def ee(self, p):
        return self.cut(p, self.K - 1, self.M)

    def times(self, p, factors):
        c = p.coeffs()
        return acb_poly([c[i] * f if i < len(c) else acb(0) for i, f in enumerate(factors)])

    def list(self, p):
        c = p.coeffs()
        return [mid(c[i]) if i < len(c) else acb(0) for i in range(self.M + 1)]


def total(H, pairs):
    r = H.zero
    for a, b in pairs:
        r = r + a * b
    return r


def background(H, a, w, Y, N, Z=None):
    """Y, Z, B, c, E up to order N.  With Z given, Y and Z are the stored ones, and they and B are zero past the last stored order;
    else all follow from Y_0."""
    stored = Z is not None
    last = len(Z) - 1 if stored else N
    a, iw = acb(a), [acb(0, 1) * m * acb(w) for m in H.h]
    Y = list(Y) + [H.zero] * (N - last) if stored else [Y[0]]
    Z = list(Z) + [H.zero] * (N - last) if stored else []
    B, c, E, EY = [], [acb_poly([acb(0)] * (H.K - 1) + [acb(1)])], [], []
    for k in range(N):
        if not stored:
            z = H.times(Y[k], [2 * k + 1 + f for f in iw])
            if k:
                z = z - Y[k - 1] * (2 * (k - 1)) - H.eo(total(H, ((c[i], Z[k - i]) for i in range(1, k + 1))))
            Z.append(H.cut(z, 0, H.M + 1))
        b = H.times(Z[k], [2 * k + 2 + f for f in iw])
        if k:
            b = b - Z[k - 1] * (2 * (k - 1)) - H.eo(total(H, ((c[i], B[k - i]) for i in range(1, k + 1))))
        B.append(H.cut(b, 0, H.M + 1) if k <= last else H.zero)
        E.append(H.oo(total(H, ((Y[i], Y[k - i]) for i in range(k + 1)))) * acb(0.5))
        EY.append(H.eo(total(H, ((E[i], Y[k - i]) for i in range(k + 1)))))
        x = H.ee(total(H, ((c[i], E[k - i]) for i in range(k + 1)))) * (a / 2) + c[k] * (2 * k) - (c[k - 1] * (k - 1) if k > 1 else H.zero)
        c.append(H.cut(x * (acb(1) / (k + 1)), 0, H.M))
        if not stored:
            y = (B[k] - EY[k]) * (a / 2) + Y[k] * (2 * k) - (Y[k - 1] * (k - 1) if k > 1 else H.zero)
            Y.append(H.cut(y * (acb(1) / (k + 1)), 0, H.M + 1))
    return Y, Z, B, c, E


def tangent(H, a, w, bg, dy0, dw, N):
    """the derivative of Y_1 .. Y_N along dy0 (a change of Y_0) and dw, on the background bg"""
    Y, Z, B, c, E = bg
    a, i = acb(a), acb(0, 1)
    iw, dz_w = [i * m * acb(w) for m in H.h], [i * m * dw for m in H.h]
    y, z, b, dc, e = [dy0], [], [], [H.zero], []
    for k in range(N):
        q = H.times(y[k], [2 * k + 1 + f for f in iw]) + (H.times(Y[k], dz_w) if dw else H.zero)
        if k:
            q = q - y[k - 1] * (2 * (k - 1)) - H.eo(total(H, [(dc[j], Z[k - j]) for j in range(1, k + 1)] + [(c[j], z[k - j]) for j in range(1, k + 1)]))
        z.append(H.cut(q, 0, H.M + 1))
        q = H.times(z[k], [2 * k + 2 + f for f in iw]) + (H.times(Z[k], dz_w) if dw else H.zero)
        if k:
            q = q - z[k - 1] * (2 * (k - 1)) - H.eo(total(H, [(dc[j], B[k - j]) for j in range(1, k + 1)] + [(c[j], b[k - j]) for j in range(1, k + 1)]))
        b.append(H.cut(q, 0, H.M + 1))
        e.append(H.oo(total(H, ((Y[j], y[k - j]) for j in range(k + 1)))))
        ey = H.eo(total(H, [(e[j], Y[k - j]) for j in range(k + 1)] + [(E[j], y[k - j]) for j in range(k + 1)]))
        x = H.ee(total(H, [(dc[j], E[k - j]) for j in range(k + 1)] + [(c[j], e[k - j]) for j in range(k + 1)])) * (a / 2)
        dc.append(H.cut((x + dc[k] * (2 * k) - (dc[k - 1] * (k - 1) if k > 1 else H.zero)) * (acb(1) / (k + 1)), 0, H.M))
        q = (b[k] - ey) * (a / 2) + y[k] * (2 * k) - (y[k - 1] * (k - 1) if k > 1 else H.zero)
        y.append(H.cut(q * (acb(1) / (k + 1)), 0, H.M + 1))
    return y


def directions(H):
    """(harmonic, part) of the real unknowns: A first, then the real and imaginary parts of harmonics 3 .. M"""
    return [(1, 0)] + [(m, part) for m in range(3, H.M + 1, 2) for part in (0, 1)]


def unit(H, m, part):
    """a real change of harmonic m of Y_0: it and its conjugate at -m"""
    v = [acb(0)] * (H.M + 1)
    up = H.K + (m - 1) // 2
    v[up] = acb(1) if part == 0 else acb(0, 1)
    if MUTATE != "conj":
        v[H.M - up] = v[up].conjugate()
    return acb_poly(v)


def derivatives(H, a, w, bg, N):
    """the responses of Y_0 .. Y_N to the real unknowns and, last, to omega"""
    out = [tangent(H, a, w, bg, unit(H, m, part), 0, N) for m, part in directions(H)]
    out.append(tangent(H, a, w, bg, H.zero, 1, N))
    return out


def held(H, T, N):
    """g_A and g_omega at order N, with harmonics 3 .. M of Y_N held at zero"""
    columns = [H.list(t[N]) for t in T]
    rows = [[(col[H.K + (m - 1) // 2].real if p == 0 else col[H.K + (m - 1) // 2].imag) for col in columns] for m in range(1, H.M + 1, 2) for p in (0, 1)]
    free = list(range(1, len(columns) - 1))  # harmonics 3 .. M
    held_ = [0, len(columns) - 1]  # A and omega
    A = arb_mat([[rows[i][j] for j in free] for i in range(2, len(rows))])
    R = arb_mat([[-rows[i][j] for j in held_] for i in range(2, len(rows))])
    X = A.solve(R, algorithm="approx")
    out = []
    for q, j in enumerate(held_):
        g = [rows[p][j] + sum((rows[p][f] * X[i, q] for i, f in enumerate(free)), arb(0)) for p in (0, 1)]
        out.append(acb(g[0].mid(), g[1].mid()))
    return out


# ---- the map's coordinates at a solution
def solutions():
    st = tail.states()
    return st, {k: tail.conditions(s["k"], s["w"]) for k, s in st.items()}


def coordinates(k0, plain=False):
    """d(A, omega) / d(n, l) at solution k0, columns n and l.  The map's coordinates: the turn and the size of
    ladder_law_tail.conditions, and A^2 over the law's power.  plain: their rest taken at k0, not interpolated."""
    st, P = solutions()
    near = [k0 - 1, k0, k0 + 1] if k0 - 1 in st else [k0, k0 + 1, k0 + 2]
    x = np.array([k - k0 for k in near], float)
    fit = lambda v: np.polyfit(x, v, 2)  # exact through three points
    ratio = fit([st[k]["A"] ** 2 / st[k]["L"] for k in near])
    turn, size = fit([P[k][0] for k in near]), fit([P[k][1] for k in near])
    if plain:
        ratio = [0, 0, st[k0]["A"] ** 2 / st[k0]["L"]]
        turn, size = [0, 2, P[k0][0]], [0, 0, P[k0][1]]

    def at(n, l):
        z = fsolve(lambda z: tail.conditions(*z) - [np.polyval(turn, n), np.polyval(size, n) + l], [st[k0]["k"], st[k0]["w"]], xtol=1e-13)
        return np.array([np.sqrt(np.polyval(ratio, n) * ladder_climb.law.power(z[0])) * z[1], z[1]])

    h = 1e-3
    return np.column_stack([(at(h, 0) - at(-h, 0)) / (2 * h), (at(0, h) - at(0, -h)) / (2 * h)])


def read(gA, gw, jacobian):
    """(share, sense) from g_A and g_omega, in the coordinates whose jacobian is given.  sense +1: g turns with n as exp(2 pi i n)"""
    gn = gA * jacobian[0, 0] + gw * jacobian[1, 0]
    gl = gA * jacobian[0, 1] + gw * jacobian[1, 1]
    forward, backward = abs(gl - 1j * gn / (2 * np.pi)), abs(gl + 1j * gn / (2 * np.pi))
    return (backward / forward, 1) if backward < forward else (forward / backward, -1)


# ---- the share from the center alone
def formula(path):
    with open(path) as f:
        t = f.read().split()
    K, w = (int(t[0]) + 1) // 2, float(t[3])
    v = np.array(t[4 : 4 + 2 * K], float)
    n = 4096
    theta = 2 * np.pi * np.arange(n) / n
    Y = 2 * (np.exp(1j * np.outer(theta, 2 * np.arange(K) + 1)) @ (v[0::2] + 1j * v[1::2])).real
    E = np.fft.fft(Y * Y / 2)
    h = np.fft.fftfreq(n, 1 / n)
    F = np.fft.ifft(np.where(h != 0, E / (1j * np.where(h != 0, h, 1)), 0)).real
    lost = np.fft.fft(np.exp(-(0.5 if MUTATE == "half" else 1) * F / (2 * w)))
    return float(abs(lost[2]) / abs(lost[0]))


# ---- a solution's state
def load(path, M):
    """M (cut to the state's), J, a, omega and the stored Y_j, Z_j as series with harmonics up to M"""
    with open(path) as f:
        t = f.read().split()
    M0, J = int(t[0]), int(t[1])
    K0, M = (M0 + 1) // 2, min(M, M0)
    K = (M + 1) // 2
    a, w = arb(t[2]), arb(t[3])
    v = t[4:]
    series = []
    for field in (0, 1):
        out = []
        for j in range(J + 1):
            at = [2 * ((2 * j + field) * K0 + m) for m in range(K)]
            up = [mid(acb(arb(v[i]), arb(v[i + 1]))) for i in at]
            out.append(acb_poly([x.conjugate() for x in up[::-1]] + up))
        series.append(out)
    return M, J, a.mid(), w.mid(), series[0], series[1]


def orders(J):
    parts = [p / 3 for p in PARTS] if MUTATE == "order" else PARTS
    return sorted({int(round(p * (J + 1))) for p in parts})


def shares(states, k, M, parts=None, bits=None):
    """[(N, share, sense, share_plain, |g_A|)] for solution k with harmonics to M"""
    ctx.prec = 400
    J = load(f"{states}/n{k}.txt", 1)[1]
    Ns = orders(J) if parts is None else parts
    top = max(Ns)
    ctx.prec = bits or max(400, 2 * top)  # the recursion cancels more digits the further it goes
    M, J, a, w, Y, Z = load(f"{states}/n{k}.txt", M)
    H = Harmonics(M)
    bg = background(H, a, w, Y, top, Z)
    T = derivatives(H, a, w, bg, top)
    co, plain = coordinates(k), coordinates(k, plain=True)
    out = []
    for N in Ns:
        gA, gw = held(H, T, N)
        size = max(abs(gA.real.mid()), abs(gA.imag.mid()))
        x, y = (complex(float((g / size).real.mid()), float((g / size).imag.mid())) for g in (gA, gw))
        share, sense = read(x, y, co)
        out.append((N, share, sense, read(x, y, plain)[0], float(size)))
    return J, float(w), out


def harmonics(k):
    """two truncations, more harmonics for the higher solutions"""
    return (13, 17) if k < 13 else (17, 21)


def job(j):
    """the rows of one solution at one M.  With --keep=DIR they are stored there, and a job that another process has taken is left."""
    states, k, M = j
    part = f"{OPT['keep']}/k{k}_M{M}.csv" if "keep" in OPT else None
    if part:
        try:
            open(part + ".taken", "x").close()
        except FileExistsError:
            return None
    J, w, out = shares(states, k, M)
    print(f"solution {k} M {M}: " + " ".join(f"{N}: {s:.4f}" for N, s, *_ in out), flush=True)
    c = formula(f"{states}/n{k}.txt")
    rows = [[k, f"{w:.10f}", M, J, N, f"{s:.5f}", sense, f"{p:.5f}", f"{size:.4e}", f"{c:.5f}"] for N, s, sense, p, size in out]
    if part:
        with open(part, "w") as f:
            csv.writer(f, lineterminator="\n").writerows(rows)
    return rows


def run(states, path):
    jobs = [(states, k, M) for k in SOLUTIONS for M in harmonics(k)]
    # cheapest first, but 15 and 20 ahead of 7 to 14, so that a run that is stopped still has them
    jobs.sort(key=lambda j: ({15: 6.3, 20: 6.6}.get(j[1], j[1]), j[2]))
    procs = int(OPT.get("procs", 3))
    done = []
    if procs:
        with multiprocessing.get_context("fork").Pool(procs) as pool:
            done = pool.map(job, jobs, chunksize=1)
    if "keep" in OPT:
        parts = [f"{OPT['keep']}/k{k}_M{M}.csv" for _, k, M in jobs]
        missing = [p for p in parts if not os.path.exists(p)]
        if missing:
            print(f"{len(missing)} parts not there (running, or stopped): {' '.join(os.path.basename(p) for p in missing)}")
        done = [[[int(r[0]), r[1], int(r[2]), int(r[3]), int(r[4]), *r[5:]] for r in csv.reader(open(p))] for p in parts if p not in missing]
    rows = sorted((r for d in done for r in d), key=lambda r: (r[0], r[2], r[4]))
    with open(path, "w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["solution", "omega", "M", "state_J", "N", "share", "sense", "share_plain", "abs_g_A", "formula"])
        w.writerows(rows)
    summary(path)
    return 0


def table(path):
    """solution -> (omega, M, share at the last order, spread over the orders, change from the M below)"""
    rows = list(csv.DictReader(open(path)))
    out = {}
    for k in sorted({int(r["solution"]) for r in rows}):
        by = {}
        for r in rows:
            if int(r["solution"]) == k:
                by.setdefault(int(r["M"]), []).append(r)
        M = max(by)
        below = max((v for v in by if v < M), default=None)
        last = [float(r["share"]) for r in by[M]]
        moved = abs(last[-1] - float(by[below][-1]["share"])) if below else float("nan")
        spread = max(last) - min(last)
        out[k] = dict(w=float(by[M][0]["omega"]), M=M, share=last[-1], spread=spread, moved=moved, plain=float(by[M][-1]["share_plain"]),
                      sense=by[M][-1]["sense"], formula=float(by[M][-1]["formula"]), settled=spread < SETTLED and moved < SETTLED)
    return out


def summary(path):
    print("solution  M  share  over orders  over M  plain coords  formula  1 - 13.5/omega^2  settled")
    for k, r in table(path).items():
        print(f"{k:8d} {r['M']:2d} {r['share']:6.3f} {r['spread']:12.3f} {r['moved']:7.3f} {r['plain']:13.3f} {r['formula']:8.3f} "
              f"{1 - 13.5 / r['w'] ** 2:17.3f}  {'yes' if r['settled'] else 'no'} (sense {r['sense']})")


# ---- the checks
def planted(k, beta):
    """a misfit with share beta under a smooth factor, zero at solution k, through the reader"""
    co = coordinates(k)
    inverse = np.linalg.inv(co)
    z0 = np.exp(0.3j)

    def g(A, w):
        n, l = inverse @ [A, w]
        z = np.exp(l + 2j * np.pi * n) * z0
        return np.exp((0.8 - 2.5j) * n - 1.7 * l) * (z + beta * np.conj(z) - (z0 + beta * np.conj(z0)))

    h = 1e-6
    return read((g(h, 0) - g(-h, 0)) / (2 * h), (g(0, h) - g(0, -h)) / (2 * h), co)[0]


def against_differences(states):
    """the linearized recursion against central differences of the recursion, solution 3, M 7, order 30"""
    ctx.prec = 600
    M, J, a, w, Y, _ = load(f"{states}/n3.txt", 7)
    H, N = Harmonics(M), 30
    bg = background(H, a, w, [Y[0]], N)
    h = arb(2) ** -150
    worst = 0.0
    for m, part, dw in [(1, 0, 0), (3, 0, 0), (7, 1, 0), (0, 0, 1)]:
        d = H.zero if dw else unit(H, m, part)
        got = H.list(tangent(H, a, w, bg, d, dw, N)[N])
        both = H.zero if dw else acb_poly([acb(0)] * (H.M + 1)) + whole(H, m, part)
        up = background(H, a, w + dw * h, [Y[0] + both * h], N)[0][N]
        down = background(H, a, w - dw * h, [Y[0] - both * h], N)[0][N]
        want = H.list((up - down) * (acb(1) / (2 * h)))
        size = max(float(abs(v).mid()) for v in want)
        worst = max(worst, max(float(abs(u - v).mid()) for u, v in zip(got, want)) / size)
    return worst


def whole(H, m, part):
    """unit() as it must be: never mutated"""
    v = [acb(0)] * (H.M + 1)
    up = H.K + (m - 1) // 2
    v[up] = acb(1) if part == 0 else acb(0, 1)
    v[H.M - up] = v[up].conjugate()
    return acb_poly(v)


def check(states, path):
    bad = 0
    for k in (3, 8, 15, 20):
        got = [planted(k, beta) for beta in (0.0, 0.5)]
        ok = abs(got[0]) < 0.02 and abs(got[1] - 0.5) < 0.02
        bad += not ok
        print(f"planted shares 0 and 0.5 at solution {k}: read {got[0]:.4f} {got[1]:.4f} {'ok' if ok else 'FAIL'}")
    worst = against_differences(states)
    bad += not worst < 1e-20
    print(f"linearized recursion against differences: {worst:.1e} {'ok' if worst < 1e-20 else 'FAIL'}")
    stored = list(csv.DictReader(open(path)))
    for k, M in ((5, 13), (10, 13), (12, 17)):
        rows = [r for r in stored if int(r["solution"]) == k and int(r["M"]) == M]
        _, _, out = shares(states, k, M)
        got = [s for _, s, *_ in out]
        want = [float(r["share"]) for r in rows]
        ok = max(got) - min(got) < SETTLED + (max(want) - min(want)) and abs(got[-1] - want[-1]) < 1e-3
        bad += not ok
        print(f"solution {k}, M {M}, orders {[N for N, *_ in out]}: {' '.join(f'{s:.4f}' for s in got)}; stored last {want[-1]:.4f} {'ok' if ok else 'FAIL'}")
    summary(path)
    for k, r in table(path).items():
        if r["settled"]:
            c = formula(f"{states}/n{k}.txt")
            ok = abs(c - r["share"]) < SETTLED
            bad += not ok
            print(f"solution {k}: formula {c:.4f}, read {r['share']:.4f} {'ok' if ok else 'FAIL'}")
    print("ok" if not bad else f"FAIL: {bad}")
    return int(bool(bad))


if __name__ == "__main__":
    sys.exit(dict(run=run, check=check)[ARGS[0]](*ARGS[1:]))
