"""Item 2 of notes/SECOND_EXISTENCE_PROOF_STEPS.md: the double-precision part of `Shells.bound` (cone_defect.py) carries a
proved margin, and this program tests each step of the margin on planted functions against exact ball arithmetic.

    python3 exrig_shells.py [--N 40 --K 6 --angles 60] [--bign 460] [--mutate=NAME]      exits 1 on a miss

What is checked, on planted Enc with 100-bit midpoints and nonzero radii (some with large cancellation):
  1. replica   the replica of the three float lines of `Shells.bound` below equals `Shells.bound` bit for bit (so the
               checks below are about the code that runs)
  2. table     the stored floats re, im of T_n(t_b) at the angle points b differ from exact T_n(t_b) (cos(n arccos t) in
               arb, independent of the recurrence of `Shells.__init__`) by at most 2^-52 |T_n|; with --bign also for the
               degree of the real run
  3. pointwise at every angle b, part midpoint u, function and shell, the float value hypot(c.re, c.im) differs from the exact
               |sum_kn m_kn u^k T_n(t_b)| (m_kn the exact midpoints) by at most half of g sum_kn |m_kn| u^k |T_n(t_b)|, where
               g = 4 (N + K + 8) 2^-53 is the term of `bound`; the ratio is printed, it must be below 1/2
  4. dominance the output of `bound` is at least the exact |f(u, s)| at random points s of the boundary of xi E and u of each part

Mutations (each must exit 1): f32 (the replica's arrays in float32: check 3), nog (g = 0: check 3), nolip (no Lipschitz term and
few angles: check 4).
"""
import argparse
import sys
import time

import numpy as np
from flint import acb, arb, ctx, fmpz

sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import cone_defect as cd

MUT = None
U = 2.0 ** -53


def planted(S, rng, kind, bits=100):
    """An Enc with random midpoints of `bits` bits and radii; kind 'decay' or 'cancel' (the series of a polynomial with real roots)."""
    N, K = S.N, S.K
    rows = []
    for k in range(K + 1):
        if kind == "cancel":
            roots = rng.uniform(-0.9, 0.9, size=12) * (1 + 0.01 * k)
            co = np.polynomial.chebyshev.chebfromroots(roots)
            co = np.r_[co, np.zeros(N + 1 - len(co))][:N + 1] * 10.0 ** rng.uniform(-3, 0) / (1 + k) ** 2
        else:
            co = rng.standard_normal(N + 1) * np.exp(-0.15 * np.arange(N + 1)) / (1 + k) ** 2
        row = []
        for n in range(N + 1):
            m = arb(fmpz(int(rng.integers(1, 1 << 30)) << (bits - 30) | int(rng.integers(0, 1 << 30)))) / (1 << (bits + 5))
            row.append(arb(co[n]) + m * 2.0 ** -20 * abs(co[n]) + arb(0, abs(co[n]) * 1e-20))
        rows.append(row)
    return cd.Enc(S, rows, arb(1e-18))


def points(S, x, angles):
    """The exact points t_b of Shells.__init__ (prec 200), as acb."""
    eta = arb(cd.ETA.numerator) / cd.ETA.denominator
    ch, sh = eta.cosh(), eta.sinh()
    x = arb(fmpz(round(x * 1000))) / 1000
    out = []
    for j in range(angles):
        th = arb.pi() * (2 * j + 1) / (2 * angles)
        s = acb((S.sc + S.h * ch * th.cos()) * x, S.h * sh * th.sin() * x)
        out.append((s - S.sc) / S.h)
    return out


def cosT(n, t):
    return (acb(n) * t.acos()).cos()


def replica(Sh, fs, dt=np.float64, lip=True, g_on=True):
    """The float lines of Shells.bound, with the pointwise value V (before the slack and the Lipschitz terms) returned too."""
    N, K = Sh.S.N, Sh.S.K
    sl, X = 1 + 1e-9, len(Sh.xi)
    C = np.array([[[float(v.mid()) for v in row] for row in f.c] for f in fs])
    R = np.array([[[float(v.rad()) for v in row] for row in f.c] for f in fs]).sum(axis=1) * sl
    r = np.array([float(cd.up(f.r)) for f in fs]) * sl
    A = np.abs(C)
    out = np.zeros((Sh.parts, len(fs), X))
    du = (np.arange(K + 1)[None, :, None] * A).sum(axis=1) * sl
    sumA = A.sum(axis=1) * sl
    D = np.zeros((N + 3, N + 1))
    for n in range(1, N + 1):
        D[np.arange(n - 1, -1, -2), n] = 2 * n
    D = D[:N + 1]
    dabs = (sumA @ D.T) / float(cd.H) * sl
    g = (4.0 * (N + K + 8) * 2.0 ** -53) if g_on else 0.0
    V0 = []
    for i in range(Sh.parts):
        u = (i + 0.5) / Sh.parts
        c = np.tensordot(C, u ** np.arange(K + 1), axes=(1, 0))
        re, im, ab = Sh.re, Sh.im, Sh.ab
        if dt is np.float32:
            c, re, im, ab = c.astype(dt), re.astype(dt), im.astype(dt), ab.astype(dt)
        V = np.hypot(c @ re.T, c @ im.T).astype(float)
        V0.append(V.reshape(len(fs), X, Sh.angles))
        err = (g * sumA + R) @ Sh.ab.T
        V = ((V + err) * sl).reshape(len(fs), X, Sh.angles).max(axis=2)
        if lip:
            V += (dabs @ Sh.hull[:, :N + 1].T) * Sh.rho[None, :] + (du @ Sh.hull[:, :N + 1].T) * (0.5 / Sh.parts)
        out[i] = np.maximum.accumulate((V + r[:, None]) * sl, axis=1)
    return out, V0, sumA / sl, g


def main():
    global MUT
    ap = argparse.ArgumentParser()
    ap.add_argument("--N", type=int, default=40)
    ap.add_argument("--K", type=int, default=6)
    ap.add_argument("--angles", type=int, default=60)
    ap.add_argument("--bign", type=int, default=0)
    ap.add_argument("--samples", type=int, default=400)
    ap.add_argument("--mutate")
    a = ap.parse_args()
    MUT = a.mutate
    t0 = time.time()
    ctx.prec = 200
    rng = np.random.default_rng(20270101)
    S = cd.Space(a.N, a.K)
    xi = np.array([0.3, 0.7, 1.0])
    angles = 6 if MUT == "nolip" else a.angles
    Sh = cd.Shells(S, xi, angles=angles, parts=4)
    fs = [planted(S, rng, "decay"), planted(S, rng, "cancel"), planted(S, rng, "decay"), planted(S, rng, "cancel")]
    bad = []
    lip = MUT != "nolip"
    dt = np.float32 if MUT == "f32" else np.float64
    ref = Sh.bound(fs)
    out, V0, sumA, g = replica(Sh, fs, dt, lip, g_on=MUT != "nog")
    if MUT is None and not np.array_equal(out, ref):
        bad.append("replica")
    print(f"1 replica equals Shells.bound bit for bit: {np.array_equal(out, ref)}")

    # 2 table
    worst = 0.0
    for a_, x in enumerate(xi):
        pts = points(S, x, angles)
        for j in range(0, angles, max(1, angles // 12)):
            for n in (1, 2, 5, S.N // 2, S.N):
                T = cosT(n, pts[j])
                e = max(abs(float((T.real - arb(float(Sh.re[a_ * angles + j, n]))).mid())),
                        abs(float((T.imag - arb(float(Sh.im[a_ * angles + j, n]))).mid()))) / float(abs(T).mid())
                worst = max(worst, e)
    print(f"2 table: largest error |re, im - exact| / |T_n| {worst:.2e} (allowed {2 * U:.2e} (2^-52))")
    if not worst <= 2 * U:
        bad.append("table")
    if a.bign:
        Sb = cd.Space(a.bign, 2)
        Sh2 = cd.Shells(Sb, np.array([1.0]), angles=8, parts=1)
        pts = points(Sb, 1.0, 8)
        w2 = 0.0
        for j in range(8):
            for n in range(1, Sb.N + 1, 17):
                T = cosT(n, pts[j])
                e = max(abs(float((T.real - arb(float(Sh2.re[j, n]))).mid())), abs(float((T.imag - arb(float(Sh2.im[j, n]))).mid()))) / float(abs(T).mid())
                w2 = max(w2, e)
        print(f"  degree {a.bign}, 8 angles: largest error {w2:.2e}")
        if not w2 <= 2 * U:
            bad.append("table_big")

    # 3 pointwise
    ratio = 0.0
    for a_, x in enumerate(xi):
        pts = points(S, x, angles)
        Ts = [[cosT(n, t) for n in range(S.N + 1)] for t in pts]
        for fi, f in enumerate(fs):
            for i in range(Sh.parts):
                u = arb(2 * i + 1) / (2 * Sh.parts)
                cn = [sum((f.c[k][n].mid() * u ** k for k in range(S.K + 1)), arb(0)) for n in range(S.N + 1)]
                ca = [sum((abs(f.c[k][n].mid()) * u ** k for k in range(S.K + 1)), arb(0)) for n in range(S.N + 1)]
                for j, T in enumerate(Ts):
                    ex = abs(sum((c * t for c, t in zip(cn, T)), acb(0)))
                    sc = sum((c * abs(t) for c, t in zip(ca, T)), arb(0))
                    e = abs(float(ex.mid()) - V0[i][fi, a_, j])
                    ratio = max(ratio, e / (g * float(sc.mid())) if g else (np.inf if e > 0 else 0))
    print(f"3 pointwise: largest (float - exact) / (g sum |m||T|) = {ratio:.3e} (must be below 1/2), g = {g:.3e}")
    if not ratio < 0.5:
        bad.append("pointwise")

    # 4 dominance
    eta = arb(cd.ETA.numerator) / cd.ETA.denominator
    ch, sh = eta.cosh(), eta.sinh()
    short = 0
    worst_gap = np.inf
    for a_, x in enumerate(xi):
        xa = arb(fmpz(round(x * 1000))) / 1000
        for _ in range(a.samples):
            th = arb(float(rng.uniform(0, np.pi)))
            t = (acb((S.sc + S.h * ch * th.cos()) * xa, S.h * sh * th.sin() * xa) - S.sc) / S.h
            i = int(rng.integers(0, Sh.parts))
            u = arb((i + float(rng.uniform(0, 1))) / Sh.parts)
            Tn = [cosT(n, t) for n in range(S.N + 1)]
            for fi, f in enumerate(fs):
                v = abs(sum((sum((f.c[k][n].mid() * u ** k for k in range(S.K + 1)), arb(0)) * Tn[n] for n in range(S.N + 1)), acb(0)))
                gap = out[i, fi, a_] - float(v.mid())
                worst_gap = min(worst_gap, gap / max(float(v.mid()), 1e-300))
                if gap < 0:
                    short += 1
    print(f"4 dominance: {short} of {3 * a.samples * len(fs)} samples above the bound, smallest relative gap {worst_gap:.3e}")
    if short:
        bad.append("dominance")
    print(f"  {time.time() - t0:.0f} s")
    print("PASS" if not bad else "FAIL: " + ", ".join(bad))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
