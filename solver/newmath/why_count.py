#!/usr/bin/env python3
"""why_count.py: why the k-th DSS solution has 2k - 1 growing spherical modes (notes/WHY_2K_MINUS_1.md, #1326).

    why_count.py identity [--mutate=field]        the miss of a weak field near the rate 0 against the miss of the solution itself
    why_count.py css [--top=20] [--mutate=count]  CSS solutions, D = infinity: weak modes that grow, at and between the solutions; writes why_count_css.csv
    why_count.py lemma [--mutate=curve]           the algebra of the proof that every passage is upward, and of the rate r - 1
    why_count.py speed [--mutate=law]             how fast the rate of the passing mode moves with the strength; writes why_count_speed.csv
    why_count.py lines [--mutate=tower|field|scan]     the same rates against the drift rate r, extrapolated in the number of powers (a few
                                                  minutes); writes why_count_lines.csv
    why_count.py finite [--mutate=count]          CSS solutions at D 22 and 12; writes why_count_finite.csv
    why_count.py toy [--top=10] [--mutate=count|field]   a field with a frequency and no echo, D = infinity; writes why_count_toy.csv
    why_count.py full [--mutate=count|metric]     all spherical modes of that model, metric included; writes why_count_full.csv
    why_count.py curves                           where each weak mode of that model is marginal; writes why_count_curves.csv
    why_count.py weak STATE.rts K [--grid=a|b|c] [--keeps=18,14] [--mutate=ray] [--out=FILE.csv]   weak modes on a stored DSS solution (1 to 3 minutes)
    why_count.py collect FILE.csv ...             writes why_count_weak.csv
    why_count.py table [--mutate=count|steep]     prints the tables from the CSVs and checks the counts and the table of rates; no solves
                                                  (--lines=FILE.csv checks another table of rates)

A weak field is a second massless scalar that does not act on the metric. Its rate nu: the field is (-t)^(-nu) times a function that repeats.

At D = infinity, with s = r^2/(2(D - 2)) and z = s/t^2, a weak field obeys u_s = D(Du), D = (1/c) d/dt, c_s = (D phi)^2 c. The series in z of a mode is
finite at every rate and its coefficients grow like 4^n Gamma(n + nu - 1/2 - q), q half the mean square of t D phi at z = 0. The factor in front is the
miss: the mode is regular at the light cone when the miss is zero. All counts are turns of the miss around a contour."""
import csv
import functools
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ARGV, sys.argv = sys.argv, sys.argv[:1]
KW = dict(a[2:].partition("=")[::2] for a in ARGV[1:] if a.startswith("--"))
ARGS = [a for a in ARGV[1:] if not a.startswith("--")]
MUT = KW.get("mutate", "")
path = lambda name: os.path.join(HERE, f"why_count_{name}.csv")


def rows(name):
    with open(path(name), newline="") as f:
        return list(csv.DictReader(f))


def write(name, head, data):
    if MUT:
        return
    with open(path(name), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(head)
        w.writerows(data)


def verdict(ok, text):
    print(("ok   " if ok else "FAIL ") + text, flush=True)
    return ok


# the series at D = infinity, in ball arithmetic


def flint(bits):
    from flint import acb, arb, ctx
    ctx.prec = bits
    return arb, acb


def dot(u, v):
    """sum of u_i v_(m-i)"""
    from flint import acb
    return sum((x * y for x, y in zip(u, reversed(v))), acb(0))


def background(a, rate, K):
    """1/c and phi = (-t)^(-rate) chi(z), chi(0) = a; for a real drift instead, a = None and phi = -rate ln(-t) + f(z)"""
    from flint import acb
    b, k, k2 = [acb(1)], [], []
    X, nu = ([acb(0)], acb(0)) if a is None else ([acb(a)], acb(rate))
    R, kk = [acb(rate) if a is None else nu * a], []
    for m in range(K):
        k.append(dot(b, R))
        kk.append((1 + nu + 2 * m) * k[m])
        X.append(dot(b, kk) / (m + 1))
        R.append((nu + 2 * (m + 1)) * X[-1])
        k2.append(acb(dot(k, [v.conjugate() for v in k]).real))
        b.append(-dot(k2, b) / (m + 1))
    return b, X


def weak(b, nu, K):
    """the coefficient K of a weak field that is 1 at z = 0"""
    from flint import acb
    nu = acb(nu)
    X, R, kk = [acb(1)], [nu], []
    for m in range(K):
        kk.append((1 + nu + (0.01 if MUT == "field" else 0) + 2 * m) * dot(b[:m + 1], R))
        X.append(dot(b[:m + 1], kk) / (m + 1))
        R.append((nu + 2 * (m + 1)) * X[-1])
    return X[K]


def scale(K, q, nu):
    from flint import acb, arb
    return arb(4) ** K * (K + acb(nu) - 0.5 - q).gamma()


def miss(b, q, nu, K):
    """the miss without its zero at nu = 0 (the constant), divided by that of empty space: real for real nu"""
    from flint import acb
    nu = acb(nu if abs(complex(nu)) > 1e-12 else 1e-12)
    return weak(b, nu, K) / scale(K, q, nu) / nu * 2 * (nu / 2 + 1).gamma() * ((nu + 1) / 2).gamma()


def turns(f, corners, n, lim=0.8):
    """turns of f along a closed polygon; a step that turns by more than lim is halved"""
    P = [z for p, q in zip(corners, corners[1:] + corners[:1]) for z in np.linspace(p, q, n, endpoint=False)]
    v = [f(p) for p in P]
    P.append(P[0])
    v.append(v[0])
    i = total = 0
    while i < len(P) - 1:
        d = float((v[i + 1] / v[i]).arg())
        if abs(d) > lim and abs(P[i + 1] - P[i]) > 1e-8:
            m = (P[i] + P[i + 1]) / 2
            P.insert(i + 1, m)
            v.insert(i + 1, f(m))
        else:
            total += d
            i += 1
    return total / 2 / math.pi


def growing(b, q, K, x0, x1, y, n=40):
    return turns(lambda z: miss(b, q, z, K), [x0 - 1j * y, x1 - 1j * y, x1 + 1j * y, x0 + 1j * y], n)


# CSS solutions at D = infinity


def drift():
    """r of the CSS solutions, indexes from 0"""
    from flint import arb
    with open(os.path.join(HERE, "no_echo_phase.csv"), newline="") as f:
        return [arb(q["r2"]).sqrt() for q in csv.DictReader(f) if int(q["number"]) <= 41]


def identity():
    flint(400)
    from flint import arb
    K, bad = 160, 0
    print("drift rate r, miss of the solution itself, (miss of a weak field / rate) r over it")
    for r in (0.3, 1.3, 1.9, 2.3, 3.0):
        r = arb(r)
        b, X = background(None, r, K)
        q = r * r / 2
        own = (X[K] / scale(K, q, 0)).real
        v = (weak(b, 1e-30, K) / scale(K, q, 1e-30)).real / arb(1e-30) * r / own
        bad += abs(float(v) - 1) > 1e-12
        print(f"  {float(r):.2f}  {float(own):+.6e}  {float(v):.15f}")
    return 0 if verdict(not bad, "a weak field's miss is rate x (the solution's miss)/r near the rate 0, at drift rates that are no solutions too") else 1


def lemma():
    """the two first-order equations in the proof of Proposition 2, with the system k' = -r - A k, A' = 1 - k^2 put in"""
    import sympy as sp
    x, r = sp.symbols("x r")
    k, A, K, a, phi, dg = (sp.Function(n)(x) for n in ("k", "A", "K", "a", "phi", "dg"))
    one = sp.Rational(1, 2) if MUT == "curve" else 1
    sub = {k.diff(x): -r - A * k, A.diff(x): 1 - one * k**2, K.diff(x): -1 - a * k - A * K, a.diff(x): -2 * k * K, phi.diff(x): k, dg.diff(x): -A * dg - phi / r}
    P, h = K * (1 - k**2) - a * (-r - A * k), dg - k * phi / r**2
    left = [sp.expand(P.diff(x).subs(sub) + A * P + 1 - k**2), sp.expand(h.diff(x).subs(sub) + A * h + k**2 / r**2)]
    print("P' + A P + A' =", left[0], "   h' + A h + k^2/r^2 =", left[1])
    # G = e^phi (A + k) is a weak mode with the rate r - 1 at every r, the one the table of `lines` adds to its scan
    d = lambda f: f.diff(x).subs(sub)
    G = sp.exp(phi) * (A + k)
    left.append(sp.simplify((d(d(G)) + A * d(G) + (r - 1) * G) / sp.exp(phi)))
    print("G'' + A G' + (r - 1) G, over e^phi, for G = e^phi (A + k):", left[2])
    return 0 if verdict(left == [0, 0, 0], "the two equations of the proof, and the weak mode of rate r - 1") else 1


def css():
    flint(700)
    R, top, out, bad = drift(), int(KW.get("top", 20)), [], 0
    for j in range(top + 1):
        for place, r in (("at", R[j]), ("after", (R[j] + R[j + 1]) / 2)):
            r, K = r.mid(), 120 + 6 * j if place == "at" else 360  # away from a solution the miss settles like 1/K only
            b, _ = background(None, r, K)
            q = r * r / 2
            h = float(q)
            N = growing(b, q, K, 0.02 if place == "at" else 0.0, h / 2 + 3, h / 2 + 8)
            bad += abs(N - j - (place == "after") - (MUT == "count")) > 1e-6
            out.append((j, place, f"{float(r):.10f}", K, f"{N:.6f}"))
            print("solution" if place == "at" else "   after", j, f"r {float(r):.6f}  growing weak modes {N:.4f}", flush=True)
    write("css", ["index", "place", "r", "terms", "growing"], out)
    return 0 if verdict(not bad, f"solution j has j growing weak modes and one more after it, j = 0 to {top}") else 1


def settle(f):
    """the limit in the number of terms, from 240, 480 and 960 of them, with 1/K and 1/K^2 taken out"""
    a, b, c = f(240), f(480), f(960)
    return (8 * c - 6 * b + a) / 3


def speed():
    """how the rate of the passing mode moves with the strength, at the solutions"""
    flint(900)
    from flint import acb, arb
    R, out, bad, e, d = drift(), [], 0, arb(1e-20), 1e-10
    for j in (0, 1, 2, 3, 5, 8, 12, 16, 20):
        r = R[j].mid()

        def f(K):
            b, q = background(None, r, K)[0], r * r / 2
            b2 = background(None, r + e, K)[0]
            v = miss(b, q, 0, K)
            return float((-(miss(b2, (r + e) ** 2 / 2, 0, K) - v) / e / ((miss(b, q, d, K) - v) / (d - 1e-12))).real)
        v = settle(f) / float(r) * (1.01 if MUT == "law" else 1)
        bad += abs(v - 1) > 1e-3
        out.append(("css", j, f"{float(r):.9f}", "", f"{v * float(r):.6f}", "", f"{v:.6f}"))
        print(f"solution {j}: r {float(r):.6f}, the passing rate moves by {v:.6f} r per unit of r", flush=True)
    for m, g in enumerate(GUESS[:4]):
        a, w, _ = toy_solution(*g, 200)
        iw = acb(0, w)
        M = lambda a, w, nu, K: miss(background(a, acb(0, w), K)[0], (a * w) ** 2 / 2, nu, K)

        def f(K):
            v = M(a, w, iw, K)
            n = (M(a, w, iw + acb(d), K) - v) / d
            return np.array([complex(-(M(a + e, w, iw, K) - v) / e / n), complex(-(M(a, w + e, iw, K) - v) / e / n)])
        va, vw = settle(f)
        bad += not va.real > 0
        out.append(("frequency", m, f"{float(a):.9f}", f"{float(w):.9f}", f"{va.real:.6f}", f"{vw.real:.6f}", ""))
        print(f"with a frequency, solution {m}: the growth of the passing mode moves by {va.real:.4f} per unit of strength and {vw.real:.4f} per unit of frequency", flush=True)
    write("speed", ["family", "index", "strength", "frequency", "by_strength", "by_frequency", "over_r"], out)
    return 0 if verdict(not bad, "without an echo the passing rate moves by r per unit of r; with a frequency every passage is upward in strength") else 1


# the same series in double precision, to thousands of powers


@functools.lru_cache(maxsize=1)
def weights(K):
    """1/(m over i), a row for each m; the product underflows past the middle, so one half is mirrored"""
    W = [np.ones(1)]
    for m in range(1, K):
        i = np.arange(1, m // 2 + 1)
        h = np.r_[1.0, np.cumprod(i / (m - i + 1))]
        W.append(np.r_[h, h[:(m + 1) // 2][::-1]])
    return W


def inverse_speed(r, K):
    """1/c at the drift rate r, coefficient m over 4^m m!"""
    W = weights(K)
    b, k, k2, R, kk = (np.zeros(K + 1) for _ in range(5))
    b[0], R[0] = 1, r
    for m in range(K):
        k[m] = (W[m] * b[:m + 1] * R[m::-1]).sum()
        kk[m] = (1 + 2 * m) * k[m]
        R[m + 1] = (W[m] * b[:m + 1] * kk[m::-1]).sum() / (2 * (m + 1))
        k2[m] = (W[m] * k[:m + 1] * k[m::-1]).sum()
        b[m + 1] = -(W[m] * k2[:m + 1] * b[m::-1]).sum() / (4 * (m + 1) ** 2)
    return b


def normalized(X, x, r, K):
    """the miss over the rate from X, the coefficient K of the weak field over 4^K K!"""
    from scipy.special import loggamma
    return X / x * np.exp(loggamma(K + 1.0) - loggamma(K + x - 0.5 - r * r / 2) + loggamma(x / 2 + 1) + loggamma((x + 1) / 2))


def misses(b, r, x, at):
    """the misses over the rates x when the series is cut after each number of powers in `at`"""
    K = max(at)
    W = weights(len(b) - 1)
    R, kk = np.zeros((K + 1, x.size), x.dtype), np.zeros((K + 1, x.size), x.dtype)
    R[0] = x
    out = []
    for m in range(K):
        v = W[m] * b[:m + 1]
        kk[m] = (1 + x + (0.01 if MUT == "field" else 0) + 2 * m) * (v @ R[m::-1])
        X = v @ kk[m::-1] / (4 * (m + 1) ** 2)
        R[m + 1] = (x + 2 * (m + 1)) * X
        if m + 1 in at:
            out.append(normalized(X, x, r, m + 1))
    return np.array(out)


def nodes(N):
    return sorted({round(N * v) for v in np.geomspace(0.25, 1, 24)})


def limit(v, K, x):
    """the misses at infinitely many powers. At the rate x the error is made of 1/K^n and 1/K^(n + x); the second set is
    written as (K^-x - 1)/x / K^n, which stays independent of the first when x passes 0"""
    u = np.array(K, float) / K[-1]
    L, out = -np.log(u), []
    for i, xi in enumerate(x):
        A = [u ** -n for n in range(4)]
        if MUT != "tower":
            A += [u ** -n * (np.expm1(xi * L) / xi if abs(xi) > 1e-8 else L) for n in (1, 2)]
        A = np.array(A).T
        s = np.linalg.norm(A, axis=0)
        out.append(np.linalg.lstsq(A / s, v[:, i], rcond=1e-13)[0][0] / s[0])
    return np.array(out)


def zeros(f, x):
    """the zeros of f nearest the starts x, by the secant rule, all at once; and whether each one converged"""
    x0, x1 = x, x + 1e-4
    f0, f1 = f(x0), f(x1)
    done = np.zeros(x.size, bool)
    for _ in range(20):
        step = np.where(done | (f1 == f0), 0, -f1 * (x1 - x0) / np.where(f1 == f0, 1, f1 - f0))
        done |= (f1 != f0) & (np.abs(step) < 1e-7)  # a finished root would go on stepping on rounding noise
        x0, f0, x1 = x1, f1, x1 + step / np.maximum(1, np.abs(step) / 0.02)
        if done.all():
            break
        f1 = f(x1)
    return x1, done


def ball_misses(r, x, at):
    """misses() in ball arithmetic"""
    from flint import acb, arb
    flint(900)
    r = arb(r)
    b, _ = background(None, r, max(at))
    out = []
    for nu in x:
        nu = acb(float(nu))
        X, R, kk, v = [acb(1)], [nu], [], []
        for m in range(max(at)):
            kk.append((1 + nu + (0.01 if MUT == "field" else 0) + 2 * m) * dot(b[:m + 1], R))
            X.append(dot(b[:m + 1], kk) / (m + 1))
            R.append((nu + 2 * (m + 1)) * X[-1])
            if m + 1 in at:
                v.append(float((X[-1] / scale(m + 1, r * r / 2, nu) / nu * (nu / 2 + 1).gamma() * ((nu + 1) / 2).gamma()).real))
        out.append(v)
    return np.array(out).T


def crossings(data):
    """for each CSS solution inside the table: where the rates pass zero, less its drift rate, and how fast, over its drift rate, less 1.
    Both are 0 (section 3 of the note)"""
    with open(os.path.join(HERE, "no_echo_phase.csv"), newline="") as f:
        solutions = list(csv.DictReader(f))
    out = []
    for q in solutions:
        R = float(q["r"])
        near = sorted((abs(r - R), r - R, v) for r, v in data if abs(r - R) < 0.07 and abs(v - R * (r - R)) < 0.05)[:6]
        if len(near) < 6:
            continue
        p = np.polyfit([d for _, d, _ in near], [v for _, _, v in near], 4)
        z = 0.0
        for _ in range(8):
            z -= np.polyval(p, z) / np.polyval(np.polyder(p), z)
        out.append((int(q["number"]) - 1, R, z, np.polyval(np.polyder(p), z) / R - 1))
    return out


def solutions():
    """r of the CSS solutions, as floats"""
    with open(os.path.join(HERE, "no_echo_phase.csv"), newline="") as f:
        return [float(q["r"]) for q in csv.DictReader(f)]


def short(r, rates, S):
    """the CSS solutions below r less the positive rates: the winding of the miss gives one zero in the right half plane for each"""
    return sum(v < r - 1e-4 for v in S) - sum(v > 1e-6 for v in rates)


def check_lines(data, errors):
    # at every drift rate r one weak field has the rate r - 1 exactly (section 3 of the note): u_t = c e^phi, u_s = e^phi D phi
    rates = {}
    for r, v in data:
        rates.setdefault(r, []).append(v)
    line = max(min(abs(v - (r - 1)) for v in V) for r, V in rates.items())
    S = solutions()
    missing = sorted({short(r, V, S) for r, V in rates.items()})
    c = crossings(data)
    at, slope = max(abs(q[2]) for q in c), [q[3] for q in c]
    print(f"rates against the drift rate: {len(data)} rows, largest error of a row {max(errors):.1e}")
    print(f"  {len(c)} CSS solutions inside, j = {c[0][0]} to {c[-1][0]}: the rate passes zero within {at:.1e} of the solution's drift rate,"
          f" with a slope off by {min(slope):+.1e} to {max(slope):+.1e} of it")
    print(f"  the exact rate r - 1: at {len(rates)} drift rates, off by at most {line:.1e}")
    print(f"  CSS solutions below the drift rate less positive rates: {missing} (2 where a pair has left the real axis)")
    return len(c) >= 10 and at < 1e-4 and max(map(abs, slope)) < 1e-3 and line < 1e-5 and set(missing) <= {0, 2} and max(errors) < 1e-4


def pairs(b, r, starts):
    """the zeros of miss/(x - r + 1) above the real axis reached from the starts, the same from up to 1000 and 2000 powers"""
    found = np.array(starts, complex)
    ok = np.ones(found.size, bool)
    for N in (1000, 2000):
        K = nodes(N)
        with np.errstate(all="ignore"):
            new, done = zeros(lambda y: limit(misses(b, r, y, K), K, y) / (y - (r - 1)), found)
        ok &= done & ((N == 1000) | (np.abs(new - found) < 1e-4))
        found = np.where(done, new, found)
    out = []
    for z in found[ok]:
        if z.real > 0 and z.imag > 1e-5 and all(abs(z - v) > 1e-3 for v in out):
            out.append(z)
    return out


def changes(x, v):
    """the zeros of a table of v, by straight lines across its sign changes"""
    i = np.where(v[1:] * v[:-1] < 0)[0]
    return x[i] - v[i] * (x[i + 1] - x[i]) / (v[i + 1] - v[i])


def narrowed(f, x, v):
    """the zeros of f in the steps of x where v = f(x) changes sign, to a 20th of a step: a secant started farther off may run into a neighbor"""
    i = np.where(v[1:] * v[:-1] < 0)[0]
    if not i.size:
        return np.empty(0)
    fine = x[i, None] + np.linspace(0, 1, 21) * (x[i + 1] - x[i])[:, None]
    return np.concatenate([changes(a, b) for a, b in zip(fine, f(fine.ravel()).reshape(fine.shape))])


def lines():
    """rates at every drift rate in steps of 0.02, as the limit in the number of powers from up to 2000 and up to 4000 of them"""
    from scipy.special import gamma
    bad = []
    # at the drift rate 1 (flat cosmology) 1/c = sqrt(1 - 2z), and the miss over the rate x is e^(1/2) Gamma((x+1)/2) / (2 Gamma(x/2))
    x = np.array([-0.9, -0.5, 0.25, 1.5, 3.5, 6.5])
    K = nodes(2000)
    got = limit(misses(inverse_speed(1.0, 4000), 1.0, x, K), K, x)
    off = np.abs(got / (math.exp(0.5) * gamma((x + 1) / 2) / gamma(x / 2) / 2) - 1).max()
    if not verdict(off < 1e-7, f"drift rate 1, where the miss is known at every rate: off by {off:.1e}"):
        bad.append("exact")
    grid = np.arange(-0.985, 7.5, 0.01)
    S = solutions()
    out, data, errors, sample, at_line, unpaired, merged, left = [], [], [], {}, [], [], [], {}
    for r in np.arange(0.02, 4.7001, 0.02):
        r = round(float(r), 2)
        b = inverse_speed(r, 4000)
        # at every r one weak field has the rate r - 1 exactly. Another mode crosses it, and the two zeros hide from a scan of the miss,
        # so the scan is of the miss over (x - r + 1)
        line = r - 1 if MUT != "scan" else math.inf

        def reduced(K):
            return lambda y: limit(misses(b, r, y, K), K, y) / (y - line if MUT != "scan" else 1)

        K = nodes(1000)
        v = reduced(K)(grid)
        start = changes(grid, v) if MUT == "scan" else narrowed(reduced(K), grid, v)
        if MUT != "scan":
            # a pair closer than the grid leaves no sign change, only a dip of |v|: look there again, 50 times finer
            a, m, c = v[:-2], v[1:-1], v[2:]
            for k in np.where((np.abs(m) < np.abs(a)) & (np.abs(m) < np.abs(c)) & (a * m > 0) & (m * c > 0))[0] + 1:
                fine = grid[k] + np.arange(-50, 51) * 2e-4
                start = np.append(start, changes(fine, reduced(K)(fine)))
        found = np.empty((2, 0))
        if start.size:
            got = []
            for N in (1000, 2000, 4000):
                K = nodes(N)
                start, ok = zeros(reduced(K), start)
                got.append(np.where(ok, start, np.inf))
            found = np.array(got[1:])
            if r in (1.3, 3.0, 4.0, 4.68):
                sample[r] = got[0].max()  # the largest rate, from up to 1000 powers
        here = []
        for two, three in zip(*found):
            if all(abs(three - v) > 1e-6 for v, _ in here):
                here.append((float(three), max(abs(three - two), 5e-7)))
            else:
                merged.append(r)
        if MUT != "scan":
            here.append((r - 1, 0.0))
            K = nodes(2000)
            y = np.array([r - 1 or 1e-12, r - 0.63])  # against the miss nearby: rounding grows with r like the miss itself
            m = np.abs(limit(misses(b, r, y, K), K, y))
            at_line.append(m[0] / m[1])
        here.sort()
        for rate, e in here:
            out.append((f"{r:.2f}", f"{rate:.6f}", f"{e:.0e}"))
            data.append((r, round(rate, 6)))
            errors.append(e)
        missing = short(r, [round(v, 6) for v, _ in here], S)
        if missing:
            starts = [complex(r * r / 4 + u, w) for u in (-0.9, -0.6, -0.4, -0.25, -0.15, -0.05, 0.05) for w in (0.02, 0.15)]
            starts += [z + 0.02 for z in left.get("last", [])]
            zs = pairs(b, r, starts)
            left["last"] = zs
            if 2 * len(zs) != missing:
                unpaired.append(r)
            left[r] = zs
        if round(r * 50) % 25 == 0:
            print(f"  r {r:.2f}: {len(here)} real rates", flush=True)
    for r, zs in left.items():
        if r != "last":
            print(f"  r {r:.2f}: complex pairs", " ".join(f"{z.real:.5f} +- {z.imag:.5f}i" for z in zs), flush=True)
    if not verdict(not unpaired, "positive rates and complex pairs make up the number of CSS solutions below, at every drift rate" +
                   (f"; not at {len(unpaired)}: {unpaired[:8]}" if unpaired else "")):
        bad.append("count")
    if not verdict(not merged, "every sign change ends in its own rate" + (f"; not at {merged[:8]}" if merged else "")):
        bad.append("merged")
    if MUT != "scan" and not verdict(max(at_line) < 1e-5, f"the miss at the exact rate r - 1 is at most {max(at_line):.1e} of the miss 0.37 above it"):
        bad.append("line")
    K = nodes(1000)
    gap = []
    for r, x in sample.items():
        y, _ = zeros(lambda y: limit(ball_misses(str(r), y, K), K, y), np.array([x + 1e-5]))
        gap.append(abs(y[0] - x))
        print(f"  r {r}: rate {x:.8f} in double precision, {y[0]:.8f} in ball arithmetic", flush=True)
    if not verdict(len(gap) == 4 and max(gap) < 1e-5, f"ball arithmetic gives the same rates, to {max(gap):.1e}"):
        bad.append("ball")
    if not verdict(check_lines(data, errors), "the table of rates"):
        bad.append("table")
    write("lines", ["r", "rate", "error"], out)
    return 1 if bad else 0


# CSS solutions at finite D


def finite():
    arb, acb = flint(500)
    import no_echo as ne
    bad, out = 0, []
    for D, J, K in ((22, 4, 90), (12, 4, 100)):
        n, R = D - 2, []
        for x in ne.roots(D - 2, K, J):  # to 40 digits
            a, b = arb(x) - arb(1e-9), arb(x) + arb(1e-9)
            s = ne.sign(n, a, K)
            for _ in range(110):
                m = ((a + b) / 2).mid()
                a, b = (m, b) if ne.sign(n, m, K) == s else (a, m)
            R.append(((a + b) / 2).mid())
        for j in range(J):
            for place, r in (("at", R[j]),) + ((("after", ((R[j] + R[j + 1]) / 2).mid()),) if j + 1 < J else ()):
                c = [acb(v) for v in ne.center(n, r, K)[0]]
                G = [2 * i * v for i, v in enumerate(c)]

                def late(lam):  # E and O of a weak field (no_echo.py), without the metric's answer
                    lam = acb(lam)
                    e, o, he, ho = [acb(0)], [acb(1)], [acb(0)], [acb(0)]
                    for k in range(1, K):
                        v = ((2 * k - 1 + lam) * o[k - 1] - dot(he, c[1:k + 1]) - dot(e, G[1:k + 1])) / (2 * k + n - 1)
                        e.append(v)
                        he.append((2 * k + n - 1) * v)
                        o.append(((2 * k + lam) * v - dot(ho, c[1:k + 1]) - dot(o, G[1:k + 1])) / (2 * k))
                        ho.append(2 * k * o[-1])
                    return o[-1] * acb(-lam * math.log(K) / (1 - float(r * r) / n)).exp()
                x0 = 0.02 if place == "at" else 0.0
                N = turns(late, [x0 - 6j, 4 - 6j, 4 + 6j, x0 + 6j], 40, 0.9)
                bad += abs(N - j - (place == "after") - (MUT == "count")) > 1e-6
                out.append((D, j, place, f"{float(r):.10f}", K, f"{N:.6f}"))
                print(f"D {D}", "solution" if place == "at" else "   after", j, f"r {float(r):.6f}  growing weak modes {N:.4f}", flush=True)
    write("finite", ["D", "index", "place", "r", "terms", "growing"], out)
    return 0 if verdict(not bad, "the same count at D 22 and 12") else 1


# a field with a frequency and no echo: phi = (-t)^(-i w) chi(z), D = infinity

GUESS = [(0.7098, 3.9790), (0.8396, 4.5125), (0.9069, 4.9576), (0.9501, 5.3466), (0.9808, 5.6963), (1.0041, 6.0166)]


def own(a, w, K):
    from flint import acb
    return background(a, acb(0, w), K)[1][K] / scale(K, (a * w) ** 2 / 2, acb(0, w))


def toy_solution(a, w, K):
    """strength, frequency and the orientation of the miss in the plane of the two, as the sine of an angle"""
    from flint import arb
    a, w, h = arb(a), arb(w), arb(1e-18)
    for _ in range(40):
        f = own(a, w, K)
        fa, fw = (own(a + h, w, K) - f) / h, (own(a, w + h, K) - f) / h
        det = fa.real * fw.imag - fa.imag * fw.real
        da, dw = (f.imag * fw.real - f.real * fw.imag) / det, (fa.imag * f.real - fa.real * f.imag) / det
        big = max(abs(float(da)), abs(float(dw)))
        a, w = (a + da * min(1, 0.03 / big)).mid(), (w + dw * min(1, 0.03 / big)).mid()
        if big < 1e-16:
            return a, w, float(det / abs(fa) / abs(fw))
    raise RuntimeError("no solution")


def toy():
    flint(700)
    from flint import acb, arb
    bad, out, sol, low = 0, [], [], None
    for m in range(int(KW.get("top", 10)) + 1):
        K = 130 + 12 * m
        g = GUESS[m] if m < len(GUESS) else tuple(float(3 * (sol[-1][i] - sol[-2][i]) + sol[-3][i]) for i in (0, 1))
        a, w, o = toy_solution(*g, K)
        sol.append((a, w))
        q, y = (a * w) ** 2 / 2, 3 * float(w) + 8
        b, _ = background(a, acb(0, w), K)
        own_miss = abs(complex(miss(b, q, acb(0, w), K) / miss(b, q, acb(0.5, w), K)))
        N = growing(b, q, K, 0.01, float(q) / 2 + 4, y, 120)
        pair = ""
        if m:  # the slowest growing pair, by Newton's method from that of the solution below
            z = complex(0.7, float(w) + 1.1) if low is None else low + 1j * float(w - sol[-2][1])
            for _ in range(40):
                v, h = complex(miss(b, q, z, K)), 1e-9
                d = v / ((complex(miss(b, q, z + h, K)) - v) / h)
                z -= d * min(1, 0.1 / abs(d))
                if abs(d) < 1e-11:
                    break
            low, pair = z, f"{z.real:.6f}"
            bad += abs(d) > 1e-9 or not z.real > 0
        bad += abs(N - 2 * m - (MUT == "count")) > 1e-6 or not o > 0 or own_miss > 1e-12
        out.append((m, "at", f"{float(a):.9f}", f"{float(w):.9f}", f"{o:.4f}", f"{N:.6f}", pair))
        print(f"solution {m}: strength {float(a):.9f}, frequency {float(w):.9f}, orientation {o:+.3f}, growing weak modes {N:.4f}, the slowest at {pair or '-'}, the field's own miss {own_miss:.0e} of that at a rate 0.5 higher", flush=True)
    way = [(arb(0.3), arb(2))] + sol[:6]
    for m, (p, s) in enumerate(zip(way, way[1:])):
        for x in (0.1, 0.5, 0.9):
            a, w = p[0] + arb(x) * (s[0] - p[0]), p[1] + arb(x) * (s[1] - p[1])
            q = (a * w) ** 2 / 2
            for K in (300, 450):  # away from a solution the miss settles like 1/K only, and too few terms give false zeros
                N = growing(background(a, acb(0, w), K)[0], q, K, 0.0, float(q) / 2 + 4, 3 * float(w) + 8, 60)
                bad += abs(N - 2 * m - (MUT == "count")) > 1e-6
            out.append((m, "before", f"{float(a):.9f}", f"{float(w):.9f}", "", f"{N:.6f}", ""))
            print(f"   before solution {m}, at {x:.1f} of the way: {N:.4f}", flush=True)
    write("toy", ["index", "place", "strength", "frequency", "orientation", "growing", "slowest_rate"], out)
    return 0 if verdict(not bad, "solution m has 2m growing weak modes, two more after it, and all orientations are alike") else 1


def both_parts(B, w, lam, K, part):
    """coefficients K of the two parts of the field, (-t)^(-i w - lam) P and (-t)^(i w - lam) Q, for a perturbation that starts in one of them; g is that of ln c, 0 at the center"""
    from flint import acb
    b, k, Dk, kc, Dkc = B
    lam, iw = acb(lam), acb(0, w)
    P, Q, g = [acb(part == 0)], [acb(part == 1)], [acb(0)]
    RP, RQ, KP, KQ, SP, SQ = [], [], [], [], [], []
    for m in range(K):
        u = m + 1
        RP.append((lam + iw + 2 * m) * P[m])
        RQ.append((lam - iw + 2 * m) * Q[m])
        KP.append(dot(b[:u], RP) - dot(g, k[:u]))
        KQ.append(dot(b[:u], RQ) - dot(g, kc[:u]))
        SP.append((lam + iw + 1 + 2 * m) * KP[m])
        SQ.append((lam - iw + 1 + 2 * m) * KQ[m])
        P.append((dot(b[:u], SP) - dot(g, Dk[:u])) / u)
        Q.append((dot(b[:u], SQ) - dot(g, Dkc[:u])) / u)
        g.append((dot(kc[:u], KP) + dot(k[:u], KQ)) / u * (0.9 if MUT == "metric" else 1))
    return P[K], Q[K]


def full_miss(a, w, K):
    """the 2 x 2 determinant of the misses of both parts, over that of empty space, as a function of the rate"""
    from flint import acb
    b, X = background(a, acb(0, w), K)
    k = [dot(b[:m + 1], [(acb(0, w) + 2 * i) * X[i] for i in range(m + 1)]) for m in range(K)]
    Dk = [dot(b[:m + 1], [(1 + acb(0, w) + 2 * i) * k[i] for i in range(m + 1)]) for m in range(K)]
    B = b, k, Dk, [v.conjugate() for v in k], [v.conjugate() for v in Dk]

    def f(lam):
        (p0, q0), (p1, q1) = (both_parts(B, w, lam, K, part) for part in (0, 1))
        d = p0 * q1 - p1 * q0
        for nu in (acb(lam) + acb(0, w), acb(lam) - acb(0, w)):
            d = d / scale(K, (a * w) ** 2 / 2, nu) * ((nu + 2) / 2).gamma() * ((nu + 3) / 2).gamma()
        return d
    return f


def full():
    flint(420)
    K, bad, out = 100, 0, []
    for m, g in enumerate(GUESS[:int(KW.get("top", 5))]):
        a, w, _ = toy_solution(*g, K)
        f = full_miss(a, w, K)
        flat = [float(abs(f(x)) / abs(f(x + 0.5))) for x in (0, 1, 2)]
        x1, y = float(a * w) ** 2 / 4 + 6, 3 * float(w) + 6
        N = turns(f, [0.05 - 1j * y, x1 - 1j * y, x1 + 1j * y, 0.05 + 1j * y], 40) - 1
        bad += abs(N - 4 * m - 3 - (MUT == "count")) > 1e-6 or max(flat) > 1e-9
        pair = ""
        if m == 0:  # matter/COMPLEX_CRITICAL.md: 0.5364 to 0.5365 and 1.9935 i w, extrapolated from D 4 to 80
            z = 0.5365 + 7.932j
            for _ in range(12):
                v, h = complex(f(z)), 1e-8
                z -= v / ((complex(f(z + h)) - v) / h)
            pair = f"{z.real:.7f} {z.imag / float(w):.6f}"
            bad += abs(z.real - 0.53645) > 1e-4 or abs(z.imag / float(w) - 1.9935) > 1e-4
            print("   the pair:", pair.split()[0], "+-", pair.split()[1], "i w")
        out.append((m, f"{float(a):.9f}", f"{float(w):.9f}", *(f"{v:.0e}" for v in flat), f"{N:.6f}", pair))
        print(f"solution {m}: growing spherical modes {N:.4f} without the shift of t; the miss at the exact rates 0, 1, 2 is {max(flat):.0e} of that half a unit on", flush=True)
    write("full", ["index", "strength", "frequency", "miss_at_0", "miss_at_1", "miss_at_2", "growing", "pair_rate_and_ratio"], out)
    return 0 if verdict(not bad, "solution m has 4m + 3 growing spherical modes; the rates 0, 1, 2 are exact") else 1


def curves():
    """with 240 and with 360 terms: a point counts as settled where the two agree"""
    a, b = trace(240), trace(360)
    out = [(m, t, *b[m, t], *a.get((m, t), ("", ""))) for m, t in sorted(b, key=lambda q: (q[0], float(q[1])))]
    write("curves", ["index", "ratio", "strength", "frequency", "strength_240", "frequency_240"], out)
    return 0


def trace(K):
    flint(700)
    from flint import acb
    out = []

    def f(a, w, t):
        b, _ = background(a, acb(0, w), K)
        return complex(weak(b, acb(0, t * w), K) / scale(K, (a * w) ** 2 / 2, acb(0, t * w)))
    def newton(a, w, t):
        for _ in range(25):
            h = 1e-7
            g, ga, gw = f(a, w, t), f(a + h, w, t), f(a, w + h, t)
            ga, gw = (ga - g) / h, (gw - g) / h
            d = np.linalg.solve([[ga.real, gw.real], [ga.imag, gw.imag]], [-g.real, -g.imag])
            d *= min(1, 0.02 / np.abs(d).max())
            a, w = a + d[0], w + d[1]
            if np.abs(d).max() < 1e-7:
                return a, w
        return None
    for m, (a0, w0) in enumerate(GUESS):
        for side in (-1, 1):
            a, w, t, step, back = a0, w0, 1.0, 0.02, None
            if side > 0:
                out.append((m, "1.00", f"{a:.6f}", f"{w:.6f}"))
            while abs(t - 1) < 0.4 - 1e-9 and step > 1e-3:  # the start is the line through the last two points
                x = (0, 0) if back is None else ((a - back[0]) / (t - back[2]), (w - back[1]) / (t - back[2]))
                u = t + side * step
                r = newton(a + x[0] * (u - t), w + x[1] * (u - t), u)
                if r is None or max(abs(r[0] - a) * 5, abs(r[1] - w)) > 0.5:
                    step /= 2
                    continue
                back, (a, w), t = (a, w, t), r, u
                if abs(t * 50 - round(t * 50)) < 1e-6:
                    out.append((m, f"{t:.2f}", f"{a:.6f}", f"{w:.6f}"))
            if step <= 1e-3:
                print(f"curve {m} lost at {t:.3f}", flush=True)
        print(f"{K} terms, curve {m}: {sum(q[0] == m for q in out)} points", flush=True)
    return {q[:2]: q[2:] for q in out}


# weak modes on a stored DSS solution


WEAK = {(1, 4.0): 0, (2, 3.53): 2, (2, 4.0): 2, (2, 6.0): 2, (3, 3.5): 4, (3, 4.0): 4, (3, 5.0): 4, (4, 4.0): 5}  # alike in every run; other states are not settled
FIELDS = ["solution", "D", "grid", "kept", "rank", "rate", "phase", "half_period", "joint"]


def table():
    bad, n = 0, MUT == "count"
    c = rows("css")
    bad += any(abs(float(q["growing"]) - int(q["index"]) - (q["place"] == "after") - n) > 1e-6 for q in c)
    print(f"CSS, D = infinity: solutions 0 to {max(int(q['index']) for q in c)}, {len(c)} counts")
    print("  speed of the passing rate over r:", " ".join(q["over_r"] for q in rows("speed") if q["over_r"]))
    c = rows("finite")
    bad += any(abs(float(q["growing"]) - int(q["index"]) - (q["place"] == "after") - n) > 1e-6 for q in c)
    print("CSS, finite D:", ", ".join(f"D {D} {sum(q['D'] == D for q in c)} counts" for D in sorted({q["D"] for q in c})))
    print("\n| complex field, solution | strength | frequency | weak modes | growing spherical modes |\n|---|---|---|---|---|")
    full = {q["index"]: q for q in rows("full")}
    for q in rows("toy"):
        bad += abs(float(q["growing"]) - 2 * int(q["index"]) - n) > 1e-6
        if q["place"] == "at":
            N = full.get(q["index"])
            bad += N is not None and abs(float(N["growing"]) - 4 * int(q["index"]) - 3) > 1e-6
            print(f"| {q['index']} | {q['strength']} | {q['frequency']} | {float(q['growing']):.0f} | {N and format(float(N['growing']), '.0f') or ''} |")
    print("\n| DSS solution | D | grids | growing weak modes | their rates |\n|---|---|---|---|---|")
    runs = {}
    for q in rows("weak"):
        h, r, p = (float(q[c]) for c in ("half_period", "rate", "phase"))
        runs.setdefault((int(q["solution"]), float(q["D"])), {}).setdefault((q["grid"], q["kept"]), []).append((r, 0 if abs(abs(p) - math.pi) < 1e-3 else abs(p) / h))
    for (k, D), v in sorted(runs.items()):
        up = [[e for e in E if e[0] > 1e-3] for E in v.values()]
        same = all(len(u) == len(up[0]) and max([abs(x[0] - y[0]) for x, y in zip(u, up[0])] + [0]) < 1e-3 for u in up)
        want = WEAK.get((k, round(D, 2)))
        bad += (len(up[0]) if same else None) != (want if want is None else want + n)
        pairs = []
        for r, i in up[0]:
            t = f"{r:.4f}" + (f" \u00b1 {i:.3f}i" if i > 1e-3 else "")
            if t not in pairs:
                pairs.append(t)
        print(f"| {k} | {D:.3g} | {', '.join(sorted({g for g, _ in v}))} | {len(up[0]) if same else 'not settled'} | {', '.join(pairs) if same else ''} |")
    name = KW.get("lines", path("lines"))
    with open(name, newline="") as f:
        c = list(csv.DictReader(f))
    print()
    ok = check_lines([(float(q["r"]), float(q["rate"]) * (1.01 if MUT == "steep" else 1)) for q in c], [float(q.get("error", "inf")) for q in c])
    bad += not verdict(ok, "the table of rates: zeros and slopes at the CSS solutions, the exact rate r - 1, and every row good to 1e-4")
    return 0 if verdict(not bad, "counts of all tables") else 1


def weak_state(file, k):
    """the flow of growth_low_d.py with tangents that do not act on the metric"""
    sys.argv = ["x"] + [a for a in ARGV if a.startswith("--") and not a.startswith("--mutate")]
    import growth_low_d as g

    class Weak(g.Flow):
        def rhs(f, Z):
            if Z.ndim == 1:
                return super().rhs(Z)
            n, p = f.n, f.p @ Z
            G = np.exp(f.lnG @ (p[:, 0] * p[:, 0]))
            q = f.avg @ G
            a = (q - f.X * q[-1]) / 2
            d = f.DX @ Z[:, 1:]
            m = a[f.shared] < 0
            d[f.shared[m]] = (f.DXi @ Z[:, 1:])[m]
            b = (n - 1) * G - n / 2 * q * (1.02 if MUT == "ray" else 1)
            return np.c_[super().rhs(Z[:, 0]), 2 * (p[:, 1:] * b[:, None] / n + a[:, None] * d) / q[-1]]
    name = KW.get("grid", "c")
    grid = g.GRIDS[name]
    o = getattr(g, "solution", g.Rays)(file)
    f, H = g.pieces(o.n, o.h, o, grid)
    Zs, mis, end = g.factors(f, H, o.h, grid)
    H, h = g.closing(f, H, o.h, Zs, end)(H, o.h, mis)
    for x in f:
        x.__class__ = Weak
    Zs, mis, end = g.factors(f, H, h, grid)
    joint = max(np.abs(v).max() for v in mis)
    out, bad = [], 0
    print(f"solution {k} D {o.D:g} grid {name} half period {float(h):.6f} joints {joint:.0e}")
    for keep in (int(v) for v in KW.get("keeps", str(grid[3])).split(",")):
        E = g.spectrum(f, Zs, h, keep, 14)
        flat = sorted(abs(r) for r, p in E)[:2]
        bad += flat[1] > 1e-3
        print(f"   {keep} coefficients: ", g.show(E, h), f"| growing {sum(r > 1e-3 for r, _ in E)}", flush=True)
        out += [(k, f"{o.D:.10g}", name, keep, i, f"{r:.6f}", f"{p:.6f}", f"{float(h):.8f}", f"{joint:.1e}") for i, (r, p) in enumerate(E, 1)]
    if "out" in KW and not MUT:
        with open(KW["out"], "w", newline="") as q:
            w = csv.writer(q, lineterminator="\n")
            w.writerow(FIELDS)
            w.writerows(out)
    return 0 if verdict(not bad, "the constant and the solution's own field come out with the rate 0") else 1


def collect(files):
    data = []
    for name in files:
        with open(name, newline="") as f:
            data += [[q[c] for c in FIELDS] for q in csv.DictReader(f)]
    data.sort(key=lambda q: (int(q[0]), float(q[1]), q[2], int(q[3]), int(q[4])))
    write("weak", FIELDS, data)
    print(len(data), "rows")
    return 0


if __name__ == "__main__":
    cmd = ARGS[0] if ARGS else ""
    if cmd == "weak":
        sys.exit(weak_state(ARGS[1], int(ARGS[2])))
    if cmd == "collect":
        sys.exit(collect(ARGS[1:]))
    sys.exit({"identity": identity, "lemma": lemma, "css": css, "speed": speed, "lines": lines, "finite": finite, "toy": toy, "full": full, "curves": curves, "table": lambda: table()}[cmd]())
