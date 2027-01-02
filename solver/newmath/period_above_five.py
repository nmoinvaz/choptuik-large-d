#!/usr/bin/env python3
"""Half periods h of the DSS solutions above five dimensions: the condition on the past light cone read at the center's reversal (notes/PERIOD_ABOVE_FIVE.md, #1326).

n = D - 2, s = sqrt(D-1), w = 2 arcoth s, m^2 = 2 - n/4, mu = n h/(2 w), lam_j = mu + i pi (2j+1)/w, A the largest sqrt2 |phi| at the center, F = 2A/h its mean rate. The center
reverses at the distance (n h/2) sqrt(F^2-1) and the rapidity artanh(1/F) + w/2 from the fixed point of the boost. There the weight is phi_j = e^(lam eta) J_(-lam)(m rho) times P_j,
the passages of the earlier reversals. K_j = T_j/(phi_j P_j r^(n/2)), T_j the tails of the later reversals: the amplitude that the center's reversal needs.

    python3 solver/newmath/period_above_five.py CMD      from the repository's root; exits 1 when a bar is missed

  check [--mutate=mass|passage|wave|slow|inside|limit]   the identities of sections 1 and 2, each with a planted mistake
  limit [--write]            the mean rate for long rests by D, and the rate at the start and at the end of such a rest
  amplitude [--write]        K_0 and K_1 at the solved solutions 3 to 7
  forecast [--write]         h and F of solutions 4 to 8 at D 6 and 7, trained on D 6.5 alone
  compare [--mutate=mass|passage] [--retrain]   the stored forecast against the solved h; a mutation uses the numbers trained with the right formula, unless --retrain
  wide [--write]             the same rule against every stored solution from number 3 on, D 5.3 to 8, and the peak of the closed step's miss near D 5.77. A minute
  spread                     how far the phase of K_0 moves from one solution to the next, against (k + 1/2)/(D - 2)
  plot [--check]             period_above_five.svg

Columns of the table: h and F calculated or, in `amplitude`, solved; low and high the bar of h, or in `limit` the rate at the end and at the start of a rest; size and turns those of K_0,
turns_1 the turns of K_1; step_miss (calculated less solved h) over 4w/n."""
import csv
import functools
import math
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
OPT = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
ARGS, MUT = [a for a in sys.argv[1:] if not a.startswith("--")], OPT.get("mutate", "")
CSV, PICTURE = (os.path.join(HERE, "period_above_five." + e) for e in ("csv", "svg"))
COLUMNS = "kind D solution h F low high size turns turns_1 step_miss note".split()
mp.mp.dps = 25


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text, flush=True)
    return bool(ok)


def geometry(D):
    n = mp.mpf(D) - 2
    s = mp.sqrt(n + 1)
    return n, s, 2 * mp.atanh(1 / s), mp.mpf(2) if MUT == "mass" else 2 - n / 4


def passes(k):
    """what e^(k chi) is multiplied by on its way through a reversal (CORE_FORMULAS.md, formula 10)"""
    test = mp.gamma(k) * mp.gamma(k + 1) / mp.gamma(k + mp.mpf(1) / 2)**2
    return test if MUT == "passage" else test * (k - 1.5) / (k + 1.5)


def product(M, m2, w, first):
    """the passages at the lines first, first + 1, ... of a wave with M = m e^q"""
    out = mp.mpc(1)
    for i in range(first, 90):
        k = (M * mp.exp(i * w) + m2 / M * mp.exp(-i * w)) / 2
        if abs(k) > 1e8:
            break
        out *= passes(k)
    return out


def amplitude(D, h, F, j=0):
    """K_j, and the rapidity of the weight at the reversal less that of the tail of the next one, over w"""
    n, s, w, m2 = geometry(D)
    h, F = mp.mpf(h), mp.mpf(F)
    d, lam = n * h / 2, n * h / 2 / w + 1j * mp.pi * (2 * j + 1) / w
    b, a = d * mp.sqrt(F * F - 1), mp.atanh(1 / F)
    weight = mp.hyp0f1(1 - lam, -m2 * b * b / 4) * mp.rgamma(1 - lam) * mp.exp(lam * (a + w / 2 - mp.log(b)) - n * h / 4 * (s * F + 1))
    if MUT == "tail":                                                           # one of the two waves in J_(-lam) only: J_(-lam) - cos(pi lam) J_lam
        weight -= mp.cospi(lam) * mp.hyp0f1(1 + lam, -m2 * b * b / 4) * mp.rgamma(1 + lam) * (m2 * b / 4)**lam * mp.exp(lam * (a + w / 2) - n * h / 4 * (s * F + 1))
    tail = (3 + s) / 2                                                          # m e^theta, tanh theta = s/3
    tails = 8 / abs(product(tail, m2, w, 1)) * mp.exp(-2 * d + lam * (w / 2 + mp.log(tail / 2)))
    wave = (lam + mp.sqrt(lam * lam - m2 * b * b)) / b * mp.exp(a)              # m e^q, q counted from the line of the reversal
    return tails / weight / product(wave, m2, w, 0), mp.log(wave / tail) / w


def turns(z):
    return float(mp.arg(z) / 2 / mp.pi)


@functools.lru_cache(None)
def solved():
    """{(D, solution): (h, mean rate)} from the stored courses of the center"""
    R = csv.DictReader(open(os.path.join(HERE, "center_course_table.csv"), encoding="utf-8"))
    return {(float(r["D"]), int(r["solution"])): (float(r["half_period"]), 2 * float(r["A"]) / float(r["half_period"])) for r in R if r["used"] == "1"}


# the forecast: size of K_0 and phase of K_1 from D 6.5

@functools.lru_cache(None)
def trained():
    """ln|K_0| = a + b ln mu through solutions 4 to 6 at D 6.5, and the phase of K_1 as u + v/k through the same"""
    global MUT
    import numpy as np
    planted, MUT = MUT, MUT if "retrain" in OPT else ""
    n, _, w, _ = geometry(6.5)
    X = [(k, *solved()[6.5, k]) for k in (4, 5, 6)]
    size = [float(mp.log(abs(amplitude(6.5, h, F)[0]))) for _, h, F in X]
    turn = [turns(amplitude(6.5, h, F, 1)[0]) % 1 for _, h, F in X]
    b, a = np.polyfit([float(mp.log(n * h / 2 / w)) for _, h, _ in X], size, 1)
    v, u = np.polyfit([1 / k for k, _, _ in X], turn, 1)
    MUT = planted
    return float(a), float(b), float(u), float(v)


def root(D, size, turn, h, F, j=1):
    """(h, F) with ln|K_0| = size(ln mu) and the phase of K_j at `turn`, by Newton's method"""
    n, _, w, _ = geometry(D)

    def off(h, F):
        t = turns(amplitude(D, h, F, j)[0]) - turn
        return float(mp.log(abs(amplitude(D, h, F)[0])) - size(mp.log(n * h / 2 / w))), t - round(t)
    x, e = [float(h), float(F)], 1e-5
    for _ in range(40):
        g, p, q = off(*x), off(x[0] + e, x[1]), off(x[0], x[1] + e)
        (A, C), (B, E) = ((p[i] - g[i]) / e for i in (0, 1)), ((q[i] - g[i]) / e for i in (0, 1))
        det = A * E - B * C
        dx = (B * g[1] - E * g[0]) / det, (C * g[0] - A * g[1]) / det
        f = min(1, 0.1 / max(abs(dx[0]), 1e-12), 0.03 / max(abs(dx[1]), 1e-12))
        x = [x[0] + f * dx[0], x[1] + f * dx[1]]
        if max(map(abs, dx)) < 1e-8:
            return x
    return [math.nan, math.nan]


def path(D, k, more=0.0, j=1, turn=None):
    """{D: (h, F)}, the root that belongs to solution k from D 6.5 on in steps of 0.05. more: added to ln|K_0|. Solution 3 starts from its place at D 6.4"""
    a, b, u, v = trained()
    h, F = solved()[6.5, min(k, 6)] if k > 3 else solved()[6.4, 3]
    h += max(k - 6, 0) * 4 * float(geometry(6.5)[2]) / 4.5
    N, out = max(1, round(abs(D - 6.5) / 0.05)), {}
    for i in range(N + 1):
        d = round(6.5 + (D - 6.5) * i / N, 6)
        h, F = out[d] = root(d, lambda x: a + more * i / N + b * x, u + v / k if turn is None else turn, h, F, j)  # noqa: B023
    return out


def followed(D, k, **kw):
    return path(D, k, **kw)[D]


def forecast():
    rows = []
    for D in (6.0, 7.0):
        step = 4 * float(geometry(D)[2]) / (D - 2)
        for k in (4, 5, 6, 7, 8):
            h, F = followed(D, k)
            turn = trained()[2] + trained()[3] / k
            far = [abs(followed(D, k, v)[0] - h) for v in (0.5, -0.5)], [abs(followed(D, k, turn=turn + v)[0] - h) for v in (0.04, -0.04)]
            bar = math.hypot(*map(max, far))
            only, _ = followed(D, k, j=0, turn=turns(amplitude(6.5, *solved()[6.5, 5])[0]))
            print(f"D {D:g}, solution {k}: h {h:.4f} +- {bar:.4f} ({bar / step:.3f} of a step), F {F:.4f}; with the first power alone h {only:.4f} +- {step / 4:.4f}", flush=True)
            rows += [dict(kind="forecast", D=f"{D:g}", solution=k, h=f"{h:.5f}", F=f"{F:.5f}", low=f"{h - bar:.5f}", high=f"{h + bar:.5f}", note="size of K_0 and phase of K_1 from D 6.5"),
                     dict(kind="first power", D=f"{D:g}", solution=k, h=f"{only:.5f}", F="", low=f"{only - step / 4:.5f}", high=f"{only + step / 4:.5f}", note="K_0 from D 6.5")]
    save(("forecast", "first power"), rows)
    return True


def compare():
    import numpy as np
    S, inside, worst, rms = solved(), 0, 0, {"forecast": [], "first power": []}
    for r in csv.DictReader(open(CSV, encoding="utf-8")):
        D, k = float(r["D"]) if r["D"] else 0, int(r["solution"] or 0)
        if r["kind"] not in rms or (D, k) not in S:
            continue
        h, one = S[D, k][0], 4 * float(geometry(D)[2]) / (D - 2)
        got = float(r["h"])
        if MUT and r["kind"] == "forecast":
            got = followed(D, k)[0]
        v = (got - h) / one
        rms[r["kind"]].append(v)
        if r["kind"] == "forecast":
            inside, worst = inside + (float(r["low"]) <= h <= float(r["high"])), max(worst, abs(v)) if v == v else math.inf
            print(f"D {D:g}, solution {k}: {got:.4f}, solved {h:.4f}, {100 * (got / h - 1):+.2f} %, {v:+.3f} of a step")
    a, b = (float(np.sqrt(np.mean(np.square(v)))) for v in rms.values())
    print(f"rms {a:.3f} of a step; the first power alone {b:.3f}; stored bars hold {inside} of {len(rms['forecast'])}" if not MUT else f"rms {a:.3f} of a step")
    return verdict(worst < 0.1, f"the largest miss {worst:.3f} of a step (bar 0.1; chance 0.25)")


def closed_step(D):
    """PERIOD_FROM_ENDS.md section 1"""
    n = D - 2
    w = 2 * math.atanh(1 / math.sqrt(n + 1))
    return 4 * w / n if n >= 64 / 17 else 2 * math.pi / (math.sqrt(n * (64 - 17 * n)) / 4 + n / 2 / w * math.acos(-math.sqrt(n * (n + 1)) / (8 - n)))


def wide():
    import numpy as np
    S, rows, W, bad = solved(), [], {}, 0
    for k in range(3, 8):
        W[k] = {**path(5.3, k), **path(8.0, k)}
        x = sorted(W[k])
        got = [(D, (float(np.interp(D, x, [W[k][d][0] for d in x])) - h) * (D - 2) / 4 / float(geometry(D)[2]), F) for (D, q), (h, F) in sorted(S.items()) if q == k and 5.29 < D < 8.001]
        rows += [dict(kind="wide", D=f"{D:g}", solution=k, step_miss=f"{v:.4f}", note="forecast rule, by lines between steps of 0.05 in D") for D, v, _ in got]
        for lo, hi in ((5.3, 5.8), (5.8, 7.001), (7.001, 8.001)):
            q = [v for D, v, _ in got if lo <= D < hi]
            if q:
                print(f"solution {k}, D {lo:g} to {hi:.3g}: {len(q)} points, miss {min(q):+.3f} to {max(q):+.3f} of a step, rms {math.sqrt(np.mean(np.square(q))):.3f}")
                bad = max(bad, max(map(abs, q)) if k > 3 and lo == 5.8 else 0)
    for k in (3, 4, 5):
        x = [d for d in sorted(W[k]) if d < 6.26]
        m = np.array([100 * (closed_step(d) / (W[k + 1][d][0] - W[k][d][0]) - 1) for d in x])
        over = m - np.interp(x, [x[0], x[-1]], [m[0], m[-1]])
        print(f"step {k} to {k + 1}: the closed step's miss against this rule peaks {over.max():.2f} % above a line from D 5.3 to 6.25, at D {x[int(over.argmax())]:g}")
    save(("wide",), rows)
    return verdict(bad < 0.1, f"solutions 4 to 7, D 5.8 to 7: the largest miss {bad:.3f} of a step (bar 0.1)")


def spread():
    S, near, far = solved(), [], []
    for D, k in sorted(S):
        if (D, k + 1) in S and 5.8 <= D <= 20 and k > 2:
            a, b = (turns(amplitude(D, *S[D, i])[0]) for i in (k, k + 1))
            d, x, miss = b - a - round(b - a), (k + 0.5) / (D - 2), 4 * float(geometry(D)[2]) / (D - 2) / (S[D, k + 1][0] - S[D, k][0]) - 1
            near += [abs(d)] if x > 0.55 else []
            far += [abs(d)] if 0.35 < x < 0.45 else []
            if D in (6, 7, 8, 10, 12, 16, 20):
                print(f"D {D:g}, {k} to {k + 1}: (k + 1/2)/(D - 2) {x:.2f}, the phase of K_0 moves by {d:+.3f} of a turn; 4w/n is {100 * miss:+.1f} % off the step")
    return verdict(max(near) < 0.03 and min(far) > 0.07, f"above 0.55 it moves by at most {max(near):.3f} ({len(near)} pairs), from 0.35 to 0.45 by at least {min(far):.3f} ({len(far)} pairs)")


# long rests: the sizes at the reversal agree

def excess(D, F):
    """ln of the weight times r^(n/2) at the center's reversal over the tails, divided by mu, for long rests: the part that grows with h"""
    n, s, w, m2 = geometry(D)
    r = mp.sqrt(1 - m2 * w * w * (F * F - 1))
    return mp.re(mp.log(2 * (1 + r) / ((3 + s) * w * (F - 1))) - r + w / 2 * ((2 if MUT == "limit" else 3) - s * F))


def mean_rate(D):
    """F for which it vanishes"""
    lo, hi = mp.mpf("1.0001"), mp.mpf(5)
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if excess(D, mid) > 0 else (lo, mid)
    return lo


def limit_rest(D, steps=200):
    """the course of the center in a long rest: on it the weight times r^(n/2) keeps the size of the tails. [(share, rate)] and the mean rate; lengths over (n h/2), so mu = 1/w. D < 10"""
    n, s, w, m2 = geometry(D)
    m, end = mp.sqrt(m2), 1 / mp.sqrt(n)
    level, F = -2 + (mp.log((3 + s) / 2 / m) + w / 2) / w, mean_rate(D)
    q0 = mp.atanh(1 / F) - w / 2 + mp.acosh(1 / (m * w * mp.sqrt(F * F - 1)))
    out = []
    for i in range(steps + 1):
        q = q0 + w * i / steps
        # the ray of rapidity q touches rho = mu/m: R cosh q - T sinh q = 1/(m w); and q/w + m (T cosh q - R sinh q) - sqrt(n) R/2 = level. R = -X
        T, R = mp.lu_solve(mp.matrix([[-mp.sinh(q), mp.cosh(q)], [m * mp.cosh(q), -m * mp.sinh(q) - mp.sqrt(n) / 2]]), mp.matrix([1 / (m * w), level - q / w]))
        out.append((R * end, T * end, (mp.sqrt(n) / 2 + m * mp.sinh(q)) / (m * mp.cosh(q))))
    span = out[-1][0] - out[0][0]
    on = T * mp.cosh(w / 2) - R * mp.sinh(w / 2) - 1                                   # the line of the next reversal
    return [(float((a - out[0][0]) / span), float(f)) for a, _, f in out], float((out[-1][1] - out[0][1]) / span), float(on)


def limit():
    rows = []
    for D in (5.7, 5.8, 6, 6.5, 7, 7.5, 8, 9, 9.9, 12, 16, 20, 50, 100, 1000, 1e6):
        F, low, high = mean_rate(D), "", ""
        if D < 10:
            c, _, _ = limit_rest(D)
            low, high = f"{c[-1][1]:.5f}", f"{c[0][1]:.5f}"
        print(f"D {D:g}: mean rate {float(F):.5f}, 3/s {float(3 / geometry(D)[1]):.5f}" + (f", from {high} at the start to {low} at the end of a rest" if low else ""))
        rows.append(dict(kind="limit", D=f"{D:g}", F=f"{float(F):.5f}", low=low, high=high, note="long rests, by hand"))
    save(("limit",), rows)
    return True


def table():
    rows = []
    for (D, k), (h, F) in sorted(solved().items()):
        if 3 <= k <= 7 and 3.99 < D <= 20 and abs(D * 20 - round(D * 20)) < 1e-6:
            a, b = (amplitude(D, h, F, j)[0] for j in (0, 1))
            rows.append(dict(kind="amplitude", D=f"{D:g}", solution=k, h=f"{h:.6f}", F=f"{F:.5f}", size=f"{float(abs(a)):.4g}", turns=f"{turns(a):.4f}", turns_1=f"{turns(b):.4f}", note="at the solved h and F"))
            if D in (4, 5, 6, 6.5, 7, 8, 9):
                print(f"D {D:g}, solution {k}: K_0 {float(abs(a)):.3g} at {turns(a):+.3f}, K_1 at {turns(b) % 1:.3f}")
    save(("amplitude",), rows)
    return True


def check():
    import core_formulas as cf
    k = 2.2 + 0.3j
    ok = verdict(abs(complex(passes(mp.mpc(k))) / cf.integrated(k)[0] - 1) < 1e-7, "what passes a reversal: the closed form against the wave equation integrated past it")
    k = mp.mpf("2.3")
    ok &= verdict(abs(passes(-k) * passes(k) * mp.tan(mp.pi * k)**2 + 1) < 1e-15, "T(-k) T(k) = -cot^2(pi k): for a real wave the product has a limit in T(k) and none in 1/T(-k)")
    # one plane wave against v^-lam along a ray, cone to infinity
    lam, far = mp.mpc("-0.7", 2), []
    for q, eta, wanted in ((mp.mpf("0.4"), 1.5, 0), (mp.mpc("0.4", "-0.6"), -1.2, 2)):
        sign = -1 if wanted == 0 and MUT != "wave" else 1                             # the real wave is the one that fades with time: q = 0.4 -+ i pi
        e = mp.mpf(eta) if sign < 0 else mp.mpf(-1.2)
        v = mp.quad(lambda r: (lam - sign * r * mp.cosh(e - q)) * mp.exp(lam * e + sign * r * mp.sinh(e - q)) * mp.besselj(-lam, r) / r, [0, 1, 4, 10, 30, 80])  # noqa: B023
        far.append(abs(v + wanted * mp.exp(lam * q)))
    ok &= verdict(max(far) < 1e-8, f"the flux of a wave with a real exponent vanishes on rays above its own, where an oscillating one leaves -2 e^(lam q); within {float(max(far)):.0e}")
    # two real tails, D 7, F 1.4
    n, F = 5.0, 1.4
    R = math.sqrt((n * F * F)**2 - 8 * n * F * F * (F * F - 1))
    g = [(-n * F * F + v * R) / 2 / (F * F - 1) for v in (1, -1)]
    q = [math.log(-(math.sqrt(n) / 2 + v * (1 + 1 / F) / math.sqrt(n)) / math.sqrt(2 - n / 4)) for v in g]
    slow, fast = (F * (math.sinh(v) + math.sinh(q[1])) - math.cosh(v) - math.cosh(q[1]) for v in (q if MUT != "slow" else q[::-1]))
    ok &= verdict(abs(slow) < 1e-12 and abs(fast) > 1, f"where the weight keeps step with the fast tail, r^{g[1]:.2f}, the slow one, r^{g[0]:.2f}, leaves no flux ({slow:.0e} against {fast:.2f})")
    # the weight times r^(n/2) along a rest of constant rate
    D, F = (4.0, 1.9) if MUT == "inside" else (7.0, 1.4)
    n, s, w, m2 = map(float, geometry(D))

    def along(u):
        x, e = math.sqrt(m2 * (F * F - 1) * (s * s - u * u)) * w / math.sqrt(n), math.atanh(u / s)
        return e - w / 2 * u + (math.acosh(1 / x) - math.sqrt(1 - x * x) if x < 1 else 0)
    bend = [along(u + 0.05) + along(u - 0.05) - 2 * along(u) for u in (-0.9, -0.5, 0, 0.5, 0.9)]
    ok &= verdict(min(bend) > 0, "inside the wall the weight is convex along the rest: its stationary point is the least value, and the two ends, the reversal, are the largest")
    size = [float(mp.log(abs(amplitude(7, h, mean_rate(7))[0])) * geometry(7)[2] / 2.5 / h) for h in (100, 400)]
    ok &= verdict(abs(size[1]) < 0.02 and abs(size[1]) < abs(size[0]), f"at the mean rate for long rests ln|K_0|/mu falls to 0: {size[0]:+.4f} at h 100, {size[1]:+.4f} at h 400 (D 7)")
    c, mean, on = limit_rest(7)
    ok &= verdict(abs(mean - float(mean_rate(7))) < 1e-8 and abs(on) < 1e-8, f"the course for long rests at D 7 ends on the line of the next reversal and has the mean rate {mean:.5f}; its rate falls from {c[0][1]:.3f} to {c[-1][1]:.3f}")
    top, both = float(mean_rate(1e8)), 1.1996786402577
    return verdict(abs(top - both) < 1e-4, f"at D = infinity it is {top:.5f}, the root of F = coth F (1.19968)") and ok


def save(kinds, rows):
    if "write" not in OPT or MUT:
        return
    old = [r for r in csv.DictReader(open(CSV, encoding="utf-8")) if r["kind"] not in kinds] if os.path.exists(CSV) else []
    with open(CSV, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, COLUMNS, lineterminator="\n")
        w.writeheader()
        w.writerows(old + rows)


if __name__ == "__main__":
    sys.path.insert(0, HERE)
    todo = {"check": check, "limit": limit, "amplitude": table, "forecast": forecast, "compare": compare, "wide": wide, "spread": spread}.get(ARGS[0] if len(ARGS) == 1 else "")
    sys.argv = sys.argv[:1]
    sys.exit(__doc__ if not todo else 0 if todo() else 1)
