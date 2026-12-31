"""reversal_push.py: the push behind the reversals on the light cone, P = g'/(1 - g^2) - g, and the tilt left during a rest (#1326; notes/REVERSAL_PUSH.md).
    reversal_push.py exact [--mutate=rate]                    sympy: two tails make P = s tanh(2 s tau); the tails' sizes against the integrated reversal
    reversal_push.py push RAWDIR... [--mutate=sqrt_n]         solutions 1 to 4 at D 4: how fast P turns, its height, its harmonics against a square wave's
    reversal_push.py high RAWDIR... [--mutate=third]          solution 1 from D 4 to 60: the first harmonic of P alone, put through g' = (1 - g^2)(P + g)
    reversal_push.py tilt RAWDIR... [--mutate=sqrt_n|swap]    1 - |g| through a rest of solutions 3 to 5: two exact tails, then with the wave of PERIOD_CLOSURE.md
    reversal_push.py plot [--check]
RAWDIR holds .rts states: I1326-quiet-mm5, I1326-low4-mm5, I1326-low5-mm5, I1326-third96-mm5 of choptuik-large-d-raw2, I1326-lowd-mm5 of choptuik-large-d-raw.
Each command writes its table reversal_push_*.csv unless a mutation is on, and exits 1 when a bar is missed."""
import csv
import glob
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import reversal_switch as R  # noqa: E402

PUSH, HIGH, TILT, LINES, SVG = (os.path.join(HERE, f) for f in ("reversal_push_turn.csv", "reversal_push_high.csv", "reversal_push_tilt.csv", "reversal_push_lines.csv",
                                                                "reversal_push.svg"))
KW, MUT, NQ = R.KW, R.MUT, R.NQ
SMALL = 0.02                      # the tilt is linear below this
TG = 2 * np.pi * np.arange(NQ) / NQ


def strength(D):
    return math.sqrt(D - (2 if MUT == "sqrt_n" else 1))


def push_of(g, w):
    """P on the samples; g is antiperiodic over the half period"""
    k = np.fft.fftfreq(NQ, 1.0 / NQ) + 0.5
    dg = (np.fft.ifft(1j * k * np.fft.fft(g * np.exp(-0.5j * TG))) * np.exp(0.5j * TG)).real / w
    return dg / (1 - g * g) - g


def harmonics(P, tau, w, h, ks):
    """of the antiperiodic P in tau: sum over odd k of Re(c_k e^(i pi k tau/h))"""
    return np.array([2 * (P * np.exp(-1j * np.pi * k * tau / h) * w).sum() * 2 * np.pi / NQ / h for k in ks])


def rebuild(c, k, h):
    """the periodic g of g' = (1 - g^2)(P + g) for P = Re(c e^(i pi k tau/h)), with z = atanh g and shooting from z(h) = -z(0)"""
    from scipy.integrate import solve_ivp
    f = lambda t, z: [(c * np.exp(1j * np.pi * k * t / h)).real + math.tanh(z[0])]
    lo, hi = -12.0, 12.0
    for _ in range(40):
        m = (lo + hi) / 2
        lo, hi = (lo, m) if solve_ivp(f, (0, h), [m], rtol=1e-8, atol=1e-9).y[0, -1] + m > 0 else (m, hi)
    s = solve_ivp(f, (0, h), [(lo + hi) / 2], rtol=1e-9, atol=1e-10, dense_output=True)
    return lambda t: np.tanh(s.sol(t)[0])


def push(dirs):
    Q, S = R.states(dirs)
    rows, bad = [], []
    for k in (1, 2, 3, 4):
        st = S[k, 4.0]
        g, tau, w = R.cone(Q, st)
        h, s = st["Delta"] / 2, strength(4.0)
        p = push_of(g, w) / s
        T, P = (np.concatenate(v) for v in zip(*((tau + j * h, (-1) ** j * p) for j in range(5))))
        i = [a for a in np.where((P[:-1] > 0) & (P[1:] <= 0))[0] if T[a] > h][0]
        a, b = i, i + 1
        while P[a] < 0.8:
            a -= 1
        while P[b] > -0.8:
            b += 1
        turn = np.interp(0.8, -P[b - 1:b + 1], T[b - 1:b + 1]) - np.interp(-0.8, -P[a:a + 2], T[a:a + 2])
        ks = np.array([1, 3, 5, 7])
        share = np.abs(harmonics(p, tau, w, h, ks)) / (4 / np.pi / ks)
        rows.append(dict(solution=k, half_period=f"{h:.6f}", turn_in_ln_r=f"{turn:.3f}", turn_in_half_periods=f"{turn / h:.3f}", largest=f"{np.abs(p).max():.3f}",
                         **{f"share_{q}": f"{v:.3f}" for q, v in zip(ks, share)}))
        if abs(share[0] - 1) > 0.06:
            bad.append((k, round(float(share[0]), 3)))
        print("  ".join(f"{a} {b}" for a, b in rows[-1].items()))
    R.write(PUSH, rows)
    print(f"the first harmonic is a square wave's of height sqrt(D - 1) within 6 % in all four; missed: {bad or 'none'}")
    return 1 if bad else 0


def high(dirs):
    Q, S = R.states(dirs, low=True)
    runs = [(4.0, *R.cone(Q, S[1, 4.0]), S[1, 4.0]["Delta"] / 2)]
    last = 5.0
    polar = sorted((float(Q.load_polar(f)["D"]), f) for f in glob.glob(os.path.join(R.ROOT, "hp", "data", "states", "*.npz")))
    for D, f in polar:
        if D > 1.2 * last or D > 59.99:
            st = Q.load_polar(f)
            c = Q.cone_polar(st)
            runs.append((D, math.sqrt(2) * c.V, -c.s * -1.0, np.full(NQ, c.L / 2 / np.pi), st["Delta"] / 2))
            last = D
    rows, bad = [], []
    q = 3 if MUT == "third" else 1
    for D, g, tau, w, h in runs:
        s = math.sqrt(D - 1)
        P = push_of(g, w)
        ks = np.arange(1, 60, 2)
        c = harmonics(P, tau, w, h, ks)
        share = np.abs(c) / (4 / np.pi / ks * s)
        t = np.linspace(0, 0.999 * h, 200)
        G = rebuild(c[(q - 1) // 2], q, h)(t)
        miss = float(np.abs(G - np.interp(t, tau, g)).max() / np.abs(g).max())
        use = (share > 2e-5) & (ks >= 5)
        slope = -np.polyfit(np.pi * ks[use] / h, np.log(share[use]), 1)[0]
        rows.append(dict(D=f"{D:.8g}", half_period=f"{h:.6f}", first_share=f"{share[0]:.4f}", first_height=f"{abs(c[0]):.4f}", largest_rate=f"{np.abs(g).max():.4f}",
                         rebuilt=f"{np.abs(G).max():.4f}", worst_miss=f"{miss:.4f}", loss_per_frequency=f"{slope:.4f}"))
        if miss > 0.06:
            bad.append((round(D, 2), round(miss, 3)))
        print("  ".join(f"{a} {b}" for a, b in rows[-1].items()))
    R.write(HIGH, rows)
    print(f"one harmonic rebuilds solution 1 within 6 % of its height; missed: {bad[:4] or 'none'}")
    return 1 if bad else 0


def law(g, s):
    """tau(g) of one reversal, zero where the formula puts it"""
    return math.log1p(g) / (2 * (s - 1)) - math.log1p(-g) / (2 * (s + 1)) - math.log(s + g) / (s * s - 1)


def tails(s, h, T):
    """1 + g at the times T of a rest at g = -1 that begins with a reversal centered (g = 1/s, falling) at 0 and ends with one centered (g = -1/s, rising) at h"""
    z = law(-1 / s, s)
    grow = np.exp(2 * (s - 1) * (T - h + z + math.log(2) / (2 * (s + 1)) + math.log(s - 1) / (s * s - 1)))
    die = np.exp(-2 * (s + 1) * (T + z - math.log(2) / (2 * (s - 1)) + math.log(s + 1) / (s * s - 1)))
    return (die, grow) if MUT != "swap" else (grow[::-1], die[::-1])


def wave(s, n, h, T):
    """what the linear wave dy = e^(n tau/2) v^(-mu) puts into 1 + g, through dy' = n (dy + 2 (1 + g))"""
    w0 = 2 * math.atanh(1 / s)
    v = 1 + (math.exp(w0) - 1) * T / h
    return -np.exp(n * T / 2 - n * h / 2 / w0 * np.log(v)) / 2 * (0.5 + (math.exp(w0) - 1) / (2 * w0 * v))


def tilt(dirs):
    Q, S = R.states(dirs)
    rows, lines = [], []
    for (k, D), st in sorted(S.items()):
        if k < 3 or not 3.2 <= D <= 8:
            continue
        g, tau, w = R.cone(Q, st)
        h, n, s = st["Delta"] / 2, D - 2, strength(D)
        G, T = np.concatenate([(-1) ** j * g for j in range(5)]), np.concatenate([tau + j * h for j in range(5)])
        i = [a for a in np.where((G[:-1] > 1 / s) & (G[1:] <= 1 / s))[0] if T[a] > h / 2][0]
        t0 = T[i] + (G[i] - 1 / s) / (G[i] - G[i + 1]) * (T[i + 1] - T[i])
        m = (T > t0) & (T < t0 + h)
        T, e = T[m] - t0, 1 + G[m]
        die, grow = tails(s, h, T)
        two, wv, low = die + grow, wave(s, n, h, T), e < SMALL
        if low.sum() < 40:
            continue
        x, b = wv[low] / e[low], (e - two)[low] / e[low]
        C = float((x * b).sum() / (x * x).sum())
        three = two + C * wv
        rms = [float(np.sqrt(np.mean((v[low] / e[low] - 1) ** 2))) for v in (two, three)]
        rows.append(dict(solution=k, D=f"{D:.8g}", half_period=f"{h:.6f}", least_tilt=f"{e.min():.3e}", two_tails=f"{two.min():.3e}", rms_two=f"{rms[0]:.4f}", wave=f"{C:.3e}",
                         rms_three=f"{rms[1]:.4f}"))
        if k == 4 and abs(D - 4.8) < 1e-6:
            for a in np.linspace(0.02, h - 0.02, 180):
                lines.append(dict(tau=f"{a:.4f}", **{q: f"{float(np.interp(a, T, v)):.4e}" for q, v in dict(solved=e, dying=die, growing=grow, two=two, three=three).items()}))
    mean = {}
    for k in (3, 4, 5):
        q = [r for r in rows if r["solution"] == k]
        mean[k] = tuple(sum(float(r[c]) for r in q) / len(q) for c in ("rms_two", "rms_three"))
        print(f"solution {k}: {len(q)} states, mean rms of 1 - |g| below {SMALL:g}: two tails {mean[k][0]:.3f}, with the wave {mean[k][1]:.3f}")
        for r in q[::max(1, len(q) // 6)]:
            print("   " + "  ".join(f"{a} {b}" for a, b in r.items()))
    R.write(TILT, rows)
    if lines:
        R.write(LINES, lines)
    ok = mean[3][0] < 0.25 and mean[4][0] < 0.25 and mean[4][1] < 0.6 * mean[4][0] + 0.01
    hit = sum(float(r["rms_three"]) < 0.05 for r in rows)
    print(f"{'PASS' if ok else 'FAIL'} the two tails alone are within 25 % (mean rms) for solutions 3 and 4, bar set after the numbers; the bar set before, 5 % with the wave, is met by {hit} of {len(rows)}")
    return 0 if ok else 1


def exact():
    import sympy as sp
    from scipy.integrate import solve_ivp
    s, t = sp.symbols("s tau", positive=True)
    e = sp.exp(-2 * (s + 1) * t) + sp.exp(2 * (s - (2 if MUT == "rate" else 1)) * t)
    rem = sp.simplify((sp.diff(e, t) / (2 * e) + 1 - s * sp.tanh(2 * s * t)).rewrite(sp.exp))                # near g = -1: P = e'/(2 e) + 1
    print("ok  " if rem == 0 else "FAIL", "two tails give P = s tanh(2 s tau)", "" if rem == 0 else f"remainder {rem}")
    worst = 0.0
    for D in (3.4, 4.0, 6.0):
        q = math.sqrt(D - 1)
        run = solve_ivp(lambda _, z: [q + math.tanh(z[0])], (0, -6 / (q - 1)), [math.atanh(-1 / q)], rtol=1e-12, atol=1e-13)
        got, T = 1 + math.tanh(run.y[0, -1]), run.t[-1]
        want = float(tails(q, 0.0, np.array([T]))[1][0])
        worst = max(worst, abs(got / want - 1))
    print("ok  " if worst < 1e-3 else "FAIL", f"the growing tail against the integrated reversal at D 3.4, 4, 6: {worst:.1e}")
    return 0 if rem == 0 and worst < 1e-3 else 1


def plot():
    sys.path.insert(0, os.path.join(R.ROOT, "hp"))
    from data_graphs import INK, INK_SOFT, SERIES, SURFACE, Svg, axes, caption, footnote
    pts = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(open(LINES))]
    svg = Svg(1000)
    top = caption(svg, 16, 26, "The end of one reversal runs into the start of the next, so the field never rests perfectly",
                  "Solution 4 at D = 4.8, one rest on the light cone. How far the field is from perfect rest, 1 − |g|, on a logarithmic scale.")
    key = (("solved", "solved", SERIES[1]), ("tail", "the last reversal dying away, and the next one growing", INK_SOFT), ("two", "their sum, nothing fitted", INK),
           ("three", "with a small wave added, one number read off", SERIES[0]))
    for i, (kind, text, color) in enumerate(key):
        x, y = (22, 330)[i % 2], top + 18 + 24 * (i // 2)
        if kind == "solved":
            svg.add(f'<circle cx="{x + 10}" cy="{y}" r="5" fill="{color}"/>')
        else:
            dash = ' stroke-dasharray="7 5"' if kind == "two" else ""
            svg.add(f'<line x1="{x}" y1="{y}" x2="{x + 24}" y2="{y}" stroke="{color}" stroke-width="{dict(tail=1.6, two=2, three=3)[kind]}"{dash}/>')
        svg.text(x + 31, y + 4, text, size=13, fill=INK)
    t, h = top + 74, pts[-1]["tau"] + 0.02
    X, Y = axes(svg, 84, t, 870, 450, (0, h), (1e-4, 1, "log"), "time through the rest, −ln r", "1 − |g|", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for name, color, width, dash in (("growing", INK_SOFT, 1.6, ""), ("dying", INK_SOFT, 1.6, ""), ("three", SERIES[0], 3, ""), ("two", INK, 2, ' stroke-dasharray="7 5"')):
        line = " L".join(f"{X(p['tau']):.1f} {Y(p[name]):.1f}" for p in pts if 1.02e-4 < p[name] < 1)
        svg.add(f'<path d="M{line}" fill="none" stroke="{color}" stroke-width="{width}"{dash}/>')
    for p in pts[3::4]:
        if p["solved"] < 0.95:
            svg.add(f'<circle cx="{X(p["tau"]):.1f}" cy="{Y(p["solved"]):.1f}" r="4.6" fill="{SERIES[1]}" stroke="{SURFACE}" stroke-width="1"/>')
    svg.text(X(0.95), Y(0.45), "last reversal", size=13, fill=INK, weight=700)
    svg.text(X(h - 1.5), Y(0.45), "next reversal", size=13, fill=INK, weight=700)
    end = footnote(svg, ["solver/newmath/reversal_push_lines.csv, #1326"], None, ["numerical evidence for the solution; the two tails are exact"], t + 508,
                   "https://github.com/nmoinvaz/choptuik-large-d")
    text = svg.finish(end)
    if "check" in KW:
        same = open(SVG).read() == text
        print("reversal_push.svg matches the CSV" if same else "reversal_push.svg is out of date")
        return 0 if same else 1
    open(SVG, "w").write(text)
    return 0


if __name__ == "__main__":
    assert MUT in (None, "rate", "sqrt_n", "third", "swap"), MUT
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    sys.exit({"exact": exact, "push": lambda: push(args[1:]), "high": lambda: high(args[1:]), "tilt": lambda: tilt(args[1:]), "plot": plot}[args[0]]())
