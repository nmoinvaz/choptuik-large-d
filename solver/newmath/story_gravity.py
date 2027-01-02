#!/usr/bin/env python3
"""story_gravity.py: what the reversals of the field on the past light cone say about gravity, the mass and the growing modes (notes/STORY_GRAVITY.md, #1326)

    story_gravity.py table                 story_gravity.csv from stored tables; no field equation is solved
    story_gravity.py plot                  story_gravity.svg from the table
    story_gravity.py check [--mutate=M]    the statements of the note against their bars; exit 1 on a miss.  M = mean, loss, phase, period, rest

g = sqrt2 dphi/dln r on the cone, C = 2m/r^(D-3), q2 = (D-3) C/(1-C), h half the period, n = D - 2, w0 = 2 arcoth sqrt(D-1).
Sources: cone_data.csv (g, polar program), cone_waves.csv (g, flow program and RT states), growth_flow.csv, midcount_rates.csv and low_count_rates.csv
(rates of the modes and the rate a at which light leaves the cone), cauchy_horizon.csv, center_size.csv, rest_least.csv, solutions_all_D.csv.
"""
import csv
import math
import os
import sys

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
ARGV, sys.argv = sys.argv, sys.argv[:1]
sys.path.insert(0, HERE)
import growth_low_d as gl  # noqa: E402

MUT = next((a[9:] for a in ARGV if a.startswith("--mutate=")), "")
OUT = os.path.join(HERE, "story_gravity.csv")
ROWS = []


def read(*path):
    return list(csv.DictReader(open(os.path.join(*path), newline="")))


def put(table, D, k, name, value):
    ROWS.append((table, f"{D:.10g}", k, name, f"{value:.8g}"))


def w0(D):
    return 2 * math.atanh(1 / math.sqrt(D - 1))


def waves():
    """(program, solution, D) -> (h, g2 on equal steps of ln r over half a period)"""
    out, raw = {}, {}
    for r in read(ROOT, "solver", "cauchy", "data", "cone_data.csv"):
        raw.setdefault((int(r["solution"]), float(r["D"]), int(r["M"]), float(r["Delta"]) / 2), []).append(float(r["m"]))
    for (k, D, points, h), m in sorted(raw.items()):                # of two sets at one D the one with more points stays
        assert len(m) == points, (k, D)
        out["polar", k, D] = h, 2 * np.array(m)**2
    raw = {}
    for r in read(HERE, "cone_waves.csv"):
        raw.setdefault((r["source"], int(r["solution"]), float(r["D"]), float(r["half_period"])), []).append(float(r["rate"]))
    for (source, k, D, h), v in raw.items():
        if source != "polar":
            out[source, k, D] = h, 2 * np.array(v)**2
    return {at: (h, fine(g2)) for at, (h, g2) in out.items()}


def fine(f, least=384):
    """f on a multiple of its points, by its Fourier series: g2 (1 - C)/C has more harmonics than g2, and some states have only 32 points"""
    N = len(f)
    M = N * math.ceil(least / N)
    F = np.fft.rfft(f)
    if N % 2 == 0:
        F[-1] /= 2
    return np.fft.irfft(np.r_[F, np.zeros(M // 2 + 1 - len(F))], M) * M / N if M > N else f


def gravity(D, h, g2):
    """C along the cone: the periodic solution of dC/dtau = C (D - 3 + g2) - g2, tau = -ln r, with Fourier derivatives"""
    N = len(g2)
    k = np.fft.fftfreq(N, 1 / N)
    k[N // 2] = 0
    d = np.fft.ifft(1j * k[:, None] * 2 * np.pi / h * np.fft.fft(np.eye(N), axis=0), axis=0).real
    return np.linalg.solve(d - np.diag(D - 3 + g2), -g2)


def leaving():
    """(solution, D) -> the rate a at which light leaves the cone, from the gravity of the state in the flow programs"""
    out, flow = {}, {}
    for r in read(HERE, "midcount_rates.csv"):
        out[int(r["solution"]), float(r["D"])] = float(r["cone"])
    for r in read(HERE, "low_count_rates.csv"):
        if r["kind"] == "cone":
            out[1, float(r["D"])] = float(r["rate"])
    for r in read(HERE, "growth_flow.csv"):
        if abs(float(r["phase"])) < 1e-3 and float(r["rate"]) > 0.05:
            flow.setdefault((int(r["solution"]), float(r["D"])), []).append(float(r["rate"]))
    for at, v in flow.items():
        out[at] = min(v)
    return out


def rates():
    """(solution, D) -> the growing rates, the slowest first; only lists of 2k - 1 rates, real parts where a pair is complex"""
    flow, out = {}, {}
    for r in read(HERE, "midcount_rates.csv"):
        if r["grid"] == "G1" and r["agreed"] == "1" and float(r["rate"]) > 0.05:
            out.setdefault((int(r["solution"]), float(r["D"])), []).append(float(r["rate"]))
    out = {(k, D): sorted(v) for (k, D), v in out.items() if len(v) == 2 * k - 1}
    for r in read(HERE, "growth_flow.csv"):
        if abs(float(r["phase"])) < 1e-3 and float(r["rate"]) > 0.05:
            flow.setdefault((int(r["solution"]), float(r["D"]), r["state"]), []).append(float(r["rate"]))
    for r in read(HERE, "flow_seven_modes.csv"):
        if abs(float(r["phase"])) < 1e-3 and float(r["rate"]) > 0.05:
            flow.setdefault((7, float(r["D"]), r["grid"]), []).append(float(r["rate"]))
    for (k, D, _), v in flow.items():
        v = sorted(v)[1:]
        if len(v) == 2 * k - 1:
            out[k, D] = v
    return out


def states():
    """(solution, D) -> (h, largest |sqrt2 phi| at the center), as in period_closure.py beyond"""
    S = {}
    for r in read(HERE, "center_size.csv"):
        if r["D"] != "inf" and float(r["miss"] or 0) < 1e-7 and float(r["tail"] or 0) < 1e-7:
            S[int(r["solution"]), float(r["D"])] = float(r["h"]), float(r["A"])
    for r in read(HERE, "rest_least.csv"):
        h = float(r["half_period"])
        S.setdefault((int(r["solution"]), float(r["D"])), (h, h * float(r["mean_rate"]) / 2))
    return S


def periods():
    return {(int(r["solution"]), float(r["D"])): float(r["Delta"]) for r in read(ROOT, "hp", "data", "solutions_all_D.csv")
            if r["best"] == "1" and r["grade"] == "solved" and r["D"] != "inf"}


def mean_table():
    a = leaving()
    for (source, k, D), (h, g2) in sorted(waves().items()):
        x = float(np.mean(g2)) * (1.001 if MUT == "mean" else 1)
        C = gravity(D, h, g2)
        flow = g2 * (1 - C) / C
        put(source, D, k, "half_period", h)
        put(source, D, k, "mean_g2", x)
        put(source, D, k, "mean_q2", float(np.mean((D - 3) * C / (1 - C))))
        put(source, D, k, "reversal_area_over_w0", (1 - x) * h / w0(D))
        put(source, D, k, "mean_C", float(np.mean(C)))
        put(source, D, k, "least_C", float(C.min()))
        put(source, D, k, "largest_C", float(C.max()))
        put(source, D, k, "mean_flow_over_D_minus_3", float(np.mean(flow)) / (D - 3) * (1.001 if MUT == "loss" else 1))
        put(source, D, k, "largest_flow_over_rest", float(flow.max()) / (D - 3))
        put(source, D, k, "flow_at_zero_of_g", float(flow.min()) / (D - 3))
    P = periods()
    for (k, D), v in sorted(a.items()):
        put("light", D, k, "one_less_leaving_rate", 1 - v)
        if (k, D) in P:
            put("light", D, k, "reversal_area_over_w0", v * P[k, D] / 2 / w0(D))
    for D in (3.1, 4, 5, 6, 10):
        n, s, T = D - 2, math.sqrt(D - 1), np.linspace(-1, 1, 200001)[1:-1]
        C, g = (1 + (n - 1) * T**2) / n**2, (1 + s * T) / (s + T)
        put("exact", D, 0, "largest_flow_over_rest", float((g**2 * (1 - C) / C).max()) / (n - 1))


def mass_table():
    P = periods()
    top = rates()
    for r in read(ROOT, "solver", "rt", "data", "rt_modes.csv"):
        if r["solution"] == "1" and r["kind"] == "physical" and float(r["D"]) < 3.9:
            top.setdefault((1, float(r["D"])), [float(r["lambda"])])
    for r in read(HERE, "midcount_rates.csv"):
        if r["solution"] == "1" and r["kind"] == "real" and float(r["rate"]) > 1:
            top[1, float(r["D"])] = [float(r["rate"])]
    for k, D in sorted(top):
        near = min((d for j, d in P if j == k), key=lambda d: abs(d - D))
        if abs(near - D) > 1e-6 * (D - 3):
            continue
        put("mass", D, k, "period", P[k, near])
        put("mass", D, k, "share_lost_per_period", -math.expm1(-(D - 3) * P[k, near]))
        put("mass", D, k, "log10_mass_ratio", (D - 3) * P[k, near] / math.log(10))
        put("mass", D, k, "log10_error_ratio", top[k, D][-1] * P[k, near] / math.log(10))
    cone = {(k, D): (float(np.mean(g2)), float(np.mean(gravity(D, h, g2)))) for (s, k, D), (h, g2) in waves().items() if s == "polar"}
    best = {}
    for r in read(ROOT, "solver", "cauchy", "data", "cauchy_horizon.csv"):
        at, x, y = (int(r["solution"]), float(r["D"])), float(r["two_p2"]), float(r["mean_g"])
        if at in cone and abs(x / y - 1) < 0.01:
            best[at] = y
    for (k, D), y in sorted(best.items()):
        c = y / (D - 3)
        put("horizon", D, k, "mean_g2_future_cone", y)
        put("horizon", D, k, "mass_left_at_fixed_r", c / (1 + c) / cone[k, D][1])


def wave(D, h, size):
    return gl.Wave(D, 2 * h, size)


def mode_table():
    R, S = rates(), states()
    for (k, D), lam in sorted(R.items()):
        at = min((d for j, d in S if j == k), key=lambda d: abs(d - D))
        put("modes", D, k, "count", len(lam))
        if abs(at - D) > 1e-9 or D > 9.9:                           # from D = 10 on m^2 = 2 - n/4 <= 0 and the wave has no phase
            continue
        h, size = S[k, D]
        o = wave(D, h, size)
        turn = float(gl.phase(-o.z, o.z))
        put("modes", D, k, "own_phase_half_turns", o.at0 / math.pi)
        put("modes", D, k, "p", o.mu)
        put("modes", D, k, "phase_at_turning_point", turn / math.pi)
        put("modes", D, k, "room_less_count", (o.at0 - (turn if MUT != "phase" else -math.pi * k / 3)) / math.pi - len(lam))
        limit = (D - 2) / 2 + o.w0 * o.z / h
        put("modes", D, k, "fastest", lam[-1])
        put("modes", D, k, "rate_at_turning_point", limit)
        put("modes", D, k, "airy", (limit - lam[-1]) * h / o.w0 / o.z**(1 / 3))
        put("modes", D, k, "gap_times_h_two_thirds", (limit - lam[-1]) * h**(2 / 3))
        put("modes", D, k, "slowest_times_h", lam[0] * h)
        put("modes", D, k, "slowest_lag_half_turns", o.turns(lam[0]))
        put("modes", D, k, "mean_step_half_turns", (o.turns(lam[-2]) - o.turns(lam[0])) / (len(lam) - 2) if k > 1 else math.nan)


def one_function(D, refs, tests, cut=0.0):
    """rates of `tests` from those of `refs`, as one function of (j + const)/(h - cut); the fastest mode of each is left out"""
    if MUT == "rest":
        cut += 3.94829 / 2                                          # half a period less its one exact reversal
    R, P = rates(), {**{k: v[0] for k, v in states().items()}, **{k: v / 2 for k, v in periods().items()}}
    def points(k):
        lam = R[k, D][:-1]
        return np.arange(1, len(lam) + 1), np.array(lam), (P[k, D] if MUT != "period" else 1.845 * 4) - cut
    def rate(v, k, j, L):
        x = (j + np.where(j % 2, v[0], v[1])) / L
        return x * (v[2] + v[3] * x + v[4] * x**2 + v[5] * x**3)
    def miss(v, ks):
        return np.concatenate([rate(v, k, *np.array(points(k), dtype=object)[[0, 2]]) / points(k)[1] - 1 for k in ks])
    fit = least_squares(miss, [0.7, 0.65, 2.3, 0, 0, 0], args=(refs,), x_scale=[1, 1, 1, 1, 1, 1], method="lm")
    return fit.x, miss(fit.x, refs), {k: miss(fit.x, [k]) for k in tests}


def period_table():
    for D, refs, tests in ((4, (4, 6), (2, 3, 5)), (5, (4, 6), (2, 5, 7)), (6, (3, 6), (2, 7)), (8, (2, 5), (4,)), (10, (2, 4), (3,))):
        v, own, out = one_function(D, refs, tests)
        put("period", D, "", "const_odd", v[0])
        put("period", D, "", "const_even", v[1])
        put("period", D, "", "fit_largest_miss", abs(own).max())
        for k, m in out.items():
            put("period", D, k, "largest_miss", abs(m).max())
        if D > 6 or MUT:
            continue
        scan = []
        for cut in np.arange(-1, 2.51, 0.25):
            _, own, out = one_function(D, refs, tests, cut)
            every = np.concatenate([own, *[m for k, m in out.items() if k > 2]])
            scan.append((math.sqrt(float(np.mean(every**2))), cut))
            put("cut", D, "", f"rms_at_{cut:g}", scan[-1][0])
        put("cut", D, "", "best", min(scan)[1])


def rest_table():
    """solutions whose count is known at a D where gravity no longer reaches its strength in a rest"""
    R = rates()
    for (source, k, D), (h, g2) in sorted(waves().items()):
        if source == "polar" and (k, D) in R:
            put("rest", D, k, "count", len(R[k, D]))
            put("rest", D, k, "largest_C_over_rest", float(gravity(D, h, g2).max()) * (D - 2))


def values():
    return {(t, float(D), k, name): float(v) for t, D, k, name, v in ROWS}


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text)
    return bool(ok)


def check():
    build()
    V, ok = values(), []
    pairs = [(v - V["light", D, k, "one_less_leaving_rate"], D, k) for (t, D, k, name), v in V.items()
             if t == "polar" and name == "mean_g2" and ("light", D, k, "one_less_leaving_rate") in V]
    ok.append(verdict(len(pairs) > 15 and max(abs(p[0]) for p in pairs) < 1e-5,
                      f"mean g2 of one program is one less the leaving rate of light of another: largest miss {max(abs(p[0]) for p in pairs):.1e} at {len(pairs)} states (bar 1e-5)"))
    off = {k: V["light", 4, k, "one_less_leaving_rate"] / (1 - w0(4) / V["flow", 4, k, "half_period"]) - 1 for k in range(1, 7)}
    ok.append(verdict(max(abs(off[k]) for k in range(2, 7)) < 0.01 and abs(off[1]) > 0.1,
                      "mean g2 = 1 - w0/h at D 4: " + " ".join(f"{100 * v:+.2f}%" for v in off.values()) + " for solutions 1 to 6 (bar 1 % from 2 on; 1 must miss by 10 %)"))
    worst = max(abs(v - 1) for (t, D, k, name), v in V.items() if name == "mean_flow_over_D_minus_3")
    ok.append(verdict(worst < 1e-6, f"the mass that crosses the cone in a period is what the period asks for: largest miss {worst:.1e} (bar 1e-6)"))
    burst = [V["flow", 4, k, "largest_flow_over_rest"] / V["exact", 4, 0, "largest_flow_over_rest"] - 1 for k in (4, 5, 6)]
    ok.append(verdict(max(map(abs, burst)) < 0.02, f"largest flow of mass at D 4 as in the exact reversal: largest miss {max(map(abs, burst)):.1e} for solutions 4 to 6 (bar 0.02)"))
    for D, ks, bar in ((4, (3, 4, 5, 6), 0.1), (5, (2, 4, 5, 6, 7), 0.15)):
        v = [V["modes", D, k, "room_less_count"] for k in ks]
        ok.append(verdict(max(v) - min(v) < bar, f"half turns of the solution's own wave less the number of modes, D {D}: spread {max(v) - min(v):.3f} (bar {bar})"))
    v = {(D, k): V["period", D, k, "largest_miss"] for D, k in ((4, 3), (4, 5), (5, 5), (5, 7), (6, 7))}
    ok.append(verdict(max(v.values()) < 0.03, f"rates of a solution from those of two others and the periods: largest miss {100 * max(v.values()):.1f} % (bar 3 %)"))
    none = {(D, k): V["rest", D, k, "count"] for (t, D, k, name), x in V.items() if name == "largest_C_over_rest" and x < 0.85 and k > 1}
    ok.append(verdict(len(none) >= 3 and all(v == 2 * k - 1 for (D, k), v in none.items()), f"2k - 1 modes where gravity stays below 0.85 of a rest: {sorted(none)}"))
    a, b = ([V["mass", D, 1, name] for (t, D, k, n), _ in V.items() if t == "mass" and k == 1 and n == name] for name in ("log10_mass_ratio", "log10_error_ratio"))
    ok.append(verdict(all(x < y for x, y in zip(a, a[1:])) and all(x > y for x, y in zip(b, b[1:])), f"solution 1, D 3.00001 to 10: the mass lost per period only rises with D, the growth of an error only falls ({len(a)} states)"))
    return 0 if all(ok) else 1


def plot():
    sys.path.insert(0, os.path.join(ROOT, "hp"))
    from data_graphs import INK, INK_SOFT, SERIES, SURFACE, Svg, axes, caption, footnote
    from solution_colors import ramp
    V = {(r["table"], float(r["D"]), int(r["solution"] or 0), r["name"]): float(r["value"]) for r in read(OUT)}
    color, R = ramp([1, 2, 3, 4, 5, 6]), rates()
    svg = Svg(1080)
    top = caption(svg, 16, 26, "Gravity and growth rates of a solution go with its period; how much mass leaves says nothing about how fast an error grows",
                  "Every dot is a computed state. Left and middle: one color per solution. Right: solution 1 alone, two colors for two quantities.")
    for i in range(1, 7):
        svg.add(f'<circle cx="{26 + 104 * (i - 1)}" cy="{top + 6}" r="6" fill="{color[i]}" stroke="{SURFACE}"/>')
        svg.text(38 + 104 * (i - 1), top + 10, f"solution {i}", size=12, fill=INK)
    t, H = top + 62, 330
    def dot(x, y, c, tip):
        svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="5.5" fill="{c}" stroke="{SURFACE}"><title>{tip}</title></circle>')
    def title(x, a, b):
        svg.text(x, t - 24, a, size=13, fill=INK, weight=700)
        svg.text(x, t - 8, b, size=11, fill=INK_SOFT)
    X, Y = axes(svg, 62, t, 280, H, (3, 20), (0, 1), "dimension D", "mean of g², 1 = a rest", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    title(62, "Gravity against a static solution", "mean of g² = mean of (D − 3) C/(1 − C)")
    for (table, D, k, name), v in V.items():
        if name in ("mean_g2", "one_less_leaving_rate") and 1 <= k <= 6 and D <= 20:
            dot(X(D), Y(v), color[k], f"solution {k}, D {D:g}: {v:.4f}")
    X, Y = axes(svg, 420, t, 280, H, (0, 1.2), (0, 3), "(number of the mode + 0.77 or 0.69) / (Δ/2)", "growth rate, per unit of ln r", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    title(420, "Growth rates at D = 4", "all but the fastest mode; the period places them")
    odd, even = V["period", 4, 0, "const_odd"], V["period", 4, 0, "const_even"]
    for k in range(2, 7):
        for j, v in enumerate(R[k, 4][:-1], 1):
            x = (j + (odd if j % 2 else even)) / V["flow", 4, k, "half_period"]
            dot(X(x), Y(v), color[k], f"solution {k}, mode {j}: {v:.4f}")
    X, Y = axes(svg, 780, t, 280, H, (3, 10), (0, 15), "dimension D", "powers of ten per period", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    title(780, "Solution 1: two separate things", "orange: growth of an error, blue: loss of mass")
    for (table, D, k, name), v in V.items():
        if table == "mass" and k == 1 and name.startswith("log10"):
            dot(X(D), Y(v), SERIES[0] if name == "log10_mass_ratio" else SERIES[1], f"D {D:g}: 10^{v:.3g}")
    end = footnote(svg, ["solver/newmath/story_gravity.csv, #1326"], None, None, t + H + 46, "https://github.com/nmoinvaz/choptuik-large-d")
    open(os.path.join(HERE, "story_gravity.svg"), "w").write(svg.finish(end))


def build():
    mean_table()
    mass_table()
    mode_table()
    period_table()
    rest_table()


if __name__ == "__main__":
    if "check" in ARGV:
        sys.exit(check())
    if "plot" in ARGV:
        plot()
    if "table" in ARGV:
        build()
        with open(OUT, "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["table", "D", "solution", "name", "value"])
            w.writerows(ROWS)
        print(f"{len(ROWS)} rows in story_gravity.csv")
