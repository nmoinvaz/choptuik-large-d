#!/usr/bin/env python3
"""The center, the wall p^2/rho^2 and the end of a rest: what a decay through a wall explains and what not (notes/STORY_WALL.md, #1326).

Notation of rest_length.py: n = D - 2, s = sqrt(D-1), w0 = 2 arcoth s, h half the period, d = n h/2, m^2 = 2 - n/4, mu = p = d/w0, lam = mu + i nu, nu = pi/w0.
Plane X = sqrt(n) ln r, T with the light cone X = -T. U = T - X is constant along light from the center, V = T + X is 0 on the cone, rho^2 = -UV.

  python3 solver/newmath/story_wall.py write                  story_wall.csv
  python3 solver/newmath/story_wall.py check [--mutate=NAME]  the CSV against a new computation, and the bars; exit 1 when one is missed. Each NAME must exit 1:
       nowall   the index i nu in place of lam: no wall          rate    the growing part with s + 1 in place of s - 1
       mass     m^2 = 1 in place of 2 - n/4                      light   light from the center takes no time (equal time left at center and cone)

  python3 solver/newmath/story_wall.py plot [--check]         story_wall.svg, from the CSV

Names in the table, D and solution in front:
  ln_size         -2(s-1) h: size of the growing part at the last reversal, up to one constant per D, size_over_exp
  ln_wall_X, ln_spread_X   wave on the cone at the place X of the rest over the wave at the center along one light ray: by the wall, by the spreading (r_c/r)^(n/2)
  ln_wave_Q       the two together at the place 0.5 for the further modes lam = mu + i nu (2Q+1)
  J_core          ln|J_(-lam)(m rho)| at the center for the same ray;  ln_balance  ln of the right side of the relation in REST_LENGTH.md section 1
  wave_A_B        D 4: rms over the places A to B of the wave seen on the cone, both exact tails taken off;  steady_A_B  the steady core's own tail there
  light_X         D 4: share of the center's rest that has passed when the light leaves that reaches the cone at the place X;  light_from_0  where the light of its reversal arrives, light_closed
                  the same place from REST_WAVE.md section 2
  made_0, made_1  D 4: growing part over its end value when the light of the center's reversal reaches the cone, and one unit of ln r later
  settled_at, light_settled   D 4: last place before 0.7 where the growing part is off its end value by 25 %, and the share of the center's rest when that light left
  wall_at_L       D 4, solution 4, mid-rest: p^2/rho^2 at ln r = L inside the cone;  held_*  D 4: sizes at the center of fields held at the h of solution 2

Float64 and mpmath. Data: center_size.csv, rest_least.csv, solution_harmonics.csv, rest_held.csv."""
import csv
import math
import os
import sys

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "story_wall.csv")
argv, sys.argv = sys.argv, sys.argv[:1]
sys.path.insert(0, HERE)
import rest_length as rl  # noqa: E402
import rest_wave as rw  # noqa: E402
import reversal_chain as chain  # noqa: E402
sys.argv = argv
MUT = next((a[9:] for a in sys.argv if a.startswith("--mutate=")), "")
DS, PLACES, WINDOWS, S4 = (3.5, 4.0, 4.5, 5.0, 6.0, 7.0), (0.3, 0.5, 0.7), ((0.3, 0.5), (0.4, 0.6), (0.5, 0.7)), math.sqrt(3)
mp.mp.dps = 30


def read(name):
    return list(csv.DictReader(v for v in open(os.path.join(HERE, name)) if v[0] != "#"))


def states():
    """(D, solution): h and size A at the center"""
    S = {}
    for r in read("center_size.csv"):
        if r["D"] != "inf" and float(r["miss"] or 0) < 1e-5 and float(r["tail"] or 0) < 1e-7:
            S[float(r["D"]), int(r["solution"])] = float(r["h"]), float(r["A"])
    for r in read("rest_least.csv"):
        S.setdefault((float(r["D"]), int(r["solution"])), (float(r["half_period"]), float(r["half_period"]) * float(r["mean_rate"]) / 2))
    return {k: v for k, v in S.items() if k[0] in DS and k[1] >= 2}


class Plane:
    """one rest: the center on a straight line between its two reversals"""

    def __init__(self, D, h, A=None, b=None, q=0):
        self.n, self.w0 = D - 2, 2 * math.atanh(1 / math.sqrt(D - 1))
        self.m, self.d = math.sqrt(1.0 if MUT == "mass" else 2 - self.n / 4), self.n * h / 2
        self.mu, self.nu = self.d / self.w0, math.pi * (2 * q + 1) / self.w0
        self.b = chain.distance(A, 2 * h, D) if b is None else b
        self.lam = mp.mpc(0 if MUT == "nowall" else self.mu, self.nu)
        far = self.d + math.hypot(self.b, self.d)
        self.U = far * math.exp(-self.w0 / 2), far * math.exp(self.w0 / 2)

    def core(self, x):
        """V and rho of the center when the light leaves it that meets the cone at the place x"""
        U, V = 2 * self.d * (math.exp(-self.w0 / 2) + 2 * x / math.sqrt(self.n)), [-self.b**2 / u for u in self.U]
        V = V[0] + (U - self.U[0]) / (self.U[1] - self.U[0]) * (V[1] - V[0])
        return V, math.sqrt(-U * V)

    def through(self, x):
        V, rho = self.core(x)
        wall = abs(mp.power(self.m / 2, -self.lam) * mp.rgamma(1 - self.lam)) / abs(mp.power(rho, self.lam) * mp.besselj(-self.lam, self.m * rho))
        return float(mp.log(wall)), math.sqrt(self.n) * V / 4

    def at_core(self, x):
        return float(mp.log(abs(mp.besselj(-self.lam, self.m * self.core(x)[1]))))

    def wkb(self, inner):
        """integral of sqrt(mu^2/rho^2 - m^2) from `inner` to the wall's outer edge mu/m"""
        q = self.m * inner / self.mu
        return self.mu * (math.acosh(1 / q) - math.sqrt(1 - q * q))


def rays(k):
    """D 4, one rest on the cone, sampled on outgoing light rays: h, tau = -ln r from one reversal of the cone (g = -1/s), rising field f, |g|,
    and the share of the center's rest that has passed when the ray leaves it"""
    R = [r for r in read("solution_harmonics.csv") if r["solution"] == str(k)]
    h = float(R[0]["period"]) / 2
    C = {u: np.array([(int(r["n"]), float(r["cos_part"]), float(r["sin_part"])) for r in R if r["function"] == u]).T for u in ("center", "cone", "radius")}
    t = np.linspace(-h, 4 * h, 30001)

    def at(u, slope=False):
        j, a, b = C[u]
        x, w = np.outer(t, j * math.pi / h), j * math.pi / h
        return np.cos(x) @ (b * w) - np.sin(x) @ (a * w) if slope else np.cos(x) @ a + np.sin(x) @ b
    lnr = np.log(at("radius")) - t
    tau = t - np.mean(np.log(at("radius"))) if MUT == "light" else -lnr
    g = math.sqrt(2) * at("cone", True) / (at("radius", True) / at("radius") - 1)
    rate = at("center", True)
    turns = lambda y: [i for i in np.where(np.diff(np.sign(y)) != 0)[0]]
    a, b = [i for i in turns(g) if t[i] > h][:2]
    up = np.sign(g[(a + b) // 2])
    f = -up * math.sqrt(2) * at("cone")
    zero = float(np.interp(0, *(v[:: 1 if up * (g[a + 5] - g[a - 5]) > 0 else -1] for v in (up * g[a - 60:a + 60] + 1 / S4, tau[a - 60:a + 60]))))
    first = max(t[i] - (t[i + 1] - t[i]) * rate[i] / (rate[i + 1] - rate[i]) for i in turns(rate) if np.interp(t[i], t, tau) < zero + 0.75 * h)
    return h, tau - zero, f, np.abs(g), (t - first) / h, slice(a + 1, b + 1)


def cone_rows(k):
    """the wave seen on the cone, the steady core's tail there, travel times, and when the growing part is made"""
    h, tau, f, g, share, i = rays(k)
    field = (f[i] + h * S4 / 2 - h * math.exp(-math.atanh(1 / S4)) / math.sqrt(2)) + math.log(2) / 2          # the same time from the field, without the tails' shift of r
    keep = (field > 0.02) & (field < h - 0.02)
    t, e, arrive = field[keep], 1 - g[i][keep], tau[i][keep]
    last, following = rw.tail_g(S4, h, t)
    left, place, out = e - last - following, t / h, []
    for a, b in WINDOWS:
        j = (place > a) & (place < b)
        out.append((f"wave_{a:g}_{b:g}", math.sqrt(np.mean(left[j]**2))))
    c = rl.center(k)
    j = np.where((place > 0.25) & (place < 0.75))[0][::15]
    T, ff = math.sqrt(2) * (f[i][keep][j] + h * S4 / 2), f[i][keep][j]
    dy = rw.phi_tail(2.0, np.interp(ff, c["f"], c["F"]), -T / math.sqrt(2) - np.interp(ff, c["f"], c["L"]))
    steady = (np.gradient(dy, T / math.sqrt(2)) / 2 - dy) / 2
    for a, b in WINDOWS:
        q = (place[j] > a) & (place[j] < b)
        out.append((f"steady_{a:g}_{b:g}", math.sqrt(np.mean(steady[q]**2))))
    full = np.argsort(tau)
    begin = float(np.interp(0, share, tau))
    out += [("light_from_0", begin / h)] + [(f"light_{x:g}", float(np.interp(x * h, tau[full], share[full]))) for x in (0.5, 0.75, 1)]
    fade, grow = 2 * (S4 + 1), 2 * (S4 - 1)
    u = e - last
    part = (np.gradient(u, t) + fade * u) / (fade + grow) / following
    late = float(place[(place < 0.7) & (np.abs(part - 1) > 0.25)].max())
    return out + [(f"made_{q}", float(np.interp(begin + q, arrive, part))) for q in (0, 1)] + [("settled_at", late), ("light_settled", float(np.interp(late * h, tau[full], share[full])))]


def compute():
    S, rows = states(), []
    add = lambda D, k, name, v: rows.append((f"{D:g}", str(k), name, f"{v:.6g}"))
    for (D, k), (h, A) in sorted(S.items()):
        P, s = Plane(D, h, A), math.sqrt(D - 1)
        add(D, k, "h", h)
        add(D, k, "p", P.mu)
        add(D, k, "ln_size", -2 * (s + (1 if MUT == "rate" else -1)) * h)
        for x in PLACES:
            wall, spread = P.through(x)
            add(D, k, f"ln_wall_{x:g}", wall)
            add(D, k, f"ln_spread_{x:g}", spread)
        for q in (1, 2):
            add(D, k, f"ln_wave_{q}", sum(Plane(D, h, A, q=q).through(0.5)))
        add(D, k, "J_core", P.at_core(0.5))
        add(D, k, "ln_balance", math.log(abs(rl.target(D, h))))
    for D in DS:
        s = math.sqrt(D - 1)
        add(D, 0, "size_over_exp", math.exp(2 * (s - 1) * (math.log(2) / (2 * (s + 1)) + math.log((s - 1) / s) / (s * s - 1))))          # rest_parts.py, made
    for inner in (1, 0.1, 0.01, 0.001):
        add(4, 4, f"wkb_to_{inner:g}", Plane(4.0, *S[4.0, 4]).wkb(inner))
    for f in (1.6, 1.8, 2.0, 2.2, 2.4):
        a, b = (sum(Plane(4.0, h, b=h * math.sqrt(f * f - 1)).through(0.5)) for h in (20.0, 21.0))
        add(4, 0, f"fall_per_p_rate_{f:g}", (a - b) * 2 * math.atanh(1 / S4))
    for k in range(3, 7):
        for name, v in cone_rows(k):
            add(4, k, name, v)
        P = Plane(4.0, *S[4.0, k])
        add(4, k, "light_closed", (S4 - 1) / 4 * (math.hypot(1, P.b / P.d) - 1) + math.log(2) / (2 * S[4.0, k][0]))
    P = Plane(4.0, *S[4.0, 4])
    T = P.d * (math.exp(-P.w0 / 2) + 1 / math.sqrt(2))          # the cone at mid-rest
    for lnr in (0.25, 0.5, 1, 2, 3, 4):
        add(4, 4, f"wall_at_{lnr:g}", P.mu**2 / ((T + math.sqrt(2) * lnr)**2 - T * T))
    held = [float(r["A"]) for r in read("rest_held.csv") if abs(float(r["h"]) - S[4.0, 2][0]) < 1e-6]
    add(4, 2, "held_least_A", min(held))
    add(4, 2, "held_largest_A", max(held))
    return rows


def plot():
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "hp"))
    import data_graphs as G
    v = {(float(r["D"]), int(r["solution"]), r["name"]): float(r["value"]) for r in read("story_wall.csv")}
    size, wave, wall = G.SERIES[0], G.SERIES[2], G.SERIES[7]
    svg = G.Svg(760)
    top = G.caption(svg, 16, 26, "The small part that ends a rest is not simply what comes through the wall",
                    "Blue: this small part at the last reversal. Red: a wave weakened by the wall, calculated. Green: the wave seen on the light cone.") + 40
    x0, w, tall, x1, w1 = 84, 270, 290, 470, 200
    X, Y = lambda k: x0 + w * (k - 2.6) / 3.8, lambda q: top + tall * (-2.6 - math.log10(q)) / 5.4
    for e, name in ((-3, "1/1,000"), (-4, "1/10,000"), (-5, "1/100,000"), (-6, "1/million"), (-7, "1/10 million")):
        svg.line(x0, Y(10**e), x0 + w, Y(10**e), G.GRID, 1)
        svg.text(x0 - 6, Y(10**e) + 4, name, size=11, anchor="end")
    sets = ((size, lambda k: [v[4, 0, "size_over_exp"] * math.exp(v[4, k, "ln_size"])]), (wall, lambda k: [math.exp(v[4, k, "ln_wall_0.5"] + v[4, k, "ln_spread_0.5"])]),
            (wave, lambda k: [v[4, k, f"wave_{a:g}_{b:g}"] for a, b in WINDOWS]))
    for color, of in sets:
        mid = {k: math.exp(np.mean(np.log(of(k)))) for k in range(3, 7)}
        svg.add(f'<polyline fill="none" stroke="{color}" stroke-width="2" points="{" ".join(f"{X(k):.1f},{Y(q):.1f}" for k, q in mid.items())}"/>')
        for k, q in mid.items():
            svg.line(X(k), Y(min(of(k))), X(k), Y(max(of(k))), color, 4)
            svg.add(f'<circle cx="{X(k):.1f}" cy="{Y(q):.1f}" r="7" fill="{color}" stroke="{G.SURFACE}" stroke-width="1.5"/>')
    for k in range(3, 7):
        svg.text(X(k), top + tall + 20, str(k), size=13, anchor="middle")
    svg.text(x0, top - 12, "Four dimensions: sizes", size=14, fill=G.INK)
    svg.text(x0 + w / 2, top + tall + 42, "number of the solution", size=14, fill=G.INK, anchor="middle")
    U, W = lambda D: x1 + w1 * (D - 3.3) / 3.9, lambda q: top + tall * (1 - q / 24)
    for q in (0, 5, 10, 15, 20):
        svg.line(x1, W(q), x1 + w1, W(q), G.GRID, 1)
        svg.text(x1 - 8, W(q) + 4, str(q), size=12, anchor="end")
    last = {D: max(k for d, k, name in v if d == D and name == "h" and (D, k + 1, "h") in v) for D in DS}
    for color, names in ((size, ("ln_size",)), (wall, ("ln_wall_0.5", "ln_spread_0.5"))):
        fall = {D: math.exp(sum(v[D, k, a] - v[D, k + 1, a] for a in names)) for D, k in last.items()}
        svg.add(f'<polyline fill="none" stroke="{color}" stroke-width="2" points="{" ".join(f"{U(D):.1f},{W(q):.1f}" for D, q in fall.items())}"/>')
        for D, q in fall.items():
            svg.add(f'<circle cx="{U(D):.1f}" cy="{W(q):.1f}" r="7" fill="{color}" stroke="{G.SURFACE}" stroke-width="1.5"/>')
    for D in (4, 5, 6, 7):
        svg.text(U(D), top + tall + 20, str(D), size=13, anchor="middle")
    svg.text(x1, top - 12, "Times smaller in the next solution", size=14, fill=G.INK)
    svg.text(x1 + w1 / 2, top + tall + 42, "dimension D", size=14, fill=G.INK, anchor="middle")
    out = svg.finish(G.footnote(svg, ["story_wall.csv; notes/STORY_WALL.md"], None, ["green bars: range over three parts of the rest. Right: the two highest solutions of each D"], top + tall + 74))
    path = os.path.join(HERE, "story_wall.svg")
    if "--check" in sys.argv:
        same = open(path, encoding="utf-8").read() == out
        print(("PASS " if same else "FAIL ") + "the picture is that of the table")
        return 0 if same else 1
    open(path, "w", encoding="utf-8").write(out)
    return 0


def main():
    if "plot" in sys.argv:
        return plot()
    rows = compute()
    if "write" in sys.argv:
        with open(OUT, "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([("D", "solution", "name", "value")] + rows)
        print(f"{len(rows)} rows")
        return 0
    v = {(float(D), int(k), name): float(x) for D, k, name, x in rows}
    K = lambda D, k, x=0.5: v[D, k, f"ln_wall_{x:g}"] + v[D, k, f"ln_spread_{x:g}"]
    pairs = [(D, k) for D, k, name in v if name == "h" and (D, k + 1, "h") in v]
    off = {(D, k): (K(D, k) - K(D, k + 1)) / (v[D, k, "ln_size"] - v[D, k + 1, "ln_size"]) - 1 for D, k in pairs}
    print("   D  pair   sizes fall by   wall and spreading   off in ln   spreading alone   at the center ln|J|   balance")
    for D, k in pairs:
        a = lambda name: v[D, k, name] - v[D, k + 1, name]
        print(f"{D:5g}  {k}-{k + 1}   {math.exp(a('ln_size')):8.2f}       {math.exp(K(D, k) - K(D, k + 1)):8.2f} ({', '.join(f'{math.exp(K(D, k, x) - K(D, k + 1, x)):.1f}' for x in (0.3, 0.7))})"
              f"    {100 * off[D, k]:+5.0f} %      {math.exp(a('ln_spread_0.5')):6.2f}            {-a('J_core'):+.2f}              {-a('ln_balance'):+.2f}")
    print("wave through the wall, 1 at the center, over the size: " + "; ".join(f"D {D:g} " + ", ".join(f"{k}: {math.exp(K(D, k) - v[D, k, 'ln_size']) / v[D, 0, 'size_over_exp']:.3g}" for d, k, name in v if d == D and k and name == "h") for D in DS))
    fall = lambda name: [math.log(v[4, 3, f"{name}_{a:g}_{b:g}"] / v[4, 6, f"{name}_{a:g}_{b:g}"]) / 3 for a, b in WINDOWS]
    wave, steady, through = fall("wave"), fall("steady"), (K(4, 3) - K(4, 6)) / 3
    print("D 4, solutions 3 to 6, fall per solution: wave seen on the cone " + ", ".join(f"{math.exp(q):.1f}" for q in wave) + "; the steady core's own tail there " + ", ".join(f"{math.exp(q):.1f}" for q in steady)
          + f"; through the wall {math.exp(through):.1f}, with 3 and 5 times the turns " + ", ".join(f"{math.exp((v[4, 3, f'ln_wave_{q}'] - v[4, 6, f'ln_wave_{q}']) / 3):.1f}" for q in (1, 2)))
    for k in range(3, 7):
        print(f"solution {k}: light of the center's reversal reaches the cone at the place {v[4, k, 'light_from_0']:.3f}; growing part then {v[4, k, 'made_0']:.2f}, one unit later {v[4, k, 'made_1']:.2f}, within 25 % from the place {v[4, k, 'settled_at']:.2f} on, light that left at the share {v[4, k, 'light_settled']:.3f}"
              f"; light that arrives at 0.5, 0.75 and 1 left the center at the shares {v[4, k, 'light_0.5']:.3f}, {v[4, k, 'light_0.75']:.3f}, {v[4, k, 'light_1']:.3f}")
    f = [v[4, 0, f"fall_per_p_rate_{q:g}"] for q in (1.6, 1.8, 2.0, 2.2, 2.4)]
    print("fall of ln(wave) per unit of p at D 4 for the center's rate 1.6 to 2.4: " + ", ".join(f"{q:.2f}" for q in f) + f"; the sizes' {4 * (S4 - 1) * math.atanh(1 / S4):.2f}")
    print("wall at ln r = 0.25, 0.5, 1, 2, 3, 4 inside the cone, solution 4 at mid-rest: " + ", ".join(f"{v[4, 4, f'wall_at_{q:g}']:.2f}" for q in (0.25, 0.5, 1, 2, 3, 4)) + "; gravity 2, spreading 0.5")
    w = [v[4, 4, f"wkb_to_{q:g}"] for q in (1, 0.1, 0.01, 0.001)]
    print("wall's integral to rho = 1, 0.1, 0.01, 0.001: " + ", ".join(f"{q:.1f}" for q in w))
    stored = {(float(r["D"]), int(r["solution"]), r["name"]): float(r["value"]) for r in read("story_wall.csv")}
    mid = [math.exp(K(4, k) - K(4, k + 1)) for k in range(2, 6)]
    tests = [] if MUT else [("the CSV is a new computation's", stored.keys() == v.keys() and all(abs(v[q] - x) <= 2e-4 * abs(x) + 1e-9 for q, x in stored.items()))]
    tests += [
        ("1. the wall's integral does not settle toward the cone", w[3] - w[2] > 0.99 * (w[2] - w[1])),
        ("2. through the wall the wave falls by 15 to 28 per solution at D 4", all(15 < q < 28 for q in mid)),
        ("   against the sizes it is within 10 % in ln at D 4 and 4.5, and more than 35 % off for the highest pair at D 6 and 7",
         all(abs(q) < 0.1 for (D, _), q in off.items() if D in (4, 4.5)) and all(abs(off[max(q for q in off if q[0] == D)]) > 0.35 for D in (6, 7))),
        ("3. forecast FAILED as told: the wave seen on the cone falls more slowly than through the wall, by more than 0.35 in ln", through - max(wave) > 0.35),
        ("4. the fall per p depends on the center's rate by more than 30 %", max(f) / min(f) > 1.3),
        ("5. at the center ln|J| changes by less than 0.3 per solution at D 4, the balance by 1.8", all(abs(v[4, k, "J_core"] - v[4, k + 1, "J_core"]) < 0.3 and v[4, k, "ln_balance"] - v[4, k + 1, "ln_balance"] > 1.8 for k in range(2, 6))),
        ("   the growing part is within 25 % of its end value before light can come that left the center after 0.15 of its rest", all(v[4, k, "light_settled"] < 0.15 for k in range(3, 7))),
        ("   light of the center's reversal arrives within 0.01 of the closed form of REST_WAVE.md section 2", all(abs(v[4, k, "light_from_0"] - v[4, k, "light_closed"]) < 0.01 for k in range(3, 7))),
        ("6. light that leaves the center after 0.4 to 0.65 of its rest misses the next reversal of the cone", all(0.4 < v[4, k, "light_1"] < 0.65 for k in range(3, 7))),
    ]
    for text, ok in tests:
        print(("PASS " if ok else "FAIL ") + text)
    return 0 if all(ok for _, ok in tests) else 1


if __name__ == "__main__":
    assert MUT in ("", "nowall", "mass", "rate", "light"), MUT
    sys.exit(main())
