#!/usr/bin/env python3
"""light_and_waves.py: the leading test wave of angular number l on solution 1 in the coordinates of the light-ring pictures (notes/LIGHT_MOVIE.md, #1335).

    light_and_waves.py wave STATE.rts SAMPLE.npz L --out=FILE.npz [--xmin=0.002] [--nt=384]

ring_waves.py solves the wave on the polar sample of the state (waves_higher.py sample).  Its complex eigenfunction is carried through half a period, and every slice of constant
polar time is taken back to the state's own coordinates (t, xi) by waves_higher.py's Slices, which also made the sample.  Written: P(xi, t), 2 pi periodic in t, with
    phi = Re[P(xi, t) exp(lambda T t / 2 pi - i l theta)],      T the half period in polar time,
that is a wave whose highs go around the center; a standing wave is the sum of this one and its mirror image, with the same growth.

    light_and_waves.py table FILE.npz ... [--l=32]     light_and_waves.csv (size and phase of phi on xi and t, growth taken out) and light_and_waves_rates.csv
    light_and_waves.py draw                            light_and_waves.svg, from the CSV files beside this script only
    light_and_waves.py --check [--mutate=shift|size]   the drawn outlines are those of the CSV, and the wave's own turns lie near the light's; exit 1 on a miss"""
import os
import sys

ARGV, sys.argv = sys.argv, sys.argv[:1]                    # the wave programs read sys.argv when imported
import numpy as np  # noqa: E402
from scipy.interpolate import CubicSpline  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import ring_waves as R  # noqa: E402
import waves_higher as H  # noqa: E402

KW = dict(a[2:].split("=", 1) for a in ARGV[1:] if a.startswith("--") and "=" in a)
ARGS = [a for a in ARGV[1:] if not a.startswith("--")]


def carry(g, v, nt):
    """the complex state v at nt equal times of a half period and at its end, by ring_waves.py's implicit step: (nt + 1, N)"""
    from scipy.linalg.lapack import dgbtrs
    g.nmap = nt * int(np.ceil(g.nmap / nt)); every = g.nmap // nt; g.bands(); N = g.N
    y = np.empty((6 * N, 2), order="F"); W, P = v[:N], v[N:]; out = [W.copy()]
    for f in range(3):
        for c, part in enumerate((np.real, np.imag)): y[2 * f::6, c], y[2 * f + 1::6, c] = part(W), part(P)
    for k in range(g.nmap):
        lu, piv = g.factor(k); y, info = dgbtrs(lu, g.kl, g.ku, y, piv, overwrite_b=1); assert info == 0
        for f in range(2): y[2 * f::6], y[2 * f + 1::6] = y[4::6], y[5::6]
        if (k + 1) % every == 0: out.append(y[4::6, 0] + 1j * y[4::6, 1])
    return np.array(out)


def cmd_wave():
    state, sample, l = ARGS[1], ARGS[2], int(ARGS[3]); nt = int(KW.get("nt", 384)); xmin = float(KW.get("xmin", 0.002)); bg = R.Bg(sample); dxi = min(0.02, 0.38 / l)
    out, g, Q = R.rates(bg, l, xmin, dxi, cfl=0.8, order=6, B=16, iters=60, tol=1e-5, diss=5.0, sig0=50.0, nkeep=4); lam = complex(out[0]["re"], out[0]["im"]); v = out[0]["vec"]
    V = carry(g, v, nt); mu = np.vdot(V[0], V[-1]) / np.vdot(V[0], V[0]); lam = np.log(mu) / g.T; close = np.abs(V[-1] - mu * V[0]).max() / np.abs(V[-1]).max()
    print(f"D {bg.n + 2:.6f} l {l}: rate {lam.real:+.6f} {lam.imag:+.6f}i, half period {g.T:.6f}, factor {abs(mu):.4f}, the state comes back within {close:.1e}")
    sl = H.Slices(state, nt); assert abs(sl.D2 - g.T) < 1e-6, (sl.D2, g.T)
    xi = np.linspace(0.02, 1.0, 197); t = 2 * np.pi * np.arange(96) / 96; P = np.zeros((len(xi), len(t)), complex); tau = g.T * np.arange(nt) / nt; sp = [CubicSpline(g.xi, V[j]) for j in range(nt)]
    for i, s in enumerate(xi):
        x, _ = sl.direct(float(s)); T = sl.s.sol(float(s))[:nt]; lx = np.log(np.minimum(x, 1.0)); w = np.array([sp[j](max(lx[j], g.xi[0])) * np.exp(l * min(lx[j] - g.xi[0], 0.0)) for j in range(nt)])
        w = w * np.exp(-lam * g.T * T / (2 * np.pi)); assert np.all(np.diff(T) > 0); k = np.arange(-8, nt + 8); P[i] = CubicSpline(T[k % nt] + 2 * np.pi * (k // nt), w[k % nt])(T[0] + (t - T[0]) % (2 * np.pi))
    np.savez(KW["out"], P=P, xi=xi, t=t, lam=lam, T=g.T, D=bg.n + 2, l=l, close=close, mu=mu)
    for s in (0.25, 0.3, 0.35, 0.4, 0.45, 0.6, 0.9):
        p = P[np.argmin(abs(xi - s))]; ph = np.unwrap(np.angle(np.append(p, p[0]) * np.exp(1j * lam.imag * g.T * np.append(t, 2 * np.pi) / 2 / np.pi))); print(f"  xi {s:.2f}: mean size {np.abs(p).mean() / np.abs(P).mean(1).max():.4f}, turns per half period {(ph[-1] - ph[0]) / 2 / np.pi / l:+.4f}")
    m = np.abs(P).mean(1); print(f"  largest at xi {xi[m.argmax()]:.3f}; half of it from {xi[m > m.max() / 2][0]:.3f} to {xi[m > m.max() / 2][-1]:.3f}")


CSV, RATES, SVG = "light_and_waves.csv", "light_and_waves_rates.csv", "light_and_waves.svg"
LEVELS = ((0.15, 0.30), (0.4, 0.45), (0.7, 0.75))          # part of the largest size, opacity
NT = 48


def cmd_table():
    import light_movie_pair as Pair
    out, rates = [], []
    for f in ARGS[1:]:
        z = np.load(f); P, xi, t, lam, T, l = z["P"], z["xi"], z["t"], complex(z["lam"]), float(z["T"]), int(z["l"]); p = P[np.abs(P).mean(1).argmax()]
        ph = np.unwrap(np.angle(np.append(p, p[0]) * np.exp(1j * lam.imag * T * np.append(t, 2 * np.pi) / 2 / np.pi)))
        if ph[-1] < ph[0]: P, lam, ph = P.conj(), lam.conjugate(), -ph
        big = np.abs(P).max(); m = np.abs(P).mean(1); half = xi[m > m.max() / 2]; D = float(z["D"])
        rates.append([f"{D:.6f}", l, f"{lam.real:.5f}", f"{T:.5f}", f"{np.exp(lam.real * T):.4f}", f"{(ph[-1] - ph[0]) / 2 / np.pi / l:.4f}", f"{xi[m.argmax()]:.3f}", f"{half[0]:.3f}", f"{half[-1]:.3f}", f"{float(z['close']):.1e}"])
        for j in range(0, len(t), len(t) // NT):
            for i in range(0, len(xi), 2): out.append([f"{D:.6f}", l, j * NT // len(t), f"{xi[i]:.3f}", f"{abs(P[i, j]) / big:.4f}", f"{(np.angle(P[i, j]) + lam.imag * T * t[j] / 2 / np.pi) % (2 * np.pi):.3f}"])
    Pair.M.write_csv(os.path.join(HERE, CSV), ["D", "l", "step", "xi", "size", "phase"], out)
    Pair.M.write_csv(os.path.join(HERE, RATES), ["D", "l", "rate", "half_period", "factor", "turns", "xi_largest", "xi_half_from", "xi_half_to", "return_miss"], rates); print(*[" ".join(map(str, r)) for r in rates], sep="\n")


def outline(xi, size, phase, c, l, R, cx, cy, radius):
    """the outline of one high above c of the largest size, as SVG path text; the highs sit at l theta = phase"""
    on = size >= c; d = ""; i = 0
    while i < len(xi):
        if not on[i]: i += 1; continue
        k = i
        while k + 1 < len(xi) and on[k + 1]: k += 1
        X, A, F = list(xi[i:k + 1]), list(size[i:k + 1]), list(np.unwrap(phase[i:k + 1]))
        for end, step in ((i, -1), (k, 1)):                    # the place where the size passes c, between two points
            o = end + step
            if 0 <= o < len(xi):
                s = (size[end] - c) / (size[end] - size[o]); f = F[0 if step < 0 else -1]; g = f + (phase[o] - f + np.pi) % (2 * np.pi) - np.pi; new = (xi[end] + s * (xi[o] - xi[end]), c, f + s * (g - f))
                for v, w in zip((X, A, F), new): v.insert(0, w) if step < 0 else v.append(w)
        w = np.arccos(np.minimum(1.0, c / np.array(A))); F = np.array(F); r = np.array([radius(x, R) for x in X]); th = np.concatenate([(F + w) / l, ((F - w) / l)[::-1]]); r = np.concatenate([r, r[::-1]])
        d += "M" + " ".join(f"{cx + a * np.cos(b):.1f},{cy - a * np.sin(b):.1f}" for a, b in zip(r, th)) + "Z"; i = k + 1
    return d or "M0,0Z"


def read():
    import csv
    waves = {}
    for r in csv.DictReader(open(os.path.join(HERE, CSV))): waves.setdefault((float(r["D"]), int(r["step"])), []).append([float(r[k]) for k in ("xi", "size", "phase")])
    return {k: np.array(v).T for k, v in waves.items()}, {float(r["D"]): r for r in csv.DictReader(open(os.path.join(HERE, RATES)))}


def cmd_draw():
    import light_movie_pair as Pair
    M, S, G = Pair.M, Pair.S, Pair.G; M.DUR = M.MOVE = 24.0; one = M.DUR / S.HALVES; waves, rates = read(); T, rings = Pair.table(), Pair.pair()
    HI, LO = G.SERIES[6], G.SERIES[2]; svg = G.Svg(1000, surface=G.SURFACE); l = int(next(iter(rates.values()))["l"]); R = 148; cy = 292; at = (170, 500, 830)
    svg.text(20, 32, "Light rings hold a wave, and the held wave grows", size=21, fill=G.INK, weight="bold")
    svg.text(20, 56, f"Choptuik's solution. Blue and orange dots: two light rays. Purple and green: the highs and lows of a wave with {l} of each around the center.", size=13.5, fill=G.INK)
    svg.text(20, 76, "Everything that moves is computed. The growth of the wave is taken out of the picture and written below it.", size=13)
    for (D, name), cx, head, what in zip(Pair.NAMES.items(), at, ("two light rings", "the two rings almost meet", "no ring"), ("it stays on the inner ring", "it spills over the rings", "it leaks out through the light cone")):
        Dw = min(rates, key=lambda d: abs(d - D)); q = rates[Dw]; factor = float(q["factor"]); ring = D in rings
        svg.text(cx, cy - R - 26, f"D = {D:.2f}: {head}", size=15, fill=G.INK, anchor="middle", weight="bold")
        svg.add(f'<circle cx="{cx}" cy="{cy}" r="{R}" fill="none" stroke="{G.INK}" stroke-width="2"/>'); ident = f"w{D:g}".replace(".", "_"); svg.text(cx, cy - R - 7, "light cone", size=11, anchor="middle")
        for n, (c, o) in enumerate(LEVELS):
            d = [outline(waves[Dw, j][0], waves[Dw, j][1], waves[Dw, j][2] - 2 * np.pi * l * float(q["turns"]) * j / NT, c, l, R, cx, cy, M.radius) for j in range(NT)]     # the mean turning is taken out and put on the group
            svg.add(f'<defs><path id="{ident}-{n}" d="{d[0]}" fill-opacity="{o}"><animate attributeName="d" calcMode="discrete" dur="{one:g}s" repeatCount="indefinite" values="{";".join(d)}"/></path></defs>')
        svg.add(f'<defs><g id="{ident}">' + "".join(f'<use href="#{ident}-{n}"/>' for n in range(len(LEVELS))) + "</g></defs>")
        svg.add("<g>" + "".join(f'<use href="#{ident}" fill="{color}" transform="rotate({360 * (k + off) / l:.4f} {cx} {cy})"/>' for color, off in ((HI, 0), (LO, 0.5)) for k in range(l)) + f'<animateTransform attributeName="transform" type="rotate" dur="{M.DUR:g}s" repeatCount="indefinite" from="0 {cx} {cy}" to="{-360 * float(q['turns']) * S.HALVES:.3f} {cx} {cy}"/></g>')
        svg.add(f'<circle cx="{cx}" cy="{cy}" r="2.5" fill="{G.INK_SOFT}"/>'); old = M.colors
        for w in Pair.COLOR if ring else ():
            svg.add(f'<circle cx="{cx}" cy="{cy}" r="{M.radius(T[D, w][:, 1].mean(), R):.1f}" fill="none" stroke="{Pair.COLOR[w]}" stroke-width="1.6" stroke-opacity="0.75"/>')
        for i, w in enumerate(Pair.COLOR):
            x, a, left = Pair.frames(T[D, w], ring); M.colors = lambda c=Pair.COLOR[w]: {"ray": c, "ring": c}; S.rays(svg, f"D{D:g}{w}", cx, cy, R, x[:, None], a[:, None], np.array([left]))
        M.colors = old; svg.parts = [v.replace('stroke-width="2.4" stroke-linecap="round" stroke-opacity="0.14"', 'stroke-width="5" stroke-linecap="round" stroke-opacity="0.35"').replace('stroke-width="2.4" stroke-linecap="round" stroke-opacity="0.22"', 'stroke-width="5" stroke-linecap="round" stroke-opacity="0.45"').replace('stroke-width="2.4" stroke-linecap="round" stroke-opacity="0.4"', 'stroke-width="5" stroke-linecap="round" stroke-opacity="0.8"') for v in svg.parts]; svg.parts = [v.replace('r="3.2" fill=', f'r="6" stroke="{G.INK}" stroke-width="1.6" fill=') for v in svg.parts]; say = "grows" if factor > 1 else "shrinks"
        svg.text(cx, cy + R + 28, f"the wave {say}: × {factor:.2f} per half period", size=15, fill=HI, anchor="middle", weight="bold")
        turns = "light goes around " + (f"{T[D, 'inner'][-1, 2]:.2f} and {T[D, 'outer'][-1, 2]:.2f} times, " if ring else ""); gone = f"both rays are gone after {T[D, 'inner'][-1, 0]:.1f} half periods"
        svg.text(cx, cy + R + 48, what, size=13, fill=G.INK, anchor="middle")
        svg.text(cx, cy + R + 67, turns + f"the wave {float(q['turns']):.2f}" if ring else gone, size=12, anchor="middle", tabular=True)
    top = G.caption(svg, 20, 562, "The wave sits where the rings are", "Distance from the center. Lines: the two rings. Purple bar: where the wave has more than half of its largest size, dot: where it is largest.")
    xm, ym = G.axes(svg, 74, top, 880, 230, (3.18, 3.56), (0.1, 0.9), "dimension D", "distance from the center", xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}"); meet = Pair.merge_point(); last = rings[max(rings)]; end = (last["inner"][0] + last["outer"][0]) / 2
    for D, q in rates.items():
        a, b, c = (float(q[k]) for k in ("xi_half_from", "xi_half_to", "xi_largest")); svg.add(f'<rect x="{xm(D) - 7:.1f}" y="{ym(b):.1f}" width="14" height="{ym(a) - ym(b):.1f}" rx="4" fill="{HI}" fill-opacity="0.55"/>')
        G.marker(svg, "circle", xm(D), ym(c), HI, f"D {D:g}: the wave is largest at {c:.3f}, above half from {a:.3f} to {b:.3f}")
    for name, c in Pair.COLOR.items():
        p = [(xm(d), ym(v[name][0])) for d, v in rings.items()]; svg.add(f'<polyline points="{" ".join(f"{a:.1f},{b:.1f}" for a, b in p + [(xm(meet), ym(end))])}" fill="none" stroke="{c}" stroke-width="2.4"/>')
        svg.text(xm(3.215), ym(rings[min(rings, key=lambda d: abs(d - 3.2))][name][0]) + (-12 if name == "outer" else 22), f"{name} ring", size=13, fill=c, weight="bold")
    svg.text(xm(meet) + 8, ym(0.2), f"the rings end at {meet:.3f}", size=13, fill=G.INK, anchor="middle")
    M.finish(svg, G.footnote(svg, ["light_and_waves.py, light_movie_pair.py"], "", [], top + 230 + 48, "https://github.com/nmoinvaz/choptuik-large-d"), SVG)


if __name__ == "__main__":
    {"wave": cmd_wave, "table": cmd_table, "draw": cmd_draw}.get(ARGS[0] if ARGS else "", lambda: sys.exit(__doc__))()
