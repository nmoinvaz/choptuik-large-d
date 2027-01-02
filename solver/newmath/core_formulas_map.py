#!/usr/bin/env python3
"""The map of the formulas of notes/CORE_FORMULAS.md: one box per formula, an arrow from parent to child, a color for the status (#1326).

    python3 solver/newmath/core_formulas_map.py [--check] [--plain=FILE]    from the repository's root

Writes core_formulas.svg beside this file. --check compares and exits 1 when they differ. --plain=FILE writes the same picture with the words flip, wait and echo."""
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "hp"))
import data_graphs as G  # noqa: E402

PICTURE = os.path.join(HERE, "core_formulas.svg")
OPT = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
EXACT, HAND, SEEN, GAP = "#1baf7a", "#2a78d6", "#eda100", "#e34948"
PLAIN = (("REVERSAL", "FLIP"), ("Reversal", "Flip"), ("reversal", "flip"), ("THE REST", "THE WAIT"), ("Rest", "Wait"), ("a rest", "a wait"), ("each rest", "each wait"), ("rests", "waits"), ("half a period", "half an echo"), ("half periods", "half echoes"), ("half periods", "half echoes"))

# name, column, columns wide, row, color, number and title, formula, sentence (one or two lines)
BOXES = [
    ("one", 0, 2, 0, EXACT, "1  One equation for the whole collapse (Navarro 1998)", "E(ln r, σ),  E = −ln |∇r|²,  σ = √2 φ", ("Round gravity with a field is one function: how strong gravity is at each size r and field φ.", "On every light ray  dE/d ln r = g² − y.")),
    ("echo", 2, 1, 0, EXACT, "2  It repeats", "E(ln r − h, −σ) = E(ln r, σ)", ("After half a period h all is back:", "smaller, and with the field reversed.")),
    ("speed", 0, 3, 1, EXACT, "3  One shape that moves, at different speeds c", "E = E(ln r + c σ)", ("Reversal and center obey the same ordinary equation. Only the speed differs:  c = √(D − 1) in a reversal,  c = 1/F at a center whose field runs at the steady rate F.",)),
    ("flip", 0, 1, 2, EXACT, "4  Reversal, exact (Kol 2005)", "|∇r|² = (1 − 1/n)(1 + r²e^{2sσ}/n)", ("On the light cone its area is w = 2 arcoth s.", "n = D − 2 and s = √(D − 1).")),
    ("rest", 1, 1, 2, EXACT, "5  Rest", "2m/r^{D−3} = 1/(D − 2)", ("Gravity stands still at this value.", "Only the field runs on.")),
    ("tail", 2, 1, 2, EXACT, "6  Wave of a steady center", "(1 − c²)γ² + nγ + 2n = 0", ("Its strength falls like r^{γ}, set by the speed alone.", "It swings where F² > 8/(10 − D).")),
    ("beside", 0, 1, 3, EXACT, "7  Small wave beside a reversal", "Ψ″ = [κ² + 2/sinh²χ − 3/(4cosh²χ)]Ψ", ("What a small wave meets while the reversal", "goes by.")),
    ("wave", 1, 1, 3, EXACT, "8  Small wave in a rest", "ψ_{tt} = ψ_{xx} + ¼(10 − D)ψ", ("Below D = 10 slow waves gain strength", "by themselves.")),
    ("grow", 2, 1, 3, HAND, "9  Growth of a small change at the center", "n/2 + ½√(n(10 − D)(F² − 1))", ("The faster the field runs, the faster", "a small change grows.")),
    ("pass", 0, 1, 4, EXACT, "10  Passing a reversal", "𝒯(κ) = Γ(κ)Γ(κ+1)/Γ(κ+½)² · (κ−³⁄₂)/(κ+³⁄₂)", ("The part of a wave that gets through.",)),
    ("power", 1, 1, 4, EXACT, "11  Where the field could break", "e^{−λw} = −e^{−nh/2}", ("The only powers λ of the distance from", "the light cone that repeat with the solution.")),
    ("course", 2, 1, 4, GAP, "Missing", "F(τ) = ?", ("How the center slows down during a rest.", "Without it all half periods are 1 to 6 % too long.", "Its mean alone: 2.00 by hand at D = 4, solved 2.0 to 2.1.")),
    ("smooth", 0, 3, 5, HAND, "12  Smooth on the light cone", "Z(1/F) + Z(√(D − 1)) = 0", ("The wave of the center and the tails of all later reversals must cancel on the light cone. Both are one function Z, read at two speeds. Only some lengths h allow it.",)),
    ("step", 0, 2, 6, HAND, "13  The ladder", "h_{k+1} − h_{k} = 2π / [ ¼(8 − n)√n sin δ + n(π − δ)/(2w) ],   cos δ = √(n(n + 1))/(8 − n)", ("How much longer each next solution is, from the dimension alone.", "Solved steps from solution 3 on: within 4.3 % from D = 3.2 to 12.", "δ: how the wave of the center meets the light cone. 90° it only swings, 0° it only fades (from D = 5.76 up).")),
    ("count", 2, 1, 6, SEEN, "14  How many numbers to tune", "2k − 1  for solution k", ("One turn more of the wave, two growing changes", "more. Counted here, explained at D = ∞.")),
]
ARROWS = [("one", "echo", ""), ("one", "speed", ""), ("speed", "flip", "c = √(D − 1)"), ("speed", "rest", "nothing moves"), ("speed", "tail", "c = 1/F"), ("flip", "beside", ""), ("rest", "wave", ""), ("rest", "tail", "-"),
          ("tail", "grow", ""), ("wave", "beside", "-"), ("wave", "grow", "-"), ("beside", "pass", ""), ("wave", "power", ""), ("grow", "course", "!"), ("pass", "smooth", ""), ("power", "smooth", ""), ("course", "smooth", "!"),
          ("smooth", "step", ""), ("smooth", "count", "")]
W, X0, COL, GAPX = 1240, 24, 384, 20
TOP, TALL, GAPY = 92, {0: 104, 1: 86, 2: 104, 3: 104, 4: 122, 5: 86, 6: 122}, {0: 30, 1: 46, 2: 30, 3: 30, 4: 30, 5: 30, 6: 0}


def say(text):
    if "plain" in OPT:
        for a, b in PLAIN:
            text = text.replace(a, b)
    return text


def rich(svg, x, y, text, size, fill, weight="normal", anchor="start", family=""):
    """text with ^{...} raised and _{...} lowered"""
    out, shift = [], 0.0
    for a, up, low in re.findall(r"([^\^_]+)|\^\{([^}]*)\}|_\{([^}]*)\}", text):
        want = -0.38 * size if up else 0.22 * size if low else 0.0
        out.append(f'<tspan dy="{want - shift:.1f}"{f" font-size=\"{size * 0.72:.1f}\"" if up or low else ""}>{G.esc(a or up or low)}</tspan>')
        shift = want
    svg.add(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" text-anchor="{anchor}" font-weight="{weight}"{family}>{"".join(out)}</text>')


def place():
    y, rows = TOP, {}
    for r in range(7):
        rows[r] = y
        y += TALL[r] + GAPY[r]
    return {b[0]: (X0 + b[1] * (COL + GAPX), rows[b[3]], b[2] * COL + (b[2] - 1) * GAPX, TALL[b[3]]) for b in BOXES}, y


def arrow(svg, x1, y1, x2, y2, color, dash=False):
    d = ' stroke-dasharray="5 4"' if dash else ""
    dx, dy = x2 - x1, y2 - y1
    n = (dx * dx + dy * dy) ** 0.5
    ux, uy = dx / n, dy / n
    svg.add(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2 - 8 * ux:.1f}" y2="{y2 - 8 * uy:.1f}" stroke="{color}" stroke-width="2.5"{d}/>')
    svg.add(f'<polygon points="{x2:.1f},{y2:.1f} {x2 - 11 * ux - 6 * uy:.1f},{y2 - 11 * uy + 6 * ux:.1f} {x2 - 11 * ux + 6 * uy:.1f},{y2 - 11 * uy - 6 * ux:.1f}" fill="{color}"/>')


SKETCH = {
    "one": [lambda u: 0.5 + 0.45 * math.sin(6 * u) * math.sin(11 * u)],
    "echo": [lambda u: 0.5 + 0.5 * math.tanh(9 * math.sin(12.6 * u)) * (1 - 0.0 * u)],
    "speed": [lambda u: 0.5 + 0.5 * math.tanh(14 * (u - 0.3)), lambda u: 0.5 + 0.5 * math.tanh(14 * (u - 0.5)), lambda u: 0.5 + 0.5 * math.tanh(14 * (u - 0.7))],
    "flip": [lambda u: 0.5 + 0.5 * math.tanh(7 * (2 * u - 1))],
    "rest": [lambda u: 0.9],
    "tail": [lambda u: 0.5 + 0.5 * math.cos(22 * u) * math.exp(-2.6 * u)],
    "beside": [lambda u: min(1.0, 0.012 / (u - 0.5) ** 2 if abs(u - 0.5) > 1e-3 else 1.0)],
    "wave": [lambda u: 0.5 + 0.07 * math.exp(2 * u) * math.sin(22 * u)],
    "grow": [lambda u: 0.02 * math.exp(3.9 * u)],
    "pass": [lambda u: 0.5 + (0.48 if u < 0.5 else 0.26) * math.sin(38 * u)],
    "power": [lambda u: 0.95 - 1.25 * abs(u - 0.5) ** 0.6],
    "course": [lambda u: 0.05 + 0.9 * math.exp(-3 * u)],
    "smooth": [lambda u: 0.5 + 0.45 * math.sin(19 * u), lambda u: 0.5 - 0.45 * math.sin(19 * u)],
    "step": [lambda u: 0.02 + 0.24 * math.floor(3.999 * u) + 0.1],
    "count": [lambda u: 0.02 + 0.24 * math.floor(3.999 * u) + 0.1],
}


def sketch(svg, name, x, y, color, w=80, h=17, N=121):
    """a small drawing of what the formula says, without scale"""
    for f in SKETCH[name]:
        pts = " ".join(f"{x + w * i / (N - 1):.1f},{y + h * (1 - f(i / (N - 1))):.1f}" for i in range(N))
        svg.add(f'<polyline fill="none" stroke="{color}" stroke-width="1.6" stroke-linejoin="round" points="{pts}"/>')


def draw():
    svg = G.Svg(W)
    svg.text(X0, 32, say("From the equations of gravity to the length of a rest"), size=20, fill=G.INK, weight="bold")
    x = X0
    for color, text in ((EXACT, "exact, checked by computer algebra"), (HAND, "derived by hand, with assumed steps"), (SEEN, "read from computed solutions"), (GAP, "missing")):
        svg.add(f'<rect x="{x}" y="50" width="14" height="14" rx="3" fill="{color}"/>')
        svg.text(x + 20, 62, text, size=14)
        x += 20 + 7.2 * len(text) + 26
    svg.text(x + 6, 62, "An arrow: what follows from what.", size=14)
    at, bottom = place()
    for a, b, note in ARROWS:
        (x1, y1, w1, h1), (x2, y2, w2, h2) = at[a], at[b]
        dash, color = note == "!", GAP if note == "!" else G.INK_SOFT
        if abs(y1 - y2) < 1:
            go = (x1 + w1, x2) if x2 > x1 else (x1, x2 + w2)
            arrow(svg, go[0], y1 + h1 / 2, go[1], y2 + h2 / 2, color, dash)
            continue
        cx = x1 + w1 / 2 if w1 <= w2 else x2 + w2 / 2
        arrow(svg, cx, y1 + h1, cx, y2, color, dash)
        if note not in ("", "-", "!"):
            svg.text(cx + 12, (y1 + h1 + y2) / 2 + 5, say(note), size=14)
    for name, _, _, _, color, title, formula, lines in BOXES:
        x, y, w, h = at[name]
        dash = ' stroke-dasharray="7 5"' if color == GAP else ""
        svg.add(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w}" height="{h}" rx="8" fill="{G.SURFACE}" stroke="{color}" stroke-width="2"{dash}/>')
        svg.add(f'<rect x="{x:.1f}" y="{y:.1f}" width="6" height="{h}" rx="3" fill="{color}"/>')
        svg.text(x + 18, y + 21, say(title), size=13, fill=color, weight="bold")
        size = 19 if len(formula) < 40 or w > COL else 17
        sketch(svg, name, x + w - 96, y + 8, color)
        rich(svg, x + 18, y + 47, formula, size, G.INK, "600", family=' font-family="\'STIX Two Text\', \'Times New Roman\', serif"')
        for i, line in enumerate(lines):
            rich(svg, x + 18, y + 70 + 19 * i, say(line), 14, G.INK_SOFT)
    for i, line in enumerate(("r: size.   φ: field.   h: half a period.   k: number of the solution.   D: dimension, n = D − 2.   F: rate of √2 φ at the center.   g: its rate along light.",
                              "y = (D − 3)(1/|∇r|² − 1): strength of gravity, 1 in a rest.   χ: time counted from a reversal.   κ, λ, γ: rates of small waves.   Z: what a wave leaves on the light cone.")):
        svg.text(X0, bottom + 26 + 21 * i, say(line), size=14)
    low = G.footnote(svg, ["notes/CORE_FORMULAS.md, solver/newmath/core_formulas.py"], None, [], bottom + 54)
    return svg.finish(low)


if __name__ == "__main__":
    text = draw()
    if "check" in OPT:
        same = open(PICTURE, encoding="utf-8").read() == text
        print("PASS the picture is that of the script" if same else "FAIL the picture is old")
        sys.exit(0 if same else 1)
    open(OPT.get("plain") or PICTURE, "w", encoding="utf-8").write(text)
