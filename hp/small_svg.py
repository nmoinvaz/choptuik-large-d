#!/usr/bin/env python3
"""small_svg.py: light copies of the graphs the README shows, X_small.svg beside X.svg.

    python3 hp/small_svg.py              write every X_small.svg that README.md shows, from X.svg
    python3 hp/small_svg.py check        exit 1 if one of them is not what X.svg gives now  (--mutate=stale must fail)

A copy has no hover titles, coordinates at a tenth of a pixel, curves without points that lie within 0.12 px of the rest,
and shared colors written once per run.  Runs of small dots (radius under 4) are drawn as one path, on half pixels.  Standard library only."""
import os
import re
import sys
from itertools import count, groupby

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOL = 0.12
COUNT = count(1)
ELEMENT = re.compile(r"<(circle|rect|polygon|path|line)\b([^>]*?)/>")
ATTR = re.compile(r'([\w-]+)="([^"]*)"')
PLACE = {"circle": ("cx", "cy", "r"), "rect": ("x", "y", "width", "height"), "polygon": ("points",), "path": ("d",), "line": ("x1", "y1", "x2", "y2")}


def num(v):
    s = f"{float(v):.1f}".rstrip("0").rstrip(".")
    return {"-0": "0"}.get(s, s)


def thin(pts):
    """the points of a curve that keep every dropped one within TOL of it (Douglas and Peucker, 1973)"""
    keep, stack = {0, len(pts) - 1}, [(0, len(pts) - 1)]
    while stack:
        a, b = stack.pop(); (x, y), (u, v) = pts[a], pts[b]; n = (u - x) ** 2 + (v - y) ** 2; far, at = 0.0, None
        for i in range(a + 1, b):
            p, q = pts[i]; t = 0 if n == 0 else min(1, max(0, ((p - x) * (u - x) + (q - y) * (v - y)) / n)); d = (p - x - t * (u - x)) ** 2 + (q - y - t * (v - y)) ** 2
            if d > far: far, at = d, i
        if far > TOL * TOL: keep |= {at}; stack += [(a, at), (at, b)]
    return [pts[i] for i in sorted(keep)]


def curve(d):
    if not re.fullmatch(r"M[-\d.]+,[-\d.]+(?: L[-\d.]+,[-\d.]+)+", d): return d
    return "M" + "L".join(f"{num(a)},{num(b)}" for a, b in thin([tuple(map(float, p.split(","))) for p in re.split(r" ?[ML]", d)[1:]]))


def shape(tag, at):
    if tag == "path": return f'<path d="{curve(at["d"])}"/>'
    if tag == "polygon": return '<path d="M' + "L".join(",".join(num(v) for v in p.split(",")) for p in at["points"].split()) + 'Z"/>'
    return f"<{tag} " + " ".join(f'{k}="{num(at[k])}"' for k in PLACE[tag]) + "/>"


def group(style, items):
    look = " ".join(f'{k}="{v}"' for k, v in style); at = dict(style)
    if {t for t, _ in items} == {"circle"} and len({a["r"] for _, a in items}) == 1 and float(items[0][1]["r"]) < 4 and len(items) > 1 and set(at) == {"fill", "stroke", "stroke-width"}:
        r, w = float(items[0][1]["r"]), float(at["stroke-width"]); half = lambda v: num(round(2 * float(v)) / 2); spots = "".join(dict.fromkeys(f"M{half(a['cx'])},{half(a['cy'])}h0" for _, a in items)); name = f"d{next(COUNT)}"
        first = f'<path id="{name}" d="{spots}" fill="none" stroke-linecap="round"'
        return f'<defs>{first}/></defs>' + "".join(f'<use href="#{name}" stroke="{c}" stroke-width="{b:g}"/>' for c, b in ((at["stroke"], 2 * r + w), (at["fill"], 2 * r - w)))
    body = "".join(shape(t, a) for t, a in items)
    return body.replace("/>", f" {look}/>", 1) if len(items) == 1 else f"<g {look}>{body}</g>"


def small(text):
    global COUNT
    COUNT = count(1)
    text = re.sub(r"<title>.*?</title>", "", text, flags=re.S); text = re.sub(r"<g>(<[^>]*/>)</g>", r"\1", text)
    text = re.sub(r"<(circle|rect|polygon|path|line)\b([^>]*)></\1>", r"<\1\2/>", text); out = []
    for line in re.split(r"\n", text):
        whole = ELEMENT.fullmatch(line.strip())
        if not whole: out.append((None, line)); continue
        at = dict(ATTR.findall(whole[2])); tag = whole[1]
        if not set(PLACE[tag]) <= set(at) or "transform" in at or "%" in "".join(at[k] for k in PLACE[tag]): out.append((None, line)); continue
        out.append((tuple(sorted((k, v) for k, v in at.items() if k not in PLACE[tag])), (tag, at)))
    done = []
    for style, run in groupby(out, key=lambda p: p[0]):
        run = [v for _, v in run]; done += [re.sub(r'(?<=\d)\.0(?=")', "", v) for v in run] if style is None else [group(style, run)] if style else [shape(t, a) for t, a in run]
    return "\n".join(done)


def main(argv):
    with open(os.path.join(ROOT, "README.md"), encoding="utf-8") as f: names = sorted(set(re.findall(r'[("]([\w/]+)_small\.svg', f.read())))
    bad = 0
    for n in names:
        with open(os.path.join(ROOT, n + ".svg"), encoding="utf-8") as f: big = f.read()
        if "--mutate=stale" in argv: big = big.replace('cy="4', 'cy="5', 1)
        new = small(big); path = os.path.join(ROOT, n + "_small.svg")
        if "check" in argv:
            same = os.path.exists(path) and open(path, encoding="utf-8").read() == new; bad += not same; print(f"{'ok  ' if same else 'FAIL'} {n}_small.svg" + ("" if same else ": run python3 hp/small_svg.py"))
        else:
            with open(path, "w", encoding="utf-8", newline="\n") as f: f.write(new)
            print(f"{n}: {len(big.encode()) / 1000:.0f} KB to {len(new.encode()) / 1000:.0f} KB")
    if not names: print("FAIL README.md shows no small graph"); return 1
    return 1 if bad else 0


if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
