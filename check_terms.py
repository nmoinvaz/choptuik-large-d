#!/usr/bin/env python3
"""check_terms.py: no word of the "Not" column of TERMS.md stands in the README, in the text of a paper, or in a graph that one of them shows.

    python3 check_terms.py [--mutate=readme|paper|graph]     exit 1 on a hit; a mutation puts one such word into a text of that kind and must exit 1
    python3 check_terms.py --selftest                        every word of the column, put into a text of each kind, is found

Left out: titles of our papers (read from their \\title), references, footnotes, code, link targets, file names and comments."""
import glob
import html
import os
import re
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")
read = lambda p: open(os.path.join(ROOT, p), encoding="utf-8").read()
blank = lambda m: re.sub(r"[^\n]", " ", m[0])            # keeps the line numbers


def words():
    rows = [l.split("|") for l in read("TERMS.md").splitlines() if l.startswith("|")][2:]
    return [w for r in rows for w in re.findall(r"`([^`]+)`", r[2])]


def pattern(w): return re.compile(r"(?<![\w-])" + r"[\s~]+".join(map(re.escape, w.split())) + r"(?![\w-])", re.I)


PAPERS = sorted(os.path.relpath(p, ROOT) for p in glob.glob(os.path.join(ROOT, "paper", "*", "main.tex")))
TITLES = [re.search(r"\\title\{(.*?)\}\s*\n", read(p), re.S)[1] for p in PAPERS]
PLAIN = [" ".join(re.sub(r"\\geq?(?![a-z])", "≥", t).replace("$", "").replace("--", "–").replace("\\Dlow", "175").split()) for t in TITLES]


def readme(t):
    for title in PLAIN: t = re.sub(r"\s+".join(map(re.escape, title.split())), blank, t)
    t = re.sub(r"(?m)^\[\^\d+\]:.*(\n    .*)*", blank, t); t = re.sub(r"```.*?```", blank, t, flags=re.S); t = re.sub(r"`[^`\n]*`", blank, t)
    return re.sub(r"<a id=[^>]*>", blank, re.sub(r"\]\([^)\s]*\)", blank, t))


def paper(t):
    i, j = t.index("\\begin{document}"), t.index("\\begin{thebibliography}"); t = re.sub(r"[^\n]", "", t[:i]) + t[i:j]
    t = re.sub(r"\\title\{.*?\}\s*\n", blank, t, flags=re.S); t = re.sub(r"(?<!\\)%.*", blank, t)
    return re.sub(r"\\(label|ref|eqref|cite|file|repo|includegraphics|input)(\[[^\]]*\])?\{[^}]*\}", blank, t)


def graph(t): return "\n".join(html.unescape(v) for v in re.findall(r">([^<>]+)<", t))


def texts():
    """(kind, name, the text that is searched)"""
    r = read("README.md"); out = [("readme", "README.md", readme(r))]; out += [("paper", p, paper(read(p))) for p in PAPERS]
    shown = set(re.findall(r"\(([\w/]+\.svg)\)", r)) | {os.path.join(os.path.dirname(p), f + ".svg") for p in PAPERS for f in re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{(\w+)\.pdf\}", read(p))}
    return out + [("graph", s, graph(read(s))) for s in sorted(shown)]


def hits(all_texts, column):
    return [(n, t.count("\n", 0, m.start()) + 1, w) for _, n, t in all_texts for w in column for m in pattern(w).finditer(t)]


if __name__ == "__main__":
    W, T = words(), texts(); kinds = ("readme", "paper", "graph"); assert len(W) > 20 and {k for k, *_ in T} == set(kinds), "TERMS.md or the texts were not read"
    if "--selftest" in sys.argv:
        frame = {"readme": lambda w: readme(f"A line.\nThe {w} here.\n"), "paper": lambda w: paper("\\begin{document}\nThe " + w + " here.\n\\begin{thebibliography}"), "graph": lambda w: graph(f"<text>The {w} here</text>")}
        lost = [(k, w) for k in kinds for w in W if not hits([(k, k, frame[k](w))], [w])]; print(f"{len(W)} words in 3 kinds of text, not found: {lost or 'none'}"); sys.exit(bool(lost))
    if MUT: k = next(i for i, t in enumerate(T) if t[0] == MUT); T[k] = (T[k][0], T[k][1], T[k][2] + "\n" + W[0])
    H = hits(T, W)
    for n, l, w in H: print(f"FAIL {n}:{l}: {w}")
    print(f"{len(T)} texts, {len(W)} words: " + (f"FAIL, {len(H)} hits" if H else "PASS")); sys.exit(bool(H))
