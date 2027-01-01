#!/usr/bin/env python3
"""check_floats.py [--mutate=uncited|order|label|bare|stale]: the figures and tables of the six papers and how the texts refer to them. Exit 1 on a miss; each mutation must fail.

  uncited   every figure and table has a label and is named in the text outside its own caption
  order     the first mentions of the figures, and those of the tables, come in the order of their numbers
  label     captions print Fig. and Table in bold, by the same lines in every paper
  bare      the text writes Fig., Sec., Eq., Table, Appendix with a reference, Figure, Section, Equation only at the start of a sentence, and no reference stands without its word
  stale     each figure's PDF was made from the SVG beside it, by the SHA-256 that svg2pdf.py writes at its end"""
import hashlib
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), ""); bad = 0
STYLE = ("\\renewcommand{\\figurename}{Fig.}", "\\renewcommand{\\tablename}{Table}", "\\def\\fnum@figure{\\textbf{\\figurename~\\thefigure}}", "\\def\\fnum@table{\\textbf{\\tablename~\\thetable}}")
WORD = {"fig": ("Fig.", "Figs.", "Figure", "Figures"), "tab": ("Table", "Tables"), "sec": ("Sec.", "Secs.", "Section", "Sections"), "app": ("Appendix", "Appendices"), "eq": ("Eq.", "Eqs.", "Equation", "Equations")}


def say(ok, text):
    global bad
    bad += not ok
    if not ok: print("FAIL  " + text)


def start(s):
    """a sentence starts after s"""
    s = s.rstrip(); return not s or s.endswith((".", ".)", "}", "\\item", "\\]", "\\qed")) and not re.search(r"(Figs?|Secs?|Eqs?|Refs?)\.$", s)


for f in sorted(HERE.glob("*/main.tex")):
    p = f.parent.name; src = f.read_text(encoding="utf-8"); head, body = src.split("\\begin{document}"); body = re.sub(r"(?<!\\)%.*", "", body.split("\\begin{thebibliography}")[0])
    if mut == "label" and p == "math": head = head.replace(STYLE[0], "")
    say(all(t in head for t in STYLE), f"{p}: the caption labels are not those of the other papers")
    floats = [(m[1], m[2]) for m in re.finditer(r"\\begin\{(figure|table)\*?\}(.*?)\\end\{\1\*?\}", body, re.S)]; text = re.sub(r"\\begin\{(figure|table)\*?\}.*?\\end\{\1\*?\}", " ", body, flags=re.S)
    for kind in ("figure", "table"):
        labels = [re.search(r"\\label\{([^}]*)\}", b) for k, b in floats if k == kind]; say(all(labels), f"{p}: a {kind} without a label"); labels = [m[1] for m in labels if m]
        if mut == "order" and p == "family" and kind == "figure": labels[0], labels[1] = labels[1], labels[0]
        seen = [k for k in dict.fromkeys(re.findall(r"\\ref\{([^}]*)\}", text if not (mut == "uncited" and p == "light") else text.replace("fig:ends", "fig:rings"))) if k in labels]
        say(set(seen) == set(labels), f"{p}: {kind} not named in the text: {sorted(set(labels) - set(seen))}"); say(seen == [k for k in labels if k in seen], f"{p}: {kind}s are first named in the order {seen}, numbered {labels}")
    flat = " ".join(body.split())
    if mut == "bare" and p == "lowd": flat += " As \\ref{fig:whole} shows."
    kinds = {m[1]: k for k, pat in (("app", r"\\section\{[^\n]*\n?\s*\\label\{([^}]*)\}"),) for m in re.finditer(pat, body.split("\\appendix")[1])} if "\\appendix" in body else {}
    for m in re.finditer(r"\\(eq)?ref\{([^}]*)\}", flat):
        s = flat[: m.start()]; kind = "eq" if m[1] else kinds.get(m[2], m[2].split(":")[0]); words = WORD.get(kind)
        if not words or re.search(r"\\(eq)?ref\{[^}]*\}(--|,? and~|, | to~)$", s): continue
        w = re.search(r"([A-Za-z]+\.?)~$", s); say(bool(w) and w[1] in words, f"{p}: ...{s[-45:]}{m[0]}: no {words[0]} before the reference")
        if w and w[1] in words and kind in ("fig", "sec", "eq"): say((w[1] in words[2:]) == start(s[: w.start()]) or w[1] in words[2:] and start(s[: w.start()]), f"{p}: ...{s[-60:]}{m[0]}: {'the full word starts a sentence only' if w[1] in words[2:] else 'a sentence starts with ' + w[1]}")
for f in sorted(HERE.glob("*/main.tex")):
    for name in sorted(set(re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", f.read_text(encoding="utf-8")))):
        pdf = f.parent / name; svg = pdf.with_suffix(".svg")
        if svg.exists():
            now = hashlib.sha256(svg.read_bytes() + (b" " if mut == "stale" and name == "family.pdf" else b"")).hexdigest()
            say(pdf.read_bytes()[-200:].rstrip().endswith(b"% svg sha256 " + now.encode()), f"{f.parent.name}/{name} was not made from the {svg.name} that stands beside it: run svg2pdf.py")
print("PASS" if not bad else f"FAIL: {bad}"); sys.exit(bool(bad))
