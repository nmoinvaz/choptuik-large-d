#!/usr/bin/env python3
"""check_paper.py [--mutate=NAME]: the numbers printed in main.tex against the files of the repository, exit 1 on a miss.
The tables and many numbers come from values.tex (make_values.py --check) and the figures from plot_figures.py --check. What it does not see: words, and an exchange of two macros. Every other decimal number, and every whole one of two or more digits, must be covered by a check here.
Mutations, each must fail: digit (a number of the text changed), extra (an uncovered number), values (a macro changed), rate (the two-lobed rate at D = 4 made positive), limit (the ends of growth moved up by 0.01), cite (an unused reference)"""
import csv
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; NEW = "solver/newmath/"
mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")
src = (HERE / "main.tex").read_text(encoding="utf-8"); body, bib = src.split("\\begin{document}")[1].split("\\begin{thebibliography}")
tex = " ".join(re.sub(r"(?<!\\)%.*", "", body).split())
if mut == "digit": assert "3.462656" in tex; tex = tex.replace("3.462656", "3.462566")
if mut == "extra": tex += " and $0.12345$"
left, bad = tex, 0
rows = lambda f: list(csv.DictReader((x for x in open(ROOT / f, newline="", encoding="utf-8") if not x.startswith("#"))))
note = lambda f: " ".join((ROOT / f).read_text(encoding="utf-8").split())
F = {r["id"]: " ".join(r["finding"].split()) for r in rows("findings.csv")}


def say(ok, text):
    global bad
    bad += not ok; print(("ok    " if ok else "FAIL  ") + text)


def has(label, *texts, ok=True):
    """every text stands in the paper; it is then covered"""
    global left
    miss = [t for t in texts if t not in tex]; say(bool(ok) and not miss, label + (f"  not in the text: {miss}" if miss else ""))
    for t in texts: left = left.replace(t, " @ ")


run = lambda *a, **k: subprocess.run([sys.executable, "-B", *a], capture_output=True, text=True, cwd=HERE, **k)
val = (HERE / "values.tex").read_text(encoding="utf-8"); given = val if mut != "values" else val.replace("{3.4627}", "{3.4726}")
say(run("make_values.py", "--check", "-", input=given).returncode == 0, "values.tex is what make_values.py writes")
say(run("plot_figures.py", "--check").returncode == 0, "the figures are what plot_figures.py draws")
used = set(re.findall(r"\\([A-Z][A-Za-z]+|tab[a-z]+)\b", src.split("\\input{values.tex}")[1])); made = set(re.findall(r"\\newcommand\{\\(\w+)\}", val)); say(not made - used, f"every macro of values.tex is used {sorted(made - used) or ''}")

R = [r for r in rows(NEW + "scalar_waves_rates.csv") if r["l"] == "2" and float(r["D"]) == 4 and r["physical"] in ("1", "True")]; top = max(float(r["re"]) for r in R) * (-1 if mut == "rate" else 1); per = float(next(r["Delta"] for r in rows("hp/data/solutions_all_D.csv") if r["solution"] == "1" and r["D"] == "4" and r["best"] == "1"))
has("the decay per echo", "about $6\\%$ per echo", ok=5.5 < -100 * top * per < 6.5)
has("the published rate", "give $-0.02$ and $0.55$", ok="λ ≈ −0.02 + 0.55i" in note("notes/OUT_OF_ROUND_PUZZLE.md"))
g = next(float(r["gamma"]) for r in rows("hp/data/gamma_all.csv") if float(r["D"]) == 3.5); has("the round growing rate", "at the rate $3.10$", ok=f"{1 / g:.2f}" == "3.10")
has("the second program", "at $D$ from $3.85$ to 5 again within $2\\times10^{-5}$", ok="repeats the rates at D 3.85 to 5 within 2e-5" in F["F1311"])
has("none above four", "at $D=5$, 6, 8 and 10 and from $D=70$ to 150", ok="die out at D = 10, 8, 6 and 5" in F["F1210"] and "die out at D = 10, 8, 6 and 5" in F["F1219"] and "from D = 200 to 70" in F["F1204"] and "from D = 150 down to 45" in F["F1209"])
has("the size term", "with a limit near $0.045$", ok="with a threshold size near 0.045" in F["F1312"])
has("the certificate", "exist at $D=3.45986$, that they meet at $D=3.462656$", ok="meet and end at D 3.462656" in F["F1318"] and "3.45986" in note("proof/RING_END_PROOF.md"))
has("light above the end", "gave five of these numbers to $0.01\\%$", ok="hit all five counts (D 3.4685 to 3.75, solutions 1 and 2) to 0.01 %" in F["F1306"]); has("random rays", "of 20\\,000 random rays", ok="20000 random light rays per stored state" in F["F1258"] and "none circles for half of its life" in F["F1258"])
W = [r for r in rows(NEW + "ring_waves_rates.csv") if float(r["D"]) in (3.2, 3.3, 3.4) and r["rank"] == "1" and not r["mutate"]]
has("growth for every number of lobes", "At $D=3.2$, $3.3$ and $3.4$ a test wave", "from 2 to 64. With 64 lobes", ok=all(float(r["re"]) > 0 for r in W) and {2, 64} <= {int(r["l"]) for r in W})
E = {int(r["l"]): float(r["D_end_solved"]) + (0.01 if mut == "limit" else 0) for r in rows(NEW + "ring_map_growth.csv") if r["D_end_solved"]}
has("where test waves start", "with eight below $3.521$ and with 128 below", ok=f"{E[8]:.3f}" == "3.521" and all(E[a] > E[b] > 3.4627 for a, b in zip(sorted(E), sorted(E)[1:]))); has("their limit", "The sequence tends to $3.4625$", ok="the end tends to D 3.4625" in F["F1296"])
P = {(r["family"], r["n"]): float(r["one_minus_pring_over_pstar"]) for r in rows(NEW + "ring_threshold_pstar.csv")}
has("rings held still", "is $7.3\\%$ below", "$0.5\\%$ for a shell", "At $D=3.4$ they appear $20\\%$ below it", ok=f"{100 * P['gauss', '2']:.1f}" == "7.3" and f"{100 * P['shell', '2']:.1f}" == "0.5" and f"{100 * P['gauss', '1.4']:.0f}" == "20" and abs(P["gauss", "3"]) < 1e-9)
has("two programs for the rings", "to $1.6\\times10^{-7}$ at $D=3.4$ and $3.3$", ok="agree on each ring to 1.6e-7 (D 3.2: 5.2e-5)" in F["F1260"]); has("grids of the threshold", "to $7\\times10^{-8}$", "moves by $0.1\\%$ with the grid", ok="6.9 × 10⁻⁸" in note("notes/RING_THRESHOLD.md") and "0.098 % below" in note("notes/RING_THRESHOLD.md"))
has("the bar for test waves", "moved them by $0.01$ at most", ok="Re λ moves by 0.01 or less" in note("notes/RING_WAVES.md")); has("fifteen sets", "Fifteen sets of rates", ok="fifteen sets of rates were run again" in note("notes/SCALAR_WAVES.md")); has("lowest solved", "solved down to $D=3.2$ and", "At $D=3.5$ it is")
FREE = {"and to $\\ComplexMost$ for 128": "make_values.py", "to $1.6\\times10^{-7}$": "above", "At $D=3.4$ it makes": "Fig. 4", "At $D=3.4$, below the end": "Fig. 4", "At $D=3.4$ it": "above", "Fig.": ""}
for t in FREE: left = left.replace(t, " @ ")
left = re.sub(r"\\(cite|ref|eqref|label|file|includegraphics|begin|end|input)(\[[^]]*\])?\{[^}]*\}", " ", left); left = re.sub(r"\d+\\columnwidth|\\\\\[[^]]*\]", " ", left)
num = [x for x in re.findall(r"(?<![A-Za-z_\\{])\d[\d.,]*\d|\d\.\d+", left)]; say(not num, f"every number of two digits or more is covered {num or ''}")
cites = set(k.strip() for c in re.findall(r"\\cite\{([^}]*)\}", body) for k in c.split(",")); items = re.findall(r"\\bibitem\{([^}]*)\}", bib) + (["Unused2026"] if mut == "cite" else [])
say(cites == set(items) and len(items) == len(set(items)), f"every reference is cited and defined {sorted(cites ^ set(items)) or ''}")
print("PASS" if not bad else f"FAIL: {bad}"); sys.exit(bool(bad))
