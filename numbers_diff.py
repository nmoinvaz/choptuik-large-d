#!/usr/bin/env python3
"""List every number in the two papers that differs from the README or from its data file (#663).

A number in paper/physics/main.tex or paper/math/main.tex is compared in two ways.

- With the README. The three documents are split into sentences of words, symbols and numbers. Each paper sentence
  is paired with the TOP_SENT README sentences closest to it in its words and identifying numbers (IDF-weighted
  cosine, at least SIM_SENT); a pair naming different labelled entities (sigma_19 against sigma_21) is dropped.
  The two token lists are aligned (difflib), and a paper number is matched to the README number in the same slot when
  an identical word or symbol stands beside both, or to a README number of the same named quantity (gamma(3.5) =
  0.3235 against gamma = 0.3223856). A match is anchored when another number of the pair agrees, or when the two
  sentences are at least SIM_STRONG alike. Two numbers agree when one is the other rounded to the coarser last digit,
  or when one lies in the other's quoted range. A paper number agrees with the README when a matched number, any
  number of a paired sentence, or (for VALUE_SIG digits or more) any README number agrees with it. Otherwise it
  differs from the README when an anchored match is of the same size (same_size) and neither is a bound or a
  coordinate (after <=, >=, <, > or 'D =', 'n =', ...).
- With the data files. The value index is all_values.csv, named_values.csv (lo and hi), hp/data/ladder_fit_real.json,
  hp/data/ladder_fit_real22.json and solver/data/formula_coefficients.json. A paper number of at least NEAR_SIG significant digits that the README
  does not state, but whose first NEAR_SIG - 1 significant digits an index value shares without agreeing with it,
  differs from that data file (a near miss: the same value, quoted wrongly or from an older run).

Text that is not prose is left out: the TeX preamble and bibliography, comments, labels, references, file
names (texttt, repo, inline code), link targets, footnote definitions and fenced code other than math; a citation
becomes its authors' names. ALLOW lists pairs read by hand and found to be different quantities, each with its reason.

    python3 numbers_diff.py                 # exit 1 if a paper number differs from the README or a data file
    python3 numbers_diff.py --rev=b73b80e8  # the three documents as of a commit (#663: must exit 1 there)
    python3 numbers_diff.py --selftest      # the controls: each agreeing number moved one unit must be flagged
    python3 numbers_diff.py --mutate        # all those moves at once: must exit 1
    python3 numbers_diff.py --verbose       # also list the agreeing pairs
"""
import csv
import difflib
import json
import math
import os
import re
import subprocess
import sys
from collections import Counter, defaultdict

ROOT = os.path.dirname(os.path.abspath(__file__))
PAPERS = ("paper/physics/main.tex", "paper/math/main.tex")
README = "README.md"

SIM_SENT = 0.35      # a README sentence this close to a paper sentence in its words is aligned with it
TOP_SENT = 3         # the closest README sentences aligned with each paper sentence
SIM_STRONG = 0.8     # a sentence pair this close states the same facts even without an agreeing number
MAG_DECADES = 1.5    # the same error size quoted twice lies within this many decades
REL_SAME = 0.25      # the same quantity of size 1e-3 or more quoted twice lies within this fraction
VALUE_SIG = 6        # a number with this many significant digits agrees with any README occurrence of its value
NEAR_SIG = 6         # the data near-miss test: numbers of this many digits, sharing NEAR_SIG - 1 with an index value

# (paper, quoted number, README line text that the best match lands on, reason). Read by hand.
ALLOW = []

STOP = set("""a an the of to in on at by for from with and or as is are be was were it its this that these those
which than then there their so not no but if into over under per each every one two up down out about near only also
we our here own both all any when where while has have had do does can cannot may must would should more most less
same other just such between within without above below via""".split())

GREEK = {"Δ": "delta", "γ": "gamma", "ω": "omega", "λ": "lambda", "σ": "sigma", "τ": "tau", "θ": "theta",
         "ξ": "xi", "ρ": "rho", "η": "eta", "ν": "nu", "μ": "mu", "ε": "eps", "κ": "kappa", "χ": "chi", "Φ": "phi",
         "π": "pi", "∞": " inf ", "√": " sqrt "}
TEXMAC = {r"\Dinf": " delta inf ", r"\winf": " omega inf ", r"\infty": " inf ", r"\eps": " eps ",
          r"\varepsilon": " eps ", r"\pm": " ± ", r"\approx": " ≈ ", r"\simeq": " ≈ ", r"\le": " ≤ ", r"\ge": " ≥ ",
          r"\lesssim": " ≤ ", r"\gtrsim": " ≥ ", r"\%": " percent ", r"\sqrt": " sqrt ", r"\ln": " ln "}
SUP = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺", "0123456789-+")
SUPS = "⁰¹²³⁴⁵⁶⁷⁸⁹"
SUB = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")


def blank(m):
    """the matched span replaced by its newlines alone, so that line numbers survive"""
    return "\n" * m.group(0).count("\n")


def norm_common(t):
    t = t.replace("\u2212", "-").replace("\u2013", " – ").replace("\u2014", " — ")
    t = re.sub(r"(\d)[\u00a0\u2009\u202f](?=\d{3}\b)", r"\1", t)            # 514 332 -> 514332
    t = re.sub(r"(\d+(?:\.\d+)?)\s*×\s*10([⁻⁺]?[" + SUPS + "]+)",
               lambda m: f"{m.group(1)}e{m.group(2).translate(SUP)}", t)
    t = re.sub(r"(?<![\d.])10([⁻⁺][" + SUPS + "]+)", lambda m: f"1e{m.group(1).translate(SUP)}", t)
    t = re.sub(r"[⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺]+", " ", t)                                   # other superscripts: powers, not values
    t = re.sub(r"([₀₁₂₃₄₅₆₇₈₉]+)", lambda m: "_" + m.group(1).translate(SUB) + " ", t)   # σ₂₂ -> σ_22: a label
    for g, w in GREEK.items():
        t = t.replace(g, f" {w} ")
    return t


def cite_words(keys):
    """a citation as the names in its keys (EckerEtAl2026 -> ecker et al), as the README names the work"""
    return " ".join(re.sub(r"([a-z])([A-Z])", r"\1 \2", re.sub(r"\d+", " ", k)).lower() for k in keys.split(","))


def norm_tex(t):
    t = re.sub(r"\A.*?\\begin\{document\}", blank, t, flags=re.S)
    t = re.sub(r"\\begin\{thebibliography\}.*?\\end\{thebibliography\}", blank, t, flags=re.S)
    t = re.sub(r"(?<!\\)%[^\n]*", "", t)
    t = re.sub(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", lambda m: " " + cite_words(m.group(1)) + " ", t)
    t = re.sub(r"\\(?:label|ref|eqref|pageref|url|repo|texttt|includegraphics|bibitem)(?:\[[^\]]*\])*\{[^}]*\}",
               lambda m: blank(m) + " ", t)
    t = re.sub(r"\\href\{[^}]*\}", " ", t)
    t = re.sub(r"\\(?:begin|end)\{[^}]*\}(?:\{[^}]*\})?", " ", t)
    t = re.sub(r"(\d)\\,(?=\d{3}\b)", r"\1", t)                                # 514\,332 -> 514332
    t = t.replace("--", " – ")
    t = re.sub(r"(\d+(?:\.\d+)?)\s*\\times\s*10\^\{?\s*(-?\d+)\s*\}?", r"\1e\2", t)
    t = re.sub(r"(?<![\d.])10\^\{?\s*(-?\d+)\s*\}?", r"1e\1", t)
    t = re.sub(r"\\tfrac\s*(\d)\s*(\d)", r"\1/\2", t)
    t = re.sub(r"\\[td]?frac\{(\d+)\}\{(\d+)\}", r"\1/\2", t)
    for k in sorted(TEXMAC, key=len, reverse=True):
        t = re.sub(re.escape(k) + r"(?![A-Za-z])", TEXMAC[k], t)
    t = re.sub(r"\\(Delta|gamma|omega|lambda|sigma|tau|theta|xi|rho|eta|nu|mu|kappa|chi|Phi|pi)(?![A-Za-z])",
               lambda m: " " + m.group(1).lower() + " ", t)
    t = re.sub(r"\\[A-Za-z]+", " ", t)                                          # other macros: dropped
    t = re.sub(r"_\{?(\d+)\}?", "\x00\\1 ", t)                                 # sigma_{18} -> sigma_18: a label
    t = re.sub(r"[_^]\{[^{}]*\}", " ", t)                                       # other sub- and superscripts
    t = re.sub(r"[_^][A-Za-z0-9]", " ", t)
    return norm_common(t.replace("\x00", "_"))


def norm_md(t):
    t = re.sub(r"```math\n(.*?)```", lambda m: "\n" + m.group(1), t, flags=re.S)   # math fences: kept
    t = re.sub(r"```[^\n]*\n.*?```", blank, t, flags=re.S)                     # other fenced code: dropped
    t = re.sub(r"(?m)^\[\^\d+\]:.*(?:\n {4}.*)*", blank, t)                    # footnote definitions
    t = re.sub(r"\[\^\d+\]", " ", t)
    t = re.sub(r"\$`([^`]*)`\$", lambda m: " " + norm_tex(m.group(1)).replace("\n", " ") + " ", t)
    t = re.sub(r"`[^`\n]*`", " ", t)                                            # inline code: commands, file names
    t = re.sub(r"\]\([^)\s]*\)", "] ", t)                                       # link targets
    t = re.sub(r"<[^>\n]*>", " ", t)
    t = re.sub(r"https?://\S+", " ", t)
    return norm_common(t)


TOKEN = re.compile(r"(?P<stop>[.;:?!](?=\s)|\n[ \t]*\n|\\\\|\|[ \t]*\n|\n[ \t]*-[ \t])"
                   r"|(?P<word>[A-Za-z][A-Za-z\-]*(?:\s*_\d+)?)"
                   r"|(?P<num>(?<![\w.])-?\d+(?:\.\d+)?(?:e[-+]?\d+)?(?![\w]))"
                   r"|(?P<sym>[=±≈≤≥<>()–])")
LABEL = re.compile(r"[a-z]+_\d+$")
QUANT = {"delta", "gamma", "omega", "lambda", "sigma", "tau", "kappa", "chi", "eta", "mu", "nu", "rho", "xi"}
COORD = {"≤", "≥", "<", ">"}                    # a number after these is a bound or a coordinate, not a result


class Num:
    __slots__ = ("doc", "line", "raw", "value", "unit", "sig", "sent", "pos", "rng", "name", "coord")

    def __init__(self, doc, line, raw, sent=-1, pos=-1):
        self.doc, self.line, self.raw, self.sent, self.pos = doc, line, raw, sent, pos
        mant, _, ex = raw.partition("e")
        ex = int(ex) if ex else 0
        digits = mant.lstrip("-").replace(".", "")
        frac = len(mant.split(".")[1]) if "." in mant else 0
        self.value = float(raw)
        self.unit = 10.0 ** (ex - frac)
        self.sig = len(digits.lstrip("0")) or 1
        self.rng, self.name, self.coord = None, None, False


class Sentence:
    __slots__ = ("toks", "nums", "feat")

    def __init__(self):
        self.toks, self.nums, self.feat = [], [], {}


def sentences(doc, text):
    """a normalized text as sentences: each a token list (words, symbols, '#' for a number) and its numbers"""
    out, cur, line, last = [], Sentence(), 1, 0
    for m in TOKEN.finditer(text):
        line += text.count("\n", last, m.start())
        last = m.start()
        if m.group("stop") is not None:
            if cur.toks:
                out.append(cur)
            cur = Sentence()
            continue
        if m.group("num"):
            cur.nums.append(Num(doc, line, m.group("num"), len(out), len(cur.toks)))
            cur.toks.append("#")
        elif m.group("word"):
            w = re.sub(r"\s+", "", m.group("word")).lower().strip("-")
            cur.toks.append({"f64": "doubleprecision", "double-precision": "doubleprecision"}.get(w, w))
        else:
            cur.toks.append(m.group("sym"))
    if cur.toks:
        out.append(cur)
    for st in out:
        annotate(st)
    return out


def annotate(s):
    """a number's range partner (a – b), the quantity it is the value of (γ(3.5) = 0.3235: gamma), and whether it is a
    bound or a coordinate (after ≤, ≥, <, > or 'D =', 'n =', 'x =', 'M =', 'k =')"""
    at = {n.pos: n for n in s.nums}
    t = s.toks
    for n in s.nums:
        i = n.pos
        if i + 2 < len(t) and t[i + 1] == "–" and t[i + 2] == "#":
            n.rng = at[i + 2]
            at[i + 2].rng = n
        j = i - 1
        while j >= 0 and t[j] in ("(", ")", "=", "≈", "#", "±"):
            j -= 1
        if j >= 0 and (t[j] in QUANT or (LABEL.match(t[j]) and t[j].split("_")[0] in QUANT)):
            n.name = t[j]
        left = t[i - 1] if i >= 1 else ""
        left2 = t[i - 2] if i >= 2 else ""
        n.coord = left in COORD or (left == "=" and left2 in ("d", "n", "x", "m", "k", "j", "l"))


def features(s):
    """the words of a sentence that carry meaning, and its numbers' values: what pairs it with another sentence"""
    f = {w for w in s.toks if w not in STOP and len(w) > 1 and w[0].isalpha()}
    f |= {"#" + n.raw for n in s.nums if identifying(n)}
    return f


def pairs(ps, rs, idf, rindex):
    """the README sentences closest to a paper sentence, with their cosine similarity"""
    acc = defaultdict(float)
    for f, x in ps.feat.items():
        for j in rindex.get(f, ()):
            acc[j] += x * rs[j].feat[f]
    best = sorted(((v, j) for j, v in acc.items() if v >= SIM_SENT), reverse=True)[:TOP_SENT]
    return [(j, v) for v, j in best]


def labels(s):
    return {t for t in s.toks if LABEL.match(t)}


def align(ps, r):
    """number pairs that sit in the same slot of the two sentences' aligned token lists (with an identical word or
    symbol beside them in both), or that are values of the same named quantity; and whether the two sentences name
    different labelled entities (sigma_18 and sigma_19 against sigma_20 and sigma_21)"""
    la, lb = labels(ps), labels(r)
    stems = {x.split("_")[0] for x in la ^ lb}
    conflict = any({x for x in la - lb if x.startswith(st + "_")} and {x for x in lb - la if x.startswith(st + "_")}
                   for st in stems)
    sm = difflib.SequenceMatcher(None, ps.toks, r.toks, autojunk=False)
    pn = {n.pos: n for n in ps.nums}
    rn = {n.pos: n for n in r.nums}

    def beside(p, q):
        a, b = ps.toks, r.toks
        return ((p > 0 and q > 0 and a[p - 1] == b[q - 1] and a[p - 1] != "#")
                or (p + 1 < len(a) and q + 1 < len(b) and a[p + 1] == b[q + 1] and a[p + 1] != "#"))
    out = []
    for op, i1, i2, j1, j2 in sm.get_opcodes():
        if op == "equal":
            out += [(pn[i1 + k], rn[j1 + k]) for k in range(i2 - i1)
                    if ps.toks[i1 + k] == "#" and beside(i1 + k, j1 + k)]
        elif op == "replace":
            a = [p for p in range(i1, i2) if ps.toks[p] == "#"]
            b = [q for q in range(j1, j2) if r.toks[q] == "#"]
            if len(a) == len(b) and len(a) <= 2 and i2 - i1 <= 4 and j2 - j1 <= 4:
                out += [(pn[p], rn[q]) for p, q in zip(a, b) if beside(p, q)]
    seen = {(id(a), id(b)) for a, b in out}
    for a in ps.nums:
        if a.name:
            out += [(a, b) for b in r.nums if b.name == a.name and (id(a), id(b)) not in seen]
    return out, conflict


def consistent(n, b):
    """n and b agree, or one is a single value inside the other's quoted range (a – b)"""
    if agree(n, b):
        return True
    for x, y in ((n, b), (b, n)):
        if x.rng is not None and y.rng is None:
            lo, hi = sorted((x.value, x.rng.value))
            u = max(x.unit, y.unit)
            if lo - u / 2 <= y.value <= hi + u / 2:
                return True
    return False


def analyse(docs):
    """every paper number with the README numbers aligned to it: [(README Num, sentence similarity, anchored)]"""
    sents = {p: sentences(p, norm_md(t) if p == README else norm_tex(t)) for p, t in docs.items()}
    df = Counter()
    nsent = 0
    for p, ss in sents.items():
        for s in ss:
            df.update(features(s))
            nsent += 1
    idf = {w: math.log((1 + nsent) / (1 + c)) + 1.0 for w, c in df.items()}
    for ss in sents.values():
        for s in ss:
            v = {w: idf[w] for w in features(s)}
            norm = math.sqrt(sum(x * x for x in v.values())) or 1.0
            s.feat = {w: x / norm for w, x in v.items()}
    rs = sents[README]
    rindex = defaultdict(list)
    for j, s in enumerate(rs):
        for f in s.feat:
            rindex[f].append(j)
    rvalues = [n for s in rs for n in s.nums]
    out = []
    for p in PAPERS:
        for s in sents[p]:
            if not s.nums:
                continue
            cand = {id(n): [] for n in s.nums}
            held = {id(n): [] for n in s.nums}
            for j, v in pairs(s, rs, idf, rindex):
                al, conflict = align(s, rs[j])
                if conflict:
                    continue
                anchors = {id(a) for a, b in al if identifying(a) and identifying(b) and agree(a, b)}
                for a, b in al:
                    strong = v >= SIM_STRONG or bool(anchors - {id(a)})
                    cand[id(a)].append((b, v, strong))
                for a in s.nums:
                    held[id(a)].extend(rs[j].nums)
            for n in s.nums:
                out.append({"paper": p, "n": n, "aligned": cand[id(n)], "held": held[id(n)]})
    return out, rvalues


def decide(v, rvalues, value=None):
    """agrees, differs from README (with the README number), or paper only, for one paper number"""
    n = v["n"]
    if value is not None:
        m = Num(n.doc, n.line, n.raw)
        m.value, m.rng, m.name, m.coord = value, n.rng, n.name, n.coord
        n = m
    al = v["aligned"]
    ok = [(b, s) for b, s, _ in al if consistent(n, b)]
    if ok:
        return "agrees", max(ok, key=lambda x: x[1])[0]
    held = [b for b in v["held"] if agree(n, b)]
    if held:
        return "agrees", held[0]
    if n.sig >= VALUE_SIG and any(agree(n, b) for b in rvalues if abs(b.value - n.value) <= b.unit + n.unit):
        return "agrees", None
    bad = [(b, s) for b, s, strong in al if strong and identifying(n) and identifying(b) and same_size(n, b)
           and not n.coord and not b.coord]
    if bad:
        return "differs from README", max(bad, key=lambda x: x[1])[0]
    return "paper only", None


def agree(a, b):
    """one value is the other rounded to the coarser last digit (a relative slack covers binary rounding)"""
    u = max(a.unit, b.unit)
    return abs(a.value - b.value) <= 0.5 * u * (1 + 1e-9) + 1e-12 * max(abs(a.value), abs(b.value))


def same_size(a, b):
    """two values that could be the same quantity quoted differently: an error size (below 1e-3) within MAG_DECADES
    decades, anything else within REL_SAME of each other"""
    if a.value == 0 or b.value == 0:
        return False
    if (a.value > 0) != (b.value > 0):
        return False
    x, y = abs(a.value), abs(b.value)
    if max(x, y) < 1e-3:
        return abs(math.log10(x / y)) <= MAG_DECADES
    return abs(x - y) <= REL_SAME * max(x, y)


def identifying(n):
    """a number specific enough to be compared by its words: two significant digits, or a power of ten"""
    return n.sig >= 2 or "e" in n.raw


def sigprefix(x, k):
    if x == 0:
        return "0"
    s = f"{abs(x):.15e}"
    return s.replace(".", "")[:k]


def read_docs(rev):
    def get(path):
        if rev:
            return subprocess.run(["git", "-C", ROOT, "show", f"{rev}:{path}"], capture_output=True, text=True,
                                  check=True).stdout
        return open(os.path.join(ROOT, path), encoding="utf-8").read()
    return {p: get(p) for p in (README,) + PAPERS}


def value_index():
    """(value as Num, source) for every value of the data files"""
    out = []

    def add(raw, src):
        raw = str(raw).strip()
        if re.fullmatch(r"-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?", raw):
            out.append((Num("data", 0, raw.lower(), 0), src))
    for r in csv.DictReader(open(os.path.join(ROOT, "all_values.csv"))):
        add(r["value"], f"all_values.csv: {r['quantity']} {r['model']} D {r['D']}")
    for r in csv.DictReader(open(os.path.join(ROOT, "named_values.csv"))):
        for k in ("lo", "hi"):
            add(r[k], f"named_values.csv: {r['quantity']} {r['model']} {k}")
    for name in ("hp/data/ladder_fit_real.json", "hp/data/ladder_fit_real22.json"):
        lf = json.load(open(os.path.join(ROOT, name)))
        add(lf["Delta_inf"], f"{name}: Delta_inf")
        for D, p in lf["points"].items():
            add(p["Delta"], f"{name}: Delta at D {D}")
    fc = json.load(open(os.path.join(ROOT, "solver/data/formula_coefficients.json")))

    def walk(x, path):
        if isinstance(x, dict):
            for k, v in x.items():
                walk(v, f"{path}.{k}")
        elif isinstance(x, list):
            for k, v in enumerate(x):
                walk(v, f"{path}[{k}]")
        elif isinstance(x, (int, float, str)) and not isinstance(x, bool):
            add(repr(x) if isinstance(x, float) else x, f"solver/data/formula_coefficients.json{path}")
    walk(fc, "")
    return out


def allowed(v, docs):
    rl = docs[README].splitlines()
    for paper, raw, rtext, _ in ALLOW:
        if v["paper"] == paper and v["n"].raw == raw and v["ref"] is not None and rtext in rl[v["ref"].line - 1]:
            return True
    return False


def data_check(verdicts, index):
    """near misses of paper-only numbers against the value index"""
    by = defaultdict(list)
    for m, src in index:
        by[sigprefix(m.value, NEAR_SIG - 1)].append((m, src))
    for v in verdicts:
        n = v["n"]
        if v["kind"] != "paper only" or n.sig < NEAR_SIG:
            continue
        cands = by.get(sigprefix(n.value, NEAR_SIG - 1), [])
        if any(agree(n, m) for m, _ in cands):
            v["kind"] = "agrees with data"
            continue
        near = [(m, src) for m, src in cands if (m.value > 0) == (n.value > 0)]
        if near:
            v["kind"], v["data"] = "differs from data", near[0]


def report(docs, verdicts, verbose):
    lines = {p: docs[p].splitlines() for p in docs}
    bad = 0
    for v in verdicts:
        n = v["n"]
        if v["kind"] == "differs from README" and not allowed(v, docs):
            bad += 1
            r = v["ref"]
            print(f"DIFFERS {v['paper']}:{n.line} {n.raw}  vs  README.md:{r.line} {r.raw}")
            print(f"    paper:  {lines[v['paper']][n.line - 1].strip()[:150]}")
            print(f"    README: {lines[README][r.line - 1].strip()[:150]}")
        elif v["kind"] == "differs from data":
            bad += 1
            m, src = v["data"]
            print(f"DIFFERS {v['paper']}:{n.line} {n.raw}  vs  {src} = {m.raw}")
            print(f"    paper:  {lines[v['paper']][n.line - 1].strip()[:150]}")
    if verbose:
        for v in verdicts:
            if v["kind"] == "agrees" and v["ref"] is not None:
                n, r = v["n"], v["ref"]
                print(f"agrees {v['paper']}:{n.line} {n.raw} = README.md:{r.line} {r.raw}")
    c = Counter(v["kind"] for v in verdicts)
    print(f"{len(verdicts)} paper numbers: {c['agrees']} agree with the README, {c['agrees with data']} with a data "
          f"file, {c['paper only']} only in the papers, {bad} differ")
    return bad


def shift_plan(verdicts, rvalues):
    """the control's shifts: each number that agrees with a README number aligned to it in an anchored pair (not a
    bound, not a range end) moves one unit of the coarser of the two away from that number, a bare power of ten one
    decade; a shift that lands on another README number or range of the aligned text, or leaves same_size's range,
    cannot be seen and is left out"""
    plan, skipped = [], 0
    for v in verdicts:
        n = v["n"]
        if v["kind"] != "agrees" or n.coord or n.rng is not None or not identifying(n):
            continue
        part = [b for b, _, strong in v["aligned"] if strong and agree(n, b) and identifying(b) and not b.coord]
        if not part:
            continue
        b = part[0]
        for sign in (1, -1):
            x = Num(n.doc, n.line, n.raw)
            if "e" in n.raw and n.sig == 1:
                x.value = b.value * 10.0 ** sign  # a bare power of ten moves one decade
            else:
                x.value = b.value + sign * max(n.unit, b.unit)
            if not same_size(x, b):
                skipped += 1  # outside what the comparison treats as one quantity
                continue
            hidden = (any(consistent(x, c) for c, _, _ in v["aligned"]) or any(agree(x, c) for c in v["held"])
                      or (n.sig >= VALUE_SIG and any(agree(x, c) for c in rvalues)))
            if hidden:
                skipped += 1
                continue
            plan.append((v, x.value))
    return plan, skipped


def data_selftest(verdicts, index):
    """the data comparison's control: each paper number of NEAR_SIG digits or more that an index value states, moved
    one unit and treated as stated in the papers only, must be flagged as differing from that data file (a move onto
    another index value, or across a change of its first NEAR_SIG - 1 digits, cannot be seen and is left out)"""
    by = defaultdict(list)
    for m, src in index:
        by[sigprefix(m.value, NEAR_SIG - 1)].append(m)
    trials, skipped = [], 0
    for v in verdicts:
        n = v["n"]
        if n.sig < NEAR_SIG or not any(agree(n, m) for m in by.get(sigprefix(n.value, NEAR_SIG - 1), [])):
            continue
        for sign in (1, -1):
            x = Num(n.doc, n.line, n.raw)
            x.value = n.value + sign * n.unit
            key = sigprefix(x.value, NEAR_SIG - 1)
            if key != sigprefix(n.value, NEAR_SIG - 1) or any(agree(x, m) for m in by.get(key, [])):
                skipped += 1
                continue
            trials.append({"paper": v["paper"], "n": x, "kind": "paper only", "ref": None})
    data_check(trials, index)
    fired = sum(t["kind"] == "differs from data" for t in trials)
    for t in [t for t in trials if t["kind"] != "differs from data"][:20]:
        print(f"  not flagged: {t['paper']}:{t['n'].line} {t['n'].raw} moved to {t['n'].value!r} -> {t['kind']}")
    print(f"data selftest: {fired} of {len(trials)} one-unit moves of numbers that a data file states are flagged "
          f"({skipped} moves left out)")
    return fired == len(trials) and len(trials) > 0


def selftest(verdicts, rvalues):
    """every planned shift must be flagged"""
    plan, skipped = shift_plan(verdicts, rvalues)
    fired, missed = 0, []
    for v, value in plan:
        kind, _ = decide(v, rvalues, value)
        if kind == "differs from README":
            fired += 1
        else:
            missed.append((v, value, kind))
    for v, value, kind in missed[:20]:
        print(f"  not flagged: {v['paper']}:{v['n'].line} {v['n'].raw} moved to {value:.6g} -> {kind}")
    print(f"selftest: {fired} of {len(plan)} shifts of numbers that agree with the README are flagged "
          f"({skipped} shifts land on another README number of the aligned text, or leave the size range of one "
          f"quantity, and are left out)")
    return fired == len(plan) and len(plan) > 0


def main():
    args = sys.argv[1:]
    rev = next((a.split("=", 1)[1] for a in args if a.startswith("--rev=")), None)
    verbose = "--verbose" in args
    docs = read_docs(rev)
    verdicts, rvalues = analyse(docs)
    for v in verdicts:
        v["kind"], v["ref"] = decide(v, rvalues)
    if "--selftest" in args:
        ok = selftest(verdicts, rvalues)
        ok = data_selftest(verdicts, value_index()) and ok
        sys.exit(0 if ok else 1)
    if "--mutate" in args:
        plan, _ = shift_plan(verdicts, rvalues)
        done = set()
        for v, value in plan:
            if id(v) not in done:
                v["kind"], v["ref"] = decide(v, rvalues, value)
                v["n"].value = value
                done.add(id(v))
        print(f"--mutate: {len(done)} numbers that agree with the README moved by one unit away from it")
    data_check(verdicts, value_index())
    bad = report(docs, verdicts, verbose)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
