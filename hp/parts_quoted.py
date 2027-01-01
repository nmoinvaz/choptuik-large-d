#!/usr/bin/env python3
"""Where a changed number of parts_rerun.sh is quoted (#1165, notes/DD_PARTS.md).

    python3 parts_quoted.py OLD NEW [--min-digits=3]
    python3 parts_quoted.py --selftest

For every line of an output that differs between OLD and NEW, takes the old numbers that moved (the same position, a
different text) and searches the repository's .md and .tex files, and the stored .csv, .json and .txt files of hp/data, for
the old text, as printed ("8.13e-11") and as the README writes it ("8.13×10⁻¹¹"). A hit is a candidate: the line shows
what is quoted, and the reader decides whether it is that output's. A number needs at least --min-digits significant
digits. --selftest searches a planted line for a number, as printed and in the README's ×10 spelling (both must be found),
and for one it does not hold (must not be), and checks that the search reads README.md; exit 1 when any fails;
--mutate=absent searches for the absent number in place of the planted one, which must fail.
"""
import os
import re
import sys

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
NUM = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?")
SUP = str.maketrans("0123456789-+", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺")
SKIP = {".git", "lean", "target", "node_modules", "__pycache__", "review"}


def digits(tok):
    m = re.match(r"[-+]?(\d+\.?\d*|\.\d+)", tok)
    return len(m.group(0).replace(".", "").lstrip("0").lstrip("-+")) if m else 0


SUPINV = {c: str(i) for i, c in enumerate("⁰¹²³⁴⁵⁶⁷⁸⁹")}
ANY = re.compile(r"(?<![\w.])(\d+\.?\d*|\.\d+)(?:[eE]([-+]?\d+)|×10([⁻⁺]?[⁰¹²³⁴⁵⁶⁷⁸⁹]+)|\\times 10\^\{(-?\d+)\})?(?![\w])")


def key(mant, ex):
    """a number's canonical form: mantissa text without trailing zeros, and its exponent"""
    m = mant.rstrip("0").rstrip(".") if "." in mant else mant
    return (m, int(ex or 0))


def index(lines_by_doc):
    """{canonical number: [(doc, line no)]} over every number of every doc, in all three spellings"""
    idx = {}
    for rel, lines in lines_by_doc:
        for n, ln in enumerate(lines, 1):
            for m in ANY.finditer(ln):
                mant, e1, e2, e3 = m.groups()
                ex = e1 or e3 or ("".join(SUPINV[c] if c in SUPINV else "-" for c in e2) if e2 else "0")
                idx.setdefault(key(mant, ex), []).append((rel, n))
    return idx


def tokkey(tok):
    m = re.fullmatch(r"[-+]?(\d+\.?\d*|\.\d+)(?:[eE]([-+]?\d+))?", tok)
    return key(m.group(1), m.group(2)) if m else None


def corpus():
    for d, ds, fs in os.walk(ROOT):
        ds[:] = [x for x in ds if x not in SKIP]
        for f in fs:
            p = os.path.join(d, f)
            rel = os.path.relpath(p, ROOT)
            if f.endswith((".md", ".tex")) or (rel.startswith("hp/data" + os.sep) and f.endswith((".csv", ".json", ".txt"))):
                try:
                    yield rel, open(p, encoding="utf-8").read().splitlines()
                except UnicodeDecodeError:
                    pass


def moved(old_lines, new_lines):
    """old tokens whose position differs between two outputs of equal line count"""
    out = []
    for a, b in zip(old_lines, new_lines):
        ta, tb = NUM.findall(a), NUM.findall(b)
        if len(ta) != len(tb):
            continue
        out += [x for x, y in zip(ta, tb) if x != y]
    return out


def find(tok, idx):
    k = tokkey(tok)
    return [h for h in idx.get(k, []) if h[0] != "hp/data/delta_series.csv"] if k else []


def selftest(mutate=None):
    idx = index([("planted", ["Δ(250) = 1.684955205949, E 8.46×10⁻¹¹"])])
    got = find("9.87654321e-99" if mutate == "absent" else "1.684955205949", idx)
    sup = find("8.46e-11", idx)
    none = find("9.87654321e-99", idx)
    readme = any(r == "README.md" for r, _ in corpus())
    ok = bool(got) and bool(sup) and not none and readme
    print(f"selftest: the planted 1.684955205949 found {len(got)}x, 8.46e-11 as 8.46×10⁻¹¹ found {len(sup)}x, the absent number "
          f"{len(none)}x, README.md {'read' if readme else 'not read'}: " + ("ok" if ok else "FAIL"))
    return 0 if ok else 1


def main(argv):
    if "--selftest" in argv:
        return selftest("absent" if "--mutate=absent" in argv else None)
    pos = [a for a in argv if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in argv if a.startswith("--") and "=" in a)
    mind = int(opt.get("min-digits", 3))
    idx = index(list(corpus()))
    for f in sorted(os.listdir(pos[0])):
        pn = os.path.join(pos[1], f)
        if f == "exit_codes.txt" or not os.path.exists(pn):
            continue
        a = open(os.path.join(pos[0], f), encoding="utf-8", errors="replace").read().splitlines()
        b = open(pn, encoding="utf-8", errors="replace").read().splitlines()
        toks = sorted({t for t in moved(a, b) if digits(t) >= mind})
        print(f"== {f}: {len(toks)} moved numbers with {mind}+ digits")
        for t in toks:
            hits = find(t, idx)
            if hits:
                print(f"  {t}: " + "; ".join(f"{r}:{n}" for r, n in hits[:8]) + (" ..." if len(hits) > 8 else ""))
    return 0


if __name__ == "__main__":
    if "--selftest" not in sys.argv and len(sys.argv) < 3:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1:]))
