#!/usr/bin/env python3
"""The numbers the notes quote from the outputs of parts_rerun.sh, old against new (#1165, notes/DD_PARTS.md).

    python3 parts_items.py OLD NEW [--mutate=same]

Each item is a number a document quotes (document and line given), read from the old and from the new output, rounded as the
document rounds it. "moves" marks an item whose rounded text differs. --mutate=same compares OLD with itself, where no item
may move: exit 1 otherwise (the control that "moves" is not an artifact of the extraction).
"""
import os
import re
import sys

SIG = lambda x, n: f"{float(x):.{n - 1}e}"          # noqa: E731


def read(d, f):
    return open(os.path.join(d, f), encoding="utf-8", errors="replace").read()


def track_c(d):
    t = read(d, "track_c_real.txt")
    out = {}
    for m in re.finditer(r"^\s+D (\S+)\s*: Delta = (\S+)\s+\+- (\S+)", t, re.M):
        out[m.group(1)] = (m.group(2), m.group(3))
    return out


def qd_rem(d):
    t = read(d, "qd_remainder.txt").splitlines()
    Ds = [x.strip() for x in re.search(r"quad-double points at D = (.*)$", t[0]).group(1).split(",")]
    out = {}
    for ln in t[1:]:
        m = re.match(r"\s*(1/[Dn] deg \d+)\s+fit residual \S+\s+qd - fit:\s+(.*)$", ln)
        if m:
            out[m.group(1)] = dict(zip(Ds, m.group(2).split()))
    return out


def eeg(d):
    out = {}
    for ln in read(d, "eeg_gap_d16_18.txt").splitlines():
        f = ln.split()
        if ln[:1].isdigit() and len(f) >= 8:
            out[f[0]] = (f[-4], f[-2])               # chain - fit for d16 and d18
        elif ln.startswith("#") and "limit D->inf" in ln:
            out["limit"] = tuple(re.findall(r"deg \d+ (\S+)", ln))
    return out


def fold(d):
    out = {}
    for ln in read(d, "track_c_fold.txt").splitlines():
        m = re.match(r"D\*_p (\S+)\s+a ([+-]):\s+\|a\|_max (\S+)", ln)
        if m:
            out[(m.group(1), m.group(2))] = m.group(3)
        m = re.match(r"a = 0: .*against the stored rows: (.*) ->", ln)
        if m:
            out["a0"] = m.group(1)
    return out


def items(d):
    tc, qd, eg, fo = track_c(d), qd_rem(d), eeg(d), fold(d)
    rows = []
    for D, docs in (("250", "README.md:551-552, notes/LARGE_D_WALL.md:623,1512"), ("300", "README.md:552, notes/LARGE_D_WALL.md:624,1513"),
                    ("400", "README.md:552, notes/LARGE_D_WALL.md:625,1513"), ("inf", "README.md:553, notes/LARGE_D_WALL.md:626,1514, notes/QUADRATIC_FORMULA.md:260")):
        v, e = tc[D]
        n = 10 if D == "inf" else 12
        rows.append((f"series Delta at D {D}", docs, f"{float(v):.{n}f}"))
        rows.append((f"series E at D {D}", docs, SIG(e, 3)))
    for model, key in (("1/D deg 18", "D<=67.77 1/D deg 18"), ("1/D deg 20", "D<=67.77 1/D deg 20"), ("1/n deg 20", "D<=67.77 1/n deg 20")):
        for D in ("68.5", "71", "73"):
            rows.append((f"qd - series, {model}, D {D}", "notes/QUAD_DOUBLE.md:954-958", SIG(qd[model][D], 2) if D in qd[model] else "n/a"))
    for D in ("70", "100", "150", "175", "200"):
        a, b = eg[D + ".0"]
        rows.append((f"chain - fit, d16, D {D}", "notes/LARGE_D_BASICS.md:6.2 table", SIG(a, 2)))
        rows.append((f"chain - fit, d18, D {D}", "notes/LARGE_D_BASICS.md:6.2 table", SIG(b, 2)))
    rows.append(("fit limit d18", "eeg_gap.txt line 1", eg["limit"][1]))
    for D in ("259.903",):
        for s in "+-":
            rows.append((f"fold bound |a|max, D*_p {D}, a {s}", "notes/LARGE_D_WALL.md:665; README.md:2028", SIG(fo[(D, s)], 2)))
    rows.append(("a = 0 against the stored rows", "notes/LARGE_D_WALL.md:674 (7e-17)", fo["a0"]))
    return rows


def main(argv):
    pos = [a for a in argv if not a.startswith("--")]
    same = "--mutate=same" in argv
    old, new = items(pos[0]), items(pos[0] if same else pos[1])
    moved = 0
    print(f"{'item':<42}{'old':>16}{'new':>16}  moves  where quoted")
    for (name, doc, o), (_, _, n) in zip(old, new):
        mv = o != n
        moved += mv
        print(f"{name:<42}{o[:16]:>16}{n[:16]:>16}  {'MOVES' if mv else '-':<6} {doc}")
    print(f"{moved} of {len(old)} items move")
    if same:
        return 1 if moved else 0
    return 0


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1:]))
