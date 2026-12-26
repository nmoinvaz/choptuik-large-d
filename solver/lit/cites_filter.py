#!/usr/bin/env python3
"""Merge and filter the citation lists written by cites_fetch.py (issue #1326).

    python3 solver/lit/cites_filter.py LISTDIR OUTDIR [--mutate=nofilter|swap]

Reads LISTDIR/<source>_<tag>.csv. Writes OUTDIR/all_citing.csv (one row per distinct citing work, with the targets
that it cites and the sources that list it), OUTDIR/kept.csv (the works whose title or abstract names
self-similarity AND one of the second group of words), OUTDIR/counts.csv (per target and source: rows, distinct rows).
A work is the same across sources when it has the same arXiv number or the same normalized title.

--mutate=nofilter keeps every row, so the kept count must equal the total; --mutate=swap tests the two word
groups on the wrong fields. The self test (--selftest) feeds three planted rows and exits 1 when the filter keeps
the wrong ones. Standard library only."""
import csv
import glob
import os
import re
import sys

SELF = re.compile(r"self[- ]?similar|selfsimilar|self[- ]?similarity|discretely self|echoing|similarity (solution|profile|variable)",
                  re.I)
SECOND = re.compile(
    r"several|infinitely many|countabl|infinite (family|number|sequence|set|tower|hierarchy)|famil(y|ies)|excited|"
    r"higher[- ]?(dimension|order|mode)|unstable mode|growing mode|number of unstable|"
    r"large[- ]?D|large dimension|high(er)? dimension|d\s*\\?to\s*\\?infty|infinite dimension|every dimension|"
    r"all dimensions|arbitrary dimension|existence|exist|proof|prove|rigorous|computer[- ]assisted|"
    r"curve|mean curvature|flow|heat equation|discrete(ly)?|sequence|multiple|multiply|ladder|spectrum|"
    r"eigenvalue|linear(ized)? stab|mode stab|critical solution|critical collapse|naked singular", re.I)


def norm(t):
    return re.sub(r"[^a-z0-9]", "", re.sub(r"<[^>]+>", "", t.lower()))[:90]


def rows_of(listdir):
    for fn in sorted(glob.glob(os.path.join(listdir, "*_*.csv"))):
        base = os.path.basename(fn)[:-4]
        if base == "ledger":
            continue
        src, tag = base.split("_", 1)
        with open(fn, newline="") as f:
            for r in csv.DictReader(f):
                yield src, tag, r


def keep(r, mutate=None):
    if mutate == "nofilter":
        return True
    ta = r["title"] + " " + r["abstract"]
    if mutate == "swap":
        return bool(SECOND.search(r["title"])) and bool(SELF.search(r["abstract"]))
    return bool(SELF.search(ta)) and bool(SECOND.search(ta))


def merge(listdir):
    works, counts = {}, {}
    for src, tag, r in rows_of(listdir):
        key = ("a" + r["arxiv"].lower()) if r["arxiv"] else "t" + norm(r["title"])
        tk = "t" + norm(r["title"])
        w = works.get(key) or works.get(tk)
        if w is None:
            w = {"row": r, "targets": set(), "sources": set()}
            works[key] = w
            works[tk] = w
        elif len(r["abstract"]) > len(w["row"]["abstract"]):
            w["row"] = dict(r, arxiv=w["row"]["arxiv"] or r["arxiv"])
        w["targets"].add(tag)
        w["sources"].add(src)
        counts[(tag, src)] = counts.get((tag, src), 0) + 1
    seen, out = set(), []
    for w in works.values():
        if id(w) in seen:
            continue
        seen.add(id(w))
        out.append(w)
    return out, counts


def selftest():
    planted = [
        {"title": "Infinitely many self-similar solutions of a wave equation", "abstract": ""},
        {"title": "A black hole paper", "abstract": "We study thermodynamics of several black holes"},
        {"title": "Self-similar blowup", "abstract": "A single profile is found."},
    ]
    got = [keep(r) for r in planted]
    return got == [True, False, False]


def main(argv):
    mutate = None
    pos = []
    for a in argv:
        if a.startswith("--mutate="):
            mutate = a[9:]
        elif a == "--selftest":
            ok = selftest()
            print("selftest", "ok" if ok else "FAILED")
            sys.exit(0 if ok else 1)
        else:
            pos.append(a)
    if len(pos) != 2:
        sys.exit(__doc__)
    listdir, outdir = pos
    os.makedirs(outdir, exist_ok=True)
    works, counts = merge(listdir)
    cols = ["year", "arxiv", "title", "authors", "journal", "targets", "sources", "abstract"]
    flat = []
    for w in works:
        r = w["row"]
        flat.append({"year": r["year"], "arxiv": r["arxiv"], "title": r["title"], "authors": r["authors"],
                     "journal": r["journal"], "targets": ";".join(sorted(w["targets"])),
                     "sources": ";".join(sorted(w["sources"])), "abstract": r["abstract"]})
    flat.sort(key=lambda r: (r["year"], r["title"]))
    with open(os.path.join(outdir, "all_citing.csv"), "w", newline="") as f:
        wr = csv.DictWriter(f, cols)
        wr.writeheader()
        wr.writerows(flat)
    kept = [r for r in flat if keep(r, mutate)]
    with open(os.path.join(outdir, "kept.csv"), "w", newline="") as f:
        wr = csv.DictWriter(f, cols)
        wr.writeheader()
        wr.writerows(kept)
    with open(os.path.join(outdir, "counts.csv"), "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["target", "source", "rows"])
        for (tag, src), n in sorted(counts.items()):
            wr.writerow([tag, src, n])
    print(f"distinct citing works {len(flat)}, kept {len(kept)}")
    if mutate == "nofilter" and len(kept) == len(flat):
        sys.exit(1)


if __name__ == "__main__":
    main(sys.argv[1:])
