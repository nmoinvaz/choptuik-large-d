#!/usr/bin/env python3
"""Check that each quotation in the addendum of issue #1326 occurs in the TeX of its source.

    python3 -I solver/lit/quote_check.py SRCDIR QUOTES.tsv [--mutate=alter]

QUOTES.tsv has one line per quotation: arXiv id, a tab, the quotation. SRCDIR holds the folders written by
tex_fetch.py. Both sides are reduced to lowercase letters and digits (TeX commands, $, braces, ~, punctuation and
spaces dropped), so a quotation with its mathematics written as Unicode must be given without symbols. Prints one
line per quotation and exits 1 when any is not found. --mutate=alter inserts the word "never" into the first
quotation, so the exit code must be 1. Standard library only."""
import gzip
import io
import os
import re
import sys
import tarfile


def source_text(srcdir, aid):
    d = os.path.join(srcdir, aid.replace("/", "_"), "eprint.bin")
    data = open(d, "rb").read()
    try:
        with tarfile.open(fileobj=io.BytesIO(data)) as t:
            s = " ".join(t.extractfile(m).read().decode("utf8", "replace") for m in t.getmembers()
                         if m.isfile() and m.name.endswith((".tex", ".bbl")))
    except tarfile.TarError:
        s = gzip.decompress(data).decode("utf8", "replace")
    return s


def flat(s):
    s = re.sub(r"(?m)(?<!\\)%.*$", "", s)
    s = re.sub(r"\\[a-zA-Z]+\*?", "", s)
    return re.sub(r"[^a-z0-9]", "", s.lower())


def main(argv):
    mutate = None
    pos = []
    for a in argv:
        if a.startswith("--mutate="):
            mutate = a[9:]
        else:
            pos.append(a)
    if len(pos) != 2:
        sys.exit(__doc__)
    srcdir, qfile = pos
    bad = 0
    cache = {}
    for k, line in enumerate(open(qfile, encoding="utf8")):
        line = line.rstrip("\n")
        if not line.strip():
            continue
        aid, q = line.split("\t", 1)
        if mutate == "alter" and k == 0:
            q = q.replace(" ", " never ", 1)
        if aid not in cache:
            cache[aid] = flat(source_text(srcdir, aid))
        ok = flat(q) in cache[aid]
        bad += not ok
        print(("ok     " if ok else "MISSING"), aid, q[:70])
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main(sys.argv[1:])
