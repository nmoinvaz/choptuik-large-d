#!/usr/bin/env python3
"""Download arXiv e-prints into separate empty folders and print the lines that match a word list (issue #1326).

    python3 -I solver/lit/tex_fetch.py SRCDIR ARXIVID [ARXIVID ...] [--words=REGEX] [--width=N]

For each id the e-print is saved to SRCDIR/<id with / as _>/ and unpacked there (a tar or gzip; members that
leave the folder are refused). Nothing downloaded is run. The TeX files are joined, comments are cut, and every
sentence that matches --words is printed with its file and character offset. Free route only (arxiv.org, no sign-in).
The default words are those of the issue: several, excited, countable, infinitely many, second solution, unique,
unstable and growing modes. Prints "NO SOURCE" when the id has no e-print (a PDF-only paper). Standard library only."""
import gzip
import io
import os
import re
import sys
import tarfile
import time
import urllib.request

DEFAULT = (r"several|excited|countabl|infinitely many|infinite (family|sequence|number|tower)|second (solution|echo|critical)|"
           r"other (solution|echoing)|more than one|unique|uniqueness|unstable mode|growing mode|higher[- ]dimension|"
           r"large[- ]\$?D|curve|heat equation|Minkowski plane|lightlike|first (one|such|time)|to our knowledge|"
           r"we (are not aware|know of no)|new (solution|family)")


def fetch(srcdir, aid):
    d = os.path.join(srcdir, aid.replace("/", "_"))
    os.makedirs(d, exist_ok=True)
    raw = os.path.join(d, "eprint.bin")
    if not os.path.exists(raw):
        req = urllib.request.Request("https://arxiv.org/e-print/" + aid, headers={"User-Agent": "client"})
        with urllib.request.urlopen(req, timeout=60) as r:
            data = r.read()
        with open(raw, "wb") as f:
            f.write(data)
        time.sleep(3)
    data = open(raw, "rb").read()
    texts = []
    try:
        with tarfile.open(fileobj=io.BytesIO(data)) as t:
            for m in t.getmembers():
                p = os.path.normpath(m.name)
                if m.isfile() and m.name.endswith(".tex") and not p.startswith("..") and not os.path.isabs(p):
                    texts.append((m.name, t.extractfile(m).read().decode("utf8", "replace")))
    except tarfile.TarError:
        try:
            body = gzip.decompress(data)
        except OSError:
            body = data
        if body[:4] == b"%PDF":
            return None
        texts.append(("main", body.decode("utf8", "replace")))
    return texts


def clean(s):
    s = re.sub(r"(?m)(?<!\\)%.*$", "", s)
    return re.sub(r"\s+", " ", s)


def main(argv):
    words, width = DEFAULT, 160
    ids = []
    for a in argv[1:]:
        if a.startswith("--words="):
            words = a[8:]
        elif a.startswith("--width="):
            width = int(a[8:])
        else:
            ids.append(a)
    if not ids:
        sys.exit(__doc__)
    pat = re.compile(words, re.I)
    for aid in ids:
        try:
            texts = fetch(argv[0], aid)
        except Exception as e:
            print(f"=== {aid}: FAILED {e}")
            continue
        if not texts:
            print(f"=== {aid}: NO SOURCE")
            continue
        n = sum(len(clean(t)) for _, t in texts)
        print(f"=== {aid}: {len(texts)} tex files, {n} characters")
        for name, t in texts:
            c = clean(t)
            last = -10**9
            for m in pat.finditer(c):
                if m.start() - last < width:
                    continue
                last = m.start()
                lo = max(0, m.start() - width)
                print(f"  [{name}@{m.start()}] ...{c[lo:m.end() + width]}...")


if __name__ == "__main__":
    main(sys.argv[1:])
