#!/usr/bin/env python3
"""Searches on the curve-shortening side of the D = infinity picture (issue #1326, statement S5).

    python3 solver/lit/curve_search.py OUTDIR [--mutate=badquery]

Runs a fixed list of queries against the arXiv API (export.arxiv.org) and the Semantic Scholar search API, and writes
OUTDIR/curve_search.csv (query, source, arxiv id, year, title, abstract) and OUTDIR/curve_ledger.csv (date, source,
query, rows). No name, project or address is sent. Semantic Scholar is rate limited: a 429 is logged as a count of -1.
A control query ("curve shortening" in the arXiv API) must return at least 10 rows,
else the run exits 1; --mutate=badquery replaces it by a string that matches nothing, so the exit code must be 1.
Standard library only."""
import csv
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone

QUERIES = [
    ('"curve shortening" AND "Minkowski plane"', None),
    ('"mean curvature flow" AND "Minkowski plane"', None),
    ('"Lorentzian" AND "curve shortening flow"', None),
    ('"Abresch-Langer"', None),
    ('"rotating soliton" AND "curve shortening"', None),
    ('"linear stability" AND "curve shortening flow" AND "self-similar"', None),
    ('"spacelike curve" AND "mean curvature flow" AND "Lorentz-Minkowski"', None),
    ('"Morse index" AND "Abresch-Langer"', None),
    ('"eigenvalue" AND "curve shortening" AND "Abresch"', None),
    ('"discretely self-similar" AND "curve shortening"', None),
    ('"Minkowski plane" AND "self-similar" AND "curvature flow"', None),
    ('"large D" AND "critical collapse" AND "curve"', None),
    ('"heat equation" AND "critical collapse" AND "large D"', None),
    ('"timelike" AND "curve shortening flow" AND "Minkowski"', None),
]
UA = "client"


def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=40) as r:
        return r.read()


def log(out, src, q, n):
    with open(os.path.join(out, "curve_ledger.csv"), "a", newline="") as f:
        csv.writer(f).writerow([datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M"), src, q, n])


def arxiv(q):
    s = "all:" + re.sub(r'\s+AND\s+', ' AND all:', q)
    url = "http://export.arxiv.org/api/query?" + urllib.parse.urlencode({"search_query": s, "max_results": 40,
                                                                       "sortBy": "relevance"})
    root = ET.fromstring(get(url))
    ns = {"a": "http://www.w3.org/2005/Atom"}
    rows = []
    for e in root.findall("a:entry", ns):
        rid = e.find("a:id", ns).text.rsplit("/abs/", 1)[1]
        rows.append([rid, e.find("a:published", ns).text[:4], " ".join(e.find("a:title", ns).text.split()),
                     " ".join(e.find("a:summary", ns).text.split())])
    return rows


def s2(q):
    plain = q.replace('"', "").replace(" AND ", " ")
    url = "https://api.semanticscholar.org/graph/v1/paper/search?" + urllib.parse.urlencode(
        {"query": plain, "limit": 30, "fields": "title,abstract,year,externalIds"})
    d = json.loads(get(url))
    return [[(x.get("externalIds") or {}).get("ArXiv", ""), x.get("year", ""), (x.get("title") or ""),
             (x.get("abstract") or "").replace("\n", " ")] for x in d.get("data", [])]


def main(argv):
    mutate = None
    pos = []
    for a in argv:
        if a.startswith("--mutate="):
            mutate = a[9:]
        else:
            pos.append(a)
    if len(pos) != 1:
        sys.exit(__doc__)
    out = pos[0]
    os.makedirs(out, exist_ok=True)
    cq = '"qzxjvk" AND "wqpzmx"' if mutate == "badquery" else '"curve shortening flow"'
    n = len(arxiv(cq))
    print("control rows", n)
    if n < 10:
        sys.exit(1)
    with open(os.path.join(out, "curve_search.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["query", "source", "arxiv", "year", "title", "abstract"])
        for q, _ in QUERIES:
            for src, fn in (("arxiv", arxiv), ("s2", s2)):
                try:
                    rows = fn(q)
                except Exception as e:
                    log(out, src, q, -1)
                    print(src, q, "FAILED", e, flush=True)
                    time.sleep(5)
                    continue
                for r in rows:
                    w.writerow([q, src] + r)
                log(out, src, q, len(rows))
                print(f"{src:6s} {len(rows):3d} {q}", flush=True)
                time.sleep(4)


if __name__ == "__main__":
    main(sys.argv[1:])
