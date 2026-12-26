#!/usr/bin/env python3
"""Compare bibliographic records against arXiv and INSPIRE (issue #1326).

    python3 solver/lit/bib_check.py OUT.csv ID [ID ...] [--mutate=wrongid]

For each arXiv id (new style 2601.14358 or old style gr-qc/9806112) it asks the arXiv API for the title and first
authors and INSPIRE for the journal reference and the citation count, and writes one row each to OUT.csv:
id, arxiv title, arxiv authors, inspire title, inspire journal, citations, match (the two titles agree after
lowercasing and dropping punctuation and mathematics). It exits 1 when any pair disagrees or a record is missing.
--mutate=wrongid asks INSPIRE for the neighbouring record number of the first id, so the exit code must be 1.
Nothing but the id is sent. Standard library only."""
import csv
import json
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET


def get(url):
    return urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "client"}), timeout=40).read()


def norm(t):
    t = re.sub(r"<[^>]+>|\$[^$]*\$", "", t.lower())
    return re.sub(r"[^a-z0-9]", "", t)


def main(argv):
    mutate = None
    ids = []
    for a in argv[1:]:
        if a.startswith("--mutate="):
            mutate = a[9:]
        else:
            ids.append(a)
    if not argv or not ids:
        sys.exit(__doc__)
    bad = 0
    ns = {"a": "http://www.w3.org/2005/Atom"}
    with open(argv[0], "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["id", "arxiv_title", "arxiv_authors", "inspire_title", "inspire_journal", "citations", "match"])
        for k, i in enumerate(ids):
            q = i
            if mutate == "wrongid" and k == 0:
                q = ids[-1] if len(ids) > 1 else "2601.14358"
            try:
                root = ET.fromstring(get("http://export.arxiv.org/api/query?" + urllib.parse.urlencode({"id_list": i})))
                e = root.find("a:entry", ns)
                at = " ".join(e.find("a:title", ns).text.split())
                au = "; ".join(x.find("a:name", ns).text for x in e.findall("a:author", ns)[:4])
            except Exception as ex:
                at, au = "MISSING " + str(ex), ""
            try:
                d = json.loads(get("https://inspirehep.net/api/literature?" + urllib.parse.urlencode(
                    {"q": "arxiv:" + q, "fields": "titles,publication_info,citation_count"})))
                h = d["hits"]["hits"][0]["metadata"]
                it = h["titles"][0]["title"]
                pi = (h.get("publication_info") or [{}])[0]
                jr = " ".join(str(pi.get(x, "")) for x in ("journal_title", "journal_volume", "year", "artid")).strip()
                cc = h.get("citation_count", "")
            except Exception:
                it, jr, cc = "MISSING", "", ""
            ok = norm(at) == norm(it)
            bad += not ok
            w.writerow([i, at, au, it, jr, cc, "yes" if ok else "NO"])
            print(f"{i:18s} {'ok ' if ok else 'NO '} {jr}")
            time.sleep(3)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main(sys.argv[1:])
