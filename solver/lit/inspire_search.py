#!/usr/bin/env python3
"""Keyword searches on INSPIRE for issue #1326 (not citation lists): who writes about more than one echoing solution.

    python3 solver/lit/inspire_search.py OUTDIR [--mutate=badquery]

Writes OUTDIR/inspire_search.csv (query, recid, arxiv, year, title, abstract, citations) and appends to
OUTDIR/inspire_search_ledger.csv (date, query, total hits, rows kept; INSPIRE's `total` counts all hits, at most 100
rows are kept per query). No name, project or address is sent. A control query that must find at
least 10 records (Choptuik and scalar field) runs first; the script exits 1 when it does not, and --mutate=badquery
replaces it by a string that matches nothing, so the exit code must be 1. Standard library only."""
import csv
import json
import os
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

SS = '(abstracts.value:"self-similar" or abstracts.value:selfsimilar or abstracts.value:"self-similarity")'
DSS = '(abstracts.value:"discretely self-similar" or abstracts.value:"discretely selfsimilar" or abstracts.value:"discrete self-similarity" or abstracts.value:echoing)'
SCAL = '(abstracts.value:"scalar field" or abstracts.value:"massless scalar" or abstracts.value:"Einstein-scalar" or abstracts.value:"Choptuik")'
MORE = '(abstracts.value:excited or abstracts.value:countable or abstracts.value:"infinitely many" or abstracts.value:"infinite family" or abstracts.value:"infinite number" or abstracts.value:"several solutions" or abstracts.value:"second solution" or abstracts.value:"family of solutions" or abstracts.value:"more than one")'
QUERIES = [
    DSS + ' and ' + MORE,
    DSS + ' and ' + SCAL + ' and ' + MORE,
    SS + ' and ' + SCAL + ' and ' + MORE,
    SS + ' and ' + SCAL + ' and (abstracts.value:"higher dimension*" or abstracts.value:"every dimension" or abstracts.value:"all dimensions" or abstracts.value:"large D" or abstracts.value:"arbitrary dimension" or abstracts.value:"d dimensions" or abstracts.value:"N dimensions")',
    DSS + ' and (abstracts.value:"existence" or abstracts.value:"proof" or abstracts.value:"computer-assisted" or abstracts.value:"rigorous")',
    SS + ' and (abstracts.value:"computer-assisted" or abstracts.value:"computer assisted" or abstracts.value:"interval arithmetic") and (abstracts.value:Einstein or abstracts.value:gravity or abstracts.value:collapse)',
    '(abstracts.value:"critical collapse" or abstracts.value:"Choptuik") and (abstracts.value:"large D" or abstracts.value:"infinite dimension*" or abstracts.value:"infinitely many dimensions" or abstracts.value:"large number of dimensions")',
    '(abstracts.value:"mean curvature flow" or abstracts.value:"curve shortening") and (abstracts.value:"gravitational collapse" or abstracts.value:Einstein or abstracts.value:"critical collapse")',
    '(abstracts.value:"heat equation") and (abstracts.value:"large D" or abstracts.value:"large dimension") and abstracts.value:scalar',
    SS + ' and ' + SCAL + ' and (abstracts.value:"unstable mode*" or abstracts.value:"growing mode*") and (abstracts.value:family or abstracts.value:families or abstracts.value:sequence)',
    '(abstracts.value:"critical collapse" or abstracts.value:Choptuik) and (abstracts.value:"Minkowski plane" or abstracts.value:"curve")',
]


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
    q = 'abstracts.value:Choptuik and abstracts.value:scalar'
    if mutate == "badquery":
        q = 'abstracts.value:"qzxjvk wqpzmx"'
    url = "https://inspirehep.net/api/literature?" + urllib.parse.urlencode({"q": q, "size": 1})
    total = json.load(urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "client"}), timeout=40))["hits"]["total"]
    print("control hits", total)
    if total < 10:
        sys.exit(1)
    with open(os.path.join(out, "inspire_search.csv"), "w", newline="") as f, \
            open(os.path.join(out, "inspire_search_ledger.csv"), "a", newline="") as lg:
        w, lw = csv.writer(f), csv.writer(lg)
        w.writerow(["query", "recid", "arxiv", "year", "title", "abstract", "citations"])
        for q in QUERIES:
            url = "https://inspirehep.net/api/literature?" + urllib.parse.urlencode(
                {"q": q, "size": 100, "sort": "mostrecent",
                 "fields": "control_number,titles,abstracts,arxiv_eprints,earliest_date,citation_count"})
            req = urllib.request.Request(url, headers={"User-Agent": "client"})
            try:
                d = json.load(urllib.request.urlopen(req, timeout=40))
            except Exception as e:
                lw.writerow([datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M"), q, "FAILED " + str(e), 0])
                continue
            n = 0
            for h in d["hits"]["hits"]:
                m = h["metadata"]
                w.writerow([q, h["id"], (m.get("arxiv_eprints") or [{}])[0].get("value", ""),
                            (m.get("earliest_date") or "")[:4], m["titles"][0]["title"].replace("\n", " "),
                            " ".join(a["value"] for a in (m.get("abstracts") or [])[:1]).replace("\n", " "),
                            m.get("citation_count", "")])
                n += 1
            lw.writerow([datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M"), q, d["hits"]["total"], n])
            print(f"{d['hits']['total']:5d} {n:4d} {q}", flush=True)
            time.sleep(1)


if __name__ == "__main__":
    main(sys.argv[1:])
