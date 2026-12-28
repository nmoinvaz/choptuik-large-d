#!/usr/bin/env python3
"""Check the year, journal, volume and first page of a reading list against INSPIRE and Crossref (issue #1326, litlaw).

    python3 solver/lit/ref_list_check.py OUT.csv [--mutate=planted]

The list is READING below. An entry with an arXiv id is looked up on INSPIRE (publication_info); one with a DOI on
Crossref. A field that the record has must equal the list's; a record without a journal (a preprint or a thesis) must
have an empty list entry. Writes one row per entry to OUT.csv (key, list, record, verdict) and exits 1 when any entry
differs or a record is missing. --mutate=planted appends a false entry (the right id of Lechner et al. with the year
2003 and the journal Phys.Rev.Lett.), so the exit code must be 1. Only the id or DOI is sent. Standard library only."""
import csv
import json
import sys
import time
import urllib.parse
import urllib.request

# key, year, journal, volume, first page; key is "arxiv:ID" or "doi:DOI". Empty journal: no journal version expected.
READING = [
    ("arxiv:gr-qc/0112008", "2002", "Phys.Rev.D", "65", "081501"),
    ("arxiv:gr-qc/0512136", "2006", "Class.Quant.Grav.", "23", "S299"),
    ("arxiv:gr-qc/0507009", "", "", "", ""),
    ("doi:10.1515/crelle-2013-0054", "2015", "Journal für die reine und angewandte Mathematik (Crelles Journal)", "2015", "209"),
    ("arxiv:1807.10283", "2018", "JHEP", "11", "106"),
    ("arxiv:gr-qc/0608102", "2006", "Phys.Rev.Lett.", "97", "131101"),
    ("arxiv:gr-qc/0006034", "2000", "Phys.Rev.D", "62", "084031"),
    ("arxiv:gr-qc/0201046", "2002", "Class.Quant.Grav.", "19", "3309"),
    ("arxiv:math-ph/0206004", "2002", "Acta Phys.Polon.B", "33", "1893"),
    ("arxiv:0905.3834", "2010", "Nonlinearity", "23", "225"),
    ("arxiv:gr-qc/9908046", "2000", "Phys.Rev.D", "61", "084006"),
    ("arxiv:2003.11394", "2020", "Rev.Mod.Phys.", "92", "045005"),
    ("arxiv:gr-qc/0507088", "2005", "Class.Quant.Grav.", "22", "5355"),
    ("arxiv:hep-th/0502034", "2005", "Phys.Rev.D", "71", "124005"),
    ("arxiv:2602.10185", "2026", "SciPost Phys.", "20", "176"),
    ("arxiv:2601.14358", "2026", "Phys.Rev.Lett.", "136", "191401"),
    ("arxiv:2611.07007", "", "", "", ""),
    ("doi:10.1002/sapm1991852129", "1991", "Studies in Applied Mathematics", "85", "129"),
    ("doi:10.1098/rspa.1958.0085", "1958", "Proceedings of the Royal Society of London. Series A. Mathematical and Physical Sciences", "245", "312"),
    ("doi:10.1103/PhysRevLett.56.2036", "1986", "Physical Review Letters", "56", "2036"),
    ("arxiv:2101.05816", "2021", "Class.Quant.Grav.", "38", "115004"),
    ("doi:10.1103/PhysRevD.24.839", "1981", "Physical Review D", "24", "839"),
    ("arxiv:gr-qc/9805043", "1998", "Phys.Rev.D", "58", "084015"),
    ("doi:10.1088/0951-7715/28/5/1229", "2015", "Nonlinearity", "28", "1229"),
    ("doi:10.1017/s0956792599003848", "1999", "European Journal of Applied Mathematics", "10", "513"),
    ("doi:10.1103/PhysRevA.37.1270", "1988", "Physical Review A", "37", "1270"),
    ("doi:10.1098/rspa.1989.0018", "1989", "Proceedings of the Royal Society of London. A. Mathematical and Physical Sciences", "422", "7"),
]
PLANTED = ("arxiv:gr-qc/0112008", "2003", "Phys.Rev.Lett.", "65", "081501")


def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "client"})
    return json.loads(urllib.request.urlopen(req, timeout=40).read())


def record(key):
    kind, ident = key.split(":", 1)
    time.sleep(1)
    if kind == "arxiv":
        d = get("https://inspirehep.net/api/arxiv/" + urllib.parse.quote(ident, safe="/") + "?fields=publication_info")
        pi = (d.get("metadata", {}).get("publication_info") or [{}])[0]
        if not pi.get("journal_title"):
            return ("", "", "", "")
        page = pi.get("page_start") or pi.get("artid") or ""
        return (str(pi.get("year", "")), pi["journal_title"], str(pi.get("journal_volume", "")), page)
    m = get("https://api.crossref.org/works/" + urllib.parse.quote(ident, safe="/"))["message"]
    dp = (m.get("published-print") or m.get("issued"))["date-parts"][0][0]
    page = (m.get("page") or m.get("article-number") or "").split("-")[0]
    return (str(dp), m["container-title"][0], str(m.get("volume", "")), page)


def main(argv):
    if not argv:
        sys.exit(__doc__)
    out, mutate = argv[0], None
    for a in argv[1:]:
        if a.startswith("--mutate="):
            mutate = a[9:]
    rows = list(READING) + ([PLANTED] if mutate == "planted" else [])
    bad = 0
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["key", "list", "record", "verdict"])
        for key, y, j, v, p in rows:
            try:
                rec = record(key)
            except Exception as e:
                w.writerow([key, f"{y}|{j}|{v}|{p}", f"ERROR {e}", "MISSING"])
                print("MISSING", key, e)
                bad += 1
                continue
            ok = (y, j, v, p) == rec
            w.writerow([key, f"{y}|{j}|{v}|{p}", "|".join(rec), "ok" if ok else "DIFFERS"])
            print(("ok     " if ok else "DIFFERS"), key, (y, j, v, p), "record:", rec)
            bad += not ok
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main(sys.argv[1:])
