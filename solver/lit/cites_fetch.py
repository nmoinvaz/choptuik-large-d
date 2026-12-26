#!/usr/bin/env python3
"""Forward citation lists for issue #1326, from INSPIRE, OpenAlex and Semantic Scholar.

    python3 solver/lit/cites_fetch.py OUTDIR [--only TAG,TAG] [--sources inspire,openalex,s2]

Writes OUTDIR/<source>_<tag>.csv (one row per citing work: id, arxiv, doi, year, title, first authors, abstract,
journal) and appends one line per request to OUTDIR/ledger.csv (date, source, query, count). The requests carry no
name, project or e-mail address: the user agent is "client" and there is no mailto parameter.
Standard library only. The three sites need network access."""
import csv
import json
import os
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

UA = "client"

# tag: (INSPIRE query for the cited work, arXiv id for OpenAlex and Semantic Scholar)
INSPIRE = {
    "rozali_way": ("arxiv:1807.10283", "1807.10283"),
    "reiterer_trubowitz": ("arxiv:1203.3766", "1203.3766"),
    "eeg_2601": ("arxiv:2601.14358", "2601.14358"),
    "eegj_2602": ("arxiv:2602.10185", "2602.10185"),
    "clark_pimentel_2504": ("arxiv:2504.10590", "2504.10590"),
    "clark_pimentel_2612_11914": ("arxiv:2612.11914", "2612.11914"),
    "clark_pimentel_2612_11918": ("arxiv:2612.11918", "2612.11918"),
    "clark_pimentel_2612_11898": ("arxiv:2612.11898", "2612.11898"),
    "bizon_wasserman_2002": ("arxiv:gr-qc/0201046", "gr-qc/0201046"),
    "bizon_wasserman_2000": ("arxiv:gr-qc/0006034", "gr-qc/0006034"),
    "bizon_cmp2000": ("arxiv:math-ph/9910026", "math-ph/9910026"),
    "bizon_tabor_ym": ("arxiv:math-ph/0105016", "math-ph/0105016"),
    "bizon_breitenlohner": ("arxiv:0905.3834", "0905.3834"),
    "bizon_glogic_wasserman": ("arxiv:2602.00345", "2602.00345"),
    "bizon_chmaj_schmidt_2005": ("arxiv:gr-qc/0506074", "gr-qc/0506074"),
    "bizon_chmaj_schmidt_2006": ("arxiv:gr-qc/0608102", "gr-qc/0608102"),
    "liebling_9805043": ("arxiv:gr-qc/9805043", "gr-qc/9805043"),
    "brady_1995": ("arxiv:gr-qc/9409035", "gr-qc/9409035"),
    "christodoulou_1994": ("recid:391017", None),
    "gundlach_1997": ("arxiv:gr-qc/9604019", "gr-qc/9604019"),
    "zhao_1503_inspire": ("arxiv:1503.00666", None),
    "frolov_1999": ("arxiv:gr-qc/9806112", "gr-qc/9806112"),
    "soda_hirata_1996": ("arxiv:gr-qc/9605023", "gr-qc/9605023"),
    "gundlach_1995_prl": ("arxiv:gr-qc/9507054", "gr-qc/9507054"),
    "guo_hadzic_jang_naked": ("arxiv:2112.10826", "2112.10826"),
    "glogic_hilditch_wallauch": ("arxiv:2512.16623", "2512.16623"),
    "garfinkle_gundlach": ("arxiv:gr-qc/0205107", "gr-qc/0205107"),
    "hirschmann_eardley": ("arxiv:gr-qc/9506078", "gr-qc/9506078"),
}
# works INSPIRE does not index: OpenAlex and Semantic Scholar only
OTHER = {
    "halldorsson": "1212.0276",
    "baldauf_sun": "1808.03936",
    "zhao_1503": "1503.00666",
    "bizon_chmaj_tabor": "math-ph/9912009",
    "bizon_maison_wasserman": "math/0702156",
}
FIELDS = ["id", "arxiv", "doi", "year", "title", "authors", "abstract", "journal", "cites"]


def get(url, tries=4):
    for k in range(tries):
        req = urllib.request.Request(url, headers={"User-Agent": UA})
        try:
            with urllib.request.urlopen(req, timeout=25) as r:
                return json.load(r)
        except Exception as e:
            code = getattr(e, "code", None)
            if k == tries - 1 or (code == 429 and "openalex" in url):
                raise
            time.sleep(8 * (k + 1) if code == 429 else 3)


def log(out, source, query, count):
    with open(os.path.join(out, "ledger.csv"), "a", newline="") as f:
        csv.writer(f).writerow([datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M"), source, query, count])


def write(out, source, tag, rows):
    with open(os.path.join(out, f"{source}_{tag}.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, FIELDS)
        w.writeheader()
        w.writerows(rows)


def recid(out, q):
    if q.startswith("recid:"):
        return q[6:]
    d = get("https://inspirehep.net/api/literature?" + urllib.parse.urlencode({"q": q, "fields": "control_number,titles"}))
    hits = d["hits"]["hits"]
    log(out, "inspire", q, f"{len(hits)} record(s): {hits[0]['id'] if hits else ''}")
    if len(hits) != 1:
        raise RuntimeError(f"{q} found {len(hits)} records")
    time.sleep(0.6)
    return hits[0]["id"]


def inspire(out, tag, q):
    q = "recid:" + recid(out, q)
    rows, page = [], 1
    fields = "control_number,titles,abstracts,arxiv_eprints,dois,authors.full_name,earliest_date,publication_info,citation_count"
    total = None
    while True:
        url = ("https://inspirehep.net/api/literature?" + urllib.parse.urlencode(
            {"q": f"refersto:{q}", "size": 250, "page": page, "fields": fields, "sort": "mostrecent"}))
        d = get(url)
        total = d["hits"]["total"]
        for h in d["hits"]["hits"]:
            m = h["metadata"]
            pi = (m.get("publication_info") or [{}])[0]
            jr = " ".join(str(pi.get(k, "")) for k in ("journal_title", "journal_volume", "year", "artid")).strip()
            rows.append({
                "id": h["id"],
                "arxiv": (m.get("arxiv_eprints") or [{}])[0].get("value", ""),
                "doi": (m.get("dois") or [{}])[0].get("value", ""),
                "year": (m.get("earliest_date") or "")[:4],
                "title": m["titles"][0]["title"].replace("\n", " "),
                "authors": "; ".join(a["full_name"] for a in (m.get("authors") or [])[:3]),
                "abstract": " ".join(a["value"] for a in (m.get("abstracts") or [])[:1]).replace("\n", " "),
                "journal": jr,
                "cites": m.get("citation_count", ""),
            })
        if len(rows) >= total or not d["hits"]["hits"]:
            break
        page += 1
        time.sleep(0.6)
    log(out, "inspire", f"refersto:{q}", f"{len(rows)} of {total}")
    write(out, "inspire", tag, rows)
    time.sleep(0.6)
    return len(rows)


def inv_abstract(ia):
    if not ia:
        return ""
    pos = {}
    for w, ps in ia.items():
        for p in ps:
            pos[p] = w
    return " ".join(pos[k] for k in sorted(pos))


def openalex(out, tag, arx):
    doi = "10.48550/arxiv." + arx
    w = get(f"https://api.openalex.org/works/doi:{doi}?select=id,title,cited_by_count")
    wid = w["id"].rsplit("/", 1)[1]
    rows, cursor = [], "*"
    while cursor:
        url = ("https://api.openalex.org/works?" + urllib.parse.urlencode(
            {"filter": f"cites:{wid}", "per-page": 200, "cursor": cursor,
             "select": "id,doi,title,publication_year,authorships,abstract_inverted_index,primary_location,ids,cited_by_count"}))
        d = get(url)
        for x in d["results"]:
            pl = (x.get("primary_location") or {}).get("source") or {}
            doi_ = (x.get("doi") or "").replace("https://doi.org/", "")
            ar = ""
            if doi_.lower().startswith("10.48550/arxiv."):
                ar = doi_[15:]
            rows.append({
                "id": x["id"].rsplit("/", 1)[1], "arxiv": ar, "doi": doi_, "year": x.get("publication_year", ""),
                "title": (x.get("title") or "").replace("\n", " "),
                "authors": "; ".join(a["author"]["display_name"] for a in (x.get("authorships") or [])[:3]),
                "abstract": inv_abstract(x.get("abstract_inverted_index")),
                "journal": pl.get("display_name", ""), "cites": x.get("cited_by_count", ""),
            })
        cursor = d["meta"].get("next_cursor")
        if not d["results"]:
            break
        time.sleep(0.3)
    log(out, "openalex", f"cites:{wid} (arXiv:{arx}; the record says {w['cited_by_count']})", len(rows))
    write(out, "openalex", tag, rows)
    return len(rows)


def s2(out, tag, arx):
    rows, offset = [], 0
    while True:
        url = (f"https://api.semanticscholar.org/graph/v1/paper/arXiv:{arx}/citations?" + urllib.parse.urlencode(
            {"fields": "title,abstract,year,externalIds,authors,venue,citationCount", "limit": 500, "offset": offset}))
        d = get(url)
        for e in d.get("data", []):
            x = e["citingPaper"]
            ex = x.get("externalIds") or {}
            rows.append({
                "id": x.get("paperId", ""), "arxiv": ex.get("ArXiv", ""), "doi": ex.get("DOI", ""),
                "year": x.get("year", ""), "title": (x.get("title") or "").replace("\n", " "),
                "authors": "; ".join(a["name"] for a in (x.get("authors") or [])[:3]),
                "abstract": (x.get("abstract") or "").replace("\n", " "),
                "journal": x.get("venue", ""), "cites": x.get("citationCount", ""),
            })
        if "next" not in d:
            break
        offset = d["next"]
        time.sleep(3)
    log(out, "s2", f"citations of arXiv:{arx}", len(rows))
    write(out, "s2", tag, rows)
    time.sleep(3)
    return len(rows)


def main(argv):
    if not argv:
        sys.exit(__doc__)
    out = argv[0]
    only = None
    sources = {"inspire", "openalex", "s2"}
    for a in argv[1:]:
        if a.startswith("--only="):
            only = set(a[7:].split(","))
        if a.startswith("--sources="):
            sources = set(a[10:].split(","))
    os.makedirs(out, exist_ok=True)
    jobs = [(t, q, arx) for t, (q, arx) in INSPIRE.items()] + [(t, None, arx) for t, arx in OTHER.items()]
    for tag, q, arx in jobs:
        if only and tag not in only:
            continue
        for src in sorted(sources):
            try:
                if src == "inspire" and q:
                    n = inspire(out, tag, q)
                elif src == "openalex" and arx:
                    n = openalex(out, tag, arx)
                elif src == "s2" and arx:
                    n = s2(out, tag, arx)
                else:
                    continue
                print(f"{tag:32s} {src:9s} {n}", flush=True)
            except Exception as e:
                print(f"{tag:32s} {src:9s} FAILED {e}", flush=True)
                log(out, src, f"{tag}", f"FAILED {e}")


if __name__ == "__main__":
    main(sys.argv[1:])
