#!/usr/bin/env python3
"""The log of relations: how one quantity, object or law is tied to another. relations.csv holds it, RELATIONS.md shows it.

    python3 relations.py write                       RELATIONS.md from relations.csv; commit both together
    python3 relations.py check [--graphs=FILE] [--mutate=finding|superseded|source|graph|repeat|long|status|word|claim|reference|stale]
    python3 relations.py selftest                    every mutation must make check fail for its own reason

findings.csv lists results, one sentence each. relations.csv has one row per pair of things, in the last corrected form:
id, topic, thing_a, thing_b, relation (a sentence, with the formula where there is one), kind (law, equality, condition,
bound, order, analogy, coincidence, none), status (the words of AGENTS.md, refuted, open), valid_for, how_well, findings,
graph (identifiers of the project's list of graphs), source (a note, script or table of this repository), asked (yes when
the row answers, or leaves open, a question that the work set out from).

check fails on a finding that does not exist, or that a later one replaced, on a source that is not in the repository, on
a pair that stands there twice in either order, on a text that is too long, on a word that TERMS.md rules out, on a row
that claims more than an open question without a finding, a script or a table, on a reference to a row that does not
exist, and on a RELATIONS.md that write would not make. The form of a graph's identifier is always checked. That it stands
in the list of graphs, and that no newer one replaced it, is checked when that list is there (--graphs, default
../choptuik-large-d-graphs/graphs.csv)."""
import csv
import os
import re
import sys
import textwrap

import check_terms

ROOT = os.path.dirname(os.path.abspath(__file__))
CSV, MD = os.path.join(ROOT, "relations.csv"), os.path.join(ROOT, "RELATIONS.md")
COLUMNS = ["id", "topic", "thing_a", "thing_b", "relation", "kind", "status", "valid_for", "how_well", "findings", "graph",
           "source", "asked"]
KIND = ["law", "equality", "condition", "bound", "order", "analogy", "coincidence", "none"]
STATUS = ["proved", "certified", "checked symbolically", "conditional", "numerical evidence", "conjecture", "open", "refuted"]
LIMIT = {"thing_a": 90, "thing_b": 90, "relation": 300, "valid_for": 130, "how_well": 230}
MUTATIONS = {"finding": "no finding", "superseded": "replaced by", "source": "no file", "graph": "graph", "repeat": "stands twice",
             "long": "characters", "status": "status", "word": "TERMS.md", "claim": "without a finding", "reference": "no row",
             "stale": "stale"}
ROW = re.compile(r"\bR\d{3}\b")


def option(name, default=""):
    return next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith(f"--{name}=")), default)


def rows():
    with open(CSV, newline="", encoding="utf-8") as f:
        r = csv.DictReader(f)
        if r.fieldnames != COLUMNS:
            sys.exit(f"relations.csv: columns {r.fieldnames}, expected {COLUMNS}")
        return list(r)


def key(text):
    return re.sub(r"\W+", " ", text.lower()).strip()


def problems(R, page, graphs):
    findings = {r["id"]: r for r in csv.DictReader(open(os.path.join(ROOT, "findings.csv"), newline="", encoding="utf-8"))}
    words = [(w, check_terms.pattern(w)) for w in check_terms.words()]
    out, pairs, ids = [], {}, {r["id"] for r in R}
    for i, r in enumerate(R, 1):
        say = lambda text: out.append(f"{r['id']}: {text}")
        if r["id"] != f"R{i:03d}":
            say(f"row {i} should be R{i:03d}")
        for c in COLUMNS:
            if not r[c].strip() and c not in ("findings", "graph", "asked"):
                say(f"{c} is empty")
            if len(r[c]) > LIMIT.get(c, 200):
                say(f"{c} has {len(r[c])} characters, at most {LIMIT.get(c, 200)}")
        if r["kind"] not in KIND or r["status"] not in STATUS or r["asked"] not in ("", "yes"):
            say(f"kind {r['kind']!r}, status {r['status']!r} or asked {r['asked']!r} is unknown")
        if r["kind"] == "coincidence" and r["status"] != "refuted":
            say("a coincidence has the status refuted")
        for f in r["findings"].split():
            if f not in findings:
                say(f"no finding {f}")
            elif findings[f]["superseded_by"] or findings[f]["status"] == "retraction":
                say(f"finding {f} is replaced by {findings[f]['superseded_by'] or 'nothing, it is withdrawn'}")
        if not os.path.exists(os.path.join(ROOT, r["source"])):
            say(f"no file {r['source']}")
        if not r["findings"] and r["source"].endswith(".md") and r["status"] not in ("open", "refuted", "conjecture") and r["kind"] != "analogy":
            say(f"status {r['status']} without a finding, a script or a table")
        for g in r["graph"].split():
            if not re.fullmatch(r"[A-Z]\d{3}", g) or graphs and g not in graphs:
                say(f"graph {g} is not in the list")
            elif graphs and graphs[g] != "current":
                say(f"graph {g} is {graphs[g]}")
        for other in ROW.findall(r["relation"] + r["how_well"]):
            if other not in ids:
                say(f"no row {other}")
        pair = frozenset((key(r["thing_a"]), key(r["thing_b"])))
        if pair in pairs:
            say(f"the pair of {pairs[pair]} stands twice")
        pairs.setdefault(pair, r["id"])
        text = " ".join(r[c] for c in ("topic", "thing_a", "thing_b", "relation", "valid_for", "how_well"))
        for w, p in words:
            if p.search(text):
                say(f"TERMS.md rules out {w!r}")
    if page != markdown(R):
        out.append("RELATIONS.md is stale: run relations.py write")
    return out


def graph_list():
    path = option("graphs", os.path.join(ROOT, "..", "choptuik-large-d-graphs", "graphs.csv"))
    if os.path.exists(path):
        return {r["id"]: r["status"] for r in csv.DictReader(open(path, newline="", encoding="utf-8"))}
    return {}


def mutate(R, page, graphs, how):
    R = [dict(r) for r in R]
    first = next(r for r in R if r["findings"] and r["graph"] and r["status"] != "open")
    bare = next(r for r in R if not r["findings"] and r["source"].endswith(".md") and r["status"] == "open")
    change = {"finding": (first, "findings", "F9999"), "superseded": (first, "findings", "F1243"), "source": (first, "source", "notes/NONE.md"),
              "graph": (first, "graph", "Q9999"), "long": (first, "relation", "x" * 301), "status": (first, "status", "certain"),
              "word": (first, "relation", first["relation"] + " " + check_terms.words()[0]), "claim": (bare, "status", "proved"),
              "reference": (first, "how_well", "disagrees with R999")}
    if how in change:
        r, c, v = change[how]
        r[c] = v
    elif how == "repeat":
        R[1]["thing_a"], R[1]["thing_b"] = R[0]["thing_b"].upper(), R[0]["thing_a"]
    elif how != "stale":
        sys.exit(f"unknown mutation {how}")
    return R, page[:-2] if how == "stale" else markdown(R), graphs


def cell(text):
    return text.replace("|", "\\|")


def table(part):
    out = ["| id | between | relation | where and how well | status | findings, graphs |", "|---|---|---|---|---|---|"]
    for r in part:
        found = " ".join(f"[{f}](FINDINGS.md#{f.lower()})" for f in r["findings"].split())
        status = r["status"] if r["kind"] in ("none", "coincidence") else f"{r['kind']}, {r['status']}"
        status += " (asked)" if r["asked"] and r["status"] != "open" else ""
        out.append(f"| <a id=\"{r['id'].lower()}\"></a>{r['id']} | {cell(r['thing_a'])} ↔ {cell(r['thing_b'])} | {cell(r['relation'])} | "
                   f"*{cell(r['valid_for'])}.* {cell(link(r['how_well']))} ([source]({r['source']})) | {status} | {', '.join(x for x in (found, r['graph']) if x)} |")
    return out + [""]


def link(text):
    return ROW.sub(lambda m: f"[{m[0]}](#{m[0].lower()})", text)


def markdown(R):
    wrap = lambda t: textwrap.fill(t, 120, break_long_words=False, break_on_hyphens=False)
    held = [r for r in R if r["status"] not in ("refuted", "open")]
    chance = [r for r in R if r["kind"] == "coincidence"]
    refuted = [r for r in R if r["status"] == "refuted" and r["kind"] != "coincidence"]
    asked, other = ([r for r in R if r["status"] == "open" and (r["asked"] == "yes") == yes] for yes in (True, False))
    clash = [(r, o) for r in R for o in ROW.findall(r["how_well"])]
    count = ", ".join(f"{sum(r['status'] == s for r in held)} {s}" for s in STATUS if any(r["status"] == s for r in held))
    out = ["# Relations", "",
           wrap("How one quantity, object or law of this project is tied to another: one row per pair, in its last corrected form. "
                "[findings.csv](findings.csv) lists the results themselves. This file is made from [relations.csv](relations.csv) by "
                "`python3 relations.py write`; edit the table, not this file. Status words as in [AGENTS.md](AGENTS.md), names as in "
                "[TERMS.md](TERMS.md)."), "",
           wrap(f"{len(R)} relations. {len(held)} hold ({count}). {len(refuted)} ideas were tested and refuted and {len(chance)} matches are chance: "
                f"they stand here so that nobody tries them again. {len(asked) + len(other)} are open. *Asked* marks the "
                f"{sum(r['asked'] == 'yes' for r in R)} rows that answer, or leave open, a question the work set out from."), "",
           wrap("**Letters.** n = D − 2. k is the number of a DSS solution, 1 being Choptuik's, the critical one. Δ is the echoing period, ω = 2π/Δ, "
                "half a period is Δ/2. φ is the field, r the radius, T the proper time left at the center, s = √(D − 1). On the past light cone "
                "g = √2 dφ/d ln r, and x is the mean of g² over a period. At the center F = √2 dφ/d ln T. λ is the rate of a mode per unit of "
                "−ln T, ℓ its angular number. Codes such as L022 name graphs of the project that are not in this repository."), ""]
    topics = list(dict.fromkeys(r["topic"] for r in R))
    out += ["| part | relations that hold |", "|---|---|"]
    anchor = lambda t: re.sub(r"[^\w -]", "", t.lower()).replace(" ", "-")
    lists = [("Relations that disagree with each other", len(clash)), ("Refuted", len(refuted)), ("Coincidences", len(chance)),
             ("Asked, not yet answered", len(asked)), ("Also open", len(other))]
    out += [f"| [{t}](#{anchor(t)}) | {sum(r['topic'] == t for r in held)} |" for t in topics] + [""]
    out += ["| list | rows |", "|---|---|"] + [f"| [{t}](#{anchor(t)}) | {n} |" for t, n in lists] + [""]
    for t in topics:
        part = [r for r in held if r["topic"] == t]
        if part:
            out += [f"## {t}", ""] + table(part)
    out += [f"## {lists[0][0]}", "", wrap("Each pair of rows is right in the range it names. Between the two ranges one of them has to change, and how is not known."), "",
            "| row | and row | in the words of the first |", "|---|---|---|"]
    out += [f"| {link(r['id'])} {cell(r['thing_a'])} ↔ {cell(r['thing_b'])} | {link(o)} | {cell(link(r['how_well']))} |" for r, o in clash] + [""]
    out += ["## Refuted", "", "Tested, and not so.", ""] + table(refuted)
    out += ["## Coincidences", "", "Two numbers that agree at one place and part elsewhere.", ""] + table(chance)
    out += ["## Asked, not yet answered", "", "Questions the work set out from that have no answer, or none that is written up and checked.", ""] + table(asked)
    out += ["## Also open", ""] + table(other)
    return "\n".join(out)


def report(bad, graphs):
    for b in bad:
        print("FAIL", b)
    print(f"{len(rows())} relations: " + (f"FAIL, {len(bad)} problems" if bad else "PASS")
          + ("" if graphs else ". No list of graphs found: only the form of their identifiers is checked"))
    return bool(bad)


def main():
    command = sys.argv[1] if len(sys.argv) > 1 else ""
    if command not in ("write", "check", "selftest"):
        sys.exit(__doc__)
    R = rows()
    if command == "write":
        with open(MD, "w", encoding="utf-8") as f:
            f.write(markdown(R))
        print(f"{len(R)} rows in {os.path.basename(MD)}")
        return 0
    page, graphs = open(MD, encoding="utf-8").read(), graph_list()
    if command == "check":
        how = option("mutate")
        return report(problems(*(mutate(R, page, graphs, how) if how else (R, page, graphs))), graphs)
    clean, silent = problems(R, page, graphs), []
    for how, reason in MUTATIONS.items():
        bad = set(problems(*mutate(R, page, graphs, how))) - set(clean)
        if not any(reason in b for b in bad):
            silent.append(how)
    print(f"{len(MUTATIONS)} mutations, without effect: {', '.join(silent) or 'none'}")
    return bool(silent or clean)


if __name__ == "__main__":
    sys.exit(main())
