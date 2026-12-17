#!/usr/bin/env python3
"""The class of every err_kind of data/delta_all.csv: a bound, an estimator or a cross-check (#1178), and the check that
fails when an estimator is labelled as a bound.

    cd hp && python3 err_classes.py check [--table=data/delta_all.csv] [--companion=data/delta_err_terms.csv]
                                          [--registry=data/err_kinds.csv] [--mutate=NAME]
    cd hp && python3 err_classes.py selftest [--mutate=repoint]   columns() on a planted row, a planted bound label, and
                                                                   repoint on three planted files
    cd hp && python3 err_classes.py table --out=FILE     one line per err_kind: rows, D range, class, formation, misses
    cd hp && python3 err_classes.py controls             every --mutate in one process; exit 1 if one trips nothing
    cd hp && python3 err_classes.py repoint [--write] [--registry=data/err_kinds.csv]
        moves each formed_at line number to the line of its file that holds the anchor: the nearest such line to the
        cited one. It exits 1 and writes nothing when an anchor is in no line of its file (the cited code was edited)
        or when two lines that hold it are equally near. Without --write it only lists the moves. check (C3) is
        unchanged, so a move nobody re-pointed still fails it. selftest --mutate=repoint takes the first line that
        holds the anchor, ignores ties and keeps a citation whose anchor is gone: the selftest must then fail

data/err_kinds.csv is the registry. One line per err_kind (or family, as a regular expression):
  class      bound | estimator | cross-check | none (a kind that records no err: scope none)
  basis      what the number is, from a closed list (BASES), and scope where it was measured (SCOPES):
               bound        a certified enclosure or a proved inequality: the error lies inside it, with the
                            assumptions named in `certificate`, a file of this repository
               cross-check  the difference of two computations of the same Delta that share part of their machinery
                            (`shares` names it), measured at this row (scope "row")
               estimator    a model of the error: a fit spread, a first-order linearization, an extrapolation, a
                            calibrated envelope, a next-term size, a sum with such a term, or any cross-check
                            measured at other rows (scope "neighbours" or "all") and applied here
  formed_at  file:line of the code that forms the number (for a cross-check, the line that subtracts the two
             computations); anchor is a string on that line
  err_kind   a name the exporter writes: it must be matched by its own `pattern`, which is what binds it to the table
The class is derived from (basis, scope), so that it rests on how the number is formed and not on the kind's name.

Checks (each has a control, --mutate=NAME, which must exit 1; the clean run must exit 0):
  C1 every err_kind of the table matches exactly one registry line; a row with no err carries a class "none" kind
  C2 the registry's class equals the class derived from its basis and scope; only the four classes occur
  C3 formed_at names a line that holds the anchor (a moved or edited line breaks the citation)
  C4 a cross-check names what its two sides share; a bound names a certificate file that exists
  C5 a bound's kind, located in the exporters by its pattern (a string literal the pattern matches, or a name of the
     table it matches), has no "estimate", "estimator", "envelope", "spread", "first order" or "not a bound" within six
     lines of it; a bound the exporters never write is refused (a heuristic backstop: it reads words)
  C6 a table with an err_class column (the proposed record format) agrees with the registry on every row
  C7 the display name err_kind is matched by its own pattern, and names and patterns are unique: C1 binds the pattern
     to the table, C5 searches by it, so a name that drifts from it would be read by neither
  C8 a cross-check's formed_at line holds a difference of two computed values (a subtraction with no literal side,
     overlapping the anchor). Exempt: SUPPLIED, whose difference is typed into the record from outside the code
  C9 a bound, a cross-check or a scope "row" kind is not formed at module level as a literal constant
  C10 a table with an err_terms column: every term's class is its name's registry class, and err_bound, err_estimator and
      err_xcheck are the terms of that class combined by err_rule; a row with an err has terms
  C11 err is err_rule of the terms to the printed rounding (the bound is exact: half a unit of err's last printed digit plus
      each printed term's half unit, combined by the rule: the largest for "max", the sum for "sum", the largest of the
      non-cut terms plus the cut's for "max+cut"; read from the strings as written), err_class is the class of the row (the
      largest term's for "max", the weakest term's for a sum),
      and err_kind names one of the terms, with " + cut" or " one-sided" after it (a composite kind, basis "composite sum", names
      no single term and is not compared)
  C12 every name after "missing:" is a registry term, no term is both formed and missing, and a chain_fit row whose err_kind
      ends in " one-sided" lists the comparison fits it misses
  C13 the companion table data/delta_err_terms.csv, which holds the six err_terms columns beside delta_all.csv's rows (GitHub
      does not render a CSV over 512 KB), has one row per row of delta_all.csv, in its order, each keyed by D, which is unique in
      both files; a row in one file only, a repeated D or a different order fails
What the code can and cannot tie. C8 and C9 read the cited line, so they catch a relabelling that leaves the citation
where it is. A relabelling that also moves the citation to another subtraction, or to a function that reads a constant,
passes: no syntactic rule ties a difference to the number it feeds, because the value passes through dicts, records and
files (dM is subtracted in export_lowD.py and written in export_dd.py). Which line forms the number stays a reading.
Controls (--mutate=NAME, each of which must exit 1, and `controls` runs all of them and names the check that fires):
termclass (one term's class set to bound, C10), colsum (a class column changed, C10), terms (one term's value x10, C11), rule (max and
sum swapped on a row, C11), twounits (the largest term of every planted row moved by two units of its last printed digit, C11 at each),
missing (an unregistered name, C12), companion (the companion's first row dropped, C13),
class (an estimator relabelled a bound, C2), basis (also given a bound's basis and a certificate, so that only C5 can
see it), row (one table row's err_class set to bound, C6), unregistered (a row's err_kind renamed, C1), line (a
citation moved by one line, C3), shares (a cross-check's shares emptied, C4), rename (a line relabelled a bound under a
new display name, its pattern kept: C7 and C5), xcheck (an estimator relabelled a cross-check: C8), constant (a literal
constant relabelled a bound: C9 and C5), renamed_both (name and pattern of a line the table does not carry: C5).
"""
import ast
import csv
import glob
from decimal import Decimal
import os
import re
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
TABLE = os.path.join(HERE, "data", "delta_all.csv")
REGISTRY = os.path.join(HERE, "data", "err_kinds.csv")
COMPANION = os.path.join(HERE, "data", "delta_err_terms.csv")
TERM_COLS = ["err_bound", "err_estimator", "err_xcheck", "err_rule", "err_class", "err_terms"]
CLASSES = ("bound", "estimator", "cross-check", "none")
BOUND_BASES = ("certified enclosure", "proved inequality")
ESTIMATOR_BASES = ("first-order linearization", "fit spread", "extrapolation", "calibrated envelope",
                   "carried from other rows", "composite sum", "next-term size")
XCHECK_BASES = ("difference of two resolutions", "difference of two runs", "difference of two precisions",
                "difference of two builds")
NONE_BASES = ("no err recorded",)
BASES = BOUND_BASES + ESTIMATOR_BASES + XCHECK_BASES + NONE_BASES
# cross-checks whose two computations run outside the code: ladder_record.py takes the value from --xcheck
SUPPLIED = ("err_xcheck_horizon", "err_xcheck_machine", "err_xcheck_kernel")
# the files that write a kind's name or form its number
SOURCES = sorted(os.path.relpath(f, ROOT) for f in glob.glob(os.path.join(HERE, "export_*.py"))) + [
    "hp/ladder_record.py", "hp/track_c.py", "hp/err_rules.py"]
LITERAL_CALLS = ("dict", "tuple", "list", "set", "frozenset", "float", "int", "str")
SCOPES = ("row", "neighbours", "all", "none")
# the words with which the exporters say that a kind is not a bound
NOT_BOUND = re.compile(r"not a bound|an estimate|an estimator|estimator|envelope|first[- ]order|spread", re.I)
TEXT_WINDOW = 6


def derive(basis, scope):
    """the class that a basis and a scope allow, or None for an unknown basis"""
    if basis in NONE_BASES:
        return "none"
    if basis in BOUND_BASES:
        return "bound"
    if basis in ESTIMATOR_BASES:
        return "estimator"
    if basis in XCHECK_BASES:
        return "cross-check" if scope == "row" else "estimator"
    return None


def read(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def load(table=TABLE, companion=None):
    """(rows, comp): the table's rows with the companion's six columns merged in by D (empty where the companion has no row), and the
    companion's own rows, which check() compares with the table's by key; comp is None for a table with the columns of its own"""
    rows = read(table)
    if rows and "err_terms" in rows[0]:
        return rows, None                      # a table that carries the columns itself (data/gamma_all.csv): no companion
    comp = read(companion or os.path.join(os.path.dirname(table), os.path.basename(COMPANION)))
    by = {r["D"]: r for r in comp}
    for r in rows:
        c = by.get(r["D"], {})
        r.update({k: c.get(k, "") for k in TERM_COLS})
    return rows, comp


def match(registry, kind):
    return [e for e in registry if re.fullmatch(e["pattern"], kind)]


_LINES, _TREES, _SUBS, _STRS = {}, {}, {}, {}      # per file, read once: the sources do not change during a run


def lines_of(path):
    if path not in _LINES:
        _LINES[path] = open(os.path.join(ROOT, path), encoding="utf-8").read().split("\n")
    return _LINES[path]


def tree_of(path):
    if path not in _TREES:
        _TREES[path] = ast.parse("\n".join(lines_of(path)))
    return _TREES[path]


def subtractions(path):
    """the subtractions of the file whose two operands are not literals"""
    if path not in _SUBS:
        _SUBS[path] = [n for n in ast.walk(tree_of(path)) if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Sub)
                       and not literal(n.left) and not literal(n.right)]
    return _SUBS[path]


def strings(path):
    """(line, value) of the string literals of the file"""
    if path not in _STRS:
        _STRS[path] = [(n.lineno, n.value) for n in ast.walk(tree_of(path))
                       if isinstance(n, ast.Constant) and isinstance(n.value, str)]
    return _STRS[path]


def literal(v):
    """true when the expression is built from constants alone (dict(...) and tuple(...) of constants included)"""
    if isinstance(v, ast.Constant):
        return True
    if isinstance(v, (ast.Tuple, ast.List, ast.Set)):
        return all(literal(x) for x in v.elts)
    if isinstance(v, ast.Dict):
        return all(k is not None and literal(k) and literal(x) for k, x in zip(v.keys, v.values))
    if isinstance(v, ast.UnaryOp):
        return literal(v.operand)
    if isinstance(v, ast.BinOp):
        return literal(v.left) and literal(v.right)
    if isinstance(v, ast.Call):
        return (isinstance(v.func, ast.Name) and v.func.id in LITERAL_CALLS
                and all(literal(a) for a in v.args) and all(literal(k.value) for k in v.keywords))
    return False


def statements(tree, n):
    """the statements that contain line n, outermost first"""
    out, node = [], tree
    while True:
        for ch in ast.iter_child_nodes(node):
            if isinstance(ch, ast.stmt) and ch.lineno <= n <= ch.end_lineno:
                out.append(ch)
                node = ch
                break
        else:
            return out


def formation(at, anchor):
    """how the cited line forms its number: "difference" (a subtraction of two operands that are not literals,
    overlapping the anchor), "constant" (a statement at module level whose value is a literal) or "computed" """
    f, _, n = at.rpartition(":")
    n = int(n)
    tree = tree_of(f)
    line = lines_of(f)[n - 1].encode()
    c0 = line.find(anchor.encode())
    for node in subtractions(f):
        if node.lineno <= n <= node.end_lineno:
            if node.lineno != node.end_lineno or (node.col_offset < c0 + len(anchor.encode())
                                                  and c0 < node.end_col_offset):
                return "difference"
    chain = statements(tree, n)
    value = getattr(chain[-1], "value", None) if chain else None
    in_def = any(isinstance(s, (ast.FunctionDef, ast.AsyncFunctionDef)) for s in chain)
    if value is not None and literal(value) and not in_def:
        return "constant"
    return "computed"


def sites(e, kinds):
    """(file, line) of every place in the exporters that writes a name the entry's pattern matches: a string literal,
    or a quoted name, which is a table name under the pattern or the display name when the pattern matches it (C7).
    A display name that the pattern does not match is not a key"""
    names = {k for k in kinds | {e["err_kind"]} if re.fullmatch(e["pattern"], k)}
    out = set()
    for src in SOURCES:
        out.update((src, i) for i, v in strings(src) if re.fullmatch(e["pattern"], v))
        for i, l in enumerate(lines_of(src)):
            if any(f'"{k}"' in l or f"'{k}'" in l for k in names):
                out.add((src, i + 1))
    return sorted(out)


def check(rows, registry, comp=None):
    """the problems found, as strings (empty when every check passes); comp, the companion table's rows, adds C13"""
    bad = []
    for e in registry:
        try:
            re.compile(e["pattern"])
        except re.error as x:
            bad.append(f"C7 {e['err_kind']}: pattern {e['pattern']!r} does not compile ({x})")
    if bad:
        return bad
    names = Counter(e["err_kind"] for e in registry)
    patterns = Counter(e["pattern"] for e in registry)
    # C1
    for r in rows:
        k = r["err_kind"]
        if not k:
            if r["err"]:
                bad.append(f"C1 D {r['D']}: err {r['err']} with no err_kind")
            continue
        hits = match(registry, k)
        if len(hits) != 1:
            bad.append(f"C1 D {r['D']}: err_kind {k!r} matches {len(hits)} registry lines")
        elif not r["err"] and hits[0]["class"] != "none":
            bad.append(f"C1 D {r['D']}: err_kind {k!r} has no err but its class is {hits[0]['class']!r}")
        elif r["err"] and hits[0]["class"] == "none":
            bad.append(f"C1 D {r['D']}: err_kind {k!r} has an err but the registry says it records none")
    kinds = {r["err_kind"] for r in rows if r["err_kind"]}
    for e in registry:
        k = e["err_kind"]
        # C7
        if not re.fullmatch(e["pattern"], k):
            bad.append(f"C7 {k}: pattern {e['pattern']!r} does not match the name, so the table binds another name")
        if names[k] > 1 or patterns[e["pattern"]] > 1:
            bad.append(f"C7 {k}: name or pattern used by two registry lines")
        # C2
        if e["class"] not in CLASSES:
            bad.append(f"C2 {k}: class {e['class']!r} is not one of {CLASSES}")
        if e["scope"] not in SCOPES:
            bad.append(f"C2 {k}: scope {e['scope']!r} is not one of {SCOPES}")
        if (e["scope"] == "none") != (e["class"] == "none"):
            bad.append(f"C2 {k}: scope {e['scope']!r}, class {e['class']!r}: only a kind with no err has none")
        d = derive(e["basis"], e["scope"])
        if d is None:
            bad.append(f"C2 {k}: basis {e['basis']!r} is not in the list")
        elif d != e["class"]:
            bad.append(f"C2 {k}: labelled {e['class']}, its basis {e['basis']!r} (scope {e['scope']}) makes it {d}")
        # C3
        f, _, n = e["formed_at"].rpartition(":")
        try:
            line = lines_of(f)[int(n) - 1]
        except (OSError, ValueError, IndexError):
            bad.append(f"C3 {k}: {e['formed_at']} does not name a line")
            continue
        if e["anchor"] not in line:
            bad.append(f"C3 {k}: {e['formed_at']} does not hold {e['anchor']!r}")
        else:
            # C8, C9
            how = formation(e["formed_at"], e["anchor"])
            if e["class"] == "cross-check" and how != "difference" and k not in SUPPLIED:
                bad.append(f"C8 {k}: {e['formed_at']} holds no difference of two computed values")
            if how == "constant" and (e["class"] in ("bound", "cross-check") or e["scope"] == "row"):
                bad.append(f"C9 {k}: {e['formed_at']} is a constant at module level, not computed at the row "
                           f"(class {e['class']}, scope {e['scope']})")
        # C4
        if e["class"] == "cross-check" and not e["shares"].strip():
            bad.append(f"C4 {k}: a cross-check that names nothing its two sides share")
        if e["class"] == "bound":
            cert = e["certificate"].strip()
            if not cert or not os.path.exists(os.path.join(ROOT, cert)):
                bad.append(f"C4 {k}: a bound with no certificate file ({cert!r})")
            # C5: the places that write a name its pattern matches, and the words around each
            found = sites(e, kinds)
            if not found:
                bad.append(f"C5 {k}: no exporter writes a name {e['pattern']!r} matches, so no text can vouch for it")
            for src, i in found:
                ls = lines_of(src)
                if NOT_BOUND.search(" ".join(ls[max(0, i - 1 - TEXT_WINDOW):i + TEXT_WINDOW])):
                    bad.append(f"C5 {k}: {src}:{i} documents it as an estimate")
                    break
    # C6
    if rows and "err_class" in rows[0]:
        for r in rows:
            hits = match(registry, r["err_kind"]) if r["err_kind"] else []
            # a row with no err may leave err_class empty
            none = hits and hits[0]["class"] == "none" and r["err_class"] == ""
            if hits and r["err_class"] != hits[0]["class"] and not none:
                bad.append(f"C6 D {r['D']}: err_class {r['err_class']!r}, registry {hits[0]['class']!r} "
                           f"for {r['err_kind']!r}")
    # C10, C11, C12
    if rows and "err_terms" in rows[0]:
        bad += check_columns(rows, registry)
    # C13
    if comp is not None:
        bad += check_companion(rows, comp)
    return bad


def check_companion(rows, comp):
    """C13: the companion has one row per table row, in the table's order, keyed by D, unique in both"""
    bad = []
    for name, rs in (("delta_all.csv", rows), ("delta_err_terms.csv", comp)):
        dup = [d for d, n in Counter(r["D"] for r in rs).items() if n > 1]
        bad += [f"C13 D {d}: repeated in {name}" for d in dup]
    a, b = [r["D"] for r in rows], [r["D"] for r in comp]
    sa, sb = set(a), set(b)
    bad += [f"C13 D {d}: in delta_all.csv only" for d in a if d not in sb]
    bad += [f"C13 D {d}: in delta_err_terms.csv only" for d in b if d not in sa]
    if not bad and a != b:
        bad.append("C13: delta_err_terms.csv's rows are not in delta_all.csv's order")
    return bad


def mutate(name, rows, registry, comp=None):
    """a copy of the table, the registry and the companion with one planted defect; the check must fail on it"""
    rows = [dict(r) for r in rows]
    comp = None if comp is None else [dict(r) for r in comp]
    registry = [dict(e) for e in registry]
    by = {e["err_kind"]: e for e in registry}
    if name == "class":
        by["weak pivot"]["class"] = "bound"
    elif name == "basis":
        e = by["weak pivot"]
        e.update({"class": "bound", "basis": "certified enclosure", "certificate": "hp/export_delta_all.py"})
    elif name == "row":
        for r in rows:
            r["err_class"] = next(e["class"] for e in match(registry, r["err_kind"]))
        # the first row whose registered class is not a bound, relabelled as one
        next(r for r in rows if r["err_class"] != "bound")["err_class"] = "bound"
    elif name == "companion":
        # the companion without its first row: a table row with no terms
        comp = comp[1:]
    elif name in ("termclass", "colsum", "terms", "rule", "missing"):
        rows = planted_table(registry)
        if name == "termclass":
            t = rows[0]
            t["err_terms"] = t["err_terms"].replace("unconverged:estimator", "unconverged:bound")
        elif name == "colsum":
            rows[3]["err_estimator"] = "3.0e-15"
        elif name == "terms":
            rows[5]["err_terms"] = rows[5]["err_terms"].replace("series fits:estimator:1.5e-10", "series fits:estimator:1.5e-09")
        elif name == "rule":
            rows[0]["err_rule"] = "max"
        elif name == "missing":
            rows[1]["err_terms"] = rows[1]["err_terms"].replace("missing:unconverged", "missing:unconvergd")
    elif name == "twounits":
        rows = planted_table(registry)
        MOVED.clear()
        for r in rows:
            terms, miss = parse_terms(r["err_terms"])
            i = max(range(len(terms)), key=lambda k: Decimal(terms[k][2]))
            terms[i] = (terms[i][0], terms[i][1], shift(terms[i][2], 2))
            MOVED.append(r["D"])
            r["err_terms"] = ";".join(":".join(t) for t in terms) + (";missing:" + "|".join(miss) if miss else "")
    elif name == "unregistered":
        rows[0]["err_kind"] = "dM, rounded"
    elif name == "line":
        f, _, n = registry[0]["formed_at"].rpartition(":")
        registry[0]["formed_at"] = f"{f}:{int(n) + 1}"
    elif name == "shares":
        by["dM"]["shares"] = ""
    elif name == "rename":
        # a line relabelled a bound under a new display name, its pattern kept (the reviewer's planted registry); "fits d6", a kind the
        # table carries (the ladder fit holds the rows of "weak pivot" since #1177, so no row binds that line to C5)
        by["fits d6"].update({"err_kind": "fits d6 (bounded)", "class": "bound", "basis": "proved inequality",
                              "certificate": "README.md"})
    elif name == "xcheck":
        # an estimator relabelled a cross-check, its citation kept
        by["check"].update({"class": "cross-check", "basis": "difference of two resolutions", "scope": "row",
                            "shares": "the same code"})
    elif name == "constant":
        by["err_steps"].update({"class": "bound", "basis": "proved inequality", "certificate": "README.md"})
    elif name == "renamed_both":
        # name and pattern of a line that no table row carries, so that C1 has nothing to bind
        by["projector"].update({"err_kind": "projector (bounded)", "pattern": r"projector \(bounded\)",
                                "class": "bound", "basis": "proved inequality", "certificate": "README.md"})
    else:
        sys.exit(f"unknown --mutate={name}")
    return rows, registry, comp


# the checks that each control must trip (it may trip more)
CONTROLS = {"termclass": {"C10"}, "colsum": {"C10"}, "terms": {"C11"}, "rule": {"C11"}, "twounits": {"C11"}, "missing": {"C12"},
            "companion": {"C13"},
            "class": {"C2"}, "basis": {"C5"}, "row": {"C6"}, "unregistered": {"C1"}, "line": {"C3"}, "shares": {"C4"},
            "rename": {"C7", "C5"}, "xcheck": {"C8"}, "constant": {"C9", "C5"}, "renamed_both": {"C5"}}


def controls(rows, registry, comp=None):
    """run every control on the table, the registry and the companion; true when each trips the checks that it is meant to trip"""
    ok = True
    for name, want in CONTROLS.items():
        r, g, c = mutate(name, rows, registry, comp)
        found = check(r, g, c)
        got = {b.split()[0] for b in found}
        hit = want <= got
        if name == "twounits":
            # the check must fire at every row the control moved, not at one of them
            quiet = [d for d in MOVED if not any(b.startswith(f"C11 D {d}:") for b in found)]
            hit &= not quiet
            if quiet:
                print(f"verify: control twounits misses C11 at D {quiet}")
        ok &= hit
        print(f"verify: control {name:13s} {'trips ' + ','.join(sorted(got)) if got else 'TRIPS NOTHING':24s}"
              f"{'' if hit else ' MISSES ' + ','.join(sorted(want - got))}")
    return ok


def enclosing(at):
    """file:line of a citation with the def that holds the line, as "file:line function()" (module level otherwise)"""
    f, _, n = at.rpartition(":")
    ls = lines_of(f)
    for i in range(int(n) - 1, -1, -1):
        m = re.match(r"def (\w+)\(", ls[i])
        if m:
            return f"{at} {m.group(1)}()"
        if ls[i][:1] not in ("", " ", "\t", "#", ")", "]", "}", '"'):         # a statement at column 0
            break
    return f"{at} (module level)"


def table(rows, registry, out):
    """one line per registry entry with the rows of the table that match it"""
    cols = ["err_kind", "level", "rows", "D_min", "D_max", "row_kinds", "class", "basis", "scope", "formed_in", "formed_how",
            "shares", "can_miss"]
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for e in registry:
            hit = [r for r in rows if r["err_kind"] and re.fullmatch(e["pattern"], r["err_kind"])]
            Ds = [float(r["D"]) for r in hit]
            w.writerow([e["err_kind"], "term" if e["pattern"].startswith("err_") else "err_kind", len(hit), f"{min(Ds):g}" if Ds else "", f"{max(Ds):g}" if Ds else "",
                        "/".join(sorted({r["kind"] for r in hit})), e["class"], e["basis"], e["scope"],
                        enclosing(e["formed_at"]), e["formed_how"], e["shares"], e["can_miss"]])


def columns(terms, rule, registry=None, missing=()):
    """the class columns of a row from its terms {name: value} (names are registry lines) and the rule that combines them,
    "max", "sum" or "max+cut": err_bound, err_estimator, err_xcheck, err_class (the largest term's class for "max", the weakest term's for
    "sum" and "max+cut", which is the class of a composite kind), err_rule and err_terms, which ends with "missing:name|name" for the terms of
    this kind of row that could not be formed. A term of a name the registry does not have raises KeyError"""
    registry = registry or read(REGISTRY)
    by = {"bound": [], "estimator": [], "cross-check": []}
    for name, v in terms.items():
        hits = match(registry, name)
        if len(hits) != 1:
            raise KeyError(f"{name!r} matches {len(hits)} registry lines")
        if hits[0]["class"] == "none":
            raise ValueError(f"{name!r} records no err, so it has no term")
        by[hits[0]["class"]].append((name, v))
    col = {c: combine(v, rule) for c, v in by.items()}
    top = max(terms, key=terms.get) if terms else None
    classes = [match(registry, n)[0]["class"] for n in terms]
    cls = "" if not top else row_class(classes if rule != "max" else [match(registry, top)[0]["class"]], rule)
    items = [f"{n}:{match(registry, n)[0]['class']}:{v:.1e}" for n, v in terms.items()]
    if missing:
        for m in missing:
            if not match(registry, m):
                raise KeyError(f"missing {m!r} matches no registry line")
        items.append("missing:" + "|".join(missing))
    return {"err_bound": col["bound"], "err_estimator": col["estimator"], "err_xcheck": col["cross-check"],
            "err_class": cls, "err_rule": rule, "err_terms": ";".join(items)}


ORDER = {"bound": 0, "cross-check": 1, "estimator": 2}       # the weakest class of a sum is the largest here


def parse_terms(text):
    """([(name, class, value as written)], [missing names]) of an err_terms cell: "name:class:value;...;missing:name|name" (a name may
    hold a comma)"""
    terms, missing = [], []
    for item in text.split(";") if text else []:
        if item.startswith("missing:"):
            missing += [m for m in item[len("missing:"):].split("|") if m]
        else:
            name, cls, v = item.rsplit(":", 2)
            terms.append((name, cls, v))
    return terms, missing


def half_unit(s):
    """half a unit of the last digit of the number as written ("2.4e-23": 5e-25); a printed zero is exact"""
    d = Decimal(s)
    return Decimal(0) if d == 0 else Decimal(1).scaleb(d.as_tuple().exponent) / 2


def row_class(classes, rule):
    """the class of a row's err: the largest term's for "max" (classes ordered by value), the weakest term's for a sum """
    return classes[0] if rule == "max" else max(classes, key=ORDER.get)


def shift(s, units):
    """the number as written, moved by units of its last printed digit"""
    d = Decimal(s)
    return format(d + units * Decimal(1).scaleb(d.as_tuple().exponent), "e")


MOVED = []      # the D of the planted rows that the control twounits moved


def combine(items, rule):
    """err from terms [(name, value)] by rule: "max", "sum", or "max+cut" (the largest term other than cut, plus the cut); the values
    are floats or Decimals"""
    if not items:
        return None
    zero = items[0][1] * 0
    if rule == "max+cut":
        rest = [v for n, v in items if n != "cut"]
        return (max(rest) if rest else zero) + sum((v for n, v in items if n == "cut"), zero)
    return max(v for _, v in items) if rule == "max" else sum((v for _, v in items), zero)


def printed_bound(items, rule):
    """the largest |combine(printed terms) - combine(true terms)| that printing the terms can cause: items [(name, half unit)] combined
    by the same rule (max of the halves for "max", their sum for "sum", the largest non-cut half plus the cut's for "max+cut")"""
    return combine(items, rule) or Decimal(0)


def check_columns(rows, registry):
    """C10, C11 and C12 on a table that has the err_terms column"""
    bad = []
    names = {e["err_kind"] for e in registry}
    col = {"bound": "err_bound", "estimator": "err_estimator", "cross-check": "err_xcheck"}
    for r in rows:
        strs, missing = parse_terms(r.get("err_terms", ""))
        terms = [(n, c, Decimal(v)) for n, c, v in strs]
        half = [(n, half_unit(v)) for n, _, v in strs]
        rule, D = r.get("err_rule", ""), r["D"]
        if not terms and r["err"]:
            bad.append(f"C10 D {D}: err {r['err']} and no err_terms")
        for n, c, v in terms:
            hits = match(registry, n)
            if len(hits) != 1 or hits[0]["class"] != c:
                bad.append(f"C10 D {D}: term {n!r} has class {c!r}, registry {[h['class'] for h in hits]}")
        for c, cn in col.items():
            sub = [(n, v, h) for (n, k, v), (_, h) in zip(terms, half) if k == c]
            want = combine([(n, v) for n, v, _ in sub], rule)
            got = Decimal(r[cn]) if r.get(cn) not in ("", None) else None
            slack = printed_bound([(n, h) for n, _, h in sub], rule) + (half_unit(r[cn]) if got is not None else 0)
            if (want is None) != (got is None) or (want is not None and abs(want - got) > slack):
                bad.append(f"C10 D {D}: {cn} {got}, the {c} terms combined by {rule!r} give {want} (printed bound {slack:.1e})")
        if terms:
            allt = [(n, v) for n, _, v in terms]
            slack = printed_bound(half, rule) + (half_unit(r["err"]) if r["err"] else 0)
            if r["err"] and abs(Decimal(r["err"]) - combine(allt, rule)) > slack:
                bad.append(f"C11 D {D}: err {r['err']}, the terms combined by {rule!r} give {combine(allt, rule):.2e} "
                           f"(printed bound {slack:.1e})")
            # under "max" the class is the largest term's: any term that rounding leaves a candidate for the largest may give it
            if rule == "max":
                low = max(v - h for (_, _, v), (_, h) in zip(terms, half))
                ok = {k for (_, k, v), (_, h) in zip(terms, half) if v + h >= low}
            else:
                ok = {row_class([k for _, k, _ in terms], rule)}
            if r["err_class"] not in ok:
                bad.append(f"C11 D {D}: err_class {r['err_class']!r} for terms {[(n, k) for n, k, _ in terms]} by {rule!r}")
            hits = match(registry, r["err_kind"]) if r["err_kind"] else []
            if hits and hits[0]["basis"] != "composite sum":
                base = r["err_kind"].removesuffix(" one-sided").removesuffix(" + cut")
                if base not in {n for n, _, _ in terms}:
                    bad.append(f"C11 D {D}: err_kind {r['err_kind']!r} names none of the terms {[n for n, _, _ in terms]}")
        for m in missing:
            if m not in names:
                bad.append(f"C12 D {D}: missing {m!r} is not a registry term")
            if any(n == m for n, _, _ in terms):
                bad.append(f"C12 D {D}: {m!r} is both formed and missing")
        if r.get("kind") == "chain_fit" and r["err_kind"].endswith(" one-sided") and not missing:
            bad.append(f"C12 D {D}: err_kind {r['err_kind']!r} and nothing missing: a chain_fit row is one-sided when it misses a fit")
    return bad


def planted_table(registry):
    """six rows with the err_terms columns, one of each way a row's err is formed (two terms summed, one term with a missing entry,
    a cut, a composite ladder sum with its missing list, a chain row's maximum, the series' two terms): the check must pass them"""
    spec = [
        ("26.899206", "dd", "unconverged", {"check": 1e-16, "unconverged": 7.3e-16}, "sum", []),
        ("27.5", "dd", "check", {"check": 1e-16}, "max", ["unconverged"]),
        ("255.1", "chain_fit", "fits d6 one-sided", {"runs": 3e-12, "projector": 1e-12, "fits d6": 5e-12}, "max", ["fits d10"]),
        ("68.5", "qd", "kernel + cut", {"kernel": 2.4e-23, "cut": 1.0e-15}, "max+cut", []),
        ("250.0", "direct", "ladder err_sum (first order to k*, estimator past it, cross-checks)",
         {"err_resid": 1.8e-26, "err_tail": 2.1e-25, "err_xcheck_M": 4.8e-26, "err_steps": 0.0, "err_arith": 1e-30}, "sum",
         ["err_xcheck_horizon", "err_xcheck_machine", "err_xcheck_kernel"]),
        ("300.0", "series", "series fits", {"series fits": 1.5e-10, "series data": 6.9e-12}, "max", []),
    ]
    rows = []
    for D, kind, ek, terms, rule, missing in spec:
        c = columns(terms, rule, registry, missing=missing)
        r = dict(D=D, kind=kind, err_kind=ek, err=f"{combine(list(terms.items()), rule):.1e}")
        r.update({k: ("" if v is None else (f"{v:.1e}" if isinstance(v, float) else v)) for k, v in c.items()})
        rows.append(r)
    return rows


def rounding_rows(registry, n=3000, seed=1):
    """n rows of random terms printed as the exporter prints them (two digits), under each rule, with terms of one size as well as of
    many; the exact printed bound of C10 and C11 must hold on every one"""
    import random
    rnd = random.Random(seed)
    pools = {"max": ["runs", "projector", "fits d6", "fits d10", "weak pivot"],
             "sum": ["err_resid", "err_tail", "err_xcheck_M", "err_steps", "err_arith", "err_ks", "err_kc"],
             "max+cut": ["kernel", "pins qd", "one-step", "cut"]}
    rows = []
    for i in range(n):
        rule = rnd.choice(list(pools))
        sel = rnd.sample(pools[rule], rnd.randint(1, len(pools[rule])))
        if rule == "max+cut" and "cut" not in sel:
            sel.append("cut")
        centre = rnd.uniform(-30, -10)
        width = rnd.choice((0.05, 0.3, 3.0))
        terms = {n: 10 ** (centre + rnd.uniform(-width, width)) for n in sel}
        c = columns(terms, rule, registry)
        big = max((n for n in terms if n != "cut"), key=terms.get, default="cut")
        r = dict(D=str(i), kind="dd", err=f"{combine(list(terms.items()), rule):.1e}",
                 err_kind=big + (" + cut" if rule == "max+cut" and "cut" in terms else ""))
        r.update({k: ("" if v is None else (f"{v:.1e}" if isinstance(v, float) else v)) for k, v in c.items()})
        rows.append(r)
    return rows


REPOINT_MUTATE = False      # selftest --mutate=repoint: the first line that holds the anchor, ties ignored, a lost anchor kept


def repoint_rows(registry, lines):
    """(registry, moves, errors): each formed_at line moved to the line of its file that holds the anchor, the nearest to the
    cited one. lines(path) gives the file's lines. moves are (err_kind, old, new); errors are (err_kind, why): an anchor in
    no line of its file, two lines equally near, or a formed_at that names no line"""
    out, moves, errors = [], [], []
    for e in registry:
        e = dict(e)
        out.append(e)
        f, _, n = e["formed_at"].rpartition(":")
        try:
            n, src = int(n), lines(f)
        except (OSError, ValueError, KeyError):
            errors.append((e["err_kind"], f"{e['formed_at']} does not name a line of a file"))
            continue
        hits = [i for i, l in enumerate(src, 1) if e["anchor"] in l]
        if REPOINT_MUTATE:
            new = hits[0] if hits else n
        elif not hits:
            errors.append((e["err_kind"], f"no line of {f} holds {e['anchor']!r}"))
            continue
        else:
            gap = min(abs(i - n) for i in hits)
            near = [i for i in hits if abs(i - n) == gap]
            if len(near) > 1:
                errors.append((e["err_kind"], f"lines {near[0]} and {near[1]} of {f} hold {e['anchor']!r}, equally near {n}"))
                continue
            new = near[0]
        if new != n:
            moves.append((e["err_kind"], e["formed_at"], f"{f}:{new}"))
            e["formed_at"] = f"{f}:{new}"
    return out, moves, errors


def repoint(path, write):
    """repoint_rows on the registry file; with write, the moved lines written back. Nothing is written when an error is
    found, or when the file does not come back byte for byte from csv unchanged"""
    import io
    with open(path, newline="", encoding="utf-8") as fh:
        raw = fh.read()
    rdr = csv.DictReader(io.StringIO(raw, newline=""))
    rows, cols = list(rdr), rdr.fieldnames

    def dump(rs):
        buf = io.StringIO(newline="")
        w = csv.DictWriter(buf, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        w.writerows(rs)
        return buf.getvalue()
    new, moves, errors = repoint_rows(rows, lines_of)
    for k, old, nw in moves:
        print(f"moved: {k}: {old} -> {nw}")
    for k, why in errors:
        print(f"DIFFERS: {k}: {why}")
    if errors:
        print(f"verify: {len(rows)} registry lines, {len(errors)} problems, nothing written")
        return 1
    if write and moves:
        if dump(rows) != raw:
            print("verify: the registry does not come back byte for byte from csv, nothing written")
            return 1
        with open(path, "w", newline="", encoding="utf-8") as fh:
            fh.write(dump(new))
    state = "written" if write else "not written (no --write)"
    print(f"verify: {len(rows)} registry lines, {len(moves)} moved" + (f", {state}" if moves else "") + ", 0 problems")
    return 0


def repoint_planted():
    """repoint on three planted files: a citation whose line moved three lines down must follow it, and one whose anchor was
    edited away and one whose anchor is in two lines equally near the cited one must each be refused. True when all three
    come out as planted"""
    files = {"a.py": ["x = 1", "", "", "", "d = hi - lo", ""],
             "b.py": ["x = 1", "d = hi_new - lo_new", ""],
             "c.py": ["d = hi - lo", "x = 1", "d = hi - lo", ""]}
    reg = [dict(err_kind="moved", formed_at="a.py:2", anchor="hi - lo"),
           dict(err_kind="edited", formed_at="b.py:2", anchor="hi - lo"),
           dict(err_kind="tie", formed_at="c.py:2", anchor="hi - lo")]
    _, moves, errors = repoint_rows(reg, lambda f: files[f])
    return moves == [("moved", "a.py:2", "a.py:5")] and sorted(k for k, _ in errors) == ["edited", "tie"]


def selftest():
    """columns() on a planted row, the check on a registry in which that row's largest term is a bound, and repoint on
    three planted files"""
    reg = read(REGISTRY)
    c = columns({"fits d6": 3e-11, "weak pivot": 2e-10}, "max", reg)
    ok = (c["err_estimator"] == 2e-10 and c["err_xcheck"] == 3e-11 and c["err_bound"] is None
          and c["err_class"] == "estimator" and c["err_rule"] == "max")
    reg2 = [dict(e) for e in reg]
    next(e for e in reg2 if e["err_kind"] == "weak pivot")["class"] = "bound"
    c2 = columns({"fits d6": 3e-11, "weak pivot": 2e-10}, "max", reg2)
    caught = c2["err_bound"] == 2e-10 and any(b.startswith("C2") for b in check(load()[0], reg2))
    # export_delta_all.py appends " one-sided" to the largest term of a chain_fit row when some comparison fits do not reach its D: every
    # spelling it can write is registered, and a pattern without the suffix would leave one out
    spell = [n + sfx for n in ("runs", "projector", "projector first order", "fits d6", "fits d10", "fits d6 interp", "fits d10 interp")
             for sfx in ("", " one-sided")]
    spelled = all(len(match(reg, k)) == 1 for k in spell)
    reg3 = [dict(e) for e in reg]
    next(e for e in reg3 if e["err_kind"] == "runs")["pattern"] = "runs"
    gap = not match(reg3, "runs one-sided")
    pt = planted_table(reg)
    rr = check_columns(rounding_rows(reg), reg)
    planted = not check_columns(pt, reg) and not rr
    rp = repoint_planted()
    print(f"verify: columns {'ok' if ok else 'DIFFERS'}; planted bound label {'caught' if caught else 'MISSED'}; "
          f"one-sided spellings {'registered' if spelled else 'MISSING'}, a pattern without the suffix {'misses one' if gap else 'ACCEPTS IT'}; "
          f"planted err_terms rows {'pass C10-C12' if planted else 'FAIL ' + str((check_columns(pt, reg) + rr)[:2])}, 3000 random "
          f"rows {'within the printed bound' if not rr else 'FAIL ' + str(len(rr))}; repoint on the planted files "
          f"{'follows the move and refuses the edit and the tie' if rp else 'DIFFERS'}")
    return 0 if ok and caught and spelled and gap and planted and rp else 1


def tally(rows, registry):
    """{class: (err_kinds of the table, rows)}"""
    out = {c: [set(), 0] for c in CLASSES}
    for r in rows:
        hits = match(registry, r["err_kind"]) if r["err_kind"] else []
        if len(hits) == 1:
            out[hits[0]["class"]][0].add(r["err_kind"])
            out[hits[0]["class"]][1] += 1
    return {c: (len(k), n) for c, (k, n) in out.items()}


def main():
    global REPOINT_MUTATE
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    if args and args[0] == "selftest":
        REPOINT_MUTATE = opt.get("mutate") == "repoint"
        return selftest()
    if args and args[0] == "repoint":
        return repoint(opt.get("registry", REGISTRY), "--write" in sys.argv[1:])
    if not args or args[0] not in ("check", "table", "controls") or len(args) > 1:
        if len(args) > 1:   # "--table FILE" would check the default table: options take --name=value
            print(f"err_classes: unexpected argument {args[1]!r}; options are written --name=value")
        print(__doc__)
        return 2
    rows, comp = load(opt.get("table", TABLE), opt.get("companion"))
    registry = read(opt.get("registry", REGISTRY))
    if args[0] == "controls":
        return 0 if controls(rows, registry, comp) else 1
    if args[0] == "table":
        table(rows, registry, opt["out"])
        print(f"verify: {len(registry)} err_kinds written to {opt['out']}")
        return 0
    if "mutate" in opt:
        rows, registry, comp = mutate(opt["mutate"], rows, registry, comp)
    bad = check(rows, registry, comp)
    for b in bad:
        print("DIFFERS:", b)
    n_kinds = len({r["err_kind"] for r in rows if r["err_kind"]})
    print(f"verify: {len(rows)} rows, {n_kinds} err_kinds in the table, {len(registry)} registry lines, "
          f"{len(bad)} problems" + (f" (mutate={opt['mutate']})" if "mutate" in opt else ""))
    if not bad:
        print("verify: " + "; ".join(f"{c} {k} err_kinds / {n} rows" for c, (k, n) in tally(rows, registry).items()))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
