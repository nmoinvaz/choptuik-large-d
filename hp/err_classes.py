#!/usr/bin/env python3
"""The class of every err_kind of data/delta_all.csv: a bound, an estimator or a cross-check (#1178), and the check that
fails when an estimator is labelled as a bound.

    cd hp && python3 err_classes.py check [--table data/delta_all.csv] [--registry data/err_kinds.csv] [--mutate=NAME]
    cd hp && python3 err_classes.py selftest             columns() on a planted row and a planted bound label
    cd hp && python3 err_classes.py table --out=FILE     one line per err_kind: rows, D range, class, formation, misses
    cd hp && python3 err_classes.py controls             every --mutate in one process; exit 1 if one trips nothing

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
What the code can and cannot tie. C8 and C9 read the cited line, so they catch a relabelling that leaves the citation
where it is. A relabelling that also moves the citation to another subtraction, or to a function that reads a constant,
passes: no syntactic rule ties a difference to the number it feeds, because the value passes through dicts, records and
files (dM is subtracted in export_lowD.py and written in export_dd.py). Which line forms the number stays a reading.
Controls (--mutate=NAME, each of which must exit 1, and `controls` runs all of them and names the check that fires):
class (an estimator relabelled a bound, C2), basis (also given a bound's basis and a certificate, so that only C5 can
see it), row (one table row's err_class set to bound, C6), unregistered (a row's err_kind renamed, C1), line (a
citation moved by one line, C3), shares (a cross-check's shares emptied, C4), rename (a line relabelled a bound under a
new display name, its pattern kept: C7 and C5), xcheck (an estimator relabelled a cross-check: C8), constant (a literal
constant relabelled a bound: C9 and C5), renamed_both (name and pattern of a line the table does not carry: C5).
"""
import ast
import csv
import glob
import os
import re
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
TABLE = os.path.join(HERE, "data", "delta_all.csv")
REGISTRY = os.path.join(HERE, "data", "err_kinds.csv")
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


def check(rows, registry):
    """the problems found, as strings (empty when every check passes)"""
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
    return bad


def mutate(name, rows, registry):
    """a copy of the table and the registry with one planted mislabel; the check must fail on it"""
    rows = [dict(r) for r in rows]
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
        next(r for r in rows if r["err_kind"] == "fits d6")["err_class"] = "bound"
    elif name == "unregistered":
        rows[0]["err_kind"] = "dM, rounded"
    elif name == "line":
        f, _, n = registry[0]["formed_at"].rpartition(":")
        registry[0]["formed_at"] = f"{f}:{int(n) + 1}"
    elif name == "shares":
        by["dM"]["shares"] = ""
    elif name == "rename":
        # a line relabelled a bound under a new display name, its pattern kept (the reviewer's planted registry)
        by["weak pivot"].update({"err_kind": "weak pivot (bounded)", "class": "bound", "basis": "proved inequality",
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
    return rows, registry


# the checks that each control must trip (it may trip more)
CONTROLS = {"class": {"C2"}, "basis": {"C5"}, "row": {"C6"}, "unregistered": {"C1"}, "line": {"C3"}, "shares": {"C4"},
            "rename": {"C7", "C5"}, "xcheck": {"C8"}, "constant": {"C9", "C5"}, "renamed_both": {"C5"}}


def controls(rows, registry):
    """run every control on the table and the registry; true when each trips the checks that it is meant to trip"""
    ok = True
    for name, want in CONTROLS.items():
        r, g = mutate(name, rows, registry)
        got = {b.split()[0] for b in check(r, g)}
        hit = want <= got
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


def columns(terms, rule, registry=None):
    """the proposed class columns of a row from its terms {name: value} (names are registry lines) and the rule that
    combines them, "max" or "sum": err_bound, err_estimator, err_xcheck, err_class (of the largest term), err_rule and
    err_terms. A term of a name the registry does not have raises KeyError"""
    registry = registry or read(REGISTRY)
    by = {"bound": [], "estimator": [], "cross-check": []}
    for name, v in terms.items():
        hits = match(registry, name)
        if len(hits) != 1:
            raise KeyError(f"{name!r} matches {len(hits)} registry lines")
        if hits[0]["class"] == "none":
            raise ValueError(f"{name!r} records no err, so it has no term")
        by[hits[0]["class"]].append(v)
    comb = max if rule == "max" else sum
    col = {c: (comb(v) if v else None) for c, v in by.items()}
    top = max(terms, key=terms.get) if terms else None
    return {"err_bound": col["bound"], "err_estimator": col["estimator"], "err_xcheck": col["cross-check"],
            "err_class": match(registry, top)[0]["class"] if top else "", "err_rule": rule,
            "err_terms": ";".join(f"{n}:{match(registry, n)[0]['class']}:{v:.1e}" for n, v in terms.items())}


def selftest():
    """columns() on a planted row, and the check on a registry in which that row's largest term is a bound"""
    reg = read(REGISTRY)
    c = columns({"fits d6": 3e-11, "weak pivot": 2e-10}, "max", reg)
    ok = (c["err_estimator"] == 2e-10 and c["err_xcheck"] == 3e-11 and c["err_bound"] is None
          and c["err_class"] == "estimator" and c["err_rule"] == "max")
    reg2 = [dict(e) for e in reg]
    next(e for e in reg2 if e["err_kind"] == "weak pivot")["class"] = "bound"
    c2 = columns({"fits d6": 3e-11, "weak pivot": 2e-10}, "max", reg2)
    caught = c2["err_bound"] == 2e-10 and any(b.startswith("C2") for b in check(read(TABLE), reg2))
    # export_delta_all.py appends " one-sided" to the largest term of a chain_fit row when some comparison fits do not reach its D: every
    # spelling it can write is registered, and a pattern without the suffix would leave one out
    spell = [n + sfx for n in ("runs", "projector", "projector first order", "fits d6", "fits d10", "fits d6 interp", "fits d10 interp")
             for sfx in ("", " one-sided")]
    spelled = all(len(match(reg, k)) == 1 for k in spell)
    reg3 = [dict(e) for e in reg]
    next(e for e in reg3 if e["err_kind"] == "runs")["pattern"] = "runs"
    gap = not match(reg3, "runs one-sided")
    print(f"verify: columns {'ok' if ok else 'DIFFERS'}; planted bound label {'caught' if caught else 'MISSED'}; "
          f"one-sided spellings {'registered' if spelled else 'MISSING'}, a pattern without the suffix {'misses one' if gap else 'ACCEPTS IT'}")
    return 0 if ok and caught and spelled and gap else 1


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
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    if args and args[0] == "selftest":
        return selftest()
    if not args or args[0] not in ("check", "table", "controls"):
        print(__doc__)
        return 2
    rows = read(opt.get("table", TABLE))
    registry = read(opt.get("registry", REGISTRY))
    if args[0] == "controls":
        return 0 if controls(rows, registry) else 1
    if args[0] == "table":
        table(rows, registry, opt["out"])
        print(f"verify: {len(registry)} err_kinds written to {opt['out']}")
        return 0
    if "mutate" in opt:
        rows, registry = mutate(opt["mutate"], rows, registry)
    bad = check(rows, registry)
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
