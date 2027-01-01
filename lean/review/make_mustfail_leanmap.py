#!/usr/bin/env python3
"""#1329 (leanmap, rows 61 to 63): writes lean/review/MustFail_leanmap*.lean (four files) from the sources of the library.

For every theorem of the files of the map F (NKAlgebra .. NKFinal) it emits `wrong_<name>`: the same binders, the
conclusion `P` replaced by `¬ (P)`, and the proof script of the true theorem. The proof of `P` cannot prove `¬ P`, so
each copy must fail. The file keeps the namespaces, `open`, `variable`, `section` and `omit` lines of the sources, so a
copy elaborates in the same context as the theorem. Definitions are not copied (they come from the imports).

    python3 review/make_mustfail_leanmap.py            write the four MustFail_leanmap*.lean
    python3 review/make_mustfail_leanmap.py --check    exit 1 if the file differs from what the sources give
"""
import re
import sys
from pathlib import Path

LEAN = Path(__file__).resolve().parents[1]
AXOUT = LEAN / "review" / "Axioms_leanmap.lean"
# Lean stops at 100 errors and `set_option maxErrors` in a file does not lift that (the option is read from the command
# line only), so the copies are split into files of fewer than 100 errors each; `ERRORS` is read off a run of each.
PARTS = [("MustFail_leanmap", ["NKAlgebra", "NKOps", "NKMult"], 98),
         ("MustFail_leanmap_2", ["NKMap", "NKVolterra", "NKFixed"], 96),
         ("MustFail_leanmap_3", ["NKField", "NKSpace", "NKCertLocal", "NKConcrete"], 40),
         ("MustFail_leanmap_4", ["NKParity", "NKFinal", "NKEval", "NKLemma1"], 78)]
FILES = ["NKAlgebra", "NKOps", "NKMult", "NKMap", "NKVolterra", "NKFixed", "NKField", "NKSpace", "NKCertLocal",
         "NKConcrete", "NKParity", "NKFinal", "NKEval", "NKLemma1"]
# instances and the ext_iff that Lean generates: no `theorem` line in the sources names them
EXTRA = ["Fin1.ext_iff", "Fin1.instNormOneClass", "instCompleteSpaceEOdd", "weight_wt"]
KEEP = ("variable", "open", "namespace", "section", "end", "set_option", "noncomputable section")
SKIP_PREFIX = ("def ", "noncomputable def ", "abbrev ", "instance", "noncomputable instance", "structure ", "class ",
               "attribute", "example", "noncomputable example", "private def", "theorem_skip")


def items(text):
    """Split into top-level items (docstrings kept with the item)."""
    lines = text.split("\n")
    out, cur, in_doc = [], [], False
    for ln in lines:
        starts = ln and not ln[0].isspace()
        if in_doc:
            cur.append(ln)
            if "-/" in ln:
                in_doc = False
            continue
        if starts and (ln.startswith("/--") or ln.startswith("/-!")):
            if cur:
                out.append(cur)
            cur = [ln]
            if "-/" not in ln:
                in_doc = True
            continue
        if starts and not ln.startswith("--"):
            prev_doc = cur and all(c.startswith("/--") or c.startswith(" ") or c == "" or "-/" in c for c in cur[:1]) \
                and cur[-1].rstrip().endswith("-/") and len(cur) >= 1 and cur[0].startswith("/--")
            if cur and not prev_doc and not (cur[-1].startswith("omit") and cur[-1].rstrip().endswith(" in")):
                out.append(cur)
                cur = []
            elif cur and prev_doc is True and cur[0].startswith("/--"):
                pass
            cur.append(ln)
        else:
            cur.append(ln)
    if cur:
        out.append(cur)
    return ["\n".join(c).rstrip("\n") for c in out if "\n".join(c).strip()]


def strip_doc(item):
    m = re.match(r"\s*/--.*?-/\s*", item, re.S)
    return item[m.end():] if m else item


def depth0_split(s, token):
    """First index of `token` at bracket depth 0 in s (binders are bracketed, so this is the statement's colon)."""
    d = 0
    for i, c in enumerate(s):
        if c in "([{⟨":
            d += 1
        elif c in ")]}⟩":
            d -= 1
        elif d == 0 and s.startswith(token, i):
            return i
    return -1


def wrong(item):
    body = strip_doc(item)
    omit = ""
    m = re.match(r"((?:omit[^\n]*in\n)+)", body)
    if m:
        omit, body = m.group(1), body[m.end():]
    body = re.sub(r"^@\[[^\]]*\]\s*", "", body)
    m = re.match(r"(?:protected\s+|private\s+)?(theorem|lemma)\s+(\S+)", body)
    if not m:
        return None
    name = m.group(2)
    rest = body[m.end():]
    # statement ends at the first `:=` at depth 0
    d, j = 0, None
    for i, c in enumerate(rest):
        if c in "([{⟨":
            d += 1
        elif c in ")]}⟩":
            d -= 1
        elif d == 0 and rest.startswith(":=", i):
            j = i
            break
    if j is None:
        return None
    header, proof = rest[:j], rest[j:]
    ks = [x for x in (depth0_split(header, " : "), depth0_split(header, " :\n")) if x >= 0]
    if not ks:
        return None
    k = min(ks)
    binders, concl = header[:k], header[k + 3:]
    wn = "wrong_" + name.replace(".", "_")
    return name, f"{omit}theorem {wn}{binders} : ¬ ({concl.strip()}) {proof}"


def build(name, files, errors):
    out = ["import DSS.NKFinal", "import DSS.NKCertLocal", "import DSS.NKLemma1", ""]
    out += ["/-!",
            "#1329 (leanmap, proof/FORMAL.md rows 61 to 63): for every theorem of " + ", ".join(f"`DSS/{f}.lean`" for f in files) + ", a copy `wrong_<name>` whose",
            "conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.",
            "From `lean/`:", "", f"    lake env lean review/{name}.lean     -- exit 1, with {errors} errors", "",
            "Made by `review/make_mustfail_leanmap.py` from the sources.", "-/", ""]
    count = 0
    for f in files:
        text = (LEAN / "DSS" / f"{f}.lean").read_text()
        out.append(f"-- {f}")
        for it in items(text):
            first = strip_doc(it).lstrip()
            if any(first.startswith(k) for k in KEEP) and not first.startswith(("end Ops",)) or first.startswith("end "):
                if first.startswith(("import", "/-")):
                    continue
                out.append(strip_doc(it))
                continue
            w = wrong(it)
            if w:
                out.append(w[1])
                count += 1
        out.append("")
    s = "\n".join(out)
    return s.replace("NERRORS", "NERRORS"), count


def build_axioms():
    out = ["import DSS.NKFinal", "import DSS.NKCertLocal", "import DSS.NKLemma1", ""]
    out += ["/-!",
            "Axioms of the map `F` of the certificate for every D ≥ 200 (proof/FORMAL.md rows 61 to 63; #1329):",
            "`DSS/NKAlgebra.lean`, `NKOps.lean`, `NKMult.lean`, `NKMap.lean`, `NKVolterra.lean`, `NKFixed.lean`,",
            "`NKField.lean`, `NKSpace.lean`, `NKCertLocal.lean`, `NKConcrete.lean`, `NKParity.lean`, `NKFinal.lean`,",
            "`NKEval.lean`, `NKLemma1.lean`.",
            "Run from `lean/` after `lake build`:", "", "    lake env lean review/Axioms_leanmap.lean", "",
            "Every theorem must list only propext, Classical.choice and Quot.sound (`decide +kernel` adds none).",
            "Made by `review/make_mustfail_leanmap.py` from the sources.", "-/", ""]
    count = 0
    for f in FILES:
        text = (LEAN / "DSS" / f"{f}.lean").read_text()
        out.append(f"-- {f}")
        for it in items(text):
            first = strip_doc(it).lstrip()
            if any(first.startswith(k) for k in KEEP) and not first.startswith(("end Ops",)) or first.startswith("end "):
                if first.startswith(("import", "/-")):
                    continue
                out.append(strip_doc(it))
                continue
            w = wrong(it)
            if w:
                out.append(f"#print axioms {w[0]}")
                count += 1
        out.append("")
    out.append("-- instances and the generated ext_iff")
    out += [f"#print axioms DSS.NKAlgebra.{name}" for name in EXTRA]
    out.append("")
    return "\n".join(out), count + len(EXTRA)


if __name__ == "__main__":
    sa, na = build_axioms()
    if "--check" in sys.argv:
        cur = AXOUT.read_text() if AXOUT.exists() else ""
        if cur != sa:
            sys.exit(1)
    else:
        AXOUT.write_text(sa)
        print(f"wrote {AXOUT} with {na} #print axioms")
    bad = False
    for name, files, errors in PARTS:
        path = LEAN / "review" / f"{name}.lean"
        s, n = build(name, files, errors)
        if "--check" in sys.argv:
            bad |= (path.read_text() if path.exists() else "") != s
        else:
            path.write_text(s)
            print(f"wrote {path} with {n} wrong_ theorems")
    if "--check" in sys.argv:
        sys.exit(1 if bad else 0)
