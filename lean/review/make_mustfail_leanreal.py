#!/usr/bin/env python3
"""#1329 (leanreal, rows 64 to 66): writes lean/review/Axioms_leanreal.lean and lean/review/MustFail_leanreal*.lean from the
sources of the library, with the generator of the leanmap files (`make_mustfail_leanmap.py`).

For every theorem of `NKReal`, `NKFieldWF`, `NKCenterData`, `NKCenters` and `NKNodes` it emits `wrong_<name>`: the same
binders, the conclusion `P` replaced by `¬ (P)`, and the proof script of the true theorem. The proof of `P` cannot prove
`¬ P`, so each copy must fail. Lean stops at 100 errors and `set_option maxErrors` in a file does not lift that, so the
copies are split into files, each with fewer than 100 errors; the count of each is read off a run (`PARTS`).

    python3 review/make_mustfail_leanreal.py            write the files
    python3 review/make_mustfail_leanreal.py --check    exit 1 if a file differs from what the sources give
"""
import importlib.util
import sys
from pathlib import Path

LEAN = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("mfm", LEAN / "review" / "make_mustfail_leanmap.py")
mfm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mfm)

IMPORTS = ["import DSS.NKReal", "import DSS.NKFieldWF", "import DSS.NKCenterData", "import DSS.NKCenters", "import DSS.NKNodes", "import DSS.NKSmooth", "import DSS.NKCheb", "import DSS.NKBern", "import DSS.NKSzego", "import DSS.NKBoxStep", "import DSS.NKFinalReal"]
FILES = ["NKReal", "NKFieldWF", "NKCenterData", "NKCenters", "NKNodes", "NKSmooth", "NKCheb", "NKBern", "NKSzego", "NKBoxStep", "NKFinalReal"]
AXOUT = LEAN / "review" / "Axioms_leanreal.lean"
# (file, source modules, errors read off a run)
PARTS = [("MustFail_leanreal", ["NKReal"], 75),
         ("MustFail_leanreal_2", ["NKFieldWF"], 24),
         ("MustFail_leanreal_3", ["NKCenterData", "NKCenters", "NKNodes"], 40),
         ("MustFail_leanreal_4", ["NKSmooth", "NKCheb"], 56),
         ("MustFail_leanreal_5", ["NKBern", "NKBoxStep", "NKFinalReal"], 40),
         ("MustFail_leanreal_6", ["NKSzego"], 29)]


def sections(files, emit):
    out, count = [], 0
    for f in files:
        text = (LEAN / "DSS" / f"{f}.lean").read_text()
        out.append(f"-- {f}")
        for it in mfm.items(text):
            first = mfm.strip_doc(it).lstrip()
            if any(first.startswith(k) for k in mfm.KEEP) and not first.startswith(("end Ops",)) or first.startswith("end "):
                if first.startswith(("import", "/-")):
                    continue
                out.append(mfm.strip_doc(it))
                continue
            w = mfm.wrong(it)
            if w:
                name, text = w
                if "." in name:
                    # a dotted name `A.b` is declared as `wrong_b` inside `namespace A`, so that the break reaches `A.b`
                    ns, last = name.rsplit(".", 1)
                    text = text.replace("theorem wrong_" + name.replace(".", "_"), "theorem wrong_" + last, 1)
                    w = (name, f"namespace {ns}\n{text}\nend {ns}")
                out.append(emit(w))
                count += 1
        out.append("")
    return out, count


def build_mustfail(name, files, errors):
    out = IMPORTS + [""]
    out += ["/-!",
            "#1329 (leanreal, proof/FORMAL.md rows 64 to 66): for every theorem of " + ", ".join(f"`DSS/{f}.lean`" for f in files)
            + ", a copy `wrong_<name>` whose",
            "conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.",
            "From `lean/`:", "", f"    lake env lean review/{name}.lean     -- exit 1, with {errors} errors", "",
            "Made by `review/make_mustfail_leanreal.py` from the sources.", "-/", ""]
    body, n = sections(files, lambda w: w[1])
    return "\n".join(out + body) + "\n", n


def build_axioms():
    out = IMPORTS + [""]
    out += ["/-!", "Axioms of the theorems of `DSS/NKReal.lean`, `NKFieldWF.lean`, `NKCenterData.lean`, `NKCenters.lean`, `NKNodes.lean`, `NKSmooth.lean`, `NKCheb.lean`, `NKBern.lean`, `NKSzego.lean`, `NKBoxStep.lean`, `NKFinalReal.lean`",
            "(#1329, leanreal, proof/FORMAL.md rows 64 to 66). Run from `lean/` after `lake build`:", "",
            "    lake env lean review/Axioms_leanreal.lean", "",
            "Every theorem must list only propext, Classical.choice and Quot.sound (`decide +kernel` adds none).",
            "Made by `review/make_mustfail_leanreal.py` from the sources.", "-/", ""]
    body, n = sections(FILES, lambda w: f"#print axioms {w[0]}")
    return "\n".join(out + body) + "\n", n


if __name__ == "__main__":
    check = "--check" in sys.argv
    bad = False
    sa, na = build_axioms()
    if check:
        bad |= (AXOUT.read_text() if AXOUT.exists() else "") != sa
    else:
        AXOUT.write_text(sa)
        print(f"wrote {AXOUT} with {na} #print axioms")
    for name, files, errors in PARTS:
        path = LEAN / "review" / f"{name}.lean"
        s, n = build_mustfail(name, files, errors)
        if check:
            bad |= (path.read_text() if path.exists() else "") != s
        else:
            path.write_text(s)
            print(f"wrote {path} with {n} wrong_ theorems")
    if check:
        sys.exit(1 if bad else 0)
