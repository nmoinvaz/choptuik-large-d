#!/usr/bin/env python3
"""#1329 (leanbox5, rows 106 to 108): writes lean/review/Axioms_leanbox5.lean and lean/review/MustFail_leanbox5.lean from the
sources of the five-box files, with the generator of the leanmap files (`make_mustfail_leanmap.py`).

For every theorem of `NKFiveChain`, `NKFiveNums`, `NKFiveCert` and `NKFiveFinal` it emits `wrong_<name>`: the same binders, the
conclusion `P` replaced by `¬ (P)`, and the proof script of the true theorem, so each copy must fail. The theorems that
`gen_nk_numbers.py`, `gen_nk_centers.py` and `gen_nk_box5_numbers.py` add for box 5 (`STORED`, `CENTERS`, `PARTIAL`) are broken by hand: a Z too large, a larger
distance, a wrong claim. The error count of the file is read off a run (`ERRORS`).

    python3 review/make_mustfail_leanbox5.py            write the files
    python3 review/make_mustfail_leanbox5.py --check    exit 1 if a file differs from what the sources give
"""
import importlib.util
import sys
from pathlib import Path

LEAN = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("mfm", LEAN / "review" / "make_mustfail_leanmap.py")
mfm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mfm)

FILES = ["NKFiveChain", "NKFiveNums", "NKFiveCert", "NKFiveFinal"]
ERRORS = {"MustFail_leanbox5": 31}
IMPORTS = ["import DSS.NKFiveFinal", "import DSS.NKCenterData", "import DSS.NKStored", "import DSS.NKBoxNumbers5", ""]

# (theorem of NKStored, the break: a statement that is false)
STORED = [
    ("box5_check", "({ box5 with Z := 9965 / 10000 } : Nums).check"),
    ("delta45_joined", "Joined box4.r box5.r (1 / 1000000000000 : ℚ)"),
    ("control_box5_center_not", "control_box5_center.check"),
    ("control_box5_inverse0_not", "control_box5_inverse0.check"),
    ("control_box5_Z_edge_not", "control_box5_Z_edge.check"),
    ("control_box5_R_big_not", "control_box5_R_big.check"),
    ("control_box5_r_big_not", "control_box5_r_big.check"),
]
CENTERS = [
    ("floor5", "¬ (1 ≤ floor omega5)"),
    ("omega_gap45", "¬ (-gap45 ≤ atRight omega4 - atLeft omega5 ∧ atRight omega4 - atLeft omega5 ≤ gap45)"),
    ("control_gap45_not", "¬ (¬ (-(gap45 / 10) ≤ atRight omega4 - atLeft omega5 ∧ atRight omega4 - atLeft omega5 ≤ gap45 / 10))"),
    ("yBudget45_pos", "¬ (0 < yBudget45)"),
]
PARTIAL = [
    ("b5_Zm_lt", "¬ (b5_Zm < box5.Z) := by decide +kernel"),
    ("b5_high_le", "¬ (b5_high ≤ box5.Z) := by decide +kernel"),
    ("b5_wide_le", "¬ (b5_wide ≤ box5.Z) := by decide +kernel"),
    ("b5_R_room", "¬ ((9 / 5 : ℚ) * box5.R < b5_Rmax) := by decide +kernel"),
]
STORED_NS, CENTERS_NS, PARTIAL_NS = "DSS.NKStored", "DSS.NKCenterData", "DSS.NKBoxNumbers5"


def sections(emit_wrong, emit_stored):
    out, count = [], 0
    for f in FILES:
        text = (LEAN / "DSS" / f"{f}.lean").read_text()
        out.append(f"-- {f}")
        for it in mfm.items(text):
            first = mfm.strip_doc(it).lstrip()
            if any(first.startswith(k) for k in mfm.KEEP + ("local notation",)) or first.startswith("end "):
                if first.startswith(("import", "/-")):
                    continue
                out.append(mfm.strip_doc(it))
                continue
            w = mfm.wrong(it)
            if w:
                out.append(emit_wrong(w))
                count += 1
        out.append("")
    for ns, rows, extra in ((STORED_NS, STORED, "open DSS.NKNumbers"), (CENTERS_NS, CENTERS, ""), (PARTIAL_NS, PARTIAL, "open DSS.NKStored")):
        out.append(f"-- {ns} (box 5)")
        out.append(f"namespace {ns}")
        if extra:
            out.append(extra)
        for name, stmt in rows:
            out.append(emit_stored(ns, name, stmt))
            count += 1
        out.append(f"end {ns}")
        out.append("")
    return out, count


def build_axioms():
    out = IMPORTS + ["/-!", "Axioms of the theorems of " + ", ".join(f"`DSS/{f}.lean`" for f in FILES)
                     + " and of the box 5 theorems of `NKStored.lean`, `NKCenterData.lean` and `NKBoxNumbers5.lean` (#1329, leanbox5, proof/FORMAL.md rows 106 to 108).",
                     "Run from `lean/` after `lake build`:", "", "    lake env lean review/Axioms_leanbox5.lean", "",
                     "Every theorem must list only propext, Classical.choice and Quot.sound (`decide +kernel` adds none).",
                     "Made by `review/make_mustfail_leanbox5.py` from the sources.", "-/", ""]
    body, n = sections(lambda w: f"#print axioms {w[0]}", lambda ns, name, stmt: f"#print axioms {ns}.{name}")
    return "\n".join(out + body) + "\n", n


def build_mustfail():
    out = IMPORTS + ["/-!",
                     "#1329 (leanbox5, proof/FORMAL.md rows 106 to 108): for every theorem of " + ", ".join(f"`DSS/{f}.lean`" for f in FILES)
                     + ", a copy `wrong_<name>` whose",
                     "conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem; for the box 5 theorems of the generated files",
                     "`NKStored.lean`, `NKCenterData.lean` and `NKBoxNumbers5.lean`, a false statement. This file must NOT compile.",
                     "From `lean/`:", "", f"    lake env lean review/MustFail_leanbox5.lean     -- exit 1, with {ERRORS['MustFail_leanbox5']} errors", "",
                     "Made by `review/make_mustfail_leanbox5.py` from the sources.", "-/", ""]
    def stored(ns, name, stmt):
        if stmt.endswith("by decide +kernel"):
            return f"theorem wrong_{name} : {stmt}"
        return f"theorem wrong_{name} : {stmt} := by decide +kernel"
    body, n = sections(lambda w: w[1], stored)
    return "\n".join(out + body) + "\n", n


if __name__ == "__main__":
    check = "--check" in sys.argv
    bad = False
    for path, (s, n) in ((LEAN / "review" / "Axioms_leanbox5.lean", build_axioms()),
                         (LEAN / "review" / "MustFail_leanbox5.lean", build_mustfail())):
        if check:
            bad |= (path.read_text() if path.exists() else "") != s
        else:
            path.write_text(s)
            print(f"wrote {path} with {n} theorems")
    if check:
        sys.exit(1 if bad else 0)
