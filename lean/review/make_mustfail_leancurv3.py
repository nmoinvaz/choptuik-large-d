#!/usr/bin/env python3
"""#1329 (leancurv3, rows 123 to 136): writes lean/review/Axioms_leancurv3.lean and lean/review/MustFail_leancurv3*.lean from the
sources of the library, with the generator of the leanmap files (`make_mustfail_leanmap.py`).

For every theorem of the files of `FILES` it emits `wrong_<name>`: the same
binders, the conclusion `P` replaced by `¬ (P)`, and the proof script of the true theorem. The proof of `P` cannot prove
`¬ P`, so each copy must fail. Lean stops at 100 errors and `set_option maxErrors` in a file does not lift that, so the
copies are split into files, each with fewer than 100 errors; the count of each is read off a run (`PARTS`).

    python3 review/make_mustfail_leancurv3.py            write the files
    python3 review/make_mustfail_leancurv3.py --check    exit 1 if a file differs from what the sources give
"""
import importlib.util
import sys
from pathlib import Path

LEAN = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("mfm", LEAN / "review" / "make_mustfail_leanmap.py")
mfm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mfm)
mfm.KEEP = mfm.KEEP + ("local notation",)

FILES = ["NKMajorantFix", "NKMajorantGrow", "NKHypCurv3", "NKMajorantCalc", "NKMajorantSlope", "NKHypCurv4"]
IMPORTS = [f"import DSS.{f}" for f in FILES]
INSTANCES = ["DSS.NKHypCurv3.instNormOneS"]
AXOUT = LEAN / "review" / "Axioms_leancurv3.lean"
# (file, source modules, errors read off a run)
PARTS = [("MustFail_leancurv3", FILES[:3], 73, (0, 1000)), ("MustFail_leancurv3_2", FILES[3:4], 82, (0, 1000)), ("MustFail_leancurv3_3", FILES[4:], 21, (0, 1000))]


def sections(files, emit, rng=(0, 10 ** 6)):
    out, count, idx = [], 0, 0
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
                idx += 1
                if not (rng[0] < idx <= rng[1]): continue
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


def build_mustfail(name, files, errors, rng=(0, 10 ** 6)):
    out = IMPORTS + [""]
    out += ["/-!",
            "#1329 (leancurv3, proof/FORMAL.md rows 123 to 136): for every theorem of " + ", ".join(f"`DSS/{f}.lean`" for f in files)
            + ", a copy `wrong_<name>` whose",
            "conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.",
            "From `lean/`:", "", f"    lake env lean review/{name}.lean     -- exit 1, with {errors} errors", "",
            "Made by `review/make_mustfail_leancurv3.py` from the sources.", "-/", ""]
    body, n = sections(files, lambda w: w[1], rng)
    return "\n".join(out + body) + "\n", n


def build_axioms():
    out = IMPORTS + [""]
    out += ["/-!", "Axioms of the theorems of " + ", ".join(f"`DSS/{f}.lean`" for f in FILES) + " (#1329, leancurv3, proof/FORMAL.md rows 123 to 136). Run from `lean/` after `lake build`:", "",
            "    lake env lean review/Axioms_leancurv3.lean", "",
            "Every theorem must list only propext, Classical.choice and Quot.sound (`decide +kernel` adds none).",
            "Made by `review/make_mustfail_leancurv3.py` from the sources.", "-/", ""]
    body, n = sections(FILES, lambda w: f"#print axioms {w[0]}")
    body += [f"#print axioms {name}" for name in INSTANCES]
    return "\n".join(out + body) + "\n", n + len(INSTANCES)


if __name__ == "__main__":
    check = "--check" in sys.argv
    bad = False
    sa, na = build_axioms()
    if check:
        bad |= (AXOUT.read_text() if AXOUT.exists() else "") != sa
    else:
        AXOUT.write_text(sa)
        print(f"wrote {AXOUT} with {na} #print axioms")
    for name, files, errors, rng in PARTS:
        path = LEAN / "review" / f"{name}.lean"
        s, n = build_mustfail(name, files, errors, rng)
        if check:
            bad |= (path.read_text() if path.exists() else "") != s
        else:
            path.write_text(s)
            print(f"wrote {path} with {n} wrong_ theorems")
    if check:
        sys.exit(1 if bad else 0)
