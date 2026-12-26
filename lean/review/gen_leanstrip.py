#!/usr/bin/env python3
"""Generate review/MustFail_leanstrip{,_2,_3}.lean and review/Axioms_leanstrip.lean from the library sources (#1329, leanstrip).

    python3 review/gen_leanstrip.py        # from lean/; rewrites the files

Each MustFail theorem x of namespace N gets `wrong_x` in N. Main theorems get a changed statement (MUT below); the others
get a false conjunct `0 = 1` added to the conclusion. The proof is `apply x <;> assumption`, which cannot close it.
"""
import re, sys, os
LEAN = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NS = "DSS.Strip"
GROUPS = {  # output file -> modules
    "MustFail_leanstrip.lean": ["StripMap"],
    "MustFail_leanstrip_2.lean": ["StripBoundary"],
    "MustFail_leanstrip_3.lean": ["StripLemma1"],
    "MustFail_leanstrip_4.lean": ["StripStep2", "StripStep2b", "StripCone"],
}
MODULES = [m for ms in GROUPS.values() for m in ms]
MUT = {
 "cot_key": [("L ^ 2 * (cos b / sin b) < 0", "L ^ 2 * (cos b / sin b) > 0")],
 "geom": [("Complex.arg (ζ + κ) < Complex.arg ζ", "Complex.arg ζ < Complex.arg (ζ + κ)")],
 "omegaML_injOn": [("{ζ : ℂ | 0 < ζ.im}", "{ζ : ℂ | 0 ≤ ζ.im}")],
 "omega_injOn": [("{ζ : ℂ | 0 < ζ.im}", "{ζ : ℂ | 0 ≤ ζ.im}")],
 "omegaML_image": [("{ζ : ℂ | 0 < ζ.im} = stripSet", "{ζ : ℂ | 0 ≤ ζ.im} = stripSet")],
 "omega_image": [("{ζ : ℂ | 0 < ζ.im} = slitStrip", "{ζ : ℂ | 0 ≤ ζ.im} = slitStrip")],
 "omegaML_inverse": [("0 < (Z w).im ∧", "(Z w).im < 0 ∧")],
 "omega_inverse": [("0 < (Z w).im ∧", "(Z w).im < 0 ∧")],
 "omegaML_hasDerivAt": [("(L * (ζ - 1) /", "(L * (ζ + 1) /")],
 "omega_hasDerivAt": [("* (ζ - 1) /", "* (ζ + 1) /")],
 "Ufun_zero_neg": [("Ufun M L 0 β < 0", "0 < Ufun M L 0 β")],
 "omegaML_im_top": [("= L * π", "= M * π")],
 "omegaML_im_bot": [("= -(M * π)", "= -(L * π)")],
 "omegaML_im_slit": [("= 0", "= 1")],
 "Fre_one": [("= 0", "= 1")],
 "Fre_nonneg": [("0 ≤ Fre M L x", "0 < Fre M L x")],
 "omegaML_one": [("= 0", "= 1")],
 "kappa_eq": [("= κ", "= 2 * κ")],
 "lemma1_up": [("≤ 4 / d", "≤ 3 / d")], "lemma1_lo": [("≤ 4 / d", "≤ 3 / d")], "lemma1_st": [("≤ 4 / d", "≤ 3 / d")],
 "lemma1_pkg": [("≤ 4 / d", "≤ 3 / d")],
 "omegaML_preimage_bound": [("‖ζ‖ ≤ R", "‖ζ‖ ≤ ε")],
 "step2_fixed": [("‖e‖ ≤ 1 / 2 ∧", "‖e‖ ≤ 1 / 4 ∧")],
 "step2_holomorphic": [("‖e‖ ≤ 1 / 2 ∧", "‖e‖ ≤ 1 / 4 ∧")],
 "step2_real": [("‖e‖ ≤ 1 / 2 ∧", "‖e‖ ≤ 1 / 4 ∧")],
 "step2_upper": [("‖e‖ ≤ 1 / 2 ∧", "‖e‖ ≤ 1 / 4 ∧")],
 "step2_lower": [("‖e‖ ≤ 1 / 2 ∧", "‖e‖ ≤ 1 / 4 ∧")],
 "Top_bound": [("17 / 64 * Real.sqrt 2", "16 / 64 * Real.sqrt 2")],
 "Top_lip": [("15 / 64 * Real.sqrt 2 * ε", "14 / 64 * Real.sqrt 2 * ε")],
 "ai_bound_up": [("4 / d", "3 / d")], "ai_bound_lo": [("4 / d", "3 / d")],
 "cone_re_le": [("≤ -X", "≤ -X - 1")], "step3_link": [("(E (omegaML M L t₀)).im = 0", "(E (omegaML M L t₀)).re = 0")],
 "coneRadius_pos": [("0 <", "0 ≤")],
 "Wup_ai_bound": [("1 / 32", "1 / 64")], "Wlo_ai_bound": [("1 / 32", "1 / 64")],
}
CUSTOM = {}
DECL = re.compile(r"^(theorem|lemma)\s+(\S+)", re.M)

def strip_comments(src):
    out, i, depth = [], 0, 0
    while i < len(src):
        two = src[i:i+2]
        if two == "/-": depth += 1; i += 2; out.append("  ")
        elif depth and two == "-/": depth -= 1; i += 2; out.append("  ")
        elif depth: out.append("\n" if src[i] == "\n" else " "); i += 1
        elif two == "--":
            j = src.find("\n", i); j = len(src) if j < 0 else j
            out.append(" " * (j - i)); i = j
        else: out.append(src[i]); i += 1
    return "".join(out)

def signature(src, start):
    """binders, type of the theorem whose name ends at `start`"""
    depth = 0; i = start; colon = None
    while True:
        c = src[i]
        if c in "([{⟨": depth += 1
        elif c in ")]}⟩": depth -= 1
        elif c == ":" and depth == 0 and src[i+1] != "=":
            colon = i; break
        i += 1
    j = colon + 1; depth = 0
    while True:
        c = src[j]
        if c in "([{⟨": depth += 1
        elif c in ")]}⟩": depth -= 1
        elif src[j:j+2] == ":=" and depth == 0: break
        j += 1
    return src[start:colon].strip(), src[colon+1:j].strip()

def remove_binder(binders, name):
    # drop the parenthesised binder whose name list contains `name`
    out, i = [], 0
    while i < len(binders):
        if binders[i] in "({[":
            depth = 0; j = i
            while True:
                if binders[j] in "({[": depth += 1
                elif binders[j] in ")}]": depth -= 1
                if depth == 0: break
                j += 1
            blk = binders[i:j+1]
            names = blk[1:].split(":")[0].split()
            if name in names and len(names) == 1:
                i = j + 1; continue
            out.append(blk); i = j + 1
        else:
            out.append(binders[i]); i += 1
    return "".join(out)

def make(mod, ns, only=None):
    src = strip_comments(open(f"{LEAN}/DSS/{mod}.lean").read())
    res = []
    for m in DECL.finditer(src):
        name = m.group(2)
        if only and name not in only: continue
        # only theorems at namespace level: check indentation
        if src[src.rfind("\n", 0, m.start())+1:m.start()].strip(): continue
        binders, typ = signature(src, m.end())
        if name in CUSTOM:
            sig, proof = CUSTOM[name]
            res.append(f"theorem wrong_{name} : {sig} := by\n  {proof}\n")
            continue
        if name in MUT:
            b, t = binders, typ
            for old, new in MUT[name]:
                if old == "REMOVE": b = remove_binder(b, new)
                else:
                    assert old in (b + " : " + t), (name, old)
                    if old in t: t = t.replace(old, new)
                    else: b = b.replace(old, new)
            res.append(f"theorem wrong_{name} {b} :\n    {t} := by\n  apply {name} <;> assumption\n")
        else:
            res.append(f"theorem wrong_{name} {binders} :\n    ({typ}) ∧ (0 : ℕ) = 1 := by\n  apply {name} <;> assumption\n")
    return res


HEAD = """import DSS.StripLemma1
import DSS.StripStep2b
import DSS.StripCone
%(extra)s
/-!
#1329 leanstrip: mutated statements of %(mods)s (proof/FORMAL.md rows 79 to 81).
This file must NOT compile. From `lean/`:

    lake env lean review/%(file)s     -- exit 1, with %(n)d errors

Each `wrong_x`, declared in the namespace of the library's `x`, is its statement changed so that it is false or
unprovable (a changed constant, a dropped hypothesis), or, for a helper lemma, its conclusion with a false conjunct
`0 = 1` added. The proof is `apply x <;> assumption`, which cannot close it, so every break fails for that reason and
not because a name is unknown. Made by `review/gen_leanstrip.py`.
-/

set_option autoImplicit false

namespace DSS.Strip
open Real Set Filter Topology Metric MeasureTheory BoundedContinuousFunction
open DSS.EchoFreeContract (bfun)

"""

def main():
    counts = {}
    for fname, mods in GROUPS.items():
        res = []
        for mod in mods:
            res += make(mod, NS)
        extra = "import DSS.StripStep2\n" if any(m.startswith("StripStep2") for m in mods) else ""
        txt = HEAD % dict(file=fname, n=len(res), mods=", ".join(f"`DSS/{m}.lean`" for m in mods), extra=extra)
        txt += "\n".join(res) + "\nend DSS.Strip\n"
        open(f"{LEAN}/review/{fname}", "w").write(txt)
        counts[fname] = len(res)
    print(counts)
    import importlib.util
    spec = importlib.util.spec_from_file_location("ci_review", f"{LEAN}/review/ci_review.py")
    ci = importlib.util.module_from_spec(spec); spec.loader.exec_module(ci)
    names = []
    for m in MODULES:
        names += ci.declared(open(f"{LEAN}/DSS/{m}.lean").read())
    head = """import DSS.StripLemma1
import DSS.StripStep2b
import DSS.StripCone
%s
/-!
Axioms of the #1329 leanstrip library (proof/FORMAL.md rows 79 to 81: %s),
every theorem and lemma (%d). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leanstrip.lean

Every theorem must print only propext, Classical.choice, Quot.sound (no native_decide, no new axiom).
-/

""" % ("import DSS.StripStep2\n" if any(m.startswith("StripStep2") for m in MODULES) else "",
       ", ".join(f"`DSS/{m}.lean`" for m in MODULES), len(names))
    open(f"{LEAN}/review/Axioms_leanstrip.lean", "w").write(head + "\n".join(f"#print axioms {n}" for n in sorted(names)) + "\n")
    print(len(names), "theorems")

if __name__ == "__main__":
    main()
