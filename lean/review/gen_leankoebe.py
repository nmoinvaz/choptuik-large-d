#!/usr/bin/env python3
"""Generate review/MustFail_leankoebe{,_b}.lean and review/Axioms_leankoebe.lean from the library sources (#1329, leankoebe).

    python3 review/gen_leankoebe.py        # from lean/; rewrites the three files

Each MustFail theorem x of namespace N gets `wrong_x` in N. Main theorems get a changed statement (MUT below); the others
get a false conjunct `0 = 1` added to the conclusion. The proof is `apply x <;> assumption`, which cannot close it.
"""
import re, sys, os
LEAN = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FILES = [  # (module, namespace)
    ("ReflectionPrinciple", "DSS.Reflection"), ("KoebeSqrt", "DSS.Koebe"), ("Koebe", "DSS.Koebe"),
    ("KoebeTopology", "DSS.Koebe"), ("KoebeFourier", "DSS.Koebe"), ("KoebeAreaPolar", "DSS.Koebe"),
    ("KoebeAreaVol", "DSS.Koebe"), ("KoebeEllipse", "DSS.Koebe"), ("KoebeArea", "DSS.Koebe"),
    ("KoebeLemma1", "DSS.Koebe"), ("KoebeFinal", "DSS.Koebe"), ("KoebeStep3", "DSS.Koebe"),
    ("KoebeSharp", "DSS.Koebe"),
]
# name -> list of (old, new) on the signature text; ("REMOVE", hyp) drops the binder `(hyp : ...)`
MUT = {
 "reflection_core": [("REMOVE", "hr")], "reflection_line": [("REMOVE", "hr")],
 "reflect_horizontal_up": [("REMOVE", "hr")], "reflect_horizontal_down": [("REMOVE", "hr")],
 "reflect_vertical_right": [("REMOVE", "hr")], "reflect_vertical_left": [("REMOVE", "hr")],
 "omission": [("‖deriv φ 0 - w‖ ≤ 2", "‖deriv φ 0 - w‖ ≤ 1")],
 "bieberbach_a2": [("‖deriv (dslope f 0) 0‖ ≤ 2", "‖deriv (dslope f 0) 0‖ ≤ 1")],
 "bieberbach_a2_thm": [("‖deriv (dslope f 0) 0‖ ≤ 2", "‖deriv (dslope f 0) 0‖ ≤ 1")],
 "koebe_quarter": [("1 / 4 ≤ ‖w‖", "1 / 3 ≤ ‖w‖")], "koebe_quarter_thm": [("1 / 4 ≤ ‖w‖", "1 / 3 ≤ ‖w‖")],
 "koebe_distortion": [("≤ 4 * ‖G c‖", "≤ 3 * ‖G c‖")], "koebe_distortion_thm": [("≤ 4 * ‖G c‖", "≤ 3 * ‖G c‖")],
 "lemma1_line": [("≤ 4 * ‖ζ ω - c₀‖", "≤ 3 * ‖ζ ω - c₀‖")], "lemma1_line_thm": [("≤ 4 * ‖ζ ω - c₀‖", "≤ 3 * ‖ζ ω - c₀‖")],
 "lemma1_open_side": [("≤ 4 * ‖ζ ω - c₀‖", "≤ 3 * ‖ζ ω - c₀‖")], "lemma1_open_side_thm": [("≤ 4 * ‖ζ ω - c₀‖", "≤ 3 * ‖ζ ω - c₀‖")],
 "lemma1_ratio_thm": [("≤ 4 / d", "≤ 3 / d")],
 "area_ineq": [("π * (R + 2 * (M / R ^ 2)) ^ 2", "π * R ^ 2")],
 "annulus_integral_Q": [("π * (R ^ 2 - r ^ 2) +", "π * (R ^ 2 + r ^ 2) +")],
 "radial_integral": [("π * (R ^ 2 - r ^ 2) +", "π * (R ^ 2 + r ^ 2) +")],
 "Qc_integral": [("2 * π * (1 +", "π * (1 +")],
 "polar_inner": [("ρ * (2 * π * (1 +", "ρ * (π * (1 +")],
 "ellipse_volume": [("(1 - ‖β‖ ^ 2) *", "(1 + ‖β‖ ^ 2) *")],
 "ellL_det": [("= 1 - ‖β‖ ^ 2", "= 1 + ‖β‖ ^ 2")],
 "vol_image_eq": [("ENNReal.ofReal (‖G' z‖ ^ 2)", "ENNReal.ofReal ‖G' z‖")],
 "det_mul_real": [("= ‖c‖ ^ 2", "= ‖c‖")],
 "exp_int_integral": [("= 0", "= 1")], "circle_vanish_pos": [("= 0", "= 1")], "circle_vanish_neg": [("= 0", "= 1")],
 "cone_smooth_iff": [("↔ (g t₀).im = 0", "↔ (g t₀).re = 0")],
 "cone_smooth_iff_ode": [("↔ (g t₀).im = 0", "↔ (g t₀).re = 0")],
 "real_of_ode": [("REMOVE", "hsymm")],
 "cone_smooth_of_real": [("REMOVE", "hr")],
 "real_of_cone_smooth": [("REMOVE", "hr")],
 "area_limit_R": [("c ^ 2 ≤ r ^ 4", "c ^ 2 ≤ r ^ 2")],
 "G_asymp": [("M / ‖z‖ ^ 2", "M / ‖z‖")],
 "norm_mfun_le": [("≤ 2 * ‖p‖", "≤ ‖p‖")],
}
CUSTOM = {  # name -> (signature, proof)
 "areaThm": ("∀ (s₁ s₂ : ℂ) (τ : ℂ → ℂ), DifferentiableOn ℂ τ (ball 0 1) →\n    InjOn (Gfun s₁ s₂ τ) {z | 1 < ‖z‖} → ‖s₂‖ ≤ 1 / 2",
             "intro s₁ s₂ τ hτ hinj\n  exact areaThm s₁ s₂ τ hτ hinj"),
}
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

HEAD = """import DSS.KoebeFinal
import DSS.KoebeStep3
import DSS.KoebeSharp

/-!
#1329 leankoebe: mutated statements of `DSS/ReflectionPrinciple.lean`, `Koebe*.lean` (proof/FORMAL.md rows 70 to 72).
This file must NOT compile. From `lean/`:

    lake env lean review/%(file)s     -- exit 1, with %(n)d errors

Each `wrong_x`, declared in the namespace of the library's `x`, is its statement changed so that it is false or
unprovable (a changed constant, a dropped hypothesis), or, for a helper lemma, its conclusion with a false conjunct
`0 = 1` added. The proof is `apply x <;> assumption`, which cannot close it, so every break fails for that reason and
not because a name is unknown. Made by `review/gen_leankoebe.py`.
-/

set_option autoImplicit false
"""
NSHEAD = """
namespace %s
open Complex Set Metric MeasureTheory Filter Topology
open scoped Real ComplexConjugate Interval

"""
def main_fail():
    groups = {  # output file -> list of (mod, ns)
      "MustFail_leankoebe.lean": [("ReflectionPrinciple","DSS.Reflection"), ("KoebeSqrt","DSS.Koebe"), ("Koebe","DSS.Koebe"),
          ("KoebeTopology","DSS.Koebe"), ("KoebeLemma1","DSS.Koebe"), ("KoebeFinal","DSS.Koebe"), ("KoebeStep3","DSS.Koebe"), ("KoebeSharp","DSS.Koebe")],
      "MustFail_leankoebe_b.lean": [("KoebeFourier","DSS.Koebe"), ("KoebeAreaPolar","DSS.Koebe"), ("KoebeAreaVol","DSS.Koebe"),
          ("KoebeEllipse","DSS.Koebe"), ("KoebeArea","DSS.Koebe")],
    }
    counts = {}
    for fname, mods in groups.items():
        body = []; n = 0
        by_ns = {}
        for mod, ns in mods:
            if not os.path.exists(f"{LEAN}/DSS/{mod}.lean"): continue
            r = make(mod, ns); by_ns.setdefault(ns, []).extend(r); n += len(r)
        txt = ""
        for ns, rs in by_ns.items():
            txt += NSHEAD % ns + "\n".join(rs) + f"\nend {ns}\n"
        counts[fname] = (n, txt)
    sys.stdout.write(repr({k: v[0] for k, v in counts.items()}) + "\n")
    for fname, (n, txt) in counts.items():
        open(f"{LEAN}/review/{fname}", "w").write(HEAD % dict(file=fname, n=n) + txt)


def main_axioms():
    import importlib.util
    spec = importlib.util.spec_from_file_location("ci_review", f"{LEAN}/review/ci_review.py")
    ci = importlib.util.module_from_spec(spec); spec.loader.exec_module(ci)
    MODS = ["ReflectionPrinciple", "KoebeSqrt", "Koebe", "KoebeTopology", "KoebeFourier", "KoebeAreaPolar", "KoebeAreaVol",
            "KoebeEllipse", "KoebeArea", "KoebeLemma1", "KoebeFinal", "KoebeStep3", "KoebeSharp"]
    names = []
    for m in MODS:
        names += ci.declared(open(f"{LEAN}/DSS/{m}.lean").read())
    head = """import DSS.KoebeFinal
import DSS.KoebeStep3
import DSS.KoebeSharp

/-!
Axioms of the #1329 leankoebe library (proof/FORMAL.md rows 70 to 72: `DSS/ReflectionPrinciple.lean`,
`KoebeSqrt.lean`, `Koebe.lean`, `KoebeTopology.lean`, `KoebeFourier.lean`, `KoebeAreaPolar.lean`, `KoebeAreaVol.lean`,
`KoebeEllipse.lean`, `KoebeArea.lean`, `KoebeLemma1.lean`, `KoebeFinal.lean`, `KoebeStep3.lean`, `KoebeSharp.lean`),
every theorem and lemma (%d). Run from `lean/` after `lake build`:

    lake env lean review/Axioms_leankoebe.lean

Every theorem must print only propext, Classical.choice, Quot.sound (no native_decide, no new axiom).
-/

""" % len(names)
    open(f"{LEAN}/review/Axioms_leankoebe.lean", "w").write(head + "\n".join(f"#print axioms {n}" for n in sorted(names)) + "\n")
    print(len(names), "theorems")


if __name__ == "__main__":
    main_fail()
    main_axioms()
