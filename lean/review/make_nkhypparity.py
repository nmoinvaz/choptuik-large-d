#!/usr/bin/env python3
"""#1329 (leancurv, row 101): writes the generated part of lean/DSS/NKHypParity.lean.

The theorems of `NKHypGrow` that take `hn : n.Check ρ`, and `NKBindBox.box_certificate`, are copied with `n.CheckP ρ` (`Check` without `hXA1`, see
`NKHypCheck.lean`) and the name `<name>P`; the copy of `box_certificate` also runs the column chain with `XhP` (X-hat on the odd part) and takes
`hAf : 1/sqrt(1 + wlow^2) + ef <= XA` in place of `hXA1`. Every proof is the original's. `--check` exits 1 if the file differs from what the sources give.

    python3 review/make_nkhypparity.py            rewrite the generated part
    python3 review/make_nkhypparity.py --check
"""
import re
import sys
from pathlib import Path

LEAN = Path(__file__).resolve().parents[1]
BEGIN, END = "-- BEGIN GENERATED (review/make_nkhypparity.py)", "-- END GENERATED"
COPIES = ["cell_key", "flds_of_nodes", "hF_of_nodes", "hXAcol_of_nodes", "hC_hnum_of_numbers", "hC_hnum_of_data", "cell_sigma_at", "hW_of_nodes",
          "nodeBd_of_ok"]
STARTERS = ("/--", "theorem", "noncomputable", "def ", "structure", "end ", "section", "open ", "variable", "namespace", "lemma", "set_option", "instance", "abbrev")


def block(text, name):
    m = re.search(r"^theorem " + re.escape(name) + r"\b", text, re.M)
    start = m.start()
    pre = text.rfind("\n\n", 0, start)
    seg = text[pre + 2:start]
    if seg.startswith("/--"):
        start = pre + 2
    lines = text[m.start():].split("\n")
    end = m.start()
    pos = m.start()
    for k, ln in enumerate(lines):
        if k > 0 and lines[k - 1].strip() == "" and ln.startswith(STARTERS):
            break
        pos += len(ln) + 1
    return text[start:pos].rstrip() + "\n"


def generate():
    grow = (LEAN / "DSS" / "NKHypGrow.lean").read_text()
    box = (LEAN / "DSS" / "NKBindBox.lean").read_text()
    out = [BEGIN, ""]
    names = COPIES
    for nm in names:
        b = block(grow, nm)
        b = b.replace("n.Check ρ", "n.CheckP ρ")
        for c in names:
            b = re.sub(r"(?<![\w.'])" + re.escape(c) + r"(?![\w'])", c + "P", b)
        out.append(b)
    b = block(box, "box_certificate")
    b = b.replace("n.Check ρ", "n.CheckP ρ")
    b = re.sub(r"theorem box_certificate\b", "theorem box_certificate2", b)
    b = b.replace("‖x - chebPoly n.K cx n.a n.b e‖) :\n    BoxConcl ρ n cx := by", "‖x - chebPoly n.K cx n.a n.b e‖)\n    (hAf : 1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + (n.ef : ℝ) ≤ n.ell.XA) :\n    BoxConcl ρ n cx := by", 1)
    # X-hat on the odd part
    b = b.replace("have hXO : ∀ w ∈ Ell (n.vr : ℝ), ‖XhPoly (ρ := ρ) n.K' (blockCo n.J n.M) Mat w‖ ≤ n.ell.XO := fun w hw =>\n    (XhPoly_norm_le",
                  "have hXO : ∀ w ∈ Ell (n.vr : ℝ), ‖XhP (ρ := ρ) n.K' (blockCo n.J n.M) Mat w‖ ≤ n.ell.XO := fun w hw =>\n    (XhP_norm_le _ _ _ _).trans <| (XhPoly_norm_le")
    b = b.replace("have hXd : DifferentiableOn ℂ (XhPoly (ρ := ρ) n.K' (blockCo n.J n.M) Mat) (Ell (n.vr : ℝ)) :=\n    (XhPoly_differentiable _ _ _).differentiableOn",
                  "have hXd : DifferentiableOn ℂ (XhP (ρ := ρ) n.K' (blockCo n.J n.M) Mat) (Ell (n.vr : ℝ)) :=\n    (XhP_differentiable _ _ _).differentiableOn")
    b = b.replace("XhPoly n.K' (blockCo n.J n.M) Mat (x : ℂ) (w : XP ρ) =\n      ((XPoly n.K' (blockCo n.J n.M) Mat n.a n.b (n.c + n.h * x) w : EOdd ρ) : XP ρ) := fun x _ w =>\n    XhPoly_real",
                  "XhP n.K' (blockCo n.J n.M) Mat (x : ℂ) (w : XP ρ) =\n      ((XPoly n.K' (blockCo n.J n.M) Mat n.a n.b (n.c + n.h * x) w : EOdd ρ) : XP ρ) := fun x _ w =>\n    XhP_real")
    b = b.replace("‖XhPoly n.K' (blockCo n.J n.M) Mat (x : ℂ) ((thetaX ρ).symm (Aop", "‖XhP n.K' (blockCo n.J n.M) Mat (x : ℂ) ((thetaX ρ).symm (Aop")
    b = b.replace("‖XhPoly n.K' (blockCo n.J n.M) Mat (x : ℂ) ((thetaX ρ).symm (Ader", "‖XhP n.K' (blockCo n.J n.M) Mat (x : ℂ) ((thetaX ρ).symm (Ader")
    b = b.replace("""    have h1e : 1 + (n.c + n.h * x) ≤ (n.ell.XA : ℝ) := by
      have := hn.hXA1; have := hex.2.trans hn.hef; linarith
    exact hXA_of_cols hn.hK' (blockCo_odd n.J n.M) Mat (x : ℂ) (le_trans (by exact_mod_cast hn.ha) hex.1) hωne h1e (hXAcol x hx Y ω hY) f""",
                  """    have h1e : 1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + (n.c + n.h * x) ≤ (n.ell.XA : ℝ) := by
      have := hex.2.trans hn.hef; linarith
    exact hXA_odd hn.hK' (blockCo_odd n.J n.M) Mat (x : ℂ) (le_trans (by exact_mod_cast hn.ha) hex.1) hωne hw0 hw h1e (hXAcol x hx Y ω hY) f""")
    b = b.replace("""    have h1e : 1 + (n.c + n.h * x) ≤ (n.ell.XA : ℝ) := by
      have := hn.hXA1; have := hex.2.trans hn.hef; linarith
    have hXAd'""",
                  """    have h1e : 1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + (n.c + n.h * x) ≤ (n.ell.XA : ℝ) := by
      have := hex.2.trans hn.hef; linarith
    have hXAd'""")
    b = b.replace("exact hXAd_of_cols hn.hK' (blockCo_odd n.J n.M) Mat (x : ℂ) (le_trans (by exact_mod_cast hn.ha) hex.1) hωne h1e hXAd'",
                  "exact hXAd_odd hn.hK' (blockCo_odd n.J n.M) Mat (x : ℂ) (le_trans (by exact_mod_cast hn.ha) hex.1) hωne hw0 hw h1e hXAd'")
    out.append(b)
    out.append(END)
    return "\n".join(out) + "\n"


def main():
    p = LEAN / "DSS" / "NKHypParity.lean"
    text = p.read_text()
    i, j = text.index(BEGIN), text.index(END) + len(END) + 1
    new = text[:i] + generate() + text[j:]
    if "--check" in sys.argv:
        sys.exit(0 if new == text else 1)
    p.write_text(new)


if __name__ == "__main__":
    main()
