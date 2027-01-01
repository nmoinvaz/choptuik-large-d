#!/usr/bin/env python3
"""gen_react.py: writes lean/DSS/ModeShiftReactR.lean, the remainders R1 and R2 of the finite-D identity (#1329 piece 4),
from solver/newmath/mode_reaction_R.txt (#1326; proof/A_all_modes_shift.md section 5).

    python3 review/gen_react.py [--src=FILE]            writes DSS/ModeShiftReactR.lean
    python3 review/gen_react.py [--src=FILE] --check    exit 0 when the file on disk is what the source gives
                                                        and its terms read back to the source's R1, R2
    --mutate=coef | drop | sign   changes one term of the output: --check exits 1
    FILE is solver/newmath/mode_reaction_R.txt when --src is not given

The source's R1 and R2 are the remainders rho - (tau part), each divisible by e. The Lean R1, R2 are those divided by e,
term by term, so that rho1 = D^2 tau + e R1 and rho2 = -kappa D tau/(2 (1 - e)) + e R2.
Run from lean/ with python3 and sympy."""
import os
import re
import sys

import sympy as sp

here = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(here, "..", "DSS", "ModeShiftReactR.lean")
args = sys.argv[1:]
src = next((v[6:] for v in args if v.startswith("--src=")), os.path.join(here, "..", "..", "solver", "newmath", "mode_reaction_R.txt"))
mutate = next((v[9:] for v in args if v.startswith("--mutate=")), None)
check = "--check" in args
assert mutate in (None, "coef", "drop", "sign")

e, s, H = sp.symbols("e s H")
JETS = {"k": 3, "z": 3, "f": 3, "w": 3, "a": 2}
NAMES = ["e", "s", "H"] + [f"{n}{j}" for n in "kzfwa" for j in range(4 if n in "zw" else (3 if n in "kf" else 2))]
SYM = {n: sp.Symbol(n) for n in NAMES}


def read(path):
    out = {}
    for l in open(path).read().splitlines():
        if l.startswith("#") or " = " not in l: continue
        k, v = l.split(" = ", 1)
        out[k] = sp.sympify(v.split("   #")[0], locals=SYM)
    return out


def split_terms(expr):
    """(coefficient (Rational), monomial (Mul of symbols and powers)) of each term of expr/e; the common denominator is returned"""
    ex = sp.expand(expr / e)
    terms = sp.Add.make_args(ex)
    den = sp.Integer(1)
    parts = []
    for t in terms:
        n, d = t.as_numer_denom()
        if d.has(e):
            assert den in (1, d) or den == d, (den, d)
            den = d
        else:
            n = n / d
        c, m = n.as_coeff_Mul()
        parts.append((c, m, d if d.has(e) else sp.Integer(1)))
    for c, m, d in parts: assert d in (1, den)
    return parts, den


def lean_mono(m):
    fs = []
    for f in sp.Mul.make_args(m):
        b, x = f.as_base_exp()
        if b == 1: continue
        assert b.is_Symbol and x.is_Integer and x > 0, f
        fs.append(str(b) if x == 1 else f"{b} ^ {x}")
    return " * ".join(fs) if fs else "1"


def lean_coef(c):
    c = sp.Rational(c)
    if c.q == 1: return str(c.p)
    return f"({c.p} / {c.q} : K)"


def term_text(c, m):
    mm = lean_mono(m)
    if mm == "1": return lean_coef(c)
    if c == 1: return mm
    if c == -1: return f"-{mm}"
    return f"{lean_coef(c)} * {mm}"


def body(parts, den):
    ts = []
    for i, (c, m, d) in enumerate(parts):
        if mutate == "coef" and i == 7: c = c + 1
        if mutate == "sign" and i == 3: c = -c
        if mutate == "drop" and i == 11: continue
        ts.append(term_text(c, m))
    out = ts[0]
    for t in ts[1:]:
        out += "\n    - " + t[1:] if t.startswith("-") else "\n    + " + t
    return out


def readback(text, dtxt):
    """the Lean text of one definition read back as a sympy expression"""
    t = re.sub(r"\((-?\d+) / (\d+) : K\)", r"Rational(\1, \2)", text).replace("^", "**")
    ex = sp.sympify(t, locals={**SYM, "Rational": sp.Rational})
    return ex / (2 * e - 2) if dtxt else ex


def used(back):
    return sorted((str(v) for v in back.free_symbols if str(v)[0] in "kzfwa" and str(v)[1:].isdigit()),
                  key=lambda n: ("kzfwa".index(n[0]), int(n[1:])))


def main():
    R = read(src)
    chunks = []
    ok = True
    for nm in ("R1", "R2"):
        parts, den = split_terms(R[nm])
        b = body(parts, den)
        dtxt = "" if den == 1 else " / (2 * e - 2)"
        back = readback(b, dtxt)
        ok &= sp.cancel(sp.together(e * back - R[nm])) == 0
        assert den == 1 or sp.expand(den - (2 * e - 2)) == 0
        ex = sp.expand(back * (2 * e - 2))
        ok &= all(sum(sp.degree(t, v) for v in t.free_symbols if str(v)[0] in "fwa" and str(v)[1:].isdigit()) == 1
                  for t in sp.Add.make_args(ex))
        chunks.append((nm, len(parts), b, dtxt, used(back)))
    text = HEADER.format(n1=chunks[0][1], n2=chunks[1][1])
    for nm, n_terms, b, dtxt, js in chunks:
        sig = "(e s H " + " ".join(js) + " : K)"
        wrap = f"(\n    {b}){dtxt}" if dtxt else f"\n    {b}"
        text += f"\ndef {nm} {sig} : K :={wrap}\n"
    for nm, n_terms, b, dtxt, js in chunks:
        text += linear(nm, js)
    text += "\nend DSS.ModeShiftReact\n"
    if check:
        cur = open(OUT).read() if os.path.exists(OUT) else ""
        good = ok and cur == text
        print(f"{'ok' if good else 'FAIL'}: file matches regeneration {cur == text}; terms read back to the source's R1, R2 and linear in (f, w, a): {ok}")
        return 0 if good else 1
    open(OUT, "w").write(text)
    print(f"wrote {OUT}: R1 {chunks[0][1]} terms, R2 {chunks[1][1]} terms, read-back and linearity ok: {ok}")
    return 0 if ok else 1


def linear(nm, js):
    fwa = [n for n in js if n[0] in "fwa"]
    rest = [n for n in js if n[0] not in "fwa"]
    pr = [n + "'" for n in fwa]
    base = "e s H " + " ".join(rest)
    def call(xs): return f"{nm} {base} " + " ".join(xs)
    decl = f"(e s H {' '.join(rest)} : K) ({' '.join(fwa)} {' '.join(pr)} : K)"
    decl2 = f"(e s H {' '.join(rest)} c : K) ({' '.join(fwa)} : K)"
    summ = [f"({n} + {n}')" for n in fwa]
    smul = [f"(c * {n})" for n in fwa]
    zero = ["0"] * len(fwa)
    return f"""
theorem {nm}_add {decl} :
    {call(summ)} =
      {call(fwa)} + {call(pr)} := by
  unfold {nm}; ring

theorem {nm}_smul {decl2} :
    {call(smul)} = c * {call(fwa)} := by
  unfold {nm}; ring

theorem {nm}_zero (e s H {' '.join(rest)} : K) : {call(zero)} = 0 := by
  unfold {nm}; ring
"""


HEADER = """import Mathlib.Algebra.Field.Basic
import Mathlib.Tactic.Ring

/-!
# The remainders R₁ and R₂ of the finite-D identity (#1329, piece 4; proof/A_all_modes_shift.md §5)

Generated by `review/gen_react.py` from `solver/newmath/mode_reaction_R.txt` (#1326); do not edit by hand.
`R1` has {n1} terms and `R2` has {n2} (the source's remainders divided by `e` term by term; `R2` carries the common
denominator `2 e - 2`). The arguments are the jets `k j = D^j κ`, `z j = D^j ζ`, `f j = D^(j+1) u`, `w j = D^j u_s`,
`a j = D^j a`, and `H = E`, `e`, `s`. The theorems about them (the identity, the linearity) are in
`DSS/ModeShiftReact.lean` and below.
-/

namespace DSS.ModeShiftReact

variable {{K : Type*}} [Field K]
"""


if __name__ == "__main__":
    sys.exit(main())
