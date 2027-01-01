# paper/family at 08a112d37: factual errors

Read: `paper/family/main.tex` on wip/paper-trim at 08a112d37. Line numbers are those of that file. Wording and
layout are left out.

**Verdict.** One sentence added by the cut is wrong where it stands (1). Six sentences claim more than the files
show (2 to 7). No number or citation key was found wrong.

```
Sec. II    L83        1 FALSE       static solution: true on the light cone, but Fig. 1 beside it shows the center
Sec. IV    L129       2 too strong  solution 1 rises again below D = 3.001
Sec. VIII  L253       3 too strong  "holds from four dimensions to infinity"
           L278       4 too strong  "at D = 4 all rates are real", "each pair meets"
           L306       5 too strong  "none of 148 such evolutions": two parameters were tuned, not one
Sec. IX    L314       6 too strong  even steps are already broken where the forecast uses them
Abstract   L38        7 too strong  "Only Choptuik's solution"
```

1. **false** (L83) "In between its reversals a higher solution comes close to a known static
   solution~\cite{Wyman1981,FranzinSmolic2021}, the closer the higher it is."
   The approach to the static solution was measured on the past light cone. The cut removed "along the light cone"
   and the figure that showed it. The only field the section now shows is the one at the center (Fig. 1), and there
   the solution does not come close to it.
   - paper/reversal/main.tex on merge/pole: the exact solution that joins the static solution to its reverse "has
     no regular center, so it can describe a DSS solution only away from the center"; and of the center: "This rate
     is not constant during a rest, and it differs from solution to solution."
   - solver/newmath/family_fields.csv, the data of Fig. 1: the rate |√2 dφ/d ln T| at the center has a median of 2.60,
     1.92, 1.88, 1.78, 1.77, 1.71 for solutions 1 to 6 and reaches 4.6. It is between 0.9 and 1.1 for at most 1 % of
     a half period. (Central differences of the file's 300 points a period.)
   - The same holds for the introduction (L63), "in how long the field rests between its reversals": at the center
     the field does not rest, and "rests" is no longer explained in the section it points to.

   - Replacement: "In between its reversals a higher solution comes close, on its past light cone, to a known static
     solution~\cite{Wyman1981,FranzinSmolic2021}, the closer the higher it is."
   - Replacement (L63): "in how long the field on the past light cone rests between its reversals"

2. **too strong** (L129) "As $D$ decreases, the period of each of the first three rises to a maximum and then falls."
   The period of solution 1 falls only to 1.917 near D = 3.001 and then rises again, to 2.966 at D = 3.0000056 (best
   points of hp/data/solutions_all_D.csv). The caption of Fig. 2 says the same: "the period of solution 1 passes a
   minimum and rises steeply".

   - Replacement: "As $D$ decreases, the period of each of the first three rises to a maximum and then falls. That
     of solution 1 passes a minimum near $D=3.001$ and rises again."

3. **too strong** (L253) "The rest of this section shows that this holds from four dimensions to infinity, and why."
   The counts are at separate dimensions. Solutions 7 to 11 are counted only at D = ∞. Solution 6 is counted at
   D = 4 to 7 (solver/newmath/growth_flow.csv) and at D = ∞, and nowhere between (Table finite has a dash, and
   finding F1217 lists solutions 2 to 5 only). The same section says "This is an explanation and no proof."

   - Replacement: "The rest of this section gives the counts at $D=4$, at $D=\infty$ and at dimensions in between,
     and why we expect them."

4. **too strong** (L278) "At $D=\infty$ the modes beyond the first are complex pairs, and at $D=4$ all rates are real.
   In between, each pair meets on the real axis and splits into two real rates, which leaves the count unchanged."
   At D = 4 the rates are counted for solutions 1 to 6 only (finding F1422). The meeting was followed for the slowest
   pair of each solution only (solver/inner_conv/data/large_d_rates_meet.csv, block "pair+front", three rates).
   For the other pairs it is inferred from the two ends.

   - Replacement: "At $D=\infty$ the modes beyond the first are complex pairs, and for solutions 2 to 6 at $D=4$ all
     rates are real. We have followed the slowest pair of each solution in between: it meets on the real axis and
     splits into two real rates, which leaves the count unchanged."

5. **too strong** (L306) "At $D=4$ none of 148 such evolutions does."
   "Such" points to evolutions with one parameter tuned. The 148 runs at D = 4 tuned two, the strength and the aim
   (finding F1411: "with its strength and its aim both tuned").

   - Replacement: "At $D=4$, with two parameters of the data tuned, none of 148 evolutions does."

6. **too strong** (L314) "If the steps between neighboring periods at fixed $D$ stay equal, as they nearly are at
   $D=4$, the periods of solutions 4 to 6 reach their maximum only below $D=3.03$."
   The repository already shows that the steps do not stay equal on the way down. Solution 4 crosses even spacing
   near D = 3.72 and is 1.2 % below it at D = 3.15, where it still rises (finding F1382).

   - Replacement: "Even steps at fixed $D$ would put the maxima of solutions 4 to 6 below $D=3.03$. Solution 4 is
     already $1.2\%$ below even spacing at $D=3.15$, where its period still rises."

7. **too strong** (abstract, L38) "Only Choptuik's solution can therefore be the critical solution of a generic
   one-parameter family of spherical data."
   The counts reach solution 11 at D = ∞ and solution 6 at D = 4, and the abstract itself says that the family is
   not proved infinite. The body has the limit (L304, "Among those we counted"); the abstract
   and the introduction (L68) drop it.

   - Replacement: "Of the solutions counted, only Choptuik's can therefore be the critical solution of a generic
     one-parameter family of spherical data."

## A file that is wrong besides the paper

`paper/family/check_paper.py` exits 1 on the whole tree of 08a112d37. One check fails, "cause of the meeting": it
asks for the sentence "Without it the pair stays complex", which the cut removed. All other checks pass, and
`solver/newmath/family_fields.py --check` exits 0.

## What was checked and held

The periods and steps at D = 4; the mode counts at D = 4 (F1422); the forecast of solution 6's rates within 0.4 %
(F1423); the agreement of the two grids; "too small for D ≥ 6 and too large at D = 4" for the leading-order steps
(the table in notes/FAMILY_REFEREE.md); the factor 3.2×10⁶; the programs' count and ranges; the nonspherical
sentence. The equations of the three appendices were not derived again.
