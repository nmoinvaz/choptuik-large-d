# paper/physics: facts, side trips, and where a reader of the field would stop

**Verdict: the equations and almost every number hold. Two statements are false and six are too strong.**

```
 abstract claim                         holds?   finding
 period 3+ ... 10^5, exponent to 32000  yes      2 (one table row), 6 (figure sources)
 limits 1.64389 and 1/2                 yes      4 (credit for 1/2)
 violated constraint grows (Choptuik)   yes      -
 "cannot grow in Gundlach's"            NO       1
 numerical, spherical, companions       yes      7
 method and checks (body, appendix)     mostly   3, 5, 8
```

Lines are those of `paper/physics/main.tex` on origin/main. Layout is skipped.

Checks run: `paper/physics/check_paper.py` exits 0. A separate sympy script rebuilt the constraint, field and
violation equations from the Einstein tensor for n = 2, 3, 4. They are all correct.

## False

**1.** Line 69: "In Gundlach's form the constraint holds by construction."

The equation imposed there is a_τ/a = J − R. It is not the momentum constraint. The momentum violation
(a_τ + x a_x)/a − J then equals V_H = x a_x/a − R, which obeys Eq. (hviol) and grows as fast as in the other
form. Only periodicity makes it zero, as lines 184–189 say.

The abstract has the same error (line 44): "and why it cannot grow in Gundlach's". It does grow in τ. It just
cannot be periodic and non-zero.

Replace line 69 with: "In Gundlach's form a periodic solution satisfies both constraints."
Replace in the abstract: "and why no violation survives in Gundlach's."

**2.** Line 95, Table I (`values.tex`): the row "$3.0000055853$ & $2.965817527235$".

The solution was solved at D = 3.00000558526961528507 (`solver/rt/data/rt_values.csv`, line 2). The printed D
differs by 3.04e-11, and dΔ/dD is −1.3e6 there. At the printed D the period is about 2.965778, so the row is wrong
in its fifth figure. `make_values.py` rounds D to 10 decimals (`short`). The other 13 finite rows are fine.

Replace with: "$3.00000558527$ & $2.96582$", or print D = 3.000005585269615285 and keep all digits of Δ.

## Too strong or not supported by a file

**3.** Line 312: "and when it returns to the same period after a perturbation."

I found no file that applies this test to every accepted solution. There is one perturbed start at D = 3.7
(`notes/HIGH_M.md`, section 2.5) and a planted control of the release step (`hp/release_held.py`). The low-D rule
compares two resolutions instead (`notes/RT_LOW_END.md`, line 75).

Replace with: "and, at the lowest D, when the period keeps its value at a finer resolution." If the perturbation
test was run on every solution, point to the file.

**4.** Line 128: "Rozali and Way found it for scalar stars at large $D$"

`notes/LIT_REVIEW.md`, line 43, records their caveats: "While this simple result is suggestive, it remains unclear
whether" and "we therefore cannot use a mass as a measure for the critical exponent".

Replace with: "Rozali and Way read it off exact oscillating solutions at large $D$, as a suggestion".

**5.** Line 178: "References~\cite{MartinGarciaGundlach2003,EckerEtAl2026} use the same step or a close one."

For the 2003 paper, `notes/LIT_REVIEW.md` (addendum of 2026-12-24) says "the text read does not say which is used
in the numerics". The step was seen in the code of Ecker et al., which calls itself a modified version of the 2003
code. The 2003 code was not seen.

Replace with: "Reference~\cite{EckerEtAl2026} uses the same step, in a code modified from that of
Ref.~\cite{MartinGarciaGundlach2003}."

**6.** Line 78, caption of Fig. 1: "Open circles: published values, from evolutions and from direct solutions"

The list of references after it is incomplete. Four exponents at D = 5 come from Porto Veronese and Gundlach,
arXiv:2209.08404 (`hp/data/gamma_published_compare.csv`, rows PVG2022). That paper is not in the bibliography. One
period at D = 4 is Reiterer and Trubowitz's (`hp/data/solutions_by_method.csv`, row RT2012).

Fix: add both to the caption's list.

**7.** Line 72: "that it has one growing mode for $D\ge772$"

The math paper's abstract says "exactly one growing spherical mode that is smooth across the past light cone". The
second condition is part of the theorem.

Replace with: "that for $D\ge772$ it has one growing spherical mode that is smooth across the light cone".

**8.** Line 241: "A script compares every number of three or more digits with its file"

`check_paper.py` exempts seven strings (`FREE`, line 140), among them the literature values 3.445452402(3) and
0.374. Numbers such as "1.2×10^-7" or "4 parts in 10^9" have fewer digits and are not checked.

Replace with: "A script compares the numbers of three or more digits, apart from those quoted from the literature,
with their files".

## Unclear

**9.** Line 165: "A change of $10^{-2}$ in $m$ leaves the radius at $0.404$"

A reader compares 0.404 with the 0.585 of the sentence before. With a recomputed from the constraint, the radius of
the unchanged data is 0.467, not 0.585 (`notes/LIT_GAPS_DSS.md`, section 2.1).

Replace with: "moves the radius only from $0.467$ to $0.404$".

**10.** Lines 271 and 277: "with $\sigma\approx n/2$" and "where $\sigma$ has just passed $130$"

At D = 259.9, n/2 = 128.95, so σ seems not to have passed 130. The note has σ ≈ n/2 + 2.6
(`notes/LARGE_D_BASICS.md`).

Replace with: "$\sigma\approx n/2+3$".

## Side trips

These paragraphs or sentences serve no claim of the abstract.

| lines | what | suggestion |
|---|---|---|
| 102 | scale factor per period and digits of tuning | keep only if wanted as physics color |
| 104 | the 1/D expansion against the computed values | move to "Computations and checks" |
| 203–208 | starts from distant dimensions | move to the appendix |
| 206–208 | what the direct constructions do not contain | cut |
| 215, last sentence | continuously self-similar solutions at large D | cut |

## Where a reader of the field would stop

* **Lines 168–170.** The largest pivot is not a condition number. A numerical analyst would ask for the norm of the
  inverse. The growth rate matches x^-(n-1) only from the last node, x = 0.7 (`notes/PAPER_PHYSICS_REVIEW.md`),
  which the paper does not give.
* **Line 53 and "Modes".** γ = 1/λ needs λ to be the only growing mode. The proof covers D ≥ 772. The paper does
  not say at which other D the zeros were counted, or in which box.
* **Line 104.** "without a fit" comes with no error for the expansion. At D = 10 the difference quoted, 3 parts in
  10^22, is below the expansion's own spread of 4e-20 (`solver/inner_conv/data/large_d_period_test.csv`). So it is
  an agreement within that spread.
* **Line 165.** The ratio test is used on a series that may not be asymptotic. The note itself warns of this at
  larger D (`notes/LIT_GAPS_DSS.md`, section 2.1). At D = 68 the reader still has to take the radius on trust.
