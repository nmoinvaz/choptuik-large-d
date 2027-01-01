# A reading of the paper on the field reversals (#1326)

## Verdict

The equations are right at D = 4 and 5, and what the paper says of Christodoulou matches what the notes record.
**Four things are false**:

- **θ is not a time coordinate.** In Eq. (3) it is χ, so Fig. 3 has its two axes exchanged (finding 1).
- **Fig. 1 draws the field with the wrong sign** against its own lower panel (finding 2).
- **The solutions do not pass "the test that the solutions pass"**: it fails at D = 3.4 to 5, including 4 (finding 3).
- **Solution 2 does not rest most of the time** (finding 4).

```text
 section 1  claim against file   findings 1-4    false
                                 findings 5-12   too strong
                                 findings 13-17  unclear
                                 findings 18-19  taste
 section 2  student reading      findings 20-30  unclear
 section 3  equations            table           all hold; each control fails
 section 4  notes                list            where a file disagrees with another
```

Line numbers are those of `paper/reversal/main.tex` at 3dfe6d70b. A replacement with a new number also needs a check in
`check_paper.py`. `paper/reversal/check_paper.py` passes, and each of its 12 mutations fails it.

## 1. Claim against file

### False

1. L110: "where $\theta$ is a time coordinate that decreases toward the singularity." **False.**
   Eq. (3) has $ds^2=r^2[(d\theta^2-d\chi^2)/(n-1)+d\Omega_n^2]$: $g_{\theta\theta}>0$ and $g_{\chi\chi}<0$, so θ is a
   space coordinate and χ is time. The paper's own no-horizon statement (L249) agrees: $|\nabla r|^2>0$. The family of
   Appendix A is an ordinary differential equation in χ, and c = 0 is a collapse, which needs χ to be time.
   `notes/CENTER_FLIP.md` L99: "The exact reversal is symmetric in time (χ → −χ)".
   - Replace with: "where $\chi$ is a time coordinate that decreases toward the singularity along a ray that falls in,
     and $\theta$ is a space coordinate."
   - L110: "For large $\chi$ it becomes the static solution, and for large $-\chi$ the time reverse" → "Early on, at
     large $\chi$, it is the static solution, and late, at large $-\chi$, the time reverse".
   - Fig. 3 (`plot_figures.py` L77-83) draws χ across, labelled "outward to the right", and −θ upward, labelled time.
     Draw θ across (outward is +θ) and −χ upward. Caption L100: "Toward the right the solution is static and its field
     runs in one direction, toward the left it is the time reverse of that" → "At early times, at the bottom, the
     solution is static and its field runs in one direction; at late times, at the top, it is the time reverse of that".

2. Fig. 1, top panel (L50): "Top: the field. It runs at a constant rate in one direction, reverses, and runs back."
   **False as drawn.** `plot_figures.py` adds up `+g` against τ = −ln r. Eqs. (1) and (2) give
   $g=-d(\sqrt2\,\phi)/d\tau$. So where the lower panel has g = +1 the upper one rises, and it should fall. The sign of
   φ alone is a convention; the two panels against each other are not.
   - Fix in `plot_figures.py`: `f += (b + d) / 2 * (c - a)` → `f -= (b + d) / 2 * (c - a)`.

3. L232: "With $\sqrt{D-2}$ or $\sqrt D$ in place of $\sqrt{D-1}$, or with the data reversed in time, no dimension
   passes the test that the solutions pass." **False.** The test is `reversal.py limit`: the areas of the highest
   solutions, extrapolated in their number, must give Eq. (6) within their spread. With the paper's own formula it
   passes at 9 of 19 dimensions from 3.2 to 8 and **fails at all ten from 3.4 to 5**, including D = 4 (exit 1). Each of
   the three changed formulas passes at 0 of 19. `solver/newmath/reversal.csv`, limit rows;
   `notes/REVERSAL_FORMULA.md` section 4. The paper also never says what the test is.
   - Replace with: "As a test, the areas of the highest two or three solutions at each $D$ are extrapolated in their
     number, and the result must meet Eq.~\eqref{eq:area} within its spread. It does at $9$ of $19$ dimensions from
     $3.2$ to $8$ and fails at all ten from $3.4$ to $5$. With $\sqrt{D-2}$ or $\sqrt D$ in place of $\sqrt{D-1}$, or
     with the data reversed in time, it passes at none."

4. Abstract, L36: "In the further solutions the field on the past light cone rests most of the time"; L54: "the field of
   the further solutions spends most of the time at a constant rate". **False for solution 2.** The part of a half
   period with |g| > 0.9 (column `wait` of `reversal.csv`, the notes' definition of the wait) is:

   | D | solution 2 | solution 3 | solution 4 |
   |---|---|---|---|
   | 4 | 0.49 | 0.65 | 0.74 |
   | 5 | 0.45 | 0.62 | 0.71 |
   | 6 | 0.39 | 0.57 | 0.66 |
   | 7 | 0.33 | 0.52 | 0.62 |

   It is also the rate that rests, not the field, which keeps running (Fig. 1).
   - Replace in the abstract: "From the third solution on, at dimensions up to seven, the rate of the field on the past
     light cone stays near one of two constant values most of the time, and between two such rests it reverses close to
     one exact solution of the field equations."
   - L54: "the field of the further solutions spends most of the time at a constant rate" → "from the third solution on,
     at $D$ up to $7$, the field spends most of the time running at a nearly constant rate".

### Too strong

5. Abstract, L36: "between two rests it reverses along one exact solution of the field equations"; L57: "The DSS
   solutions follow it." The solutions come close to it and are never on it. The limit is not shown (L152, L219), and
   Choptuik's solution stays off it (L126).
   - Abstract: as in finding 4 ("reverses close to").
   - L57: "\emph{The DSS solutions come close to it.} In four dimensions the area of one reversal of the second solution
     misses the exact one by about $1\%$, and each further one by $5$ to $9$ times less."

6. L150: "At low $D$ the solutions follow the formula in the same way"; L148: "Each further solution is five to nine
   times closer". The second holds at D = 4. Elsewhere a higher solution is not always closer
   (`reversal.csv`, `center_pole_sixth.csv`):

   | D | lower solution, miss | higher solution, miss |
   |---|---|---|
   | 3.35 | 3: 6.5e-4 | 4: 7.0e-4 |
   | 3.4 | 3: 5.9e-4 | 4: 6.2e-4 |
   | 4.5 | 5: 1.6e-5 | 6: 3.2e-5 |

   Below D = 3.2 solution 3 is the only one high enough (`REVERSAL_FORMULA.md` section 4), and its miss grows to
   1.8e-2 at D = 3.0017, more than solution 2's 1.2e-2 at D = 4.
   - L150, first sentence → "At other low $D$ the higher solutions are also close to the formula, though a higher one is
     not always closer (Fig.~\ref{fig:area}, top)." Add after the two bands: "Below $D=3.2$ we have only solution 3
     above Choptuik's, and it misses by up to $1.8\times10^{-2}$."

7. L152: "At some dimensions the sign of the small difference changes from one solution to the next, and there an
   extrapolation does not decide it." This reads as if extrapolation decides elsewhere. It misses at every dimension
   tried from 3.4 to 5, also at 3.4 and 3.5, where the sign does not change (finding 3). The extrapolation uses
   solutions 2 to 4; solutions 5 and 6 at D = 4, 4.5 and 5 are in `center_pole_sixth.csv` and are not in it.
   - Replace the sentence with: "At some dimensions the sign of the small difference changes from one solution to the
     next, and extrapolating the areas of solutions 2 to 4 misses Eq.~\eqref{eq:area} by more than its spread at every
     dimension tried from $3.4$ to $5$."

8. L93: "those of solutions 3 to 6 cannot be told apart (Fig.~\ref{fig:same}). The solutions differ only in how long
   they rest"; caption L89: "They differ only in how long they rest before and after." True by eye and at D = 4. Their
   areas miss the exact one by different amounts (1.5e-3 for solution 3, 7e-6 for solution 6), and their centers differ
   (L161).
   - Replace with: "in four dimensions those of solutions 3 to 6 cannot be told apart by eye (Fig.~\ref{fig:same}). On
     the cone the solutions differ mostly in how long they rest". Caption: "differ mostly in how long they rest".

9. Abstract, L36: "There the collapse becomes homogeneous, which fixes the residue"; L61: "which follows from the
   equations". The body says the derivation assumes a center singular in this way and that the solutions have to show it
   (L183; `notes/CENTER_POLE.md` section 1).
   - Abstract: "If the collapse becomes homogeneous there, the field equations fix the residue of the field's rate at
     $1/\sqrt{D-1}$, and all six solutions agree with it."
   - L61: "which follows from the equations if the collapse becomes homogeneous there".

10. L178: "This is known for general scalar fields near a spacelike singularity". The works cited treat a massless
    scalar field, and what they give is a collapse that may expand differently in each direction, with exponents that
    obey two conditions. The equal exponents of Eq. (8) are one case. `notes/LIT_REVIEW.md` row P11 (DHRW Eqs. 2.14,
    2.17, 2.20: "the isotropic values are not written out"); `CENTER_POLE.md` L47-48.
    - Replace with: "Near a spacelike singularity a massless scalar field is known to behave in this way, with an
      expansion that may differ from one direction to another~\cite{...}. At a regular center all directions are
      equivalent, which leaves Eq.~\eqref{eq:kasner}."

11. L191: "at 250 states of solutions 1 to 5 between $D=3.000006$ and $11$, and the median difference". The 250 are
    those of 296 states whose harmonics are clean far enough (`check_paper.py` L47). The other 46 read 0.90 to 1.46 in
    units of $1/\sqrt{D-1}$. The largest difference among the 250 is 2.9e-2, against a median of 5e-5.
    - Replace with: "at $250$ of $296$ states of solutions 1 to 5 between $D=3.000006$ and $11$, those computed finely
      enough to be read. The median difference from Eq.~\eqref{eq:residue} is $5\times10^{-5}$ of its value and the
      largest $2.9\times10^{-2}$."

12. L210: "But their product depends on the additional part only weakly". The product is 1 only if there is no
    additional part, and it reaches 1.35 at D = 11 (`center_pole.csv`) and 1.54 at D = ∞. What is small is its change
    from one solution to another at one D. That too holds at the D computed, up to 11: at D = ∞ solutions 2 and 6 differ
    by 3.8%, and 2 and 125 by 7.4% (`center_pole_infinity.csv`).
    - Replace with: "The additional part raises their product as well, but nearly equally for solutions 2 to 6 at one
      $D$ up to $11$ (Fig.~\ref{fig:peaks})."
    - Caption L206: "Solutions 2 to 6 lie within $0.7\%$ of each other." → "At each $D$, solutions 2 to 6 lie within
      $0.7\%$ of each other." Also "times the two largest rates" → "times the geometric mean of the two largest rates".
    - L212, and L62 in the same way: "Two numbers that can be seen in real time, the largest rates before and after a
      reversal, thus tell how far away the singularities are." → "The largest rates before and after a reversal, which
      are seen in real time, thus give the distance once the factor of Fig.~\ref{fig:peaks} is known. It runs from 1.00
      to 1.35 up to $D=11$ and has been computed, not derived."

### Unclear

13. L136: "over one reversal. The rests do not contribute to it". The number compared is the integral over half a
    period, which holds one reversal and one rest (`REVERSAL_FORMULA.md` section 3, w = (1−x)Δ/2). A rest adds almost
    nothing, not nothing.
    - Replace with: "over half a period, which holds one reversal. A rest adds almost nothing to it, so it hardly
      depends on how long the rests are."

14. L259: "Small departures from it grow like $t^p$". With t the proper time from the singular point they shrink toward
    it. L263: "the two constants $A$ and $B$ are free". The field equations fix B by $\phi_2$ (section 3); only the fit
    leaves it free.
    - "Small departures from it are of order $t^p$" and "the fit takes both constants $A$ and $B$ as free, although the
      equations tie $B$ to $\phi_2$".

15. L263: "A reading that leaves the cut out finds the residue up to $2\%$ too large." No table holds this for the
    solutions (`center_pole.csv` has no column for the fit without the cut). On the planted functions the largest excess
    is 1.4% (`center_pole.py planted`). The 2% is in `CENTER_POLE.md` L17 only.
    - "finds the residue too large, by up to $1.4\%$ on functions with a known one", or store the column.

16. L67: "Everything here is numerical evidence unless we say that it is derived." Eq. (3) is checked by substitution
    and is neither.
    - "unless we say that it is derived or checked by substitution".

17. Caption L126: "Solutions 3 and up lie on the line." The dots are solutions 1, 2, 3, 4 and 6; 5 is not drawn.
    - "Solutions 3, 4 and 6 lie on the line", or draw 5.

### Taste

18. L247: "In four dimensions the family is contained in the systems of Refs." In any D it is also inside the system of
    Ref. [Zhao] (`LIT_REVIEW.md` row R3, `notes/REVERSAL_CORE.md`), which L65 cites for the fixed points only.
    - Add: "and in any dimension in that of Ref.~\cite{Zhao}".

19. L247: "The value $c=0$ gives a flat homogeneous collapse." A reader may take "flat" for flat spacetime.
    - "a homogeneous collapse with flat spatial sections".

**What holds.** The statements about Christodoulou (abstract, L65, L119) match `LIT_REVIEW.md` row R10, read in full on
2026-12-31: the straight line, k² = 1/3, and that the rate, the metric and φ along it are not written there. The
sentences on Brady, Hayward and Zhao match rows R1 to R3, and those on Lechner et al. and Aichelburg, Bizoń and Tabor
match rows P14 and P15. I did not open any of these works myself. Of the two sentences on what is not written, L119
rests on R10. L65, "Here they occur in a sequence of solutions of one theory", is about this work and holds for the
light cone. The periods, the factor 31, the areas, the two bands, the distances 0.218 and 0.163, the residues of
solution 6 and the value 1.5493 agree with their tables.

## 2. Where a student stops

20. **Terms before their explanation.**

    | term or symbol | first used | explained | what the reader meets |
    |---|---|---|---|
    | real spacetime dimensions $D$ | abstract | never | D need not be a whole number |
    | orbit | abstract | never | a solution curve of the reduced equations |
    | residue | abstract | L173 | |
    | past light cone, $g$, $\tau$, $\sqrt2\,\phi$ | Fig. 1 | L72-82 | |
    | $\Delta$ | L76 | never | only Δ/2; the 31 of L44 and the periods of L46 are not tied |
    | $\chi$ | Eq. (3) | never | only θ is named |
    | states | L191 | never | one computed solution at one D |
    | "the test that the solutions pass" | L232 | never | finding 3 |
    | $v$ in sn$(v,a)$, "matching condition" | L272 | never | and $a$ was the length scale in Eq. (8) |

21. L44-46: "one period makes it 31 times smaller" and then periods "$3.45$, $7.70$". In what unit?
    - After L46's numbers add: "where the period is the logarithm of the factor by which the solution shrinks".

22. L65, the paragraph "Previous work": it goes from the static solution to Christodoulou to the σ-model to "Here they
    occur" to Reiterer and Trubowitz with no link, and "they" is "long stays".
    - Start the last sentence "As for complex time, ...", and write "Here such stays occur".

23. L83: "There is a static solution in which the rate is $-1$ on every ingoing ray, because its field changes by a
    constant each time the scale does". A static solution whose field changes stops the reader.
    - "There is a solution with a static metric in which the rate is $-1$ on every ingoing ray: its field grows at a
      constant rate in time".

24. L148: "the distance keeps falling". "Distance" later means δ, and the footnote uses it for a third thing.
    - "the difference keeps falling".

25. L161: "This rate is not constant during a rest, and it differs from solution to solution. What its reversals have in
    common lies beside real time." Rests were defined on the light cone, and complex time comes in the next paragraph.
    - "While the light cone rests, this rate still changes, and it differs from solution to solution. What its reversals
      have in common shows when time is allowed to be complex."

26. Two quantities are called "the rate", $g$ on the cone and $F$ at the center, and "reversal" means g = 0 in one place
    and F = 0 in the other.
    - At L161 add: "At the center a reversal is the moment when $F$ vanishes."

27. L171: "The solutions can be continued to complex values of $\ln T$". How?
    - "A rational approximation of $F$ on the real line continues it to complex values of $\ln T$"
      (`solver/newmath/reversal_plane.py`).

28. L191: "\emph{The solutions against it.} They do". "They do" has nothing to refer to. At the end, "In contrast to the
    exact reversal on the light cone, this holds for Choptuik's solution as well" leaves "this" open.
    - "The computed solutions do have such points, with this residue" and "Unlike the exact reversal on the light cone,
      the residue holds for Choptuik's solution too."

29. L218: "a formula for the period at low dimensions". Why low is not said.
    - "at the dimensions where the solutions rest".

30. Colors and marks. Fig. 2 labels only solutions 1 and 2 by color, and Figs. 3 and 6 have no scale for their colors.
    - Fig. 2: label solutions 3 to 6, or say their colors in the caption. Figs. 3 and 6: add a color bar.

## 3. The equations

Each was checked with sympy at D = 4 and 5, by code that shares nothing with `reversal.py`. The Ricci tensor is computed
from the metric.

| equation | what was checked | result | control that fails it |
|---|---|---|---|
| (3) | $R_{ab}=2(D-2)\,\partial_a\phi\,\partial_b\phi$ and $\Box\phi=0$ | holds | $s^2=D$: residual 0.5 and 0.67 |
| (4) | from Eq. (3) along θ = χ + const | holds | $s-g$ for $s+g$ |
| (6) | the integral over g from −1 to 1 | holds: 1.31696, 1.09861 | arcoth √D |
| (8) | flat isotropic collapse | holds | $a\propto t^{1/D}$ |
| (9) | residue of F in ln T | holds: 1/√3, 1/2 | 1/√(D−2) |
| (A1) | field equations at c = −1/3 and 2/5; double zero at $c^*$ | holds | $s^2=D$; $2c^*$ |
| (B1) | from the metric at a regular center | holds | n for n+1 in the second |
| (B2) | linear departure with $p=2(D-2)/(D-1)$ | holds, B fixed by $\phi_2$ | $p=2(D-1)/D$: no solution |

`reversal.py exact` also passes, and fails under `--mutate=s_n`, `law` and `coef`. The limit c → c* from below giving
cosh χ, and the absence of horizons, were checked through the double zero and through $|\nabla r|^2$.

## 4. Where the files disagree

- `CENTER_POLE.md` L47-48 quotes Belinskii and Khalatnikov's equations (2.8) and (2.9). `LIT_REVIEW.md` row P13 says
  that paper was **not read**. The paper cites it at L178. One of the two entries is wrong.
- `CENTER_POLE.md` section 2 says states with larger errors read 0.9 to 1.1. In `center_pole.csv` two of the 46 left-out
  states read 1.46 (solution 1 at D = 3.05 and 3.2) and a third 1.21.
- `CENTER_POLE.md` L17 says a reading without the cut is up to 2% too high; the planted run gives 1.4% at most.
- `paper/reversal/Makefile` asks for `values.tex` and `make_values.py`, which do not exist, and `main.tex` inputs
  neither. `make check` stops with "No rule to make target 'make_values.py'".
