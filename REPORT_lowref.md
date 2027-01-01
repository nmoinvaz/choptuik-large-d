# paper/lowd on origin/main: two readings and the side trips

Read: `paper/lowd/main.tex`. Line numbers are those of that file. `paper/lowd/check_paper.py` exits 0.

**Verdict.** No headline number was found wrong. One sentence of a caption is false (1). Two sentences claim more
than the paper or its files show (2, 3). A student stops mostly at symbols that only the appendix defines. The largest
side trip is the section on the second and third solutions.

```
Sec. III   L97    1 FALSE       Table I: the lowest D are not "with all their digits"
Sec. VII   L198   2 too strong  "not critical solutions" at every D, counted only near D = 4
Sec. V     L161   3 too strong  "the pole turns away": three points at one D, Fig. 4 shows no turn
Sec. VI    L176   4 unclear     W rises "from 0.30 to 0.62" between which D?
Sec. V     L163   5 unclear     "the part of the rise that we examined"
Sec. IX    L223   6 unclear     controls of an extrapolation the paper does not use
Fig. 4     L155   7 unclear     "pole of the field" is the pole of its rate
Fig. 2     L82    8 unclear     "moves steadily from one side to the other"
Abstract   L37    9 taste       "grows faster than" in the range computed
```

## Referee: claims against files

1. **false** (L97) "The lowest $D$ are given with all their digits, since near the first of them the period changes
   by $10^6$ to $10^7$ per unit of $D$."
   The lowest D is rounded. solver/rt/data/rt_values.csv has D_solved = 3.000005585269615, 3.8×10⁻¹³ below the
   printed 3.00000558527. With the slope of solver/rt/rt_low_end.csv (about 10⁶ per unit of D), the period at the
   printed D differs by about 4×10⁻⁷. The table prints eight decimals.
   - Replacement: "The lowest $D$ are rounded to eleven decimals; the unrounded values are in the repository. Near
     the first of them the period changes by $10^6$ to $10^7$ per unit of $D$."

2. **too strong** (L198) "These solutions are not critical solutions of one-parameter families of initial data,
   because they have more than one growing mode: close to $D=4$ the second has three and the third five~\cite{family}."
   The first half is said for every D of Fig. 6. The modes were counted near D = 4 only, as the next sentence says.
   - Replacement: "Close to $D=4$ the second has three growing modes and the third five~\cite{family}, so there they
     are not critical solutions of one-parameter families of initial data. At the lower $D$ of Fig.~\ref{fig:three}
     we have not counted."

3. **too strong** (L161) "At the lowest dimensions it is larger than this, $4.9\times10^{-4}$ against
   $3.2\times10^{-4}$. So the pole turns away before it reaches real time, and the field does not become singular at
   the center at any $D$ computed."
   In solver/newmath/center_pole.csv:
   - "The lowest dimensions" are three states within 4×10⁻⁹ of each other in D. There δ grows from 4.6×10⁻⁴ to
     4.9×10⁻⁴ while the period rises.
   - The next state is at D − 3 = 2.2×10⁻⁴, where δ = 2.0×10⁻³. So δ at the lowest states is still the smallest seen.
   - Their periods are 2.70 to 2.73. δ was not read at the table's lowest D, where the period is 2.97.

   Fig. 4 draws the three states as one dot, which is the closest to real time. A reader sees no turn. RELATIONS.md
   R094 records the turn and says that it "has no finding yet".
   - Replacement: "At three states near $D-3=5.7\times10^{-6}$ it is above this law, and there it grows from
     $4.6\times10^{-4}$ to $4.9\times10^{-4}$ as $D$ falls. So the pole stops approaching real time, and the field is
     not singular at the center in any state where we read it. We have no value at the lowest $D$."
   - Also "The distance $\delta$ of the pole from real time shrinks toward $D=3$." → "The distance $\delta$ of the
     pole from real time shrinks as $D$ falls to $3.0002$."

4. **unclear** (L176) "Its largest value during a period rises throughout, from $\WconeFirst$ to $\WconeLast$, so
   the largest value of $\omega_1$ grows faster than $1/\varepsilon$."
   No range of D is given, here or in the caption of Fig. 6. solver/rt/data/rt_d3_profile.csv runs from
   D − 3 = 3.5×10⁻³ to 6.9×10⁻⁶.
   - Replacement: "Its largest value during a period rises throughout, from $\WconeFirst$ at $D-3=3.5\times10^{-3}$
     to $\WconeLast$ at $D-3=6.9\times10^{-6}$."

5. **unclear** (L163) "In the part of the rise that we examined the fields hardly change in size"
   The part is not named. The statement behind it, in notes/RT_LOW_END.md, is for Δ from 2.48 to 2.63. The rise goes
   to 2.97. The same table there has the largest W going from 9.24 to 10.59 between Δ = 2.27 and 2.63.
   - Replacement: "From $\Delta=2.48$ to $2.63$, the part of the rise that we examined, the fields hardly change in
     size"

6. **unclear** (L223) "\emph{Controls.} Before its use, the extrapolation method distinguished a turning point, a
   finite limit and a divergence on synthetic data."
   The paper uses no extrapolation. L132 says "We therefore quote no limit."
   - Replacement: delete the bullet.

7. **unclear** (L155) "Bottom: the distance $\delta$, in $\ln T$, of the pole of the field at the center from real
   time."
   The text at L161 puts the pole in the rate $d\phi/d\ln T$.
   - Replacement: "Bottom: the distance $\delta$, in $\ln T$, of the pole of $d\phi/d\ln T$ at the center from real
     time. $T$ is the proper time left at the center."

8. **unclear** (L82) "At $D=4$ it moves steadily from one side to the other."
   The D = 4 curve of Fig. 2 rises and then falls back within the period shown.
   - Replacement: "At $D=4$ it swings smoothly up and back once in each period."

9. **taste** (L37) "The largest value of one metric function on the light cone grows faster than $(D-3)^{-1/2}$."
   This is a statement about the computed range. The next sentence treats it so.
   - Replacement: "In the range computed, the largest value of one metric function on the light cone grows faster
     than $(D-3)^{-1/2}$."

## Student: where the reading stops

Terms and symbols used before they are explained:

| line | term | where it is explained | fix |
|---|---|---|---|
| L37, L73 | light cone | L82 "past light cone of the singularity", in a caption | say "past light cone of the singularity" at L73 |
| L72 | the next two solutions | L196 (the family) | "Choptuik's solution is the first of a family. The periods of the next two..." |
| L113 | one program | App. A: there are two | "from the program in the coordinates of Reiterer and Trubowitz" |
| L113 | the constraint | App. A, Eq. (constraint) | "one field equation that we do not impose (the constraint)" |
| L137 | per unit of τ | App. A: τ = −ln of the time left | define τ in Sec. II |
| L137 | counts, spherical mode | nowhere | "we counted the growing perturbations of spherical form" |
| L146 | e^{τ/γ} | as τ above | as above |
| L163 | independent of τ | as τ above | as above |
| L172, L178 | ω₃⁺ − ω₃⁻ | App. B | say what it is: built from derivatives of ζ along the two light rays |
| L180 | H, μ, Q, ξ, ω₂± | App. A and B | one sentence: ξ is the radial coordinate, 0 at the center and 1 on the cone; μ and Q are defined in App. A |
| L183 | x | App. A: x = r/\|T\| | write x = r/\|T\| here |
| L183 | s | L180 has s = ω₂⁺ + ω₂⁻ | use another letter for the exponent of \|T\| |

Sentences where such a reader stops:

- L132 "A logarithmic growth toward an end point above $D=3$, as found in a $\sigma$-model~\cite{LechnerEtAl2002},
  does not fit the lowest points with constant coefficients." The law is not written, so the coefficients of what?
  Write the law.
- L137 "At the other dimensions we followed it." Followed what from what? Write "At the other dimensions we followed
  this mode from one D to the next."

## Side trips

These paragraphs do not serve the chain of the abstract (the period's minimum and rise, the exponent's minimum, the
growth of W, and no limit with bounded derivatives).

| lines | paragraph | proposal |
|---|---|---|
| L58 | negative cosmological constant | cut, or one sentence |
| L72, L187–198, Fig. 6 | second and third solutions | cut; they belong to the family paper |
| L146 | limits of evolutions | one sentence in the introduction: why the solution is constructed |
| L159–161, Fig. 4 | two bursts; sharpness at the center | keep only if the abstract says it; otherwise shorten to two sentences |
| L163 | the steep rise is not the σ-model's | two sentences in Sec. III |
| L185 | CSS solutions have a limit | cut, or a footnote |
| L210 | nonspherical perturbations | one sentence; it bounds "All results are for spherical symmetry" |
| L223, L227 | controls; computer time | cut |

L183, "The equations at $D=3$", serves the question of the limit, but its result (no smooth DSS solution at D = 3) is
not in the abstract. It is strong enough to go there.

## Checked and found right

- The 129 published periods within 2.6×10⁻⁶ (`solver/newmath/paper_review_phys_table3.py`, exit 0; its control exits 1).
- Table II against the values and error bars quoted in it, and "within about two error bars".
- The minimum, the maximum of the period, and the rise "from 2.27 to 2.97".
- 0.134√(D − 3) within 2 % between D = 3.01 and 3.0002.
- The spot at the center grows and narrows (notes/LOW_D_LAYER.md).
- The formula for ω₁ and the identity ξω₁ = 2(H − μ) + ξs, by hand. The light-cone term of the D = 3 solution and its
  coefficient.
