# A reading of the light paper as a student and as a referee (#1335)

## Verdict

The quoted numbers agree with the notes, but one fit is quoted without its range. The words go too far in several
places. **Six sentences are false** as written (findings 20 to 25), and nine claim more than the work shows (26 to 34).
The largest is the link: the paper says it learns what causes both changes, but nothing explains why ℓ = 2 starts to
grow at D = 3.973.

```text
 1  student reading          findings  1-19   unclear or taste
 2  claim against its file   findings 20-34   20-25 false, 26-34 too strong
 3  against the old version  findings 35-36   no citation lost
 4  causes                   table            which "so" and "therefore" are only plausible
 5  figures                  findings 37-41   colors and symbols that a caption leaves out
```

Line numbers are those of `paper/light/main.tex` at f23dd92b1. Replacements write numbers out; in the source they are
the macros of `values.tex`. A replacement with a new number also needs a source for `check_paper.py`.

## 1. Where a student stops

1. L37, **unclear**. "We continue it to real dimension $D$". "Continue" is jargon and $D$ has no meaning yet.
   Better: "We let the number of space-time dimensions, D, take any real value, not only 4."
2. L37, **unclear**. "We ask whether it can circle forever in the collapse". The collapse ends in finite time, and a
   real collapse leaves the critical solution (L166). Better: "We ask whether it can keep circling until the end, in
   the solution that sits at the threshold of black-hole formation."
3. L37, **unclear**. "The longest nonspherical wave, with angular number $\ell=2$". Neither "longest" nor "angular
   number" is explained. Better: "The simplest departure from a sphere, a stretching along one axis (angular number
   ℓ = 2), already grows below D = 3.973."
4. L37, **unclear**. "In the next three solutions that repeat themselves". Next in which list? Better: "Choptuik's
   solution is the first of a family. In the next three members the rings end at D = 3.74, 3.87 and 3.93."
5. L55, **unclear**. "No integer dimension lies between three and four." The reader cannot tell why this is said
   (`notes/SCALAR_WAVES.md` L21-22 can). Better: "Both changes happen in the equations continued in D, not in a
   space-time with a whole number of dimensions."
6. L61, **unclear**. "The shorter a wave of a test field, the closer the $D$ at which its growth begins lies to the end
   of the rings." "Test field" is defined at L123, and the sentence nests three clauses. Better: "We also follow a test
   field, a weak wave that feels the metric but does not change it. The shorter it is, the closer to D = 3.4627 it
   starts to grow."
7. L63, **unclear**. "collapses steadily and fast enough has light rings without end". "Without end" reads as "that
   last forever". Better: "A scalar field whose central value changes at a large enough constant rate has infinitely
   many light rings."
8. L68, **unclear**. "decays by about $6\%$ per period". No period has been named yet. Better: "per echo, the step
   after which the solution repeats itself at a smaller size".
9. L70, **unclear**. "placed the change near a difference of $0.1$ in the field between pole and equator". 0.1 of what?
   It also reads as if their own runs showed the growth. Theirs decayed up to 0.75 in their shape parameter, and the
   0.1 rests largely on others' runs (`notes/OUT_OF_ROUND_PUZZLE.md` L102-124, L183-184). Better: "Gundlach, Baumgarte
   and Hilditch found decay at about the predicted rate in their own runs. From these and earlier runs they concluded
   that growth sets in when pole and equator differ by about 0.1 in a field whose largest value is about 0.6."
10. L89, **unclear**. "a ray that starts where the last ring was still stays near it for several half periods. Their
    number falls". "Where the last ring was still stays" misleads, and "their" reads as rays. "Several" holds only close
    to the end: 8 at 0.0001 above it, about 1 at D = 3.5 (`notes/RING_END.md` L89-106). Better: "Just above the end,
    a ray started at the place of the vanished ring stays near that place for a while. The number of half periods it
    stays falls as D moves away from the end, roughly as (D − 3.4627)^(−1/4), the power expected near such a merger."
11. L123, **unclear**. "only the metric changes, by a twist". Better: "only the parts of the metric that twist around
    the center change, and the field does not."
12. L125, **unclear**. "give $-0.02$ and $0.55$ for the two parts". Better: "for the real and imaginary parts of λ".
13. L129, **taste**. "and more without axisymmetry". Better: "and more if the perturbation need not be symmetric about
    an axis."
14. L131, **unclear**. "For $\ell=2$ and 3 this includes all three types". L123 says "three kinds", and one of them, the
    test field, is not a perturbation of the solution. The facts hold. Also, "In four dimensions, for $\ell\ge5$, we
    rely on" sits in the paragraph "Above four dimensions". Better: "For ℓ = 2 and 3 this covers the scalar type, the
    vector type and the test field at …", and move the last sentence into "Four dimensions".
15. L151, **unclear**. "A geometric extrapolation from the three largest $\ell$". Better: "If the distance still to go
    shrinks by the same factor at each doubling of ℓ, the three largest ℓ give the limit 3.461."
16. L166, **unclear**. "Hod compared the two". Two what? Better: "Hod compared the threshold with the first appearance
    of a light ring."
17. L172, **unclear**. "for a Gaussian and $0.5\%$ for a shell", "outgoing null slices". None of the three is
    explained. Better: "for initial data shaped as a bell at the center and as a hollow shell". Finding 22 words the
    third plainly.
18. L212-215, **unclear**. "half the inner edge" and "agree with the exponent $g$". "Inner edge" is undefined, and $g$
    appears only in Appendix D. Better: "half the smallest radius of the grid" and "agree with what Appendix D
    predicts".
19. L179 and Appendix B, **taste**. $V$ is the potential of the waves in one appendix and the function that locates
    the rings in another. Rename one, for example $U$ for the rings.

## 2. Each claim against its file

### False as written

20. L99, **false**. "What ends a pair is a resonance. […] A pair ends where it goes in and out a whole number $m$ of
    times in half a period. Here $m=1$, and the last pair of each solution has $m=0$." The last pair is not a resonance
    (`notes/RING_RESONANCES.md` L23-24: "the pulsing moves its end at second order only"). The old text said "A further
    pair is a resonance", which is right. Better: "A further pair is a resonance. Light near the stable ring swings in
    and out around it while the metric pulses, and such a pair ends where the number of swings in half a period,
    counted in the pulsing metric, falls to a whole number m. Here m = 1. The last pair of each solution, with m = 0,
    is not a resonance."
21. L231, **false**. "The number $m$ of Fig. […] is the rotation number at the stable ring". On the stable ring the
    rotation number varies with $D$. It is exactly whole on the unstable ring, and the stable one falls to it at the
    end (`notes/RING_RESONANCES.md` L43-45). Better: "The number m of Fig. 2 is the rotation number of the unstable
    ring, which is a whole number at every D; that of the stable ring falls to it where the pair ends. The rotation
    number is the angle by which the derivative of the map turns a small displacement, in full turns."
22. L172, **false**. "These numbers refer to outgoing null slices and depend on the slicing." "About half of the time"
    is not from outgoing null slices. It is from the stored solution held still on static and on self-similar slices:
    0.484 and 0.424 of the half echo (`notes/RING_THRESHOLD.md` L56, L70, L85-86). Better: "In Choptuik's solution at
    D = 4, frozen on static or on self-similar time slices, such a ring exists during a little under half of each half
    period. The next numbers come from collapses, frozen on outgoing light cones."
23. L172, **false** at $D=5$. "In a collapse its first appearance does not mark the threshold." The next sentences say
    that at $D=5$ it appears only in black-hole runs, and the note says "the ring appears when the black hole does"
    (`notes/RING_THRESHOLD.md` L121, L129-130). There it does mark the threshold. The 20% at $D=3.4$, the largest
    miss, is left out (L240-242 of the note; its threshold is not converged). Better: "In a collapse its first
    appearance need not mark the threshold. It comes before it by 7.3% in the amplitude p for a Gaussian and 0.5% for a
    shell in four dimensions, and by about 20% for a Gaussian at D = 3.4. At D = 5, for a Gaussian, the two coincide."
24. L262, **false**. "For $\ell=16$ to $256$ the product $L^{1/5}q$ depends only on $L^{4/5}(D-\RingEnd)$, within
    $4\%$." The 3.9% holds only for $L^{4/5}(D-\RingEnd)\ge-0.1$. At $D=3.45$ the points leave the curve by 38%
    (`notes/RINGS_MERGE_WAVES.md` L17-20; `notes/FORMULAS.md`, L8). The old version had the same sentence. Better:
    "Close to the end of the rings the rates of large ℓ lie on one curve. […] For ℓ = 16 to 256 and
    L^{4/5}(D − 3.4627) ≥ −0.1 the product L^{1/5} q depends only on that variable, within 4%."
25. L236, **false**. "$e^{\lambda\tau}$ times a function with the period of the solution. The imaginary part of
    $\lambda$ is fixed up to its sign and multiples of $4\pi/\Delta$." With period $\Delta$ the multiples would be
    $2\pi/\Delta$. The function has half the period, up to the sign flip of the field. Better: "times a function that
    repeats after half a period Δ/2, where the perturbation of the field also changes sign."

### Too strong

26. L47, L55, L61, **too strong**. "The two turn out to be connected." and "What we learn is how close four dimensions
    are to the change, and what causes it." The cause of the $\ell=2$ onset is not known (L200;
    `notes/OUT_OF_ROUND_PUZZLE.md` L18-20). `relations.csv` R059 refutes that the rings set it: a test field with
    $\ell=2$ starts at 3.551, and the coupling to the metric moves the start to 3.973. Also "A little below four both
    change": the rings appear 0.54 below four, the $\ell=2$ growth 0.027 below. Better, L47: "For short waves the two
    are connected." L55: "The ℓ = 2 perturbation starts to grow just below four, and light can circle below D = 3.4627.
    What we learn is how close four dimensions are to both, and why short waves grow near the rings. Why ℓ = 2 already
    grows at D = 3.973 is not known."
27. L37, L61, **too strong**. "A ring holds weak waves with many oscillations around the center, and they grow" and "A
    light ring holds short waves and makes them grow." This is shown for the test field, and for the vector type up to
    $\ell=24$. The scalar type was not computed at large $\ell$ (`notes/RING_WAVES.md` L200-209). Better: "A ring holds
    short waves of a weak test field, and these grow while the solution shrinks."
28. L37, **too strong**. "So in four dimensions Choptuik's solution withstands small nonspherical perturbations, but
    only narrowly." "So" does not follow from rings or from the $\ell=2$ onset. For $\ell\ge5$ the decay is
    Martín-García and Gundlach's result (L131). Better: "In four dimensions all of them are found to decay, as was
    known, and the ℓ = 2 one does so only narrowly."
29. L37, L87, L260, **too strong**. "In four dimensions it has none.", "above it there is no ring", "no real ray circles
    forever". These are searches: "a grid, not a proof" (`notes/LIGHT_RAYS.md` L109-112), and above the merger the
    pair was followed at complex $x$ (`notes/RING_MAP.md` L13). Better: "In four dimensions we find none.", "above it
    we find no ring", "we find no real ray that circles forever".
30. L37, L63, **too strong**. "The critical solution of a perfect fluid has none." Checked only at $D=4$, for 89 values
    of $k$ from 0.01 to 0.88, on one branch of solutions (`notes/FLUID_RINGS.md` L12-18, L171-174). Better: "We find
    none in the critical solutions of perfect fluids in four dimensions."
31. L62, **too strong**. "Below the end of the rings light makes more and more turns the closer a collapse is to the
    threshold. In four and five dimensions it does not". The rise is resolved up to 2.6 turns at $D=3.4$ (L170), and
    only the rays followed were counted. The old abstract said both. Better: "At D = 3.4 light makes more turns the
    closer a collapse is to the threshold, as far as the grid resolves it. At D = 4 and 5 the rays we followed make at
    most about one turn."
32. L151, **too strong**. "So long waves can grow where there is no ring, and short ones only close to the rings. This
    is what we find." The leak is a formal large-$\ell$ expansion, and its size is not derived for the solved waves
    (`notes/RING_WAVES.md` L232-237). It does not give the scalar onset at $\ell=2$ (R059). Better: "This fits what we
    find for the test field. It does not give the onsets of the scalar type at small ℓ."
33. L192, **too strong**. "each reversal interrupts the steady collapse, and only the strongest rings survive that" and
    "The last pair ends where the effect of a reversal exceeds that of the first oscillation." This is a decomposition
    with one measured input, and the effect of a reversal is not derived (`notes/CORE_RINGS.md` L132). Better: "Each
    reversal interrupts the steady collapse. In our numerics only rings of the first oscillation of V survive, and the
    last pair ends about where a measure of the reversal's effect exceeds the strength of that oscillation."
34. L138, **too strong**. "they approach one curve". The scalar type stops at $\ell=10$. Better: "The vector type and
    the test field approach one curve, and the scalar type, computed to ℓ = 10, comes close to it."

Nothing wrong in: the ring ends 3.4627, 3.74, 3.87, 3.93 and the turns 0.98 to 2.60; the counts 10 and 44 of 4000
rays; the table of onsets and its caption; "for larger $\ell$" at L127 read as the scalar type; "two programs with
different methods"; "no perturbation that we computed grows"; reliance on the 1999 work for $\ell\ge5$; the test-field
rates up to $\ell=64$; the solution-2 onsets; the fluid turns 1.21.

## 3. Against the version before (be942409d)

The two versions cite the same 25 sources. Of the numbers in the text only "128" (old abstract) and "3.46" (old
figure caption) are gone. Changed in meaning: finding 20 (further pairs became all pairs) and finding 31 (a limit
lost).

35. L185, **unclear**. "the constant rate $\kappa=\sqrt2\,d\phi/d\ln T$". The normalization of $\phi$ moved to Appendix
    D (L267), so the condition (3) cannot be used here. Better: add "with φ normalized by R_ab = 2(D − 2) ∂_aφ ∂_bφ".
36. L37, **taste**. The new abstract no longer says anything about collapses near the threshold, where the rings come
    from, or "up to 128" for the test field; L68 drops "polar" from "a polar mode with ℓ = 2". Better: "The slowest is
    a mode of the field and metric with ℓ = 2".

## 4. Causes

| sentence | line | status |
|---|---|---|
| "because there is only one way to leave it" | 45 | shown (cited) |
| "so the decay there is slow" | 60 | shown by the rates |
| "So in four dimensions … withstands" | 37 | does not follow (finding 28) |
| "what causes it" | 55 | not shown for ℓ = 2 (finding 26) |
| "A stable light ring therefore holds it" | 142 | analogy; shown numerically for the test field |
| "so the ratio of its energy to its frequency stays constant" | 258 | short-wave estimate; the rate agrees within 0.003 |
| "So long waves can grow …" | 151 | only plausible (finding 32) |
| "we therefore find no light ray that circles repeatedly" | 168 | follows, through a step left out (finding 37) |
| "so for light it is like a stationary spacetime" | 183 | derived |
| "only the strongest rings survive that" | 192 | only plausible (finding 33) |
| "which fits the order of the ends" | 192 | only plausible, and worded so |
| "Light rings are therefore not a general property" | 194 | follows |
| "so the rings go on without end" | 179 | derived, far from the center |

## 5. Figures

37. L168, **unclear** (a gap in the text next to Fig. 5). "On Choptuik's solution itself the best ray […] makes up to
    $1.37$ turns". The reader cannot tell why this second count matters. Rays that start in the echoing part of a
    collapse reach only 36% to 59% of it, $D=3.475$ to 4 (`notes/LIGHT_TURNS_COLLAPSE.md` L15-20). Better, before "On
    Choptuik's solution": "These rays reach only about half of what the critical solution allows, so the bound comes
    from the solution itself."
38. Fig. 1, L51 and L87, **unclear**. The caption does not say what the blue and orange rays of the $D=3.5$ panel are,
    or what $\xi$ is next to $x$. L87 points to this figure for "every $D$ examined down to 3.04", and the figure starts
    at 3.3. Better: "At D = 3.5 rays start where the last stable (blue) and unstable (orange) rings were, and leave. The
    radius is ξ, a radial coordinate that equals 1 on the light cone, as x does." At L87 put "(Fig. 1 shows 3.3 to
    3.46)".
39. Fig. 2, L95, **unclear**. "On the way down in $D$ the last pairs, $m=0$, come first." "Last … first" stops the
    reader, and the caption does not say that the four colored numbers are the solutions. Better: "The number and color
    of each line give the solution. In each, the pair that lasts to the highest D has m = 0."
40. Figs. 3 to 6, **taste**. The colors are labeled inside each figure, not in the captions. Fig. 6 uses the orange of
    "unstable ring" for the fluid curve; draw that curve in black and name the dots: "blue: stable ring, orange:
    unstable". Fig. 3 would show its point better with a mark at D = 3.973, near its right edge.
41. L162, **taste**. "Farther right means closer to the threshold: the initial field is $p\,e^{-r^2}$". The colon joins
    two unrelated facts. Better: "The initial field is p e^(−r²) and p* is the threshold, so farther right is closer to
    it."

Each figure is a fair choice for its point.
