# A second reading of the light paper, as rewritten (#1335)

## Verdict

The rewrite explains most terms before it uses them, and it no longer claims that light rings cause both changes.
The new figure data pass their stored checks. **Section III and the captions of Figs. 1 and 6 hold up in their
numbers.** Three things do not:

- **One new sentence is false**: "Apart from the change of size nothing in them changes" (finding 14).
- **All six false sentences of the first reading are still there** (the table in section 4).
- **Fig. 4 comes before its symbols**: it uses V, κ and "steadily collapsing" a section before they are explained.

```text
 section 1  student reading        findings  1-13   unclear
 section 2  claim against file     findings 14-22   14 false, 15-22 too strong
 section 3  captions 1, 4, 6       findings 23-27   unclear or taste
 section 4  first reading          table            what the rewrite fixed and what it kept
```

Line numbers are those of `paper/light/main.tex` at 6b7a4f3a3. Replacements write numbers out; in the source they are
the macros of `values.tex`. A replacement with a new number also needs a source for `check_paper.py`.

## 1. Where a student stops

### Symbols and terms used before they are explained

| term or symbol | first used | explained | what the reader meets |
|---|---|---|---|
| ξ | Fig. 1, p. 2 | L85 | "relative to the solution's size" only |
| period, half period | Fig. 1, L51 | L78 | nothing repeats yet in the text |
| r | Fig. 1, L51 | never in the main text | "area radius" is in App A |
| φ (angle) | axes of Figs. 1 and 3 | never | Fig. 2 and κ use φ for the field |
| past light cone | Fig. 2 caption, L72 | L85 | |
| V, κ, Eq. (2), "steadily collapsing" | Fig. 4, L104 | L120-133 | a whole section later |
| stable, unstable ring | Fig. 1 draws one of each | L96, L100 | orange and blue are not yet named |

### Sentences

1. L98, **unclear**. "To stay, a ray has to come inward at the pace at which the solution shrinks." followed by "We call
   such a ray a light ring". A ring reads as a circle, and this one is not: its ξ goes from 0.240 to 0.291 and back
   (`solver/newmath/light_ring_size.csv`). Better, after "after each half period": "In between it moves a little in and
   out, so the ring is not an exact circle."
2. L110, **unclear**. "makes $5.8$ turns at $D=3.475$, up to $1.37$ turns at $D=4$ and $0.80$ at $D=5$". "5.8 turns at
   D = 3.475, up to 1.37" reads as a range. Better: "makes at most 5.8 turns at D = 3.475, 1.37 at D = 4 and 0.80 at
   D = 5, among the rays we followed."
3. L112, **unclear**. "Their last rings end at". "Last rings" has no meaning before there is more than one pair.
   Better: "The rings that survive to the largest D end at".
4. L126, **unclear**. "a function $V$ again shows the rings (Appendix D)". "Again" points back one paragraph, but V has
   already appeared in Fig. 4 with no name. Better: "the same function V as above shows the rings".
5. L133, **unclear**. "each weaker than the one before by the same factor". What is weak about a ring? Better: "each in
   a shallower dip and hump of V than the one before, by the same factor".
6. L135, **unclear**. "Of its endless rings" and "the effect of a reversal". "Its" has no noun nearby, and the effect is
   not named. Better: "Of the endless rings of the steady solution"; and "where the push of one reversal on the rays
   outweighs the first dip of V".
7. L169, **unclear**. "the onset of growth" and "A geometric extrapolation". Neither is explained. Better: "the D at
   which growth starts", and "If the distance still to go shrinks by the same factor at each doubling of ℓ, the three
   largest ℓ give the limit 3.461."
8. L202, **unclear**. "a difference of $0.1$ in the field between pole and equator". 0.1 of what? Their own runs decayed
   up to 0.75 in their shape parameter (`notes/OUT_OF_ROUND_PUZZLE.md` L102-124, L183-184). Better: "near a difference
   of 0.1 between pole and equator in a field whose largest value is about 0.6, mostly from earlier runs of others".
9. L233, **unclear**. "with $\gamma$ the critical exponent". Not explained anywhere. Better: "with γ the critical
   exponent, which says how fast a collapse near the threshold leaves the critical solution".
10. L235, **unclear**. "levels off, at about one turn or less" stands next to "up to $1.37$ turns at $D=4$" (L110). The
    reader cannot tell why the two differ. Better, adding: "Rays that start in the echoing part of a collapse reach only
    36% to 59% of the turns the critical solution allows, D = 3.475 to 4." (`notes/LIGHT_TURNS_COLLAPSE.md` L15-20)
11. L237, **unclear**. "Hod compared the two", "Such a light ring", "Gaussian", "shell", "outgoing null slices". Better:
    "Hod compared the threshold with the first appearance of a light ring. Both freeze the metric at one moment and look
    for a ring in the frozen metric." and "for initial data shaped as a bell at the center and as a hollow shell".
12. L218, **unclear**. "For $\ell=2$ and 3 this includes all three types". L197 has "Two types"; the third is the test
    field of section V, which is not a perturbation of the solution. Better: "this covers the scalar type, the vector
    type and the test field". The last sentence of the paragraph, on D = 4, belongs under "Four dimensions".
13. L257-259, **unclear**. "half the inner edge" and "agree with the exponent $g$". "Inner edge" is not defined and g
    appears first in App D. Better: "half the smallest radius of the grid" and "agree with the prediction of App D".

## 2. Each plain sentence against its file

### False as written

14. L126, **false**. "Apart from the change of size nothing in them changes." The field changes. The next paragraph says
    so: "Each time $T$ falls by a factor $e$, the field there changes by the same amount" (L128). These are the
    self-similar solutions "with a shifting field" (`notes/REVERSAL_CORE.md` L39). Better: "Apart from the change of
    size, their spacetime does not change. Only the field shifts by a constant, which gravity does not feel."

### Too strong

15. L126, **too strong**. "During that time it is close to a simpler solution, one that shrinks steadily and has no
    period." The note says "The core is not steady": the rate varies by 18% to 69% over the middle half of a rest. It is
    close at each moment to the steady solution that has the rate of that moment (`notes/REVERSAL_CORE.md` L12-16).
    For Choptuik's solution at D = 4 this match is numerical and rough (same file, section 3). Better: "At each moment
    of that time its center looks much like a solution that shrinks steadily. Which one changes as time goes on."
16. L55, **too strong**. "Light is bent around the center but gets away after at most $1.37$ turns." This is the largest
    turn that a search found (`notes/LIGHT_TURNS_COLLAPSE.md` section 3; "a grid, not a proof",
    `notes/LIGHT_RAYS.md` L109-112). Better: "Light is bent around the center but gets away. The most we found is 1.37
    turns."
17. L114, **too strong**. "Light rings thus exist just below four dimensions." Choptuik's end at 3.46, which is 0.54
    below four. Only solutions 2 to 4 come closer, to 3.93 (L112). Better: "So light rings exist below four dimensions:
    in Choptuik's solution below 3.4627, and in the fourth solution up to 3.93."
18. L139 and L60, **too strong**. "They belong to a scalar field that changes fast enough between its reversals." and
    "The rings belong to a field that changes fast at the center." Two kinds of matter were compared, a scalar field and
    a perfect fluid, and the fluid only at D = 4 on one branch (`notes/FLUID_RINGS.md` L12-18, L171-174). The rate
    condition is also limited to D below 10. Better: "We find them for a scalar field that changes fast enough between
    its reversals, and not for perfect fluids in four dimensions."
19. L135, **too strong**. "The last pair ends where the effect of a reversal exceeds that of the first oscillation."
    This splits a measured number into two parts, and one part is what is left over: "R is not derived". For solution 4
    the two parts are 2.41 and 1.88 at the end, 28% apart (`notes/CORE_RINGS.md` L128-132). Better: "The last pair ends
    about where the push of a reversal outweighs the first oscillation; for solution 4 this is off by about a quarter."
20. L169, **too strong**. "it can be calculated from light rays alone". The formula is a formal expansion for large ℓ
    (L311), and its size of the loss is not derived for the solved waves (`notes/RING_WAVES.md` L232-238). Better: "and
    for short waves light rays alone give a good estimate of it".
21. L173, **too strong**. "The end of the light rings is thus also the place where the growth of short waves sets in."
    The sentence two paragraphs up says "We conjecture that the two agree". It is a test field, computed to ℓ = 128, and
    on solution 2 to ℓ = 64 with a limit of 3.751 against 3.741 and other fits from 3.61 to 3.77
    (`notes/WAVES_HIGHER.md` L3-11). Better: "So, we conjecture, the growth of short waves of a test field sets in where
    the light rings end."
22. L216, **too strong**. "For large $\ell$ both types behave like the test field". The scalar type was computed to
    ℓ = 10 (Table I). Better: "The vector type behaves like the test field for large ℓ, and the scalar type comes close
    to it at ℓ = 8 to 10."

Numbers that do agree with their files: Fig. 1's factor of 5 (5.12, `light_ring_size.csv`); 1.17 turns (L98); Δ/2 as
the fall of ln r; 2.8 and 2.9 in each half period (`light_and_waves_profile.csv`, 2.79); the counts 10 and 44 of 4000
after 60 half periods and none from D = 3.5 (`light_rays_caught.csv`); the turns 5.8, 1.37 and 0.80; the ring ends
3.4627, 3.74, 3.87 and 3.93; the middle panel of Fig. 4 (V falls at all 160 points of `fluid_rings_curves.csv`, k =
1/3). `light_ring_size.py --check`, `light_and_waves.py --check` and `check_paper.py` exit 0; the first two exit 1
under `--mutate=half` and `--mutate=rate`.

## 3. The captions of Figs. 1, 4 and 6

23. Fig. 1, L51, **unclear**. The middle and right rays are blue, and the caption says neither blue nor which of the two
    rings at D = 3.3 this is. The left ring is orange and is the unstable one; the reader learns only at L92 that orange
    means unstable. Better: "What a light ring is. Left: a static black hole of mass M in four dimensions. Light circles
    at radius r = 3M (orange). This circle is unstable: a ray that starts slightly beside it leaves (gray). Middle: the
    stable light ring (blue) of Choptuik's solution at D = 3.3, where the dimension is set below four. The solution
    shrinks, and the ray spirals inward with it. Dots mark equal steps, in each of which the solution and the ray become
    5 times smaller. Right: the same ray, with its distance from the center measured in units of the solution's size,
    ξ. It goes in and out a little and is back at the same distance after each step, so it never leaves."
24. Fig. 4, L104, **unclear**. "Here $t$ and $T$ are the proper times at the center, $-t$ and $T$ until the
    singularity." The sentence cannot be parsed. Also "level" is not a common word for "has zero slope". In the middle
    panel the light cone is at r/(−t) = 3.1, while App A puts it at x = 1 for x = r/(−t) (L275), because t is scaled
    differently there. Better: "Light can circle where the curve of V is flat, at a top (unstable, orange) or a bottom
    (stable, blue). … In the middle and right panels the radius is divided by the proper time left at the center, called
    −t and T."
25. Fig. 4 placement, **unclear**. The figure sits on page 3 in section III. Its V, Eq. (2), κ and "steadily collapsing"
    come in section IV. Move it after L124, or say in the caption: "V is the function of section IV whose flat places
    are light rings; κ is how fast the field changes (section IV)."
26. Fig. 6, L156, **unclear**. "The wave runs out through the light cone at $\xi=1$, and it decays." Nothing in the
    panel runs. The wave is one mode: every curve is the same shape times a power of the growth factor (1, 2.8 and 7.8
    at the top, 1 and 0.15 at the bottom; `plot_figures.py`, `v * f ** k`). At D = 3.625 the size on the light cone is
    0.92 of the largest (`light_and_waves_profile.csv`). "Averaged over half a period" also seems to clash with the
    labels "start" and "after ½ period". The orange dashed line and the green curves are not named. Better: "A test
    field with ℓ = 16 on Choptuik's solution. Each green curve is its size against ξ, averaged over the half period
    that begins at the time named beside it. Top: at D = 3.3 it sits on the stable ring (blue dashed line; the orange
    one is the unstable ring) and grows 2.8 times in each half period. Bottom: at D = 3.625 there is no ring. The wave
    keeps its shape out to the light cone, loses energy there, and shrinks to 0.15 of its size in each half period. The
    largest size in the first half period is 1."
27. Fig. 6, bottom panel, **unclear** (a gap in its evidence). No file gives a second value for the D = 3.625 rate, and
    no row records its convergence: `light_and_waves.py --check` prints "no stored rate" and still passes that row under
    `--mutate=rate`. L257 says rates were kept only where finer grids moved them by 0.01 at most. Add the D = 3.625,
    ℓ = 16 rate to `ring_waves_rates.csv` with its three refinements, so that the check can fail on it.

Caption of Fig. 3 (L92), **unclear**, same family: "the distance of the two rings at the start of a half period" reads
as the distance between them. Better: "the distance ξ of each ring from the center".

## 4. The first reading against this version

Numbers refer to `REPORT_lightref.md`, which read f23dd92b1. The 25 cited sources are as many as before.

| first reading | in this version |
|---|---|
| 2-8, 10-13 (terms, "continue", "without end", "twist") | fixed, except that "continue … to real dimension" stays in the abstract (1) |
| 26 (the rings cause both changes) | fixed: the claim is gone, and L243 says light rings do not give 3.973 |
| 38, 39 (colors of the old ring figure, "last … first") | fixed |
| 20 **false**, "resonance" includes m = 0 | still, L287 |
| 21 **false**, m is "the rotation number at the stable ring" | still, L287 |
| 22 **false**, "These numbers refer to outgoing null slices" | still, L237: "about half of the time" is from other slices |
| 23 **false** at D = 5, "does not mark the threshold" | still, L237 |
| 24 **false**, L^(1/5) scaling without its range | still, L318 |
| 25 **false**, "the period of the solution" and 4π/Δ | still, L292 |
| 27 "A ring holds short waves and makes them grow" | still, L37 and L61 (test field and vector type only) |
| 28 "therefore stable" in four dimensions | still, L37 |
| 29 "none in four dimensions", "no light ring", "no real ray" | still, L37, L108, L316 |
| 30 "perfect fluids have no light rings", D = 4 only | still, L37 and L60 |
| 31 "In four and five dimensions it does not" | still, L63 |
| 34 "they approach one curve" | still, L212 |
| 35 κ used without the normalization of φ | still, L128 and L323 |
| 9, 14-18, 37 | still, given again above |
| 19 (V names two things) | still, L124 and App B |
| 32, 33 (the loss; the reversals) | reworded, see 20 and 19 above |

L318 now adds that the curve "is that of the lowest resonance of the cubic oscillator". That is the leading order near
the merger and the note says so (`notes/RINGS_MERGE_WAVES.md` L12-19, "Assumptions"). The measured loss at the end is
still 5% to 11% above the forecast. Better: "and close to the end it approaches that of the lowest resonance".

Nothing wrong in: the static black hole paragraph; the definition's "never leaves"; the stable ring's catch of rays;
the merger of the rings (L108); the condition κ² > 8/(10 − D) and what follows from it; Fig. 5 and its caption; the
Dashed line of Fig. 9.
