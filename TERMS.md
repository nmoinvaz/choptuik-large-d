# Terms

The words the README, the papers and their graphs use. They are those of the published papers on critical collapse and
light rings. Our own words for the same things, and words from popular science, stay out.

`python3 check_terms.py` fails when a word of the middle column stands in the README, in AGENTS.md, in a paper or in a
graph that one of them shows. It runs before each push and in the Lint workflow. The notes are not checked: older ones
still use the words of the middle column. To ban a word, add it there in backticks.

| Write | Not | What it is |
|---|---|---|
| echoing period Δ | `echo period`, `echo length`, `length of the echo` | the logarithmic time after which the solution repeats |
| discretely self-similar (DSS) solution | `echoing solution`, `echoing solutions` | it repeats on smaller scales after the time Δ |
| continuously self-similar (CSS) solution | `solution without an echo`, `solutions without an echo`, `echo-free` | it looks the same on every scale |
| critical solution, threshold of black-hole formation | `edge of collapse` | what a tuned collapse approaches |
| one-parameter family of initial data | `one tuned strength`, `one tuned number` | the data that are tuned to the threshold |
| near-critical collapse, just below the threshold | `just miss forming a black hole`, `just misses forming a black hole` | |
| perturbation | `disturbance`, `disturbances`, `ripple`, `ripples`, `nudge`, `nudged` | a small change of a solution |
| growing or unstable mode | `way to grow`, `ways to grow` | a perturbation that grows |
| complex-conjugate pair, it oscillates | `swing`, `swings`, `swinging` | two modes with opposite frequencies |
| nonspherical | `out of round`, `out-of-round` | without spherical symmetry |
| angular number ℓ | `lobe`, `lobes`, `two-lobed` | of a nonspherical perturbation |
| scalar type (polar), vector type (axial) | `field and metric together`, `rotation of the metric` | the types of nonspherical perturbations |
| light ring | `ring of light`, `rings of light` | a null geodesic that circles and never leaves |
| light ray, null geodesic | `ray of light`, `rays of light` | |
| past light cone of the singularity | `light cone of the singular point` | "singular point" is kept for complex analysis |
| Cauchy horizon | `inner horizon` | the future light cone of the singularity |
| integer dimension | `whole dimension`, `whole dimensions` | |
| scaling law, at leading or next-to-leading order | `the law`, `leading law`, `corrected law` | the periods as a function of k/(D − 2) for large k |
| numerical solutions, known solutions | `the list` | |
| spurious solution | `false root`, `false roots` | a converged result that solves nothing |

## Words of the computations

Older notes use short names of our own for steps of the work. New text uses the terms on the left. This table is not
checked by the script.

| Write | Older notes say | What it is |
|---|---|---|
| numerical continuation in D | walk | each D is solved from the solutions at its neighbors |
| initial guess | start, seed | what Newton's method starts from |
| residual | \|F\|, miss | how far the equations are from being satisfied |
| rounding floor | floor, wall | the residual below which the arithmetic cannot go |
| spurious solution | false root, false state | Newton converged, but the constraint or a finer grid fails |
| synthetic data with a known answer | planted truth, plant | a test of an estimator |
| negative control | mutation | the same check with a deliberate error, which must fail |
| prediction | forecast | written down before the computation |
| certified interval of D | box | proved with computer assistance |
| expansion around D = ∞ | derived formula, exact function | the series in 1/(D − 2) |
| convergence with resolution | the digits hold | the change on a finer grid or with more harmonics |

## Style

- Headings are statements or nouns, not questions.
- A short heading says what it is about without the text around it: *Scaling law*, *Boundary conditions*, not *The law*,
  *The two ends*.
- No everyday comparisons and no figures of speech.
- A claim that goes beyond the range computed names its condition.
- *Solve* is a verb. In the papers the noun is *numerical solution* or *computation*.
