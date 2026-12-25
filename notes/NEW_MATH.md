# New mathematics from our own equations and data: a running notebook (#1326, #361)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). Scripts:
`solver/newmath/`. No sentence here claims that a result is new; the closest known results are named for a later check.

## Verdicts

Nothing is proved yet. The list below was written on 2026-12-25 before any computation.

## The list, ranked by chance times interest

Chance and interest are my guesses, each from 0 to 1. "Own" means the idea is not in the task's brief.

| # | idea | chance | interest | own | first test |
|---|---|---|---|---|---|
| 1 | **The equations at D = ∞ are a flow of plane curves.** The scalar is the rapidity (the angle of the Lorentz boost) of the tangent of a spacelike curve in the flat plane with metric dX² − dT², the lapse c is its line element, and s = r²/(2n) is the time of the flow that moves the curve with the speed of its curvature. An echo is a curve that repeats itself at the scale e^(−Δ) and, reflected, at e^(−Δ/2) | 0.95 | 0.8 | yes | sympy; the coordinates X, T from solution 1's series |
| 2 | **What the plane gives for free.** Two conservation laws (translations), one for the area; the scalar is largest at the center and its zeros per echo cannot increase outward; a perturbation is one displacement f with f_s = f_xx − κ²f, so the exact rates 0, 1, 2 are moves of the plane, of scale and of time | 0.9 | 0.7 | yes | proofs; the maximum on solutions 1 to 5 |
| 3 | **No solution without an echo, and a bound of the period.** At D = ∞ a continuously self-similar solution (ω = 0) analytic at the center is zero, and there is an explicit lower bound of ω, so an upper bound of Δ, for every echoing solution | 0.6 | 0.9 | partly | the sign of the recursion at ω = 0, then a norm |
| 4 | **The number of growing modes is 2n − 1** for solution n, made of the exact rate 2 and n − 1 complex pairs, and n is a winding number of the solution | 0.6 | 0.8 | partly | count solution 4 (held back): 7; solution 5: 9 |
| 5 | **A weighted length that can only grow** (Huisken's formula with the sign of the Minkowski plane) gives an identity with a positive integrand for every echo, and with it statements on what the flow cannot do | 0.7 | 0.6 | yes | sympy, then the identity on solution 1 |
| 6 | **The ladder as a short-wave limit.** For ω → ∞ the flow over one echo is that of a periodic curve, and ω is fixed by terms beyond all orders in 1/ω, two of which must cancel. That would give the law of (A, ω) for large n | 0.35 | 0.9 | partly | A²/ω², ω² against n on solutions 1 to 3, forecast 4 and 5 |
| 7 | **Other matter.** The flow of timelike curves in 2+1 flat dimensions is the D = ∞ limit of collapse with a hyperbolic target space of one fixed curvature (axion and dilaton, or the κ-model at one κ) | 0.7 | 0.5 | yes | sympy |
| 8 | **Identities at finite D** from the currents of mass, of the scalar and of φ²: averages over one echo that tie ω, D and the light cone's values, and an inequality for Δ | 0.6 | 0.6 | no | the states at D 4 to 1000 |
| 9 | **The crossings** follow from Δ_n(D) = Δ_n(∞) + a_n/(D − 2) + …, with a_n smooth in n, and need no mechanism of their own | 0.7 | 0.2 | no | fit at D ≥ 140, forecast the crossings |

Lines kept alive first: 1 with 2, 3, and 4.

## Predictions, written before the data

- **2026-12-25 04:21 UTC, growing modes at D = ∞ (idea 4).** 2n − 1 growing modes besides the gauge modes λ = 0 and 1: **5 for
  solution 3, 7 for solution 4, 9 for solution 5**, each the exact rate 2 and n − 1 complex pairs.
  - *Solution 3 is not a blind prediction.* I had read `solver/inner_conv/data/modes_by_solution.csv` at 04:19 UTC, before
    writing this. It lists 2.758 ± 2.280i, 2.167 ± 1.150i, 2, 1 and 0 for solution 3: seven roots, five of them growing and
    not gauge. The recount under way is a check of that file, not of my guess. Solutions 4 and 5 are not in it, so
    those two are blind.
  - *Where the new pairs should lie*, a guess from the pairs of solutions 2 and 3 (2.207 ± 1.187i; 2.167 ± 1.150i and
    2.758 ± 2.280i): the k-th pair near 2 + (0.15 to 0.17)k² ± (1.13 to 1.15)ki for solution 4, so near 2.15 ± 1.13i,
    2.65 ± 2.27i and 3.4 ± 3.4i, the last to about 0.2.
