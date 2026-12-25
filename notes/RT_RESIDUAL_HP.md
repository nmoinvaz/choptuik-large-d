# RT_RESIDUAL_HP: the RT shooting states in 45 digits (#1328, #1195)

[`solver/rt/rt_shoot_check_hp.py`](../solver/rt/rt_shoot_check_hp.py) carries each state of `rtshoot` from node to node
and from both ends in 192-bit python-flint. Eq. (5) of Ecker, Ecker and Grumiller (arXiv:2611.07007) is typed from the
paper's HTML and agrees with `rt_shoot_check.py`'s terms to 1.4×10⁻¹⁴ (float64 rounding, `--compare_eqs=1`). All numbers
are numerical evidence; none is a rigorous enclosure (the integrator keeps midpoints, see Method).

## Verdict

* **`rtshoot` solves the paper's equations.** A state at D 40.020065 whose residual the solver gives as 1.35×10⁻⁵³ has a
  largest mismatch of 3.4×10⁻⁴⁷ here, in every block. The two programs share the file format and nothing else.
* **The rounded constants of D are seen, and were a real fault.** Builds whose `eqs.rs` holds its constants of D as
  `T::P` form 1/(n + D − 2) and 1/(D − 3) in double-double in quad-double solves too. A state solved by such a build to
  1.4×10⁻³⁷ of its own equations misses the paper's by 3.9×10⁻³⁴ at the center and 1.0×10⁻³³ at the light cone, where
  those two constants enter, and by 6×10⁻³⁸ or less in the blocks between. With the constants in full precision it does
  not.
* A state's mismatch is how far its solve converged. For `d40_old` and `d40_new`, the two states this check was first
  tried on, it is 1.1×10⁻³⁰ and 1.1×10⁻³², and the solver's own residual is 1.6×10⁻³⁰ and 2.4×10⁻³². So their difference
  says nothing about the constants, although one was made before the change and one after.
* At D 4, D 8 and D 3.003 the mismatch is 3.3×10⁻⁴³, 3.5×10⁻³⁹ and 3.5×10⁻³⁰, far below the truncation in M (Ω₁⁺ − Ω₁⁻
  below).
* Integration error, from a re-run with 64 more bits, half the step and 30 more orders at an end: at most 6×10⁻⁵⁴ in the
  values of any piece.

## The pair that tests the constants

Both states start from one state at D 40.020065, M 32, and take one Newton step without the 30 weakest directions
(`rtshoot newton --prec=q --cut=1e-20 --plan_tol=1e-42 --kt=50 --kc=90 --ks=90`), each in its own build. The forecast,
written before the check was run, was far below 10⁻⁴⁰ for the new build and 2.6×10⁻³³ at the two ends only for the old.

| block | constants in full precision | constants in double-double |
|---|---|---|
| center, 0 to 0.1 | 1.0×10⁻⁵¹ | 3.9×10⁻³⁴ |
| 0.1 to 0.7, largest | 3.4×10⁻⁴⁷ | 1.3×10⁻⁴⁶ |
| 0.7 to 0.8 | 8.5×10⁻⁵¹ | 1.2×10⁻⁴⁵ |
| 0.8 to 0.9 | 1.5×10⁻⁵⁰ | 5.7×10⁻³⁸ |
| light cone, 1 to 0.9 | 3.0×10⁻⁴⁹ | 1.0×10⁻³³ |
| the solver's own residual, its own constants | 1.35×10⁻⁵³ | 1.38×10⁻³⁷ |
| exit code with `--bar=1e-40` | 0 | 1 |

D 40.020065 is a double, so D − 2, D − 3 and (D − 3)(D − 2) are exact in double-double. Only the two quotients are
rounded, which is why the blocks between the ends show nothing.

## The five states (M 32 at D 40, else 48; `--ends=1`, 4 processes)

| state | center | interior, largest | cone | Ω₁⁺ − Ω₁⁻ | Ω₅^± | seconds |
|---|---|---|---|---|---|---|
| first, D 4 | 1.7×10⁻⁴⁹ | 1.1×10⁻⁴⁴ | 3.3×10⁻⁴³ | 5.1×10⁻¹³ | 9.0×10⁻¹⁴ | 237 |
| second, D 8 | 6.8×10⁻⁵⁰ | 3.5×10⁻³⁹ | 9.5×10⁻⁴⁹ | 1.2×10⁻¹³ | 3.3×10⁻¹⁴ | 209 |
| first, D 3.003 | 3.5×10⁻³⁰ | 1.7×10⁻³¹ | 6.8×10⁻³⁵ | 2.2×10⁻³ | 8.6×10⁻⁶ | 612 |
| `d40_new`, D 40.020065 | 1.1×10⁻³² | 7.4×10⁻³³ | 3.8×10⁻³⁹ | 9.4×10⁻¹⁷ | 1.7×10⁻¹⁶ | 112 |
| `d40_old`, D 40.020065 | 1.1×10⁻³⁰ | 6.8×10⁻³¹ | 1.2×10⁻³³ | 9.6×10⁻¹⁷ | 1.7×10⁻¹⁶ | 126 |

Mismatch is the largest difference over ω₁, s_i, d_i at a block's right end. d_t drops the top harmonic, as the solver
does: it is 2.6×10⁻⁴ in the D 3.003 state.

## Method

* D is the exact sum of its two parts (lo is 0.0 in all five files, so D is a double). Nodes and values are exact
  doubles and sums of parts; ω_i^± = (s_i ± d_i)/2.
* Segments: Picard iteration for the Taylor series in ξ about the left node (`arb_series`), one order per pass, to a
  last term below 10⁻⁶² and in steps with z = M h/(2μ) ≤ 3. d_t is the trigonometric interpolant's matrix over the
  harmonics −M/2+1 … M/2−1 (periodic fields: the Nyquist harmonic has no derivative on the points) and over k + ½, k =
  −M/2 … M/2−1 (ω₄^±). Balls are cut to midpoints after each pass: their radii grew to 10⁻²⁷ against a true error below
  10⁻⁵⁴. The 10⁻⁵⁴ is a difference between two runs, not an enclosure.
* Ends: order k of Ω^± is affine in the unknowns of order k. At ξ = 0 the 7 × 7 matrix is read off by unit probes on
  zero fields and is the same at every t (probing on the fields subtracted numbers of the series' size and failed at D
  3.003). At ξ = 1 the dense 7M × 7M matrix is probed at order 0 (Newton) and at orders 1 to 3, which fit k affinely (to
  10⁻⁴⁰); one dense solve per order.
* The ends use `rt_shoot_check.py`'s method and none of its code, and no line of the solver.

## Controls (the state of the full-precision column)

| control | exit |
|---|---|
| none, `--bar=1e-40` | 0 |
| the state of the old build, `--bar=1e-40` | 1 |
| `--mutate=dconst --bar=1e-40` (D − 1, D − 2, D − 3 and their product off by 2⁻¹⁰⁷) | 1, mismatch 3.1×10⁻³² at the two ends |
| `--mutate=o1`, `o2`, `o3`, `o4` (a coefficient × 1.001) | 1, 1, 1, 1 |
| `--mutate=end` (end values × 1 + 10⁻⁶) | 1 |

## Reproduction

`python3 solver/rt/rt_shoot_check_hp.py STATE.rts --ends=1 --bar=1e-40` takes 90 to 125 s at M 32 on 4 processes. The
two states of the pair are `pair/new.rts` and `pair/old.rts` of the raw folder. `--vs=REF.json` needs
the `--json` of an earlier run. `--vary=1` gives the integration error. Raw output: `I1328-resid-sprite/` of the
raw-data repo.
