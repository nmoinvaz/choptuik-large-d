# The `high` class of `nk_point.py` by a second route (#361, ρ = 1/36, block (90, 41))

The class `high` is the largest column norm of 1 − X′F′(x₀) over the columns j ≥ J + 2 = 92, every harmonic μ. Its value
in the closing run is 0.6519 and it sets Z (A_all_second_review.md §10). This note gets it again without `nk_point.py`,
`nk_fixed.py` and `nk_cert.py`. Status words as in [AGENTS.md](../AGENTS.md): the hand bound is *proved* (by hand) from
the plain norms below, and those norms and the column norms are *numerical evidence* (floating point, no enclosures).
Code: `solver/inner_conv/high_check_361.py`. Raw output: the `p13` folder of the review's out directory
(`high_main.log`, `controls_high.log`).

## 1. By hand

Scaled coefficients f̃ = f ρᵖ, norm ‖f‖ = Σ|f̃|. For j ≥ J + 2 the matrix X′ is the identity on the column e = e_{j,μ}
and on K e (their powers are at least j − 1 ≥ 91 > J), so (1 − X′F′)e = K e with

K e = A( c I_e Z + c B( c I_e Ȳ + c e ) ),  I_e = ½∫(Ȳ e),  Z = B(cȲ).

A divides a coefficient of power p and harmonic m by 2p + 1 + imω, so |A| ≤ 1/(2p + 1). B lowers the power by one with
the factor 2p/(2p + imω)/ρ, so ‖B f‖ ≤ ‖f‖/ρ. The integral raises the power by one with the factor ρ/p. The terms:

- c B(c e) has power at least j − 1: ‖A c B(c e)‖ ≤ ‖c‖² / (ρ(2j − 1)).
- The two I_e terms have power at least j: ‖I_e‖ ≤ ½ρ‖Y‖/(j + 1), and their sum is at most
  (ρ/2)(‖Y‖/(j + 1))(‖c‖‖W‖/ρ + ‖cZ‖)/(2j + 1), with W = cY.

With the plain norms of the centre (‖Y‖ 8.0917, ‖c‖ 1.4331, ‖c²‖ 2.0156, ‖W‖ 10.688, ‖cZ‖ 49.39) the bound is 0.4040 +
0.0039 = **0.4080 at j = 92**. It falls with j and does not depend on μ. So every column j ≥ 92 and every μ has
‖K e‖ ≤ 0.4080, below 0.6519. `nk_point` takes the larger norms of its far field, which is why its figure is higher.

Limits:

| limit | result |
|---|---|
| j → ∞, μ fixed | j‖K e‖ → ‖c²‖/(2ρ) = 36.28: B's factor tends to 1/ρ, A to 1/(2j), and the I_e terms are O(1/j²) |
| \|μ\| → ∞, j fixed | ‖K e‖ → 0: A and B at harmonic μ + ν have a factor O(1/\|μ + ν\|), and only the part of c with \|ν\| ≳ \|μ\|/2 escapes it, which goes to 0 with c's harmonic tail |

So the sup is at the corner j = 92 with μ small, where the bound is 0.4080.

## 2. By program

`high_check_361.py` builds c = exp(¼∫Y²) by a Taylor series of exp(q/2⁶) and six squarings (FFT products, power
truncation exact, harmonics to 800, the cut mass printed: at most 5×10⁻¹³ in float64 and 2×10⁻¹⁸ in longdouble), applies
K e to the single column e, and sums |K e|. Nothing in a product is cut. It runs in float64 and in 80-bit longdouble.

| j | μ = 1 | 3 | 21 | 41 | 81 | 161 | 321 |
|---|---|---|---|---|---|---|---|
| 92 | 0.6076 | 0.6051 | 0.4951 | 0.3252 | 0.1383 | 0.0422 | 0.0112 |

Column norm over 0.6519 at j = 92. The largest ratio on the whole grid (j 92, 93, 100, 130, 200, 400; μ 1, 3, 21, 41,
81, 161, 321) is **0.607604255685 at (j 92, μ 1)**, ‖K e‖ = 0.396097214281, so the bound is 39% above the true norm and
the hand bound 0.4080 is 3% above it. At j = 400 the ratio is 0.036 or less. The two precisions agree to 9×10⁻¹²
(relative). Exit 0.

Controls (reduced grid j 92, 93, 100 and μ 1, 3, 21, float64; `controls_high.log`):

| run | largest ratio | exit |
|---|---|---|
| bound 0.6519 | 0.607604 | 0 |
| bound 0.999 × ‖K e‖max (0.395702) | 1.000999 | 1 |
| bound 1.001 × ‖K e‖max (0.396497) | 0.998992 | 0 |
| `--mutate=coef` (one coefficient of the column's K e × 1.01), bound 1.001 × ‖K e‖max | 1.003951 | 1 |
| `--mutate=Y` (the centre's largest coefficient × 1.01), same bound | 1.005914 | 1 |
| `--mutate=B` (B's factor dropped), same bound | 1.000971 | 1 |
| `--mutate=I` (the I_e terms dropped), same bound | 0.991668 | 0: the norm falls 0.8% |
| `--mutate=Y`, bound 0.6519 | 0.611815 | 0: a 1% change of a coefficient is inside the 39% |

The program separates a bound 0.1% too low from one 0.1% too high, and it fires on a 1% change of one coefficient of the
column (`coef`) or of the centre (`Y`) once the bound is tight. Against the real bound 0.6519 it does not fire on those,
since they sit inside the 39%. `I` lowers the norm by 0.8%, and an upper-bound check cannot see a lower value, so it
exits 0 by design: the check guards against a bound that is too small, not against a column that is too small.
