# Form S with the fast mode factored out (#1126)

#1126 asked whether writing each field as e^{nS(x)} A(x), with S from the equations' leading large-n balance, gives a
horizon element whose order does not grow with D. Today's gated order is ks ≈ n + 600: 32700 at D 32000, 50600 at
D 50000 and 100600 at D 10⁵, where one residual takes 27 min on 8 threads (#1124). The prior work is the factored
horizon segment of #491 ([FACTORED_HORIZON.md](FACTORED_HORIZON.md), `solver/factored_horizon_sympy.py`), the
direct solves of #1088, the Möbius horizon variable of #1090 and the relaxed series products of #1096.

The checks are in `solver/factored_s/` (commands in section 7). Throughout, n = D − 2, N = n/2, z = x², the light
cone is at x = 1 and the last node is x_l ≈ 0.70. The Möbius variable is t = (1 − z)/(1 + az), and t_l is its value
at x_l. The status words are AGENTS.md's.

## Verdicts

RESULTS PENDING (steps 3 and 4).

## 1. The phase S (step 1)

Form S's fields are p, m, c and the slaved B = 1/a² (hp/src/form_s.rs). On the converged states G = O(1/n),
c − 1 = O(1/n) and p, m = O(n^{−1/2}), so the only O(n) terms of the p and m equations are n S_x and (n/2)c(p + m).
`derive_s.py` checks 1–8 (checked symbolically):

- **The leading balance.** With (p, m) = e^{nS}(P, M), the O(n) part of the p and m equations is a 2 × 2 matrix
  N(S) acting on (P, M). For S = S(x) its determinant is x S_x (x(x² − c²)S_x − c²). The roots are S_x = 0, the
  slow mode with U = p + m = 0, and S_x = c²/(x(x² − c²)), the fast mode with U = cV.
- **S at c = 1.** S₀ = ½ ln((1 − z)/z), so E = e^{nS₀} = ((1 − z)/z)^{n/2}. In the Möbius variable
  E = ((1 + a)t/(1 − t))^{N} for every a. Its coefficient of t^{N+j} is (1 + a)^N C(N + j − 1, j).
- **One factor on every field (the issue's form) is exact but costly.** Then (p, m) = E(P, M) carries the slow
  component as E⁻¹Y. That has an O(n) log-derivative and a pole of order N at the horizon.
- **The trans-series keeps O(1) scales.** Each field is F₀ + E F₁ + E² F₂ + …, and the E^j part of every equation is
  E^j times an expression free of E. The O(n) block of order j is N(jS₀′), with det N(jS₀′) = j(j − 1)/(x² − 1).
  So only F₀ (slow) and F₁ (fast) carry free data, and F_j for j ≥ 2 is slaved algebraically.
- Emparan and Herzog (RMP 92, 045005, Sec. III.F) treat such "non-perturbative, or trans-series, corrections" in 1/n
  for large-D quasinormal modes; the form here is that structure for form S's equations.

## 2. Breakdown points and the join (step 2)

`derive_s.py` checks 9–12 (checked symbolically):

- **No real turning point.** For the θ harmonic j (κ = j/n) the eikonal's discriminant vanishes at
  x² = c²/(4ωκ(ωκ + i)), which is complex for κ ≠ 0. |x_tp| of the top harmonic is 0.70 at D 250, 1.17 at D 1000 and
  14.5 at D 10⁵, so the breakdown leaves the real interval as D grows. Harmonic j of F₁ carries (1 − x²)^{−iωj}.
- **The regular singular points.** |S₀″|/(nS₀′²) ≤ 2/n on [0, 1]. The exact exponents are 1 and 1 − n at the centre
  and σ = (N − 1 + g − iλ)/(1 − g) at the horizon, against WKB's −n and N.
- **The anti-Stokes line.** Re S₀ = 0 is Re z = ½, at x* = 1/√2 on the axis. A last node d/n inside x* has
  E(x_l) = e^{2√2 d}; the ladder's last nodes have ln E(x_l) ≈ 20 at D 10⁵.
- **The join.** With E_N = ((1 + a)t/(1 − t))^N, a series Y in t has exactly one split Y = Σ_j E_N^j A_j with
  deg A_j < N. The horizon element's value at the last node is Σ_j E_N(t_l)^j A_j(t_l). For K < N, A₀'s series to
  order K is form S's own horizon series to that order.

## 3. The coefficient profiles as a check of S

The profiles test S without fitting it. E^j's coefficient of t^k is (1 + a)^m Γ(k)/(Γ(m) Γ(k − m + 1)) with
m = jn/2, so the local exponent m(k) = k + 1 − k|y_k|/|y_{k+1}| (|y_k| the 2-norm over θ) is exactly m on E^j and
m + O(1) on E^j A_j. The test is that f_k = m(k)/(n/2) sits at an integer j ≥ 1, with nothing fitted: m comes from D
alone. `profile_s.py` forms the series with `mobius_mp.py` (the mpmath reference of form_s.rs `horizon_mob`, which
shares no code with `derive_s.py`) at two precisions and drops the orders where they disagree. Its criteria, fixed
before the runs, are over k ∈ [0.6n, ks − 1]: median |f_k − j_k| ≤ 0.10, at least 80% of the orders within 0.10 and
none at j = 0. The controls replace n by 1.2n and 0.8n, and each must fail.

| state | a | ks | orders tested | dropped | median \|f − j\| (U, V, X, c) | within 0.10 | controls 1.2n, 0.8n (median) | verdict |
|---|---|---|---|---|---|---|---|---|
| D 250 | 0 | 422 | 149–421, all j = 1 | 0 | 0.0038, 0.0038, 0.0036, 0.0078 | 0.96 | 0.164, 0.255: FAIL, FAIL | PASS |
| D 1000 | 8 | 900 | PENDING | | | | | |

The planted check (`profile_s.py --planted`, D 1000 at a = 8, ks 1500) passes, and its control fails.

## 4. Band 0's order against D (step 3)

`band0_s.py` forms A₀'s series (the orders below N) at a = 1, K = 230 and 80 digits. It finds k₀, the first order
from which every tail of the series at t_l stays below 10⁻⁶⁴ of the sum, for each field, and takes the largest over
the fields. Its pass rule asks for k₀ ≤ K − 20 and a last term below 10⁻⁶⁷ of the sum. The planted tails
(ρ = 0.3, 0.5, 0.8) give the exact k₀, and the control `--mutate=term` (the last term in place of the tail) fails.

| D | N | t_l | k₀ | decay per order ρ (U) | verdict |
|---|---|---|---|---|---|
| 250 | 124 | 0.342282 | 231 | 0.938 | beyond K (N < k₀) |
| 1000 | 499 | 0.342282 | 138 | 0.343 | PASS |
| 2000 | 999 | 0.337797 | 136 | 0.3343 | PASS |
| 4000 | 1999 | 0.337797 | 137 | 0.336 | PASS |
| 8000 | 3999 | 0.334446 | 136 | 0.3335 | PASS |
| 10⁴ | 4999 | 0.334223 | 136 | 0.3334 | PASS |
| 2·10⁴ (two states) | 9999 | 0.333778 | 136 | 0.3334 | PASS |
| 10⁵ | 49999 | 0.333422 | 136 | 0.3333 | PASS |

**Step 3 passes:** A₀'s order goes from 138 at D 10³ to 136 at D 10⁵, a ratio of 0.99 against the bar of 2. Today's
gated order at D 10⁵ is 100600.

ρ equals t_l to three digits at every D ≥ 1000. So A₀'s radius of convergence in t is 1 at a = 1, where z = 0 maps
to t = 1 and z = ∞ to t = −1. An inference, not measured: for a > 1 the image of z = ∞, t = −1/a, moves inside the
unit disc, so a = 1 is the best Möbius variable for A₀. At D 250, N = 124 lies below k₀: band 0 alone cannot reach the
bar, and the element needs N > k₀, about D ≥ 280.

## 5. The join with A₀ alone (step 4)

PENDING.

## 6. What hp needs

PENDING.

## 7. Commands

From `solver/factored_s/`, with `ref/inner/mobius_mp.py` from `git show origin/wip/large-d-inner:solver/inner_large_d/mobius_mp.py`:

```
python3 derive_s.py                       # 12 checks; --mutate=N breaks check N, --mutate=sign takes S -> -S
python3 profile_s.py --planted            # planted truth of the rate window; --mutate=planted must fail
python3 band0_s.py --planted              # planted tails; --mutate=term must fail
python3 join_s.py --planted               # planted join; --mutate=xl must fail
```
