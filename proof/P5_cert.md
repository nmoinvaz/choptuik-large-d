# P5 step 1: the S₁ zero across ω, conditional on (H₀), (H_σ), (H_T) and (H_ω)

Step 1 of [P5_scope.md](P5_scope.md) (issue #353). [P5_scope.md](P5_scope.md) §2 certified the zero at fixed ω, one
node at a time (`entire_cert_rig.py`). This note carries the certificate across ω: a Krawczyk test in (A, ω/ω∞) for the
real zero of S₁. Written 2026-11-28 by Claude (Anthropic) under Nathan Moinvaziri's direction. Reviewed independently in
[P5_cert_review.md](P5_cert_review.md), with a second implementation (`solver/proof/entire_cert_omega_check.py`, mpmath
intervals, no code shared) that certifies the same box at h = 10⁻⁴ and 10⁻⁵.

Code: `solver/proof/entire_cert_omega.py`. Logs: `solver/proof/logs/entire_cert_omega_{planted,real}.{log,json}`, with
copies and the reruns in the raw-data repository's `I353-mac/`. The checks Q1 and Q2 came with the rerun of #1114
(2026-12-03, on Linux). Its real stage reproduced the real log line for line, as did its review's (Linux, same day).
The planted log is the rerun of 2026-12-18 (Mac). Since c9bdf83e took the ball exp from `la`, P3's torus bound is
45.49, not the 45.37 of #1114's planted log, and the P4 and Q2 lines that use it change with it; every other line and
every verdict are as before. The real log and JSON are the rerun of #687 (2026-12-18, Mac), which added the strings'
rounding to the (H_σ) radii and the check T0 (§4). The JSON files hold doubles that differ between machines in the last
digit (`far`, `r_raw`, `b_raw`, `Mraw`): the planted JSON is the Linux rerun's and the real JSON the Mac's, and no
printed number differs. Both stages' reruns of #1114, with every control, are in `I1114-sprite/`. Python 3.14,
python-flint 0.9.0, FLINT 3.6.0, mpmath 1.3.0, 300-bit arb balls.

```
cd solver/proof && python3 entire_cert_omega.py planted     # exit 0
cd solver/proof && python3 entire_cert_omega.py planted --mutate=box   # also tail homega holdout node node10 holdT coef hermite node11
cd solver/proof && python3 entire_cert_omega.py real        # exit 0; --mutate=box tail homega holdout node node10 holdT coef nohalf half each exit 0 when its check fires
```

## 1. What the code proves

Notation:
- x = A² and w = ω/ω∞. Here ω∞ = 2π/1.64389375, the constant of `amp_flint.py`.
- t = (w − 1)/0.01, so the nodes w = 0.99, 1.00, 1.01 are t = −1, 0, 1, taken exactly as the files' binary `wf` floats.
- G(x, t) = e^{−κ̄x} S₁/S₁⁽¹⁾ = e^{−κ̄x} Σ σ_k(t) xᵏ, with κ̄ = 1.05123 + 0.320662i fixed.
- G_K is the truncation of G at xᴷ, with K = 22.

**Statement (conditional).** Assume (H₀), (H_σ), (H_T) at the three nodes and (H_ω), as stated in section 2. Then S₁(A,
ω) has exactly one zero with A real in the box

```math
|A - 2.719205325327| \le 10^{-4},\qquad |w - 0.9999999925260| \le 10^{-4},
```

That zero is simple: the real 2×2 Jacobian of (Re S₁, Im S₁) in (A, ω) is nonsingular there. K(X) ⊂ int X makes every
matrix in J(X) nonsingular, and at a zero the Jacobians of G and S₁ differ by the nonzero factor e^{κ̄x}S₁⁽¹⁾. The
Krawczyk image encloses it, with endpoints rounded outward:
- in the h = 10⁻⁴ run: A ∈ [2.71917357062, 2.71923708004], w ∈ [0.99998079451, 1.00001919054];
- in the h = 10⁻⁵ run, which encloses the same zero: A ∈ [2.719201396188, 2.719209254465],
  w ∈ [0.999997601690, 1.000002383362].

**How.**
- G(x, t) = Σᵢ Lᵢ(t) G(x, tᵢ) + E(x, t), where E is Hermite's remainder
  (1/2πi)∮_{|z|=ρ_t} G(x, z) ω(t)/(ω(z)(z − t)) dz and ω(t) = Π(t − tᵢ). The book is Trefethen, *Approximation Theory
  and Approximation Practice*, Extended Edition, SIAM 2019, ch. 11, "Hermite Integral Formula", p. 81. The title and
  page were checked against the author's copy of the front matter; the publisher's page could not be reached.
- E, ∂E/∂t and ∂E/∂x are bounded with (H_ω)'s M. The x-derivative uses Cauchy's estimate on |x′ − x| ≤ ρ_x − |x − x_c|.
- Each node value is G(x, tᵢ) ∈ G_K(x, tᵢ) ± (δ + tail). Here δ = Σ_m rad_m |x^m E_{K−m}(κ̄x)| comes from (H_σ), with
  E_n(z) = Σ_{j≤n} (−z)^j/j!. The tail and its x-derivative come from (H_T).
- The midpoint polynomials are Taylor-shifted to x_c before they are evaluated on the box. Without the shift, the
  terms of G_K at x₀ (up to 2×10⁴) would cancel inside the ball arithmetic and the enclosures would be useless.
- The Krawczyk test is K(X) = y − Y F(y) + (I − Y F′(X))(X − y) ⊂ int X, with F = (Re G, Im G)(A², w) (Krawczyk 1969,
  `krawczyk.krawczyk`).
- S₁⁽¹⁾ = −i/(Γ(a)Γ(b)), with a = (1 + iω)/2 and b = (2 + iω)/2, is the linear term of `amp_flint.py`'s construction
  (its j = 0 factor 1/(Γ(a + j)Γ(b + j))). Its derivation is not written out. The code's fitted linear multiplier equals
  it to 10⁻³⁵⁴ at ω = 4 ([DINF_ANALYTIC.md](../notes/DINF_ANALYTIC.md) §2.2). It has no zeros at real ω, since Re a = ½,
  Re b = 1 and 1/Γ vanishes only at 0, −1, −2, …. Nor has e^{−κ̄x}, so G and S₁ have the same zeros.

**What it does not prove.**
- Nothing without the four hypotheses. (H_σ), (H_T) and (H_ω) are numerical evidence, not theorems.
- That the zero is at ω∞, or that it is the selected one. Layer C's selection theorem is separate. The w-enclosure
  contains 1, and containing a value is not proving equality to it.
- Anything about other zeros outside the box.

**The theorem it serves.** Theorem A(∞) of [P5_scope.md](P5_scope.md) §1: the untruncated harmonic-1 multiplier has a
simple real zero near (2.7192, ω∞). With this step its status is *conditional*, on (H₀), (H_σ), (H_T) and (H_ω).

## 2. The hypotheses, with the numbers

The rules of (H_σ), (H_T) and (H_ω) are in the script's docstring. They were committed in 78d01761 (2026-11-28
16:36 UTC), 79 s before the real data went through the code. The K = 19 and K = 22 node data had been explored in
scratch before that, so the constants (μ_σ = 10, μ_T = 2, μ_W = 4, ρ_t = 10, h = 10⁻⁴) were chosen with the data in
view. None sits at the edge of passing: ρ_t ≥ 6 passes, and so do C × 32 and the radii × 128.

- **(H₀), the series is S₁.** At each node, S₁(·, ωᵢ)/S₁⁽¹⁾(ωᵢ) is analytic on a connected set containing 0 and
  |x − x_c| ≤ 0.05, with Taylor coefficients σ_m(ωᵢ) at 0. On the polydisc of (H_ω), G is the continuation in ω of
  e^{−κ̄x}S₁/S₁⁽¹⁾. The code works only with Σ σ_k xᵏ; (H₀) carries its result to S₁. P5_scope.md §1's (H_T) contains
  it ("S₁(·, ω) is entire of exponential type").

- **(H_σ), the coefficients.** At each node and for every m ≤ 22, |σ_m − s_m| ≤ rad_m. Here s_m is the file's 20-digit
  value and rad_m = 10 × (fit error + J spread) + the rounding of s_m.
  - The fit error comes from `sigma_err_fit.recompute`, with a1 taken from `scan39J1000` at the same w.
  - The J spread is |s(J 1250) − s(J 1500)|: `scan43J1500` for m ≤ 21, and `scan45J1500` at w = 1 for m = 22. At
    w = 0.99 and 1.01 there is no J 1500 file for m = 22, so its J spread is ω∞'s relative spread times |s₂₂|.
  - The rounding is (½ + 10⁻³) of a unit in the 20th significant digit of each of s_m's real and imaginary parts,
    summed (`half_units`). It bounds |s_m − the run's value|, so (H_σ) holds when the run's value is within
    10 × (fit error + J spread) of σ_m.
  - The bound is *proved* by hand from mpmath's source (P5_cert_review.md §4.1). The run reads its ball's midpoint at
    203 bits (`to_mp`, under 10⁻⁴⁰ of a unit), and `nstr(·, 20)` rounds a decimal it first floors at 23 digits and
    10 more bits (`to_str`, `to_digits_exp`). So |x − s| < (½ + 3×10⁻⁶) of a unit per part. The unit is read from the
    string's exponent, since `nstr` drops trailing zeros (σ₀ = 1 is written `1.0`); a string of more than 20 digits
    is refused. It assumes the files were written by mpmath 1.1.0–1.4.1: `to_str` is the same in 1.1.0–1.3.0, and
    1.4's stays within the bound. T0 tests it.
  - At m ≤ 7 the rounding is the larger term at every node. Without it, (H_σ) asked the strings to be exact well below
    their last digit at m = 1–6. The rounding is at most 5.5×10⁻²⁰ of |s_m|.
  - The largest radius is 1.4–1.7×10⁻¹¹ of |s_m|, at m = 22.
  - Source files: `scan45J1250`, at 0.99, 1.00 and 1.01. The held-out nodes 0.995 and 1.005 carry the rounding too.
    The five-node set's radii are never read: the K = 19 rule, T3, T4 and the printed quartic use its midpoints only.
- **(H_T), the type bound, at the three real nodes only.** For every k > 22, |g_k(tᵢ)| ≤ C r^k/Γ(k + b).
  - κ̄ is `best_kbar` at K = 22, rounded to 6 digits.
  - r = 0.8900 is the largest |κ − κ̄| over the ratio-law far ends and the m = 5 Prony points. The far end 1.4598 +
    1.1113i, of modulus 1.835, comes from the late window k = 12–21.
  - b = 4.790 is the smallest Re β of the fits.
  - C = 46.80 is 2 × 23.4, the maximum of |g_k| Γ(k + b)/r^k over k = 4–22 at the three nodes. That maximum falls at
    k = 4, w = 0.99.
  - At x_c the tail is 7.44×10⁻⁸ and its x-derivative 2.34×10⁻⁷.
- **(H_ω), analyticity in ω.** G is analytic on a neighbourhood of the polydisc |x − x_c| ≤ 0.05, |t| ≤ 10, and
  |G| ≤ M = 0.1070 there.
  - |t| ≤ 10 means |w − 1| ≤ 0.1. That is a sixth of the radius of analyticity 0.62 that `homega_interp.py` measured on
    the late σ_k.
  - M is 4 × 0.02651, the largest value of the three-node quadratic in t on the torus.
  - The five-node quartic reaches 0.02916 on the torus. It is printed and not used, so that 0.995 and 1.005 stay held
    out.

Budget at the centre:

| term | value | from |
|---|---|---|
| δ (H_σ) at the three nodes | 2.3–3.2×10⁻⁸ | the coefficient radii weighted by \|x^m E_{K−m}(κ̄x)\|; of which the strings' rounding is 2.4–2.5×10⁻¹⁵ (`delta_round` in the real JSON) |
| tail (H_T) | 7.44×10⁻⁸ | Σ_{k>22} C (r x)^k/Γ(k + b) |
| \|E\| at the centre (H_ω) | 9.9×10⁻¹¹ | the centre sits 7.5×10⁻⁷ from the node t = 0 |
| \|∂E/∂w\| (H_ω) | 1.32×10⁻² | the largest term in the Jacobian's width, against entries 0.087 and 0.129 |
| s_min of the Jacobian | 0.081 | as in `entire_cert_K22.log` |

Robustness at h = 10⁻⁴, tested in powers of 2. The test C1 still passes with C × 32, with M × 4, or with the (H_σ) radii
× 128.

Sensitivity, computed after the run and not pre-registered, with C or M recalibrated by its rule:
- (H_T): C1 passes for r ≤ 1.0 with b ≥ 4, for r = 0.95 with b ≥ 3, and for r = 0.89 with b ≥ 2.
  - It fails for r ≥ 1.1 at any b ≤ 4.79.
  - It fails for b = 1, the rᵏ/k! form, at any r.
  - The tail threshold lies between 3.1×10⁻⁶ (pass) and 4.5×10⁻⁶ (fail).
- (H_ω): C1 passes for ρ_t ≥ 6 and fails at ρ_t = 5. So the certificate needs analyticity, with M's rule, out to
  |w − 1| ≈ 0.06.

## 3. The checks

Each check can fail. Each has a mutation that was seen to make it fire, on the planted function and, except for Q1
and Q2, which run in the planted stage only, on the real data. T0 runs in the real stage only.

| check | what it tests | real data | its mutation |
|---|---|---|---|
| T0 | (H_σ)'s rounding term: 73 values known to 300 bits (the planted σ₀–σ₂₂ at the three nodes, two that are written with dropped zeros, and two just above half points, which `nstr` leaves more than half a unit away) are written as `amp_flint_par.py` writes `sigma_str`. Each real and imaginary part must lie within its term of its string, and at a radius of 10⁻²⁵\|v\| without the term some part must miss | real stage only: 146 of 146 parts inside, largest \|v − s\|/term 0.998; 145 of 146 miss without it: pass | `nohalf` (no rounding term anywhere in the run) fails T0, and reproduces the run as it was before the term, apart from the two new lines; `half` (exactly half a unit) fails T0 at the two values above half points |
| C1 | K(X) ⊂ int X at h = 10⁻⁴ | margins 6.8×10⁻⁵ and 8.1×10⁻⁵ of 10⁻⁴: pass | `box` (centre moved 3h in w), `tail` (C × 10⁵), `homega` (M × 10⁴), `coef` (rad₂₂ = \|σ₂₂\|): each fails C1 |
| T1 | (H_T) at K = 22 on the held-out g₂₃, g₂₄ at ω∞ (the K 49 files, J 1250 and J 1500) | 0.044–0.089 of the bound from the midpoints: pass. Under the (H_σ) radii, g₂₃ and g₂₄ are uncertain by 1.2 and 6.6 times the bound, so T1 is evidence at the J-spread level (J 1250 and J 1500 agree to 0.010 and 0.003 of the bound) | `holdT` (σ₂₃ × (1 + 10⁻⁶)) fails T1 |
| T1b | the same rule at K = 19, calibrated on the five nodes, on the held-out g₂₀–g₂₂ (three nodes) and g₂₃, g₂₄ (ω∞) | at most 0.106 of the bound: pass | `node10` (σ₁₀ at 1.01 × (1 + 10⁻⁷)) fails T1b |
| T2 | the held-out nodes 0.995 and 1.005: the interpolated enclosure of G(x, ±½) meets the direct one, G₁₉ ± (δ + the K = 19 tail), at 5 x-points each | pass (largest midpoint difference 1.05×10⁻⁶) | `node` (0.995 × 2) fails T2 |
| T3 | the computed miss of the three-node quadratic of G₁₉ at t = ±½, against the (H_ω) remainder bound there | 0.0165–0.0168 of the bound: pass | `holdout` (M/10⁴) fails T3 |
| T4 | the five-node quartic's \|a_j\| ρ_t^j/M, j = 1–4 (Cauchy's estimate; numerical evidence) | 0.145, 0.086, 0.022, 0.003: pass | fails under `holdout` and `node` |
| T5 | ρ_t ≤ R_min/3, with R_min from `logs/homega_interp.json` for k = 5–19 | 10 ≤ 20.52: pass | none of its own; it is a rule check |
| K49 | the K 49 files' σ₀–σ₂₂ equal the K 45 files' at the same J | 23 of 23 at each J: pass | none |
| Q1 | `hermite()`'s bounds on \|E\|, ∂E/∂t and ∂E/∂x against the exact remainder of e^{x−x_c}/(15 − t) through t = −1, 0, 1, at 24 points (the review's probe Q1) | planted stage only: \|true\|/bound at most 0.0799, 0.0799 and 0.00382: pass | `hermite` (the bounds / 30) fails Q1, and Q2 and T3 with it |
| Q2 | `Model` with P4's exact constants: the node enclosures of G and ∂G/∂x (18 values) and the box enclosures of G, ∂G/∂A and ∂G/∂w (27 values) contain the planted function's exact values (the review's probe Q2) | planted stage only: pass | `node11` (σ₁₁ at 0.99 × (1 + 10⁻⁹), outside the 10⁻¹¹ radii) fails Q2, and T1b with it |

**Planted stage.** S(x, t) = e^{k₁x} + c e^{k₂x}, with k₁(t) = 1.30 + 1.05i + 0.004t/(1 − t/40), which has a pole at
t = 40, and k₂(t) = 0.72 + 0.20i + 0.003t. The factor c(t) places the zero at x = 7.4 + (0.0004 − 0.077i)(t − t*),
which is real only at t* = 0.0003. So the true zero is (A, w) = (√7.4, 1.000003).
- The midpoints are off by 3×10⁻¹³ and the radii are 10⁻¹¹ relative.
- Every check passes, and the true zero lies in X and in K(X) (P1).
- The rule's (H_T) bound dominates the exact |g_k|, for k = 23–82 at the three nodes and k = 20–79 at the held-out
  nodes: the largest ratio is 0.0034 (P2).
- The rule's M = 121 exceeds an arb bound of |G| on the torus, 45.5 (P3).
- With the exact constants (C 79.7, r 0.683, b 1, M 45.5) the certificate also passes and contains the zero (P4). That
  run is a certificate of the planted zero with no hypotheses beyond the planted data's (H_σ), which holds by
  construction.
- The enclosures contain exact values (Q1, Q2). P1 and P4 test only that the zero lies in K(X), so they would pass a
  bound too small by less than the margin. Q1 and Q2 see an error only beyond the slack of what they test: Q1 fails
  once `hermite()`'s bounds are more than 1/0.0799 = 12.5 times too small, and Q2 once an input error moves G by more
  than the radius of its enclosure.
- All ten mutations fire.

## 4. Changes made during the work

The planted run changed two rules, before any real data were read:
- **Prony enters (H_T) only at m = 5.** A smaller m produced a spurious far exponent at −1.30 − 1.05i on the
  two-exponential plant. That pushed r to 2.69 and the tail beyond the budget.
- **M comes from the three-node quadratic only.** As first written, M also used the five-node quartic, so a corrupted
  held-out node inflated M and passed T2 and T3.

The planted run also changed the T2 mutation. As first written, it scaled σ₁₀ at 1.01 by 1 + 10⁻⁷. The (H_T) calibration
absorbed that change, and T1b and C1 caught it, not T2. It stays as `node10`, and T2's mutation scales the held-out node
0.995 by 2. T2 resolves a discrepancy only above the remainder bound at t = ±½, which is 5.21×10⁻⁵ here; T3 is the
sharp test.

After the real run:
- The K49 check compared the J 1500 file with the J 1250 file. That was a bug in the check, not in the data, and it now
  compares each J with its own K 45 file.
- The diagnostic lines and the sensitivity scan were added. Neither changes C1.

After the review (#1114, 2026-12-03), its findings 3, 6 and 7:
- The probes Q1 and Q2 of `entire_cert_omega_probe.py` are now checks of the planted stage, with the mutations
  `hermite` and `node11`. They give the probe's numbers. The probe keeps its measurements Q3 and Q4, and its stored
  log `logs/entire_cert_omega_probe.log` is the review's run, which still prints Q1 and Q2 (its Q3 and Q4 lines are
  what the probe prints now, except at k ≤ 11, where the probe reads the (H_σ) radii that now include the rounding;
  its summary lines are unchanged).
- ρ_x is the decimal 0.05 as a 300-bit ball, not the double 0.05 + 2.8×10⁻¹⁸, so the Cauchy circle of ∂E/∂x stays
  inside the polydisc of (H_ω).
- `tail()` caches its bound on the exact radius, C, r and b, not on 30 or 20 digits of them, so a larger radius can no
  longer reuse a smaller one's bound.
- The reruns of both stages and of every control reproduce the C1 margins and the K(X) endpoints to the printed digits.
  The real log is reproduced line for line, and the planted log apart from the new checks' lines. Under `node10` the
  planted stage now also fails Q2.

After the triage of 2026-12-18 (#687):
- The (H_σ) radii include the rounding of the 20-digit strings. At m ≤ 7 the rule's radius had been below it, so
  (H_σ) asked the strings to be exact well below their last digit at m = 1–6. T0 tests the term, with the mutations
  `nohalf` and `half`.
- The second implementation adds its own bound of the rounding, (½ + 2⁻¹⁸) of a unit per part combined in quadrature,
  with the check W1 and the mutation `round` (P5_cert_review.md §4.1). Its δ from the rounding is 0.78–0.81 of the
  first code's, from those two choices alone; its log's other lines are unchanged.
- `entire_cert_rig.py`'s fixed-w step reads the strings as balls of radius `sigma_err` with no rounding term, so its
  (H_σ) has the same gap. It is not fixed here.
- The real stage and its eight earlier mutations reproduce their log line for line, apart from two new lines each:
  the rounding's summary and T0. δ at x_c grows by 2.4–2.5×10⁻¹⁵ at the three nodes and 4.9–5.3×10⁻¹⁵ at the held-out
  nodes (`delta_round`). The Krawczyk margins of the JSON's scan shrink by 2.5–3.9×10⁻¹⁴ at h = 10⁻⁶ and 10⁻⁵ and
  in w at 10⁻⁴; the others are unchanged. No printed number changes, and no verdict.
- The planted stage has no strings and is unchanged.

`entire_cert_rig.py` changed too. Its tail remainder used the ratio rR/(N + 1 + b) where the next ratio is rR/(N + b),
so the remainder bound was not an upper bound. The dropped part is below 10⁻³⁰⁰. Fixed in 1dee2215; its planted log, the
four mutations and the K = 17 and K = 18 logs are reproduced unchanged (`I353-mac/entire_cert_rig_rerun_*.log`).

**A finding about the design.** A per-coefficient (H_ω) cannot close this certificate. At x_c, G_K weights each σ_m
by |σ_m x^m E_{K−m}(κ̄x)|, which reaches 2.43×10⁴ at m = 12 and 1.55×10⁵ summed over m. The true G = e^{−κ̄x}S₁ weights
them by 0.90 in total (both printed in the real log). An interpolation remainder bounded coefficient by coefficient
is multiplied by the first weights, about 10⁵ times more than by the second. The node data cannot bound the
coefficients' third or fifth ω-derivatives that tightly. Stating (H_ω) on G itself keeps the cancellation. The
ω-derivative of G's remainder, 1.3×10⁻², is then the only (H_ω) term that matters.

**Comparison with other numbers (not a check).** The h = 10⁻⁵ enclosure contains the finite-D states' A∞ = 2.71920535
and the [12/12] Padé value 2.71920536 (notes/EEG_PROFILE.md §3.5.3). Its upper end, 2.71920926, lies below the upper
end of #1003's spread of x₀ estimators, 2.71921287 from the odd [11/12]. That spread is a range over estimator
choices, not an enclosure. Under the hypotheses, the certificate places the real zero below the [11/12] value. In w, the
real zero is within 2.4×10⁻⁶ of ω∞, conditionally.

## 5. What remains open

1. **(H_T) is calibrated, not proved** (#363). The rule's far end comes from the late ratio-law window, with
   |κ| = 1.835, beyond D_entire.md's κ⋆ (1.675). That matches §7.4's evidence that the far end moves outward. If the
   singular support reaches |t − κ̄| > 1.0 with weight comparable to the main arc, the single bound C rᵏ/Γ(k + b) fails
   at large k.
   - The certificate needs (H_T) only through two sums on the box, |x| ≤ 7.395, at the three nodes:
     |Σ_{k>22} g_k x^k| and |Σ_{k>22} k g_k x^{k−1}|.
   - These may be 32 times the rule's values, 2.4×10⁻⁶ and 7.5×10⁻⁶. A weaker hypothesis of that form would suffice.
   - σ₂₃ and σ₂₄ (T1) are the only orders tested that the K = 22 rule did not see, and T1 tests them at the J-spread
     level only (section 3).
2. **(H_ω) is evidence.**
   - The radius 0.62 comes from |a₃/a₄| of five-node interpolants of the coefficients.
   - The bound M comes from a quadratic's values on |t| = 10, with a factor 4. T3 says the data's third-derivative scale
     is about 60 times below what M allows, and C1 tolerates M × 4. So M is consistent with the data from M/60 to 4M.
   - Nothing bounds G at complex ω. A proof would need σ_k(ω), or S₁ itself, enclosed on a complex ω-disc of radius
     ≥ 0.06 ω∞. One route is the amplitude recursion run at complex ω in ball arithmetic. Another is ∂ω-jets of the
     recursion (P5_scope.md §4.2).
3. **(H_σ) is the fitted coefficients** (#362). Only σ₁ is enclosed rigorously (D_entire.md §6), and C1 tolerates radii
   128 times the rule's.
   - (H_σ) has no precision term: it covers the rounding of the stored strings (§2), not the run's own precision. At
     ω∞ and J 1250, going from 960 to 1280 bits moves σ₁₉ by 1.53 times the rule's radius and σ₁₆ by 0.050
     (P5_cert_review.md, probe Q3). Nothing compares 1280 bits with a higher precision.
   - At w = 0.99, k = 15 and w = 1.00, k = 16, the J 1250 → 1500 change exceeds the J 1000 → 1250 change, so there the
     J spread measures fit noise. Over k = 5–19 it is at most 0.050 of the radius, and the fit step sets the radii.
4. **The box.** The mean-value form certifies h = 10⁻⁵ and 10⁻⁴. It fails at 10⁻⁶, where |G(y)|'s radius 1.05×10⁻⁷ over
   s_min exceeds h. It fails at h ≥ 10⁻³, where the Jacobian varies too much across the box. Uniqueness in a larger
   region would need a second-order form or subdivision.

## 6. Proposed text (not applied; the README and the papers are the author's)

For notes/PROOF_QUEUE.md, row P5, after "the step across ω (H_ω) is next":

> the (A, ω) step is done (2026-11-28, #353, `solver/proof/entire_cert_omega.py`,
> [proof/P5_cert.md](../proof/P5_cert.md)): given (H₀), (H_σ), (H_T) at the three nodes (C 46.8, r 0.890, b 4.79, κ̄
> 1.05123 + 0.320662i) and (H_ω) (G analytic on |ω/ω∞ − 1| ≤ 0.1 with |G| ≤ 0.107), S₁ has exactly one zero, simple, in
> |A − 2.719205325| ≤ 10⁻⁴, |ω/ω∞ − 0.99999999| ≤ 10⁻⁴, inside A ∈ [2.719201396, 2.719209255], ω/ω∞ ∈ [0.9999976,
> 1.0000024]; held-out σ₂₃, σ₂₄ at 0.04–0.09 of the type bound (evidence at the J-spread level), held-out nodes 0.995,
> 1.005 at 0.017 of the (H_ω) remainder; planted test and ten mutations; reviewed with a second implementation
> ([proof/P5_cert_review.md](../proof/P5_cert_review.md))

For the README's layer A paragraph, if the author wants one sentence:

> Along the entire-function route, the zero of the untruncated multiplier is certified in a box of half-width 10⁻⁴ in
> (A, ω/ω∞), conditional on the fitted coefficients, a calibrated type bound and an analyticity bound in ω
> ([proof/P5_cert.md](proof/P5_cert.md)).

A log cited here as `logs/<name>.log` that is not in `solver/proof/logs/` is in the raw-data repository
(choptuik-large-d-raw) as `I1318-moved/solver/proof/logs/<name>.log`.
