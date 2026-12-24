# P6 route 3: are Lemma W's O(1/j) cancellations identities in ν?

Stage 3 of [P6_scope.md](P6_scope.md) §4, issue #982. Lemma W ([proof/B_tail_M7.md](../proof/B_tail_M7.md) §8.2) says
the weight e^{πνω/2} cancels exactly in each tuning step. The Darboux sums that define the normalised multiplier
converge only after two exact cancellations of their O(1/j) parts, which [proof/D_entire.md](../proof/D_entire.md) §6.2
shows for harmonic 1 at order 3. Route 3 of P6_scope.md §3 needs them for every ν. This note tests that with sympy. The
script is `solver/proof/route3_cancel.py`. Written 2026-11-19 by Claude (Anthropic) under Nathan Moinvaziri's direction;
not reviewed. Status words as in AGENTS.md.

## Result

- **The O(1/j) cancellations hold identically in ν, in the one-step model of §1** (*checked symbolically*, and proved
  in Lean for any inputs, proof/FORMAL.md row 19). Every family's O(1/j) coefficient vanishes for symbolic ν, ω and
  input amplitudes. Both mutations, one per cancellation, make it fail (§2).
- **The model reproduces the known case exactly.** At harmonic 1 it equals `exact_sigma._sym_tail` term for term, and
  its j⁻² limits are D_entire.md §6.2's i(7 − ω² − 2iω)/8 and i(7 − ω² + 5iω)/16.
- **The j⁻² remainder is not uniform in ν.** Its coefficients grow like ν in the families ν and ν ± 2 and like ν² in the
  families ±1 (§3). So the cancellations remove the O(1/j) obstruction for every ν, but a remainder bound C/j² with C
  independent of ν does not follow from them.
- **Numerical spot checks at ν = 3, 5, 7 agree** (§4). An exact recursion that does not use the sympy expressions has no
  O(1/j) part, and the sympy decomposition matches it to O(j⁻³). The controls fire as set in 47 of 48 runs. In one,
  `near2` at ν = 5 and small ω, interference between families hides a missing j⁻² term from the growth test, so
  `--matrix` exits 1. The cause is shown and the bar is unchanged.
- **The j⁻² remainder grows polynomially** (§9, #986). It grows exactly like ν and ν² (*checked symbolically*), and the
  fitted j⁻³ coefficient grows like about ν² over ν = 9 to 21 (numerical evidence). e^{−0.736ν} absorbs both with a
  constant of at most 2.55, and the families ±1 are suppressed by |ρ^{±1}| ≈ 10^{−2.5(ν−1)}.
- **Decision** (P6_scope.md §4, stage 3). The identities hold, so route 3 does not stop here. Its next gate is the
  remainder bound, which now has a concrete form to test: a j⁻² coefficient of order ν, and a range j ≲ ν² where the
  1/j expansion does not apply (§5, §6).

## 1. The model

The increment of the normalised multiplier sequence of harmonic ν at order 3 is (D_entire.md §6.1, in amp_flint's
scaled variables)

```math
\frac{\Delta R_j}{K_\nu} = -\frac{b_j}{T^\nu_{j+1}} + \sum_\lambda E[\nu-\lambda]\,d_0^\lambda\big(\rho^\lambda_{j+1}-\rho^\lambda_j\big) + h_2\,d_0^\nu\Big(\frac{1}{\alpha_\nu+j}+\frac{1}{\beta_\nu+j}\Big), \qquad \rho^\lambda_j = \frac{T^\lambda_j}{T^\nu_j} .
```

Here b_j = c_j S^s_j + S^d_{j+1} is the order-3 forcing, a sum of convolutions of the order-2 lapse g with the order-1
sequences. The de-mixing constant is E[h] = −F²_h/(ihω) for h ≠ 0, with F²_h summed over ordered label pairs λ₁ + λ₂ = h
and F_λ = d₀^λ/2. The normalisation constant is h₂ = F²₀/2. Every order-1 input of label λ is its exact Kummer sequence
d₀^λ T^λ_l with T^λ_l = (α_λ)_l (β_λ)_l / l!.

`tail()` splits ΔR_j/K_ν into families, Σ_λ C_λ(j) ρ^λ_j + O(j⁻³), with C_λ rational in j. It keeps the terms of
`_sym_tail`: the near end i = 1, 2 of both convolutions, the far end i = j + 1 at l = 0 and l = j, the de-mixing and the
ψ normalisation. Three cases are run.

| case | inputs (label, d₀) | target | what it is |
|---|---|---|---|
| h1 | (+1, −i), (−1, +i) | 1 | D_entire.md §6.1–6.2's case, to be reproduced |
| h3 | the same | 3 | harmonic 3 at order 3, its first tuned order, exactly |
| ν | (+1, b₊), (−1, b₋), and (ν − 2, p₋), (ν, p₀), (ν + 2, p₊), the terms linear in the p's | ν, symbolic | one A² step: a linear harmonic of label ν − 2, ν or ν + 2 acting on harmonic ν through the A sin θ background |

The ν case is not literally "the first tuned order of harmonic ν". For ν ≥ 5 that order is forced by the tuned
top-degree sequences of every lower harmonic, so it has no fixed symbolic form. The ν case keeps the Kummer part of each
input, which is the 2f T part of Lemma L's top-degree harmonic (B_tail_M7.md §6). §5 lists what that leaves out.

## 2. The cancellations

`python3 route3_cancel.py`, from `solver/proof/` (venv-314: python-flint 0.9.0, FLINT 3.6.0, sympy 1.14.0; about 3 s):

| case | family | pair that cancels | lim j C_λ(j) | under `--mutate=demix` (E × 3/2) | under `--mutate=psi` (h₂ × 3/2) |
|---|---|---|---|---|---|
| h1 | +1 | near-end terms of lapse harmonic 0, against ψ | 0 | 0 | nonzero |
| h1 | −1 | near-end terms of lapse harmonic 2, against de-mixing | 0 | nonzero | 0 |
| h3 | +1 | near-end terms of lapse harmonic 2, against de-mixing | 0 | nonzero | 0 |
| ν | ν | lapse harmonic 0 (background), against ψ | 0 | 0 | nonzero |
| ν | ν − 2, ν + 2 | lapse harmonic ±2 (background), against de-mixing | 0 | nonzero | 0 |
| ν | +1, −1 | lapse harmonic ν ∓ 1 (background × perturbation), against de-mixing | 0 | nonzero | 0 |

Each zero is an exact sympy result for symbolic ν, ω, b₊, b₋, p₋, p₀ and p₊. The script exits 0, and it exits 1 under
each mutation. Under `--mutate=demix` the coefficients become −i/8 (h1, family −1), i/8 (h3), b₊²p₋/8 (family ν − 2),
b₋²p₊/8 (family ν + 2), b₊(b₋p₀ + b₊p₋)/4 (family +1) and b₋(b₋p₊ + b₊p₀)/4 (family −1). Under `--mutate=psi` they
become −i/4 (h1, family +1) and b₊b₋p₀/4 (family ν). None of them depends on ν or ω. The mutation factor is 3/2 so that
the numeric test of §4 can resolve it. The symbolic test detects any factor other than 1. A series engine (truncated
Laurent series in 1/j, term by term) computes the ν case, and the script checks it against the exact rational functions
on h1 and h3.

The mechanism, as a reading that the symbolic result is consistent with: at m = 1 the order-2 lapse of harmonic h is
g₁[h] = F²_h/2 = (ihω/2) P_h, where P_h is the order-2 harmonic of Π. The near-end i = 1 terms give −2 g₁[h] d₀^λ ρ/j at
leading order, and the de-mixing gives E[h] d₀^λ(ρ_{j+1} − ρ_j) ≈ −P_h(−ihω/j) d₀^λ ρ, the same with the other sign. For
h = 0 the partner is ψ, with h₂ = F²₀/2 = g₁[0]. Neither pairing involves ν beyond h = ν − λ, which cancels. That is
also why the mutated coefficients above are free of ν and ω.

## 3. The j⁻² remainder

`python3 route3_cancel.py --c2` prints lim j² C_λ(j) for the ν case at the A sin θ background (b₊ = −i, b₋ = i), and its
leading behaviour as ν → ∞ per perturbation amplitude:

| family | amplitude | lim j² C_λ, as ν → ∞ |
|---|---|---|
| ν | p₀ | ν · iω/4 |
| ν − 2 | p₋ | ν · (−iω/8) |
| ν + 2 | p₊ | ν · (−iω/8) |
| +1 | p₋, p₀ | ν² · (∓ω²/16) |
| −1 | p₀, p₊ | ν² · (±ω²/16) |

So the coefficient of j⁻² grows like ν, or ν² in the families ±1. What that means for a bound depends on |ρ^λ_j|, which
multiplies each family.

- For |λ| < |ν|, |ρ^λ_j| is below 1 and decreasing in j, since each step ratio has
  |a^λ_m/a^ν_m|² = ((m + ½)² + λ²ω²/4)((m + 1)² + λ²ω²/4) / (((m + ½)² + ν²ω²/4)((m + 1)² + ν²ω²/4)) < 1
  (*proved*, elementary). This covers the families ν − 2 and ±1, so the ν² of the families ±1 comes with a small factor
  once j is past the first few steps.
- For the family ν, ρ = 1, and the coefficient iνω/4 · p₀ stands as it is.
- For |λ| > |ν| the ratio is above 1 and increasing, toward |K_{ν+2}/K_ν| ≍ e^{πω}. This is the untuned label ν + 2
  acting on ν. In the tuned problem the new harmonic's own family is tuned away (Ŝ_{ν+2} = 0), which this model does not
  include.

Against the cancelled O(1/j) pieces, whose size does not grow with ν, the j⁻² terms are larger by a factor of order ν/j
or ν²/j. So the large-j form needs j ≫ ν in the families ν and ν ± 2, and j ≫ ν² in the families ±1. That is a reading
of the coefficients above, not a bound.

## 4. Numerical spot checks

**Planted truth for the recursion.** `python3 route3_cancel.py --selfcheck` runs the numeric recursion `order3()` on the
background alone at harmonic 1. It matches `exact_sigma.sequences`, an earlier implementation of the same recursion, to
3.7×10⁻⁷⁰ relative for j ≤ 200 (bar 10⁻⁶⁰). Under `--mutate=selfcheck` (the sign of d₀ on label −1) the difference is
2.0 and the script exits 1.

**The ν case at ν = 3, 5, 7.** `python3 route3_cancel.py --matrix` (J = 800) computes ΔR_j/K_ν from the exact recursion,
without `tail()`, and divides it by Σ_λ |ρ^λ_j|. It then compares the maxima over j ∈ [J/8, J/4] and [J/2, J], four
times apart:

- the O(1/j) test: the ratio of the maxima of j|ΔR_j/K| must be below 0.5 (about 0.25 if no O(1/j) part is left, about
  1 if one is);
- the remainder test: the ratio of the maxima of j³|ΔR_j/K − Σ C_λ ρ^λ_j|, with `tail()`'s C_λ, must be below 2 (about 4
  if a j⁻² term is missing).

Each family is visible only where it is not dominated by the others, because the |ρ^λ| differ by up to e^{πω}. So the
matrix runs one perturbation at a time at the physical ω (wf = 1), and all three at wf = 0.05, where every |ρ| is of
order 1. The pass and fail pattern of each mutation was written in `matrix()` before the runs.

Ratios from `--matrix` (J = 800, 105 s on one process at nice 10). The O(1/j) test passes below 0.5 and the remainder
test below 2:

| ν | wf | perturbation | none: 1/j, remainder | demix: 1/j | psi: 1/j | near2: remainder | pattern as set |
|---|---|---|---|---|---|---|---|
| 3 | 1 | ν − 2 | 0.247, 0.966 | 0.980 | 0.247 | 3.988 | yes |
| 3 | 1 | ν | 0.264, 1.009 | 0.264 | 0.969 | 3.981 | yes |
| 3 | 1 | ν + 2 | 0.264, 1.063 | 0.932 | 0.264 | 4.006 | yes |
| 3 | 0.05 | all three | 0.267, 1.031 | 0.879 | 1.065 | 3.786 | yes |
| 5 | 1 | ν − 2 | 0.275, 0.931 | 0.984 | 0.275 | 3.993 | yes |
| 5 | 1 | ν | 0.267, 1.011 | 0.267 | 0.956 | 3.992 | yes |
| 5 | 1 | ν + 2 | 0.267, 1.099 | 0.908 | 0.267 | 4.023 | yes |
| 5 | 0.05 | all three | 0.121, 0.547 | 1.088 | 1.040 | 1.280 | **no**: near2 passes |
| 7 | 1 | ν − 2 | 0.273, 0.909 | 0.980 | 0.273 | 4.004 | yes |
| 7 | 1 | ν | 0.269, 1.015 | 0.269 | 0.938 | 4.008 | yes |
| 7 | 1 | ν + 2 | 0.270, 1.138 | 0.883 | 0.270 | 4.045 | yes |
| 7 | 0.05 | all three | 0.364, 1.576 | 1.235 | 1.030 | 8.465 | yes |

The unmutated model passes both tests in all twelve runs, so it has no O(1/j) part at ν = 3, 5 and 7, and `tail()`'s
C_λ match the exact recursion through O(j⁻²). The de-mixing and ψ mutations fire in every run where their family is
visible, and stay silent where it is not, as set.

**One control did not fire.** At ν = 5, wf = 0.05, with all three perturbations, `near2` passes the remainder test
(ratio 1.280 against the bar 2), so `--matrix` exits 1. The missing j⁻² term is there. The remainder's maxima rise from
0.65 and 0.36 to 26 and 34, as in the other runs. But the growth ratio stays low. With one perturbation at a time at the
same ν and wf, `near2` gives 2.52, 3.25 and 3.04 and fires (`--numeric 5 800 --wf=0.05 --pert=m|0|p --mutate=near2`).
The cause is interference. At small ω the five family terms rotate slowly, and their sum's maximum over a window does
not grow like j. The bar was not changed. A test that fits each family's j⁻² coefficient against the known ρ^λ_j would
not have this blind spot, but it was not written.

## 5. What this does not cover

1. **Tuned inputs.** For ν ≥ 5 the inputs at harmonic ν's first tuned order are tuned sequences. Their own family is
   removed (Ŝ = 0), so their late orders follow other families. For an input of θ-label λ whose late orders
   follow a family κ ≠ λ, the one-step pairing of §2 leaves a term proportional to κ − λ. The terms outside the one-step
   class cancel it exactly at the first tuned order (§10.9, *conditional*). The increments at orders 5 to 9 fall like
   log^k j/j² (D_entire.md §6.6, numerical).
2. **Orders beyond one A² step.** Only order 3 is built.
3. **The early range of j.** The 1/j expansion says nothing for j ≲ ν, or j ≲ ν² in the families ±1 (§3). That range is
   where Lemma W's term-by-term majorant Σ |b_i|/(½)_{i+1} and the ν-monotonicity of |T^{(ν)}_i| would be used.
4. **Independence.** `tail()` and `order3()` share only the model's definition (the channels, E and h₂, taken from
   amp_flint's `pass_even`, `pass_odd`, `theta_series` and `S_at`). Both were written by the same author in one session.
   `order3()` is checked against `exact_sigma.sequences`, which a different session wrote. No other agent has reviewed
   either.

## 6. Next step for route 3

*Done in §9 (#986): the growth is measured and polynomial. The text below is the plan as it stood.*

The remainder bound. The cheapest first step is to measure, with `--numeric`, how j³|ΔR_j/K − Σ C_λ ρ^λ_j| / Σ|ρ| grows
with ν at ν = 3 to 21. That takes minutes per ν at J = 800 on one process, and it gives the exponent a bound must carry.
After that comes the log-convexity bound of D_entire.md §6.3 (`remainder_sup`) written with ν symbolic. The decision it
informs is whether the formal (★) of route 3 can hold with a remainder C ν^p / j³ for j ≥ j₀(ν), and what j₀(ν) is. A
proof of (★) at A* still needs each increment's whole series (B_tail_M7.md §8.3), which this route does not supply.

## 7. Proposed text (for the coordinator)

**notes/P6_scope.md** §4, stage 3 row, decision cell, append: "Done (#982, [P6_route3.md](P6_route3.md)): the O(1/j)
cancellations are identities in ν in the one-A²-step model (*checked symbolically*), and the j⁻² remainder grows like ν
and ν². Next: the remainder bound."

**proof/B_tail_M7.md** §8.2, after "…it was not completed here.", add: "In a one-A²-step model, with Kummer inputs of
labels ν − 2, ν and ν + 2 on the A sin θ background, the O(1/j) cancellations hold identically in ν (*checked
symbolically*, [notes/P6_route3.md](../notes/P6_route3.md)). The j⁻² remainder grows like ν and ν², so the
ν-uniform bound is still open."

## 8. Reproduce

From `solver/proof/` with venv-314 (`/Users/nathan/venv-314/bin/python` on the Mac):

```
python3 route3_cancel.py                       # the cancellations, h1 against _sym_tail; PASS, exit 0 (~3 s)
python3 route3_cancel.py --mutate=demix        # FAIL, exit 1
python3 route3_cancel.py --mutate=psi          # FAIL, exit 1
python3 route3_cancel.py --c2                  # the j^-2 coefficients of the nu case and their growth in nu (~5 s)
python3 route3_cancel.py --selfcheck           # order3 against exact_sigma.sequences, 3.7e-70; PASS
python3 route3_cancel.py --selfcheck --mutate=selfcheck   # FAIL, exit 1
python3 route3_cancel.py --matrix              # nu = 3, 5, 7, every mode and mutation (~2 min); exits 1 today, on the
                                               # one near2 row of section 4
python3 route3_cancel.py --numeric 5 800 --wf=0.05 --pert=0 --mutate=near2   # that row with one perturbation: FAIL
```

## 9. How the j⁻² remainder grows with ν (#986)

Script `solver/proof/route3_growth.py`, on `route3_cancel.py`'s `tail()` and its numeric increment. That increment now
sits in `dr_builder()` with a degree argument, and `route3_cancel.py`'s checks give the same numbers as before.

**Verdict.** The growth is polynomial, and the decay that (★) allows absorbs it.

- lim j² C_λ is a polynomial in ν, of degree 1 in the families ν and ν ± 2 and of degree 2 in the families ±1
  (*checked symbolically*, §9.1).
- The fitted j⁻² coefficient of the exact recursion equals it at ν = 3 to 21 in all 30 runs. The fitted j⁻³ coefficient
  grows like ν to a power between 1.6 and 2.4 over ν = 9 to 21 (numerical evidence, §9.2).
- Against (★): sup over odd ν ≥ 3 of |c₂(ν)| e^{−0.736ν} is at most 2.55 per unit amplitude in every family, reached at
  ν = 3 or 5. So the polynomial growth costs a constant, not a rate (§9.3).
- Weighted by |ρ^λ_j| at the physical ω, the family ν + 2 dominates by about 10⁵, then the family ν. The ±1 families'
  ν² comes with |ρ^{±1}_j| ≈ 10^{−2.5(ν−1)} (§9.4).
- Within the Darboux sums' range the remainder exceeds its family's cancelled 1/j piece only in the families ±1:
  - at j = 600, for ν ≥ 17 to 21;
  - at j = 1600, for ν ≥ 29 to 33.

  In the families ν and ν ± 2 that happens only from ν ≈ 311 at j = 600 and ν ≈ 835 at j = 1600 (§9.4).

### 9.1 The exact coefficients

`python3 route3_growth.py --sym` (from `solver/proof/`, about 3 s). The background is b₊ = −i, b₋ = i, and every value
is per unit perturbation amplitude:

| family | perturbation | lim j² C_λ, exact | degree in ν | cancelling piece, coefficient of 1/j |
|---|---|---|---|---|
| ν | p₀ | (2iνω + ω² − 7)/8 | 1 | 1/2 (ψ) |
| ν − 2 | p₋ | −(2iνω + ω² − 7iω − 7)/16 | 1 | −1/4 (de-mixing) |
| ν + 2 | p₊ | −(2iνω + ω² + 7iω − 7)/16 | 1 | −1/4 (de-mixing) |
| +1 | p₋ | −(ν²ω² − 4νω² − 3iνω + 5ω² + 7iω − 14)/16 | 2 | −1/2 (de-mixing) |
| +1 | p₀ | (ν²ω² − 3iνω + ω² + 7iω − 14)/16 | 2 | 1/2 (de-mixing) |
| −1 | p₀ | (ν²ω² − 3iνω + ω² − 7iω − 14)/16 | 2 | 1/2 (de-mixing) |
| −1 | p₊ | −(ν²ω² + 4νω² − 3iνω + 5ω² − 7iω − 14)/16 | 2 | −1/2 (de-mixing) |

The cancelling pieces do not depend on ν. Each is computed as twice the O(1/j) coefficient under the 3/2 mutation of its
term. At ν = 1 the families ν and ν − 2 give exactly D_entire.md §6.2's j²F and j²G, with p₀ = −i and p₋ = i (sympy).
The planted fit of §9.2 recovers those two values numerically.

### 9.2 The fit on the exact recursion

`python3 route3_growth.py --all` (about 5 min on one process at nice 10). The exact recursion runs at J = 1600 in
512-bit balls, one perturbation at a time at the physical ω. A least-squares fit of j² ΔR_j/K_ν against Σ_λ ρ^λ_j Σ_k
a_{λ,k} j^{−k} on 128 points of [J/4, J] follows, with the exact ρ^λ_j. The fitted families are those whose
|ρ| is within 10⁻¹² of the largest. a_{λ,0} is the measured c₂ and a_{λ,1} the measured c₃. The error estimate is the
spread over K = 6, 8, 10 terms and the ranges [J/4, J] and [J/2, J]. The pass rule, fixed before the runs, is
|a₀ − c₂| ≤ 10 × spread, with the spread at most 10⁻³ |c₂|.

- **Planted truth.** The same fit on the harmonic-1 background (ν = 1, no perturbation) recovers j²F and j²G to
  2.5×10⁻¹⁶ and 3.0×10⁻¹⁶, with spreads 1.4×10⁻¹² and 1.7×10⁻¹² (`--planted`). With h₂ × 3/2 in the recursion it fails
  by 2.3×10³ (`--planted --mutate=psi`).
- **ν = 3 to 21.** Every run passes:

| ν | max \|fit − symbolic\| | max spread | \|c₃\|, ν − 2 | \|c₃\|, ν | \|c₃\|, ν + 2 | pass |
|---|---|---|---|---|---|---|
| 3 | 3.5e-13 | 6.4e-10 | 18.6 | 48.47 | 63.93 | yes |
| 5 | 2.6e-12 | 9.1e-8 | 18.09 | 108.8 | 113.8 | yes |
| 7 | 3.1e-11 | 1.1e-7 | 41.25 | 197.2 | 178.0 | yes |
| 9 | 1.4e-10 | 6.9e-8 | 79.01 | 314.4 | 256.8 | yes |
| 11 | 4.9e-10 | 1.9e-7 | 131.6 | 460.6 | 350.1 | yes |
| 13 | 1.5e-9 | 4.4e-7 | 198.9 | 636.0 | 457.9 | yes |
| 15 | 3.9e-9 | 9.4e-7 | 280.9 | 840.6 | 580.4 | yes |
| 17 | 9.3e-9 | 1.9e-6 | 377.5 | 1074.0 | 717.4 | yes |
| 19 | 2.0e-8 | 3.5e-6 | 488.8 | 1337.0 | 869.0 | yes |
| 21 | 4.2e-8 | 6.1e-6 | 614.7 | 1630.0 | 1035.0 | yes |

  At ν = 3 the label ν − 2 is the background's +1, so that column is the merged family, and its symbolic value is the
  sum of both rows of §9.1.
- **The growth of c₃.** Least-squares slopes of log|c| against log ν over ν = 9 to 21:

  | family | slope of c₂ (symbolic) | slope of c₃ (fit) |
  |---|---|---|
  | ν − 2 | 1.34 | 2.42 |
  | ν | 0.99 | 1.94 |
  | ν + 2 | 0.79 | 1.65 |

  The c₂ slopes are not yet the asymptotic 1 because of the constant terms. The c₃ slopes are near 2. So, as a reading
  of numerical evidence, c₃/c₂ grows like ν, and the 1/j expansion in these families is in powers of about ν/j.
- **The families ±1.** These are invisible at the physical ω, so they were checked at wf = 0.05, where every |ρ| is of
  order 1 (`--fit NU --wf=0.05 --others` at ν = 3, 9, 15, 21). All 27 fits that resolve their family, 12 dominant and 15
  others, agree with §9.1 to at most 5.7×10⁻¹³, and the ±1 families are among them.
- **Controls.** `--fit 3 --mutate=demix` fails all three families. At ν = 21, `--pert=0 --mutate=psi` and
  `--pert=p --mutate=demix` fail by 1.2×10³ and 9.6×10².

### 9.3 Against the decay (★) allows

(★) lets the coupling of the pair ν grow like e^{σν} with σ ≤ 0.736 (B_tail_M7.md §8.4). A polynomial fits under any
σ > 0. The constant it costs at σ = 0.736 is sup over odd ν ≥ 3 of |c₂(ν)| e^{−0.736ν}, which `--sym` evaluates from the
exact polynomials at the physical ω:

| family, perturbation | ν, p₀ | ν − 2, p₋ | ν + 2, p₊ | +1, p₋ | +1, p₀ | −1, p₀ | −1, p₊ |
|---|---|---|---|---|---|---|---|
| sup \|c₂\| e^{−0.736ν} | 0.332 | 0.0585 | 0.345 | 0.214 | 0.909 | 1.00 | 2.55 |
| at ν | 3 | 3 | 3 | 5 | 3 | 3 | 3 |

So the j⁻² remainder adds at most a constant of order 1 to (★)'s Λ, not a rate. The fitted c₃ grows polynomially as
well, over the range measured. This verdict covers the coefficients, not the full remainder at j ≲ ν (§9.5).

### 9.4 Which families dominate, and where the remainder overtakes the leading term

**By weight.** Each family enters ΔR_j/K_ν multiplied by ρ^λ_j = T^λ_j/T^ν_j. Its exact log10 |ρ^λ_j| at the physical ω,
from log-gamma (`--sym`), is:

| family | j = 600, ν = 3 | ν = 11 | ν = 21 | j = 1600, ν = 3 | ν = 11 | ν = 21 |
|---|---|---|---|---|---|---|
| ν − 2 | −4.96 | −5.07 | −4.98 | −4.97 | −5.13 | −5.11 |
| ν + 2 | 5.06 | 5.05 | 4.96 | 5.09 | 5.13 | 5.11 |
| +1, −1 | −4.96 | −25.2 | −50.3 | −4.97 | −25.4 | −51.1 |

The weights go as follows:

- The family ν + 2 carries the raw weight of one pair, about e^{πω} ≈ 10⁵. It is the untuned label ν + 2 acting on ν, so
  in the tuned problem, where Ŝ_{ν+2} = 0 removes that label's own family, it would not appear in this form.
- The family ν carries |ρ| = 1, with a coefficient of order ν.
- The family ν − 2 carries about 10⁻⁵.
- The families ±1 carry about 10^{−2.5(ν−1)}, which outweighs their ν² by far.

**Where the remainder overtakes the cancelled term.** For j < j* = |c₂|/|piece| the j⁻² term is larger than either of
the two 1/j terms it is left over from, so the large-j form is not yet reliable there. Measured against the Darboux
sums' j, J = 600 in `exact_sigma.py` and J = 1600 in D_entire.md §6, `--sym` gives the first odd ν at which j* exceeds
J:

| family, perturbation | ν, p₀ | ν − 2, p₋ | ν + 2, p₊ | +1, p₋ | +1, p₀ | −1, p₀ | −1, p₊ |
|---|---|---|---|---|---|---|---|
| j* > 600 from ν = | 315 | 319 | 311 | 21 | 19 | 19 | 17 |
| j* > 1600 from ν = | 839 | 841 | 835 | 33 | 31 | 31 | 29 |

At ν = 21, j* is 33 to 47 in the families ν and ν ± 2 and 660 to 967 in the families ±1. So in the range route 3 cares
about (ν up to a few tens), only the families ±1 have a remainder larger than the leading term at the sums' j. Their
weight |ρ^{±1}| ≤ 10^{−20} from ν = 9 on makes that harmless at the physical ω.

### 9.5 What this does not settle

1. **The full remainder at small j.** c₂ is exact and c₃ is measured. The 1/j expansion itself needs j ≫ ν in the
   families ν and ν ± 2 and j ≫ ν² in the families ±1, so the range j ≲ j* is not covered by these coefficients. That
   is where Lemma W's term-by-term majorant would be needed (§5 item 3).
2. **Tuned inputs** (§5 item 1). The dominant family here, ν + 2, is an artefact of an untuned input label.
3. **The remainder bound itself.** These are coefficients and fits, numerical evidence for the growth, not a bound.

**Next step for route 3.** The remainder bound in the form these numbers suggest is C ν^p / j² for j ≥ j₀(ν) ∝ ν, with
p = 1 in the families ν and ν ± 2. The families ±1 can be bounded separately through their weight |ρ^{±1}|, which
decays like 10^{−2.5ν}. The log-convexity bound of D_entire.md §6.3 written with ν symbolic would be its first form. A
proof of (★) at A* still needs each increment's whole series (B_tail_M7.md §8.3).

### 9.6 Reproduce

From `solver/proof/` with venv-314:

```
python3 route3_growth.py --sym                              # 9.1, 9.3, 9.4 (~3 s)
python3 route3_growth.py --planted                          # PASS; --mutate=psi: FAIL, exit 1
python3 route3_growth.py --all                              # 9.2: planted, then nu = 3..21 (~5 min); PASS
python3 route3_growth.py --fit 3 --mutate=demix             # FAIL, exit 1
python3 route3_growth.py --fit 21 --pert=0 --mutate=psi     # FAIL, exit 1
python3 route3_growth.py --fit 21 --wf=0.05 --others        # the families +-1 at small w; PASS
```

## 10. A remainder bound C ν/j² for j ≥ 2ν (#990)

Script `solver/proof/route3_bound.py`, on `route3_cancel.py`'s `tail()` and `dr_builder()`. The object is §1's
one-step model with one perturbation of label μ ∈ {ν − 2, ν, ν + 2} and amplitude p on the A sin θ background. Its
increment splits exactly as

```math
\frac{\Delta R_j}{K_\nu} = \sum_\lambda C_\lambda(j)\,\rho^\lambda_j + r_j ,
```

with C_λ the exact near-end, far-end, de-mixing and ψ terms of `tail()`, where the cancellations live, and r_j the
interior convolution terms: Ss and Sd at 3 ≤ i ≤ j, and g_{j+1}'s inner terms 1 ≤ l ≤ j − 1.
The split is proved in Lean for any inputs and j ≥ 2, and for the three inputs here r_j is `Route3Interior.rint`
(proof/FORMAL.md row 21, `lean/DSS/Route3Split.lean`).

**Result.** For odd ν ≥ 3 and j ≥ max(2ν, 10) (*certified*):

```math
\Big|\frac{\Delta R_j}{K_\nu}\Big| \le C_\mu\,|p|\,\frac{\nu}{j^2},\qquad C_{\nu-2} = 28.45,\quad C_\nu = 56.88,\quad C_{\nu+2} = 4.77\times10^6 .
```

- **How it is certified.** The hand lemmas B1–B4 are *proved* (§10.1). The sups are evaluated in ball arithmetic
  (`route3_bound.py`, python-flint 0.9.0, FLINT 3.6.0, the exact C_λ from sympy 1.14.0).
- **The bound for the model in Lean.** `Route3Split.lean`'s `tail_split_minus`, `tail_split_zero` and
  `tail_split_plus` derive it from the sups and B6's W at j₀, which they take as hypotheses. `Route3W.lean` proves W,
  and `Route3Sup.lean`, `Route3SupMinus.lean`, `Route3SupZero.lean` and `Route3SupPlus.lean` prove the seven sups, so
  `tail_split_minus_WC`, `tail_split_zero_WC` and `tail_split_plus_WC` state the bound with no hypothesis, for every
  natural ν ≥ 3 and j ≥ max(2ν, 10) (proof/FORMAL.md row 21).
- **Consequence: the Darboux tail beyond j₀ is uniform in ν.** Σ_{j≥j₀} |ΔR_j/K_ν| ≤ C_μ|p| ν/(j₀ − 1) ≤ C_μ|p|/(2 −
  1/3), since j₀ ≥ 2ν and ν ≥ 3.
- **The families ±1 are bounded through their weight.** Their coefficients grow like ν², but sup ν|ρ^{±1}_{j₀}| ≤
  4.7×10⁻⁴.
- **Checked against the exact recursion** at ν = 3 to 21 and j < 1600, with no violation. The worst actual/bound ratios
  are 1.3×10⁻⁵, 1.8×10⁻² and 2.7×10⁻². A planted violation is caught in all 30 runs.
- **Tuned inputs keep the form: a conjecture.** It does not follow from the envelope (H1) and the cancellation (H2) as
  stated, since (H2) is qualitative and gives neither the j⁻² rate nor a ν-uniform constant (§10.4; the review
  [P6_route3_review.md](P6_route3_review.md), finding 2). On `amp_flint`'s real tuned sequences at the first tuned
  orders of harmonics 5 to 11, the increments stay O(j⁻²) (numerical evidence, §10.4 and §10.7). The de-mixing control
  fails there, at ν = 11 only from J = 1600 on. §10.7 also finds X̄_μ = 2|f_μ^{(μ)}| and a whole-increment constant
  that falls with ν.
- **The large-parameter literature was not needed.** The bound uses only B1's elementary inequalities, two Γ identities
  (DLMF §5.4), the limit of a Γ ratio (DLMF §5.11) and ψ(x + 1) − ψ(x) = 1/x (DLMF §5.5), so Paris, Temme and Olde
  Daalhuis were not read for it.
- **Not covered:** the head j < 2ν of each sum, which (★)'s lowest-order form still needs (§10.5).

### 10.1 The hand lemmas

All for real ω and real labels. a^λ_m = (m + α_λ)(m + β_λ)/(m + 1) is the step T^λ_{m+1}/T^λ_m, α_λ = (1 + iλω)/2,
β_λ = (2 + iλω)/2, t_n = |T^1_n| and r_m = |a^1_m|.

- **B1 (steps).** |a^λ_m| ≥ m + ½ for every m ≥ 0, and |a^λ_m| ≤ |a^ν_m| whenever |λ| ≤ |ν|. *Proof.*
  |m + α_λ|² = (m + ½)² + λ²ω²/4 and |m + β_λ|² = (m + 1)² + λ²ω²/4 both increase with |λ|, and
  |a^λ_m| ≥ (m + ½)(m + 1)/(m + 1). ∎ (*proved*)
- **B2 (weights).** ρ^λ_l = T^λ_l/T^ν_l has ρ_0 = 1 and |ρ_{l+1}/ρ_l| = |a^λ_l|/|a^ν_l|.
  - (i) For |λ| ≤ |ν|, |ρ^λ_l| ≤ 1 and it does not increase in l, by B1 (B3 uses λ = ±ν; proved in Lean, FORMAL.md row
    20).
  - (ii) For λ = ν + 2 with ν > 0 it increases, to P_{ν+2} = |Γ(α_ν)Γ(β_ν)/(Γ(α_{ν+2})Γ(β_{ν+2}))|. That limit follows
    from ∏_{m<L}(m + α′)/(m + α) = Γ(L + α′)Γ(α)/(Γ(L + α)Γ(α′)) and |Γ(L + α′)/Γ(L + α)| → |L^{iω}| = 1, since α′ − α =
    iω. With α_ν = ½ + iνω/2, β_ν = 1 + iνω/2, |Γ(½ + iy)|² = π/cosh πy and |Γ(1 + iy)|² = πy/sinh πy (DLMF §5.4), one
    has
    |Γ(α_ν)Γ(β_ν)|² = π²νω/sinh(πνω). So P_{ν+2}² = ν sinh(π(ν + 2)ω)/((ν + 2) sinh(πνω)) ≤ e^{2πω}/(1 − e^{−2πνω}), by
    sinh(A + B)/sinh A ≤ e^B/(1 − e^{−2A}). ∎ (*proved*; `--lemmas` checks both identities and the closed form against
    mpmath's Γ ratio.)
- **B3 (reduction).** In every interior term exactly one of the three factors carries the perturbation's label μ, and
  the other two carry the background's ±1. Each such term satisfies |T^p_a T^q_b T^r_c|/|T^ν_N| ≤ P_μ t_a t_b t_c/t_N
  with a + b + c < N, where P_μ = 1 for μ ≤ ν and P_μ = P_{ν+2} for μ = ν + 2. *Proof.* |T^{−1}_n| = |T^1_n| = t_n,
  since T^{−1} is the conjugate of T^1 for real ω. For the perturbation's factor at index k, |T^μ_k| = |ρ^μ_k||T^ν_k| ≤
  P_μ|T^ν_k| by B2, and |T^ν_k|/|T^ν_N| = ∏_{m=k}^{N−1} 1/|a^ν_m| ≤ ∏ 1/r_m = t_k/t_N by B1. ∎ (*proved*)
- **B4 (prefactors).** For j ≥ κν and x = 1/j, |c^ν_j| = |2j + 2 + iνω|/(4(j + 1)) ≤ (2 + 2x + ω/κ)/(4(1 + x)). For
  |λ| ≤ ν + 2, |2l + 1 + iλω| ≤ 2l + 1 + (ν + 2)ω. ∎ (*proved*)
- **B5 (the interior).** B3 turns every interior sum into the ν = 1 sums of D_entire.md §6.3, with B4's prefactors in
  place of ν = 1's. That section's log-convexity grouping applies unchanged: r_m increases for m ≥ 1 at the ω used
  (`Cr_sup` checks it in arb; for ω² ≤ 20 it holds for every m ≥ 1, `DarbouxSigma.r_mono`), so Σ_l t_l t_{n−l} ≤ (2 +
  t₁) t_n and t_{j−k}/t_{j+1} ≤ ∏_{q≤k}(j − q + ½)^{−1}. The grouping covers i = 3, 4 ≤ i ≤ j − 3, j − 2, j − 1 and j in
  Ss, the corresponding Sd terms, and g_{j+1}'s inner terms. `Cr_sup` assembles it in arb over x ∈ [0, 1/J₀] and checks
  r_m's monotonicity as D_entire.md does. Every interior term is O(j⁻³), except Ss at i = j, whose factor (1 + (ν + 2)ω)
  makes it O(ν/j³). So the bound is written as j²|r_j|/(νP_μ|p|) ≤ Cr. (*certified*)
- **B6 (the families ±1).** By B2(i), |ρ^{±1}_j| ≤ |ρ^{±1}_{j₀}| for j ≥ j₀. W = sup over odd ν ≥ 3 of ν|ρ^{±1}_{j₀(ν)}|
  combines two pieces. For ν ≤ 99 it is an arb product. For ν ≥ 101 it is the hand bound ν q^M, with M = ⌊νω/4⌋ ≤ j₀ and
  q = ((νω/4 + 1)² + ω²/4)/(ν²ω²/4) < e^{−1}. That bound decreases in ν, and each step factor below M is at most q.
  (*certified* below ν = 101, *proved* above)
  The bound ν|ρ^{+1}_{j₀}| ≤ 4.729×10⁻⁴ is also proved in Lean for every ν ≥ 3, odd or even, by exact rationals at
  ν = 3, 4 and a crude product bound K/ν³⁸ beyond (proof/FORMAL.md row 21, `Route3W.lean`).

### 10.2 The certified constants

`python3 route3_bound.py --constants` (κ = 2, J₀ = 10, a 48 × 48 grid of (s, u) boxes, about 2.5 min) at
ω = 2π/1.64389375:

| perturbation μ | family λ | sup j²\|C_λ\|/ν^d, certified | lower bound (box centres) | d | weight |
|---|---|---|---|---|---|
| ν − 2 | ν − 2 | 0.56383 | 0.47185 | 1 | 1 |
| ν − 2 | +1 | 0.92291 | 0.90033 | 2 | W |
| ν | ν | 1.1028 | 0.99434 | 1 | 1 |
| ν | −1 | 1.0454 | 1.0070 | 2 | W |
| ν | +1 | 0.95300 | 0.91829 | 2 | W |
| ν + 2 | ν + 2 | 1.1776 | 1.0319 | 1 | P |
| ν + 2 | −1 | 2.6324 | 2.5528 | 2 | W |

The sups are over s = 1/ν ∈ [0, 1/3] and u = ν/j ∈ [0, 1/2], so they hold for every real ν ≥ 3 and j ≥ 2ν. The rational
function's denominator is evaluated as a product of its factors, each bounded away from zero, and its numerator in
Horner form. The box-centre values bound the sup from below, and they show the grid's overestimate is within 20%.
All seven sups are also proved in Lean for every natural ν ≥ 3 and j ≥ 2ν, by exact rational boxes on grids of 13 × 13
to 61 × 61 checked by the kernel (proof/FORMAL.md row 21; `Route3Sup.lean`, `Route3SupMinus.lean`,
`Route3SupZero.lean`, `Route3SupPlus.lean`). In the table's order their values are 0.4777670 and 0.9130452 at
s = u = 0 (approached as ν → ∞ with ν/j → 0), then 1.0067538, 1.0108132, 0.9188072, 1.0472282 and 2.5757156 at ν = 3 as
j → ∞ (numerical evidence, raw I1135-mac `route3c/check_c.py` and `route3d/check_d.py`).

| constant | value |
|---|---|
| P = sup P_{ν+2} (B2) | ≤ 1.63996×10⁵ (e^{πω} = 1.63995×10⁵) |
| W = sup ν\|ρ^{±1}_{j₀}\| (B6) | ≤ 4.729×10⁻⁴ (hand tail at ν = 101: 1.21×10⁻⁵⁵) |
| Cr, interior (B5), μ = ν ∓ 2 (3 triples) | ≤ 27.885 |
| Cr, interior, μ = ν (6 triples) | ≤ 55.770 |
| **C_{ν−2}** | **28.4492** |
| **C_ν** | **56.8735** |
| **C_{ν+2}** | **4.76611×10⁶** |

C_μ = Σ_λ S_λ w_λ + Cr P_μ. Each entry of the table is its own upper end rounded up, and each C_μ is the upper end
of the unrounded sum rounded up, so the table's rounded entries add up to slightly more than C_μ (raw I1135-mac,
`row21/`, 4f790bd0f). The interior bound dominates. It comes from the crude grouping at J₀ = 10 and shrinks like
1/J₀, while the near-end and far-end part is of order one. With J₀ = 100 (`--constants --J0=100`) the same bound holds
for j ≥ max(2ν, 100) with C_{ν−2} = 1.599, C_ν = 3.174 and C_{ν+2} = 3.629×10⁵, the interior parts falling to 1.036 and
2.071 and W to 4.3×10⁻⁵. The check of §10.3 was run against the J₀ = 10 constants.

### 10.3 The check against the exact recursion

`python3 route3_bound.py --check` (512-bit balls, about 7.5 min) evaluates ΔR_j/K_ν by the exact recursion at ν = 3, 5,
…, 21, for every j from j₀ to 1599 and each perturbation, against the bound. There is no violation. The largest ratio
actual/bound is 1.3×10⁻⁵ for μ = ν − 2, 1.8×10⁻² for μ = ν and 2.7×10⁻² for μ = ν + 2. The largest relative ball radius
is 6×10⁻³², at ν = 21. A guard stops the run if any value's relative radius exceeds 10⁻⁶. An earlier version built ω
at 128 bits before raising the precision, and that propagated radius made the recursion NaN, which the guard now
catches.

**Planted violation.** `--check --mutate=plant` adds three times the bound at five j per ν and perturbation. It is
caught in all 30 runs, five violations each, and the script exits 1.

**ψ control.** `--check --mutate=psi` scales h₂ by 3/2 in the recursion, which leaves an O(1/j) term in the
same-label family. The bound then fails for the perturbation of label ν at ν = 3, 5 and 7, first at j = 680, 1135 and
1590, and the script exits 1. The crossing point grows like ν, because the O(1/j) term overtakes C_ν ν/j² at j ∝ ν. So
from ν = 9 on it lies beyond j = 1600. The perturbations ν ± 2 carry no ψ term and are unaffected.

### 10.4 What tuned inputs change

For ν ≥ 5 the inputs at harmonic ν's first tuned order are tuned sequences (§5 item 1). The bound uses two properties
of its inputs, and tuned inputs keep them only under hypotheses.

- **(H1) An envelope:** |X_l[μ]| ≤ X̄_μ |T^μ_l| for every l. A tuned input is X_l = −T^μ_l Σ_{i≥l} b_i/T^μ_{i+1} plus
  de-mixing terms, since its multiplier is tuned to zero. So X̄_μ is the supremum of that tail, finite when the Darboux
  sums converge. Given (H1), B3 holds with |p| replaced by X̄_μ, and the interior bound survives with that factor.
- **(H2) The cancellation:** the target's increment has no O(1/j) part. In the one-step model this is §2's pairing,
  which assumes each input's late orders follow its own label's family. A tuned input's own family is removed, so its
  late orders follow deeper families κ ≠ λ, and the one-step pairing alone would leave a term ∝ (κ − λ)/j (§5 item 1).
  (H2) says that the full de-mixing by e^{−Π}, at every order, supplies the partner, so that the full expansion's
  normalised multiplier sequence has no O(1/j) increments.

This does not give the form C ν/j² for tuned inputs (the review, P6_route3_review.md §7 and finding 2). (H1) carries the
interior bound over, with X̄_μ for |p|. The explicit part's j⁻² rate and its ν-uniform constant come from the input's
exact Kummer form, and (H2) is qualitative, so it supplies neither. They would follow from a quantitative (H2′): the
explicit part of the tuned increment is at most C₂ X̄_μ ν/j² for j ≥ j₀, with C₂ independent of ν. For the explicit part
of the one-step class alone (H2′) fails (§10.8, numerical evidence): it needs the terms outside the class. X̄_μ's
dependence on ν is measured up to ν = 11 (§10.7). The real first tuned order of harmonic ν ≥ 7 also has terms outside
the one-step class (two non-background factors, nested lapse terms). So the form for tuned inputs is a *conjecture*.

**The test** (`python3 route3_tuned.py 7 800`, about 10 s since §10.7). It takes `amp_flint.py`'s real expansion to
order 7, with its tuning, and the exact normalised multiplier sequence R_j of `S_at` for every j ≥ 2, the sequence that
`S_at` fits. It reports j²|ΔR_j/K_ν|/ν. Fixed before the run: the form holds if the window maxima over [J/8, J/4],
[J/4, J/2] and [J/2, J] grow by at most 1.25 per window. An O(1/j) part would give about 2.

| ν | order | first tuned order | M1 | M2 | M3 | M2/M1 | M3/M2 | form |
|---|---|---|---|---|---|---|---|---|
| 3 | 3 | yes | 2.543e-6 | 2.186e-6 | 2.025e-6 | 0.86 | 0.93 | holds |
| 5 | 5 | yes | 2.155e-12 | 1.438e-12 | 1.17e-12 | 0.67 | 0.81 | holds |
| 7 | 7 | yes | 7.381e-19 | 3.335e-19 | 2.258e-19 | 0.45 | 0.68 | holds |
| 1 | 3 | no | 2.556 | 2.607 | 2.622 | 1.02 | 1.01 | holds |
| 1 | 5 | no | 2.346 | 2.376 | 2.377 | 1.01 | 1.00 | holds |
| 3 | 5 | no | 2.026e-6 | 1.823e-6 | 1.801e-6 | 0.90 | 0.99 | holds |
| 5 | 7 | no | 1.864e-12 | 1.267e-12 | 1.051e-12 | 0.68 | 0.83 | holds |

So (H2) holds at the first tuned orders of harmonics 5 and 7 and at the later orders (1, 5), (3, 5) and (5, 7)
(numerical evidence). The rows ν = 3 and (1, 3) have no tuned input: their only inputs are the order-1 background. The
tuned inputs keep the increments O(j⁻²) times a bounded factor. The small M values for ν = 5 and 7 are the tuned
amplitudes. The windows do not resolve a log j factor: one of the size D_entire.md §6.6 reports for harmonic 1 at order
5 would give about 1.1 per window, inside the bar. **Control:** `--mutate=demix` (E × 3/2 in every target's de-mixing)
fails every target, with ratios 1.29 to 2.01, and exits 1.

### 10.5 What is not covered

1. **The head j < j₀ = 2ν.** That is about 2ν terms of each Darboux sum, where the 1/j expansion does not apply. The
   bound says nothing there, and it is what (★)'s lowest-order form still needs. §11 certifies it.
2. **The untuned label ν + 2.** Its weight P ≈ e^{πω} ≈ 1.6×10⁵ is in C_{ν+2}. In the tuned problem that label's own
   family is removed, so the constant there is not this one (§10.4).
3. **Orders beyond one A² step**, and the whole series in the amplitude at A* (B_tail_M7.md §8.3).
4. **The physical ω only.** The constants are certified at ω = 2π/1.64389375 as a ball, not over an ω interval.

### 10.6 Reproduce

From `solver/proof/` with venv-314:

```
python3 route3_bound.py --lemmas                  # B2's Gamma identities and closed form, B2(i)'s monotonicity; PASS
python3 route3_bound.py --constants               # 10.2 (~2.5 min); --J0=100 for the tighter constants
python3 route3_bound.py --check                   # 10.3 (~7.5 min, 512 bits); PASS, exit 0
python3 route3_bound.py --check --mutate=plant    # planted violation: FAIL, exit 1
python3 route3_bound.py --check --mutate=psi      # h2 x 3/2: fails at nu = 3, 5, 7, exit 1
python3 route3_tuned.py 7 800                     # 10.4 (~10 s; --serial ~2 min): the form holds on amp_flint's tuned sequences; PASS
python3 route3_tuned.py 7 800 --mutate=demix      # control: FAIL, exit 1
```

### 10.7 Orders 9 and 11, and the ν dependence of C₂ and X̄_μ (#361)

Script `solver/proof/route3_tuned.py`, extended. Written 2026-12-18 for issue #361. Everything here is *numerical
evidence*, not a proof. The raw logs are in folder I361-mac of the raw-data repository.

**The questions.** §10.4 tested at K = 7 whether tuned inputs keep the increments O(ν/j²). This section extends that
test to orders 9 and 11, with the `--mutate=demix` control at each. It also measures the two open quantities of §10.4:
the constant C₂ of (H2′) and the envelope X̄_μ of (H1), as functions of ν up to 11.

**Result** (*numerical evidence*; the tables are in "The results" below).

- **The form C ν/j² holds at orders 9 and 11**, at every target, with the phys fit at J = 800 and 1600 and with the
  legacy fit at J = 800. The de-mixing control fails every target with the phys fit at J = 1600 and with the legacy fit
  at J = 800. With the phys fit at J = 800 it does not fire at (11, 11), so that row needs J = 1600.
- **(H1)'s envelope is the tuned amplitude.** For every tuned input μ = 3 to 9, the largest |X_l|/|T^μ_l| over
  0 ≤ l ≤ 1600 is at l = 0. So X̄_μ = 2|f_μ^{(μ)}| and x_μ = 1, which the rule reads as bounded. X̄_μ itself falls by a
  factor 8.55×10⁻³ to 8.56×10⁻³ per step of 2 in μ. Over [J/2, J] the ratio is at the level of the background family
  1 (§10.8), from 4.3×10⁻⁵ of X_0 at μ = 3 to 2.6×10⁻¹⁹ at μ = 9 (J = 800).
- **The whole increment's constant Ĉ is bounded, and falls fast**: 1.3×10⁻⁷, 2.7×10⁻¹¹, 7.7×10⁻¹⁵ and 2.9×10⁻¹⁸ at
  ν = 5, 7, 9 and 11, 3.4 to 3.7 decades per step. That is consistent with a C₂ independent of ν, but it does not
  measure C₂, since Ĉ also contains the interior and the terms outside the one-step class.
- **The late increments follow the inputs' late orders with a factor independent of ν.** Ĉ^late = 3.17, 3.46, 3.34 and
  3.03 ×10⁻⁶ at ν = 5 to 11, within 14% of one another, and 2.03×10⁻⁶ at ν = 3, whose input is the background. The
  value at ν = 11 was predicted from K = 9 and met its bars.
- **The legacy fit is not accurate enough for this test past order 7.** It leaves 6.9×10⁻¹¹ of f_7^{(7)} and 2.6×10⁻⁶
  of f_9^{(9)} untuned, and those rests set the late increments at ν = 9 and 11. The phys fit at 640 bits removes them
  (its fit error is at most 5×10⁻²⁹ of f).

**Speed.** The script now builds the expansion with `amp_flint_par.AmpPar`, the same algebra and legacy fit as
`amp_flint.Amp`, which `--serial` keeps as the reference. The two differ only by the serial code's 50-digit rounding of
each tuned f. The sequence R_j and the de-mixing control are the same code on both. At K = 7, J = 800 the expansion
takes 3 s on AmpPar against 107 s on the serial code. Both print §10.4's table digit for digit, and `--mutate=demix`
still fails every target with ratios 1.29 to 2.01 and exits 1.

#### The rules, fixed before the K = 9 and K = 11 runs

The rules below were written into the script's docstring before any run on real data (commit 424a25f9). The K = 7 run
of the speed check then printed X̄_μ and Ĉ for ν ≤ 7, two tuned values, too few for the trend rule. No rule was changed
after it.

1. **The window rule, unchanged.** For each target (ν, k), g_j = j²|ΔR_j/K_ν|/ν, and M1, M2, M3 are its maxima over
   [J/8, J/4], [J/4, J/2] and [J/2, J]. The form C ν/j² holds if M2/M1 ≤ 1.25 and M3/M2 ≤ 1.25. The run passes if it
   holds at every first tuned order (ν, ν). J = 800 at every K.
2. **The targets.** The first tuned orders (ν, ν) for ν = 3 to K, the later orders (1, 3), (1, 5) and (3, 5) of §10.4,
   and (ν − 2, ν) for ν = 7 to K. At K = 7 this is §10.4's list.
3. **The envelope X̄_μ (H1).** The input of label ν − 2 of the target (ν, ν) is harmonic μ = ν − 2 at its own first
   tuned order μ, the table d^{(μ)}_l[μ] as the products use it. With T^μ_l = (a_μ)_l (b_μ)_l / l!, the Kummer sequence
   of label μ with T^μ_0 = 1, the estimate is X̄_μ = max over 0 ≤ l ≤ J of |X_l|/|T^μ_l|.
   - It is *converged* if that maximum is at most 1.01 times the maximum over [0, J/2]. Otherwise the ratio still grows
     at l = J, and X̄_μ is only a lower bound of the supremum (H1) needs.
   - x_μ = X̄_μ/|X_0| compares the envelope with the input's own amplitude, X_0 = 2f_μ^{(μ)}, the tuned constant. The
     absolute X̄_μ falls with μ because the tuned amplitudes do, so x_μ is the quantity whose ν dependence matters.
   - The order-1 background, μ = 1, must give X̄_1 = 1 exactly, a check of the code. The input of the target ν = 3.
4. **The constant Ĉ(ν) (H2′).** At the first tuned order (ν, ν),
   Ĉ(ν) = max over j₀ ≤ j < J of j²|ΔR_j/K_ν| / (ν X̄_{ν−2}), with j₀ = max(2ν, 10) as in §10. It is defined only where
   the window rule holds for that target.
   - Ĉ measures the whole increment: the explicit part, the interior and the terms outside the one-step class (§10.4).
     (H2′) concerns the explicit part alone. Under (H1) the interior of the one-step class is at most Cr X̄_μ ν/j², with
     Cr = 27.885 for μ = ν − 2 (§10.2). So for that class C₂(ν) ≤ Ĉ(ν) + Cr, and a bounded Ĉ is evidence for a bounded
     C₂. A growing Ĉ would not show that C₂ grows, since the interior or the other terms could be what grows.
   - Ĉ(3), with the untuned background as input, is printed beside the tuned values but is not in the trend rule.
5. **Bounded or growing.** Over the tuned ν (ν = 5 to K for Ĉ, and the targets ν = 5 to K for x_{ν−2}; at least three
   values), s is the least-squares slope of ln v against ln ν (`la.polyfit`), and g is the value at the last ν over the
   largest value before it. The values are *bounded* if s ≤ 0.5 and g ≤ 1.5, and *growing* otherwise. The slope σ of
   ln v against ν is printed beside them, for comparison with (★)'s e^{0.736ν}. With three or four values the rule can
   tell a trend from a constant, not a bounded sequence from one that grows slowly beyond ν = 11.
6. **Precision guard.** The ball radii of the d tables used, carried through to R_j with the same weights, must stay
   below 10⁻⁶ of every |ΔR_j|, or the run fails.
7. **Planted truth** (`--planted`, through the same functions). Synthetic R_j at ν = 5, 7, 9 and 11, J = 800, with
   ΔR_j/K_ν = X̄ (c ν (1 + 0.3 cos(2ω ln j))/j² + a/j) e^{iνω ln j}:
   - an O(1/j) part (c = 2, a = 0.2) must fail the window rule at every ν, leaving Ĉ undefined;
   - C fixed in ν (c = 2, a = 0) must pass, with Ĉ in [c, 1.3c] at every ν, and read *bounded*;
   - C growing with ν (c = 0.4ν) must pass, with Ĉ in [c, 1.3c], and read *growing*.
   Synthetic inputs X_l = p_μ φ(l) T^μ_l at μ = 3, 5, 7, 9:
   - φ = 1 + 0.05 l e^{−l/40} must give x_μ = 1 + 2/e at l = 40 to 10⁻⁴⁰, converged, and read *bounded*;
   - the same bump times e^{μ/2} must read *growing*;
   - φ = 1 + ln(1 + l) must be flagged as not converged.
   The control `--planted --mutate=nonu` drops the 1/ν from g, and must misread the fixed-C plant and exit 1.
8. **Pilot.** K = 9 runs first, and its time gives the forecast for K = 11. If K = 11 needs more than 3 h of one
   process on this Mac, it goes to a Linux runner instead.

**The planted truth passes** (raw I361-mac, `planted.log`): every plant reads as planted, the fixed-C plant gives
Ĉ = 2.600 at every ν, the growing one s = 1.000, and the bump x_μ = 1.7357589 at l = 40. The control misreads both C
plants (s = 1.000 and 2.000) and exits 1 (`planted_mutate_nonu.log`).

**The pilot.** K = 9, J = 800 took 17 s, 7 s of them for the expansion, at 0.29 GB. K = 11 is forecast at about
1 min, far below the 3 h bar, so it runs here.

#### A test added after K = 9, fixed before the K = 11 run

At K = 9 every tuned input has its maximum ratio at l = 0, so X̄_μ = |X_0| and x_μ = 1. The ratio |X_l|/|T^μ_l| then
falls to a late value of 4×10⁻⁵, 9×10⁻¹⁰ and 7×10⁻¹¹ of X_0 for μ = 3, 5 and 7. Ĉ, which divides by X̄, falls by
three to four decades per step in ν. Divided instead by the late envelope X̄^late_μ = max over J/2 ≤ l ≤ J of
|X_l|/|T^μ_l|, the late window maximum gives Ĉ^late(ν) = M3/X̄^late_{ν−2} = 3.17×10⁻⁶, 3.53×10⁻⁶ and 2.68×10⁻⁶ at
ν = 5, 7 and 9, and 2.03×10⁻⁶ at ν = 3, whose input is the background. This pattern was found in the K = 9 data, not
set before it. So it is tested on ν = 11 only, with these bars:

1. the window rule holds at (11, 11);
2. X̄_9 is converged and x_9 = 1;
3. Ĉ^late(11) lies in [1.3×10⁻⁶, 7.1×10⁻⁶], from half the smallest to twice the largest value at ν = 5 to 9;
4. the trend rule reads Ĉ^late *bounded* over ν = 5 to 11.

Ĉ^late is not (H2′)'s constant. It compares the increments at j ≥ J/2 with the inputs at l ≥ J/2, so it measures
whether the increments follow the inputs' late orders with a ν-independent factor. The C plants of the planted truth
pass through it too, and read as planted.

#### What the late orders of the inputs are, and a rerun with the phys fit

The K = 11 run (34 s) passed the window rule at every target and met the four bars of the added test. But Ĉ rose from
2.1×10⁻¹⁴ at ν = 9 to 6.9×10⁻¹⁰ at ν = 11, because the late envelope of the input μ = 9 is 2.6×10⁻⁶ of its X_0,
against 6.9×10⁻¹¹ for μ = 7. A diagnostic then compared the complex ratio X_l/T^μ_l at l = J/2 and l = J:

- for μ = 3 and 5 its phase turns with l, as l^{−i(μ − 1)ω} does. So the late orders are the background family 1, which
  the tuning does not remove (§10.8);
- for μ = 7 it changes by 4×10⁻⁴ of itself, and for μ = 9 not at all. So the late orders are the input's own family,
  the part of f^{(μ)}_μ that the legacy fit leaves untuned, at 6.9×10⁻¹¹ and 2.6×10⁻⁶ of f.

So at ν = 9 and 11 the increments measure the legacy fit's tuning error, a Kummer input of §10's kind, more than the
tuned input. AGENTS.md asks for the phys fit at 640 bits past σ₄, and order 9 is σ₄'s order. The rerun
`route3_tuned.py K 800 --fit=phys` uses it, with every rule above and the added test unchanged, and prints each tuned
f's fit error, the spread of S over the number of fit terms. K = 9 runs first as its pilot, then K = 11 and its
`--mutate=demix` control. If the own-family rest is the tuning error, it falls with the phys fit to about that error,
and another family takes over where it is larger. That is an expectation, not a bar.

#### The results

Raw I361-mac: `k11/` (legacy fit), `k9phys/` and `k11phys/` (phys fit, J = 800), `k11phys_J1600/`. The rows of
orders 1 to 7 at K = 9 and 11 equal those at K = 7 digit for digit, on each fit.

**Verdicts against the bars.**

| bar | legacy fit, J = 800 | phys fit, J = 800 | phys fit, J = 1600 | verdict |
|---|---|---|---|---|
| 1. window rule at every first tuned order | holds | holds | holds | OK |
| 1. window rule at the later orders | holds | holds | holds | OK |
| de-mixing control fails every target | yes, 1.15 to 2.01 | not at (11, 11): 0.295, 0.929 | yes, max ratio ≥ 1.56 | OK at J = 1600 |
| 3. X̄_μ converged, μ = 3 to 9; X̄_1 = 1 | yes | yes | yes | OK |
| 5. x_μ over ν = 5 to 11 | bounded (x = 1) | bounded (x = 1) | bounded (x = 1) | OK |
| 5. Ĉ over ν = 5 to 11 | bounded, s = −10.4, g = 0.0053 | bounded, s = −30.9, g = 2.2×10⁻¹¹ | bounded, the same | OK |
| 6. precision guard, at most 10⁻⁶ | 2.6×10⁻²⁴ | 1.1×10⁻¹⁰⁷ | 1.5×10⁻⁹⁴ | OK |
| 7. planted truth; its control | PASS; FAIL, exit 1 | | | OK |
| added 3. Ĉ^late(11) in [1.3, 7.1]×10⁻⁶ | 3.11×10⁻⁶ | 3.03×10⁻⁶ | 2.60×10⁻⁶ | OK |
| added 4. Ĉ^late over ν = 5 to 11 | bounded, s = −0.12 | bounded, s = −0.045 | bounded, s = −0.15 | OK |

The legacy fit's rows at ν = 9 and 11 pass, but they test mostly the untuned rest, a Kummer input, which §10 already
covers. The phys rows are the test of the tuned inputs.

**The new targets** (g_j's window maxima and their ratios; the phys control's ratios at J = 1600 last):

| target | fit, J | M1 | M2 | M3 | M2/M1 | M3/M2 | control M2/M1, M3/M2 |
|---|---|---|---|---|---|---|---|
| (9, 9) | legacy, 800 | 2.515×10⁻²² | 1.516×10⁻²² | 1.166×10⁻²² | 0.603 | 0.769 | 1.48, 1.72 |
| (9, 9) | phys, 800 | 2.268×10⁻²⁵ | 6.272×10⁻²⁶ | 3.243×10⁻²⁶ | 0.277 | 0.517 | 0.64, 1.46 |
| (9, 9) | phys, 1600 | 6.272×10⁻²⁶ | 3.243×10⁻²⁶ | 2.323×10⁻²⁶ | 0.517 | 0.716 | 1.46, 1.71 |
| (11, 11) | legacy, 800 | 1.143×10⁻¹⁹ | 6.025×10⁻²⁰ | 4.320×10⁻²⁰ | 0.527 | 0.717 | 1.31, 1.66 |
| (11, 11) | phys, 800 | 7.526×10⁻³² | 1.113×10⁻³² | 4.174×10⁻³³ | 0.148 | 0.375 | 0.295, 0.929 |
| (11, 11) | phys, 1600 | 1.113×10⁻³² | 4.174×10⁻³³ | 2.542×10⁻³³ | 0.375 | 0.609 | 0.93, 1.56 |
| (7, 9) | legacy, 800 | 4.120×10⁻¹⁷ | 4.222×10⁻¹⁷ | 4.267×10⁻¹⁷ | 1.02 | 1.01 | 1.15, 1.33 |
| (7, 9) | phys, 800 | 6.503×10⁻¹⁹ | 2.961×10⁻¹⁹ | 1.998×10⁻¹⁹ | 0.455 | 0.675 | 1.28, 1.62 |
| (9, 11) | legacy, 800 | 1.874×10⁻¹⁴ | 1.680×10⁻¹⁴ | 1.625×10⁻¹⁴ | 0.896 | 0.968 | 1.21, 1.54 |
| (9, 11) | phys, 800 | 2.019×10⁻²⁵ | 5.504×10⁻²⁶ | 2.850×10⁻²⁶ | 0.273 | 0.518 | 0.627, 1.43 |

The control's column is for the run of the same row. At J = 1600 the (7, 9) and (9, 11) controls give 1.62, 1.77 and
1.43, 1.67. With the phys fit the window maxima of (9, 9) and (11, 11) still fall from window to window, as at ν = 5 and
7, while the legacy rows of (7, 9) and (9, 11) are flat, as the Kummer rest makes them.

**The envelope of the tuned inputs** (phys fit, J = 800; the late column at J = 1600 last):

| μ | input of ν | \|X_0\| = 2\|f\| | max at l | x_μ | late / \|X_0\| | late ratio change | fit error of f / \|f\| | legacy: late / \|X_0\|, change | late / \|X_0\|, J = 1600 |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 3 | 1 | 0 | 1 | 1 | 10⁻¹⁹⁴ | — | 1, 2×10⁻⁹⁷ | 1 |
| 3 | 5 | 8.576×10⁻³ | 0 | 1 | 4.311×10⁻⁵ | 0.96 | 4.9×10⁻²⁹ | the same | 4.167×10⁻⁵ |
| 5 | 7 | 7.336×10⁻⁵ | 0 | 1 | 8.844×10⁻¹⁰ | 1.76 | 4.7×10⁻³⁵ | 8.724×10⁻¹⁰, 1.75 | 7.985×10⁻¹⁰ |
| 7 | 9 | 6.280×10⁻⁷ | 0 | 1 | 1.548×10⁻¹⁴ | 2.22 | 5.3×10⁻⁴³ | 6.936×10⁻¹¹, 4.0×10⁻⁴ | 1.262×10⁻¹⁴ |
| 9 | 11 | 5.377×10⁻⁹ | 0 | 1 | 2.561×10⁻¹⁹ | 2.23 | 7.1×10⁻⁵² | 2.582×10⁻⁶, 8.6×10⁻¹⁰ | 1.819×10⁻¹⁹ |

X̄_μ = |X_0| in every run, at J = 800 and 1600, so (H1) holds on 0 ≤ l ≤ 1600 with the tuned amplitude itself as the
envelope. Beyond l = J the ratio would have to climb back above X_0 for that to fail, while over [J/2, J] it sits 4 to
19 decades below X_0 and still falls slowly.

**The constants** (Ĉ is the same at J = 800 and 1600, its maximum being at j₀):

| ν | X̄_{ν−2} | Ĉ(ν), phys (at j) | Ĉ(ν), legacy | Ĉ^late, phys, J = 800 | Ĉ^late, phys, J = 1600 | Ĉ^late, legacy, J = 800 |
|---|---|---|---|---|---|---|
| 3 | 1 | 2.685×10⁻⁵ (10) | 2.685×10⁻⁵ | 2.025×10⁻⁶ | 1.948×10⁻⁶ | 2.025×10⁻⁶ |
| 5 | 8.576×10⁻³ | 1.309×10⁻⁷ (10) | 1.309×10⁻⁷ | 3.166×10⁻⁶ | 2.952×10⁻⁶ | 3.166×10⁻⁶ |
| 7 | 7.336×10⁻⁵ | 2.731×10⁻¹¹ (14) | 2.731×10⁻¹¹ | 3.464×10⁻⁶ | 3.132×10⁻⁶ | 3.528×10⁻⁶ |
| 9 | 6.280×10⁻⁷ | 7.693×10⁻¹⁵ (18) | 2.138×10⁻¹⁴ | 3.335×10⁻⁶ | 2.932×10⁻⁶ | 2.677×10⁻⁶ |
| 11 | 5.377×10⁻⁹ | 2.913×10⁻¹⁸ (22) | 6.918×10⁻¹⁰ | 3.031×10⁻⁶ | 2.599×10⁻⁶ | 3.112×10⁻⁶ |

The trend rule's slopes against ν (σ) are −4.09 for Ĉ and −0.008 for Ĉ^late (phys, J = 800), so neither uses any of
the e^{0.736ν} that (★) allows.

**What the numbers are.** Every value is one computed number: a maximum of an exact sequence (ball arithmetic, inside
the precision guard) over a finite range, j₀ ≤ j < J or 0 ≤ l ≤ J. No ± is quoted. A supremum over all j or l is
extrapolated from the falling window maxima and from the ratio's level over [J/2, J]. The change from J = 800 to 1600
shows how much the late quantities depend on the window: Ĉ^late falls by 4% at ν = 3 and by 14% at ν = 11. The fit
error of f is the spread of S over the number of fit terms, an estimator range and not an enclosure. s, g and σ
describe four points and carry no error bar.

**What it says about (H1) and (H2′).** (H1) holds at ν ≤ 11 with X̄_μ = 2|f_μ^{(μ)}|, so X̄_μ's dependence on ν is the
tuned amplitude's. For (H2′), the whole increment at the first tuned order satisfies |ΔR_j/K_ν| ≤ Ĉ X̄_{ν−2} ν/j² for
j₀ ≤ j < J with Ĉ ≤ 1.3×10⁻⁷ at every ν = 5 to 11, so the form of (H2′) holds for the whole increment with a constant
far below §10's C_{ν−2} = 28.45. The explicit part alone is the whole increment minus the interior, which (H1) bounds by
Cr X̄_{ν−2} ν/j² with Cr = 27.885 (§10.2), and minus the terms outside the one-step class, which are not separated here.
So the data are consistent with a C₂ independent of ν but do not measure it. The sharper pattern is Ĉ^late's: the late
increments are about 3×10⁻⁶ ν/j² times the input's late envelope, at every ν, whichever family carries the late orders
(the background family 1 with the phys fit, the untuned own family with the legacy fit at μ = 7 and 9).

#### Discrepancies

1. **§10.4's table carries the legacy fit's tuning rest.** With the phys fit, the (7, 7) and (5, 7) rows move by up to
   0.7% ((7, 7)'s M2 from 3.335×10⁻¹⁹ to 3.359×10⁻¹⁹, its M3/M2 from 0.677 to 0.669). The legacy f_5^{(5)} differs from
   the phys one by 1.1×10⁻¹¹ of itself (`--fits`, raw `fits_K9_J800.log`). The verdicts do not change, and §10.4's
   table stays as the record of the legacy fit.
2. **"ΔR_j does not depend on the fit error" held only for the target's own f.** The script's docstring said so for
   every tuning constant. The inputs' constants come from the same fit, and their errors enter ΔR_j as Kummer inputs.
   With the legacy fit they set the late increments at ν = 9 and 11, whose M3 are 3.6×10³ and 1.0×10¹³ times the phys
   values. The docstring now says so.
3. **The legacy fit's tuning is off earlier than amp_flint_par's docstring says.** That docstring dates the bias of the
   legacy basis from k = 11 (ν ≥ 7). Here the legacy f_3^{(3)}, f_5^{(5)}, f_7^{(7)} and f_9^{(9)} differ from the phys
   ones by 1.1×10⁻¹², 1.1×10⁻¹¹, 7.6×10⁻¹¹ and 2.6×10⁻⁶ of f (`--fits`), while their fit residuals are 10⁻⁴¹ to 10⁻³⁴
   (raw `amp_flint_par_legacy_K11_J800.log`) and the phys fit's own error is at most 5×10⁻²⁹ of f. In the d tables
   the own-family rests of μ = 7 and 9 are 6.9×10⁻¹¹ and 2.6×10⁻⁶ of f. amp_flint_par.py is outside this task's files
   and was not changed.
4. **Rule 1's J = 800 is too short for the control at ν = 11 with the phys fit.** The control does not fire at
   (11, 11) there and fires at J = 1600. At (9, 9) it fires at J = 800 only through M3/M2 = 1.46.
5. **The added test was formed on data that turned out to be the tuning rest.** Its ν = 9 value, 2.68×10⁻⁶, was the
   legacy rest's. The phys values (3.34×10⁻⁶ at ν = 9) lie inside the same bars.

#### What is not covered

- C₂ itself: Ĉ bounds the whole increment, and the explicit part is not separated from the interior and the terms
  outside the one-step class.
- ν > 11, j or l beyond 1600, and any ω but the physical one.
- The head j < j₀ for tuned inputs (§11.5): Ĉ starts at j₀.
- A reason for Ĉ^late's factor of about 3×10⁻⁶. It is close to |ρ^{ν−2}_∞| ≈ e^{−πω} = 6.1×10⁻⁶ times a number of
  order one, which was not checked.

#### Reproduce

From `solver/proof/` with venv-314 (python-flint 0.9.0, mpmath 1.3.0). Times on an Apple M5 at nice 10.

```
python3 route3_tuned.py --planted                          # the planted truth: PASS, exit 0
python3 route3_tuned.py --planted --mutate=nonu            # its control: FAIL, exit 1
python3 route3_tuned.py 7 800                              # ~10 s: 10.4's table digit for digit; PASS
python3 route3_tuned.py 7 800 --serial                     # ~2 min: the same table on amp_flint.Amp; PASS
python3 route3_tuned.py 11 800                             # ~35 s, legacy fit; PASS
python3 route3_tuned.py 11 800 --mutate=demix              # fails every target, exit 1
python3 route3_tuned.py 11 800 --fit=phys                  # ~2 min, 0.7 GB; PASS
python3 route3_tuned.py 11 800 --fit=phys --mutate=demix   # exit 1, but (11, 11) holds: no power there
python3 route3_tuned.py 11 1600 --fit=phys                 # ~4.5 min, 1.5 GB; PASS
python3 route3_tuned.py 11 1600 --fit=phys --mutate=demix  # fails every target, exit 1
python3 route3_tuned.py 9 800 --fits                       # ~1 min: the legacy f against the phys f (discrepancy 3)
```

#### Progress

- 2026-12-18 08:33 UTC: rules fixed, planted truth and the K = 7 reproduction done; the K = 9 pilot is next.
- 2026-12-18 08:37 UTC: K = 9 and its control done; the test of Ĉ^late at ν = 11 fixed; K = 11 is next.
- 2026-12-18 08:41 UTC: K = 11 and its control done (legacy fit); the own-family rest of μ = 7 and 9 found; the phys
  rerun, K = 9 first, is next.
- 2026-12-18 08:53 UTC: K = 9 and K = 11 done with the phys fit (58 s and 104 s), all bars met. The phys control does
  not fire at (11, 11): with E × 3/2 its window ratios are 0.295 and 0.929 at J = 800, so the run's O(1/j) detection
  has no demonstrated power there. At (9, 9) it fires only through M3/M2 = 1.46. As with §10.3's ψ control, the
  crossing point of the planted O(1/j) part moves out with ν, and with the phys fit the inputs' late orders, which carry
  it, are small. So K = 11 with the phys fit runs again at J = 1600, with its control, every bar unchanged. The J = 800
  results stand as recorded; the (11, 11) row at J = 800 is reported as untested by its control.
- 2026-12-18 09:05 UTC: K = 11 at J = 1600 with the phys fit and its control done (255 s, 1.5 GB): every target holds,
  and the control fails every target. Results, discrepancies and reproduction written up; done.

### 10.8 The explicit part alone: C₂ cannot be measured, and the reason (#361)

Script `solver/proof/route3_split.py`, on §10.7's expansion (`amp_flint_par`, phys fit at 640 bits) and
`route3_tuned.py`'s functions. Written 2026-12-22 for issue #361. Everything here is *numerical evidence*, not a step of
the proof. Logs and dumps are in folder I361-sprite of the raw-data repository.

**Definitions first.** The note fixes the split ΔR_j/K_ν = Σ_λ C_λ(j) ρ^λ_j + r_j only for the one-step model (§1, §2,
Lean `Route3Split`): C_λ are the near-end (i = 1, 2 of both convolutions), far-end (i = j + 1,
the outer terms l = 0 and l = j of g_{j+1}), de-mixing and ψ terms, and r_j is the interior (3 ≤ i ≤ j, and the inner
terms of g_{j+1}). That split is exact for any sequences. What the note does not fix is which terms of the *real*
expansion are in the one-step class: §10.4 says only "terms outside the one-step class (two non-background
factors, nested lapse terms)", and §10.7 did not separate them. The script takes this
definition, which is its own choice. At the first tuned order (ν, ν) only the top-degree tables x_m = d^(m)[m] reach
harmonic ν, there is no ψ term, and with X := x_{ν−2}, d1 := x_1 (the background +1):

| part | terms |
|---|---|
| explicit | near end and far end of class A (lapse of (d1, d1), input X) and class B (lapse of the ordered pairs (d1, X), (X, d1), input d1), plus the de-mixing terms E^(2)[2] X and E^cl_1 d1, E^cl_1 = −2F₁f_{ν−2}/(i(ν−1)ω) |
| interior | the same two classes' i = 3..j terms and the inner terms of g_{j+1}: the model's r_j with the real tables (s_l from the table, not (2l + 1 + iλω) X_l) |
| outside | everything else: the channels k1 = 4..ν−3 whole, the non-class lapse of k1 = ν − 1 (pairs k′ = 3..ν−4 and nested g_{k2} * e_{ν−1−k2}), and the other de-mixing terms |

At ν = 3 the input is the background and class A is the only triple. A different class (B alone, or the nested lapse put
in) moves terms between the parts and so moves C₂. The outside is formed from its own pieces, not as a remainder, and
the lapse of k1 = ν − 1 is checked against the stored table. The rules were committed before any run on real data
(commit a9502017). Rule 9 (commit 49544e71) and the mechanism reading (`--mechanism`) were added after the K = 9 run, as
marked in the docstring.

**Verdict.** With this class, (H2′) fails for the real tuned increments, and its C₂ does not exist as a constant. At J =
1600 (ν = 5 to 9 already at J = 800) the explicit part alone is not O(j⁻²) at any tuned ν = 5 to 11. It decays like 1/j,
with

```math
\mathrm{expl}_j \approx -\frac{\nu-3}{8}\,\frac{X_j}{j\,T^\nu_j},
```

to four digits at ν = 5 to 11 (table below). The outside part carries the opposite coefficient, within 0.2%, so the
whole increment is O(j⁻²) as §10.7 found. The parts add up to `route3_tuned.py`'s ΔR_j at every j of every target. So
the quantity that can be bounded is not the explicit part. It is the explicit and outside parts together, C₂′, which is
bounded in the late-envelope reading (2.6 to 3.2×10⁻⁶) and falls with ν over X̄. This does not measure the C₂ of (H2′).

**Checks.**

- *Parts add up.* At J = 1600, K = 11 the worst |explicit + interior + outside − total| is 1.3×10⁻⁵ of its bar (bar = 8
  × the balls' radii and route3_tuned's error estimate, plus mp's 60-digit rounding). At dps 130 (K = 7, J = 800) the
  bar is the ball radius and the worst is 6.0×10⁻⁶ of it. The lapse checks agree to 2.5×10⁻²⁴ of their bar. The parts'
  radius is at most 6×10⁻¹⁰⁹ of |total_j|.
- *Controls fire.* Flipping the sign of the explicit, interior or outside part gives sum/bar of 10⁵³ and exit 1
  (K = 5, J = 200; the outside is empty at ν = 3). The planted truth reads as planted (constant C₂ bounded with C₂ in
  [c, 1.3c]; C₂ = 0.8 ν^{1/2} growing, s = 0.5; an O(1/j) explicit part cancelled by the outside fails the explicit form
  and leaves the total's), and `--planted --mutate=nonu` and each sign flip misread and exit 1. `--mutate=demix` fails
  the total's form at every target ν = 3 to 11 at J = 1600 (exit 1) and ν = 3 to 9 at J = 800.

**The explicit part.** `form` is rule 2's window test on g = j²\|expl_j\|/ν. C₂(J) and its late form are the maxima
without the form's condition, so they are lower bounds of any C₂ valid up to J. "Late" divides M3 by the late envelope
X̄^late of the input (§10.7), the input's size at the l the late increments see.

| ν | J = 800: M2/M1, M3/M2 | J = 1600: M2/M1, M3/M2 | form at 1600 | C₂(J) over X̄ | C₂(J) late, 800 | C₂(J) late, 1600 | M3(1600)/M3(800) |
|---|---|---|---|---|---|---|---|
| 3 | 0.874, 0.934 | 0.934, 0.966 | holds | 2.083×10⁻⁵ | 2.01×10⁻⁶ | 1.94×10⁻⁶ | 0.97 |
| 5 | 1.62, 1.80 | 1.80, 1.89 | fails | 9.93×10⁻⁸ | 3.27×10⁻⁴ | 6.42×10⁻⁴ | 1.90 |
| 7 | 1.18, 1.62 | 1.62, 1.80 | fails | 8.53×10⁻¹¹ | 4.14×10⁻⁴ | 8.26×10⁻⁴ | 1.80 |
| 9 | 0.523, 1.41 | 1.41, 1.68 | fails | 5.02×10⁻¹⁴ | 4.33×10⁻⁴ | 8.94×10⁻⁴ | 1.68 |
| 11 | 0.267, 0.845 (holds) | 0.846, 1.54 | fails | 1.97×10⁻¹⁷ | 4.17×10⁻⁴ | 9.05×10⁻⁴ | 1.54 |

C₂ by rule 3 is therefore undefined at ν = 5 to 11 at J = 1600, and at ν = 5 to 9 at J = 800. At ν = 11 and J = 800 the
form holds: the O(1/j) part has not overtaken the j⁻² part by j = 800, as the crossing moves out with ν (§10.3, §10.7).
It fails at J = 1600. With one defined value no trend can be read. C₂(J) over X̄ is attained at j₀ = max(2ν, 10), where
the explicit part is far from its tail, and falls by about 3 decades per step in ν. The late C₂(J) rises in J, roughly
as the window moves (the last column: 2 for a pure 1/j, 1 for a pure j⁻²), so it is not a constant either. The
four-point trend rule (rule 4) was not applied to a constant that is undefined. It would read the late C₂(J) at fixed J
as bounded (3.3 to 4.3×10⁻⁴ at J = 800) and as growing in J.

**The interior.** Under (H1) and B3–B5 the interior is predicted to satisfy Cr_eff ≤ Cr = 27.885 (§10.2, μ = ν − 2).
It does, by six or more orders of magnitude, and it falls with ν over X̄:

| ν | Cr_eff, interior over X̄ | 27.885 / Cr_eff | Cr late, J = 1600 | Cr late, J = 800 |
|---|---|---|---|---|
| 3 | 2.39×10⁻⁵ | 1.2×10⁶ | 1.43×10⁻⁸ | 2.99×10⁻⁸ |
| 5 | 5.42×10⁻⁸ | 5.1×10⁸ | 2.24×10⁻⁸ | 4.84×10⁻⁸ |
| 7 | 2.11×10⁻¹¹ | 1.3×10¹² | 2.48×10⁻⁸ | 5.55×10⁻⁸ |
| 9 | 5.99×10⁻¹⁵ | 4.7×10¹⁵ | 2.78×10⁻⁸ | 6.45×10⁻⁸ |
| 11 | 1.50×10⁻¹⁸ | 1.9×10¹⁹ | 3.00×10⁻⁸ | 7.21×10⁻⁸ |

The late form reads *growing* by rule 4 (s = 0.37 at J = 1600, 0.51 at J = 800, four points), slowly, and with the J
dependence of a window quantity. The interior is made of early input terms, so over X̄ is its natural reading, and that
one falls.

**The outside.** Over X̄ its maximum is 1.9×10⁻⁷, 1.3×10⁻¹⁰, 4.7×10⁻¹⁴ and 1.6×10⁻¹⁷ at ν = 5 to 11, close to the
explicit part's (9.9×10⁻⁸ … 2.0×10⁻¹⁷). Over [J/2, J) its size against the whole increment, f_out =
max\|outside\|/\|total\|, is 229, 293, 361 and 447 at J = 1600 (115, 147, 182 and 226 at J = 800): the outside is two to
three hundred times the total at ν = 5 and grows with J and ν, because it and the explicit part both carry the 1/j tail
that the total does not.

**The mechanism** (exploratory, found after the K = 9 run; `--mechanism=F` on a `--dump`). R^P_j = j P_j/(X_j/T^ν_j) at
j = 1598, J = 1600:

| ν | R explicit | predicted (3 − ν)/8 | R outside | R interior | R total |
|---|---|---|---|---|---|
| 5 | −0.2500 + 0.0030i | −0.25 | 0.2502 − 0.0019i | −3.9×10⁻⁶ | 1.4×10⁻⁴ + 1.1×10⁻³i |
| 7 | −0.4993 + 0.0064i | −0.5 | 0.5008 − 0.0056i | −6.7×10⁻⁶ | 1.5×10⁻³ + 8×10⁻⁴i |
| 9 | −0.7492 + 0.0113i | −0.75 | 0.7512 − 0.0119i | −7.9×10⁻⁶ | 2.0×10⁻³ − 6×10⁻⁴i |
| 11 | −0.9994 + 0.0183i | −1 | 1.001 − 0.0201i | −4.5×10⁻⁶ | 1.3×10⁻³ − 1.8×10⁻³i |

This is §5 item 1's reading, made exact. The one-step pairing of near end (+¼ X_j/(jT_j)) against de-mixing (E^(2)[2] =
1/(8iω) times iω(κ − ν)/j) cancels when the late family κ of X equals its label λ = ν − 2, and leaves (κ − λ)/8 ·
X_j/(jT_j) otherwise. The prediction with κ = 1 is (3 − ν)/8. The test of the family (`X_l/T^κ_l` from l = J/2 to J,
change relative to its size) gives 1.3×10⁻³, 4.8×10⁻³, 9.8×10⁻³ and 1.6×10⁻² for κ = 1 at ν = 5 to 11, against 0.95 to
2.1 for κ = ν − 4 (from ν = 7) and κ = ν − 2. So the late orders of every x_m are the background family 1, not the
neighbour μ − 2 (the two coincide only at μ = 3). A second code agrees: from the serial expansion (`amp_flint.Amp`, J =
400) and gamma-function Kummer terms, a fit of harmonic 5's late orders to the families 1, 3 and 5 gives them the sizes
6.36×10⁻⁴, 1.1×10⁻⁹ and, for the older fit's untuned rest, 3.9×10⁻⁴ at l = J (I361-sprite/review). The partner that
cancels the leftover sits in the outside, in the terms of the lower harmonics whose late family is the same 1: at ν = 5
it is the non-class de-mixing (E^(4)[4] − E^cl_1) d1 alone (0.2503 of 0.2503). At ν = 7 (K = 7 run, J = 800) it is
shared among the non-class de-mixing (0.41 + 0.19i), the channel k1 = 4 (0.12 − 0.18i) and the non-class lapse (−0.02 −
0.02i). That is (H2)'s "full de-mixing at every order supplies the partner", seen as a two-level identity.

**What a proof of (H2′) would have to bound.** The explicit part cannot be bounded alone, since its coefficient is
(3 − ν)/8 times the input's late size. One statement that the data support, with ΔR_j/K_ν − r_j = explicit + outside:

> For every odd ν ≥ 5 and every j ≥ max(2ν, 10): \|ΔR_j/K_ν − r_j\| ≤ C₂′ X̄_{ν−2} ν / j², with C₂′ independent of ν,
> where r_j is the interior of the one-step class built from the input's tables.

Given (H1) and B3–B5 for r_j, this is the total's form with the constant C₂′ + Cr, so it is what (★) needs through
route 3, and it asks for the cancellation between the two parts, not for either part. Measured (J = 1600, K = 11):
C₂′ = 1.5×10⁻⁷, 4.7×10⁻¹¹, 1.3×10⁻¹⁴ and 4.0×10⁻¹⁸ over X̄ at ν = 5 to 11, falling, and 2.96, 3.15, 2.96 and
2.63×10⁻⁶ over X̄^late (bounded: s = −0.14, g = 0.83), the same level as §10.7's Ĉ^late. A proof would split it into
(a) the identity: the 1/j coefficients of the explicit and outside parts sum to zero, i.e. the partner's coefficient is
−(κ − λ)/8 × q_κ for each late family κ of the inputs; and (b) the j⁻² remainder of each family, with a ν-uniform
constant. Part (a) is done in §10.9, conditional on its hypothesis (B).

**Forecast, scored** (`I361-sprite/forecast.md`, written before the K = 11 runs). Hits: the total's form holds; a_ν at ν
= 11 (8.77×10⁻⁷ against 8.7×10⁻⁷); Cr_eff (1.50×10⁻¹⁸ against 1.8×10⁻¹⁸); Cr late (7.2×10⁻⁸ against 7.3×10⁻⁸) and its
trend (growing, s = 0.51); f_out (226 against 210); the sum bar; the times (386 s against 7 min at J = 800; 810 s
against 14 min at J = 1600); and the doubling between J = 800 and 1600 (1.54 to 1.90, forecast 1.3 to 2). Misses: the
explicit form at ν = 11 holds at J = 800 (forecast: fails; it fails at J = 1600), so C₂ is defined there at J = 800; and
C₂(J) late at J = 800 is 4.2×10⁻⁴, below the forecast 1.0 to 1.4×10⁻³, whose range contradicted the series it was drawn
from.

**Discrepancies.**

1. §10.7 had read the late family of the inputs as the neighbour μ − 2. The family test above gives 1 at μ = 5, 7, 9,
   and §10.7 now says so.
2. (H2′) as stated in §10.4 does not hold for the explicit part of the real tuned increments, with the class defined
   above. §10.4 now says so.
3. The window rule at J = 800 has no power at ν = 11 for the explicit part either, as for the control (§10.7): the
   O(1/j) part overtakes only between J = 800 and 1600.

**What is not covered.** ν > 11; j beyond 1600; any ω but the physical one; another class (the definition above is one
choice); the head j < j₀; the outside's own split by origin beyond ν = 7 (the dump of the components came with the K = 7
run only); a proof of the coefficient (3 − ν)/8, which is a measured value to four digits.

#### Reproduce

From `solver/proof/` with the venv (python-flint 0.9.0, mpmath 1.3.0), on the sprite (x86-64 Linux, `nice -n 10`):

```
python3 route3_split.py --planted                                   # PASS, exit 0
python3 route3_split.py --planted --mutate=flip_interior            # FAIL, exit 1 (also flip_explicit, flip_outside, nonu)
python3 route3_split.py 9 800 --fit=phys                            # ~3.5 min; PASS, exit 0
python3 route3_split.py 11 800 --fit=phys --dump=F                  # ~6.5 min; PASS
python3 route3_split.py 11 1600 --fit=phys --dump=F                 # ~14 min, 1.5 GB; PASS
python3 route3_split.py 11 1600 --fit=phys --mutate=demix           # FAIL, exit 1
python3 route3_split.py 7 800 --fit=phys --dps=130                  # the parts to the ball radius; PASS
python3 route3_split.py --mechanism=F                               # the tables above, from a dump
```

### 10.9 The 1/j identity of the tuned increments (#361)

Script `solver/proof/route3_partner.py`. Written 2026-12-22 for issue #361. Status words as in AGENTS.md.

**Verdict.** Part (a) of §10.8 holds for every odd ν ≥ 3, as an identity between power series, under two hypotheses on
the inputs' late orders, (A) and (B) below. The coefficient of ρ_j/j in the increment is i(1 − κ)ω q_ν for inputs whose
late family is κ, and it is 0 for κ = 1. Its pieces are not zero one at a time: the explicit part carries −(ν − 3)/8
times the input's late amplitude, exactly, and the outside carries +(ν − 3)/8. The late family κ = 1 follows by
induction on ν from the same lemma.

| claim | status |
|---|---|
| the identity, given the closed forms of 10.9.2 and the tuning relation (10.9.3, step 3) | *proved* by hand, in full |
| the identity at ν = 3 to 11, with f_m symbolic | *checked symbolically* (sympy; four mutations fail) |
| the closed forms against the real tables, ν = 3 to 11, with the 1/j correction fitted | *numerical evidence* |
| the closed forms of 10.9.2 themselves (the terms O(j⁻²), the near-end and de-mixing asymptotics) | *proved* by hand, *conditional* on (A) and (B) |
| (B) for the lapses of order ≥ 4 and for the tuned inputs' own Ss | *proved* by hand in §10.10 (B8, B8s, B9), in the numbers X_m; *numerical evidence* at ν ≤ 11 (§10.10.3) |
| κ = 1 for every tuned input, by induction on ν | *proved* by hand, *conditional* on (A) at the base and (B) at every ν′ ≤ ν |

#### 10.9.1 The lemma

Notation of §1 and §10.8. The target is harmonic ν (odd, ≥ 3) at its first tuned order ν, T = T^ν, K = K_ν. The inputs
are the top-degree tables x_m = d^(m)[m], s_m = s^(m)[m], m = 1, 3, …, ν − 2 (x_1 = d₀T^1, d₀ = −i, s_1 = (2l + 1 +
iω)x_1), and for every even k ≤ ν − 1 the top-degree lapse g^(k)_i = g^(k)[k]_i with its first coefficient g^(k)_1 =
F²^(k)[k]/2 (from `pass_even`: g_1 = e_1/2, e_1 = D_0/4, D_0 = 4F²). With P_k = F²^(k)[k]/(ikω) and E_k = E^(k)[k] of
`theta_series`,

```math
kE_k=-\sum_{m=2,4,\dots}^{k} mP_mE_{k-m},\qquad E_0=1 .
```

There is no ψ term: it multiplies the order-(ν − 2n) table in harmonic ν, which is empty. The increment is
ΔR_j/K = −b_j/T_{j+1} + Σ_m E_{ν−m}(x_{m,j+1}/T_{j+1} − x_{m,j}/T_j), b_j = c_jSs_j + Sd_{j+1} (§1, D_entire.md §6.1).
Write ρ_j = T^1_j/T^ν_j. Then |ρ_j| tends to a positive limit and ρ_{j+1}/ρ_j = a^1_j/a^ν_j = 1 + O(1/j) (B1, B2).

**Hypotheses.**

- **(A) late form of the inputs, one family.** For odd m ≤ ν − 2, x_{m,l} = T^1_l u_m(l) with u_m(l) = q_m + O(1/l) and
  u_m(l + 1) − u_m(l) = O(l⁻²), and s_{m,l} = (2l + 1 + imω)x_{m,l} + O(|T^1_l|).
- **(B) the rest is small.** Call the i = 1 terms of both convolutions (Ss_j, Sd_{j+1}, every channel k) the *near end*,
  and the E-terms the *de-mixing*. Then the other terms, the i ≥ 2 near end, the far end and the interior of every
  channel, together are O(j⁻²) (times ρ), and the i ≥ 2 part of Ss_{m,l} of every input is O(|T^1_l|).

(B) is proved for the one-step class (B3 to B5 of §10.1, whose triples have the factors x_1 and X). For the other
channels (lapses g^(k), k ≥ 4, and the nested lapses) it was assumed here, and §10.10 proves it.

**Lemma.** Under (A) and (B), ΔR_j/K = C_1 ρ_j/j + O(j⁻²) with

```math
C_1 = i\omega\sum_{m=1,3,\dots}^{\nu-2} q_m\big[-kP_k + (1-\nu)E_k\big]_{k=\nu-m},
```

and if the q_m obey the tuning relation Σ_{m ≤ ν′} E_{ν′−m} q_m = 0 for every odd ν′ with 3 ≤ ν′ ≤ ν − 2, then C_1 = 0,
so |ΔR_j/K| = O(j⁻²). For a model whose inputs are all of one family κ and obey the same relation, C_1 = iω Σ_m
q_m[−kP_k + (κ − ν)E_k] = iω(1 − κ) q_ν, where q_ν := −Σ_{m ≤ ν−2} E_{ν−m} q_m.

#### 10.9.2 The 1/j coefficient of each term

All as coefficients of ρ_j/j, per input x_m with k = ν − m.

| term | coefficient | where |
|---|---|---|
| near end i = 1, Ss and Sd, channel k | −2 g^(k)_1 q_m = −iωkP_k q_m | step 1 |
| near end i = 2, both convolutions | 0 | g^(k)_2 s_{m,j−2}/T_{j+1} = O(j⁻²) |
| far end: the outer terms l = 0, j of g_{j+1}, and i near j | 0 | (B) |
| interior, i ≥ 3 | 0 | (B), B3 to B5 for the class |
| nested lapse g^(k′) * e^(k″) | 0: its g_1 is 0, since e_0 = 0 and g_0^(k′) = 0 | `pass_even` |
| class A (k = 2, input X = x_{ν−2}) | −2iωP_2 q_X | |
| class B (k = ν − 1, the pair part, input x_1) | −2F_1 f_{ν−2} q_1 | g_1^pair = F_1 f_{ν−2} |
| channels k = 4 … ν − 3 | −iωkP_k q_{ν−k} | |
| non-class lapse of k = ν − 1 | −(iω(ν − 1)P_{ν−1} − 2F_1 f_{ν−2}) q_1 | its pairs k′ = 3 … ν − 4 |
| de-mixing E_k | iω(1 − ν) E_k q_m | step 2 |
| E_2 q_X and E^cl q_1, E^cl = −2F_1 f_{ν−2}/(i(ν − 1)ω) | iω(1 − ν)(E_2 q_X + E^cl q_1) | |
| the other de-mixing terms | iω(1 − ν)(Σ_{m=3}^{ν−4} E_{ν−m} q_m + (E_{ν−1} − E^cl) q_1) | |

Here F_1 = −i/2, f_m = F^(m)[m] = x_{m,0}/2 (m ≥ 3), and q_1 = 2F_1 = −i. The sum of the first three groups is the
explicit part of §10.8, and the rest is its outside. In closed form the explicit part is C_1^expl = iω(ν − 3)P_2 q_X,
since the two class-B lines cancel. With iωP_2 = F_1²/2 = −1/8 it is −(ν − 3)/8 · q_X, which is §10.8's (3 − ν)/8, now
exact. The outside carries the opposite, +(ν − 3)/8 · q_X, since C_1 = 0.

#### 10.9.3 The proof

*Step 1, the near end.* c_j = (2j + 2 + iνω)/(4(j + 1)) = ½ + O(1/j). By (A), s_{m,j−1} = (2j − 1 + imω)x_{m,j−1} +
O(|T^1_{j−1}|) = 2jT^1_{j−1}(q_m + O(1/j)), and T^1_{j−1} = T^1_j/a^1_{j−1} with a^1_{j−1} = j + O(1). So c_j s_{m,j−1}
= T^1_j(q_m + O(1/j)), and x_{m,j} = T^1_j(q_m + O(1/j)). With T_{j+1} = a^ν_j T_j and a^ν_j = j + O(1), the i = 1 terms
of channel k are −2g^(k)_1 q_m ρ_j/j + O(j⁻²).

*Step 2, the de-mixing.* x_{m,l}/T_l = ρ_l u_m(l). So x_{m,j+1}/T_{j+1} − x_{m,j}/T_j = (ρ_{j+1} − ρ_j)u_m(j+1) +
ρ_j(u_m(j + 1) − u_m(j)) = ρ_j (a^1_j − a^ν_j)/a^ν_j · (q_m + O(1/j)) + O(j⁻²). Since a^κ_j = (j + α_κ)(j + β_κ)/(j + 1)
and α_κ + β_κ = 3/2 + iκω, a^1_j − a^ν_j = iω(1 − ν) + O(1/j). So the de-mixing of input m is iω(1 − ν)E_k q_m ρ_j/j +
O(j⁻²).

*Step 3, the tuning relation.* For a tuned ν′ ≥ 3, R_j → 0, and R_j/K_{ν′} = (x_{ν′,j} + Σ_{m<ν′} E_{ν′−m}
x_{m,j})/T^{ν′}_j. Dividing by ρ^{(ν′)}_j = T^1_j/T^{ν′}_j (bounded and bounded away from 0) and using (A) for x_{ν′}
too, which 10.9.4 shows by induction, the limit gives q_{ν′} + Σ_{m<ν′} E_{ν′−m} q_m = 0. (This is how the amplitude of
a tuned input is fixed by the lower ones.) Define the series P(ε) = Σ P_kε^k, E(ε) = Σ E_kε^k, Q(ε) = Σ q_mε^m, in ε, k
even, m odd, with q_1 = −i and q_ν := −Σ_{m<ν} E_{ν−m} q_m.

- (i) E = e^{−P}. The coefficient of ε^k in εE′ is kE_k, and in εP′E it is Σ mP_mE_{k−m}. So εE′ = −εP′E with E_0 = 1.
- (ii) QE = q_1 ε. The coefficient of ε^ν, ν odd ≥ 3, is Σ_{m≤ν} E_{ν−m}q_m = 0 by the definition of q_ν, and that of ε
  is q_1. Even coefficients vanish by parity. So Q = q_1 ε G with G = e^P = Σ G_nε^n, and q_ν = q_1 G_{ν−1}.
- (iii) The sum. For κ = 1 write C_1/(iω) = −Σ_{m≤ν−2} q_m kP_k + (1 − ν)Σ_{m≤ν−2} q_m E_k. The first is minus the ε^ν
  coefficient of Q·εP′, and Q·εP′ = q_1 ε² P′ e^P = q_1 ε² G′, whose ε^ν coefficient is q_1(ν − 1)G_{ν−1} = (ν − 1)q_ν.
  The second sum is (the ε^ν coefficient of QE) − q_νE_0 = −q_ν. So C_1/(iω) = −(ν − 1)q_ν + (ν − 1)q_ν = 0. With κ in
  place of 1 the second sum carries (κ − ν) in place of (1 − ν), and C_1 = iω(1 − κ)q_ν. ∎

The structural reason is the one the task named. The lapse's first coefficient is the harmonic-weighted P (g_1 =
(ikω/2)P_k), the de-mixing is the same P through e^{−P}, and the partner of Q·εP′ is a total derivative, ε²(e^P)′, of
the series that the tuning makes equal to q_1ε/E. The shift by one in ε² against ε is the 1 in (1 − κ), so the families
κ = 1 and only they cancel.

*A check by hand at ν = 5.* P_2 = F_1²/(2iω) = i/(8ω), E_2 = −P_2, q_1 = −i, q_3 = −E_2q_1 = 1/(8ω). P_4 is the pair
part alone, so E_4 − E^cl = P_2²/2. The explicit part is iω(5 − 3)P_2 q_3 = −q_3/4 (the class-B lines cancel). The
outside is the non-class de-mixing alone, iω(1 − 5)(P_2²/2)q_1 = −2iωP_2² q_1 = i q_1/(32ω) = 1/(32ω) = q_3/4. They sum
to 0.

#### 10.9.4 The late family of the tuned inputs

**Proposition.** Assume (B) for every odd ν′ with 3 ≤ ν′ ≤ ν and that the tuned multipliers vanish: R^{(ν′)}_j → 0. Then
(A) holds for x_{ν′} with κ = 1 and q_{ν′} = −Σ_{m<ν′} E_{ν′−m} q_m, for every odd ν′ ≤ ν.

*Proof.* By induction on ν′. Base: x_1 = d₀T^1, so u_1 = d₀ and s_1 = (2l + 1 + iω)x_1 exactly. Step: (A) holds for m <
ν′ by the induction hypothesis, so the lemma gives |ΔR^{(ν′)}_j/K| = O(j⁻²), and R^{(ν′)}_j/K = −Σ_{i≥j} ΔR_i/K = O(1/j)
because R_j → 0 (the sum converges). From R/K = (x_{ν′,j} + Σ E x_{m,j})/T^{ν′}_j,

```math
u_{\nu'}(j) = \frac{x_{\nu',j}}{T^1_j} = -\sum_{m<\nu'} E_{\nu'-m}\,u_m(j) + \frac{R_j/K}{\rho_j} .
```

The last term is O(1/j), so u_{ν′} → q_{ν′} = −Σ E q. Its difference is (ΔR_j/K)/ρ_{j+1} + (R_j/K)(1/ρ_{j+1} − 1/ρ_j) =
O(j⁻²) + O(1/j)·O(1/j). So u_{ν′}(j + 1) − u_{ν′}(j) = O(j⁻²). Finally s_{ν′,l} = (2l + 1 + iν′ω)x_{ν′,l} − Ss_{ν′,l}
with Ss = O(|T^1_l|) by (B). ∎

Why the induction works: a tuned harmonic's own family ν′ cannot be present at amplitude above O(1/j), since R_j → 0
removes it (|T^{ν′}_j/T^1_j| is bounded and bounded away from 0, so one family cannot hide behind another), and what is
left of x_{ν′} is minus the de-mixing of lower harmonics, which are family 1 by induction. The same argument with a
family κ ≠ 1 and no source gives Q^{(κ)}E = 0, hence Q^{(κ)} = 0: no other family can be present at leading order. This
is the reading of §5 item 1 turned into a statement, and it reproduces the measured q_m (below).

The assumptions, all of them: (1) (A) at the base, which holds exactly; (2) (B) at every ν′ ≤ ν; (3) the multipliers of
the tuned harmonics vanish exactly. The tuned f of the runs carries a fit error (at most 5×10⁻²⁹ of f, §10.7), which
leaves a Kummer input of the harmonic's own family, of that size. (4) The convergence of Σ ΔR_i, which is the lemma with
(B). (5) Real ω (|ρ| bounded away from 0 and ∞, B2). Nothing else.

#### 10.9.5 The checks

`python3 route3_partner.py --symbolic 11` (11 s). sympy, with f_1, f_3, …, f_9 and ω symbols. For each ν = 3 to 11 it
forms the closed forms of 10.9.2 with E and q from their recursions and finds:

- the total C_1 is 0;
- the explicit part is iω(ν − 3)P_2 q_X;
- with κ symbolic, C_1(κ) = iω(1 − κ)q_ν;
- q_ν = q_1[ε^{ν−1}]e^P.

Exit 0. The mutations make it fail, exit 1 each: `near` (−2g_1 × 3/2), `demix` (E × 3/2), `chan` (the channels
dropped; it fails from ν = 7, where the first channel appears), `kappa` (κ = 3 in the de-mixing).

`python3 route3_partner.py --dump F` reads a `route3_split.py --dump=F` file. f_m is x_{m,0}/2 of the dump, with no fit.
It compares R^P_j = jP_j/(X_j/T^ν_j) with C_1^P/q_X. The limit R_∞ is from a 3-point exact solve of R(j) = R_∞ + r_1/j +
r_2/j² (mpmath) at j = J/4, J/2, J − 2, and R(j₂), R(j₃) are printed so that the two j can be compared. The rules were
written into the docstring before the dumps were read: pass at |R_∞ − predicted| ≤ 0.01 S_ν, S_ν = max((ν − 3)/8, 1/8),
and at 10⁻³ for the late amplitudes. All pass.

| dump | rows | worst \|R_∞ − predicted\|/S_ν | worst relative error of q_m | mutations (near, demix, chan, kappa) |
|---|---|---|---|---|
| K = 7, J = 800 | 21 | 1.09×10⁻⁴ | 2.75×10⁻⁶ | exit 1 each |
| K = 9, J = 800 | 28 | 2.76×10⁻⁴ | 4.72×10⁻⁶ | |
| K = 11, J = 800 | 20 | 4.4×10⁻⁴ | 5.72×10⁻⁶ | |
| K = 11, J = 1600 | 20 | 5.53×10⁻⁵ | 6.32×10⁻⁷ | exit 1 each (6 to 14 rows fail) |

The K = 7 and K = 9 dumps carry the outside's components. R_∞ of each group against the closed form (C_1^P/q_X):

| ν | group | predicted | R_∞ | R(j₂) | R(j₃) |
|---|---|---|---|---|---|
| 5 | explicit | −0.25 | −0.25 − 1.4×10⁻⁵i | −0.24981 + 0.011941i | −0.25002 + 0.0059862i |
| 5 | outside = de-mixing | 0.25 | 0.25 + 6×10⁻⁶i | 0.25056 − 0.0076i | 0.25033 − 0.0038i |
| 7 | channel k = 4 | 0.12189 − 0.18369i | 0.12192 − 0.1837i | 0.10953 − 0.18454i | 0.11568 − 0.18426i |
| 7 | non-class lapse | −0.02174 − 0.019047i | −0.021746 − 0.019049i | −0.020001 − 0.016573i | −0.020884 − 0.017778i |
| 7 | de-mixing | 0.39985 + 0.20274i | 0.39982 + 0.20279i | 0.41304 + 0.17859i | 0.40674 + 0.1908i |
| 9 | channels k = 4, 6 | 0.14659 − 0.34056i | 0.14665 − 0.34061i | 0.1211 − 0.33584i | 0.13366 − 0.33854i |
| 9 | non-class lapse | −0.029114 + 0.0025568i | −0.029126 + 0.0025677i | −0.024647 + 0.0033924i | −0.026846 + 0.0030414i |
| 9 | de-mixing | 0.63253 + 0.338i | 0.63247 + 0.3382i | 0.65615 + 0.28464i | 0.64522 + 0.3116i |

(ν = 5 and 7 from the K = 7 run at J = 800, j = 400, 798; ν = 9 from the K = 9 run at J = 800.) The raw R(j) is off by
about r_1/j, with |r_1| from 0.5 to 33 over the groups and ν, which halves from j₂ to j₃. The total and the interior
extrapolate to 0: |R_∞| of the total is at most 1.4×10⁻⁴ at J = 800 and 1.8×10⁻⁵ at J = 1600, and of the interior at
most 2.7×10⁻⁵ and 3.3×10⁻⁶ (S_ν ≥ 0.125). The values in §10.8 (0.2503; 0.41 + 0.19i, 0.12 − 0.18i, −0.02 − 0.02i) are
R(j₃) of this table, so they are the closed forms' values up to the 1/j correction.

Each number is one computed value: a prediction from the dump's own f_m, or the exact solve of three values. Nothing
here is an error bar. The ± bars of the pass rules are bars on |R_∞ − predicted|, an estimator range of the
extrapolation, not an enclosure.

#### 10.9.6 What remains of (H2′)

The identity (a) is done, for every ν, given (A) and (B). What remains:

1. **(B), beyond the one-step class: done in §10.10.** B8 (the lapses, |g^(k)_i| ≤ G_k t_{i−1}/i), B8s (Ss and s) and B9
   (the rest of Ss_j and Sd_{j+1}) prove it at the first tuned order for every odd ν ≥ 3, with constants in the numbers
   X_m = sup_l |x_{m,l}|/t_l of the lower inputs, which §10.9.4's induction makes finite. The grouping of B5 is not
   needed for products of r ≥ 3 factors, since a lapse is a convolution of two sequences. What stays assumed is in
   §10.10.4: the model of §10.8, real ω, and the exact vanishing of the tuned multipliers.
2. **(b), the j⁻² remainder with a ν-uniform constant: open.** After the lemma the increment is ρ_j (C_2/j² + …). C_2
   collects the i = 2 near end, the far end, the 1/j corrections of u_m (q′_m, which the tuning relation also fixes
   order by order), and the interior. §10.10.5 bounds the first, second and last, as C^rest_ν: it falls with ν in
   absolute units and in (H2′)'s own unit, over ν X̄_{ν−2} (×0.012 per step of 2 over ν = 5 to 13, §10.11, *numerical
   evidence*). Only over the late envelope ν X̄^late does it grow, like e^{3.2ν}. The q′_m part (the i = 1 and de-mixing
   O(j⁻²) terms) is bounded in §10.12, under its hypotheses (E1), (E2). §10.8's measured late constant, 2.6 to 3.2×10⁻⁶
   over ν = 5 to 11, is bounded.
3. The first tuned order only. At later orders the ψ term and the log j powers of D_entire.md §6.6 enter, and the late
   families carry powers of log j, so (A) is not the right form.
4. The head j < 2ν, and ν > 11 for the numbers. The lemma and the proposition do not use a bound on ν.

The cheaper statement that the lemma supports is §10.8's: the explicit and outside parts together are O(j⁻²) with a
constant bounded by the j⁻² terms of the same list, so that part (b) is the only open piece of (H2′), (B) being proved
in §10.10.

#### Reproduce

From `solver/proof/` with the venv, on the sprite (x86-64 Linux, `nice -n 10`). The dumps are those of `route3_split.py
… --dump=F` (K = 7 and 9 at J = 800 with the components, K = 11 at J = 800 and 1600), in the raw-data repository.

```
python3 route3_partner.py --symbolic 11                 # 11 s; PASS, exit 0
python3 route3_partner.py --symbolic 11 --mutate=near   # FAIL, exit 1 (also demix, chan, kappa)
python3 route3_partner.py --dump dump_K7_J800.json      # < 1 s; PASS, exit 0
python3 route3_partner.py --dump dump_K11_J1600.json    # PASS, exit 0
python3 route3_partner.py --dump dump_K11_J1600.json --mutate=kappa   # FAIL, exit 1 (also near, demix, chan)
```

### 10.10 Hypothesis (B) for every tuned order, with constants (#361)

Script `solver/proof/route3_rest.py`. Written 2026-12-22 for issue #361. Status words as in AGENTS.md.

**Verdict.** (B) of §10.9.1 holds for every odd ν ≥ 3 at the first tuned order. It is *proved* by hand, with explicit
constants, in the numbers X_m = sup_l |x_{m,l}|/t_l of the lower inputs (m ≤ ν − 2), where t_l = |T^1_l|. The
convolution lemma closes under iteration, and every lapse obeys |g^(k)_i| ≤ G_k
t_{i−1}/i with G_k a polynomial in the X_m (B8). The power of i is the 1/(2i) of `pass_even`. No term of Ss_j or
Sd_{j+1} fails to fit. Two choices decide the quality of the constants, not the truth of the lemma: the i = 1 term of a
lapse is bounded apart (|g_1| ≤ γ_k, without the factor τ = 2 + t₁ of the convolution lemma), and the bound of s keeps
the X part and the Ss part apart. B9 then bounds the rest. The induction of §10.9.4 then closes with no hypothesis on
the inputs' late orders. It uses the model, real ω and the exact vanishing of the tuned multipliers (10.10.4). The
constant of part (b) is a different matter, and it depends on the unit (10.10.5):

- in absolute units C^rest_ν falls with ν (e^{−4.3ν} over ν = 3 to 11), and without the weight ρ̄_ν it falls like
  0.85^ν;
- in the unit of (H2′), over ν X̄_{ν−2} with X̄ the sup of §10.4, it falls ×0.012 per step of 2 over ν = 5 to 13
  (§10.11);
- over the late envelope, ν X̄^late_{ν−2}, it grows like e^{3.2ν} over ν = 5 to 11, from 1.1 to 2.9×10⁸, while the true
  increments at j ≥ J/2 stay flat at 3.0 to 3.5×10⁻⁶. So B9 does not describe the late increments by the late inputs,
  which (H2′) does not ask.

| claim | status |
|---|---|
| B8, B8s, B9 (10.10.1), given Lemma C and the sups of 10.10.2 | *proved* by hand |
| the sups Θ, B_a, B_b, c_S, and the grouped bound they use | *certified* (arb, `route3_rest.py`) |
| G_k of B8 is the series of τΓ/(1 − c_SτΓ), k ≤ 10 | *checked symbolically* (two mutations fail) |
| B8, B8s, B9 against the tables, ν = 3 to 11, every i or j ≤ 800 | *numerical evidence*: no violation |
| κ = 1 and ΔR_j/K_ν = O(j⁻²) for every tuned input, by §10.9.4's induction | *proved* by hand, *conditional* on 10.10.4's list |
| C^rest_ν falls with ν in absolute units | *numerical evidence* to ν = 11; *conditional* on X_m ≤ 3^{1−m} beyond |
| C^rest_ν/(ν X̄_{ν−2}), the unit of (H2′), falls with ν | *numerical evidence* to ν = 13 (10.11); not proved for every ν |

#### 10.10.1 The lemmas

**Setting.** ν odd ≥ 3, the first tuned order (ν, ν). The inputs are the top-degree tables of §10.9.1: x_m = d^(m)[m],
s_m = s^(m)[m] for odd m ≤ ν − 2, and the lapses g^(k), e^(k) of every even k ≤ ν − 1. By `pass_even` and `pass_odd` of
`amp_flint.py` (top degree only: harmonic k at order k comes from two top-degree factors of the same sign),

```math
e^{(k)}_i=\tfrac14\sum_{k_1\ \rm odd}(x_{k_1}*x_{k-k_1})_{i-1},\qquad
g^{(k)}_i=\frac1{2i}\Big(e^{(k)}_i+\sum_{k_1=2,4,\dots}^{k-2}(g^{(k_1)}*e^{(k-k_1)})_i\Big),\qquad e_0=g_0=0,
```

```math
s_{m,l}=(2l+1+im\omega)x_{m,l}-\mathrm{Ss}_{m,l},\qquad \mathrm{Ss}_{m,l}=\sum_{k\ \rm even<m}\sum_{i=1}^{l}g^{(k)}_i\,s_{m-k,l-i}.
```

The rest of ΔR_j/K_ν is every term of Ss_j and Sd_{j+1} except the i = 1 ones,

```math
\mathrm{rest}_j=-\frac1{T^\nu_{j+1}}\sum_{k}\Big[c_j\sum_{i=2}^{j}g^{(k)}_i s_{\nu-k,j-i}+\sum_{i=2}^{j+1}g^{(k)}_i x_{\nu-k,j+1-i}\Big].
```

Notation: t_l = |T^1_l|, r_m = t_{m+1}/t_m, τ = 2 + t₁, X_m = sup_l |x_{m,l}|/t_l (finite: 10.10.4), ρ_j = T^1_j/T^ν_j.

- **Lemma C** (D_entire.md §6.3, log-convexity of t_l on l ≥ 1, *proved* there). Σ_{l=0}^{n} t_l t_{n−l} ≤ τ t_n for n ≥
  0, so the interior Σ_{l=1}^{n−1} t_l t_{n−l} ≤ t₁ t_n for n ≥ 2. (Checked here in arb for n ≤ 3000: the interior sum
  is at most 0.673 t₁t_n.)
- **B1, B2** of §10.1: r_m ≥ m + ½, r_m increasing for m ≥ 1, and |ρ_j| non-increasing in j.

**B8 (the lapses).** For even k ≤ ν − 1 let γ_k = ⅛ Σ_{k₁ odd} X_{k₁}X_{k−k₁} and
G_k = τγ_k + c_S τ Σ_{k₁=2,4,…}^{k−2} G_{k₁} γ_{k−k₁}, c_S = sup_{i≥2} t_{i−1}⁻¹ Σ_{a=1}^{i−1} t_{a−1}t_{i−1−a}/a. Then

```math
|g^{(k)}_1|\le\gamma_k,\qquad |g^{(k)}_i|\le G_k\,\frac{t_{i-1}}{i}\quad(i\ge1).
```

G_k is a polynomial in X_1, …, X_{k−1} with nonnegative coefficients, the series of τΓ/(1 − c_SτΓ), Γ(ε) = ⅛(Σ X_mε^m)²
(*checked symbolically*, k ≤ 10).

*Proof.* Induction on k. (i) By Lemma C, |(x_{k₁}*x_{k₂})_n| ≤ X_{k₁}X_{k₂} τ t_n. So |e_i| ≤ 2τγ_k t_{i−1} for i ≥ 1,
and at i = 1 exactly |e_1| ≤ 2γ_k, since there is no convolution at n = 0. (ii) |g_1| = |e_1|/2 ≤ γ_k, as the nested sum
starts at i = 2 (g_0 = e_0 = 0). (iii) For the nested terms, |g^{(k₁)}_a| ≤ G_{k₁}t_{a−1}/a and |e^{(k₂)}_{i−a}| ≤
2τγ_{k₂}t_{i−a−1}, so
|Σ_{a=1}^{i−1}g_a e_{i−a}| ≤ 2τ c_S G_{k₁}γ_{k₂} t_{i−1}, by the definition of c_S. (iv) Dividing by 2i gives G_k t_{i−1}/i. ∎ (*proved*)

The power of i is the one in the prefactor 1/(2i) of `pass_even`. The nested term gains a further 1/r_{i−2} from t_{i−2}
≤ t_{i−1}/r_{i−2}, which c_S absorbs. The ψ and E_k factors are not in the lapses: they
multiply the lower tables in the de-mixing and ψ terms, and the lapses are built from the x_m alone.

**B8s (Ss and s).** Put ς₁ = 0 and, for odd m ≥ 3, with m′ = m − k and W = m′ω,

```math
\varsigma_m=\sum_{k=2,4,\dots}^{m-1}\Big\{X_{m'}\big[\gamma_k(2+W/r_1)+G_k(B_a+WB_b)\big]+\varsigma_{m'}\big[\gamma_k/r_1+G_kB_b\big]\Big\},
```

B_a = sup_{l≥2} t_l⁻¹ Σ_{i=2}^{l} t_{i−1}t_{l−i}(2(l−i)+1)/i and B_b = the same sum without (2(l−i)+1). Then for every l
≥ 0

```math
|\mathrm{Ss}_{m,l}|\le\varsigma_m t_l,\qquad |s_{m,l}|\le\big((2l+1+m\omega)X_m+\varsigma_m\big)t_l .
```

*Proof.* The second follows from the first and the definition of s. The first is by induction on m: Ss_{m,l} uses
s_{m′,·} of lower m′ only. The i = 1 term is |g_1||s_{m′,l−1}| ≤ γ_k[(2l−1+W)X_{m′} + ς_{m′}]t_{l−1}, and t_{l−1}/t_l =
1/r_{l−1} with (2l−1)/r_{l−1} ≤ 2 (B1) and 1/r_{l−1} ≤ 1/r₁ (r₀ > r₁ and r increasing). The terms i ≥ 2 use B8 and the
definitions of B_a, B_b. ∎ (*proved*)

**B9 (the rest).** Let κ ≥ 1, J₀ ≥ 10, j₀ = max(κν, J₀), c̄ = ½ + ω/(4κ), and

```math
\Lambda_\nu=\sum_{k=2,4,\dots}^{\nu-1}G_k\Big[\bar c\big(\Theta_sX_{\nu-k}+\Theta_v\varsigma_{\nu-k}\big)+\Theta_dX_{\nu-k}\Big],
```

with Θ_s = sup_{j≥J₀}(j²U_j + (ω/κ) j³V′_j), Θ_v = sup_{j≥J₀} j²V′_j, Θ_d = sup_{j≥J₀} j²V_j and

```math
U_j=\sum_{i=2}^{j}\frac{t_{i-1}t_{j-i}(2(j-i)+1)}{i\,t_{j+1}},\quad V'_j=\sum_{i=2}^{j}\frac{t_{i-1}t_{j-i}}{i\,t_{j+1}},\quad V_j=\sum_{i=2}^{j+1}\frac{t_{i-1}t_{j+1-i}}{i\,t_{j+1}} .
```

Then for every j ≥ j₀

```math
|\mathrm{rest}_j|\le|\rho_{j+1}|\frac{\Lambda_\nu}{j^2}\le C^{\rm rest}_\nu\frac1{j^2},\qquad C^{\rm rest}_\nu=\bar\rho_\nu\Lambda_\nu,\quad\bar\rho_\nu=|\rho_{j_0}|.
```

*Proof.* |T^ν_{j+1}| = t_{j+1}/|ρ_{j+1}|, an identity, and |ρ_{j+1}| ≤ |ρ_{j₀}| by B2(i). By B8 and B8s each channel (k,
m = ν − k) gives at most G_k|ρ_{j+1}|[|c_j|(X_m(U_j + mωV′_j) + ς_mV′_j) + X_mV_j]. Now |c_j| ≤ ½ + νω/(4(j+1)) ≤ c̄ and
mω/j ≤ ω/κ for j ≥ κν. ∎ (*proved*, given the sups of 10.10.2)

#### 10.10.2 The constants

`python3 route3_rest.py --consts` (arb, 128 bits, ω = 2π/1.64389375 as a ball, κ = 2, J₀ = 10; seconds). Upper ends
rounded up, and r₁ the lower end rounded down, since it is divided by:

| constant | value | what it is |
|---|---|---|
| t₁ = r₀ | 4.2607101 | |
| τ = 2 + t₁ | 6.2607101 | Lemma C |
| r₁ | 3.3602289 | smallest r_m (r₀ > r₁, r_m increasing for m ≥ 1) |
| c̄ = ½ + ω/(4κ) | 0.97776699 | bound of \|c_j\| for j ≥ κν |
| c_S | 0.52728949 | B8's nested sup (exact for i ≤ 60, then 1 + t₁/2 + 1/(i − 1) over r_{i−2}) |
| B_a, B_b | 1.0975310, 0.27189523 | B8s |
| Θ_s | 15.741172 | j²U_j + (ω/κ) j³V′_j |
| Θ_v | 0.51984879 | j²V′_j |
| Θ_d | 4.3798677 | j²V_j |

Each sup is the larger of two parts. For j ≤ 60 (B_a, B_b, c_S: l, i ≤ 60) it is the exact sum in arb. Beyond, it is the
grouped bound of D_entire.md §6.3 and B5: the terms i = 2, 3, then 4 ≤ i ≤ n − 3 (n − 6 terms, each at most the i = 4
one, since t_a t_{n−1−a} is log-convex in a ≥ 1 with ratio r_a/r_{n−2−a}), then i = n − 2, n − 1, n. Every t_{n−q}/t_M
is bounded by ∏(M − p + ½)⁻¹ (B1). The result is evaluated as an interval in x = 1/j on the dyadic ranges [60·2^s,
60·2^{s+1}] and the tail [60·2^{14}, ∞), where each term is x^e times a ratio of products of (1 + cx), e ≥ 0 by
construction (an assertion in `grouped`). The leading behaviour is that of the near end i = 2 and, in V′ and V, the far
end: j²U_j → t₁, and j³V′_j, j²V_j → t₁/2 + 1.

Checks of these (rule 4; all pass): Lemma C for n ≤ 3000, worst interior sum 0.673 t₁t_n; the grouped bound is at least
the exact sum for each of the five sums at every j = 10 to 400, the worst exact/grouped being 0.990 (so the grouping is
tight there, and the check can fail: `--mutate=group` drops the interior term and fails it); U_2, V′_2, V_2 and the l =
2 term of B_a equal their closed forms in r₀, r₁, r₂ (the smallest cases); the three limits above at j = 20000 to 50/j.
The first run of this check had the limits of V′ and V as t₁/2: the hand limit had missed the far-end terms i = j, j + 1
(each 1/(j·r r)), and the check found it. `--mutate=tau2` (τ = 2) fails Lemma C.

**By hand, ν = 3 and 5.** At ν = 3 the only input is x_1 = d₀T^1, X_1 = 1, and g^(2)_1 = −1/8 exactly, so γ_2 = 1/8 and
|g_1|/γ_2 = 1; G_2 = τγ_2 = 0.78259, and g^(2)_2 = −T^1_1/8, of size t₁/8 against G_2t₁/2. At ν = 5, γ_4 = X_3/4 =
0.026734, G_4 = τγ_4 + c_Sτ G_2γ_2 = 0.16738 + 0.32295 = 0.49033, and the table has |g^(4)_1|/γ_4 = |x_{3,0}|/X_3 =
0.0802. Then Λ_3 = G_2(c̄Θ_s + Θ_d) = 0.78259 × 19.771 = 15.473, ρ̄_3 = |ρ_{10}| = 1.576×10⁻⁴, and C^rest_3 =
2.4386×10⁻³, so at j = 10 the bound is 2.4×10⁻⁵ against the table's rest of 1.1×10⁻⁶ (ratio 0.046).

#### 10.10.3 The checks against the exact recursion

`python3 route3_rest.py 11 800 --fit=phys` (amp_flint_par, phys fit, 640 bits, mp at 60 digits for the comparisons; 6.2
min). The tables x_m, s_m, g^(k) are the real tuned ones. The constants X_m are the maxima over l ≤ 800 of
|x_{m,l}|/t_l. They are attained (m ≥ 3) at l = 3 to 6, and the late values are lower by 3 to 470, so J = 800
does not move them.

| m | X_m | Σ_m = max \|s_{m,l}\|/((2l + 1 + mω)t_l) | ς_m (B8s) | max \|Ss_{m,l}\|/t_l, table |
|---|---|---|---|---|
| 1 | 1 | 0.997621 | 0 | 2×10⁻⁵⁸ |
| 3 | 0.106935 | 0.0519778 | 2.0644 | 0.5082 |
| 5 | 0.0109449 | 0.00456611 | 2.0727 | 0.1044 |
| 7 | 9.80581×10⁻⁴ | 3.67204×10⁻⁴ | 1.7594 | 0.01466 |
| 9 | 7.65556×10⁻⁵ | 2.62635×10⁻⁵ | 1.4689 | 0.001583 |

**B8.** No violation at any i = 1 to 800 for k = 2 to 10. Worst |g_i|·i/(G_k t_{i−1}) and worst |g_1|/γ_k:

| k | γ_k | G_k | worst \|g_1\|/γ_k | worst ratio (at i) |
|---|---|---|---|---|
| 2 | 0.125 | 0.78259 | 1.0 | 0.5684 (4) |
| 4 | 0.026734 | 0.49031 | 0.0802 | 0.2003 (5) |
| 6 | 0.0041656 | 0.29747 | 0.006609 | 0.04745 (6) |
| 8 | 5.3774×10⁻⁴ | 0.18015 | 5.843×10⁻⁴ | 0.008575 (7) |
| 10 | 6.0327×10⁻⁵ | 0.1091 | 5.574×10⁻⁵ | 0.001263 (8) |

**B8s.** No violation at any l = 0 to 800: the worst |Ss|/(ς_m t_l) is 0.246, 0.0504, 0.00833 and 0.00108 at m = 3 to 9,
and the worst |s|/(((2l + 1 + mω)X_m + ς_m)t_l) is 0.299, 0.0539, 0.00772 and 8.5×10⁻⁴.

**B9.** No violation at any j with max(2ν, 10) ≤ j ≤ 799, against C^rest_ν/j², against the table version with Σ_m, and
against the sharper |ρ_{j+1}|Λ_ν/j² (last ratio column):

| ν | j₀ | ρ̄_ν | Λ_ν | C^rest_ν | C^rest_ν with Σ_m | worst actual/C^rest (at j) | worst actual/(\|ρ_{j+1}\|Λ_ν/j²) | true sup j²\|ΔR_j/K_ν\|, j ≥ j₀ | over [J/2, J) |
|---|---|---|---|---|---|---|---|---|---|
| 3 | 10 | 1.576×10⁻⁴ | 15.473 | 2.4386×10⁻³ | 2.4341×10⁻³ | 0.04595 (10) | 0.06124 | 8.056×10⁻⁵ | 6.074×10⁻⁶ |
| 5 | 10 | 1.618×10⁻⁷ | 12.170 | 1.9692×10⁻⁶ | 1.7263×10⁻⁶ | 0.003621 (10) | 0.006745 | 5.611×10⁻⁹ | 5.852×10⁻¹² |
| 7 | 14 | 3.273×10⁻¹¹ | 8.4263 | 2.7577×10⁻¹⁰ | 2.155×10⁻¹⁰ | 1.275×10⁻⁴ (14) | 3.88×10⁻⁴ | 1.402×10⁻¹⁴ | 1.573×10⁻¹⁸ |
| 9 | 18 | 6.078×10⁻¹⁵ | 5.8405 | 3.5499×10⁻¹⁴ | 2.4302×10⁻¹⁴ | 4.208×10⁻⁶ (18) | 1.58×10⁻⁵ | 4.348×10⁻²⁰ | 2.919×10⁻²⁵ |
| 11 | 22 | 1.079×10⁻¹⁸ | 4.1382 | 4.4651×10⁻¹⁸ | 2.6135×10⁻¹⁸ | 1.144×10⁻⁷ (22) | 5.174×10⁻⁷ | 1.723×10⁻²⁵ | 4.592×10⁻³² |

(C^rest is the a-priori one, built from X_m alone. The "true sup" is j²|ΔR_j/K_ν| of `route3_tuned`'s exact R_j, the
whole increment, not the rest; it is not divided by ν or X̄.) The worst ratio of B9 is at j = j₀ every time: the bound
is tightest where ρ̄_ν is the actual weight.

**Controls** (K = 7, J = 200, each exits 1): `--mutate=plant` adds 3× the B9 bound at five j per ν (five violations at
each of ν = 3, 5, 7); `Gsmall` (G_k/100) fails B8, B8s and B9; `thsmall` (Θ/100) fails B9 at ν = 3; `gam` (γ_k/2) fails
B8. `--symbolic` with `cS` (c_S/3) or `nested` (the nested term dropped) fails at k = 4 and above, exit 1.
`--growth --mutate=theta` (θ = 1/10, below the measured X_m) fails its assertion, exit 1.

#### 10.10.4 What is proved, and what is still assumed

**Claim.** Fix an odd ν ≥ 3. Assume (1) the model: at the first tuned order only the top-degree tables reach harmonic ν,
there is no ψ term, and they obey the recursions of 10.10.1 (§10.8's reduction; the harmonic of a product is at most the
sum of the harmonics, with equality only for the top degrees); (2) real ω, with r_m increasing for m ≥ 1 (D_entire.md
§6.3, proved in Lean at the physical ω); (3) the tuned multipliers vanish exactly, R^{(ν′)}_j → 0 for every odd 3 ≤ ν′ ≤
ν, the constant f of each tuned harmonic being the exact one. Then for every odd ν′ ≤ ν: X_{ν′−2} < ∞, (B) holds with
the constants of 10.10.1, x_{ν′} has the late form (A) with κ = 1 and q_{ν′} = −Σ E_{ν′−m}q_m, and ΔR^{(ν′)}_j/K =
O(j⁻²).

*Proof.* Induction on ν′, the induction of §10.9.4 with its hypothesis (B) now proved. Base: x_1 = d₀T^1, u_1 = d₀, X_1
= 1, and s_1 = (2l + 1 + iω)x_1 exactly. Step: (A) and X_m < ∞ hold for m < ν′ by hypothesis. B8, B8s and B9 give (B) at
ν′, using nothing else. The lemma of §10.9.1 with the tuning relation of §10.9.3 gives C_1 = 0, so ΔR_j/K = O(j⁻²); the
sum converges, R_j/K = −Σ_{i≥j}ΔR_i/K = O(1/j) since R_j → 0, and §10.9.4's two lines give u_{ν′}(j) → q_{ν′} with u(j +
1) − u(j) = O(j⁻²). Since u_{ν′} converges, X_{ν′} = sup_l|u_{ν′}(l)| is finite, and Ss_{ν′,l} = O(t_l) is B8s. ∎
(*proved*, *conditional* on (1) to (3))

What this does not give. The O-constants of the near end i = 1 and of the de-mixing are not made explicit: they carry
the 1/l corrections of the u_m, which the induction makes finite but does not bound. So C^rest_ν is a part of the C₂ of
(H2′), not all of it (10.10.5). The head j < 2ν, and the ψ term and log j powers of the later orders (§10.9.6 item 3),
are untouched. (2)'s monotonicity of r_m is also asserted in arb for m ≤ 200 by `--consts`. (1) is the note's reading of
the code. §10.9.4's induction used (B) at every ν′ ≤ ν, and (B) at ν′ used X_m for m ≤ ν′ − 2 only; that is why the
order closes.

#### 10.10.5 Part (b): how C^rest_ν depends on ν

**Forecast** (`forecast.md` of folder I361-sprite, written before the runs): C^rest_ν falls with ν, without growth,
since G_k ~ ε*^{−k} with a pole at ε* ≈ 1.3 to 1.5 and X_m falling by about 0.1 per step. It does fall. It does not fall
as forecast in size: see the score at the end of this section.

**Absolute units** (the table of 10.10.3): C^rest_ν = 2.44×10⁻³, 1.97×10⁻⁶, 2.76×10⁻¹⁰, 3.55×10⁻¹⁴, 4.47×10⁻¹⁸ at ν = 3
to 11. The least-squares slope of ln C on ν is −4.29, so C ~ e^{−4.3ν}; the route affords e^{+0.736ν}. The weight alone
is ρ̄_ν = |ρ_{j₀}|, j₀ = max(2ν, 10), which falls like e^{−4.1ν} (1.6×10⁻⁴ to 1.1×10⁻¹⁸). Without it, Λ_ν = 15.47,
12.17, 8.426, 5.841, 4.138, a slope −0.169, c = 0.845 per unit ν. The ratios Λ_ν/Λ_{ν−2} are 0.787, 0.692, 0.693, 0.709
over ν = 5 to 11.

Beyond ν = 11 the tables stop, so `--growth` states an assumption: X_m ≤ 3^{1−m} for all odd m ≥ 11. It holds on the
measured X_m, with X_m/3^{1−m} = 1, 0.962, 0.887, 0.715, 0.502 at m = 1 to 9. Under it, over ν = 3 to 39, Λ_ν falls to
0.182 and the ratio Λ_ν/Λ_{ν−2} rises slowly (0.834 at ν = 39) to its limit. The limit is set by two poles. One is G's
(ε* = 1.2848 from c_Sτ Γ(ε) = 1, so G_k ~ 0.778^k). The other is the homogeneous part of the ς recursion, whose root is
e = 1.093, so ς_m ~ 0.915^m. So Λ_ν falls like at most 0.915^ν, and with ρ̄_ν like e^{−4.46ν} (slope over ν = 21 to 40).
*Conditional* on the assumption. The generating function with absolute values, Λ = [ε^ν] of G·(c̄(Θ_sX + Θ_vς) + Θ_dX),
is what P(ε), Q(ε) of §10.9.3 become when E = e^{−P} is replaced by the series of the absolute values. It gives a
uniform bound when the X_m are bounded by a geometric sequence, and nothing without such a bound on X_m. §10.4's (H1) is
that bound, and it is not proved here: X_m is the peak of |x_{m,l}|/t_l, and the induction shows it finite, not small.

**The two units.** (H2′) of §10.4 divides by ν X̄_{ν−2}, the sup of |x_l|/|T^{ν−2}_l|, which is at l = 0. In that unit
C^rest falls ×0.012 per step (§10.11). §10.8 divides by ν X̄^late_{ν−2}, the late maximum of the same ratio. In that
late unit (`--units`, with X̄^late from the K = 11 dump of `route3_split.py`):

| ν | X̄^late_{ν−2} | true sup over [J/2, J) / (ν X̄^late) | C^rest / (ν X̄^late) | C^rest / true sup (all j ≥ j₀) |
|---|---|---|---|---|
| 5 | 3.697×10⁻⁷ | 3.166×10⁻⁶ | 1.065 | 350.9 |
| 7 | 6.488×10⁻¹⁴ | 3.464×10⁻⁶ | 607.2 | 1.966×10⁴ |
| 9 | 9.724×10⁻²¹ | 3.335×10⁻⁶ | 4.056×10⁵ | 8.164×10⁵ |
| 11 | 1.377×10⁻²⁷ | 3.031×10⁻⁶ | 2.948×10⁸ | 2.591×10⁷ |

The true column is §10.8's flat 2.6 to 3.2×10⁻⁶ (here 3.0 to 3.5×10⁻⁶: the same quantity over a window and a J that
differ a little). The bound column grows by 570, 668 and 727 per step of 2, about e^{3.2ν}: it is not ν-uniform in these
units and exceeds the route's e^{0.736ν} by e^{2.5ν}. The loss is measured (`--diag`):

| ν | X_{ν−2} peak | late value of \|x_J\|/t_J | peak / late | ρ̄_ν / \|ρ_J\| | \|ρ_J\|Λ_ν/(ν X̄^late) |
|---|---|---|---|---|---|
| 5 | 0.1069 | 0.03262 | 3.28 | 1.74×10³ | 6.1×10⁻⁴ |
| 7 | 0.01094 | 6.315×10⁻⁴ | 17.3 | 4.38×10⁴ | 1.39×10⁻² |
| 9 | 9.806×10⁻⁴ | 1.061×10⁻⁵ | 92.4 | 1.02×10⁶ | 0.399 |
| 11 | 7.656×10⁻⁵ | 1.637×10⁻⁷ | 467.6 | 2.23×10⁷ | 13.2 |

- **The uniform weight.** B9 bounds |ρ_{j+1}| by ρ̄_ν = |ρ_{j₀}|, to make the bound hold from j₀. The late weight is
  |ρ_J|, and ρ̄_ν/|ρ_J| grows by about 25 per step. The sharper form |ρ_{j+1}|Λ_ν/j² (checked, last ratio column of
  10.10.3) removes this at the one index j = J, and the last column above shows what is left: still growing, ×23, ×29,
  ×33 per step, e^{1.7ν}. For the sum over j ≥ j₀ it removes a polynomial factor only (§10.11.1).
- **The peak X_m for every l.** B3 and Lemma C bound |x_{m,l}| by X_m t_l at all l, with X_m the peak of |x_{m,l}|/t_l,
  at l = 3 to 6. The late amplitude is lower by 3.3 to 468, and the ratio grows by about 5 per step. The i = 2 terms,
  which carry the 1/j² size, read x_{m,j−1}, which is late, so this ratio overestimates them.
- **B8 and the dominant channel.** Λ_ν is dominated by k = ν − 1 with the input x_1 (X_1 = 1), so by G_{ν−1}. The real
  lapse is below its bound G_k t_{i−1}/i by factors 0.57, 0.20, 0.047, 0.0086 and 0.0013 at k = 2 to 10. This loss grows
  with k and makes the absolute C^rest conservative. It is not measured separately in the units comparison.

So the answer to "does it grow like c^ν": no in absolute units, c < 1 (measured 0.845 per unit ν without ρ̄, 0.0138 with
it); no in the unit of (H2′) (0.012 per step of 2, §10.11); yes in the late unit, c ≈ 25 (e^{3.2}) over ν = 5 to 11. The
loss is in the weight ρ̄_ν against the late |ρ|, in the peak X_m against the late amplitude, and in B8's absolute
values. A generating function with absolute values gives a uniform bound in the absolute units (above). It does not help
in the late unit: the peak and the late amplitude differ by e^{0.8ν} and the weights by e^{1.6ν}. §10.8's C₂′ is bounded
because the true increments are.

**Forecast, scored.** Hits: B8, B8s, B9 hold everywhere (forecast: no violation); the worst B8 ratio of the k = 2 lapse,
0.57, is inside the forecast 0.05 to 0.6; C^rest_3 = 2.4×10⁻³ is inside 10⁻⁴ to 10⁻²; C^rest falls with ν; the amp run
took 6.2 minutes (forecast about 7); no term fits badly. Misses: Θ_s = 15.7 and Θ_d = 4.38 were forecast 4 to 10 and 2
to 4; the slope of ln C^rest on ν is −4.3 (forecast −1 to −3), because ρ̄_ν falls faster than I took; the worst B8
ratios at k ≥ 6 and the B9 ratios at ν ≥ 7 are far below the forecast ranges (0.05 to 0.6 and 10⁻³ to 0.3): the bounds
are looser than forecast at high ν; the true sup over [J/2, J) is 6.1×10⁻⁶ at ν = 3 as forecast and 5.9×10⁻¹² at ν = 5
(forecast 10⁻⁵ to 10⁻⁶ for all ν, taken from §10.8, which is over ν X̄^late); the growth in the late unit was not
forecast at all.

#### 10.10.6 Not covered, and discrepancies

Not covered: ν > 11 for the tables (the assumption of 10.10.5 stands in); the head j < j₀; the i = 1 and de-mixing
O(j⁻²) parts of C₂; the later orders; ω other than the physical one (the constants are at ω = 2π/1.64389375, κ = 2, J₀ =
10; `--consts` takes no other ω); the first tuned order only; a proof of X_m ≤ 3^{1−m}; Lemma C beyond n = 3000 (it is
proved in D_entire.md §6.3, and rechecked here).

Discrepancies. (1) §10.9.6 item 1 said (B) needs "the log-convexity grouping of B5 for products of r ≥ 3 factors". It
does not: the lapse is a convolution of two sequences, and the nested lapses are convolutions of lapses with e, so
iterating Lemma C closes it. The grouping of B5 is needed only for the final sums over i (Θ, B_a, B_b), which have two
factors. (2) The hand limit of V′ and V in my first rules was t₁/2; the check showed t₁/2 + 1 (10.10.2). Nothing in the
notes was wrong there.

#### Reproduce

From `solver/proof/` with the venv, on the sprite (x86-64 Linux, `nice -n 10`), logs and the JSON in folder I361-sprite
of the raw-data repository (`rest_*.log`, `rest_K11_J800.json`; the dump of `route3_split.py 11 800 --fit=phys --dump=F`
for `--units` and `--diag`):

```
python3 route3_rest.py --consts                          # 10.10.2; PASS, exit 0
python3 route3_rest.py --consts --mutate=tau2            # FAIL, exit 1 (also group)
python3 route3_rest.py --symbolic                        # G_k as a series; PASS (also --mutate=cS, nested: exit 1)
python3 route3_rest.py 11 800 --fit=phys --out=F.json    # 10.10.3, 6.2 min; PASS
python3 route3_rest.py 7 200 --fit=phys --mutate=plant   # FAIL, exit 1 (also Gsmall, thsmall, gam)
python3 route3_rest.py --growth F.json                   # 10.10.5, the hypothesis X_m <= 3^(1-m); PASS (--mutate=theta: exit 1)
python3 route3_rest.py --units F.json DUMP.json          # 10.10.5
python3 route3_rest.py --diag F.json DUMP.json           # 10.10.5
```

### 10.11 The rest part in the unit of (H2′) and in the late unit (#361)

Script `solver/proof/route3_late.py`, on `route3_rest.py`'s constants and the tables of `route3_split.py`'s expansion
(`amp_flint_par`, phys fit, 640 bits, K = 13, J = 800; `--dump`). Written 2026-12-22 for issue #361. Status words as in
AGENTS.md. Logs and dumps are in `I361-sprite/late/` of the raw-data repository.

**Verdict.** It depends on the unit, and (H2′) fixes which one it needs.

- **In (H2′)'s unit the rest part passes.** Over ν X̄_{ν−2}, X̄ being the sup of (H1), B9's bound C^rest_ν falls ×0.012
  per step of 2 in ν over ν = 5 to 13, against the growth of 4.36 = e^{2×0.736} per step that the route can pay
  (*numerical evidence*, under the hypotheses listed below). So B9 as it stands is enough for this part at those ν.
- **In the late unit nothing can pass.** Over ν X̄^late_{ν−2} the true sums over j ≥ j₀ already grow by 16 to 21 per
  step, so no bound of them can stay below 4.36. The cause is the early range 2ν ≤ j ≲ ν²ω²/(4 ln(1 + ε)), where the
  weight |ρ_j| stands above its limit. The exact factor ρ̄_ν/|ρ_{∞,ν−2}| grows 25.4 per step (10.11.6), and the input's
  own amplitude at j₀ over its late value grows by about 15 (*numerical evidence*, Xloc(j₀)/X̄^late = 10.9, 164, 2517,
  3.8×10⁴, 5.6×10⁵ at ν = 5 to 13).

Three sharper bounds were tried on B9: keep the weight |ρ_{j+1}| (R1), a two-part envelope for the inputs (R2), and the
phases of the late amplitudes (R3). Per-step factors c(ν)/c(ν − 2) at ν = 7, 9, 11 (*numerical evidence*, J = 800):

| bound of the sum over j ≥ j₀ of \|rest_j\| | late unit | limit unit (no window) | local unit | unit of (H2′) (peak) |
|---|---|---|---|---|
| L0, B9 as in §10.10 (ρ̄Λ_ν/j²) | 577, 671, 727 | 661, 823, 957 | 67.5, 62.8, 62.3 | 0.0118, 0.0117, 0.0120 |
| L1, R1 (\|ρ_{j+1}\| kept) | 395, 512, 589 | 453, 628, 776 | 46.2, 47.9, 50.5 | 0.0081, 0.0090, 0.0098 |
| L2, R1 + R2 (two-part a_m + E_m/(l+1)) | 178, 192, 210 | 204, 236, 276 | 20.8, 18.0, 18.0 | 0.0037, 0.0034, 0.0035 |
| L2e, R1 + R2 (first 16 coefficients exact) | 27.3, 29.4, 26.5 | 31.3, 36.1, 34.9 | 3.20, 2.76, 2.27 | 0.00056, 0.00052, 0.00044 |
| L3, R1 + R2 + R3 (q-products phased) | 180, 157, 138 | 206, 193, 182 | 21.0, 14.7, 11.8 | 0.0037, 0.0028, 0.0023 |
| L3m, R1 + R2 + R3 with the phased end terms | 27.3, 29.3, 26.5 | 31.3, 35.9, 34.9 | 3.19, 2.74, 2.27 | 0.00056, 0.00051, 0.00044 |
| **true** \|rest_j\| | 16.1, 17.2, 16.2 | 18.5, 21.1, 21.3 | 1.88, 1.61, 1.39 | 0.00033, 0.00030, 0.00027 |
| **true** whole increment \|ΔR_j/K_ν\| | 8.6, 12.7, 18.2 | 9.8, 15.5, 24.0 | 1.00, 1.19, 1.56 | 0.00018, 0.00022, 0.00030 |

The late unit divides by the late maximum X̄^late over l ∈ [J/2, J] = [400, 800], which for μ = 9, 11 is not yet late
(j_late = 422, 632). The limit unit divides by the limit of |x_l|/|T^μ_l|, |q_μ| |ρ_{∞,μ}| (exact), and has no window:
the truth there is 18.5 to 21.5 (rest) and 9.8 to 24.0 (whole) per step, and tends to the weight's 25.4.

Reading the table:

- **R1 recovers a polynomial factor only** (1.46, 1.31, 1.23 of L0 per step). The sum is dominated by the first j ≥ j₀,
  where |ρ_{j+1}| ≈ ρ̄ (10.11.1).
- **R2** (a two-part envelope with E_m the max of (l + 1)|u_m − q_m|, which sits at a bump at l = 3 to 9)
  recovers 2.2 to 2.8 of L1 per step, and L2 is worse than the one-part envelope with exact sums (L1x: 105, 122, 126).
  With the first 16 coefficients of u_m exact and E_∞ beyond (L2e) it recovers 14 to 22. The tables decide it: the
  lapse's end terms read u_m(0), which is 0.26 to 0.03 of q_m, and a pure E reads the bump there (10.11.3).
- **R3 recovers nothing that R2e has not.** The phased q-products (L3) gain 1.0 to 1.5 on L2. The
  phased end terms (L3m: the pointwise minimum of two valid lapse bounds) equal L2e to 1%. The leading part of the lapse
  at large i is x_{a,0}q_b + q_ax_{b,0}, not q_aq_b, since x_{m,0} ≠ q_m (10.11.4).
- **The best repair, L2e, is within 1.7 per step of the truth** (27.3/16.1, 29.4/17.2, 26.5/16.2), and the truth itself
  is above 4.36 in the late unit. So in the late unit the unit fails, not the bound.
- **In the local unit L2e passes at ν = 7, 9, 11, 13** (3.20, 2.76, 2.27, 1.92 per step, falling) and so does the truth
  (1.9 to 1.3). In the unit of (H2′) every stage passes, B9 of §10.10 included, by a factor 4×10² to 10⁴.

**What follows of (H2′), and under what.** B9's object, the rest part of the increments, satisfies |rest_j| ≤ C₂ν
X̄_{ν−2}/j² with X̄ the sup of |x_l|/|T^{ν−2}_l| (§10.4's definition, attained at l = 0), and C₂(ν) falling ×0.012 per
step, from B9 of §10.10 alone; with L2e it falls ×5×10⁻⁴. So against 4.36 per step there is room of 4×10² (B9 alone) to
10⁴ (L2e) in (H1)'s own unit. What this rests on. For B9: (a) §10.10.4's list: the model, real ω, the exact vanishing of
the tuned multipliers, and X_m read as the maximum over l ≤ 800. For L2e also: (b) the two-part tail |u_m(l) − q_m| ≤
E_m/(l + 1) for l ≥ 16 and every l > 800, with the measured E_m (converged to 1.2% between l ≤ 400 and l ≤ 800 at m ≤
11); (c) for ν ≥ 15, a_m, E_m and the first 16 coefficients of u_m for m ≥ 13, which are not measured (they fall: E_m
0.087, 0.0050, 1.7×10⁻⁴, 4.2×10⁻⁶, 9.0×10⁻⁸ at m = 3 to 11); (d) the sups over j
> 800 of the weighted sums of 10.11.2, which are not certified. For both: (e) the rest part is one part of C₂: the i = 1
> near-end
and de-mixing j⁻² terms and the head j < j₀ for tuned inputs stay open (§10.9.6 item 2, §11.5; §10.12 bounds both). In
the late unit, which asks the inputs to be at their late amplitude where the increments read them, nothing follows.

#### 10.11.1 The weight (item 2)

With |ρ_j| = t_j/|T^ν_j| and |ρ_{j+1}/ρ_j| = |a^1_j|/|a^ν_j| < 1, B9's pointwise bound is |ρ_{j+1}|Λ_ν/j², and the sum
that route 3 needs is

```math
\sum_{j\ge j_0}|\mathrm{rest}_j|\le\Lambda_\nu W_\nu,\qquad W_\nu=\sum_{j\ge j_0}\frac{|\rho_{j+1}|}{j^2},\qquad j_0=\max(2\nu,10).
```

B9 bounds this by Λ_ν ρ̄_ν/(j₀ − 1), the sup of the weight times Σ1/j². The exact limit is |ρ_∞|² = ν sinh(πω)/sinh(πνω)
(DLMF §5.4 and §5.11, as in B2(ii)), and |ρ_j|/|ρ_∞| ≈ exp(ν²ω²/(4j)) for j ≫ νω/2. So the **late range**, where the
weight is within a factor 1 + ε of its limit, starts at j_late ≈ ν²ω²/(4 ln(1 + ε)) (printed: 42, 127, 253, 422, 632 at
ν = 3 to 11 for ε = 1, against the formula less 5). Below it, in the **early range** 2ν ≤ j ≲ j_late, the weight stands
above |ρ_∞| by up to ρ̄_ν/|ρ_∞|.

**Lemma W1** (*proved*). For odd ν ≥ 3 and j₀ = max(2ν, 10), with A = (ν² − 1)ω²/(4 + ω²/4),

```math
W_\nu\le\bar\rho_\nu\,\frac{e^{2A/(j_0^2-1)}-e^{-A/(j_0+1)}}{A}\le 1.37\,\frac{\bar\rho_\nu}{\nu^2-1}.
```

*Proof.* Put β_m = ln(|a^ν_m|/|a^1_m|). With D = (m + ½)² + ω²/4 and x = (ν² − 1)ω²/(4D), the first half of β_m is ½
ln(1 + x) ≥ ½ x/(1 + x), and x/(1 + x) = (ν² − 1)ω²/(4(m + ½)² + ν²ω²). The same holds with m + 1 for the second half,
whose denominator is the larger. So β_m ≥ (ν² − 1)ω²/(4(m + 1)² + ν²ω²). For m ≥ j₀ ≥ 2ν − 1 one has ν ≤ (m + 1)/2, so
ν²ω² ≤ (m + 1)²ω²/4 and β_m ≥ A/(m + 1)². Then |ρ_{j+1}| ≤ ρ̄ exp(−A Σ_{m=j₀}^{j} (m + 1)⁻²) ≤ ρ̄ exp(−A(1/(j₀ + 1) −
1/(j + 2))), since (m + 1)⁻² ≥ ∫_{m+1}^{m+2} x⁻² dx. Use 1/(j + 2) ≤ 1/j. The function e^{A/x}/x² decreases, so Σ_{j≥j₀}
e^{A/j}/j² ≤ ∫_{j₀−1}^∞ e^{A/x}/x² dx = (e^{A/(j₀−1)} − 1)/A. The second form uses 2(ν² − 1)/(4ν² − 1) < ½, which bounds
the first exponential by e^{ω²/(2(4 + ω²/4))} = 2.60, and (4 + ω²/4)/ω² times it is 1.3606 ≤ 1.37. ∎ (The direction is
upper: `--verdict` checks hand ≥ exact for every odd ν ≤ 99, smallest ratio 2.02; the control `--mutate=Wsmall` divides
the hand bound by 8 and exits 1.)

So the sum carries the gain 1.37/(ν² − 1) against 1/(j₀ − 1) ≈ 1/(2ν), a factor 2.7/ν: polynomial. The weight itself
is not removed: the sum is dominated by the first few j ≥ j₀, where |ρ_{j+1}| ≈ ρ̄.

#### 10.11.2 The lemmas for the envelope (item 3)

Notation of §10.10.1. An *envelope* is a sequence ξ_m(l) ≥ |x_{m,l}|/t_l. B8 and B9 used the constant X_m. Here ξ_m(l) =
a_m + η_m(l), with a_m = |q_m|, q_1 = −i, q_m = q_1[ε^{m−1}]e^P (§10.9.3), and η_m(l) ≥ |u_m(l) − q_m|, u_m(l) =
x_{m,l}/T^1_l. The *two-part* form is η_m(l) = E_m/(l + 1). The tables show a bump before the tail (10.11.3), so the
form is also used with the first L₁ = 16 coefficients exact. Put C₀(n) = Σ_{l=0}^n t_l t_{n−l}/t_n, C₁(n) = Σ_l t_l
t_{n−l}/((l + 1) t_n) and C₂(n) = Σ_l t_l t_{n−l}/((l + 1)(n − l + 1) t_n).

**C+ (weighted Lemma C, *proved*).** C₀(n) ≤ τ (Lemma C). For n ≥ 2, C₁(n) ≤ 1 + 1/(n + 1) + t₁/2 ≤ c₁ := 2 + t₁/2 and
(n + 1)C₂(n) ≤ 2 + t₁(n + 1)/(2n) ≤ c₂ := 2 + 3t₁/4. For n = 0, 1 the three hold directly (C₁ = 1, 3/2; (n + 1)C₂ = 1,
2). *Proof.* Split off l = 0 and l = n. The interior 1 ≤ l ≤ n − 1 has Σ t_l t_{n−l} ≤ t₁t_n (Lemma C), and the weight
is at most ½ in C₁ and at most 1/(2n) in C₂, since (l + 1)(n − l + 1) ≥ 2n there (concave in l, least at l = 1). The
ends give t_n(1 + 1/(n + 1)) in C₁ and 2t_n/(n + 1) in C₂. ∎ (Direction: upper bounds. At n = 2, 3, 10: C₀ = 3.268,
4.284, 3.480 ≤ τ = 6.261; C₁ = 1.967, 2.202, 1.474 ≤ 3.464, 3.380, 3.221; (n + 1)C₂ = 2.951, 3.523, 2.703 ≤ 5.196,
4.841, 4.343. `--lemmas` checks all n ≤ 3000 in arb at 128 bits: sup C₀ = 4.866, sup C₁ = 2.212, sup (n + 1)C₂ = 3.687,
no violation. The controls `--mutate=c1small` and `c2small` (c₁, c₂ divided by 4) fail with 98 and 3000 violations, exit
1.)

**Consequence.** If |x_a| ≤ (a + E/(l + 1))t_l and |x_b| ≤ (b + F/(l + 1))t_l, then |(x_a * x_b)_n| ≤ t_n[abC₀ + (aF +
bE)C₁ + EF C₂], since Σ t_l t_{n−l}/(n − l + 1) = Σ t_l t_{n−l}/(l + 1) by l ↔ n − l.

**N+ (the nested sums, *proved*).** N_{pq}(i) = Σ_{a=1}^{i−1} t_{a−1}t_{i−1−a}/(a^{1+p}(i − a)^q t_{i−1}). N₀₀ ≤ c_S
(§10.10.2). N₁₀ ≤ N₀₀ since a⁻² ≤ a⁻¹. N₀₁(i) = 2N₀₀(i)/i, exactly: 1/(a(i − a)) = (1/i)(1/a + 1/(i − a)) and the
summand's other factor is symmetric under a ↔ i − a. N₁₁ ≤ N₀₁. (`--lemmas`: the identity holds to 7.5×10⁻³⁸ over 2 ≤ i
≤ 300.)

**B8+ (the lapses with a two-part envelope, *proved*).** With ordered odd pairs (k₁, k − k₁), a = a_{k₁}, a′ = a_{k−k₁},
E, E′ likewise,

```math
\gamma_k=\tfrac18\sum(a+E)(a'+E'),\quad \alpha_k=\tfrac14\sum\big[aa'\tau+(aE'+a'E)c_1\big],\quad \beta_k=\tfrac14\sum EE'c_2,
```

```math
A_k=\tfrac12\Big[\alpha_k+c_S\sum_{k_1}(A_{k_1}+B_{k_1})\alpha_{k-k_1}\Big],\qquad B_k=\tfrac12\Big[\beta_k+2c_S\sum_{k_1}(A_{k_1}+B_{k_1})\beta_{k-k_1}\Big],
```

the nested sums over even k₁ with 2 ≤ k₁ ≤ k − 2. Then |g^{(k)}_1| ≤ γ_k and |g^{(k)}_i| ≤ (A_k + B_k/i)t_{i−1}/i for i
≥ 1. With E = 0 and a = X it is B8 (A_k = G_k). *Proof.* Induction on k. By C+ with n = i − 1, |e_i| ≤ t_{i−1}(α_k +
β_k/i). At i = 1, |g₁| = |e₁|/2 ≤ γ_k since |x_{m,0}| ≤ a_m + E_m. Also A_k + B_k ≥ γ_k, because ½(α + β) is γ with τ,
c₁, c₂ ≥ 1 in place of 1. For i ≥ 2 the nested term is bounded by t_{i−1}[(A + B)α′c_S + (A + B)β′·2c_S/i], by N+ and
the induction (a = 1 uses |g₁| ≤ γ ≤ A + B). Divide by 2i. ∎ (At k = 2, A₂ = τ/8 = 0.78259 = G₂; at k = 4 the formula
gives A₄ = 0.806, the table's 0.80628. `--check` finds worst |g_i|i/((A_k + B_k/i)t_{i−1}) = 0.57, 0.12, 0.022, 0.0027,
0.00027 at k = 2 to 10. The controls with c₁ or c₂ divided by 4 move the constants but not the data: see 10.11.7.)

**The bound sequences (*proved*, valid for every l, i, j that the envelope covers).** The closed forms lose a constant
per use. The ladder uses instead the recursions of the same inequalities, with exact weighted sums in place of c₀, c₁,
c₂, c_S. With w_n(l) = t_l t_{n−l}/t_n and wconv(F, H)(n) = Σ_l F(l)H(n − l)w_n(l): ε_k(n) = ¼ Σ wconv(ξ_{k₁},
ξ_{k−k₁})(n) bounds |e^{(k)}_{n+1}|/t_n; ĝ_k(i) = [ε_k(i − 1) + Σ_{k₁} Σ_a ĝ_{k₁}(a)ε_{k−k₁}(i − a −
1)t_{a−1}t_{i−a−1}/t_{i−1}]/(2i) bounds |g^{(k)}_i|/t_{i−1}; ŝ_m(l) = (2l + 1 + mω)ξ_m(l) + Σ_k Σ_{i=1}^l
ĝ_k(i)ŝ_{m−k}(l − i)t_{i−1}t_{l−i}/t_l bounds |s_{m,l}|/t_l, by s = (2l + 1 + imω)x − Ss; and

```math
|\mathrm{rest}_j|\le|\rho_{j+1}|\bar S_j,\quad \bar S_j=\sum_k\frac1{t_{j+1}}\Big[|c_j|\sum_{i=2}^{j}\hat g_k(i)t_{i-1}\hat s_{\nu-k}(j-i)t_{j-i}+\sum_{i=2}^{j+1}\hat g_k(i)t_{i-1}\xi_{\nu-k}(j+1-i)t_{j+1-i}\Big].
```

This is B9 without the sups Θ. It is the statement for j ≤ J = 800 only. For j > J it needs the sups of these sums over
j, which are not certified (10.11.7).

**The phased lapse (R3).** For n ≥ 1 and the ordered pairs, x_{a,l} = q_aT^1_l + y_{a,l} with |y_{a,l}| ≤ η_a(l)t_l, so
Σ(x_a * x_b)_n = T^1_n Σ(x_{a,0}q_b + q_ax_{b,0}) + Σ(x_{a,0}y_{b,n} + y_{a,n}x_{b,0}) + Σ_{l=1}^{n−1}x_{a,l}x_{b,n−l},
and the first term has modulus |Σ(x_{a,0}q_b + q_ax_{b,0})|t_n (*proved*, an identity). That is the leading part of the
lapse at large n, with the exact x_{m,0} and q_m. The other choice, L3, splits the whole sequence as x = qT + y and puts
(Σq_aq_b)(T^1 * T^1)_n there (also *proved*). The tables decide between them: x_{m,0} is 0.26, 0.12, 0.058, 0.032 of q_m
at m = 3 to 9, not q_m.

#### 10.11.3 The envelope the tables show (item 3)

`route3_late.py --check` on the K = 13 dump. The late amplitude q_m is exact: the 3-point extrapolation of u_m(l) = q +
c₁/(l + 1) + c₂/(l + 1)² from l = 200, 400, 800 equals q_m to 2.1×10⁻⁷, 2.8×10⁻⁶, 6.7×10⁻⁶, 7.9×10⁻⁶ and 3.8×10⁻⁵
(relative) at m = 3 to 11, with q_m from P_k = 2g^{(k)}_1/(ikω) and e^P (§10.9.3). The control `--mutate=P2` (P₂
doubled) fails the test at every m, exit 1. The dump's g and s equal the recursions of 10.10.1 applied to its x tables
to 4×10⁻⁴⁴ (relative, worst).

| m | \|q_m\| | E_m, pure two-part (max at the bump) | E_m, l ≥ 16 (E_∞) | \|u_m(0)\|/\|q_m\| | peak \|u_m\|/\|q_m\| |
|---|---|---|---|---|---|
| 3 | 0.032704 | 0.4185 | 0.08653 | 0.262 | 3.27 |
| 5 | 6.3609×10⁻⁴ | 0.06314 | 0.004965 | 0.115 | 17.2 |
| 7 | 1.0763×10⁻⁵ | 0.006355 | 1.685×10⁻⁴ | 0.058 | 91.1 |
| 9 | 1.6748×10⁻⁷ | 5.454×10⁻⁴ | 4.244×10⁻⁶ | 0.032 | 457 |
| 11 | 2.4611×10⁻⁹ | 4.214×10⁻⁵ | 8.957×10⁻⁸ | 0.0187 | 2141 |

(l + 1)|u_m(l) − q_m| rises to a bump at l = 3 to 9, 4 to 130 times its late value, then settles to E_∞ with the 1/l
rate of (A). So a pure two-part E is the bump's height, and at l = 0 the envelope a_m + E_m is 13 to 3000 times the
table's |u_m(0) − q_m|. The lapse's end terms read l = 0 and l = 1 with weight 1 and 1/n, so the pure form is loose
exactly where it matters. The first 16 coefficients exact (L2e) cure it. Every envelope covers the tables with no
violation (rule 1, below), and the bound sequences are tight: the worst |rest_j|/(|ρ_{j+1}|S̄_j) at j ≤ 799 is 0.68 (L2,
ν = 3) and 0.72 (L2e, ν = 5).

#### 10.11.4 The lapses and the phases (item 4)

How far each lapse bound is above the table, worst over 2 ≤ i ≤ 800 (bound/actual; the note's 10.10.3 reads
actual/bound, 0.57 to 0.0013 for B8):

| bound | k = 2 | k = 4 | k = 6 | k = 8 | k = 10 | k = 12 | per step in k (geometric mean, k = 2 to 10) |
|---|---|---|---|---|---|---|---|
| B8, G_k | 1.76 | 4.99 | 21.1 | 117 | 792 | 6060 | 4.6 |
| B8+, A_k + B_k/i | 1.76 | 8.21 | 44.8 | 367 | 3770 | 44500 | 6.8 |
| L1x (X_m, exact sums) | 1 | 1.70 | 2.87 | 5.11 | 9.37 | 17.5 | 1.75 |
| L2 (two-part) | 1 | 3.17 | 7.91 | 24.0 | 71.9 | 221 | 2.9 |
| L3 (q-products phased) | 1 | 3.01 | 6.53 | 15.1 | 35.7 | 87.3 | 2.4 |
| L2e (first 16 exact) | 1 | 1.02 | 1.01 | 1.01 | 1.00 | 1.00 | 1.0 |
| L3m (phased end terms) | 1 | 1.02 | 1.01 | 1.01 | 1.00 | 1.00 | 1.0 |

Of the ×4.6 per step (ln 4.6 = 1.53), the exact weighted sums with the same X_m already remove 0.97 (to ×1.75, L1x):
that is the closed form's constants τ and c_S. The other 0.56 is the peak X_m with absolute values. The pure two-part
envelope (L2) is at ×2.9, worse than L1x, and the phased q-products take it to ×2.4 (L3): **a factor 1.2 per step, no
more.** The first 16 coefficients exact bring the loss to ×1.0, and the phased end terms add nothing to that (L3m = L2e
to 1%). At i = 700 the same ordering holds (L2e 1.0 to 1.57 for k = 2 to 12).

Why the q-products are not the leading part. They would be, with size |Σq_aq_b|, if u_m(l) = q_m held for all l. At
large n the convolution (x_a * x_b)_n is dominated by its ends, since t_lt_{n−l}/t_n ~ n^{−min(l, n−l)}, and the ends
read x_{a,0} and x_{b,0}, which are the tuned constants 2f_a, not q_a. The tables give |x_{m,0}|/|q_m| = 0.26, 0.12,
0.058, 0.032 at m = 3 to 9. So the leading coefficient is Σ(x_{a,0}q_b + q_ax_{b,0}) (L3m uses its modulus, with the
exact x_{m,0} and q_m), and splitting x = qT + y puts the cancelling pieces q and y₀ into absolute values (L3). For the
pair (1, ν − 2) of the dominant channel k = ν − 1 the leading coefficient is x_{1,0}q_{ν−2} + q_1x_{ν−2,0} = q_{ν−2} − i
x_{ν−2,0}, and |x_{ν−2,0}| is the peak amplitude, not the late one.

#### 10.11.5 The checks

`python3 route3_late.py --check tables_K13_J800.json` (13 s, exit 0).

- **Rule 1b.** The recursions of 10.10.1 from the x tables equal the dump's g and s to 4×10⁻⁴⁴.
- **Rule 1.** Every stage covers the tables, at ν = 3 to 13 and every l, i, j ≤ 800, with no violation (worst
  actual/bound 1 at i = 1, where the bounds are exact, and 0.98 for s at l = 800). The closed form B8+ covers the lapses
  at every i (the table above, 0.57 to 2.2×10⁻⁵).
- **Rule 5, directions** at ν = 3, 5 and j = 10: the exact |P_j| = 8.85×10⁻³ and 7.65×10⁻⁴ against L2, L2e, L3, L3e, L1x
  = 3.12×10⁻², 3.12×10⁻², 2.27×10⁻², 3.12×10⁻², 3.12×10⁻² (ν = 3) and 2.79×10⁻², 5.42×10⁻³, 2.32×10⁻², 5.85×10⁻³,
  1.39×10⁻² (ν = 5), all above the exact; L1's Λ/j² = 0.155, 0.122 above L1x; |ρ_{11}| = 1.27×10⁻⁴, 9.32×10⁻⁸ below ρ̄ =
  1.58×10⁻⁴, 1.62×10⁻⁷. `--lemmas`: C+ and N+ above.
- **Controls, each exit 1.** `--check --mutate=Esmall` (E/3: |u| above ξ, 2.98 at m = 9, l = 7), `qsmall` (a_m/2),
  `phase` (wrong sign pairing: the k = 2 lead cancels, 3×10⁴⁵), `P2`, `lplant` (3× the L2 bound added to the exact rest
  at five j), `Asmall` (A_k, B_k/100); `--lemmas --mutate=c1small` and `c2small` (98 and 3000 violations);
  `--verdict --mutate=Wsmall`; `--planted --mutate=qsmall` and `lplant`. `--check --mutate=c1small` and `c2small` exit
  0: the closed form has slack of ×8 to ×3800 at k = 4 to 10, so only `--lemmas` can fail on them. The planted readers
  (per-step factor R = 3, 6, 1, 4.35, 4.37 read back exactly and classified against 4.36) and the synthetic tables (K =
  7, J = 100: every majorant covers the recursion's exact lapse and rest) pass, exit 0.
- **Rules changed after a first look, and why.** Rule 2 first asked u_m(J) = q_m to 1e-3; the first look at the tables
  gave 0.27 to 4.5% (the 1/l term), so the test became an extrapolation, and the two-point form left a 1/l² residual of
  1.8×10⁻⁴ and 6.7×10⁻⁴ at m = 7, 9, so it became the 3-point fit with the same bar 1e-4. Rule 2b (the leading lapse)
  and the exact-first-coefficients envelope were added after that look. All are marked in the script's docstring.

#### 10.11.6 Beyond ν = 11

- **The weight is exact to ν = 99.** ρ̄_ν/|ρ_{∞,ν−2}| per step: 25.7 (ν = 7, 9, 11), 25.5 (21), 25.4 (41, 99); the
  early-range cost Σ_{j≥j₀}|ρ_{j+1}|/j² over |ρ_∞|/j_late per step: 26.8, 26.2, 25.9, 25.5, 25.4, 25.4. The limit as ν →
  ∞ is exp(πω − 4 ln(1 + ω²/16) − 2ω arctan(4/ω)) = 25.41, that is e^{1.62ν}: ln ρ̄_ν is −½ Σ_{m<2ν} of two terms ln((m²
  + ν²ω²/4)/(m² + ω²/4)) up to O(ln ν), a Riemann sum of −ν ∫₀² ln(1 + ω²/(4x²)) dx, and |ρ_{∞,ν}| falls like
  e^{−πων/2}. So a bound that reads the weight at j₀ fails in the late unit for every large ν. That the true sums fail
  too is measured at ν ≤ 13.
- **The tables to ν = 13 agree** with ν ≤ 11 digit for digit. Local unit, L2e: 3.20, 2.76, 2.27, 1.92 per step at ν = 7
  to 13; true rest 1.88, 1.61, 1.39, 1.27. Unit of (H2′): B9 ×0.0118, 0.0117, 0.0120, 0.0124 per step, L2e ×5.6×10⁻⁴,
  5.2×10⁻⁴, 4.4×10⁻⁴, 3.7×10⁻⁴. B9's factor rises slowly, and nothing here bounds it beyond ν = 13. Late unit at ν = 13:
  L0 758, L2e 22.9, true rest 15.2, true whole 16.6. The last two are read with a caveat: for μ = 11 the window [J/2, J]
  = [400, 800] starts below j_late = 632, so X̄^late_{11} is above its late value.
- **The late range alone is flat** in the true increments (§10.8, 10.10.5: 3.0 to 3.5×10⁻⁶ over ν X̄^late for j ≥ J/2)
  but starts at j_late ≈ 5.3ν² − 5 for ε = 1, which is beyond J = 800 from ν = 13: the bounds here do not test it.

#### 10.11.7 Not covered, and discrepancies

Not covered: j > 800 (the weighted sums' sups over j, the analogue of Θ; the tails of the stages beyond 800 are printed
apart and are at most 3.3×10⁻² of L0's partial sum and 2.5×10⁻³ of every other); ν > 13; a closed form for the envelope
with exact first coefficients (B8+ is for the pure two-part envelope; L2e is the recursion); the other parts of the
increment (i = 1 near end, de-mixing j⁻², q′_m) and the head j < j₀ for tuned inputs; any ω but the physical one; the
first tuned order only.

**Forecast, scored** (`forecast.md`, written before any table was read). Hits: R1 changes the per-step factor by less
than 1.5× (1.46, 1.31, 1.23); R2 lands at 178 to 210 (forecast 100 to 300); the verdict no in the late unit; the true
growth above 4.36; the weight cost e^{3.2} per step (forecast e^{3.1}); B9 falls in the unit of (H2′) (0.012 per step);
the K = 13 run (10.7 min, forecast 12 to 25), L0 at ν = 13 (758, forecast about 750), true rest (15.2, forecast 15 to
18) and the local L2e (1.92, forecast 1.8 to 2.4). Misses: R1's f(7) = 395 is below the forecast 400 to 700; the phased
q-products (L3) give 138 to 180, above the forecast 20 to 100 (L3m gives 27 to 29); L2e at ν = 13 in the late unit is
22.9, below the forecast 25 to 30 (the window caveat above); the exact-first-coefficients envelope, which closes the
gap, was not forecast.

#### Reproduce

From `solver/proof/` with the venv, on the sprite (x86-64 Linux, `nice -n 10`):

```
python3 route3_late.py --dump T13.json 13 800            # 11 min, 0.5 GB (the tables of K = 13)
python3 route3_late.py --lemmas                          # 5 s; PASS (--mutate=c1small, c2small: exit 1)
python3 route3_late.py --planted                         # PASS (--mutate=qsmall, lplant: exit 1)
python3 route3_late.py --check T13.json                  # 13 s; PASS (--mutate=Esmall, qsmall, phase, P2, lplant, Asmall: exit 1)
python3 route3_late.py --verdict T13.json                # 13 s; the tables of this section (--mutate=Wsmall: exit 1)
```

### 10.12 The i = 1 near end, the de-mixing j⁻² terms and the tuned head, in the unit of (H2′) (#361)

Script `solver/proof/route3_open.py`, on `route3_late.py`'s tables and ladders and `route3_rest.py`'s constants. Written
2026-12-22 for issue #361. Status words as in AGENTS.md. Every table is in the unit of (H2′), U_ν = ν X̄_{ν−2}, with
X̄_μ = sup_l |x_{μ,l}|/|T^μ_l| (§10.4, attained at l = 0, X̄_1 = 1), unless its caption says "late". Logs, tables and
the dump are in `I361-sprite/open/` of the raw-data repository.

**Verdict.** (H2′) follows at ν = 3 to 13, in its own unit, for the model of §10.10.4 and under the hypotheses listed
below the table (*conditional*; the inputs X_m, f_m, ε_m, d_m are *numerical evidence*). The two parts that no bound
covered are now bounded: the i = 1 near-end and de-mixing j⁻² terms for j ≥ j₀ (their constant falls ×0.011 to ×0.014
per step), and the tuned head j < j₀ (the lemmas as they stand fail the unit, ×9.5 to ×39 per step; with the first three
coefficients of each input exact it passes at ×1.41 to ×1.47). (H2′) itself concerns j ≥ j₀ (§10.4), and there every
part falls with ν, so one C₂ serves every ν = 3 to 13. The head is not part of (H2′): it belongs to the whole Darboux
sum, which route 3 also needs and which grows by ×1.4 per step. What is still open for every ν is what the bounds are
built from: the tuned constants f_m and the peaks X_m of the inputs, which are the measured tables (*numerical evidence*
to ν = 13; the stretch run repeats the table to ν = 17, 10.12.6). Nothing here bounds them for ν ≥ 15, and an induction
in ν that uses absolute values does not produce them (10.12.6, Conjecture C; 10.13 proves two reasons). Parts of C₂(ν),
per-step factors c(ν)/c(ν − 2) at ν = 7 to 13, against 4.36:

| part of C₂(ν) | bound | factors of the bound | factors of the truth | status |
|---|---|---|---|---|
| 1/j part, j ≥ j₀ | 0 | — | 0 to rounding (≤ 10⁻³⁹ of U) | *proved* (§10.9), identity *checked* here |
| rest, i ≥ 2 (B9, §10.10) | C^rest | 0.0117, 0.0117, 0.012, 0.0124 | 4.1, 3.9, 3.3, 2.9 ×10⁻⁴ | *proved* given the numbers X_m |
| i = 1 near end and de-mixing j⁻² terms (new) | C^end | 0.0111, 0.0137, 0.0141, 0.0143 | 1.3, 0.51, 0.32, 0.24 ×10⁻³ | *proved* given X_m and (E1), (E2); (E) *numerical evidence* |
| head j < j₀, the lemmas as they stand (H_X) | peak X_m | 9.5, 12.8, 22.5, 38.6 | 1.46, 1.45, 1.43, 1.41 | **fails the unit** |
| head, with the first three coefficients of each input exact (H₃) | | 1.47, 1.44, 1.42, 1.41 | same | *proved* given X_m and x_{m,0..2} |
| whole Darboux sum, Σ_j abs(ΔR_j)/U | B9 + end + H₃ | 1.47, 1.44, 1.42, 1.41 | 1.46, 1.45, 1.43, 1.41 | head-dominated |

Hypotheses behind the verdict, each named. (a) The model of §10.10.4: the first tuned order, top-degree tables only, no
ψ term, real ω = 2π/1.64389375, the tuned multipliers vanish exactly. (b) The numbers X_m = sup_l |u_m(l)|, u_m =
x_m/T^1, are the maxima over l ≤ 800 of the tables, and no larger value occurs beyond (Proposition D below gives
|u_m(l)| ≤ |q_m| + ε_m/(l + 1) there, with ε_m below). (c) The tuned constants f_m (so E_k, g^{(k)}_1 and x_{m,0..2})
are those of the 640-bit phys fit, whose error is at most 5×10⁻²⁹ of f (§10.7). (d) (E1), (E2) of 10.12.3 for the end
terms: measured at l < 800, and implied for all l by Proposition D given the pointwise increment bounds of the lower
orders. (e) The sups of the end bounds over j > 800 are read from probes at j up to 1.6×10⁶, within 0.1% of the table's
maximum. (f) ν ≤ 13.

#### 10.12.1 The exact list, and the identity

At the first tuned order ΔR_j/K_ν = near_j + dem_j + rest_j for every j ≥ 0, where near_j are the i = 1 terms of Ss_j
and Sd_{j+1}, dem_j the de-mixing and rest_j the i ≥ 2 terms of §10.10.1 (the far end i = j + 1 of Sd is in rest). With
u_m(l) = x_{m,l}/T^1_l, q_m = q_1[ε^{m−1}]e^P exact (§10.9.3), δ_m = u_m − q_m, Θ_m(l) = Ss_{m,l}/T^1_l, a^λ_j the
Kummer step, P_j = (a^1_j − a^ν_j)/a^ν_j, Φ_j(m) = c_j(2j − 1 + imω)/a^1_{j−1}, ν1_j(m) = (Φ_j(m) + 1)/a^ν_j − 2/j and
μ1_j = P_j − iω(1 − ν)/j, the identity for j ≥ 1 is

```math
\frac{\Delta R_j}{K_\nu}=\underbrace{A_j}_{=0}+\mathrm{rest}_j+\sum_k\big(N1+N2+N3+N4+M1+M2+M3\big)_k ,
```

per channel (k, m = ν − k), with ρ_j = T^1_j/T^ν_j:

| term | value | what it is |
|---|---|---|
| A_j | (ρ_j/j)[−2 Σ_k g_1 q_m + iω(1 − ν) Σ_k E_k q_m] | the 1/j part: near-end lead plus de-mixing lead, 0 by §10.9 |
| N1 | −ρ_j g_1 q_m ν1_j(m) | rational part of the near end, exact q_m |
| N2, N3 | −ρ_j g_1 Φ_j(m) δ_m(j − 1)/a^ν_j, −ρ_j g_1 δ_m(j)/a^ν_j | the 1/l correction of u at j − 1 and j |
| N4 | +ρ_j g_1 c_jΘ_m(j − 1)/(a^1_{j−1}a^ν_j) | the i ≥ 2 part of Ss in the near end |
| M1 | +ρ_j E_k q_m μ1_j | rational part of the de-mixing |
| M2 | +ρ_j E_k P_j δ_m(j + 1) | cross term |
| M3 | +ρ_j E_k (u_m(j + 1) − u_m(j)) | the q′_m part of §10.9.6 item 2 |

*Proof* (equalities, 10.12.2 L1). x_{m,l} = T^1_lu_m(l), s_{m,l} = T^1_l[(2l + 1 + imω)u_m(l) − Θ_m(l)], T^1_{j−1} =
T^1_j/a^1_{j−1}, T^ν_{j+1} = a^ν_jT^ν_j and ρ_{j+1} = ρ_ja^1_j/a^ν_j turn near_j and dem_j into ρ_j times brackets in
u_m and Θ_m. Then u = q + δ. ∎

**What no bound covered before:** N1 to N4 and M1 to M3, that is the i = 1 near end and the de-mixing minus their 1/j
leads. §10.10's rest part covers nothing of them (its sums start at i = 2), §10.9 covers only A_j. Nothing else is
missing: there is no far-end term outside rest_j, no ψ term at this order, and no i = 2 near-end term outside rest_j.
The head j < j₀ is the other open part (10.12.5).

`python3 route3_open.py --identity F` (J = 800, K = 13 dump with 75-digit strings, tables at 256 bits; the 45-digit dump
of §10.11 gave 3×10⁻²³ at ν = 11, j = 200, the digits of the strings times a cancellation of 3×10²²). Bar 10⁻³⁰ of
|ΔR_j|; ΔR_j is `route3_tuned`'s exact recursion (dump) for 2 ≤ j ≤ 200; for 0 ≤ j ≤ 200 the increment of R_j/K = (x_ν +
Σ E x_m)_j/T^ν_j from the table x_ν is the other reference:

| ν | worst \|ΔR − (near + dem + rest)\|/\|ΔR\| | worst \|ΔR − (A + rest + list)\|/\|ΔR\| | worst \|A\|/\|near lead\| | near + dem + rest against the x_ν increment, 0 ≤ j ≤ 200 |
|---|---|---|---|---|
| 3 | 4.24×10⁻⁵⁸ | 1.65×10⁻⁵⁹ | 1.68×10⁻⁶¹ | 4.28×10⁻⁵⁸ |
| 5 | 2.66×10⁻⁵² | 1.03×10⁻⁵³ | 2.58×10⁻⁵⁵ | 2.69×10⁻⁵² |
| 7 | 1.32×10⁻⁴⁷ | 5.60×10⁻⁴⁹ | 1.31×10⁻⁵⁰ | 1.33×10⁻⁴⁷ |
| 9 | 1.56×10⁻⁴³ | 6.83×10⁻⁴⁵ | 1.09×10⁻⁴⁶ | 1.57×10⁻⁴³ |
| 11 | 3.45×10⁻⁴⁰ | 2.02×10⁻⁴¹ | 2.02×10⁻⁴³ | 3.46×10⁻⁴⁰ |

**Controls** (each exits 1): `--mutate=drop_N4`, `drop_M2`, `dup_N3` (N3 counted twice), `rest_i1` (rest from i = 1,
which counts the near end twice) and `drop_Ldem` (the de-mixing lead left out of A). At ν = 11 the worst relative
differences become 3.0, 24, 6.9, 34 and 45. At ν = 3 the first three do not fire, since the only input is the
background, u_1 = −i exactly, so N2, N3, N4, M2 and M3 are 0 there; from ν = 5 they do.

#### 10.12.2 The lemmas (hand proofs; every ≤ is an upper bound on the exact value on its left)

Notation of §10.10.1. m = ν − k, r_l = |a^1_l| = t_{l+1}/t_l, X_m = sup_l |u_m(l)|, ς_m of B8s, γ_k and G_k of B8.

**L2 (the head, near end, any j ≥ 0).** |near_j| ≤ |ρ_{j+1}| Σ_k |g^{(k)}_1| [ 1_{j≥1}|c_j|((2j − 1 + mω)X_m +
ς_m)/(r_{j−1}r_j) + X_m/r_j ], and |g^{(k)}_1| ≤ γ_k. *Proof.* B8s at l = j − 1: |s_{m,j−1}| ≤ ((2j − 1 + mω)X_m +
ς_m)t_{j−1}. Also |x_{m,j}| ≤ X_mt_j, 1/|T^ν_{j+1}| = |ρ_{j+1}|/t_{j+1}, t_{j−1}/t_{j+1} = 1/(r_{j−1}r_j) and
t_j/t_{j+1} = 1/r_j. ∎

**L3 (the head, de-mixing, any j ≥ 0).** |dem_j| ≤ Σ_k |E_k| X_m (|ρ_{j+1}| + |ρ_j|). *Proof.* x_{m,l}/T^ν_l =
ρ_lu_m(l). ∎

**L4 (the head, rest, any j ≥ 0; B9's per-j form).** |rest_j| ≤ |ρ_{j+1}| Σ_k G_k [ |c_j|(X_m(U_j + mωV′_j) + ς_mV′_j) +
X_mV_j ], with U_j, V′_j, V_j the finite sums of B9. *Proof.* B9's proof up to "each channel gives at most" uses B8, B8s
and |T^ν_{j+1}| = t_{j+1}/|ρ_{j+1}| only. Its later lines replace |c_j| by c̄ and mω/j by ω/κ (both need j ≥ κν) and
U_j, V′_j, V_j by sups over j ≥ J₀. For j < j₀ the exact |c_j| and the exact finite sums stay. ∎

**Small numbers** (`--lemmas F`, ν = 3, 5; j = 1, 5, 10). Directions: |ρ_{j+1}| ≤ |ρ_j| (B2(i)); exact |near_j|,
|dem_j|, |rest_j| ≤ their bounds H_X (L2 to L4: peak X_m, γ_k, G_k, ς_m) and H_e (the L2e envelope). At j = 1 the dump
has no ΔR (it starts at j = 2), so the last column is empty there; the identity at j = 0, 1 is in 10.12.1's last column.

| ν | j | abs(ρ_j) | abs(ρ_{j+1}) (<= abs(ρ_j), B2(i)) | abs(near_j) | H_X near | H_e near | abs(dem_j) | H_X dem | H_e dem | abs(rest_j) | H_X rest | H_e rest | abs(ΔR − (near+dem+rest)) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 1 | 0.1272 | 0.02376 | 0.002122 | 0.002402 | 0.002402 | 0.003715 | 0.004937 | 0.004937 | 0.0008838 | 0.002767 | 0.0008838 | n/a (j = 1 is not in the dump) |
| 3 | 5 | 0.001168 | 0.0006493 | 2.985×10⁻⁵ | 3.578×10⁻⁵ | 3.578×10⁻⁵ | 3.057×10⁻⁵ | 5.942×10⁻⁵ | 5.942×10⁻⁵ | 6.301×10⁻⁵ | 0.0002053 | 0.0001031 | 3.1×10⁻⁷⁹ |
| 3 | 10 | 0.0001576 | 0.0001265 | 3.045×10⁻⁶ | 3.365×10⁻⁶ | 3.365×10⁻⁶ | 3.029×10⁻⁶ | 9.293×10⁻⁶ | 9.293×10⁻⁶ | 1.12×10⁻⁶ | 8.69×10⁻⁶ | 3.952×10⁻⁶ | 4.5×10⁻⁷⁹ |
| 5 | 1 | 0.04635 | 0.003299 | 1.836×10⁻⁵ | 0.0003507 | 2.015×10⁻⁵ | 5.619×10⁻⁵ | 0.0002019 | 9.553×10⁻⁵ | 8.44×10⁻⁶ | 0.0002817 | 8.627×10⁻⁶ | n/a (j = 1 is not in the dump) |
| 5 | 5 | 1.438×10⁻⁵ | 4.239×10⁻⁶ | 1.395×10⁻⁸ | 1.368×10⁻⁷ | 5.446×10⁻⁸ | 2.155×10⁻⁸ | 7.573×10⁻⁸ | 3.92×10⁻⁸ | 1.055×10⁻⁷ | 1.52×10⁻⁶ | 2.082×10⁻⁷ | 2.7×10⁻⁸² |
| 5 | 10 | 1.618×10⁻⁷ | 9.321×10⁻⁸ | 7.48×10⁻¹¹ | 1.082×10⁻⁹ | 1.737×10⁻¹⁰ | 5.458×10⁻¹¹ | 1.037×10⁻⁹ | 3.605×10⁻¹⁰ | 7.13×10⁻¹¹ | 5.829×10⁻⁹ | 5.054×10⁻¹⁰ | 1.8×10⁻⁸³ |

So B8, B8s and B9's per-j inequality hold for j < j₀ as they stand; only B9's uniform constant needs j ≥ j₀. The 1/j
part has no head in this sense: its identity A_j = 0 is exact for every j ≥ 1, but the two leads are only the leading
terms, and for j < j₀ the remainders N and M are not small (the bump of (l + 1)|δ_m(l)| at l = 3 to 9 is 4 to 130 times
its late value, §10.11.3). So near_j and dem_j are bounded as wholes by L2 and L3, with no cancellation.

**L5 (the end terms, j ≥ j₀).** Let (E1) |δ_m(l)| ≤ ε_m/(l + 1) and (E2) |u_m(l + 1) − u_m(l)| ≤ d_m/((l + 1)(l + 2))
for l ≥ j − 1, let ρ̄ ≥ |ρ_j| (B2(i): ρ̄ = |ρ_{j₀}|; keeping |ρ_j| in its place gives the pointwise form L6 uses), and
|Θ_m| ≤ ς_m (B8s: |Ss_{m,l}| ≤ ς_mt_l). Then

```math
|N1+M1|=|\rho_j|\Big|\sum_k(-g_1q_m\,\nu1_j(m)+E_kq_m\,\mu1_j)\Big|\ \text{(exact)},\quad
|N2|\le\bar\rho\sum_k\frac{|g_1||\Phi_j(m)|\,\varepsilon_m}{j\,|a^\nu_j|},\quad |N3|\le\bar\rho\sum_k\frac{|g_1|\,\varepsilon_m}{(j+1)|a^\nu_j|},
```

```math
|N4|\le\bar\rho\sum_k\frac{|g_1||c_j|\,\varsigma_m}{|a^1_{j-1}||a^\nu_j|},\quad |M2|\le\bar\rho\sum_k\frac{|E_k||P_j|\,\varepsilon_m}{j+2},\quad |M3|\le\bar\rho\sum_k\frac{|E_k|\,d_m}{(j+1)(j+2)} .
```

*Proof.* Triangle inequality over k, then (E1) at l = j − 1, j, j + 1 for N2, N3, M2 and (E2) at l = j for M3, then
|ρ_j| ≤ ρ̄. N1 + M1 carries no δ: it is exact in the constants g_1, E_k, q_m and rational in j, so its complex sum over
k is taken before the modulus. ∎

**Small numbers for L5** (`--lemmas F`; ν = 3, 5, at j = j₀ = 10, the first j where its envelope is valid; exact ≤ bound
is the direction; at ν = 3 the only input is the background, u_1 = −i, so every term but N1 + M1 is 0 up to rounding,
and N4's bound is exactly 0 since ς_1 = 0):

| ν | term | exact | bound | exact <= bound |
|---|---|---|---|---|
| 3 | N1M1 | 5.713×10⁻⁷ | 5.713×10⁻⁷ | yes |
| 3 | N2 | 7.718×10⁻⁸¹ | 4.629×10⁻⁷² | yes |
| 3 | N3 | 6.474×10⁻⁸¹ | 3.799×10⁻⁷² | yes |
| 3 | N4 | 1.625×10⁻⁸¹ | 0 | yes |
| 3 | M2 | 2.267×10⁻⁸⁰ | 7.224×10⁻⁷² | yes |
| 3 | M3 | 5.407×10⁻⁸⁰ | 1.784×10⁻⁶⁹ | yes |
| 3 | sum | 5.713×10⁻⁷ | 5.713×10⁻⁷ | yes |
| 5 | N1M1 | 6.541×10⁻¹² | 6.541×10⁻¹² | yes |
| 5 | N2 | 1.445×10⁻¹¹ | 1.445×10⁻¹¹ | yes |
| 5 | N3 | 8.198×10⁻¹² | 8.817×10⁻¹² | yes |
| 5 | N4 | 1.103×10⁻¹¹ | 1.491×10⁻¹⁰ | yes |
| 5 | M2 | 3.422×10⁻¹¹ | 3.58×10⁻¹¹ | yes |
| 5 | M3 | 4.781×10⁻¹² | 1.066×10⁻¹¹ | yes |
| 5 | sum | 2.283×10⁻¹¹ | 2.253×10⁻¹⁰ | yes |

**L6 (Proposition D: the envelopes follow from the increments below).** Let m ≥ 3 be odd, R^{(m)}_j → 0, and
|ΔR^{(m)}_i/K_m| ≤ B_m|ρ^{(m)}_i|/i² for i ≥ i₀ (the pointwise form of (H2′) with the weight kept, which B9's
|ρ_{j+1}|Λ/j² and L5 give, since |ρ_{j+1}| ≤ |ρ_j|). Then for l ≥ i₀, with δ_1 = 0,

```math
|\delta_m(l)|\le\sum_{m'\lt m}|E_{m-m'}||\delta_{m'}(l)|+\frac{B_m}{l-1},\qquad
|u_m(l+1)-u_m(l)|\le\sum_{m'\lt m}|E_{m-m'}||u_{m'}(l+1)-u_{m'}(l)|+B_m\Big[\frac{|a^m_l/a^1_l|}{l^2}+\frac{|a^m_l/a^1_l-1|}{l-1}\Big].
```

*Proof.* R_l/K_m = (x_{m,l} + Σ E x_{m',l})/T^m_l = ρ^{(m)}_l[u_m(l) + Σ_{m'}E_{m−m'}u_{m'}(l)], and the tuning relation
q_m + ΣE q_{m'} = 0 (§10.9.3) turns this into δ_m(l) + ΣEδ_{m'}(l) = R_l/(Kρ_l). Next R_l/K = −Σ_{i≥l}ΔR_i/K, |ρ_i| ≤
|ρ_l| for i ≥ l, and Σ_{i≥l}i⁻² ≤ 1/(l − 1), so |R_l/(Kρ_l)| ≤ B_m/(l − 1). For the difference, R_{l+1}/(Kρ_{l+1}) −
R_l/(Kρ_l) = ΔR_l/(Kρ_{l+1}) + (R_l/(Kρ_l))(ρ_l/ρ_{l+1} − 1), and ρ_l/ρ_{l+1} = a^m_l/a^1_l. ∎

Consequence: (E1), (E2) at the orders m ≤ ν − 2 for l ≥ 2ν − 1 (≥ j₀(m), as m ≤ ν − 2) follow from the pointwise bounds
B_{m′}, m′ ≤ m, of the lower orders and nothing about the tables beyond l = 800. That is the induction in ν of 10.12.6.
One exception: at ν = 5 the first j = 10 reads l = 9 < i₀(3) = 10, which the table covers and L6 does not (for ν ≥ 7, j₀
− 1 = 2ν − 1 ≥ 2m + 3).

#### 10.12.3 The end terms for j ≥ j₀ (item 2)

**Forecast first** (`forecast.md`, written before any run): C^end falls per step by 0.003 to 0.05 in the unit of (H2′),
since ρ̄_ν falls by about 10⁻³ per step and X̄_{ν−2} by 8.6×10⁻³, and it grows by about 25 per step in the late unit.

(E1) and (E2) are measured for l ≥ j₀ − 1 over l < 800: ε_m = max (l + 1)|δ_m(l)|, d_m = max (l + 1)(l + 2)|u_m(l + 1) −
u_m(l)|. They had settled: the maxima over l < 400 are at least 0.976 of those over l < 800 at every ν (gate 0.9). ς_m
is B8s's (*proved*), not measured. `python3 route3_open.py --bound F`; caption: in the unit of (H2′), U = ν X̄_{ν−2}.

| ν | j0 | ρ̄ = abs(ρ_{j0}) | Xbar_{ν−2} | ε_{ν−2} | d_{ν−2} | ε, d settled (max over l < J/2 / max over l < J) | ρ monotone |
|---|---|---|---|---|---|---|---|
| 3 | 10 | 0.0001576 | 1 | 2.862×10⁻⁶⁵ | 4.57×10⁻⁶² | 1.000 | yes |
| 5 | 10 | 1.618×10⁻⁷ | 0.008576 | 0.09017 | 0.2659 | 1.000 | yes |
| 7 | 14 | 3.273×10⁻¹¹ | 7.336×10⁻⁵ | 0.004965 | 0.005009 | 1.000 | yes |
| 9 | 18 | 6.078×10⁻¹⁵ | 6.28×10⁻⁷ | 0.0001685 | 0.000168 | 0.994 | yes |
| 11 | 22 | 1.079×10⁻¹⁸ | 5.377×10⁻⁹ | 4.244×10⁻⁶ | 4.214×10⁻⁶ | 0.986 | yes |
| 13 | 26 | 1.863×10⁻²² | 4.604×10⁻¹¹ | 8.957×10⁻⁸ | 8.85×10⁻⁸ | 0.976 | yes |

Every one of the six bounds of L5 is at least the exact term at every ν = 3 to 13 and j₀ ≤ j ≤ 798, and so is their sum
against the exact list (worst ratio 1 for N1 + M1, at j = j₀, where |ρ_j| = ρ̄; 1, 0.93, 0.96 and 0.45 at ν = 5 for N2,
N3, M2 and M3). Caption: the constants, max over j of j²·(term)/U in the unit of (H2′), U = ν X̄_{ν−2}, as bound \|
exact; the last columns are the sum of the bounds and the exact list:

| ν | N1 + M1 | N2 | N3 | N4 | M2 | M3 | sum of bounds | exact list | bound / exact | scaled bound at j = J−2 / its max |
|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 2.529×10⁻⁵ \| 1.904×10⁻⁵ | 1.878×10⁻⁷⁰ \| 1.646×10⁻⁷¹ | 1.876×10⁻⁷⁰ \| 1.656×10⁻⁷¹ | 0 \| 1.68×10⁻⁷⁸ | 3.746×10⁻⁷⁰ \| 3.294×10⁻⁷¹ | 7.822×10⁻⁶⁸ \| 6.838×10⁻⁶⁹ | 2.529×10⁻⁵ | 1.904×10⁻⁵ | 1.328 | 1 |
| 5 | 2.461×10⁻⁸ \| 1.526×10⁻⁸ | 4.251×10⁻⁸ \| 3.37×10⁻⁸ | 4.245×10⁻⁸ \| 1.912×10⁻⁸ | 4.869×10⁻⁷ \| 2.573×10⁻⁸ | 1.695×10⁻⁷ \| 7.98×10⁻⁸ | 3.27×10⁻⁸ \| 1.115×10⁻⁸ | 7.98×10⁻⁷ | 5.325×10⁻⁸ | 14.99 | 1 |
| 7 | 2.338×10⁻¹¹ \| 2.064×10⁻¹¹ | 5.158×10⁻¹¹ \| 3.751×10⁻¹¹ | 5.15×10⁻¹¹ \| 2.334×10⁻¹¹ | 8.396×10⁻⁹ \| 2.1×10⁻¹¹ | 3.097×10⁻¹⁰ \| 1.083×10⁻¹⁰ | 1.402×10⁻¹¹ \| 5.623×10⁻¹² | 8.845×10⁻⁹ | 6.668×10⁻¹¹ | 132.6 | 1 |
| 9 | 1.628×10⁻¹⁴ \| 1.348×10⁻¹⁴ | 3.66×10⁻¹⁴ \| 2.266×10⁻¹⁴ | 3.654×10⁻¹⁴ \| 1.426×10⁻¹⁴ | 1.206×10⁻¹⁰ \| 9.093×10⁻¹⁵ | 2.979×10⁻¹³ \| 5.998×10⁻¹⁴ | 9.886×10⁻¹⁵ \| 1.924×10⁻¹⁵ | 1.21×10⁻¹⁰ | 3.374×10⁻¹⁴ | 3588 | 1 |
| 11 | 7.81×10⁻¹⁸ \| 6.213×10⁻¹⁸ | 1.922×10⁻¹⁷ \| 1.02×10⁻¹⁷ | 1.919×10⁻¹⁷ \| 6.47×10⁻¹⁸ | 1.709×10⁻¹² \| 3.132×10⁻¹⁸ | 2.008×10⁻¹⁶ \| 2.3×10⁻¹⁷ | 5.27×10⁻¹⁸ \| 4.443×10⁻¹⁹ | 1.709×10⁻¹² | 1.096×10⁻¹⁷ | 1.56×10⁵ | 1 |
| 13 | 3.062×10⁻²¹ \| 2.381×10⁻²¹ | 8.325×10⁻²¹ \| 3.888×10⁻²¹ | 8.309×10⁻²¹ \| 2.472×10⁻²¹ | 2.438×10⁻¹⁴ \| 9.474×10⁻²² | 1.082×10⁻¹⁹ \| 7.42×10⁻²¹ | 2.35×10⁻²¹ \| 1.183×10⁻²² | 2.438×10⁻¹⁴ | 2.659×10⁻²¹ | 9.168×10⁶ | 1 |

The bound's scaled value rises to a limit, so the table's maximum is at its last j. For j > 800 the pieces are rational
in j with ε, d fixed, and the value at j = 1600, …, 1.6×10⁶ is within 0.1% of the table's maximum (the constants above
are the larger of the two). Caption: j²·(sum of the six bounds)/U, the unit of (H2′):

| ν | max over table range | j = 1600 | 6400 | 25600 | 102400 | 409600 | 1638400 | sup (table and probes) / table max |
|---|---|---|---|---|---|---|---|---|
| 3 | 2.529×10⁻⁵ | 2.53×10⁻⁵ | 2.531×10⁻⁵ | 2.531×10⁻⁵ | 2.531×10⁻⁵ | 2.531×10⁻⁵ | 2.531×10⁻⁵ | 1.0010 |
| 5 | 7.98×10⁻⁷ | 7.984×10⁻⁷ | 7.987×10⁻⁷ | 7.987×10⁻⁷ | 7.988×10⁻⁷ | 7.988×10⁻⁷ | 7.988×10⁻⁷ | 1.0010 |
| 7 | 8.845×10⁻⁹ | 8.846×10⁻⁹ | 8.847×10⁻⁹ | 8.847×10⁻⁹ | 8.847×10⁻⁹ | 8.847×10⁻⁹ | 8.847×10⁻⁹ | 1.0003 |
| 9 | 1.21×10⁻¹⁰ | 1.211×10⁻¹⁰ | 1.211×10⁻¹⁰ | 1.211×10⁻¹⁰ | 1.211×10⁻¹⁰ | 1.211×10⁻¹⁰ | 1.211×10⁻¹⁰ | 1.0002 |
| 11 | 1.709×10⁻¹² | 1.71×10⁻¹² | 1.71×10⁻¹² | 1.71×10⁻¹² | 1.71×10⁻¹² | 1.71×10⁻¹² | 1.71×10⁻¹² | 1.0004 |
| 13 | 2.438×10⁻¹⁴ | 2.439×10⁻¹⁴ | 2.439×10⁻¹⁴ | 2.439×10⁻¹⁴ | 2.439×10⁻¹⁴ | 2.439×10⁻¹⁴ | 2.439×10⁻¹⁴ | 1.0005 |

- C^end bound, unit of (H2'): 7: 0.01108, 9: 0.01368, 11: 0.01412, 13: 0.01427; slope s = -2.158 (e^(2s) = 0.01335 per
  step); passes 4.36
- C^end exact, unit of (H2'): 7: 0.001252, 9: 0.0005059, 11: 0.0003247, 13: 0.0002428; slope s = -3.844 (e^(2s) =
  0.0004584 per step); passes 4.36
- C^end bound, late unit (not (H2')'s): 7: 539.9, 9: 781.7, 11: 854, 13: 873.3; slope s = 3.318 (e^(2s) = 762.1 per
  step); FAILS 4.36

**Reading.** In the unit of (H2′) the end bound falls by 0.011 to 0.014 per step, against 4.36 allowed, and the exact
list by 2.4×10⁻⁴ to 1.3×10⁻³. In the late unit the same bound grows 540 to 870 per step and fails, as the rest does
(§10.11): the causes found there (the weight ρ̄_ν against the late |ρ|, the peak of the input against its late
amplitude) belong to the unit, not to the bound, and are not separated again here. The sum of the bounds is 15 to 10⁷
times the exact list at ν ≥ 5 and growing: N4 (B8s's ς_m against the actual Θ_m, 0.07 to 5×10⁻⁸ of it) dominates the
bound from ν = 5, and the exact N2 to M3 largely cancel one another and N1 + M1 (§10.12.1 table). The bound passes with
a margin of 300 per step, so this loss is harmless in the unit.

**Controls** (exit 1): `--mutate=eps_small` (ε/3), `d_small` (d/3), `var_small` (ς/20) and `plant` (3× the bound added
to the exact list at five j): each is caught by the gate of rule 3, at ν = 5 to 13.

#### 10.12.4 Proposition D against the tables

L6 is *proved* by hand. Its inequalities are tested with B_m measured from the tables of each order m (the exact
ΔR^{(m)}, with its own weight ρ^{(m)}); ε_m and d_m are the maxima over j₀(m) ≤ l < 800, and the right sides use the
measured ε_{m′}, d_{m′} of the lower orders and the exact E_k (`--lemmas`; direction: measured ≤ right side):

| m | j0(m) | B_m | eps_m (measured) | bound | d_m (measured) | bound |
|---|---|---|---|---|---|---|
| 3 | 10 | 0.5563 | 0.08827 | 0.6799 | 0.1192 | 6.887 |
| 5 | 10 | 0.05686 | 0.005677 | 0.07238 | 0.02138 | 1.438 |
| 7 | 14 | 0.00172 | 0.0001685 | 0.002221 | 0.000168 | 0.05925 |
| 9 | 18 | 3.501×10⁻⁵ | 4.244×10⁻⁶ | 4.865×10⁻⁵ | 4.214×10⁻⁶ | 0.001511 |
| 11 | 22 | 5.787×10⁻⁷ | 8.957×10⁻⁸ | 9.299×10⁻⁷ | 8.85×10⁻⁸ | 3.007×10⁻⁵ |

The ε bound is 8 to 13 times the measured ε_m, the d bound 58 to 360 times d_m. So (E1) is nearly the content of the
lower orders' increment bounds, and the end terms of order ν are bounded by the increments of the orders below. The
right sides are the numbers an induction in ν carries (10.12.6).

#### 10.12.5 The tuned head j < j₀ (item 3)

**Which lemma holds as it stands.** B8 and B8s hold for every i and l. B9's per-j inequality (L4) and B7h for the near
end and de-mixing (L2, L3) hold for every j ≥ 0, with exact finite sums. What is not available for j < j₀ is B9's
uniform constant (it needs j ≥ κν and the sups over j ≥ J₀) and any cancellation of the 1/j part. The head is then
bounded termwise by L2 to L4, with the peak X_m of every input (H_X), or with an envelope that keeps early coefficients
exact (H_L, H_e).

**Truth and bounds** (`--head F`). Caption: Σ_{0≤j<j₀} |ΔR_j/K_ν| over U = ν X̄_{ν−2}, the unit of (H2′), j₀ = max(2ν,
10). H_X: L2 to L4 with the peak X_m and γ_k, G_k, ς_m. H_e: the L2e ladder of §10.11 (first 16 coefficients of each u_m
exact, E_∞ beyond) with L2 and L3 in its envelope. Both are at least the exact head at every part and every j (gate).

| ν | j0 | truth / U | near | dem | rest (each / U) | H_X / U | H_e / U | H_X / truth | H_e / truth | worst exact / bound, H_X, H_e |
|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 10 | 0.01113 | 0.002237 | 0.01127 | 0.0007624 | 0.01924 | 0.01773 | 1.729 | 1.593 | 1, 1 |
| 5 | 10 | 0.01592 | 0.001347 | 0.01687 | 0.000375 | 0.1355 | 0.02626 | 8.512 | 1.649 | 0.543, 1 |
| 7 | 14 | 0.02323 | 0.0009722 | 0.02421 | 0.0002539 | 1.291 | 0.0387 | 55.57 | 1.666 | 0.606, 1 |
| 9 | 18 | 0.03359 | 0.0007593 | 0.03432 | 0.0001932 | 16.53 | 0.05585 | 492.1 | 1.663 | 0.613, 1 |
| 11 | 22 | 0.04798 | 0.0006225 | 0.04839 | 0.0001565 | 372.7 | 0.07926 | 7768 | 1.652 | 0.613, 1 |
| 13 | 26 | 0.06769 | 0.0005273 | 0.0678 | 0.0001316 | 1.438×10⁴ | 0.1109 | 2.124×10⁵ | 1.639 | 0.605, 1 |

- head truth, unit of (H2'): 7: 1.459, 9: 1.446, 11: 1.428, 13: 1.411; slope s = 0.181 (e^(2s) = 1.436 per step); passes
  4.36
- head H_X (the lemmas as they stand, peak X_m), unit of (H2'): 7: 9.524, 9: 12.81, 11: 22.55, 13: 38.57; slope s =
  1.440 (e^(2s) = 17.83 per step); FAILS 4.36
- head H_e (first 16 coefficients exact), unit of (H2'): 7: 1.474, 9: 1.443, 11: 1.419, 13: 1.4; slope s = 0.180 (e^(2s)
  = 1.433 per step); passes 4.36

**What fails, and what repairs it.** The lemmas as they stand fail the unit: H_X grows by 9.5, 13, 23 and 39 per step,
and H_X/truth by 8.5, 56, 490, 7800 and 2×10⁵ at ν = 5 to 13. The loss is the peak X_m (0.1 to 7×10⁻⁵ against the tuned
constant |x_{m,0}| = X̄_m, a ratio of 12, 150, 1600 and 14000 at m = 3 to 9): in the head the inputs enter at l = 0, 1,
2, where the weights |ρ_l| are largest (1 at l = 0, then falling steeply) and the true |u_m(l)| is far below the peak,
so the peak is used where the true size is the tuned constant's. Keeping |u_m(l)| exact for l < L and the peak beyond
(H_L) shows how little is needed. The peak against the tuned constant first:

| ν | X_{ν−2} (peak) | Xbar_{ν−2} | ratio |
|---|---|---|---|
| 3 | 1 | 1 | 1 |
| 5 | 0.1069 | 0.008576 | 12.47 |
| 7 | 0.01094 | 7.336×10⁻⁵ | 149.2 |
| 9 | 0.0009806 | 6.28×10⁻⁷ | 1561 |
| 11 | 7.656×10⁻⁵ | 5.377×10⁻⁹ | 1.424×10⁴ |
| 13 | 5.269×10⁻⁶ | 4.604×10⁻¹¹ | 1.145×10⁵ |

and then H_L / U, the unit of (H2′), U = ν X̄_{ν−2} (the ladder with exact weighted sums, valid for the envelope it is
given):

| ν | H_X (L = 0) / U | L = 1 | L = 2 | L = 3 | L = 5 | L = 8 | truth / U |
|---|---|---|---|---|---|---|---|
| 3 | 0.01924 | 0.01773 | 0.01773 | 0.01773 | 0.01773 | 0.01773 | 0.01113 |
| 5 | 0.1355 | 0.03195 | 0.02641 | 0.02626 | 0.02626 | 0.02626 | 0.01592 |
| 7 | 1.291 | 0.07629 | 0.03966 | 0.03872 | 0.0387 | 0.0387 | 0.02323 |
| 9 | 16.53 | 0.2614 | 0.05994 | 0.05595 | 0.05585 | 0.05585 | 0.03359 |
| 11 | 372.7 | 1.148 | 0.09485 | 0.07958 | 0.07926 | 0.07926 | 0.04798 |
| 13 | 1.438×10⁴ | 5.475 | 0.1687 | 0.1119 | 0.1109 | 0.1109 | 0.06769 |

- head H_L, L = 1: 7: 2.388, 9: 3.427, 11: 4.392, 13: 4.768; slope s = 0.650 (e^(2s) = 3.669 per step); FAILS 4.36
- head H_L, L = 2: 7: 1.502, 9: 1.511, 11: 1.582, 13: 1.779; slope s = 0.229 (e^(2s) = 1.581 per step); passes 4.36
- head H_L, L = 3: 7: 1.474, 9: 1.445, 11: 1.422, 13: 1.406; slope s = 0.181 (e^(2s) = 1.436 per step); passes 4.36
- head H_L, L = 5: 7: 1.474, 9: 1.443, 11: 1.419, 13: 1.4; slope s = 0.180 (e^(2s) = 1.433 per step); passes 4.36
- head H_L, L = 8: 7: 1.474, 9: 1.443, 11: 1.419, 13: 1.4; slope s = 0.180 (e^(2s) = 1.433 per step); passes 4.36

L = 3 passes, within a factor 1.65 of the truth, and L = 2 passes with a rising factor (1.50 to 1.78). **What is
missing, for the head, is the first three coefficients u_m(0), u_m(1), u_m(2) of every input, as functions of the tuned
constants.** They are not hypotheses about unmeasured behaviour: x_{m,0} = 2f_m, and the table obeys the forward
recursion x_{m,l+1} = a^m_lx_{m,l} − b^{(m)}_l (B7's proof; b^{(m)} is built from the lower tables and lapses, with no
de-mixing in it; `--lemmas` checks it to 10⁻⁷³ for ν = 3 to 9, j = 0 to 10), so x_{m,1} and x_{m,2} follow from x_{m,0}
and the lower tables' first coefficients in two steps of factors |a^m_l| (297 and 150 at m = 9). A proof for every ν
would carry these three numbers per input through the induction.

**The head is the de-mixing of the background input.** Its channel (k = ν − 1, m = 1) has u_1 = −i exactly, so
dem^{(1)}_j = −iE_{ν−1}(ρ_{j+1} − ρ_j) and Σ_{j<j₀}|dem^{(1)}_j| = |E_{ν−1}| Σ|ρ_{j+1} − ρ_j| ≥ |E_{ν−1}|(1 − |ρ_{j₀}|),
as the total variation of ρ is at least its drop from ρ_0 = 1 (*proved*, one line). It is 59 to 101% of the head at ν =
3 to 13 (101% at ν = 3, where the near and rest parts cancel against it a little):

| ν | abs(E_{ν−1}) | abs(E_{ν−1}) / Xbar_{ν−2} | that head / U | share of the whole head |
|---|---|---|---|---|
| 3 | 0.0327 | 0.0327 | 0.01127 | 1.0122 |
| 5 | 0.0005698 | 0.06645 | 0.01343 | 0.8433 |
| 7 | 8.809×10⁻⁶ | 0.1201 | 0.01724 | 0.7424 |
| 9 | 1.277×10⁻⁷ | 0.2033 | 0.02266 | 0.6746 |
| 11 | 1.769×10⁻⁹ | 0.329 | 0.02997 | 0.6247 |
| 13 | 2.368×10⁻¹¹ | 0.5144 | 0.03963 | 0.5856 |

- abs(E_{ν−1}) / Xbar_{ν−2}: 7: 1.807, 9: 1.693, 11: 1.618, 13: 1.564; slope s = 0.255 (e^(2s) = 1.665 per step); passes
  4.36

So the head of (H2′) is set by |E_{ν−1}|, a polynomial in the tuned constants f_1, …, f_{ν−2} (E = e^{−P}, P_k =
F²_k/(ikω), and E_{ν−1} contains −2F_1f_{ν−2}/(i(ν − 1)ω), the class-B part, linearly). Its ratio to X̄_{ν−2} grows by
1.8, 1.7, 1.6 and 1.56 per step, falling.

#### 10.12.6 The truth, the table of parts, and what is open (items 4 and 5)

**The actual maxima** (`--truth F`), exact recursion, ν = 3 to 13, J = 800. Caption: max over j₀ ≤ j ≤ 798 of j²|P_j|/U,
in the unit of (H2′), U = ν X̄_{ν−2}; the last column is the late unit (U = ν X̄^late, X̄^late the maximum of
|x_l|/|T^μ_l| over [J/2, J]), which is not (H2′)'s.

| ν | rest | the list (end terms) | 1/j part A | whole increment | the list / whole | late unit: whole (U late = ν Xlate) |
|---|---|---|---|---|---|---|
| 3 | 3.735×10⁻⁵ | 1.904×10⁻⁵ | 7.03×10⁻⁵⁸ | 2.685×10⁻⁵ | 0.7091 | 2.685×10⁻⁵ |
| 5 | 1.663×10⁻⁷ | 5.325×10⁻⁸ | 6.52×10⁻⁵² | 1.309×10⁻⁷ | 0.4069 | 0.003036 |
| 7 | 6.849×10⁻¹¹ | 6.668×10⁻¹¹ | 1.11×10⁻⁴⁷ | 2.731×10⁻¹¹ | 2.442 | 0.03088 |
| 9 | 2.643×10⁻¹⁴ | 3.374×10⁻¹⁴ | 2.76×10⁻⁴⁴ | 7.693×10⁻¹⁵ | 4.385 | 0.4969 |
| 11 | 8.635×10⁻¹⁸ | 1.096×10⁻¹⁷ | 9.07×10⁻⁴² | 2.913×10⁻¹⁸ | 3.76 | 11.38 |
| 13 | 2.535×10⁻²¹ | 2.659×10⁻²¹ | 6.07×10⁻⁴⁰ | 9.257×10⁻²² | 2.873 | 221.3 |

- truth, rest, unit of (H2'): 7: 0.0004119, 9: 0.0003859, 11: 0.0003267, 13: 0.0002935; slope s = -3.976 (e^(2s) =
  0.0003521 per step); passes 4.36
- truth, list, unit of (H2'): 7: 0.001252, 9: 0.0005059, 11: 0.0003247, 13: 0.0002428; slope s = -3.844 (e^(2s) =
  0.0004584 per step); passes 4.36
- truth, whole, unit of (H2'): 7: 0.0002087, 9: 0.0002817, 11: 0.0003787, 13: 0.0003177; slope s = -4.061 (e^(2s) =
  0.000297 per step); passes 4.36
- truth, whole, late unit: 7: 10.17, 9: 16.09, 11: 22.9, 13: 19.45; slope s = 1.415 (e^(2s) = 16.95 per step); FAILS
  4.36

**The table of parts** (`--verdict F`). Caption: each part of C₂(ν) in the unit of (H2′), U = ν X̄_{ν−2}; pointwise
parts are max_j j²|P_j|/U, heads and whole sums are Σ/U with Σ over j < j₀ or over all j, in the order bound | truth.
Per-step factors c(ν)/c(ν − 2) against 4.36 = e^{2×0.736}; the gate is ν = 7 to 13, and ν = 5 (a step from ν = 3, which
has no tuned input) is printed.

| part | ν = 5 | ν = 7 | ν = 9 | ν = 11 | ν = 13 | factors of the bound, ν = 5 / 7 / 9 / 11 / 13 | factors of the truth | bound passes | truth passes |
|---|---|---|---|---|---|---|---|---|---|
| 1/j part A_j (j >= j0) | 0 \| 6.52×10⁻⁵² | 0 \| 1.11×10⁻⁴⁷ | 0 \| 2.76×10⁻⁴⁴ | 0 \| 9.07×10⁻⁴² | 0 \| 6.07×10⁻⁴⁰ | — / — / — / — / — | 9.27×10⁵ / 1.7×10⁴ / 2.49×10³ / 329 / 66.9 | yes | yes |
| rest, B9 (L0) | 4.59×10⁻⁵ \| 1.66×10⁻⁷ | 5.37×10⁻⁷ \| 6.85×10⁻¹¹ | 6.28×10⁻⁹ \| 2.64×10⁻¹⁴ | 7.55×10⁻¹¹ \| 8.64×10⁻¹⁸ | 9.36×10⁻¹³ \| 2.53×10⁻²¹ | 0.0565 / 0.0117 / 0.0117 / 0.012 / 0.0124 | 0.00445 / 0.000412 / 0.000386 / 0.000327 / 0.000294 | yes | yes |
| rest, ladder L2e | 1.18×10⁻⁶ \| 1.66×10⁻⁷ | 8.83×10⁻¹⁰ \| 6.85×10⁻¹¹ | 5.48×10⁻¹³ \| 2.64×10⁻¹⁴ | 2.98×10⁻¹⁶ \| 8.64×10⁻¹⁸ | 1.3×10⁻¹⁹ \| 2.53×10⁻²¹ | 0.00895 / 0.000749 / 0.00062 / 0.000544 / 0.000437 | 0.00445 / 0.000412 / 0.000386 / 0.000327 / 0.000294 | yes | yes |
| end list N1..M3 | 7.98×10⁻⁷ \| 5.32×10⁻⁸ | 8.84×10⁻⁹ \| 6.67×10⁻¹¹ | 1.21×10⁻¹⁰ \| 3.37×10⁻¹⁴ | 1.71×10⁻¹² \| 1.1×10⁻¹⁷ | 2.44×10⁻¹⁴ \| 2.66×10⁻²¹ | 0.0316 / 0.0111 / 0.0137 / 0.0141 / 0.0143 | 0.0028 / 0.00125 / 0.000506 / 0.000325 / 0.000243 | yes | yes |
| head sum, H_X (lemmas as they stand) | 0.136 \| 0.0159 | 1.29 \| 0.0232 | 16.5 \| 0.0336 | 373 \| 0.048 | 1.44×10⁴ \| 0.0677 | 7.04 / 9.52 / 12.8 / 22.5 / 38.6 | 1.43 / 1.46 / 1.45 / 1.43 / 1.41 | NO | yes |
| head sum, H_3 (first 3 coefficients exact, peak beyond) | 0.0263 \| 0.0159 | 0.0387 \| 0.0232 | 0.0559 \| 0.0336 | 0.0796 \| 0.048 | 0.112 \| 0.0677 | 1.48 / 1.47 / 1.44 / 1.42 / 1.41 | 1.43 / 1.46 / 1.45 / 1.43 / 1.41 | yes | yes |
| head sum, H_e (first 16 exact, two-part tail) | 0.0263 \| 0.0159 | 0.0387 \| 0.0232 | 0.0558 \| 0.0336 | 0.0793 \| 0.048 | 0.111 \| 0.0677 | 1.48 / 1.47 / 1.44 / 1.42 / 1.4 | 1.43 / 1.46 / 1.45 / 1.43 / 1.41 | yes | yes |
| whole sum, B9 + end + H_X | 0.136 \| 0.0159 | 1.29 \| 0.0232 | 16.5 \| 0.0336 | 373 \| 0.048 | 1.44×10⁴ \| 0.0677 | 7.01 / 9.52 / 12.8 / 22.5 / 38.6 | 1.43 / 1.46 / 1.45 / 1.43 / 1.41 | NO | yes |
| whole sum, B9 + end + H_3 | 0.0263 \| 0.0159 | 0.0387 \| 0.0232 | 0.0559 \| 0.0336 | 0.0796 \| 0.048 | 0.112 \| 0.0677 | 1.47 / 1.47 / 1.44 / 1.42 / 1.41 | 1.43 / 1.46 / 1.45 / 1.43 / 1.41 | yes | yes |

The whole Darboux sum in the unit is head-dominated (the tail part is divided by j₀ − 1 and is at most 2×10⁻⁴ of the
head): 0.0111, 0.0159, 0.0232, 0.0336, 0.0480 and 0.0677 at ν = 3 to 13 for the truth.

**The cancellation that sets the tuned constant.** From R_J → 0 (tuning), exact:  x_{ν,0} = −Σ_m E_{ν−m}x_{m,0} −
Σ_{j≥0}ΔR_j/K_ν (`--head`, last table: |R_J/K| = 10⁻¹⁰ to 10⁻⁴⁴, the telescoping identity holds to 10⁻⁵⁵ and better).
Its three terms, over X̄_{ν−2}:

| ν | θ_ν measured | abs(sum E x_{m,0}) / Xbar | S_ν / Xbar, exact sum of abs(ΔR_j) (head + j >= j0, j < J) | bound of S_ν / Xbar (B9 + end + H_3) |
|---|---|---|---|---|
| 3 | 0.008576 | 0.0327 | 0.0334 | 0.05347 |
| 5 | 0.008554 | 0.08414 | 0.0796 | 0.1313 |
| 7 | 0.008561 | 0.1668 | 0.1626 | 0.271 |
| 9 | 0.008562 | 0.3008 | 0.3023 | 0.5035 |
| 11 | 0.008562 | 0.517 | 0.5278 | 0.8754 |
| 13 | 0.008562 | 0.8577 | 0.8799 | 1.455 |

|x_{ν,0}|/X̄_{ν−2} = θ_ν is 0.0085545, 0.0085607, 0.0085619, 0.0085622 and 0.0085623 at ν = 5 to 13, while |ΣE x_{m,0}|/X̄ is 0.084 to 0.86 and Σ|ΔR_j|/X̄ is within 1 to 3% of |R_0/K|/X̄: the increments are nearly in phase, so
the Darboux sum does not cancel inside itself, and the tuned constant is the 1% residue of two terms 100 times larger at
ν = 13, with the ratio growing by 1.66 per step.

**The induction in ν that the pieces support, and where it stops.** Fix the tuned constants f_m and the peaks X_m for m
≤ ν − 2. Then L2 to L5 and B9 bound every part of ΔR^{(ν)} (head by H₃ given x_{m,0..2}; j ≥ j₀ by B9 and L5), L6 turns
the pointwise bounds of the orders ≤ ν − 2 into (E1), (E2) for the end terms of order ν, and the pointwise bound at
order ν feeds L6 at order ν + 2. So **for every ν the increments are bounded by the lower orders' tuned constants and
peaks, with nothing measured beyond them** (conditional on the model). What the step does not produce is f_ν and X_ν. A
recursion that bounds them with absolute values, X_ν ≤ Σ|E_{ν−m}|X_m + Σ_{i≥0} S̄^{(ν)}_i (from the backward form
x_{ν,l} = −ΣE x_{m,l} − T^ν_lΣ_{i≥l}ΔR_i/K), overestimates by the factor above: it cannot see a cancellation of 100 that
grows 1.66 per step, and H_X/truth already grows 6.5 to 27 per step (the same loss). So estimates of this kind do not
close the tuned constants; they are the open input for every ν.

**Conjecture C (geometric tuned constants).** θ_ν = |x_{ν,0}|/|x_{ν−2,0}| converges, to θ_∞ = 0.0085624 (1/116.79; the
series Σ f_mε^m would have radius 10.81 in ε), and |E_{ν−1}|/X̄_{ν−2} grows by a factor that falls toward 1. Given C,
the parts of C₂(ν) in the unit are: rest and end falling like (absolute ratio ≈ 1.2 to 1.3×10⁻⁴ per step, §10.10.5)/θ_∞
= 0.014 to 0.015, head growing like |E_{ν−1}|/X̄ (1.8 → 1.56 per step, ×(ν − 2)/ν for the ν in U), all below 4.36.
**Numerical test, fixed before the run** (`forecast.md`, K = 17, J = 300): θ_15, θ_17 = 0.008562 ± 2×10⁻⁶ (forecast
written as 0.008562); |E_{ν−1}|/X̄_{ν−2} = 0.77 and 1.15; head/U = 0.095 and 0.13. Result: these hit, to 2%; the fourth,
|ΣE x_{m,0}|/X̄ = 2.3 at ν = 17, missed by 6% (2.16). At K = 17, J = 300 (`I361-sprite/open/`, 952 s): θ_15 = θ_17 =
0.0085624 (θ_13 = 0.0085623), |E_{ν−1}|/X̄_{ν−2} = 0.783 and 1.165, the head over U is 0.0944 and 0.130 (per step 1.395
and 1.379, from 0.0677 at ν = 13), and the whole-sum truth grows 1.39 and 1.38 per step. The bounds follow: rest (B9)
×0.0128 and ×0.0131 per step, end bound ×0.0143 and ×0.0144, H₃ ×1.40 and ×1.40, H_X ×50 and ×56, so the verdict of the
table above holds at ν = 15 and 17 numerically, with the same lemmas. At J = 300 the end-term envelope at ν = 17 has not
settled (the maxima over l < 150 are 0.881 of those over l < 300, below the gate 0.9) and that row is flagged and not
read; ν = 15 settles (0.910). Nothing here proves any of it: it is the same tables' trend, one and two steps further.

**Open for every ν.** (1) The tuned constants f_m and the peaks X_m, so E_k, g^{(k)}_1, x_{m,0..2}: nothing here bounds
them for ν ≥ 15, and the induction above does not produce them (Conjecture C is the statement that would). (2) The
lemmas are proved for the model of §10.10.4 only: the first tuned order, real ω, the exact vanishing of the tuned
multipliers. (3) The sups over j > 800 of the end bounds are read from probes (0.1%); the same sups of B9 are certified
(§10.10.2). (4) ω is the physical value only.

#### 10.12.7 Forecast scored, not covered, discrepancies

**Forecast, scored** (`forecast.md`). Hits: the identity holds at every ν and each mutation fires (from ν = 5); A_j = 0
to rounding (1.7×10⁻⁶¹ of the near lead at ν = 3, 2×10⁻⁴³ at ν = 11); C^end falls 0.011 to 0.014 per step (forecast
0.003 to 0.05); H_X fails the unit from ν = 7 (forecast ×10 per step; measured 9.5, 13, 23, 39); H_e passes within 1.7
of the truth (forecast within 3); the K = 17 numbers but one and its time, 952 s (forecast 15 to 40 min; 10.12.6).
Misses: C^end in the late unit grows 540 to 870 per step, the forecast was about 25 (the weight ρ̄/ρ_∞ alone is 25 per
step, §10.11.6; the rest of the factor comes from the unit and is not separated here); the head truth does not fall or
stay flat per step (forecast 0.5 to 1.2): it grows by 1.41 to 1.46, because |E_{ν−1}|/X̄ grows by 1.56 to 1.8; the dump
took 642 s (forecast 12 to 20 min); the identity came out at 3×10⁻⁴⁰ (forecast about 10⁻³⁸); in the list at ν ≥ 5
neither N1 + M1 nor M3 leads: the de-mixing cross term M2 is the largest single term (exact, 1.1×10⁻¹⁰ against the
list's 6.7×10⁻¹¹ at ν = 7) and M3 is the smallest, 0.2 to 0.04 of the list.

**Not covered.** ν ≥ 15 (the stretch run is in 10.12.6); j > 800 beyond the probes; any ω but the physical one; the
later orders (ψ term, log j powers, §10.9.6 item 3); a proof of (E1), (E2) for the order-ν input from anything but the
lower orders (that is L6); the first three coefficients of the inputs as functions of f_m (the head needs them,
10.12.5); the closure of f_ν and X_ν (Conjecture C).

**Discrepancies.** (1) §10.9.6 item 2 and §10.11's (e) said the i = 1 near-end and de-mixing j⁻² terms are not bounded;
here they are, under (E1), (E2), and those places now point to this section. (2) §11.5 said the head for tuned inputs
"is not certified"; here the lemmas as they stand (L2 to L4) bound it but fail the unit by ×9.5 to ×39 per step, and the
repair needs three exact coefficients per input. §11.5 now says so. (3) §10.11's "C₂(ν) falling ×0.012 per step" is the
rest part alone. With the end terms it falls ×0.012 to ×0.014. The whole sum, with the head, grows by 1.4 per step in
the unit (still below 4.36). (4) The 45-digit dump of §10.11 is too short for an identity at ν = 11, j = 200 (3×10⁻²³,
from 45 digits times a cancellation of 10²²); this section uses 75-digit strings. No number of §10.11 is changed by it.

#### Reproduce

From `solver/proof/` with the venv (python-flint 0.9.0, mpmath 1.3.0), on the sprite (x86-64 Linux, `nice -n 10`). F is
the dump of the first command (K = 13, J = 800, 642 s, 0.6 GB).

```
python3 route3_open.py --dump F 13 800                    # 11 min
python3 route3_open.py --identity F                       # item 1; PASS (--mutate=drop_N4, drop_M2, dup_N3, rest_i1, drop_Ldem: exit 1)
python3 route3_open.py --lemmas F                         # small numbers, Proposition D; PASS
python3 route3_open.py --bound F                          # item 2; PASS (--mutate=eps_small, d_small, var_small, plant: exit 1)
python3 route3_open.py --head F                           # item 3; PASS (--mutate=hsmall: exit 1)
python3 route3_open.py --truth F                          # item 4; PASS
python3 route3_open.py --verdict F --csv=data/route3_open.csv # item 5; PASS, and writes the table of parts
python3 route3_open.py --planted                          # PASS (--mutate=nonu: exit 1)
python3 route3_open.py --dump F17 17 300                  # 16 min; --head, --bound, --verdict on F17 give the K = 17 numbers
```

`--bound F17` exits 1 by its own gate: at ν = 17, J = 300 the envelope has not settled (0.881 of its maximum, gate 0.9),
so that row is flagged, not read.

### 10.13 Bounds on the tuned constants f_ν in absolute units (#361)

Script `solver/proof/route3_abs.py`, on `route3_rest.py`'s constants and `route3_open.py`'s tables (K = 13, J = 800 and
K = 17, J = 300, 75 digits). Written 2026-12-22 for issue #361. Status words as in AGENTS.md. **Unit: absolute**, the
top-degree coefficients at A = 1: φ_m = |x_{m,0}| = 2|f_m| (φ_1 = 1), the peak X_m = sup_l |x_{m,l}|/t_l, and B_m the
pointwise constant of the increments,
|ΔR_j/K_m| ≤ B_m|ρ_j|/j² (j ≥ j₀). The recursion below is a forecast: float64, sups on a grid j₀ to 10⁷, nothing in arb. Logs and the
table are in `solver/proof/data/route3_abs.csv`; the logs go to folder `I361-sprite/abs/` of the raw-data repository.

**Verdict.** The induction in absolute values does **not** close, with B8, B8s, B9 and L2 to L6 as they stand, and the
loss matters in absolute units. Three failures, two of them proved by hand from the recursion's own definitions.

- **What (★) allows** (10.13.1, *conditional* on the reading named there): r_max = r_t e^{0.736} = **0.1932 per unit of
  ν**, against the truth r_t = 0.09253, so a lossy bound may lose a factor 2.09 per unit of ν (4.36 per step of 2). A
  polynomial factor in m does not matter below r_max.
- **First failure, B8s.** vs_m ≥ a₂ vs_{m−2} with a₂ = γ₂/r₁ + G₂B_b = 0.24998 per step (*proved*, all terms are
  nonnegative). The near end at j = 1, k = 2 puts vs_{ν−2} into the bound of f_ν, so the bound of f_ν decays no faster
  than 0.49998 per unit of ν, even if every other input were exact. Against r_max² = 0.0373 per step the gain is 6.7. It
  fails at every ν (10.13.4).
- **Second failure, L6 into L5.** B_ν ≥ (ν − 3)/8 · B_{ν−2} (*proved*): the de-mixing M3 term carries d_{ν−2} ≥
  ω(ν−3)B_{ν−2}, and Ē₂ = 1/(8ω). So B_ν grows faster than any geometric sequence, X_ν ≥ B_ν/(2ν − 1) with it, and φ_ν ≥
  Ē₂X_{ν−2}. Run from the tables at m₀ = 13 to ν = 99 the bound of f_ν rises from 3.5×10⁻⁶ (ν = 15; table 3.4×10⁻¹⁵) to
  11.2 (ν = 17) and 9.5×10⁴⁷ (ν = 99), by ×25 per step at ν = 99 (10.13.3).
- **The loop does not need the loose constants.** With the tables' own envelopes ε_m, d_m and B_m in place of the
  lemmas', the end-term bound of order m + 2 is still 0.07 to 0.6 of B_m per step, against r_max² = 0.0373, and rising
  (10.13.4, `--loss`). The M2 term carries the factor |a¹_j − a^ν_j| ≈ ω(ν − 1), so an absolute-value bound of the
  de-mixing end terms gains linearly in ν.
- **Third, the inputs themselves.** The tables' own peaks X_m fall by 0.0614, 0.0574, 0.0543 per step at m = 13, 15, 17,
  above r_max² = 0.0373. The bound L3 of the de-mixing head gives a bound of f_ν of at least Ē₂X_{ν−2}. Whether the
  peaks reach 0.0373 is not known (*numerical evidence*, three ratios falling by 0.004, 0.003).
- Side question (10.13.6): θ_ν = f_ν/f_{ν−2} → 0.008562392 (1/θ = 116.790); the fitted branch exponent is 0.0009
  (planted series of the same length read s = ±0.05 as branches, bar 0.02). The differences fall by 0.19 to 0.42 per
  step, rising, so one extra singularity does not describe them. *Numerical evidence*, not a proof of a pole.
- What stays open is Conjecture C of 10.12.6, unchanged: no bound on f_ν for ν ≥ 15 follows from the lemmas.

#### 10.13.1 What (★) needs, in absolute units

(★) of proof/B_tail_M7.md 8.4 lets the coupling grow like Λe^{σν}, σ ≤ 0.736, against the tuned constant |f_ν| of the
same order. The Darboux sum S_ν = Σ_j|ΔR_j/K_ν| is the coupling of the inputs of order < ν on f_ν, since x_{ν,0} = −Σ_m
E_{ν−m}x_{m,0} − Σ_j ΔR_j/K_ν (exact, 10.12.6). Reading used here, the one the route's own accounting uses (10.11,
10.12: "against 4.36 = e^{2×0.736} per step"):

```math
S_\nu\le\Lambda\,e^{0.736\nu}\,|f_\nu^{\rm true}|,\qquad |f_\nu^{\rm true}|\sim r_t^{\nu},\quad r_t=\sqrt{0.0085624}=0.0925 .
```

With |x_{m,l}| ≤ C r^m|T^m_l| every lapse term (labels m₁ + m₂ + m₃ = ν) is bounded by C³r^ν times a one-step constant,
and there are polynomially many such terms. The one-step constant per unit amplitude does not grow with ν (the head
falls, the tail is C_μν/(j₀ − 1) ≤ 0.6C_μ; 17.2, 34.7 and 2.9×10⁶ for μ = ν − 2, ν, ν + 2, with the head's ν = 3 values;
`--rmax`), so σ_S = 0 and the route closes iff r < e^{0.736}r_t:

| quantity | value |
|---|---|
| r_t at ν = 17 (θ_17 = 0.0085624) | 0.09253 per unit of ν |
| r_max = r_t e^{0.736 − σ_S}, σ_S = 0 | **0.19317** per unit, r_max² = 0.03731 per step |
| ratio form (R), (r A*e^σ)² ≤ ¼, A* = 2.719237741, σ = 0 / 0.1 / 0.736 | 0.18388 / 0.16638 / 0.08808 per unit (A = 1) |

Caption: absolute units, A = 1. The two readings agree at σ = 0 (0.184 against 0.193). The second one at σ = 0.736 is
below r_t: the note defines 0.736 by the profile ratio 0.0574, not by the top-degree 0.0633 = 0.00856 A*². A polynomial
factor ν^a changes S_ν/(e^{0.736ν}f_ν) by ν^a, which no r < r_max sees (planted: r = 0.15 with ν³ closes, r = 0.12
closes, r = 0.25 and 0.5 do not; with σ_S = 0.5 the same readings fail, exit 1). Only at r = r_max does the exponent of
the polynomial decide. This is a statement about the route's accounting, not a theorem: it needs the one-step constants
for tuned inputs, which is (H1) with (H2′), conditional.

#### 10.13.2 The map (f₁, …, f_{ν−2}) → f_ν with absolute values

Every inequality is one of the lemmas of 10.10 to 10.12; every right side is an upper bound of the exact value on its
left. Known for odd m ≤ ν − 2: φ_m, X_m; derived: F_m = φ_m/2 (F₁ = ½),

| object | bound | lemma |
|---|---|---|
| P̄_k, Ē_k (k even) | P̄_k = (1/(kω))Σ_{k₁+k₂=k}F_{k₁}F_{k₂}; Ē = exp(P̄), kĒ_k = Σ_m mP̄_mĒ_{k−m} ≥ \|E_k\|; \|q_m\| ≤ Ē_{m−1}; \|g^{(k)}_1\| ≤ g̃_k = (kω/2)P̄_k | 10.9.3, 10.10.1 (E = e^{−P}, Q = q₁εe^{P}) |
| γ_k, G_k, vs_m | B8, B8s of 10.10.1 from X_m | B8, B8s |
| head, j < j₀ = max(2ν, 10) | Σ_j (near_j + dem_j + rest_j) with g̃_k, Ē_k, G_k, X_m, vs_m and the exact finite sums U_j, V′_j, V_j | L2, L3, L4 |
| rest, j ≥ j₀ | \|ρ_j\|Λ_ν/j², Λ_ν = Σ_k G_k[c̄(Θ_sX_{ν−k} + Θ_v vs_{ν−k}) + Θ_dX_{ν−k}] | B9 |
| end terms, j ≥ j₀ | the seven pieces of L5 summed over k, with N1, M1 by the triangle inequality and ε_m, d_m from L6 | L5, L6 |
| envelopes | ε_m ≤ ΣĒ_{m−m′}ε_{m′} + B_m ν/(ν−1); d_m ≤ ΣĒ_{m−m′}d_{m′} + B_m sup_{l ≥ 2ν−1}(l+1)(l+2)[\|a^m_l/a^1_l\|/l² + \|a^m_l/a^1_l − 1\|/(l−1)] | L6 |
| S_ν, B_ν | S_ν = head + ρ̄_ν(Λ_ν + E_ν)/(j₀ − 1), B_ν = Λ_ν + E_ν, E_ν = sup_j j²(end pieces, \|ρ_j\| → 1) | |
| **f_ν** | φ_ν ≤ Σ_{m<ν}Ē_{ν−m}φ_m + S_ν | x_{ν,0} = −ΣE x_{m,0} − ΣΔR (exact) |
| **X_ν** | X_ν ≤ Σ_{m<ν}Ē_{ν−m}X_m + max_l \|ρ_l\|⁻¹ Σ_{i ≥ l} bound_i | u_ν = −ΣE u_m + R_l/(Kρ_l) |

Caption: absolute units. No measured X_m or f_m enters above the cut-off m₀. The tables enter for m ≤ m₀ only.

#### 10.13.3 The checks, and the forecast from m₀ = 13 to ν = 99

**Soundness of one step** (`--check`, 1 s, exit 0; tables below ν; bound ≥ table is the direction, ratio = bound/table).
Gates: φ, X peak, B (sup j²|ΔR_j/K|/|ρ_j|, j ≥ j₀), |ΔR_j/K| at every 2 ≤ j < J, near, dem and rest of every j < j₀, the
six end pieces at eight j, the exact Σ E x_{m,0}, Ē ≥ |E|, g̃ ≥ |g₁|, Ē ≥ |q|. The first run failed at j = 1 (V₁ was
missing from the sums of B9, which start at j = 1 for the rest bound: found by the gate, fixed). Rows ν = 15, 17 are
from J = 300 (flagged; the end envelopes have not settled there).

| ν | φ table, bound, ratio | X peak, bound, ratio | B table, bound, ratio |
|---|---|---|---|
| 7 | 6.28e-07, 6.64e-04, 1.1e3 | 9.81e-04, 6.61, 6.7e3 | 1.72e-03, 85.96, 5.0e4 |
| 9 | 5.38e-09, 8.62e-05, 1.6e4 | 7.66e-05, 12.96, 1.7e5 | 3.50e-05, 220.4, 6.3e6 |
| 11 | 4.60e-11, 1.90e-05, 4.1e5 | 5.27e-06, 32.0, 6.1e6 | 5.79e-07, 672.1, 1.2e9 |
| 13 | 3.94e-13, 7.11e-06, 1.8e7 | 3.24e-07, 95.9, 3.0e8 | 8.40e-09, 2398, 2.9e11 |
| 15 | 3.38e-15, 3.45e-06, 1.0e9 | 1.86e-08, 338.5, 1.8e10 | 9.52e-11, 9815, 1.0e14 |
| 17 | 2.89e-17, 1.87e-06, 6.5e10 | 1.01e-09, 1375, 1.4e12 | 1.15e-12, 4.5e4, 3.9e16 |

Caption: one step with the tables below ν, absolute units (ν = 5 passes too and is printed in the log). The bound grows
from the table by ×15, ×26, ×44, ×57, ×63 per step in φ (ν = 7 to 17): the loss of the lemmas is itself growing.
Controls (each exit 1): `abs_noE` (the E sum dropped: g6), `abs_gsmall` (rest/100: g8), `abs_eps` (ε, d / 10⁵: g5),
`abs_Bsmall` (B/10⁶: g3, g4).

**Where the loss is** (`--loss`, tables below each row; ratio = bound/table, and its growth per step). Absolute units.

| m | vs_m: bound, table, ratio, per step | G_{m−1}: bound, table, ratio, per step | B_m: bound, table, ratio, per step |
|---|---|---|---|
| 5 | 2.07, 0.104, 19.9, 4.89 | 0.490, 0.0982, 4.99, 2.84 | 39.8, 0.0564, 705, 19.8 |
| 9 | 1.47, 1.58e-3, 928, 7.73 | 0.180, 1.55e-3, 117, 5.53 | 220, 3.33e-5, 6.6e6, 129 |
| 13 | 1.03, 1.06e-5, 9.7e4, 11.1 | 0.0661, 1.09e-5, 6.1e3, 7.66 | 2398, 7.44e-9, 3.2e11, 255 |
| 15 | 0.861, 7.09e-7, 1.2e6, 12.5 | 0.0400, 7.70e-7, 5.2e4, 8.58 | 9815, 9.52e-11, 1.0e14, 320 |

The loss per step grows by about 1.5 (vs), 1.0 (G) and 60 (B) per step of 2: it is not constant, so no geometric
majorant fits it. Against the 4.36 per step that the route can pay in total, vs already loses 4.89 at m = 5.

**The forecast** (`--forecast F F17 --m0=13 --nmax=99`, 4 s; csv `data/route3_abs.csv`). Absolute units; the first row
is the first step above the cut-off.

| ν | φ bound | X bound | B bound | φ_ν/φ_{ν−2} | B_ν/B_{ν−2} | per unit of ν: φ |
|---|---|---|---|---|---|---|
| 15 | 3.45e-06 | 3.39e+02 | 9.82e+03 | 8.8e6 | 4.09 | 2960 |
| 17 | 1.12e+01 | 1.86e+03 | 6.11e+04 | 3.3e6 | 6.22 | 1804 |
| 19 | 6.25e+01 | 1.14e+04 | 4.19e+05 | 5.56 | 6.85 | 2.36 |
| 41 | 6.39e+11 | 2.15e+14 | 1.73e+16 | 10.6 | 11.7 | 3.25 |
| 99 | 9.47e+47 | 7.50e+50 | 1.48e+53 | 25.4 | 26.5 | 5.04 |

The bound of f_ν exceeds 1 at ν = 17, and its per-unit rate rises linearly (2.4 at ν = 19, 5.0 at ν = 99):
superexponential, far above r_max = 0.1932. Two variants isolate the cause. **Generous** (φ, X, B, vs and G of the
tables kept for every m ≤ 13): the bound of f₁₅ is 2.0×10⁻⁸ (table 3.4×10⁻¹⁵), φ_{ν}/φ_{ν−2} = 131 (ν = 17), 5.8 (19),
25.4 (99); X_ν passes 10⁶ times the table's last peak at ν = 25; the dem term is 84 to 100% of the step. **Conditional
on the peaks** (X_ν = X₁₃x^{(ν−13)/2}, x = 0.0614 or 0.0154, an assumption): the bound of f_ν is 5.9×10⁻¹² at ν = 99,
per unit 0.77 (ν = 17) rising to 0.887 (ν = 99), the same for both x, and 95% of the step is the near end: vs_{ν−2}, fed
by the tables' G_k for k ≤ 12 (its root is 0.915 per unit, 10.10.5). So with the peaks given the f-step still fails by a
factor 4.6 per unit.

#### 10.13.4 The first inequality that fails, by hand

Weights of the majorant test (`--closure`): state for m ≤ 13 from the tables, for 13 < m ≤ ν − 2 the sequence
q₁₃r^{m−13}, q = φ, X, B; w = (step bound at ν)/(q₁₃r^{ν−13}) must be ≤ 1 (the sum of products C²r^ν times weights).
Absolute units.

| r | ν | w_φ | w_X | w_B | w_vs |
|---|---|---|---|---|---|
| r_max = 0.1932 | 15 | 2.35e8 | 2.8e10 | 110 | 1 |
| | 17 | 3.41e9 | 6.7e10 | 298 | 22.4 |
| | 31 | 1.43e18 | 1.43e17 | 1.18e9 | 6.4e10 |
| | 99 | 3.67e62 | 3.69e62 | 9.8e54 | 5.6e56 |
| r = 0.5 | 17 | 7.6e7 | 5.0e9 | 22.2 | 3.35 |
| | 99 | 1.11e27 | 1.11e27 | 3.0e19 | 1.1e22 |

Every weight is above 1 from the first step at every r tried (r_t, r_max, 0.3, 0.5); the log has the four. Two of the
failures are elementary:

**Lemma G1 (the loop L6 into L5).** For every odd ν ≥ 5, B_ν ≥ ((ν − 3)/8) B_{ν−2}. *Proof.* E₂ = −P₂ and P̄₂ = F₁²/(2ω)
= 1/(8ω), so Ē₂ = 1/(8ω). The recursion for d_m has the nonnegative term B_m sup_l(l+1)(l+2)\|a^m_l/a^1_l − 1\|/(l−1).
With α_m + β_m = 3/2 + imω, the numerator of a^m_l/a^1_l − 1 is l·iω(m−1) + (3iω(m−1) − ω²(m²−1))/4, the two parts
orthogonal, so its modulus is at least lω(m−1); the denominator is at most (l+1)² + ω²/4. Then (l+1)(l+2)
l/((l−1)((l+1)² + ω²/4)) ≥ 1 for l ≥ 2 (the difference of the cubics is 2l² − 0.65l + 4.65 > 0), so the term is at least
ω(m−1)B_m, and d_{ν−2} ≥ ω(ν−3)B_{ν−2}. The piece M3 of channel k = 2 is Ē₂d_{ν−2}/((j+1)(j+2)), and j²/((j+1)(j+2)) →
1, so E_ν ≥ Ē₂d_{ν−2} ≥ (ν−3)B_{ν−2}/8 and B_ν ≥ E_ν. ∎ (*proved*; `--lemmas` checks the inequality of the cubics, the
bound on d and the gain at ν = 7 to 99: smallest value of B_ν/B_{ν−2} over (ν−3)/8 is 2.21, the recursion's gain is 26
at ν = 99.) *Consequence.* B_ν ≤ Cr^ν needs B_ν/B_{ν−2} ≤ r², but the ratio is at least (ν − 3)/8, which exceeds r² for
ν > 8r² + 3, so no geometric majorant exists for B_ν for any r. Since the tail of the X step is B_ν/(2ν − 1) (the l ≥ j₀
value, kept as such in `one`) and the dem part of the head is at least Ē₂X_{ν−2}(1 + ρ₁) ≥ 0.0327X_{ν−2}, neither X_ν
nor φ_ν has one.

**Lemma G2 (B8s).** vs_m ≥ a₂ vs_{m−2} for every odd m ≥ 5, with a₂ = γ₂/r₁ + G₂B_b, γ₂ = X₁²/8 = 1/8, G₂ = τγ₂: a
constant, 0.249982 from the arb constants of 10.10.2. *Proof.* All terms of the B8s recursion are nonnegative, and the
term k = 2, m′ = m − 2 is vs_{m−2}[γ₂/r₁ + G₂B_b]. ∎ The bound of the near end at j = 1, channel k = 2 is at least
ρ₂(1/8)|c₁|vs_{ν−2}/(r₀r₁) (L2 with the vs term only), where g̃₂ = 1/8 and ρ₂ = |ρ₂^{(ν)}|. Hence φ_ν^{bound} ≥ w(ν) vs₃
a₂^{(ν−5)/2} with w(ν) = ρ₂|c₁|/(8r₀r₁), polynomial in ν (2.6×10⁻⁶ at ν = 15, 9.2×10⁻⁹ at ν = 99). The rate is at least
√a₂ = 0.49998 per unit, against r_max = 0.193. (*Proved*; `--lemmas` checks the lower bound against the conditional run
at ν = 15, 21, 51, 99, and `--mutate=abs_a2`, a₂ × 10, makes it fail, exit 1.) The measured vs rate is 0.915 per unit.

**What follows, and what it does not.** The two failures are of these lemmas as they stand, not of the statement about
f_ν. They say that a proof of |f_ν| ≤ Cr^ν for r ≤ r_max needs (i) a bound of the late increments' envelope (E1), (E2)
whose own recursion has gain below 1, and (ii) a bound of Ss_{m,l} that decays at least like r_max² per step. The
tables' Ss peaks (0.508, 0.104, 0.0147, 1.6×10⁻³, 1.4×10⁻⁴, 1.1×10⁻⁵, 7.1×10⁻⁷ at m = 3 to 15) fall by 0.2, 0.14, 0.11,
0.089, 0.076, 0.067 per step, above 0.0373 so far. Nothing here shows they get below.

**The same loop with the tables' own envelopes** (`--loss`, second table; K = 17, J = 300). ε_m = max_{l ≥
2ν−1}(l+1)|u_m(l) − q_m| and d_m = max_{l ≥ 2ν−1}(l+1)(l+2)|u_m(l+1) − u_m(l)| at ν = m + 2, B_m the table's. If the end
terms of order ν were bounded by these measured envelopes in absolute values, B_ν^{bound} would be at least
Ē₂ω(ν−1)ε_{ν−2} (piece M2: |P_j|j → ω(ν−1)) plus Ē₂d_{ν−2} (piece M3), that is a fraction of B_{ν−2}^{table}. Absolute
units.

| m | ν | B_m table | ε_m | d_m | ε_m/B_m | d_m/B_m | M2: (ν−1)/8 · ε/B | M3: Ē₂ d/B | sum |
|---|---|---|---|---|---|---|---|---|---|
| 3 | 5 | 5.56e-01 | 9.02e-02 | 2.66e-01 | 0.162 | 0.478 | 0.0810 | 0.0156 | 0.097 |
| 5 | 7 | 5.64e-02 | 4.97e-03 | 5.01e-03 | 0.088 | 0.089 | 0.0661 | 0.0029 | 0.069 |
| 7 | 9 | 1.68e-03 | 1.68e-04 | 1.66e-04 | 0.100 | 0.099 | 0.1000 | 0.0033 | 0.103 |
| 9 | 11 | 3.33e-05 | 4.19e-06 | 4.11e-06 | 0.126 | 0.124 | 0.1576 | 0.0040 | 0.162 |
| 11 | 13 | 5.32e-07 | 8.78e-08 | 8.50e-08 | 0.165 | 0.160 | 0.2473 | 0.0052 | 0.253 |
| 13 | 15 | 7.44e-09 | 1.64e-09 | 1.56e-09 | 0.220 | 0.210 | 0.3844 | 0.0069 | 0.391 |
| 15 | 17 | 9.52e-11 | 2.80e-11 | 2.63e-11 | 0.294 | 0.276 | 0.5888 | 0.0090 | 0.598 |

The sum exceeds r_max² = 0.0373 at every ν = 5 to 17 and rises, since ε_m/B_m rises (0.088 to 0.29) and the factor (ν −
1)/8 with it; it would pass 1 near ν = 20 if the trend holds (an extrapolation). The table's B_ν falls by 0.013 per step
at ν = 15 to 17. The loss is the absolute value: the exact N2 to M3 largely cancel one another (§10.12.3), and the
lemmas cannot see it. A repair needs the signs of the end terms, not smaller constants.

#### 10.13.5 What was run

| command (from `solver/proof`) | exit | decisive line |
|---|---|---|
| `route3_abs.py --lemmas F` | 0 | Ē₂ = 1/(8ω); D ≥ ω(m−1); loop gain ≥ (ν−3)/8 (2.21 smallest); lower bound ≤ conditional run, ν = 15 to 99 |
| `route3_abs.py --lemmas F --mutate=abs_a2` | 1 | lower bound 5.3e-4 > φ bound 3.5e-6 at ν = 15 |
| `route3_abs.py --check F F17` | 0 | every gated row ok |
| `--check F F17 --mutate=abs_noE` / `abs_gsmall` / `abs_eps` / `abs_Bsmall` / `abs_plant` | 1 each | VIOLATION rows: 8, 3, 4, 5, 8 |
| `route3_abs.py --rmax F17` | 0 | r_max = 0.19317 per unit |
| `--rmax F17 --mutate=abs_sigma` | 1 | r_max 0.11716; planted r = 0.15 and 0.12 no longer close |
| `route3_abs.py --forecast F F17 --m0=13 --nmax=99 --csv=data/route3_abs.csv` | 0 | φ bound at ν = 99: 9.47e47 |
| `route3_abs.py --forecast F17 --m0=17 --nmax=99` | 0 | the same, from ν = 19 |
| `route3_abs.py --closure F --m0=13 --nmax=99` | 0 | every weight above 1 at ν = 15, all four r |
| `route3_abs.py --loss F17` | 0 | the two tables above (loss per object; measured envelopes) |
| `route3_abs.py --planted` | 0 | per-unit rates 0.0925, 0.2, 0.9 read to 10⁻⁵ |
| `route3_abs.py --planted --mutate=abs_nolog` | 1 | reads r² for r |
| `route3_abs.py --pole F F17` | 0 | s = 0.0009; planted s = ±0.05 read as branch |
| `route3_abs.py --pole F F17 --mutate=abs_sbar` | 1 | planted pole read as branch |

#### 10.13.6 Side question: pole or branch point

θ_ν = |f_ν/f_{ν−2}|, ν = 5 to 17 (`--pole`): 0.008554472, 0.008560718, 0.008561899, 0.008562217, 0.008562323,
0.008562363, 0.008562380. The differences fall 6.2×10⁻⁶, 1.2×10⁻⁶, 3.2×10⁻⁷, 1.1×10⁻⁷, 4.1×10⁻⁸, 1.7×10⁻⁸ (ν = 7 to 17),
and their successive ratios rise, 0.189, 0.269, 0.334, 0.383, 0.419. A branch point f_ν ~ θ^{ν/2}ν^{−s} would give
differences falling like ν⁻² (ratio 0.78 at ν = 15) and a fitted exponent; the fit gives s = 0.0009 over ν = 7 to 17
(la.lstsq). Planted series of the same length, with a second singularity whose amplitude is set so that θ₇ − θ₅ equals
the tables', read back s = 0.0034 (pole), 0.503 and −0.497, 1.503 (branch), 0.053 and −0.047 (branch, |s| = 0.05); the
bar is 0.02. Aitken on the last three: θ_∞ = 0.008562392, 1/θ_∞ = 116.790. Reading: no branch exponent above the bar.
The ratios of the differences are not constant, so a single further singularity does not describe them, and a nearer
second singularity is not excluded; six points. *Numerical evidence.*

#### 10.13.7 Not covered, discrepancies

Not covered: the sups over j are on a grid (not certified); the physical ω only; the first tuned order only; the reading
of (★) in 10.13.1 (stated, not derived from the lemmas of B_tail_M7.md); ν ≥ 19 for the tables; whether the tables'
peaks X_m and Ss peaks fall below r_max² per step; the repairs of the two failures (an envelope recursion with gain
below 1, a decaying bound of Ss).

Discrepancies. (1) §10.12.6 says an induction with absolute values loses a factor 1.66 per step against the truth. In
the lemmas it is worse: the loss grows with ν (10.13.3 loss table), so there is no per-step factor. (2) The J = 300 rows
ν = 15, 17 of `--check` use envelopes that have not settled (§10.12.3); they pass with a margin of 10⁹ and are flagged.

### 10.14 The end terms with their signs kept (#361)

Script `solver/proof/route3_signed.py` (float64, and arb at 200 bits where it says so), on `route3_open.py`'s dumps (K =
13, J = 800 and K = 17, J = 300, 75 digits). Written 2026-12-22 for issue #361. Status words as in AGENTS.md. Logs go to
folder `I361-sprite/signed/` of the raw-data repository. k′ = ν − m′, G = e^P, E = 1/G, r_max = 0.19317, r_max² =
0.0373.

**Verdict.** The cancellation is the de-mixing, an exact discrete derivative. Summed by parts it is gone, and what
remains has no cancellation left. A bound that keeps it is the plain majorant below. I prove it one step at a time and I
do not prove its closure.

- **Where it is** (*proved*; checked to 10⁻⁴⁰). The table of order ν solves x_{l+1} = a^ν_l x_l − b_l with no E in b
  (Lemma P), so x_{ν,0} = −Σ_{j<j₁}(near_j + rest_j) + ρ_{j₁}u_ν(j₁) and Σ_j dem_j = B_J − Σ_k E_k x_{m,0}. In the
  unit |x_{ν,0}| the sum Σ_k E_k x_{m,0} is 3.8 to 100 (ν = 3 to 13), and it cancels exactly against Σ dem. What is left
  is Σ|near| + Σ|rest| = 1.053, 1.007, 1.003, 1.001, 1.001, 1.001 in the same unit.
- **A bound that keeps it** (Lemma M, *proved* by the triangle inequality, *conditional* on H1: the late level). The
  all-absolute-value majorant of the plain recursion, from x₁ alone, in arb: X_ν(0)/|x_{ν,0}| = 1.08 at ν = 3 and 1.80
  at ν = 17, and X_ν(0)/X_{ν−2}(0) ≤ 0.009227 for ν = 21 to 99 (*certified* for the majorant with its level at L0 = 25;
  truth 0.00856, bar r_max² = 0.0373). Per unit of ν: 0.0961 against 0.1932. For ν > 99 and as a bound on f_ν it is
  *numerical evidence*: the ratio is constant to 4 digits (series pole at x = 108.4 from x₁, 115.6 from the tables).
- **The route that keeps the tails' signs fails** (Lemma S, 10.14.2): P̄₂/r_max² = 0.876 > ln 2, *proved*.
- **No convolution equation for F closes** (10.14.4).

#### 10.14.1 Which sums cancel, and the identities

(1) Σ_j dem_j against Σ_k E_k x_{m,0}: equal and opposite, exactly (`--sums`: 3.81, 9.84, 19.5, 35.1, 60.4, 100 times
|x_{ν,0}|; Σ|dem_j| is 3.94 to 103). (2) Pointwise, j ≥ j₀: Y (below), rest, N4 and N1+M1 cancel in ΔR_ν; at ν = 13, j =
795, Y and rest are 5.7 and 5.2 times ΔR in the unit j²/|ρ_j| (2.45 and 2.64 at ν = 9; `--parts`). (3) Inside N2..M3 the
terms carrying ω(ν − 1) cancel: M2 + M3 against N2 + N3. Identities (series in ε, *proved*; `--structure`, defects ≤
6×10⁻³⁹ for ν ≤ 13, j < 200; `--mutate=flip_dem` exits 1):

- I1: E(ε)U(ε, l) = Θ(ε, l), θ_m(l) = u_m + Σ E_k u_{m−k} = R^{(m)}_l/(K ρ^{(m)}_l), θ₁ = q₁. So u_m = Σ_{m′≤m}
  G_{m−m′}θ_{m′}.
- I2: Σ_k E_k u_{ν−k} = −q_ν − Σ_{m′≥3} G_{k′}θ_{m′}, so dem_j = −q_ν(ρ_{j+1} − ρ_j) − Σ G_{k′}[ρ_{j+1}θ_{m′}(j+1) −
  ρ_jθ_{m′}(j)].
- I3: Σ_k g₁^{(k)}u_{ν−k} = (iω/2)Σ k′G_{k′}θ_{m′} and Σ_k k g₁^{(k)}u_{ν−k} = (iω/2)Σ H_{k′}θ_{m′}, H = (D²P)G, D = ε
  d/dε.

#### 10.14.2 Lemma S, and the first inequality that fails

**Lemma S** (*proved*; `--lemmaS`, defects ≤ 5×10⁻⁴⁰; `--mutate=drop_gamma`, `flip_beta`, `drop_H` exit 1). For j ≥ 3,
N2 + N3 + M2 + M3 = Σ_{m′=3}^{ν−2}[α ρ_jθ_{m′}(j) + β ΔR^{(m′)}_j/K + γ ΔR^{(m′)}_{j−1}/K], β =
−G_{k′}T^{m′}_{j+1}/T^ν_{j+1}, and α, γ are explicit in G, H, a^λ_j, c_j (`kernels`). *Proof.* I2, I3, and θ(j ± 1) from
θ(j) and ΔR by R_{l+1} = R_l + ΔR_l. ∎ The factor ν − 1 of M2 is gone: (ν − 1) − (m′ − 1) = k′ and N cancels the rest at
order 1/j. j²|α| ≤ 1.4, 2.4, 3.3, 4.2, 5.2 (ν = 5 to 13). Y := Σβ ΔR_j is 0.997 to 1.001 of N2..M3 at j = 795 and 0.62
to 0.95 at j₀ = 2ν. The majorant of Lemma S is B_ν ≤ s_ν + Σ_{k′≥2}|G_{k′}|B_{ν−k′} (all terms ≥ 0), with radius ε*:
Ḡ(ε*) = 2, Ḡ = e^{P̄}, P̄₂ = 1/(8ω) = 0.032704 (ω = 3.82213589362426, arb). **First inequality that fails:** Ḡ(1/r_max)
≥ exp(P̄₂/r_max²) = e^{0.8764} = 2.402 > 2 (`--gbar`; `--mutate=gbar_small` exits 1). So ε* ≤ √(8ω ln 2) = 4.604 and the
rate is at least 0.2172 > 0.1932. With all of P̄ (tables to ν = 17, θ_∞ beyond, an extrapolation): ε* = 4.235, rate
0.2361, Ḡ(1/r_max) = 3.12. Inverting by E removes the pole but leaves Y against rest, which cancel 5.7 : 1 at ν = 13 and
rising; keeping that needs the sign of rest, and I found no bound that does.

#### 10.14.3 The plain majorant

**Lemma P** (*proved*). By 10.9.1 the E-terms of ΔR_j are the same on both sides of R_{j+1} − R_j, so x_{ν,j+1}/T_{j+1}
− x_{ν,j}/T_j = −b_j/T_{j+1} (`--sums`: x_{ν,0} = R_J − B_J − Σnear − Σrest to 10⁻⁴⁰). **Lemma M** (*proved*). Let
X_m(l) ≥ |x_{m,l}| for m < ν and l ≤ L0 + 1, and |x_{ν,L0}| ≤ X_b t_{L0} (H1). Then |x_{ν,l}| ≤ X_ν(l) := (X_ν(l+1) +
β_ν(l))/|a^ν_l| backwards from X_ν(L0) = X_b t_{L0}, with β_ν(j) = Σ_k[|c_j|Σ_{i=1}^{j}ĝ^{(k)}_iŜ_{ν−k}(j−i) +
Σ_{i=1}^{j+1}ĝ^{(k)}_iX_{ν−k}(j+1−i)], Ŝ_m(l) = |2l+1+imω|X_m(l) + Σ_kΣ_i ĝ^{(k)}_iŜ_{m−k}(l−i), ĝ from the majorants by
the recursion of `true_tables`. *Proof.* x_l = (x_{l+1} + b_l)/a_l, then the triangle inequality at every sum. ∎ X_b is
the smallest level with max_{l<L0}X_ν(l)/t_l ≤ X_b.

| check | result |
|---|---|
| one step from the exact tables, lapse rebuilt from abs (`--majorant`, ν = 3..17) | ĝ, Ŝ ≥ the dump's \|g\|, \|s\|; above the table, X_ν(0)/\|x_{ν,0}\| = 1.076, 1.053, 1.052 (ν ≥ 7); X(2)/x(2) 1.27 to 1.40 |
| from the tables of ν ≤ 17, to ν = 99 | per step 0.00865 (ν ≥ 21), reader: x* = 115.645, g = +1.003, pole; with K = 13 0.00867 |
| from x₁ alone, float64 (`--self`) and arb (`--self_arb`) | ratio to table 1.08, 1.15, 1.24, 1.34, 1.44, 1.55, 1.67, 1.80 (ν = 3..17); per step ≤ 0.009227 |
| L0 = 25, 40, 60, 90, from the tables | X_ν(0) unchanged to 5 digits (from x₁ alone L0 = 40 raises it by 0.2%, and the rate to 0.009229); boundary share of X_ν(0) 10⁻³ (ν = 3), 10⁻⁶ (5), 10⁻²⁷ (ν ≥ 71) |
| H1 on the tables (`--h1`) | true late peak / X_b = 0.12 (ν = 3) to 1.4×10⁻⁷ (17); slack before X_ν(0) moves 1%: 10 to 2×10¹⁵ |
| who carries X_ν(0) (`--shares`) | k = 2: 0.047, 0.022, 0.009, 0.0025; middle 4..ν−3: 0.795, 0.877, 0.929, 0.965 (ν = 19, 31, 51, 99) |

The middle channels carry the sum, so the ratio 0.00865 is a nonlinear fixed point (a pole of a generating function),
not a linear coupling, and a ν-uniform closure is a statement about that system. 10.13's three failures do not enter: no
B8s, no L6, no peak X_m.

#### 10.14.4 Does F's equation close?

No. (i) ν enters the kernels as a^ν_l = (l + α_ν)(l + β_ν)/(l + 1), so T^ν_l is a polynomial of degree 2l in ν = ε d/dε:
the equation for Σ x_{ν,l}ε^ν is a differential-difference system in (ε, l), not a convolution in F. (ii) E = e^{−P(F)}
is nonlinear in F: if F has a simple pole at x*, P = ∫F²/(iωε) has one too and E an essential singularity, so Θ(ε, 0) =
2F e^{−P} is not meromorphic at x*. That agrees with Σ|E x|/|f| growing by 2.6, 2.0, 1.8, 1.72, 1.66 per step (a ratio
falling toward 1, not constant); it is not a proof. What closes is the majorant system of 10.14.3, whose series Σ X_ν(0)
x^{(ν−1)/2} has a pole at 108.4 (from x₁; 115.6 from the tables), beyond the disc of radius 26.8 that 0.1932 needs.
Reader (`--planted`, windows n = 50..79, bar |g − 1| < 0.02): pole 116.79 read 116.790, g = 1.000; branch point at 60
read 60.006, g = 0.512 (branch); branch at 60 beside the pole read 60.006; second pole at 90 beside it read 90.000.
The tables' nine terms (10.13.6) cannot do this: a nearer
second singularity is not excluded for f_ν itself. *Numerical evidence.*

#### 10.14.5 Run, not covered, discrepancies

Run from `solver/proof` (`nice -n 10`; F = `route3_open.py --dump F 13 800`, F17 = `--dump F17 17 300`): the modes of
10.14.1 to 10.14.4 and `--planted_scale F17` (exact homogeneity X_ν → A^νX_ν, 4×10⁻¹⁶). Controls, each exit 1:
`flip_dem`, `flip_sum`, `drop_gamma`, `flip_beta`, `drop_H`, `gbar_small`, `maj_dropk2`, `arb_gate`, `h1_small`,
`shares_off`, `parts_off`, `nobranch`, `scale_off`.

Not covered: a ν-uniform proof that the majorant system keeps 0.0092 (nothing is proved for all ν); H1 for ν > 17 (slack
10⁴ to 10²⁷, a crude late bound at small |ρ_{L0}| would discharge it, not done); the model of 10.10.4 only; a lower
bound on |f_ν| (10.13.1 compares with the true r_t^ν); the sign of rest (10.14.2). Discrepancies: (1) 10.12.6 and 10.13
say an induction in absolute values cannot produce f_ν. It cannot for the R, ΔR form; for the plain recursion it does,
to 1.001 of |x_{ν,0}|. (2) 10.13's third failure (peaks fall 0.054 per step, above 0.0373) does not block the plain
route: the peaks enter only through H1. The forecast of this section is scored in `forecast.md`.

### 10.15 The plain majorant for every order: a super-solution and the late level (#361)

Script `solver/proof/route3_super.py` (python-flint arb, 200 bits; float64 where a mode says so), on 10.14's `MajA` and
the dump of K = 17, J = 300. Written 2026-12-22 for issue #361. Status words as in AGENTS.md. Logs go to folder
`I361-sprite/super/` of the raw-data repository. r_max² = 0.0373, N₀ = 99, L0 = 25, t_l = |T¹_l|, u_ν(l) = x_{ν,l}/T¹_l.

**Verdict.** Neither step closes. Conjecture C is not proved, and nothing here proves a bound for every ν.

- **Referee** (10.15.1). Lemma P holds on the dump to 8×10⁻⁷⁴, the dump's g and s are the recursions of 10.10.1 to
  10⁻⁷³, and the majorant dominates |x_{ν,l}| for l < 25, ν ≤ 17, by at least 1.0755. Two sentences of 10.14 are
  narrower than written: the L0-independence and the H1 slack (10.15.3).
- **Step 1, ν > 99: a finite range, not the tail.** The arb table from x₁ alone is ≤ 0.0092270 per step for ν = 21 to
  2001 (*certified*, conditional on H1). The template of 10.15.2 (q = 1/50, N = 99, w = (99/ν)²) closes for every odd ν
  in (99, 5101] (*certified*, finite range, conditional on H1 with the level template(L0)): worst X_ν(0)/template 0.4707
  at ν = 101, 2.1×10⁻⁶ at ν = 5101. q = 0.0095 closes to ν = 501 (w = 1). **The tail ν > 5101 is not proved here**
  (10.15.2); 10.16 closes it.
- **Step 2, H1 above ν = 17: not proved.** The plain recursion has no minimal solution, so no late bound comes from it
  (*proved*, 10.15.3), and the majorant's own late level grows with L0. What would suffice is a crude bound of the true
  |u_ν(L0)| of size 2.5^ν at L0 = 100 (Ymax = 7×10⁴⁰ at ν = 99, an extrapolation puts the late value near 0.0925^ν = 10⁻¹⁰²). Nothing gives it.
- **Left of Conjecture C** (10.15.4): the model of 10.10.4, H1, the tail, a lower bound on |f_ν|, θ_ν → θ_∞.

#### 10.15.1 Referee: Lemmas P and M from 10.10.4

By hand from 10.10.4: the top-degree tables x_m, s_m and lapses g^(k), e^(k) of 10.10.1 give, for harmonic ν, a^ν_l
x_{ν,l} − x_{ν,l+1} = b_l = c_lSs_l + Sd_{l+1}, Ss and Sd the lapse sums over k = 2, …, ν − 1 of the tables x_{ν−k},
s_{ν−k}. The E factors enter only R = x_ν + Σ E x_m, so x_{l+1}/T_{l+1} − x_l/T_l = −b_l/T_{l+1} has none (Lemma P).
Lemma M is the triangle inequality at every sum, with X_m ≥ |x_m| below, H1 at one index.

| hypothesis of the arb run | covered by | what I checked |
|---|---|---|
| X₁ = t_l, Ŝ₁ = \|2l+1+iω\|t_l | x₁ = d₀T¹, \|d₀\| = 1 | exact |
| the recursion has no E term | 10.9.1 | dump, ν = 3 to 17, l < 120: 8.3×10⁻⁷⁴ (`--referee`; sign flipped: 2.0, exit 1) |
| g, s are the recursions of 10.10.1 | `true_tables` | dump g 1.3×10⁻⁷³, s 5.3×10⁻⁷⁴ |
| the lower orders enter at l ≤ L0 − 1 only | β(j), j < L0, reads X(j+1−i), Ŝ(j−i), g_i (i ≤ j+1) | read in `Maj.beta` |
| X ≥ \|x\| for l < 25 | Lemma M, H1 per order | ratio 1.0755 (ν = 3) to 1.80 (17); channel k = 2 dropped: 0, exit 1 |

#### 10.15.2 Step 1: the template and its tail

Template: X_m(l) ≤ x_{N₀}q^{(m−N₀)/2}(N₀/m)^p u_l m^{2l} for m > N₀, u_l the sup over ν = 61 to 99 of X_m(l)/(x_m
m^{2l}) times 1.02, late level X_b t_{L0} := template(L0). Order ν is built from the exact table and the templates below
it, and `--template` checks every l < L0.

| run | worst X_ν(0)/template | at ν | worst shape ratio | result |
|---|---|---|---|---|
| q = 1/50, p = 2, ν ≤ 5101 | 0.4707 | 101 | 0.4721 | closes |
| q = 1/50, p = 0 (w = 1), ν ≤ 1001 | 0.4523 | 101 | 0.4536 | closes |
| q = 0.0095, p = 0, ν ≤ 501 | 0.9521 | 101 | 0.9549 | closes |
| q = 0.009, p = 2 (below the rate 0.00923) | 1.046 | 101 | 1.049 | fails, exit 1 |
| table scaled to 0.04 per step, q = 1/50 | 2.04 | 101 | 2.05 | fails, exit 1 |

**Counting** (*proved*). Every monomial of β_ν(l) has total order ν and at most 2l + 3 ≤ 51 factors X (ĝ_i has at most
2i, Ŝ(l) at most 2l + 1, by induction on the two recursions). So for ν > 51N₀ = 5049 every monomial has a factor of
order > N₀, and the run to 5101 covers every ν that has an all-exact monomial. *Numerical evidence*
(`--linshare 99 501 1/50 2 1.02`): at ν = 501 the monomials with no tail factor give 1.6×10⁻⁷¹ of the template, with
exactly one 2.2×10⁻⁴, with two or more 4.0×10⁻¹⁹. Each tail factor carries C = x_{N₀}q^{−N₀/2} = 2.4×10⁻¹⁶
(`--tailconst`); Q = 1/1000 exits 1. So the closure is a linear statement.

**What this section leaves open** is Lemma Z (proved in 10.16): for ν > 5101 and l < L0, β^T_ν(l) ≤ |a^ν_l|T_ν(l) −
T_ν(l+1), with kernels uniform in ν. Its size is not the problem: X_ν(0)/template falls like ν⁻². A pigeonhole bound
(one factor of order ≥ ν/n) costs ‖h‖₁^{n−1}, with ‖h‖₁ = Σ_{m≤N₀}X_m(0)q^{−m/2} = 13.1, so 7.4×10⁵⁵ against a margin of
4.7×10⁵ at ν =
5101. What is needed is the linear count: one tail factor and the exact table, summed at ε* = q^{−1/2}, with
|c_l||2l+1+imω|/|a^ν_l| bounded uniformly in m ≤ ν. 10.16.1 does this count: no slot loses a factor ν.

#### 10.15.3 Step 2: H1

- **No minimal solution** (*proved*). T^ν and T¹ grow alike: |T^ν_l|/t_l = 1/|ρ_l| → a positive limit (B2). The
  solutions of x_{l+1} = a_lx_l − b_l are x^p + cT^ν, all of one size at large l. The tuning picks c by R/T^ν → 0
  (10.9.3 step 3), which uses E_k, i.e. the lower f_m. The plain recursion cannot bound x_{ν,L0}, and Σ|b_j|/t_{j+1} ~ Σ
  1/j diverges.
- **The majorant's late level is not bounded in L0** (`--l0drift 99 25 40 60 90 150`): X_b of order 3 is 0.277, 0.397,
  0.565, 0.819, 1.331 and of order 5 0.035, 0.057, 0.111, 0.230, 0.600. X_ν(0) drifts up, 9.2232×10⁻³ to 9.2406×10⁻³ at
  ν = 3 and 1.917×10⁻¹⁰⁰ to 2.015×10⁻¹⁰⁰ at ν = 99; the per-step maximum goes 0.0092270 to 0.0092362. This contradicts
  "X_ν(0) unchanged to 5 digits for L0 = 25 to 90" of 10.14.3 for the run from x₁ (it holds for one step from the
  tables).
- **The slack of 10.14 is measured past the peak.** The true |u_ν| peaks at l* = 3, 4, 5, 6, 7, 8, 8, 9 for ν = 3 to 17
  (`--peak`), about ν/2 + 1.5. At L0 = 25 that is past the peak for ν ≤ 17 only, and for ν ≳ 47 it is before it. What
  carries over is the sensitivity: Ymax, the level that moves X_ν(0) by 1%, over X_b is 10 (ν = 3), 7×10⁸ (9), 2×10¹⁵
  (17), 10²³ (41), 10²⁵ (99) at L0 = 25 (`--h1scan`). At L0 = 100, Ymax = 7×10⁴⁰ at ν = 99, so |u_ν(100)| ≤ 2.5^ν would
  suffice; the true values for ν ≤ 17 are ≤ 1.1×10⁻² of Ymax.
- **First inequality that fails: the explicit O-constants of (A).** The late value u_ν(l) = Σ_{m′}G_{ν−m′}θ_{m′}(l) (I1
  of 10.14.1), and |u_ν(l)| needs Σ_{j≥l}|ΔR^{(m′)}_j|. Those need the near end and de-mixing after Lemma S, whose
  constants (10.10.4, last paragraph) are not explicit, and 10.12's head bound H_X grows ×50 per step.

#### 10.15.4 What it would prove, and what is left

If H1 held for every ν and Lemma Z held, then |f_ν| ≤ ½X_ν(0) ≤ C·0.00923^{(ν−1)/2}, a rate 0.0961 per unit of ν against
r_max = 0.1932. That is the upper half of Conjecture C (10.12.6), for the model of 10.10.4 only: first tuned order, no ψ
term, real ω (the physical value as a ball). (★) also needs a lower bound on |f_ν| and θ_ν → θ_∞ (10.13.1 compares with
the true r_t^ν). Conjecture C is not proved.

#### 10.15.5 Run, not covered, discrepancies

Run from `solver/proof` (`nice -n 10`): `--referee F17`, `--table 2001`, `--template 99 5101 1/50 2 1.02`,
`--linshare 99 501 1/50 2 1.02`, `--tailconst 99 1/50`, `--l0drift 99 25 40 60 90 150`, `--peak F17`,
`--h1scan F17 99 25 50 100`. Controls, each exit 1: `flip_b`, `drop_k2` (referee), `q_low` and `grow` (template), `grow`
and `level_big` (table), `level_big` (h1scan), Q = 1/1000 (linshare). A w = 1 control does not exist: p = 0 closes. Not
covered: Lemma Z, H1 for ν > 17, a second implementation (the float `Maj` and arb agree to 7 digits, same recursion), ω
off the physical value. Discrepancies: 10.14.3's L0 row and its H1 slack, above; float64 `Maj` underflows at ν ≈ 285 and
overflows at L0 = 250.

### 10.16 Lemma Z: the template closes for every odd ν > 99 (#361)

Script `solver/proof/route3_super.py --lemmaz` (arb, 200 bits). Written 2026-12-23 for issue #361. Status words as in
AGENTS.md. Logs go to folder `I361-sprite/lemmaz/` of the raw-data repository. Notation of 10.15.2: N₀ = 99, q = 1/50,
p = 2, w_m = (N₀/m)^p, T_m(l) = Cq^{m/2}w_mu_lm^{2l}, C = x_{N₀}q^{−N₀/2} = 2.408×10⁻¹⁶, L0 = 25, ω = 2π/1.64389375.

**Verdict.** Lemma Z closes, and the counting step is not needed.

- **Lemma Z** (*proved* by hand down to one arb evaluation, which is *certified*; *conditional* on H1 with level
  template(L0) and on the model of 10.10.4). For every odd ν ≥ 501 and l < 25, β^T_ν(l) ≤ |a^ν_l|T_ν(l) − T_ν(l+1).
  The bound over the margin is 0.6126 at ν = 501 and 0.01625 at 5101, and falls to 0.01136 as ν → ∞. With 10.15.2's
  direct run to 5101 (*certified*, finite) the template closes for every odd ν > 99.
- **Then proved** (same conditions, H1 at every order): X_ν(0) ≤ 1.02 x_99 (1/50)^{(ν−99)/2}(99/ν)² for every odd ν >
  99, so |f_ν| ≤ ½X_ν(0) falls like 0.1414^ν against r_max = 0.1932 (the template's rate, not the table's 0.0961). Open:
  H1 above ν = 17, a lower bound on |f_ν|, θ_ν → θ_∞ (10.15.4). Conjecture C is not proved.
- **Counting step** (10.15.2) refereed by hand: right. A monomial of g_i has at most 2i factors X (n lapses e, n ≤ i),
  of Ŝ(l) at most 2l + 1, of β(l) at most 2l + 3 ≤ 51 for l ≤ 24. It is not needed above 501: the no-tail part is 10⁻²⁵
  of the margin at ν = 501 and 6×10⁻³⁹⁰ at 5101.
- **Weight.** No slot loses a factor ν once counted: B1 falls like ν⁻² (0.004849, 0.001208 at ν = 5101, 10203). Any p >
  1 works, since then W = Σ_{m>N₀}w_m ≤ 49.5 is finite. p = 2 is used. At p = 0 W = ν/2 and the bound is not
  nonincreasing (`lz_wexp0`, exit 1).
- **H1 from sections 10 and 11: no** (10.16.3).

#### 10.16.1 The proof

Take X_m = T_m for odd 101 ≤ m < ν (induction on ν; Lemma M is monotone) and the exact table for m ≤ 99. X(l) =
(X(l+1) + β(l))/|a_l| from X(L0) = T(L0) gives X ≤ T on l < L0 iff β(l) ≤ |a_l|T(l) − T(l+1).

1. **Margin.** |a^ν_l| ≥ ν²ω²/(4(l+1)), so the margin is at least Cq^{ν/2}w_νν^{2l+2}D_l, D_l = ω²u_l/(4(l+1)) −
   u_{l+1}. D_l/(ω²u_l/(4(l+1))) ≥ 0.4575 over l < 25 (at l = 0).
2. **Aggregation.** β_ν(l) has nonnegative coefficients in the X_m(l′), and every monomial has total order ν. Sum all
   orders at once, dropping the total order (an upper bound): H = Σ_{r≤99}ε^rX_r + λτ, ε = ρq^{−1/2}, ρ = 1.2, τ(l) =
   u_lν^{2l}; E = ¼(H∗H) shifted by one; G_i = (E_i + Σ_aG_aE_{i−a})/(2i); Ŝ(l) = base + Σ_iG_iŜ(l−i), base =
   Σ_r|2l+1+irω|ε^rX_r(l) + λτ(l)(2l+1+νω); β(j) = c̄_jΣ_iG_iŜ(j−i) + Σ_iG_iH(j+1−i), c̄_j = (2j+2+νω)/(4(j+1)). Class
   `T3` keeps (a, b, R), the parts of degree 0, 1, ≥ 2 in λ, all ≥ 0: no cancellation.
3. **The three parts.** No tail factor: a·ε^{−ν} (exact order ν). One tail factor of order m = ν − s: q^{m/2} =
   q^{ν/2}q^{−s/2}, and the exact part of order s is at most b·ε^{−s}, so the sum is Σ_sρ^{−s}w_{ν−s} ≤ w_νS, S =
   4/(ρ²−1) + ν³ρ^{−ν/2}/(2·101²) (ν/(ν−s) ≤ 2 for s ≤ ν/2). Two or more: Σ over the orders of Πw_{m_i} ≤ W^n, so the
   part is at most q^{ν/2}R at λ = CW. Hence B0 = aρ^{−ν}/(Cw_νν^{2l+2}), B1 = Sb/ν^{2l+2}, B2 = R/(Cw_νν^{2l+2}), and
   Lemma Z is B0 + B1 + B2 ≤ D_l.
4. **Uniform in ν.** With x = 1/ν, Ĥ(l) = ν^{−2l}H(l), Ĝ_i = ν^{−2(i−1)}G_i obeys Ĝ_i = (Ê_i + x²Σ_aĜ_aÊ_{i−a})/(2i),
   and ν^{−2l−2}β(l) = x²P(x), P a polynomial in x with nonnegative coefficients (the base's λ-term has one factor ν, c̄
   one). So B1 and B2 (the x² cancels 1/w_ν) are polynomials in 1/ν with nonnegative coefficients, B0 too after ρ^{−ν},
   and S falls. Each is nonincreasing: the value at ν₁ bounds every ν ≥ ν₁. *Proved*; the last rows below show it.

Ratios to D_l, max over l < 25 (the max is at l = 24 each time), `--lemmaz 99 1/50 2 1.02 1.2 5101 501`, exit 0,
seconds:

| ν | B0 | B1 | B2 | (B0 + B1 + B2)/D |
|---|---|---|---|---|
| 301 | 7.3×10⁻¹⁰ | 2.307 | 0.01398 | 2.321 |
| 401 | 8.8×10⁻¹⁸ | 1.032 | 0.01288 | 1.045 |
| 501 | 1.1×10⁻²⁵ | 0.6002 | 0.01239 | 0.6126 |
| 1001 | 2.7×10⁻⁶⁵ | 0.1324 | 0.01171 | 0.1441 |
| 5101 | 6.2×10⁻³⁹⁰ | 0.004849 | 0.01141 | 0.01625 |
| 10⁸ + 1 | 10⁻⁷⁹¹⁸¹¹⁰ | 1.3×10⁻¹¹ | 0.01136 | 0.01136 |

S = 9.0909 (its limit) here, so 301 and 401 fail; with S_w explicit the bound is 0.6 at ν = 301.

#### 10.16.2 Checks and controls

Gate 2 (`--lemmaz … 103 201 501 1001 2001`): the bound with the explicit S_w and the no-tail part dominates the direct
β_ν(l) of the template run for every l < 25, by at least 24.5, 9.52, 8.44, 8.42, 8.41 at ν = 103, 201, 501, 1001, 2001.
Gate 2b: the one-tail kernel dominates the direct linear response (tails scaled by 10⁻⁶, as `--linshare`) by at least
8.51, 8.44, 8.42, 8.41 at ν = 201 to 2001. In the unit of the margin the direct β is 8.3×10⁻⁴ at ν = 2001, 3.8×10⁻⁴ at
3001 and 1.4×10⁻⁴ at 5101 (`--template`, worst over l), the bound 0.0435, 0.0255 and 0.0163 (so it dominates by 52, 67
and 119). Controls, each exit 1: `lz_qlow` (q = 0.009) fails gates 1 and 3; `lz_wexp0` fails gates 1 and 3;
`lz_dropslot` (the tail left out of the direct factor, the lapse and Ŝ's base) fails gates 2 and 2b (ratio 3×10⁻¹⁵). One
slot alone is absorbed by the slack of 8, and exits 0: `lz_dropS` (Ŝ base) leaves 1.62 in gate 2b at ν = 201, `lz_dropE`
(lapse) 2.84, `lz_dropB` (direct factor) 5.67.

A second evaluation, `route3_lemmaz_check.py`, written from the formulas of 10.16.1 in mpmath, takes the three parts
from differences at 400 digits, where `T3` never subtracts. They agree to 10⁻⁵² at ν = 301 to 10⁸ + 1. It shares the
exact tables to order 99, u_l and C with the first. Controls, exit 1: `--mutate=lapse`, `--mutate=slot`.

#### 10.16.3 H1 from the Darboux bound of sections 10 and 11: no

1. The certified bounds (C_μ|p|ν/j² for j ≥ 2ν, H_μ(ν) ≤ Λe^{0.736ν} for j < 2ν) are for the one-step model: the
   background x₁ and one perturbation of amplitude p. For the tuned order the form is a conjecture (10.4: (H2′) fails
   for the class alone), and 10.10.4 says B9's C^rest is only part of C₂: the near end and the de-mixing have no
   explicit constant.
2. H1 needs |u_ν(L0)| = |Σ_{m′}G_{ν−m′}θ_{m′}(L0)| (I1 of 10.14.1), θ = R/(Kρ). The factor 1/|ρ_{L0}| =
   |T^ν_{L0}/T¹_{L0}| is 10^{4.5}, 10^{26.2}, 10^{62.6}, 10^{148.2} at ν = 3, 17, 99, 5101 for L0 = 25
   (`--rho 25 3 17 99 501 5101`), 10^{142.6} at ν = 99 for L0 = 100. The Darboux sums give R_{L0}/K only up to the
   model's constants, so the product is not bounded.
3. Sizes leave room (10.15.3: |u_ν(100)| ≤ 2.5^ν suffices), but nothing certifies the near end and de-mixing for the
   tuned order. H1 stays open until (H2′) holds for the tuned inputs with explicit constants.

#### 10.16.4 Run, not covered

Run from `solver/proof` (`nice -n 10`): `--lemmaz 99 1/50 2 1.02 1.2 5101 501 [103 201 501 1001 2001]`, `--rho 25 …`.
Not covered: H1; the model of 10.10.4 only; ω at the physical ball only; u_l are floats with 17 digits taken as the
definition of the template. The weight w enters only through W (p > 1) and the factor 4 of S.

### 10.17 H1: exact tables to ν = 151, and a crude induction that certifies it on a finite range (#361)

Script `solver/proof/route3_super.py` (modes in its docstring; tables in arb at 700 to 2200 bits, bounds at 200).
Written 2026-12-23 for issue #361. Status words as in AGENTS.md. Tables `solver/proof/data/route3_h1_exact.csv`,
`route3_h1_crude.csv`; logs in folder `I361-sprite/h1/` of the raw-data repository. u_ν = x_ν/T¹, δ_ν = u_ν − q_ν, ρ =
T¹/T^ν, Ymax(L0) as in 10.15.3 (float64, units of t_{L0}). A bound X^bd_ν(L0) on |u_ν(L0)| *closes* H1 at ν when it is
at most Ymax_ν(L0). Model of 10.10.4 throughout.

**Verdict.** H1 is not proved for every ν, and no ν-uniform bound is proved. Proved in the model of 10.10.4, with no
other hypothesis: every constant of a crude bound on |u_ν(l)| is explicit (10.17.2), *certified* in arb to ν = 251.
Taking its value at L0 = 300 (≥ 1.2ν) as the late level, the majorant table from x₁ alone is ≤ 0.0092288 per step for
odd ν = 21 to 251 (*certified*, `--table_crude`; levels ≤ 2×10⁻⁴ of X_ν(0); X_ν(l) ≥ the exact |x_{ν,l}| for ν ≤ 41 at
L0 = 148), so |f_ν| ≤ ½X_ν(0) holds for every odd ν ≤ 251 without H1. Above 251 H1 and the template stay conditional:
the crude bound closes H1 only on a finite range at each L0, and the first inequality that fails is X^bd_ν(L0) ≤
Ymax_ν(L0): at L0 = 25 for ν = 25 (7.7×), at L0 = 100 for ν = 99 (4.1×), at L0 = ν for every ν (6.9× to 91×).

- **Exact tables** (*numerical evidence*, 10.17.1). ν = 3 to 151 from x₁ alone in 526 s; neither precision nor the lower
  harmonics limit it (cost ∝ ν²). They equal the dump of 10.12 at x_{ν,0} to 1.1×10⁻²¹ (ν = 3) to 5.1×10⁻²¹ (17). H1
  with its own level holds: |u_ν(25)|/X_b ≤ 0.11 (ν = 3), 1.3×10⁻⁶ (ν ≥ 17). Slack Ymax/|u| ≥ 93 (L0 = 25), 204 (100),
  growing to 9×10³², 1×10¹⁷⁴ at 151.
- **Law.** Not C r^ν. The local rate (peak_ν/peak_{ν−2})^{1/2} is 0.320, 0.219, 0.184, 0.162, 0.146 at ν = 5, 21, 41,
  81, 151, and (rate − r_t)√ν is 0.51 to 0.66 with r_t = 0.09253 (a reading, not a fit); l* ≈ 0.24ν.
- **The bound** (*proved* by hand, *certified* in arb; *conditional* on the model and 10.10.2's sups): from x₁ alone, ν
  ≤ 151. It exceeds the true peak by 18 (ν = 3), 3.8×10¹⁹ (21), 4.8×10⁴² (41), 3.5×10¹⁸¹ (151), and grows ×2.82 to 2.92
  per unit of ν against the truth's ×0.18 to 0.146.
- **Where H1 closes** (`--crude`, `--l0window`): L0 = 25 for odd ν ≤ 23 (0.43 at 23); L0 = 100 for ν ≤ 97 (0.19); L0 =
  ⌈1.5ν⌉ for every odd ν from 7 to 99 (0.90 at 7, 2.1×10⁻²⁵ at 99); L0 = ν for none; L0 = 1.2ν works in the arb table to
  ν = 251. At fixed L0, H1 for every ν needs a rate in (0.0925, 0.0961), which no crude bound has: L0 must grow with ν
  (10.17.3). Left of Conjecture C (10.15.4): H1 and the template above ν = 251, the ν-uniform bound, a lower bound on
  |f_ν|.

**10.17.1 The tables.** `Model` uses the recursions of 10.10.1. The plain recursion has no minimal solution (10.15.3),
so the tuning is one constant, x = x^p + cT^ν, c = lim c_J, c_J = −R^p_J/T^ν_J. A plain series in 1/J fails (7×10⁻⁴ at ν
= 3): c_J = c − ρ_Jθ_J, θ_J a series in 1/J, and ρ_J turns with J (phase ω(ν − 1) ln J). So c is an exact interpolation
of c − ρ_J(a₁/J + … + a₂₀/J²⁰) through 21 points ten apart, J ≤ 419. Checks, each able to fail: the dump to ν = 17
(`ex_notune`, `ex_plainfit` exit 1); the recursion run down from the top with the start x = qT¹, which uses no c
(x_{ν,0} agrees to 2×10⁻⁷ at ν = 3, below 10⁻¹⁹ from 9); a run with other length, points and precision (N = 600, 22
points, 2600 bits), equal to double precision in every column to 151 (`--exact_cmp`). The fit's spread is 3×10⁻³⁴ at ν =
3, below 10⁻⁸⁴ from 21. The runs share the recursion, ω, T¹.

#### 10.17.2 The bound and its constants

*Lemmas* (hand proofs; each ≤ bounds the exact value on its left; `Crude`). **L1** (uses u_ν → q_ν of 10.10.4, r_m ≥ m +
½ of B1). x_{l+1} = a^ν_lx_l − b_l gives u_l = r_l(u_{l+1} + β_l), r_l = a¹_l/a^ν_l, β_l = b_l/T¹_{l+1}. With ζ_l = (r_l
− 1)q_ν + r_lβ_l and u_l → q_ν (10.10.4): δ_l = Σ_{j≥l}(ρ_j/ρ_l)ζ_j, |ρ_j/ρ_l| ≤ 1 (B2). No E_k enters: the de-mixing
and (E2) of 10.12 are gone. **L2** (j < j₀ = max(2ν, 10)). |β_j| ≤ B8, B8s and B9's finite sums, in the unit u. **L3**
(j ≥ j₀). The i = 1 terms are Σ_k g^{(k)}_1[A_ju_m(j−1) + B_ju_m(j) − C_jΘ_m(j−1)] (relative defect 5×10⁻⁶² on the
tables). With u = q + δ and Σ_kg_1q_m = (iω/2)(ν−1)q_ν (10.9.3 (iii); 3×10⁻¹⁹² on the tables), the q part of ζ_j is
q_νψ_j + r_jS₁A¹_j, ψ_j = N(j)/(P^ν(j)P¹(j−1)), N a cubic whose j³ coefficient is −z/2 + z/2 = 0 (z = iω(ν−1)), so
j²|ψ_j| ≤ |n₂| + |n₁|/j₀ +
|n₀|/j₀² =: Ψ_ν. **L4.** j²|ζ_j| ≤ C₂ = ΨQ_ν + S̄₁c̄ωf + Σ_kγ_k[ε_m(c̄(2+ω/2)f+1) + ς_mc̄f] + Λ_ν, f = j₀²/(j₀²−¼).
**L5.** X_ν = max(Q_ν + Σ_{j<j₀}|ρ_j/ρ_l|ZB_j + |ρ_{j₀}/ρ_l|C₂/(j₀−1), Q_ν + C₂/(j₀−1)); ε_ν =
sup_{l≥j₀(ν+2)−1}(l+1)|δ_ν| ≤ C₂(l+1)/(l−1) (a head term at ν = 3).

| constant (orders ≤ ν − 2 only; X₁ = 1, ε₁ = ς₁ = 0, Q₁ = 1) | place | explicit? |
|---|---|---|
| t₁, τ, c̄, c_S, B_a, B_b, r₁, Θ_s = 15.741172, Θ_v = 0.51984879, Θ_d = 4.3798677 | 10.10.2 | yes, certified |
| γ_k, G_k, ς_m, Λ_ν (B8, B8s, B9); Q_ν = [ε^{ν−1}]exp(P̄), P̄_k = 2γ_k/(kω); S̄₁ = Σγ_kmQ_m | 10.10.1, 10.9.3 | yes, from X_m, ς_m |
| Ψ_ν (83.4, 372.7, 1775 at ν = 5, 21, 99): near end and de-mixing after the cancellation; ε_m, C₂(ν), X_ν | here, L3 to L5 | yes |
| **growth of X_ν, ε_ν, C₂(ν) for every ν** | — | **no**: ×2.82 to 2.92 per unit to 151, still rising |

Gates (`--crude_check`, ν ≤ 61): every actual/bound ≤ 0.87 (B8, B8s, |u(l)| ≤ X(l), ζ_j, C₂, Λ, Ψ), but |g₁| = γ and |q|
= Q at ν = 3. Controls, each exit 1: `crude_notune` (q part of ζ dropped, 7.7), `crude_gam` (γ_k/1000, 10 gates),
`crude_lam` (Λ/1000, 2.6), `crude_t1` (β over T^ν where T¹ belongs, 1.9). The bound dominates the exact \|u_ν(L0)\| by ≥
25, 6.4, 4.6 at L0 = 25, 100, ν. The loss is Λ_ν: the true j²\|rest\| is 8×10⁻⁴ of it.

**10.17.3 L0 may depend on ν.** Ymax_ν = 0.01X_ν(0)Π_{l<L0}|a^ν_l|/t_{L0} ~ ν^{2L0}0.0961^ν at fixed L0, against
|u_ν(L0)| ~ 0.0925^ν; Ymax(100) falls ×0.64 per unit at ν = 91 to 101. Past l ≈ νω/2 the factor 1/|ρ_{L0}| stops
growing: log₁₀ of it at ν = 41 is 57.0, 74.8, 102.8 for L0 = ν, 2ν, 100ν, the limit πνω/(2 ln 10) = 106.9. So for L0 ≥
1.5ν Ymax is about 39^ν against the bound's 2.9^ν: H1 at L0 = ⌈1.5ν⌉ follows from |u_ν(l)| ≤ K^ν, K < 39, if X^bd keeps
its rate (to 151 it does). **Lemma Z does not survive L0 = cν as written**: (1) its counting step runs over l < L0; (2)
B0, B1, B2 are polynomials of fixed degree 2L0 + 3 in 1/ν, and "nonincreasing in ν" needs fixed degree; (3) the template
shape u_l is a table for l < 25 and must become a sequence with u_{l+1}/u_l ≤ 0.54ω²/(4(l+1)). It needs also a lower
bound on X_ν(0) at rate 0.0961 (only the upper bound is certified).

**Run, not covered, discrepancies.** `--h1scan` and `--peak` reproduce 10.15.3. Not covered: the bound for every ν; H1
above ν = 251; Ymax is float64 (smallest margin 1.1×, L0 = ⌈1.5ν⌉ at ν = 7); the tables are *numerical evidence*; ω at
the physical value only. **Discrepancy:** 10.12(c) takes the fit error of f as 5×10⁻²⁹; the model differs from the dump
by 1×10⁻²¹ to 5×10⁻²¹ (its own spread is 10⁻³⁴): either the dump's fit error is 10⁻²¹ or the model differs from the
physical tables there.

### 10.18 H1 for every ν: the crude bound grows at most 4.2^ν, the template level and Lemma Z do not close (#361)

Script `solver/proof/route3_super.py` (modes in its docstring; arb at 200 bits, `--exact_hi` at 3200 and 3600 bits).
Written 2026-12-23 for issue #361. Status words as in AGENTS.md. Logs in folder `I361-sprite/uniform/` of the raw-data
repository. Notation of 10.17; t_l = |T¹_l|; the template of 10.15.2 has rate q and, beyond l = 25, shape ratio
u_{l+1}/u_l = μ·ω²/(4(l + 1)) (10.16 has μ = 0.54, q = 1/50).

**Verdict.** Part A closes. Part B does not: H1 for every ν is not proved, and Conjecture C stays open.

- **Lemma U** (*proved* by hand down to finite conditions, which are *certified* in arb; *conditional* on the model of
  10.10.4, 10.10.2's sups and L1 to L5 of 10.17.2). For every odd ν: X_ν ≤ x_h K^ν/ν², vs_ν ≤ v_h K^ν/ν, ε_ν ≤ e_h
  K^ν/ν, with K = 4.2 and (x_h, v_h, e_h) = (0.27018, 0.1594, 1.486); also K = 4.5, 5, 6. K ≤ 4.15 does not close with
  the closed constants (a direct float sum to ν = 400 closes at 4.0, not at 3.8). An independent review with a second
  program (../proof/lemmaU_review.md, `lemmau_second.py`) finds no failing step. So sup_l |u_ν(l)| ≤ 0.27018·4.2^ν/ν²:
  the rate is 4.2, against 2.953 computed and 39 of 10.17.3.
- **First step that fails: the level, not on the list of 10.17.3.** H1 here is |x_{ν,L0}| ≤ T_ν(L0), so only an upper
  bound is needed and the lower bound on X_ν(0) is not. Over L0, T_ν(L0)/t_{L0} peaks at L0 ≈ ω√μ ν/2 at
  (q^{1/2}e^{ω√μ})^ν. For 10.16's template that is 2.35^ν, below the computed 2.953^ν: the level is under Lemma U by
  10⁶⁰, 10⁹⁸, 10¹⁶¹, 10²⁸⁸, 10⁵⁴¹ at ν = 101, 251, 501, 1001, 2001, at its best L0 = 1.40ν. Putting the true |a^ν_l|
  into the shape gives at most 0.54^c·(1/|ρ_{cν}|)^{1/ν}·q^{1/2} = 2.75 (c = 2; 1/|ρ| = 66.7^ν at ν = 41). With K = 4.2
  the level clears the bound at every ν ≥ 251 for (μ, q) = (0.9, 0.035) or (0.99, 0.02), not for (0.8, 0.035) or (0.95,
  0.02) (`--levelscan`).
- **Lemma Z at L0 = cν: not closed.** (a) Counting over l < L0 is not needed: B0/D falls from 10⁻¹⁵ (l < 25) to 10⁻⁴⁶⁶
  (l < 300) at ν = 501. (b) The polynomials in 1/ν keep their degree 2l + 3 for each l, so B1, B2 are nonincreasing in ν
  for each l (*proved*), but the claim is then a check at ν_min(l) = ⌈l/c⌉ for every l, an infinite family. (c) **B2/D,
  the two-tail part, reaches 1 at l = 113 (μ = ½, q = 1/50), 132 (μ = 0.9), 174 (μ = 0.9, q = 0.035), the same for every
  ν** (ν = 10⁵ + 1; at l = 249 it is 10⁵⁰, 10³⁸, 10²², and the same to 10% at ν = 501 to 5001): it grows ×2^l, because
  each tail's m^{2l'} is replaced by ν^{2l'}. B1/D at μ = 0.9, q = 0.035 is 0.93, 0.22, 0.055, 0.0087 at ν = 501, 1001,
  2001, 5001 for l < 100 and grows linearly in l (0.0075 at ν = 10⁴ + 1, l < 1000). The identity binom(l,
  l₁)m₁^{2l₁}m₂^{2l₂} ≤ (m₁² + m₂²)^l ≤ ν^{2l} would take the factor 2^l out of the two-tail part. Carrying it through
  the recursions needs the tail index apart from l (an O(L²) state): not done.
- **Direct run** (`--template_big 200 9/10 99 301`, q = 1/50, 7/200): X_ν(l) ≤ T_ν(l) for every odd ν in (99, 301], l <
  200 (worst 0.804; level 10¹¹⁰ under Lemma U), so B2 fails as a bound only. A fixed L0 = 460 fails at ν = 101
  (1.8×10³²): lower orders must stop at their own L0(m) = cm and be bounded by Lemma U beyond it.

#### 10.18.1 Part A: Lemma U and its proof

Hypothesis H: the three bounds hold for every odd m < ν (m = 1: X₁ = 1 ≤ x_hK, vs₁ = ε₁ = 0). Base: m ≤ 149 from Crude's
table (arb). Step for odd ν ≥ ν₀ = 151, using only orders ≤ ν − 2:

1. **Pair sums.** For parities (pe, pm), ν^min Σ_{k+m=ν}k⁻²m⁻ᵇ (b = 1, 2) is bounded for all ν ≥ N_d = 600 by Z(pe) +
   Z(pm) + 12H/ν (b = 2), Z(pe) + (3H + 3)/ν (b = 1), H = 1 + ln(ν/2): every pair has k ≤ ν/2 or m < ν/2, (1 − s)^{−b} ≤
   1 + (2^b − 1)2s on [0, ½], Σ_{k≤ν/2}1/k ≤ H. Below N_d the sums are exact. Constants (odd+odd, even+even, even+odd,
   ...): 4, 1.139, 1.779, 0.4498.
2. **Derived sequences.** γ_k ≤ γ_hK^kk⁻², γ_h = x_h²·4/8; G_k ≤ g_hK^kk⁻², g_h = τγ_h/(1 − c_Sτγ_h·1.139); Gb_n ≤
   b_hK^nn⁻², b_h = (γ_h/ω)/(1 − 1.139γ_h/ω), since mP̄_m = 2γ_m/ω; Q_ν = Gb_{ν−1}.
3. **Weights.** |ρ_{j+1}/ρ_j| = |a¹_j/a^ν_j| ≤ θ = 0.5228 for j < 2ν (increasing in j; ball arithmetic in x = 1/ν), so
   Σ_{j≥l}|ρ_j/ρ_l|ZB_j ≤ sup_j ZB_j/(1 − θ). With the weights ≤ 1 alone the sum costs 2ν per order and the growth is
   factorial.
4. **Kernels.** E_j = |c_j|/|a^ν_j| ≤ (j + 1)/((2j + 1)√((j + ½)² + (νω/2)²)), r_jU_j ≤ B_a, r_jV′_j, V_j ≤ B_b, 2j − 1
   + mω ≤ 2√2√((j + ½)² + (νω/2)²). Hence sup_j |r_j|·(coefficient of γ_kX_m, γ_kvs_m/ν, G_kX_m, G_kvs_m/ν) ≤ κ =
   0.5068, 0.0934, 0.5072, 0.0948 (actual 0.30, 0.078, 0.27, 0.071). The factors ν and m of vs, U, V′ are
   paid by 1/|a^ν_j|: no power of ν multiplies X_m, and vs enters as vs_m/ν.
5. **Ψ and closing.** n_i(ν) (coefficient of j^i in N) has degree at most 2 in ν (checked symbolically,
   `lemmau_second.py --psi_identity`), so ν = 1, 2, 3 fix it, with no ν² in n₂: Ψ_ν ≤ 18.10ν. The bounds of X_ν, vs_ν,
   ε_ν from 1 to 4 are F(x_h, v_h, e_h)·(K^νν⁻², K^νν⁻¹, K^νν⁻¹), F nondecreasing; the least fixed point above the base
   satisfies F ≤ itself, which is the step. Table (`--uniform 151 600 …`, exit 0 / 1):

| K | closes | x_h | v_h | e_h |
|---|---|---|---|---|
| 6 | yes | 0.1667 | 0.03365 | 0.5096 |
| 5 | yes | 0.2 | 0.05975 | 0.8807 |
| 4.5 | yes | 0.2223 | 0.08375 | 1.208 |
| 4.2 | yes | 0.27018 | 0.1594 | 1.486 |
| 4.15, 4, 3.5, 2.9 | no | | | |

Gates (worst actual/bound, K = 4.2): X 1.000 (the base maximum), vs 0.525, ε 1.000, γ 0.777, G 0.685, Gb 0.768, Ψ 0.993,
θ 1.000, κ₁..κ₄ 0.64, 0.83, 0.59, 0.75; the step with the actual lower orders X 0.201, vs 0.330, ε 1.000. Controls, each
exit 1: K ≤ 4.15, `uni_kappa`, `uni_w1`, `uni_psi`, `uni_theta`, `uni_gb`, `uni_pair`. `--uniform_direct` (float64,
direct convolution to ν = 400, no pair-sum constants; shares the recursions, κ and θ) closes at K = 4.2, 4.0 and runs
away at 3.8, 3.5, 2.9 (exit 1).

#### 10.18.2 What follows, and the check at ν = 253, 301, 501

| statement of 10.15.4 | before (10.17) | after | hypotheses |
|---|---|---|---|
| \|f_ν\| ≤ ½X_ν(0) ≤ C·0.00923^{(ν−1)/2} | *certified* to ν = 251 | *certified* to ν = 351 (L0 = 420, 0.0092292 per step, level ≤ 9×10⁻⁵) | model |
| the same for every ν | *conditional* | *conditional*, no change | H1, 10.16's template, model |
| growth of the crude bound | open | *proved*: ≤ 4.2^ν | model, 10.10.2, L1 to L5 |
| H1 for every ν > 351 | open | open: the bound is known, the level fails | template μ ≥ 0.9, q ≥ 0.02 |
| Lemma Z at L0 = cν | not on the list | not proved: B2 from l = 113 to 174 | |
| lower bound on \|f_ν\|, θ_ν → θ_∞ | open | open | |

Lemma U at K = 4.2 against Crude and the exact tables (`--uniform_at`; `--exact_hi 900 3200 301`, 5535 s; equal to
10.17's rows to ν = 151 and to a second run, N = 1000, 3600 bits, 22 points, to ν = 301, in every double; log10):

| ν | bound x_hK^ν/ν² | Crude X_ν | exact sup_l \|u_ν\| | exact \|u_ν(⌈1.5ν⌉)\| |
|---|---|---|---|---|
| 253 | 152.31 | 115.61 | −200.68 | −252.33 |
| 301 | 182.07 | 138.10 | −242.53 | −301.08 |
| 501 | 306.28 | 231.95 | not run | not run |

The bound is above Crude by 10^{36.7}, 10^{44.0}, 10^{74.3} and above the exact peak by 10^{353}, 10^{425}; the truth
grows 0.134 per unit (ν = 276), Crude 2.95. ν = 501 needs N ≈ 1400 and 5000 bits, about 15 h at the measured rate: not
run (forecast for ν = 301 8800 s, took 5535 s).

**Run** from `solver/proof` under `nice -n 10`: `--uniform 151 600 6,5,4.5,4.2`, `--uniform_direct 4.2 151 400`,
`--uniform_at 4.2 253,301,501 CSV`, `--levelscan 4.2 …`, `--lemmaz_big 300 9/10 501,1001 7/200`,
`--lemmaz_cross 300 9/10 100001 7/200`, `--template_big 200 9/10 99 301 7/200`, `--table_crude 351 420 0`. **Not
covered:** the repair of B2, a template cut at L0(m) = cm, ν₀ < 151. **Discrepancy:** 10.17.3's factor 13 holds for Ymax
only, not for the template.

### 10.19 Lemma Z at the level L0 = cν: B2 without 2^l, the cut, and the part that stays open (#361)

Script `solver/proof/route3_super.py` (arb at 200 bits; `--second_eval` in np.longdouble, x86-64 only). Written
2026-12-23 for issue #361. Status words as in AGENTS.md. Logs go to folder `I361-sprite/level/` of the raw-data
repository. Notation of 10.15 to 10.18, with N₀ = 99, μ = 0.9, κ₀ = μω²/4, q = 0.035, ρ = 1.3, c = 1.81, L0(ν) = ⌈cν⌉, ũ
= 1.02 and the template T_m(l) = Cq^{m/2}(N₀/m)²ũκ₀^l m^{2l}/l! (a pure exponential shape), C = x₉₉q^{−N₀/2}, x₉₉ =
1.96806×10⁻¹⁰⁰ (the exact table at L0 = 2910). D′_l = ũκ₀^l/l!·[(1 − μ)ω²/4 + (l + ½)²/ν²]/(l + 1) is the margin per
ν^{2l+2}Cq^{ν/2}w_ν, from
|a^ν_l| ≥ (ν²ω²/4 + (l + ½)²)/(l + 1). The cut: order m has T_m(l) for l < L0(m) and U_mt_l beyond, U_m the sup of |u_m|
(Crude's pointwise bound for m ≤ 351, Lemma U above).

**Verdict.** Lemma Z is not closed for every ν. It is *certified* for every odd ν ≤ 551 (the direct range). For odd ν ≥
553 and every l < 2598, so for every odd ν ≤ 1435 and every l < L0(ν), it is *certified*, with the group bound for cut
tails *proved* by hand since (correction below); the infinite family in l above that is 10.20.

**Correction (2026-12-23, [lemmaZ_review.md](../proof/lemmaZ_review.md) 5).** 10.19.1 says that a cut tail U_mt_l′ lies
below the slot of its own order m. That is false: the first case is m = 101, l′ = 251. It lies below the slot of order
ν, which is enough for one tail (B1). For two or more tails the proof needs the group statement: a product of tails,
some of them cut, is below ũⁿ(κ₀e^γν²)^L/L! times the levels (the factor 1.02 is far inside B2's room).
[lemmaZ_cut_group.md](../proof/lemmaZ_cut_group.md) proves it for every odd ν ≥ 203 (*proved* by hand, one inequality by
branch and bound in arb), given the level gate of 10.19.3: at l = L0(m) a cut tail is at least 10^{9.65} below its slot.
An independent review with a second program, its own proof attempted first, found every step right
([its note](../proof/lemmaZ_cut_group_review.md)). The numbers of B2 do not change. No order-resolved run with the cut
(ν = 205 to 409) exceeds B2. The direct range ν ≤ 551 does not use it.

- **B2 without 2^l** (*proved* by hand with the group bound for cut tails, 10.19.1; *certified* in arb). Over l < L0
  and ν = 553 to 1303 the two-or-more part is B2/D′ ≤ 4.6×10⁻²² (the old one reaches 1 at l = 113 to 174, and passes
  10³⁰⁸ at l = 567 for ν = 553, `lzl_old`).
- **The cut costs nothing.** With and without the late part U_mt_l the direct run gives X_ν(0)/T_ν(0) equal to 10 digits
  at ν = 101, 103, 105, 151, 201 (`share_cut`, `share_nocut`), and the worst X(l)/T(l) equal to 6 digits at 251.
- **Level, direct range** (*certified*, finite). Odd ν in (99, 551], L0 = ⌈1.81ν⌉, tails by the template with the cut:
  X_ν(l) ≤ T_ν(l) for every l < L0, worst 0.47483 (ν = 137), X_ν(0)/T_ν(0) from 0.269 (101) to 1.08×10⁻³ (551); the
  level T_ν(L0)/t_L0 clears the sup of |u_ν| by at least 10^{9.65} (ν = 101, Crude); 10^{96.13} at 551 (Lemma U).
- **Lemma Z, ν ≥ 553** (*certified*, finite; *proved* by hand: the reduction in ν). max_l (B0 + B1 + B2)/D′ is 0.5647 at
  ν = 553 and falls like 312/ν to 0.2319 at 1303 (l < 2598). H1 at the template level holds for every odd ν ≥ 551
  (10.19.3).
- **Then** (conditional on the model of 10.10.4, 10.10.2's sups and L1 to L5 of 10.17.2, no other hypothesis): X_ν ≤ T_ν
  for every odd ν ≤ 1435, so |f_ν| ≤ ½T_ν(0) = 0.51 x₉₉q^{(ν−99)/2}(99/ν)² there, rate q^{1/2} = 0.187 < r_max = 0.1932.
  This is weaker per step than 10.18's 0.0961 and holds on a range four times longer (10.18: ν ≤ 351).
- **First step that fails, for ν > 1435: the closed bound in l.** Past l = 2598 the table (L0 = 2910) ends, and no bound
  of the kernels b_ν(j), r_ν(j) for j > 2910 is proved. Evidence (not a proof): ν_i·max ratio is 312, 310, 309, 308,
  306, 305, 304, 303, 302, 302 along ν_i = 553 to 1303, and the maximum sits at l ≈ 1.17ν for ν ≥ 1185, so the ratio
  falls both ways in l.

#### 10.19.1 B2 by the multinomial identity

Old: each tail m^{2l′} became ν^{2l′}, so two tails of index l₁ + l₂ = l summed to 2^l. Now every tail slot is at most
Cq^{m/2}w_m·ũ(κ₀e^γm²)^{l′}/l′!, γ = 2/(νω + 1): the S-hat slot has (2l′ + 1 + νω) ≤ (νω + 1)e^{γl′}, and a cut tail
U_mt_l′ is below the slot of order ν, not of order m (correction above), for L0(m) ≤ l′ < L0(ν) because (l′ + 1)|a¹_l′|
≤ κ₀ν² there (checked in arb to ν = 801; beyond, l′ + 1 < cν + 2 and (κ₀ − c²)ν² > 4cν + 4 + ω²/4 follow from
0.0108ν² > 7.24ν + 7.7, since 0.0108 ≤ κ₀ − c² = 0.01086) and the ratio of the two is ≤ 1 at l′ = L0(m) (the level
gate). Then n tails, none of them cut,
> convolve to ũ^{n−1}(κ₀e^γ(m₁² + … + m_n²))^L/L! and Σm_i ≤ ν gives Σm_i² ≤ ν²: no 2^l. With cut tails among them the
> same bound at ν² is the theorem of [lemmaZ_cut_group.md](../proof/lemmaZ_cut_group.md). The algebra a + kθ with θ² =
> ũθ is a product
of two copies of the series ring, so one pass with the tail replaced by a unit tail at l′ = 0 (`two_tail_R`, λ̃ = CWũ)
gives the kernel, R(l) = Σ(κ₀e^γν²)^j/j!·r(l − j). It is an upper bound, not equal: the lapse recursion divides by 2i,
and a tail at l′ > 0 has 1/(2(i + l′)) ≤ 1/(2i). **Reduction in ν:** ν²(B0 + B1) and B2 are nonincreasing in ν for each
l (polynomials in 1/ν with nonnegative coefficients, 10.16.1 step 4; e^γ falls), D′ ≥ D_l + ũκ₀^l(l + ½)²/(l!(l + 1)ν²),
and B2 ≤ D_l. So the inequality at ν_i for one l gives it for every ν ≥ ν_i: B01(ν_i)ν_i² + B2ν² ≤ ν²D_l + ũκ₀^l(l +
½)²/(l!(l + 1)) is linear in ν².

| ν_i | l < | max B1/D′ | max B2/D′ | max (B0 + B1 + B2)/D′ (at l) |
|---|---|---|---|---|
| 553 | 1103 | 0.5647 | 8.6×10⁻²³ | 0.5647 (1102) |
| 737 | 1465 | 0.4172 | 1.5×10⁻²² | 0.4172 (1464) |
| 1077 | 2145 | 0.2815 | 3.2×10⁻²² | 0.2815 (2144) |
| 1303 | 2598 | 0.2319 | 4.6×10⁻²² | 0.2319 (1514) |

B0 (ρ-weights, total order dropped) is 2.8×10⁻³⁷ of D′ at 553. The ρ-trick fails at small ν (ρ = 1.3: B0/D = 1.8×10⁹ at
ν = 151, 1.5×10⁻⁸ at 301), so the direct run covers 101 to 551. N₀ = 351 does not help: C falls like 0.51^{N₀} and B0/D′
is 1.3×10⁷⁰ at ν = 353 (ρ = 1.2).

#### 10.19.2 Choice of (μ, q, c, ρ)

(B0 + B1)/D′ at ν = 353 (N₀ = 99, an older table of L0 = 700): ρ = 1.2, 1.3, 1.35, 1.4 give 0.945, 0.908, 0.953, 1.041;
B0 needs ρ ≥ 1.3 below ν = 351. The level (`--levelscan`) clears 4.2^ν for ν ≥ 251 at (0.9, 0.035) and (0.99, 0.02), not
at (0.9, 0.02). The plain margin D has B1/D = 6.7 at ν = 553, l = 1102 (`lzl_plain` fails, 5.6): D′ is what makes l up
to 1.8ν possible. q = 0.035 gives the rate 0.187, close to 0.1932.

#### 10.19.3 H1 and the checks

`--level_closed 9/10 35/1000 181/100 551`: for every odd ν ≥ 551 (from ν = 353 by
[the review](../proof/lemmaZ_cut_group_review.md) 4), f(ν) = T_ν(L0)/(t_L0U_ν) rises, f(551) = 10^{96.13}:
the template over t_l rises up to L0(ν + 2), and at fixed L the level gains q((ν + 2)/ν)^{2L−2} ≥ 47.81 against K² =
17.64. Second evaluation (`--second_eval`, longdouble convolution of kernels with the product rule written out, no unit
tail, no T3): worst relative difference of B0/D, B1/D, B2/D over every l < L0 is 2.5×10⁻¹⁷, 5.4×10⁻¹⁹, 2.0×10⁻¹⁷ over ν
= 553, 609, 737 (gate 1e-12). It shares the table, the formulas of 10.16.1 and the constants. Planted pair
(`--planted_pair`, ν = 1001, tails 101 and 899, weight 1, three direct runs): bound/direct 3.9, 7.3, 12, 19, 27 at l = 0
to 4, gate [1, 10(3/2)^l], set after a first gate of 10 failed at l ≥ 2; the old R gives 9, 19, 39, 82. `--fm_check`
(arb_poly against the loops of MajC) 2×10⁻⁵⁹; the 2910 table is bit for bit the same on a rerun. Controls, each exit 1:
`fm_perturb`, `lvl_q`, `lvl_u`, `lc_q`, `lzl_old`, `lzl_plain`, `se_perturb`, `pl_old`, `pl_half`.

**Run** from `solver/proof` under `nice -n 10` (`crude351.pkl`, `exf99_2910.pkl`, `exf99_120.pkl` are written by the
first three): `--crude_cache 351 crude351.pkl` (1 min), `--exact_fast 99 2910 crude351.pkl exf99_2910.pkl` (10 min; the
same with 120), `--fm_check 41 60 crude351.pkl`,
`--level_run 99 1010 crude351.pkl 551 9/10 35/1000 181/100 - exf99_2910.pkl` (30 min),
`--level_closed 9/10 35/1000 181/100 551`, `--lz_level exf99_2910.pkl 553 1.81 9/10 35/1000 13/10 99`,
`--family exf99_2910.pkl 99 9/10 35/1000 13/10 1.81 553 1.1 10` (25 min),
`--second_eval exf99_2910.pkl 553,609,737 1.81 9/10 35/1000 13/10 99`, `--planted_pair exf99_120.pkl 1001 101 899`.
**Not covered:** the closed bound in l (and so every ν > 1435), a lower bound on |f_ν|, θ_ν → θ_∞, the model of 10.10.4.
**Against 10.18:** its B1/D = 0.93 at ν = 501, l < 100 and the 0.32 found here (`--lz_level exf99_120.pkl 501 0.2 9/10
35/1000 6/5 99 --mutate=lzl_plain`) are both right. 10.18 takes the exact table's shape below l = 25, which falls much
faster than the exponential, so its margin is thin where the two join: 0.9312 at l = 25 (`--lemmaz_big 100 9/10
501 35/1000`). The table's x₉₉ grows with L0 (1.92768, 1.94761, 1.96806 ×10⁻¹⁰⁰ at 120, 700, 2910).

### 10.20 Lemma Z for every l: the kernels past the table, the envelope, and the weights of B2 (#361)

Script `solver/proof/route3_super.py` (`--tk_*`; arb at 200 bits, the second evaluation in mpmath, no `np.longdouble`).
Written 2026-12-23 for issue #361. Status words as in AGENTS.md. Logs go to folder `I361-sprite/kernel/` of the raw-data
repository. Notation of 10.19 (N₀ = 99, μ = 0.9, q = 0.035, ρ = 1.3, c = 1.81, κ₀, D′, S_w); t_l = |T¹_l|, r_m = |a¹_m|,
ε = ρq^{−1/2}.

**Verdict.** Lemma Z closes for every odd ν ≥ 553 and every l < 1.81ν, after one change to B2. The group bound for cut
tails that 10.19.1 needs is proved in [lemmaZ_cut_group.md](../proof/lemmaZ_cut_group.md). The change is needed.
Reviewed independently, with a second implementation: [lemmaZ_review.md](../proof/lemmaZ_review.md).

- **Theorem** (*proved* by hand down to arb evaluations, which are *certified*; conditional on the model of 10.10.4,
  10.10.2's sups, L1 to L5 of 10.17.2 for the exact orders at l ≥ 2910, Lemma U and the level gate, as in 10.19). ν ≤
  1435: 10.19. ν ≥ 1437, 2598 ≤ l < 1.81ν: (B0 + B1 + B2′)/D′ ≤ 0.2906 (B1 0.2906, B2′ 3.9×10⁻²⁴, B0 10⁻²²⁶¹), with B1
  falling like 1/ν and B2′ constant. So X_ν ≤ T_ν for every odd ν ≥ 101 (direct run to 551), and |f_ν| ≤ ½T_ν(0) =
  0.51x₉₉q^{(ν−99)/2}(99/ν)², rate q^{1/2} = 0.187 < r_max = 0.1932, given these.
- **First step that fails: B2 as in 10.16 and 10.19.** On l = ⌈1.81ν⌉ − 1 it is 7.7×10⁻²³, 4.1×10⁻²², 2.4×10⁻²⁰,
  2.4×10⁻¹⁶ at ν = 553, 1303, 10⁴ + 1, 10⁶ + 1 (local exponent 2.000 from 10⁶) and reaches 1 at ν = 6.5×10¹³
  (`--tk_b2old`). Cause: Πw_{m_i} ≤ Wⁿ keeps 1/w_ν = (ν/99)². Weighting the tails by their orders removes it (item 5):
  B2′ is bounded by 3.9×10⁻²⁴ for all ν.
- **The envelope.** X_r(l) ≤ Y_r t_l (Y_r Crude's level at 2910) holds for every r ≤ 99 only from l = 2910 (sup over l ≥
  500 of the ratio is 12.07 at r = 3, l = 500). The envelope used is the table's own: u_i ≤ û t_i (i + 1) for i ≥ N =
  500, all constants ≤ 10¹²⁶ (H 2.7×10¹²², R 9.2×10¹¹⁹, kSL 5.6×10¹²³). A planted factor 10⁶ on every constant still
  closes; the j′ > 1200 part of B1 reaches the room only at 10⁵⁹³.

#### 10.20.1 The proof

1. **Facts** (F1 to F5, `--tk_facts`, arb). r_m ≥ m + ½. r_m increases for m ≥ 1 (a polynomial in m − 1 with positive
   coefficients), so log t is convex there and t_at_{m−a} ≤ t_Nt_{m−N} for N ≤ a ≤ m − N. r_m ≤ m + 1 for m ≥ 8.
   t_{m−a}/t_m ≤ (m − a + ½)^{−a}. β_j is a polynomial with positive coefficients in h = H₀ and S₀ = Sb₀, of degree 2j +
   3 in h and 1 in S₀ (exact, j < 9).
2. **Convolution and recursion lemma.** For m ≥ I₀ = 2N + 1, (fg)_m ≤ t_m(m + 1)[ĝΛ(f) + f̂Λ(g) + f̂ĝκ_C], Λ(f) =
   Σ_{a<N}f_a(I₀ − a + ½)^{−a} (f, g table below N, envelope above; both ≥ N by the convexity), κ_C = 9.3×10⁻²¹⁴
   (falling in m). A recursion u_m = d(s_m + Σ_aP_au_{m−a}) closes when d(Λ₁(P) + P̂κ_C) < 1 (2.1×10⁻⁵ for G and Gb,
   0.020 for R). Constants from the table below 1003 and these bounds: E, G, R, Sa, Gb, GbSa, kSL, bS, kH, bH in the
   order of their dependence; the table on (1003, 2890) is the gate (below).
3. **Refined one-tail bound.** The unit-tail kernels (tail at l′ = 0, ν-free: kSL through a lapse, R = (1 − G)⁻¹ for the
   S-hat slot, kH direct) shift to a tail at l′ = l − j′: c_j ≤ c(l′) = ½ + νω/(4(l′ + 1)) (c falls in the absolute
   index), the slot is exactly 2l′ + 1 + νω, the lapse division 1/(2i) is at least 1/(2(i + l′)). So b(l) ≤
   Σ_{j′}B_{j′}τ(l′) with B_{j′} = c(l′)(kSL(j′) + s(l′)R(j′)) + kH(j′), and B1/D′ = S_w(l + 1)/(ν²Δ_l)
   Σ_{j′}(l)_{j′}(κ₀ν²)^{−j′}B_{j′}. (Taking c at j′, as a unit kernel does, gives B1/D′ = 112.8 at ν = 1437:
   `tk_b1_cold`.)
4. **Sum over j′.** For l ≥ 1.81(ν − 2): (l)_{j′} ≤ (cν)^{j′}, c(l′) ≤ ½ + νω/(4(cν − 2c − j′ + 1)), Δ_l ≥ Δ_lo(ν), all
   nonincreasing in ν. j′ ≤ 1200 from the table. j′ > 1200: the term ratio is (l − j′)r_{j′}/(κ₀ν²) ≤ (cν + 1)²/(4κ₀ν²)
   = 0.2494 (times ≤ 1.0017), so the tail is at most K̂(ν)V₈·0.26^{1193}/0.74. B0: β^a(l) ≤ Θt_l(l + 1)(l + 2); t_l l!(l
   + 1)²(l + 2)/(κ₀ν²)^l falls in l (ratio ≤ (l + 2)(l + 3)/(κ₀ν²) < 0.9987), so the value at l = 2598, ν = 1435 bounds
   it.
5. **B2′.** For n ≥ 2 tails of orders m_i ≥ 101, M = Σm_i = ν − s, the largest m_i ≥ M/n, so Σ_{compositions}Πw_{m_i} ≤
   n³W^{n−1}w_M, and w_M = w_ν(ν/M)² with ρ^{−s}(ν/M)² ≤ 4 (a monomial of exact order s carries ρ^{−s}). The nth term of
   the two-or-more part is multiplied by 4n³w_ν/W, and 1/w_ν is gone. Unit world: r = F(λ̃) − a − λ̃b, F = φ(h + λ̃, S₀
   + λ̃(1 + νω)), φ as in F5 with x = λ̃/h: Σ_{n≥2}n³C(k, n)xⁿ ≤ k²x²e^{kx}(4 + kx), and 8ykxe^{kx}(1 + 3kx + k²x²) for
   the S₀ factor, k ≤ 2j′ + 3. Same j′ sum as item 4.
6. **Reduction in ν** (10.19.1). For each l the claim at ν_*(l) (the least odd ν with 1.81ν > l, so l ≥ 1.81(ν_* − 2))
   gives it for every ν ≥ ν_*; each bound of items 4 and 5 is nonincreasing in ν (B2′: prefactor × ν and sum/ν), so its
   value at 1437 serves, and B2′ ≤ D̃_l.

#### 10.20.2 Checks and controls (`--tk_all`, `--tk_oos`, `--tk_second`, `--tk_b2old`; exits in parentheses)

| check | result |
|---|---|
| kernels against `lz_eval` (a, b parts) | 7.0×10⁻⁵⁹, 7.6×10⁻⁵⁹ (ν = 553, j < 60) |
| envelope against the table on (1003, 2890) | worst 0.925 (H, data), 0.853 (Sa), 0.283 to 0.287 (kSL, bS, GbSa), ≤ 3×10⁻⁴ (E, G, R, Gb) |
| same for N₀ = 21, table to 5900 (`--exact_fast 21 6000`) | worst 0.935 (Sb), 0.919 (Sa), 0.29 (kSL, bS, kH); constants from below 1003, except H and Sb (table maximum) |
| refined bound / direct B1/D′ (ν = 553, l < 300; 1437, l < 120) | 1.000 to 1.901; 1.000 to 1.916 |
| diagonal ν = 1501, l = 2714 to 2716 | direct 0.19986, tables 0.27708, dual numbers 0.27708 (3.7×10⁻³⁷), relaxed 0.2779 |
| ν = 3001, l = 5429 to 5431; ν = 10001, l = 18099 to 18101 | tables = dual numbers (4×10⁻⁴⁴; 4×10⁻⁵⁶), relaxed 0.1373; 0.04085 |
| same ν = 3001 with N₀ = 21 (table to 6000, past l = 2910) | direct 0.098987, tables 0.13710, dual numbers 0.13710 (9×10⁻⁴⁶) |
| Taylor bound / direct two-tail kernel (ν = 553, 1437; j′ < 40) | ≥ 1.5; weighted / r_w ≥ 1.5 |
| B1/D′ at ν = 1437, 1501, 3001, 10⁴ + 1, 10⁵ + 1 | 0.2906, 0.2779, 0.1373, 0.04085, 0.004073 |

Controls, each exit 1: `tk_env_small` (kSL envelope / 10: gate 2.83), `tk_h_small` (H envelope / 10: 9.25, also in
`--tk_oos`), `tk_taylor_d` (k ≤ j′ + 1: 0.167), `tk_wt_low` (weighted bound / 100: 0.015), `tk_b1_half` (0.5),
`tk_fact`, `tk_deg` (F1, F5 broken), `tk_b1_cold` (c at j′: B1/D′ = 112.8), `tk_kern` (kSL × (1 + 10⁻⁶): 7.6×10⁻⁷),
`tk_second` (second evaluation × 1.0001). `tk_b1_nos` (the slot term dropped) is absorbed by the slack 1.37, exit 0.

**Run** from `solver/proof` under `nice -n 10` (tables of 10.19): `--tk_build exf99_2910.pkl 99 2890 tk2890.pkl 13/10`
(10 s), `--tk_all tk2890.pkl crude351.pkl exf99_2910.pkl` (6 s), `--tk_oos`,
`--tk_second tk2890.pkl crude351.pkl exf99_2910.pkl 1501,3001,10001 [direct]`, `--tk_b2old exf99_2910.pkl 553,1303,…`.
**Not covered:** the model; Lemma U and L1 to L5 (used for H1 and for X_r at l ≥ 2910); the envelope past l = 2890 for
N₀ = 99 is the lemma, tested to 5900 at N₀ = 21 only; the weights of item 5 and the Taylor bound have no second
implementation here (gate: direct r and r_w from lz_eval at λ̃, 2λ̃; the review has one); the dual-number run shares the
table, ε, ω. **Discrepancy:** `Par` defaults to ρ = 6/5, 10.19 uses 13/10 (a first build here with the default gave
wrong kernels; `--tk_build` takes ρ). 10.19.1's "B2 nonincreasing in ν" is right at fixed l, not along l = 1.81ν.

## 11. The head j < 2ν (#1015)

Script `solver/proof/route3_head.py`, on `route3_cancel.py`'s exact recursion (`dr_builder`) and §10's lemmas. The
object is §10's one-step model, with one perturbation of label μ ∈ {ν − 2, ν, ν + 2} and amplitude p. The normalised
multiplier is R₀ + Σ_{j≥0} ΔR_j/K_ν. §10 bounds the sum over j ≥ j₀ = max(2ν, 10), and this section bounds the head,
0 ≤ j < j₀. Written 2026-11-19 for issue #1015.

**Result.** Let H_μ(ν) = Σ_{j<j₀}|ΔR_j/K_ν|/|p|. For every odd ν ≥ 3 (*certified*)

```math
H_\mu(\nu) \le \Lambda^{\rm head}_\mu\,e^{0.736\nu},\qquad \Lambda^{\rm head}_{\nu-2} = 0.011013,\quad \Lambda^{\rm head}_\nu = 0.058818,\quad \Lambda^{\rm head}_{\nu+2} = 3.3073 .
```

- **So the head closes uniformly in ν.** The sup is reached at ν = 3. For ν ≤ 99 H comes from the exact recursion in
  ball arithmetic. Beyond, a closed form from the hand lemma B7 gives e^{−0.736ν}H ≤ 1.6×10⁻²⁶, 3.1×10⁻²⁶ and 2.6×10⁻²¹
  (§11.3).
- **The whole Darboux sum, with §10's tail** (*certified*): sup_ν e^{−0.736ν} Σ_{j≥0}|ΔR_j/K_ν|/|p| ≤ 1.0534, 2.1427 and
  1.7464×10⁵. The tail's C_μ ν/(j₀ − 1) dominates these, against the head's 0.011013, 0.058818 and 3.3073. The last
  constant carries the untuned weight P ≈ 1.6×10⁵ (§10.5 item 2).
- **In Lean** (*certified*, proof/FORMAL.md row 21): the head bound for every odd ν ≥ 3, for the model at p = 1, from
  `Route3Split.lean`'s model itself, without the saved enclosures. The kernel evaluates 256-bit fixed-point complex
  balls for ν ≤ 19, 17 and 29 (μ = ν − 2, ν, ν + 2), and B7's closed form, summed by telescoping, covers ν from 21, 19
  and 31 on. The linearity ΔR_j(p) = p ΔR_j(1) (`Route3Linear.lean`, `dR_M3`) and §10's tail are in Lean too, joined to
  the head in `Route3Whole.lean`. So the whole sums above hold in Lean for every odd ν ≥ 3 and every complex p, with no
  hypothesis (`whole_minus`, `whole_zero`, `whole_plus`).
- **The head does not grow with ν at all** (numerical evidence beyond the certificate, §11.1). H falls from 0.100 to
  0.034 for μ = ν − 2, from 0.535 to 0.406 for μ = ν, and levels off near 15 for μ = ν + 2 over ν = 3 to 99. The tail's
  form C_μ ν/j² also holds throughout the head, at most 8.1×10⁻³ of the bound.
- **Checked against the exact recursion** at ν = 3 to 21, at every head term, with no violation (§11.4). The worst
  ratios actual/bound are 0.024, 0.024 and 8.4×10⁻⁶. A planted violation is caught in all 30 runs.
- No cancellation is needed. The head is a finite sum, so the triangle inequality on every convolution term suffices.
  The cancellations of §2 matter only for the tail.

### 11.1 Scoping

`python3 route3_head.py --scope` (256 bits, about 3 min). It computes the exact recursion over the head for odd ν = 3 to
21, one perturbation at a time, per unit |p|. "Termwise" bounds every convolution term separately, using either exact
|T| or §10's ν-free reduction B3 (with B2's weights):

| ν | μ | j₀ | max_{1≤j<j₀} j²\|ΔR_j/K\|/ν (at j) | / C_μ | H | signed head | termwise, exact T | termwise, B3 |
|---|---|---|---|---|---|---|---|---|
| 3 | ν − 2 | 10 | 0.003511 (1) | 1.2×10⁻⁴ | 0.1002 | 0.09806 | 0.1576 | 6.189 |
| 3 | ν | 10 | 0.3161 (9) | 5.6×10⁻³ | 0.5351 | 0.4065 | 1.492 | 12.52 |
| 3 | ν + 2 | 10 | 257.2 (9) | 5.4×10⁻⁵ | 30.09 | 18.7 | 186.8 | 8.143×10⁵ |
| 9 | ν − 2 | 18 | 0.003075 (4) | 1.1×10⁻⁴ | 0.04914 | 0.04873 | 0.163 | 15.38 |
| 9 | ν | 18 | 0.4121 (17) | 7.3×10⁻³ | 0.4209 | 0.3687 | 0.7201 | 32.88 |
| 9 | ν + 2 | 18 | 61.15 (17) | 1.3×10⁻⁵ | 9.881 | 7.209 | 89.15 | 2.81×10⁶ |
| 15 | ν − 2 | 30 | 0.003531 (7) | 1.2×10⁻⁴ | 0.04205 | 0.04174 | 0.2545 | 33.66 |
| 15 | ν | 30 | 0.4466 (29) | 7.9×10⁻³ | 0.414 | 0.3661 | 0.6864 | 70.62 |
| 15 | ν + 2 | 30 | 79.69 (29) | 1.7×10⁻⁵ | 11.79 | 8.424 | 166.6 | 6.152×10⁶ |
| 21 | ν − 2 | 42 | 0.003746 (10) | 1.3×10⁻⁴ | 0.03922 | 0.03895 | 0.3522 | 59.94 |
| 21 | ν | 42 | 0.4616 (41) | 8.1×10⁻³ | 0.4112 | 0.3649 | 0.673 | 124.3 |
| 21 | ν + 2 | 42 | 89.5 (41) | 1.9×10⁻⁵ | 12.76 | 9.031 | 245.8 | 1.08×10⁷ |

Fitted over ν = 9 to 21, H grows like ν^−0.26, ν^−0.03 and ν^0.30. The exact termwise bound grows like ν^0.91, ν^−0.08
and ν^1.20, and the B3 termwise bound like ν^1.61, ν^1.57 and ν^1.59. Every finite-sum bound grows polynomially, so
e^{−0.736ν} absorbs it. That was the scoping's question, and it decided to certify. The largest term is at j = 0 for μ =
ν − 2 and ν, where the near-end, de-mixing and ψ terms all have their full size. For μ = ν + 2 it is at j = j₀ − 1,
where the weight ρ^{ν+2}_j has grown toward P.

### 11.2 The lemma B7, and its closed form

**B7 (the head, term by term).** Let t₁ = r₀, A₀ = (2 + t₁)²/8 and c_j = |2j + 2 + iνω|/(4(j + 1)). N_μ = 3, 6, 3 is the
number of (lapse pair, y label) triples with one perturbation factor, and n_μ = 1, 2, 1 of them have the perturbation
in the y slot. Then for every j ≥ 0 and odd ν ≥ 3

```math
\frac{|\Delta R_j/K_\nu|}{|p|} \le P_\mu A_0\Big[c_j\,\frac{n_\mu\Sigma_\mu(j) + (N_\mu - n_\mu)\Sigma_1(j)}{r_{j-1}r_j} + \frac{N_\mu H_{j+1}}{r_j}\Big] + D_j ,\qquad \Sigma_\lambda(j) = \sum_{i=1}^{j}\frac{|2(j-i)+1+i\lambda\omega|}{i} ,
```

with the first term absent for j = 0, H_n the harmonic numbers, and P_μ as in B3. D_j is the de-mixing and ψ terms,
Σ_r 2|E_r| w_r + h₂(1/|α_ν + j| + 1/|β_ν + j|), with |ρ^r| ≤ w_r from B2 (w = 1 for |λ_r| ≤ ν and P_{ν+2} for
λ_r = ν + 2).

*Proof.* In Darboux form (D_entire.md §6.1), ΔR_j/K_ν = −b_j/T^ν_{j+1} + Σ_r E_r d₀^r (ρ^r_{j+1} − ρ^r_j) plus the ψ
term for λ_r = ν. Here b_j = c_j Ss_j + Sd_{j+1}, which is `route3_cancel.order3`'s d̃_{j+1} = a^ν_j d̃_j − b_j. Ss_j is
the sum over triples and 1 ≤ i ≤ j of g_i s^r_{j−i}, Sd_{j+1} the same over 1 ≤ i ≤ j + 1 of g_i d^r_{j+1−i}, and g_i =
(8i)⁻¹ Σ_{l<i} d^p_l d^q_{i−1−l}.

1. Every input has |d₀| = 1 per unit amplitude. So by B3 each product of three inputs, divided by |T^ν_{j+1}|, is at
   most P_μ t_l t_{i−1−l} t_n/t_{j+1}.
2. Σ_l t_l t_{i−1−l} ≤ (2 + t₁)t_{i−1} (D_entire.md §6.3). Then t_{i−1}t_n ≤ (2 + t₁)t_{i−1+n}, which is one term of
   the same sum.
3. For Ss, i − 1 + n = j − 1, and t_{j−1}/t_{j+1} = 1/(r_{j−1}r_j). For Sd it is j, and t_j/t_{j+1} = 1/r_j.
4. |s^r_n| = |2n + 1 + iλ_rω||d^r_n|, and Σ_{i≤j+1} 1/(8i) = H_{j+1}/8.
5. The de-mixing and ψ terms are bounded by B2 and |α_ν + j| ≥ νω/2. ∎ (*proved*)

**The closed form.** The bound sums over the head to at most

```math
G_\mu(\nu) = P_\mu A_0 N_\mu\,\ell\,\Big[T_1 + (\nu+2)\omega + \frac{\nu\omega}{2}S_a + \frac{\nu(\nu+2)\omega^2}{4}S_b + \frac1{r_0} + \ln(2j_0-1)\Big] + j_0\bar D ,
```

with ℓ = 1 + ln j₀, T₁ = 2 + ln(2j₀ − 1), S_a = Σ_{j≥1} 1/((j + 1)(j − ½)) = (2/3)(1 + 2 ln 2) and
S_b = Σ_{j≥1} 1/((j + 1)(j² − ¼)) = (8/3)(1 − ln 2). D̄ is D_j with 1/|α_ν + j| ≤ 2/(νω), and P_μ ≤ P_sup for μ = ν + 2.
It follows from these inequalities:

- c_j ≤ ½ + νω/(4(j + 1)), and |2(j − i) + 1 + iλω| ≤ 2(j − i) + 1 + (ν + 2)ω;
- H_j ≤ 1 + ln j₀ on the head, r_{j−1}r_j ≥ j² − ¼ and r_j ≥ j + ½ (B1);
- Σ_{j=1}^{N} 1/(j − ½) ≤ 2 + ln(2N − 1), Σ_{j=1}^{N} 1/(j + ½) ≤ ln(2N + 1) (integral comparison) and
  Σ_{j≥1} 1/(j² − ¼) = 2 (telescoping);
- S_a and S_b by partial fractions, with ψ(2) − ψ(½) = 1 + 2 ln 2 and ψ(3/2) = 2 − γ − 2 ln 2 (DLMF §5.4).

Every piece of G is nonnegative and of the form ν^a L₁L₂, with a ≤ 2 and L₁, L₂ logarithms of ν, or a factor that falls
with ν. So d ln(e^{−0.736ν} G)/dν ≤ −0.736 + 4/ν < 0 for ν ≥ 7, and sup_{ν>ν₁} e^{−0.736ν} G = e^{−0.736(ν₁+2)} G(ν₁ +
2). (*proved*; `--lemmas` checks S_a, S_b, the telescoping sum and the two inequalities numerically, and samples the
decrease.)

### 11.3 The certified constants

`python3 route3_head.py --certify` (about 10 min, one process at nice 10). For odd ν = 3 to 99, H_μ(ν) is the sum of the
upper ends of the exact recursion's balls at 512 bits. The relative-radius guard of §10.3 never asked for more. Beyond
ν = 99, the closed form at ν = 101 is used:

| ν | H, μ = ν − 2 | H, μ = ν | H, μ = ν + 2 |
|---|---|---|---|
| 3 | 0.10019 | 0.53510 | 30.088 |
| 5 | 0.065829 | 0.43644 | 7.1813 |
| 11 | 0.045827 | 0.41776 | 10.691 |
| 21 | 0.039216 | 0.41117 | 12.762 |
| 41 | 0.035921 | 0.40770 | 14.104 |
| 99 | 0.033976 | 0.40557 | 15.025 |

| perturbation | sup e^{−0.736ν} H, ν ≤ 99 (at ν) | e^{−0.736ν} G at ν = 101 | Λ^head | sup e^{−0.736ν}(H + C_μ ν/(j₀ − 1)) (at ν) |
|---|---|---|---|---|
| ν − 2 | 0.011013 (3) | 1.54×10⁻²⁶ | **0.011013** | **1.0534** (3) |
| ν | 0.058818 (3) | 3.07×10⁻²⁶ | **0.058818** | **2.1427** (3) |
| ν + 2 | 3.3073 (3) | 2.52×10⁻²¹ | **3.3073** | **1.7464×10⁵** (3) |

The last column uses §10's Σ_{j≥j₀} |ΔR_j/K_ν| ≤ C_μ|p| ν/(j₀ − 1), with the J₀ = 10 constants. Beyond ν = 99 it uses
the same closed form, and it is at most 1.6×10⁻²⁶, 3.1×10⁻²⁶ and 2.6×10⁻²¹ there.

### 11.4 The checks

- **B7 against the exact recursion** (`--check`, 256 bits, about 2 min). At every head term of odd ν = 3 to 21 and each
  perturbation there is no violation. The worst ratios actual/bound are 0.02352 (μ = ν − 2), 0.02388 (ν) and 8.35×10⁻⁶
  (ν + 2).
- **The closed form above the per-term sum.** Σ_{j<j₀} B₇ ≤ G at every odd ν = 3 to 201. The worst ratios are 0.028,
  0.032 and 0.037, so G is loose. That is harmless where it is used, beyond ν = 99.
- **Planted violation.** `--check --mutate=plant` adds three times the bound at five head j per run. It is caught in all
  30 runs, five violations each, exit 1.
- **Control of the closed form.** `--check --mutate=gsmall` divides G by 100, and the second check then fails at 291
  points (ratios 2.79 to 3.70), exit 1.

### 11.5 What is not covered

The same limits as §10.5 items 2 to 4 apply:

- The untuned label ν + 2, whose P is in the third constant.
- Orders beyond one A² step.
- The physical ω only.

Under (H1), B7's convolution and de-mixing parts hold with |p| replaced by X̄_μ, but its ψ term (μ = ν) does not. That
term uses ψ(α_ν + j + 1) − ψ(α_ν + j) = 1/(α_ν + j), which holds only when the input's ratio X_j/T^ν_j is constant
(the review, §7). The head needs no cancellation, so (H2) is not used, but the head for tuned inputs is not certified
either. §10.12.5 bounds it: by the lemmas as they stand, which fail the unit of (H2′), and with three exact
coefficients per input, which pass.

### 11.6 Reproduce

From `solver/proof/` with venv-314 (python-flint 0.9.0, FLINT 3.6.0). The logs are in folder I1015-mac of the raw-data
repository (commit f30c95b0; `git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw`).

```
python3 route3_head.py --scope                     # 11.1 (~3 min)
python3 route3_head.py --lemmas                    # 11.2's closed forms and inequalities; PASS
python3 route3_head.py --check                     # 11.4 (~2 min); PASS, exit 0
python3 route3_head.py --check --mutate=plant      # planted violation: FAIL, exit 1
python3 route3_head.py --check --mutate=gsmall     # G / 100: FAIL, exit 1
python3 route3_head.py --certify                   # 11.3 (~10 min): Lambda_head and the whole sum's constants
```

**Reproduced on aarch64 (#1030).** All the commands of §10 and §11 ran on rpi5 (python-flint 0.9.0, FLINT 3.6.0):
14 of 14 exits as listed, the five controls failing. `route3_bound.py --constants` printed 28.4491, 56.8735 and
4.76610×10⁶ (with `--J0=100`, 1.59898, 3.17310 and 3.62864×10⁵), rounded to nearest by the code of then, and the six
`route3_head.py` logs are byte-identical to the Mac's in raw I1015-mac (raw I1030-rpi5, cc9c41c5). §10's own Mac logs
were not stored. Instead its eight commands ran again on x86 (winb, Windows 11, the same library versions, #1039),
and every printed line equals rpi5's, timings aside, with the same exits.

**Outward rounding (#1062's review, finding 1).** Both scripts printed certified upper bounds with arb's
round-to-nearest `.str()`, so 0.011012 fell below the Λ^head_{ν−2} it bounds (0.01101243), and `route3_head.py` used the
tail constants 28.449 and 4.7661×10⁶, below their certified upper ends. Every printed bound is now its upper end rounded
up (`outward.py`, with a self-test and the control `--mutate=nearest`, which must fail), and `C_TAIL` holds the printed
28.4492, 56.8735 and 4.76611×10⁶. The constants of §10.2 and §11.3 are those of the rerun (raw I1062-mac, folder
`outward/`, dfdfc984). No conclusion changes.
