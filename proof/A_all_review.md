# Review of the all-harmonics certificate at D = ∞ (#361)

Draft. Under review: [A_all.md](A_all.md) and `solver/inner_conv/nk_cert.py` at commit 0948bba4.

## Verdict

Pending: the probes and the reruns are not finished.

## Findings

Numbered so they can be picked. None changes a number of A_all.md, as far as the runs below show.

1. **`apply_A`, `apply_B` and `im` leave some balls unmultiplied** (`nk_cert.py` lines 89, 90, 169). The guard is
   `x != 0`. In python-flint a ball that holds 0 without being exactly 0 is neither `== 0` nor `!= 0`, so it is passed
   through as it is. `apply_B` then also misses the factor 1/ρ, about 25. The result is not an enclosure. The probe
   counted such balls in the runs it repeated (see "Probes"): there were none, so the flaw is latent.

   ```diff
   -... if x != 0 else x ...
   +... if not x == 0 else x ...
   ```

2. **R can be the residual of the previous center.** If the refinement loop runs out of `--its` without reaching the goal
   or stalling, the last step updates Y and ω after `r`, `big` and the fields were computed. R and the fields then belong
   to the old center, and ω in the matrices and in Δ to the new one. No run of section 5 gets there.

   ```diff
   -        if size < float(kw.get("goal", 1e-26)) or it > 6 and size > last / 1.5: break
   +        if size < float(kw.get("goal", 1e-26)) or it > 6 and size > last / 1.5 or it == int(kw.get("its", 60)) - 1: break
   ```

3. **Some float64 sums are not rounded outward**: the column sums in `Zc`, `high`, `beyond`, `left` and `Z + C r`. Their
   relative error is below 10⁻¹¹. The closest any run comes to a limit is Z + C r = 0.81 against 1, so no conclusion is
   near it. The statement "upper bound" holds by margin, not by construction. A factor 1 + 10⁻⁹ on `Z_` and `C2` would
   close it.

4. **A NaN can be dropped from Z.** `max` of Python keeps the first argument against a later NaN: `max(0.5, nan)` is 0.5.
   A NaN in `z2`, `high`, `wide` or `zw` would not stop a run from closing. None of the runs printed one.

   ```diff
   -    Z_ = max(z1.max(), z2.max(), high, wide, zw) * (1 + 1e-12)
   +    Z_ = np.max([z1.max(), z2.max(), high, wide, zw]) * (1 + 1e-12)
   ```

5. **Rows 2 and 3 of section 5 cannot be run as written.** `CENTER.json` is not in the repository and no listed command
   makes it.
6. **Lemma 1 lacks a step**: Y has a θ derivative. See "Proposed text".
7. **Lemma 2's third hypothesis is too weak as stated.** See "Proposed text". The bound computed satisfies the stronger one.
8. **The displayed formula for F′(x₀)e omits the phase component.** The code has it.

## The lemmas, re-derived before the code was opened

| item | verdict |
|---|---|
| section 1, the divergence form and the coefficients of Y and Z | right |
| section 2, the algebra, the bounds on A, B and ∫, F maps X to X | right |
| Lemma 1 | right but not proved as written |
| Lemma 2 | right but not proved as written |
| F′(x₀)e = e − Ke and ‖I_e‖ | right for the Y component |
| near columns | right |
| high powers | right |
| high harmonics | right |
| column of ω | right |
| second derivative majorant | right |

The two gaps have short proofs, given under "Proposed text".

## The code against the lemmas

Read line by line at 0948bba4. "Upper bound" means the computed number is at least the quantity, up to the rounding in the
last column.

| function or bound | verdict | rounding and margin |
|---|---|---|
| `up`, `Fld.norm` | upper bound | `up` adds 10⁻¹⁵ relative. `norm` adds the leftover `e` in float64 |
| `Fld.cut`, `tail` | upper bound: what is dropped goes into `e` | ball sum, then `up` |
| `Fld.__mul__` | upper bound: e₁‖t‖ + e₂‖s‖, with ‖·‖ including `e`. The assert rules out wrapping | (1+10⁻¹²) |
| `integral`, `scale` | upper bound, `e`·ρ and `e`·\|a\| | (1+10⁻¹²) |
| `exponential` | right: Taylor polynomial of degree 19, remainder nᵈ/d!·eⁿ with d = 20, then five squarings with cuts | factor 1.01 on the remainder |
| `apply_A`, `apply_B`, `im` | **not an enclosure** for a ball that holds 0 and is not exactly 0 (finding 1) | |
| `floats` | upper bound of the distance to the float64 values | ball sum, then `up` |
| `fields` | the four fields of section 2; powers of Z above N − 1 are inside `W.e`/ρ | |
| start, float Jacobian, X′ | not used by any bound except through X′ and the center, which may be anything | |
| symmetrization of X′ and Y | exact in float64 and in balls; phase set to 0 exactly | |
| refinement loop | R can belong to the previous center if `--its` runs out (finding 2) | |
| R | upper bound: block through the column sums of \|X′\|, the rest as it is, `AG.e`·‖X′‖ | factor 1.001; column sums (1+10⁻¹⁰) |
| `toep`, `k`, `T`, `V` | the matrices hold exactly the paths with middle harmonics up to L_m and powers to N₁+1 | g4 = 4(n+4)·2⁻⁵³·1.01 on \|A\|\|B\|, weighted by \|X′\| |
| `H`, `Zc` of the block and next to it | right: order of unknowns matches X′, sign right in and out of the block | plain float64 sums (finding 3) |
| `spread`, `far`, `farj`, `first`, `onec`, `tY`, `home` | upper bounds of the tails, strictly beyond s, infinite for s < 0 | (1+10⁻⁹) + 10⁻³⁰ |
| `cut`, `back` | the two items of "Near columns" | margin of Z |
| `err` | the fields' `e` and float64 distance, first order | factor 1.01 covers the second order |
| `high`, `beyond`, `wide` | the two formulas of section 3 | plain float64 (finding 3) |
| column of ω, `zw` | right | 10⁻¹³‖X′‖ and g4 |
| `Z_` | Python `max`, which drops a NaN that is not first (finding 4) | (1+10⁻¹²) |
| `C2`, `left`, `Dl` | the majorant of section 3; the enclosure of Δ = 2π/ω over the ball | factor 1.0001; `Dl` in balls |

## Proposed text

**Lemma 1, a sentence before "Comparing coefficients".**

> Y has its θ derivatives. Y = A(c B(cY)), and A after B gains a factor of at most 1/max(2j+1, |μ|ω) in the coefficient
> (j, μ). The weights (1+|μ|)^k are submultiplicative and commute with B and ∫. So if Y has finite norm with the weight
> (1+|μ|)^k, so do c and cY, and then Y has finite norm with the weight (1+|μ|)^{k+1}. Hence Y is smooth in θ, and both
> equations hold term by term.

**Lemma 2.** The third hypothesis is used on the diagonal, and the contraction needs two different vectors. In a norm that
is a sum of moduli, the diagonal bound C gives only 2C for the bilinear form. Replace it by

> - |X′F″(x)(h, k)| ≤ C|h||k| for all h, k and all |x − x₀| ≤ r.

The bound of section 3 satisfies this: the largest of the three second partial derivatives of the majorant bounds the
bilinear form.

**Section 3, the derivative.** Add: "and the last component of F′(x₀)e is e_{0,1} + e_{0,−1}".

**Section 3, high harmonics.** Write "2(p+1)/(|2p+1+ia||2p+2+ia|) ≤ (t+1)/(t²+a²), with t = 2p+1 and p the power at which
B acts". The letter j already names the column's power. Add "and s ≤ M₂+1−M".

## Reruns

The logs are summarized in `solver/inner_conv/data/nk_review_runs.csv` (`nk_probe.py --collect`). The third choice is
ρ = 39/1024, J = 56, M = 29, M₂ = 95, from a start with 21 harmonics and 46 powers. Its center was saved and used for
the controls and for rows 2 and 3, in place of the `CENTER.json` that is not in the repository. 6 threads.

| run | exit | R | Z | C | r | Δ |
|---|---|---|---|---|---|---|
| third, ρ 39/1024 | 0 | 1.53×10⁻¹² | 0.5792 | 3.34×10⁷ | 7.29×10⁻¹² | 1.64389374513 ± 7.8×10⁻¹² |
| row 1, ρ 37/1024 | 0 | 7.94×10⁻¹² | 0.3800 | 6.55×10⁷ | 2.56×10⁻¹¹ | 1.6438937451 ± 3.6×10⁻¹¹ |
| row 2, ρ 41/1024 | 0 | 1.11×10⁻¹¹ | 0.6580 | 1.86×10⁷ | 6.46×10⁻¹¹ | 1.6438937451 ± 5.3×10⁻¹¹ |
| row 3, ρ 46/1024 | 0 | 1.02×10⁻⁹ | 0.7390 | 8.76×10⁶ | 7.84×10⁻⁹ | 1.64389375 ± 8.3×10⁻⁹ |
| `--mutate=square` | 1 | 1.87 | 45909 | ∞ | 3.7×10³ | none |
| `--mutate=shift` | 1 | 1.46×10⁻³ | 0.5792 | 3.38×10⁷ | 6.95×10⁻³ | 1.64 ± 6.9×10⁻³ |
| `--mutate=inverse` | 1 | 5.68×10⁻¹² | 1.1887 | 7.02×10⁷ | 1.14×10⁻⁸ | 1.64389375 ± 9.8×10⁻⁹ |

± is the radius of the ball in which the zero is the only one. The four enclosures, the three printed in A_all.md and the
stored value overlap pairwise (exit 0; `--mutate=apart` exits 1). Row 1 reproduces the printed R and Z. Rows 2 and 3
reproduce Z and C, and give a slightly smaller R and r than printed, from the different center.
