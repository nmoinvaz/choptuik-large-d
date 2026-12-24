# Review of the all-harmonics certificate at D = ∞ (#361)

Draft. Under review: [A_all.md](A_all.md) and `solver/inner_conv/nk_cert.py` at commit 0948bba4.

## Verdict

Pending: the probes and the reruns are not finished.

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
