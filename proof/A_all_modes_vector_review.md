# A_all_modes_vector_review: independent review of the vector-mode rule at D = ∞, the tensor wording and the slope (#1335)

Review of [A_all_modes_vector.md](A_all_modes_vector.md) section 3 (part A), of the tensor Proposition and the paragraph
after it in `paper/math/main.tex` on `merge/mathpaper` (part B), and of the slope Proposition (part C). The reviewer
derived the equations first and read the note's section 1 afterwards. Status words as in [AGENTS.md](../AGENTS.md).

## Verdicts

| part | claim | verdict |
|---|---|---|
| A | At D = ∞ every vector mode of finite norm has Re λ ≤ 1 − l, and 1 − l occurs (first solution, l ≥ 2) | **stands**, *proved* modulo Theorem 4 and the class step; needs three sentences (A.5) |
| B | Tensor Proposition: Re λ ≤ −ℓ, and λ = −ℓ occurs | **stands**, needs four edits (B.1 to B.4) |
| C | a₁ ∈ [2.5432, 3.5217] | **stands** as a statement about D → ∞; needs three edits (C.1 to C.3) |

## A. Vector modes at D = ∞

### A.1 The equation (*checked symbolically* and by brute force)

1. With h_ai = r f_a V_i, V a divergence-free vector harmonic (k_V² = l(l + n − 1) − 1), the first-order Ricci tensor in
   the (a, i) block is

   ```math
   \delta R_{ai} = \frac{V_i}{2 r^n}\big(J_a + m\,r^n A_a\big), \quad A_a = f_a/r,\ J_a = D^b\big(r^{n+2}(D_aA_b - D_bA_a)\big)\text{ up to sign},\ m = (l-1)(l+n).
   ```

   `vector_review_ricci.py` builds δR from Christoffel symbols and partial derivatives only, on
   Schwarzschild–Tangherlini (n = 2, 3, l = 2), and compares the ratio of the two sides at three random points and both
   a. The ratio is 1 to 12 digits. The ij block is ∇_(iV_j) times one function, D_a(r^(n−1) f^a), the same for all
   components.
2. Tangherlini is a vacuum solution, so the check sees the equation with the field off. On the scalar-field background
   the right side R_ai = κ∂_aφ∂_iφ does not vary (∂_iφ = 0 and δφ = 0 in the vector sector), and the extra terms in
   δR_ai are proportional to R^θ_θ F_a, which is zero by the sphere equation. That step is by hand, as in the note's
   section 1.
3. The test field is M[Ω] = 0 with the weight r^(−n) and the potential m/r². This agrees with the note and with Kodama
   and Ishibashi.

### A.2 The limit e = 1/n → 0 and the pair

In the variables of the note (u = e x², T = u∂_u, e = 0: E = Y²/2, c_u = cE/2), with s = λ + l and A_s = s + ω∂_θ + 2T,

```math
A_s\chi = cQ, \qquad A_{s+1}Q = cE\chi + 2c\chi_u \ (\text{vector}), \qquad A_{s+1}Q = 2c\chi_u \ (\text{tensor}).
```

The only difference is the term cEχ = 2c_uχ. I got the same coefficient K = 1 + e₁ − l²ee₁ at order e⁰ as the note
(K = 1 at e = 0). The limit is an order-by-order statement in e of a regular expansion. The note writes it as *checked
symbolically*, and I accept that.

### A.3 The map and its kernel

Write the vector equation as A_{s+1}Q = 2(cχ)_u (since 2c_uχ + 2cχ_u = 2(cχ)_u, and cE = 2c_u).

**Forward.** If (χ, Q) solves the tensor pair at s, then (χ′, Q′) = (Q, 2χ_u) solves the vector pair at s + 1:
A_{s+1}χ′ = A_{s+1}Q = 2cχ_u = cQ′, and A_{s+2}Q′ = 2∂_u(A_sχ) = 2(cQ)_u = 2(cχ′)_u, using ∂_uA_s = A_{s+2}∂_u.
This is the note's Proposition and it is correct.

**Kernel.** (χ, Q) ↦ (Q, 2χ_u) vanishes iff Q = 0 and χ_u = 0. Then A_sχ = 0 with χ_u = 0 makes χ a
harmonic e^{iμθ} with s = −iμω, so λ = −l − iμω. The tensor mode χ = 1 (μ = 0) is the exact r^ℓ mode. The map loses
exactly these, so no vector mode is *added* by it and the tensor kernel is the only loss.

**One-to-one.** On u-series with the same disc of convergence the map is injective off the kernel, and it does not
change the disc: Q is the same series, χ_u has the same radius.

**Converse (the note's gap (c)).** Given a vector pair (χ_v, Q_v) at s_v, set Q_t = χ_v, and χ_t the u-primitive of
Q_v/2 with χ_t(0) = a constant to be fixed. Then the tensor pair is satisfied iff two conditions hold:

1. A_{s_v − 1}χ_t = cQ_t: the derivative of this equation is the vector relation, so it holds up to a constant of
   integration, which is the value at u = 0. At u = 0 the equation reads (s_v − 1 + iμω)χ_t(0)_μ = c(0)Q_t(0)_μ.
2. This determines the constant unless s_v − 1 + iμω = 0.

So the defect is removable unless λ_v = 1 − l − iμω for some harmonic μ. Those exceptional vector rates lie **on** the
line Re λ = 1 − l, so they do not break the bound Re λ ≤ 1 − l. The harmonics that actually occur are constrained by the
parity class (even or odd in μ), and both classes have an exceptional rate at μ ≠ 0 where the tensor image is a copy
shifted by 2iω.

### A.4 The chain and every exception

```
vector mode, Re λ_v > 1 − l            (finite norm, class step A.5-1)
  └─ A.3 converse ────────────────► tensor mode, Re λ_t = Re λ_v − 1 > −l
        (no exception: exceptional λ_v have Re = 1 − l)
      └─ ψ = r^ℓ χ: the test field χ has the rate s = λ_t + l, Re s > 0
          └─ shift theorem (A_all_modes_shift.md): spherical mode, Re λ_sph = Re s + 2 > 2
              (exceptions: λ_sph ≡ 1, 1 + iω, 2 + iω mod 2iω; none has Re > 2)
              └─ Theorem 4: the spherical modes with Re λ > −0.1 are at 0, 1, 2 only → contradiction
```

Exceptions, with their place on the chain:

| exception | where | why it does not matter for Re λ_v > 1 − l |
|---|---|---|
| kernel of the map (χ const, Q = 0) | A.3 | Re λ_t = −l, not > −l |
| exceptional vector rates λ_v = 1 − l − iμω | A.3 converse | Re = 1 − l, not > 1 − l |
| rates 1 and 1 + iω, 2 + iω of the shift theorem | shift theorem | Re ≤ 2, and Re λ_sph > 2 is required |
| the copy by 2iω | both | same real part, so the bound is the same |

So the chain needs Theorem 4 only at Re λ_sph > 2. The bound is the same for the copies by 2iω.

### A.5 Sentences to add

1. **Class.** The map sends a finite-norm mode to one whose series has the same radius in u, but the finite norm of the
   paper is ℓ¹ in μ with weights ρ^j, and ∂_u and ω∂_θ do not preserve it at the same ρ. Add: *the recursion for the
   coefficients divides by (s + 2j + iμω), so a derivative costs lower orders only and the image has finite norm at a
   smaller ρ′ < ρ; Theorem 4 holds at every ρ′ for the same modes.* (The note's phrase "on a smaller disc" is the
   shift note's G1; review2 G9 lists the same step as not shown. It is not shown in either note.)
2. **Exceptions.** Add the table of A.4, or its two lines: the kernel and the exceptional vector rates sit on
   Re λ = −l and Re λ = 1 − l, and the shift theorem's exceptions 1, 1 + iω, 2 + iω have Re ≤ 2.
3. **"1 − l occurs."** The odd class holds the image of the tensor mode made of the background field (s = 0, so λ_sph =
   2, odd harmonics), and the even class holds its iω copy (in the CSV: −1 ± iω at l = 2, −2 ± iω at l = 3, −3 ± iω at l
   = 4 for the even class; −1, −2, −3 for the odd class). The rate is exactly 1 − l in the odd class. This is *numerical
   evidence* for every l in the table and *proved* for the image of the tensor mode by the map of A.3.

### A.6 Program of my own (*numerical evidence*, float64 only)

`solver/inner_conv/vector_review_rates.py` shares no code with `conv.py`, `mode_tensor.py` or `mode_vector.py`. It reads
the stored first-solution state as data, rebuilds Y, E, c and Z from y alone, and checks the background equation
u(2T + 2 + ω∂_θ)Z = 2T(cY) order by order on |μ| ≤ 9 (residual 2.6e-7, threshold 1e-5: the state's own harmonic cut M =
17 leaks inward). It builds the truncated pair matrix, series in u/ρ to order J = 36 and harmonics |μ| ≤ 13 of one
parity, and compares the rightmost stable eigenvalue of each class with the CSV at l = 2, 3, 4.

Input state `first_inf.npz`, sha256 prefix 91793fc3a89ad0e3. Threshold 1e-4 on |diff|, with Im reduced mod 2ω.

| l | class | my rate | CSV | \|diff\| |
|---|---|---|---|---|
| 2 | even | −1.000000001 + 3.822135897i | −1 + 3.822135905i | 8.5e-9 |
| 2 | odd | −1.000000000 | −1 | 2.5e-10 |
| 3 | even | −2.000000001 + 3.822135897i | −2 + 3.822135905i | 8.5e-9 |
| 3 | odd | −2.000000000 | −2 | 2.5e-10 |
| 4 | even | −3.000000001 + 3.822135897i | −3 + 3.822135905i | 8.5e-9 |
| 4 | odd | −3.000000000 | −3 | 2.5e-10 |

It also checks the map: of 15 stable tensor eigenvalues with Re s ≥ −2.5 per class, each has a vector partner at s + 1
except the kernel s = −iμω (3 in the even class, at 0 and ±2ω; 2 in the odd class, at ±ω).

| run | command | exit |
|---|---|---|
| plain | `vector_review_rates.py first_inf.npz --J=36 --Mh=13` | 0 (ALL OK) |
| `--mutate=noE` (drop cEχ) | same | 1 |
| `--mutate=shift` (A_s on the second equation) | same | 1 |
| `--mutate=sign` (flip χ_u) | same | 1 |
| `--mutate=scale` (read the state without its ρ^j) | same | 1 |

`vector_review_ricci.py` (A.1): plain exit 0; `--mutate=sign`, `alpha`, `mass`, `eig` each exit 1.
Logs: `out-vecreview/r1/`. The program takes the pair of A.2 from my derivation and from the note alike, so the
comparison checks the series code, the class bookkeeping and the map, not the pair at e = 0.

### A.7 What is not covered

Scalar-type perturbations, l = 1 (J = 0 is not proved for this background, the note's (d)), finite D, and l ~ n (another
operator). The statement is for the limit equation at D = ∞ with fixed l. The exhaustion of the modes by series (note's
(b)) is the same caveat as for the tensor case.

## B. Tensor Proposition in the paper

The Proposition: "Let D = ∞ and ℓ ≥ 2. Every tensor mode of finite norm on the solution of Theorem branch has Re λ ≤ −ℓ,
and λ = −ℓ occurs." What is proved is the chain of A.4 with the tensor pair in the first line: the rate s = λ_t + ℓ of
the test field χ, spherical rate s + 2, Theorem 4 (this is R054: tensor rate = spherical rate − (2 + ℓ)). Its conclusion
is the paper's. Four edits:

1. **Which function has finite norm.** The tensor perturbation is h_ij = r²ψT_ij with ψ = r^ℓχ, and the rate λ of the
   tensor mode (that of ψ) is s − ℓ, with s the rate of χ. The finite norm is that of χ (a series in u). ψ has u^{ℓ/2},
   not a series in u, for odd ℓ. Write "χ of finite norm" and define the rate of ψ.
2. **"λ = −ℓ occurs"** is χ = 1, Q = 0, ψ = r^ℓ, a polynomial tensor mode, smooth at the center (the kernel of A.3). It
   is of finite norm in χ, not in ψ for odd ℓ.
3. **Class step.** The image of a finite-norm test mode must again lie in the class of Theorem 4. The shift note gives
   only "analytic on a smaller disc" (G1, and review2 G9); the Limits section covers modes analytic at the center. Add
   sentence A.5-1, or state the class as "analytic at the center" in both places.
4. **Abstract:** "all of them decay" is too strong. Proved: tensor type, ℓ ≥ 2, D = ∞, finite norm, Re λ ≤ −ℓ. D = ∞
   means the limit equation, not a limit of modes at finite D, and ℓ is fixed as n → ∞ (ℓ ~ n is another operator).

The checks table lists Theorem 4 with second program "none", and the tensor and slope rows rest on it.

## C. The slope

Theorem 1 of [FRONT_SLOPE.md](FRONT_SLOPE.md): a₁ = −ψ†R₀/ψ†b under (T1) a branch X_e with ‖X_e − X₀‖ ≤ C₁e and
(T2) λ = 2 simple. Both are certified for the first solution. It gives λ(e) = 2 + a₁e + O(e²) for e ≤ e₁, with e₁ not
evaluated. The certificate: if the D = ∞ zero lies within 2.2e-15 of the center `inf130.json`, then a₁ ∈ [2.5432,
3.5217]. The enclosure is a rigorous bound (half-width 0.489), not a fit spread.

**Rerun (2027-01-01 05:28 to 05:37 UTC, one process, nice 10; python-flint in venv-1326k).** Center sha256 prefix
b8c874d4107d8b16 verified.

| J, M | mutation | a₁ | half-width | fit 3.032452167583 in enclosure | exit |
|---|---|---|---|---|---|
| 56, 41 | none | 3.032452167583 | 0.4892 | yes, \|diff\| 2.3e-13 | 0 |
| 48, 41 | g | 0.0758 | 0.5217 | no | 1 |
| 48, 41 | gauge | 2.2276 | 0.3591 | no | 1 |

Edits:

1. The statement holds as D → ∞. e₁ is not evaluated and the O(1/n²) constant has no bound. Do not write "for all D ≥
   x".
2. The paper's mode (finite norm at ρ) is the unique zero within δ of 2 in 𝒜(r′), and λ(D) → 2, so it is the zero of
   Theorem 1. Write that sentence.
3. Status: the paper tags the Proposition [certified]. It has one implementation and one review. The mutation r1 (drop
   2G_u, effect −0.076) is *not* caught by the enclosure (exit 0), only by the float64 check. An independent float64
   discretization exists (`solver/newmath/review/front_slope/indep_a1.py`), so the wording "certified, one
   implementation, one review, float64 cross-check" is exact. The finite-D table ((λ − 2)/e → 3.0325 − 34.4e) is
   *numerical evidence* only.

## Proposed sentence for the paper

Let D = ∞ and ℓ ≥ 2. Every vector mode of finite norm on the first solution has Re λ ≤ 1 − ℓ, and λ = 1 − ℓ occurs.
(Status: proved modulo Theorem 4 and the class step, as for the tensor Proposition. Not covered: scalar type, ℓ = 1,
finite D.)
