# Review of "the convergent series and the selection rule at fixed M" (A_stokes_link.md, #364)

An independent, adversarial review of [A_stokes_link.md](A_stokes_link.md), `solver/inner_conv/stokes_link.py` and
`solver/inner_conv/data/stokes_link.csv`, at commit 8abe8d769. Written by Claude (Anthropic) at Nathan Moinvaziri's
request. The reviewer had not seen the work before and assumed it was wrong. Nothing here says a result is new.

**Verdict.** The claim stands: for the M-harmonic system at D = ∞ the center series converges exactly when y⁺ ≡ y⁻,
*proved* by hand, *conditional* on Braaksma's theorem. I found no error in Theorems 1 and 2, Lemma C or Proposition 3,
and checked every inequality of Lemma C. Three things change.

1. **The paper closes H1.** Its Definition 2 and Theorem 1 (page images, Ann. Inst. Fourier 42, pp. 517–525) take the
   singular directions from the eigenvalues of the leading matrices, not their differences, and ask nothing of their
   multiplicity. So arg u = 0 is the only singular direction, and the repeated ½ and the zero eigenvalues are allowed
   (§1).
2. **One implication is missing.** "Every S_ν = 0" in Theorem A(M) is proved in the reading y⁺ ≡ y⁻. The multipliers of
   C_selection.md B4(M) are coefficients of the first exponential; the converse needs Levinson's theorem (§4).
3. **Criterion C3 is no test of the link.** At M = 1 and 3 it passes for a made-up smooth function in place of the jump
   (K6). The link is tested by a new absolute check: the integrated jump equals 2πi e^(−1/(2u)) Σ a (2u)^(−γ+m) with no
   fitted constant, to 6×10⁻⁴ at u = 0.04 (§6).

The program reruns: M = 1 and its three mutations give exit 0, 1, 1, 1; the CSV rows equal the stored ones.

| # | finding | where | cost |
|---|---|---|---|
| 1 | §1.4 and Verdict 6, 7 say the paper was not read; it now was | §1.3, 1.4 | text |
| 2 | S_ν = 0 as coefficients (D3) ⇒ y⁺ ≡ y⁻ (D1) needs Levinson; Corollary 4(c) and Theorem A(M) use it | §1.2, 4.1 | one paragraph |
| 3 | Verdict 5 ("link to 10⁻²") and §5 "What C3 tests" overstate: C3 cannot fail at first order | §5 | replace by K5 |
| 4 | the Gevrey-1 bounds of H1 follow from the definition of 1-summability, not from Braaksma's text | §1.4 | one sentence |
| 5 | cosmetic: Lemma C wants u₁ ≤ 1/(16K) and K defined first; in (P, V, C) the fast rows couple to C only, not P | §3.2, 1.3 | text |
| 6 | §5 counts 6 or 10 complex equations for 2 or 4 unknowns κ: the points span only 2 or 4 real directions | §5 | text |
| 7 | C2 at M = 3 sees the exponents of the weak modes (10⁻⁷ of the largest) only to about 10⁻³ to 10⁻² | §5 | one sentence |
| 8 | Corollary 4 is for real F, ω (y⁻ is the reflection of y⁺) | §4.1 | one sentence |

## 1. H1 (right; badly explained)

**Linearization, derived from C_selection.md §4.1** in u = ξ² (y = ξY, σ = ξ²Σ, c = C), not from the note's (P, V, C)
form. With s_μ = iμω, G = [CΣ] − (1 + s)Y, Ê = [YY]/2, and at the formal start G = 0:
```math
u^2Y' = \tfrac u2 G,\qquad u^2\Sigma' = \tfrac12\big([CG] + u(-(2+s)\Sigma + [[C\hat E]Y])\big),\qquad u^2C' = \tfrac{u^2}2[C\hat E].
```
With Y₀ = 2F, Σ₀ = (1 + s)Y₀, C₀ = 1:
```math
A_0(\delta Y,\delta\Sigma,\delta C) = \big(0,\ \tfrac12(\delta\Sigma_\mu + [\delta C\,\Sigma_0]_\mu - (1+s_\mu)\delta Y_\mu),\ 0\big).
```

- **Eigenvalues.** Only the Σ rows are nonzero, with ½ on δΣ: characteristic polynomial λ^(2M+3)(λ − ½)^(M+1). The rank
  is M + 1, the kernel has dimension 2M + 3, so A₀ is diagonalizable. The fast block has the scalar leading part ½ I.
- **Slow rows.** The Y rows of H are uG/2 and the C rows u²[CÊ]/2: every entry of ∂_Z H in them is O(u). After the
  constant change f = δΣ + [δCΣ₀] − (1 + s)δY the slow block is regular singular (level 0) and the only slope is 1.
- **Numerically** (`stokes_link_check.py` K2, M = 1, at the zero): eigenvalues 0 five times (|λ| ≤ 4×10⁻⁶²) and ½ twice;
  rank A₀ = 2, rank (A₀ − ½) = 5; the Y and C rows of ∂_Z H at u = 10⁻⁸, divided by u: 3.98.

**The paper** (Braaksma, Ann. Inst. Fourier 42 (3) (1992) 517–540; numdam scan, read from the page images):

| sentence | page |
|---|---|
| "x^(ν+1) dy/dx = F(x, y) … F is an analytic function in a neighborhood of (0, a)", formal solution with c₀ = a | 517 |
| "Q(x) = ⊕ x^(−k_h) A_h … if 1 ≤ h ≤ r then A_h is invertible" (normal form of the linear part) | 523 |
| "ξ is a singular value of level k_j … if k_j ξ^(k_j) is an eigenvalue of A_j" (Definition 2) | 525 |
| Theorem 1 (i): "k_(r+1) = 0 < k_r < … < k_1 … A_h are (n_h × n_h)-matrices" | 525 |
| Corollary: "multisums exist on all sectors which do not contain any pair of Stokes directions" | 525 |

Reading. Level k = 1, invertible block ½ I of size M + 1 with any spectrum; the level-0 block A_(r+1), which holds the
zero eigenvalues, has no condition. Singular directions are directions of eigenvalues, never of differences, so arg ξ =
0 mod 2π; Stokes directions are 2πm ± π/2. The reduction of the paper's §2 is a polynomial S(x) and a shift, and the
slope 1 is an integer, so q = 1. The maximal sectors without a pair are (−π/2, 5π/2) and (−5π/2, π/2): the domains of Z⁺
and Z⁻. The sign matches (Euler, x²y′ + y = x: λ = −1, Borel transform 1/(1 + ζ), singular at ζ = λ): λ = +½ is arg 0.

B3_borel.md §7 and C_selection.md §4.1 give this conclusion in words, quote no sentence, and give another reason ("only
the formal series is summed"); the paper's reason is Definition 2 with Theorem 1 (i) (finding 1). **Cross-check:** the
late coefficients fit 2^j Γ(j + γ_k) to 10⁻³² with modes at ζ = +½ only (K4). A mode at ζ = −½ would be as large as
these and is excluded, as is any singularity with |ζ| below about 0.7. **Gevrey (finding 4).** Definition 1 (p. 521)
states asymptotics only. Gevrey-1 on closed subsectors follows from a Borel transform of exponential growth (Nevanlinna;
Balser, *Formal power series and linear systems of meromorphic ordinary differential equations*, Springer 2000, doi
10.1007/b97608: bibliographic data checked, chapter on summability not read). Add the sentence and the reference to H1.

## 2. Directions 1 and 2 (right)

Sectors: Z⁺ on −π/2 + η < arg u < 5π/2 − η (3π − 2η), Z⁻ on −5π/2 + η < arg u < π/2 − η; Gevrey order 1, so
|Z − Σ_(j<N)| ≤ C K^N N! |u|^N on closed subsectors and |·| ≤ C′e^(−1/(eK|u|)) with N = ⌊1/(K|u|)⌋.

- **Theorem 1.** f = Z⁺ − Z_c on (−π/2 + η, 3π/2 − η), opening 2π − 2η > π, is O(e^(−b/|u|)). The note's Watson lemma
  holds: the rotated sector contains a half plane Re w > R′, and ∫ log|g(iy)|/(1 + y²) dy = −∞ for |g| ≤ Ce^(−b|w|^p), p
  > 1.
- **Theorem 2.** The two sectors overlap in (−π/2 + η, π/2 − η), connected, holding the real segment, so they glue on
  (−5π/2 + η, 5π/2 − η). f(u) = Z̃(ue^(2πi)) − Z̃(u) is defined where both arguments are in range, arg u < π/2 − η, so
  on (−5π/2 + η, π/2 − η), opening 3π − 2η. **The shift is a solution of the same system:** H has only integer powers of
  u and (ue^(2πi))² = u². Both terms have Ẑ as expansion (integer powers), so f ≡ 0 by Watson. Z̃ is then single valued
  on 0 < |u| < r_η, O(1) on the whole circle (the closed subsector [−π, π] is in the domain), and the singularity is
  removable. Bounded up to the point: yes, on every closed subsector; the radius r_η depends on η (fix η = π/8).

## 3. Lemma C (right; cosmetic)

Checked, with |f|′ = Re⟨f, f′⟩/|f| (Dini derivatives where r = |x|/|f| is only Lipschitz):

- |x|′ ≤ (K/u)(|x| + |f|) and |f|′ ≥ |f|((½ − Ku)/u² − Kr/u), from u²f′ = ½f + u(R_fx x + R_ff f). Right.
- r′ ≤ K(r + 1)/u − r(½ − Ku)/u² + Kr²/u ≤ 3K/u − 3r/(8u²) for r ≤ 1, Ku ≤ ⅛; and ≤ −3r/(16u²) for r ≥ 16Ku. Right.
- The line r = 16Ku moves down as u falls while r′ < 0, so {r ≥ 16Ku} is kept and r reaches 1 (growth e^(3/(16u))). At
  r = 1, r′ < 0: r cannot return below 1 as u falls. For r ≥ 1, |x|′ ≤ (2K/u)|x|, so |x(u)| ≥ |x(u*)|(u/u*)^(2K),
  against |Δ| = O(uᴺ). Then |f|′ ≤ |f|((½ + Ku)/u² + 16K²) integrates to the stated bound. Right.
- **The slow part dominating** is the case r ≥ 1, a contradiction. **Fast coefficient zero, slow nonzero:** f ≡ 0 on an
  interval gives f ≡ 0 (analytic) and |x|′ ≥ −(K/u)|x|, so |x| ≥ c u^K, against flatness. f = 0 with x ≠ 0 is r = ∞ ≥ 1.

Finding 5: for 1/(16K) < u ≤ 1/(8K) the interval [16Ku, 1] is empty (the argument still holds: r < 1 < 16Ku or r ≥ 1);
u₁ ≤ 1/(16K) reads cleaner. Used: scalar ½ on the fast block, A₀ diagonalizable, slow rows O(u), R bounded; K2 checks
the first three at M = 1.

## 4. The meaning of S_ν (right as D1; one step missing)

A_lemmas_M.md §4.1: "J_D(ξ₁) = 0 ⇔ ψ ≡ 0 ⇔ y⁺ ≡ y⁻ ⇔ S₁ = … = S_M = 0", y⁻ = σ(y⁺(ū)) the reflection. The proof ends
"the multipliers are the coefficients of the first exponential term (Lemma B4(M)), so they all vanish. The converse
implications are trivial". Following the definitions:

- B4(M) (C_selection.md §4.1) defines S_ν as the vector c in Δ = e^(−1/(2u))u^B(c + o(1)): D3.
- J_D = 0 and ψ ≡ 0 are D1. D1 ⇒ D3 is trivial. **D3 ⇒ D1 is not trivial**: c = 0 alone does not give Δ ≡ 0.
- The note proves D1 ⇔ D2 (Proposition 3) and says D3 ⇔ D2 "needs Levinson's theorem … not used".

So the statements about S in Theorem A(M) (exactly one zero of S, the Jacobian of (Re S, Im S)) and Corollary 4(c) rest
on D3 ⇒ D1. The certified object J_D is untouched. **Repair:** write Δ = (x, f) as in §3.2, g = e^(1/(2u))f. Lemma C
gives
|x| ≤ 16Ku|f|, so u g′ = (B + E(u))g with E = O(u), integrable against du/u. By Levinson (Coddington–Levinson ch. 3 Thm 8.1,
*(unverified)*, B triangularized) every solution is u^B(c + o(1)), and solution ↦ c is a bijection. So c = 0 forces f ≡
0, then x ≡ 0. This needs Ã = A₀ + uR₁ + O(u²), true since Z⁻ = a + uZ₁ + O(u²) and Δ is flat. Then D1, D2, D3 agree.

## 5. Corollary 4 (right; two hypotheses to add)

- **(a)** x* has J_D(ξ₁; x*) = 0 in X_c; Lemma 6a(M), hypothesis H3, holds for every x of the box, so y⁺ ≡ y⁻; Theorem 2
  gives convergence. Uses H1, (H0)–(H3) and that Ẑ is invariant under σ∘conj, so the reflection y⁻ is the lateral sum
  Z⁻.
- **(b)** A point of X_c with a convergent series has y⁺ ≡ y⁻ (Theorem 1), so J_D = 0 there, and the zero of the box is
  unique: it is x*. Uses 6a at every x of the box, the gauge Y_(0,1) + Y_(0,−1) = 0 (the box coordinates are in it) and
  **real** parameters (finding 8): the certificates also run on complex boxes, where y⁻ is not Z⁻. No Jacobian is used.
- **(c)** needs §4 if S means D3.
- **C8** is a correctly labelled coincidence test: the box has half-width 3×10⁻¹² in A, the zero is 4×10⁻¹⁵ from its
  center.

## 6. The program

**Reruns, M = 1** (run logs of the review, not in the repository; 277–287 s each, 1200 bits):

| run | exit | decisive line |
|---|---|---|
| plain | 0 | all criteria pass; the 160 M = 1 rows are identical to `data/stokes_link.csv` (`diff` empty) |
| `--mutate=sign` | 1 | C2 and C3 fail (C3 misfit 0.19) |
| `--mutate=shuffle` | 1 | C3 and C3b fail (3.5) |
| `--mutate=sum` | 1 | C9 fails (3.6×10⁸²) |

**C2 can fail.** `stokes_link_check.py --gamma_eps=ε` moves every exponent by ε; K4's window change is 1.9×10⁻¹¹,
1.9×10⁻⁹, 1.9×10⁻⁷, 1.9×10⁻⁵ at ε = 10⁻¹⁰, 10⁻⁸, 10⁻⁶, 10⁻⁴ (0.19 ε). C2's limit 10⁻⁹ against its unmutated 8.5×10⁻¹³
sees about 5×10⁻⁹ in the largest modes. For the weak modes at M = 3 the sensitivity falls by their ratio: an estimate,
not run (finding 7).

**The choice of δ at M = 3 is honest.** The failure at 10⁻³ and 10⁻⁴ is in the note with its log, the forecast preceded
the rerun, and the reason is physical (|JD₁| = 9 against |y|). But C3 is no test at either δ.

- **K6** (`stokes_link_check.py --vacuity=data/stokes_link.csv --M=1|3`, exit 0): leave-one-out misfit with the stored
  JD₁ 2.7×10⁻² (M = 1, δ = 10⁻³), 1.2×10⁻³ (M = 3, δ = 10⁻⁶); with a made-up smooth function of the parameters (random
  complex linear and quadratic part, zero at the zero) 7.6×10⁻² and 6.0×10⁻⁴. `--mutate=rough` (not smooth at the zero)
  gives 0.26 and exit 1.
- Why: at M = 1 there are two real parameters and two complex unknowns κ_k, so a first-order jump is matched exactly and
  what is left is second order, O(δ) for any C² function. At M = 3 the weak modes' κ are free (κ₁, κ₂ differ by 10
  between δ = 10⁻⁶ and 10⁻⁷ in the CSV) and absorb the rest. Finding 3.

**My check, `solver/inner_conv/stokes_link_check.py`** (M = 1, 36 s, exit 0). It shares with `stokes_link.py` the
model's equations (re-derived in u from C_selection.md §4.1), python-flint, mpmath, scipy and the stored zero of the
CSV as a start and a comparison. No `conv*`, `lateral_np`, `inner_np`.

| check | what | result |
|---|---|---|
| K0 | own recursion solves u²Z′ = H(u, Z) | 1.7×10⁻⁵⁵ at u = 7×10⁻⁴ |
| K1 | own Newton for Y_(J+1,1) = 0, J up to 200, against the stored (ω, A) and log₁₀\|D_(j,1)\| | 3.0×10⁻³⁰, 7.5×10⁻³¹; 4.8×10⁻⁷ |
| K2 | linearization of §1 | as in §1 |
| K3 | radius at the zero | ratios ≤ 18.0 (j 60–120), ρ = 0.1039 |
| K4 | growth 2^j Γ(j + γ_k), γ_k = −(b_k + 1), b_k from K2 at each point (δ = 10⁻³ in A, in ω) | residual 2.4×10⁻³², window change 8×10⁻¹³; γ = −2.73126 ± 2.49539 i as in the CSV |
| K5 | Δ = Z⁺ − Z⁻ at u = 0.04, both sides integrated from the series on arg u = ±3π/4 and round the arc, against 2πi e^(−1/(2u)) Σ a_(k,m) (2u)^(−γ_k+m) | 6.5×10⁻⁴, 3.9×10⁻⁴ |
| K5b | \|Δ\| at the zero over \|Δ\| at a point off it | 9.3×10⁻⁸ (2.1×10⁻¹⁵ absolute) |

Y₁ of the fast eigenvectors is zero, so Y₁ carries u^(b+1) (the shift between b and γ). K5 has no fitted constant and
no reflection. Its limit is the m sum cut at its smallest term (about 1/(4u) terms): 1×10⁻⁴ at u = 0.0324,
6×10⁻⁴ at 0.04, 2×10⁻² at 0.0625, 0.54 at 0.09 (fails by design). It is sensitive to the exponents: ε = 10⁻¹⁰ gives
1.2×10⁻², ε = 10⁻⁸ 3.5×10⁻², above the limit 5×10⁻³ (the high corrections a_(k,m) absorb the error).
**Mutations, all exit 1:** `gamma` (γ = +b: K4 1.6, K5 1.0); `norm` (π for 2π: K5 0.50); `zero` (point 10⁻³ off: K3
radius 0.0058, K5b 1.6); `series` (Y_(5,1) × (1 + 10⁻⁶): K0 5.6×10⁻¹³). Logs as above.

## 7. Section 4.2 (five steps open; A_all.md closes none)

1. **Sums for the PDE:** open. A_all.md has no summability statement; its map acts on coefficient sums Σ|f_(j,μ)|ρ^j.
2. **The strip:** open. A_all.md Lemma 1 gives weighted norms (1 + |μ|)^k for every k: smooth in θ, not analytic in a
   strip. Recomputed: πω/2 = 4.66 (ω = 2.9698, the M = 1 zero) and 6.00 (ω∞ = 3.8221); −½ ln ratio_F = 1.43 at M = 9
   (`zeros_by_M.csv`). These are what the method needs, not a proved necessity.
3. **Lemma C's constant** (K ≥ (M + 1)ω, u₁ → 0) and 4. **direction 1 as a definition** (Watson holds for Banach-valued
   functions): right.
5. **Truncations to T1:** open. The M = 7 numbers (1.0000255632; T1's 1.0000000030) are in ALL_HARMONICS_MAP.md lines
   192 and 143; nk_cert's contraction is for the infinite map.

## 8. Not done

- M = 3 was not rerun (about 1 h), and K5 is written for M = 1. A later check at M = 3 is in the section Three
  harmonics.
- Levinson's theorem is cited, not reproved; Braaksma's proof (his §3 to 8) and Costin–Tanveer were not read.

## Three harmonics

*Numerical evidence:* K5 holds at M = 3 on both solutions at u = 0.02 and 0.01, and on two directions where the weak
modes alone carry the jump. It fails at u = 0.04. Program `solver/inner_conv/stokes_link_check3.py`, rows
`data/stokes_link_check3.csv`; solution 1 is ω/ω∞ = 1.0156, solution 2 is 1.1286.

**Shared** with `stokes_link.py`: the model's equations, python-flint and the stored zero (a start and a comparison).
Not shared: the coefficient recursion, the integrator, the amplitude fit and the exponents. All but the comparison
below was written before `stokes_link.py` was read, after `stokes_link_check.py`, whose form of the equations it keeps.

**Exponents.** γ = −3.237 ∓ 11.279i (modes named ±3, strong) and −3.218 ∓ 3.888i (±1, weak) at solution 1. Re γ differ
by 0.02, so the weak modes never overtake at large order. |K₁/K₃| is 3×10⁻⁶ at the points off the zero in A and ω and
3×10⁻⁸ off it in D₃. In the Y₁ amplitudes a = K h₁ the ratio is 1.5×10⁻⁵ and 1.2×10⁻⁷; the second is the note's 10⁻⁷,
stated where only S₃ moves. Showing them takes the strong modes' sum to better than that: the h_(k,m) are exact
here, and the four constants K are fitted over j = 220 to 260 at 1200 bits (residual 10⁻⁵⁷). Nothing is fitted to the
jump.

**K5,** relative difference between Δ by integration and the prediction, at the point A(1 + 10⁻³); "cut" is the sum's
smallest term over |Δ| for Y₁, Y₃:

| u | sol. 1: Y₁, Y₃ | cut | sol. 2: Y₁, Y₃ | cut |
|---|---|---|---|---|
| 0.04 | 0.21, 0.34 | 0.35, 0.57 | 1.4, 1.1 | 1.7, 1.1 |
| 0.02 | 8.5×10⁻⁶, 1.9×10⁻⁵ | 1.7×10⁻⁵, 3.8×10⁻⁵ | 1.8×10⁻⁴, 5.3×10⁻⁴ | 3.8×10⁻⁴, 1.0×10⁻³ |
| 0.01 | 8.8×10⁻¹⁶, 3.5×10⁻¹⁵ | 2.0×10⁻¹⁵, 6.9×10⁻¹⁵ | 1.5×10⁻¹³, 5.4×10⁻¹³ | 3.6×10⁻¹³, 1.1×10⁻¹² |

The points ω(1 + 10⁻³) and D₃ + 10⁻⁴(1 + i) pass too. The largest error is the cut of the asymptotic sum: a finer
integration changes Δ by under 10⁻⁵⁹, and a second fit window changes K by under 10⁻³¹ (relative).

**The weak modes.** K5 hardly sees them: they are at most 10⁻⁵ of Δ, Y₁ included. Two tests do.

- Δ minus the strong modes' prediction equals the weak modes' to 1.1×10⁻⁶ (solution 1) and 5.6×10⁻⁴ (solution 2) at
  u = 0.01. At u = 0.02 this fails: the strong sum's cut is larger than the weak part.
- Two unit directions in (A, ω, D₃) keep K₃ = 0 to first order (|K₃/K₁| ≤ 4×10⁻⁶ at a step of 10⁻¹²). There Δ equals
  the weak modes' prediction alone, worst over u = 0.02, 0.01 and both harmonics, to 1.2×10⁻⁶ and 1.65×10⁻⁴.

So the weak multipliers alone move the jump, by the predicted amount.

**The zero.** |Δ| there over |Δ| at the first point off it is at most 2.7×10⁻⁹⁸ and 5.3×10⁻⁷⁶. The coefficients' radius
is 0.0863 to 0.0864 at solution 1 (the note's 0.086) and 0.048 at solution 2. Solution 2 fails K3, whose bar on single
ratios (40) was set for solution 1: its nearest singularities are a pair at |u| = 0.048, arg ±0.81π, so the ratios beat
(up to 119). The radii from blocks of 40 terms are 0.047 to 0.048. The bar is kept, and `--sol=2` exits 1.

**Against the stored M = 3 rows** (`--mode=compare`):

| quantity | points | largest relative difference |
|---|---|---|
| strong amplitudes a_k | 20 | 2.4×10⁻¹³ |
| weak amplitudes a_k | 20 | 1.6×10⁻⁵ |
| exponents | 1 | 5.2×10⁻¹² |
| JD₁ | 20 | 8.6×10⁻⁷ |
| y⁺₁(1/4) at the zero: integration; series to j = 120 | 1 | 1.1×10⁻¹¹; 4.7×10⁻¹⁴ |

The weak amplitudes differ most at the D₃ points, where they are smallest. The integration here gives the series sum,
so the 1.1×10⁻¹¹ of the note's C9 at M = 3 is the stored integration's error. The sum must stop before j = 200, the
depth at which the zero is closed; past it the coefficients grow factorially again.

**Controls,** exit 1 each: `--mutate=sign` (K4, K5, K5w, K7), `norm` (K5, K5w, K7), `zero` (a point 10⁻⁶ off: K1, K3,
K5b, K7), `series` (one coefficient, 10⁻⁶: K0, K0c, K0d, K1, K3, K4, K5, K5w, K7), `swap` (K4, K5, K5w, K7), `b` (K2),
`fast` (K0b), `step` (K0d), `dir` (K7); with `--mode=compare`, `stored` (K8, K8b) and `zero` (K8c).
