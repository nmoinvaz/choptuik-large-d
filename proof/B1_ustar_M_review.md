# B1_ustar_M_review: independent review of the proof of (M), and of (N) and (S1) (#366)

Reviewer: a Claude agent (Sonnet 5.5) for t5, not the author of [B1_ustar_M.md](B1_ustar_M.md), under Nathan Moinvaziri's
direction; not checked by a mathematician. Status words as in [AGENTS.md](../AGENTS.md). I wrote how I would prove (M)
before opening that note (`derivation_before_reading.md`, raw folder `I366-Mrev-sprite/`). Code: `solver/proof/b1_ustar_M_rev.py`
(record `b1_ustar_M_rev.json`), `b1_ustar_M_rev_numbers.py`, `b1_ustar_M_rev_exact.py`. python-flint 0.9.0, FLINT 3.6.0.

## 0. Verdict

**No step of B1_ustar_M.md fails, and (M) holds for chains A, B, C (and D) for every real n ≥ e^{L₀} and every p in B5's
complex box, not only real p in K_f.** (S1) is no longer a hypothesis: with the weights w_P = ½ρ, w_C = 0.01ρ in the row sums,
the crude Groenwall constant along rays from the arc is finite, small, and closes at n = e^{L₀} itself (§3.2).
- G = 14.97, 23.24, 27.93 (D 6.58) for A, B, C, so n₁ = e^{28.4}, e^{36.7}, e^{41.5} (D e^{20.0}), below L₀ = 73, 67, 65 (78.5).
  The bound is below half the ball by e^{44.6}, e^{30.3}, e^{23.5} (D e^{58.5}) at n = e^{L₀}. *Certified* (python-flint; the
  trusted code is `b1_ustar_M_rev.py` with the cell functions of `b5_bounds.py`; each Jacobian bound is checked against a double
  precision derivative, the linear flow against the bound, and the exact system against the linear flow, §3.2).
- So steps 0, 1, 5 of the note prove (M). Steps 2 to 4 (F′ and H2 as boundary data, the maximum principle, the continuity in
  n) and (N) are not needed. They are correct (§2), and (N) is proved below (§3.1) in case a later chain needs them.
- The reviews' reason for rejecting a crude bound ("the P–Φ loop gain", B1_ustar_review §2; "G of order 10³", B1_ustar §2) holds
  for a plain norm: the same rows give G ≈ 2.7×10³ for C without the weights. The weights cancel the 1/ρ² couplings.
- Part 4: the three numbers of `b1_ustar_M.py` repeat (§4). Part 5: Theorem B(1) holds for n ≥ e^{73.0}, e^{67.10}, e^{65}
  (A, B, C), with the conditions of §5. *Not independently reviewed:* my own code, the new part of the argument.

## 1. Blind derivation (Part 1, in short)

I proposed the same route: a ray sweep to get a holomorphic W on R_out, a crude bound for large n, a descent in n with the
maximum principle on the boundary pieces. I flagged four things to check, and all four hold: the ray piece s₀ ≤ |z| ≤ r₁ on arg z = α
lies outside B5(1)'s sector (its edge on that ray is |z| = s₀) and is covered by F′ alone; Y_in continuous at the real axis; the
b-mode kernel is ≤ 1 only on radial paths; z ≠ 0 for W_Φ/z. I did not see that weights make the crude bound close at n₀.

## 2. The proof, step by step

| step | verdict | where each hypothesis is used |
|---|---|---|
| 0 sweep | **right** | W solves ∂_sW = F̃(s + ln s₀ + λ, W), data W_arc(λ) analytic; ∂_λW − ∂_sW solves the variational equation with zero data (checked: both derivatives of F̃ cancel). The b-mode row is the same ODE; its rate n only enters the existence time through Lipschitz constants. Field analytic where \|C − 1\| < ½ and z ≠ 0: that is the ball (§3.2 `domain_ok`) |
| 1 large n | **right; G computed** | Note: "G ≈ 90, n₁ ≈ e^{130}" is a guess; computed G is 15 to 28 with weights, 1.5×10³ to 2.7×10³ without (still finite). The b-mode: Lemma 5 radial, B5_inner.md:289 |
| 2 boundary | **right** | Same W: yes, Y⁺ − Y_in with the same Y⁺ (B8, c(0) = c^K(0)); F′ (Lemma C) and H2 use only their own curve, never R_out. Same n: every n ≥ e^{L₀} (ε, τ enter as upper bounds; `j1_h2.py` pad 10⁻¹² (C 10⁻⁹) holds for larger n). Same p: box 𝒦 for B5(1), F′ (K_f or box), H2 (`b5_label.BOX`). *Same Y_in:* B5(1) at r_p = 0.14, F′ at 0.139, H2 at 0.141 (hard coded in `j1_h2.py`, not in its record): one function only through Braaksma (lateral sum), assumed |
| 3 max. principle | **right** | W_{j,μ}/m_j analytic (m_Φ = z ≠ 0), continuous up to the real segment: Y_in is the fixed point of lemma S's integral operator, continuous on closed D (A_certify.md:1163–1185); the end values on γ′ and [s₀, u\*] are limits of one continuous W |
| 4 openness, closedness | **right** | Openness needs (N) (§3.1): the ray flow is continuous in (n, data) at a fixed n, stiffness only changes constants. Closedness: the limit ray lies in the closed half ball, so it continues. T = {n : [n, n₁] good} contains n₁ and is open and closed in [n₀, n₁]: gives [n₀, n₁]. With n₁ < n₀ it is empty and not needed |
| 5 (M) | **right** | W is one function with one value at u\*; the spiral is the end of the rays |

Smallest counterexample to a step: none. Two statement slips in the note: §5's "largest maximum is H2's" is wrong for D (γ′'s
C, e^{-57.1}, against H2's e^{-60.0}); §3 step 1's "(1/s₀ − 1/ρ)/2 ≤ 59" is a crude cap of the stiff term, whose true value is
(1/s₀ − 1/g)cos θ/2 ≤ 20.3 (C).

## 3. The two facts

### 3.1 (N): Y⁺ is jointly continuous in (x, n, p) (*proved*, not needed for (M) any more)

1. The reduced system (B8_constants.md:101–108) is x u′ = F(x, u; n, p), u = (V, S, β, c), F rational in x, u, n, analytic in p,
   wherever C and D = x² − C² are invertible.
2. At x = 0: V, c have eigenvalue 0 (xV′ = ΩS, xc′ = [cβ] are quadratic in the small components); S has −(n − 1) (D(0) = −C(0)²,
   A(0) = (n − 1)C(0)²), β has −(n − 1) (line 105). No eigenvalue difference is a positive integer for n > 1 (the recursion
   divisor is 2k + n − 1): Briot–Bouquet with parameters gives exactly one analytic solution with S(0) = β(0) = 0,
   V(0) = [c(0)2F] (B8:119–122, 395–396), with coefficients rational in n and analytic in p, convergent on a disc of
   radius r_c(n, p) locally uniform in (n, p).
3. c(0) = c^K(0) is a polynomial in ε = 1/n (B8:121, Lemma F, §2).
4. For every real n ≥ e^{62}, Lemma B8.b (B8:387–402) continues Y⁺ along P_x, Q_x to all of 𝒟_n with C, D invertible, because
   a bound proved at n₀ holds for all n ≥ n₀ (Lemma D, B8:140–141), analytically in p (certificate over the complex box).
5. For a compact interval I of n, in ξ = x/√n the path from |ξ| = r_c/√n_max to √z has fixed length and lies in a compact
   set of analyticity of F for every n ∈ I. A solution that exists on a fixed compact path for every parameter in I depends
   continuously (analytically) on the parameter. So (x, n, p) ↦ Y⁺ is continuous, and z ↦ Y⁺(√(nz); n, p) is continuous in (z, n, p)
   on the arc and on |z| ≤ Z_B. Y_in depends on p only, so W_arc(θ; n, p) is continuous.
Caveat: r_c in ξ shrinks like n^{-1/2}, so the statement is on compact n-intervals, which is all step 4 uses.

### 3.2 (S1): the crude constant, computed (*certified*; `b1_ustar_M_rev.py`, exit 0)

Along z = ρe^{iθ}: u_P = \|W_P\|, u_F = \|W_Φ\|/ρ, u_C = \|W_C\|, u_v = \|W_ϑ\|, N = max over P, F, C of u_j/w_j, w_F = 1,
w_P = ½ρ, w_C = 0.01ρ. The rows (B5_inner.md:188–193, with Lemma 3, Lemma 5):

| row | bound |
|---|---|
| P | u_P′ ≤ u_F/2 (exact), so the weight ½ρ makes its row sum 0 |
| F | u_F′ ≤ (cos θ/(2ρ²) − 1/ρ + J_FF/ρ)u_F + (J_FP u_P + J_FC u_C)/ρ² + ε-part + R_Φ ε/ρ² |
| C | u_C′ ≤ (J_CP u_P + J_CC u_C + J_Cv u_v)(1 + ε₀) + ε₀(…) + R_C ε |
| ϑ | u_v ≤ x_v ε + 2ε₀(T_F + Σ_j lip_j u_j\*) (kernel (t/ρ)^{(n+1)/2} ≤ 1 on a ray) |

J = sup \|d(zG⁰)/dY\| over the **half ball** Y_in + (r_j/2), r = (P 0.2, Φ/z 2, C 0.01, ϑ 0.2) (`cell_jac`, `jac_blocks`; the
nonlinear terms by the mean value theorem; Ct padded by (r_C/2)/ρ_lo; the ϑ ball added to J_CC), ε-part ℓ_j = 4Gτ₀/(r_jτ₁) by
Schwarz and Cauchy on the full ball (`cell_eps_part`), R_Φ, R_C, T_F on the cell (`cell_residual`), arc data x_b5 of B5(1)
at Z = 0.0089 (`b1_ustar_X_j1_h2.json`). Cells: 96 slices in θ × 4 in ρ tile R_out; R_out ⊂ D by 2000 slices. Then G(θ) =
stiff + Σ cells of max(0, A ln + B(1/ρ_lo − 1/ρ_hi) + C Δρ), N ≤ e^G(N_arc + ∫forcing), closed when below N_ball = 1.

| chain | L₀ | G (stiff part) | G without weights | ln(bound/ball) at e^{L₀} | ln n₁ | planted ln A_N at θ = 0 |
|---|---|---|---|---|---|---|
| A | 73 | 14.97 (11.22) | 1.5×10³ | −44.61 | 28.39 | 11.83 |
| B | 67 | 23.24 (17.11) | 2.2×10³ | −30.34 | 36.66 | 17.96 |
| C | 65 | 27.93 (20.33) | 2.7×10³ | −23.48 | 41.52 | 21.31 |
| D | 78.5 | 6.58 (5.00) | 6.6×10² | −58.51 | 19.99 | 5.35 |

Everything falls with n (ε-parts, kernel, forcing), so the value at e^{L₀} serves all n ≥ e^{L₀}. **Checks** (each can fail):
`--mutate=stiff` (wrong sign of the stiff term) exit 1, planted amplification e^{11.8} against e^{−7.4} (A); `domain` (u\* =
1.02 r_p²/√2) exit 1, R_out leaves D; `ball` (radii ×100) exit 1, \|C − 1\| = 3.06 against ½; `jac` (J_FP/100) exit 1. The planted
linear flow (double precision, rates written from B5_inner.md Lemma 2, residual 8.8×10⁻⁹ against the series) stays below e^{G} on
six rays; the exact system (`b1_ustar_M_rev_exact.py`, mpmath, ln n = 70, chain C, final N = 0.3) gives N_end/0.3 = EXACT.

## 4. Part 4: the three numbers of `b1_ustar_M.py` (`b1_ustar_M_rev_numbers.py`, exit 0; `ball`, `domain`, `arc` exit 1)

| chain | worst boundary maximum, ln of fraction of the ball (mine = record) | max R_out/D (mine; record) | margin r₁ − s₀ (z₀ < s₀ < r₁) |
|---|---|---|---|
| A, B, C, D | −47.60, −35.13, −29.40, −57.08 (every piece and component equal to 0.001) | 0.98500, 0.98509, 0.98509, 0.98509; 0.98508 to 0.98528 | 3.767, 3.775, 3.775, 3.775 ×10⁻⁴ |

Agree. The record's ratio is an upper bound from 2000 slices (0 to 2×10⁻⁴ above mine, exact by concavity of ln sin(θ + π/4) + cθ,
minimum at an endpoint). **Shared:** the records (b5x, j1_h2, flow_Kf, b5_path), the ball radii, Z = 0.0089, κ = 0.3. **Not shared:**
arithmetic (mpmath, 50 digits, against balls), the D test, the arc's x from the b5x supersolution (against `j1_h2`'s copy).

## 5. Part 5: Theorem B(1) after (M)

**Statement (chains A, B, C).** For every real n ≥ n₀ = e^{73.0}, e^{67.10}, e^{65} (D = n + 2) there is exactly one parameter p_n in
Theorem A's box for which the one-harmonic outer solution in the light-cone gauge is analytic at the light cone, and
\|p_n − p\*\|_∞ ≤ C₇/n, C₇ = e^{50.853}, e^{45.819}, e^{43.477}. (D: e^{78.5}, e^{56.833}, needs no (M).) Status: *certified*, **given**:
(1) Braaksma's theorem, with the identification of lemma S's Z_in at r_p = 0.139, 0.14, 0.141 as the lateral sum; (2) J1_lemma §8:
\|C\|, \|C⁻¹\| ≤ 1.001 and the harmonic-count factors, stated and not enclosed; (3) Claim 1, Lemma C, the G5 split: by hand, reviewed
(B1_ustar_review), not by a mathematician; (4) (M) by §3.2 here, not independently reviewed; (5) double precision only as controls:
`b5_flow_review.py`, εZ¹ of H2 (`n0_inner.py`, a raw-repository file); (6) H2's pad 10⁻⁹ at C is a choice.

**Places that quote the threshold** (not changed): e^{79.55} as *the* threshold: README.md:54, 107, 502, 508; PROOF.md:336, 413;
proof/C_selection.md:74, 1026; proof/B_chain.md:33, 1044, 1237 (and 1376, 1381, the record of 17.6); proof/B3_scope.md:37;
notes/P7_scope.md:10, 21, 39, 40, 60; notes/PROOF_QUEUE.md:10, 19; check_numbers.py:219–223 (pins "n₀ = e^{79.55}" in B_chain,
README, PROOF, C_selection). With C₇ e^{58.29}: README.md:107, 504; B_chain.md:33, 1044. proof/J1_lemma.md:13, 39 state
J1 at u\* = 0.00919681 and stay true for it. e^{78.5}: proof/B1_ustar.md:27, B1_ustar_review.md:11, 62, findings F910 and F911
(findings.csv:828–829, FINDINGS.md:74–75). Historical, keep: B1_path_review.md:10, 20, 109; findings F877, F888, F895.

## 6. Found, not fixed; not done

1. `j1_h2.py` fixes `--rp=0.141` in `sys.argv` and reads a raw-repository file; `b1_ustar_X_j1_h2.json` has no r_p field.
2. `cells2d` of `b1_ustar_M.py` takes `good` without `ok` or `dom_ok` of `b5_bounds.run`: right (the contraction is not
   needed), but it needs a line saying so. B1_ustar.md:10–12 and §0 still list (M) as conditional on (N), (S1).
3. Not done: (N) is not used, so it was proved, not run; no second implementation of `b1_ustar_M_rev.py`; chains at M = 3.
