# B1_ustar_M_review: independent review of the proof of (M), and of (N) and (S1) (#366)

Reviewer: a Claude agent (Sonnet 5.5) for t5, not the author of [B1_ustar_M.md](B1_ustar_M.md); not checked by a
mathematician. Status words as in [AGENTS.md](../AGENTS.md). Code `solver/proof/b1_ustar_M_rev.py` (record
`b1_ustar_M_rev.json`), `b1_ustar_M_rev_numbers.py`, `b1_ustar_M_rev_exact.py`. I wrote how I would prove (M) before
opening the note (raw folder `I366-Mrev-sprite/`).

## 0. Verdict

**No step of B1_ustar_M.md fails. (M) holds for chains A, B, C, D, every real n ≥ e^{L₀}, every p in B5's complex box.**
(S1) is no longer a hypothesis: with weights w_P = ½ρ, w_C = 0.01ρ in the row sums, the crude Groenwall constant G along
rays from the arc is small and closes at n = e^{L₀} itself (§2.2). *Certified* (python-flint; the trusted code is
`b1_ustar_M_rev.py` with the cell functions of `b5_bounds.py`; a second program, written blind, gives the same verdict:
[B1_ustar_M_second.md](B1_ustar_M_second.md)).
- G = 14.97, 23.24, 27.93, 6.58 for A, B, C, D, so n₁ = e^{28.4}, e^{36.7}, e^{41.5}, e^{20.0}, all below e^{L₀} =
  e^{73}, e^{67}, e^{65}, e^{78.5}.
- Steps 0, 1, 5 of the note prove (M). Steps 2 to 4 (F′ and H2 as boundary data, the maximum principle, continuity in n)
  and (N) are not needed; they are correct (§1), and (N) is proved (§2.1).
- A plain norm (no weights) gives G ≈ 2.7×10³ for C: the reviews' "crude Groenwall fails" and B1_ustar.md §2's "G of
  order 10³" hold for it, but G is finite either way. The weights cancel the 1/ρ² couplings Φ ← P, C.
- §3: the three numbers of `b1_ustar_M.py` repeat. §4: Theorem B(1) at one harmonic for n ≥ e^{73.0}, e^{67.10}, e^{65}
  (A, B, C).

## 1. The proof, step by step (the blind route: ray sweep, crude bound, descent in n; it missed the weights)

| step | verdict | each hypothesis, where its source proves it |
|---|---|---|
| 0 sweep | **right** | W solves ∂_sW = F̃(s + ln s₀ + λ, W) with analytic data; ∂_λW − ∂_sW solves the variational equation with zero data (the F̃_w terms cancel). The b-mode row is the same ODE; rate n changes only Lipschitz constants. Field analytic where \|C − 1\| < ½, z ≠ 0: that is the ball (`domain_ok`) |
| 1 large n | **right, G computed** | The note's "G ≈ 90, n₁ ≈ e^{130}" is a guess; computed G is 15 to 28 (§2.2). b-mode: radial path, B5_inner.md:289 |
| 2 boundary | **right** | F′ (Lemma C) and H2 each use their own curve, never R_out; every n ≥ e^{L₀} (ε, τ enter as upper bounds, `j1_h2` pad 10⁻¹², C 10⁻⁹); p in the box 𝒦 (B5(1)), K_f or box (F′), `b5_label.BOX` (H2). The ray piece s₀ ≤ ρ ≤ r₁ on arg z = α is outside B5(1)'s sector: F′ alone. **Same Y_in:** r_p = 0.14 (arc), 0.139 (F′), 0.141 (H2, hard coded in `j1_h2.py`): one function only as the lateral sum (Braaksma, assumed) |
| 3 max. principle | **right** | W_{j,μ}/m_j analytic (m_Φ = z ≠ 0); continuous up to [s₀, u\*] because Y_in is lemma S's fixed point of an integral operator, continuous on closed D (A_certify.md:1163–1185) |
| 4 n-descent | **right** | Openness needs (N) (§2.1): at fixed n the ray flow is continuous in the data, stiffness only changes constants. Closedness: the limit ray lies in the closed half ball and continues. With n₁ < n₀, T is empty: not needed |
| 5 (M) | **right** | one W, one value at u\*: the spiral is the end of the rays |

No counterexample to any step. Two slips: the note's §5 "largest maximum is H2's" fails for D (γ′, C: e^{-57.1}; H2:
e^{-60.0}); the cap (1/s₀ − 1/ρ)/2 ≤ 59 of step 1 is (1/s₀ − 1/g)cos θ/2 ≤ 20.3 (C) in fact.

## 2. The two facts

### 2.1 (N) (*proved*; not needed for (M) any more)

Claim: Y⁺(x; n, p) is continuous in (x, n, p) on {x ∈ 𝒟_n}, hence so is Y(z; n, p) = Y⁺(√(nz); n, p) on the arc and |z|
≤ Z_B.
1. B8_constants.md:101–108: x u′ = F(x, u; n, p), u = (V, S, β, c), F rational in (x, u, n), analytic in p where C, D =
   x² − C² invert.
2. At x = 0 the eigenvalues are 0 (V, c) and −(n − 1) (S, β; D(0) = −C(0)², A(0) = (n − 1)C(0)²). The recursion divisor
   2k + n − 1 ≠ 0, so by Briot–Bouquet with parameters exactly one analytic solution has S(0) = β(0) = 0, V(0) =
   [c(0)2F] (B8:119–122, 395–396), with coefficients rational in n and analytic in p, on a disc of radius r_c(n, p)
   locally uniform in (n, p).
3. c(0) = c^K(0) is polynomial in 1/n (B8:121; Lemma F).
4. For every real n ≥ e^{62} Lemma B8.b (B8:387–402) continues Y⁺ along P_x, Q_x to all of 𝒟_n, C and D invertible,
   analytically in p; the bounds proved at n₀ hold for all n ≥ n₀ (Lemma D, B8:140–141).
5. On a compact interval I of n, in ξ = x/√n the path from \|ξ\| = r_c/√n_max to √z has fixed length and lies in a
   compact set where F is analytic for every n ∈ I; a solution on a fixed compact path for every parameter in I is
   continuous in the parameter. Y_in depends on p only, so W_arc(θ; n, p) is continuous. Caveat: r_c in ξ shrinks like
   n^{-1/2}: the claim is on compact n-intervals.

### 2.2 (S1) computed (*certified*; `b1_ustar_M_rev.py`, exit 0, 24 s)

On z = ρe^{iθ}: u_P = \|W_P\|, u_F = \|W_Φ\|/ρ, u_C = \|W_C\|, N = max over P, F, C of u_j/w_j, w_F = 1. Rows
(B5_inner.md:188–192, Lemmas 3, 5): P: u_P′ ≤ u_F/2 (weight ½ρ: row sum 0). F: u_F′ ≤ (cos θ/(2ρ²) − 1/ρ + J_FF/ρ)u_F +
(J_FP u_P + J_FC u_C)/ρ² + ε-part + R_Φε/ρ². C: u_C′ ≤ J_CP u_P + J_CC u_C + J_Cv u_v + ε-part + R_Cε. ϑ: u_v ≤ x_vε +
2ε₀(T_F + Σ lip_j u_j\*) by the kernel ≤ 1 on a ray. J = sup \|d(zG⁰)/dY\| over the half ball Y_in + r_j/2, r = (P 0.2,
Φ/z 2, C 0.01, ϑ 0.2) (`cell_jac`; nonlinear terms by the mean value theorem; Ct padded by (r_C/2)/ρ_lo; the ϑ ball in
J_CC); ℓ_j by Schwarz and Cauchy (`cell_eps_part`); R_Φ, R_C, T_F (`cell_residual`); arc data x_b5
(`b1_ustar_X_j1_h2.json`). 96 θ-slices × 4 ρ-cells tile R_out; R_out ⊂ D by 2000 slices. G(θ) = stiff + Σ max(0, A ln +
B(1/ρ_lo − 1/ρ_hi) + CΔρ).

| chain | L₀ | G (stiff part) | G, no weights | ln(bound/ball) at e^{L₀} | ln n₁ | linear flow ln A_N, θ = 0 | exact system, N_end/0.3 |
|---|---|---|---|---|---|---|---|
| A | 73 | 14.97 (11.22) | 1.5×10³ | −44.61 | 28.39 | 11.83 | 1.0000000 |
| B | 67 | 23.24 (17.11) | 2.2×10³ | −30.34 | 36.66 | 17.96 | 0.9999999 |
| C | 65 | 27.93 (20.33) | 2.7×10³ | −23.48 | 41.52 | 21.31 | 0.9999999 |
| D | 78.5 | 6.58 (5.00) | 6.6×10² | −58.51 | 19.99 | 5.35 | not run |

Every term falls with n, so the value at e^{L₀} serves all n ≥ e^{L₀}. **Controls** (exit 1): `--mutate=stiff` (wrong
sign of the stiff term): planted amplification e^{11.8} against e^{−7.4} (A); `domain` (u\* = 1.02 r_p²/√2): R_out
leaves D; `ball` (radii ×100): \|C − 1\| = 3.06 against ½; `jac` (J_FP/100): a bound below the double precision
derivative (at every cell centre, and on the half ball's boundary for every 19th cell: smallest J/derivative 1.01). The
linear flow of the inner system (rates written from B5_inner.md Lemma 2, residual 8.8×10⁻⁹ against the series) stays
below e^G on six rays. The exact system (`b1_ustar_M_rev_exact.py`, mpmath, ln n = 70, worst start, final N = 0.3 of the
ball) matches it to 10⁻⁶ on θ = 0 (A, B, C), 0.8 (C), 1.2 (B), 1.8708 (C); an arc start is capped at 10⁻³ of the ball.

## 3. Part 4: the three numbers of `b1_ustar_M.py` (`b1_ustar_M_rev_numbers.py`, exit 0; `ball`, `domain`, `arc` exit 1)

| chain | worst boundary maximum, ln of the fraction of the ball | max R_out/D (mine; record) | r₁ − s₀ |
|---|---|---|---|
| A, B, C, D | −47.60, −35.13, −29.40, −57.08 (every piece and component within 0.001 of the record) | 0.98500, 0.98509, 0.98509, 0.98509; 0.98508 to 0.98528 | 3.767, 3.775, 3.775, 3.775 ×10⁻⁴ |

Agree. The record's ratio is a 2000-slice upper bound; mine is exact (ln sin(θ + π/4) + cθ is concave, minimum at an
end). **Shared:** records (b5x, j1_h2, flow_Kf, b5_path), ball radii, Z = 0.0089, κ = 0.3. **Not shared:** arithmetic
(mpmath, not balls), the D test, the arc's x from the b5x supersolution (the record uses `j1_h2`'s copy; they agree).

## 4. Part 5: Theorem B(1) after (M)

**Statement.** For every real n ≥ n₀ = e^{73.0}, e^{67.10}, e^{65} (chain A, B, C; D = n + 2) there is exactly one
parameter p_n in Theorem A's box with a light-cone-gauge solution of the one-harmonic outer system analytic at the light
cone, and \|p_n − p\*\|_∞ ≤ C₇/n, C₇ = e^{50.853}, e^{45.819}, e^{43.477}. (D: e^{78.5}, e^{56.833}, needs no (M).)
*Certified*, **given:** (1) Braaksma's theorem, with lemma S's Z_in at r_p = 0.139, 0.14, 0.141 the lateral sum; (2)
J1_lemma §8: \|C\|, \|C⁻¹\| ≤ 1.001 and the harmonic counts, stated, not enclosed; (3) Claim 1, Lemma C, the G5 split:
by hand, reviewed (B1_ustar_review); (4) (M) by §2.2, confirmed since by [B1_ustar_M_second.md](B1_ustar_M_second.md);
(5) double precision only as controls: `b5_flow_review.py`, εZ¹ of H2 (`n0_inner.py`); (6) H2's pad 10⁻⁹ at C is a
choice.

**Quote the threshold** (unchanged): e^{79.55}: README.md:54, 107, 502, 508; PROOF.md:336, 413; proof/C_selection.md:74,
1026; proof/B_chain.md:33, 1044, 1237 (1376, 1381 record 17.6); proof/B3_scope.md:37; notes/P7_scope.md:10, 21, 39, 40,
60; notes/PROOF_QUEUE.md:10, 19; check_numbers.py:219–223 (pins "n₀ = e^{79.55}" in B_chain, README, PROOF,
C_selection). With C₇ e^{58.29}: README.md:107, 504; B_chain.md:35, 1044; PROOF.md:336. proof/J1_lemma.md:13, 39 state
J1 at u\* = 0.00919681 and stay true for it. e^{78.5}: proof/B1_ustar.md:27, B1_ustar_review.md:11, 62; findings F910,
F911 (findings.csv:828–829, FINDINGS.md:74–75). Records, keep: B1_path_review.md:10, 20, 109; F877, F888, F895.

## 5. Found, not fixed; not done

1. `j1_h2.py` fixes `--rp=0.141` in `sys.argv` and reads a raw-repository file; its record has no r_p.
   `proof_status_lint.py` exits 1 at e14ce2129 as well: proof/B1_ustar.md:18 says (M) "is open here"; B1_ustar.md lines
   10–12, §0 still list (M) as conditional on (N), (S1).
2. Not done: the second implementation of `b1_ustar_M_rev.py` came later ([B1_ustar_M_second.md](B1_ustar_M_second.md));
   (N) is proved, not run; M = 3. `check_la_sites.py` needed exemptions for my double-precision controls (new block in
   that file).
