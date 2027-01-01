# B1_ustar_M: item (M) of B1_ustar by continuity in n and the maximum principle (#366)

Written by Claude (Sonnet 5.5), under Nathan Moinvaziri's direction; not checked by a mathematician,
and not by the author of [B1_ustar.md](B1_ustar.md) or [B1_ustar_review.md](B1_ustar_review.md). Status words as in
[AGENTS.md](../AGENTS.md). Code `solver/proof/b1_ustar_M.py` (record `b1_ustar_M.json`), `b1_ustar_M_routes.py` (§6);
raw files in `I366-ustar-M-sprite/` (a separate agent copies them). python-flint 0.9.0, mpmath 1.3.0.

## 0. Verdict

**(M) holds for chains A, B, C (and D) and every real n ≥ e^{L₀}, for real p in K_f, given (N) and (S1) of §2; every
number is a record's.** The review ([B1_ustar_M_review.md](B1_ustar_M_review.md)) finds no failing step, proves (N), and
computes (S1)'s constant: it is so small that steps 0, 1 and 5 of §3 are enough and steps 2 to 4 are not needed. No step
of the proposed idea fails. A continuity argument in n, with a strict improvement from the maximum principle; no flow is
recomputed.
- It takes the real-segment bound H2 as input; H2 does not use (M), so there is no circle (§4, item 4).
- The proposed "all three at most e^{-47} of the ball" holds for chain A only. The largest maximum is H2's: e^{-47.6},
  e^{-35.1}, e^{-29.4}, e^{-57.1} of the ball for A, B, C, D (§5). The margin is ample; the number is not e^{-47}.
- Numerical test (§6): five routes agree to 1.2×10⁻⁴⁴; a planted pole gives 1.2×10⁻¹⁸, changed data 1.1×10⁻²⁵.
- In B1_ustar.md: drop "(M)" from §0's "conditional on" list, add (N) and (S1), let §2's "Open (M)" point here. In the
  review §2, growth 17 to 20 against a budget of 47 to 55 does not limit (step 1 takes n₁ large); "a bound on every
  spiral" is three boundary bounds.

## 1. Statement

R_out = {s₀ ≤ |z| ≤ g(θ), 0 ≤ θ = arg z ≤ α}, g(θ) = u\*e^{-cθ}, α = π/2 + κ, κ = 0.3, s₀ = Z cos κ, Z = 0.0089. Its
boundary is the arc |z| = s₀, the ray arg z = α from s₀ to r₁ with the spiral g (γ′ outside |z| = s₀), and the real
segment [s₀, u\*]. In w = ln z it is a convex polygon. W = Y⁺ − Y_in in the state (P, Φ, C, ϑ) of B5_inner.md 1.2: ten
complex numbers at M = 1.

**Theorem (M).** Chain X ∈ {A, B, C, D} (u\*, c, r₁, L₀ of B1_ustar.md §0), real n ≥ e^{L₀}, p ∈ K_f real. Y⁺ continues
from the arc to an analytic function on the interior of R_out, continuous on R_out, with |W_{j,μ}| ≤ B_j m_j/n there
(B_j of §5, m_Φ = |z|, else 1). So γ′ and [s₀, u\*] end at one value Y⁺(u\*). *Proof:* §3.

## 2. What is used (source lines; the code reads the records)

| | hypothesis | source | status |
|---|---|---|---|
| B | B5(1) on the arc: \|W_j\| ≤ x_j m_j/n on 𝒲⁺(Z_e), Z_e = Z cos κ, **every** n ≥ e^{L₀}, the same x; the arc lies in 𝓜⁺ ⊂ 𝒲⁺ | B5_inner.md 381–393, 258–259; `b1_ustar_X_b5x.json` (Z = 0.0089, r_p 0.14, λ < 1) | certified |
| F | F′: n\|W_j\| ≤ 2x_j ≤ XBALL = 2×10⁷ (m_j) on γ′, every n ≥ e^{L₀}, p ∈ K_f or the box of radius 10⁻⁶; Lemma C: start only | B_chain.md 1268–1283, B1_ustar.md 65–71; `flow_Kf`, `flow_box` | certified |
| H | H2: \|W_j\|/(ε m_j) ≤ x_new_j on [s₀, u\*] from B5(1) at s₀ (real axis, so inside 𝒲⁺) by Groenwall; pad 10⁻¹² (C: 10⁻⁹); valid for every ln n ≥ L₀ ("every term ∝ ε or τ") | J1_lemma.md 69–78; `j1_h2` | certified |
| D | R_out ⊂ D, Y_in analytic in int D, continuous on D; D = {ρ ≤ r_p² sin(θ + π/4)} | A_certify.md 1167–1180; B_chain.md 1327 | geometry certified here; analyticity is lemma S's |
| A | the field is analytic and bounded on the polydisc ball (P 0.2, Φ/z 2, C 0.01, ϑ 0.2) about Y_in(z) for **every** z ∈ R_out | `b5_bounds.run` unchanged over 192 cells that tile R_out (`b1_ustar_M.json`, key cells) | certified |
| N | (N) Y⁺(x; n) is continuous in (x, n): it is the centre-regular solution of the ODE of B8 1.2, whose coefficients are rational in n, with data at x = 0 fixed by c(0) = c^K(0) (polynomial in 1/n); unique; B8 continues it to all of 𝒟_n for every n ≥ e^{62} | B8_constants.md 41, 56–61, 120, 140; B_chain.md 68–80 (Lemma D′, fixed edge, every n ≥ n₀); B5_inner.md 346 | by hand, standard |
| S1 | (S1) there are n₁ and a constant G (finite, not computed) with: for n ≥ n₁ the solution continued along each ray from the arc stays in half the ball | §3 step 1 | by hand, qualitative |

Finitely many harmonics: no Banach space; the maximum principle is applied to each scalar W_{j,μ}/m_j, the modulus of an
analytic function (m_Φ = z is analytic, nonzero on R_out); an l¹ or sup bound implies each scalar bound. Every
hypothesis is stated for every real n ≥ e^{L₀} (Lemma D, B5's superposition, ε ∝ 1/n in H2); none uses an integer n or
an n-dependent harmonic count.

## 3. Proof

0. *Sweep.* For n, θ ∈ [0, α] let W(·; θ) solve the exact outer ODE along the ray from s₀e^{iθ} with data W_arc(θ) = (Y⁺
   − Y_in)(s₀e^{iθ}) (B). Call n *good* if every ray solution exists to |z| = g(θ) and stays in half the ball. For good
   n, W is holomorphic on int R_out: with w = ln z, s = Re w − ln s₀, λ = iθ, W(s, λ) solves ∂_sW = F̃(s + ln s₀ + λ, W)
   with data W_arc(λ), which solves the same ODE, so ∂_λW − ∂_sW solves the variational equation with zero data and
   vanishes. W is single valued (defined by rays) and continuous on R_out (Y_in is continuous on D). The values lie in a
   compact set of the field's domain (A), so the rays run a little past g(θ): W is holomorphic near every boundary point
   with Im z > 0.
1. *Large n (S1).* Along a ray |z| does not decrease, so the b-mode kernel (ρ_t/ρ)^{(n+1)/2} ≤ 1 and ∫ ≤ 2ρ sup|·|/(n+1)
   (B5_inner.md Lemma 5); the P, Φ, C rows are a regular ODE with n-independent Jacobian on R_out (A; the ε-part ℓ_j ∝
   ε/|z|). Groenwall in ρ gives n|W| ≤ (x_B + c_f)e^{G}, G the integral of the Jacobian norm over the longest ray (the
   stiff Φ term alone gives (1/s₀ − 1/ρ)/2 ≤ 59). G is finite and n-free. So half the ball holds for n ≥ n₁ = (x_B +
   c_f)e^{G}/(r/2). I do not compute G (a guess from lemma L's γ's: G ≈ 90, n₁ ≈ e^{130}).
2. *Boundary,* good n, p ∈ K_f: on the arc W is B's. W|γ′ solves the ODE along γ′ with F′'s data (the ray's start lies
   in 𝒲⁺, where B holds), so by uniqueness it is F′'s continuation: n|W_j| ≤ XBALL m_j. On [s₀, u\*] W is the ray θ = 0,
   H's function. All three bounds are n-free constants times 1/n.
3. *Maximum principle.* W_{j,μ}/m_j is holomorphic in int R_out and continuous on R_out (the real segment is boundary;
   continuity suffices). So |W_{j,μ}|/m_j ≤ the largest of the three boundary maxima, B_j/n < r_j/2 (§5): the
   improvement is strict.
4. *Continuity in n.* T = {n ∈ [n₀, n₁] : every n′ ∈ [n, n₁] is good} contains n₁ (step 1). *Open from below:* for n
   good, W ≤ B < r/2 on R_out; the rays are a compact family, the field is continuous in (z, Y, n) and the data W_arc(θ;
   n) in (θ, n) (N), so for n′ near n all rays exist with W ≤ r/2 (continuous dependence on parameters). *Closed:* if
   n_k ↓ n_c, each n_k is good, so W ≤ B by step 3; the ray solutions at n_c exist while they stay in the ball and are
   limits of those at n_k, so W ≤ B ≤ r/2 on their existence interval, which therefore reaches g(θ): n_c is good. So T =
   [n₀, n₁] and every n ≥ e^{L₀} is good. ∎ (No Montel: the sweep gives analyticity and the limit is a limit of rays.)
5. *(M).* u\* = g(0) is the corner of the ray θ = 0 and the spiral. The single function W has one value there: the end
   of γ′ (step 2) and the end of [s₀, u\*] (step 2).

## 4. The checks a separate agent asked for, one by one

1. *Real n.* Every source says "for every n ≥ e^{L₀}" (B 384–389; F′ B_chain 1270; H J1_lemma 76; B8 41, 56). The code
   asserts one L₀ in the path, H2, B5(1) and F′-start records. Continuity of Y⁺ in n is (N).
2. *Norm.* F′ and H2 bound each scalar: no norm is needed. F′ bounds |W| on all of γ′ by the ball 2x ≤ XBALL (the nodes'
   maximum is 5×10⁴ to 5×10⁵, `crude_max_x`); H2's x_new is the value at u\*, the sup of the segment (A_W is a running
   supremum).
3. *Geometry.* γ′ crosses |z| = s₀ on the ray: z₀ = 0.002 < s₀ = 0.0085025 < r₁ = 0.00888 (r₁ − s₀ = 3.8×10⁻⁴, A to D).
   The arc lies in 𝓜⁺ (B 391): |z| = Z cos κ exactly, Z = 0.0089 ≤ R₊ sin(π/4 − κ) = 0.009145 (r_p 0.14). R_out ⊂ D: the
   largest ρ/(r_p² sin(θ + π/4)) is 0.9851 to 0.9853 (r_p = 0.139, ball arithmetic, 2000 slices); the corner
   u\*/(r_p²/√2) is 0.769, 0.878, 0.951, 0.680. D's real axis is its edge (Im 1/z ≤ 0): Y_in is only continuous there,
   and step 3 asks nothing more.
4. *Circularity.* H starts from B at s₀ on the real axis and runs a Groenwall bound along it: no region, no (M). F′
   starts from B at |z| = 0.0020936 and runs on γ′ (Lemma C): no (M). Step 2 equates W on γ′ with F′'s function only for
   good n; that is why the argument runs over n and not over R_out.
5. *Weights.* z^Λ, e^{1/(2z)} and V are in the labels ã of lemma L and in the kernels of proofs (J1_lemma 36–37, 90–93),
   not in W's ODE, whose coefficients are rational in (z, state, ε) (B5_inner.md 1.2). R_out is simply connected, avoids
   0, has arg ≤ 1.871 < π.
6. *Complex p.* Krawczyk and the p-derivative use F′ (its own continuation, analytic in (z, p), Lemma C). (M) is needed
   at the real p_n of J1 and is proved for real p in K_f or the box; not for complex p.

## 5. Numbers (`python3 b1_ustar_M.py`; exit 0; `--mutate=ball|domain|arc`: exit 1, 1, 1)

ln of (boundary maximum ε₀x_j / ball radius r_j) at n = e^{L₀}, worst component of each piece; r = (0.2, 2, 0.01, 0.2),
m_Φ = |z|; half the ball is e^{-0.69}.

| chain | u\*, c, L₀ | arc (B5(1)) | γ′ (F′, XBALL) | real [s₀, u\*] (H2) | max R_out/D | cells G_max, R_Φ |
|---|---|---|---|---|---|---|
| D | 0.00929296, 0.0243, 78.5 | −66.3 (Φ) | −57.1 (C) | −60.0 (Φ) | 0.9851 | 28.8, 51.2 |
| A | 0.01050625, 0.0899, 73 | −60.8 (Φ) | −51.6 (C) | **−47.6** (Φ) | 0.9851 | 28.9, 54.3 |
| B | 0.01199025, 0.1605, 67 | −54.8 (Φ) | −45.6 (C) | **−35.1** (Φ) | 0.9852 | 29.5, 97.2 |
| C | 0.012996, 0.2036, 65 | −52.6 (Φ) | −43.6 (C) | **−29.4** (Φ) | 0.9853 | 30.3, 169.0 |

G_max of the cells is finite: the field is analytic on the ball on all of R_out. `ball`: radii 0.9 of the largest
maximum; `domain`: u\* = 1.02 r_p²/√2; `arc`: s₀ = 1.05 Z cos κ.

## 6. The numerical test (not a proof; `b1_ustar_M_routes.py`, forecast in `forecast.md` before the run)

One solution of the exact M = 1 outer system, chain B, n = e^{70}, mpmath 60 digits, Bulirsch–Stoer in U = 1/z (|ΔU| ≤
0.25, local error ≤ 1.4×10⁻⁴⁸ by its estimate). The b-mode is slaved to first order, as `b5_path.py`: the exact ϑ row
has rate ~10³⁰, so this is the slow-manifold system (the exact one up to O(ε²) in the rates). Data at z_s = s₀e^{iα}:
the inner series (60 terms) plus a free admixture of relative size 10⁻¹⁴ (lemma S's tube is 2.7×10⁻¹⁶): "Y⁺ plus a small
error", not Y⁺, which needs the lateral sum. Routes z_s → u\*: R1 = γ′; R2 = the arc to arg z = 0, then [s₀, u\*]; R3 =
another spiral (ray to 0.0087); R4 = arc to θ = 0.9, ray, then γ′'s spiral; R5 = arc to θ = 1.38, then the spiral c =
0.5. Record `b1_ustar_M_routes.json`.

| pair | max\|ΔY(u\*)\|/max\|Y\| |
|---|---|
| R1–R3, R1–R4, R3–R4; R5 against R1, R3, R4 | 8.6×10⁻⁵⁴, 1.5×10⁻⁵², 1.6×10⁻⁵²; 3.6×10⁻⁴⁸ |
| R2 against each other route | 1.19×10⁻⁴⁴ |
| controls: R2 with data changed by 10⁻²⁵; R1–R2 with a planted pole (residue 10⁻²⁰, z_c = 0.0095e^{0.6i}) | 1.08×10⁻²⁵; 1.22×10⁻¹⁸ (`compare` exits 1, 1) |

The digits are decided by the real leg: the fast mode grows by e^{17} on [s₀, u\*], so R2's local errors (10⁻⁵²) reach
10⁻⁴⁴; the other routes only decay. Over any whole route the fast mode is multiplied by e^{−58} (a 10⁻¹⁴ admixture of it
is gone), so
|Y(u\*) − series| = 3.6×10⁻¹⁴ on every route. **Forecast against result:** agreement 10⁻³⁵ (10⁻⁴⁰ to 10⁻³⁰) against 1.2×10⁻⁴⁴, better (my
step error was an upper estimate). Data control 2×10⁻¹⁸ against 1.1×10⁻²⁵: wrong, I had multiplied by e^{17} but the
change rides the slow part. Pole 10⁻¹⁹ (10⁻²¹ to 10⁻¹⁷) against 1.2×10⁻¹⁸: right. Time 15 min on one process against 8
to 10 min a route, 4 in parallel. Not run: a scan of the admixture to the ball. The test shows routes agree where the
solution is analytic and differ for a singularity between them. It does not test the bounds at n₀: there W ~ 85ε, and
the bounds are 10¹² looser (J1_lemma 3(b)).

## 7. If time is left (not started)

*Best u\**: (M) does not move it. Limits: lemma S (real edge r_p²/√2 = 0.013662 at r_p = 0.139; corner ratio 0.951 at
C), F′'s R_Φ (169 at C, 54 at A), H2's pad (10⁻⁹ at C; |W|/z grows e^{1.5} per 5×10⁻⁴ of u\*, so 10⁻⁸ holds to about
0.0136). The slope of ln n₀ in u\* falls 0.8 per 0.001 (−4.6, −4.0, −3.1, −2.3), so it flattens at 0.0135 to 0.0140;
lemma S's edge stops it first: u\* ≈ 0.0135 gives ln n₀ ≈ 64 (*conjecture*, not run).

*M = 3.* "The real segment needs paths" stays: (M) takes H2, the real-axis bound, as input (at M = 3 it needs ln n ≥
160). The argument can drop H2: for good n the sweep contains every F′ path γ′_t to a real target t, so W(t) is bounded
by F′_t's endpoint, and the continuity in n runs with those as the real piece. Then J1_M3.md's paths to real targets are
a theorem (a grid of t, a Lipschitz step), if the M = 3 flows certify. *Conjecture*; one F′ flow per target.
