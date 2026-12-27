# Review of THRESHOLD_THEOREM.md against the three papers (#1334)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, as a reader who did not write
[THRESHOLD_THEOREM.md](THRESHOLD_THEOREM.md); not itself reviewed. It reads the note's first version (c9658270c); the
note now includes the findings. Read: GHW (2512.16623) Sections 1 to 4 with the proofs of Lemmas 4.1 to 4.3 and Theorem
4.4; MRRS (1912.11009) Sections 1 to 4 and 11, and the Brouwer lemma of 1912.11005 ([33]); CR (2612.15843) Sections 1.1
to 1.4; 2605.19143 ([Cic26]) its main theorem and Sections 1.1 to 1.3. The two sentences the task names as known wrong
are not repeated. No novelty claim.

## Verdict
1. L1 to L9 has the skeleton of GHW and MRRS but lacks three steps they have: the stabilized fixed point, the data map
   of the two symmetries, and the return to the original variables (findings 2, 3, 4).
2. Neither paper has an echo map (GHW's flow is τ-independent, MRRS's profile is CSS) and neither proves uniqueness or a
   Lipschitz manifold. L5 to L7 are open, not "known elsewhere" (findings 2, 3).
3. L2 to L4 fit at D ≥ 10026/13 as eigenvector and eigenvalue statements. They do not give rank P = 3 (finding 1), and
   the step from the space of the flow to the space of the count has one unwritten estimate (finding 7).
4. Three growing modes give codimension three. The count is used in L4, L5, L7 and in L8's "real, above 1.5" (findings
   5, 6).
5. [Cic26] changes neither L9 nor the verdict: it proves no codimension, its mechanism is exterior (finding 9).

## Step 1: the reader's chain, from the papers before section 2 of the note
GHW: space H^k × H^(k−1) on B_1 (Sec. 2, Thm 3.43); linear flow τ-independent, resolvent, Gearhart-Prüss-Greiner (Lemma
2.1, 2.4, Prop 3.37); spectral split, rank n + 1, decay e^(−τ/2) off it (Lemma 3.40, 3.41, Thm 3.43); quadratic
Lipschitz N (Lemma 4.1); stabilized fixed point (Lemma 4.2); data map with ∂_c = h_0, ∂_T = n h_1 and Brouwer on (T, c,
η) (Lemma 4.3); return to the sphere-valued U (Lemma 4.6, 4.7, Thm 1.3). MRRS: local Hilbert space, M − A dissipative
(Prop 3.4), Lemma 3.5, Brouwer (Lemma 3.6), bootstrap (Prop 4.5, Sections 5 to 10). Missing in the note: three steps
(findings 2, 3, 4). Marked done, not the step the papers need: L4 (finding 1). Wrong place: L8 (finding 6).

## Findings
1. **L4, L5 (also section 7).** "rank P = 3". The box counts zeros of 1 − K(λ, e) with Gohberg-Sigal multiplicity
   (`A_all_modes_box.md` 2). Rank P is the algebraic multiplicity of M_F. `A_all_modes_smooth.md` 5 (e) and
   `A_all_modes_energy.md` 7 "Limits" say that identification is not covered at finite D; `A_all_modes_cut.md` 13.1
   makes it only at D = ∞ (equivalence of λ − L and (λ + D₁)(1 − K), second 1 Lemma 1). Section 7 lists only the Jordan
   structure of λ = 0, 1. Fix: add a lemma "multiplicity of the zero = dim of the root space" at finite n, or say rank P
   ≥ 3. GHW Thm 3.43 needs the rank and simplicity (Lemma 3.41), MRRS Lemma 3.5 (iii) the Jordan blocks. Weight: high
   for L5.
2. **Verdict 2, L7.** "GHW Lemma 4.3 (unique corrections)", "a unique Lipschitz manifold ... GHW Lemma 4.3". The
   statement of Lemma 4.3 says unique, but its proof (tex line 3482) takes a continuous map of a ball to itself and then
   says "unique fixed point": that gives existence only (Brouwer's theorem, which GHW do not name). Lyapunov-Perron is
   Lemma 4.2, proved by citing Prop 4.1 of [Ost24]. MRRS Lemma 3.6 gives an x* (its proof in [33]: an exit map to the
   sphere), nothing else. Fix: split L7 into L7a (existence by Brouwer on the finite part, written for a map: both
   papers do continuous time) and L7b (unique Lipschitz graph: Hadamard-Perron for the echo map, needing L6 with a
   Lipschitz derivative; the neutral direction goes into c). Known elsewhere: none. Weight: high; it fixes what codim
   means.
3. **L6, L7.** "parameters T, phase", "gauge of A_all.md 1". No lemma for the modulation. GHW Lemma 4.3 has the data
   operator U(T, c, v) with ∂_c = h_0, ∂_T = n h_1 and a (T − 1)² remainder, and Thm 1.3 needs it to remove two of the n
   + 1 modes. The issue's "gauge" is this step; the note's gauge is the coordinate gauge (c = 1 at the center). In hand:
   the exact modes λ = 0 (∂_θ Y) and λ = 1 ((2T + 1 + ω∂_θ)Y) at every n (box 1). Missing: the data map into F_k
   (scaling by T loses a derivative on F_k; GHW use that h_j is smooth) and independence of the two tangents from the
   rest of the range of P. Fix: add L6b "data map". Weight: medium.
4. **Section 7, third bullet.** Only the neighborhood of the data is listed. GHW Lemma 4.6, 4.7 and MRRS Sections 5 to
   10 turn convergence in similarity variables into blow-up in the original variables. Fix: add L6c; outflow at X makes
   it local (smooth 1). Weight: low to medium.
5. **Section 5.** "L7 (and L5 ...). The chain has no other place that sees g." With g = 3 the chain gives codimension 3
   at D = ∞ (cut 14.3: four growing counted with multiplicity, minus the time shift). It sees g also in (a) L4's
   wording: L8 needs "real and above 1.5" (box 2, "Two lines"), absent from the L4 row; (b) the pair 2.2070 ± 1.1874i of
   solution 2 (second, "The second solution"): P has a rotation block, and GHW's C_j assumes real simple eigenvalues;
   (c) m(1), m(2) undecided (cut 14.3): a Jordan block at λ = 1 leaves a growing root vector after T is modulated; the
   quotient count 3 survives. Weight: low; the conclusion stands.
6. **L8 row and diagram.** "off the manifold the orbit leaves along ± the growing eigenfunction (cone field)", after L7.
   It follows from L4 (real, λ_g > 1.5 > 1), L5 and L6 (C¹ on a ball) by invariant cones, with no dynamic modulation
   since λ_g dominates λ = 1 and 0. It uses L7 only as a graph, to name two sides. Neither paper has it (both build
   convergent orbits only). The L8/L9 division is right: L8 lives in an F_k ball, L9 does not (CR). Weight: low.
7. **Section 4 table, L3.** "a mode of M_F with \|ν\| > e^(−0.1T) is analytic, so counted in E". The chain of
   `A_all_modes_smooth.md` 2 goes E → 𝒜(r′) → 𝒜(ρ) by "analytic for \|u\| < r, bounded in θ", the Cauchy bound |h_(j,μ)|
   ≤ C r′^(−j). `A_all_modes_disc.md` Theorem 2 needs h already in 𝒜(r), which has ℓ¹ in μ; boundedness in θ gives no
   sum over μ. Likely closable (analyticity in τ costs a smaller radius) but not written. Fix: one lemma. Weight: medium
   to low.
8. **Section 3 and verdict 4.** "The energy method needs k0 = ⌊n/2 + 3.8⌋ derivatives", "k > n/2 + 3.8". That is the
   cone threshold of smooth 3, from the model f ↦ a f(qx). Theorem E needs k ≥ k1(D) = ((n − 1)/2 + C0 + 0.1)/(1 − m_x)
   + 1: 1060 against 1004 at D = 2002, 623 at 1113.11, 461 at 771.23 (`mode_energy.csv`). Section 4 has both; section 3
   and the verdict use the wrong one. Weight: low; L6's constants sit at k1(D).
9. **Section 6 (step 6).** "CR (Sec. 1.2, quoting Thm 1.2 = [Cic26], not read)". Read: the main theorem of [Cic26],
   cited by CR as Thm 1.2 (C^k, k ≥ 2): M_naked ⊂ cl(M_black) \ M_black, locally naked ⊂ cl(M_black^spacelike) \
   M_black^spacelike; its Remark: "rather than proving that M_naked has positive codimension". Mass gap: Bondi mass < 1
   gives no singularity, in 2 + 1 with Λ < 0. The black-hole side is an infinite blueshift on the cone of any naked
   singularity (exterior); the dispersing side is the mass gap; no step goes through an exit state, so L9 is not "L8 + a
   global argument" where it is known. Its introduction says weak cosmic censorship "in a smoother topology remains
   open" in 3 + 1: the high H^k of L2 has no blueshift theorem for D ≥ 4. CR Sec. 1.4 adds that [Zhe26, SZ26] keep
   [Chr94] naked under high-regularity perturbations, which supports section 4's reading. Effect: L9 stays open and the
   verdict stands; "trapped surfaces from the exit state" should say the only proved mechanism is exterior.
10. **Section 1, CR row.** "no self-similarity", "none used". CR Sec. 1.2: in R_I the data "force the solution to be
    self-similar at leading order" (Garfinkle); Sec. 1.4: "multi-scale". [Cic26]'s blueshift is a linear wave
    instability, not spectral. Fix: "not self-similar; only at leading order near the center". Weight: low.
11. **L5.** "|M|₂ = 350.7 for solution 2 at D = ∞, J = 40 (second 5)". `A_all_modes_second.md` 5 is solution 1 (ν =
    −5.17528, −2.27492, −1.00000, i.e. λ = 2, 1, 0); the section "The second solution" gives no norm. Fix: solution 1.
    The L5 test for solution 2 has no C yet. Weight: low.

## Step 2: hypotheses of GHW Lemma 4.3, Thm 4.4 and MRRS Lemma 3.6, Prop 4.5, against the echo map
| hypothesis | source | echo map (one echo, bounded on F_k, r_ess < e^(−0.1T), three outside) |
|---|---|---|
| continuous-time semigroup, Duhamel at every τ | GHW Lemma 4.2; MRRS Prop 4.5 | does not meet; needs a nonlinear echo map and a discrete scheme |
| finite-rank P holding all of Re λ ≥ 0, with simple eigenvalues (GHW 3.41) or Jordan blocks (MRRS 3.5 iii) | Thm 3.43; Lemma 3.5 | eigenvalue set meets (L4, Thm E); rank not known (1) |
| decay on (I − P) at a rate γ, N quadratic | e^(−τ/2); e^(−δ_g τ/2) | meets if L5: rate e^(−0.1T) up to r > spectral radius, C large |
| N Lipschitz on the same space | GHW 4.1 (Banach algebra); MRRS: two norms k♭, k♯, Sections 5 to 10 | not known (L6): the speeds carry c, one derivative smoother than the state |
| dissipative norm for M − A | MRRS Prop 3.4 | not needed: Lasota-Yorke and Nussbaum give r_ess, same spectral conclusion (Lemma B) |
| symmetry modes = ∂_T, ∂_c of the data map; biorthogonal system | GHW Lemma 4.3 | modes exact (box 1); data map not built (3) |
| exit map on a sphere with outgoing flux; forcing in V of size e^(−2δ_g t/3) | MRRS 3.6 and its proof in [33] | continuous time only; discrete case standard, unwritten; neutral ν on the circle is covered by the factor e^(19δ_g t/30) |
| unique fixed point, Lipschitz in parameters | GHW 4.3 states it | neither paper proves it (2) |
| data on a ball beyond the cone, outflow | GHW Thm 1.3 (B_(1+δ0)); MRRS Sec. 3.4 | meets: X = 1.6 > cone, rays leave through ±X (smooth 1) |
| smooth data inside the space | GHW k = 2n + ⌈d/2⌉ + 1; MRRS C^∞ | meets: C^k with parity in F_k (O2), k ≥ k1(D) |

## Step 5: quotations and numbers of the note
| place in the note | verdict |
|---|---|
| GHW k, B_(1+δ0), Thm 1.3, 3.43; Lemma 3.40 (eigenvalues 0..n), 3.41 (simple); Prop 3.37 (Gearhart-Prüss-Greiner); Sec. 2 ψ_n; Sec. 1.3 "no rigorous statement" | right |
| GHW "Lyapunov-Perron (Lemma 4.3, Thm 4.4)", "unique corrections" | wrong: Lyapunov-Perron is Lemma 4.2; 4.3 is Brouwer, existence (2) |
| MRRS Lemma 3.2, Prop 3.4, Lemma 3.5, 3.6, Thm 1.1, 2.3, Sec. 4.3, comment 8 (Sec. 1.6 item 8), [33] = 1912.11005 | right |
| CR Thm 1.1, 1.3, Sec. 1.1 to 1.4, Fig. 7, "a natural next step", Sec. 1.4 "rely on low regularity perturbations" | right |
| CR Thm 1.2 = [Cic26] = arXiv:2605.19143; "perturbations outside the past cone" (Sec. 1.2) | right |
| CR "no self-similarity" | imprecise (10) |
| `echo_autonomy.csv` table (1.46, 1.66, 6.82, 3.65; 1.46, 1.73, 7.47, 3.81) | right |
| `mode_energy.csv` k1 = 1060, 623; k0 = 1003, λ_g = 0.99632, fit 1 − 7.4166/n + 107.5/n² | right |
| 10026/13 = 771.2; Thm A, Thm E, Lemma B, O2; D ≥ 772 | right |
| A_all_modes_cut 14.3 "three growing besides the shifts"; `L2_MODE.md` 9 c₂ = −3.0324; LIT_REVIEW "Not read in full" | right |
| "k0 = ⌊n/2 + 3.8⌋" as the energy method's need | wrong: k1(D) (8) |
| "\|M\|₂ = 350.7 for solution 2" | wrong: solution 1 (11) |
| "L4: exactly 3 multipliers outside", "rank P = 3" | eigenvalues right; rank not shown (1) |
