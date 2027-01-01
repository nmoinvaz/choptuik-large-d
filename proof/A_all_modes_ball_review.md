# A_all_modes_ball_review: an independent check of the ball-arithmetic count of solution 2's growing modes (#361, P13)

Written by Claude under Nathan Moinvaziri's direction. It reviews section 9 of
[A_all_modes_cut.md](A_all_modes_cut.md) and `solver/inner_conv/mode_cut_ball.py`, which I did not write. Code:
`solver/inner_conv/review_mode_ball.py`, `review_mode_ball_faults.py`; data `…/data/review_mode_ball_*.csv`. I read
section 9's lemma statements (not the code) before my paper derivations. The full run is checked against its logs in
[A_all_modes_cut_review3.md](A_all_modes_cut_review3.md) (14.2), not rerun. Float64 unless balls.

**Since this review.** The ball run closed at J = 80, N = 101 and the count is *certified*, with the budget items F1 and
F2 in the run ([A_all_modes_cut.md](A_all_modes_cut.md) 9 and 15; the third review is
[A_all_modes_cut_review3.md](A_all_modes_cut_review3.md)).

**Verdict.** The lemmas, the program and the head's ball arithmetic stand. My independent head (own matrices, remainder,
step grid, product tree, count, resolvent bound) overlaps theirs at J 8, 20 and 30, with equal counts. Two budget items
are missing from (**), and neither changes its closing: the data slack is 5 times too small (F1) and ω is not in the
budget (F2). If the separate agent's run closes, the count deserves **conditional**, not certified (§7): H1, H2 for the
sums weighted by e^(σ|μ|) and for harmonics above 131, and H3's envelope stay unproved; the float64 majorants are
trusted code.

## 1. On paper, against Lemmas T, Q and L

| item | my derivation | against the lemma |
|---|---|---|
| (a) Taylor step | (p+1)Φ_{p+1} = Σ a_l Φ_{p−l}, \|Φ_p\| ≤ q_p, q = exp ∫α, q_p ρ^p ≤ q(ρ): remainder Q(ρ)(h/ρ)^{m+1}/(1−h/ρ) | same as Lemma T |
| (b) count and resolvent | Q⁻¹ = (1+G)⁻¹Qᴴ, not Qᴴ; defect ‖Q‖‖Q⁻¹‖(‖B−T‖+δ‖T‖)/(1−δ); T11 poles, ρ(T22) < r from ‖T22^K‖r^−K < 1; R_T = [[R11, R11X−XR22],[0,R22]] with the residual term R11 Res R22 | same as Lemma Q; `apply` carries (1+G)⁻¹ through δ/(1−δ)·‖R‖ |
| (c) λ_max from a basis | xᴴx = yᴴ(1+G)y, so λ ≤ λ_B/(1−δ) if λ_B ≥ 0, λ_B/(1+δ) if < 0; Weyl on B−diag B | same as Lemma L (needs B_true Hermitian: true, the ball is a set) |
| (d) overlaps | closed cells with shared ends, π as a ball, last right end ≥ π; z-cells need Lipschitz ‖R‖‖R'‖\|dz\| | the program has no z-cells (Lemma 4 holds on the whole circle) and asserts the θ tiling |

Not in the lemmas: e^{I0J} bounds ‖Φ(s,r)‖ on every subinterval, which needs μ ≥ 0 (true, μ ≥ 2.03 at J 40; F5); nothing
ties the profile cache to the head's centre or ω (F3). Φ̃(π,s) with N harmonics is the exact kernel, so g needs no δA
term.

## 2. The second implementation (`head`; shares only the centre file, the equations of the entries and python-flint)

Mine: fields and entries in balls; Cauchy remainder (|Φ_p| ≤ exp(ρS(ρ))ρ^−p, S = (Σ‖C_ν‖e^{|ν|ρ}+max D)/ω); K 128, order
44, 160 bits, products in a balanced tree. Count: det(z−M) at P nodes of the circle (balls of the ball matrix),
Bernstein between nodes, winding from argument increments (no Schur form). |R|: adj(z−M) sampled at 24n nodes,
Bernstein, \|p\| from 64 times finer samples (no Sylvester equation, no Neumann series). Theirs: `prop`, K 128, m 40,
128 bits.

| head | monodromy balls overlap | largest midpoint difference | radius mine / theirs | count (mine, theirs) | \|R\| mine (node value) / theirs |
|---|---|---|---|---|---|
| J 8, N 20, K 32 | yes | 1.1e-19 | 1.0e-10 / 1.4e-10 | 8, 8 | 148 (129) / not run |
| J 20, N 41, K 128 | yes | 5.9e-33 | 4.5e-30 / 6.8e-29 | 10, 10 | 1.56e7 (1.32e7) / 2.04e7 |
| J 30, N 41, K 128 | yes | 5.9e-33 | 4.3e-26 / 1.5e-24 | 11, 11 | 5.1e10 (4.4e10) / 2.06e11 |

Heads below J 40 do not have 5 (10 at J 20, 11 at J 30). Their `BallResolvent` on both monodromies gives the same sd, K0
(36; 10) and |R| (2.04e7; 2.06e11); mine is 1.3 and 4.1 times lower. Fields truncated at \|μ\| ≤ 215 or 300 give the
same monodromy to the last bit (J 12, N 21). Shared: the centre and the entry formulas (three code paths now).

## 3. The float64 majorants of `mode_tail.py` (`majorants`, `slack`)

They give the sums of moduli of Y, c, W, Z, G (1e-10 of the majorant for rounding, the envelope beyond power 128 times
2e4, the Chernoff overflow), the entry matrices, the Gershgorin d and Δ, the allowances. Longest sum: 801 terms, 9e-14
against 1e-12.

| check (balls, same real expression, same float64 inputs) | result |
|---|---|
| series_maj (σ 0, 0.6; powers 0 to 126) and entries B00, B01, B10 (nb 128, σ 0.4, 0.6) | float64/exact − 1 ≥ +9.99e-13 in every one |
| Gershgorin d (a_f 0.2, J_c 81) | float64 −16.1183029951925, balls −16.1183029951925 ± 1.0e-14: no factor is added to d or Δ (F5) |
| data slack, J 80 | program 2-norm/ω 1.02e-18, exact 1.33e-18; 5656 of 9962 positive entries are 0 in the program's; layers < 20: 0 against 5.1e-19 |

The three largest parts at J 80, N 101 (float64 pipeline, K 400): a₁ 1.23e-3, a_dat 2.2e-4, a_Δ 1.2e-4. The entries
behind a_Δ pass in balls; a_dat does not (F1): with the exact slack matrix (`slack`, the cache replaced) a_dat is
**1.1e-3** and the left side 2.45e-3 (1.57e-3; with no slack 1.35e-3).

## 4. The open hypotheses (step 5)

**Lemma Ω (ω, H2).** With the fields fixed and ω′ = ω + δ in the factor 1/ω′ of A = (C−D)/ω′: dM/d(1/ω′) =
∫Φ(π,s)(C−D)(s)Φ(s,0)ds and |Φ(π,s)||Φ(s,0)| ≤ e^{∫μ} (μ ≥ 0), so ‖M(ω′)−M(ω)‖ ≤ π|δ|ω⁻²(Σ_ν‖C_ν‖+max D)e^{I0J}. At J
80, δ = 1.37e-20 (the certificate's |ω−ω̄| ≤ r_t, a radius in ‖Y‖+|ω|): 4.2e-15, so a_Ω ≤ **6.1e-3** with |R| = 1.46e12
(the measured derivative is 36 times smaller: 1.7e-4). Log norm: μ is convex in 1/ω with slope (μ − ⟨v,Gv⟩)ω > 0
(measured: μ falls by 2e-3 to 3e-3 at ω(1+1e-3), J 80), so the program's ω − 1e-4 is an upper bound. **A lemma of a few
lines, not in (**).** **Harmonics above 131, sums with e^(σ|μ|):** not a few lines. At powers ≥ 80 the stored Y decays
by 0.26 to 0.05 per harmonic (not 0.68), and the Chernoff overflow uses sums at σ + 0.15 ≤ 0.75 of the stored fields as
if they were true. Missing: the certificate's radius in a norm weighted by e^(σ|μ|)ρ^j including the far harmonics (it
weights them by κ_o, A_all_second_nk.md §1; r_t is not the plain Σ|δ|). **H1:** the evolution family on ℓ² and the
compactness of M. **H3:** the envelope (Q 0.8, times 2e4: 2.0e-17 at power 129 against the tail review's R x^−j ≈
1.9e-18) needs its units checked for c, W, Z, G.

## 5. Planted faults (`review_mode_ball_faults.py run`: a copy of `mode_cut_ball.py` with one substitution, its `planted` β 3; the unmutated copy exits 0; each row's exit is the mutated copy's)

| fault | exit | decisive line |
|---|---|---|
| signb: the truth's entry k_J ← h_(J+1) has the other sign | 0 | bound a₁+a_num 1.400e-01 unchanged, true sup\|R E_hh\| 4.1e-09 |
| lastcell: the cell at π left out of the sums | 0 | a₁+a_num 5.900e-02 (was 1.400e-01), still above 4.1e-09 |
| crossT11: a multiplier of T11 moved inside the circle | 1 | RuntimeError: an eigenvalue of T11 is not outside the circle |
| crossSort: the Schur ordering puts the multipliers in T22 | 1 | RuntimeError: the Neumann series of T22 does not close |
| nodelta: every 1/(1−δ) dropped | 0 | the same 1.400e-01 to four digits |
| omega: the steps' head at ω(1+1e-6) | 0 | true sup\|R E_hh\| 1.1e-05 <= 1.400e-01 |

The planted bounds are 3e7 above the truth (0.14 against 4e-9), so a smaller bound is still "above the truth". The
program's own checks do not catch: the sign (harmless: all bounds are moduli), the last cell of s (58% of a₁ here;
`compare` catches it only where that cell matters, J 80), the 1 − δ factors (δ is 1e-30; harmless) and ω.

## 6. Findings

| # | severity | finding |
|---|---|---|
| F1 | medium | The slack matrix is max(e1 − e0, 0) of float64 entry majorants, and tot = out + dl loses the slack (1.4e-20) wherever the stored sum is above 1e-4: a_dat 2.2e-4 should be 1.1e-3 (left side 2.45e-3). Fix: `entries_delta` (nonnegative terms, no subtraction; at or above the exact matrix in every entry, `slack`). |
| F2 | medium | ω is not in the budget: Lemma Ω adds a_Ω ≤ 6.1e-3 (left side ≤ 8.6e-3 with F1). |
| F3 | medium | Nothing ties the cache (profile) to the head: the planted copy with the head at ω(1 + 1e-6) passes (§5). Store the centre's sha256 and ω in the cache's meta and check them in `run`. |
| F4 | low | `planted` is 3e7 loose and cannot catch a dropped cell, a sign or ω; the section calls the planted system "certified end to end" but `lipschitz_allow` (SVD norms, +1e-9) and the tails are float64: write "balls plus float64 allowances". |
| F5 | low | d and Δ of `tail_terms` carry no 1 + 1e-12 (float64 d is 1e-14 below the exact one; harmless); e^{I0J} on subintervals needs μ ≥ 0 (say so in Lemma 5); SAFE = 1 + 1e-9 is documented for 1e7 terms (γ = 1.1e-9), the sums have at most 7e4. |
| F6 | info | A head J 20 has 10 multipliers outside, J 30 11: "5" is a statement for J ≥ 40 only. |

## 7. Status

If the run closes, the count of **five** (three growing modes, two gauge ones) is **conditional** on H1, H2 (ω by Lemma
Ω; σ-weighted sums; harmonics above 131), H3's envelope, F1's slack matrix and the float64 majorants as trusted code.

## 8. Controls and commands (from solver/inner_conv; each `--mutate=` exits 1 where the plain command exits 0; CENTRE = `centre_36_m131.json`)

| command | plain | mutation: exit, decisive line |
|---|---|---|
| `planted` | 0 | `halveR`: 1, FAIL planted (bound/2 below the sampled sup) |
| `taylor CENTRE --J=8 --N=20 --m=24` | 0 | `norem`: 1, DISJOINT at every step |
| `head CENTRE --J=8 --N=20 --K=32 --m=44 --prec=160 --theirs=… --theirsK=32 --want=8` | 0 | `dropentry`: 1, balls overlap: False; `halveR`: 1; `circle` (with `--load`): 1, count 7, wanted 8 |
| `majorants CENTRE`; `omega CENTRE --J=40` (and 80); `slack CENTRE --J=80 [--cache=IN --out=OUT]` | 0 | `majorants`: 1; `scale`: 1 (bound 3.6e-06 below the measured derivative); `nodl`: 1 |
| `review_mode_ball_faults.py run --beta=3.0 --work=DIR --out=…faults.csv` | 0 | `badbase`: 1 |

`head` at J 20, 30 with `--theirs=` the step files of
`mode_cut_ball.py prop CENTRE --J=… --N=41 --K=128 --m=40 --prec=128`, `--csv=…review_mode_ball_head.csv`. a_dat rows:
`mode_cut.py logprofile` (section's settings, J 80), `slack`,
`mode_cut.py run CACHE --Ns=101 --Nmax=101 --K=400 --label=… --out=…review_mode_ball_slack_runs.csv`.
