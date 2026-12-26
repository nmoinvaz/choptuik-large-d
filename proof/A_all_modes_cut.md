# A_all_modes_cut: the cut of the mode monodromy, bounded after the head's resolvent (#361, P13)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Code: `solver/inner_conv/mode_cut.py`; table
`solver/inner_conv/data/mode_cut.csv`. It answers findings F1, F2, F3, F4 and F8 of
[A_all_modes_tail_review.md](A_all_modes_tail_review.md).

**Verdict.** *Conditional*, and inside reach. The count of three growing modes of solution 2 (five with the two shifts)
needs criterion (★★) of §2: a bound below 1 on the head's resolvent applied to the cut. With the certificate's radius
for H2 and the proved decay 0.80 for H3 (no unproved hypothesis added) its left side is **7.3e-2 at J = 68, N = 91**,
6.6e-3 at J = 72, N = 101 and 1.6e-3 at J = 80, N = 101, against 1 allowed (the old note: 3.5e-11 against 2.3e-11, at
its best J = 126). The smallest head with a factor 10 to spare is **J = 68 with N = 91** (J = 64 gives 1.4, N = 86 gives
1.00). The floors are the harmonics beyond N (4.9e-2 at N = 91, 1.2e-4 at 101) and the data slack (2.2e-4). What stays
open is arithmetic (§6): the head's monodromy must be known to 6.9e-14 in norm (float64 gives 1e-9, 128 bits suffice).
Solution 1 (three modes certified elsewhere) passes the cut at J = 48 with a hypothetical relative slack 1e-14, and
fails with its stored radius (§4). Every number is float64 *numerical evidence*; the count stays so until §6 is done.

## 1. What is shared, what is new

Shared with `mode_second.py` and `mode_tail.py` (imported, not edited): the centre `centre_36_m131.json`, the matrices
`lam_nu` (written from the equations), the weighted log norm of the whole system with its cell allowances (`profile_mu`,
Lemma 2 of the tail note), its entry majorants `cut_matrix` for the harmonics beyond N, and the wrapping of H2 and H3 of
the review's `sens`. New: Lemmas 1 to 6, the criterion, the head's monodromy (own Magnus steps). Not independent of the
tail note's log norm.

## 2. The lemmas (y′ = A(θ) y, A = (−D + C(θ))/ω, layers j, head j ≤ J, tail j > J, circle |z| = r = e^(−0.1π/ω) = 0.92793)

**Lemma 1 (one entry).** Layer J + 1 enters the head only through the entry k_J ← h_(J+1), which is s_J/ω in the scaling
k/s_j, constant in θ (c₀ = 1). So A_ht = b e_(k_J) e_(h_(J+1))ᵀ, b = s_J/ω (18.2 at J = 80). *Proof:* h_j takes from
k_j′ and h_j′ only for j′ ≤ j (products of fields, power j′ → j ≥ j′), k_j takes c h at power j + 1. *Checked* by
`check`, against `lam_nu` at J = 12 and 30: the scaled entry is s_J, no other harmonic, nothing else in column J + 1, no
entry from a higher layer but k_j ← h_(j+1) (exit 0; `--mutate=wrongb` exit 1).

**Lemma 2 (the cut).** With Φ_J the head's own propagator, M_J = Φ_J(π, 0), g(s) = Φ_J(π, s) e_(k_J), and the rows
ρ_h(s) = e_(h_(J+1))ᵀ Φ_th(s, 0), ρ_t(s) = e_(h_(J+1))ᵀ Φ_tt(s, 0) of the whole system's propagator, E_hh = b ∫ g ρ_h
ds, E_ht = b ∫ g ρ_t ds, E_th = P_t Φ_h(π, 0), E_tt = P_t Φ_t(π, 0). *Proof:* variation of constants on y_h′ = A_hh y_h
+ A_ht y_t. By Lemma 2 of the tail note (z = Wy, tail rows weight e^(a(s)(J+1)), a from 0 to a_f), all four rows have
norm at most F(s) = exp(−a(s)(J+1) + ∫₀^s μ), and ε_th = ε_tt = F(π).

**Lemma 3 (criterion).** Let M₀ = M̃_J ⊕ 0 (M̃_J the computed head) and E = M − M₀. If for every |z| = r the matrix of
block norms [[a₁₁, a₁₂], [a₂₁, a₂₂]] of (z − M₀)⁻¹E has spectral radius below 1, then M and M₀ have the same number of
eigenvalues outside the circle (Lemma 1 of the tail note: z − M₀ − tE = (z − M₀)(1 − t(z − M₀)⁻¹E), invertible for t ∈
[0, 1]). With a₂₁ = ε_th/r, a₂₂ = ε_tt/r, a₁₁ = a₁ + a_Δ + a_dat and a₁₂ ≤ a₁₁ the condition is

```math
(\star\star)\qquad a_{11}\Bigl(1 + \frac{a_{21}}{1 - a_{22}}\Bigr) < 1,\qquad a_1 = b \int_0^\pi \sup_z |R(z)\,g(s)|\, F(s)\, ds,\quad R = (z - \tilde M_J)^{-1}.
```

a₁₂ has the same three parts as a₁₁: the harmonics beyond N and the data slack also act on Φ_ht(s, 0), the head's part
of a solution started in the tail, whose rows are at most the coupling part of Lemma 5's bound for Φ_hh(s, 0).

No weighted norm, no splitting of modes: the pair 2.207 ± 1.187 i is just two of the five multipliers outside (F4).

**Lemma 4 (R on the whole circle, no nodes in z).** Order the Schur form of M̃_J = Q T Qᴴ with the sd eigenvalues
outside the circle first, T11 (sd × sd), T22, and X solving T11 X − X T22 = T12. Then
(z − M̃_J)⁻¹ = Q [[R11, R11 X − X R22], [0, R22]] Qᴴ with R11 = (z − T11)⁻¹, R22 = (z − T22)⁻¹, so for x = Q(x1, x2)
|R x| ≤ |R11 (x1 + X x2)| + |X u| + |u|, u = R22 x2 = Σ_k z^−(k+1) T22^k x2. R11 has the five poles of T11 = V diag V⁻¹, so
|R11 y| ≤ Σ_i |v_i| |(V⁻¹y)_i| / (|w_i| − r) on the whole circle. The series is summed to 2K₀ terms by moduli and the rest by
|T22^K₀| r^−K₀ = θ < 1 and the same for |X T22^i| (R22 ≤ 9.0e9, |X R22| ≤ 1.36e12 at J = 80). All bounds hold for every z
on the circle. Against 96 sampled values (`rescheck`): columns of R at J = 80 within 1.0 to 1.7 of the sampled maximum,
and
|R| ≤ **1.46e12** against 1.29e12 (the triple product R11 T12 R22 gave 1e16).

**Lemma 5 (cells in s).** For a cell [s_k, s_k+1] of the 400, R Φ_J(π, s) = R Ψ(s_k+1) Φ_J(s_k+1, s), Ψ(s) = Φ_J(π, s)
computed backward, and |Φ_J(s′, s)| ≤ Wm = exp(h |A|) entrywise (Dyson series, |A| the majorant Σ_ν |C_ν| + diag D, per
ω). So the column bounds cb of R Ψ(s_k+1) give |R g| ≤ cb · Wm[:, k_J] on the whole cell; F is bounded on a cell by its
value at the left end times e^(μ⁺h). The rows of Φ_hh(s, 0) for s in the cell are at most Wm (ρ̃ + η)(s_k) + b h F |Wm
e_(k_J)|: ρ̃ the computed row norms at s_k, the last term what enters inside the cell, and η what the computed head
leaves out. η is the coupling through the one entry, bounded by b ∫ |Φ_J(s_m, r) e_(k_J)| F dr on the cells (the top 8
layers by columns, the rest by e^I₀J), plus the harmonics beyond N and the data slack, e^(I₀J + I₀) π |δA| with e^I₀ the
bound of the whole system's propagator.

**Lemma 6 (harmonics and data).** M_J(true) − M̃_J = ∫ Φ̃_J(π, s) δA(s) Φ_hh(s, 0) ds with δA the entries beyond N (the
majorant matrix B_Δ of `cut_matrix`) and the data slack (SL, the certificate's radius 1.37e-20 flat in the power). Then
a_Δ + a_dat ≤ Σ_cells h cᵀ (B_Δ + SL)(ρ̃ + η), c = cb Wm over all columns of R Ψ, which meets the head's low powers,
where c is 1e15, only through entries of B_Δ that are 2e-25 there (N = 121), and not through |R| ≈ 1.5e12 whole.

## 3. Numbers, solution 2 (`data/mode_cut.csv`, H2 = radius 1.37e-20, H3 = 0.80 with a_f = 0.2, tail times 2e4, K = 400, κ = 1e-4 where no radius)

Left side of (★★), the circle count 5 at every row (|R|sup = 1.46e12; the J = 80 head has |M| = 4442.59):

| J | a₁ | ε_th | N = 86 | N = 91 | N = 96 | N = 101 | N = 121 |
|---|---|---|---|---|---|---|---|
| 56 | 1.4e4 | 1.1e-1 | - | 1.6e4 | - | 1.6e4 | 1.6e4 |
| 64 | 1.3 | 2.3e-2 | - | 1.4 | - | 1.4 | 1.4 |
| 68 | 2.3e-2 | 1.0e-2 | 1.00 | **7.3e-2** | 2.6e-2 | 2.4e-2 | - |
| 72 | 6.3e-3 | 4.6e-3 | 0.98 | 5.6e-2 | 9.0e-3 | 6.6e-3 | 6.5e-3 |
| 80 | 1.2e-3 | 9.3e-4 | 0.97 | 5.0e-2 | 3.9e-3 | 1.6e-3 | 1.5e-3 |
| 96 | 4.9e-5 | 3.8e-5 | - | 4.9e-2 | - | 3.9e-4 | 2.7e-4 |
| 112 | 2.0e-6 | 1.6e-6 | - | 4.9e-2 | - | 3.4e-4 | 2.2e-4 |
| 126 | 1.2e-7 | 9.5e-8 | - | 4.9e-2 | - | 3.4e-4 | 2.2e-4 |

Parts at J = 80: a₁ = 1.2e-3 (1.3 ε_th: |R g| is 1.08 at s = π, 1.9e-2 at π − 0.16, 1.7e-7 at π − 0.8 and 3e-11 at π/2),
a_Δ = 4.9e-2 (N = 91), 2.4e-3 (96), 1.2e-4 (101), 3.0e-7 (111), 7.5e-10 (121), a_dat = 2.2e-4 at every J. a₁/ε_th grows
from 1.4 at J = 72 to 57 at 64 and 1.2e5 at 56: g reaches the modes' powers, where |R| is 1e12. a_f = 0.2 costs ε_th
(0.3 with the unproved Q gives 2.1e-6 at J = 80). Cells K = 200, 400, 600: a₁ = 1.1e-2, 6.3e-3, 5.3e-3 at J = 72.
Smallest J with a factor 10 to spare (left side ≤ 0.1): **68**; smallest N: **91**.

## 4. Solution 1 (test; `centre` inf130.json, ρ = 41/1024, three outside; fields fall by 0.59, a_f = 0.3, Q = 0.70 unproved)

With the relative slack κ = 1e-14 (hypothesis, not a certificate): left side 1.1e-3 at J = 48, 5.9e-4 at 56, 5.6e-4 at
64 for every N ≥ 81 (a₁ = 5.8e-4, 3.6e-5, 3.1e-6; a_Δ ≤ 6e-9); J = 40 gives 3.5, J = 32 1.5e4. With κ = 1e-10, a_dat =
5.5 fails. With the first note's radius 2.15e-15 the tail's Schur step fails (the slack is 1e14 times the fields at
power 130).

## 5. Controls (solution 2 centre; each `--mutate=` exits 1 where the plain command exits 0)

| command | what it does | exit |
|---|---|---|
| `selftest` | planted systems (L = 30, 2 outside the circle, the real structure): bound ≥ true \|E_hh\|, \|E_ht\|, sup\|R E_hh\|, sup\|(z − M₀)⁻¹E\|; with the true tail row in F the bound is 1.4 to 1.5 times the truth (with the log norm 8e2 to 9e3) | 0 |
| `selftest --mutate=shrink`, `--mutate=nosuper` | bounds × 1e-3; the entry k_J ← h_(J+1) left out | 1, 1 |
| `rescheck CENTRE` | Lemma 4: column bounds of R Ψ(s) at five s and \|R\| against 96 values of z: 1.00 to 1.66 times the sampled maximum, \|R\| 1.457e12 against 1.287e12 | 0 |
| `rescheck --mutate=halve` | bounds halved | 1 |
| `plant CENTRE --J=80 --N=60` | mode_margin_check's change (5.06e-11, the smallest that reaches the circle) planted: multipliers outside 5, 5, 6, 7 at 0.5, 1, 1.5, −1.5 times; bound ≥ 1 and ≥ the true sup\|R E\| each time | 0 |
| `plant --mutate=noresolvent` | R replaced by 1/r: the bound is 5e-11 and accepts | 1 |
| `blocks` (J = 120 against J₀ = 40 … 64) | see below | 0 |
| `blocks --mutate=shrink`, `--mutate=nosuper` | bounds × 1e-7; the entry left out (the integral of Lemma 2 is 0) | 1, 1 |

Blocks, old hypotheses (a_f 0.3, Q 0.7, κ 1e-4): measured \|E_hh\| 1.8e-5, 7.8e-7, 3.4e-8, 1.4e-9 at J₀ = 40, 48, 56, 64
(the review's values); b ∫ g ρ_h of Lemma 2, from the J = 120 system's own Φ_th, reproduces them to 0.7, 0.9, 1.2, 1.4
%; the new plain bound 0.56, 4.7e-2, 4.1e-3, 3.6e-4 is above every measured \|E_hh\|, \|E_ht\|, 15 to 20 times below the
old one (11, 0.83, 6.7e-2, 5.6e-3) and still 3e4 to 2.5e5 above the measured value: what is left is the log norm of the
tail rows (ε_th 2.5e-4 against the measured 6.6e-9 at J₀ = 64). Measured sup \|R E_hh\|: 2.3e6, 3.8e3, 1.5, then 1.3e-3
at J₀ = 64 … 80, which is float64 noise times \|R\| (unresolved): the true criterion already fails at J₀ = 56. Proved
hypotheses (a_f 0.2): J₀ = 68, 72, 80: measured \|E_hh\| 2.1e-10, 6.2e-11, 3.7e-12 (the last is noise), plain bound
1.3e-2, 5.8e-3, 1.1e-3, a₁ 2.3e-2, 6.3e-3, 1.2e-3.

## 6. What a certificate needs

- **The head's monodromy**: error ε_num with |R| ε_num < 0.1, so ε_num ≤ 6.9e-14 in the 2-norm. The float64 Magnus K =
  400 (Richardson) is 1e-9 off, the review's float64 floor is 1.3e-12: 128 bits, with an enclosure of the steps (Taylor
  order 36, h = π/256, N·h = 1.5).
- **Size**: n = 2(J + 1) = 138 (J = 68), 162 (J = 80), 254 (J = 126); 2N + 1 = 183 to 243 harmonic matrices of n²; one
  step keeps 74 matrices (0.06 to 0.15 GB at 128 bits).
- **Time of one step**, python-flint, 128 bits, one thread, order 36 (measured at order 8 and 6, the products at 0.162
  and 0.488 s, extrapolated; `data/mode_cut_cost.csv`): 139 s at J = 80, N = 101 and 412 s at J = 126, N = 121; 256
  steps on 12 threads 0.8 h and 2.4 h. The Schur form, the Sylvester solve and the 400 column bounds (about 150 products
  each) in ball arithmetic: about 0.2 h on 12 threads at J = 80 (from the product time, not run).

## 7. Status of H1 to H4

- H1 (entries, evolution family, compactness): unchanged; the one-entry structure is *checked*; the pair needs no claim.
- H2 (data): used as the radius 1.37e-20 flat in the power (the certificate); open: sums weighted by e^(σ|μ|), σ ≤ 0.6,
  and harmonics above the stored 131 (F5).
- H3 (decay): only the proved 0.80 is used (a_f = 0.2); the unproved 0.70 is not needed.
- H4 (arithmetic): float64 evidence; a certificate needs 128 bits and enclosures for M̃_J, Ψ, the Schur and Sylvester
  bounds and the row norms.
- New: Lemmas 1 to 6 are *proved* for exact arithmetic; the computed matrices and integrals are not enclosed.

## 8. Commands (from the root; CENTRE is `centre_36_m131.json`, OMP_NUM_THREADS=1; profiles take 3 to 5 minutes a head, the run 1 to 5)

    python3 solver/inner_conv/mode_cut.py logprofile CENTRE --Js=68,72,80 --af=0.2 --q=0.8 --abs=1.37e-20 --tailmult=2e4 --kappa=1e-4 --JM=128 --nth=1200 --sigmas=0.05,0.1,0.15,0.2,0.3,0.4,0.5,0.6 --Ns=81,86,91,96,101 --out=CACHE.npz
    python3 solver/inner_conv/mode_cut.py run CENTRE CACHE.npz --Ns=81,86,91,96,101 --label=sol2_new --out=RUN.csv
    python3 solver/inner_conv/mode_cut.py merge solver/inner_conv/data/mode_cut.csv RUN.csv ...    (then selftest | check | rescheck | plant CENTRE)
    python3 solver/inner_conv/mode_cut.py blocks CENTRE CACHE_OLD.npz --J=120 --J0s=40,48,56,64 --old=solver/inner_conv/data/mode_tail.csv --out=solver/inner_conv/data/mode_cut_blocks.csv
    python3 solver/inner_conv/mode_cut.py cost CENTRE --J=80 --N=101 --m=8 --out=solver/inner_conv/data/mode_cut_cost.csv

## 9. In balls: the program of §6 (#361, P13)

Code `solver/inner_conv/mode_cut_ball.py` (python-flint 0.9.0, FLINT 3.6.0: arb, acb, acb_mat), commands in its docstring, one run
`solver/inner_conv/mode_cut_ball.sh`, tables `data/mode_cut_ball.csv` (one row per run) and `data/mode_cut_ball_radius.csv`. Status: the
planted system of row 1 to 3 is **certified** end to end (the count of the whole system agrees with float64 DOP853). For solution 2 every stage has run
in balls, but the full run at J = 80, N = 101 has not been made (cost below): the count 3 + 2 stays *numerical evidence* until it is.

**Lemma T (one Taylor step, proved).** A(θ₀ + t) = Σ a_l t^l, A = (Σ C_ν e^{iνθ} − D)/ω, α_l = Σ_ν ‖C_ν‖ |ν|^l/(l! ω) + [l = 0] max D/ω ≥ ‖a_l‖.
The coefficients of Φ′ = AΦ obey (p + 1)Φ_{p+1} = Σ_{l ≤ p} a_l Φ_{p−l}, so ‖Φ_p‖ ≤ q_p, the coefficients of q = exp ∫α ≥ 0. As every q_p ≥ 0,
q_p ρ^p ≤ q(ρ) ≤ Q(ρ) = exp((ρ(‖C₀‖ + max D) + Σ_{ν≠0} ‖C_ν‖ (e^{|ν|ρ} − 1)/|ν|)/ω), hence for 0 ≤ t ≤ h < ρ
‖Φ(t) − Σ_{p ≤ m} Φ_p t^p‖₂ ≤ Q(ρ)(h/ρ)^{m+1}/(1 − h/ρ), least over ρ = ch. The step is the ball Taylor polynomial plus ±ε in every entry.
**Lemma Q (verified Schur form, proved).** Q is a dyadic matrix (float64 guess, then Newton steps for the invariant subspace and Newton–Schulz steps),
G = QᴴQ − 1 and δ = ‖G‖_F < 1 in balls, B = Qᴴ M̃ Q, T = B with B₂₁ set to 0 (midpoints). Then M̃ = Q T Q⁻¹ + ΔM, ‖ΔM‖ ≤ ε_Q =
‖Q‖‖Q⁻¹‖(‖B − T‖ + δ‖T‖)/(1 − δ) since B_true = (1 + G)⁻¹B. The criterion's head is M̂ = Q T Q⁻¹, exactly block triangular; ε_Q joins the radius of the
monodromy ball in ε_num and enters (★★) as a_num = |R|ε_num (added to a₁₁, and to a₁₂ ≤ a₁₁). T₁₁ (5 × 5): `acb_mat.eig` isolates the eigenvalues and encloses the
eigenvectors, V⁻¹ by ball inversion, |w_i| − r by ball lower bounds. T₂₂: ‖T₂₂^{K₀}‖r^{−K₀} < 1/2 (least of the Frobenius and √(‖·‖₁‖·‖_∞) norms of ball
powers). X₁ solves T₁₁X − XT₂₂ = T₁₂ up to a ball residual: R₁₁T₁₂R₂₂ = R₁₁X̃ − X̃R₂₂ − R₁₁ Res R₂₂, the last term carried. The sums of Lemma 4 are over ball column norms.
**Lemma L (λ_max in balls, proved).** For a Hermitian ball matrix H and a float64 guess V: G = VᴴV − 1, B = VᴴHV, δ = ‖G‖_F < 1. H = SᴴBS, S = V⁻¹ has
squared singular values in [1/(1 + δ), 1/(1 − δ)] (Ostrowski) and λ_max(B) ≤ max B_ii + ‖B − diag B‖₂ (Weyl): λ_max(H) ≤ ℓ/(1 − δ) (ℓ > 0, else ℓ/(1 + δ)).
The Schur step of the tail needs only a number in (d, λ_max(H)]: the Rayleigh quotient B_ii/(1 + δ). The 1280 cells of μ tile [0, π] (asserted).

**Data and trust.** H2's slack is carried once, **in the majorant** (a_dat, and the allowance of the log norm): the balls hold the centre's fields as exact
double-double values (ω to 50 digits) and only their own rounding. Enclosed: fields, matrices, steps, monodromy, Schur form, X₁, T₁₁, T₂₂ powers, column bounds,
rows, η, the Hermitian parts of the log norm. Trusted: FLINT; the float64 majorants of `mode_tail.py` (sequences, tails Dl and d, allowances, B_Δ and SL; nonnegative sums,
factor 1 + 1e-12 each), whose assumption "float64 fields within 1e-10 of the majorant" is checked here against the ball fields (6.3e-17); float64 sums of upper bounds
(factor 1 + 1e-9); numpy/scipy only for guesses. The profile keeps `mode_tail`'s ω − 1e-4 (κ) in the log norm.

| run | result |
|---|---|
| planted L = 24, J = 12, 1 multiplier outside, β = 0.02 | left side 2.0e-3, count 1 = whole system's (DOP853) |
| planted β = 3, 2 outside | left side 0.23, count 2 = whole system's; bounds above the true 4e-9, 1.3e-7 |
| planted β = 300 | refused: head 13 outside, whole system 4 |
| sol. 2, J = 40, N = 101, K = 256 (profile 256 cells) | a₁ 6.121e10 (float64 6.120e10), a_Δ 1.386e-4 (same), a_dat 2.677e-4 (2.676e-4), \|R\| 1.465e12 (1.464e12), ε_th 3.81: refused, 5 outside |
| sol. 2, J = 80, N = 101: ball \|R\| from the float64 monodromy | 1.4572e12 (float64 1.4569e12), K₀ 36, 5 outside (5.21 twice, 4.46, 2.11, 1.00), 15 s |
| sol. 1 with its stored radius 2.15e-15 | the tail's Schur step fails (slack 2e-13 in norm): no (J, N) closes; planted system used instead |

Monodromy radius (K = 256, N = 101, `data/mode_cut_ball_radius.csv`): the largest entry radius is 2.0e7 × the remainder bound of Lemma T where that exceeds 2^−bits, else
(4 to 6)e7 × 2^−bits (J = 20, 30, 40; 64 to 192 bits; orders 24 to 48). At J = 80, K = 256 the bound per step is 3.5e-24 (m = 36), 1.7e-28 (m = 40), 2.5e-37 (m = 48): m = 40 at
96 bits gives about 3e-21 (|R| ε_num about 1e-7), against 6.9e-14 allowed. It grows 1e5 per 10 in J; J = 72, m = 40: 4.2e-30.

Controls (`mode_cut_ball.py controls`: each plain command exits 0, each mutation exits 1): CONTROLS_TABLE

Cost (one core; `mode_cut_ball.sh CENTRE RAW J N 4`, resumable): head 100 s, step 55.7 s (J = 80) and 46.4 s (J = 72) at m = 40, 96 bits, 0.46 GB; 256 steps 4.0 and 3.3 core hours;
Schur form 15 s; column bounds 18.2 s a cell (J = 80): 1.3 core hours; η 0.4; log-norm profile (JM = 128, 2 × 1280 cells, 2.6 s each) 1.9, build 4.5 min.
Total 7.6 (J = 80) and 6.5 (J = 72) core hours: 1.9 and 1.6 hours on 4 processes. Memory PROFILE_GB.
