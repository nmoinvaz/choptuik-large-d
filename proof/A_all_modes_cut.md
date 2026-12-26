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

**State after the gaps of the ball-arithmetic count were closed (sections 7 and 9 to 12; the verdict above and sections
1 to 6 are the first version's, kept for its lemmas and tables).** Left side of (★★) at J = 80, N = 101: **2.46e-3**
(float64 pipeline), against 1.57e-3 in the first version; the review's two missing items (the slack matrix, ω) are in,
and H2 (σ-weighted sums, harmonics above 131, ω), H3 (the decay beyond the stored powers) and H1 (evolution family) are
proved or reduced to named float64 code (§7). The certificate's norm carries no weight in μ and none in the power beyond
ρ^j (§10.1); the budget needs none for the true solution. The count of five stays *conditional* on t5's ball run and on
the trusted float64 code; it is not *certified*.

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

## 7. Status

Status words as in AGENTS.md. *Trusted* names code or a theorem number that is not proved here. The first version of
this section listed H1 to H4 as open or unchanged; they are now as follows.

| item | status | rests on |
|---|---|---|
| Lemmas 1 to 6 (§2), T, Q, L (§9) | *proved*, exact arithmetic | nothing else |
| the head's monodromy, Schur form, X₁, T₂₂ powers, column bounds, rows, η, cells of μ | *enclosed in balls* by `mode_cut_ball.py`; the full run at J = 80, N = 101 is t5's, not made here | FLINT 3.6.0, the float64 majorants below |
| Lemma D (§10.2): only the certificate's plain per-power bound enters | *proved* | the norm of `nk_point.py` (§10.1) |
| Lemma Ω (§10.3): ω in the budget (a_Ω) and in the log norm | *proved* | Lemma D, ω to 50 digits in the steps |
| Lemma H2x (§10.4): a power weight for the true solution, powers ≥ 110 | *proved* from constants computed in float64 (`h2x`): *conditional* on that code | the centre's sums, §11 |
| H3 (§11, Lemma E): the centre's fields beyond the stored powers | *proved*; its float64 values *checked in balls* (`majcheck`) | the centre only |
| H1 (§12): evolution family, compactness, count | *proved* from Tanabe–Sobolevskii, Kato and Riesz–Schauder; constants in float64 (`h1const`); theorem numbers *(unverified)* | γ of §12, the log norm |
| float64 majorants of `mode_tail.py` (series, entries, d, Δ, allowances) | *trusted code*; series, entries and d checked in balls by the review, the extension, the slack series and the slack matrix here | python-flint for the checks |
| the count of five multipliers outside the circle, solution 2, J ≥ 40 | *conditional*: on t5's ball run closing at J = 80, N = 101 with this budget, and on the trusted float64 code; not *certified* | all of the above |

No hypothesis of the first version is left as a hypothesis: H2 (σ-weighted sums, harmonics above 131, ω) is replaced by
Lemmas D, Ω and H2x, H3 by Lemma E, and H1 by §12. What remains is the arithmetic (the full run) and the trusted code.
H4 (arithmetic) is the run itself: the float64 numbers of §3 are *numerical evidence* only.

## 8. Commands (from the root; CENTRE is `centre_36_m131.json`, OMP_NUM_THREADS=1; profiles take 3 to 5 minutes a head, the run 1 to 5)

    python3 solver/inner_conv/mode_cut.py logprofile CENTRE --Js=68,72,80 --af=0.2 --q=0.8 --abs=1.37e-20 --tailmult=2e4 --kappa=1e-4 --JM=128 --nth=1200 --sigmas=0.05,0.1,0.15,0.2,0.3,0.4,0.5,0.6 --Ns=81,86,91,96,101 --out=CACHE.npz
    python3 solver/inner_conv/mode_cut.py run CENTRE CACHE.npz --Ns=81,86,91,96,101 --label=sol2_new --out=RUN.csv
    python3 solver/inner_conv/mode_cut.py merge solver/inner_conv/data/mode_cut.csv RUN.csv ...    (then selftest | check | rescheck | plant CENTRE)
    python3 solver/inner_conv/mode_cut.py blocks CENTRE CACHE_OLD.npz --J=120 --J0s=40,48,56,64 --old=solver/inner_conv/data/mode_tail.csv --out=solver/inner_conv/data/mode_cut_blocks.csv
    python3 solver/inner_conv/mode_cut.py cost CENTRE --J=80 --N=101 --m=8 --out=solver/inner_conv/data/mode_cut_cost.csv

## 9. In balls: the program of §6 (#361, P13)

Code `solver/inner_conv/mode_cut_ball.py` (python-flint 0.9.0, FLINT 3.6.0; commands in its docstring), run
`mode_cut_ball.sh`, tables `data/mode_cut_ball2.csv` (a row per run; the first version's `data/mode_cut_ball.csv` has no
a_om column and is not extended), `data/mode_cut_ball_radius.csv`. This section was rewritten after the review
([A_all_modes_ball_review.md](A_all_modes_ball_review.md)) found two items missing from (★★) and after §10 to §12 closed
the hypotheses. The states of the pieces are in §7. The planted system below is *proved* in balls with float64
allowances (its `lipschitz_allow` takes SVD norms in float64 and adds 10⁻⁹, and its tails are float64): the first
version's "certified end to end" was too strong. For solution 2 every stage has run in balls, but the full run at
J = 80, N = 101 with this budget is t5's: the count is *conditional* on it (§7).

**Lemma T (a Taylor step, proved).** A(θ₀ + t) = Σ a_l t^l, A = (Σ C_ν e^{iνθ} − D)/ω, ‖a_l‖ ≤ α_l = Σ_ν ‖C_ν‖|ν|^l/(l!
ω) + [l = 0] max D/ω. Φ′ = AΦ gives (p + 1)Φ_{p+1} = Σ_{l ≤ p} a_l Φ_{p−l}, so ‖Φ_p‖ ≤ q_p, the coefficients of q = exp
∫α ≥ 0, and q_p ρ^p ≤ Q(ρ) = exp((ρ(‖C₀‖ + max D) + Σ_{ν≠0} ‖C_ν‖(e^{|ν|ρ} − 1)/|ν|)/ω). For 0 ≤ t ≤ h < ρ: ‖Φ(t) − Σ_{p
≤ m} Φ_p t^p‖₂ ≤ Q(ρ)(h/ρ)^{m+1}/(1 − h/ρ), least over ρ = ch. The step is the ball polynomial with ±ε added to every
entry.

**Lemma Q (verified Schur form, proved).** Q a dyadic matrix (float64 guess, Newton steps for the invariant
subspace and for Q Qᴴ = 1), G = QᴴQ − 1, δ = ‖G‖_F < 1, B = Qᴴ M̃ Q, T = B with B₂₁ set to 0 (midpoints): M̃ = Q T Q⁻¹ +
ΔM, ‖ΔM‖ ≤ ε_Q = ‖Q‖‖Q⁻¹‖(‖B − T‖ + δ‖T‖)/(1 − δ) (B_true = (1 + G)⁻¹B). M̂ = Q T Q⁻¹ is the criterion's head, exactly
block triangular; ε_Q joins the monodromy's radius in ε_num, and (★★) gets a_num = |R| ε_num in a₁₁ and a₁₂. T₁₁ (5 ×
5): `acb_mat.eig` isolates the eigenvalues, V⁻¹ by ball inversion, |w_i| − r by ball lower bounds. T₂₂: ‖T₂₂^{K₀}‖
r^{−K₀} < 1/2 from ball powers (least of the Frobenius and √(‖·‖₁‖·‖_∞) norms). X₁ solves T₁₁X − XT₂₂ = T₁₂ up to a ball
residual Res, and R₁₁Res R₂₂ is carried.

**Lemma L (λ_max in balls, proved).** H Hermitian (balls), V a float64 guess,
G = VᴴV − 1, B = VᴴHV, δ = ‖G‖_F < 1: H = SᴴBS, S = V⁻¹ has squared singular values in [1/(1 + δ), 1/(1 − δ)]
(Ostrowski), λ_max(B) ≤ max B_ii + ‖B − diag B‖₂ (Weyl), so λ_max(H) ≤ ℓ/(1 − δ) (ℓ > 0).
The tail's Schur step uses B_ii/(1 + δ).

**What changed in the budget** (the left side of (★★) is a₁₁(1 + a₂₁/(1 − a₂₂)), a₁₁ = a₁ + a_Δ + a_dat + a_Ω + a_num):

- F1, the slack matrix. The first version took max(e₁ − e₀, 0) of two float64 entry matrices. The slack series is 10⁻²⁰
  and the stored sums at low powers are 10⁻⁴ and more, so e₁ = e₀ + 10⁻²⁰ rounds to e₀ and the slack is lost: a_dat
  2.2e-4 was 5 times too small. `entries_delta` makes the matrix from nonnegative terms (no subtraction). Control:
  `slackcheck`, against the exact change of the entry majorants in balls, entry by entry.
- F2, ω: a_Ω, Lemma Ω of §10.3, a line of its own (`aom` in the CSV; the cell sums of `assemble`).
- F3, the cache and the step directory belong to the centre: `profile` stores the sha256 of the centre file and its ω
  string, `run` compares both and refuses a mismatch; the step directory carries `provenance.json` (sha256, ω, J, N, K,
  m, precisions) and `eta.npz` the fingerprint of its inputs.
- H2 and H3 as in §10 and §11: the true solution enters by Lemma D (plain), the weights σ are the centre's, the powers
  beyond the stored ones by Lemma E, the power weight of the slack by Lemma H2x (`--h2env=147:1:0.2231`).

**Numbers** (float64 pipeline, `mode_cut.py run`, K = 400, `data/mode_cut_h2plain.csv`; the ball run at the same (J, N)
is the thing t5 makes and `compare` checks against):

| J | N | a₁ | a_Δ | a_dat | a_Ω | ε_th | left side | outside |
|---|---|---|---|---|---|---|---|---|
| 72 | 91 | 6.27e-3 | 4.88e-2 | 1.11e-3 | 4.38e-6 | 4.62e-3 | **5.65e-2** | 5 |
| 72 | 96 | 6.27e-3 | 2.45e-3 | 1.11e-3 | 4.38e-6 | 4.62e-3 | **9.88e-3** | 5 |
| 72 | 101 | 6.27e-3 | 1.22e-4 | 1.11e-3 | 4.38e-6 | 4.62e-3 | **7.54e-3** | 5 |
| 80 | 91 | 1.23e-3 | 4.88e-2 | 1.11e-3 | 4.13e-6 | 9.33e-4 | **5.12e-2** | 5 |
| 80 | 96 | 1.23e-3 | 2.45e-3 | 1.11e-3 | 4.13e-6 | 9.33e-4 | **4.79e-3** | 5 |
| 80 | 101 | 1.23e-3 | 1.22e-4 | 1.11e-3 | 4.13e-6 | 9.33e-4 | **2.46e-3** | 5 |

The first version at J = 80, N = 101 was 1.57e-3; with F1 alone 2.45e-3 (the review's), with F1, F2, the Z factor of ω,
the extension and the profile at ω as in §10.3, **2.46e-3**. The count is 5 at every row: 5.21 twice, 4.46, 2.11, 1.00
(J = 80). J = 72, N = 101 gives 7.5e-3; N = 96 gives 4.8e-3 (J = 80) and 9.9e-3 (J = 72); N = 91 does not pass the
factor 10 (5e-2). The envelope of Lemma H2x does not move the left side (§10.5), and a_Ω is 4e-6: the review's global
bound for it (6.1e-3) was 1500 times too coarse for the cell sums.

| run in balls | result |
|---|---|
| planted_L24_J12_beta0.02 (J 12, K 64, m 24) | left side 2.01e-3, a₁ 1.08e-3, a_Ω 0, 1 outside, closes 1 |
| planted_L24_J12_beta3.0 (J 12, K 64, m 24) | left side 2.32e-1, a₁ 1.40e-1, a_Ω 0, 2 outside, closes 1 |
| planted_L24_J12_beta300.0 (J 12, K 64, m 24) | left side ∞, a₁ ∞, a_Ω nan, 13 outside, closes 0 |
| planted_L24_J12_beta3.0_domega1e-3 (J 12, K 64, m 24) | left side 2.09e+2, a₁ 1.40e-1, a_Ω 1.26e+2, 2 outside, closes 0 |
| J20_test (J 20, K 64, m 36) | left side ∞, a₁ 3.20e+10, a_Ω 2.68e-7, 10 outside, closes 0 |
| first version, sol. 2, J = 40, N = 101, K = 256 | a₁ 6.121e10 (float64 6.120e10), a_Δ 1.386e-4 (same), a_dat 2.677e-4 (2.676e-4), \|R\| 1.465e12 (1.464e12), ε_th 3.81: refused, 5 outside |
| first version, sol. 2, J = 80, N = 101: \|R\| from the float64 monodromy | 1.4572e12 (float64 1.4569e12), K₀ 36, 5 outside (5.21 twice, 4.46, 2.11, 1.00), 15 s |
| first version, sol. 1 with its stored radius 2.15e-15 | the tail's Schur step fails (slack 2e-13): no (J, N) closes; the planted system stands in |

The planted row with ω changed by 10⁻³ relative is a control and not a closing: its true effect on the head's monodromy
(1.1e-2 in the resolvent norm) is below a_Ω = 1.3e+2, and the left side is above 1 because the change is a thousand
times the size the budget is made for (`planted --domega=1e-3`).

The J = 20 test (a test of the code path, not a claim): `profile` in balls at J = 20 (JM = 128, 128 cells, 2 processes,
607 s) against the float64 profile of `logprofile` at the same settings: ball minus float64 is 4.5e-8 to 2.9e-7 for μ₀,
1.3e-7 to 7.1e-7 for μ₁ (never negative; `--ref`); then `run` at J = 20, N = 41, K = 64, m = 36 in 77 s: 10 multipliers
outside (the review's count for a J = 20 head), |R| 2.04e7 (theirs 2.04e7), a_Ω 2.7e-7, and the left side is infinite
because ε_th = 339 at J = 20 (exit 1, as it must: `data/mode_cut_ball2.csv`, label J20_test)

**Controls** (every plain command exits 0 and its mutation 1; the exit codes are in the task's report;
run from `solver/inner_conv`, CENTRE = `centre_36_m131.json`, P =
`--q=0.8 --abs=1.37e-20 --tailmult=2e4 --kappa=1e-4 --JM=128`):

| command (mode_cut_ball.py or mode_cut.py, first word) | exit | wanted | last line |
|---|---|---|---|
| `planted --L=24 --J=12 --beta=0.02 --K=64 --m=24 --expect=close` | 0 | 0 | PASS planted |
| `planted --L=24 --J=12 --beta=3.0 --K=64 --m=24 --expect=close` | 0 | 0 | PASS planted |
| `planted --L=24 --J=12 --beta=300.0 --K=64 --m=24 --expect=refuse` | 0 | 0 | PASS planted |
| `planted --L=24 --J=12 --beta=3.0 --K=64 --m=24 --domega=1e-3 --expect=close` | 0 | 0 | PASS planted |
| `planted --L=24 --J=12 --beta=3.0 --K=64 --m=24 --domega=1e-3 --expect=close --mutate=noomega` | 1 | 1 | FAIL planted (mutation noomega) |
| `slackcheck CENTRE --JM=40 P` | 0 | 0 | PASS slackcheck |
| `slackcheck CENTRE --JM=40 P --mutate=oldslack` | 1 | 1 | FAIL slackcheck (mutation oldslack) |
| `majcheck CENTRE P` | 0 | 0 | PASS majcheck |
| `majcheck CENTRE P --mutate=maj_half` | 1 | 1 | FAIL majcheck (mutation maj_half) |
| `h2x CENTRE --abs=1.37e-20 --Js=100,110,120 --xs=1.23,1.25 --q=0.8` | 0 | 0 | PASS h2x |
| `h2x CENTRE --abs=1.37e-20 --Js=100,110 --xs=1.23 --q=0.8 --mutate=nogain` | 1 | 1 | FAIL h2x (mutation nogain) |
| `h1const CENTRE P --NUc=90` | 0 | 0 | PASS h1const |
| `h1const CENTRE P --NUc=90 --mutate=h1small` | 1 | 1 | FAIL h1const (mutation h1small) |
| `provcontrols CENTRE` | 0 | 0 | PASS provcontrols |
| `h2xcheck CENTRE --abs=1.37e-20 --q=0.8 --Jmax=200` | 0 | 0 | PASS h2xcheck |
| `h2xcheck CENTRE --abs=1.37e-20 --q=0.8 --Jmax=200 --mutate=shrink` | 1 | 1 | FAIL h2xcheck (mutation shrink) |
| `controls CENTRE` | 0 | 0 | PASS controls |

The first version's controls (`check`, `taylor`, `rescheck`, `plant`, `planted`, `controls`) are unchanged and were run
again: the line of `controls` in the table above (`mode_cut_ball.py controls CENTRE`, the old checks with their
mutations)

Controls (`mode_cut_ball.py controls CENTRE`; every plain command exits 0, its mutation 1; `compare` finds float64's
numbers at or below the bounds at J = 30, 40):

| command | mutation (exit 1) |
|---|---|
| `check` (entries against `lam_nu`); `taylor` (order 12 against 26) | `dropentry` (k_{J−1} ← h_J left out); `norem` (remainder 0) |
| `rescheck` (bounds against 96 values of z); `plant` (a change that moves a multiplier is refused) | `halve`; `noresolvent` |
| `planted` β = 3 (bounds above the truth, counts agree) | `nosuper` (a₁ = 0); `dropcell` (a cell of μ) |


**Reassembly of a finished run** (t5's run of J = 80, N = 101 with the first version's cache `cache_J80.npz` and its
steps `steps_J80_N101/`): the steps, `M.txt`, `rows.npz` and `cb_*.npz` do not depend on the profile, so they are kept;
the profile (about 1.9 core hours at J = 80, 30 minutes on 4 processes) and `eta.npz` (0.4 core hours) are made again.

```
cd solver/inner_conv
ADOPT=1 ./mode_cut_ball.sh CENTRE RAW 80 101 4
```

`ADOPT=1` states that the old steps are of this centre and of (J, N, K, m, prec, sprec) = (80, 101, 256, 40, 128, 96),
the script's defaults, and writes `RAW/steps_J80_N101/provenance.json`; without it `run` refuses a directory that has
steps and no provenance. The new cache is `RAW/cache2_J80.npz` (the old one is refused: it has no centre id), the log
`RAW/run2_J80_N101.log` and the row goes to `data/mode_cut_ball2.csv`. The same by hand:

```
python3 mode_cut_ball.py profile CENTRE --Js=80 --JM=128 --NUc=90 --nth=1280 --af=0.2 --q=0.8 --abs=1.37e-20 --tailmult=2e4 --kappa=1e-4 \
    --sigmas=0.05,0.1,0.15,0.2,0.3,0.4,0.5,0.6 --Ns=101 --h2=plain --h3=extend --h2env=147:1:0.2231 --pprec=96 --procs=4 --out=RAW/cache2_J80.npz
python3 mode_cut_ball.py run CENTRE --J=80 --N=101 --K=256 --m=40 --prec=128 --sprec=96 --procs=4 --want=5 --cache=RAW/cache2_J80.npz \
    --dir=RAW/steps_J80_N101 --adopt=1 --csv=data/mode_cut_ball2.csv --label=sol2_cert
```

The exit code is 0 when the left side is below 1 and the count is 5. Tested at J = 20 on the directory of the test above
(the task's report): a second run with the same cache reuses everything (9 s against 77 s); with
`provenance.json` removed `run` prints `REFUSED: the step directory … has steps and no provenance.json: pass --adopt=1`
and exits 1; with `--adopt=1` and a cache whose μ₁ differs by 10⁻⁹ it keeps `M.txt` and the column bounds and makes
`eta.npz` again (its time stamp changes, 11 s).

**Trust.** Enclosed in balls: the fields of the centre (ω to 50 digits), the head's matrices, steps, monodromy, Schur
form, X₁, T₂₂ powers, column bounds, rows, η, the cells of μ (1280, tiling [0, π], asserted). Checked in balls against
the float64 values: the series, entries and Gershgorin d of `mode_tail.py` (the review), the tail extension and the
slack series (`majcheck`), the slack matrix (`slackcheck`). Trusted, not checked in balls: the float64 sums of
nonnegative terms of `mode_tail.py` that make Δ and the allowances (the tail's Schur step takes their SVD norms in
float64 and adds 10⁻⁹), the float64 sums of bounds made here (factor 1 + 10⁻⁹), the constants of `h2x` and `h1const`,
numpy/scipy for guesses that are then verified, FLINT. The premise of `sequences` ("the stored float64 fields are within
10⁻¹⁰ of the cancellation-free majorant") is checked against the ball fields in `profile` (6.3×10⁻¹⁷). The theorem
numbers of §12 are *(unverified)*.

Monodromy radius (`data/mode_cut_ball_radius.csv`, K = 256): the largest entry radius is 2.0e7 × the remainder bound
where that exceeds 2^−bits, else (4 to 6)e7 × 2^−bits (J = 20, 30, 40; 64 to 192 bits; m = 24 to 48). At J = 80 the
bound is 3.5e-24 (m = 36), 1.7e-28 (m = 40), 2.5e-37 (m = 48), growing 1e5 per 10 in J. One step at m = 40, 96 bits has
radius 6.7e-28 (rounding; order 54 the same, and the two balls overlap), so M's radius is about 1.3e-20: |R|ε_num about
1e-6 (the Frobenius radius is 15 to 30 times the largest entry's), against 6.9e-14 allowed.

Cost (one core, `mode_cut_ball.sh CENTRE RAW J N 4`, resumable): a step 55.7 s (J = 80) and 46.4 s (J = 72) at m = 40,
96 bits, 0.5 GB; 256 steps 4.0 and 3.3 core hours; Schur form 15 s; column bounds 18.2 s a cell (1.3 core hours at J =
80); η 0.4; profile (JM = 128, 2 × 1280 cells at 2.6 s, build 4.5 min) 1.9: in all 7.6 (J = 80) and 6.5 (J = 72) core
hours, 1.9 and 1.6 hours on 4 processes. Reassembling a finished run costs the profile and η only (2.3 core hours).
Memory: 1.7 GB for the profile (4 workers, PSS), about 2 GB for the cells.

## 10. The data of (★★): what the certificate gives, and what the budget takes (H2)

**10.1 The certificate's norm.** The certificate of solution 2 is `nk_point.py` at ρ = 1/36 on `centre_36_m131.json`
(160 bits; [A_all_second_nk.md](A_all_second_nk.md) §8, "The join with `nk_point.py`"). Its norm is ‖f‖ = Σ|f_(j,μ)| ρ^j
on the scaled coefficients, plus |ω|: ℓ¹ over every power and every odd harmonic, with no weight in μ and none in j
beyond ρ^j ([A_all.md](A_all.md) §3; the κ of [A_all_second.md](A_all_second.md) §3 weight only the rows of c). The
solution (Y*, ω*) of the original problem is its zero, and ‖Y* − Ȳ‖ + |ω* − ω̄| ≤ r_t = 1.37×10⁻²⁰. So the certificate
carries, for every power j,

```math
\sum_\mu |Y^*_{(j,\mu)} - \bar Y_{(j,\mu)}|\,\rho^j \;\le\; r_t, \qquad |\omega^* - \bar\omega| \;\le\; r_t ,
```

and nothing in e^(σ|μ|) or x^j. Sections 3 to 9 of the first version used r_t for sums weighted by e^(σ|μ|) (σ ≤ 0.75),
at every harmonic including those above the stored 131, and as a relative error beyond the stored powers; the task text
of P13 expected weights over powers and harmonics in the norm. The norm has neither. The largest σ the certificate
carries is 0 and its largest power weight is x = 1. This section shows that (★★) needs no σ > 0 for the true solution
(Lemma D), puts ω in the budget (Lemma Ω), and gets a weight in the power for the powers from 110 on (Lemma H2x).

**10.2 Lemma D (the true fields against the centre's).** Ȳ is a polynomial in u of degree 130 with harmonics up to 131.
Its fields c̄ = exp(¼∫Ȳ²), W̄ = c̄Ȳ, Z̄ = B(W̄), Ḡ = c̄Z̄ are exact functions of it (all powers, all harmonics). For a
series f write s^σ_j(f) = Σ_μ |f_(j,μ)| e^(σ|μ|) (scaled coefficients; s⁰ is the plain sum). Since |μ + μ′| ≤ |μ| +
|μ′|, s^σ(fg) ≤ s^σ(f) ∗ s^σ(g), the convolution in j. An entry of the head's matrix is a sum of products of the fields
as functions of θ, and the sup over θ of a product is at most the product of the sums of moduli of the Fourier
coefficients: this is what `mode_tail.entries` computes from nonnegative sequences (Lemma 1 of the tail note, checked in
balls by the review).

**Lemma D.** Let A*(θ) be the head matrix of the true solution and Ā_N(θ) that of the centre with the harmonics
|ν| ≤ N. For every θ and every entry, |A*(θ) − Ā_N(θ)| ≤ B_Δ(N) + SL + Ω, where

- B_Δ(N) = e^(−σ(N+1)) · entries(s^σ(centre)), the least over the σ of the run: the centre's harmonics above N;
- SL = entries(s⁰ + Dl) − entries(s⁰), made by `entries_delta` from nonnegative terms, with Dl the sequences that
  bound the true fields against the centre's: Dl^Y_j ≥ s⁰_j(Y* − Ȳ); then c* − c̄ = c̄ (exp(¼∫(Y*² − Ȳ²)) − 1) gives
  Dl^c, δW = δc Y* + c̄ δY gives Dl^W, δZ = B_ω*(δW) + (B_ω* − B_ω̄)W̄ with |B_ω* − B_ω̄| ≤ r_t/(ρ ω_lo) per
  coefficient gives Dl^Z, and δG = δc Z* + c̄ δZ gives Dl^G (all nonnegative convolutions of the centre's sums and Dl);
- Ω: Lemma Ω below.

*Proof.* A* − Ā_N = (Ā − Ā_N) + (A* − Ā). The first is the centre's own Fourier tail above N: its entries are at most
Σ_(|ν|>N) |C_ν| ≤ e^(−σ(N+1)) Σ_ν |C_ν| e^(σ|ν|), and the last sum is the entry made from s^σ of the centre's
sequences (the harmonics of the fields above the stored 215 are bounded by the Chernoff step of `sequences`, whose
premise is the centre's own algebra at σ + 0.15). The second is a polynomial in the differences: each entry is linear
in c and bilinear in (G, Y) and (W, Y), so P(S + δ) − P(S) is P(δ; c) + Gδ_Y + δ_G Y + δ_G δ_Y, and its sup over θ is
bounded by the same expression of the s⁰ of the differences, with all harmonics of δ in it, plain. The formulas for Dl
are the identities c = exp(¼∫Y²), W = cY, Z = B(W), G = cZ, subtracted, with |B| ≤ 1/ρ and the bound of B_ω* − B_ω̄ from
|1/(2j′+iμω*) − 1/(2j′+iμω̄)| = |μ||ω* − ω̄| / (|2j′+iμω*||2j′+iμω̄|) ≤ |ω* − ω̄| / (2j′ ω_lo). ∎

So no σ-weighted sum of the true solution enters (★★). The weights e^(σ|μ|) multiply the centre's own coefficients
only, and the true solution's harmonics above 131 are in SL, plain. This removes the open item "H2 for sums weighted by
e^(σ|μ|), and for harmonics above 131".

**10.3 Lemma Ω (ω).** ω* enters in three places.

- The explicit factor: A = (C(θ) − D) u with u = 1/ω is linear in u, and |u* − ū| ≤ r_t / ω_lo². So A* gets Δu (C − D),
  of modulus at most (r_t/ω_lo²)(entries(s⁰) + D) entrywise. This matrix is added to SL in the cells' sums as its own
  line a_Ω in (★★) (`slo_J` of the cache; `assemble` sums it separately). A global bound for the same quantity is the
  review's: π|Δu|(Σ‖C_ν‖ + max D) e^(I0J) |R| ≤ 6.1e-3. The cell sums give **3.1e-6** at J = 80 and 4.4e-6 at J = 72
  (§9): the global bound multiplies e^(I0J) = 6e3 and is not needed.
- The fields: Z = B_ω W is in Lemma D (δZ), and so is G.
- The log norm of the whole system. The first version computed the profile at ω − 1e-4 and called it conservative
  because μ rises with 1/ω; that holds for the head block only in the sense of convexity (λ_max(uH₁ + H₂) is convex in
  u), and it fails for the tail's Gershgorin bound d, which falls with 1/ω. Here the profile is computed at
  ω_lo = ω(1 − 5×10⁻¹⁶), below ω* by more than the float64 rounding of ω (4.4×10⁻¹⁶) and r_t together. The head block at
  another ω′ with |ω′ − ω_lo| ≤ 3×10⁻¹⁵ + r_t differs by Ω (that radius), and the matrix of Ω, weighted as the other
  entries, is in the allowance of the profile (Weyl: λ_max(H + E) ≤ λ_max(H) + ‖E‖₂). The tail's d is taken at
  ω_hi = ω(1 + 5×10⁻¹⁶) and its coupling Δ at ω_lo: d(u) is affine in u with the slope of the maximizing row (negative
  where d is attained) and Δ is quadratic in u, so each is largest at an end of the interval. The ball profile uses
  ω_lo as an exact dyadic and the head's steps use ω to 50 digits, so a_Ω is the only place where ω* − ω̄ enters the
  monodromy.

**10.4 Lemma H2x (a power weight for the true solution, powers ≥ J).** The tail's Gershgorin bound d weights the series
by e^(a j) with a up to a_f = 0.2 (`tail_terms`, the sums `ga`), so it needs Σ_j s⁰_j(δ) e^(0.2 j) over the powers up to
800. The plain bound r_t at every power gives e^(0.2·800) r_t = 10⁵⁰ (the profile fails: I1 = ∞, tail not sound, §9).
The first version had a relative error 10⁻⁴ of the stored series, which at powers beyond 130 is 10⁻²⁵ and has no source.

*Statement.* Let x be a weight with x > e^(a_f), J a power, and ‖f‖_x = Σ|f_(j,μ)| x^j on the scaled coefficients.
Let the constants of `mode_cut.py h2x` (below) satisfy q_L < 1 and θ_hh < 1, at the weight x and at x = 1. Then

```math
\sum_{j \ge J}\sum_\mu |Y^*_{(j,\mu)} - \bar Y_{(j,\mu)}|\, x^j \;\le\; s, \qquad\text{so}\qquad s^0_j(Y^* - \bar Y) \le \min(r_t,\; s\, x^{-j})\ \ (j \ge J),
```

with s given in step (d).

*Proof.* Notation as in A_all_second.md §2 at D = ∞, e = 0: T_ω(Y) = A_ω(c B_ω(c Y)), c = c(Y) = 1 + ¼C(Y²c) (the
Volterra solution), (Af)_(j,μ) = f_(j,μ)/(2j+1+iμω), B lowers the power by one with the factor 2j′/(2j′+iμω)/ρ, (Cf)_p =
(ρ/p) f_(p−1). For real ω > 0: |A| ≤ 1/(2j+1) on row j, |B| ≤ 1/ρ, and in ‖·‖_x (an algebra: ‖fg‖_x ≤ ‖f‖_x‖g‖_x):
‖Bf‖_x ≤ ‖f‖_x/(ρx), ‖(Af)_(rows ≥ p)‖_x ≤ ‖f‖_x/(2p+1), ‖(Cf)_(rows ≥ p)‖_x ≤ ρx‖f‖_x/p. (Y*, ω*) satisfies Y* =
T_ω*(Y*) with c = c(Y*) (the Lemma "original problem" of A_all_second.md §7). The weighted ball is B = {Y : Y_(j<J) =
Y*_(j<J), ‖Y_(≥J) − Ȳ_(≥J)‖_x ≤ s_b}, and Θ(Y_(≥J)) = (T_ω*(Y))_(rows ≥ J) with the low part fixed.

(a) *Lipschitz constant of Θ.* Y, Y′ in B, d = Y − Y′ (rows ≥ J), e = c − c′. Subtracting the Volterra equations,
(1 − L_Y′) e = ¼C((Y + Y′) d c) with L_Y′ f = ¼C(Y′²f). The right side has rows ≥ J + 1, and on such rows
‖L_Y′ f‖_x ≤ q_L ‖f‖_x, q_L = ρx N_Y² / (4(J+2)), so ‖e‖_x ≤ κ_h ‖d‖_x with κ_h = (1 − q_L)⁻¹ (ρx/(4(J+1)))·2N_Y·N_c.
Here N_Y ≥ ‖Y‖_x on B, N_c ≥ ‖c‖_x on B, N_Z ≥ ‖Z‖_x on B (Z = B(cY)). Then cY − c′Y′ = eY + c′d, Z − Z′ = B(eY + c′d),
cZ − c′Z′ = eZ + c′(Z − Z′), and the rows ≥ J of A(·) gain 1/(2J+1):

```math
\theta_{hh} = \frac{1}{2J+1}\Big[\kappa_h N_Z + \frac{N_c(\kappa_h N_Y + N_c)}{\rho x}\Big], \qquad \|\Theta(Y) - \Theta(Y')\|_x \le \theta_{hh}\|Y - Y'\|_x .
```

The same with a difference d in the low rows (< J) has no gain in C and uses the resolvent bound ‖(1 − L_Y′)⁻¹‖_x ≤
C_maj(x) (the majorant exp(¼ρ ∫₀^x Y_maj²), since ∫₀^x a e^(∫_s^x a) ds = e^(∫₀^x a) − 1): κ_l = C_maj (ρx/4) 2N_Y N_c,
and θ_low = (1/(2J+1))[κ_l N_Z + N_c(κ_l N_Y + N_c)/(ρx)], so ‖Θ_(Y_low)(Y_h) − Θ_(Y′_low)(Y_h)‖_x ≤ θ_low ‖Y_low −
Y′_low‖_x.

(b) *The norms on B.* N_Y = ‖Ȳ‖_x + s_b + s_l, N_c = ‖c̄‖_x + ε_c, N_Z = ‖Z̄‖_x + (ε_c N_Y + ‖c̄‖_x(s_b + s_l))/(ρx),
with s_l = x^(J−1) r_t ≥ ‖Y*_(<J) − Ȳ_(<J)‖_x (the plain bound r_t, weights ≤ x^(J−1)) and ε_c = C_maj² (ρx/4)·2N_Y·(s_b
+ s_l) from the same identity for c − c̄. ‖Ȳ‖_x, ‖c̄‖_x, ‖Z̄‖_x are sums over the centre's powers (the stored window,
then the extension of §11; both are upper bounds) and C_maj the integral majorant of the polynomial Ȳ.

(c) *Self-map and the radius.* Θ_(Y*_low)(Ȳ_h) − Ȳ_h = (Θ_(Y*_low) − Θ_(Ȳ_low)) applied at Ȳ_h + (T_ω̄(Ȳ) − Ȳ)_(≥J) +
(T_ω* − T_ω̄)(Ȳ)_(≥J). Its norm is at most θ_low s_l + F_J + F_ω. F_J is the centre's residual in the rows ≥ J: for J ≤
j ≤ 128 the stored harmonics of |Ȳ − A Ḡ| plus the allowance (1e-10 of the majorant of G, the harmonics beyond the
stored ones, and 10⁻¹⁵ Y_j), for the rows 129 to 130 Y_j + G_j/(2j+1) and for j > 130 (where Ȳ = 0) Σ x^j G_j/(2j+1), G
from §11. F_ω is the change of T under ω* − ω̄ (a relative change |ω* − ω̄|/ω_lo of each factor A, B) and is 10⁻¹⁹. The
ball is mapped into itself when θ_hh s_b + θ_low s_l + F_J + F_ω ≤ s_b, so s_b = s = (θ_low s_l + F_J + F_ω)/(1 − θ_hh)
(the program iterates, since N depend on s_b).

(d) *Identification.* Θ_(Y*_low) is a θ_hh-contraction of the closed ball of ℓ¹_x (rows ≥ J) around Ȳ_h of radius s,
which it maps into itself: Banach's theorem gives a fixed point Ŷ_h in it. Y*_h is a fixed point of the same map (Y* =
T_ω*(Y*)). At weight 1 the same constants (θ_hh(1) < 1) make Θ a contraction of the plain ball around Ȳ_h of radius s,
which holds both Ŷ_h (‖·‖₁ ≤ ‖·‖_x ≤ s) and Y*_h (‖Y*_h − Ȳ_h‖₁ ≤ r_t ≤ s). A contraction has at most one fixed point in
a convex set, so Ŷ_h = Y*_h and ‖Y*_h − Ȳ_h‖_x ≤ s. For j ≥ J, s⁰_j x^j ≤ ‖·‖_x ≤ s. ∎

*Constants* (`mode_cut.py h2x`, float64 nonnegative sums with the factors of §9; `data/mode_cut_h2x.csv`). The program's
`--h2env=Jb:C:xe` is the envelope s_j = r_t min(1, C e^(−xe (j − Jb))) with C = 1, xe = ln x and Jb = J* = ln(s/r_t)/ln
x, the power from which s x^(−j) is below r_t. With ρ = 1/36 and r_t = 1.37×10⁻²⁰:

| x | J | θ_hh (x) | θ_hh (1) | θ_low | s | J* |
|---|---|---|---|---|---|---|
| 1.230 | 100 | 0.9056 | 0.5507 | 125.1 | 2.23e-7 | 146.9 |
| 1.230 | 110 | 0.8089 | 0.4981 | 113.8 | 1.54e-7 | 145.2 |
| 1.230 | 120 | 0.7307 | 0.4546 | 104.4 | 3.38e-7 | 149.0 |
| 1.230 | 130 | 0.6661 | 0.4181 | 96.37 | 1.63e-6 | 156.6 |
| 1.230 | 140 | 0.6121 | 0.3871 | 89.55 | 9.99e-6 | 165.3 |
| 1.230 | 150 | 0.5671 | 0.3603 | 83.8 | 6.61e-5 | 174.4 |
| 1.250 | 100 | 0.9911 | 0.5507 | 177.1 | 2.07e-5 | 156.6 |
| 1.250 | 110 | 0.8822 | 0.4981 | 160.8 | 2.17e-6 | 146.5 |
| 1.250 | 120 | 0.7952 | 0.4546 | 147.5 | 4.22e-6 | 149.5 |
| 1.250 | 130 | 0.7242 | 0.4181 | 136.4 | 2.21e-5 | 156.9 |
| 1.250 | 140 | 0.6684 | 0.3872 | 127.7 | 1.57e-4 | 165.7 |
| 1.250 | 150 | 0.6532 | 0.3618 | 128.1 | 1.39e-3 | 175.5 |

The rows are those with θ_hh < 1 at x and at 1 and x > e^(0.2) (x = 1.21 is left out: its weight is below e^(0.2)).
**x = 1.25, J = 110** is used: s = 2.17×10⁻⁶, of which the low rows give 8.1×10⁻⁸, the centre's residual in the
rows 110 to 128 7×10⁻¹⁰ and its tail beyond power 130 1.74×10⁻⁷ (the rest is the factor 1/(1 − θ_hh) = 8.5 and the
safety factors); J* = 146.5, so the program's envelope is `--h2env=147:1:0.2231`. With x = 1.25 > e^(0.2) the sums
Σ s_j e^(0.2 j) beyond the envelope fall by e^(−0.023) per power, and the part beyond the stored power 800 is e^(−18)
of the first. x = 1.23 gives J* = 145.2 and the ratio e^(−0.007), whose sum beyond power 800 is half of s, which is not
negligible. The table stops at x = 1.25: at J = 100 θ_hh is already 0.99 there. The control: `--mutate=nogain`
multiplies θ_hh by 2J + 1 (the factor of A dropped), and the command exits 1. The planted truth (`mode_cut.py h2xcheck`,
float64): the fixed point of Θ iterated from the centre (Jmax = 200, harmonics to 215) has
Σ_(j ≥ 110) |Y − Ȳ|_j x^j = 1.7×10⁻⁸ at x = 1.25 and plain norm 1.7×10⁻²¹, below s = 2.17×10⁻⁶ and r_t; with
`--mutate=shrink` (s divided by 10³) it exits 1.

**10.5 What (★★) tolerates.** The envelope only decides whether the tail is sound (d < 0, the Schur step); the left side
does not move with it (2.46e-3 in every row of the scan below that has a sound tail). The scan of the float64 profile at
J = 80, N = 101 (`data/mode_cut_h2scan.csv`): the certificate's r_t flat to power Jb, then s_j = r_t e^(−xe(j − Jb)):

| Jb | xe | tail sound | left side |
|---|---|---|---|
| none (flat r_t) | – | False | ∞ (a_dat nan) |
| 147 | 0.2231 | True | 2.46e-3 (a_dat 1.11e-3) |
| 180 | 0.2231 | True | 2.46e-3 (a_dat 1.11e-3) |
| 200 | 0.2231 | True | 2.46e-3 (a_dat 1.11e-3) |
| 220 | 0.2231 | True | 2.46e-3 (a_dat 1.11e-3) |
| first version's relative form, F1 only | – | True | 2.45e-3 (a_dat 1.10e-3) |
| 147 (the Z factor of ω dropped: a mutation) | 0.2231 | True | 2.46e-3 (a_dat 1.10e-3) |

The flat bound alone (no envelope) fails: the tail is not sound (I1 = ∞), the left side infinite. The envelope the lemma
gives (147) is far inside what the tail tolerates (220 and beyond still sound), so the lemma's constants have room. The
last row is a mutation: without the factor of B_ω in δZ the slack a_dat is 1.10e-3 against 1.11e-3, so that term is
small, and kept.

## 11. H3, proved for the centre: its fields beyond the stored powers

The float64 pipeline takes the sums of Y, c, W, Z, G over the harmonics from the stored fields for the powers
j ≤ lim = 128 (with the rounding of float64 and the harmonics beyond the stored ones added), and the first version
assumed beyond lim a fall of 0.8 per power, times 2×10⁴ (H3). By Lemma D only the centre's own fields are needed, and
the centre is explicit, so the assumption can be replaced by a proof.

**Lemma E.** Let σ ≥ 0, a_j = s^σ_j(c̄) for j ≤ lim (the window: upper bounds), Y_j = s^σ_j(Ȳ) (0 for j > 130, since Ȳ
is a polynomial of degree 130) and E = ½ Y ∗ Y. For j > lim

```math
s^\sigma_j(\bar c) \le \frac{\rho}{2j}\sum_{a<j} E_a\, s^\sigma_{j-1-a}(\bar c), \quad s^\sigma_j(\bar W) \le (\bar c \ast Y)_j, \quad
s^\sigma_j(\bar Z) \le \frac{s^\sigma_{j+1}(\bar W)}{\rho}, \quad s^\sigma_j(\bar G) \le (\bar c \ast \bar Z)_j ,
```

where the sums on the right are of the bounds themselves. *Proof.* c̄ = 1 + ¼C(Ȳ²c̄), so c̄_j = (ρ/4j)(Ȳ²c̄)_(j−1),
which is (ρ/2j) Σ_a E_a c̄_(j−1−a) with E = ½Ȳ² the series of Ȳ² halved. The triangle inequality in a and μ and the
algebra property of s^σ give the first line's inequality for the sums. W̄ = c̄Ȳ and Ḡ = c̄Z̄ are products, and Z̄ =
B(W̄) with
|B| ≤ 1/ρ lowers the power by one. ∎

The recursion starts from the actual window, not from 0, so it keeps the cancellation between powers that a majorant
series loses. `mode_cut.extend_tail` evaluates it in float64 (nonnegative sums, each product times 1 + 10⁻¹²; the last
entry of Z, power 800, is set to its neighbour's value: it is 10⁻¹⁰⁷ and not bounded here), `--h3=extend` is the
default of `logprofile` and `profile`, and `--h3=legacy` is the first version's assumption.

**Against the first version's assumption** (`mode_cut_ball.py majcheck`, `data/mode_cut_ext.csv`): the extension is at
most 1.88e-4 of the assumed value at σ = 0 (worst at power 129; c 1.88e-4, W 9.78e-5, Z 1.84e-4, G 1.36e-4 at 129 and
about 1e-8 at 200: the old assumption was safe by 5000 at its worst power). At σ = 0.6 the extension is 1.19e-5 of it at
power 129, and above it later (2.55e+14 at 200 for c): the weighted sums at σ = 0.6 do not fall by 0.8 per power there,
so that part of the first version's assumption is false. It is unused (below).

**Where σ > 0 enters.** `cut_matrix` uses the centre's sums at σ for the entries of the layers ≤ nb, which reach the
sequences at the powers ≤ nb + 1 (the entry k_j ← h_(j+1) carries c_0, and c_(j+1−j′) the power j + 1). At nb = JM = 128
that is the power 129, one beyond the window, where the extension is 4×10⁻⁶ of the assumption. The tail's sums (`d`, Δ,
the series up to power 800) are at σ = 0. So the false part of the first version's assumption (σ = 0.6 sums falling by
0.8 per power) was never used beyond power 129.

**Checked in balls** (`majcheck`): the recursion and the products of Lemma E, evaluated in balls (100 bits) from the
same float64 window, are at or below the float64 values at every power 129 to 800, for c, W, Z, G at σ = 0 and σ = 0.6:
the largest ball upper end / float64 value is 0.999999999998 (the factor 1 + 10⁻¹² in the floats), and
`--mutate=maj_half` (the floats halved) exits 1. The same command checks the slack series of Lemma D (Dl^c, Dl^W, Dl^Z,
Dl^G with the Z factor of ω) against balls: at most 0.999999999997.


## 12. H1: the evolution family, the monodromy and the count

H1 is the statement that the infinite system y′ = A(θ)y has an evolution family on a Hilbert space, that its
monodromy M = U(π, 0) is a bounded (compact) operator, and that the head-and-tail argument of §2 counts the
eigenvalues of M outside the circle. The proof below uses textbook theorems by name; their hypotheses are checked, with
constants from the centre's sums (float64, `mode_cut.py h1const`). Theorem numbers are from memory of the books and are
*(unverified)*.

**Setting.** X = ℓ² over the layers j ≥ 0 and the two types (h_j, k_j) in the scaled basis of Lemma 1, D = diag(2j+1 on
h_j, 2j+2 on k_j) ≥ 1, D(D) = {y : Dy ∈ X}, A(θ) = (C(θ) − D)/ω on D(D), C(θ) = Σ_ν C_ν e^(iνθ) of the true solution
(Lemma D), θ ∈ [0, π].

**H1.a (C is D^(1/2)-bounded, uniformly in θ).** ‖C(θ)y‖ ≤ γ‖D^(1/2)y‖ for every θ and y ∈ D(D^(1/2)). *Proof.* The
entries are bounded, as functions of θ, by the majorants of Lemma 1 of the tail note, which are convolution kernels in
the layers: h_j ← h_j′ at most b_(j−j′) = (ρ/2)(G ∗ Y)_(j−j′−1); h_j ← k_j′ at most c_(j−j′) s_j′, and
s_j′ = D_(k,j′)^(1/2)/√ρ; k_j ← h_j′ at most s_j(c_m + (ρ/2)(W ∗ Y)_(m−1)) with m = j + 1 − j′ ≥ 0, and
s_j ≤ √(2 D_(h,j′)/ρ) √max(m, 1). Young's inequality for convolutions then gives γ = Σb + ‖c‖₁/√ρ +
√(2/ρ) Σ_m √max(m,1) β_m, with sums of the centre's Y, c, W, G plus the slack of Lemma D (σ = 0). ∎

**H1.b (sectorial, constant domain, Hölder in θ).** From H1.a, for every ε > 0, ‖Cy‖ ≤ ε‖Dy‖ + (γ²/4ε)‖y‖
(since ‖D^(1/2)y‖² ≤ ‖Dy‖‖y‖). So D(A(θ)) = D(D) for all θ, A(θ) is closed (a perturbation of the self-adjoint −D/ω of
relative bound 0: Kato, *Perturbation Theory*, Thm IV.1.1 *(unverified number)*), and for y ∈ D(D)

```math
\mathrm{Re}\langle (D - C)y, y\rangle \ge \tfrac12\|D^{1/2}y\|^2 - \tfrac{\gamma^2}{2}\|y\|^2, \qquad |\mathrm{Im}\langle (D - C)y, y\rangle| \le \gamma\|D^{1/2}y\|\,\|y\|,
```

so the numerical range of D − C lies in the parabola |Im z|² ≤ γ²(2 Re z + γ²), uniformly in θ. A parabola that opens to
the right lies in a sector |arg(z + κ)| ≤ π/4 for κ large (depending on γ only), so the shifted operators ω⁻¹(C − D) − κ
are m-sectorial and generate analytic semigroups with ‖(λ − A(θ))⁻¹‖ ≤ M/(1 + |λ|) on Re λ ≥ κ′ (Kato, Thm V.3.2 and
IX.1.24 *(unverified numbers)*; M, κ′ depend on γ and ω only). The Hölder condition ‖(A(t) − A(s))A(τ)⁻¹‖ ≤ L|t − s|
holds with L = ω⁻¹ Γ ‖D^(1/2)A(τ)⁻¹‖, where Γ = Σ_ν |ν| γ_ν is finite: for the true solution Y* is smooth (A_all.md
Lemma 1: every weight (1 + |μ|)^k), and at the centre Γ ≤ sup_k (1 + k)e^(−σk) · γ(σ) with the sums at σ = 0.05 (below).
And ‖D^(1/2)A(τ)⁻¹‖ is finite by the form bound of the first line.

**H1.c (evolution family).** By the theorem of Tanabe (1960, with the estimate ‖A(t)A(s)⁻¹ − A(τ)A(s)⁻¹‖ ≤ K|t − τ|^μ)
and Sobolevskii (1961) (Pazy, *Semigroups of Linear Operators and Applications to Partial Differential Equations*, Thm
5.6.1 *(unverified number)*) the family A(θ) − κ, θ ∈ [0, π], has a unique evolution system U(t, s), 0 ≤ s ≤ t ≤ π:
strongly continuous in X for t ≥ s, with U(t, t) = 1, U(t, s)U(s, r) = U(t, r), ‖U(t, s)‖ ≤ C, U(t, s)X ⊂ D(D) for t >
s, ∂_t U(t, s) = (A(t) − κ)U(t, s) and ‖A(t)U(t, s)‖ ≤ C/(t − s). The shift by κ multiplies U by e^(κ(t − s)).

**H1.d (the monodromy is compact).** M = U(π, 0) maps X into D(D) with ‖DM‖ ≤ (ω‖A(π)M‖ + K‖M‖)/(1 − ε) (H1.a),
and D has a compact resolvent (D_j → ∞), so D(D) ↪ X is compact. So M is compact: its nonzero spectrum consists of
eigenvalues of finite algebraic multiplicity that can accumulate only at 0 (Riesz–Schauder), and for r > 0 only finitely
many lie in |z| > r.

**H1.e (the log norm, the blocks, the variation of constants).** For y₀ ∈ D(D), y(t) = U(t, 0)y₀ is a classical
solution, and d/dt |W(t)y|² = 2 Re⟨(W′W⁻¹ + W A W⁻¹)Wy, Wy⟩ for the bounded weights W(t) = diag(e^(a(t) min(j, J_c))) of
the profile: bounded above and below, so no domain is lost. The program's μ(θ) is an upper bound of λ_max of the
Hermitian form of W′W⁻¹ + WAW⁻¹ on the finitely supported vectors (the exact block plus the Gershgorin and Schur bounds
of the tail, for every ω in the interval of Lemma Ω), and by continuity in the D^(1/2)-norm it bounds the form on D(D).
So ‖W(t)U(t, s)W(s)⁻¹‖ ≤ exp ∫_s^t μ, which is the bound the tail note's Lemma 2 and §2's Lemma 5 use. The head
components of y satisfy the finite system y_h′ = A_hh y_h + b e_(k_J) e_(h_(J+1))ᵀ y_t (Lemma 1, the one entry) with the
continuous forcing y_t(t) ∈ X, so the variation of constants of Lemma 2 holds for y₀ ∈ D(D) and, both sides being
continuous in y₀ ∈ X, for all y₀.

**H1.f (the count).** M₀ = M̃_J ⊕ 0 has finite rank, E = M − M₀ is bounded, and M_t = M₀ + tE, t ∈ [0, 1]. By Lemma 3
(the Neumann series of the block-norm matrix, in the algebra of bounded operators on X = X_h ⊕ X_t) z − M_t is
invertible on |z| = r for every t, and on |z| = R_big > sup‖M_t‖. Let P(t) = (2πi)⁻¹ (∮_(|z|=R_big) − ∮_(|z|=r))(z −
M_t)⁻¹ dz. It is norm-continuous in t, so rank P(t) is constant on [0, 1] (two projections at distance < 1 have the same
rank). rank P(0) is the number sd of eigenvalues of M̃_J outside the circle with multiplicity. So the spectrum of M in
|z| > r is a finite set of eigenvalues of total multiplicity sd. This needs no compactness; H1.d says only that the
count is of eigenvalues. Gohberg–Sigal (A_all_modes.md Lemma 1) is not used.

*Constants* (`mode_cut.py h1const`, `data/mode_cut_h1.csv`, float64 nonnegative sums at σ = 0 with the slack): γ = 169.5
for every θ (h ← h 51.7, h ← k 10.2, k ← h 107.4); at σ = 0.05 γ = 218.1, so Σ|ν|γ_ν ≤ 1687 (finite, as the Hölder
condition needs); the largest singular value of C(θ)D^(−1/2) on the exact block (J = 128, |ν| ≤ 90, 64 values of θ) is
9.96, below γ (`--mutate=h1small`, γ × 0.05, exits 1); relative bound ‖Cy‖ ≤ 0.01‖Dy‖ + 7.2e+05‖y‖.

What is not proved here: that the eigenvalues of M outside |z| = e^(−0.1π/ω) are the growing modes of the physical
problem (the identification of the notes before §1 of A_all_modes_second.md), and the theorem numbers above.

