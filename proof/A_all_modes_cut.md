# A_all_modes_cut: the cut of the mode monodromy, bounded after the head's resolvent (#361, P13)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Code: `solver/inner_conv/mode_cut.py`; table
`solver/inner_conv/data/mode_cut.csv`. It answers findings F1, F2, F3, F4 and F8 of
[A_all_modes_tail_review.md](A_all_modes_tail_review.md).

**The present state is the third paragraph below.** Both counts are certified, and three growing modes follow.

**Verdict of the first version.** *Conditional*, and inside reach. The count of three growing modes of solution 2 (five
with the two shifts) needs criterion (★★) of §2: a bound below 1 on the head's resolvent applied to the cut. With the
certificate's radius for H2 and the proved decay 0.80 for H3 (no unproved hypothesis added) its left side is **7.3e-2 at
J = 68, N = 91**, 6.6e-3 at J = 72, N = 101 and 1.6e-3 at J = 80, N = 101, against 1 allowed (the old note: 3.5e-11
against 2.3e-11, at its best J = 126). The smallest head with a factor 10 to spare is **J = 68 with N = 91** (J = 64
gives 1.4, N = 86 gives 1.00). The floors are the harmonics beyond N (4.9e-2 at N = 91, 1.2e-4 at 101) and the data
slack (2.2e-4). What stays open is arithmetic (§6): the head's monodromy must be known to 6.9e-14 in norm (float64 gives
1e-9, 128 bits suffice). Solution 1 (three modes certified elsewhere) passes the cut at J = 48 with a hypothetical
relative slack 1e-14, and fails with its stored radius (§4). Every number is float64 *numerical evidence*; the count
stays so until §6 is done.

**State after the gaps of the ball-arithmetic count were closed (sections 7 and 9 to 12; the verdict above and sections
1 to 6 are the first version's, kept for its lemmas and tables).** Left side of (★★) at J = 80, N = 101: **2.46e-3**
(float64 pipeline), against 1.57e-3 in the first version; the review's two missing items (the slack matrix, ω) are in,
and H2 (σ-weighted sums, harmonics above 131, ω), H3 (the decay beyond the stored powers) and H1 (evolution family) are
proved or reduced to named float64 code (§7). The certificate's norm carries no weight in μ and none in the power beyond
ρ^j (§10.1); the budget needs none for the true solution. The count of five was *conditional* on the ball run and on
the trusted float64 code at that time; the next paragraph is the present state.

**State after the missing lemmas (sections 12 to 15 of this version; the paragraphs above describe the versions they
follow).** The ball run at J = 80, N = 101 has closed: left side **3.154×10⁻³**, five multipliers outside the circle of
radius e^(−0.1π/ω) = 0.927928 (§9). The second review ([A_all_modes_cut_review2.md](A_all_modes_cut_review2.md)) found
every closing lemma true and listed what was missing; this version supplies it. §12 proves H1 by a Dyson series in the
semigroup of D, with its constants and a moment argument for γ, and no cited theorem. §13 proves that the multipliers of
the monodromy are the modes of the physical problem, with multiplicity and Jordan structure (Lemma I), in both
directions. §10.4 and §10.5 say that Lemma H2x is not needed in float64 and which of three statements the count cites;
§9 proves that the crop of the ball fields is covered (Lemma Crop). §14 is the second circle at Re λ = 0.5, for the word
*growing*; its ball run has closed too, with left side below 1.15×10⁻³ and four multipliers outside. §15 is the closing
table. Both counts are ***certified*** (trusted code named in §15, and Lemma H2x through the envelope of the run). Five
modes with Re λ > −0.1 follow by Lemma I, and **three growing modes besides the two shifts** by §14.3. The modes counted
are those in 𝒫 (§13.1), pairs of series with Σ|f|ρ^j < ∞. By repair R1 of the third review
([A_all_modes_cut_review3.md](A_all_modes_cut_review3.md)) they include every mode that is analytic in |u| < ρ with at
most polynomial growth at |u| = ρ. By Theorem 1 of [A_all_modes_disc.md](A_all_modes_disc.md) they are all modes
analytic at the center u = 0, whatever the radius of their series. Not claimed: modes that are smooth but not analytic
at u = 0, completeness, and finite D (Theorem M). The third review found no error in sections 9, 10.4, 10.5 and 12 to
15, and its own float64 program gives the same two counts.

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
  order 36, h = π/256, N·h = 1.5). The run of §9 took 96 bits and Taylor order 40, and its monodromy radius is about
  1.3e-20.
- **Size**: n = 2(J + 1) = 138 (J = 68), 162 (J = 80), 254 (J = 126); 2N + 1 = 183 to 243 harmonic matrices of n²; one
  step keeps 74 matrices (0.06 to 0.15 GB at 128 bits).
- **Time of one step** (the forecast; §9 gives the measured cost: 55.7 s a step at J = 80, 7.6 core hours in all),
  python-flint, 128 bits, one thread, order 36 (measured at order 8 and 6, the products at 0.162 and 0.488 s,
  extrapolated; `data/mode_cut_cost.csv`): 139 s at J = 80, N = 101 and 412 s at J = 126, N = 121; 256 steps on 12
  threads 0.8 h and 2.4 h. The Schur form, the Sylvester solve and the 400 column bounds (about 150 products each) in
  ball arithmetic: about 0.2 h on 12 threads at J = 80 (from the product time, not run).

## 7. Status

Status words as in AGENTS.md. *Trusted* names code or a theorem number that is not proved here. The first version of
this section listed H1 to H4 as open or unchanged; they are now as follows.

| item | status | rests on |
|---|---|---|
| Lemmas 1 to 6 (§2), T, Q, L (§9) | *proved*, exact arithmetic | nothing else |
| the head's monodromy, Schur form, X₁, T₂₂ powers, column bounds, rows, η, cells of μ | *enclosed in balls* by `mode_cut_ball.py`; the full run at J = 80, N = 101 was made in raw folder `I361-second-ball-dh610`, not here | FLINT 3.6.0, the float64 majorants below |
| Lemma D (§10.2): only the certificate's plain per-power bound enters | *proved* | the norm of `nk_point.py` (§10.1) |
| Lemma Ω (§10.3): ω in the budget (a_Ω) and in the log norm | *proved* | Lemma D, ω to 50 digits in the steps |
| Lemma H2x (§10.4): a power weight for the true solution, powers ≥ 110 | *proved*; constants in float64 (`h2x`), *checked in balls* by the second review; not needed in float64 (§10.4), used by the ball run through its envelope | the centre's sums, §11 |
| H3 (§11, Lemma E): the centre's fields beyond the stored powers | *proved*; its float64 values *checked in balls* (`majcheck`) | the centre only |
| H1 (§12): evolution family, compactness, count | *proved* (Dyson series and moments, §12; no cited theorem) | the log norm of the profile |
| float64 majorants of `mode_tail.py` (series, entries, d, Δ, allowances) | *trusted code*; series, entries and d checked in balls by the review, the extension, the slack series and the slack matrix here | python-flint for the checks |
| the count of five multipliers outside the circle, solution 2, J ≥ 40 | ***certified*** with the trusted code of §15: the ball run closed at J = 80, N = 101 (3.154×10⁻³); the table of §15 is the final one | all of the above |

No hypothesis of the first version is left as a hypothesis: H2 (σ-weighted sums, harmonics above 131, ω) is replaced by
Lemmas D, Ω and H2x, H3 by Lemma E, and H1 by §12. What remained was the arithmetic (the full run) and the trusted
code: the run is made (§15).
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
version's "certified end to end" was too strong. For solution 2 every stage has run in balls and the full run at J = 80,
N = 101 with this budget closed (left side 3.154×10⁻³, `go2.log` of raw folder `I361-second-ball-dh610`); the status is
in §15.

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
is what the ball run makes and `compare` checks against):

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
again (the line of `controls` in the table above).

Controls (`mode_cut_ball.py controls CENTRE`; every plain command exits 0, its mutation 1; `compare` finds float64's
numbers at or below the bounds at J = 30, 40):

| command | mutation (exit 1) |
|---|---|
| `check` (entries against `lam_nu`); `taylor` (order 12 against 26) | `dropentry` (k_{J−1} ← h_J left out); `norem` (remainder 0) |
| `rescheck` (bounds against 96 values of z); `plant` (a change that moves a multiplier is refused) | `halve`; `noresolvent` |
| `planted` β = 3 (bounds above the truth, counts agree) | `nosuper` (a₁ = 0); `dropcell` (a cell of μ) |


**Reassembly of a finished run** (the ball run of J = 80, N = 101 with the first version's cache `cache_J80.npz` and its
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

**The crop.** The ball fields (`Fields`, `mode_cut_ball.py:67`) keep the harmonics |μ| ≤ 215 of every product
(`truncate(L)`, line 78) and carry **no remainder**: they are not an enclosure of the centre's fields, and "enclosed in
balls: the fields of the centre" below means these cropped fields. What the run adds for the crop is the allowance
`TRUNC` × (the centre's cut bound at N = 215) in every entry (`mode_cut.py:310`, TRUNC = 1000; the largest entry of that
cut bound is 3.05×10⁻²⁸, so the allowance is 3.05×10⁻²⁵ at most).

**Lemma Crop.** Let ε^c, ε^W, ε^Z, ε^G be the sequences of `ball_ident_check.py crop_errors`: with E = ½Y∗Y, c_j =
(ρ/2j) Σ_m E_(m−1) c_(j−m), W = cY, Z = B(W), G = cZ, a product f·g that is cut at |μ| ≤ 215 loses a part of plain
norm at most q_σ s^σ(f) ∗ s^σ(g), q_σ = e^(−216σ), for every σ for which the sums are finite (the dropped harmonics
have e^(σ|μ|) ≥ q_σ⁻¹). The σ-weighted sums of the cropped factors are below the cancellation-free majorants of
`mode_tail.series_maj` (cutting only removes coefficients and the algebra property gives the recursion). The error of a
product is (e_f) g + f̃ (e_g) + its cut, so ε^c_j = (ρ/2j) Σ_m [dE_(m−1) c_(j−m) + E_(m−1) ε^c_(j−m)] + dc_j,
ε^W = ε^c ∗ Y + dW, ε^Z_j = ε^W_(j+1)/ρ, ε^G = ε^c ∗ Z + c ∗ ε^Z + dG, with every drop (dE, dc, dW, dG) the least over
σ ∈ {0.05, …, 0.6}. Then |entry(exact centre) − entry(ball fields)| ≤ `entries_delta`(S, ε), the same nonnegative
bilinear form that Lemma D uses for the slack, entry by entry (the entries of the head matrix are exact functions of the
cropped fields: `lam_nu` cuts only the window |ν| ≤ N, and a window of an exact product is exact).

*What the program shows* (`ball_ident_check.py crop CENTRE`, float64 sums of nonnegative terms times 1 + 10⁻⁹):

- Planted truth. The same recursions with the cut at |μ| ≤ 30, 40 and 50 (float64, the stored fields, cut at 215, as the
  exact ones; the errors are large: up to 1.4×10⁻⁷ (c), 1.5×10⁻⁵ (W), 1.7×10⁻⁴ (Z) and 5.1×10⁻⁴ (G) per power at the cut
  30 and 5×10⁻¹¹ to 3×10⁻⁷ at the cut 50, far above the rounding) have an actual per-power ℓ¹ error that is at most
  2.8×10⁻³ of the bound, for c, W, Z, G and the powers 0 to 120 (the bound holds and is loose by about 350).
- At the cut 215 the largest entry of the bound is 2.8×10⁻²⁸ (h ← h), 3.2×10⁻³³ (h ← k), 8.1×10⁻³¹ (k ← h), against the
  largest allowance 3.05×10⁻²⁵, 2.6×10⁻³⁰, 7.8×10⁻²⁸. Entrywise the bound is below the allowance except in some h ← h
  entries, where it is up to 13 times above it. Against the matrix the run actually uses, cut(N) + TRUNC·cut(215), for N
  = 61 … 121 and N = 90 (the exact block), the excess (bound − allowance)⁺ is at most **3.9×10⁻²¹** of that matrix, and
  the bound itself is at most 9.5×10⁻⁹ of cut(N). The program's own outward factors on these matrices are 1 + 10⁻¹²
  (every entry) and 1 + 10⁻⁶ (`profile_of`), for the rounding of float64 sums, which is at most about 10⁻¹⁴. So the crop
  is covered by what the run adds. (The matrices enter the budget additively with nonnegative weights in a_Δ, in the
  Weyl allowance of the profile and in η; a relative excess of 4×10⁻²¹ in them moves nothing.)
- The review's balls (remainders at power 130, scaled coefficients: c 5.6×10⁻³⁹, W 5.8×10⁻³⁷, Z 2.4×10⁻³⁵, G 9.9×10⁻³⁵)
  are below the bound (3.6×10⁻³⁴, 5.9×10⁻³², 2.2×10⁻³⁰, 2.1×10⁻²⁷): the bound is loose by 10⁵ to 10⁷, which is why it
  is not simply 3 × the cut bound.

`--mutate=big` (the field errors × 10⁶) exits 1. **Status: *proved*** for the float64 sums of nonnegative terms of
`mode_cut.py`/`mode_tail.py` (trusted code, as for the other allowances), with the second review's `trunc` check in
balls (`review_ball_close.py trunc`: the remainders above, effect on an entry below 10⁻³², a factor 3×10⁷ under the
allowance) as an independent confirmation. The first-order estimate "3 × the cut bound" is not enough because the crops
propagate through the recursion; the entrywise comparison with TRUNC × cut(215) alone fails by up to 13×, and what makes
the allowance sufficient is the size of cut(N) in the same matrix.

**Trust.** Enclosed in balls: the cropped fields of the centre (ω to 50 digits), the head's matrices, steps, monodromy,
Schur form, X₁, T₂₂ powers, column bounds, rows, η, the cells of μ (1280, tiling [0, π], asserted). Checked in balls
against the float64 values: the series, entries and Gershgorin d of `mode_tail.py` (the review), the tail extension and
the slack series (`majcheck`), the slack matrix (`slackcheck`). Trusted, not checked in balls: the float64 sums of
nonnegative terms of `mode_tail.py` that make Δ and the allowances (the tail's Schur step takes their SVD norms in
float64 and adds 10⁻⁹), the float64 sums of bounds made here (factor 1 + 10⁻⁹), the constants of `h2x`, numpy/scipy for
guesses that are then verified, FLINT. The premise of `sequences` ("the stored float64 fields are within 10⁻¹⁰ of the
cancellation-free majorant") is checked against the ball fields in `profile` (6.3×10⁻¹⁷). §12 cites no theorem by number
(the first version's *(unverified)* numbers are gone with its route).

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

**10.4 Lemma H2x (a power weight for the true solution, powers ≥ J).** The first version of the tail's Gershgorin bound
d weights the series G_a by e^(a_f(a + 1)), a_f = 0.2 (`tail_terms`, the sums `ga`, `mode_tail.py:146`), so it needs Σ_j
s⁰_j(δ) e^(0.2 j) over the powers up to 800. The plain bound r_t at every power then gives e^(0.2·800) r_t = 10⁵⁰ (I1 =
∞, the tail is not sound, §9): a fact about that weight and not about the lemmas below. **The second review (§3 of
[A_all_modes_cut_review2.md](A_all_modes_cut_review2.md), its finding 1) shows that the weight is not needed**: the
tail–tail block has the flat layer weight e^(a J_c) on rows and columns alike, so no weight belongs there, and the
weight only over-counts the columns j′ ≤ J_M, which are in `Hm`/`Dl` with their own scalar weights. With the weight
dropped and r_t flat at every power, d is −16.2269 (with the weight and the envelope below: −16.1178; with the weight
and the flat r_t: 3×10⁵⁰), and the whole float64 pipeline at J = 80, N = 101 gives the row of §9 to every printed digit
(left side 2.463035×10⁻³, five outside, tail sound; `review_ball_close.py tailw`, `flatrun`). Lemma H2x is therefore not
needed for the count in float64. It is kept, with its proof, because the ball run was made with the envelope it gives;
§10.5 says what the count cites. The first version also had a relative error 10⁻⁴ of the stored series, which at powers
beyond 130 is 10⁻²⁵ and has no source.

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
Σ s_j e^(0.2 j) beyond the envelope fall by e^(−0.0231) per power, and the part beyond the stored power 800 is e^(−15.1)
of the first term at power 147 (0.0231 × 653 = 15.1; the first version's "e^(−18)" was 0.0231 × 800 = 18.5, counted from
power 0). x = 1.23 gives J* = 145.2 and the ratio e^(−0.007), whose sum beyond power 800 is half of s, which is not
negligible. The table stops at x = 1.25: at J = 100 θ_hh is already 0.99 there. The control: `--mutate=nogain`
multiplies θ_hh by 2J + 1 (the factor of A dropped), and the command exits 1. The planted truth (`mode_cut.py h2xcheck`,
float64): the fixed point of Θ iterated from the centre (Jmax = 200, harmonics to 215) has
Σ_(j ≥ 110) |Y − Ȳ|_j x^j = 1.7×10⁻⁸ at x = 1.25 and plain norm 1.7×10⁻²¹, below s = 2.17×10⁻⁶ and r_t; with
`--mutate=shrink` (s divided by 10³) it exits 1.

**10.5 What (★★) tolerates, and which statement the count cites.** The slack of the power weight decides only whether
the tail is sound (d < 0, the Schur step); the left side does not move with it (2.46e-3 in every row of the scan below
that has a sound tail). The scan of the float64 profile at J = 80, N = 101 (`data/mode_cut_h2scan.csv`) with the weight
of `ga` kept: the certificate's r_t flat to power Jb, then s_j = r_t e^(−xe(j − Jb)):

| Jb | xe | tail sound | left side |
|---|---|---|---|
| none (flat r_t) | – | False | ∞ (a_dat nan) |
| 147 | 0.2231 | True | 2.46e-3 (a_dat 1.11e-3) |
| 180 | 0.2231 | True | 2.46e-3 (a_dat 1.11e-3) |
| 200 | 0.2231 | True | 2.46e-3 (a_dat 1.11e-3) |
| 220 | 0.2231 | True | 2.46e-3 (a_dat 1.11e-3) |
| first version's relative form, F1 only | – | True | 2.45e-3 (a_dat 1.10e-3) |
| 147 (the Z factor of ω dropped: a mutation) | 0.2231 | True | 2.46e-3 (a_dat 1.10e-3) |

The flat bound with the weight fails (the tail is not sound, I1 = ∞): that is the weight. The envelope the lemma gives
(147) is far inside what the tail tolerates. The last row is a mutation: without the factor of B_ω in δZ the slack a_dat
is 1.10e-3 against 1.11e-3, so that term is small, and kept.

Three statements of the same count exist:

| | slack and weight | arithmetic | needs H2x | result |
|---|---|---|---|---|
| (1) the ball run | envelope `--h2env=147:1:0.2231`, weight kept | balls | **yes** (the envelope is valid for the true solution by Lemma H2x) | left side 3.154×10⁻³, five outside |
| (2) the review's `flatrun` | the certificate's flat r_t at every power, weight dropped | float64 | no | left side 2.463035×10⁻³, five outside, tail sound: the author's row of §9 to every digit |
| (3) a ball run in the configuration of (2) | as (2) | balls | no | **not made** |

**The count cites (1).** It is a ball run, the one the status table of §15 names, and it needs H2x, which is *proved*
with constants checked in balls by the review (θ_hh = 0.88212 against the note's 0.8822, s = 9.2×10⁻⁷ against 2.2×10⁻⁶
at x = 1.25, J = 110). (2) is cited as the evidence that the count does not depend on the envelope. The float64 tail
terms of the two configurations (`ball_ident_check.py flatdom`: the program's own `tail_terms` and the review's one-line
copy without the weight, at a_max = 0 … 0.2, J = 80) are ordered as the profile needs: d(flat, no weight) is at most
d(envelope, weight) for every a_max (−16.2269 against −16.2269, −16.2149, −16.1971, −16.1687, −16.1178), and Δ(flat) is
above Δ(envelope) by at most 3.5×10⁻⁶ relative in a component (8 digits in the sum 428.29285). The profile is monotone
in (Δ, d), and the float64 left side of the flat configuration (2) equals that of the envelope configuration to the
printed 7 digits (2.463035×10⁻³ both); the margin of (1) against 1 is 317. So the closing of (1) does not hinge on H2x
in any way a float64 comparison can see, but this is *numerical evidence* and not a proof. **To remove H2x from the
count, make (3):** replace `wl(np.arange(jj) + 1)` by `np.ones(jj)` in `mode_tail.tail_terms` (the programs are not
changed here), run `mode_cut_ball.py profile` with `--h2=plain` and without `--h2env`, and `run` with `ADOPT=1` on the
stored steps (the reassembly of §9: 2.3 core hours); the left side is expected at 3.15×10⁻³ (a forecast, not a result).
The statement of Lemma H2x and its proof stay as they are; they are not part of the chain of (3).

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


## 12. H1: the evolution family, the monodromy and the count (rewritten)

H1 is the statement that the infinite system y′ = A(θ)y has an evolution family on a Hilbert space, that its monodromy
M = U(π, 0) is compact, that the weighted-norm bound of §2 holds for it, and that the head-and-tail argument counts the
eigenvalues of M outside a circle. The first version of this section went through Tanabe–Sobolevskii, Kato and Pazy by
theorem number. Those numbers were *(unverified)*, the Hölder hypothesis needed a decay of the harmonics in ν that the
certificate's norm does not carry, and "γ = 169.5 for every θ" was a sum for the centre with a flat slack, not a bound
for the true solution (12.6). None of that is used here. The proof is a Dyson series in the semigroup of D, with its
constants written out, and a moment argument for γ. It needs nothing but the true solution (Y\*, ω\*) of A_all.md, which
has real ω\* and Y\* in the space 𝒜₁ of A_all.md §2; Lemma D ties the true solution to the centre's numbers.

**Setting.** X = ℓ² over I = {h, k} × {layers j ≥ 0}, in the scaled basis of Lemma 1 (k scaled by 1/s_j), with the
norm of ℓ². D = diag(d_i), d_(h,j) = 2j + 1, d_(k,j) = 2j + 2: so D ≥ 1 and d_i → ∞. For b ≥ 0 let X_b = D(D^b) with
‖x‖_b = ‖D^b x‖, and X_∞ = ∩_b X_b (dense in X: it contains the finitely supported vectors). A(θ) = (C(θ) − D)/ω,
C(θ) = Σ_ν C_ν e^(iνθ) with ν even, of the true solution, ω = ω\*. C(θ + π) = C(θ).

### 12.1 The moments: γ_b is finite for the true solution

For a series f write s^(k)_j(f) = ρ^j Σ_μ |f_(j,μ)| (1 + |μ|)^k and M^(k)_m(f) = Σ_j j^m s^(k)_j(f). Since (1 + |μ +
μ′|) ≤ (1 + |μ|)(1 + |μ′|), s^(k)(fg) ≤ s^(k)(f) ∗ s^(k)(g) (the convolution in j), so ℓ¹ with the weight (1 + |μ|)^k is
an algebra.

**Lemma Mom.** For the true solution and f ∈ {Y, c, W, Z, G}, every M^(k)_m(f) (k, m ≥ 0) is finite.

*Proof.* The row bounds of the coefficients: |A| ≤ 1/(2j + 1) on row j, so s_j(Y) ≤ s_j(G)/(2j + 1); B lowers the power
by one with |2(j′)/(2j′ + iμω)| ≤ 1 in the unscaled coefficient, so s_j(Z) ≤ s_(j+1)(W)/ρ; W = cY and G = cZ give
s(W) ≤ s(c) ∗ s(Y), s(G) ≤ s(c) ∗ s(Z); c = 1 + ¼C(Y²c) gives s_j(c) ≤ (ρ/4j)(s(Y) ∗ s(Y) ∗ s(c))_(j−1) for j ≥ 1 (C
raises the power by one with the factor ρ/j in the scaled coefficient). These five inequalities do not change μ, so
they hold for every k. (`ball_ident_check.py moments`, on the centre's fields: largest of s_j(Y)(2j + 1)/s_j(G) 0.696,
of s_j(Z)ρ/s_(j+1)(W) 0.570, of s_j(c)/[(ρ/2j)(E ∗ s(c))_(j−1)] 0.856 with E = ½ s(Y) ∗ s(Y), and 1 + 10⁻¹² at most
for the two products; `--mutate=weakA` and `--mutate=noB` exit 1.)

*m = 0.* Y has finite norm with every weight (1 + |μ|)^k (A_all.md Lemma 1). The algebra gives c = exp(¼∫₀^u Y²)
(‖∫₀^u f‖ ≤ ρ‖f‖, so ‖c‖^(k) ≤ exp(ρ‖Y‖^(k)²/4)), W = cY and, with |B| ≤ 1/ρ, Z and G = cZ.

*m − 1 → m.* For f, g ≥ 0 and m ≥ 1, (j₁ + j₂)^m ≤ 2^(m−1)(j₁^m + j₂^m) gives
M_m(f ∗ g) ≤ 2^(m−1)(M_m(f)M_0(g) + M_0(f)M_m(g)) (`moments` checks this on the centre and on random sequences, ratio
at most 1, `--mutate=halfmoment` exits 1), so a convolution has moments of order m once its factors do. Suppose all
moments of order below m of Y and c are finite (the five sequences have them by the inequalities). Then:
M_m(c) ≤ (ρ/4) Σ_j j^(m−1)(Y∗Y∗c)_(j−1) ≤ (ρ/4) 2^(m−1)(M_(m−1)(Y∗Y∗c) + M_0(Y∗Y∗c)) < ∞; M_m(Y) ≤ ½ M_(m−1)(G),
and M_(m−1)(G) ≤ 2^(m−2)(M_(m−1)(c)M_0(Z) + M_0(c)M_(m−1)(Z)) with M_(m−1)(Z) ≤ M_(m−1)(W)/ρ and
M_(m−1)(W) from M_(m−1)(c), M_(m−1)(Y): finite. Then M_m(W), M_m(Z) ≤ M_m(W)/ρ (as (j + 1)^m ≥ j^m) and M_m(G) are
finite. ∎

The review's argument for γ < ∞ is this one; its remark that it needs c\* ∈ ℓ¹ is the m = 0 line.

**Lemma γ.** For every b ≥ 0 there is γ_b < ∞ with ‖D^b C(θ)y‖ ≤ γ_b ‖D^(b+1/2) y‖ for every θ and y ∈ X_(b+1/2), and
Σ_ν (1 + |ν|)^m ‖C_ν‖_(X_(b+1/2) → X_b) < ∞ for every m. So C ∈ C^∞(ℝ; L(X_(b+1/2), X_b)), π-periodic. Moreover the
entries of C satisfy |C_((i,j,μ),(i′,j′,μ′))| ≤ κ(j − j′, μ − μ′)(1 + j′)^(1/2) with Σ_(m,ν) (1 + |m| + |ν|)^r κ(m, ν)
= Γ_r < ∞ for every r.

*Proof.* The entries of C(θ), as functions of θ, are bounded by the majorants of Lemma 1 of the tail note, which are
convolution kernels in the layers: h_j ← h_j′ at most b_(j−j′) = (ρ/2)(G ∗ Y)_(j−j′−1); h_j ← k_j′ at most c_(j−j′) s_j′
with s_j′ = (d_(k,j′)/ρ)^(1/2); k_j ← h_j′ at most s_j (c_m + (ρ/2)(W ∗ Y)_(m−1)) with m = j + 1 − j′ ≥ 0, where
s_j ≤ (2/ρ)^(1/2) (m)^(1/2) d_(h,j′)^(1/2) for m ≥ 1 (since 2(j′ + m) ≤ 2m(2j′ + 1)) and s_j ≤ (2(j′ + 1)/ρ)^(1/2)
for m = 0. The same bounds hold for the θ-harmonics ν separately: the majorants are the sums over μ of products of the
fields' coefficients, graded by the total harmonic, with a factor (1 + |ν|)^k carried by the algebra of Lemma Mom. The
weights satisfy d_j^b ≤ d_j′^b (2|j − j′| + 3)^b (since d_j ≤ d_j′ + 2|j − j′| + 1 ≤ d_j′(2|j − j′| + 2) for j ≥ j′,
d_j ≤ d_j′ for j < j′, and d ≥ 1). Young's inequality for convolutions on ℓ² then gives γ_b = Σ_m (2|m| + 3)^b κ̃_m,
the sum of the kernels' moments of order b + 1/2, finite by Lemma Mom. The (j, μ) kernel κ is the same with the
harmonic carried along. ∎

γ = γ_0 is the constant of H1.a of the first version. Only its finiteness enters below.

### 12.2 The Dyson series

Let U_0(t, s) = e^(−(t−s)D/ω) and, for 0 ≤ s < t ≤ π, U_(n+1)(t, s) = ∫_s^t U_0(t, r) ω⁻¹ C(r) U_n(r, s) dr. Put
κ_b = γ_b/(2eω)^(1/2), K_0 = (ω/(2e))^(1/2) and

```math
K^{(b)}_n = K_0\,\kappa_b^{\,n}\,\frac{\pi^{(n+1)/2}}{\Gamma\big(\tfrac{n+1}{2}\big)} .
```

**Lemma Dy.** (a) For x ∈ X_b: U_n(t, s)x ∈ X_(b+1/2) and ‖U_n(t, s)x‖_(b+1/2) ≤ K^(b)_n (t − s)^((n−1)/2) ‖x‖_b.

(b) The series U(t, s) = Σ_n U_n(t, s) converges in L(X_b, X_(b+1/2)) for t > s, with norm at most
S_b(t − s) = Σ_n K^(b)_n (t − s)^((n−1)/2) < ∞, and in L(X) with norm at most 1 + Σ_(n≥1) K^(0)_n (t − s)^((n−1)/2). For
n ≥ 1, ‖U_n(t, s)‖_X → 0 as t ↓ s, so t ↦ U(t, s)x is continuous on [s, π] for every x ∈ X.

(c) U(t, r) = U(t, s)U(s, r) for r < s < t.

(d) For x ∈ X_∞, y(t) = U(t, s)x is in C([s, π]; X_b) for every b, satisfies y(t) = U_0(t, s)x + ∫_s^t U_0(t,
r)ω⁻¹C(r)y(r) dr, is C¹ into X with y′ = A(t)y, and y(t) ∈ X_∞.

(e) Every classical solution w ∈ C¹([s, π]; X) ∩ C([s, π]; X_1) of w′ = A w has ‖w(t)‖ ≤ exp(γ²(t − s)/(4ω))‖w(s)‖. So
classical solutions are unique and ‖U(t, s)‖ ≤ exp(γ²(t − s)/(4ω)).

(f) M = U(π, 0) is compact on X and M X ⊂ X_∞.

*Proof.* (a) n = 0: ‖D^(1/2) e^(−τD/ω)‖ = sup_(d≥1) d^(1/2) e^(−τd/ω) ≤ (ω/(2eτ))^(1/2), which is K_0 τ^(−1/2). Step: by
Lemma γ, ‖D^b C(r) z‖ ≤ γ_b ‖D^(b+1/2) z‖, so

‖U_(n+1)(t, s)x‖_(b+1/2) ≤ ∫_s^t (ω/(2e(t − r)))^(1/2) ω⁻¹ γ_b K^(b)_n (r − s)^((n−1)/2) dr ‖x‖_b
= κ_b K^(b)_n B(½, (n + 1)/2)(t − s)^(n/2) ‖x‖_b,

with the Beta integral ∫_s^t (t − r)^(−1/2)(r − s)^((n−1)/2) dr = B(½, (n + 1)/2)(t − s)^(n/2). So K_(n+1) = κ_b K_n
B(½, (n + 1)/2), and B(½, (n + 1)/2) = Γ(½)Γ((n + 1)/2)/Γ((n + 2)/2) telescopes in the product over n: Π_(i<n)
B(½, (i + 1)/2) = π^(n/2) Γ(½)/Γ((n + 1)/2) = π^((n+1)/2)/Γ((n + 1)/2). That is the closed form. (`ball_ident_check.py
dyson`: the recursion and the closed form agree to 10⁻⁵⁷ in balls for n ≤ 80 at four pairs (γ, ω); with π^(n/2) in place
of π^((n+1)/2), `--mutate=exponent`, they differ by 0.44 and the command exits 1.) The integrands are continuous into
X_b on (s, t] by induction, with an integrable bound.

(b) The ratio of consecutive terms of S_b is κ_b (t − s)^(1/2) B(½, (n + 1)/2) and B(½, (n + 1)/2) ≤ π^(1/2) x^(−1/2)(1
+ 1/(2x))^(1/2) with x = (n + 1)/2 (Wendel's inequality), which tends to 0 (`dyson` checks the inequality in balls for n
< 600: largest ratio 0.9996; `--mutate=nowendel` exits 1): the series converges for every t − s. In X, ‖x‖ ≤ ‖D^(1/2)x‖,
so ‖U_n(t, s)‖ ≤ K^(0)_n (t − s)^((n−1)/2) for n ≥ 1. The last factor of U_n(t, s) = ∫ U_0 ω⁻¹ C U_(n−1) has ‖U_0‖ ≤ 1
and ‖C z‖ ≤ γ‖D^(1/2)z‖, giving ‖U_n(t, s)‖ ≤ (γ/ω) K^(0)_(n−1) (2/n)(t − s)^(n/2) → 0 for n ≥ 1.

(c) Each term of U_n(t, r) is an integral over the simplex r < t_n < … < t_1 < t of U_0(t − t_1) C(t_1) U_0(t_1 − t_2) …
C(t_n) U_0(t_n − r)/ω^n. Split the simplex by the number p of the t_i above s. On the piece with t_p > s > t_(p+1), the
factor U_0(t_p − t_(p+1)) = U_0(t_p − s)U_0(s − t_(p+1)) by the semigroup law of D, and the integral is U_p(t, s)U_q(s,
r), p + q = n (with p = 0 or q = 0 read as U_0(t, s)U_n(s, r) and U_n(t, s)U_0(s, r)). The series converge absolutely in
L(X), so the Cauchy product gives the claim.

(d) By (a) with x ∈ X_b for every b: U_n(t, s)x ∈ X_∞ and its X_b norm is at most K^(b−1/2)_n (t −
s)^((n−1)/2)‖x‖_(b−1/2), so the series converges in C([s, π]; X_b) (n = 0 is strongly continuous in X_b, n ≥ 1 is
dominated). Summing the recursion over n gives the integral equation; its integrand g = ω⁻¹ C y is in C([s, π]; X_b) for
every b, so t ↦ ∫ U_0(t − r) g(r) dr is C¹ into X with derivative −D(·)/ω + g, and y′ = −Dy/ω + ω⁻¹Cy = Ay.

(e) d/dt ‖w‖² = 2 Re⟨Aw, w⟩ = 2ω⁻¹ Re⟨(C − D)w, w⟩ ≤ 2ω⁻¹(γ‖D^(1/2)w‖‖w‖ − ‖D^(1/2)w‖²) ≤ γ²‖w‖²/(2ω). Since X_∞ is
dense in X and U(t, s) is bounded, the bound holds on X by (d).

(f) M X ⊂ X_(1/2) with ‖D^(1/2)M‖ ≤ S_0(π) by (b). D^(−1/2) is compact (the diagonal entries tend to 0), so M =
D^(−1/2)(D^(1/2)M) is compact. For the second claim cut [0, π] in 2m pieces: by (c) M is a product of 2m factors
U(t_(i+1), t_i), each mapping X_b to X_(b+1/2), so M X ⊂ X_m for every m. ∎

The two bounds of (b) and (e) are both astronomically large for the printed γ (12.5); they are used only for finiteness.
The quantitative bound on the monodromy is the profile's, in 12.3.

### 12.3 The log norm (H1.e)

Let W(t) = diag(e^(a(t) min(j, J_c))) be the weights of the profile (Lemma 2 of the tail note, a from 0 to a_f) and
H(t) the Hermitian part of W′W⁻¹ + W A W⁻¹. The program's μ(t) is an upper bound of Re⟨H(t)x, x⟩/‖x‖² for every finitely
supported x (the exact block, then Gershgorin and a Schur complement for the rest, for every ω in the interval of Lemma
Ω, and the allowances of Lemmas D and H2x). The form x ↦ Re⟨H x, x⟩ is continuous in the graph norm of D^(1/2): the
weights are bounded and commute with D, ⟨Dx, x⟩ = ‖D^(1/2)x‖² and |⟨C x, x⟩| ≤ γ‖D^(1/2)x‖‖x‖. Finitely supported
vectors are dense in X_(1/2) in that norm, so the bound holds on all of X_(1/2). For x ∈ X_∞, z(t) = W(t)U(t, s)x is a
classical solution (12.2 (d)) with values in X_1, so d/dt ‖z‖² = 2 Re⟨H z, z⟩ ≤ 2μ‖z‖², and

```math
\|W(t)\,U(t, s)\,W(s)^{-1}\| \le \exp\int_s^t \mu .
```

(W(s)⁻¹ maps X_∞ onto X_∞ and X_∞ is dense.) This is the bound the tail note's Lemma 2 and §2's Lemma 5 use. The head
components satisfy y_h′ = A_hh y_h + b e_(k_J) e_(h_(J+1))ᵀ y_t (Lemma 1) with the continuous forcing y_t(t) ∈ X for
x ∈ X_∞ (12.2 (d)), so the variation of constants of Lemma 2 holds for x ∈ X_∞, and, both sides being continuous in
x ∈ X, for all x.

### 12.4 The count (H1.f)

M₀ = M̃_J ⊕ 0 has finite rank, E = M − M₀ is bounded, and M_t = M₀ + tE, t ∈ [0, 1]. By Lemma 3 (the Neumann series
of the block-norm matrix in the algebra of bounded operators on X = X_h ⊕ X_t), z − M_t is invertible on |z| = r for
every t, and on |z| = R_big > sup_t ‖M_t‖. Let P(t) = (2πi)⁻¹(∮_(|z|=R_big) − ∮_(|z|=r))(z − M_t)⁻¹ dz. It is
norm-continuous in t, so rank P(t) is constant on [0, 1] (two projections at distance below 1 have the same rank).
The criterion's a₁₂ is at most a₁₁, since the rows bounded for η are those of the true propagator Φ_hh.
rank P(0) is the number sd of eigenvalues of M̃_J outside the circle, with multiplicity. So the spectrum of M in |z| > r
is a finite set of eigenvalues of total algebraic multiplicity sd: for the true M, the multiplicity is the rank of the
Riesz projection of M on |z| > r. By 12.2 (f) M is compact, so its nonzero spectrum consists of eigenvalues of finite
multiplicity, and the rank is the sum of their dimensions of generalized eigenspaces. The count is for any r > 0
for which Lemma 3's criterion holds on |z| = r; §14 uses a second r. Gohberg–Sigal (A_all_modes.md Lemma 1) is not used.

### 12.5 Constants

The constants are written in 12.1 and 12.2; the two bounds the Dyson series and the energy estimate give for the printed
γ are not used and are listed for scale (`ball_ident_check.py dyson`, float64 logs): for (γ, ω) = (169.5, 4.2) the Dyson
sum S_0(π) is 10^5395.5 and the energy bound exp(γ²π/(4ω)) is 10^2333.3; the norm of the monodromy of the J = 80 head is
4.4×10³. The statement used is the finiteness of S_0(π) and of S_b for every b, which holds for every γ_b < ∞. The
control of this section: the planted systems of `dyson` (random D-bounded C of norm γ = 0.6 to 3, and the extremal C =
2D^(1/2) on a diagonal, which attains the energy bound with ratio 1.000), every ratio of the true propagator to the
bounds at most 1 and at least 0.01 (largest ‖D^(1/2)U‖ / ΣK_nτ^((n−1)/2) is 0.59, of ‖U_1‖ / K_1 0.33; `--mutate=shrink`
(all K_n/400) and `--mutate=energy` (the exponent divided by 100) exit 1, the first at 237 and the second at 10.9).

### 12.6 What the first version of this section got wrong

- "γ = 169.5 for every θ (h ← h 51.7, h ← k 10.2, k ← h 107.4)" is the Young sum of H1.a with the centre's sums s⁰ of c,
  W, Z, G (the centre's Y is a polynomial of degree 130; its fields have all powers) plus the certificate's flat slack
  r_t to power 800. It is a number for the centre with a flat slack. It is not an upper bound for the true γ: a flat
  slack at every power gives Σ_m √m r_t = ∞, and the true solution's slack falls with the power for another reason,
  Lemma Mom. The number is kept as the finite value the program prints (`mode_cut.py h1const`); the proof uses only γ_b
  < ∞.
- "Theorem numbers from memory … *(unverified)*": the theorems are not used.
- The Hölder condition in θ with the decay Σ|ν|γ_ν: replaced by Lemma γ, whose C^∞ statement comes from the weights
  (1 + |μ|)^k of the true solution (A_all.md Lemma 1) and not from the certificate's plain r_t.
- "the numerical range of D − C lies in the parabola …": true and unused.

What is not proved here: that the eigenvalues of M outside the circle are the growing modes of the physical problem
(§13), and Theorem M for finite D.

## 13. The multipliers are the growing modes: Lemma I

The count of §9 to §12 is a count of eigenvalues of the monodromy M of y′ = A(θ)y on X = ℓ². A growing mode of the
physical problem is defined elsewhere, in a space of power series. This section proves that the two are the same, with
multiplicity. The definitions are those of A_all.md §2, A_all_modes.md §1, A_all_modes_second.md §1 and
A_all_spacetime_review.md §5; this section only states them in one place. The proof is complete for the true solution,
with H1 of §12; the review's sketch (§7 of [A_all_modes_cut_review2.md](A_all_modes_cut_review2.md)) used M X ⊂ D(D)
from cited theorems and left "the recursion is solvable chain by chain" unproved; both are replaced.

### 13.1 Definitions

*The physical space.* 𝒜₁ of A_all.md §2: series f = Σ f_(j,μ) u^j e^(iμθ) with odd μ and ‖f‖ = Σ|f_(j,μ)|ρ^j < ∞, that
is, ℓ¹ of the scaled coefficients f[j, μ] = f_(j,μ)ρ^j. The notes define a mode by membership in this space
(A_all_modes.md §1: "a perturbation e^(λτ)h with odd harmonics"; A_all_spacetime_review.md §5: "spherical perturbations
in 𝒜_ρ"). A series in 𝒜₁ is analytic at the centre u = 0 and converges for |u| ≤ ρ. Whether a perturbation analytic
through the past light cone is in 𝒜₁, and whether the members of 𝒜₁ that are modes are analytic through the cone, is
item 6 of the table in §7 of A_all_spacetime_review.md ("smooth modes are analytic"), open there. It is not proved here
and not needed: the count is of the modes in 𝒜₁, which is the definition of A_all_modes.md §1 and of Theorem M. 𝒫 = 𝒜₁ ×
𝒜₁, the pairs v = (h, k) (the perturbations of Y and of Z).

*The operator.* L of A_all_modes_second.md §1, at the true solution (Y\*, ω\*):

```math
(Lv)_h = -(2j + 1 + i\mu\omega)h + G\,I(Yh) + c\,k, \qquad (Lv)_k = -(2j + 2 + i\mu\omega)k + \tfrac{2(j + 1)}{\rho}\big[W I(Yh) + c h\big]_{j+1},
```

on coefficients (type, j, μ), μ odd, acting coefficientwise (each coefficient of Lv is a finite sum over j′ ≤ j + 1 and
an absolutely convergent sum over μ′ for v with polynomial growth). In the scaled basis (k̃ = k/s_j) it is −D − iμω + C,
with C(θ) the multiplication by the θ-dependent matrix of 12.1 in the Fourier basis.

*A mode.* A perturbation e^(λτ)v(u, θ) of the solution, τ = −ln(−t), with v ∈ 𝒫 not zero, is a **mode** at λ iff
Lv = λv (equivalently h = K(λ)h, A_all_modes.md §1, k = B_λ(W I(Yh) + c h), Lemma 1 of A_all_modes_second.md). A
**chain** at λ is v₁, …, v_m ∈ 𝒫 with (L − λ)v₁ = 0 and (L − λ)v_i = v_(i−1); a perturbation with a chain of length m
grows like τ^(m−1)e^(λτ). The **root space** 𝒢(λ) ⊂ 𝒫 is the span of all chains at λ, and the **multiplicity** of the
mode at λ is dim 𝒢(λ), when finite. A **growing mode** is a mode with Re λ > 0. (The notes before this one counted
the multiplicity of the singular point λ of 1 − K(λ) in the sense of Gohberg and Sigal. By Lemma 1 of
A_all_modes_second.md, λ − L and (λ + D₁)(1 − K(λ)) are equivalent analytic families, so the two multiplicities agree
by the invariance of the Gohberg–Sigal multiplicity under equivalence, and for the linear family λ − L it is the
dimension of the root space (Gohberg–Sigal 1971; Gohberg, Goldberg and Kaashoek, *Classes of Linear Operators* I,
Ch. XI): *quoted, not re-proved*. The statement proved below is for 𝒢(λ), which is what a physical growing mode is.)
The modes with even μ are the odd ones at λ + iω, and λ and λ + 2iω give the same modes (A_all_modes_second.md Lemma
2), so the strip −ω < Im λ ≤ ω holds each once.

*The two shifts and the others.* The modes λ = 0 (shift of θ: a rescaling of the coordinates) and λ = 1 (shift of t: a
translation of the origin of time) are exact (A_all_modes_second.md §2); λ = 2 (shift of r²) is the third exact mode
and the physical growing mode of the first solution (Theorem M of A_all_spacetime_review.md). §14 uses these three.

### 13.2 Regularity

For s ∈ ℝ let w_s(j, μ) = (1 + j + |μ|)^s and ℓ^p_s (p = 1, 2) the sequences on (type, j, μ) with w_s v ∈ ℓ^p. 𝒮 = ∩_s
ℓ²_s. Since ℓ¹_s ⊂ ℓ²_s ⊂ ℓ¹_(s−2), 𝒮 = ∩_s ℓ¹_s too. In the scaled coordinates (h, k̃) one has 𝒫 ⊂ ℓ¹_0 (‖k̃‖ ≤ ‖k‖, as
s_j ≥ (2/ρ)^(1/2) > 1) and ℓ¹_(1/2) ⊂ 𝒫 (k = s_j k̃ and s_j ≤ c(1 + j)^(1/2)). By Parseval, v ∈ 𝒮 iff v is an
antiperiodic function of θ with values in X_∞, smooth in θ into every X_b: v ∈ C^∞(ℝ; X_b) for all b (the Fourier
coefficients in X_b decay faster than any power of μ, and conversely).

**Lemma R.** (i) For p = 1, 2 and every real s, ‖C v‖_(ℓ^p_(s−1/2)) ≤ Γ_|s−1/2| ‖v‖_(ℓ^p_s). (ii) For Re λ > −1, the
diagonal operator T_λ = (λ + D + iμω)⁻¹ maps ℓ^p_s into ℓ^p_(s+1) with norm at most c_λ⁻¹, c_λ > 0. (iii) If v ∈ ℓ¹_0
(or ℓ²_0) and (L − λ)v = f ∈ 𝒮 for Re λ > −1, then v ∈ 𝒮. In particular every chain at λ lies in 𝒮, and 𝒢(λ) ⊂ 𝒮.

*Proof.* (i) By Lemma γ, |(Cv)_(i,j,μ)| ≤ Σ κ(j − j′, μ − μ′)(1 + j′)^(1/2)|v_(i′,j′,μ′)|. For the norm |x| = j + |μ| of
ℤ², Peetre's inequality with constant 1 holds: (1 + |x|)^σ ≤ (1 + |x − x′|)^|σ| (1 + |x′|)^σ for every real σ (for σ ≥ 0
it is 1 + |x| ≤ (1 + |x − x′|)(1 + |x′|); for σ < 0 it is 1 + |x′| ≤ (1 + |x|)(1 + |x − x′|));
`ball_ident_check.py weights` checks it in balls at 4000 random points, largest ratio 1.000, and with the exponent
halved (`--mutate=halfexp`) the ratio is 11.2 and the command exits 1. Take σ = s − 1/2: w_(s−1/2)(x)(1 + j′)^(1/2) ≤ (1
+ |x − x′|)^|s−1/2| w_s(x′), since (1 + j′)^(1/2)(1 + |x′|)^(s−1/2) ≤ (1 + |x′|)^s. Young's inequality on ℤ² (p = 1, 2)
gives (i). (ii) |λ + d + iμω| ≥ max(d + Re λ, |μω + Im λ|) ≥ ½(d + Re λ + |μω + Im λ|) ≥ c_λ(1 + j + |μ|), because d +
Re λ > 0. (iii) v = T_λ(Cv − f) by the coefficients' equation; Cv ∈ ℓ^p_(s−1/2) and T_λ gains 1, so v ∈ ℓ^p_s implies v
∈ ℓ^p_(s+1/2) (f ∈ 𝒮); iterate from s = 0. ∎

### 13.3 The lemma

Fix λ with Re λ > −1 and ν = −exp(λπ/ω) (ω = ω\*). Let V = ∪_k ker(M − ν)^k ⊂ X, the generalized eigenspace of the
compact M at ν ≠ 0: finite-dimensional, by Riesz–Schauder, its dimension is the algebraic multiplicity of ν.

**Lemma I.** (a) V ⊂ X_∞. (b) Let M_V = M|_V, S = log(ν⁻¹M_V) (nilpotent, a polynomial in M_V − ν), S′ = (ω/π)S, and for
z ∈ V

```math
w_z(\theta) = U(\theta, 0)\,e^{-S\theta/\pi} z, \qquad v_z(\theta) = e^{-\lambda\theta/\omega} w_z(\theta).
```

Then v_z extends to an antiperiodic function in 𝒮 (a perturbation in 𝒫), and (L − λ)v_z = v_(S′z). (c) z ↦ v_z is a
linear bijection from V onto 𝒢(λ). So 𝒢(λ) is finite-dimensional, its dimension is the algebraic multiplicity of ν as an
eigenvalue of M, and the Jordan structures of L − λ on 𝒢(λ) and of M − ν on V are the same: the chain lengths are the
same. In particular λ is a mode iff ν is an eigenvalue of M, and the multiplicities agree.

*Proof.* (a) A vector z with (M − ν)^k z = 0 is in X_∞ by induction on k: (M − ν)z ∈ X_∞ by the case k − 1, and z =
ν⁻¹(Mz − (M − ν)z) ∈ X_∞ since M X ⊂ X_∞ (12.2 (f)).

(b) Antiperiodicity. w_z(π) = M e^(−S)z = ν e^S e^(−S)z = νz = ν w_z(0), since M e^(−S)z = ν e^S e^(−S) z on V. Then
v_z(π) = e^(−λπ/ω)νz = −z = −v_z(0). The extension to ℝ by v(θ + π) = −v(θ) is smooth: on [0, π] w_z is smooth into
every X_b (12.2 (d): w_z′ = A w_z − ω⁻¹ w_(S′z) and the equation iterated, with C ∈ C^∞ in operator norm, Lemma γ), and
every derivative matches at π and 0 up to the factor ν: A(π) = A(0) and w_(z′)(π) = ν w_(z′)(0) for every z′ ∈ V. So v_z
∈ C^∞(ℝ; X_b) for all b and v_z ∈ 𝒮 (13.2). The Jordan relation: w_z′ = A w_z − (U(θ, 0)e^(−Sθ/π) S z)/π, hence

ω(A − ∂_θ) w_z = (ω/π) U(θ, 0) e^(−Sθ/π) S z = w_(S′z),

and (L − λ)(e^(−λθ/ω)w) = e^(−λθ/ω) ω(A − ∂_θ)w (L = ω(A − ∂_θ) on functions, with ω∂_θ ↔ iμω; one computes
L(e^(−λθ/ω)w) = e^(−λθ/ω)[ω(A − ∂_θ)w + λw]). So (L − λ)v_z = v_(S′z). S′ is nilpotent on V, so v_z ∈ 𝒢(λ).

(c) *Injective:* v_z(0) = z. *Onto.* Let v₁, …, v_m be a chain at λ (every vector of 𝒢(λ) is a combination of chain
vectors, and every chain vector v_i is the top of the chain v₁, …, v_i, so it is enough to treat the top v_m). By Lemma
R, v_i ∈ 𝒮. Put w_i = e^(λθ/ω)v_i, so that w_i(θ + π) = νw_i(θ) and w_i′ = A w_i − w_(i−1)/ω (w_0 = 0). Then W = (w₁, …,
w_m) is a classical solution in X^m of W′ = (A ⊗ 1 − N/ω)W, where N is the nilpotent shift (NW)_i = w_(i−1); N commutes
with A ⊗ 1. The Hermitian part of −N/ω is bounded by 1/ω, so the energy estimate of 12.2 (e) holds with the rate (γ²/4 +
1)/ω, and the classical solution with the initial value Z = W(0) ∈ X_∞^m is unique. The function e^(−Nθ/ω)(U(θ, 0) ⊗ 1)Z
is a classical solution with the same initial value (12.2 (d); N commutes with A), so

W(θ) = e^(−Nθ/ω)(U(θ, 0) ⊗ 1)Z, that is w_i(θ) = U(θ, 0) Σ_(l≥0) (−θ/ω)^l/l! z_(i−l), z_i = w_i(0).

Quasi-periodicity W(π) = νW(0) reads (M ⊗ 1)Z = ν e^(aN)Z with a = π/ω, that is (M − ν)z_i = ν Σ_(l≥1) (a^l/l!) z_(i−l).
So (M − ν)z₁ = 0 and, by induction on i, (M − ν)^i z_i = 0: every z_i ∈ V. On V, M = νe^S, so e^(S⊗1)Z = e^(aN)Z, where
S ⊗ 1 and aN are commuting nilpotent operators on V^m. Then e^T Z = Z for T = S ⊗ 1 − aN, and e^T − 1 = Tφ(T) with φ(T)
= Σ T^k/(k + 1)! invertible (T is nilpotent), so TZ = 0: S z_i = a z_(i−1), that is z_(i−1) = S′z_i (S′ = S/a = (ω/π)S).
Hence z_(m−l) = S′^l z_m, and

w_m(θ) = U(θ, 0) Σ_l (−θ/ω)^l/l! S′^l z_m = U(θ, 0) e^(−S′θ/ω) z_m = U(θ, 0) e^(−Sθ/π) z_m = w_(z_m)(θ),

since S′/ω = S/π. So v_m = v_(z_m) and 𝒢(λ) = {v_z : z ∈ V}.

Jordan structure: (L − λ)v_z = v_(S′z) and S′ = (ω/π)log(ν⁻¹M_V) has, on V, the same chain lengths as M_V − ν = ν(e^S −
1) = νSφ̃(S) (φ̃ invertible): the kernels of the powers are those of S^k. ∎

**One λ per multiplier in the strip.** ν depends on λ only through λ mod 2iω. For λ and λ + 2iω both root spaces are
isomorphic to V by Lemma I (the isomorphism of the two root spaces is the multiplication of the functions by e^(2iθ),
which maps odd harmonics to odd harmonics: A_all_modes_second.md Lemma 2), and the strip −ω < Im λ ≤ ω contains exactly
one λ with a given ν. So the modes of the strip, with multiplicity, are in bijection with the eigenvalues ν ≠ 0 of M,
with Re λ = (ω/π) ln|ν|: |ν| > e^(λ₀π/ω) iff Re λ > λ₀.

*Check* (`ball_ident_check.py jordan`). Planted systems y′ = ((a + iκ)·1 + f(θ)N)y with N nilpotent of size n, f = f₀ +
2f₂cos 2θ, on odd harmonics |μ| ≤ 13, ω = 5/2 and 7/3: the exact ranks over ℚ (real embedding of the complex matrices)
of (L − λ)^k, λ = ωa, k = 1 … n + 1, against the numerical ranks of (M − ν)^k with M integrated by an ODE solver
(DOP853, rtol 10⁻¹³) and ν = −exp(λπ/ω): n = 3, f₀ = 1: nullities 1, 2, 3, 3 on both sides (one chain of 3); n = 3, f₀ =
0: 3, 3, 3, 3 (three eigenvectors; the truncation does not break it); n = 4, κ = 3: 1, 2, 3, 4, 4. `--mutate=nu` (ν =
−exp(λπ), the 1/ω lost) and `--mutate=sign` (ν = +exp(λπ/ω)) give M − ν invertible, the partitions differ, exit 1.

### 13.4 The exact modes, and what the count covers

The three exact modes of A_all_modes_second.md §2 are in 𝒮, hence in 𝒫: (h, k) = (iμωY, iμωZ), (G, (2j + 2 + iμω)Z) and
(∂_uY − ¼ζ̃G, ∂_uZ − ½ζ̃∂_uW) with ζ̃ = (1 + ω∂_θ)⁻¹Y₀². Their coefficients are sums of products of those of Y, Z, G,
W (with j-shifts: the coefficient of u^j of ∂_u f is (j + 1)f_(j+1)/ρ in the scaled form) and of ζ̃, whose harmonics are
those of Y₀² divided by 1 + iνω. They have every joint moment in (j, μ) by Lemma Mom and the algebra, so they are in 𝒮.
*Check on the real
system* (`ball_ident_check.py exactmodes`, float64, the head J = 56, N = 61 with the Magnus monodromy at K = 200): the
value at θ = 0 of each of the three modes, in the scaled basis, is an eigenvector of the head's monodromy with the
multiplier ν = −e^(λπ/ω): the relative residuals |Mz − νz|/|z| are 1.3×10⁻¹⁰, 3.3×10⁻¹⁰ and 6.9×10⁻¹⁰ for λ = 0, 1, 2,
and the wrong multipliers +e^(λπ/ω) and −e^(λπ) give 2.0, 4.2, 8.9 and 1.3×10⁻¹⁰ (for λ = 0, where −e^(λπ) = −1 is the
same number), 21, 531. This is the conventions of Lemma I (the value at θ = 0, the factor 1/ω, the sign) on the actual
system; `--mutate=nu` (ν = −e^(λπ)) exits 1. They are eigenvectors of L, so by Lemma I −1, −e^(π/ω\*) = −2.1128 and
−e^(2π/ω\*) = −4.4639 are eigenvalues of M, of multiplicity at least 1.

**What the identification gives.** Both directions hold, so no mode is lost in either direction. A mode of the physical
problem in 𝒫 (analytic at the centre and across the cone, in ℓ¹ of the scaled coefficients) is an eigenvector of M in X,
and an eigenvector of M in X is a mode in 𝒫 (it lies in 𝒮 ⊂ ℓ¹). The multiplicities agree. So a count of the eigenvalues
of M with |ν| > e^(Re λ₀π/ω) is a count of the modes at Re λ > λ₀ with multiplicity, in the strip −ω < Im λ ≤ ω. **No
claim of completeness is made**: that the perturbations of the physical problem that grow are spanned by these modes (a
spectral decomposition of the linearized flow), and Theorem M, which carries the statement from D = ∞ to large finite D,
are separate.

**What changes in the sketch of the review.** (1) The review took M X ⊂ D(D) from Tanabe–Sobolevskii; here M X ⊂ X_∞
(12.2 (f)). (2) "The recursion is solvable chain by chain" is proved by the explicit w_z (the surjectivity, which also
gives the Jordan structure and not only the dimension). (3) The review's M̃ = −e^(−λπ/ω)M with the eigenvalue 1 is the
same as the statement with ν = −e^(λπ/ω). (4) The review's remark that the scaling k/s_j is a similarity on D(D^∞) is
used implicitly: 𝒮 and X_∞ are invariant under it.

## 14. The second circle: where the two multipliers that are not exact modes lie

The count of §9 to §12 says: five multipliers of M with |ν| > r₁ = e^(−0.1π/ω) = 0.927928, that is Re λ > −0.1. Three
are exact: ν = −1, −e^(π/ω) = −2.1128 and −e^(2π/ω) = −4.4639 (λ = 0, 1, 2, §13.4). The count alone does not say where
the other two lie: two real multipliers with 0.928 < |ν| ≤ 1 would give the same five. One more application of (★★) at a
radius r₂ between 1 and 2.1128 closes this. The radius is r₂ = e^(0.5π/ω) = 1.453545 (Re λ = 0.5; ω = 4.19993), at
distance 0.4535 from the exact multiplier −1 and 0.6593 from −2.1128.

### 14.1 Every place where r enters

(★★) and its lemmas are stated for a general radius r. Going through §2 to §12 and the code (`mode_cut_ball.py`, the
class `BallResolvent`, `assemble`), r enters in the following places and nowhere else.

| where | what r does | at r₂ |
|---|---|---|
| Lemma 3, a₂₁ = ε_th/r, a₂₂ = ε_tt/r | the tail block of z − M₀ is z·1, its inverse has norm 1/r on \|z\| = r | both fall by r₁/r₂ = 0.638; a₂₂ < 1 is easier; ε_th = F(π) does not depend on r |
| Lemma 3, the continuation z − M₀ − tE for t ∈ [0, 1] | uses only the block norms on \|z\| = r | none |
| Lemma 4, the Schur order | the eigenvalues with \|w\| > r go to T₁₁: sd changes | 4 instead of 5: the exact multiplier −1 (\|ν\| = 1 < r₂) goes to T₂₂ |
| Lemma 4, \|R₁₁ y\| ≤ Σ \|v_i\|\|(V⁻¹y)_i\|/(\|w_i\| − r) | the distance of the poles to the circle | nearest pole 2.1128: distance 0.6593 (at r₁: 1.0 at distance 0.0721) |
| Lemma 4, T₂₂ Neumann series, θ = \|T₂₂^(K₀)\| r^(−K₀) < ½ | the rate r⁻¹ρ(T₂₂) | ρ(T₂₂) = 1 now (it was 0.4343): ρ(T₂₂)/r = 0.688 against 0.468; K₀ grows (the float64 pilot: 36 → 50); the program stops at K₀max = 400 |
| Lemma 4, \|R22\| and \|X R22\|, the column bounds cb of R Ψ(s) | sums of z^(−(k+1)) T₂₂^k | smaller: \|R\| 6.5×10¹⁰ against 1.46×10¹² (float64 pilot) |
| Lemmas 5, 6, a₁, a_Δ, a_dat, a_Ω, a_num | linear in cb, or in \|R\| (a_num = \|R\| ε_num) | fall with \|R\| |
| η, the rows ρ̃, the profile μ, F, I₀J, Lemmas D, Ω, H2x, E, TRUNC | none: they bound the system, not the resolvent | the same numbers |
| H1.f (12.4) | the contour \|z\| = r and the big circle | any r < R_big with Lemma 3 true on \|z\| = r |

So the proof of (★★) at r₂ is the same proof; Lemma 3 needs the criterion on the circle of r₂, and the program's
`BallResolvent` takes r as an argument and computes sd, K₀, θ and the distances itself. Two things are not assumed
anywhere: that sd is the same (it is read from the Schur form), and that K₀ stays below 400 (the program raises an error
when it does not close). Neither limit is a restriction of the lemmas.

### 14.2 What the run is

`mode_cut_ball.py run … --circle=0.5 --want=4` (branch wip/i361-ball-close, b3f89ff5b; raw folder
`I361-second-ball-dh610`) on the stored steps of the J = 80, N = 101 run: the steps and M do not depend on r; the Schur
form, `BallResolvent`, the column bounds and the assembly are made again with r₂. *Reviewed here:* the table of 14.1,
not the program's `--circle` option nor its controls at r₂, for example `plant` with the multiplier moved across r₂.

| quantity | r₁ (ball run, `go2.log`) | r₂ (ball run) | r₂ (float64 forecast) |
|---|---|---|---|
| multipliers outside | 5: 5.2114, 5.2114, 4.4639, 2.1128, 1.0 | 4: 5.2114, 5.2114, 4.4639, 2.1128 | 4: 5.2114, 5.2114, 4.4639, 2.1128 |
| \|R\| | 1.457×10¹² | 6.508×10¹⁰ | 6.505×10¹⁰ |
| K₀ and θ | 36, 0.301 | 50, 0.365 | 50, 0.365 |
| a₁ | 1.696×10⁻³ | 1.083×10⁻³ | 7.836×10⁻⁴ |
| a_Δ | 1.462×10⁻⁴ | 4.941×10⁻⁶ | 4.134×10⁻⁶ |
| a_dat | 1.303×10⁻³ | 6.033×10⁻⁵ | 5.136×10⁻⁵ |
| a_Ω | 5.712×10⁻⁶ | 3.286×10⁻⁷ | 2.389×10⁻⁷ |
| a_num | 1.434×10⁻⁷ | 6.405×10⁻⁹ | (not in float64) |
| ε_th | 9.294×10⁻⁴ | 9.294×10⁻⁴ | 9.335×10⁻⁴ |
| left side of (★★) | 3.154×10⁻³ | 1.149×10⁻³ | 8.399×10⁻⁴ |

The ball columns are the printed values, rounded to nearest. The second ball run is `run2_circle.csv` and `circle.txt`
of the raw folder `I361-second-ball-dh610`: exit 0 in 51 minutes, and `--want=5` on the same steps exits 1.

The float64 forecast (`ball_ident_check.py circle_run`, J = 80, N = 101, K = 400, the reviewer's flat cache
`flat.npz`: the certificate's flat r_t at every power, the weight of §10.4 dropped; float64 *numerical evidence*, not a
bound) at r₁ gives the author's flat row, left side 2.463×10⁻³ with 5 outside (the same as in §9), and at r₂ 8.399×10⁻⁴
with 4 outside: −65.9% of the left side. The float64 resolvent at r₂ (`circle_pilot`, heads J = 56, N = 61 and J = 80,
N = 101, Magnus K = 200 and 256) gives sd = 4, K₀ = 50 and |R| = 6.5×10¹⁰ for both heads.

### 14.3 The conclusion from the two counts

Let m(λ) be the algebraic multiplicity of ν(λ) = −e^(λπ/ω) as an eigenvalue of M, for λ in the strip −ω < Im λ ≤ ω; by
Lemma I it is the multiplicity of the mode at λ. Suppose (★★) closes at r₁ with count 5 (§9, the ball run) and at r₂
with count 4 (§14.2). Then, with H1 (§12) for the true M:

1. M has exactly 5 eigenvalues, with multiplicity, in |ν| > r₁ and exactly 4 in |ν| > r₂. So exactly one, with
   multiplicity, in r₁ < |ν| ≤ r₂, that is in −0.1 < Re λ ≤ 0.5.
2. The exact multiplier ν = −1 (λ = 0, §13.4) lies in r₁ < |ν| ≤ r₂ and has multiplicity m(0) ≥ 1. So m(0) = 1, and
   there is no other mode with −0.1 < Re λ ≤ 0.5, in particular none with 0 < Re λ ≤ 0.5 and none with −0.1 < Re λ < 0.
3. The four multipliers in |ν| > r₂ have Re λ > 0.5. They include the exact modes λ = 1 and λ = 2, so m(1) + m(2) +
   m(others) = 4 with m(1), m(2) ≥ 1: the others number 4 − m(1) − m(2) ≤ 2, with multiplicity, all with Re λ > 0.5.
   The float64 spectrum has the pair 2.2070 ± 1.1874 i (A_all_modes_second.md §4); the count does not need it.
4. So the growing modes (Re λ > 0) are exactly the modes with Re λ > 0.5, and counted with multiplicity there are
   **four**: one at λ = 1 (at least), one at λ = 2 (at least), and the rest.
5. The two shifts, λ = 0 and λ = 1, only change the coordinates. λ = 0 is the shift of τ (h = ∂_θY,
   A_all_modes_second.md §2), a move along the orbit of the solution; λ = 1 is the shift of t (h = G), the one gauge
   mode left once c = 1 at the centre (A_all_spacetime_review.md §5, item 4, where both are listed as exact and "the
   only gauge mode left is the shift of t"). λ = 0 is not growing (Re λ = 0), and it is simple by item 2. The shift of t
   spans a one-dimensional invariant subspace of the growing part (its eigenvector), and the quotient has dimension 4 −
   1 = **three**: the growing modes besides the shifts, with multiplicity. The third exact mode λ = 2 is the shift of r²
   (LARGE_D.md, Proposition 5, as quoted in A_all_spacetime_review.md §5). It is not a gauge mode there: it is the
   physical growing mode of the first solution (Theorem M of A_all_spacetime_review.md, "a real simple λ(n)" with |λ(n)
   − 2| ≤ C/n), and this note keeps it in the three. If m(1) = m(2) = 1, which the count does not decide and the float64
   spectrum says, the three are λ = 2 and the two others.

What the count does not decide is the individual multiplicities m(1), m(2). The statement "exactly three growing modes
besides the two shifts" is the count of the quotient: 4 − 1 = 3, which does not depend on them. What is not covered:
Theorem M carries it to finite D; completeness is not claimed (§13.4).

### 14.4 If the run at r₂ fails

If (★★) fails at r₂ (left side ≥ 1), the count of five stands and the two multipliers that are not exact modes stay
unlocated: the statement "three growing modes" is then not made. If sd ≠ 4 at r₂ the float64 spectrum is contradicted
(it has 4 outside, §14.2), and the run is reported before anything is concluded.

## 15. Status of the count of growing modes

Status words as in AGENTS.md. *Trusted* names code or an input that is not proved here. Everything below is for the
second echoing solution at D = ∞, the centre `centre_36_m131.json`.

| ingredient | status | trusted code, or hypothesis | where |
|---|---|---|---|
| Lemmas 1 to 6, T, Q, L | *proved* | exact arithmetic | §2, §9 |
| Lemma D (the true fields enter only through the plain r_t), Lemma Ω | *proved* | the norm of `nk_point.py` (§10.1); input r_t = 1.37×10⁻²⁰ of [A_all_second_nk.md](A_all_second_nk.md) §8 and its join: *certified* there, the join not re-checked by the second review (its finding 8) | §10.2, §10.3 |
| Lemma H2x (a power weight for the true solution) | *proved*; constants from float64 `mode_cut.py h2x`, *checked in balls* by the review (θ_hh, θ_low, s at five points, including x = 1.25, J = 110, the one used: s 9.2×10⁻⁷ against the note's 2.2×10⁻⁶) | used only by the ball run, through the envelope | §10.4 |
| Lemma E (H3), the centre's fields beyond the stored powers | *proved*; its float64 values *checked in balls* (`majcheck`; the review's `lemmaE`) | the centre only | §11 |
| the crop of the ball fields at \|μ\| = 215 | *proved* (Lemma Crop, §9: float64 sums of nonnegative terms, planted-checked); the review's `trunc` in balls confirms it (remainders 10⁻³² against 3×10⁻²⁵) | `TRUNC` = 1000 and the outward factors of the matrices | §9 |
| H1: evolution family, M compact with M X ⊂ X_∞, the log-norm bound, the count of the Riesz projection | *proved* (Dyson series, Lemma Mom, Lemma γ); no cited theorem; constants *checked* by `ball_ident_check.py dyson`, `moments`, `weights` | the profile μ for the log norm (float64 code below) | §12 |
| float64 majorants of `mode_tail.py` (series, entries, d, Δ, allowances; the factors 1 + 10⁻⁹, 1 + 10⁻¹²), numpy `eigvalsh` and SVD norms with their 10⁻⁹ margins | *trusted code*; series, entries and d checked in balls by the first review, the extension, the slack series and the slack matrix there and here | python-flint, FLINT 3.6.0 | §9 |
| the ball run at r₁ = e^(−0.1π/ω), J = 80, N = 101: left side 3.154×10⁻³ < 1, 5 outside (5.2114 twice, 4.4639, 2.1128, 1.0) | run in raw folder `I361-second-ball-dh610` (`go2.log`, sol2_cert) | the rows above | §9, [raw `go2.log`] |
| **the count: exactly five eigenvalues of the monodromy M outside \|z\| = r₁, with multiplicity** | ***certified***, with the trusted code of the rows above; rests on Lemma H2x through the envelope of the run (see below) | the rows above | §9 to §12 |
| Lemma I: eigenvalues of M ↔ modes in 𝒫, with multiplicity and Jordan structure | *proved* (M compact: §12; regularity Lemma R); checked by `ball_ident_check.py jordan` | none beyond H1 | §13 |
| the exact modes λ = 0, 1, 2 | *proved* (symmetry, algebra on the equations: A_all_modes_second.md §2) and *checked* (residuals 7×10⁻¹³ at the centre; their values at θ = 0 are eigenvectors of the head's monodromy with ν = −e^(λπ/ω) to 7×10⁻¹⁰, `exactmodes`) | the centre | §13.4 |
| **five modes in 𝒫 with Re λ > −0.1, with multiplicity (λ = 0, 1, 2 and two more)** | ***certified*** (the count, Lemma I) | as the count | §13 |
| the count at r₂ = e^(0.5π/ω): exactly four outside | ***certified***: the ball run (`--circle=0.5 --want=4`), left side below 1.15×10⁻³; float64 forecast 4 outside, 8.4×10⁻⁴ | as the count | §14 |
| **three growing modes in 𝒫 (Re λ > 0) besides the two shifts, with multiplicity** | ***certified*** (the two counts, Lemma I, 14.3) | as the counts | §14.3 |
| every mode analytic at u = 0 is in 𝒫, so the two counts are of all of these | *proved* | none beyond the fields' series | [A_all_modes_disc.md](A_all_modes_disc.md), Theorem 1 |
| modes smooth but not analytic at u = 0 (A_all_modes_disc.md 3); completeness (the growing perturbations are spanned by the modes); Theorem M (D large) | not claimed here; Theorem M is *proved* conditional on the count at D = ∞ | A_all_spacetime_review.md | §13.4 |

**What the count rests on besides the code.** The ball run used the slack of Lemma H2x, an envelope
s_j = r_t min(1, e^(−0.2231(j − 147))) with the weight e^(a_f(a + 1)) of `ga` in the tail's Gershgorin bound. The
certificate cites that run. Its envelope is valid for the true solution by Lemma H2x. §10.5 gives the other two ways to
state the same count: the float64 run with the certificate's flat r_t and the unneeded weight dropped (the same count,
left side 2.463×10⁻³ to every digit, d lower by up to 0.109, Δ larger by at most 3.5×10⁻⁶ relative in a component,
`flatdom`), which uses no H2x and is float64; and a ball run in that configuration, which is not made and would remove
H2x from this table (it needs `tail_terms` without the weight, a change of `mode_tail.py`, and the reassembly of the
profile and η: 2.3 core hours with the stored steps). Until it is made, the count is *certified* given H2x, which is
*proved* with its constants checked in balls.

**What would change a status.** A failing check in `ball_ident_check.py` or a different count at r₂ in the ball run. The
three exits of the report: sd ≠ 4 at r₂ contradicts the float64 spectrum (A_all_modes_second.md, the second solution);
a left side ≥ 1 at r₂ leaves the count of five standing and the two multipliers unlocated.


## 16. Commands and controls of sections 9, 10, 12 to 14

All from `solver/inner_conv`, with `OMP_NUM_THREADS=1`, CENTRE = `centre_36_m131.json`. FLAT.npz is the float64 cache of
the review's `flatrun`: `review_ball_close.py flatrun CENTRE OUTDIR` writes `OUTDIR/flat.npz` (one process, 1 minute;
its last line is `flat r_t, weight dropped: tail sound True, count outside 5, left side 2.4630e-03`, exit 0, reproduced
here). Every plain command exits 0 and each mutation 1 (the table is the output of one script run, with the seconds of
each):

| command (from `solver/inner_conv`, `OMP_NUM_THREADS=1`) | exit | last line | seconds |
|---|---|---|---|
| `ball_ident_check.py dyson` | 0 | PASS dyson | 1 |
| `ball_ident_check.py dyson --mutate=exponent` | 1 | FAIL dyson (mutation exponent) | 1 |
| `ball_ident_check.py dyson --mutate=shrink` | 1 | FAIL dyson (mutation shrink) | 2 |
| `ball_ident_check.py dyson --mutate=energy` | 1 | FAIL dyson (mutation energy) | 1 |
| `ball_ident_check.py dyson --mutate=nowendel` | 1 | FAIL dyson (mutation nowendel) | 2 |
| `ball_ident_check.py jordan` | 0 | PASS jordan | 1 |
| `ball_ident_check.py jordan --mutate=nu` | 1 | FAIL jordan (mutation nu) | 0 |
| `ball_ident_check.py jordan --mutate=sign` | 1 | FAIL jordan (mutation sign) | 1 |
| `ball_ident_check.py moments CENTRE` | 0 | PASS moments | 4 |
| `ball_ident_check.py moments CENTRE --mutate=weakA` | 1 | FAIL moments (mutation weakA) | 4 |
| `ball_ident_check.py moments CENTRE --mutate=noB` | 1 | FAIL moments (mutation noB) | 4 |
| `ball_ident_check.py moments CENTRE --mutate=halfmoment` | 1 | FAIL moments (mutation halfmoment) | 4 |
| `ball_ident_check.py weights` | 0 | PASS weights | 0 |
| `ball_ident_check.py weights --mutate=halfexp` | 1 | FAIL weights (mutation halfexp) | 0 |
| `ball_ident_check.py exactmodes CENTRE` | 0 | PASS exactmodes | 8 |
| `ball_ident_check.py exactmodes CENTRE --mutate=nu` | 1 | FAIL exactmodes (mutation nu) | 7 |
| `ball_ident_check.py crop CENTRE` | 0 | PASS crop | 16 |
| `ball_ident_check.py crop CENTRE --mutate=big` | 1 | FAIL crop (mutation big) | 16 |
| `ball_ident_check.py flatdom CENTRE` | 0 | PASS flatdom | 7 |
| `ball_ident_check.py flatdom CENTRE --mutate=keepweight` | 1 | FAIL flatdom (mutation keepweight) | 6 |
| `ball_ident_check.py circle_pilot CENTRE --J=80 --N=101 --K=256` | 0 | PASS circle_pilot | 16 |
| `ball_ident_check.py circle_pilot CENTRE --J=80 --N=101 --K=256 --mutate=samecircle` | 1 | FAIL circle_pilot (mutation samecircle) | 19 |
| `ball_ident_check.py circle_run CENTRE FLAT.npz --J=80 --N=101 --K=400` | 0 | PASS circle_run | 127 |
| `ball_ident_check.py circle_run CENTRE FLAT.npz --J=80 --N=101 --K=400 --mutate=samecircle` | 1 | FAIL circle_run (mutation samecircle) | 122 |

What each command checks: `dyson` (§12.2, 12.5: K_n in balls, Wendel's bound, the planted propagators against the Dyson
and the energy bounds), `jordan` (§13.3: Lemma I's partitions), `moments` (§12.1: the inequalities of Lemma Mom on the
centre), `weights` (§13.2: Peetre's inequality with constant 1), `exactmodes` (§13.4: the exact modes against the head's
monodromy), `flatdom` (§10.5: the tail terms of the flat and the envelope configuration), `crop` (§9: Lemma Crop),
`circle_pilot` and `circle_run` (§14.2: float64 forecasts at the two radii; the mutation uses r₁ twice, so the count 4
at the second radius is not found). The ball run at the second radius is not among them: it is in raw folder
`I361-second-ball-dh610` (§14.2).

The numbers of §14.2's last column come from `circle_run` and `circle_pilot` above. `circle_run` on the reviewer's cache
and on the cache made again here by `flatrun` give the same line to every printed digit (left side 2.4630×10⁻³ at r₁,
8.3990×10⁻⁴ at r₂).
