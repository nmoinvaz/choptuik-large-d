# A_all_modes_tail_review: an independent check of the mode determinant's tail bound (#361, P13)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. It reviews [A_all_modes_tail.md](A_all_modes_tail.md)
and `solver/inner_conv/mode_tail.py`, which I did not write. Code: `solver/inner_conv/review_mode_tail.py`. It shares
with `mode_tail.py` only the stored centre (`centre_36_m131.json`, sha256 `59812453…`; `centre48_ns.json`, `d3aaae27…`).
My fields, matrices C(θ), monodromies and log norm bounds are new code from the equations of A_all.md §1 and
A_all_modes_second.md §1. I read `mode_tail.py` before I derived the lemmas, so §1 is a check against the code, not a
blind derivation; the independence is in §2. Everything below is float64 *numerical evidence* unless a line says arb.

**Verdict.** The claim does **not** stand. The lemmas, the constants and the arithmetic of the note are right but for F7
and F9 (§1, §2); its inputs are not.

- *Margin.* For solution 2 the change of the monodromy the count tolerates is **2.3e-11** (weighted norm, head J = 80,
  |ν| ≤ 60; the same at J = 48), and **5.5e-11** at the very most in this ℓ². The note assumes 2e-8, 870 times more
  (solution 1: 1.1e-7). (★) at J = 112, N = 101 is 2.8e-9, 120 times over.
- *Head size.* With the stored 130 powers J = 126 is the largest head the method evaluates: (★) = 3.5e-11 at N = 121.
  That fails 2.3e-11 and passes 5.5e-11 only generously. J = 128 is outside the method (ε_th = 4.6).
- *H3 is not provable at Q = 0.70.* A contraction at a larger weight closes to ρ′ = 1/28.8, a decay of **0.80** per
  power (§4). The weights e^(0.3 j) then diverge, so a_f ≤ 0.22, and (★) at J = 112 is 9e-6 (a_f = 0.2).
- *H2 is not needed as stated.* The 1/36 certificate gives a relative 1e-4 only to power 97 (the 1/48 one to 63), but
  its absolute radius in place of κ = 1e-4 *lowers* (★) at J = 112 from 2.35e-9 to 1.48e-9 (§3).

Left of H1 to H4: H1 (the pair needs a statement the note does not make, F4), H3 (fatal), H4 (not rechecked), and H2
only for sums weighted by e^(σ|μ|), which no certificate covers (F5). Status: *conditional*, and H3 is not provable.

## 1. The proofs on paper

| step | my constant | note and code |
|---|---|---|
| Lemma 2: z = Wy, (‖z‖²)′ ≤ 2μ‖z‖²; ε_th = ε_tt = e^(−a_f(J+1)+I₁), ε_ht = e^(−B(J+1)+I₂); ∫F₂F₁ dr with n_j′ = ‖A_th e_j′‖ | same | same |
| Lemma 3 (Schur): λ − H₁₁ − B(λ − H₂₂)⁻¹B* ⪰ 0, (λ₁ − H₂₂)⁻¹ ⪯ 1/(λ₁ − d), h h* ⪯ ‖h‖₁ diag\|h\| | same | same |
| block norms [[a₀ + κ_Cε_hh, ‖C‖ε_ht/τ], [τ‖C⁻¹‖ε_th, ε_tt]]: ρ < 1 iff (1−a₀−κ_Cε_hh)(1−ε_tt) > κ_Cε_htε_th | κ_C cancels, (★) is sharp: [[0.9, e], [e, 0]] crosses 1 at e² = 0.1 = δ (`selftest`) | same |
| cell allowance (h/2)\|H′\| + (h²/8)L₂ (Weyl, Taylor) | half of the code's second term | code is larger |
| Gershgorin d: five row-sum terms (B00 row, c row of B01, B10 columns by s_(j+m)/s_j ≤ 1 + m/(2(j+1)), …) | same | same, but G_a carries e^(a_max(a+1)) (F9) |
| the scale e^(0.1π/ω) = 1.078 of the line on every ε | needed | text says included, code does not (F7) |

## 2. A second implementation

- *Matrices and modes.* My C(θ) (series in u at each θ of a 1024-point grid, Toeplitz products) against `lam_nu` over
  |ν| ≤ 60 at four θ, J = 16: largest difference over largest entry **1.7e-15** (`own`; `drop` 0.97). The three exact
  modes of A_all_modes_second.md §2, built by me at θ = 0, are eigenvectors of my head monodromy at J = 112: residual
  6.9e-13, 4.1e-13, 2.4e-13 (`oblique`). That checks C(θ), the modes and the Floquet form.
- *Log norm.* Own bound, 1200 cells, own allowance: head J = 80: I₀ = 8.716, e^I₀ = 6098 ≥ |M₈₀| = 4442.6; J = 112:
  8.722 (the note's whole-system 8.761 is above both). Weighted I₁ (a_f = 0.3): 10.551 and 10.558, head-only ε_th
  1.07e-6 and 7.3e-11, against the note's 2.1e-6 and 1.5e-10. A finite section of 200 layers (the centre as a polynomial
  beyond 130) has I₁ = 10.563, the note's 11.271: the 0.7 is the data slack (allowance 0.22 × π). The tail block's true
  largest eigenvalue (rows 129 to 329, 12 values of θ) is −34.3, below the Gershgorin d = −21.4 (`lognorm`).
- *Planted truth* (`selftest`): a symmetric constant A, e^I = |exp(πA)| to 1e-9; a non-normal θ-dependent system, e^I =
  61 against |M| = 6.1 and the weighted row bound 97 against 1.05; the Jordan block [[.5, 1e3], [0, .5]], whose
  stability radius 2.4999993e-4 is exact; (★)'s sharpness.
- *Direct test* (`direct`, my J = 120 monodromy, Taylor order 28, 64 steps, resolution 1.3e-12 against 96 steps),
  E = M₁₂₀ − (M_J₀ ⊕ 0), 2-norms against the bounds of `data/mode_tail.csv` (a_f 0.3, B 0.4, N = ∞):

| J₀ | \|E_hh\| | bound | \|E_ht\| | bound | \|E_th\| | bound |
|---|---|---|---|---|---|---|
| 40 | 1.8e-5 | 11 | 3.2e-4 | 9.7e-2 | 8.2e-5 | 0.32 |
| 48 | 7.8e-7 | 0.83 | 7.0e-7 | 3.9e-3 | 3.6e-6 | 3.0e-2 |
| 56 | 3.4e-8 | 6.7e-2 | 9.8e-10 | 1.6e-4 | 1.5e-7 | 2.8e-3 |
| 64 | 1.4e-9 | 5.6e-3 | unresolved | 6.5e-6 | 6.6e-9 | 2.5e-4 |

My E_ht and E_th agree with the note's measured values to 3% at every J₀ it lists (J₀ = 80 is unresolved). No bound is
violated. The bound on E_hh is 6e5 to 4e6 above the measured block, the loosest of the four (F8).

## 3. H2 from the certificate (step 4)

The radius r bounds Σ_μ |δ_(j,μ)| ρ^j at every power: r = 5.31e-23 at 1/48, 1.37e-20 at 1/36 (r_t of
A_all_second_nk.md §8). The 1/48 file is a start, noisy at 1e-19 beyond power 50, so I scale the 1/36 centre by (3/4)^j
(they agree to 1e-9 for j ≤ 40). Relative slack r / Σ_μ|Y_j|:

| j | 63 | 64 | 80 | 97 | 98 | 110 | 128 | 130 |
|---|---|---|---|---|---|---|---|---|
| 1/48, r = 5.31e-23 | 5.7e-5 | **1.1e-4** | 4.8 | 4.0e5 | 7.7e5 | 2.3e9 | 3.5e14 | 1.4e15 |
| 1/36, r = 1.37e-20 | 2e-10 | 3e-10 | 1.3e-7 | 7.8e-5 | **1.1e-4** | 1.0e-2 | 9.2 | 20 |

The largest power with a relative 1e-4 is **63** (1/48) and **97** (1/36). H2 as written (κ = 1e-4 to power 128) is not
supported beyond 97, and is not needed: with the slack at power j set to r (flat, so counted generously; the same ratio
for the weighted sums) the note's code gives (★) = **1.48e-9** at J = 112, N = ∞, against 2.35e-9 (`sens`), since κ =
1e-4 at the low powers, where the certificate gives 1e-20, was the larger slack (norm 1.15e-2 against 1e-9 at a = 0).
Left unproved: the weighted sums (σ up to 0.4) and the harmonics beyond the stored 131 (F5).

## 4. H2 and H3 beyond the certificate (step 5)

The true tail e_H (powers above J₀ = 130) is a fixed point of T(V) = P_>J[K(Ȳ + e_L + V) − Ȳ], K = A c B c, where
|e_L|_ρ ≤ r_t. With |A| ≤ 1/(2j+1), |B| ≤ 1/ρ′, |I f| ≤ (ρ′/2)|Y||f|/(J+2): T contracts at the weight ρ′ = xρ by
L_H = |c|²/(ρ′(2J+3)) + (ρ′/2)|Y|/(J+2) · (|c||Z| + |c|²|Y|/ρ′)/(2J+5), and R = (s + L_g ε_L)/(1 − L_H) with s the norm
of P_>J A Ḡ. The fixed point in the ρ′ ball is also the one in the ρ ball (L_H(ρ) = 0.43), so it is the true one. Then
Σ_μ|Y_(j,μ)|ρ^j ≤ R x^(−j) for j > 130, and the same for c, W, Z, G with the norm of their difference. Norms are float64
sums of moduli times 1.000001; the algebra is arb (`tailh3`; planted: the same code at J₀ = 100 on the centre cut there,
where the tail is known, gives R above the actual tail by 4, 5, 12; it fails without the source term).

| x = ρ′/ρ | 1.00 | 1.10 | 1.20 | 1.25 | 1.30 | 1.35 |
|---|---|---|---|---|---|---|
| L_H | 0.43 | 0.49 | 0.64 | 0.78 | 1.05 | 1.69 |
| R | 1.2e-19 | 5.3e-14 | 1.2e-8 | 6.1e-6 | no | no |

So **Q′ = 1/x = 0.80** is proved and 0.77 is not (the weights e^(0.3 j) need x ≥ 1.35; the true decay 0.686 is x =
1.457). `mode_tail` with Q = 0.77: a_f = 0.3 diverges (d = 8.8e8); (★) at J = 112 is 1.03e-7 at a_f = 0.25, 1.04e-5 at
0.2 (Q = 0.80 the same). With H2 from the certificate and H3 as proved (Q = 0.80, tail times 2e4 to cover the
envelopes): 9.0e-6 at a_f = 0.2 and 1.4e-3 at 0.15; 3e3 and 2e4 give the same digits. Reaching 5.5e-11 takes J near 170,
40 powers more than the centre has. **H3 cannot be proved at 0.70 by this route.**

## 5. The margin (step 6)

`margin` on the head J = 80, |ν| ≤ 60 (|M| = 4442.59): five multipliers outside the circle 0.9279, λ = 0, 1, 2 and
2.206976 ± 1.18738 i, the next −1.1250 ± 3.9389 i, spectral radius of the rest 0.4646. Solution 1's quotient has
|C||C⁻¹| = 6.4e5. Here the quotient by the five has |Mq^k| up to 7.9e8 and float64's Lyapunov solve fails, so I solve
X − MqᴴXMq/ρ′² = 1 in arb at 700 bits (own Cholesky) on the quotient as float64 numbers:

| ρ′ | a₀ | \|C\|\|C⁻¹\| | δ = (1 − a₀)/\|C\|\|C⁻¹\| |
|---|---|---|---|
| 0.8 | 0.8 | 1.0e10 | 1.96e-11 |
| 0.9 | 0.9 | 4.4e9 | **2.29e-11** |
| 0.95 | 0.95 | 3.0e9 | 1.65e-11 |

The best any norm could give for a change measured in this ℓ² is the stability radius, min over \|z\| = 1 of σ_min(z −
Mq): 1.9e-10 for the quotient by five, **5.5e-11** by the three closed forms (the pair stays inside Mq), 7.8e-13 for M
itself (mode 0 at 1.078 sits 8% off the circle at condition 5e9). So δ_allowed ≤ 5.5e-11 and the weighted norm gives
2.3e-11. `mode_margin_check.py` (another monodromy, the change planted) gives 5.45e-11, and 3.7e-9 when power j is
weighted by 0.8^−j. Also needed, not in (★): the oblique term, the share of the closed forms beyond J times |T₁₂| =
3.0e3: 1.8e-10 at J = 80, 7.7e-12 at 88, 6e-16 at 112 (`oblique`), so J ≥ 88; and the head's own arithmetic: my float64
floor is 1.3e-12 and the note's 80-bit bound for solution 1 is 9e-9, so the head must be computed to about 128 bits.

(★) from `data/mode_tail.csv` and `sens` (the note's hypotheses):

| J | 104 | 112 | 120 | 124 | 126 | 128 |
|---|---|---|---|---|---|---|
| N = ∞ | 2.6e-8 | 2.35e-9 | 2.10e-10 | 6.3e-11 | 3.4e-11 | ε_hh² 1.9e-11, ε_th 4.6 |
| with N = 121 | 2.6e-8 | 2.4e-9 | 2.10e-10 | 6.3e-11 | 3.5e-11 | not valid |

For 2.3e-11 the number asks for **J ≈ 128 and N ≈ 121** (ε_Δ(111) = 1.2e-11, ε_Δ(121) = 3.8e-13), with the exact block
beyond J: more powers than the centre has. For 5.5e-11: J = 126, N ≥ 111. For the assumed 2e-8: J between 105 and 112
at N = 101 (J = 104 gives 2.7e-8), which is the note's claim; the budget under it is wrong.

## 6. Findings

| # | severity | finding |
|---|---|---|
| F1 | high | The margin is 2.3e-11 (5.5e-11 at most), not 2e-8; (★) at J = 112, N = 101 is 120 times over (§5). |
| F2 | high | No head the stored centre can carry passes 2.3e-11: J = 126 gives 3.5e-11 and J = 128 is outside the method (§5). |
| F3 | high | H3 at Q = 0.70 is unproved; the proved Q′ = 0.80 forces a_f ≤ 0.22 and (★) = 9e-6 at J = 112, a_f = 0.2 (§4). |
| F4 | medium | Solution 2 has a pair that is not exact. The weighted-norm step of §2 needs all five removed, with the pair's subspace perturbed by E; the note removes the three. Counting by the stability radius of the quotient by three, or by inertia, needs its own lemma and gives 5.5e-11 at best. |
| F5 | medium | H2 holds to power 97 only; weighted sums and harmonics above 131 have no certificate. The certificate's radius lowers (★) (§3). |
| F6 | medium | The oblique term (J ≥ 88) and the head's arithmetic (about 128 bits) are not in the budget. |
| F7 | low | The scale 1.078 of the line is in the text and not in the code: ε_hh is low by 8% and the product term by 16%. |
| F8 | low | ε_hh² is 6e5 to 4e6 above the measured \|E_hh\| (sound, loose). A bound that used the measured E_ht path would cut J. |
| F9 | low | ∫F₂F₁ is a midpoint sum and the cumulative sums take the full cell at r: not upper bounds; the error is below 1e-3 relative since μ > 0 (max μ 5.4). ε_Δ uses the log norm of the 90-harmonic head for the N-harmonic head (e^(π n_Δ) − 1 < 1e-6). The Gershgorin sum carries e^(a_max(a+1)) on G_a (unexplained, conservative); `remainder` is unused: powers above 800 are dropped (0.7^672). |

## 7. Controls and commands (from the root; each `--mutate=` exits 1 where the plain command exits 0)

| `python3 solver/inner_conv/review_mode_tail.py …` (CENTRE_36, CENTRE_48: the two centre files) | mutation, exit |
|---|---|
| `selftest` | `halve` 1; `delta` 1; `noproduct` 1 |
| `h2 CENTRE_36 CENTRE_48 --out=solver/inner_conv/data/review_mode_tail_h2.csv` | `radius` (r × 100) 1 |
| `own CENTRE_36 --out=solver/inner_conv/data/review_mode_tail_own.csv` | `drop` 1 |
| `oblique CENTRE_36 --J=112 --out=solver/inner_conv/data/review_mode_tail_oblique.csv` | `omega` (ω + 1e-3, at J = 48) 1 |
| `tailh3 CENTRE_36 --nmax=300 --Pg=1024 --xs=1.0,1.05,1.1,1.15,1.2,1.25,1.3,1.35 --out=solver/inner_conv/data/review_mode_tail_tailh3.csv` | `nosource` (with `--planted --J=100 --xs=1.0,1.1,1.2`) 1 |
| `direct CENTRE_36 --out=solver/inner_conv/data/review_mode_tail_direct.csv` | `bound` (bounds × 1e-3) 1 |
| `margin CENTRE_36 --J=80 --N=60 --prec=700 --wd=0.8,0.9,0.95 --out=solver/inner_conv/data/review_mode_tail_margin.csv` | `delta` (× 1e3, at J = 48) 1 |
| `lognorm CENTRE_36 --Js=80,112 --sec=200 --Jsec=112 --note_I1=11.271 --out=solver/inner_conv/data/review_mode_tail_lognorm.csv` | `halve` (at `--Js=80`) 1 |
| `sens CENTRE_36 --label=NAME --Js=112 --Ns=inf --af=0.3 [--q=0.77 --abs=1.37e-20 --tailmult=2e4] --out=solver/inner_conv/data/review_mode_tail_sens.csv` | none: reproduces the note at the default |
