# A_all_modes_tail: the part of the mode determinant beyond the kept powers and harmonics (#361, P13)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Code: `solver/inner_conv/mode_tail.py`; bounds in
`solver/inner_conv/data/mode_tail.csv`. It answers [A_all_modes_second.md](A_all_modes_second.md) §7 item 1.

**Verdict.** *Conditional*, and not enough at the blocks the count was made with. The part of the monodromy beyond power
J and harmonic N is bounded for every theta by sums of moduli of the centre's fields and the largest eigenvalue of
weighted Hermitian parts of the system's matrices (§3 to §6). The count needs (★) of §2, and **no head the stored centre
allows satisfies it for solution 2**: the margin is 2.3e-11 ([review](A_all_modes_tail_review.md), §5), and the left
side is 8.7e-4 at J = 80, N = 61 (4.0e-5 from the powers beyond J, 8.3e-4 from the harmonics beyond N), 2.8e-9 at J =
112, N = 101 and 3.5e-11 at J = 126, N = 121, the largest. H3 at Q = 0.70 has no proof either (the review proves 0.80).
So the count (three growing modes for solution 2) stays numerical evidence. The bound on ε_hh is the loose part, about
1e6 above the measured block, and the margin is larger in other weights (§2). Solution 3 (ρ = 1/45): no passing bound at
J = 104 and 120, the sizes tried. Its fields fall by 0.743 per power, the weight slope is limited to 0.15, J = 120 gives
1.9 (§7), and the method would need J near 200, beyond the stored 130 powers.

**Since then** [A_all_modes_cut.md](A_all_modes_cut.md) applies the head's resolvent to the cut before taking norms. Its
criterion for solution 2 holds in float64 from J = 68, N = 91 on, with the proved decay 0.80. What is left is ball
arithmetic.

## 1. Setting and hypotheses

The system of the second note's §3: y′ = A(θ) y, A = (−D + C(θ))/ω on ℓ² over (type h or k, power j), k scaled by
s_j = (2(j+1)/ρ)^½, D = diag(2j+1, 2j+2), monodromy M = Φ(π, 0) over one period. Layer j is the pair (h_j, k_j). The
head
is the layers j ≤ J with the harmonics |ν| ≤ N; M_J is its monodromy with zeros beyond; E = M − M_J has blocks E_hh,
E_ht, E_th, E_tt (row then column, head or tail), and ε_·· are their norm bounds.

- **H1.** The entries of C are the ones written from the equations (`check`, §8); the evolution family exists on ℓ²;
  M is compact, with the multiplicities of the second note's §7 item 5.
- **H2 (data).** True Y = stored Y + δ with sum_μ |δ_j| ≤ κ sum_μ |Y_j| at every power, κ = 1e-4. The certificate of
  solution 2 (radius 1.37e-20 at 1/36) gives it to power 97. Its radius put in directly serves better (review, §3).
- **H3 (decay).** Beyond power 128 every field's sum of moduli per power falls by at least Q per power, and Y beyond
  130.
  Measured for Y from 60 to 130: 0.685 (ρ = 1/36), 0.743 (ρ = 1/45). Q = 0.70, 0.75. Proved for ρ = 1/36: 0.80 only
  (review, §4).
- **H4 (arithmetic).** Float64 sums of nonnegative terms carry 1 + 1e-12 a step; `eigvalsh` is good to 1e-9.

Status: the lemmas are *proved*, the numbers *conditional* on H1 to H4; nothing is sampled in theta (§4).

## 2. The inequality the winding number needs

**Lemma 1.** Let M₀, E be compact, M = M₀ + E, and the circle |ν| = r free of the spectra of M₀ + sE, s ∈ [0, 1]. Then
M and M₀ have the same number of eigenvalues, with multiplicity, in |ν| > r (the Riesz projector is continuous in s;
Gohberg and Sigal). ∎ The second note's §6 splits off the three exact modes; the quotient Mq has |C Mq C⁻¹| = a₀ < 1
in a
weighted norm, |C||C⁻¹| = κ_C, and tolerates a change δ_allowed of Mq (1.1e-7 for solution 1, J = 52), of which δ_old
is used by the head's numerics. Put on head ⊕ tail the norm |(u, v)| = |Cu| + τ‖v‖. The matrix of block norms of the
perturbed quotient is [[a₀ + κ_C ε_hh, ‖C‖ε_ht/τ], [τ‖C⁻¹‖ε_th, ε_tt]]. Its spectral radius is below 1 iff
(1 − a₀ − κ_C ε_hh)(1 − ε_tt) > κ_C ε_ht ε_th, which gives, with δ_budget = δ_allowed − δ_old:

```math
(\star)\qquad \varepsilon_{hh} + \frac{\varepsilon_{ht}\,\varepsilon_{th}}{1-\varepsilon_{tt}} \;\le\; \delta_{\rm
budget}.
```

The ε are norms in the scaled ℓ², times the line's scale 1.08, which the code leaves out: its ε_hh is 8% low, its
product term 16%. ε_hh contains the cut in ν. The head's allowance 1.7e-8 for that cut (second note §5) is replaced by
ε_Δ of §6. For solution 2 δ_allowed is **2.3e-11** in the weighted norm and 5.5e-11 at most in this ℓ² (an estimate in
float64, two programs: `review_mode_tail.py margin`, `mode_margin_check.py`). With the coefficient of power j taken
times 0.8^−j the most is 3.7e-9, 67 times larger (`data/mode_margin.csv`); the ε were not bounded in that weight.

## 3. The tool: a weighted log norm

**Lemma 2.** Let φ(j) = min(j, J+1), a(θ) linear, W = diag e^{a(θ)φ(j)}, z = Wy, μ(θ) = λ_max(Herm(W A W⁻¹) + ȧ diag φ).
Then ‖z(θ₂)‖ ≤ exp(∫μ) ‖z(θ₁)‖. *Proof.* z′ = (WAW⁻¹ + ȧ diag φ) z and (‖z‖²)′ = 2 Re⟨z, z′⟩ ≤ 2μ‖z‖². ∎

With I = ∫₀^π μ for the profile a from a₀ to a₁:

- a₀ = 0, a₁ = a_f > 0: rows j > J have weight e^{a_f(J+1)} at π, so ‖P_{>J} M‖ ≤ e^{−a_f(J+1) + I₁}. This is ε_th
  and also
  bounds ε_tt.
- a₀ = −B < 0, a₁ = 0: tail inputs have weight ≤ e^{−B(J+1)}, head outputs weight 1: ε_ht ≤ e^{−B(J+1) + I₂}.
- a = 0: I₀ = 8.76, e^{I₀} = 6.4e3 against the measured |M| = 4.4e3 (tight to 1.4).

## 4. Bounding μ(θ) for the whole infinite system

*The exact block*, layers j ≤ J_M = 128: the harmonic matrices Λ_ν (|ν| ≤ 90, `lam_nu`) are weighted and symmetrized
at the centre of each of 1200 cells, and the largest eigenvalue taken. Across a cell μ moves by at most
h/2 (‖H′(θ_k)‖ + h/2 L₂), H′ the exact derivative at the centre and L₂ = Σ_ν ν² ‖\|Λ_ν\|∘W_ext‖ plus weight terms
(a bound of ‖H″‖). Added: the entries beyond |ν| = 90 (1.2e-12), the slack of H2, 1e-9.

*Entry bounds.* For a field f let f̂_j = Σ_μ |f[j, μ]|; then sup_θ |f_j(θ)| ≤ f̂_j, and every entry of C is a sum of
products
of f̂ (`entries`). For c, W, Z, G the f̂ are the sums of moduli of the actual float64 fields (cancellations kept) plus
1e-10 of the cancellation-free majorant (rounding), its Chernoff overflow beyond |μ| = 215, and the slack. Majorants
without the actual fields lose 30 to 360 times per power (c₂₀: 5e-5 against 1.6e-3) and gave a growth e^55 against e^8.4
(development runs, not kept in a log). That route is closed.

*The tail j > J_M.* **Lemma 3.** Let H = [[H₁₁, B], [B*, H₂₂]] be Hermitian, λ₀ = λ_max(H₁₁), λ_max(H₂₂) ≤ d < λ₀ and
BB* ⪯ diag(Δ). Then λ_max(H) ≤ λ₁ = λ_max(H₁₁ + diag(Δ)/(λ₀ − d)). *Proof.* For λ > d, λ_max(H) ≤ λ iff
λ − H₁₁ − B(λ − H₂₂)⁻¹B* ⪰ 0. At λ₁ ≥ λ₀: B(λ₁ − H₂₂)⁻¹B* ⪯ BB*/(λ₁ − d) ⪯ diag(Δ)/(λ₀ − d) ⪯ λ₁ − H₁₁. ∎
Here d is Gershgorin on the Hermitian part of the tail block (row sums of the same entry bounds, weights flat beyond
J+1, the shift ȧ(J+1)); it is −21.4, −13.0, −11.1 for the three profiles at J = 80 and falls with j (checked to j = 800,
and K s_j/(2√(j+1)) < 2 beyond). Δ_i = Σ_t |H_it| ‖H_·t‖₁ from the rows J_M+1 to J_M+80 one by one and the rest by
closed
forms (h hᵀ ⪯ ‖h‖₁ diag|h|).

## 5. The second-order head term

d = y − y_J solves d′ = A d + A_th y_J, so P_h d(π) = ∫ P_hΦ(π, r) P_t A_th(r) Φ_J(r, 0) dr and ‖P_h d(π)‖ ≤ ∫ F₂F₁
dr with
F₂(r) = e^{a₂(r)(J+1) + I₂(r→π)} (Lemma 2 on [r, π], profile −B → 0) and F₁(r) = Σ_{j′≤J} n_{j′} e^{−a₁(r) j′ +
I₁^J(0→r)}
(the head-only system, profile 0 → a_f; n_{j′} the norm of layer j′'s coupling into the rows beyond J). One profile
cannot make the excursion and its return both small, so there are two.

## 6. Harmonics

ε_Δ(N) = ∫ e^{I₀^J(r→π) + I₀^J(0→r)} n_Δ dr, n_Δ the norm of the matrix of entries beyond |ν| = N, each bounded by
the least over σ ∈ {0.05, …, 0.4} of e^{−σ(N+1)} times the entry made with the fields weighted by e^{σ|μ|}.

## 7. Numbers

Solution 2, `centre_36_m131.json`: a_f = 0.3, B = 0.4, J_M = 128, 1200 cells, κ = 1e-4, Q = 0.70; I₁ = 11.2, I₂ = 14.1.
The left side of (★); the margin is 2.3e-11 (§2):

| J | ε_th = ε_tt | ε_ht | ε_hh² | (★) N = ∞ | N = 101 | N = 121 |
|---|---|---|---|---|---|---|
| 80 | 2.1e-6 | 1.1e-8 | 4.0e-5 | 4.0e-5 | 4.0e-5 | 4.0e-5 |
| 88 | 1.9e-7 | 4.4e-10 | 3.4e-6 | 3.4e-6 | 3.4e-6 | 3.4e-6 |
| 96 | 1.8e-8 | 1.8e-11 | 3.0e-7 | 3.0e-7 | 3.0e-7 | 3.0e-7 |
| 104 | 1.6e-9 | 7.4e-13 | 2.7e-8 | 2.7e-8 | 2.7e-8 | 2.7e-8 |
| 112 | 1.5e-10 | 3.0e-14 | 2.4e-9 | 2.4e-9 | **2.8e-9** | 2.4e-9 |
| 120 | 1.4e-11 | 1.2e-15 | 2.1e-10 | 2.1e-10 | 6.5e-10 | 2.1e-10 |

ε_Δ(N) at J = 80 (the same to 3 digits to J = 112): N = 61: 8.3e-4; 71: 2.3e-5; 81: 6.1e-7; 91: 1.6e-8; 101: 3.9e-10;
121: 1.8e-13. At the task's point, J = 80, N = 61, the left side is 4.0e-5 + 8.3e-4 = **8.7e-4**.

*Which term.* ε_hh² is 17 times ε_th at every J. The slope of the weights is the limit: the fields fall by 0.686 per
power, so a_f < ln(1/0.686) = 0.377; a_f = 0.3 was the largest run (0.35 was not). The measured |M_th| falls 23 times
per
8 powers, a slope of 0.39, so the bound loses the difference over J. The harmonics need N ≥ 101 (1.5 decades per 10).

*Against the measured blocks* (`measured`, exit 0; the J = 80 system of `mode_second.py blocks`, this centre; values
below 5.4e-7 are unresolved by that program's own bound):

| J₀ | measured \|M_ht\| | bound | ratio | measured \|M_th\| | bound | ratio |
|---|---|---|---|---|---|---|
| 40 | 3.2e-4 | 9.7e-2 | 3e2 | 8.2e-5 | 0.32 | 4e3 |
| 48 | 7.0e-7 | 3.9e-3 | 6e3 | 3.6e-6 | 3.0e-2 | 8e3 |
| 56 | 9.8e-10 | 1.6e-4 | 2e5 | 1.6e-7 | 2.8e-3 | 2e4 |
| 64 | 9.7e-13 | 6.5e-6 | 7e6 | 6.6e-9 | 2.5e-4 | 4e4 |

*Sensitivity at J = 112, N = 101* (2.8e-9): Q = 0.72 unchanged to 3 digits; κ = 1e-6: 1.9e-9; κ = 1e-3: 6.1e-7; κ =
1e-2: no
bound (weighted slack norm 1.2, the Schur step fails). So H2 matters: relative 1e-4 at every power to 128.

*Solution 3* (`s3.json`): the tail is less damped (d = −11.5 against −21.4 for profile 0).
a_f = 0.25: the Schur step fails at J = 104 and 120;
a_f = 0.15, B = 0.2, J = 120: ε_th 1.1e-3, ε_ht 6.9e-3, ε_hh² 1.9, ε_Δ(101) 4.2e-6. Nothing passes.

## 8. Controls

| command | result | exit |
|---|---|---|
| `selftest` | planted 1 (symmetric A): e^I = 4.266246e3 = \|exp(πA)\|; planted 2 (chain): 280 ≤ 6.3e3, 2.0 ≤ 3.1e3; planted 3 (Schur): 3.76 ≤ 14.6 | 0 |
| `selftest --mutate=halve` | log norms halved: e^(I/2) is below \|exp(πA)\| | 1 |
| `selftest --mutate=noschur` | the bound is λ₀ = 1.00 against 3.76 | 1 |
| `CENTER check` | Σ_ν \|entry\| ≤ bound, J = 40, \|ν\| ≤ 70: ratios 0.52 (h←h), 1.000 (h←k, k←h) | 0 |
| `CENTER check --mutate=nosuper` | entry k_j ← h_(j+1) left out: 40 entries above the bound | 1 |
| `CENTER check --mutate=halve` | the h←k entries halved | 1 |

## 9. Text changes for the second note (not made)

1. §7 item 1: replace "the largest gap" by a pointer here: bounded, *conditional* on H1 to H4, but not below the margin.
2. §5, end: the 1.7e-8 for harmonics beyond 70 is replaced by ε_Δ(N) (solution 2: 3.9e-10 at N = 101).
3. §9 table, "tail beyond the box": "not bounded" becomes "bounded by sums of moduli and a weighted log norm;
   conditional".
4. §7 item 1's blocks (2.4e-8 … 7.6e-19) are the first centre's. For the second: |M_ht| = 3.2e-4, 7.0e-7, 9.8e-10,
   9.7e-13 and
   |M_th| = 8.2e-5, 3.6e-6, 1.6e-7, 6.6e-9 at J₀ = 40, 48, 56, 64, unresolved below 5.4e-7.

## 10. Commands (from the root; CENTER is `centre_36_m131.json`, OMP_NUM_THREADS=1)

    python3 solver/inner_conv/mode_tail.py selftest; python3 solver/inner_conv/mode_tail.py CENTER check
    python3 solver/inner_conv/mode_tail.py CENTER bound --Js=80,88 --Ns=inf,61,71,81,91,101,121 --nth=1200 --JM=128 --af=0.3 --B=0.4 --out=RUN.csv
