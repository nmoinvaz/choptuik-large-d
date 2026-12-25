# A_all_modes_tail: the part of the mode determinant beyond the kept powers and harmonics (#361, P13)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Code: `solver/inner_conv/mode_tail.py`; bounds in
`solver/inner_conv/data/mode_tail.csv`. It adds to [A_all_modes_second.md](A_all_modes_second.md) §7 item 1 and the end of §5.

**Verdict.** *Conditional*, and not yet enough at the blocks the count was made with. The part of the monodromy beyond
power J and harmonic N is bounded, for every theta, by sums of moduli of the centre's fields and by the eigenvalues of the
weighted Hermitian part of the head's matrices (§3 to §6). The bound that the count needs is (★) of §2, a margin of
about 2e-8. For solution 2 (ρ = 1/36) at J = 80, N = 61 the left side of (★) is **8.7e-4**, 4e4 above the margin: 4.0e-5
from the powers beyond J and 8.3e-4 from the harmonics beyond N. It first passes at **J = 112, N = 101** (2.8e-9; J = 104
gives 2.7e-8, just above). So the count 3 of solution 2 and the count 5 of its eigenvalues are *not* shown for J = 80, and
would be, conditional on H1 to H4 below and on the head's arithmetic, for a head of 113 powers and 101 harmonics.
Solution 3: SOL3.

## 1. Setting and hypotheses

System of §3 of the second note: y′ = A(θ) y, A = (−D + C(θ))/ω on ℓ² over (type h or k, power j), k scaled by
s_j = (2(j+1)/ρ)^½, D = diag(2j+1, 2j+2), period π, monodromy M = Φ(π, 0). Layer j is the pair (h_j, k_j). The head is the
layers j ≤ J, kept with the theta harmonics |ν| ≤ N; M_J is its monodromy, put in ℓ² with zeros beyond. E = M − M_J. Write
E_hh, E_ht, E_th, E_tt for its blocks (head or tail, row then column).

- **H1.** The entries of C are the ones written from the equations (checked against `lam_nu`, §7), the evolution family
  exists on ℓ², and M is compact with the multiplicities of the second note's §7 item 5.
- **H2 (data).** True Y = stored Y + δ with |δ_j|₁ ≤ κ |Y_j|₁ for every power, κ = 1e-4. The stored Y is the float64
  rounding of the double-double centre. The ρ-norm radius of A_all.md §6 (2e-15) is far inside this for low j; for high
  j nothing certifies it for solutions 2 and 3.
- **H3 (decay).** Beyond power 128 every field's sum of moduli per power falls by at least Q per power, and Y beyond 130
  as well. The measured ratios of Y from 60 to 130 are 0.685 (ρ = 1/36) and 0.743 (ρ = 1/45); Q = 0.70 and 0.75.
- **H4 (arithmetic).** Sums of nonnegative terms in float64 carry 1 + 1e-12 per step; eigenvalues of the weighted
  matrices (numpy `eigvalsh`) are good to 1e-9 per unit theta.

*Status words:* the lemmas are *proved* by hand; the numbers are *conditional* on H1 to H4. Nothing is sampled in theta:
cells of width π/1200 carry an allowance (§4). It stays *conditional* even if the head's arithmetic is granted.

## 2. The inequality the winding number needs

**Lemma 1.** Let M₀ be compact, E compact, M = M₀ + E, the circle |ν| = r free of the spectrum of M₀ and of every
M₀ + sE, s ∈ [0, 1]. Then M and M₀ have the same number of eigenvalues, with multiplicity, in |ν| > r (Riesz projectors
are continuous in s; Gohberg and Sigal). *Proof.* ∎ In the second note the quotient by the three exact modes puts
this in the form: Mq has contraction a₀ in the weighted norm |C ·|, with |C||C⁻¹| = κ_C, and a change of Mq by δ keeps it
below 1 for δ ≤ δ_allowed (§6 table: 1.1e-7 for solution 1). The head's own numerics use δ_old of that.

**(★)** Put on H = head ⊕ tail the norm |(u, v)| = |Cu| + τ‖v‖. The matrix of the block norms of the perturbed
quotient is [[a₀ + κ_C ε_hh, ‖C‖ε_ht/τ], [τ‖C⁻¹‖ε_th, ε_tt]], and its spectral radius is below 1 iff
(1 − a₀ − κ_C ε_hh)(1 − ε_tt) > κ_C ε_ht ε_th. With a₀ + κ_C δ_old < 1 − κ_C δ_budget this holds if

```math
\varepsilon_{hh} + \frac{\varepsilon_{ht}\,\varepsilon_{th}}{1-\varepsilon_{tt}} \;\le\; \delta_{\rm budget} := \delta_{\rm allowed} - \delta_{\rm old}.
```

All ε are operator norms of blocks of E in the scaled ℓ² (times the line's scale 1.08, and the projector's norm, both
near 1). A spectral radius below 1 of a nonnegative norm matrix gives a norm in which the quotient contracts. The cut in
ν is part of ε_hh. The head's own δ_old has an allowance 1.7e-8 for it (second note §5); with ε_Δ below it is replaced.
δ_budget is not computed for solution 2 here: the note's §6 table needs the 80-bit run at J = 80. I use the task's 2e-8.

## 3. The tool: a weighted log norm

**Lemma 2.** Let φ(j) = min(j, J+1), a(θ) linear, W = diag e^{a(θ)φ(j)}, z = Wy and
μ(θ) = λ_max(Herm(W A W⁻¹) + ȧ Φ), Φ = diag φ(j). Then ‖z(θ₂)‖ ≤ exp(∫μ) ‖z(θ₁)‖. *Proof.* z′ = (WAW⁻¹ + ȧΦ) z and
(‖z‖²)′ = 2 Re⟨z, z′⟩ ≤ 2μ‖z‖². ∎

With I(a₀→a₁) = ∫₀^π μ and the profile a from a₀ to a₁:

- a₀ = 0, a₁ = a_f > 0: the rows j > J have weight e^{a_f(J+1)} at π, so **‖P_{>J} M‖ ≤ e^{−a_f(J+1) + I₁}**. This is ε_th, and
  bounds ε_tt as well.
- a₀ = −B < 0, a₁ = 0: the tail inputs have weight ≤ e^{−B(J+1)}, the head outputs weight 1: **ε_ht ≤ e^{−B(J+1) + I₂}**.
- a = 0: **I₀** bounds the growth, e^{I₀} = 6e3 against |M| = 4.4e3 measured (the bound is tight to 1.4).

## 4. Bounding μ(θ) for the whole infinite system

*The exact block*, layers j ≤ J_M = 128: the matrices Λ_ν (|ν| ≤ 90, `lam_nu`, scaled) are weighted and symmetrized at
each of 1200 cells' centres, and the largest eigenvalue taken. Between centres μ moves by at most h/2 (‖H′(θ_k)‖ + h/2 L₂),
H′ the exact derivative at the centre and L₂ = Σ ν²‖|Λ_ν|∘W_ext‖ + the weight terms (a bound of ‖H″‖). Added: the
entries beyond |ν| = 90, the slack of H2 (norms of nonnegative matrices of entry bounds, weighted at the extreme
weights), 1e-9.

*The entry bounds* are sums of moduli over θ-harmonics: for a field f put f̂_j = Σ_μ |f[j, μ]|; then sup_θ |f_j(θ)| ≤ f̂_j and
every entry of C is a sum of products of f̂ (`entries`). For c, W, Z, G the f̂ are the actual per-power sums of the
float64 fields (cancellations kept), plus 1e-10 of the cancellation-free majorant (rounding) and its Chernoff overflow
beyond |μ| = 215, plus the slack. Cancellation-free majorants alone lose a factor 30 to 360 per power (c₂₀: 5e-5 against
1.6e-3), a growth e^55 against e^8.4: that route is closed.

*The tail* j > J_M (**Lemma 3**). Let H = [[H₁₁, B], [B*, H₂₂]] be Hermitian, λ₀ = λ_max(H₁₁), λ_max(H₂₂) ≤ d < λ₀ and
BB* ⪯ diag(Δ). Then λ_max(H) ≤ λ₁ := λ_max(H₁₁ + diag(Δ)/(λ₀ − d)). *Proof.* For λ > d, λ_max(H) ≤ λ iff
λ − H₁₁ − B(λ − H₂₂)⁻¹B* ⪰ 0. At λ₁ ≥ λ₀: B(λ₁ − H₂₂)⁻¹B* ⪯ BB*/(λ₁ − d) ⪯ diag(Δ)/(λ₀ − d) ⪯ λ₁ − H₁₁. ∎
Here d is Gershgorin on the Hermitian part of the tail block (row sums of moduli of the same entry bounds, with weights
flat beyond J+1, and the ȧ(J+1) shift), for all j > J_M; it is −21 (profile 0), −13 and −11 (the two others, J = 80).
Δ_i = Σ_t |H_it| ‖H_·t‖₁ from the rows J_M+1 to J_M+80 one by one and the rest by closed forms (hhᵀ ⪯ ‖h‖₁ diag|h|). The Schur
correction changes λ_max by 2e-7 at J_M = 128. The search for `d` is monotone beyond the kept range (checked).

## 5. The coupling and the second-order head term

**ε_hh² (head from tail from head).** d = y − y_J solves d′ = A d + A_th y_J, so P_h d(π) = ∫ P_hΦ(π, r) P_t A_th(r) Φ_J(r, 0) dr and
‖P_h d(π)‖ ≤ ∫ F₂(r) F₁(r) dr with F₂(r) = e^{a₂(r)(J+1) + I₂(r→π)} (Lemma 2 on [r, π], profile −B → 0) and
F₁(r) = Σ_{j′≤J} n_{j′} e^{−a₁(r) j′ + I₁^J(0→r)} (the head-only system, profile 0 → a_f; n_{j′} the norm of layer j′'s
coupling into the rows beyond J). Both factors are needed: one profile cannot make the excursion and its return small.

## 6. Harmonics

ε_Δ(N) bounds P_h(M_J^{all ν} − M_{J,N}) = ∫ e^{I₀^J(r→π) + I₀^J(0→r)} n_Δ dr, n_Δ the norm of the matrix of the entries beyond |ν| = N,
each bounded by min over σ of e^{−σ(N+1)} times the entry computed with the fields weighted by e^{σ|μ|} (σ = 0.05 … 0.4).

## 7. Numbers

TABLE

## 8. Controls

CONTROLS

## 9. Text changes for the second note (not made)

CHANGES

## 10. Commands (from the root; CENTER is `centre_36_m131.json` of the second solution)

    python3 solver/inner_conv/mode_tail.py selftest
    python3 solver/inner_conv/mode_tail.py CENTER check
    python3 solver/inner_conv/mode_tail.py CENTER bound --Js=80,88 --Ns=inf,61,71,81,91,101,121 --nth=1200 --JM=128 --af=0.3 --B=0.4 --out=RUN.csv
    python3 solver/inner_conv/mode_tail.py merge solver/inner_conv/data/mode_tail.csv RUN.csv...
