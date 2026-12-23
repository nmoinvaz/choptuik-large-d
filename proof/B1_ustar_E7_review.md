# B1_ustar_E7_review: a second reader of chain E7, Theorem B(1) from n = e^{62.5} (#366)

Reviewer: a Claude agent (Sonnet 5.5) for t5, not the author of E7; not checked by a mathematician. Status words as in
[AGENTS.md](../AGENTS.md). Code `solver/proof/b1_ustar_E7_check.py` (imports nothing from `b1_ustar_E4_levers.py` or
`b5_bounds_tight.py`); raw files `I366-E7-sprite/`. python-flint 0.9.0. E7 = E4's u\* = 0.01359556, r_p = 0.139, r₁ = 0.00888,
L₀ = 62.5, pad 10⁻⁸, with (a) R_Φ, R_C per panel and (b) lemma S's tight ball ([B1_ustar_E4_review.md](B1_ustar_E4_review.md) §4).

## 0. Verdict

**e^{62.5} may be quoted as it stands**, with (a) and (b): "for every n ≥ e^{62.5} exactly one p_n in X satisfies the outer selection
condition, and |p_n − p\*| ≤ e^{41.112}/n" is *certified* on chain C's terms (python-flint balls, Braaksma assumed; *conditional* on
Claim 1, Lemma C, the split of G5 and J1's inputs, as for E4). The chain's own checks have two holes (§5.1, §5.2); the first is
harmless in size, the second is closed by my `cellsR`. Three conditions on the repository, none on the numbers: (1) the one-line
change of `b5_bounds._lemma_S` is only in the raw folder; (2) `chain_E7.sh` regenerates `b5_path_review_lemmaS_rp0.139.json` only if it
is absent, and the repository's copy is E4's ball (still valid, other numbers); (3) `cellsR` belongs in the chain. Thin links: B7's
degree test 62.395 against L₀ = 62.5 (0.105); the tight ball's margin 0.56 %; r_tot 0.862; lemma S's edge as at E4.

## 1. Is (a) allowed? Yes

R_Φ, R_C enter E7 in: F′'s forcing Γ_Φ = R_Φ + Σℓ·XBALL, Γ_C = R_C + … (per panel, constant over the panel, times ∫\|K\|: a bound at
the panel's points); B5(1) at Z′ = 0.0020936 and Z = 0.0089 and J1's `b5_real` (sector or real-segment sups inside the contraction,
not touched by (a)); not in (M) (its own 384 cells) nor in B8. T_F, Σℓ, vt_lip stay global. F′ differentiates nothing in z. Its discs
(`disc_sup`, 4h in s) belong to the kernel K, which has no R_Φ; the parameter boxes of the flows, 1.2×10⁻⁹ and (1.01×10⁻⁶, 10⁻⁶), lie in
the cells' (2×10⁻⁶, 10⁻⁶). So (a) needs only that the cells cover the path. **Covering test** (`cover`, ball arithmetic): my 120 boxes
from Claim 1's description equal the stored ones to 1.7×10⁻¹⁵ and all lie in D (ρ_max/(R₊ sin) ≥ 1.00288). The 298 panels
(`panels`: `panel_chain` as `cmd_flow` calls it; the K_f and box lists are equal), each path cut into 12 pieces, lie in a cell box, margin
4.1×10⁻⁴ of the width 2×10⁻³. The rule "largest R over the cells whose polar box meets the panel's enclosure" is at least the least
constant any covering allows on 298 of 298 panels, at most 1.043 times it. (The panel's rectangle itself, angle spread 0.005 rad, is not
inside the union; only the path's points need a cell.) Assigned R_Φ: 38.8 at the start, 49.5 at ρ = 0.0088, 53.6 at 0.0118, 64.1 at
0.0127, 78.68 at u\* (`cover_Kf.json`, 298 rows).

## 2. Is (b) allowed? Yes

T is a Volterra operator on D in the weighted sup norm; on B_ρ, ‖T(0)‖ ≤ F and Lip ≤ lip(ρ) < 1 give T(B_ρ) ⊂ B_ρ if F + lip(ρ)ρ < ρ.
ρ enters only through lip (derivative majorants over Y_N + ball) and, as an enclosure, the tube |η_j| ≤ ρ/w_j r^{k_j} (`cell_inner`,
`tube_radii`, `flat_estimate`). F, the weights, a_eff = √2/4 − kR₊/2 and the edge r_p do not depend on it. The loop in `_lemma_S` recomputes
lip at each ρ inside `LS.patched`, and ends on the pair it tests; ρ_new = 1.05F/(1 − lip(ρ_old)) with lip(ρ_new) ≤ lip(ρ_old) passes
for any lip < 1. **Same fixed point:** A_certify 11.3 shows y⁺ − Y_N = O(\|z\|⁵³) lies in B_ρ on D(U₀′) for large U₀′, where the
contraction holds, so it is the fixed point there and, by the Volterra form, on D; ρ is "the ball contains it", true for every ρ that
passes. The flat estimate's segment between η⁺ and σ(η⁺) lies in B_ρ. Every later use is a use of the enclosure.
**My numbers** (`lemmaS`: sympy derivatives, own majorant polynomials and Perron weights; r_p = 0.139, box (2×10⁻⁶, 10⁻⁶)):

| | F | lip | ρ | F + lip ρ |
|---|---|---|---|---|
| E4's ball 4F/(1 − lip₀) | 5.022×10¹⁶ | 0.92896 | 2.826×10¹⁸ | 2.675×10¹⁸ < ρ |
| tight 1.05F/(1 − lip(ρ)), 3 steps | same | 0.92893 | 7.419×10¹⁷ | 7.394×10¹⁷ < ρ |
| E7's stored tube as the ball 1 of its weights | 0.0642 | 0.9302 | 1 | 0.9944 < 1 |
| E4's stored tube (the repository's file) | 0.0168 | 0.9302 | 1 | 0.9470 < 1 |

Theirs: lip 0.93263 (mine is lower, I keep majorant terms apart), same F to 3 digits. lip moves by 4×10⁻⁵ over ρ = 0 … 2.8×10¹⁸: the ball
sets the tube, not the contraction. R_Φ of E4's worst cell (the last): 218.18 (E4's ball), 78.57 (stored tight), 76.03 (my tight tube),
31.93 (η = 0); at L₀ = 62.5: 218.34, 78.68, 76.14, 32.01. Lemma S at r_p = 0.14 (J1's `b5x`): lip 0.948, passes.

## 3. The numbers (`I366-E7-sprite/`)
| item | stored | mine |
|---|---|---|
| `chain_E7.sh` rerun, one core | 25 records | records bit-equal, `jump_*` differ in a path string; the regenerated lemma S file equals the stored |
| Σx_Φ, K_f / box (my assignment, F′ unchanged) | 29 472.464213 / 29 607.940280 | 29 472.464222 / 29 607.940290 |
| R_Φ, R_C, T_F of the 120 cells (own cells, `b5_bounds.run`) | `cells.json`, 38.82 to 78.68 | relative difference 2.2×10⁻⁹ |
| B7 degree test | 62.40 (grid 0.05) | 50.6037 + 0.6097 − 13.3937 + 0.2121 + 24.3629 = 62.3947 |

Σx_Φ = 29 381 of the task is E4 at L₀ = 63.7 with (a) + (b). `b7` takes x_Φ, ε_L, ‖V⁻¹‖, μ₊, ‖l̃‖₁, min\|J_D\| from the records (the last
two do not depend on ρ or L₀); I did not recompute ln C₇ (41.112) or Krawczyk (passes from about 62.4).

## 4. What else moved

(M) has no R_Φ; its η comes from `inner_rep`, and both programs close with either ball (G 24.81 / 30.45, ln(bound/ball) −22.20 / −18.62).
H2's pad 10⁻⁸ is a choice (state widening of the gap's cells), the proof needs need ≤ pad: 2.62×10⁻⁹. J1 (r_tot 0.8622 at 62.5, 0.6625 at 80)
uses R_Φ, R_C of the sectors in `b5_real`, `b5x` from the tight lemma S, not (a), consistently. B8 (H8) has no R_Φ or ρ; its fixed η bound
5.5×10⁻⁷ is above E4's tube (3.0×10⁻⁷ at 0.0085); δ_Φ 749.6 ≤ 1000, κ₁ = 0.5314 = ρ_max cos κ L₀. `j1_inputs` holds.

## 5. Trying to break it

1. **F′'s tube file is not tied to lemma S.** `b5_path_review.py` reads η from `b5_path_review_lemmaS_rp*.json`. A stale file passes all
   checks: η ÷ 1024 gives Σx_Φ 29 463.1 (3×10⁻⁴ lower), exit 0. Harmless in size; `lemmaS --eta=FILE` tests a stored tube.
2. **A cell table 30 % low passes F′:** every R_Φ but the largest ×0.7 gives Σx_Φ 21 195, exit 0. The review's ratio and `--audit`
   (tolerance 0.25) see only more than 25 %, which exceeds B7's margin to L₀ (0.105). `cellsR` gives 0.43 and exit 1 on that table.
3. **A wrong cell for one panel** (`flow --mutate=smallest`, panel 250): x_Φ 29 472.1, review's check passes; `--need=cover.json` catches it.
   A cell left out (`cover --mutate=leftout`, cell 60): margin −1, exit 1 (the rule alone does not see it: a neighbour is met).
4. A ρ that passes while another tube is used: cells' R_Φ (`inner_rep`, reproduced from the file), F′ (file) and (M) (`inner_rep`) all
   use enclosures of the same η⁺, and my code tests the stored tube.

Controls, exit 1 each: `lemmaS --mutate=half`, `--mutate=series`; `cover --mutate=leftout`, `--mutate=swap`; `flow --mutate=smallest --need`;
`cellsR` on the ×0.7 table; `b7 --mutate=xphi`. Unmutated all exit 0.

## 6. Found, not fixed; not done

1. `chain_E7.sh` does not say that the lemma S file must be absent. 2. The F′ record prints the global Γ_Φ 78.683, not the panels'.
3. B1_ustar.md still quotes 218. Not done: Claim 1, Lemma C, Theorem A beyond reading; ln C₇ and Krawczyk at E7; lemma S's
equations and `SeriesArb` are shared with the code under test; E7 at L₀ = 62.45.
