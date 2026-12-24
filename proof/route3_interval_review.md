# Second reader of route 3 on an interval of ω (#361)

Notes: [P6_route3.md](../notes/P6_route3.md) 10.16 to 10.20, [route3_const_review.md](route3_const_review.md).
Program: `solver/proof/route3_interval_check.py`. Started 2026-12-24 00:45 UTC.

## Verdict

(pending: steps 3 to 5 not done)

## 1. By hand, written before reading `route3_interval.md` or `route3_super_interval.py`

Setting: ω ∈ [ω_lo, ω_hi] = ω₀(1 ± r), the template T fixed numbers (C, κ₀, q, μ-free), c = 1.81, c' = ω²/4,
r_l = |a¹_l| with r_l² = ((l+½)²+c')((l+1)²+c')/(l+1)², |a^ν_l|² = ((l+½)²+ν²c')((l+1)²+ν²c')/(l+1)². Numbers at ω₀:
c' = 3.652181, κ₀ = 0.9c' = 3.286963, κ₀ − c² = 0.010863.

| hypothesis | where ω enters | monotone in ω? | bad end |
|---|---|---|---|
| margin: \|a^ν_l\|T(l) − T(l+1) ≥ T(l)[ν²(c' − κ₀) + (l+½)²]/(l+1) | \|a^ν_l\| ≥ (ν²c' + (l+½)²)/(l+1) | rises | ω_lo (with κ₀ a number) |
| D' = ũκ₀^l/l!·[(c' − κ₀) + (l+½)²/ν²]/(l+1) | c' − κ₀ | rises | ω_lo; μ_eff = κ₀/c'(ω_lo) |
| numerator of Lemma Z (β: c_j, slot 2l+1+νω, r_l, X_m of the exact table, t_l) | all increase | rises | ω_hi |
| B0 ∝ (exact products)/C | x_{m,0} ∝ ω^{−m} (falls); C fixed | rises as ω falls | ω_lo |
| B2 ∝ C | C fixed | none | none (room 10⁻²²) |
| γ = 2/(νω+1) in e^γ, K = κ₀e^γ | falls with ω | falls | ω_lo for γ, ω_hi for the factor νω+1 of the slot |
| r_l ≤ l+1 (l ≥ 8), r_l increasing (12 + ¾c' − c'² ≥ 0) | c' | worse as c' rises | ω_hi (slack at r = 7.8×10⁻⁴: r₈ = 8.907 ≤ 9; 12+¾c'−c'² = 1.36) |
| r_l ≥ l + ½ | none | none | none |
| (l+1)r_l ≤ κ₀ν² on l < L0(ν), from (l+1)² ≤ (cν+1)² | κ₀ only (r_l ≤ l+1 is ω-free once true) | rises with κ₀ | the smaller κ₀ is the bad end: ω_lo if κ₀ = μω²/4 |
| c² < κ₀ (cut-group theorem) | κ₀ | rises | lower κ₀ |
| C = x₉₉q^{−N₀/2}, tables m ≤ 99, kernels, envelopes | ω through every recursion | x_{99,0} ∝ ω^{−99} (program), not proved monotone | ω_lo for C; needs a ball |
| gate G: U_mt_{L0} ≤ 10^{−G}T_m(L0) | U_m (Crude, ∝ ω^≈2m) up, t_{L0} up (weakly), T fixed | G falls with ω | ω_hi |
| level f(ν) = T_ν(L0)/(t_{L0}U_ν) rises with ν | same, plus (l+1)r_l ≤ κ₀ν² | falls with ω | ω_hi |
| r_max = r_t e^{0.736} vs q^{1/2} | a reading at ω₀ | unknown | not an interval statement |

**κ₀: which end.** Two bounds on a fixed number κ₀. From below, c² < κ₀ (and with it the kernel inequality and the gate,
since T ∝ κ₀^l) wants κ₀ large. From above, the margin wants κ₀ < c'(ω_lo). With κ₀ = μω_lo²/4 the first fails at r =
1.66×10⁻³ (κ₀ − c² = −4.1×10⁻⁵; at 7.8×10⁻⁴ it is 0.00574). With κ₀ = μω_hi²/4 it holds with room:

| r | κ₀(hi) − c² | κ₀(lo) − c² | μ_eff = κ₀(hi)/c'(ω_lo) | (c'(ω_lo) − κ₀(hi)) / (0.1c'(ω₀)) |
|---|---|---|---|---|
| 3×10⁻⁵ | 0.011060 | 0.010665 | 0.900108 | 0.99886 |
| 7.8×10⁻⁴ | 0.015992 | 0.005737 | 0.902812 | 0.97036 |

So **yes**: a template with κ₀ = μω_hi²/4 is allowed at ω_lo. It costs 0.1% (3×10⁻⁵) or 3.0% (7.8×10⁻⁴) of the margin
(1−μ)c' at small l, where D' is dominated by (1−μ)c'; at l ≈ 1.8ν the term (l+½)²/ν² = 3.3 dominates and the cost is
under 0.2%. **The constant 0.0112 of 10.19.1 is above κ₀(hi) − c² = 0.01106 for r = 3×10⁻⁵** and above κ₀ − c² = 0.01086
at ω₀: it is a slip, not a property of the interval (step 5).

**C (corrected after step 2).** I wrote that C ∝ X₉₉(0) rises with ω (taking the ω^{2m} growth of Crude's X_m, which is in the
unit t_l, for the growth of x_{m,0}). **Wrong.** X₉₉(0) *falls* like ω^{−99}: 2.1320, 1.9681, 1.8169×10⁻¹⁰⁰ at ω₀(1 − r),
ω₀, ω₀(1 + r), r = 7.8×10⁻⁴. A fixed C is therefore the **lower** end's (the program takes the maximum over three points).
B0 needs C large, B2 small; B2 has room 10⁻²². So the template is (C at ω_lo, κ₀ at ω_hi).

**Gate.** With T fixed the gate is thinnest at ω_hi (U_m and t_L0 rise with ω). It also rises with C, so the template
(C_lo, κ₀(hi)) has more gate at ω_hi than one built at ω_hi.
