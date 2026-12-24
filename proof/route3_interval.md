# Route 3 on an interval of ω: Lemma Z, the cut tail and the level gate (#361)

Notes: [P6_route3.md](../notes/P6_route3.md) 10.16 to 10.20; [route3_const_review.md](route3_const_review.md). Program
`solver/proof/route3_super_interval.py` (imports `route3_super`, `route3_rest`, `route3_cut_group`,
`route3_const_interval`, edits none), data `solver/proof/data/route3_interval.csv`. 2026-12-23. ω = ω₀(1 + s), ω₀ =
2π/1.64389375. Second reader: [route3_interval_review.md](route3_interval_review.md) (no step fails; its corrections are
below).

## Verdict

- **Closes for r₁ = 3×10⁻⁵ and r₂ = 7.8×10⁻⁴, one piece each** (*certified*, arb balls; r₂ also as two halves;
  *conditional* on the model of 10.10.4 at each ω, on L1 to L5 of 10.17.2 and on the review's Lemma U closing; none of
  the three is checked here). For every ω in a piece X_ν ≤ T_ν for every odd ν ≥ 101 and |f_ν| ≤ ½T_ν(0), rate q^{1/2} =
  0.187. Steps (a) to (f) and H1's template level (10.19.3) all close. At r = 0 every step returns the stored numbers to
  all printed digits (0.47483, 9.65026, 0.5647 to 0.2319, 0.2906, ξ 0.99835, x₉₉).
- **Worst ratio on the interval against ω₀.** Direct range 0.47487 (r₁), 0.47596 (r₂) against 0.47483. Lemma Z's B/D′ at
  ν = 553 0.5655, 0.5878 against 0.5647. Kernel bound for ν ≥ 1437 0.2907, 0.2932 against 0.2906. Gate 9.65040, 9.6537
  against 9.65026 (the runs ask for 9.65; the proof needs 0.0324, review §4). Envelope ratio 0.925, 0.933 against 0.925.
  Every ratio moves by under 4.1%.
- **One change to the note's setup, forced by the 9.65 asked of the gate.** The template of a piece is a set of numbers,
  with κ₀ = μω_hi²/4 at the piece's upper end and the margin taken at ω_lo (§2). With κ₀ at the lower end, as at r = 0,
  G(101) has 2.6×10⁻⁴ decades of room and falls 114 per unit of ln ω: it fails beyond |s| = 5×10⁻⁶, so even r₁ fails. As
  one piece the gate fails by r = 1.5×10⁻³ (9.489).
- **Not claimed.** r_max = r_t e^{0.736} is a reading at ω₀ (r_t = 0.09253): the rate 0.187 is proved for each ω of the
  interval, not 0.187 < r_max(ω). The second evaluations and float cross-checks were not rerun on balls (§5).

## 1. Room, and how fast each quantity moves (Part 1)

Finite differences of point runs at s = ±10⁻³ and 3×10⁻⁴ with the template following ω (κ₀ = μω²/4, C from x₉₉(ω)):
`--fd_table`, **a reading, not a bound**. The last two columns are slopes of the single-piece runs (template fixed per
piece) and the half-width they allow if the log of the ratio stays linear in r (an extrapolation).

| quantity | at ω₀ | room (nats) | d ln/d ln ω | piece slope per unit r | half-width allowed |
|---|---|---|---|---|---|
| x₉₉ = X₉₉(0) (T's level C) | 1.96806×10⁻¹⁰⁰ | | −102.5 | ball width 2r | |
| Crude's sup at ν = 101, 351 | | | +144, +501 | | |
| gate G(101), log₁₀ (bar 9.65) | 9.65026 | 6.0×10⁻⁴ | +114 | +10 at r₂, −250 at 1.5×10⁻³ | 5×10⁻⁶ (κ₀ lower), 10⁻³ (upper) |
| direct range, worst X/T (ν = 137) | 0.47483 | 0.745 | +0.93 | +3.0 | 0.24 |
| Lemma Z, B/D′ at ν = 553 (l = 1102) | 0.5647 | 0.571 | | +52 | 0.011 |
| kernel bound, ν ≥ 1437 | 0.2906 | 1.24 | | +11 | 0.1 |
| envelope, worst table/envelope (H) | 0.925 | 0.078 | | +11 | 0.007 |
| ξ = c/√κ₀ (c² < κ₀); Lemma U's closing | 0.99835; x_h 0.2477 | 0.33% | | | 1.66×10⁻³ (κ₀ lower), none (upper); 0.02074 |

Forecast, written before the piece runs: one piece per target (the gate fixed by κ₀), about 0.8 h each on a shared core
(a 1 min, b 9, c 26, e 22, f and h under 1), so 1.7 h for r₁ and r₂. It was wrong about x₉₉ (+5ν expected, −1.04ν found)
and the sign of the gate's drift; the piece runs found three ball-only defects the point runs could not (§2).

## 2. How omega is passed in, and the steps (Part 2)

`use(wb)` replaces `route3_rest.Consts`, `route3_super.FM`, `Par`, `load_table` and `tk_envelope`/`tk_gate_kernels` from
outside (subclasses, and two copies written here); `tk_facts` and `level_closed` write ω inline and are redone
(`literal_omega`, `step_h`). Nothing in the four files changed. **Template**: T_m(l) = Cq^{(m−99)/2}(99/m)²ũκ₀^l
m^{2l}/l! with κ₀ a point, C from the upper end of the exact table's X₉₉(0) on the piece, μ_eff = 4κ₀/ω_lo² in D′. A
bound X(ω) ≤ T for ω in a piece is then a ball comparison (upper end of X over T), every operation being monotone in the
lower orders (Lemma M) or an enclosure. Three ball-only defects, fixed in this file: `tk_envelope` asserts a quotient of
two wide balls against Crude's value (it now takes Crude's number, the level the table was built with);
`tk_gate_kernels` takes the midpoint of such a quotient (6.9×10⁻² at r = 3×10⁻⁴ with midpoints equal to 12 digits;
midpoints and radii are compared); `check_facts` compares r_j, not t_{j+1}/t_j.

| step | r = 0 (stored) | r₁ = 3×10⁻⁵ | r₂ = 7.8×10⁻⁴ | r₂ as two halves, Q2b = [0, r₂], Q2c = [−r₂, 0] |
|---|---|---|---|---|
| (a) Lemma U's closing, K = 4.2, x_h (≤ 0.27018 used) | 0.2477 | 0.24774 | 0.24932 | 0.24932, 0.24932 |
| (a) Crude's table to 351, sup/ω₀ at ν = 101, 351 | 1, 1 | 1.017, 1.062 | 1.56, 38.6 | |
| (b) exact table, x₉₉ upper end (ω₀ stored 1.96806) | 1.968×10⁻¹⁰⁰ | 1.981×10⁻¹⁰⁰ | 2.343×10⁻¹⁰⁰ | 2.063, 2.235 |
| (c) direct range ν ≤ 551, worst X/T, ν = 137 | 0.47483 | 0.47487 | 0.47596 | 0.47557, 0.47596 |
| (d) gate G, min over odd m in [101, 6001] (≥ 9.65) | 9.65026 | 9.65040 | 9.6537 | 9.6713, 9.7567 |
| (e) Lemma Z, ν = 553 to 1435, max B/D′ | 0.5647 | 0.5655 | 0.5878 | 0.5750, 0.5771 |
| (e) kernels, ν ≥ 1437, 2598 ≤ l < 1.81ν | 0.2906 | 0.2907 | 0.2932 | 0.2914, 0.2925 |
| (f) Lemma E, facts, (F): ξ, (F)'s min margin (nats) | 0.99835, 45.402 | 0.99832, 45.402 | 0.99757, 45.401 | same, same |
| (h) H1 at the template level: κ₀ − c², q h(551) vs 17.64 | 0.01086, 47.81 | 0.01106, 47.81 | 0.01599, 47.81 | same, same |

Every step closes in every column. Crude's own majorant passes x_hK^ν/ν² (x_h = 0.27018, its base's maximum: 0.999964 at
r = 0) by 1.001 at r₁ and 1.02 at r₂: not a failure, since the interval's x_h is the review's and bounds the true sup.
The ball over-estimates Crude's level at ν = 101 by 1.4 at r₂ (true growth 1.12); the gate pays it. The gate at the bar
of 9.65 is the first step to fail as r grows, but the bar is a choice, not a need (below): the half [−r₂, 0] with κ₀ at
its own upper end (Q2a) gives 9.6328 and fails; the full piece passes by 3.7×10⁻³ decades because its κ₀ is higher; Q2c
is that half with the full piece's κ₀ (`--k0s`): 9.7567, all steps close. Largest single piece at the note's 9.65:
between 7.8×10⁻⁴ and 1.5×10⁻³ (P5 9.489; P6, 2×10⁻³: 9.254; P4, 3×10⁻³: 8.599, other steps close, Lemma Z 0.6645).
`--gate_room` finds (F) closing for every gate ≥ 0.038 decades, the upper bracket of its bisection. The review shows
that the cut-group proof uses G only as 10^(−G) per cut tail and closes for G ≥ 0.0324 (smallest 0.03232 at ν = 1415, k
= 14, T = 1): the gate does not limit r. The 0.0324 is *numerical evidence* (float64); arb closes (F) at 0.038, and the
hand regime y > ½, T ≥ 101 is not redone at a small G. Coverage: `--cover`, §4.

## 3. What it gives (Part 3)
| item | status for r₁ and r₂ |
|---|---|
| X_ν ≤ T_ν, every odd ν ≥ 101, every ω of the interval | *certified* (arb), one piece each, given the three rows below |
| \|f_ν\| ≤ ½T_ν(0) ≤ 0.51x₉₉q^{(ν−99)/2}(99/ν)², rate 0.187 | follows, same conditions |
| the model of 10.10.4 at each ω (first tuned order, no ψ term) | **remains**: not checked at ω ≠ ω₀ |
| L1 to L5 of 10.17.2 (exact orders at l ≥ 2910, Lemma U) | **remains**; Lemma U's closing is *certified* on the ball (review) |
| step (i) of 10.15.4 (★): a lower bound on \|f_ν\|, θ_ν → θ_∞ | **remains** open |
| the rate 0.187 against r_max = r_t e^{0.736} = 0.1932 | **not shown**: r_max is a reading at ω₀ (*numerical evidence*, 3.2% of room); no d r_max/dω |
| \|ω_M − ω_∞\| for M = 7, 9 (r 2.6×10⁻⁵, 5.7×10⁻⁷), M = 5 (7.72×10⁻⁴) | the interval covers all three (M = 5 needs only the half [−r₂, 0]) |

## 4. Controls, each exit 1
| control | command (from solver/proof) | exit |
|---|---|---|
| a piece dropped | `--cover data/route3_interval.csv 7.8e-4 r2split --mutate=iv_drop` (gap [0, r₂]; without it: covered, 0) | 1 |
| ω's ball replaced by its midpoint in the table and kernels, constants keep the ball | `--check_encl 1e-3 --mutate=iv_mid` (1448 misses of 29874; without it: 0 misses) | 1 |
| q raised to 0.4 (B0/D′ 3×10¹³ at ν = 553) | `--piece -3e-4 3e-4 W P3 --steps e --ngrid 1 --mutate=iv_q` | 1 |
| kernels × (1 + 10⁻⁶) | same with `--mutate=tk_kern` (midpoints differ by 7.6×10⁻⁷) | 1 |

## 5. Not done; what is wrong in the notes
- Not rerun on balls: `--second_eval`, `--planted_pair`, `route3_lemmaz_check.py`, `route3_lemmaz_rev.py`, the float64
  `direct` and `direct_cut` of the cut group, `tk_second`, `tk_oos`: cross-checks at ω₀ (10.19.3, 10.20.2); the arb
  steps are the proof.
- The review's constants and the note's (Crude, here) both hold on the ball (10⁻⁷ apart at r = 0). Not checked: the
  ω-dependence of the model.
- 10.19.1's hand step (`level_closed`) had 0.0112, above κ₀ − c² = 0.01086; the review corrected it to 0.0108. Step h
  uses its own inequality (positive and increasing at ν = 3003) and checks every odd ν to 3001 in arb.

Reproduce: the commands are in the script's docstring (50 min per piece, `nice -n 10`); the CSV is `--collect` of the
pieces' json.
