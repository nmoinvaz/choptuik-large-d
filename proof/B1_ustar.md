# B1_ustar: Theorem B(1) at one harmonic with a larger u* (#366)

Written by Claude (Anthropic, Sonnet 5.5) for t5, under Nathan Moinvaziri's direction; not checked by a mathematician.
Status words as in [AGENTS.md](../AGENTS.md). Code: `solver/proof/b1_ustar_table.py`, `b1_ustar_chain.sh` (new) and
`b5_path_review.py` (options added, defaults unchanged); records `b1_ustar_*.json`; raw files in `I366-ustar-sprite/`
(t5 copies them: no credentials here). python-flint 0.9.0.

**Reviewed independently** ([B1_ustar_review.md](B1_ustar_review.md)): Claim 1, Lemma C and the split of G5 hold, and a
second implementation repeats the closing steps of all four chains. So chain D stands without (M), and A, B, C need (M)
besides. (M) has a proof since ([B1_ustar_M.md](B1_ustar_M.md)), and its review
([B1_ustar_M_review.md](B1_ustar_M_review.md)) finds a shorter one: a crude Groenwall bound with weights ½ρ on P and
0.01ρ on C closes along every ray at n = e^{L₀} itself. That bound is *certified* by two independent programs
([B1_ustar_M_second.md](B1_ustar_M_second.md)), which also encloses the inputs J1_lemma §8 only states. Chain C gives n₀
= e^{65}, C₇ = e^{43.48}. **Chain E7 (§7), at u\* = 0.01359556, is the threshold to quote: n₀ = e^{62.5},
C₇ = e^{41.12}.** It is chain E4 ([B1_ustar_M_second.md](B1_ustar_M_second.md) 4, n₀ = e^{63.7}, C₇ = e^{42.35}) with
two changes, and its second readers ([B1_ustar_E4_review.md](B1_ustar_E4_review.md),
[B1_ustar_E7_review.md](B1_ustar_E7_review.md)) find that every link holds. The review also found that the thresholds
"split closes from" use the amplitude of the older record; with each chain's own, A closes from 56.5 and B from 58.0,
still below L₀.

## 0. Verdict

**Up to u\* = 0.0130 no hypothesis of the chain fails once B8's full mode and G5 as written are replaced; one new one,
(M), is not proved in this note (§2). The next stop is lemma S's domain on the real axis, r_p²/√2 = 0.01366.** The three
caps of 17.4 are lifted. (1) Lemma S's discs: B5(1)'s constants are read on cells that cover the path, which lies in D
(Claim 1, §2). (2) LC and J in full mode: J1 needs the arc mode; B8's full mode closes only to Z_B = 0.0093 and is not
needed beyond the start (Lemma C, §2). (3) (H8)(ii): the reference 200 is a choice, B5(1) takes any δ by superposition.

| chain | u\* | r_p, c | L₀ | Σx_Φ (K_f; box) | ε_flow | ln C_E | **n₀** | **C₇** | G5 of J1 |
|---|---|---|---|---|---|---|---|---|---|
| 17.6, review | 0.00919681 | 0.141, 0.03 | 79 | 17 055; 13 791 | .0857; .0789 | 67.93; 67.72 | e^79.55; e^79.40 | e^58.281; e^58.103 | written |
| D | 0.00929296 | 0.139, 0.0243 | 78.5 | 6 823; 6 831 | .0795 | 66.446 | **e^78.5** (B7: 78.10) | **e^56.833** | written, closes from 61.5 |
| A | 0.01050625 | 0.139, 0.0899 | 73 | 9 003; 9 016 | .0871 | 60.420 | **e^73.0** | **e^50.853** | written, r_tot .857 at 73 |
| B | 0.01199025 | 0.139, 0.1605 | 67 | 22 333; 22 372 | .0955 | 55.342 | **e^67.10** | **e^45.819** | split, r_tot .616 at 67 |
| C | 0.012996 | 0.139, 0.2036 | 65 | 56 190; 56 284 | .1008 | 52.979 | e^65 (B7: 64.80) | e^43.477 | split, r_tot .708 at 65 |

D is the largest u\* that B8's full mode covers (no Lemma C, no (M)), B the largest of step 1 (0.0120), A the best for
G5 as written, C past the list. *Certified* (python-flint; Braaksma's theorem assumed; every ± an enclosure) for every n
≥ n₀, **conditional on** Claim 1 (all four); Lemma C and (M) (A, B, C); the split of G5 (B, C): by hand, new, reviewed,
(M) by [B1_ustar_M_review.md](B1_ustar_M_review.md) §2.2 and [B1_ustar_M_second.md](B1_ustar_M_second.md) §1, two
implementations. The inputs J1_lemma §8 states (|C|, |C⁻¹| ≤ 1.001, the harmonic count) are enclosed in the latter's §3.
Only double precision, as controls: the review's flow (`b5_flow_review.py`), εZ¹ of H2 (`n0_inner.py`).

## 1. Step 1: the table (constants at L₀ = 79; `b1_ustar_table.json`)

| hypothesis | 0.0092 | 0.0095 | 0.0100 | 0.0105 | 0.0110 | 0.0120 |
|---|---|---|---|---|---|---|
| lemma S: r_p, contraction | 0.141, .9719 | 0.140, .9519 | 0.140, .9519 | 0.139, .9327 | 0.139, .9327 | 0.139, .9327 |
| path in D: c; max ρ/(R₊ sin(θ+π/4)); u\*/(R₊/√2) | .030; .938; .654 | .028; .985; .686 | .056; .985; .722 | .090; .985; .769 | .115; .985; .805 | .161; .985; .878 |
| B5(1) constants on path cells: R_Φ (sector: 110.6) | 55.9 | 53.5 | 53.7 | 50.8 | 52.0 | 81.5 |
| (H8)(i): B8 full mode at Z_B = u\* | ok | **fails** | **fails** | **fails** | **fails** | **fails** |
| (H8)(ii): δ_Φ of B8 at ρ_max = 0.0092 (ref. 200) | 187.4 | 187.4 | 187.4 | 187.4 | 187.4 | 187.4 |
| LC arc (n ≥ e^45), J-arc θ = 6.3×10⁻⁴ | ok | ok | ok | ok | ok | ok |
| J1 H2: \|W\|/z at ln n = 79 against pad 10⁻¹² | 5.7×10⁻²⁵ | 3.9×10⁻²⁴ | 7.3×10⁻²³ | 1.0×10⁻²¹ | 1.1×10⁻²⁰ | 6.6×10⁻¹⁹ |
| J1 r_tot < 1 from ln n: G5 written / split | 60.5 / 55.5 | 63.5 / 55.5 | 68.0 / 56.0 | 72.5 / 56.0 | **76.5** / 56.5 | **83.5** / 57.5 |
| L′: ε_flow (Groenwall ε_L) | .0789 (.409) | .0809 (.425) | .0840 (.452) | .0871 (.479) | .0900 (.506) | .0955 (.563) |
| F′: Σx_Φ, K_f (ball_ok at XBALL 2×10⁷) | 7 558 | 7 063 | 7 849 | 8 978 | 10 623 | 22 238 |
| Lemma P: sup‖ℓ̃‖₁ (×10⁻⁶), adjoint to ξ = √u\* | 1.38 | 1.40 | 1.42 | 1.44 | 1.46 | 1.49 |
| B7: ln n₀ (scan from 55), ln C₇ | 78.80, 57.5 | 76.95, 55.69 | 74.45, 53.14 | 72.15, 50.88 | 70.15, 48.87 | 67.10, 45.81 |

Column 0.0092: path constants at the stored r_p and c (the stored record, sector constants: Σ 17 055, e^79.55). B8's
full mode closes at Z_B = 0.0093, not at 0.00935; at 0.0094 it does not converge (relative change 0.29); "c lower bound"
from 0.0095 (L₀ = 73.89, 79). δ_Φ: 145.5, 187.4, 281.1 at ρ_max = 0.0089, 0.0092, 0.0093; at 0.0092 and L₀ = 73, 70, 67,
65, 64: 209, 318, 516, 733, 878 (B8 closes to L₀ = 64). Lemma S fails at r_p = 0.143 (1.0121). What fails, by number:
(H8)(i) above 0.0093; G5 written (0.0110: ln n ≥ 76.5 against B7's 70.15; 0.0120: 83.5 against 67.10); H2's pad 10⁻¹² at
u\* = 0.012996, L₀ = 65 (|W|/z = 4.0×10⁻¹¹; a choice: 10⁻⁹ closes, r_tot unchanged); XBALL at r_p = 0.142, u\* = 0.0130
(20 max x/m above 2×10⁷).

## 2. What the path needs (by hand; new)

**Claim 1: constants over the path's cells.** F′ uses B5(1)'s R_Φ, R_C, T_F, ℓ and vt_lip only as bounds at points z of
γ′: |z r_Φ| ≤ R_Φε, |[C E₀]|/2 ≤ R_Cε, |zF_ϑ| ≤ T_F, the ε-part, the ϑ-rate's Lipschitz constant. Each is the supremum
of one expression of (z, state) over a cell that contains z, state in the bootstrap ball; F′ and Lemma Π differentiate
nothing in z. So cells that cover γ′ suffice (B5(1)'s own bootstrap needs the 2-D sector, F′ does not). `consts` takes
polar cells (±0.2 % in |z|, ±0.002 rad) about ray and spiral, tests each in D in ball arithmetic (ρ_max ≤ R₊ sin(θ+π/4)
at both ends of its θ range), and runs `b5_bounds.run` unchanged. The sector leaves D above R₊ sin(π/4 − κ) = 0.00901
(r_p = 0.139). J1's G_max, ℓ, vt_lip are taken over the real segment (`consts --real`).

**Lemma C (continuation).** At z₀e^{iα}, Y⁺ = Y_in + W exists with n|W| ≤ x′m (B5(1) at the fixed edge, (H8)(i) on |z| ≤
0.0020936). Y⁺ solves the exact outer system, analytic in (z, Y, p) where |C − 1| < ½, z ≠ 0. Let s\* be the supremum of
s for which Y⁺(·; p) exists on γ′[0, s] for all p ∈ K with n|W| ≤ 2xm. The proof of F′ (17.3) gives n|W| ≤ xm there,
inside the ball 2x ≤ XBALL where the field is analytic, uniformly in p (K compact). The continuation theorem extends Y⁺
past s\* unless s\* is the end; it is analytic in (z, p). So F′ needs (H8)(i) at the start only; (H8)(ii) is B8's
inner-arc data, from any B8 record with ρ_max ≥ 0.0020936. J1's H2(a) reads B5(1) at Z = 0.0089, so B8 at ρ_max = 0.0089
(`b5x.json`).

**Open (M).** F′ continues Y⁺ along γ′, J1's H2 along the real segment; that both end at one value Y⁺(u\*) needs Y⁺
analytic on the region R between them (R ⊂ D: γ′ is its outer edge). B8's full mode gave it for Z_B ≥ u\*, so for u\* ≤
0.0093. Beyond, a Groenwall bound along rays from |z| = s₀, as in H2(b), fails: the conjugation by z^Λ costs e^{2θ Im λ}
= e^{9.3} in the mixing terms, G of order 10³. It needs an F′-type exact flow for a family of paths; not computed. A, B,
C use the two values as one. *Since:* neither is needed. That G is of order 10³ holds for a plain norm only. With P and
C measured in units of ½ρ and 0.01ρ the couplings that carry 1/ρ² integrate to a logarithm, and G is 15.0, 23.2 and 27.9
for A, B and C ([B1_ustar_M_review.md](B1_ustar_M_review.md) §2.2).

**G5 split.** J1_lemma §4: G5 = κ_V L_J x_max ε/z₁, x_max the largest amplitude on all of [z₁, u\*], the gap's x′(u\*)
(10¹¹ to 10¹⁶) included. The term is ∫L_J|W|/z² dz (J1_review §3). On [z₁, s₀] |W| ≤ x_B5 ε; on (s₀, u\*] |W| ≤ x′(u\*)ε
and z ≥ s₀: G5 ≤ κ_V L_J ε(x_B5/z₁ + x′(u\*)/s₀), i.e. x_max → x_B5 + x′z₁/s₀. At u\* = 0.012, ln n = 67 G5 falls from
5×10³ to 1.7×10⁻⁵; J1 then closes to ln n = 55.5 to 57.5, where G1 (ℓ_Φ n^{−0.2}) takes over.

## 3. Step 2: the chains (`b1_ustar_chain.sh` runs one; exit codes in `b1_ustar_controls.json`)

The review's numerical flow bounds my x row by row (min ratio 1.78, 1.25, 1.16, 1.14 for D, A, B, C); my |T| agrees with
its |T| to 7.9, 7.5, 7.1, 6.8×10⁻⁴. Controls, chains A to D (exit 1 = caught; every exit code in
`b1_ustar_controls.json`): `domain --below=0.05`; `flow` and `consts` with r₁ = 0.0095 (ray leaves D); `label` and
`flow` with `--mutate=dropP` (ε_flow .130, .145, .155, .117 for A, B, C, D; the flow is caught by |T| off by .213, .232,
.244, .196 against 3×10⁻³, its sums look normal) and `sign`; `j1 --split --mutate=xgap|xb5`. **One failed:**
`label --mutate=sign` exited 0 at B (ε_flow = inf passed the non-default checks, inf ≤ inf); fixed with `isfinite`, now
1. At u\* = 0.00919681 the changed code gives the stored `b5_path_review_label`, `_flow`, `_flow_box` and chains again;
six records equal but `sec`, `rvT` equal, `series` and `planted` 0, the four mutations 1 there too.

## 4. Step 3: c, κ, r_p, u\* (flow sums Σx_Φ, K_f, L₀ = 79)

Σx_Φ at r_p = 0.139, 0.140, 0.141, 0.142: 8 978, 9 092, 12 763, 37 991 at u\* = 0.0105 (c .090, .082, .074, .067); 22
235, 31 306, 55 999, 215 484 at 0.01199 (c .161, .153, .145, .138); 56 244, 87 019 at 0.0130. The cost is R_Φ (lemma S's
η), not c: R_Φ is 278, 85, 55, 51 at u\* = 0.0105 and 996, 245, 126, 82 at 0.01199 for r_p = 0.142 … 0.139; r_p = 0.138
gains nothing. At r_p = 0.139, u\* = 0.01199 the smallest c that keeps D is best: c = .161, .20, .25 give 22 235, 35
192, 67 447. κ (u\* = 0.0105, r_p = 0.142): κ = 0.3, 0.25, 0.2 with c = .067, .03, .0121 give 37 991, 29 700, 27 703
(−0.25, −0.32 in ln n₀; not taken, B8 and the starts would be redone). In u\*: ln n₀ = 76.95, 74.45, 72.15, 70.15,
67.10, 64.80 at 0.0095, 0.0100, 0.0105, 0.0110, 0.01199, 0.012996: 1/(2u\*) falls 1.6 per 0.001, ln Σ rises 0.5 to 0.9,
so the curve flattens near 0.0135 (about e^64, not run). **Forecasts** (`forecast.md`, before the runs): ln n₀ 78.1,
76.0, 73.9, 72.2, 69.4 at r_p = 0.142 against 77.65, 75.45, 73.60, 72.00, 69.35; at the best r_p 72.3, 67.5 against
72.15, 67.10.

## 5. Found, not fixed

1. The `b8m_h8.py` commands of the zb records (b5_labelflow.py header, B_chain 16.4) omit `--kappa1`: the bootstrap is
   then re-verified at κ₁ = 0.6 (ρ_max 0.0085), not at Z_B. With it, zb 0.0092 gives P(S) = 2.870×10⁸ against h_S =
   2.901×10⁸: passes by 1.1 %, δ unchanged. My first lower-L₀ runs without it failed falsely.
2. `b7_ift.py` scans from ln n = 74.00 (literal), so smaller n₀ read "e^74.00" (`b1_ustar_table.py b7 --lnmin` goes
   lower); `j1_h2.py`'s cross-check divides by 0.0092 and reads a raw-repository file.

## 6. Reproduce (from solver/proof, venv python)

```
bash b1_ustar_chain.sh outB 0.01199025 0.1095 0.00888 67 b1_ustar_h8_L67_zb0.0092.json 0.139 1,1000,10,20   # chain B, 40 min
```

## 7. Chain E7: what changes against E4 (#366)

E7 is E4's u\*, r_p = 0.139 and r₁ = 0.00888 with L₀ = 62.5, pad 10⁻⁸, and two changes. (a) F′ takes R_Φ and R_C per
panel, the largest over the cells its polar box meets (`b1_ustar_E4_levers.py flow`): 38.8 at the start to 78.68 at u\*,
not one supremum 218.18; Σx_Φ is 29 472 (K_f) and 29 608 (box) against 101 041. It needs only that the 120 cells cover
the path, since Claim 1 reads the constants at points. (b) Lemma S's ball is ρ ← 1.05F/(1 − lip(ρ)) while it falls, not
4F/(1 − lip₀) (`b5_bounds.py --ball=tight`): ρ = 7.419×10¹⁷ against 2.826×10¹⁸, lip 0.92893, F + lip ρ < ρ by 0.34 % of
ρ. ρ only sets the tube; the identification of y⁺ − Y_N with the fixed point does not use it. The run writes the tube
file (`b5_path_review.py tube`) with its ball, r_p, L₀ and box, and the flows refuse another. (H8) at L₀ 62.5: δ_Φ 749.6
≤ 1000.

**The link that sets the threshold is L₀ = 62.5**; B7's degree test is at 62.395 (grid 62.40; C₇ = e^{41.112}, quoted
e^{41.12}), 0.105 below. The rest holds below: the split of G5 closes from 61.5 (r_tot 0.8622 at 62.5), H2's pad needs
2.62×10⁻⁹ of the 10⁻⁸ given, (M) has G 24.81 and ln(bound/half ball) −22.20 (second program), −18.62 (first). **To lower
it:** L₀ down to 62.4 (a new (H8) record), then B7 sets it, at most 0.105 in all; B7's terms: −ln min\|J_D\| = 24.363 is
∝ −ln h with h = 10⁻⁹ (h = 10⁻⁸ gains 2.30; Theorem A over X at 10⁻⁸ not run); ln Σx_Φ = 10.29, and a sharper lemma S
(series terms at u\* 4×10⁻²² against a tube of 1.1×10⁻⁶) could take R_Φ from 78.7 toward 32, at most 0.9; u\* is capped
by D's edge 0.013662. *Certified* on chain C's terms, *conditional* as E4's. Command: `b1_ustar_chain.sh`'s header.
