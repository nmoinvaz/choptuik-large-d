# B1_ustar_E4_review: a second reader of Theorem B(1)'s lowest chain (E4), and what sets e^{63.65} (#366)

Reviewer: a Claude agent (Sonnet 5.5) for t5, not the author of E4 nor of its coordinator rerun; not checked by a
mathematician. Status words as in [AGENTS.md](../AGENTS.md). Code `solver/proof/b1_ustar_E4_check.py` (my own numbers,
§2), `b1_ustar_E4_levers.py` (§4); raw files `I366-E4-sprite/`. python-flint 0.9.0. E4: u\* = 0.01359556, ξ = 0.1166.

## 0. Verdict

**No link of E4 fails. "For every n ≥ e^{63.7} exactly one p_n in X satisfies the outer selection condition, and
|p_n − p\*| ≤ e^{42.35}/n" is *certified* on chain C's terms** (python-flint balls, Braaksma assumed; *conditional* on Claim 1,
Lemma C, the split of G5 and J1's inputs, as for C). Closed here: **(M) had never been run at E4** (both programs close
it, row 13); J1's inputs were not enclosed at E4 (row 16). I reran the chain (55 min, one core): every record equals the
coordinator's to 10⁻¹², every control fires. The thin link is lemma S's edge (u\*/edge 0.9951), tested in balls and
again by me (§2). **Lowest threshold that holds for E4 as it stands: e^{63.7}** (B7 63.65, L₀ 63.7, H2's pad 63.46).
**What sets it** (§3): R_Φ = 218, one supremum over the whole path, is 99 % of Σx_Φ (ln 11.52 of 63.63). **Two true
improvements** (§4): R_Φ per cell (B7 63.20), a tighter lemma S ball (62.65); both 62.40. **E7 (both, L₀ = 62.5) passes
every link on one reader, me: e^{62.5}, C₇ = e^{41.12}; do not quote it before a second.**

## 1. The links (E4 = `chains/e4` of `I366-Msecond-sprite/`; "checked" = the program fails when it does not hold)

| # | link, hypothesis as stated | number at E4 | where | margin | checked or used |
|---|---|---|---|---|---|
| 1 | lemma S: contraction < 1 at r_p = 0.139 | 0.93266 | `b5_path`, `b5_real`, `labelchain` | 6.7 % | checked; **not recomputed by me**; u\*-free, as A to D |
| 2 | D covers the real segment: u\* ≤ r_p²/√2 | 0.99514 of 0.013662 | `domain.log`, `consts_real` | 6.6×10⁻⁵ (0.49 %) | checked (bar 0.999); mine |
| 3 | path in D: ray, spiral, cells ±0.2 %, ±0.002 rad | corner 0.985, end 0.99514, cell corners 0.99713 | `domain.log`, `consts_path` | 1.5 %, 0.49 %, 0.29 % | checked in balls (consts, F′, (M)); mine |
| 4 | B5(1) at the start edge Z′ = 0.0020936 | Λ 0.4117, max x 7214 ≤ ρ_W 10⁶ | `start_Kf.log` | 140× | checked; its "domain 299.99" is n/a (fixed edge, as C) |
| 5 | (H8)(ii) of B8: ρ_max 0.0089, L₀ 63.7, δ ≤ δ_ref | δ_Φ 606 ≤ 1000; κ₁ = 0.54161 = ρ_max cos κ L₀ | `h8.json` (rerun: equal) | 1.65× | checked; κ₁ against B5(1) by hand only |
| 6 | LC arc, J arc, n ≥ e^{45} | θ 6.3×10⁻⁴ < 0.01 | `b8m3_lc*_arc_M1_L45` | u\*-free | checked (`jarc_ok`); the code calls `--outer=arc` "numerical evidence" |
| 7 | B5(1) at Z = 0.0089 (J1 H2(a)) | Λ 0.9970, x_Φ 4.1×10⁵ | `b5x.json` | 0.3 % | checked; the chain fixes r_p = 0.14 there (valid, same y⁺) |
| 8 | Claim 1: constants over the 120 path cells | R_Φ 218.2, R_C 3.35, T_F 3.96, v̇_lip 3498 | `b5_path.json` | R_Φ 39 to 218 over the path | used as one global constant (§4) |
| 9 | F′: crude ball, 20 max x ≤ XBALL | 1.558×10⁷ ≤ 2×10⁷ | `flow_Kf.json` | 22 % | checked; mine |
| 10 | F′, L′ against the review's numerical flows | min ratio 1.15 (Φ rows 60×, 170×); \|T\| 6.7×10⁻⁴; ε_flow 0.1038 | `flow_Kf.log`, `label.log` | — | checked |
| 11 | Lemma C: Y⁺ continues along γ′ in the ball | rows 4, 5, 9 | — | — | by hand; its inputs checked |
| 12 | Lemma P, polydisc: X_C ⊇ 10⁻⁸-discs about X; ξ_L = √u\* | ‖l̃‖₁ 1.5247×10⁻⁶ (mine 1.5237); X_C 1.1 × 1×10⁻⁸; 0.1166² = u\* | `b7_adjoint.json` | r_P = 10⁻⁸ exact | checked (`rP > 0`); ξ_L by hand (log prints a stale "0.09"); norm mine |
| 13 | (M): amplification on rays stays in half the ball | G 24.81 / 30.45; ln(bound/ball) −23.40 / −19.82; ln n₁ 40.3 / 43.9 | `M_second_E4`, `M_rev_E4` | 19.8 e-folds | checked, **first run at E4**; shared: lemma S's series, B5(1) arc x |
| 14 | J1 H1 to H5: r_tot < 1, G5 split | 0.7901 (G1 0.0674, G5 0.0092); closes from 61.5 | `j1_split.log` | 21 % | checked; mine |
| 15 | H2(b): \|W\|/z ≤ pad | 7.886×10⁻¹⁰ of 10⁻⁹ | `j1_h2.json` | 21 %; to 63.46 | checked (`need < pad`); mine |
| 16 | J1 inputs: \|C\|, \|C⁻¹\| ≤ 1.001, counts, \|P\|∞ | 1 + 10⁻¹⁰; counts hold; \|P\|∞ misses by 5×10⁻¹⁰ | `j1_inputs_E4.json` | 10⁷× | checked, first run at E4 |
| 17 | B5(2): K_f = 1.2×10⁻⁹ ⊇ X, Cauchy box (1.01, 1)×10⁻⁶ | C_E = e^{51.8357}, ε_L 0.1038 | `jump_Kf`, `jump_box` | K_f 20 % | checked; C_E mine |
| 18 | B7: degree test, Krawczyk, min\|J_D\| on ∂X | ln n ≥ 63.627 (grid 63.65); Krawczyk 63.4; 2.653×10⁻¹¹ (stored 2.626) | `ift.json` | 0.02 | checked; all mine |

## 2. My own numbers (`b1_ustar_E4_check.py RECDIR`: mpmath, 50 digits; exit 0 on E4 and E7; five mutations, exit 1 each)

T1 lemma S's domain (rows 2, 3). T2 (M): stiff exponent 22.0296; the fast mode itself grows by e^{22.84}, both G lie
above it; N_arc ε, ln(bound/ball). T3 B7: C_E from its four factors; ‖l̃‖₁ from χ, V, C(u\*)⁻¹; the degree inequality
63.6268 (Krawczyk passes from 63.4). T4: G1, G5, r_tot, the pad. Mutations: `edge`, `jd`, `xphi` (Σx_Φ × 1000), `G` (G ×
0.9), `pad` (10⁻¹⁰).

## 3. What sets e^{63.65}

| factor | ln | note |
|---|---|---|
| 1/(2u\*), (1 − μ₊) ln u\*, ln ‖V⁻¹‖ | 36.777, 3.143, 0.393 | u\* only (edge 0.013662); μ₊ = 1.7313 |
| ln Σx_Φ | 11.523 | Σ = 101 041: **R_Φ 98.9 %** (÷ 1000 leaves 1 119), R_C 0.03 %, T_F 0.09 %; R_Φ = 218 is the largest of 120 cell values (38.7 at the start), 186 of it lemma S's tube (η = 0: 32); the ball shrinks 3.8× (η_p(u\*) 4.2×10⁻⁶ → 1.1×10⁻⁶) |
| ln κ_V, −ln(1 − κ_V ε_L) | 0.610, 0.212 | κ_V = ‖V‖‖V⁻¹‖ = 1.84, ε_L 0.1038 |
| ln ‖l̃‖₁ | −13.390 | 1.5247×10⁻⁶ over X_C |
| −ln min\|J_D\| on ∂X | 24.363 | ∝ h = 10⁻⁹: −ln h = 20.72 |
| **sum** | **63.627** | grid 0.05: 63.65; C₇ = e^{42.344} |

## 4. Two cheap true improvements; (a) and (b) carried out

Forecast (`forecast.md`, before the runs): (a) 20 000 to 60 000, (b) 32 000 to 42 000, both 20 000 to 30 000 for Σx_Φ;
scored 65 534, 37 013, 29 381.

| change | Σx_Φ | B7 ln n₀ | C₇ | what must hold |
|---|---|---|---|---|
| none (E4) | 101 041 | 63.65 | e^{42.344} | |
| (a) R_Φ, R_C per panel: the largest of the cells its polar box meets | 65 534 | **63.20** | e^{41.911} | Claim 1 (constants at points); the cells cover γ′ (`--audit`) |
| (b) lemma S's ρ = 1.05F/(1 − lip(ρ)): one line of `b5_bounds._lemma_S` | 37 013 | **62.65** | e^{41.340} | the code's test F + lip ρ < ρ, lip < 1; the identification does not use ρ |
| (a) + (b) | 29 381 | **62.40** | e^{41.109} | both |
| h = 10⁻⁹ → 10⁻⁸ (not run) | | −2.30 | | Theorem A over X at 10⁻⁸, K_f, X_C, Cauchy boxes: hours |

Controls of (a) (`b1_ustar_E4_levers.py flow`): `--local=0` reproduces the chain's 74 240.6098 / 26 800.3696 bit for
bit; `--mutate=scale` (R ÷ 1000) exit 1; `--mutate=cellswap` (R reversed along the path) **passes** the review's flow
check (19 707, ratio 1.12), so `--audit=1` recomputes each panel's R_Φ: direct/assigned ≤ 1.0745 (E7 1.0405) against
5.51 (E7 1.97), tolerance 1.25. Of (b): `--tight=0.5` (ρ below the fixed point) is refused, exit 1. Smaller: 40
subintervals per face of min\|J_D\| cost 0.010; a diagonal weight on V at most 0.2 (not run); r_p = 0.140 gains 0.60 and
loses it through R_Φ; the series terms at u\* are 4×10⁻²² against a tube of 1.1×10⁻⁶, so a sharper lemma S could still
take R_Φ to 32. **E7**: E4's u\*, r_p, r₁; L₀ = 62.5 ((H8) δ_Φ 750); (a) + (b); pad 10⁻⁸ (E4 needs 2.6×10⁻⁹, closes to
61.16); `chain_E7.sh` = `b1_ustar_chain.sh` with the two flows replaced. B7 62.40, C₇ = e^{41.112}; r_tot 0.862; (M)
−22.20 / −18.62; `j1_inputs` and my checker exit 0; its controls exit 1 (`b7 --mutate=JD` 0 by convention). The change
is mine, unreviewed.

## 5. Found, not fixed; not done

1. Stale or copied: `b7_adjoint.py` prints "0.3 -> 0.09" for every ξ_L; `b5_path_review.py flow` prints the default
   chain's bar "[856, 34809]"; `j1_close.main` has x_B5 = 339088.7286 (not called by `cmd_j1`); `b5_bounds.py` prints a
   domain n₀ for κ₁ = 0.6, B8's is 0.5416; the chain's `b5x` has r_p = 0.14 and `b5_flow_review.py` runs at r_p = 0.141
   (a control). 2. `b8m3_lcj.py --outer=arc` says "numerical evidence" on a record J1 uses as data.
3. Not done: lemma S's contraction by my own code, E4 at L₀ = 63.65, Claim 1 and Lemma C beyond reading, Theorem A.
