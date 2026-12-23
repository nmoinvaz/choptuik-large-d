# Review of the constants under Lemma U: every l and j, and an interval of ω (#361)

Notes: [P6_route3.md](../notes/P6_route3.md) 10.10.2, 10.18.1, 10.19. Programs in `solver/proof/`:
`route3_const_second.py` (Parts 1, 2), `route3_const_interval.py` (Part 3; calls
[lemmau_second.py](../solver/proof/lemmau_second.py)); neither imports `route3_*`. 2026-12-23. **Not fully blind:** my
first read also showed B5's grouping and the prose under the 10.10.2 table. Mine: Lemma C, the middle bound, the tail
evaluation (section 1, written before `route3_rest.py`).

## Verdict

- **Every sup of 10.10.2 is finite and the table is right.** For every l and j my values equal the table's; none is
  above; no counterexample. Each sup is attained at a small index (j = 10; l = 5, 4; i = 4) and falls after; my tail
  bound for n ≥ 500 is at most 0.66 of it (Θ_s). Finite part *certified* (arb); tail *proved* by hand from R1 to R5;
  **Lemma C holds for every n** (*proved*, section 1). Nothing in 10.10.2's numbers is wrong.
- **On an interval** the ten constants hold as balls up to r = 0.028, where R2 fails (3(a)). **Lemma U's closing step
  closes at K = 4.2 up to r = 0.02074** (not at 0.02077; 16 pieces, so a lower bound) and covers ω_M for M = 3, 5, 7, 9.
  *Certified* (arb) for *my* constants (κ, Ψ in closed form; smallest K 4.049 at r = 0), not the note's (smallest K
  4.189); conditional on the model of 10.10.4 at each ω, not checked here.
- **Not proved on the interval:** Lemma Z, the cut-tail bound, the level gate G and the tables under them (3(d)). The
  cut-tail theorem's own hypothesis c² < κ₀ fails at r = 1.66×10⁻³ for c = 1.81 (ξ = 0.9983 has 0.33% of room).

## 1. My derivation
t_n = ∏_{m<n} r_m, r_m² = ((m+½)²+c)((m+1)²+c)/(m+1)², c = ω²/4. R1: r_m ≥ m+½. R2: r_m increases for m ≥ 1 iff 12 +
0.75c − c² ≥ 0, c ≤ 3.859 (identity in m; c = 3.652 here). R3: r₀ > r₁. R4: log t convex on indices ≥ 1, so t_at_{K−a} ≤
t_Mt_{K−M} for M ≤ a ≤ K−M. R5: t_p/t_n ≤ ∏_{m=p}^{n−1}(m+½)⁻¹. **Lemma C:** n−1 interior terms, each ≤ t₁t_{n−1} (R4, M
= 1), and n−1 ≤ r_{n−1}. **Tail:** every sum is (1/t_n)Σ w t_pt_q, p+q = n−s; near end p ≤ 3, far end q ≤ 3, middle p, q
≥ 4 (at most n−s−7 terms, each ≤ t₄t_{n−s−4}/t_n by R4, R5). Each group is a product of linear forms in n with powers of
n nonincreasing, so n ≥ N is bounded by its value at N after α n+β ≤ n(α+β⁺/N), n+b ≥ n(1−b⁻/N). The program asserts
the powers per term and checks T(n) ≥ exact S(n), per group, for 102 values of n up to 4N.

## 2. The table (ω = 2π/1.64389375; N = 500, 160 bits; `route3_const_second.py`, exit 0, 1.3 s)

| constant | 10.10.2 | mine (upper end) | finite part, at | tail bound n ≥ 500 |
|---|---|---|---|---|
| t₁ | 4.2607101 | 4.26071000 | closed form | |
| τ = 2 + t₁ | 6.2607101 | 6.26071000 | worst Σt_lt_{n−l}/t_n = 4.866 (n = 5) | interior ≤ 0.9990 t₁t_n |
| r₁ (lower end) | 3.3602289 | 3.36022891 | closed form | |
| c̄ | 0.97776699 | 0.977766987 | closed form | |
| c_S | 0.52728949 | 0.527289483 | 0.52728948, i = 4 | 0.0020 |
| B_a | 1.0975310 | 1.09753095 | 1.0975309, l = 5 | 0.0086 |
| B_b | 0.27189523 | 0.271895228 | 0.27189523, l = 4 | 1.3×10⁻⁵ |
| Θ_s | 15.741172 | 15.7411717 | 15.741172, j = 10 | 10.388 |
| Θ_v | 0.51984879 | 0.519848789 | 0.51984879, j = 10 | 0.0063 |
| Θ_d | 4.3798677 | 4.37986769 | 4.3798677, j = 10 | 3.158 |

Equal because each sup sits at a small index, and the tail (within 10⁻⁴ of the exact sum at n ≥ 500) is far below it.
Only the tail argument differs from 10.10.2's grouped dyadic bound. Controls, each exit 1: `--mutate=tau2` (τ = 2: fails
Lemma C), `nomid` (middle group of the tail dropped: fails the per-group check from n = 10), `nofar` (far-end terms i =
j, j+1 dropped from V and V′: T(n) under the exact sum, ×1.47 at large n). `route3_rest.py --consts` gives the same ten
numbers; its Lemma C check (n ≤ 3000, 0.672657) agrees with my 0.6727.

## 3. The interval
**Dependence on ω.** (i) The ten constants: t₁, τ, c_S, B_a, B_b, Θ_· rise with ω, r₁ falls; d ln/d ln ω = 1.7, 1.2,
1.2, 2.1, 1.4, Θ_s 3.5, Θ_v and Θ_d 2.8, r₁ −1.1, c̄ 0.5. (ii) Lemma U's step: ω explicit in c₁, a₁, P̄_k = 2γ_k/(kω),
v's w/r₁ and wB_b, θ, κ₁ to κ₄ and Ψ₁ (closed forms, ν₀ = 151); the pair sums are free of it. (iii) Crude's X_m, vs_m,
ε_m for m ≤ 149 (the base): the recursion, U_j, V′_j, V_j, ρ_j, Ψ_ν; X_m ∝ ω^{≈2m} (my recursion, `--crude_sens`: ×1.22,
1.35, 1.64, 2.0 at m = 101, 151, 251, 351 for r = 10⁻³). (iv) Gate G: T_m(L0)/t_{L0} through κ₀, C = x₉₉q^{−N₀/2},
t_{L0}; U_m is Crude (m ≤ 351) or Lemma U.

**(a) Upper ends** (`route3_const_interval.py --scan 4.2 data/route3_const_interval.csv`; the interval is cut into 1, 1,
4, 8 pieces and each constant is its worst piece; r₁ is a lower end; τ = 2 + t₁ is t₁ plus 2):

| constant | r = 0 | 10⁻⁶ | 10⁻⁵ | 10⁻⁴ | 10⁻³ |
|---|---|---|---|---|---|
| t₁ | 4.26071 | 4.26071734 | 4.26078334 | 4.26144331 | 4.26804623 |
| r₁ | 3.36022891 | 3.36022522 | 3.36019207 | 3.35986054 | 3.35654004 |
| c̄ | 0.977766987 | 0.977767464 | 0.977771764 | 0.977814763 | 0.978244754 |
| c_S | 0.527289483 | 0.527292918 | 0.527323733 | 0.527393139 | 0.527928445 |
| B_a | 1.09753095 | 1.09754132 | 1.0976345 | 1.09787956 | 1.09987357 |
| B_b | 0.271895228 | 0.271897466 | 0.271917551 | 0.271959732 | 0.272275797 |
| Θ_s | 15.7411717 | 15.7413612 | 15.7430648 | 15.7486147 | 15.7965371 |
| Θ_v | 0.519848789 | 0.519854669 | 0.519907507 | 0.52005657 | 0.521296127 |
| Θ_d | 4.37986769 | 4.37991741 | 4.38036428 | 4.38163687 | 4.39224827 |

**(b) The closing step** (`lemmau_second.closes(4.2, "mine")` with `omega()` a ball, my constants, and Crude's table for
odd ν ≤ 149 redone in balls, `BallCrude`, Ψ from (|A|+|B|/j₀)/2 at the order's own ν). Checks: at r = 0 it equals
`MyCrude` to 3.6×10⁻¹⁵; at r = 10⁻² it contains `MyCrude` at ω′ = lower, middle, upper end (`--check`;
`--mutate=ball_mid` and `ball_ba_half` exit 1). Smallest K that closes (x_h at K = 4.2 in brackets):

| r | 0 | 10⁻⁴ | 10⁻³ | 3×10⁻³ | 10⁻² | 1.56×10⁻² | 0.02074 | 0.02077 |
|---|---|---|---|---|---|---|---|---|
| smallest K (x_h at 4.2) | 4.0486 (0.2477) | 4.0496 | 4.0567 | 4.0730 | 4.1308 (0.2699) | 4.1618 (0.2785) | 4.19986 (0.2895) | 4.20008 |

The 4.033 of [lemmaU_review.md](lemmaU_review.md) takes Ψ in Crude's table from a computed sup; the 4.0486 here takes
the closed form at each order, which raises X₃ by 1.1% and X₉ by 3.4%. With the computed Ψ this code gives 4.0333.

Controls (exit 1): `--close 0 4.0`; `--close 0.0208 4.2 --split 16`; `--close 0.03` (R2 fails). The CSV has the rest.

**(c) Needed** (`zeros_by_M.csv`, `w_over_winf`; ω∞ = 2π/Δ∞ differs from 2π/1.64389375 by 2.7×10⁻⁹, added with 10⁻⁸):

| M | ω_M/ω∞ | needed r | closes at 4.2 | smallest K |
|---|---|---|---|---|
| 3 | 1.0156030 | 1.5603×10⁻² | yes | 4.1618 |
| 5 | 0.9992284 | 7.716×10⁻⁴ | yes | 4.0548 |
| 7 | 1.0000256 | 2.557×10⁻⁵ | yes | 4.0488 |
| 9 | 0.9999994 | 5.7×10⁻⁷ | yes | 4.0486 |

The interval of (b) (r ≤ 0.02074, centered at ω∞) covers all four, M = 3 with a factor 1.33; a ball centered between ω∞
and ω_M needs half. **Proved for the ball** (*certified*; conditional on the model at each ω and on L1 to L5): the ten
constants, Crude's table to ν = 149, and Lemma U at K = 4.2 for every ω with |ω/ω₀−1| ≤ 0.02074, with (x_h, v_h, e_h) ≤
(0.2895, 0.2078, 1.533) at the edge (my constants).

**(d) Lemma Z and the cut tail** (no code). A table at ω₀ bounds no neighbour without a derivative bound; none exists
here.

| where ω enters | verdict |
|---|---|
| \|a^ν_l\| ≥ (ν²ω²/4+(l+½)²)/(l+1), c̄_j, the slot 2l+1+νω, γ = 2/(νω+1), r_m ≥ m+½, r_l ≤ l+1 (l ≥ 8), convexity | goes through (monotone; ω_lo or ω_hi as the sign asks; R2 to r ≤ 0.028) |
| κ₀ = μω²/4 = 3.28696, margin (1−μ)ω²/4 | goes through with κ₀ fixed at its lower-end value |
| c² < κ₀ (c = 1.81, c² = 3.2761, ξ = 0.9983) of the cut-tail theorem | **breaks** at r ≥ 1.66×10⁻³; c = 1.80 holds to r = 7×10⁻³ but changes L0(ν), the direct range and the gate |
| C = x₉₉q^{−N₀/2}, the tables (m ≤ 99, l < 2910), kernels kSL, R, G, Gb, H, envelopes (worst ratio 0.925); μ, q, ρ, N₀, ũ, p, w_m are free of ω but were chosen against them | **needs a new table**; no derivative bound |
| level gate G: U_mt_{L0} ≤ 10^{−9.65}T_m(L0); arb Lemma E of `route3_cut_group.py` (not read) | new table for T (C), rerun with a ball; Crude's side moves ×1.2 (m = 101) at r = 10⁻³, ×7 at 10⁻², room 10^{9.65} |
| r_max = r_t e^{0.736}, r_t = 0.09253 (a reading at ω₀), against the template's 0.187 | **breaks** as a proof on a ball: numerical evidence at one ω, margin 3.2% a step |
