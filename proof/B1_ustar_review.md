# B1_ustar_review: independent review of Theorem B(1) at a larger u* (#366)

Reviewer: a Claude agent (Sonnet 5.5) for t5, not the author of [B1_ustar.md](B1_ustar.md), under Nathan Moinvaziri's
direction; not checked by a mathematician. Status words as in [AGENTS.md](../AGENTS.md). I read B1_ustar.md first, so
Claim 1, Lemma C and the split are not blind. Code `solver/proof/b1_ustar_rev.py`.

## 0. Verdict

| chain | u\* | n₀ | status |
|---|---|---|---|
| D | 0.00929296 | e^{78.5} | *certified* (python-flint, Braaksma assumed), conditional on J1_lemma §8's inputs; Claim 1 holds |
| A | 0.01050625 | e^{73.0} | *conditional* on (M), **not proved**; Lemma C correct; G5 as written closes at L₀ |
| B, C | 0.01199025, 0.012996 | e^{67.10}, e^{65} | each *conditional* on (M); Lemma C and the G5 split correct |

- **Claim 1 holds** (§1): no use of a B5(1) constant needs a neighbourhood of the path; D's n₀ stands. The second
  implementation agrees on all four chains (§4).
- **(M) is not needed for D**: B8's ρ_max = 0.0093 ≥ u\*, so γ′ and the real segment lie in the sector of (H8)(i),
  where Y⁺ is one analytic function. **It is needed for A, B, C and is not proved**; the cheap proofs fail and
  avoiding it loses the gain (§2). **A, B, C beat D by 5.5, 11.4, 13.5 in ln n₀ only through (M).**

**Since this review:** (M) has a proof ([B1_ustar_M.md](B1_ustar_M.md)) and a review of it
([B1_ustar_M_review.md](B1_ustar_M_review.md)), which bounds W along every ray by a weighted Groenwall constant of 15.0
to 27.9. §2's "crude Gronwall fails" holds for a plain norm only. The new bound has a second implementation since
([B1_ustar_M_second.md](B1_ustar_M_second.md)).

## 1. Claim 1: where B5(1)'s constants enter (B_chain 17.3, 17.6; B5_inner 3, 4)

Each constant is a sup over the cell of z; its estimates are in the state, in τ = ε/z or in p, never in z.

| place | constant | evaluated at | neighbourhood in z? |
|---|---|---|---|
| F′ Φ, C, b-mode rows (`b5_path_review.py` 1118, 1133, 1106) | R_Φ, Σℓ_j (≤ 4Gτ₀/(ρ_jτ₁)), R_C, J_max + 1 = 11, T_F, vt_lip | each panel's points | no; J_max = 10 is hard coded: I find 3.23 |
| F′ start, J1 H2(a) | B5(1) at Z′ = 0.0020936 and at Z = 0.0089 (r_p = 0.14): sector theorems | \|z\| ≤ Z′ cos κ, ≤ s₀ = 0.0085025 | at their own certified radii (λ = 0.4117, 0.9969) |
| Lemma Π, L′, P; B5(2) | none (A_N exact; lemma L's sups on real cells); B5(2) takes x_Φ(u\*) of F′ | | no |
| J1 G5, H2(b) | ℓ, G_max, vt_lip of `consts --real`: thin sector 0 ≤ arg ≤ 0.04, square at 0 | real cells | a superset: safe |

Checked: chain D's 120 cells lie in D (two tests) and cover 8 003 sampled path points. R_Φ, R_C, T_F sampled on ten
cells from the exact model: 43.67, 3.337, 3.934 against 50.44, 3.345, 3.953; the function's max over the old sector is
44.01, so the old record's 110.6 is enclosure near D's boundary. Above u\* = 0.0090 only `b5_path_review.py` runs F′
(`b5_flow.py` stops there).

## 2. (M): Y⁺(u\*) along γ′ and along the real segment

**What it needs.** A, B, C use B8 at ρ_max = 0.0092. The values agree iff Y⁺ has trivial monodromy on R_out = R ∩ {|z|
≥ s₀}. (a): movable singularities: simple connectivity is not enough, W must stay in the state polydisc (radius 0.01).
(b) One continuation is not enough. Spirals ρ = u\* e^{-cθ} from the arc |z| = s₀ (c from the chain's to ∞, the last
the real segment) fill R_out and end at u\*; the start slides along the arc, where Y⁺ is analytic. If the continuation
exists along each with |W| in the ball, the end values agree (a thin tube about γ_c holds γ_c′ for c′ near c). **So
(M) needs a bound on W along every spiral.**

| ln, chain | D | A | B | C |
|---|---|---|---|---|
| budget ln(0.01/(x_B5 ε)) at L₀ | 61.0 | 55.5 | 49.5 | 47.3 |
| fast-kernel growth, ordered pairs (t before z on a spiral) ≤ (1/s₀ − 1/u\*)/2 | 5.0 | 11.2 | 17.1 | 20.3 |
| fast-kernel growth, all pairs of R_out (real segment to the ray) | 75.4 | 75.4 | 75.4 | 75.4 |

The maximum principle bounds the transfer matrix over R_out² by the loop, but that sup holds the unordered pairs and
exceeds every budget: **that proof fails**, as does crude Gronwall (the P–Φ loop gain). **Missing:** a certified bound
on ordered pairs along the family, e.g. F′ flows on a grid of c with a Lipschitz step (about e^{10⁶δ} per step δ:
order 10² flows, my estimate) and J1's real-axis bound at large c; budget against growth says it should close
(*conjecture*). **(c)** J1's H2 is real-axis and cannot take its value from F′. B7 with C_E from the gap's x′_Φ(u\*)
gives ln n₀ = 89.20, 89.85, 90.35, 90.85 for D, A, B, C; with F′ to u₁ = 0.00929296 plus the fast kernel (an estimate)
77.95, 77.80, 77.65 for A, B, C: under 1 below D's 78.5.

## 3. Lemma C and the G5 split

**Lemma C: correct.** Y⁺ is analytic in (z, Y, p) where |C − 1| < ½, z ≠ 0. Let s\*(p) be the largest s with Y⁺(·; p)
on γ′[0, s] and n|W| ≤ 2xm. F′'s proof gives n|W| ≤ xm there, a compact set in the field's domain, so the solution
passes s\*(p) unless it is the end; for each p, hence for K; analyticity in p is the ODE's.
**G5 split: correct.** G5 = κ_V L_J ε ∫ x(z) dz/z² over [z₁, u\*], x = x_B5 on [z₁, s₀], x_gap on (s₀, u\*]. The
integral is κ_V L_J ε [x_B5 (1/z₁ − 1/s₀) + x_gap (1/s₀ − 1/u\*)] ≤ κ_V L_J ε (x_B5/z₁ + x_gap/s₀), the note's bound;
at L₀, bound and integral: 1.709×10⁻⁵, 1.607×10⁻⁵ (B); 5.17×10⁻⁴, 2.21×10⁻⁴ (C). Uniform in p: amplitudes and L_J are
sups over the p-box.

## 4. The second implementation (`b1_ustar_rev.py`: exit 0, 95 checks; not interval arithmetic)

| chain | B7 n₀ mine; record | ln C₇ mine; record | r_tot at L₀, split: mine = author's log | closes from, written / split |
|---|---|---|---|---|
| D | 78.1; 78.1 | 56.8326; 56.8329 | 0.418415 | 61.5 / 55.5 |
| A | 72.15; 72.15 | 50.8530; 50.8533 | 0.493504 (written 0.857191) | 73.0 / 56.0 |
| B | 67.1; 67.1 | 45.8188; 45.8190 | 0.615848 | 84.0 / 57.5 |
| C | 64.8; 64.8 | 43.4768; 43.4770 | 0.707926 | 90.5 / 60.0 |

C_E matches to 10⁻⁹; ‖J(X)⁻¹‖, min|J_D| differ by 3×10⁻⁴ (exact intervals against arb's balls). **Controls** (exit 1 =
caught; unmutated 0): `--mutate=eps` (ε_flow halved) 1; `--mutate=gap` (a cell removed) 1, 47 points uncovered;
`--mutate=g5` (x_B5 → the largest) 1.

## 5. Found, not fixed; not done; shared

1. `jscan` (so the note's "split closes from") uses x_B5 = 339 088.7286 (Z = 0.0089, L₀ = 79.55), not each chain's (D
   407 576); I reproduce it to 10⁻¹² only with it. With the chain's own, A closes from 56.5, B from 58.0, below L₀: no
   effect on n₀. `b5_jump --cont`'s test u\* ≤ Z_c ≤ cover is trivial on path records.
2. Not done: Lemma 3, the enclosures, Lemma Π, J1's harmonic counts, Lemma P's ‖ℓ̃‖ (from `ift`), (M), a chain rerun.
   **Shared:** the records, the formulas of J1 §4–6 and B_chain 8.3 with their counts, b5_numeric's series. **Not
   shared:** arithmetic, geometry, the B7 scan, Krawczyk, the inverse.
