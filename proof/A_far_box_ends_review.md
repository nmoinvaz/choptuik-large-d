# Review of the ends of the new box and its light cone (#89)

Independent review of [A_far_box_ends.md](A_far_box_ends.md), `solver/inner_conv/far_box_ends.py` and `far_box_cone.py`
(commit dea34b6a5), 2026-12-28. Status words as in [AGENTS.md](../AGENTS.md). I derived the statements first (section
2), then read the note. My programs are `far_box_ends_review.py` (a second implementation of the distances, the radii
and the conversions, a float64 solver of the map, single points of the cone) and `far_box_ends_faults.py` (planted
faults run through the author's programs). Nothing of the author's is edited. Every number below is in a log of
`~/outendsrev/logs` (raw output goes to the raw-data repository with the task folder) or in a command printed in the
text.

## 0. Verdict

**Yes, on five conditions. The box may use Lemma U, Proposition J and the conversions of the note as they are. It may
use `far_box_ends.py` and `far_box_cone.py` for a join or a cone bound only after changes 1 to 4 below; change 5 is a
sentence.** I found no wrong number and no wrong inequality in the note's mathematics. Every number I could recompute
came out the same (section 3). The gap is the same one everywhere: what the box proof declares (its block, λ, J₀, ρ,
radius and center file) is typed into a spec by the caller, and nothing ties it to the box proof's own record. A wrong
declaration passes, and the planted faults of section 4 show it seven times (E1 to E4, E8a, E9, C3). The smallest change
that closes it is one record file.

1. The box proof (`far_box_close.py`) writes a record with the sha256 of its center file, e-box, ρ, J, M, J₀, λ, Z, R
   and r. `far_box_ends.py ends` and `far_box_cone.py run` read the declared fields and r_new from it, refuse a center
   file whose hash differs, and take κ from the record's J, M, λ, J₀ (findings 1, 4, 5).
2. The D 100 end is anchored by a constant in the code (the sha256 of c90_73r and the stored Z, a†, λ), as box 5 is, not
   by the CSV that the program also reads its numbers from. The rows of `data/far_weighted_cert.csv` are read by center
   hash, not by name (finding 2).
3. The box 5 record is anchored in full: Z, C and r with the sha256 of `data/nk_box5.json`, and `nk_box_record.py`
   writes them rounded up (finding 3).
4. The defect check of `far_box_cone.py run` takes 2 K_c + 1 points of the box (finding 6), or the polynomial is bound
   by the hash of change 1.
5. The note's section 1 names the version of `curvature` that made box 5 (finding 7).

With the block M 33 (section 2.6) the D 100 end allows r_new up to 7.6074×10⁻¹⁴ in place of 4.7523×10⁻¹⁴, and the
rule (b) of A_far_box.md 5.6 reads r_new ≤ 2.3195×10⁻¹⁵ in place of 1.449×10⁻¹⁵. The cone's r_t moves by 4×10⁻⁵ of
itself.

## 1. Findings

Each is marked *gap* (the program or the note lacks something a claim needs), *error* (a sentence or a number is wrong)
or *remark* (true, and worth knowing).

1. **Gap: the box proof's declarations are not bound (planted faults E1 to E3).** `far_box_ends.py ends` takes J, M, λ,
   J₀, ρ and r from the spec. The same files give a pass or a fail by what is declared: at r_new = 6×10⁻¹⁴ the block M
   29 fails (κ 1.6008, need 9.6×10⁻¹⁴ against 7.607×10⁻¹⁴) and M 33 passes (κ 1.0000); λ 0.7 against 0.8 does the same
   at 7×10⁻¹⁴; r_new 2×10⁻¹⁵ against the box's 6×10⁻¹³ passes. No refusal fires in the three cases. Fix: change 1.
2. **Gap: the D 100 proof is anchored by the CSV (E4).** `old_d100()` reads Z, λ, a†, the radius and the center's sha256
   from `data/far_weighted_join.csv`, and `unique_d100` reads K Z̃₂ from `data/far_weighted_cert.csv` by the center's
   name `c90_73r_90_100.npz`. A copy of the CSV that names c90_73 (the unrefined center, 4.6×10⁻¹³ from the proof's) and
   its hash makes `ends` accept c90_73 as the D 100 proof's center, with a distance of 0. Box 5 has its hash in the code
   (`OLD_POLY5`); D 100 should too. Fix: change 2.
3. **Gap: `data/nk_box5.json` is compared only in its ω coefficients (E9).** With Z 0.8261 and C 5.66×10⁹ (box 4's)
   written into a copy, the same polynomial passes `ends` at r_new 3×10⁻¹³ where the real record fails (unique radius
   3.07×10⁻¹¹ against 4.14×10⁻¹²). The record's numbers are also rounded to nearest at 3 to 4 digits (the note's finding
   4). Fix: change 3.
4. **Gap: the new center needs no hash, and the join looks at one point (E8a).** `new_center.sha256` is optional. A
   polynomial that equals the box's center at the end and differs inside the box passes. The join is only about the end,
   so this is harmless if the cone and the box proof use the polynomial that the join read, and nothing says so. Fix:
   change 1.
5. **Gap: the cone's κ_ℓ¹ and r_new are free arguments.** `far_box_cone.py run` defaults to J 90, M 29, λ 0.8, J₀ 90 and
   takes `--rnew` from the caller, apart from `far_box_ends.py`. With the block M 33 the default gives r_t smaller by
   4.2×10⁻⁵ of itself (κ_ℓ¹ 59.1542 against 59.1567, from `m33`). The cone's margin (r_t up to 9.5×10⁻³) hides it, but a
   bound must not rest on a default. Fix: change 1.
6. **Gap: the defect check of `run` samples three points (C3).** It tests Y = A(cZ) at 1/4, 1/2 and 3/4 of the box. The
   perturbation ω + 10⁻³ (T₃/4 + T₁/2) vanishes there and is 2.3×10⁻⁴ in ω from a center at s = 0.75, where my solver
   gives |F|₁ = 1.32×10⁻³ against 3.0×10⁻¹² for the stand-in (`c3_resid.log`); `run` exits 0 on it. The threshold 10⁻⁵
   is ten orders above the box's radius. Mitigation: the cone closes up to r_t = 1.4×10⁻² (16 pieces), so a polynomial
   within 10⁻³ of the box's would give the same verdict; the check does not establish that distance either (|X′| is
   large). The cone itself needs the polynomial to be the box proof's center, so the check is the only thing that
   catches a wrong polynomial (C1 and C2 are caught by it alone: every piece closes on them). Fix: change 4.
7. **Error (low): the note's section 1 reads another version of `curvature` than the one that made box 5.** It quotes
   `C = min over x ≥ 0.02 of 2 (S(x) − S(0) − x S′(0))/(x − r)²`. Box 5 was run with nk_point.py at 127a62bd8 (sha256
   653ff95e8380b9cb, in `data/nk_box5.json`), whose `curvature` is `min over x of 4 sup(x)/(x − r)²` with sup(x) free of
   r (`git show 127a62bd8:solver/inner_conv/nk_point.py`, line 321). The current code has the first form. The conclusion
   holds for both: the r-free numerator times (x − r)⁻², so C′ ≤ C ((0.02 − r)/(0.02 − r′))² (section 2.3).
8. **Remark: the rounding direction in that factor.** The factor ((x₀ − r)/(x₀ − r′))² falls as r rises, so r must be
   rounded down in it, and `unique_box5` rounds it up (6.035×10⁻¹³). The effect is 10⁻¹³ of C, against a margin of 0.2%
   in r′. Not a defect; a sentence "every rounding outward" is not literally true there.
9. **Remark: one ℓ¹ number has no ρ.** The `ends` row of the note's section 3 gives ℓ¹ 1.716×10⁻¹² for c90_73 against
   c90_73r. It is the ℓ¹ at ρ = 1/25 (mine: 1.71554×10⁻¹²). At ρ = 41/1024 it is 1.71940×10⁻¹², which the finding 6 of
   the note rounds to 1.72×10⁻¹². Both are right.
10. **Remark: `cone_range.read_poly` keeps the last of two entries with the same (p, μ).** A poly.json with a duplicate
    is read as one coefficient by the cone program and as their sum by a solver that adds. The files `nk_box.py` and
    `topoly` write have none. My `plant_tail` refuses a duplicate.
11. **Remark: the windows of the cone leave little out, and what they leave out is bounded.** On the stand-in at e =
    1/98, the certified e m² is 0.0245717 at the windows (100 powers, 64 harmonics), 0.0245717 at (70, 44) and 0.0245793
    at (50, 30) (+3×10⁻⁴ relative), and the pieces do not close at (30, 20). So the remainders are carried (a program
    that dropped them would certify less at small windows, not more) and the 100 × 64 windows have no visible effect.
12. **Remark: wide pieces overestimate by a lot.** Plain e |c|₁² at 1/173 is 0.013254 and the certified bound of its
    piece 0.020859 (ratio 1.57); at 1/98 the ratio is 1.017 on a narrow piece and 1.070 on a wide one. The box is not
    constrained by it (ρ/(e m²) ≥ 1.63).
13. **Remark: the block M 33 and rule (b) of A_far_box.md 5.6.** With M 33 at the D 100 end, κ(new → old) is max(1,
    λ_old/λ_new) = 1 for λ_new ≥ 0.799969, and the rule (b) of 5.6 reads r_new ≤ r_old/κ = 2.3195×10⁻¹⁵, 16% above the
    box's expected 2×10⁻¹⁵. The note's finding 1 of section 6 (the rule is too strict) is true for M 29 and nearly void
    for M 33; the larger ball is still worth having (7.6×10⁻¹⁴, 33 times).

## 2. The mathematics

### 2.1 The closing condition (A.1)

Derived from Lemma 2 and then compared with the note's Lemma U and Proposition J, which agree. Lemma 2 of A_all.md 3
gives a zero in |x − x₀| ≤ r when R + (Z−1)r + C r²/2 < 0 and Z + C r < 1. The proof is a contraction of G(x) = x −
X′F(x): the ball is convex, and for two points G(x) − G(y) = ∫ (1 − X′F′(x₀) − (X′F′(x_t) − X′F′(x₀)))(x − y), so |G′| ≤
Z + C′ sup|x_t − x₀| on a ball of radius r′ on which |X′F″(x)(h, k)| ≤ C′|h||k|. **The zero is unique in every ball |x −
x₀| ≤ r′ with Z + C′(r′) r′ < 1**, with C′(r′) the constant for that ball; the proof never uses R or the inclusion of G
in the ball for uniqueness. That is Lemma U. Nothing above r′ is claimed.

For the new zero x_n to be the old one at an end: x_n must be a zero of the same F (section 2.2), in the old space, and
in the ball. My closing condition: |x̄_n − x̄_o|_o + κ r_n ≤ r′, with |·|_o the old proof's norm, κ the norm of the
identity from the new norm to the old (section 2.4), x̄_n the new center at that e. It is Proposition J of the note, and
my `far_box_ends_review.py` uses it. It is sufficient: sup over the new ball of |x − x̄_o|_o is at most the left side.
It is not necessary.

(1 − Z)/C and r′ agree to 4 digits at both ends, because C′/C = 1 + 4×10⁻¹⁰ (box 5) and 1 + 3×10⁻⁶ (D 100): box 5
(0.03735)/(9.015×10⁹) = 4.1431×10⁻¹² and D 100 0.236549/3.1094×10¹² = 7.6075×10⁻¹⁴. So the whole of the
bisection comes to r′ = (1 − Z)/C with the proof of C′/C ≤ 1 + 10⁻⁵.

### 2.2 The same map (A.2)

Unknowns: Y_(j,μ) ρʲ for odd μ of both signs, and ω; the phase condition Y_(0,1) + Y_(0,−1) = 0 (for a real Y it is
Re Y_(0,1) = 0); ω in the log-time of period Δ = 2π/ω. `nk_point.py` stores Y_(j,μ) ρʲ at ρ = 41/1024; `conv.py` states
store D_(j,μ) ρ₀ʲ at the float ρ₀ = 0.05 for odd μ > 0 with (re, im) pairs and ω last, and `far_weighted_cert.Center`
rescales to ρ = 1/25 by (r/arb(ρ₀))ʲ with the pair (a + ib at μ, a − ib at −μ). The equations are those of A_all.md 6 in
both (`fx_H`, `G_map`, `lipschitz` of far_weighted_cert.py write P = ½(Y² + e u Z²), Φ(E) = H(P + e₁ u E (P − E)),
e₁ = e/(1 − e), A_e with (1 + e(2j+1))/(2j+1+iμω)).

I did not rely on that reading. `far_box_ends_review.py resid` is a float64 solver of the map written from A_all.md 6
(FFT products, E by iteration, c by Taylor and squaring). It gives |F|₁ at ρ = 41/1024 (ℓ¹, phase included):

| center | e | \|F\|₁ | with a planted fault |
|---|---|---|---|
| c90_73r (the D 100 proof's) | 1/98 | 5.99×10⁻¹³ | ω + 10⁻⁷: 2.0×10⁻⁶; e = 1/100: 8.7×10⁻³; ρ inverted: 22 |
| box 5's polynomial at s = +1 | 1/173 | 4.84×10⁻¹³ | |

So both proofs speak about zeros of one map, with one phase, one sign convention of μ and one scale of ω, to the
accuracy of my FFT products (10⁻¹³). The sign of μ cannot be wrong without the residual or the distance being O(1)
(`--mutate=conj` conjugates the stored pairs: see section 3).

*The spaces.* New: star norm (block, λ‖far‖_w, w = (1 + (p + |μ|)/J₀)², ℓ² of the weighted coefficients, both signs of
μ) at ρ_n = 41/1024. Old at 1/98: star at ρ_o = 1/25, J₀ 90. Old at 1/173: ℓ¹ at 41/1024 with ω. With the same J₀ and
ρ_n ≥ ρ_o the new space lies in the old: a coefficient of power p weighs (ρ_n/ρ_o)ᵖ ≥ 1 more in the new norm. For the ℓ¹
space, Σ w⁻² over the lattice is finite (1364.913), so a vector of the star space has a finite ℓ¹ norm. **The two
inclusions go in the direction the join uses** (new ⊂ old). The other direction fails for ρ_n > ρ_o (unit vectors at
high p), and the program refuses ρ_n < ρ_o and J₀ differing.

### 2.3 The constant on the larger ball (A.3)

*Box 5.* C = max over the nodes of `curvature(r, ...)`, r = 2R/(1 − Z), the bound of |X′F″(x)(h, k)| over the ball of
radius r around x̄(e) for all e of the box (`nk_box.py` line 170). In the code that made it, `curvature` is
`min over x in geomspace(0.02, 2.5, 50) of 4 sup(x)/(x − r)²` (if x > 2r), where sup(x) = |X′A| k G(x), k = 1/(1 − x/ω),
bounds K(x₀ + h) for |h| ≤ x. Cauchy's estimate in two variables, on circles of radius (x − r)/2, gives |∂s∂t K(x + sh +
tk)| ≤ 4 sup(x)/(x − r)² for every point of the ball of radius r. The numerator does not depend on r. So with x* the
minimizer for r: C(r′) ≤ 4 sup(x*)/(x* − r′)² = C(r) ((x* − r)/(x* − r′))² ≤ C(r) ((0.02 − r)/(0.02 − r′))², since (x −
r)/(x − r′) falls as x rises. At r′ = 4.1×10⁻¹² the factor is 1 + 4.1×10⁻¹⁰. The current code has 2 (S(x) − S(0) − x
S′(0))/(x − r)² with the same property (finding 7). Z does not depend on r. Everything else is a field of the center.

*D 100.* C = a† K Z̃₂ G². a† is the block program's norm of |X′A|, K the product constant of the weights (K_all), G² a
function of λ alone (I recompute it: max over y of (√(y² + λ⁻²) + √(1 − y²))² = (1 + 1/λ)² for λ ≤ 1, by a grid of 2×10⁵
points and by hand: the maximum is at y = 0 or y = 1), and K Z̃₂ = 2 K q(S) S²/(S − K G r′)², q(S) = (g(S) − g(0) −
g′(0) S)/S² from the majorant g of Lemma 9 of far_weighted_cert.py, which depends on the center's fields at j = 0 (the
M_s of `far_weighted_cert.csv`) and not on r. The one place r enters is S − K G r′, so each part depends on r′ as the
note says. I found no part certified only on the smaller ball. My reimplementation of `quadratic` and of the bisection
(`far_box_ends_review.py unique`, sharing only `lemma9_g`, `lemma9_g01` and `alpha_sup` of far_weighted_cert.py) gives

| | r (Lemma 2) | K Z̃₂ at r | K Z̃₂ at r′ | C at r | C at r′ | r′ |
|---|---|---|---|---|---|---|
| D 100 | 2.3195×10⁻¹⁵ | 6900.8021 | 6900.8227 | 3.10945×10¹² | 3.10946×10¹² | **7.60741×10⁻¹⁴** |
| box 5 | 6.035×10⁻¹³ (printed + half a digit) | | | 9.015×10⁹ | +4.1×10⁻¹⁰ | **4.14309×10⁻¹²** |

The note's 6900.8021, 7.6074×10⁻¹⁴ and 4.1431×10⁻¹² are right, and its 6900.8226 differs in the last digit (I take G²
and K G r′ higher by 10⁻⁹ and 10⁻¹²). What I did not derive: Lemma 9's majorant (the note uses it as the D 100 proof
does), and that `curvature`'s numerator is a bound (reviewed in A_all_box5_review.md).

### 2.4 The conversions κ (A.4)

Four cells of the lattice for two blocks B_s, B_t: in both, in B_s only, in B_t only, in neither (the far part of both).
The source ball is |x_{B_s}|² = a₁₁ + a₁₀ + ω² ≤ 1 and λ_s² (a₀₁ + a₀₀) ≤ 1, with a_c the weighted ℓ² mass of the cell.
The target block holds the cells 11 and 01 and ω, the target far part the cells 10 and 00. So sup |x|_t = max(√(1 + [01
≠ ∅] λ_s⁻²), λ_t √([10 ≠ ∅] + λ_s⁻²)), and the cell 01 is empty iff B_t ⊆ B_s, the cell 10 iff B_s ⊆ B_t. The note's
formula (*proved*, and the same).

| conversion | κ | extremal vector | reaches | random vectors (60) |
|---|---|---|---|---|
| new M 29, λ 0.8 → old M 33, λ 0.799969 | 1.600781 | ω and the far mass λ⁻¹ placed in the cell 01 | 1.000000 of κ | at most 0.694 κ |
| new M 33, λ 0.8 → old M 33 | 1.000000 | ω, nothing else | 1.000000 | 1.000 |
| new M 33, λ 0.79 → old M 33 | 1.012619 | far mass in cell 00 | 1.000000 | 0.988 |
| new M 33 → old M 29 | 1.280625 | | 1.000000 | 0.762 |
| new J 80, M 29 → old J 90, M 33 | 1.600781 | | 1.000000 | 0.732 |
| new → ℓ¹ with ω, M 29, λ 0.8 | 59.15422 | Y = w⁻² on both parts, to p, \|μ\| 3000 | 0.9993 | |
| new → ℓ¹ with ω, M 33, λ 0.8 | 59.15670 | | 0.9993 | |

(From `far_box_ends_review.py kappa`. The ℓ¹ vector is cut at p, |μ| 3000, which costs 0.07% of κ; with the cut sums in
place of S_B², S_F² the formula equals the vector's ratio to 10⁻⁹.) The S sums by Hurwitz zeta functions: S_B²
550.066389 (M 33), 510.392854 (M 29), S_tot² 1364.912975, the note's 550.066, 510.39, 1364.913. The ρ-scaling κ ≤ 1 for
ρ_o ≤ ρ_n holds coefficient by coefficient.

### 2.5 The light cone (A.5)

*What is needed for every e of the box* (A_all_spacetime.md 0, 3 and 5): (H) and (H₂) for the true zero, which is a zero
in the ℓ¹ space (section 2.2), e m² < ρ with m ≥ sup c, and Y(0, ·) ≢ 0 for item 4 of the theorem. m ≤ ‖c‖₁ at ρ, so it
needs ‖c(x*(e))‖₁ for a zero x* with ‖ΔY‖₁ + |Δω| ≤ κ_ℓ¹ r_new = r_t. The rows of A_finite_D_review.md 3 give ‖Δc‖₁ ≤
a(r_t) with E a free variable in a ball, and |Y*(0,1)| ≥ |Ȳ(0,1)| − r_t. The uniqueness of the ray (c_x < 1) is not
needed for the theorem's items 1 to 5. The note's section 4.1 says this.

*`certify_interval` unchanged.* The center is `build_Y`: the Chebyshev recurrence in balls of e, with ω and Y as balls,
so the fields are enclosures for every e of the piece; `march` builds c, Z, P, E power by power with the norm of every
discarded part; `tails` bounds the powers beyond N by λ^−(N+1) times the norm at radius λρ (exponential majorant, the
minimum over λ in 1.05 to 1.6); `center_norms` closes E by q < 0.9 and a radius ε; `cc.verified` takes the rows at r.
The upper end of the piece is used for e (all rows increase in e). Reading `build_Y`, `march`, `tails`, `center_norms`
and `certify_interval` I found no step that is not interval-valid; the rows (`c_change_89.py`) are reviewed in
A_finite_D_review.md, and section 3 tests them. The windows: finding 11. Single points: section 3.

### 2.6 What the block M 33 changes

| quantity | M 29 | M 33 |
|---|---|---|
| κ(new → old) at 1/98, λ_new 0.8 | 1.600781 | 1.000000 |
| largest r_new at 1/98, distance 0 | 4.7523×10⁻¹⁴ | 7.6074×10⁻¹⁴ |
| rule (b) of A_far_box.md 5.6 | 1.4490×10⁻¹⁵ | 2.3195×10⁻¹⁵ |
| κ_ℓ¹ at 1/173 and for the cone | 59.15422 | 59.15670 |
| largest r_new at 1/173, distance 3.17×10⁻¹⁴ | 6.9503×10⁻¹⁴ | 6.9500×10⁻¹⁴ |
| r_t at r_new 10⁻¹⁴ | 5.91542×10⁻¹³ | 5.91567×10⁻¹³ |

(`far_box_ends_review.py m33`, log `m33.log`.) With M 33 the κ at 1/98 is 1 as long as λ_new ≥ 0.799969; at λ_new 0.79
it is 1.0126, at 0.75 1.0666. The new center must reach M 33 (the program refuses one that does not).

## 3. My programs

`far_box_ends_review.py` imports nothing from `far_box_ends.py`, `far_box_join.py` or `far_weighted_block_join.py`. It
uses mpmath at 60 digits for the distances (not directed rounding), numpy and scipy for the solver, and `lemma9_*` of
far_weighted_cert.py for K Z̃₂. The cone commands `cert` and `ball` call `cone_range.py`, the code under test.

| command | result (the note's number) |
|---|---|
| box 4 against box 5 at e = 1/198, ℓ¹ at 41/1024 | 4.11957×10⁻²⁵ (the note: 4.12×10⁻²⁵, the program's 4.1196×10⁻²⁵) |
| c90_73r against itself, star norm of D 100 | 0 |
| c90_73 against c90_73r, star norm of D 100 | 4.63649×10⁻¹³ (block 4.6365×10⁻¹³, far part 4.1×10⁻¹⁸) (4.636×10⁻¹³); ℓ¹ at 1/25: 1.71554×10⁻¹² (1.716); ℓ¹ at 41/1024: 1.71940×10⁻¹² |
| nk_point's D 100 center against c90_73r | ℓ¹ 2.51832×10⁻¹⁴ (2.52); star norm of D 100 8.0488×10⁻¹⁵ (8.05) |
| nk_point's D 175 center against box 5 at 1/173, ℓ¹ | 3.17408×10⁻¹⁴ (3.17) |
| box 5's polynomial: Δ at 1/173 and 1/198 | 1.70229619560619 (1.702296195606 ± 4.68×10⁻¹³), 1.6950887524622 (1.695088752462 ± 4.72×10⁻¹³): the polynomial is box 5's and s = +1 is e = 1/173 |
| radii of uniqueness | 4.14309×10⁻¹² and 7.60741×10⁻¹⁴ |

*Single points of the cone* (`cert`, the stand-in `test_poly7.json`, sha256 a479558e…, r_t 6×10⁻¹³): plain evaluation of
e ‖c‖₁² by my solver against the certified e m² of the piece of the author's 3-piece run that holds the point.

| e | D | plain e \|c\|₁² | max c (plain) | certified e m² on the piece | ratio |
|---|---|---|---|---|---|
| 1/98 | 100 | 0.0229619 | 1.20743 | 0.0245717 on [0.009098, 0.010204] | 1.070 |
| 1/123 | 125 | 0.0184512 | 1.20670 | 0.0219881 on [0.007992, 0.009098] | 1.192 |
| 1/173 | 175 | 0.0132538 | 1.20578 | 0.0208592 on [0.005780, 0.007992] | 1.574 |

Each plain value is below its certified one, and below the 16-piece run's 0.0233529 (mine at r_t 6×10⁻¹³; the author's
0.0233514 at 5.9×10⁻¹³). The D 100 proof's own value is 0.0229347 (ℓ¹ at ρ = 1/25, `far_weighted_join.csv`), mine
0.0229619 (at 41/1024, a different polynomial): within 0.2%. The true sup c is 1.207, so e (sup c)² = 0.0149 and the
cone has a margin of 2.7 in the theorem's own quantity.

*The change of c inside the ball* (`ball`, e = 1/98): the certificate allows |Δc|₁ ≤ a = 4.706×10⁻⁶ at r_t = 10⁻⁶; my
solver gives at most 1.42×10⁻⁷ (Y_(0,1) moved in the imaginary direction). The same at r_t 10⁻⁴ (a = 4.723×10⁻⁴, mine at
most 1.42×10⁻⁵) and 10⁻³ (4.884×10⁻³, 1.42×10⁻⁴): a ≈ 4.7 r_t against a slope of 0.142 in the directions tried (Y_(0,±1)
real and imaginary, ω, a random vector to p 20, one coefficient at p 3, μ 71). The worst single coefficient
(`ballscan`, r = 10⁻⁵: p ≤ 4 and μ ≤ 11, then p = 0 and μ ≤ 71, both phases) has slope 0.1698 and 0.1699:
the slope saturates near 0.17 and the certificate allows 4.7, 28 times as much.

*Mutations* of `far_box_ends_review.py check --fast` (exit codes from `run_mut.sh`, log `codes.txt`):

| mutation | what it breaks | FAIL lines | exit |
|---|---|---|---|
| none (with `--poly`) | | 16 checks ok | 0 |
| `shift` | ω of the new center moved by 10⁻¹¹ | self-distance 1.0×10⁻¹¹ ≠ 0; c90_73 distance 1.03×10⁻¹¹ | 1 |
| `rho` | ρ conversion inverted | c90_73 distance 4.7×10⁻⁵; \|F\|₁ of c90_73r 22.4 | 1 |
| `kappa` | κ set to 1 | κ(M 29 → M 33) 1.00000 against 1.6008 | 1 |
| `weights` | weight exponent 1 for 2 | star distance 4.557×10⁻¹³ against 4.636×10⁻¹³ | 1 |
| `conj` | stored pairs conjugated | \|F\|₁ of c90_73r 20.2 (the distances cannot see it: both centers are conjugated) | 1 |
| `unique` | Lemma 2's r for box 5, G² = 1 + 1/λ² for D 100 | radii 6.035×10⁻¹³ and 1.503×10⁻¹³ | 1 |
| `solver` | A_e dropped from F | \|F\|₁ 77.9 and 82.4 | 1 |
| `cone` (with `--poly`) | ‖c‖₁ halved | e m² at D 100 0.00574 against 0.022935 | 1 |

`far_box_ends_faults.py run --mutate=baseline` (the baseline's ω moved by 10⁻⁹) and `--mutate=expect` (every expectation
flipped) exit 1 as well, with FAIL lines (`faults_baseline.log`, `faults_expect.log`).

*Windows and tails of the cone* (`cert`, e = 1/98): certified e m² on its piece is 0.0245717 at (100 powers, 64
harmonics), 0.0245717 at (70, 44), 0.0245793 at (50, 30), and no piece closes at (30, 20). A coefficient planted outside
the program's windows: Y_(5, ±73) = 10⁻⁴ (harmonic beyond 64) moves my plain |c|₁ by +6.5×10⁻⁶ and the certified nc by
+9.8×10⁻⁵ (the certified value stays above); Y_(140, ±65) = 10⁻⁴ makes no piece close (the contraction of E or the rows
fail). Plants at (105, ±65) and (5, ±69) hit coefficients the polynomial already has (see finding 10) and are not clean.
The program refuses what it cannot bound.

## 4. Planted faults against the author's programs

`far_box_ends_faults.py run` makes each fault in a copy of `solver/inner_conv` made of links (the record can be changed
in the copy only) and runs the author's program on it; "caught" means exit 1. Baseline (c90_73r against itself, M 29,
r_new 2×10⁻¹⁵): exit 0, κ 1.6008, holds for r_new up to 4.7523×10⁻¹⁴. `--mutate=baseline` (ω of the new center moved by
10⁻⁹) makes the baseline fail, `--mutate=expect` flips the expected outcomes: both exit 1.

| fault | author's program | what decides |
|---|---|---|
| E1 block M 33 declared where the box used M 29 (r_new 6×10⁻¹⁴) | **not caught** | κ 1.6008 against 1.0 |
| E2 λ 0.8 declared where the box used 0.7 (r_new 7×10⁻¹⁴, M 33) | **not caught** | κ 1.0 against 1.143 |
| E3 r_new 2×10⁻¹⁵ declared where the radius is 6×10⁻¹³ | **not caught** | the radius is the caller's |
| E4 the CSV names c90_73 and its hash | **not caught** | the CSV is the anchor |
| E5 center of another solution (ω 4.2) | caught | distance 0.60 |
| E6 e = 1/100 at the D 100 end | caught | the state's own e is checked |
| E7a polynomial read with the odd terms reversed ([−1, 1] reversed) | caught | distance 2×10⁻³ |
| E7b box given in D in place of e | caught | REFUSED: e outside [100, 175] |
| E7c box declared [1/173, 1/100] for a polynomial of [1/173, 1/98] | caught | REFUSED |
| E8a a polynomial equal to the box's at the end, another inside | **not caught** | only the end is read |
| E8b the same with a wrong sha256 in the spec | caught | REFUSED |
| E9 `nk_box5.json` with box 4's Z and C | **not caught** | only ω coefficients compared |
| C1 cone: polynomial with odd terms reversed | caught | defect 9.7×10⁻², although every piece closes (e m² 0.02356) |
| C2 cone: box declared [1/173, 1/100] | caught | defect 6.6×10⁻³, every piece closes |
| C3 cone: ω + 10⁻³ (T₃/4 + T₁/2), zero at the defect's three points | **not caught** | defect 1.2×10⁻¹¹ at the three points; \|F\|₁ 1.3×10⁻³ at s = 0.75 |

The task's examples: *a center of solution 2* is E5 (a planted stand-in: no solution-2 center at D 100 exists in the
folders); *a polynomial in the wrong variable or [−1, 1] reversed* are E7a to c and C1; *a wrong e at the end* is E6,
E7c and C2; *a block M 33 declared as 29* is E1 (the other way round: the declaration decides); *a hash that fits but a
record from another run* is E4 and E9.

## 5. What I did not do

- The joins and the cone for the box itself: it has no center and no radius.
- A derivation of Lemma 9's majorant `lemma9_g` and of `nk_point.grow`: used as the proofs use them.
- A rigorous (directed-rounding) version of my distances: mpmath at 60 digits, repeated at 90 in none of the runs; the
  differences between the programs are below 10⁻⁴ relative everywhere I compared.
- A solver of the map in extended precision: my residuals are limited by the FFT to 10⁻¹³.
- A test of the cone on the box's own polynomial, and of the plain evaluation at points inside the pieces of a finer
  run.
