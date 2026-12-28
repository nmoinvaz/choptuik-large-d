# The ends of the new box and its light cone (#89)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, 2026-12-28. Status words as in
[AGENTS.md](../AGENTS.md). Nothing here says a result is new. Code: `solver/inner_conv/far_box_ends.py` (part A, the
joins) and `solver/inner_conv/far_box_cone.py` (part B, the light cone). The box is e = 1/(D − 2) in [1/173, 1/98], D
from 100 to 175, certified by the other agent's `far_box_*.py` ([A_far_box.md](A_far_box.md)). Its center polynomial and
its radius do not exist yet, so **no join and no cone bound is claimed for the box**. What exists is the arithmetic,
tested on the centers at hand.

## 0. Verdict

- Both ends can join with the numbers at hand, and the rule of [A_far_box.md](A_far_box.md) 5.6 is too strict for one of
  them. That rule asks the new ball to lie inside the old *proof's* ball, radius r_old. The old proofs are unique in a
  much larger ball (section 1), and the join needs only that (section 2). At e = 1/98 the new radius may be up to
  4.75×10⁻¹⁴ instead of 1.449×10⁻¹⁵; at 1/173 up to 6.95×10⁻¹⁴ (with the test centers of section 3). With the rule as
  written and the settled ρ = 41/1024, the D 100 end fails for the box's expected radius of about 2×10⁻¹⁵, because (a)
  of 5.6 needs ρ_old ≥ ρ_new and 1/25 < 41/1024.
- A join is a consistency check, not a margin. If both proofs are right, the two centers are within about κ r_new +
  r_old of each other and the test passes with room to spare. It fails when the two proofs are about different
  solutions, when a center file is not the proof's, or when the two norms are not comparable. Section 3 shows each of
  those failing.
- The light cone needs only the new radius (section 4). Its test is `cone_range.py`'s, run on pieces of e with the
  center as a polynomial on a ball of e.

## 1. How large a ball each old proof is unique in (*proved*, given the old proofs)

Lemma 2 of [A_all.md](A_all.md) 3 gives a zero in |x − x₀| ≤ r from R + (Z − 1)r + C r²/2 < 0 and Z + C r < 1, where
|X′F″(x)(h, k)| ≤ C|h||k| on that ball. Its proof says more.

**Lemma U.** If Z < 1 and |X′F″(x)(h, k)| ≤ C′|h||k| on |x − x₀| ≤ r′ with Z + C′r′ < 1, then F has at most one zero in
|x − x₀| ≤ r′. *Proof.* Z < 1 makes X′F′(x₀) invertible, so X′ is onto and, being a finite matrix plus the identity, invertible
(the proof of Lemma 2). Zeros of F are the fixed points of G(x) = x − X′F(x). On the ball, which is convex,
|G′(x)| = |(1 − X′F′(x₀)) − ∫X′F″| ≤ Z + C′|x − x₀| ≤ Z + C′r′ < 1, so |G(x) − G(y)| ≤ (Z + C′r′)|x − y|, and two fixed
points are equal. ∎

So a zero found by any proof inside |x − x₀| ≤ r′ is the zero of Lemma 2. The old proofs state C for the radius r they
close at. C′ for a larger r′ is not the same number, and each proof's C has to be followed to r′:

| proof | norm, ρ | what C depends on | C′ at r′ |
|---|---|---|---|
| box 5 of `nk_box.py` (`data/nk_box5.json`) | ℓ¹ with ω, 41/1024 | `nk_point.curvature(r)` = min over x in [0.02, 2.5] of 2(S(x) − S(0) − xS′(0))/(x − r)², S independent of r | C′ = C ((x − r)/(x − r′))² ≤ C ((0.02 − r)/(0.02 − r′))² = C (1 + 4×10⁻¹⁰) at r′ = 4.1×10⁻¹² |
| D 100 (`data/far_weighted_join.csv`) | star, 1/25, J 90, M 33, J₀ 90, λ 0.799969 | C = a† K Z̃₂ G², K Z̃₂ bounded on the ball ‖Y‖_w + \|ω\| ≤ G r (`far_weighted_block_join.quadratic`) | K Z̃₂ again at G r′ in balls: 6900.8021 at G r = 5.2×10⁻¹⁵, 6900.8226 at 1.7×10⁻¹³ |

(The first row reads the code: x ≥ 0.02 is the least x of the loop in `curvature`, so this is *conditional* on that
reading of the code, and on the run's C being valid on the box, as A_all.md 7 says. The code read is `nk_point.py` of
commit 127a62bd8 (sha256 653ff95e8380b9cb…), the version that made box 5: it is the one named in the `code` field of
`data/nk_box5.json`, and the file in the tree now differs from it, so a later `curvature` is not what this row reads.
In the bisection r goes into C′ rounded down and r′ rounded up, since C′ falls as r rises.) The uniqueness radius is the
largest r′ with Z + C′(r′) r′ < 1, found by bisection, rounded down (`far_box_ends.py unique`):

| proof | Z | C at r | r (Lemma 2) | r′ = unique below | ratio r′/r |
|---|---|---|---|---|---|
| box 5, ℓ¹ | 0.96265 | 9.015×10⁹ | 6.035×10⁻¹³ | **4.1431×10⁻¹²** | 6.9 |
| D 100, star | 0.763451 | 3.1094×10¹² | 2.3195×10⁻¹⁵ | **7.6074×10⁻¹⁴** | 32.8 |

The task's figures, 4.15×10⁻¹² and 7.6×10⁻¹⁴, are right. Which numbers are rounded, and which are not:

- **Box 5.** `data/nk_box5.json` stores Z, C, R and r as the run printed them (Z to 4 decimals, C and r to 3 digits,
  each to nearest), and the join log in the raw-data repository prints the same ([I361-box5-win2/box5-join.log](https://github.com/nmoinvaz/choptuik-large-d-raw/blob/main/I361-box5-win2/box5-join.log):
  `Z 0.9626; |X'F''| <= 9.01e+09; r 6.03e-13 ... Z + C r = 0.9680`). The program moves each outward by half a unit of
  its last digit (Z 0.96265, C 9.015×10⁹). That gives 4.1431×10⁻¹², where the printed values give 4.1509×10⁻¹² (−0.19%).
  The unrounded Z and C exist only by running `nk_box.py join` again on `box5_join_inputs.tar.xz` of that folder.
  Nothing more is needed at the ends: the room at 1/173 is 6.9 times r_new at the box's radius.
- **D 100.** `far_weighted_join.csv` holds the doubles of rounded-up arb values (`up()` in
  `far_weighted_block_join.py`); the program moves Z and a† up by one double, takes G² from λ in balls (it equals the
  file's 5.0627166 to 10⁻¹²), and recomputes K Z̃₂ at the larger ball from `data/far_weighted_cert.csv`. Nothing else is
  read from a fuller file.
- **Both.** The ball of the old proof is in its own norm: ℓ¹ with ω at ρ = 41/1024 for box 5; for D 100 the star norm at
  ρ = 1/25 with the block J 90, M 33. `far_box_ends.py ends` refuses an old center that is not the proof's (sha256) and
  a declared ρ, J, M, J₀ or λ that is not the proof's.

## 2. The join at one end (*proved*, given the two proofs and the arithmetic below)

**Proposition J.** Let at one e the new proof give a zero x_n in B_n = {|x − x̄_n|_n ≤ r_n}, and the old proof a zero
x_o with unique contraction on B_o′ = {|x − x̄_o|_o ≤ r′} (section 1), both of the same F(·; e). Let κ be the norm of
the identity from |·|_n to |·|_o. If |x̄_n − x̄_o|_o + κ r_n ≤ r′ then x_n = x_o. *Proof.* |x_n − x̄_o|_o ≤ κ|x_n −
x̄_n|_n + |x̄_n − x̄_o|_o ≤ r′, so x_n ∈ B_o′, and the old proof's zero x_o ∈ {|x − x̄_o|_o ≤ r} ⊂ B_o′ is unique there
(Lemma U). ∎

The new ball need not be inside the old proof's own ball, and the old ball need not be inside the new one. Direction (a)
of A_far_box.md 5.6 is not needed. It is not available either when ρ_new > ρ_old: a coefficient of power p weighs
(ρ_new/ρ_old)^p more in the new norm, so the old norm does not bound the new one (a unit vector of the old ball at p ≈
6×10⁴ has a new norm of 10¹⁹, the program's `check` in far_box_join.py).

**The conversions** (κ for |·|_n → |·|_o), with |x|_* = max(|(Y_B, ω)|_w, λ‖Y_F‖_w), B = {p ≤ J, odd |μ| ≤ M} (both
signs of μ), w = (1 + (p + |μ|)/J₀)² and every coefficient scaled by ρ^p:

- *Same J₀, ρ_o ≤ ρ_n.* A coefficient scaled for ρ_o is the one scaled for ρ_n times (ρ_o/ρ_n)^p ≤ 1, so |x|_{*,ρ_o,J₀}
  ≤
  |x|_{*,ρ_n,J₀} blockwise, and κ is that of the blocks and λ alone. ω has weight 1 in both blocks.
- *Blocks.* With s_B = 1 if B_o ⊆ B_n, else 1 + λ_n⁻², and s_F = λ_n⁻² if B_n ⊆ B_o, else 1 + λ_n⁻²: κ = max(√s_B, λ_o
  √s_F). *Proved* by splitting the old block into the part inside B_n (at most 1 in the square, ω included) and the part
  inside F_n (at most λ_n⁻²), and the same for the old far part. At D 100 (new M 29 inside old M 33, λ_n = 0.8, λ_o =
  0.799969) s_B = 1 + 1/0.64, s_F = 1/0.64, κ = 1.6008 (the program's `check` finds the value of A_far_box.md 5.6
  again).
- *To ℓ¹ at the same ρ* (the end at 1/173, the old norm of box 5 is ℓ¹ with ω): κ = √(S_B² + 1) + S_F/λ with S_B² = Σ_B
  w⁻², S_F² = Σ_{all} w⁻² − S_B² (Cauchy–Schwarz on the block with ω, and on the far part); 59.154 for J 90, M 29, λ
  0.8, from `far_box_join.kappa_l1` (S_B² 510.39, S_tot² 1364.91, the sums of `review_d100_run.sums_w`).
- *ρ_n < ρ_o is refused:* the new ball is not in the old norm's ball (unit vectors at high p).
- *J₀ different is refused.* (J₀ smaller in the new proof would give a valid κ, since the weights only grow; the program
  does not take that.)

**The distance** (`dist_star`, `dist_l1`). Both centers are converted to the old norm's ρ by (ρ/ρ_c)^p (ρ_c the scale at
which the file stores its coefficients: the file's float `rho` of a `conv.py` state, as `far_weighted_cert.Center`
divides by `arb(rho0)`; the string `rho` of an `nk_point` or `nk_box` file) in balls of 200 bits, then subtracted over
the union of the keys (p, μ) of both, a missing coefficient being 0. A coefficient beyond the smaller support counts in
full. The distance is max(√(Σ_B w²|Δ|² + Δω²), λ √(Σ_F w²|Δ|²)) for the star norm and Σ|Δ| + |Δω| for ℓ¹, rounded up to
a double above the ball's upper end. The verdict is the exact rational inequality dist + κ r_new ≤ r′ (`decide`).

The coefficients below 10⁻⁴⁰ that `nk_point.pack` drops are not in the old center: the stored polynomial is the center.

## 3. What was run

Inputs (task folder `~/inboxjoin`): `c90_73r_90_100.npz` (sha256 7600ed7d…, the D 100 proof's center),
`c90_73_90_100.npz` (51bcbaeb…, the unrefined one), `box4_poly.json` (040c4cc2…), `box5_poly.json` (c67f8449…),
`D150nodes/`. All runs: python-flint 0.9.0, FLINT 3.6.0, balls of 200 bits. `box5_poly.json`'s ω coefficients are those
of `data/nk_box5.json` (the program refuses a polynomial that differs).

| run | result | exit |
|---|---|---|
| `dist` box 4 against box 5 polynomials at e = 1/198, ℓ¹, ρ 41/1024 | **4.1196×10⁻²⁵** (ball radius 1.5×10⁻³³); `data/nk_box_joins.csv` stores 4.12×10⁻²⁵ | 0 |
| `ends`, 1/98: new = old = c90_73r, r_new 2×10⁻¹⁵ | dist 1.6×10⁻⁵⁹ (0 up to the balls' radii), κ 1.6008, unique radius 7.6074×10⁻¹⁴: **holds for r_new up to 4.7523×10⁻¹⁴**; `far_box_join.py numbers` allows 1.449×10⁻¹⁵ (÷32.8) | 0 |
| `ends`, 1/98: new = c90_73, old = c90_73r | dist **4.636×10⁻¹³** in the star norm (block 4.6×10⁻¹³; ℓ¹ 1.716×10⁻¹²); needs 4.67×10⁻¹³ against 7.61×10⁻¹⁴: **FAIL**, as forecast, but 4.6 times farther than forecast | 1 |
| `ends`, 1/173: new = float64 center of `nk_point.py` at D 175 (J 76, M 31, Jc 130, Mc 71, ρ 41/1024, 23 Newton steps, \|F\| 9.6×10⁻¹⁵), old = box 5 polynomial at s = 1 | dist 3.17×10⁻¹⁴, κ 59.1542, r_new 10⁻¹⁴: **holds for r_new up to 6.95×10⁻¹⁴**. Its Δ(175) = 1.7022961956062 is the record's 1.702296195606 | 0 |
| `dist` of `nk_point.py`'s float64 center at D 100 (e = float(1/98); Δ = 1.74502648443282, `delta_all.csv`'s) against c90_73r | ℓ¹ at 41/1024: **2.52×10⁻¹⁴**; ℓ¹ at 1/25: 2.51×10⁻¹⁴; star norm of D 100: 8.05×10⁻¹⁵; with `--mutate=rho`: 28.09 | 0 |
| the same at the e of node 0 of `D150nodes/` (conv.py M 21, J 75): nk_point's center there against the node | ℓ¹ 6.2×10⁻⁵ (on the common support, p ≤ 75 and \|μ\| ≤ 21: 2.1×10⁻⁶: the M = 21 system is not the full one) | 0 |

The 1/173 line is a test of the program with a float64 center, not a join: no center of the new box exists yet. The two
lines at D 100 and D 150 compare the two formats the joins meet: a `conv.py` state (the unknowns D_(j,μ) ρ₀^j, phase Re
D_(0,1) = 0, ω last, ρ₀ = 0.05) and an `nk_point.py` center (Y_(j,μ) ρ^j, phase Y_(0,1) + Y_(0,−1) = 0, ρ = 41/1024).
With the conversion of section 2 they are the same point to 2.5×10⁻¹⁴ where both are accurate (c90_73r has M 73,
nk_point's center M_c 71), and 28 apart when ρ is mixed up. Neither the phase nor the sign of μ nor the scale of ω
differs between the formats.

Mutations of `ends` and of `check` (each exits 1 with a FAIL line):

| mutation | what it does | `ends` at 1/98 (c90_73r) | `check` |
|---|---|---|---|
| `shift` | ω of the new center moved by 10⁻¹¹ | dist 1.0×10⁻¹¹ > 7.6×10⁻¹⁴, exit 1 | exit 1 |
| `rho` | the new file's coefficients read as stored at the proof's ρ (41/1024) in place of the file's 0.05; in `check`, ρ_c/ρ in place of ρ/ρ_c | dist 2.04, exit 1 | exit 1 |
| `tail` | coefficients beyond the smaller support dropped | no effect on c90_73r against itself (same support) | exit 1 (a planted center without p > 5 against one that has it: 6.2×10⁻⁵) |
| `J0` | the new proof at J₀ 45 | REFUSED, exit 1 | exit 1 |
| `norms` | the ℓ¹ distance in place of the old proof's star norm | no effect on identical centers | exit 1 (a planted difference spread over the block: star 3.9×10⁻¹², ℓ¹ 4.0×10⁻¹¹ against a unique radius 1.2×10⁻¹¹) |
| `unique` | r of Lemma 2 in place of the uniqueness radius | needs 3.20×10⁻¹⁵ against 2.32×10⁻¹⁵, exit 1 | exit 1 |

`check` without a mutation: 24 checks, exit 0 (conversions against numpy, both distances against numpy, the tail, a toy
contraction radius against the true second zero, κ against A_far_box.md 5.6).

**What `mkcheb` and the D150 nodes show** (the box's center will be a Chebyshev polynomial of K_c terms in e of
conv.py's vectors; `far_box_ends.py mkcheb` makes one from node files, `conv_cheb` reads it). On the 13 nodes of
`D150nodes/` with all 13 terms the polynomial returns the node's own state to 3×10⁻¹⁵ to 2×10⁻¹⁴ in ℓ¹ (the rounding of
the coefficients, float64); cut at K_c = 6 terms it is 4×10⁻¹³ to 1.1×10⁻¹² from the node (the dropped terms), on a box
100 times narrower than the new one.

## 4. The light cone

### 4.1 What the theorem needs at every e

The theorem of [A_all_spacetime.md](A_all_spacetime.md) 5 is *conditional* on (H), (H₂) and e m² < ρ, and says "singular
at (0, 0)" when Y(0, ·) ≢ 0 (section 7, item 3). Proposition 3b has m = sup{c(u, θ): 0 ≤ u ≤ ρ} ≤ ‖c‖₁. For the zero
x*(e) of the new box that means, for every e in [1/173, 1/98]:

1. **e m(e)² < ρ** with ρ = 41/1024, m a bound of sup c of the true zero;
2. **Y*(0, 1) ≠ 0.** The program shows |Y*(0, 1)| ≥ |Ȳ(0, 1)| − r_t > 0. The 2.743 of A_far_box.md 4.5 is the D 100
   value of that difference; the theorem needs only a nonzero number.

The box proof gives |x*(e) − x̄(e)|_* ≤ r_new with the one radius r_new = 2R/(1 − Z) of its constants for the whole box.
Then ‖ΔY‖₁ + |Δω| ≤ κ_ℓ¹ r_new =: r_t (section 2: 59.154 at J 90, M 29, λ 0.8), and **r_t is the only input of the box
proof that the cone uses** (with the center polynomial x̄ and ρ). The four rows of
[A_finite_D_review.md](A_finite_D_review.md) 3 (the ones `cone_range.py` evaluates, *proved* by hand there) turn r_t
into ‖Δc‖₁ ≤ a(r_t) for every x in the ball, with E a free variable in a ball of radius v_ε (no continuity along a
segment), and q < 1 for the contraction of E's equation on that ball. Then m = ‖c̄‖₁ + a. At D 100, r_t = 1.373×10⁻¹³
gives a = 2.02×10⁻¹³ (A_far_weighted_block.md, section 8); for the box the program prints a at every piece.

What must hold for every e of the box, then, is: (i) the center's norms n_Y, n_Z, n_E, n_c (ℓ¹ at ρ, |f| =
Σ|f_{p,μ}|ρ^p) as bounds over e, not at the nodes; (ii) E's contraction (q < 1) at the center and on the ball; (iii)
a(r_t) from the rows at those norms; (iv) e (n_c + a)² < ρ; (v) |Ȳ_{0,1}| − r_t > 0. Each row is a polynomial with
nonnegative coefficients in e, e₁ = e/(1 − e) and the norms, so a vector that passes at the upper end of an interval of
e passes on all of it (`cone_range.py`, A_finite_D.md 6).

### 4.2 The computation (`far_box_cone.py run`)

The center is a polynomial in e (nk_box.py's poly.json layout: Chebyshev coefficients in s = (2e − A − B)/(B − A) of ω
and of Y_{p,μ} ρ^p, ρ = 41/1024; `topoly` writes one from `mkcheb`'s conv_cheb file, `nkpoly` one through `nk_point.py`
centers). The box is cut in pieces [e_a, e_b]. On a piece `cone_range.certify_interval` evaluates the center on the ball
of e (the Chebyshev recurrence in balls of 100 bits, so the center is a polynomial on the piece and not a value at its
nodes), builds c, Z, P, E power by power in a window of 100 powers and 64 harmonics with the norm of what the window
leaves out, contracts E (q), and applies the rows at r_t. The program cuts every piece that does not close in two, up to
a depth, and prints how many pieces it took. It exits 0 only if every piece closes (e m² < ρ, |Y(0, 1)| > 0, q < 1), the
pieces cover the box exactly (Fractions), and the center solves the selection equation Y = A_e(cZ) to 10⁻⁵ at three
interior points (the defect of a wrong polynomial, `cone_range.py defect`).

Acceptance: on box 5 (`box5_poly.json`, box [1/198, 1/173], 32 pieces, r_t = 6.09×10⁻¹³ = 1.01 × the radius of the join
log) it reproduces the stored row of A_finite_D.md 6 and `data/cone_range.csv`: largest m 1.5178264 (1.51783), largest e
m² 1.3273×10⁻² (1.32731×10⁻²) at e = 0.005758 to 0.005780, ρ/(e m²) ≥ 3.0166 (3.016), least |Y(0, 1)| 2.7314 (2.7314),
every piece closing up to r_t = 4.76×10⁻² (0.047), defect 6.6×10⁻¹² (exit 0, log `cone_box5.log`).

### 4.3 A test polynomial through centers at D 100 to 175, and the run over the box

The box's own center does not exist, so the run is on a stand-in: `nk_point.py` solved (float64 goal, |F| ≤ 10⁻¹⁴, J 76,
M 31, Jc 130, Mc 71, M₂ 161, ρ = 41/1024, each started from a neighboring one, from the D = ∞ center
`centre_sol1_inf130.json` through D 300, 250, 200 and 175) the centers at the 7 Chebyshev nodes of [1/173, 1/98] (D
100.54, 104.87, 113.71, 127.12, 144.20, 161.67, 173.36), and `far_box_cone.py nkpoly` interpolates them in balls (200
bits; the nodes are the dyadic nodes of `nk_box.py`). The Chebyshev coefficients of ω fall by about 1/80 per degree
(3.6, 4.5×10⁻², 4.9×10⁻⁴, 6.0×10⁻⁶, 7.9×10⁻⁸, 1.1×10⁻⁹, 1.6×10⁻¹¹), and the selection equation holds for the polynomial
at three interior points to 1.2×10⁻¹¹. It is a center of the box to that accuracy, *numerical evidence* since its nodes
are float64, and it is not the box's center.

`far_box_cone.py run test_poly7.json --box=1/173,1/98 --rnew=1e-14` (r_t = κ_ℓ¹ r_new = 59.1542 × 10⁻¹⁴ = 5.9154×10⁻¹³;
the box's expected r_new is 2×10⁻¹⁵ at D 100 and about 10⁻¹⁴ at D 175; all at 100 bits, windows 100 powers and 64
harmonics):

| start | pieces that close | largest m | largest e m² | ρ/(e m²) | least \|Y(0, 1)\| | largest \|Δc\|₁ | closes up to r_t | defect |
|---|---|---|---|---|---|---|---|---|
| 1 piece, cut where it fails | **3** (one cut, then one more) | 1.6155325 | 0.024571706 (e in [0.009098, 0.010204]) | 1.6295 | 2.7331545 | 4.8×10⁻¹² | 9.5×10⁻³ | 1.2×10⁻¹¹ |
| 16 equal pieces | 16 (none cut) | 1.5264854 | 0.023351411 (e in [0.0099276, 0.0102041]) | 1.7146 | 2.7331552 | 3.2×10⁻¹² | 1.4×10⁻² | 1.2×10⁻¹¹ |

Both exit 0. The pieces are cut because the rows do not close on a wide ball of e (`certify_interval` returns no result
for the whole box and for its upper half: the fields' norms on such a ball are too wide for q < 1), not because e m²
reaches ρ. The lower half closes with e m² = 0.0209. The largest e m² is at the D 100 end, and the least margin is ρ/(e
m²) = 1.63. The test closes for any ball up to r_t = 9.5×10⁻³ (r_new = 1.6×10⁻⁴, ten thousand times the expected
radius), so the cone does not constrain the box's radius. |Y(0, 1)| is 2.733 (the D 100 value of A_far_weighted_block.md
is 2.743 at its center, from a slightly different center and ball). Logs: `cone_test7.log`, `cone_test7_sub1.log` in the
raw-data folder. The D 100 row of A_far_weighted_block.md, e m² = 0.022935 for the D 100 proof's own ball, is the same
quantity at one e.

The margin of 1.63 over the box means that a center that differs from the stand-in by much less than 1 (in the sense of
m, which moves by a few 10⁻³ over a ball of 10⁻²) leaves the verdict as it is. The verdict for the box's own center is a
new run.

### 4.4 Planted faults

`far_box_cone.py check POLY.json` plants two centers and refuses both, then exits 0. The planted centers read the
coefficients of box 5's polynomial at a planted ρ′ (the same numbers, another scale: another center), tuned by
bisection:

- *The ball's part.* At e = 1/98 and r_t = 3×10⁻³, ρ′ = 0.014883 lies between the roots of e m² = ρ′ for m = n_c
  (0.014803) and for m = n_c + a (0.014963). The honest run refuses (e m² = 0.014936); `--mutate=nochange`, which takes
  m = n_c, accepts.
- *A peak between the nodes.* Y (1 + 0.01 T₈(s)) equals the base at the 8 Chebyshev nodes of the box (T₈ has its zeros
  there) and is 1.01 times it at the box's end. The honest run, on 8 pieces, refuses two of them by the cone;
  `--mutate=nodes`, e m² at the 8 nodes only, accepts.

| command | what it does | result |
|---|---|---|
| `check` | the base accepted, the ball and the peak refused | 4 checks ok, exit 0 |
| `check --mutate=nochange` | m = n_c: the ball's part left out | the ball is accepted: 1 FAIL line, exit 1 |
| `check --mutate=nodes` | e m² at the 8 nodes only | the peak is accepted, and the ball too (the top node lies below e = 1/98): 2 FAIL lines, exit 1 |
| `run --mutate=cone` on box 5 | m times 3 | e m² 0.122 > 0.0400, "2 pieces do not close", exit 1 |
| `run --mutate=nochange` on box 5 | m = n_c | exit 0: a run alone cannot see the fault, since box 5 has room (3.0 times). Only the planted center of `check` can |

## 5. What is proved, what is computed in balls, what waits for the box

| item | status |
|---|---|
| Lemma U (uniqueness in the larger ball), Proposition J (the join), the conversions κ for star → star and star → ℓ¹ with ω, both blocks and λ | *proved* (sections 1 and 2), given Lemma 2 of A_all.md |
| the uniqueness radii 4.1431×10⁻¹² (box 5) and 7.6074×10⁻¹⁴ (D 100) | *certified* from the stored constants of each proof, in balls for D 100 and in Fractions for box 5; the box 5 constants are the printed ones moved outward, so the radius is 0.2% below what the unrounded Z and C would give. *Conditional* on the old proofs (reviewed in A_all_box5_review.md, A_far_d100_run_review.md) and on reading `curvature` as in section 1 |
| the distance of two stored centers, ρ conversion | *certified* arithmetic (200 bits); tested on box 4 against box 5 (4.12×10⁻²⁵), on c90_73r against itself and against c90_73, on a float64 center at D 175, and on planted centers |
| the join at 1/98 and 1/173 for the new box | **not made.** The new box has no center polynomial and no radius. `ends` is ready and prints the largest r_new each end allows |
| the cone bound over the box | **not made** for the box. `run` is tested on box 5 (the stored row of A_finite_D.md 6 again) and on a test polynomial through float64 centers at D 100 to 175 (4.3) |
| what the cone needs from the box proof | r_new only, with κ_ℓ¹ (59.15 at J 90, M 29, λ 0.8); and the center polynomial of ρ = 41/1024 |

What the other agent must supply before the runs: the center x̄(e) as a `conv_cheb` file (K_c coefficient vectors in
float64 or held exactly; the polynomial is the center, not the node values) with its sha256, the declared J, M, J₀, λ
and ρ of the box proof, and r_new. The call is `far_box_ends.py ends SPEC.json --rnew=R --out=FILE.json` and
`far_box_cone.py run POLY.json --box=1/173,1/98 --rnew=R --out=FILE.json`.

## 6. Things found in the files of the other agent

1. [A_far_box.md](A_far_box.md) 5.6 rule (b) asks the new ball to lie in the old *proof's* ball, radius r_old
   (2.32×10⁻¹⁵ at D 100). The old proof is unique in a ball 32.8 times larger (section 1). With the settled ρ_new =
   41/1024, (a) is not available at 1/98 (ρ_old = 1/25 < ρ_new), and (b) allows r_new ≤ 1.449×10⁻¹⁵, below the box's
   expected 2×10⁻¹⁵. The text "so (a) applies" at 1/98 holds only at equal ρ.
2. `far_box_join.py end()` compares neither J₀ nor ρ of two star norms beyond ρ_new ≥ ρ_old: J₀ 45 against 90 is
   accepted (the review's F6a). `far_box_ends.py` refuses it. `far_box_join.py numbers` still prints the 1/173 end with
   ρ_new = 1/25.
3. A_far_box.md 5.1 says "with the joins of 5.5"; they are in 5.6.
4. `data/nk_box5.json` (and 1 to 4) store Z, C, R, r rounded to nearest at 3 to 4 digits, not up. A radius of uniqueness
   needs Z and C up; `nk_box_record.py` could write them rounded up, or in full.
5. `far_weighted_block_join.py` leaves the python-flint precision at 128 bits after its imports, and `kz2_of` then
   returns None for every ball without a message (its `main` sets 200 bits). A caller that imports it must set
   `ctx.prec = 200`.
6. c90_73 is 4.64×10⁻¹³ from c90_73r in the star norm of D 100 and 1.72×10⁻¹² in ℓ¹ at ρ = 41/1024, not "about 10⁻¹³":
   it is 6 times the uniqueness radius, so it cannot serve as the D 100 center of a join.
7. The conv.py state files store `rho` as the float 0.05, and `far_weighted_cert.Center` divides by `arb(0.05)` (the
   double), not by 1/20. The two differ by 5.5×10⁻¹⁷ relative per power. `far_box_ends.py` uses the double too, so the
   proof's center and the one it measures agree; the new box's code must use the same convention for its own
   coefficients.
