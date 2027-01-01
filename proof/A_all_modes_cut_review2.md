# A_all_modes_cut_review2: a second review of the closing lemmas of solution 2's mode count (#361, P13)

Written by Claude under Nathan Moinvaziri's direction. It reviews sections 7 and 9 to 12 of
[A_all_modes_cut.md](A_all_modes_cut.md) (Lemma D, Lemma H2x, Lemma Ω, Lemma E, H1) and the float64 code they feed,
which I did not write. Code: `solver/inner_conv/review_ball_close.py` (own ball arithmetic, python-flint 0.9.0, FLINT
3.6.0); data `solver/inner_conv/data/review_ball_close_h2x.csv`. The final run in balls is checked against its logs in
[A_all_modes_cut_review3.md](A_all_modes_cut_review3.md) (14.2), not rerun. I read the whole note once before writing my
own derivations, so they are not blind; where I reached a step on my own the text says so.

**Since this review.** The ball run closed at J = 80, N = 101 (left side 3.154×10⁻³, five outside), the identification
is Lemma I of [A_all_modes_cut.md](A_all_modes_cut.md) (13), and the counts there are *certified*. The conditions of
section 8 are met as that note's table (15) says.

**Verdict.** Every new lemma is true as stated and the proofs hold, with four gaps that do not touch the lemmas' truth:
H1's theorem numbers and its Hölder hypothesis (§6), the identification of the multipliers with the growing modes, which
no note proves (§7), where the two multipliers that are not exact modes lie (§7), and a field truncation that is
documented only in a code comment (§5). Two findings change the state of the count.

* **Lemma H2x is not needed.** The weight e^(0.2 (a + 1)) in `tail_terms`' `ga` (the author's open item) is
  conservative: the tail–tail block has flat layer weights, so no weight belongs there (§3). With the weight dropped and
  the certificate's flat r_t at every power, the float64 pipeline at J = 80, N = 101 gives the author's row to every
  printed digit: left side 2.463035e-3, five outside. The conditional on `h2x` goes away.
* **The constants of H2x are confirmed in balls** (θ_hh, θ_low, the plain θ and the self-map): they agree with the
  note's float64 table to 3 or 4 digits, and my s is 2.35 times smaller at x = 1.25, J = 110 (the note's float64
  allowances are generous). So even kept, H2x is not conditional on float64 any more.

If the separate agent's run closes and the items of §8 are done, the count of five multipliers outside |z| = e^(−0.1π/ω)
may carry **certified**, with the trusted code named in §8. The step to "five growing modes of the physical problem"
needs the identification of §7 (*proved* here as a sketch, to be written into the note) and, for finite D, Theorem M.

| item | verdict | where |
|---|---|---|
| Lemma D (the true fields enter only through the plain r_t) | **fine**; planted truth reaches 86% of the bound | §2 |
| Lemma H2x, statement and proof | **fine**; balls confirm θ_hh < 1 at x and at 1, and s | §3 |
| the weight on the sequence index (`ga`) | **decided: conservative, not needed**; makes H2x unnecessary | §3 |
| Lemma Ω and a_Ω, units, constant | **fine**; bound 2×10⁵ above the true value at J = 20; sharp for the explicit 1/ω | §4 |
| "head block convex in u, d moves the other way" | **fine**, and not used by the proof (Weyl with the interval is) | §4 |
| Lemma E (recursion, start, hand-over) | **fine**; every value is at or above my ball sums to power 300 | §5 |
| ball fields cropped at \|μ\| = 215 with no remainder; `TRUNC` = 1000 | **unclear**, then **fine**: my remainders are 1e-34 against an allowance of 3e-25 | §5 |
| H1: theorem numbers; Hölder in θ; γ finite for the true solution | **gap**: numbers *(unverified)* in the note; a shorter proof is given | §6 |
| the identification of the eigenvalues of M with the modes, with multiplicity | **gap**: stated in A_all_modes_second.md §3 and listed there as "quoted, not proved"; **proved here (sketch)** | §7 |
| "three growing modes": the count outside r does not locate the two non-exact multipliers | **gap**: a second radius in (1, 2.113) with count 4 | §7 |
| r_t = 1.37e-20 and the join | **unchecked input**: the log `point_160.log` is not in the raw clone I have | §2 |
| §10.4's remark "the part beyond 800 is e^(−18) of the first" | **unclear**: 0.0231 × 653 = 15.1 from the envelope's start, 18.5 from power 0 | §3 |

## 1. Order of work

`own.md` (in my output folder, not in the repository) holds my derivations. For Lemma D, the steps (a) to (d) of H2x,
Lemma E and the monodromy derivative I reached the note's formulas, with two differences: my bound for |B_ω* − B_ω̄| is
half the note's (|μ| / (a² + μ²ω²) ≤ 1 / (2aω)), and the note's convexity remark is not needed. I did not reach, before
reading, the weight on `ga` (found in §3 by looking at which columns a Gershgorin row of the tail covers) or the
identification proof (§7).

## 2. Lemma D, place by place

The norm of the certificate is Σ|f_(j,μ)| ρ^j plus |ω|: `Fld.norm` is `total(moduli(...)) + s.e` (`nk_fixed.py:53`) and
A_all.md says "the norm |x| is a sum over coefficients" (line 74). The unknown of `nk_point.py` is (Y, ω); c is
eliminated. So the premise of Lemma D, Σ_μ |Y* − Ȳ|_(j,μ) ρ^j ≤ r_t at every power and |ω* − ω̄| ≤ r_t, is what the
certificate gives. The claim that the nk_second (ρ = 1/48) κ weights act only on c is irrelevant at ρ = 1/36. r_t =
1.37×10⁻²⁰ itself is taken from A_all_second_nk.md §8; the log of that run (`I361-second-dh370`, `point_160.log`) is not
in the raw clone here, so I did not re-check the number, and the join of the two certificates is *unreviewed* by me.

| where the true solution enters | what carries it | weight on a difference? |
|---|---|---|
| entries of the head (layers ≤ 128) | `slack_matrices` = `entries_delta` of the sequences s⁰ and Dl, plus Ω | none: Dl is plain, and the centre's s⁰ |
| harmonics of the centre beyond N | B_Δ(N) = min over σ of e^(−σ(N+1)) entries(s^σ), the centre only | σ on the centre's coefficients |
| coupling head to tail (the entry k_J ← h_(J+1) and `Hm`, `ent`) | c_0 = 1 exactly; the rest from `tot` = centre + Dl, times scalar weights e^(a (J_c − min(j′, J_c))) on head columns | scalar only |
| Gershgorin d of the tail block | `Rh`, `Rk` from `tot` | **`ga` weights Dl^G by e^(0.2 (a + 1))**: Dl^G contains Dc ∗ DZ, so the weight lands on both factors of a product of differences |
| ε_th, ε_tt | F(π) from the profile, whose allowance has `slk` and `slo` entries times scalar weights | scalar only |
| the count | M̃_J ⊕ 0 against the true M; E = M − M₀ bounded blockwise | none |

So the row of d is exactly the "product of two differences with a weight on both" the task warns of; the author met it
and answered with H2x. §3 shows the weight was never needed.

*Planted truth* (`dplant`): Y′ = Y + d with Σ|d| = r − domega on one coefficient (real, row j₀, harmonic 1), ω′ = ω +
domega, r = 10⁻⁶, head J = 30, harmonics 60; the fields of (Y′, ω′) by `mode_second.fields` (B_ω′ in Z), the head matrix
at seven values of θ, every entry, against S/ω_lo + (B + D) domega/ω_lo², S = `slack_matrices` of the flat per-power
radius r.

| case | largest true change / bound |
|---|---|
| all of the budget on Y_(0,1) | 0.856 |
| rows 1, 2, 4, 8, 16, 30 | 0.37, 0.26, 0.20, 0.18, 0.23, 0.27 |
| random on all rows and harmonics | 2.5e-4 |
| ω alone (domega = r), off the diagonal | 1.000 (the explicit 1/ω is attained: the bound is sharp) |

The bound holds in every case and is within 17% of the truth where it can be attained. `--mutate=shrink` (S/100) gives
85.6 and exit 1; `--mutate=noomega` fails at the diagonal (exit 1).

## 3. Lemma H2x, and the weight on the sequence index

**Constants in balls** (`fields`, `h2x`). My code computes c, W, Z, G of the centre in balls to power 300 with all
harmonics up to 270 kept and every dropped part carried as an ℓ¹ remainder, and the majorants of Y beyond power 300 at
the weight y = 1.12 x (Σ_(j>JE) f_j x^j ≤ (x/y)^(JE+1) f_maj(y), f_maj from exp(ρ/4 ∫Y_maj²)). From these `h2x`
evaluates the constants of the note's formulas (the steps (a) to (d) are as I derived them) and checks the self-map θ_hh
s + θ_low s_l + F ≤ s in balls at one s.

| x | J | θ_hh (note) | θ_hh (balls) | θ_hh at x = 1 (balls) | s (note) | s (balls) | J* (balls) |
|---|---|---|---|---|---|---|---|
| 1.23 | 110 | 0.8089 | 0.80889 | 0.49807 | 1.54e-7 | 6.78e-8 | 141.2 |
| 1.25 | 100 | 0.9911 | 0.99027 | 0.55069 | 2.07e-5 | 3.88e-6 | 149.1 |
| 1.25 | 110 | 0.8822 | 0.88212 | 0.49807 | 2.17e-6 | 9.23e-7 | 142.7 |
| 1.25 | 120 | 0.7952 | 0.79516 | 0.45461 | 4.22e-6 | 3.50e-6 | 148.7 |
| 1.25 | 150 | 0.6532 | 0.65309 | 0.36175 | 1.39e-3 | 1.39e-3 | 175.5 |

(`data/review_ball_close_h2x.csv` has the 12 rows x = 1.23 and 1.25, J = 100 to 150.) θ_low at x = 1.25, J = 110: 160.84
against the note's 161. The note's s is the larger everywhere, as it must be for upper bounds; its J* = 146.5 is above
mine (142.7), so the envelope `--h2env=147:1:0.2231` is valid. x = 1.3 gives θ_hh = 1.18: no ball (control, exit 1).
`--mutate=nogain` (the factor 1/(2J + 1) dropped) and `--mutate=smalls` (s/10) both exit 1.

What the balls do not cover: the stored Y (hi + lo double-double) is taken exact; ω to 50 digits; r_t = 1.37e-20 is an
input.

**The weight on the sequence index.** `tail_terms` (`mode_tail.py:146`) takes

    ga[jj] = Σ_(a < jj) G_a e^(a_f (a + 1)) / (jj − a),

the sum over the columns of the Gershgorin row jj of the tail block, with the weight on the index a of G only: Y carries
none (`Yw`). The weights of the profile are e^(a(θ) min(j, J_c)) with J_c = J + 1 ≤ J_M = 128. For a row jj > J_M and a
column j′ > J_M both weights are e^(a J_c): the weighted entry is the entry. So no weight is needed on the tail–tail
block at all. The columns j′ ≤ J_M that the sum also runs over are not in that block (their coupling is in `Hm`/`Dl`,
with the right scalar weights), so the sum over them only over-counts. The weight is conservative. It is not even the
right weight for those columns (it would need e^(a_f (d − a)) on Y too), which confirms it was not meant as one. The
neighbouring sums `wa` and `Cu`, over the same columns, carry no weight (`wlm`, `wpm` are ones), so `ga` is also
inconsistent with its own row.

*Check* (`tailw`, `flatrun`; J = 80, a_f = 0.2, certificate r_t flat at every power):

| slack series | Gershgorin d with the weight | d without it | tail sound |
|---|---|---|---|
| flat r_t, all powers | 3.02e+50 | −16.2269 | with: no; without: yes |
| envelope 147:1:0.2231 | −16.1178 | −16.2269 | both |

And the whole float64 pipeline with the weight dropped and flat r_t (`flatrun`: `logprofile`, `run`, J = 80, N = 101, K
= 400, the author's other flags): ε_th 9.335e-4, a₁ 1.2275e-3, a_Δ 1.2217e-4, a_dat 1.1067e-3, a_Ω 4.132e-6, left side
**2.463035e-3**, 5 outside, tail sound. That is the author's `data/mode_cut_h2plain.csv` row (80, 101) in every printed
digit (`h2plain_env147`). `flatrun --mutate=keepweight` leaves the weight and fails (tail not sound, exit 1).

Consequences: (i) §10.4 and §10.5 should say that the flat bound is enough and that H2x is an optional remark; the
sentence "the plain bound r_t at every power gives e^(0.2·800) r_t = 10⁵⁰ (the profile fails)" (line 416) is a fact
about the weight of `ga`, not about the lemmas; (ii) `--h2env` can go; (iii) the table of §7 loses "*conditional* on
`h2x`" for H2x. The omission of the powers beyond 800 in the flat slack is covered: the true Σ_j s⁰_j ≤ r_t, so the 801
flat terms over-count, and what is beyond adds at most r_t times a kernel of size 1.

## 4. Lemma Ω

*Derivative.* With the fields fixed A = u (C − D), u = 1/ω, and Φ′ = AΦ gives ∂Φ(π, 0)/∂u = ∫₀^π Φ(π, s)(C − D)(s)Φ(s,
0) ds. For a change du the perturbation du (C − D) is entered in Lemma 6's formula with the entrywise majorant du (B +
D) (`omega_matrix`),
|du| = |ω′ − ω|/(ω ω′) ≤ dom/ω_lo². The units agree with the slack matrix: both are divided by ω_lo (`slo_J`, `sl_J`); I checked in `core` that
`slk` and `slo` meet the same cell rows, and that `aO` is added to a₁₁. The explicit-u part is attained in my planted
test (ratio 1.000), so the constant is right and not too small. The change of Z by B_ω is in Dl (`DZ += R/(ρ ω_lo) Wc`);
in the test it is below the explicit part.

*Numbers.* `omega` (float64, head J = 20, N = 41, K = 200, harmonics of the real centre, the cache made by `logprofile`
with the author's flags): the program's a_Ω = 2.673e-8, the true sup over 400 points of the circle of |R (M(ω(1 + ε)) −
M)| scaled to dom = 1.37e-20: 1.111e-13 (ε = 1e-4 and 1e-5 agree: linear), a ratio of 2.4×10⁵; at J = 30 (11 outside,
|R| = 2e11) the bound is 3.304e-3 against 9.43e-11 (3.5×10⁷). `--mutate=tiny` (bound/10⁶) exits 1. The bound is loose by
the size of |R| times the cell structure, not too small. At J = 80 float64 cannot resolve the true value (|R| = 1.5e12).
The review's number 1.7e-4 was |R| ‖dM‖ δ, which is not the quantity (it multiplies two norms that do not meet); the
cell sum 4.1e-6 does not contradict it.

*Remarks.* (i) The note's reading of convexity is correct (λ_max(u H₁ + H₂) is convex in u), and not needed: the profile
uses ω_lo, the allowance Ω (Weyl), d at ω_hi and Δ at ω_lo, and for a convex function on an interval the maximum is at
an end. (ii) The Schur step takes λ₀ = λ_max(H₁₁) at ω_lo, while the true H₁₁ may be lower by ‖Ω‖ (about 1e-13): Lemma 3
holds for any lower bound of λ_max(H₁₁) above d, so λ₀ should lose ‖Ω‖ before it is used in 1/(λ₀ − d); the effect is a
relative 1e-14 on Δ/(λ₀ − d): *immaterial*. (iii) b = s_J/ω is taken at ω̄, the true b is s_J/ω* (relative 3e-21):
immaterial. (iv) `core` takes the slack rows `cell[Ns[0]]`: right for increasing Ns (the first N has the largest η),
wrong for a decreasing list.

## 5. Lemma E, and the truncation of the fields

*Lemma E.* On paper: the recursion is the Volterra equation c = 1 + ¼C(Y²c) with sums of moduli, which is an algebra for
every weight; W = cY;
|B| ≤ 1/ρ; G = cZ; the start is the stored window (powers ≤ lim = 128), Y is exact to 130 and 0 beyond. I find no gap.
`lemmaE` compares the author's sums at σ = 0 (window and `extend_tail`) with my ball sums of the actual fields (ℓ¹ over
all harmonics):

| field | window j ≤ 128: mine / theirs, largest for j ≥ 1 | extension 129 to 300: mine / theirs, largest | at 127, 128, 129, 130 (mine; theirs) |
|---|---|---|---|
| c | 1 − 1.2e-10 | 0.228 | 1.059e-22, 7.267e-23, 4.99e-23, 3.43e-23; 1.059e-22, 7.268e-23, 2.19e-22, 1.51e-22 |
| W | 1 − 2.3e-10 | 0.440 | 1.510e-20, 1.041e-20, 7.17e-21, 4.93e-21; 1.510e-20, 1.041e-20, 1.63e-20, 1.20e-20 |
| Z | 1 − 8e-10 | 0.234 | |
| G | 1 − 1.2e-9 | 0.317 | 9.697e-19, 6.709e-19, 4.64e-19, 3.13e-19; 9.738e-19, 6.741e-19, 1.46e-18, 1.09e-18 |

Every author value is above mine, the window by the 1e-10 allowance and more (down to 0.995 for G at high j), the
extension by a factor 2.3 to 4.4. This also checks the premise of `sequences` (the stored float fields are within 1e-10
of the exact sums) at σ = 0 in all harmonics. At σ > 0 I have only the author's `majcheck`. `--mutate=halveext` (the
extension × 0.1) exits 1.

*Truncation.* The ball `Fields` of `mode_cut_ball.py` (line 67) crops every product at |μ| ≤ 215 (`truncate(L)`, line
78) and carries no remainder, so the head's fields are not an enclosure of the centre's: §9 says "Enclosed in balls: the
fields of the centre" (line 323). What covers the cropping is `TRUNC` = 1000 times the centre's cut bound at N = 215
(`mode_cut.py:310`), a comment and no lemma. The cut bound at N = 215 has largest entry 3.05e-28, so the allowance is
3.05e-25 (`trunc`). My ball fields at M = 215 (the same crop, with the dropped ℓ¹ norm carried through every product,
and the same E = ½Y² cropped) give remainders at power 130: c 5.6e-39, W 5.8e-37, Z 2.4e-35, G 9.9e-35 (scaled
coefficients). The effect on an entry is at most 100 times that (the sums of Y are 20 and the layer scaling is 96, so 27
times is the true factor), below 1e-32 against 3e-25 (`trunc`, exit 0; `--mutate=big` exit 1). So `TRUNC` is true by a
factor 3e7, and the note should say that the fields are cropped at 215, bounded by `TRUNC`, and cite this check.

## 6. H1

*Sources read.* Acquistapace–Terreni (AT1): sectorial on Σ_ϑ ∪ {0}, ϑ > π/2, ‖R(λ, A(t))‖ ≤ M/(|λ| + 1); (AT2): |λ|^ν ‖A
R(λ, A)(A(t)⁻¹ − A(s)⁻¹)‖ ≤ L|t − s|^μ with μ + ν > 1; Example 2.1 (the Kato–Tanabe case): D(A(t)) = E₁ constant with
uniform estimates, (AT1), and ‖A(t) − A(s)‖_(E₁→E₀) ≤ C|t − s|^μ gives (AT2) with ν = 1; Theorem 2.2: a unique evolution
system, strongly continuous, ‖S(t, s)‖ ≤ C, ∂_t S = A(t)S, ‖A(t)S(t, s)‖ ≤ C/(t − s) (Pronk and Veraar, arXiv:1312.0889,
§2.1, there from Acquistapace, *Evolution operators and strong solutions of abstract linear parabolic equations*,
Theorem 2.3). Pazy's Theorem 5.6.1 is cited as "Pazy 22, Theorem 6.1" of chapter 5 with (P1) D(L(t)) = D dense and
independent of t, (P2) resolvent bound ‖R(λ, L(t))‖ ≤ M/(|λ − c| + 1) for Re λ ≥ c, (P3) Hölder continuity of L(t) in
operator norm, or ‖(L(t) − L(s))(L(τ) − c)⁻¹‖ ≤ C|t − s|^α (Mao and Darrow, arXiv:2508.09506, Prop. 1 and Remark 3). The
primary texts (Pazy, Tanabe 1960, Kato) I could not read: Tanabe's PDF is a scan with no text layer. So these two are
quoted from papers that cite them. Kato IV-1.1 (closedness under a perturbation of relative bound < 1) is stated in
arXiv:2501.18556 in the form used; IX-1.24 (m-sectorial gives a holomorphic semigroup) is used in that form in
arXiv:1206.0600; V-3.2 I could not find. All three stay *(unverified)* as numbers.

*The hypotheses for this operator.* D(A(θ)) = D(D): constant, because ‖Cy‖ ≤ ε‖Dy‖ + (γ²/4ε)‖y‖ (relative bound 0).
(P2): the numerical range of D − C is in the parabola
|Im z|² ≤ γ²(2 Re z + γ²) (I rederived it from ‖Cy‖ ≤ γ‖D^½ y‖), so a shift gives an m-sectorial operator; fine. (P3): the unbounded part −D/ω does not depend on θ, so the Hölder
condition concerns C(θ)/ω alone, and ‖(C(t) − C(s))D^(−½)‖ ≤ |t − s|^α Σ_ν γ_ν|ν|^α·2: it needs Σ|ν|^α γ_ν < ∞. For the
true solution this is true by A_all.md Lemma 1 (every weight (1 + |μ|)^k), but not from the certificate's plain r_t,
which carries no decay in ν; the note says "Γ ≤ …" for the centre at σ = 0.05 and "Y* is smooth" for the true solution.
That is enough for existence and I count it fine. γ itself: "γ = 169.5 for every θ" is a sum of the centre's s⁰ and the
flat slack to power 800. Flat r_t at every power gives Σ_m √m r_t = ∞, so the number is not an upper bound for the true
γ; the true γ is finite for another reason: Y*[j] ≤ G*[j]/(2j + 1), G* = c*Z*, Z*[j] ≤ W*[j + 1]/ρ, so Σ_j j^k Y*[j] ≤ ½
Σ j^(k−1) G*[j] ≲ Σ j^(k−1) Y*[j + 1] + (terms with c): every polynomial moment in j is finite by induction from Y* ∈
ℓ¹, and γ < ∞. (I did this on paper; it needs c* ∈ ℓ¹, which the Volterra equation gives.) H1 needs only γ < ∞.

*A shorter proof of H1.a to H1.d (my own, not reviewed).* D = diag(2j + 1, 2j + 2) ≥ 1 is self-adjoint, e^(−tD/ω) is a
contraction semigroup with ‖D^a e^(−tD/ω)‖ ≤ (aω/(e t))^a, and ‖C(θ)y‖ ≤ γ‖D^½ y‖. The Dyson series U = Σ U_n,
U_(n+1)(t, s) = ∫_s^t e^(−(t − r)D/ω) (C(r)/ω) U_n(r, s) dr has ‖D^½ U_n(t, s)‖ ≤ K_n (t − s)^((n−1)/2) with K_n a
Beta-function product (the kernel is (t − r)^(−½)(r − s)^((n−1)/2)), so it converges for every t − s, needs only strong
measurability of θ ↦ C(θ), and gives a bounded mild evolution family with U(t, s)X ⊂ D(D^½). M = U(π, 0) maps X into
D(D^½) boundedly, and D^½ has compact resolvent: M is compact. No domain theorem, no Hölder condition. The log-norm
bound (H1.e) passes from the finite sections P_L C P_L (the same bound μ for compressions) by strong convergence of the
Dyson series. I recommend this in place of the cited theorems, or beside them.

*H1.f* (count by the rank of the exterior Riesz projection) is right: E = M − M₀ is compact, P(t) is norm-continuous on
[0, 1], rank constant.

## 7. The identification of the multipliers with the growing modes

A_all_modes_second.md §3 says "λ is a mode iff −e^(λπ/ω) is an eigenvalue of the monodromy … each once, with its
algebraic multiplicity", and §7 item 5 (line 174) says Floquet theory for the infinite system "is quoted, not proved".
A_all_modes.md has no lemma for it: its Lemma 1 is the Gohberg–Sigal count for 1 − K(λ), and A_all_modes_second.md Lemma
1 gives the equivalence of (λ − L) and (λ + D₁)(1 − K(λ)). The tail note's H1 says only "with the multiplicities of the
second note's §7 item 5". The link is **open in the notes**.

**Lemma I (proved here; sketch).** Assume H1 (evolution family, M = U(π, 0) compact with MX ⊂ D(D)). Let L = −D + C(θ) −
ω∂_θ on the X-valued functions with y(θ + π) = −y(θ) (odd harmonics), domain H¹ ∩ L²(D(D)). Then for every λ with ν =
−e^(λπ/ω) ≠ 0, λ is an eigenvalue of L iff ν is an eigenvalue of M, and the algebraic multiplicities are equal.

*Proof.* (L − λ)y = 0 iff y′ = (A − λ/ω)y, i.e. y(θ) = e^(−λθ/ω) U(θ, 0) y₀, and antiperiodicity is M y₀ = ν y₀ (also y₀
= ν⁻¹M y₀ ∈ D(D), so y(θ) ∈ D(D) with Dy bounded: y is in the domain of L, and conversely every eigenfunction in the
domain has this form). A Jordan chain (L − λ)v_k = v_(k−1) is v_k′ = (A − λ/ω)v_k − v_(k−1)/ω, so v_k(θ) = Φ_λ(θ)[z_k −
ω⁻¹ ∫₀^θ Φ_λ(s)⁻¹ v_(k−1)(s) ds], Φ_λ = e^(−λθ/ω)U, and antiperiodicity reads (M̃ − 1) z_k = (an expression of z₁, …,
z_(k−1)), M̃ = −e^(−λπ/ω) M. The map v ↦ v(0) from the generalized eigenspace of L at λ to that of M̃ at 1 is injective
(v is determined by v(0) and the forcing) and onto (the recursion is solvable chain by chain). So the dimensions agree.
∎

Remarks: λ and λ + 2iω give the same ν (the strip |Im λ| ≤ ω holds each once, apart from its edge); the scaling k/s_j is
a similarity on D(D^∞), where the Riesz subspaces for ν ≠ 0 lie, so the spectrum in ℓ² of the scaled variables is the
same. What Lemma I does not do: it does not show that the eigenvectors of L in this space are the perturbations of the
physical problem (completeness; the spaces of A_all.md are ℓ¹ in the scaled coefficients), and Theorem M for finite D is
separate.

**Where the five are.** The count says five eigenvalues of M with |ν| > r = 0.927928, that is Re λ > −0.1. Three are
known exactly, ν = −1, −e^(π/ω) = −2.113 and −e^(2π/ω) = −4.463 (λ = 0, 1, 2: the shifts of θ and t and of r²); they are
eigenvectors of M by Lemma I and A_all_modes_second.md §2. The other two are located only by the float64 spectrum of the
head (5.21, twice). The count does not say that they lie outside the unit circle, so it does not by itself give "three
growing modes" (Re λ > 0): two real multipliers in 0.928 < |ν| ≤ 1 would give the same five. One more application of
(★★) at a radius in (1, 2.113), say r₂ = 1.5, with the count **four** (the exact λ = 1, 2 and the two others), closes
it; the column bounds and the Schur form depend on r and are made again (the steps, M̃ and the profile do not). The same
T₁₁ enclosures of the run give the head's eigenvalues, which then sit outside r₂ with a count that must agree. This is
**finding 10**; it is not in the note.

## 8. Status, and what stays trusted

After the separate agent's run closes at J = 80, N = 101 (left side below 1, five outside) the count of **five
multipliers outside the circle |z| = e^(−0.1π/ω) = 0.927928, with multiplicity, may carry *certified***, with the
trusted code named: the float64 sums of nonnegative terms of `mode_tail.py` (series, entries, Gershgorin d, Δ, the
allowances, with the factor 1 + 10⁻⁹ or 10⁻¹²), numpy's `eigvalsh` and SVD norms of the Schur step with their 10⁻⁹
margins, the constants `TRUNC`, and FLINT with python-flint; the input r_t = 1.37×10⁻²⁰ of the certificate of
`nk_point.py` (160 bits) and its join (A_all_second_nk.md §8); the textbook theorems of §6 (named, with their hypotheses
checked, numbers unverified, or the Dyson argument). The conditions:

1. H2x is dropped (§3) or kept as a remark; `--h2env` is not used. (Even kept it is confirmed in balls.)
2. §12 cites the sources of §6 with their hypotheses, or the Dyson argument; γ's finiteness is argued as in §6.
3. The ball fields' crop is stated and `TRUNC` is cited to a check (§5), or a remainder is carried.
4. The identification is added as a lemma (§7) if the count is to be called a count of **growing modes**; without it the
   word is for the multipliers.
5. The separate agent's run reproduces my table's constants where they overlap (`compare`).
6. For the word **growing** (Re λ > 0) on the two unknown multipliers: the count at a second radius in (1, 2.113),
   expected four (§7, finding 10).

I would not call the count of **growing physical modes at finite D** anything above the *proved* of Theorem M for D
large, which is separate. Until condition 4 is in the note, the sentence "five growing modes of solution 2" is
*conditional* on Lemma I.

## 9. Findings (numbered)

| # | class | where | finding |
|---|---|---|---|
| 1 | wrong | A_all_modes_cut.md:416; `mode_tail.py:146` | the weight e^(a_f (a + 1)) on G in `ga` is not needed; H2x is therefore not needed; flat r_t gives the same left side to every digit |
| 2 | unclear | A_all_modes_cut.md:323; `mode_cut_ball.py:67-78`; `mode_cut.py:310` | ball fields cropped at 215, no remainder, `TRUNC` 1000 without a lemma; true by a factor 3e7 (§5) |
| 3 | gap | A_all_modes_cut.md:576-634 | H1: theorem numbers unverified; γ's finiteness for the true solution argued from sums to power 800 with flat slack (infinite); (P3) via a decay in ν the certificate does not carry; the Dyson proof avoids all three |
| 4 | gap | A_all_modes_second.md:174; A_all_modes_cut.md:633 | the identification with multiplicity is proved nowhere; Lemma I (§7) |
| 5 | unclear | A_all_modes_cut.md:492 | "e^(−18) of the first": 15.1 from the envelope start, 18.5 from power 0 |
| 6 | unclear | `mode_cut.py` `core`, `aT` and `aO` | the slack rows use `cell[Ns[0]]`: valid for increasing Ns only |
| 7 | immaterial | `mode_tail.py:schur_bound` with `om_interval` | λ₀ is not lowered by the Ω allowance (1e-14 relative on Δ/(λ₀ − d)); b at ω̄ not ω_lo |
| 8 | unchecked input | A_all_second_nk.md §8 | r_t and the join of the two certificates: log not available here |
| 9 | fine, to say | A_all_modes_cut.md §10.3 | the convexity remark is correct and unused |
| 10 | gap | A_all_modes_cut.md:7 ("three growing modes") | the count outside r = 0.928 does not locate the two non-exact multipliers; "growing" needs a second radius in (1, 2.113) with count 4 |

## 10. Commands and controls

From `solver/inner_conv`, CENTRE = `~/in361b/centre_36_m131.json` (OMP_NUM_THREADS=1); every plain command exits 0 and
each mutation 1. The log with the exit codes is in the task's report.

    review_ball_close.py fields CENTRE --JE=300 --M=270 --prec=128 --out=F300.json        (16 min; the sums of §3 and §5)
    review_ball_close.py fields CENTRE --JE=135 --M=215 --prec=128 --out=F215.json        (3 min; remainders of §5)
    review_ball_close.py h2x CENTRE F300.json --abs=1.37e-20 --x=1.25 --J=110 [--csv=data/review_ball_close_h2x.csv]    --mutate=nogain | smalls
    review_ball_close.py tailw CENTRE                                                         --mutate=keepweight
    review_ball_close.py flatrun CENTRE OUTDIR                                                 --mutate=keepweight
    review_ball_close.py lemmaE CENTRE F300.json                                               --mutate=halveext
    review_ball_close.py trunc CENTRE F215.json                                                --mutate=big
    review_ball_close.py omega CENTRE CACHE.npz --J=20 --N=41 --K=200                          --mutate=tiny
    review_ball_close.py dplant CENTRE --domega=0 --j0s=0,8 --random=0                         --mutate=shrink
    review_ball_close.py dplant CENTRE --j0s=0 --random=0 --domega=1e-6 --offdiag=1            --mutate=noomega

Not reviewed here: Lemmas 1 to 6, T, Q, L, the ball profile and the head's steps (the first review did), Lemma 4's
resolvent bound, and the separate agent's run. Not done: a ball version of the weighted sums at σ > 0 beyond the window
(my sums are at σ = 0), and a rerun of the certificate that gives r_t.

Trust of this review: my balls share with the author's code the centre file, the equations (the recursions of §2 of the
note) and python-flint; they share none of the author's field code, norms or constants. My float64 checks import
`mode_cut.py` and `mode_tail.py` read-only.
