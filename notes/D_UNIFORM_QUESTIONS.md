# D_UNIFORM_QUESTIONS: questions 3 and 4 of #1128 (what RT's quadratic form gives, and a reduction near the horizon)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, 2026-12-25. Not reviewed. Status words are
AGENTS.md's. Code: `solver/lit_gaps_dss/uniform_d_questions.py` (`q3` sympy, `q4` stored tables; commands in section 6).

## Verdict

- **Q3.** `SLAVING_REVIEW.md` §7 already answers it in prose (RT: exactly quadratic, a D = 4 template; form S: 577
  against 11425 unknowns, a uniform slaving bound). What this note adds is the symbolic check, a third system and a
  verdict by D range. RT's residual is exactly quadratic, with n to the second power (Ω₃). Form S has n to the first
  power, but is quadratic to quartic in (p, m, c, B) and needs four auxiliary unknowns per node to be quadratic
  (*checked symbolically*). Neither bounds anything as D grows except form S's slaving block. The present certificate's
  system (`proof/A_all.md`) is a third thing, and the only one of the three that is analytic in e = 1/n at e = 0.
- **Q4.** No D-independent reduction near the horizon is shown, and the one stated is not proved. Of its estimates one
  holds on one stored set (the slaved block, 82 D, M = 3, x_l = 1/√2) and fails on the other (x_l = 0.7), one fails in
  the join's units by n^3.3 and is not established after rescaling (the weak block), and one is not computed (the second
  derivative). What is *certified* is a contraction with every constant for the linearized problem at D = ∞, but in the
  center-series variables of `A_all.md`, where there are no fast amplitudes to reduce to and the light cone lies inside
  the disc of convergence.

## 0. Premises checked against the files

| the task says | the files say |
|---|---|
| `A_all` "now covers every D ≥ 240.1" | holds, and it goes further: both programs cover every real D ≥ 200 (`A_all.md` §7, fourth box, reviewed in `A_all_box4_review.md`; `A_all_box_second.md` §16, reviewed in `A_all_box_second_d200_review.md`) |
| "section 18 says larger D has no resolved gap" | §18 has no such sentence. §17 gives the gap factors 9.8 and 5.5 at D 700 and 1000 (M = 3) and 9.0 and 4.2 (M = 5); the sentence is in the issue comment of 2026-12-24T09:32. Every stored join has x_l = 0.7 (`q4` checks it), where E = ((1 − x_l²)/x_l²)^(n/2) = e^(0.02 n) |
| §17 "M + 1 weak directions up to D 500" | holds: the gap column is 797 to 6.3×10³ from D 30 to 120, 4.7×10³ at D 200 and 153 at D 500 (M = 3, `join2_weak.csv`) |
| Q3 is unanswered | `SLAVING_REVIEW.md` §7 answers it in a table (unknowns, degree, slaving, conditions at the ends, κ, memory, what each gives) and §8 gives Q4's count (3M + 1 = 97 at M 32, series order 136 to 138). §7's "quartic" is right (degrees 2, 3, 3, 4 below). Not in §7: the powers of n, D → 3, the third system, a verdict by D range |
| #1128 Q3 "adopted for the certificate at one D" | RT_FORMULATION §5b adopts it for a certified solution at one D; no certificate in the repository uses it above D = 4 |

## 1. Q3 as a table

Each cell cites a line or a `q3`/`q4` output (`out` below is the script's printout). S is form S (`hp/src/form_s.rs`
lines 5 to 14), RT the equations of `solver/rt/rt_eqs_check.py` (`Omegas`, line 135) and `solver/rt/rt_model.py`, AL the
system of the present certificate (`proof/A_all.md` §1, `solver/inner_conv/form_check.py` line 25). The script extracts
RT's and AL's equations by `ast` and `exec` from those files and checks S's against `mc_check.py`'s own x-equations and
slaving, so a transcription slip fails (a sign slip of mine in E3 did, before the control).

| property | S, form S | RT | AL, the present certificate |
|---|---|---|---|
| unknowns | p, m, c per node, B slaved: L = 3M(K+1) + 1 = 577 at M 32, K 5 (`form_s.rs:14`) | ω₁ (half line), ω₂, ω₃, ω₄ and μ: L = 3.5 N_t (N+1) + 1 = 11201 at 40 × 80 (`rt_model.py:166`) | Y alone, one per (power j, odd μ): 1953 real in the block J 60, M 31 (`nk_box1.json`); Z, c, E are slaved (E by a fixed point, q < 0.9, `A_all.md` §6) |
| degree in the unknowns (out) | B the unknown: E1, E3, E4, E5 have degrees 2, 3, 3, 4, with a pole at B = 0 (apparent horizon). With G, s = p² + m², d = p² − m², q as unknowns, all quadratic | every Ω of the ten is quadratic in (μ, ω jets), and in the ω jets alone for Ω₁, Ω₂, Ω₃, Ω₅ | Y and Z equations quadratic, the E equation cubic (E Y²); the certificate does not use the degree: c = exp(¼∫Y²) and E by iteration, with C by Cauchy's estimate (3.3×10⁸ on the box) |
| constraint imposed, constraint only checked | momentum constraint imposed at every x (the slaving), a_x from the Hamiltonian one. The Hamiltonian residual obeys H_τ = (n − 1)a²H, so periodicity gives H = 0: a consequence (`mc_check.py` exit 0, run by `q3`) | none imposed. Rows (1 + P)Ω₁⁺, Ω₂⁺, Ω₃⁺, Ω₄⁺ and a phase row; Ω₅ (RT's Ω₂♯) is not a row (`rt_model.py:145`) and holds afterwards by RT's argument, not rechecked here | Hamiltonian equation for E integrated; the momentum constraint follows from regularity at the center, since ∂_ξ(c ξ^(n−1) M̂) = 0 (`A_all_spacetime.md` §1, step 3, *proved* and *checked symbolically*) |
| center and light cone | center: exponents {1, 1 − n}, the regular series drops x^(1−n) (`derive_s.py` check 14). Cone x = c: regular singular, singular branch σ = (n/2 − 1 + g − iλ)/(1 − g) (check 10), left to a horizon series of about 136 to 138 terms at D 1000 to 32000 and a join at x_l | center regular by parity. Horizon ξ = −1 is the end of the Chebyshev interval: the singular branch is not removed, a polynomial holds it to N^(−2 Re λ − 1), two near-null directions per harmonic (`RT_FORMULATION.md` §5(2) and §14.2, `P7_scope.md` §3). No series | center series in u = x²/n converges for \|u\| < ρ = 5/128. The cone is at u_h ≈ 1/n, inside the disc: ρ/u_h = 8.7 at n 250 with that file's ρ = 37/1024 (`cone_curve.csv`). Analyticity at the cone is the same series, so no branch is removed: selection is membership of Y in the space |
| n enters, with which power (out) | n¹ in each of E1, E3, E4, E5: (n − 1) in G and in the slaving, n/2 on c(p + m) | n¹ in Ω₁, Ω₂, Ω₄, **n² in Ω₃** (the (D − 2)(D − 3) twice), none in Ω₅ | only through e = 1/n and e₁ = e/(1 − e); every numerator has lowest power e⁰, denominator (1 − e). At e = 0 the E equation is E = Y²/2: the D = ∞ system. The fields are scaled (u = e r²/t², p + m = uZ/√n) |
| bounded as D grows | the slaving: (n − 1)‖L⁻¹‖₂ ≤ (n − 1)/(n − 1 + q_min), measured 0.9987 to 1.0000 at D 68 to 264 (`LIT_GAPS_DSS.md` §2; *proved* in `SLAVING_BOUND.md`, lemmas reviewed in `SLAVING_REVIEW.md`). p, m = O(n^−½), c − 1 and G = O(1/n) (`derive_s.py` docstring). Not bounded: the join's weak block, n^−3.3 (§3) | nothing measured: σ_min falls like N^(−p), p = 1.8, 4.9, 7.7 at D 4, 6, 8 (`RT_FORMULATION.md` §4); κ = 9×10⁶ at D 4, 3×10¹⁴ at D 10 | Z ≤ 0.9667 on all 49 stored intervals, e from 0 to 0.0042 (D ≥ 240.10), Z = 0.7009 on [0, 1/2000]. Z is a bound, not a constant: at J = 60 it rises from 0.712 at e = 1.3×10⁻⁴ to 0.957 at 3.4×10⁻³ (out of `q4`) |
| bounded as D → 3 | nothing proved. E1 reduces to x c_x = 0, E5 to ω B_θ = q B (out); the slaving's hypothesis q_min > −(n − 1) tends to q_min > 0. The center's complex singularity reaches the real axis, β = 0.1588 √(n − 1), so M ∝ (n − 1)^(−½) (`LOW_D_FORM_S.md`, *numerical evidence*, "no exact analogue of form S") | 5, 6 and 7 monomials of Ω₁, Ω₂, Ω₃ have a factor D − 3 and none of Ω₄, Ω₅ (out). σ_min was not measured below D = 4 | e → 1 and e₁ = 1/(n − 1) → ∞. "The method does not reach D = 4" (`A_all_spacetime.md:114`); the momentum step needs n ≥ 2 |

What RT's form gives that S does not: an exactly quadratic residual, so the remainder in a Newton–Kantorovich bound is a
fixed number (RT Sec. 1.2), a global basis with no series at the center or the cone, and a published D = 4 certificate
to use as a template. What S gives that RT does not: 577 against 11201 unknowns (a dense interval inverse of 0.03 GB
against 11.5 GB, `SLAVING_REVIEW.md` §7), one explicit uniform estimate (the slaving), the fast phase S₀ = ½ ln((1 −
z)/z) in closed form, and the horizon branch removed exactly by the series.

## 2. Q3's verdict

- **(a) One certificate for D ≥ 200: neither; the system of `A_all.md`.** It is the only one analytic in e at e = 0 and
  the only one with a contraction whose bound (Z ≤ 0.9589 over its four boxes) holds over the whole range. Form S's
  uniform part is the slaving, one of its four residual blocks. RT's σ_min falls with D.
- **(b) D 20 to 200: form S.** It has the only certified finite-D system above D = 4 (a Krawczyk test of the M = 3
  truncated join at D 50, `FACTORED_FORM_S.md` §13, truncated in harmonics) and a dense inverse that fits in memory. The
  radii polynomial of §13.8 does not close there (‖A‖ ≥ 1.3×10¹⁵). RT's exact quadratic Z₂ would remove one open item
  (H2), but its unknowns, 11201 at EEG's grid, do not fit an interval inverse.
- **(c) D 3 to 4: RT's.** The one published certificate is its D = 4. At D → 3 form S's factors (n − 1) vanish and its
  slaving hypothesis degenerates; RT's Ω₁ to Ω₃ lose their (D − 3) terms the same way, and σ_min was not
  measured below D = 4 for its spectral grid. Solves in RT's variables by shooting reach D 3.0003
  (`solver/rt/data/rt_values.csv`). Neither form has a certificate there; this is a choice of starting point, not a
  finding.
- **The present certificate's own system** is form A in divergence variables, not form S: the Hamiltonian equation is
  integrated, and the momentum constraint is implied by the series at the center. It relates to S by removing the same
  x^(1−n) mode a different way (analyticity, not slaving), and to RT by being a coefficient-space contraction in a
  weighted ℓ¹ algebra (RT's κ₁ = 65/64, κ₂ = 5/4; here ρ^j). It differs from both in having no near-null direction
  that grows with D inside its range.

## 3. Q4: the candidate, and the stored data

**The candidate K** (fixed M). There are n₁ and constants C₁, C₂, C₃ such that for n ≥ n₁, with the M + 1 unknowns
a = (harmonics of n(c₀ − 1), Δ) and w the rest, the join F(a, w; n) = 0 satisfies

- K1 the M + 1 smallest singular values of J lie below 1/γ of the next, γ > 1 fixed;
- K2 ‖J_ww⁻¹‖ ≤ C₁;
- K3 ‖Ŝ⁻¹‖ ≤ C₂ n^p, with Ŝ = E⁻¹(J_aa − J_aw J_ww⁻¹ J_wa) and p = 1 + max Re λ, the largest real part of the fast
  mode's exponents (§17: p = 3.237 at M = 3, 3.216 at M = 5);
- K4 ‖D²F‖ ≤ C₃ on a ball of radius r₀ for which the radii polynomial of §13.8.1, with C₁, C₂, C₃ in it, is negative.

This is not the "fast amplitudes at the light cone" of the question. The join's unknowns are (p₁, c₀, m_h, Δ); the fast
mode's amplitude is not one of them, and the weak right vectors live on c₀ (0.76 to 0.87) and Δ (0.94), with about 0.1
on p₁ and under 0.08 on m_h (`FACTORED_FORM_S.md` §17). So the M + 1 unknowns are (c₀'s harmonics, Δ), and the count
(M + 1) matches those of `A_all.md` (odd harmonics of Y(0, θ) up to M, less the phase row, plus ω).

**At D = ∞ the linearization is not a fixed matrix.** S(n) = E n⁻¹ W n⁻ᴳ D_k C (1 + o(1)) is the form tested in §17 and
§18. It tends to 0 as n^(−3.2), so K3 has a power of n in it, and a limit matrix, which would make C₂ a number, needs W,
which no note computes. §18: the rows of S do not approach D_k's. I do not prove K, and the data below say where it
stands (`q4`, all *numerical evidence*).

| estimate | measured | verdict |
|---|---|---|
| K1 | gap 4.7×10³, 2.6×10³, 759, 153, 9.8, 5.5 at D 200, 300, 400, 500, 700, 1000 (M = 3); 5.1×10³ to 4.2 (M = 5). All at x_l = 0.7, E = e^(0.02 n) | holds to D 500; at 700 and 1000 the join has the band's size in it (§12), so the x_l of the join, not K1, is in question |
| K2, unknowns (c₀, Δ), x_l = 1/√2 | σ_min(J_ll) in [1.295, 1.415] and σ_max in [3.37, 3.75] at 82 D from 30 to 1000, M = 3 grid join; power of n over D 300 to 1000: −0.0003 (`join2_power.csv`) | **holds** on this set, ‖J_ll⁻¹‖ ≤ 0.772 on the 82 points |
| K2, unknowns (p₁, Δ), x_l = 0.7 (§17's elimination) | σ_min(J_ll)·√n = 0.3200, 0.3178, 0.3159 at D 500, 700, 1000, and 0.3202, 0.3178, 0.3162 at M = 5; local power −0.519 and −0.518 over D 500 to 1000 | **fails by n^(+½)** on this set: ‖J_ll⁻¹‖ ≈ 3.16 √n; the M = 3 grid join of the same file falls the same way (σ√n 0.379 to 0.308, D 50 to 500). The two sets differ in the unknowns and in x_l, and the tables do not separate the two |
| K3, the powers | each of the M + 1 values σ_j falls like n^−3.31 to n^−3.47 over D 500 to 1000, against the predicted n^−3.20 to n^−3.24: steeper by 0.07 to 0.26 (§17 reads the excess as a 1/n approach) | ‖Ŝ⁻¹‖ grows like n^3.3 to n^3.5, against p = 3.24 and 3.22: **fails by n^0.07 to n^0.26** at D 500 to 1000, and n₁ is not known. A bound with no power of n would fail by n^3.3 |
| K3, the constants | σ_j n^(Re λ_j + 1) over D 300 to 1000: pair 1 1.1 to 3.0, pair 2 2.9×10⁻⁴ to 3.4×10⁻⁴ (M = 3); pairs 1.1 to 3.0, 2.3×10⁻⁴ to 2.9×10⁻⁴ and 1.5×10⁻⁸ to 2.2×10⁻⁸ (M = 5) | each is flat in n to a factor 1.1 to 1.8 (an oscillation), but they differ between the pairs by 10⁴ (M = 3) and 2×10⁸ (M = 5): C₂ is about 3×10³ and 5×10⁷ to 7×10⁷ in these units. n-free on this range, and exponential in M |
| K4 | not computed. §13.8.6 takes ‖Y D²F‖ ≤ 5×10⁴ as hypothesis H2, not proved; the horizon series' Green function peaks at 3.0×10¹³ (D 50, order 19) | open |

What these say about "which estimate fails and by which power": in the join's own units, K3 fails by n^3.3 (M = 3 and 5)
and K2 by n^½ on the (p₁, Δ), x_l = 0.7 set. K2 holds on the (c₀, Δ), x_l = 1/√2 set. The singular values are paired
with the λ by rank, not by mode; the Re λ of the pairs differ by 0.02, so a wrong pairing changes n^(Re λ) by at most
15% at n 1000. Neither failure proves non-uniformity: K3 with the power p is open.

**The contraction that is certified.** At D = ∞ and for every real e in [0, 1/2000] (the first of four boxes, which
together cover every real D ≥ 200, `A_all.md` §7), Lemma 2 of `A_all.md` holds for F of its §2, with X′ a matrix on
the block j ≤ 60, odd |μ| ≤ 31 (1953 real unknowns), centers to J_c = 130, M_c = 71, M₂ = 101, ρ = 41/1024 and the
norm Σ|f_{j,μ}|ρ^j + |ω| on 𝒜₁ × ℂ. The constants (`nk_box1.json`):

| Z | C | R | r | (1 − Z)/C | Δ at e = 0 |
|---|---|---|---|---|---|
| 0.7009 | 3.31×10⁸ | 9.17×10⁻¹⁴ | 6.14×10⁻¹³ | 9.04×10⁻¹⁰ | 1.643893745125 ± 6.2×10⁻¹³ |

These satisfy Z + Cr < 1 and R + (Z − 1)r + Cr²/2 < 0 (`q4`). They are *certified* by `nk_box.py` with its reviews. The
D = ∞ run alone has Z = 0.5185, C = 1.86×10⁷ and r = 1.4×10⁻¹⁸ (`A_all.md` §5). In the fourth box (D 200 to 299.6) its Z
climbs to 0.9589, and the second program's to 0.9667 (e in [81/20000, 41/10000]; review: `A_all_box_49_review.md`).
There is no horizon reduction in it: the cone is at u_h ≈ 1/n and e c_max² is below ρ = 5/128 from n = 37 (float64
fields, c_max 1.203), so the series that fixes the center also holds across the cone (`A_all_spacetime.md` Proposition
3b, *proved* under (H) and e m² < ρ).

**What it does not give:** that the solver's form S state is the certified zero (`ALL_HARMONICS_MAP.md`, verdict 6, L5).

## 4. What would settle it

1. **W and D_k C at M = 3** (about one task like `stokes_mp.py`: the linearized outer flow from ξ₁ to x_l in 256 bits,
   then the row test at D 120 to 500; the cost is a guess from §18's runs, not timed). A result that ends the line: with
   W put in, the slow pair's row stays at sine ≥ 0.1 to D_k C's at D 300 to 500, so S has no n-free limit and K3 cannot
   be stated.
2. **The join at x_l = 1/√2 for M = 3 at D 700 and 1000** (the §16 solves again at another x_l, cost not timed; not a
   repeat of §18's runs, which had x_l = 0.7). It ends the line if the gap is still under 10 at E = 1.
3. **F′ in `A_all`'s own variables** at e = 0 and e = 1/2000: the singular values of the 1953 × 1953 block of F′(x₀),
   one `nk_point.py` run and an SVD. It ends the link between the join's M + 1 and `A_all`'s M + 1 if F′ has no isolated
   group of M + 1 small values on Y(0, μ) and ω.

## 5. Not done, and what is wrong in the notes

- K was tested on tables, not rebuilt; no J, S or W was formed here. The x_l = 1/√2 data are for the grid join of §14
  (M = 3), the powers for the projected join of §16 (M = 3 and 5): two joins.
- `FACTORED_FORM_S.md` §17 says S's columns are (√n p₁ without the phase harmonic, Δ) and also that its weak right
  vectors are mostly c₀. Both are in the text; `join2_weak.py:small_cols` makes the first. The elimination of §14 uses
  (c₀, Δ). On K2 the two differ in x_l as well, so the difference of unknowns alone is not shown.
- The ± values quoted are the certificates' enclosures (certified) or fit spreads, where they are said to be so.

## 6. Commands and checks

From the root, `( ulimit -v 4500000; nice -n 10 python3 solver/lit_gaps_dss/uniform_d_questions.py q3 )` (about 7 s, 25
checks, exit 0) and `... q4` (18 checks, exit 0). Controls, each exit 1: `q3 --mutate=rt_n2` (the Ω₃ factors dropped),
`q3 --mutate=s_sign`, `q3 --mutate=s_degree`, `q4 --mutate=jll_flat`, `q4 --mutate=rescale_flat`.
