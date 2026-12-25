# Review of A_simple_zero.md: the multipliers' Jacobian at the zeros (#360, P3 and P6)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, an independent reading of
[A_simple_zero.md](A_simple_zero.md) at 25ae09fdd. Status words as in [AGENTS.md](../AGENTS.md). Code:
`solver/inner_conv/simple_zero_review_check.py`. I wrote my own proof first (the same steps), then read the note.

## Verdict

**The lemma stands, conditional as it says, and its verdict line misses two conditions (1).** I found no *wrong*
finding: no step fails, and every point I was asked to attack (kernel vector at ρ′, the doubled system, the phase, the
large-order relation) holds. Four *gaps* (1, 2, 3, 6) are sentences the proof needs and does not state; the rest (4, 5,
7 to 10) is *wording*. The numerical checks pass and fail where they should; the check on J is a noise-level check, not
a truncation-error check (6).

## 1. [gap] The verdict names two conditions; the proof uses two more

Conditions used and not in the verdict table: (i) H1 for the **doubled** system (section 2), not only for the single
one; (ii) B3_borel §7.2 Lemma B4.P, itself *proved* given H1 (steps 4 and 5; its step 6 is H1 for the single system, and
it gives uniformity on a ray only, which is why the note needs (i)); (iii) the identification of `conv.py`'s F_M with
its cuts with the model of A_lemmas_M §1, which A_all_truncation §11 lists as a condition and A_cut_second §1 Lemma M
(*proved*, not reviewed) with `nk_cut_second_model.py` covers. I reran that script: exit 0 ("same model" at M 1, 3, 5,
9), and `--mutate=early --product=cY` exit 1 (systems differ at u¹, harmonic −3).

```diff
-Let M be odd, and suppose one of the programs ... closes at M ... *Conditional* on Braaksma's theorem
-(H1 of A_stokes_link.md section 1.4):
+Let M be odd, and suppose one of the programs ... closes at M. *Conditional* on Braaksma's theorem (H1 of
+A_stokes_link.md section 1.4) for the M-harmonic system and for its doubled system (section 2), and on the program's
+system being the model of A_lemmas_M section 1 (A_cut_second Lemma M, A_all_truncation section 11):
```

## 2. [gap] The doubled system's leading matrix: one step is missing

Lines 64 to 69 say the P and C rows are O(u) and V does not enter the δV rows, and conclude "diagonalizable with
eigenvalues 0 and ½". The conclusion is right. The missing step: write the doubled leading matrix in the blocks (slow,
fast) of (Z, W). The coupling B = ∂_Z(H_Z W) has non-zero rows only in the V rows (the P and C rows of H are O(u) for
every Z), and its entries there multiply slow columns only (V does not enter the V rows' slow coefficient at u = 0). So
B maps into the fast block and vanishes on it, the matrix is block triangular with a ½I block over a zero block, and a
matrix with A₀(A₀ − ½) = 0 is diagonalizable. K0 is exactly that test, max |A₀(A₀ − ½)|.

- The note runs K0 at M = 1, 3 only. R0 runs it at M = 1, 3, 5, 7, 9, 11, 15, 21: 1.1×10⁻⁷¹ to 3.0×10⁻⁶⁹ (limit 10⁻³⁰).
- `--mutate=dc0` (C₂(0) = 0.001, the note's own control) exit 1 at M = 1, 3, 5 (2.0×10⁻³, 5.9×10⁻³, 1.2×10⁻²).
- V(0) = 0.01 and dV(0) = 0.01 (`--vary=v0|dv0`) leave K0 at 10⁻⁷¹: the matrix does not depend on them. I expected a
  failure and was wrong; it supports "V does not enter", and shows K0 tests only the constraint C(0) = 1, dC(0) = 0.
- The exponents, resonances and nilpotent part of the doubled system do not enter: H1 (as the note uses it) needs the
  leading matrix diagonalizable, and Lemma C is applied to g, a solution of the single system's linear equation.

```diff
-block ½I, and V does not enter them: the leading matrix is diagonalizable with eigenvalues 0 and ½. H1 applies with the
+block ½I, and V does not enter them. So the coupling term vanishes on the fast block and maps into it, the leading
+matrix is block triangular with A₀(A₀ − ½) = 0, hence diagonalizable with eigenvalues 0 and ½. H1 applies with the
```

## 3. [gap] Lemma R: which A†, and which inequality

(a) of the brief: the operator stays injective at ρ′ < ρ, and h has a finite norm there. I checked each factor of DF_ρ′
(divisions by 2j + 1 + iμω, the shift with 1/ρ′, the integral with ρ′, the cuts, products with ρ′-scaled coefficients):
all are bounded and norm-continuous in ρ′, and the scaled coefficients converge in ℓ¹ by dominated convergence. The
proof is sound. Three things are not said:

- "the same A†" is ambiguous. A† is a finite block plus a diagonal tail. On the ρ′-scaled space the tail is the same
  matrix and the finite block is conjugated by diag((ρ′/ρ)^j), which tends to the identity. Say so.
- The inequality used is the one at the zero (T: Z + C r < 1 at x*; the second program's κ < 1), in the program's own
  norm. T′ (A_all_truncation2) has Z_M + C_M r_M < 1 with 0.9045 + 2.3×10⁻⁵ at M = 135. Name the norm and the quantity.
- For the second program k also has the component δc; the note says so in section 5 only.

```diff
-DF_ρ′ → DF_ρ in operator norm, and A† is bounded. ∎
+DF_ρ′ → DF_ρ in operator norm. A† on the ρ′-scaled space is its finite block conjugated by diag((ρ′/ρ)^j), which tends
+to A†, with the same diagonal tail; so ‖I − A†DF_ρ′(x*)‖ \lt 1 for ρ′ close to ρ, in the program's norm. ∎
```

## 4. [wording] The phase

(c) of the brief: both sides remove it the same way. DS is taken on the slice C₁ = 0 (a ∈ ℝ^(M+1), A ≠ 0 makes it
transverse), and the series system carries the phase row C₁ = 0, so k = (δY, ω′) with ω′ and δY₀ in the slice. A shift
column in L is zero (K4: 5.7×10⁻¹⁰¹ at M = 1, 9.2×10⁻⁶¹ at M = 3), and `moved` makes it 1.2×10⁻³. Sound. One sentence in
section 5 would close it: "k lies in the slice because its phase row is part of DF".

## 5. [wording] The large-order relation

(d) of the brief: **the proof does not need it.** Sections 1 to 7 go from DS a′ = 0 to W⁺ = W⁻ (Lemma C), to a
convergent Ŵ (Theorem 2), to k in the kernel of DF. L, and the relation of late coefficients to the first exponential,
appear only in section 8, where K2 and K3 measure L, the series Jacobian. They are evidence that DF has no kernel, not
that DS has none. K5 and K6 are the direct evidence on DS. Section 8's sentence "That L stands for DS rests on the
large-order relation" is right and can say "and is not used in sections 1 to 7".

## 6. [gap] What the jump checks bound; the changed criterion

The criterion ‖J⁻¹δJ‖ \lt 0.1 (δJ between steps h and 2h) replaced a scaled singular value after the numbers were
seen. It is better than the old one, which measured conditioning (the certified box fails it too), and it is scale
invariant. It does not by itself test the claim:

- 0.1 was chosen after 3×10⁻⁵ and 5×10⁻⁴ were seen. A Neumann argument needs ‖J⁻¹E‖ \lt 1, with E a bound on the
  error of J; 1/2 gives the margin of 2 on E and needs no look at the data.
- δJ is a bound on J's error only if the error falls with h like a truncation error. The step ratio ‖J(4h) −
  J(2h)‖/‖J(2h) − J(h)‖ is 4 for truncation and below 1 for noise. R1 on the real jump: **0.41 at M = 1 and 0.81 at M =
  3**, so the differences are integrator noise. A noise error does not shrink with h and can have a part common to all
  steps; it bounds nothing. K5 is *numerical evidence* that J is nonsingular to the noise between steps, which is what
  the note says in different words.
- There is no control that fails. R1 plants a function with a known Jacobian: smooth cubic error (ratio 4, E = 6×10⁻⁵ ≥
  true error 5×10⁻⁶, Neumann 8×10⁻⁵ passes), noise 10⁻⁶ (E bounds the true error, passes), noise 10⁻³ (Neumann 21,
  fails) and a singular Jacobian (16, fails). `--mutate=noise|singular` exit 1.
  With E = max of the two differences and bound 1/2 the real jump gives 4.7×10⁻⁵ (M = 1) and 0.096 (M = 3): passes.

Also, the K5 rows do not reproduce digit for digit (K0 to K4 do). Rerun against `data/simple_zero.csv`: the Newton step
at the zero 2.3×10⁻¹⁰ against 8.7×10⁻¹¹ (M 1) and 1.9×10⁻¹¹ against 1.7×10⁻¹¹ (M 3); ‖J⁻¹δJ‖ 1.9×10⁻⁵ against 3.0×10⁻⁵
(M 1) and 2.8×10⁻⁴ against 5.1×10⁻⁴ (M 3). Same orders: do not quote these rows to two digits.

```diff
-was replaced by ‖J⁻¹δJ‖ \lt 0.1, chosen after the numbers were seen.
+was replaced by ‖J⁻¹E‖ \lt 1/2, E the larger of ‖J(2h) − J(h)‖ and ‖J(4h) − J(2h)‖. At both zeros those two differ by
+less than a factor 4 (0.4 and 0.8): E is the integrator's noise, not a truncation error, and the criterion is *numerical evidence*.
```

## 7. [wording] The 8.7 against the box

‖J_box⁻¹(J − J_box)‖ = 8.7 (rerun 8.74) is not a defect. The jump agrees with the box to 2.2×10⁻⁶ of each column, inside
the box's own radius 3.6×10⁻⁶; the box's smallest scaled singular value is 3×10⁻⁷, and the same ratio taken with its own
radius would be about 14. So no raw-norm Neumann bound exists even for the certified enclosure: Krawczyk preconditions.
The note's reading (nonsingularity at M = 3 rests on the box) is right. State that the jump lies inside the box.

## 8. [wording] The name

The note proves a statement about S(a) := f(u₁; a), the fast part of the jump at one point, and §1 says so. The title
and verdict say "the multipliers" (the first-exponential coefficient). A_stokes_link_review finding 2 says the converse
needs Levinson. Propose: "the jump's fast part at u₁ has a nonsingular Jacobian". Also A_all_truncation §11 (b) still
says simplicity does not follow for M > 7; add "(it follows from A_simple_zero, given H1)".

## 9. [wording] Which M

| M | program | status | covered |
|---|---|---|---|
| 1, 3, 5, 7 | Theorem A(M) boxes | *certified* | without H1 |
| odd ≥ 261 | T (A_all_truncation) | *certified*, reviewed | yes, given H1 |
| odd 135 to 259 | T′ (A_all_truncation2, at 5048c72ce) | not reviewed | only if T′ passes review |
| 1 to 37, 45, 61, 101, 199 | first program, §9.2 runs, `data/trunc_cut.csv` | not reviewed, one run each | at those M |
| odd 1 to 25 | second program (A_cut_second) | not reviewed | at those M |
| odd 39 to 43, 47 to 59, 63 to 99, 103 to 133 | none | | **no** (45 values; 44 since the run at M = 39) |

R2 reads `trunc_cut.csv` (23 rows, all `closes=True`) against the note's list: equal; `--mutate=cover` (199 dropped)
exit 1. The verdict's "every odd M ≥ 261" is the only reviewed range; the note should list the 45 uncovered values.

## 10. [wording] The script on a singular J
My planted fault `dupcol` (the last Jacobian column copied from the first) makes `simple_zero_check.py` stop with a
ZeroDivisionError from mpmath at the inverse, exit 1, and no criterion line. Catch it as
`norm_inverse_times_step_difference inf` and print FAIL, as R1 does.

Commands, exit codes and decisive lines for every run are in REPORT_360zrev.md. Plants: `jumpsign` (a sign in the jump)
exit 1 by the K5 Newton step; `dupcol` exit 1 by the exception of 10, so no criterion fired.
