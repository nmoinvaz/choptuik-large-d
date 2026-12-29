# FRONT_SLOPE_review: an independent review of FRONT_SLOPE.md (#1326)

Review of [FRONT_SLOPE.md](FRONT_SLOPE.md) and its code. The reviewer took no part in that work. Status words as in
[AGENTS.md](../AGENTS.md). Scripts: [solver/newmath/review/front_slope/](../solver/newmath/review/front_slope/). The
note itself is not edited; each finding gives the text to change.

The changes of all 17 findings are in the note since then. The words quoted below as standing in the note are those of
the reviewed text.

## Verdict

| claim | verdict |
|---|---|
| a₁ = −ψ†R₀/ψ†b from the solution at D = ∞ alone | stands |
| the values of a₁ for solutions 1 to 3 | stand: an independent discretization agrees |
| Theorem 1 under (T1), (T2) | stands; one step of Lemma 3 needs a sentence (finding 7) |
| solution 1 needs no unproved hypothesis | stands |
| solutions 2 and 3: the zeros of 1 − K are the physical modes | **overclaimed** (finding 1) |
| the enclosure a₁ ∈ [2.5433, 3.5216] | stands after outward rounding: [2.5432, 3.5217] (finding 4) |
| the point symmetries and their weights | stand |
| Lemma 5 | the rate statement stands; a sign and the "physical mode" sentence are wrong (findings 5, 6) |
| the commands of section 7 | run and reproduce, but their inputs are in no repository (finding 8) |

No finding changes a₁, Theorem 1's conclusion for solution 1, or γ = 1/2 − a₁/(4n) + O(1/n²).

## Findings

### 1. error: "physical modes are the zeros of 1 − K" is proved for solution 1 only

The table of section 2, "Which hypotheses hold", says "same" for solutions 2 and 3. Theorem E of
[A_all_modes_energy.md](A_all_modes_energy.md) rests on the certificates of solution 1 (the solution for D ≥ 200, sup|c|
≤ 1.5376, the count of [A_all_modes_box.md](A_all_modes_box.md)). So does Theorem A of
[A_all_modes_smooth.md](A_all_modes_smooth.md), which it uses. For solutions 2 and 3 there is only Theorem 2 of
[A_all_modes_disc.md](A_all_modes_disc.md), which covers modes analytic on a disc.

Replace the row with:

> | the physical modes are the zeros of 1 − K | *proved* for e ≤ e₁ (Theorem E of
> [A_all_modes_energy.md](A_all_modes_energy.md), [A_all_modes_disc.md](A_all_modes_disc.md) Theorem 2: r′ > e m² holds
> for small e) | *proved* for the modes analytic at u = 0 on a disc of radius > e‖c‖² (disc.md Theorem 2); smooth modes
> that are not analytic there are not covered | the same as solution 2, where a branch exists |

Replace "Solution 2 is *proved* with (T2)'s simplicity as *numerical evidence*." with:

> Solution 2 is *proved*, for the modes analytic on that disc, with (T2)'s simplicity as *numerical evidence*.

### 2. error: `front_slope.py symbolic` does not exist

Sections 1.2 and 1.3 cite it. It prints the usage and exits 1. The symbolic checks run inside `check`. In both places
replace `front_slope.py symbolic` with `front_slope.py check STATE`.

### 3. error: 1.4 (b) quotes a ratio as |ψ†v|/|v|

7×10⁻¹⁰ is (|ψ†v|/|v|)/(|ψ†b|/|b|). |ψ†v|/|v| itself is 1.6×10⁻¹¹. Replace the sentence "Numerically … *numerical
evidence*)." with:

> Numerically |ψ†v|/|v| = 1.6×10⁻¹¹, which is 7×10⁻¹⁰ of |ψ†b|/|b| = 2×10⁻² (block J 44, M 13, solution 1; *numerical
> evidence*).

The other sizes of 1.4 (c) stand: 2.6×10⁻² at J 30, M 9 and |(A + 2)b|/|b| = 0.79.

### 4. error: the enclosures are rounded inward

The CSV has [2.543297, 3.521607]; the rerun here has [2.543272, 3.521632]. [AGENTS.md](../AGENTS.md) asks for outward
rounding.

| where | now | replace with |
|---|---|---|
| verdict, section 3, section 4 (display and table row 56) | [2.5433, 3.5216] | [2.5432, 3.5217] |
| section 4 table, row 52 | [0.2109, 5.8541] | [0.2108, 5.8541] |
| section 4 table, row g or rE | [−0.446, 0.597] | [−0.446, 0.598] |
| section 4 table, row r1 | [2.2185, 3.6948] | [2.2184, 3.6949] |

The row "gauge", [1.868, 2.587], is correct.

### 5. error: a sign in Lemma 5

With S_a as defined, Ψ∘S_Δ = e^{−wΔ}Ψ. Example: X = ∂_s has w = 2, and differentiating Φ(e^Δ t, e^{2Δ}s) = Φ(t, s) in s
gives Ψ∘S_Δ = e^{−2Δ}Ψ. The conclusion Ψ = e^{wτ}(periodic) is right, with τ = −ln(−t), and the line of the proof with
S_Δ𝒢_hΦ is right with S_Δ acting on solutions. Replace "Ψ∘S_Δ = e^{wΔ}Ψ with the sign of the convention above" with:

> Ψ∘S_Δ = e^{−wΔ}Ψ

### 6. error: "not a relabeling" does not give a physical mode

X = ∂_φ is not a relabeling and Ψ = (1, 0) is not zero. The table of the same section says it is no mode, since (Y, Z,
E, c) do not change. The proof shows only that Ψ solves the linearized equations and how it scales. Replace "If Ψ ≠ 0
and X is not a relabeling of the coordinates, the mode is a physical mode of the rate w" with:

> If the variation that Ψ induces in (Y, Z, E, c) is neither zero nor that of a relabeling of the time, the mode is a
> physical mode of the rate w

### 7. gap: Lemma 3 (ii) does not reach the variation of the mode

The bound ‖(L_E⁻¹ − 1)f‖_r ≤ Ce‖f‖_ρ needs f in 𝒜(ρ). The background fields are there. The variation ε is built from
the mode, which is only in 𝒜(r′), and ‖L_E⁻¹ − 1‖ on 𝒜(r′) is near 1 for every small e (0.99999, 0.999875, 0.998752 at
e = 10⁻², 10⁻³, 10⁻⁴ on the truncation tested). The lemma is still true: ε enters K only through I(ε), or with a factor
e, and ‖I(L_E⁻¹ − 1)‖ ≤ r′e₁ on the diagonal part, since I raises the power by one and divides by 2(j + 1)
(`lemma3_norms.py`, which fails with `--mutate=noI`). After "c_e − c₀ = O(e) in 𝒜(ρ)." add:

> The variations ε and γ of a mode are only in 𝒜(r′), where L_E⁻¹ − 1 is not small. But ε enters K only through γ =
> cI(ε), or with an explicit factor e, and I(L_E⁻¹ − 1) has norm O(e) on 𝒜(r′): I(u^j) = u^{j+1}/(2(j + 1)) cancels the
> factor 2e₁(1 + j).

### 8. gap: the folders section 7 and section 4 cite are not in the raw-data repositories

The note cites I1326-slopeproof (states n1 to n7, `cert/b_main.log`) and I1326-slopeproof-sprite (`center/`). On
2026-12-28 neither was on `main` or a branch of choptuik-large-d-raw or choptuik-large-d-raw2. A clone cannot run the
commands. This review used copies of n1 to n3 and of the center (sha256 prefix b8c874d4107d8b16); n4 to n7 were not
available. Those copies are in the folder `I1326-sloperev-mm5/in/` of choptuik-large-d-raw2 (commit 78da623). Push the
two folders, or name where they are.

### 9. gap: the fit values of solutions 2 to 5 have no source

`front_slope.py` says no file of the repository holds them. [AGENTS.md](../AGENTS.md): "Never quote a number that is not
in a file in the repository with a script that produces it." For solutions 2 and 3 the formula agrees to their rounding.
For 4 and 5 it does not (−6.67455 against −6.672, −9.568 against −9.62), so "the misses … are the fits' accuracy, not
the formula's" is not supported. Replace that sentence's conclusion with:

> the misses of 3×10⁻⁴ (2), 1×10⁻⁴ (3), 2×10⁻³ (4) and 5×10⁻² (5) cannot be assigned: the fits' accuracy is unknown (the
> two blocks agree to 10⁻⁶, 3×10⁻⁶, 2×10⁻⁴, 9×10⁻⁴).

The values also have three or four digits, not three. The same source is named in a comment of `front_slope.py`
("as quoted in the task of #1326"); replace those words and the parenthesis after them with "no file of the repository
holds them".

### 10. unclear: Theorem 1 counts the odd harmonics only

𝒜₁ holds the odd harmonics. A mode with even harmonics near 2 is a mode with odd harmonics near 2 ± iω. The count of
[A_all_modes.md](A_all_modes.md) has none there at D = ∞ (only 0, 1 and 2 for Re λ ≥ −0.1, |Im λ| ≤ ω), so by the same
perturbation argument there is none for small e. After Theorem 1 add:

> The modes with even harmonics near 2 are those with odd harmonics near 2 ± iω. For solution 1 there are none at e = 0
> ([A_all_modes.md](A_all_modes.md) section 1), hence none for small e.

### 11. unclear: why the control r1 is not detected

r1 enters the enclosure correctly: with the term multiplied by f the center is 3.0325 + 0.0758(f − 1) (f = 40 gives
5.989, f = −40 gives −0.0755). But the half-width also grows, by about 0.5 per unit of f (0.83 at f = 1, 21.2 at 40,
20.7 at −40, J 48). So no multiple of r1 can push the fit out of the enclosure: at f = 40 and f = −40 it is still
inside, and the exit is 1 only because a₁ > 0 is lost. "Below the half-width" is true and not all. Replace the sentence
"The control `r1` is not caught by the enclosure; …" with:

> The control `r1` is not caught by the enclosure, and no multiple of that term would be: its error bound grows faster
> than its effect on the center. The float64 check (`front_slope.py check --mutate=r1`) does catch it.

### 12. gap: small omissions in the certificate's error bound

`front_slope_cert.py` says it proves an enclosure. Two things are not in its bound. `opA`, `opB` and η̂ use the center's
ω as exact, with no term for the 2.2×10⁻¹⁵ radius. The last steps (`ddiv`, `dmul`, the sums of `solve`) are float64
without outward rounding. By an estimate by hand, not computed, neither can move a printed digit of an interval of
half-width 0.49. Add to "Trusted code":

> Not in the bound: the center's error of ω in the multipliers, and outward rounding of the last float64 steps; both are
> far below the printed digits.

### 13. wording: the budget of the enclosure

"The relative error of each of a, a′ is 4% and the part from s is 3%, the sum is the 16%" does not add up as written.
Replace with:

> The budget: a and a′ each have a relative error of about 4% from their solve and 3 to 4% from s; the two sum to the
> 16% of the half-width 0.489.

### 14. wording: what (T1) uses

Theorem 1 (b) uses that the fields are real. In (T1) replace "there are solutions (Y_e, ω_e) ∈ 𝒜₁(ρ) × ℝ" with "there
are real solutions (Y_e, ω_e) ∈ 𝒜₁(ρ) × ℝ".

### 15. wording: Lemma 3 (i) and Lemma 4

- The denominators of A_{λ,e} and B_λ hold ω_e, not ω₀. The difference is bounded and O(|ω_e − ω₀|). Say so in (i).
- Lemma 4's x(0) must lie in the ball about x̄(e). It does for small e, by continuity.
- "I did not recheck it": in [nk_box.py](../solver/inner_conv/nk_box.py) the certificate's conclusion is for the true F,
  with the tail term τ added on the box, so H̃ is covered. Replace the last two sentences of section 2 with: "The
  certificate's statement holds for the true F: `nk_box.py` adds on the box what freezing the factor above a power
  changes (τ; A_all.md section 7)."

### 16. wording: the growing pairs of solution 11

Nine fastest rates are listed, for solutions 2 to 10, and the conclusion names 2 to 11. `mode_field.csv` has solution 11
(6.8565 ± 2.4338i), and the conclusion holds for it. The conclusion rests on numerical rates. Replace "of solutions 2 to
10 are" with "of solutions 2 to 11 are", "and 6.3576" with "6.3576 and 6.8565", and add "(*numerical evidence*, from the
rates)" after the bold sentence.

### 17. wording: section 6 and the references to the task

- "The columns: a₁ real part and the largest imaginary part (roundoff)": the table has no imaginary part. Say "the real
  part of a₁ (the imaginary parts, at most 8.0×10⁻¹⁰, are in the CSV)".
- "The ± of nothing here is an error bar" should read "Nothing in this table is an error bar".
- The note refers to people and messages a reader does not have: lines 12 and 13, the heading of section 1.6 and its
  "Four points for", section 6's "quoted in" sentence, and section 7's parenthesis on `in/`. Name the file
  (`solver/newmath/front_slope.py`) and drop the rest. Lines 12 and 13 can read: "The code needs no fix. Why the
  relabeling of time and the first correction of the background do not appear is shown in 1.4 and 1.5."
- Lines 3, 23 and 316 say there is no review. This file reviews the code of section 4; there is still no second
  implementation of it.

## What was checked, and how

**The formula.** Derived before reading the note, from the docstrings of `conv_v.py` and `mode_finite.py`. The shift
identity, the two break terms, the elimination and the gauge agree with sections 1 and 1.4. One step that derivation
could not close, ψ†(η̂ x_time) = 0, the note proves in 1.4 (b), and the proof is right.

**An independent number.** `indep_a1.py` with `indep_core.py`: its own time-domain residual, an exact Jacobian by the
complex step, and a₁ = −ψ†(∂A/∂e)v/ψ†v with the background's correction dX/de. It uses neither the shift identity nor
the elimination. It also solves at finite e and takes (λ − 2)/e. It shares with `front_slope.py` the state files, the
equations and the truncation |μ| ≤ M + 1.

| solution | adjoint | finite e, extrapolated | `front_slope.py` |
|---|---|---|---|
| 1 | 3.03245217 | 3.03244965 | 3.03245217 |
| 2 | −0.47266312 | −0.47266880 | −0.47266300 |
| 3 | −3.66311590 | not run | −3.66311600 |

The differences are those of the two discretizations and of a two-point extrapolation; none is an error bar.
`indep_a1.py --mutate=noX1` gives −21.22, and `indep_fit.py --mutate=shift` exits 1.

**Theorem 1.** The only term with e times a derivative that is not a background field is inside A_{λ,e}, and it is
bounded with a constant that does not grow. Gohberg–Sigal gives exactly one zero on 𝒜₁(r′), with multiplicity, and
Theorem 2 of disc.md lifts a mode of the smaller disc. The left null vector, the Lyapunov–Schmidt step and its signs are
right. (T1) follows from the contraction of the cited certificate (Lemma 4). (T2) as cited is algebraic simplicity (a
count with multiplicity).

**The enclosure.** The closing test derived from Lemma 6 is the one in the code. The stored run repeats: center
3.032452167583, half-width 0.4892, θ 0.6221, exit 0, 44 s and 8.5 GB on an M5 Pro (the note: 111 s, 4 GB). The other
rows repeat: g exit 1, gauge exit 1, columns exit 1, border exit 1, the block 52, 43 exit 0 with half-width 2.822, and
k = 1 has a largest column of 4.8×10⁵. The center's own certificate closes within 2.1×10⁻¹⁵ by its log, inside the
2.2×10⁻¹⁵ used; it was not rerun.

**The symmetries.** `sym_check.py` sets up the determining equations by its own prolongation and reduces them without
the note's list. It passes, and fails with each of `--mutate=weight`, `eq`, `extra`.

**The commands of the note.** `symmetries`, `mode_finite.py check`, `check` and its four mutations, `table` for
solutions 1 to 3, `continue` and `finite` with `--mutate=a1` give the exits and numbers of the note. The finite-D
eigenvalues agree with `front_slope_finite.csv` to 12 digits.

**Not checked.** `table` and section 1.6's statements for solutions 4 to 7 (no states), the certificate of the center,
Kato and Olver (marked unverified in the note), `fixedpoint.py` line by line.

## Commands and exits

From `solver/newmath/review/front_slope/`, with STATE and CENTER from `I1326-sloperev-mm5/in/` of choptuik-large-d-raw2
(n1.txt sha256 prefix 3f10a8603a8474d7, n2.txt 69b38d51e95519da, n3.txt d4753962af44bb2c). The logs of the runs are in
the same folder (commit 78da623).

| command | exit |
|---|---|
| `indep_a1.py STATE OUT.json --e=1e-4` (and `--e=5e-5`; n2 `--e=1e-4,5e-5`; n3 `--e=`) | 0 |
| `indep_fit.py indep_fit.csv --target=3.032452168 --sol=1 OUT1.json OUT1b.json` (likewise 2, 3) | 0; `--mutate=shift` 1 |
| `lemma3_norms.py` | 0; `--mutate=noI` 1 |
| `note_numbers.py n1.txt` | 0; `--mutate=nok` 1 |
| `sym_check.py` | 0; `--mutate=weight`, `eq`, `extra` 1 |
| `cert_scaled.py 1 run CENTER --J=48 --M=41 --x=4/5 --k=2` | 0 |
| the same with the factor 40 or −40 | 1 |
