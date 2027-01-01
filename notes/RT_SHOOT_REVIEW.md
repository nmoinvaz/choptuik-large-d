# RT_SHOOT_REVIEW: independent review of the RT shooting solver

Issue #1328. Reviewer: task agent on dh370, 2026-12-24 to 2026-12-25. Branch `wip/i1328-review` (from
`wip/i1326-rt-lowd`), scripts in [`solver/rt/review/`](../solver/rt/review/), raw output in folder `I1328-review-dh370/`
of the raw-data repository.

Code under review: `solver/rt/shoot/src/eqs.rs`, `main.rs`, `solver/rt/rt_shoot.py`, `solver/rt/rt_shoot_eqs_check.py`
on `wip/i1326-rt-lowd`, and `eqs.rs` / `main.rs` of `wip/rt-speed` 336ab323f. System:
[RT_FORMULATION.md](RT_FORMULATION.md) and Reiterer and Trubowitz, arXiv:1203.3766 (read in full; the paper's file is
not in the raw folder).

## Verdict

| question | answer |
|---|---|
| RT equations of the solver (`eqs.rs`, both versions) | equal term by term to my own derivation for general D, up to the scalar's normalization (ω₄ here is √(n/2) times mine; the factor is 1 at D = 4) |
| first_D4_M48, first_D3.05_M64 | solve Einstein's equations at the accuracy of the state (constraints ≤ 9×10⁻¹⁴ and ≤ 1.7×10⁻¹¹) |
| second_a (D 3.05, M 128, Δ 8.7655…) | solves Einstein's equations at the accuracy of the state (constraints ≤ 4×10⁻¹⁰, state accuracy about 10⁻⁹): a second solution, not the first one |
| second_b (D 3.43125, M 64, Δ 8.9336…) | does not solve Einstein's equations: constraints 0.05–0.14, d₃ − d₂ at the centre 0.25. It solves the solver's constraint-free system to 7×10⁻²⁹ |
| turn-claim states (D 3.0015 … 3.0000787) | all six solve the equations as well as their M allows; no constraint stands out |
| faults (section 4) | six of eight faults move the residual of the true state to 0.1–1.6 and the faulted Newton fails; the Δ factor on μ (F3) is caught only by Δ against the csv; reading d₂ for d₃ in Δ (F8) is caught by nothing, it is an identity on a solution |
| what the solver's checks miss | the residual does not test three constraint modes; only the constraint printout (and Δ against the csv) is sensitive to them (section 2) |

## 1. The system, derived before reading the solver (item 1)

[step1_derivation.md](../solver/rt/review/step1_derivation.md) was written at 2026-12-24 23:42 UTC (`date -u`), before
eqs.rs, rt_shoot_eqs_check.py or RT_FORMULATION.md was opened. It derives, for general D (n = D − 2):

* Equations Ω₂,₃,₄^σ, the constraint Ω₂♯^σ and the E = μ + ξ(ω₁ − S₂)/2 relations, from the paper's (11) at n = 2 and
  from an independent warped-product reduction of the D-dimensional field equations (`d1_general.py`, `d1_check4.py`;
  the five field equations lie in the span of the Ωₙ to 6×10⁻¹⁵ at n = 2, 3, 21/20, 47/10; three planted errors fail).
* The first-order system in ξ for ω₁, s_i, d_i (b_i, a_i of step1_derivation.md): ∂ξ s_i = (a − ξb)/(1 − ξ²), ∂ξ d_i =
  (ξa − b)/(1 − ξ²), with the closedness equation b_i free of sources.
* Regularity at ξ = 0: ω₁(0) = s_i(0) = 0, d₂(0) = d₃(0) (from the constraint at order ξ⁰); free g, h = d₄(0), μ.
  Frobenius series to order ξ⁵ (`d1_frob0.py`, `d1_frob0b.py`).
* Regularity at ξ = 1: (∂τ + μ)ω_i⁺ = −G_i, ω_i⁻ free, and the constraint Ω₂♯⁻ at order ε⁰ ties the three free ω_i⁻ to
  two. E is periodic only if the mean of ω₂⁻ − ω₃⁻ vanishes at ξ = 1 (`d1_frob1.py`).
* Count: free data g, h (2 functions) at the centre, two at the cone, plus μ and the phase. The solver carries seven end
  functions (d₂, d₃, d₄ at the centre; ω₂⁺, ω₂⁻, ω₃⁻, ω₄⁻ at the cone) and matches seven functions per node, so its ends
  have three more modes than mine. Those three (d₃ − d₂ at ξ = 0, the cone's Ω₂♯⁻ at ε⁰, the mean of ω₂⁻ − ω₃⁻) are
  constraint modes. The solver's equations do not impose them and its residual does not see them.

### Comparison with the solver (term by term)

`d1_compare.py` puts the solver's ξ-derivatives (transcribed from `T_i`, `R_i`, `der` of rt_shoot_eqs_check.py and
`quads` of eqs.rs) into my Ω's at random rational points. Result at n = 33/10 (`d1_compare.log`):

| quantity | remainder |
|---|---|
| Ω₂^±, Ω₄^± | 0 |
| Ω₃^± | ∝ (kk² − n/2): vanishes with ω₄,mine = √(n/2) ω₄,solver |
| ∂ξ ω₁ from Ω₁⁺ + Ω₁⁻ | equal (−93683/15680) |
| mutation R1 / R2 / R3 / R4 (coefficient × 1.001) | ∂ξ ω₁ differs / Ω₂⁻ = −3.5×10⁻⁴ / Ω₃ root moves / Ω₄ = −2.8×10⁻⁴·kk |

So eqs.rs agrees with the paper's equations up to the normalization of φ. RT_FORMULATION.md section 2 records the same
normalization discrepancy between RT and EEG. It does not touch Δ or μ.

* `rt_shoot_eqs_check.py` is symbolic only: it checks the formulas of its own transcription of `quads`, not eqs.rs. The
  same holds for `rt_eqs_check.py`. Nothing in the repository runs eqs.rs against the symbolic check (a transcription
  slip in eqs.rs would pass both).
* wip/rt-speed eqs.rs 336ab323f: r1–r4 are the same polynomials, refactored (checked algebraically equal). I did not
  find a difference in the equations. main.rs of rt-speed adds `regrid`, `--jac=f64|full`, `--ends=f64|dtn|dd`, a
  quasi-Newton step; none of them adds a constraint check, and Newton stops on the residual only.
* The solver's `constraint` printout is the w_t part of Ω₁, not my Ω₂♯ (section 2).

## 2. My own program: the end series and interior segments at the states (item 2)

`rt_indep.py` (gmpy2 mpfr, the arithmetic of mpmath, 40–45 digits; shares no code with the solver or with
`rt_model.py`). For each state it builds, from the state's data only: the centre Frobenius series at the first node (kc
terms), the cone series at the last node (ks terms), Taylor steps between nodes (kt terms, sub-stepped by up to 6
phases), with the τ-derivatives spectral in the M harmonics. It reports the mismatch of each propagated value against
the state at the next node, the constraints Ω₂♯^± and the E τ-relation at every node, `d₃ − d₂` at the centre, the
cone's mean(m₂ − m₃) and Ω₂♯⁻ at ε⁰, min E, the harmonic tails, and Δ by the paper's K (section 3).

Self-tests (`--mutate=`): `dtau` (sign of ∂τ in the centre start), `mu` (μ × (1 + 10⁻⁶)), `nolin` (drops the linear term
of G₄), `shift` (state read one grid point late), `kk1` (ω₄ unscaled). Planted truth: my Frobenius series against the
closed form at order 1, and my Taylor steps against a synthetic centre series (agree to 10⁻⁴⁸ where the reference series
converges; `--pl` sets the spacing of the planted points inside its radius).

### Results

All numbers from `r_*.log`, `r2_*.log`, `turn/out/*.log` in the raw folder. "meet" is the largest mismatch of any of the
seven fields at a node. Constraints are the largest over nodes of |Ω₂♯^±|.

| state | D | M | meet at centre / cone | segments | max \|Ω₂♯^±\| | max E τ-rel | \|d₃ − d₂\|(0) | solver's own residual \| C |
|---|---|---|---|---|---|---|---|---|
| first_D4_M48 | 4 | 48 | 1.3×10⁻¹³ / 8×10⁻¹⁴ | ≤ 8×10⁻¹⁴ | 9×10⁻¹⁴ | 1.4×10⁻¹³ | 1.3×10⁻¹³ | 3×10⁻³⁰ \| 5.6×10⁻¹³ |
| first_D3.05_M64 | 3.05 | 64 | 2.4×10⁻¹¹ / 2×10⁻¹² | ≤ 4.5×10⁻¹¹ | 1.7×10⁻¹¹ | 2.8×10⁻¹⁰ | 1.1×10⁻¹² | 4×10⁻²⁹ \| 1.4×10⁻⁹ |
| second_a | 3.05 | 128 | 4×10⁻¹¹ / 1.8×10⁻¹¹ | ≤ 4.4×10⁻¹⁰ | 4.1×10⁻¹⁰ | 4.8×10⁻⁹ | 1.4×10⁻¹¹ | 1.8×10⁻²⁸ \| 3.2×10⁻⁸ |
| second_b | 3.43125 | 64 | 7.9×10⁻² / 5×10⁻² | 1.2×10⁻¹ … 1.4×10⁻² | 1.4×10⁻¹ | 8.3×10⁻² | 2.5×10⁻¹ | 6.9×10⁻²⁹ \| 2.3×10⁻¹ |

Beyond the table: for second_a the cone's mean(m₂ − m₃) is 1.8×10⁻²², Ω₂♯⁻ at ε⁰ 1.8×10⁻¹¹ and min E 0.263. For second_b
they are 2.4×10⁻³, 3.3×10⁻² and 0.264, and the top harmonics of its centre data are 2.6×10⁻⁶ (second_a 8×10⁻⁹).

**The meeting and the constraint are different tests.** The interior segments of second_b do not meet at 10⁻¹…10⁻²,
although the solver's residual is 7×10⁻²⁹. The reason: where the constraint fails, the solver's equation for ∂ξω₁ (from
Ω₁, which carries the constraint terms) and mine (from E) differ, and so do the ends it starts from. The solver solved a
system whose solution is not a solution of Einstein's equations. At the first states both equations give the same ω₁
because the constraint holds.

### Verdicts on the two offered second solutions (written before looking at our logs or notes)

* **second_a: consistent with Einstein's equations at the state's accuracy** (about 10⁻⁹, from the 128 points: its
  top-half harmonics are 8×10⁻⁹). d₃ = d₂ at the centre to 1.4×10⁻¹¹, constraints ≤ 4×10⁻¹⁰, the cone conditions met to
  10⁻¹¹…10⁻²², min E positive. Its Δ = 8.7655017058422763 is a different solution from the first one at the same D
  (2.4849…).
* **second_b: not a solution.** It lies on the constraint-free solutions of the solver's system. The residual 7×10⁻²⁹
  proves only that Newton converged.

## 3. The formula for Δ (item 3)

From the paper's (15b), K = 2πμ − ∫₀^{2π} ω₃(τ, 0) dτ, with the paper's Δ = 2K. At ξ = 0 the parity ω₃⁺(τ, 0) =
−ω₃⁻(τ, 0) holds, so d₃(0) = ω₃⁺ − ω₃⁻ = −2ω₃⁻ and

    Δ = 2K = 4πμ + 2π⟨ω₃⁺ − ω₃⁻⟩(ξ = 0),   ⟨·⟩ the mean over τ,

which is `delta()` of main.rs and the `info` line of rt_shoot.py. At ξ = 1, ω₃⁻ is a free end function and K can also be
read from the cone data: D⁻ = −∂τ there, so ∮ ω₃⁻(τ, 1) dτ gives the same K (the closing of the self-similarity map).
`delta_cone.py` (own reader) forms Δ both ways at 27+ digits:

| state | Δ (centre) | cone − centre |
|---|---|---|
| first_D4_M48 | 3.445452402227821349971511871 | 8×10⁻³² |
| first_D3.05_M64 | 2.484927163787912582224981721 | 2×10⁻³¹ |
| second_a | 8.765501705842276309632075997 | 3×10⁻³¹ |
| second_b | 8.933576419328501413500909830 | 3×10⁻³¹ |

The two forms agree for every state including the false root. They are one number on the state's data, so the agreement
checks my reading of the format and the formula, not the physical Δ. Against the csv: first_D4_M48 Δ agrees with
`hp/data/delta_all.csv` to 27 digits (3.445452402227821349971511871 vs 3.445452402227821349971511914892);
first_D3.05_M64 differs from the csv by 2.9×10⁻¹⁷ (the csv's own err 1.9×10⁻¹³, M 512).

## 4. Faults, one per copy (item 4)

Scratch copies `faults/F0…F8` of `solver/rt/shoot` (F0 unmodified), one edit each (`mk.sh`). Each is run through
`faultruns/run_fault.sh`: its residual at the true state, its own Newton from the true state, its residual at its
result. Checks: the solver's residual (max|F|), its constraint printout C, Δ against `delta_all.csv`, and my program on
the faulted result. True references: Δ(D 4, M 48) = 3.4454524022278213499715119 and Δ(D 3.05, M 64) =
2.4849271637879126112, both `hp/data/delta_all.csv`. "Newton" is the faulted solver's own Newton from the true state (6
steps, 3 for the reruns F6b and F2b, 50 min cap per run on a shared machine). Constraint C is the solver's printout of
the result's state.

| copy | edit | residual max\|F\| at the true state | faulted Newton | Δ of its result (true) | caught by |
|---|---|---|---|---|---|
| F1 | R3: `uu - vv` to `uu + vv` (D 4, M 48) | 1.6 | no result in 50 min, stopped | – | residual (1.6 at the true state) |
| F2 | R3's `c3 = n3*n2` to `n3*2` (D 3.05, M 64) | 1.7×10⁻¹ | no result in 50 min (6 steps) and 55 min (3 steps) | – | residual; invisible at D 4 (n = 2) |
| F3 | `delta()` without the factor 2 on μ (both states) | 3×10⁻³⁰ / 4×10⁻²⁹ (unchanged) | – | 2.3879 (3.4455); 1.6307 (2.4849) | Δ against the csv only; residual and C unchanged |
| F4 | cone κ₄: `mf - m2` to `mf + m2` (D 4, M 48) | 2.1×10⁻¹ | \|F\| 2.1×10⁻¹ to 9.8×10⁻³, "Refused", NOT SOLVED | 2.2748 (3.4455) | residual (not solved), Δ, C 4.4×10⁻³ |
| F5 | R4: `cs(s4,s2) - cs(d4,d2)` to `+` (D 4, M 48) | 6.3×10⁻¹ | \|F\| 6.3×10⁻¹ to 5.1×10⁻¹, "Refused", NOT SOLVED | 3.7658 (3.4455) | residual (not solved), Δ, C 2.6×10⁻¹ |
| F6 | R2: `mul_pwr2(2)` to `(4)` (D 4, M 48) | 1.9×10⁻¹ | 3 steps: \|F\| 1.9×10⁻¹ to 1.0×10⁻¹, MaxIter, NOT SOLVED | 3.1716 (3.4455) | residual (not solved), Δ, C 2.2×10⁻² |
| F7 | cone `w` divisor `n3` to `n2` (D 4, M 48) | 3.0×10⁻¹ | stops: `series_lus: order 0: singular or non-finite pivot (NaN)` | – | residual; the solver's own error |
| F8 | `delta()` sums `d₂` (`g(j)`) instead of `d₃` (`g(M+j)`) | 3×10⁻³⁰ / 4×10⁻²⁹ (unchanged) | – | at D 4 3.44545240222782134997151193 (F0 …151187); at D 3.05 it differs from F0 by 3×10⁻²⁵ | **none**: d₃ = d₂ at ξ = 0 on a solution (the regularity condition), so the fault changes Δ only by the constraint mode d₃ − d₂ |

My program on the faulted results (`faultruns/F4_D4.indep.log`, `F5_D4.indep.log`): F4: series at ξ = 0.1 vs state
3×10⁻³ to 1×10⁻²,
|d₃ − d₂|(0) 1.4×10⁻², segments 2×10⁻³ to 9×10⁻³, constraints Ω₂♯ 2×10⁻³; F5: series 2×10⁻² to 1×10⁻¹, |d₃ − d₂|(0) 0.41,
segments 2×10⁻² to 2×10⁻¹. Both fail. The residual that is not driven to 10⁻²⁸ already says so.

Reading:

* A fault in the equations moves the residual of the true state to O(0.1–1) (F1, F2 at D 3.05, F4–F7). It is caught by
  the residual alone, because the true state is a root of the correct equations and of nothing else. The faulted Newton
  then does not converge (F4, F5, F6), stops (F7) or is too slow to finish in 50 min (F1, F2).
* A faulted solver that did converge to its own solution would show the fault in C, Δ and my program, not in the
  residual. None did, so this is not exercised here; it is why the check on Δ and C must stay.
* A fault in the output (F3) is invisible to the residual and to C and is caught only by Δ against the csv (a factor of
  2 on μ is 30–40% of Δ).
* F8 is not caught by any check, at any accuracy that can be tested: Δ moves by 3×10⁻²⁵, below every reference (the
  csv's err is 10⁻¹³). On a solved state d₃(t, 0) = d₂(t, 0) exactly, so `delta()` reads the same number from either. It
  matters only on a state off the constraint surface (second_b: d₃ − d₂ = 0.25 at the centre, where `delta()` reads the
  d₃ it was given). Reported, not a defect in a solution.
* F2 shows what a D-dependent coefficient hides: at D 4 the fault is the identity, so a comparison made only at D 4 (the
  paper's own case) cannot see it. Every coefficient with n = D − 2 must be tested at a second D (the first_D3.05
  resid 1.7×10⁻¹).

## 5. What the agreement with our own forms shows (item 5)

RT agrees with our form at D 3.1 to 8×10⁻²⁴ and at D 3.05 to 3×10⁻¹⁷, from states that were our mapped solutions.

It shows:

* The RT equations of eqs.rs and our equations have the same solution at those D, to the digits quoted, within the
  neighborhood Newton explores. A wrong coefficient in eqs.rs would not leave our mapped state a root (faults F1, F2,
  F4–F7 move the residual of the true state to 0.1–1.6).
* The mapping `gg_to_rt.py` and the reading of Δ are right there.
* Newton did not wander: the solved state is within roundoff of the mapped one.

It does not show:

* That the RT solver finds solutions on its own. The start is our solution, and Newton converges to the nearest root.
  For second_b the same procedure converged to a root of the residual that is not a solution.
* That the equations are complete. The residual has no constraint modes (three, section 1). At the first states the
  constraint holds because the state came from our solution; the solver would not have noticed otherwise.
* Uniqueness or branch: the agreement at 3×10⁻¹⁷ at D 3.05 is on the first solution. second_a is a second solution at
  the same D that the agreement says nothing about.
* An accuracy beyond the references: the comparison at 3×10⁻¹⁷ is limited by the csv's err (1.9×10⁻¹³) and by M 64 (top
  harmonics 7.5×10⁻¹¹). A residual of 4×10⁻²⁹ tests the solver's own equations only.

## 6. The turn claim: the first solution's Δ below D 3.0015

A separate agent's states in `out-1328rev/turn/`. Own program with kc 60 (170 below D 3.0001), ks 80, kt 60, sub-step
phase ≤ 6. Series orders were chosen from the last terms: the centre series' last term is 10⁻¹⁸ to 10⁻⁴³, the cone's
10⁻¹⁸ to 10⁻³⁰, the Taylor steps' 10⁻⁴⁹ to 10⁻⁵⁸, all far below the mismatches (≥ 10⁻¹⁴) that are quoted, so the
mismatches are the state's, not my truncation. At D 3.0000787 the centre series needs about 170 terms (last term 8×10⁻³⁴
at 170; with 60 the residual is the series).

| state | M | Δ (my K, centre; cone gives the same to 10⁻³⁰) | centre / cone meet | segments (w, worst) | max \|Ω₂♯^±\| | max E τ-rel | top harmonics (k ≥ 3M/8) | min E |
|---|---|---|---|---|---|---|---|---|
| w_D3.0015 | 96 | 1.918710097293812514685987956 | 4.1×10⁻¹¹ / 2.7×10⁻¹³ | 5×10⁻¹⁰ | 4.8×10⁻¹¹ | 1.0×10⁻⁸ | 2.8×10⁻⁹ | 0.127 |
| w_D3.00125 | 96 | 1.917195197981170241136809528 | 8.4×10⁻¹¹ / 5.2×10⁻¹³ | 1.1×10⁻⁹ | 1.1×10⁻¹⁰ | 2.5×10⁻⁸ | – | 0.127 |
| w_D3.001 | 96 | 1.917424356177448896140326107 | 1.7×10⁻¹⁰ / 9.9×10⁻¹³ | 2.5×10⁻⁹ | 2.6×10⁻¹⁰ | 6.2×10⁻⁸ | 1.2×10⁻⁸ | 0.127 |
| w_D3.001_M128 | 128 | 1.917424356177448895972677302 | 9.3×10⁻¹⁵ / 5.6×10⁻¹⁷ | 1.4×10⁻¹³ | 3.4×10⁻¹⁴ | 1.1×10⁻¹¹ | 1.2×10⁻¹¹ | 0.117 |
| w_D3.000312_M128 | 128 | 1.947347065967036134226172965 | 4.5×10⁻¹² / 3.4×10⁻¹⁴ | 6×10⁻¹¹ | 9.1×10⁻¹² | 3.3×10⁻⁹ | 3.7×10⁻¹⁰ | 0.131 |
| w_D3.0000787_M128 | 128 | 2.019185244551932341900957567 | 5.8×10⁻¹⁰ / 4×10⁻¹² | 6×10⁻⁹ | 1.5×10⁻⁹ | 5.6×10⁻⁷ | 4.7×10⁻⁸ | 0.138 |
| first_D3.05_M64 (reference) | 64 | 2.484927163787912582224981721 | 2.4×10⁻¹¹ / 2×10⁻¹² | 4.5×10⁻¹¹ | 1.7×10⁻¹¹ | 2.8×10⁻¹⁰ | – | – |

* Every state solves the equations as well as the known good first_D3.05 state does, scaled by its M. Going from 96 to
  128 points at D 3.001 lowers the mismatch from 2.5×10⁻⁹ to 1.4×10⁻¹³ and the constraints from 2.6×10⁻¹⁰ to 3.4×10⁻¹⁴
  (the false root does not scale: at second_b the constraint is O(0.1) and top harmonics of 10⁻⁶).
* No constraint stands out against the harmonics; at the false root they exceed them by 10⁴ (0.05–0.14 against top
  harmonics of 2.6×10⁻⁶).
* **Δ at D 3.001 agrees between M 96 and M 128** to 1.7×10⁻¹⁹ (my K, my reader; that agent's 1.7×10⁻¹⁹). The minimum of
  Δ near D 3.00115 therefore does not depend on the resolution. Mutations of my program on w_D3.001, its M128 state and
  w_D3.0015 all fire (below).

Mutations of my program (`mut.sh`, `mut128.sh`, `mut15.sh`; planted wrong by one edit each: `dtau` the sign of the ∂τ
term in the centre series, `mu` μ(1 + 10⁻⁶), `nolin` the linear n μ/2 term of the series recursion dropped, `shift` the
state read one grid point late (in t), `kk1` ω₄'s scale √(n/2) set to 1). "Constraints" is the largest of Ω₂♯^± and the
E τ-relation over the nodes. Each fires where it should: `dtau` touches the centre series only (the cone, segments and
constraints do not use it), `mu` everything at 10⁻⁶ to 10⁻⁴, the others O(1) or more.

| state | mutation | centre meets | cone meets | segments | constraints |
|---|---|---|---|---|---|
| w_D3.001 | none | 1.7e-10 | 9.9e-13 | 2.5e-09 | 6.2e-08 |
| w_D3.001 | dtau | 7.6e+00 | 9.9e-13 | 2.5e-09 | 6.2e-08 |
| w_D3.001 | mu | 3.2e-06 | 4.1e-06 | 1.6e-04 | 9.9e-07 |
| w_D3.001 | nolin | 2.5e+00 | 5.1e-03 | 2.5e-09 | 6.2e-08 |
| w_D3.001 | shift | 2.0e+21 | 7.5e+18 | 8.6e+00 | 6.2e-08 |
| w_D3.001 | kk1 | 4.3e+00 | 7.8e-03 | 1.1e+02 | 2.8e+00 |
| w_D3.001_M128 | none | 9.3e-15 | 5.6e-17 | 1.4e-13 | 1.1e-11 |
| w_D3.001_M128 | dtau | 5.6e+00 | 5.6e-17 | 1.4e-13 | 1.1e-11 |
| w_D3.001_M128 | mu | 2.7e-06 | 3.5e-06 | 1.6e-04 | 9.9e-07 |
| w_D3.001_M128 | nolin | 1.6e+00 | 3.2e-03 | 1.4e-13 | 1.1e-11 |
| w_D3.001_M128 | shift | 2.3e+11 | 5.2e+05 | 7.2e+00 | 1.1e-11 |
| w_D3.001_M128 | kk1 | 2.5e+00 | 3.4e-03 | 2.3e+01 | 2.8e+00 |
| w_D3.0015 | none | 4.1e-11 | 2.7e-13 | 5.0e-10 | 1.0e-08 |
| w_D3.0015 | dtau | 7.1e+00 | 2.7e-13 | 5.0e-10 | 1.0e-08 |
| w_D3.0015 | mu | 3.1e-06 | 3.1e-06 | 1.2e-04 | 9.4e-07 |
| w_D3.0015 | nolin | 2.3e+00 | 4.5e-03 | 5.0e-10 | 1.0e-08 |
| w_D3.0015 | shift | 7.0e+21 | 2.1e+19 | 6.3e+00 | 1.0e-08 |
| w_D3.0015 | kk1 | 3.8e+00 | 6.7e-03 | 8.7e+01 | 2.6e+00 |

Baselines: the unmutated rows are the first row of each state. `mu` is the weakest control (10⁻⁶ in a series and 10⁻⁴ in
the segments), still 10²–10⁹ above the unmutated residuals of the M128 and M96 states.

## Discrepancies and items reported, not fixed

1. The solver's residual omits three constraint modes (section 1); second_b is a state with residual 7×10⁻²⁹ and
   constraint 0.23. Reported. The `constraint` printout is the w_t part of Ω₁ (solver's C), not Ω₂♯.
2. φ's normalization differs from the paper's by √(n/2) (RT_FORMULATION.md section 2); no effect on μ, Δ.
3. The base build (`wip/i1326-rt-lowd` without feature `all-sizes`) cannot run M = 128; the rt-speed build does.
4. `d1_compare.py` had no working `--mutate` (the coefficient helper was unused); it has one now.
5. Planted Taylor check: the synthetic centre series has a small radius near D 3.0–3.05, so its far segments fail unless
   the planted points sit inside the radius (`--pl`). This is the control's truncation.
6. hc on dh370 could not reach macbook-air-m3 (ssh host key), so the states were copied by a separate agent.
7. rt-speed's `lus(…, k0)` and `left_state(x)` and the quasi-Newton path were read, not run end to end; no fault was
   injected there.

## Files

    solver/rt/review/                      scripts (this branch)
      step1_derivation.md                  item 1, timestamped
      d1_*.py                              derivation checks, d1_compare.py
      rt_indep.py                          my program (items 2, 3, turn claim)
      mk.sh build.sh run_fault.sh batch.sh fault copies and their runs
      delta_cone.py                        Δ from the cone data (formula check)
      mut.sh mut128.sh mut15.sh mut_table.py  mutation controls of my program
      stage_raw.sh                         copies the outputs into the raw folder
    raw: I1328-review-dh370/               logs, json, resid logs, fault logs, state hashes
