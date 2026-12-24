# Form S with the fast mode factored out (#1126)

#1126 asked whether writing each field as e^{nS(x)} A(x), with S from the equations' leading large-n balance, gives a
horizon element whose order does not grow with D. Today's gated order is ks ≈ n + 600: 32700 at D 32000, 50600 at
D 50000 and 100600 at D 10⁵, where one residual takes 27 min on 8 threads (#1124). The prior work is the factored
horizon segment of #491 ([FACTORED_HORIZON.md](FACTORED_HORIZON.md), `solver/factored_horizon_sympy.py`), the
direct solves of #1088, the Möbius horizon variable of #1090 and the relaxed series products of #1096.

The checks are in `solver/factored_s/` (commands in section 10). Throughout, n = D − 2, N = n/2, z = x², the light
cone is at x = 1 and the last node is x_l ≈ 0.70. The Möbius variable is t = (1 − z)/(1 + az), and t_l is its value
at x_l. The status words are AGENTS.md's. Raw output is in the raw-data repository's folder `I1126-mac/`.

## Verdicts

- **Step 3 passes.** The slow factor A₀ needs order 138 at D 10³ and 136 at D 10⁵ for 10⁻⁶⁴ at the last node
  (section 4). Today's horizon order at D 10⁵ is 100600.
- **Step 4 passes at D 10³–8000 and 2·10⁴: those states carry no fast band at the join.** With hp's own 2π and
  d/dθ matrices, A₀ alone (no order ≥ N) meets each state's own residual. The band that an exact-2π series shows is
  the shift of Δ that hp's double-double 2π makes, to 2·10⁻¹² relative at D 250.
- **At D 10⁴ step 4 fails in m's rows.** That state holds p₁'s harmonics 5–31 off the solution, and it
  carries a band of 8.3·10⁻²² at the join, 1300 times its residual. hp's own ks scan shows the same 8.333·10⁻²²
  (section 5). It is the freeze's, not the solution's.
- **Step 6 passes.** The regular solution has F₁ = 0 on [0, x_l], by the centre's exponents, so the interior is F₀
  alone. F₀'s steps at 10⁻⁶⁴ go from 50 at D 10³ to 6 at D 10⁵, against today's 186 to 12886 (section 6). One residual,
  horizon and interior together, shrinks to 0.56× (orders) and 0.39× (products) of its D 10³ size, while today's grows
  69× and 4.0·10³× (section 7).
- **Open** (section 9): whether a Newton solve with A₀ alone determines Δ as well as today's, and whether one centre
  series to x_l joins A₀ stably without interior nodes. D 10⁵ is a guess state, not a converged one.

## 1. The phase S (step 1)

Form S's fields are p, m, c and the slaved B = 1/a² (hp/src/form_s.rs). On the converged states G = O(1/n),
c − 1 = O(1/n) and p, m = O(n^{−1/2}), so the only O(n) terms of the p and m equations are n S_x and (n/2)c(p + m).
`derive_s.py` checks 1–8 (checked symbolically):

- **The leading balance.** With (p, m) = e^{nS}(P, M), the O(n) part of the p and m equations is a 2 × 2 matrix
  N(S) acting on (P, M). For S = S(x) its determinant is x S_x (x(x² − c²)S_x − c²). The roots are S_x = 0, the
  slow mode with U = p + m = 0, and S_x = c²/(x(x² − c²)), the fast mode with U = cV.
- **S at c = 1.** S₀ = ½ ln((1 − z)/z), so E = e^{nS₀} = ((1 − z)/z)^{n/2}. In the Möbius variable
  E = ((1 + a)t/(1 − t))^{N} for every a. Its coefficient of t^{N+j} is (1 + a)^N C(N + j − 1, j).
- **One factor on every field (the issue's form) is exact but costly.** Then (p, m) = E(P, M) carries the slow
  component as E⁻¹Y. That has an O(n) log-derivative and a pole of order N at the horizon.
- **The trans-series keeps O(1) scales.** Each field is F₀ + E F₁ + E² F₂ + …, and the E^j part of every equation is
  E^j times an expression free of E. The O(n) block of order j is N(jS₀′), with det N(jS₀′) = j(j − 1)/(x² − 1).
  So only F₀ (slow) and F₁ (fast) carry free data, and F_j for j ≥ 2 is slaved algebraically.
- Emparan and Herzog (RMP 92, 045005, Sec. III.F) treat such "non-perturbative, or trans-series, corrections" in 1/n
  for large-D quasinormal modes; the form here is that structure for form S's equations.

## 2. Breakdown points and the join (step 2)

`derive_s.py` checks 9–12 (checked symbolically):

- **No real turning point.** For the θ harmonic j (κ = j/n) the eikonal's discriminant vanishes at
  x² = c²/(4ωκ(ωκ + i)), which is complex for κ ≠ 0. |x_tp| of the top harmonic is 0.70 at D 250, 1.17 at D 1000 and
  14.5 at D 10⁵, so the breakdown leaves the real interval as D grows. Harmonic j of F₁ carries (1 − x²)^{−iωj}.
- **The regular singular points.** |S₀″|/(nS₀′²) ≤ 2/n on [0, 1]. The exact exponents are 1 and 1 − n at the centre
  and σ = (N − 1 + g − iλ)/(1 − g) at the horizon, against WKB's −n and N.
- **The anti-Stokes line.** Re S₀ = 0 is Re z = ½, at x* = 1/√2 on the axis. A last node d/n inside x* has
  E(x_l) = e^{2√2 d}; the ladder's last nodes have ln E(x_l) ≈ 20 at D 10⁵.
- **The join.** With E_N = ((1 + a)t/(1 − t))^N, a series Y in t has exactly one split Y = Σ_j E_N^j A_j with
  deg A_j < N. The horizon element's value at the last node is Σ_j E_N(t_l)^j A_j(t_l). For K < N, A₀'s series to
  order K is form S's own horizon series to that order.

## 3. The coefficient profiles as a check of S

The profiles test S without fitting it. E^j's coefficient of t^k is (1 + a)^m Γ(k)/(Γ(m) Γ(k − m + 1)) with
m = jn/2, so the local exponent m(k) = k + 1 − k|y_k|/|y_{k+1}| (|y_k| the 2-norm over θ) is exactly m on E^j and
m + O(1) on E^j A_j. The test is that f_k = m(k)/(n/2) sits at an integer j ≥ 1, with nothing fitted: m comes from D
alone. `profile_s.py` forms the series with `mobius_mp.py` (the mpmath reference of form_s.rs `horizon_mob`, which
shares no code with `derive_s.py`) at two precisions and drops the orders where they disagree. Its criteria, fixed
before the runs, are over k ∈ [0.6n, ks − 1]: median |f_k − j_k| ≤ 0.10, at least 80% of the orders within 0.10 and
none at j = 0. The controls replace n by 1.2n and 0.8n, and each must fail.

| state | a | ks | orders tested | dropped | median \|f − j\| (U, V, X, c) | within 0.10 | controls 1.2n, 0.8n (median) | verdict |
|---|---|---|---|---|---|---|---|---|
| D 250 | 0 | 422 | 149–421, all j = 1 | 0 | 0.0038, 0.0038, 0.0036, 0.0078 | 0.96 | 0.164, 0.255: FAIL, FAIL | PASS |
| D 1000 | 8 | 900 | 599–899 | 0 | 0.3165, 0.3162, 0.3144, 0.3154 | 0.19, 0.19, 0.17, 0.14 | 0.165, 0.253 (U) | FAIL |
| D 1000 | 0 | 900 | 599–899, all j = 1 | 0 | 0.0032, 0.0032, 0.0038, 0.0052 | 1.00 | 0.164, 0.254 (U): FAIL, FAIL | PASS |

The planted check (`profile_s.py --planted`, D 1000 at a = 8, ks 1500) passes, and its control fails.

The D 1000 run at a = 8 does not test S. At a = 8 the image of z = ∞ is t = −1/8, inside the disc of the series in t.
Its coefficients grow by 7.6 to 8.9 per order in every field and window (`tools/growth.py`,
`profiles/D1000_a8_growth.log`), against 1/|t| = 8 there. So m(k) measures that singularity, not E's. Ten of the
twelve windows lie within 10% of 8. U and V at orders 300–600 lie 11% above it, which the image of z = ∞ alone does
not explain. The rerun at a = 0 puts z = ∞ at t = −∞, and there every tested order sits at j = 1: the growth rate is
n S₀′'s to a median of 0.003–0.005 of N, and 100 and 140 digits agree at every order.

## 4. Band 0's order against D (step 3)

`band0_s.py` forms A₀'s series (the orders below N) at a = 1, K = 230 and 80 digits. It finds k₀, the first order
from which every tail of the series at t_l stays below 10⁻⁶⁴ of the sum, for each field, and takes the largest over
the fields. Its pass rule asks for k₀ ≤ K − 20 and a last term below 10⁻⁶⁷ of the sum. The planted tails
(ρ = 0.3, 0.5, 0.8) give the exact k₀, and the control `--mutate=term` (the last term in place of the tail) fails.

| D | N | t_l | k₀ | decay per order ρ (U) | verdict |
|---|---|---|---|---|---|
| 250 | 124 | 0.342282 | 231 | 0.938 | beyond K (N < k₀) |
| 1000 | 499 | 0.342282 | 138 | 0.343 | PASS |
| 2000 | 999 | 0.337797 | 136 | 0.3343 | PASS |
| 4000 | 1999 | 0.337797 | 137 | 0.336 | PASS |
| 8000 | 3999 | 0.334446 | 136 | 0.3335 | PASS |
| 10⁴ | 4999 | 0.334223 | 136 | 0.3334 | PASS |
| 2·10⁴ (two states) | 9999 | 0.333778 | 136 | 0.3334 | PASS |
| 10⁵ | 49999 | 0.333422 | 136 | 0.3333 | PASS |

**Step 3 passes:** A₀'s order goes from 138 at D 10³ to 136 at D 10⁵, a ratio of 0.99 against the bar of 2. Today's
gated order at D 10⁵ is 100600.

ρ equals t_l to three digits at every D ≥ 1000. So A₀'s radius of convergence in t is 1 at a = 1, where z = 0 maps
to t = 1 and z = ∞ to t = −1. An inference, not measured: for a > 1 the image of z = ∞, t = −1/a, moves inside the
unit disc, so a = 1 is the best Möbius variable for A₀. At D 250, N = 124 lies below k₀: band 0 alone cannot reach the
bar, and the element needs N > k₀, about D ≥ 280.

## 5. The fast band at the join (step 4)

The question is whether a converged state's horizon series carries a band E¹A₁ at the last node, or A₀ alone meets
the node. At D ≥ 1000 the series in `band0_s.py` stops at K = 230 < N, so it holds no order ≥ N: it is A₀ exactly.
`join_s.py` forms its join rows (p, m, c at x_l against the last node) on each converged state. The criterion, fixed
before the runs, is |F_fact| ≤ 2 |F_ref|, where F_ref is the state's own recorded max |F|.

**The reference solves.** Each F_ref is the residual of hp's converged solve of that state, as its record states it:

| D | state | F_ref | arithmetic of F_ref |
|---|---|---|---|
| 1000, 2000, 4000, 8000 | `I1098-mac-a/ladder_records` | 2.3·10⁻⁵³, 2.5·10⁻⁵⁷, 6.2·10⁻⁵², 3.6·10⁻⁵⁹ | octo-double (`direct_s.jsonl`, `F_check_precision` od) |
| 10⁴ | `I1088-mac-a/form_s/ks_scan/D10000_converged_step.npz` | 6.4·10⁻²⁵ | quad-double (meta `step_res` qd) |
| 2·10⁴ | `I1098-mm5/ladder/D20000/tail/release_ls_h13_D20000.0000_step.npz` | 4.6·10⁻³⁸ | the release step's inner solve at its floor (`release_ls.jsonl` line 1; arithmetic not recorded) |

The series is formed in mpmath at 80 digits. Every constant hp uses is reproduced: ω with multidouble's DD::TWO_PI, and
the d/dθ matrices as hp's quad- and octo-double lanes apply them (`form_s.dmat_corr`, good to about 2⁻¹⁵⁹), and the −ω
D_e·1 term of X₀'s equation (form_s.rs `horizon_mob`: those matrices' rows sum to their own rounding, not to 0; #1140).
The control of the arithmetic is the same series at 120 digits. Without the term, which `profile_s.py` left out until
#1140, the table's D 8000 row read 10⁻⁵⁹·⁹³, 10⁻⁵⁹·⁷⁵, 10⁻⁵⁸·⁶⁶ and the other rows were the same to the two decimals
quoted (the largest move is 0.0015 in the exponent); the series' orders move by 10⁻⁵⁹ of themselves, and every verdict
is unchanged.

| D | A₀ with hp's constants: p, m, c | F_ref | step 4 | exact 2π and exact matrices: p |
|---|---|---|---|---|
| 1000 | 10⁻⁵⁷·⁰⁷, 10⁻⁵⁷·⁰⁵, 10⁻⁵⁶·⁴⁶ | 10⁻⁵²·⁶⁴ | PASS | 10⁻³⁶·²² (FAIL) |
| 2000 | 10⁻⁵⁸·⁰², 10⁻⁵⁸·⁰¹, 10⁻⁵⁷·³⁰ | 10⁻⁵⁶·⁶⁰ | PASS | 10⁻³⁶·⁶⁷ (FAIL) |
| 4000 | 10⁻⁵⁶·⁸⁸, 10⁻⁵⁵·³³, 10⁻⁵⁵·⁸¹ | 10⁻⁵¹·²¹ | PASS | 10⁻³⁷·¹² (FAIL) |
| 8000 | 10⁻⁵⁹·⁹², 10⁻⁵⁹·⁷⁴, 10⁻⁵⁸·⁶² | 10⁻⁵⁸·⁴⁵ | PASS | 10⁻³⁷·⁵⁷ (FAIL) |
| 10⁴ | 10⁻²⁴·⁸⁴, 10⁻²¹·⁰⁸, 10⁻²⁶·¹⁹ | 10⁻²⁴·¹⁹ | FAIL in m: the freeze's band (below) | not informative: F_ref is above both constants' parts |
| 2·10⁴ | 10⁻³⁹·⁰⁵, 10⁻³⁸·⁷¹, 10⁻³⁷·³⁴ | 10⁻³⁷·³⁴ | PASS | 10⁻³⁸·¹⁸ (PASS: below F_ref) |

The controls, each of which fires:

- **Arithmetic.** 80 against 120 digits agree to 10⁻⁷⁹·¹³ (p) at D 1000, 26 digits below the smallest F_ref.
- **2π.** With exact 2π (and exact matrices, whose own part is 10⁻⁵¹·⁶⁶) the join misses by 10⁻³⁶·² to 10⁻³⁷·⁶ at
  D 1000–8000. hp's DD::TWO_PI is 2π(1 + ε), ε = 9.53·10⁻³⁴. Exact 2π with Δ moved to Δ(1 − ε) agrees with the DD-2π
  series to 10⁻⁶⁶·⁷¹ (`D1000_dd80_vs_dDelta`), so 2π enters only through ω.
- **The d/dθ matrices.** DD 2π with exact matrices misses by 10⁻⁵¹·⁶⁶ at D 1000, above F_ref (FAIL).
- **Mutations.** `--mutate=xl` (x_l's sign in p and m) gives 10⁻¹·⁴⁴ at D 10⁴ and 10⁻¹·⁵⁹ at 2·10⁴, and
  `--mutate=block` (the wrong join rows) fails at D 10⁵. `join_s.py --planted` passes, and its `--mutate=xl` fails.

**The frozen harmonics.** Every state above freezes its high harmonics: hp replaces the horizon block's p rows at
the odd harmonics above kfreeze by pins on p₁ (form_s.rs `project_rows`, form_s.py `HeldS`), and imposes m's and c's
rows at every harmonic. kfreeze is 31, 25, 23 and 23 at D 1000–8000 (M 48) and 11 at 2·10⁴ (M 48). At D 10⁴ (M 32)
it is 3, with p₁'s harmonics 5–13 held at the guess's values and 15–31 at zero (`HeldS`).

At D 10⁴ the state carries a band of 8.3·10⁻²² at x_l. Two measurements that share no code agree:

- A₀'s mismatch with the state's last node (`heldm.py`, `join/heldm_D10000.log`) is 8.333·10⁻²² in m and
  8.338·10⁻²² in p. It sits at the held harmonics: 3.5·10⁻²² at k = 5, falling to 8·10⁻³⁵ at k = 31, against
  7·10⁻²⁷ and 7·10⁻²⁶ at k = 1 and 3. dm/dp is −0.99986 at every held harmonic, the slow vector (−1 + O(1/n)), not
  the fast vector's 0.172. So the node's held harmonics are off the regular solution along the slow direction.
- hp's own scan of that state (`I1088-mac-a/form_s/ks_scan/D10000_converged_qd.log`) gives max |F| 8.333·10⁻²² in
  the horizon block when its series stops at order 5100, just above N = 4999, and 6.434·10⁻²⁵ from order 5912 on.
  So hp's series carries 8.3·10⁻²² at x_l in orders 5100–5911, which belong to the band E¹A₁.

A reading, not checked: m's rows are imposed and p's are not, so hp's series meets m by the one freedom A₀ lacks, the
band's amplitude. A₀ alone then misses m by the slow mismatch, 10⁻²¹·⁰⁸ (FAIL). `--held_m 1` leaves m's held rows
out as hp leaves p's and passes (10⁻²⁴·⁸⁴), but that is not hp's residual. At the other states the band stays below
F_ref, which is what their joins measure; their frozen harmonics are smaller.

**The band itself, at D 250.** There N = 124 < K, so the series holds orders ≥ N, and the band's sum v at x_l can be
measured. `band1_dir.py` forms it at Δ and Δ ± 10⁻³⁰ with exact 2π. It is linear in Δ's offset (4.0 decades per 4
decades from 10⁻¹⁶ to 10⁻²⁴, `perturb/jobD.log`). The shift that cancels it is δ* = −1.60620855021·10⁻³³ in all
four fields, to 3.3·10⁻¹⁸ relative. It leaves at most 1.2·10⁻⁹ of the band (|v₀| = 10⁻³⁸·³⁴ in U).
`dd2pi_shift.py` compares δ* with −εΔ, the shift that makes exact 2π give hp's ω: the ratio is 0.999999999998, and the
control (2π rounded to one double) gives −2.4·10⁻¹⁷ (FAIL). So the band at D 250 is the exact-2π series' response to
the 2π the state was solved with. Independently, A₀ and the full series at a = 0 (140 digits, ks 422) differ at the
join by 10⁻³⁸·⁹⁴, the band's size.

A consequence for the records: hp's ω = 2π_DD/Δ makes every converged Δ equal Δ(1 + ε), ε = 9.53·10⁻³⁴. That is
1.6·10⁻³³ at D 250–8000, below the error bars quoted today (D 1000's err_tail is 4.7·10⁻²⁶).

**D 10⁵** has no converged state. On the guess (`jump_ks100600_ph.npz`), A₀'s join matches hp's horizon rows
(#1124's `base8_ks100600.npz`) to 10⁻¹⁹·⁶⁴ (p, harmonics 5–31 projected out), 10⁻²⁰·³⁹ (m) and 10⁻²⁷·¹⁶ (c), where
the rows are 10⁻¹²·²⁶. The `block` and `xl` controls fail.

## 6. The interior (step 6)

**The equations** (`derive_s.py` checks 13 and 14, checked symbolically). On [0, x_l] each field is F₀ + E F₁ + …,
with E = x⁻ⁿ(1 − x²)^{n/2}. The E⁰ part is form S's own equations in F₀. The E¹ part, divided by E, is the G-frame
system with λ = n/(x(x² − 1)), whose only denominators are x, x² − 1 and B.

At the centre E xⁿ → 1, so E grows like x⁻ⁿ as z → 0. F₁'s indicial exponents are 1 and 1 + n for any c(0):

- exponent 1 has the vector (1, 1), the fast mode: E x = x^{1−n}, singular;
- exponent 1 + n has the vector (1, −1): E x^{1+n} = x(1 − x²)^{n/2}, regular, and already in F₀'s family.

So the regular solution's condition on F₁ is that its exponent-1 coefficient vanishes, which leaves F₁ = 0. F₀ is
form S's centre series, and E is never formed in the interior. The controls `--mutate=13`, `--mutate=14` and
`--mutate=sign` fail.

**The measurements** (`interior_s.py`, K 300, the centre recurrence in float64). F₀'s Taylor coefficients about each
x₀ come from its centre series by FFT on a circle. Steps follow hp's planner at order 36 and 10⁻⁶⁴ per step.

| D | M | R_c(F₀) | node match | F₀ rows | F₁ rows | today's steps | F₀ steps, no cap | F₀ steps, hmax 0.05 | K₀ | checks |
|---|---|---|---|---|---|---|---|---|---|---|
| 1000 | 48 | 1.526 | 2.3·10⁻¹⁵ | 2.2·10⁻¹⁶ | 1.3·10⁻¹³ | 186 | 50 | 50 | 184 | PASS |
| 2000 | 48 | 2.133 | 3.3·10⁻¹⁵ | 3.1·10⁻¹⁶ | 4.6·10⁻¹³ | 304 | 31 | 31 | 132 | PASS |
| 4000 | 48 | 2.994 | 3.4·10⁻¹⁵ | 2.2·10⁻¹⁶ | 1.8·10⁻¹² | 583 | 21 | 22 | 102 | PASS |
| 8000 | 48 | 4.203 | 8.5·10⁻¹⁵ | 2.4·10⁻¹⁶ | 9.3·10⁻¹² | 1085 | 16 | 18 | 84 | FAIL (seed law) |
| 10⁴ | 32 | 6.010 | 7.7·10⁻¹⁵ | 2.9·10⁻¹⁶ | 6.4·10⁻¹³ | 1370 | 13 | 16 | 66 | PASS |
| 2·10⁴ | 48 | 6.572 | 9.1·10⁻¹⁵ | 2.5·10⁻¹⁶ | 1.27·10⁻¹⁰ | 2659 | 8 | 16 | 68 | FAIL (F₁ rows) |
| 10⁵ (guess) | 32 | 19.405 | 5.3·10⁻¹¹ | 2.1·10⁻¹⁶ | 8.2·10⁻¹² | 12886 | 6 | 16 | 44 | PASS |

R_c is the root-test radius of F₀'s centre series. The node match is F₀ against the state's node values. K₀ is the
order of one centre series that reaches x_l at 10⁻⁶⁴. Its largest term over the value at x_l is 1.0 at every D, so
the sum has no cancellation. The planted check (f = R/(R − x) at R = 1, 1.5, 4) passes, and its control fails.
`--mutate=n`, `g`, `seed` and `steps` each fail at D 1000.

**Nathan's bar passes.** F₀'s step count goes from 50 to 6 from D 10³ to 10⁵, a ratio of 0.12 against the bar of 2.
With hp's cap hmax 0.05 it goes from 50 to 16 (0.32).

**Where today's steps go.** Today's count grows 69×, from 186 to 12886, spread over every segment from the first node to
x_l (at D 10⁵: 3673, 3104, 2908 and 3201 on [0.3, 0.4], [0.4, 0.5], [0.5, 0.6] and [0.6, 0.707]). Nearly every step is
set by the band E¹: F₀ alone needs 6 of D 10⁵'s 12886. A step's data hold the fast mode at a size δ off the slow
solution, and its order-k coefficient is about δ(n|S₀′|)ᵏ/k!. Inverting hp's planner on each step gives δ, with a fixed
law:

- From each node's seed, δ decays as E over 8 to 19 transient steps (slope 1.000 at D 10⁵, bar 1 ± 0.05).
- It then sits at a floor of 2⁻¹⁰⁷ to 2⁻¹¹¹, the double-double rounding.
- At the floor the planner's step is fixed by h n|S₀′| ≈ 8.3 to 9.0.

So the step density is about n|S₀′(x)|/8.6 at every x, growing as n. The fast mode in today's interior is rounding
regenerated at each node, not part of the solution.

**Failures.**

- **D 8000's seed law.** Segments 0 and 1 have slopes 0.910 and 0.938, outside 1 ± 0.05. The cause is not
  established. That state's plan came from form A's planner on the float64 guess (`form_s_lastnode.py`), and it has
  the smallest seed, 10⁻¹⁶·⁹, with 8 to 9 transient steps.
- **D 2·10⁴'s F₁ rows.** They come out at 1.27·10⁻¹⁰ against the bar of 10⁻¹⁰, a float64 cancellation of 5.5·10⁶ at
  x 0.45 (`interior/f1rows_diag.log`). F₁ = 0 on the regular solution, so this does not touch the verdict.

**What can be realized.** F₀'s local step counts use F₀'s exact coefficients. A stepper in finite precision started
at a node regenerates the fast mode from rounding, as today's does. With λh ≫ 8.6 it then amplifies that mode, so a
local stepper cannot reach those counts. The realizable form is one centre series to x_l at order K₀ (184 at D 10³,
44 at D 10⁵), with R_c(F₀) > x_l at every D. If F₁ were needed, its top harmonic (1 − x²)^{−iα}, α = ω(2M − 1), would
need 898 to 1309 steps at 10⁻⁶⁴, set by M and not by D.

## 7. Cost per residual against D

`cost_s.py` sets one residual's work today beside the factored one. Today's is the horizon series to order ks plus the
interior Taylor steps, each of order kt = 36. The factored one is A₀ to k₀ plus F₀'s centre series to x_l at K₀. The
centre series to the first node is the same in both and is left out. There are two proxies, not timings: orders formed,
and schoolbook coefficient products. hp's products are neither schoolbook nor uniform, so the proxies bracket its cost.

| D | M | ks | today's steps | k₀ | K₀ | orders today | orders factored | ratio | products today | products factored | ratio |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1000 | 48 | 1517 | 186 | 138 | 184 | 8399 | 322 | 26 | 1.28·10⁶ | 2.64·10⁴ | 48 |
| 2000 | 48 | 3417 | 304 | 136 | 132 | 14665 | 268 | 55 | 6.05·10⁶ | 1.8·10⁴ | 337 |
| 4000 | 48 | 4717 | 583 | 137 | 102 | 26288 | 239 | 110 | 1.15·10⁷ | 1.46·10⁴ | 790 |
| 8000 | 48 | 8600 | 1085 | 136 | 84 | 48745 | 220 | 222 | 3.77·10⁷ | 1.28·10⁴ | 2953 |
| 10⁴ | 32 | 13018 | 1370 | 136 | 66 | 63708 | 202 | 315 | 8.57·10⁷ | 1.14·10⁴ | 7498 |
| 2·10⁴ | 48 | 20600 | 2659 | 136 | 68 | 118983 | 204 | 583 | 2.14·10⁸ | 1.16·10⁴ | 18512 |
| 10⁵ | 32 | 100600 | 12886 | 136 | 44 | 577382 | 180 | 3208 | 5.07·10⁹ | 1.02·10⁴ | 496183 |

From D 10³ to 10⁵ the factored orders change by 0.559× and the products by 0.386×, both within the bar of 2. Today's
change by 68.7× and 3.97·10³×. The control `--mutate=today` puts today's sizes in the factored columns and fails.

## 8. What hp needs

- **Horizon.** A₀ is form S's own horizon series below order N, so it needs no new equations: `horizon_mob` at hmob 1
  and ks of k₀ plus a margin, about 160, in place of ks ≈ n + 600. This holds for D ≥ 280, where N > k₀.
- **Interior.** F₀ is form S's centre series (`centre_series_s`), summed to x_l at order K₀ ≤ 184 in the lane's
  precision, with no interior nodes or Taylor steps.
- **The join.** The rows at x_l stay today's last-node rows (p, m and c, as `join_s.py` forms them), with A₀'s sum on
  the horizon side and the centre series' sum on the other. For D ≥ 280 nothing of order ≥ N is formed, so the split
  of section 2 is never computed. No new equations go into `model.rs`.
- **The freeze.** A₀ has no band amplitude, so it cannot meet m's row at a harmonic held off the solution, as hp's
  series does at D 10⁴ (section 5). A factored solve frees p's and m's rows together above kfreeze, or holds no
  harmonic off the solution.
- **Constants.** A state solved this way is comparable with today's only under the same 2π and d/dθ matrices. A
  target below 10⁻³⁶ needs 2π at the lane's precision, and one below 10⁻⁵¹ needs the matrices there too.

## 9. Risks

- **Δ's determination with A₀ alone.** At the converged states the band is zero, but its Δ-derivative is large
  (|w| = 10⁻⁵·⁵⁵ in U at D 250). The join's sensitivity to Δ through A₀ alone is not measured. A Newton solve with A₀
  alone must be shown to return the converged Δ from a perturbed start.
- **The two-series join.** One centre series and A₀ meeting at x_l with no interior nodes is a different shooting
  problem, and its conditioning is not measured.
- **Frozen harmonics.** At D 10⁴ the state's held harmonics carry a band of 8.3·10⁻²² at the join, and A₀ alone
  misses m's rows by that much (section 5). Why hp's other states keep theirs below F_ref is measured, not derived.
- **D 10⁵ is a guess state.** D 250 to 280 has N < k₀, so A₀ alone cannot reach 10⁻⁶⁴.
- **The proxies** in section 7 are not timings.

## 10. Commands

From `solver/factored_s/`, with `ref/inner/mobius_mp.py` copied from
`solver/inner_large_d/mobius_mp.py`. The checks without a state:

```
python3 derive_s.py                       # 14 checks; --mutate=N breaks check N, --mutate=sign takes S -> -S
python3 profile_s.py --planted            # planted truth of the rate window; --mutate=planted must fail
python3 band0_s.py --planted              # planted tails; --mutate=term must fail
python3 join_s.py --planted               # planted join; --mutate=xl must fail
python3 band1_dir.py --planted            # planted Delta shift; --mutate=perp must fail
python3 interior_s.py --planted           # planted radii and step counts; --mutate=radius must fail
```

The runs on states need the raw-data repository (`git clone https://github.com/nmoinvaz/choptuik-large-d-raw`); the
states are listed in `I1126-mac/README.md`, and each folder's job logs hold the exact commands. For example:

```
python3 band0_s.py STATE.npz --mobius ../../ref/inner --K 230 --hmob 1 --dps 80 --two_pi dd --dmat hp --coef A0.npz
python3 join_s.py STATE.npz --coef A0.npz --fref F_REF --held 33:47       # --mutate=xl|block must fail
python3 dd2pi_shift.py D250.npz D250_band1_dir.json                       # --mutate=f64 must fail
python3 heldm.py D10000_converged_step.npz A0.npz                         # --plant=fast must fail
python3 interior_s.py STATE.npz --K 300 --out D.json                      # --mutate=n|g|seed|steps must fail
python3 cost_s.py --interior I1126-mac/interior --band0 I1126-mac/band0 --states DIR   # --mutate=today must fail
```

## 11. The two-series join at small M (#1128)

**Verdict.** With A₀ alone the M-truncated join has no isolated solution (numerical evidence, D 1000, 126 digits). Its
Jacobian has rank 2M + 1 of 3M + 1 at M = 3, 4, 5 and 8: M singular values sit at the noise of the series' order and of
the arithmetic, 2·10⁻⁷⁴ at M 3 and 4.6·10⁻⁶³ at M 8, against the stop rule's 10⁻⁴⁰. The stop rule's two arms both fire,
at M 3 already. I ran M 5 and 8 as asked and stopped there (no D 4000).

- **Δ is not determined.** Δ's unit vector lies 0.9995, 0.9989 and 0.9983 inside the null space at M 3, 5 and 8. With
  Δ held at Δ_M + 0.1, the other 3M unknowns solve the 3M + 1 rows to 2·10⁻⁷⁷ (M 3) and 9·10⁻⁷⁴ (M 5).
- **Newton does not return.** From a start 9·10⁻⁴ (10⁻³ perturbation) or 9·10⁻⁷ away, it lands 5.1 to 6.3 times as far
  away at every M, in 4 steps, with the rows at 10⁻⁶¹ or below. It moves along the solution family.
- **Δ_M − Δ is not a truncation error.** −9.1·10⁻⁴, +2.1·10⁻⁶ and −1.3·10⁻⁸ at M 3, 5 and 8 are where Newton came to
  rest from the stored state's low harmonics, a point of the family. There is no rate per harmonic to give.
- **Cause** (a reading, supported by 11.5 and 11.6, not proved). The null space's left vectors are the p + m rows, the
  fast probe U = p + m. Both series are slow solutions (F₀ by the centre's exponents, A₀ by construction), so U is the
  same function of (V, c) on both sides and the M rows of U say nothing. The slow phase space at x_l is 2M-dimensional
  (V and c), and the join of a 2M-dimensional centre family with an M-dimensional horizon family in it leaves an
  M-dimensional solution family. In hp's residual the horizon series carries the band E¹A₁ (orders ≥ N), whose amplitude
  depends on m_h and Δ. That band is what selects, and A₀ drops it.
- **Control.** With the band in the horizon series (D 300, a = 0, order 506 = 3.4 N) the same code gives a regular J at
  M 3: σ_min 1.6·10⁻⁵, κ 2.4·10⁵, and Newton returns from both perturbed starts (section 11.6).

No certificate is claimed.

### 11.1 The system and the harmonics each M holds

`solver/factored_s/join2_mp.py`. The unknowns are p₁, c₀, m_h and Δ, 3M + 1 numbers. Each field is M samples at
θ_i = iπ/M on the half period, as hp's. The rows are the join at x_l = 0.7 in p, m and c between F₀ (the centre
recurrence of `interior_s.centre0`, order 220) and A₀ (`mobius_mp.py`'s recurrence, a = 1, order 170), then hp's phase
row Σ sin(θ_i) p₁,i. Both series are in 126 digits (gmpy2 mpfr), each with forward-mode tangents, so J is exact.

| M | p₁, m_h, p, m (odd fields) | c₀, c (even fields) |
|---|---|---|
| 3 | k = 1 (cos, sin), 3 (the Nyquist harmonic: cos only) | k = 0, 2 (cos, sin) |
| 4 | k = 1, 3 (cos, sin) | k = 0, 2 (cos, sin), 4 (Nyquist: cos only) |
| 5 | k = 1, 3 (cos, sin), 5 (Nyquist: cos only) | k = 0, 2, 4 (cos, sin) |
| 8 | k = 1, 3, 5, 7 (cos, sin) | k = 0, 2, 4, 6 (cos, sin), 8 (Nyquist: cos only) |

The field is the trigonometric interpolant of its M samples on the 2M-point full period (odd fields change sign under
θ → θ + π, even fields repeat). d/dθ is the interpolant's derivative, which is zero on the Nyquist harmonic. Products
are pointwise on the grid, so harmonics above the held ones alias onto them (collocation, no dealiasing). The start is
the stored M 48 state's p₁, c₀ and m_h interpolated to the M-point grid, keeping the harmonics ≤ M of each parity, with
the state's Δ. The singular values below are of the scaled system hp's `scale_s` uses: the unknowns √n p₁, n (c₀ − 1),
√n m_h and Δ, the rows √n (p, m), n c and 1.

### 11.2 Checks

`python3 join2_mp.py --check --state=STATE.npz` (2.5 minutes, exit 0; STATE.npz as in 11.7). Bars were fixed before the
run and `--mutate` breaks each check.

| check | result | bar |
|---|---|---|
| 1a F₀'s p, m, c against form S's rows E1, E3, E4 at x 0.2, 0.45, 0.6 (B solved here from E5) | 10⁻¹²⁰·⁰ to 10⁻¹²⁰·⁸ | 10⁻⁵⁵ |
| 1a A₀'s rows at x 0.6, 0.7, 0.8, 0.9 | 10⁻⁵⁴·⁷, 10⁻⁷⁸·², 10⁻¹¹¹·¹, 10⁻¹²¹·¹ | 10⁻⁴⁵ |
| 1b A₀ against `mobius_mp.py` (M 4, order 50) | 1.7·10⁻¹²⁴ | 10⁻¹⁰⁰ |
| 1b F₀ against `interior_s.centre0` in float64 (M 4, order 60) | 5.6·10⁻¹² | 10⁻⁹ |
| 2 the stored D 1000 state, M 48, hp's 2π: join rows p (harmonics ≤ 31), m, c | 3.8·10⁻⁵² | 10⁻⁴⁸ |
| 2 the same rows with exact 2π (control, must miss 10⁻⁴⁸) | 9.8·10⁻³⁷ | above 10⁻⁴⁸, below 10⁻³³ |
| 3 J against a central difference quotient (M 3, all 10 columns, step 10⁻³⁵) | 2.0·10⁻⁷⁰ | 10⁻⁶⁰ |

The state's recorded residuals are 2.3·10⁻⁵³ (the octo-double ladder, section 5) and 4.7·10⁻²² (its own meta). The rows
miss the first by 16×. Section 5 finds that a series with hp's 2π and exact d/dθ matrices misses a node of this state by
10⁻⁵¹·⁷, the size of this miss; this code uses exact matrices (and not hp's −ω D_e·1 term), so I read the miss as that
and did not check it further. The p rows at the held harmonics 33 to 47 are 4.8·10⁻⁵⁷. Mutations (`--mutate=` and the
line that fails; each exits 1, section 11.7):

| mutation | what it breaks | failing line |
|---|---|---|
| `centre` | the sign of p_k in F₀'s recurrence | 1a centre 10⁰·⁰, 1b centre 2.0 |
| `horizon` | z₁ of A₀'s Möbius series times 1 + 10⁻³⁰ | 1a horizon 10⁻²⁹·⁶, 1b horizon 6.6·10⁻³⁰ |
| `state` | x_l's sign in p and m | 2: 1.1·10⁻¹ |
| `jac` | the sign of J's Δ column | 3 |

### 11.3 Forecast and score

The forecast (committed before any solve, section 11 as first written) and what came out, for the A₀-alone join at
D 1000:

| quantity | forecast | measured | |
|---|---|---|---|
| Δ_M − Δ at M 3, 5, 8 | 1·10⁻² (10⁻³ to 10⁻¹), 2·10⁻⁴ (10⁻⁵ to 10⁻²), 1·10⁻⁶ (10⁻⁸ to 10⁻⁴) | −9.1·10⁻⁴, 2.1·10⁻⁶, −1.3·10⁻⁸ | M 3 and 5 below range, M 8 inside it; none means anything (11.4) |
| σ_min (scaled) at M 3, 5, 8 | 10⁻⁵, 10⁻⁹, 10⁻¹⁴ | 2·10⁻⁷⁴, 6·10⁻⁸⁴, 5·10⁻⁶³ | wrong by 60 to 70 decades |
| σ_min stays above 10⁻⁴⁰ at M 8 | yes | no | wrong |
| weakest direction in the top harmonic of m_h and p₁ | share above 0.5 | c₀'s k = 0 and 2 (0.84 at M 8) | wrong |
| Newton from the state converges | at most 8 steps | 4 to 5 steps | met |
| 10⁻³ and 10⁻⁶ starts return | yes (10⁻⁶ at every M) | no | wrong |
| time of the runs at M 3, 5, 8 (each with two perturbed starts) | 4, 10, 30 min | 4.7, 11, 26.5 min | met |

The forecast took the weak directions to be the selection directions of SLAVING_REVIEW.md section 5 (σ ~ e^{−4.2k}). In
this join the selection is absent, so the weak directions are exactly null, not small.

### 11.4 Results at D 1000 (A₀ alone)

Newton from the stored state's low harmonics, full steps halved while max |F| does not fall, order 170 (A₀) and 220
(F₀), 420 bits unless noted. σ are of the scaled J; "null" counts those below 10⁻³⁰ of σ_max.

| M | steps | max \|F\| | Δ_M − Δ | σ_max | null | σ_min | weakest above the null | κ |
|---|---|---|---|---|---|---|---|---|
| 3 | 4 (a 5th refused) | 6.7·10⁻⁶⁹ | −9.06·10⁻⁴ | 3.75 | 3 of 3 | 2.2·10⁻⁷⁴ | 1.17·10⁻² | 1.7·10⁷⁴ |
| 4 | 4 | 1.6·10⁻⁷⁶ | −3.25·10⁻⁷ | 3.76 | 4 of 4 | 3.7·10⁻⁸¹ | 2.37·10⁻² | 1.0·10⁸¹ |
| 5 | 4 | 2.1·10⁻⁸⁰ | 2.12·10⁻⁶ | 3.77 | 5 of 5 | 5.9·10⁻⁸⁴ | 1.87·10⁻² | 6.4·10⁸³ |
| 8 | 4 | 5.4·10⁻⁵⁷ | −1.32·10⁻⁸ | 3.80 | 8 of 8 | 4.6·10⁻⁶³ | 2.82·10⁻² | 8.3·10⁶² |
| 8, 700 bits, order 200 | 4 | 1.8·10⁻⁷² | −1.32·10⁻⁸ | 3.80 | 8 of 8 | 1.7·10⁻⁷⁷ | 2.82·10⁻² | 2.2·10⁷⁷ |

The ladder's Δ(1000) is 1.654240854145891716456558… (err 4.7·10⁻²⁶, `hp/data/delta_all.csv`). M 4 is the pilot run
(`pilot/M4_D1000.log`). No ± is quoted: the residual column is max |F| at the last accepted step, a floor set by the
series' order and the arithmetic, not an enclosure or a spread. The null σ are noise, not values, and fall as the order
and the precision rise: at M 3, 3.0·10⁻³⁰ (order 60, tail 3.8·10⁻³¹), 4.1·10⁻³⁹ (order 100, tail 3.9·10⁻⁵⁰), 2.2·10⁻⁷⁴
(order 170, tail 2.8·10⁻⁸³) and 3.6·10⁻⁹³ (order 240, 700 bits, tail 7.7·10⁻¹¹⁶); at M 8, 4.6·10⁻⁶³ at 420 bits and
1.7·10⁻⁷⁷ at 700 bits. So the true σ_min is below every one of these, and the rank is 2M + 1. The unscaled J has the
same null counts (σ_min 5.2·10⁻⁷⁴, 5.4·10⁻⁸⁴ and 1.6·10⁻⁶² at M 3, 5 and 8, σ_max 1.7, 2.0 and 2.3).

**Perturbed starts** (scaled variables, one fixed random direction, entries in [−1, 1] times the size shown; the start's
distance from the solution is the max norm). Both Newton with the LU solve and minimum-norm Newton (pseudo-inverse,
cut 10⁻³⁰) end at the rows' floor in 4 steps and land at the same place:

| M | 10⁻³: start at | lands at | Δ moved | 10⁻⁶: start at | lands at |
|---|---|---|---|---|---|
| 3 | 8.9·10⁻⁴ | 5.5·10⁻³ | 8.1·10⁻⁴ | 8.9·10⁻⁷ | 5.5·10⁻⁶ |
| 5 | 9.5·10⁻⁴ | 4.9·10⁻³ | 5.0·10⁻⁴ | 9.5·10⁻⁷ | 4.9·10⁻⁶ |
| 8 | 9.5·10⁻⁴ | 6.0·10⁻³ | −5.3·10⁻⁵ | 9.5·10⁻⁷ | 6.0·10⁻⁶ |

**Δ held at a shift.** Minimum-norm Newton on the other 3M unknowns with Δ fixed at Δ_M + s reaches the 3M + 1 rows at
3.6·10⁻⁸⁴ (s = 10⁻³ and 10⁻², M 3), 1.9·10⁻⁷⁷ (10⁻¹, M 3), 2.9·10⁻⁸⁴, 2.9·10⁻⁸⁴ and 9.4·10⁻⁷⁴ (M 5), and 2.4·10⁻⁸⁷
(10⁻², M 8, 700 bits). The join accepts any Δ in the range scanned.

### 11.5 What the null space is

| M | null space dimension | p₁ | c₀ | m_h | Δ | left null vectors: p rows, m rows, c rows |
|---|---|---|---|---|---|---|
| 3 | 3 | 0.128 | 1.748 | 0.125 | 0.9995 | 1.498, 1.502, 8·10⁻¹¹ |
| 5 | 5 | 0.328 | 3.373 | 0.300 | 0.9989 | 2.497, 2.503, 1.4·10⁻¹⁰ |
| 8 | 8 | 0.767 | 5.723 | 0.512 | 0.9983 | 3.995, 4.005, 2.3·10⁻¹⁰ |

The columns p₁ to Δ are the squared norms of each block's part of the null space, which add to its dimension. The left
vectors are the rows' null combinations: they are the p rows plus the m rows, Σ p_i m_i of their entries is M/2 to three
digits, and the c rows carry 10⁻¹⁰ and the phase row 10⁻¹¹⁶ or less. So the null combinations of rows are U = p + m. At
M 8 c₀ holds three quarters of every one of its harmonics' dimensions (k = 0: 0.75, 2: 0.64, 4: 0.72, 6: 0.74, 8: 0.75
of the dimensions each has), p₁ at most 0.15 of its and m_h at most 0.08, rising with k (p₁ k = 1: 0.03, 7: 0.15). The
weakest vector is one of the null space's (arbitrary within it); at M 8 it is c₀ k = 0 and 2 at 0.84, p₁ and m_h k = 1
at 0.04 each.

### 11.6 Control: the horizon series with the band

The same code, same rows, with the horizon series carried past N as hp's own is (a = 0, order 506 = 3.4 N at D 300, tail
5.5·10⁻¹¹⁵ at M 3; F₀ order 300), and A₀ alone (a = 1, order 140 < N = 149) at the same D, on the stored state
`release_ls_h31_D300.0000.npz` (M 32; ladder Δ(300) = 1.67817101540087149…). Any difference in J is the band's.

| M | horizon series | J read at | max \|F\| there | σ_max | the 2M + 1 largest end at | the M weakest | κ |
|---|---|---|---|---|---|---|---|
| 3 | A₀ alone | its solution | 1.1·10⁻²⁹ | 3.70 | 2.19·10⁻² | 4.2·10⁻³¹, 6.7·10⁻³³, 7.3·10⁻³⁵ | 5·10³⁴ |
| 3 | band | its solution | 8.4·10⁻⁹⁵ | 3.83 | 2.21·10⁻² | 1.9·10⁻³, 4.8·10⁻⁵, 1.6·10⁻⁵ | 2.4·10⁵ |
| 4 | band | the start | 1.5·10⁻⁴ | 3.73 | 4.36·10⁻² | 6.4·10⁻⁵, 1.9·10⁻⁶, 8.2·10⁻⁷, 1.1·10⁻⁷ | 3.5·10⁷ |
| 5 | A₀ alone | its solution | 6.0·10⁻³³ | 3.74 | 3.48·10⁻² | 4.2·10⁻³⁴, 2.7·10⁻³⁵, 1.5·10⁻³⁵, 2.0·10⁻³⁶, 1.9·10⁻³⁷ | 2·10³⁷ |
| 5 | band | the start | 2.7·10⁻⁴ | 3.74 | 3.48·10⁻² | 2.4·10⁻³, 1.9·10⁻⁴, 8.1·10⁻⁵, 3.2·10⁻⁵, 1.2·10⁻⁶ | 3.1·10⁶ |
| 6 | band | the start | 1.4·10⁻⁵ | 3.82 | 4.71·10⁻² | 2.2·10⁻⁵, 1.9·10⁻⁶, 1.4·10⁻⁷, 5.9·10⁻⁸, 1.4·10⁻⁸, 2.4·10⁻⁹ | 1.6·10⁹ |
| 8 | band | the start | 1.3·10⁻⁶ | 4.17 | 5.13·10⁻² | 1.9·10⁻⁵, 1.9·10⁻⁶, 1.7·10⁻⁸, 1.2·10⁻⁸, 5.9·10⁻⁹, 2.7·10⁻⁹, 6.0·10⁻¹⁰, 8.8·10⁻¹¹ | 4.8·10¹⁰ |

With the band the M weakest σ are small but regular, and the 2M + 1 largest do not change (2.2·10⁻² at M 3 either way).
σ_min with the band falls from 1.6·10⁻⁵ at M 3 to 1.1·10⁻⁷ at M 4, 1.2·10⁻⁶ at M 5, 2.4·10⁻⁹ at M 6 and 8.8·10⁻¹¹ at M 8
(the rows at the start are read where the start's series tails are 10⁻¹⁸ to 10⁻³⁰ at M 4 to 8, far above those of a
solution; J at a solution differs from J there by the start's residual over its scale, not checked). The M 3 solution
has Newton returning from both perturbed starts: from 8.9·10⁻⁴ it ends 7.9·10⁻⁹¹ from its own solution after 6 steps,
from 8.9·10⁻⁷ it ends 2.0·10⁻⁷⁸ away after 4 steps, with the same landing point for the LU solve and the pseudo-inverse.
Δ_3 − Δ(300) = −8.20·10⁻² (−4.9%) with the band, where A₀ alone gives −1.09·10⁻² (a point of its family). The ladder's
Δ(300) has err 1.7·10⁻²⁵.

At D 1000 the band needs order 3 N = 1500 to carry its tail below 10⁻³⁶ at the start (a = 0, M 3): J at the start
(max |F| 3.3·10⁻²) has σ from 32.4 down to 1.0·10⁻², κ 3.2·10³, no null space (not comparable with the table, since the
start is far from a solution there).

Newton does not get from the stored state's low harmonics to a band solution at M 5, M 8 or D 1000. At D 300, M 5: 4
Newton steps, two of them cut to a sixteenth, take max |F| from 2.7·10⁻⁴ to 1.3·10⁻⁵ (stopped there), and 12
Levenberg-Marquardt steps to 2.4·10⁻⁷, falling 1.5% a step. At D 1000, M 3, order 1500: three Newton steps from 3.3·10⁻²
to 6.9·10⁻³, 74 to 286 s a step not counting its Jacobian (stopped). At M 8, D 300, two steps with the step cut to a
quarter (stopped). So the Δ_M − Δ and a rate per harmonic of the band join are not available beyond M 3.

So what the join lacks at D 1000 is the band, and the band is the part of the horizon series whose order grows with D
(here 3 N to 3.4 N, N = n/2). The factoring of the earlier sections removes that growth by dropping the band. This
measurement says the selection needs it back, or an equation for A₁ of its own (the horizon's counterpart of section 6's
F₁ system, with E_N factored out) so that E¹A₁ comes at an order that does not grow with D.

### 11.7 Not done, what is wrong in the notes, commands

- **Not done.** D 4000 and the one more D (the stop rule fired). M above 8. The Jacobian of the M 48 state. Newton from
  the stored state to a band solution at M 4 to 8 (section 11.6). hp's d/dθ matrices and
  its −ω D_e·1 term. The certificate (step 2). Any claim about the M → ∞ system.
- **Notes that read differently now.** Section 9's "the two-series join ... conditioning is not measured" and "Δ's
  determination with A₀ alone" are measured here: not determined. Section 8's "the rows at x_l stay today's last-node
  rows ... for D ≥ 280 nothing of order ≥ N is formed" holds for the residual at a converged state (section 5) and fails
  as the Jacobian of a solve. SLAVING_REVIEW.md section 8, step 1, "σ_min at M 8 is below 10⁻⁴⁰": it is, at every M from
  3.
- **Commands** (from `solver/factored_s/`; STATE.npz is the D 1000 state `release_ls_h31_D1000.0000.npz` of
  `I1098-mac-a/ladder_records/D1000/`; the raw output of these runs is in `I1128-sprite/` of the raw-data repository):

```
python3 join2_mp.py --check --state=STATE.npz          # 7 checks, exit 0; --mutate=centre|horizon|state|jac each exit 1
python3 join2_mp.py --solve --M=5 --D=1000 --state=STATE.npz --pert=1e-3,1e-6 --scan=1e-3,1e-2,1e-1 --out=I1128-sprite/M5
python3 join2_mp.py --solve --M=3 --D=300 --state=STATE300.npz --a=0 --ks=506 --K=300 --pert=1e-3,1e-6 --out=PREFIX
python3 join2_table.py I1128-sprite                    # the table of 11.4; --mutate=rank exits 1
```

## 12. Does the join's conditioning level off with D once the band is kept? (#1128)

**Verdict** (numerical evidence, M = 3, hp's scaling, 126 digits). The reading that σ_min falls exponentially with D is
not supported, so #1128's premise does not fail on this join.

- **At the join's place the weakest singular value does not fall.** At x_l = 0.7, σ_min of the scaled J is 7.7·10⁻⁵ at D
  30, 2.0·10⁻⁵ at D 50, 6.0·10⁻⁶ at D 120 and 6.5·10⁻⁶ at D 200, then rises: 1.6·10⁻⁵ at D 300, 1.2·10⁻⁴ at D 500,
  2.7·10⁻³ at D 700 and 4.6·10⁻³ at D 1000 (18 D from 30 to 1000, `join2_band.csv`). From D 700 it is saturated (below).
  Newton returns from both perturbed starts at every D from 50 to 500 (the perturbed starts were not run at D 30 to 44
  and above 500).
- **σ_min is E(x_l) times a power of n.** E = ((1 − x²)/x²)^{n/2}, the factor the band E¹A₁ carries at x_l, ln E =
  0.0200 n at x_l = 0.7. Over the 17 D from 30 to 700, σ_min n³/E(x_l) lies between 0.72 and 1.43, with no trend. The
  spread is not noise: σ_min oscillates in D with a period close to 2, and its minima stay between 0.69 and 0.80 from D
  50 to 502, with the lowest at the largest D (§12.8). At D 1000 (E = e^{20}) it is 0.010: hp's σ_min is saturated there
  (4.6·10⁻³, the band dominates J, 12.3). Moving x_l at fixed D (§12.3) gives the slope 1.01 of ln σ_min against ln E
  over 98 units of ln E.
- **Divide E out and what is left falls like a power.** σ_min at E = 1 (x_l = 1/√2, or the p + m rows divided by E) is
  5.3·10⁻⁷ at D 120, 2.6·10⁻⁹ at D 700 and 1.3·10⁻⁹ at D 1000. Over the 18 D from 30 to 1000 a power n^−3.01 fits it
  with rms 0.18 in ln σ (3.01, with 2.83 to 3.22 over the windows of 4 or more D spanning a factor 3: a spread over fit
  choices), an exponential e^{−0.0107 D} with rms 1.34 (0.0046 to 0.055 over the same windows). The D 1000 point was not
  in the fits that first suggested the power: the power fitted to the 17 D ≤ 700 gives 8.4·10⁻¹⁰ there, the exponential
  7.0·10⁻¹²; measured 1.28·10⁻⁹.
- **A rescaling that levels it off exists, and it is E(x_l) n^−3.** It is a fit, not derived (the exponent is for hp's
  scaling and M = 3). The M selecting rows (p + m) divided by E(x_l), the band's own size from S₀ alone, remove the
  dependence on the join's place; the n³ is what is left of the band's amplitude at E = 1.
- **Not shown:** M = 5 does not converge (§12.5). The M = 3 result says nothing yet about M → ∞.

### 12.1 What was run

`solver/factored_s/join2_band.py` on `join2_mp.py`'s join with a = 0 and ks = ⌈3.4 N⌉ (N = n/2), F₀ to order 300, 420
bits (126 digits), x_l = 0.7 unless said. Each D is a Newton solve from the neighbouring D's solution in the scaled
unknowns (full steps halved while max |F| does not fall; where Newton did not converge, D was bisected in ln D). A point
counts as converged when max |F| < 10⁻⁶⁰; the table's max |F| are 10⁻⁷¹ to 10⁻¹²⁴. The first point, D 300, comes from
the stored state's low harmonics as in §11.6 (9 steps); its σ spectrum is §11.6's to every digit.

The scaling is hp's `scale_s`, the same rule at every D: unknowns √n p₁, n (c₀ − 1), √n m_h, Δ; rows √n (p, m), n c, 1.
Other scalings: `raw` (J as formed), `equil` (hp's, then every column and row divided by its 2-norm, 3 passes) and
`Uresc` (hp's with the rows U = (p + m)/√2 divided by E(x_l)). "Small" counts σ below 0.1 σ_max. Δ_M is the join's Δ.

### 12.2 σ against D at x_l = 0.7, M = 3

| D | n | steps | Δ_M | σ_min | σ_2 | σ_3 | σ_4 | small | p + m share | returns 10⁻³, 10⁻⁶ | ln E | σ_min n³/E |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 30 | 28 | 10 | 1.957700 | 7.7·10⁻⁵ | 6.2·10⁻⁴ | 0.0905 | 0.107 | 4 | 0.9999 | -, - | 0.56 | 0.964 |
| 33 | 31 | 15 | 1.913269 | 5.5·10⁻⁵ | 4.7·10⁻⁴ | 0.0872 | 0.115 | 4 | 1.0000 | -, - | 0.62 | 0.888 |
| 38 | 36 | 10 | 1.858066 | 6.3·10⁻⁵ | 1.8·10⁻⁴ | 0.0655 | 0.0812 | 4 | 1.0000 | -, - | 0.72 | 1.432 |
| 44 | 42 | 10 | 1.811263 | 3.2·10⁻⁵ | 1.6·10⁻⁴ | 0.0591 | 0.0743 | 4 | 1.0000 | -, - | 0.84 | 1.028 |
| 50 | 48 | 22 | 1.777351 | 2.0·10⁻⁵ | 1.3·10⁻⁴ | 0.0598 | 0.0667 | 4 | 1.0000 | True, True | 0.96 | 0.850 |
| 63.246 | 61.246 | 9 | 1.727810 | 1.9·10⁻⁵ | 4.9·10⁻⁵ | 0.0158 | 0.0556 | 4 | 1.0000 | True, True | 1.23 | 1.313 |
| 80 | 78 | 12 | 1.690647 | 1.1·10⁻⁵ | 3.6·10⁻⁵ | 0.0254 | 0.0476 | 4 | 1.0000 | True, True | 1.56 | 1.145 |
| 84.159 | 82.159 | 11 | 1.683898 | 1.0·10⁻⁵ | 3.5·10⁻⁵ | 0.0117 | 0.0461 | 4 | 1.0000 | True, True | 1.64 | 1.090 |
| 88.535 | 86.535 | 8 | 1.677534 | 7.8·10⁻⁶ | 3.9·10⁻⁵ | 6.5·10⁻³ | 0.0446 | 4 | 1.0000 | True, True | 1.73 | 0.894 |
| 93.138 | 91.138 | 9 | 1.671532 | 6.5·10⁻⁶ | 4.1·10⁻⁵ | 7.9·10⁻³ | 0.0432 | 4 | 1.0000 | True, True | 1.82 | 0.795 |
| 97.98 | 95.98 | 9 | 1.665868 | 9.2·10⁻⁶ | 2.6·10⁻⁵ | 8.6·10⁻³ | 0.0419 | 4 | 1.0000 | True, True | 1.92 | 1.188 |
| 108.432 | 106.432 | 11 | 1.655474 | 8.5·10⁻⁶ | 2.3·10⁻⁵ | 3.8·10⁻³ | 0.0394 | 4 | 1.0000 | True, True | 2.13 | 1.215 |
| 120 | 118 | 11 | 1.646200 | 6.0·10⁻⁶ | 2.8·10⁻⁵ | 3.8·10⁻³ | 0.037 | 4 | 1.0000 | True, True | 2.36 | 0.930 |
| 200 | 198 | 9 | 1.612426 | 6.5·10⁻⁶ | 2.8·10⁻⁵ | 1.5·10⁻³ | 0.0276 | 4 | 1.0000 | True, True | 3.96 | 0.961 |
| 300 | 298 | 9 | 1.596139 | 1.6·10⁻⁵ | 4.8·10⁻⁵ | 1.9·10⁻³ | 0.0221 | 4 | 1.0000 | True, True | 5.96 | 1.102 |
| 500 | 498 | 7 | 1.583410 | 1.2·10⁻⁴ | 8.8·10⁻⁴ | 0.0109 | 0.0169 | 4 | 0.9997 | True, True | 9.96 | 0.716 |
| 700 | 698 | 7 | 1.578040 | 2.7·10⁻³ | 0.0148 | 0.0224 | 0.0955 | 4 | 0.7915 | -, - | 13.96 | 0.782 |
| 1000 | 998 | 7 | 1.574048 | 4.6·10⁻³ | 0.361 | 0.436 | 1.14 | 4 | 0.0021 | -, - | 19.96 | 0.010 |

All of these have 4 small singular values (M + 1) and 6 large ones (2M) with the p + m left vector of σ_min at 1.0000 up
to D 300 (0.9997 at D 500; 0.79 at D 700 and 0.002 at D 1000, the band-dominated regime of 12.3). Δ_M − Δ(D) is
−7.9·10⁻² (D 80), −8.2·10⁻² (120), −8.3·10⁻² (200) and −8.2·10⁻² (300): the M = 3 truncation error is D-uniform to 5%.

Fits of ln σ_min(E = 1) against D (`join2_band.py fit`; ± is the spread over windows, not an interval):

| scaling | power p (all points) | p over windows | rms ln σ | exponential rate per D (all) | over windows | rms ln σ |
|---|---|---|---|---|---|---|
| hp | 3.01 | 2.83 to 3.22 | 0.18 | 0.0107 | 0.0046 to 0.055 | 1.34 |
| raw | 3.25 | 2.76 to 4.34 | 0.35 | 0.0121 | 0.0076 to 0.052 | 1.15 |
| equil | 2.93 | 2.69 to 3.18 | 0.20 | 0.0105 | 0.0044 to 0.052 | 1.30 |

Against hp's scaling the power moves by −0.08 (equil) and +0.24 (raw), and in all three the exponential fits 3 to 7
times worse.

### 12.3 The join's place: σ_min against E(x_l)

The solution of the join does not depend on x_l (both series are slow solutions, so the join holds wherever both
converge): at x_l = 1/√2, max |F| at the x_l = 0.7 solution is 10⁻⁸¹ to 10⁻⁷⁶ at every D from 80 to 1000 (10⁻⁷⁵ at D 98
and 10⁻⁷¹ at D 88.5, where the solutions are less converged); at the other x_l it is 10⁻⁸¹ at 0.75 and 0.8 and 10⁻⁶⁷ to
10⁻⁴¹ at 0.65 to 0.5, where the horizon series' tail sets it. Newton from the D 200 solution returns in one step at x_l
= 0.775 and 0.85. From the perturbed starts it does not return at 0.85, where σ_min is 2·10⁻⁴⁹: it stops 5·10⁻³ and
5·10⁻⁶ away with max |F| at 10⁻³³ and 10⁻⁴⁷. So the scans re-form J at one solution. The rows `moved` are those, the
rows `solve` the Newton solves at the other x_l. The ratio σ_min n³/E (last column) is 0.69 to 1.35 at E = 1 for D 30 to
1000.

| D | x_l | ln E | σ_min hp | σ_min raw | σ_min equil | σ_min Uresc | small | p + m share | σ_min n³/E |
|---|---|---|---|---|---|---|---|---|---|
| 200 | 0.5 | 108.8 | 0.0111 | 0.136 | 5.4·10⁻⁴² | 1.1·10⁻⁴⁸ | 9 | 0.0181 | 0.000 |
| 200 | 0.6 | 57.0 | 0.0111 | 0.15 | 1.1·10⁻²⁰ | 3.3·10⁻²⁶ | 9 | 0.0139 | 0.000 |
| 300 | 0.6 | 85.7 | 8.8·10⁻³ | 0.131 | 2.3·10⁻³² | - | 9 | 0.0091 | 0.000 |
| 200 | 0.65 | 30.9 | 0.0111 | 0.156 | 3.4·10⁻⁹ | 6.5·10⁻¹⁵ | 9 | 0.0126 | 0.000 |
| 300 | 0.65 | 46.6 | 8.8·10⁻³ | 0.137 | 3.6·10⁻¹⁵ | - | 9 | 0.0082 | 0.000 |
| 80 | 0.7 | 1.6 | 1.1·10⁻⁵ | 2.1·10⁻⁵ | 3.2·10⁻⁵ | 2.4·10⁻⁶ | 4 | 1.0000 | 1.145 |
| 88.535 | 0.7 | 1.7 | 7.8·10⁻⁶ | 1.6·10⁻⁵ | 2.2·10⁻⁵ | 1.4·10⁻⁶ | 4 | 1.0000 | 0.894 |
| 93.138 | 0.7 | 1.8 | 6.5·10⁻⁶ | 1.1·10⁻⁵ | 1.8·10⁻⁵ | 1.1·10⁻⁶ | 4 | 1.0000 | 0.795 |
| 97.98 | 0.7 | 1.9 | 9.2·10⁻⁶ | 1.2·10⁻⁵ | 2.5·10⁻⁵ | 1.3·10⁻⁶ | 4 | 1.0000 | 1.188 |
| 108.432 | 0.7 | 2.1 | 8.5·10⁻⁶ | 1.3·10⁻⁵ | 2.4·10⁻⁵ | 1.0·10⁻⁶ | 4 | 1.0000 | 1.215 |
| 700 | 0.7 | 14.0 | 2.7·10⁻³ | 2.7·10⁻³ | 0.0111 | 2.6·10⁻⁹ | 4 | 0.7915 | 0.782 |
| 30 | 0.7071 | 0.0 | 4.4·10⁻⁵ | 8.8·10⁻⁵ | 1.1·10⁻⁴ | 4.4·10⁻⁵ | 4 | 0.9999 | 0.956 |
| 33 | 0.7071 | 0.0 | 2.8·10⁻⁵ | 4.2·10⁻⁵ | 6.4·10⁻⁵ | 2.8·10⁻⁵ | 4 | 1.0000 | 0.843 |
| 38 | 0.7071 | 0.0 | 2.9·10⁻⁵ | 3.4·10⁻⁵ | 6.7·10⁻⁵ | 2.9·10⁻⁵ | 4 | 1.0000 | 1.354 |
| 44 | 0.7071 | 0.0 | 1.3·10⁻⁵ | 1.8·10⁻⁵ | 3.1·10⁻⁵ | 1.3·10⁻⁵ | 4 | 1.0000 | 0.962 |
| 50 | 0.7071 | 0.0 | 7.3·10⁻⁶ | 1.2·10⁻⁵ | 1.8·10⁻⁵ | 7.3·10⁻⁶ | 4 | 1.0000 | 0.809 |
| 63.246 | 0.7071 | 0.0 | 5.5·10⁻⁶ | 7.3·10⁻⁶ | 1.4·10⁻⁵ | 5.5·10⁻⁶ | 4 | 1.0000 | 1.255 |
| 80 | 0.7071 | 0.0 | 2.4·10⁻⁶ | 4.2·10⁻⁶ | 6.7·10⁻⁶ | 2.4·10⁻⁶ | 4 | 1.0000 | 1.134 |
| 84.159 | 0.7071 | 0.0 | 2.0·10⁻⁶ | 3.7·10⁻⁶ | 5.5·10⁻⁶ | 2.0·10⁻⁶ | 4 | 1.0000 | 1.082 |
| 88.535 | 0.7071 | 0.0 | 1.4·10⁻⁶ | 2.9·10⁻⁶ | 3.8·10⁻⁶ | 1.4·10⁻⁶ | 4 | 1.0000 | 0.882 |
| 93.138 | 0.7071 | 0.0 | 1.0·10⁻⁶ | 1.8·10⁻⁶ | 2.8·10⁻⁶ | 1.0·10⁻⁶ | 4 | 1.0000 | 0.763 |
| 97.98 | 0.7071 | 0.0 | 1.3·10⁻⁶ | 1.7·10⁻⁶ | 3.3·10⁻⁶ | 1.3·10⁻⁶ | 4 | 1.0000 | 1.120 |
| 108.432 | 0.7071 | 0.0 | 9.8·10⁻⁷ | 1.5·10⁻⁶ | 2.8·10⁻⁶ | 9.8·10⁻⁷ | 4 | 1.0000 | 1.185 |
| 120 | 0.7071 | 0.0 | 5.3·10⁻⁷ | 7.7·10⁻⁷ | 1.4·10⁻⁶ | - | 4 | 1.0000 | 0.876 |
| 200 | 0.7071 | 0.0 | 1.2·10⁻⁷ | 2.1·10⁻⁷ | 3.6·10⁻⁷ | - | 4 | 1.0000 | 0.948 |
| 300 | 0.7071 | 0.0 | 3.9·10⁻⁸ | 5.7·10⁻⁸ | 1.1·10⁻⁷ | - | 4 | 1.0000 | 1.030 |
| 500 | 0.7071 | 0.0 | 5.6·10⁻⁹ | 1.5·10⁻⁸ | 1.6·10⁻⁸ | - | 4 | 1.0000 | 0.692 |
| 700 | 0.7071 | 0.0 | 2.6·10⁻⁹ | 2.1·10⁻⁹ | 7.8·10⁻⁹ | 2.6·10⁻⁹ | 4 | 1.0000 | 0.871 |
| 1000 | 0.7071 | 0.0 | 1.3·10⁻⁹ | 3.2·10⁻¹⁰ | 4.2·10⁻⁹ | 1.3·10⁻⁹ | 4 | 1.0000 | 1.277 |
| 200 | 0.75 | -24.9 | 1.7·10⁻¹⁸ | 2.8·10⁻¹⁸ | 4.8·10⁻¹⁸ | - | 4 | 1.0000 | 0.863 |
| 300 | 0.75 | -37.4 | 1.3·10⁻²⁴ | 2.3·10⁻²⁴ | 3.5·10⁻²⁴ | - | 4 | 1.0000 | 0.650 |
| 200 | 0.8 | -57.0 | 1.3·10⁻³² | 1.9·10⁻³² | 3.3·10⁻³² | - | 4 | 1.0000 | 0.571 |
| 300 | 0.8 | -85.7 | 8.1·10⁻⁴⁶ | 1.7·10⁻⁴⁵ | 2.1·10⁻⁴⁵ | - | 4 | 1.0000 | 0.363 |
| 200 | 0.5 (solve) | 108.8 | 0.0111 | 0.136 | 5.4·10⁻⁴² | - | 9 | 0.0181 | 0.000 |
| 200 | 0.6 (solve) | 57.0 | 0.0111 | 0.15 | 1.1·10⁻²⁰ | - | 9 | 0.0139 | 0.000 |
| 200 | 0.775 (solve) | -40.4 | 2.8·10⁻²⁵ | 4.1·10⁻²⁵ | 7.4·10⁻²⁵ | - | 4 | 1.0000 | 0.760 |
| 200 | 0.85 (solve) | -94.7 | 2.1·10⁻⁴⁹ | 3.8·10⁻⁴⁹ | 5.0·10⁻⁴⁹ | - | 4 | 1.0000 | 0.228 |

For x_l above the anti-Stokes line (E < 1) σ_min follows E: slope 1.01. For x_l ≤ 0.65 (E above e³¹) the band dominates
J: the number of small singular values is 9, the p + m share of the left vector is 0.01 to 0.02, σ_min (hp) is stuck at
0.009 to 0.011 and σ_min (equil) falls to 10⁻⁹ to 10⁻⁴². With the rows p + m divided by E (`Uresc`) it is 1.1·10⁻⁴⁸ at
x_l 0.5, 3.3·10⁻²⁶ at 0.6 and 6.5·10⁻¹⁵ at 0.65 (D 200), against 1.2·10⁻⁷ at E = 1: the rescale does not repair a
band-dominated J. So the trend of σ_min with D at x_l = 0.7 is the join's and not the problem's: the hp-scaled σ_min
saturates at 3·10⁻³ to 10⁻² once E c(D) reaches the other singular values (D 700 and 1000 at x_l 0.7, D 200 and 300 at
x_l ≤ 0.65), and below that it is E c(D).

### 12.4 The null vector's image and the band's size

The left vector of σ_min lies in the p and m rows: the p + m share (the squared norm of its p and m parts) is 1.0000 at
every D from 33 to 300 (0.9999 at D 30), 0.9997 at D 500, and the c rows carry 4·10⁻⁹ at D 300. Its p + m combination U
carries 0.9999 of it (D 300). Its right vector is c₀ at 0.93 (D 300), with Δ at 10⁻³. The band's size is the norm of the
band's columns in J (the horizon series' orders ≥ N summed at t_l, tangents in m_h and Δ, hp scaling). At a solution the
band's value is 10⁻⁹⁶ (D 300), so these are the band's response, not an amplitude. At E = 1:

| D | σ_min (E = 1) | band's Δ column (E = 1) | band's m_h columns (E = 1) | σ_min / √(Δ² + m_h² columns) |
|---|---|---|---|---|
| 30 | 4.4·10⁻⁵ | 0.0653 | 0.143 | 2.78e-04 |
| 33 | 2.8·10⁻⁵ | 0.0722 | 0.129 | 1.91e-04 |
| 38 | 2.9·10⁻⁵ | 0.0391 | 0.0543 | 4.34e-04 |
| 44 | 1.3·10⁻⁵ | 0.0313 | 0.0348 | 2.78e-04 |
| 50 | 7.3·10⁻⁶ | 0.0287 | 0.0269 | 1.86e-04 |
| 63.246 | 5.5·10⁻⁶ | 5.6·10⁻³ | 4.0·10⁻³ | 7.96e-04 |
| 80 | 2.4·10⁻⁶ | 6.4·10⁻³ | 3.8·10⁻³ | 3.20e-04 |
| 84.159 | 2.0·10⁻⁶ | 2.7·10⁻³ | 1.6·10⁻³ | 6.24e-04 |
| 88.535 | 1.4·10⁻⁶ | 1.4·10⁻³ | 7.6·10⁻⁴ | 8.68e-04 |
| 93.138 | 1.0·10⁻⁶ | 1.5·10⁻³ | 7.9·10⁻⁴ | 5.92e-04 |
| 97.98 | 1.3·10⁻⁶ | 1.5·10⁻³ | 8.0·10⁻⁴ | 7.49e-04 |
| 108.432 | 9.8·10⁻⁷ | 5.4·10⁻⁴ | 2.8·10⁻⁴ | 1.62e-03 |
| 120 | 5.3·10⁻⁷ | 4.2·10⁻⁴ | 2.1·10⁻⁴ | 1.13e-03 |
| 200 | 1.2·10⁻⁷ | 3.2·10⁻⁵ | 1.1·10⁻⁵ | 3.58e-03 |
| 300 | 3.9·10⁻⁸ | 5.6·10⁻⁶ | 1.3·10⁻⁶ | 6.77e-03 |
| 500 | 5.6·10⁻⁹ | 5.9·10⁻⁷ | 2.6·10⁻⁷ | 8.70e-03 |
| 700 | 2.6·10⁻⁹ | 9.0·10⁻⁸ | 1.1·10⁻⁷ | 1.81e-02 |
| 1000 | 1.3·10⁻⁹ | 1.5·10⁻⁸ | 3.3·10⁻⁸ | 3.57e-02 |

The band's Δ column falls as n^−4.8 (4.2·10⁻⁴ at D 120 to 1.5·10⁻⁸ at D 1000), σ_min as n^−3: they do not fall together.
The ratio of σ_min to the band's columns rises from 1.1·10⁻³ (D 120) to 1.8·10⁻² (D 700) and 3.6·10⁻² (D 1000), because
the weak direction is mostly c₀, which the band reaches only through J's other rows. At x_l = 0.7 the band's columns
follow E: 4.7·10⁻³ (D 120), 1.8·10⁻³ (200), 2.3·10⁻³ (300), 1.3·10⁻² (500), 0.12 (700).

### 12.5 M = 5

Newton from the M = 3 solution embedded at M = 5 (low harmonics kept, the rest zero) does not converge at D 120, 200 or
300: max |F| goes from 1.3·10⁻² to 6·10⁻⁵ at D 120 and creeps (lam 1/64, 0.5% a step, 24 steps), and at D 300 it stalls
at 2.1·10⁻⁸ after 13 steps (`m5a_D300_stalled.log`). Levenberg-Marquardt from the same start (μ 10⁻⁵, `m5f_120`,
`m5f_200`, 14 steps) reaches max |F| 1.3·10⁻⁷ at D 120 and 2.0·10⁻⁸ at D 200. So **there is no converged M = 5 point**.
The spectra at those points are in the CSV with kind `unconverged`; they are not solutions: J there differs from J at a
solution by about max |F| over σ_min. There the scaled σ_min is 4.6·10⁻⁸ (D 120) and 2.1·10⁻⁸ (D 200), 6 small singular
values (M + 1) each, against 6.0·10⁻⁶ and 6.5·10⁻⁶ at M 3; no trend in M can be read from them.

### 12.6 What follows for a D-uniform estimate

- **The data allow a D-uniform estimate of the form σ_min ≥ c E(x_l) n⁻³, with c = 0.72 at x_l = 0.7 (D 30 to 700) and c
  = 0.69 at 1/√2 (D 30 to 1000)**, M = 3. These are the smallest values sampled, and σ_min oscillates in D (§12.8), so
  the true minimum between samples may be lower. Nothing here proves one. Its loss would be polynomial, n³, and not
  exponential. The constant is for a join at the anti-Stokes line: further out the ratio falls, to 0.57 at x_l = 0.8 and
  0.23 at 0.85 (D 200) and to 0.36 at 0.8 (D 300).
- **The place of the join must move with D.** At fixed x_l below the anti-Stokes line E = e^{0.02 n} grows, J becomes
  band-dominated (D 700: 9 of 10 singular values above 10⁻² and the p + m share of σ_min's left vector 0.79) and hp's
  σ_min stops being the selection. The join the data support is at E(x_l) = O(1), x_l = x* − d/n with E = e^{2√2 d}
  (§2).
- **The rescaling.** The p + m rows divided by E(x_l), which S₀ gives exactly (ln E = (n/2) ln((1 − x²)/x²)), reproduce
  the E = 1 value to 1% at x_l = 0.7 for D 80 and D 700 (E up to e^{14}), and fail at E = e^{31} (6.5·10⁻¹⁵ at D 200,
  x_l 0.65; the band also sits in the other rows there). So it levels σ_min where E ≲ e^{14}, and leaves n⁻³.
- **What a proof would need is the n⁻³.** It is the size of the band's response at E = 1 (A₁'s dependence on the M
  selecting unknowns), the analogue of the Stokes multiplier of the D = ∞ problem. This note measures it; it does not
  derive it. The exponent belongs to M = 3 and hp's scaling (raw scaling: 3.25, 12.2).
- **Open on the other axis.** §11.6 read σ_min at M 4 to 8 at the start, D 300: 1.1·10⁻⁷ to 8.8·10⁻¹¹ (x_l 0.7). A
  D-uniform statement at fixed M does not give an M-uniform one, and M = 5 did not converge here (12.5).

### 12.7 Checks, forecast, not done, notes that read differently, commands

**Forecast** (`forecast.md`, written 06:41 UTC after a pilot of the band's size at the stored states, before any solve;
D 30 to 80 are rows of the table below it, scored here):

| | forecast | measured | |
|---|---|---|---|
| exponential reading, σ_min(D) at x_l 0.7 | 1.6·10⁻⁵ e^{−0.364 (D − 300)}: 3.9·10⁻³⁷ at D 500, capped 2·10⁻² for D ≤ 200 | 1.2·10⁻⁴ at D 500, 6·10⁻⁶ to 2·10⁻⁵ for D ≤ 200 | wrong by 33 decades at D 500 |
| power reading (p = 2) | 5.8·10⁻⁶ at D 500, 1.0·10⁻⁴ at D 120 | 1.2·10⁻⁴, 6.0·10⁻⁶ | wrong by 21× and 17× |
| band-tracking: E (n/298)^−0.53 | 2.8·10⁻⁷ (D 50), 4.0·10⁻⁷ (80), 7.1·10⁻⁷ (120), 2.7·10⁻⁶ (200), 6.7·10⁻⁴ (500) | 2.0·10⁻⁵, 1.1·10⁻⁵, 6.0·10⁻⁶, 6.5·10⁻⁶, 1.2·10⁻⁴ | right for D ≥ 200 (2.4×, 0.18×); wrong below, where σ_min stops falling (70×, 29×, 8×) |
| Newton returns from both starts, D 80 to 500 | yes | yes at every D from 80 to 500, and at 50 and 63 | met |
| left vector 0.99 or more in p + m | yes | 1.0000 to D 300, 0.9997 at 500, 0.79 at 700 | met to D 500 |
| small singular values, M + 1 = 4, every D | 4 | 4 at every D 30 to 700 | met |
| x_l scan, D 200 | σ_min follows E; rises at 0.5, falls at 0.85 | falls with E (slope 1.01); at 0.5 it saturates at 1.1·10⁻² | half |
| time of a point at D 300, D 500 | 5 min, 15 min | 18 min, 40 min | wrong: J costs 36 s a Newton step at D 300 |

**Mutations** (each must fail; `python3 join2_band.py --selftest --start=STATE300 --mutate=NAME`, exit 1): `rowscale`
(hp's row scale of p doubled: check 3), `bandcut` (the band summed from beyond the series: check 1), `nullcount` (counts
the large instead of the small: check 4), `left` (p − m in place of p + m: check 5), `urows` (E not divided out: check
6), `sign` (the fit's sign: check 7), `phase` (the sign of κ in §12.8's phase: check 8), `drift` (the sign of b there:
check 9). The unmutated run exits 0. The selftest's checks 1 to 3 run on the join itself (M 3, D 60); 4 to 9 on planted
data through the same functions (`count_small`, `left_share`, `urows_T`, `fit_laws`, `osc_fit`, `drift_fit`,
`least_of_period`).

**Not done.** M = 5 and above (converged); D above 1000 (the cost of J grows as ks², 36 s at D 300, 100 s at D 1000);
perturbed starts at D 700 and 1000; D 300 at M = 5 with Levenberg-Marquardt; a derivation of E n⁻³.

**Notes that read differently.** (1) §11.6 says Newton does not get from the stored state's low harmonics to a band
solution at D 1000 or M 5: at D 1000 and M 3 it does by continuation in D (500 → 1000, 7 steps); at M 5 it still does
not. (2) §11.6's σ_min at D 300, M 3 is reproduced to every digit (1.61507602·10⁻⁵). (3) §11.6's σ_min at
M 4 to 8 are read at a start and remain unchecked at a solution.

**Commands** (from `solver/factored_s/`; STATE300 is `release_ls_h31_D300.0000.npz`; raw output in `I1128-band-sprite/`
of the raw-data repository; D in the file names is `%g`):

```
python3 join2_band.py --selftest --start=STATE300                 # 9 checks, exit 0; --mutate=rowscale|bandcut|nullcount|left|urows|sign|phase|drift exit 1
python3 join2_band.py pilot --Ds=250,300,519 --out=pilot_band.json      # the forecast's band sizes, no solve
python3 join2_band.py sweep --M=3 --Ds=300,200,120,80,50,30 --out=PREFIX      # continuation down from STATE300 (default start)
python3 join2_band.py sweep --M=3 --from=PREFIX_D500_M3_xl0.7.json --Ds=1000 --pert= --out=PREFIX2   # a point without the perturbed starts
python3 join2_band.py xscan --xls=0.7071067811865475244,0.7 PREFIX_D200_M3_xl0.7.json --out=X.json    # J at a solution, x_l moved
python3 join2_band.py table PREFIX*.json X.json --csv=join2_band.csv
python3 join2_band.py fit --csv=join2_band.csv                   # the exponential and power fits and their spread
python3 join2_band.py table PREFIX*.json --csv=join2_band_fine.csv   # the periods of 12.8, sweeps at --xl=0.7071067811865475244
python3 join2_band.py osc --csv=join2_band_fine.csv --with=join2_band.csv   # their table and the fit of the phase
```

### 12.8 σ_min oscillates in D

The 18 D of §12.2 scatter by up to 47% between neighbors (σ_min n³ = 0.76 at D 93.1 and 1.12 at 98.0, x_l = 1/√2). An
oscillation that came close to 0 between them would leave no lower bound, so single periods were sampled at x_l = 1/√2,
M = 3 (`join2_band_fine.csv`, 64 converged solves, max |F| ≤ 10⁻⁷⁰; with the points of §12.2 at the same x_l):

| D | points | σ_min n³, sampled | least of the fitted period | σ_min σ₂ n⁶ |
|---|---|---|---|---|
| 50 to 56 | 13 | 0.781 to 1.298 | 0.783 | 4.22 to 4.48 |
| 80 to 108 | 40 | 0.762 to 1.212 | 0.764 | 3.67 to 3.82 |
| 200 to 204 | 11 | 0.795 to 1.175 | 0.797 | 3.57 to 3.87 |
| 300 to 301.6 | 5 | 0.755 to 1.175 | 0.751 | 3.32 to 3.88 |
| 500 to 501.6 | 5 | 0.692 to 1.107 | 0.692 | 3.45 to 5.34 |

The fitted period is a + two harmonics, five parameters, so at D 300 and 500 it passes through the points and has no
error estimate.

- **It is an oscillation that stays away from 0, not a crossing.** The period in D is close to 2. To D 204, σ₂ swings
  the opposite way and the product of the two is constant to 9%. At D 500 it is not (3.45 to 5.34).
- **A slow fall of the minimum is not excluded.** The least of a period goes 0.783, 0.764, 0.797, 0.751, 0.692. Over all
  82 points at this x_l, D 30 to 1000, the fit σ_min ∝ n^(−3+b) with the oscillation gives b = −0.028. That is a loss of
  n^3.03, still a power. D 500 is one period, with 5 points.
- **The phase is πn − κ ln n.** Least squares with two harmonics of that phase leaves 0.25% (D 50 to 56, κ = 6.50) and
  0.45% (D 80 to 108, κ = 5.90) of scatter in σ_min n³, against 3.0% and 5.9% with κ = 0 and 18% and 16% without the
  oscillation. κ is a fit and is not derived.
- **What it means for the fits of §12.2.** Their windows sample the oscillation at irregular phases, so part of the
  spread 2.83 to 3.22 of the power is this oscillation. It also means that integer D alone cannot show it: at integer n
  the phase advances by nearly π a step.

`python3 join2_band.py osc --csv=join2_band_fine.csv --with=join2_band.csv` prints the table and the fits;
`--selftest --mutate=phase` (the sign of κ) and `--mutate=drift` (the sign of b) exit 1.

## 13. A Krawczyk test of the M = 3 truncated join at D 50 (#89)

**Verdict.** The M = 3 collocation system of form S at D 50 (the 10 rows of §11.1, x_l = 0.7) has exactly one zero in
the box of scaled radius 10⁻²⁰⁰ around the stored solution, and Δ there lies between

| end | Δ, rounded outward |
|---|---|
| lower | 1.77735176818727302559604961829413387690516065075978263799146 |
| upper | 1.77735176818727302559604961829413387690516065075978263799147 |

This is certified (computer-assisted), with the trusted code named in 13.7. The test is Krawczyk's, with the Jacobian
over the box in arb at 1700 bits. The tails of both series, values and tangents, are bounded by a theorem about the
series' own equations (13.3), not by an assumption. No resonance or logarithm is dropped at order N (13.2).

**What it does not say.** The truncation in the harmonics is not controlled, so nothing here says that the full
equations have a solution near this point. The zero is a solution of the M = 3 truncated system only, and "solution"
below means that. The box is also very small: at radius 10⁻³⁰ the test cannot be formed, because ball arithmetic widens
the horizon series by about 4.6 per order (13.4).

### 13.1 What is solved

n = D − 2 = 48, N = n/2 = 24, ω = 2π/Δ, z = x², t = 1 − z. The fields are p, m (odd in θ), c and B = 1/a² (even) at the
M = 3 samples θ_i = iπ/M, D_o and D_e the d/dθ matrices of the folded grid (real, antisymmetric: `dmat`). The system is
form S's, in the form `eq_residual` of join2_mp.py evaluates:

```math
(\omega D_e - (n-1) - q)\,B = -(n-1),\quad q = \tfrac{(x-c)p^2 + (x+c)m^2}{x},\quad G = (n-1)\,c\,(1/B - 1)
```

```math
x c_x = G,\qquad x(x-c)p_x + \omega x D_o p - G p + c p - \tfrac n2 c(p+m) = 0,\qquad
x(x+c)m_x + \omega x D_o m + G m - c m + \tfrac n2 c(p+m) = 0
```

After collocation in θ these are 3M first-order equations in x for (p_i, m_i, c_i). B is slaved: the matrix of its
equation has real part −(n − 1 + q_i) per component (D_e is antisymmetric), so it is invertible and B is analytic in the
other fields.

- **x = 0, the centre.** The coefficient of p_x and m_x is ∓c₀x. The recurrence of the regular solution has the divisor
  −(k − 1)(k − 1 + n) at order k ≥ 2 (exponents 1 and 1 − n), so the regular solution is p = p₁x + …, m = −p₁x + …,
  c = c₀ + …, with M + M free numbers (p₁, c₀) and no other freedom. Its coefficients depend on (p₁, c₀, ω) and n.
- **x = 1, the horizon (t = 0).** The leading matrix of (U′, V′) with U = p + m, xV = p − m is singular at t = 0, where
  x = c = 1 (the second row, (AB) of §13.2, is algebraic there). Its regular solution is a power series in t with M free
  numbers m_h = m(1); p(1) is slaved. Its coefficients depend on (m_h, ω) and n only. Δ enters both series through ω.
- **The rows.** F = (F_h − F_c at x_l in p, m, c; Σ_i sin θ_i p₁,i), the join of §11.1 with the horizon series in t
  (Möbius a = 0) carried to every order ks, so the band E¹A₁ of orders ≥ N is in it.

### 13.2 The divisors, and the question whether something is dropped at order N

Let c = Σc_k t^k, G the series of G. Order k of the horizon recurrence (`horizon`) divides by:

- X_k: M₀ = ωD_e − (n − 1) − diag q₀, with q₀,i = (U₀,i − V₀,i)²/2 ≥ 0 (z₀ = c₀ = 1). Re⟨v, M₀v⟩ = −Σ(n − 1 +
  q₀,i)|v_i|², so
  |M₀v| ≥ (n − 1)|v| = 47|v|, the same matrix at every order.
- G_k: 1 + X₀. |X₀| ≤ 0.0046 (an arb bound on the solution), so 1 + X₀ > 0.
- c_{k+1} and Q_{k+1} = U_{k+1} − V_{k+1}: the numbers k + 1 and 2(k + 1).
- P_k = U_k + V_k: **L_k = ωD_o + diag(kα_i − β_i)** with α_i = 1 + 2c₁,i and β_i = G₀,i + N − 1. This is the family
  that can vanish. Re⟨v, L_kv⟩ = Σ(kα_i − β_i)|v_i|², so L_k is invertible with ‖L_k⁻¹‖₂ ≤ 1/(kα_min − β_max) for every
  k > β_max/α_min, an inequality for every order. At the solution α_min = 0.7870 and β_max = 23.213, so every k ≥ 30.
  Below that the diagonal changes sign: it vanishes at k_i = β_i/α_i = 29.495, 24.543, 25.511, none within 0.45 of an
  integer, and the arb inverse of L_k exists for every k ≤ ks, with σ_min(L_k) ≥ 1/‖L_k⁻¹‖_F ≥ 0.0595 at its smallest (k
  = 27, where the diagonal's sign has just changed): k = 24, 25, 26, 27, 28, 29, 30 give 1.37, 0.865, 0.379, 0.0595,
  0.482, 0.933, 1.42 (`I89-sprite/divisors_D50.log`).

The centre recurrence divides by −(k − 1)(k − 1 + n) ≠ 0 for k ≥ 2, by the constant matrix ωD_e − (n − 1) (the same
real-part bound), by k, and by c₀ > 0.

**Nothing is dropped at order N.** No divisor vanishes at any order, so the formal series has no free parameter and no
logarithm at k = N or anywhere else: for each m_h it is the unique formal solution, and (by the tail theorem of 13.3)
the Taylor series of the analytic solution of the ODE system regular at t = 0. The band E¹A₁ is part of it (orders ≥ 24
are formed). The M-fold truncation of the ODE system is the only truncation,
and it is §11's.

### 13.3 The tails of the two series: a theorem

Both series are summed to a finite order K0 (horizon ks = 320, centre K = 620) in ball arithmetic. What lies beyond is
bounded by a theorem about the series' own equations. The plain induction on the recurrence, in which every sum is
replaced by its triangle bound, cannot give it: it grows 2.2 (horizon) and 2.3 (centre) per order, radius 0.46 and 0.44,
below t_l = 0.51 and x_l = 0.7 (`--majorant`, float64). The script also keeps an assumed geometric bound, "TH" (|S_{cut
+ j}| ≤ B λʲ, `--tail=th`), for the scan of 13.4. The certificate does not use it.

**The equations without derivatives on the right.** Take Q = U − V, P = U + V, c and X = B − 1 as the horizon's
unknowns, with γ̃ = (c − 1)/t, d = 1 + 2γ̃, a = 1 + c − (c − 1)/d, G = −(n − 1) c X/(1 + X) and S₂ = ωD_o(U + zV) − G P
− (n − 1) c U + zV. Then (A) and (AB) of 13.1 read

```math
Q' = \frac1a\Big[\frac{\omega D_oU - GV}{z} - \frac{\tilde\gamma S_2}{zd}\Big],\qquad
tP' = \frac{tQ'}{d} - \frac{S_2}{zd},\qquad c' = -\frac{G}{2z},\qquad (\omega D_e - (n-1) - \mathrm{diag}\,q)X = q
```

with q = (U² + zV²)/2 − cUV. The centre's are x∂ₓp = [Gp − cp + Nc(p + m) − ωxD_op]/(x − c), x∂ₓm = [−Gm + cm − Nc(p +
m) − ωxD_om]/(x + c), x∂ₓc = G with the same X. Every series that is inverted (z, d, a, 1 + X, x ∓ c) has a constant
term of order one (d₀ = 1 − G₀ ≥ 0.787, a₀ = 2, c₀ ≥ 0.868).

**T.** Coefficient k of these equations gives y_k = T(y)_k, with T strictly causal (T(y)_k depends on y_j, j < k). Q_k
and c_k are coefficient k − 1 of an integral over k; X_k comes from q_k, which depends on P_k with a coefficient that
vanishes identically (c₀ = z₀ = 1); P_k = M_k⁻¹ G^rem_k with M_k = k − A_PP and A_PP = −diag(1/(1 − G₀))(ωD_o − diag(G₀
+ N − 1)), the matrix of §13.2 (M_k = α⁻¹L_k), G^rem the right side with the order-zero part of its dependence on P
taken out *before* any norm is taken. The centre's M_k is [[k − 1 + N, N], [N, k − 1 + N]], determinant (k − 1)(k − 1 +
n), with p₁ and −p₁ imposed at k = 1.

**The invariant ball.** Let ‖a‖ = Σ|a_k|R^k, R = t_l for the horizon and x_l for the centre (a Banach algebra: ‖ab‖ ≤
‖a‖‖b‖), y* the formal solution, ŷ the computed series to order K0 and w = y* − ŷ (supported on orders > K0). *If* ‖(T(ŷ
+ e) − ŷ)_{>K0}‖ ≤ r for every e supported on orders > K0 with ‖e‖ ≤ r, *then* ‖w‖ ≤ r. Proof: for m ≥ K0 let w⁽ᵐ⁾ be w
cut at order m, and assume ‖w⁽ᵐ⁾‖ ≤ r. By causality w_k = T(ŷ + w⁽ᵐ⁾)_k for k ≤ m + 1, so Σ_{K0 < k ≤ m+1}|w_k|R^k ≤
‖(T(ŷ + w⁽ᵐ⁾) − ŷ)_{>K0}‖ ≤ r; start from w⁽ᴷ⁰⁾ = 0. The value of the series at R then differs from its sum to order K0
by at most r, and the tangent in each parameter by at most r_t (the same argument on the series' tangents, which T
carries as dual numbers).

**What `th_tail` computes.** It applies T to ŷ + e in a calculus of truncated series with a bound for the error: the
elements are (polynomial, error bound at weight R, first order the error can occupy, tangents), and the operations are
the sum, the product (the truncated part of the product goes into the error, as a sum of absolute values; the cross
terms are ‖a‖‖e_b‖ + ‖e_a‖‖b‖ + ‖e_a‖‖e_b‖), multiplication by t (×R), division by t (÷R), a constant matrix, the
integral (the error times R/(s + 1) for support from s), the inverse of a series with constant term a₀ (Neumann: ‖1/a‖ ≤
1/(|a₀| − ‖a − a₀‖), the error ‖1/(a + ε) − 1/a‖ ≤ ‖1/a‖²‖ε‖/(1 − ‖1/a‖‖ε‖), the part of 1/a beyond the stored degree P
at most (R/R₂)^(P+1)/(|a₀| − ‖a − a₀‖_{R₂}) from the Neumann bound at the larger weight R₂) and M_k⁻¹ (‖(k − A)⁻¹‖ ≤
1/(k − ‖A‖) from the support k ≥ s). P is chosen so that (R/R₂)^(P+1) < 10^−210 (horizon R₂ = 0.9, P = 854 at the point,
1529 over the box; centre R₂ = 0.76, P = 5882, which is the largest R₂ for which |c₀| = 0.868 > R₂ + ‖c − c₀‖_{R₂}). It
then looks for r_v (values) and r_t (tangents, every parameter) with the image's orders > K0 within r_v, r_t: it applies
T at (0, 0), at ten times the image, and accepts when the image is below the input.

Two checks sit inside it. (1) Orders ≤ K0 of T(ŷ) must agree with ŷ, every difference ball containing 0, values and
tangents: this ties the series of `horizon` and `centre` (a different algebraic form of the same equations, with its own
tangents) to the equations above, at every order up to K0. (2) The contraction factor of T on the tail must be below 1,
which it is for K0 ≥ about 300 (horizon) and K0 ≥ about 500 (centre): at K0 = 60 the factors are 25 (horizon) and 6.3
(centre) and fall as 1/K0.

The numbers (`join2_krawczyk.csv`'s run, `I89-sprite/final_check.log` and `final_cert_r200.log`):

| | horizon (ks 320, weight t_l = 0.51) | centre (K 620, weight x_l = 0.7) |
|---|---|---|
| contraction factor of T on the tail | 0.811 | 0.606 (0.72 at K 520) |
| at the point z₀: R₂, P | 0.90, 854 | 0.76, 5882 |
| at the point: tail of the values, r_v | 8.5·10⁻²¹¹ | 4.7·10⁻²¹⁰ |
| over the box 10⁻²⁰⁰: R₂, P | 0.70, 1529 | 0.76, 5882 |
| over the box: r_v, tangents r_t | 8.9·10⁻⁵¹, 1.2·10⁻⁴⁷ | 6.1·10⁻²⁰⁶, 7.0·10⁻¹³⁷ |

The tail of F at the point (10⁻²¹⁰) is what limits the box from below (|Y F| < r needs 10⁻²⁰⁴ at ‖Y‖ = 1.1·10⁵); the
tangents' tail over the box (10⁻⁴⁷) and the widening of the balls limit it from above. R₂ falls from 0.9 to 0.7 over the
box because the ball series' norm at the larger weight is too large for the Neumann condition (`th_tail_auto`).

### 13.4 The test

The working precision is 1700 bits (420 bits give coefficient balls of radius 10⁻²⁰ at order 106: with ball parameters
the balls of the recurrence grow by about 4.6 per order). The theorem's polynomial arithmetic runs at 949 bits. F_s(z₀)
is formed from the series at the point with ks_F = 320, K_F = 620 and the theorem's tails; J_s over the box from the
series with ball parameters at the same orders and the theorem's tails, values and tangents. z₀ is the midpoint of
Newton's solution at those orders (`--polish`, tails not included) in the scaled unknowns of §11.1 (hp's `scale_s`), Y
the inverse of the midpoint of J_s(z₀), and X the box |Δy_j| ≤ r. With E = I − Y J_s(X) the test is |Y F_s(z₀)|_i +
Σ_j|E_ij| r < r for every i: it gives a zero of F in X and shows it is the only one there (J_s(X) is invertible).

**Why the box is small.** With the box as ball parameters the horizon series' balls widen by about 4.6 per order,
against 1.1 to 1.2 per order for the tangents themselves past order 160, so J over a box of radius r has radius about
10¹⁵⁹ r at these orders. At r = 10⁻³⁰ the first quantity to fail is ‖E‖∞ = 1.85·10¹⁰⁰ (TH tails, order 220; it must be
below 1; with the theorem the inverse of 1 + X over the box cannot be formed, ‖X − X₀‖ = 3.6·10¹³³). The largest r that
passes at a given order of the series (TH tails, `--scan`, 1000 bits, ks_J = ks of the series J is formed from, K_J =
380) falls as the order falls:

| order ks_J | largest r that passes | ‖I − YJ‖∞ there |
|---|---|---|
| 220 | 10⁻¹⁴⁰ | 8.5·10⁻¹⁶ |
| 180 | 10⁻¹²⁰ | 8.5·10⁻¹⁰ |
| 140 | 10⁻¹⁰⁰ | 1.3·10⁻⁴ |
| 100 | 10⁻⁸⁰ | 0.65 |
| 80 | none (the TH tail alone gives ‖I − YJ‖∞ ≥ 6.8) | |

and the order the theorem needs (K0 ≥ 300 horizon, 500 centre) fixes ks ≥ 300 and K ≥ 500, so r has to be at most about
10⁻¹⁷⁰. A larger box needs second derivatives of F with bounds that do not widen along the recurrence (Taylor models, or
the invariant-ball argument of 13.3 applied to the second tangents); this note does not have them.

Results (`join2_krawczyk.csv`; D 50, x_l 0.7, ks = 320 horizon, K = 620 centre, 1700 bits, theorem prec 949 bits, digits
210):

| r | ‖Y‖∞ | ‖Y F_s(z₀)‖∞ | ‖I − Y J_s(X)‖∞ | result |
|---|---|---|---|---|
| 10⁻²⁰⁰ | 1.13·10⁵ | 4.28·10⁻²⁰⁴ | 1.93·10⁻⁴¹ | passes: a unique zero in the box |
| 10⁻³⁰ | | | not formed | fails: the theorem's inverse of 1 + X over the box has norm bound 3.6·10¹³³ |

The enclosure of Δ is z₀,Δ ± 4.3·10⁻²⁰⁴ + ‖E‖ r: Δ ∈ [1.77735176818727302559604961829413387690516065075978263799146,
…147] (outward rounded, 60 digits; the midpoint is 1.777351768187273025596049618294133876905160650759782637991465…). Δ_M
− Δ(D) is −7.9·10⁻² at D 80 and −8.3·10⁻² at D 200 (§12.2): this is the M = 3 value, not Δ(50) of the full equations.
One pass takes 9 minutes (series with tangents 3.5 min, the horizon theorem with 4 tangents 1 min, the centre's with 7
about 4 min).

### 13.5 Checks

`python3 join2_krawczyk.py --check --state=Z.json --K=620 --bits=1700 --digits=210` (exit 0). Each bar was fixed before
the run.

| check | result | bar |
|---|---|---|
| 1 F_s and J_s against `join2_mp.py` (mpfr, 420 bits; ks 60, K 100; tails off both) | 2.2·10⁻⁹¹ (F), 8.1·10⁻¹²⁰ (J) | 10⁻⁵⁰ |
| 2 the series against E1, E3, E4 (own residual, B from E5) at x 0.8, 0.9 (horizon) and 0.2, 0.45, 0.6 (centre) | 1.9·10⁻³⁰⁷ at 0.8, 3.9·10⁻²⁶¹ at 0.6, zero to the arithmetic elsewhere | 10⁻⁶⁰ |
| 3 J against central differences of F (all 10 columns, step 10⁻¹⁰⁰, ks 100, K 160) | 2.6·10⁻¹⁹⁸ | 10⁻⁶⁰ |
| 4 divisors (13.2) | σ_min(L_k) ≥ 0.0595 at k = 27, real part positive from k > 29.5 | > 10⁻³ |
| 5 the tail theorem closes for both series' values at the solution, T(series) = series on every order ≤ K0 | horizon r_v 8.5·10⁻²¹¹ (P 854, factor 0.811), centre r_v 4.7·10⁻²¹⁰ (P 5882, factor 0.606), F's ball radius 5.6·10⁻²¹⁰ | closes |

Mutations (`--mutate=NAME`, each exits 1; the lines that fail):

| mutation | what it breaks | failing checks |
|---|---|---|
| `centre` | a sign in the centre recurrence | 1 (F off by 5·10²⁸), 2 (c rows 1.2), 5 |
| `hsign` | the sign of the (n − 1) c U term of the horizon's P row | 1, 2 (horizon rows 1.0), 5 |
| `horizon` | the horizon's z₁ times 1 + 10⁻³⁰ | 1 (3·10⁻²), 2 (7·10⁻³¹), 5 (T(series) differs from the series) |
| `divisor` | a wrong divisor at order 30 of the P row | 1, 2, 5 (T(series) differs) |
| `tail` | the tails dropped | 5 (no theorem was formed) |
| `jac` | the sign of J's Δ column | 1 (J off by 8·10⁻²), 3 (2.0) |
| `state` | the sign of x_l in p and m | 1 |
| `tsign` | a sign in the operator T of the theorem | 5 (T(series) differs from the series, 10²⁸⁴ times the radius) |

(b) **A box centred 10⁻³ away must fail.** `--certify --mutate=box`: |Y F_s(z₀)| = 2.4·10⁻³ is not below r = 10⁻²⁰⁰, the
test fails before J is formed (exit 1). (c) **Two other places, and an independent solution.** Δ from the systems at x_l
0.7, 0.65 and 0.75 (ks 320, K 520, tails not included) differs by 2.5·10⁻¹⁷⁹ (0.7 against 0.65) and 1.1·10⁻¹⁶⁵ (0.7
against 0.75), the size of the tails there. The independent solution is `join2_mp.py`'s (mpfr, 1000 bits, the Newton
step that `join2_band.py` calls). At x_l = 0.65 with ks 480, K 700 it gives Δ at 4.6·10⁻²¹⁹ from the certified midpoint,
**inside** the enclosure (±4.3·10⁻²⁰⁴). With K 520 it was 2.9·10⁻²⁰³ away, the size of that system's own tail (the
centre's orders past 520 at x_l = 0.65). At x_l = 0.75 (ks 320, K 520) the mpfr and arb solutions of the same truncated
system agree to 4.8·10⁻²⁰⁰ (`I89-sprite/compare_x_l.txt`). A second certified enclosure was not made: at x_l = 0.65 the
theorem needs ks 480 and tails of 10⁻²²⁵ (bits 2300, P in the thousands), and at 0.75 the centre's inverse of x − c (c₀
= 0.868) cannot be bounded at weights above R₂ = 0.76.

(d) **Half the working precision.** `--bits=850`: the series' balls are too wide, F_s's ball radius is 9.3·10⁻¹⁰⁴, |Y
F_s(z₀)| = 1.5·10⁻⁹⁹ is not below r, and the test fails (exit 1): the balls widen, and no other value passes.

### 13.6 Forecast and score

Written before the runs (`forecast.md`), scored here.

| quantity | forecast (with the TH tails) | measured | |
|---|---|---|---|
| bits needed | 1000 (420 fails) | 420 fails; 1000 is enough for TH tails of 10⁻⁷⁰, 1700 for the theorem's 10⁻²¹⁰ | met |
| radius of the plain induction | 0.45 horizon, x_l not inside | 0.46 and 0.44 (centre too) | met |
| ‖I − YJ‖∞ at r = 10⁻³⁰ | 10⁻²⁰ to 10⁻²⁴ | 1.85·10¹⁰⁰ | wrong by 120 decades |
| Krawczyk at r = 10⁻³⁰ | passes | fails | wrong |
| one J over a box at ks 220, K 380 | 35 s | 30 s without the theorem | met |
| σ_min(L_k) over k ≤ ks | about 0.2 | 0.0595 (k = 27) | 3× below |
| centre theorem at K0 520 | closes, factor 0.7 (a second forecast) | closes, 0.72 at K 520, 0.61 at 620 | met |
| largest box radius that passes with the theorem | 10⁻¹⁷⁰ to 10⁻¹⁹⁰ | 10⁻²⁰⁰ passes; larger radii not run (the tail of F, 10⁻²¹⁰, is what sets the lower end) | partly |
| ‖I − YJ‖∞ at r = 10⁻²⁰⁰ | 10⁻⁴⁰ | 1.9·10⁻⁴¹ | met |
| Δ's enclosure | width 2·10⁻¹⁵⁰ | 10⁻²⁰⁴ (set by digits 210, not by the method) | tighter |
| one Krawczyk pass | 10 to 15 min | 9 min | met |
| x_l = 0.65 closes the theorem at ks 320 | yes | no: needs ks 480 | wrong |

### 13.7 Trusted code, not done, commands

- **Trusted code.** (1) python-flint 0.9.0 (FLINT 3.6.0) ball arithmetic. (2) That `horizon` and `centre` compute the
  Taylor coefficients of the equations of 13.1. This is checked and not proved: T(series) agrees with the series on
  every order ≤ K0, values and tangents (check 5), and the series satisfy the equations at five points (check 2). (3)
  The calculus of `th_tail` and the strict causality of T, both checked by hand. (4) numpy's `einsum` and `dot` on
  object arrays as plain sums.
- **Not done.** (1) A box larger than 10⁻¹⁷⁰: it needs a bound on J's variation over the box that does not widen along
  the recurrence (second tangents with the 13.3 argument, or Taylor models). (2) A proof that `horizon` and `centre` are
  the Taylor coefficients of the equations of 13.3: the theorem's step "T(series) = series on every order ≤ K0, values
  and tangents" checks it to ball radius at every order, which is not a proof. (3) D 300: forecast below, not run. (4)
  Any statement about M > 3 or the full equations; the truncation in the harmonics is §11's and §12's. (5) The second
  place x_l = 0.65 with the theorem (it needs ks 480 and 10⁻²²⁵ tails: not done). (6) hp's own 2π (§11.2 check 2) and
  d/dθ matrices are not in this join.
- **D 300 forecast.** n = 298, N = 149: ks ≈ 13 N = 1900, K ≈ 22 N = 3200; the series with tangents cost O(ks² + K²), 39
  times D 50's; the balls widen by 4.6 per order, so 2.2 bits an order: about 5000 bits against 1700, 5 times the cost;
  the theorem's polynomial length P (floors 10⁻²¹⁰ with R/R₂ = 0.92) is the same 5000, with 7 tangents for the centre.
  One Krawczyk pass then costs about 20 hours at this machine's speed (D 50: 9 minutes for one pass), so it was not run.
- **Points on sections 11 and 12.** (1) §12.2's table gives σ_min 2.0·10⁻⁵ at D 50, x_l = 0.7 and the stored solution
  `m3a_D50_M3_xl0.7.json` is the solution of the ks = 82 truncated system (its series tails are 2·10⁻⁶⁸): Newton at ks
  320, K 520 moves its unknowns by at most 4·10⁻⁶⁵. (2) §11.6 and §12.1 say the band E¹A₁ is "in" the a = 0 series at
  orders ≥ N: at the solution its amplitude is zero to the order the arithmetic reads (|U_k| falls by 0.30 per order, to
  10⁻¹¹⁶ at k = 220). The band is the *response* to a change of (m_h, Δ): the tangents grow from 10⁻⁶ at k = 20 to 10³⁰
  at k = 220, which is where §12.4's band columns come from. (3) The solution does not depend on x_l (§12.3): Δ at x_l
  0.7, 0.65 and 0.75 differs by at most 1.1·10⁻¹⁶⁵, the size of the tails (13.5).
- **Commands** (from `solver/factored_s/`; STATE0 is `m3a_D50_M3_xl0.7.json` of `I89-sprite/` in the raw-data
  repository, Z the polished state it makes):

```
python3 join2_krawczyk.py --polish --state=STATE0 --ks=320 --K=620 --steps=4 --bits=1700 --out=Z.json    # F_s 2·10⁻³⁷² (tails not included)
python3 join2_krawczyk.py --divisors --state=Z.json
python3 join2_krawczyk.py --check --state=Z.json --K=620 --bits=1700 --digits=210      # 5 checks, exit 0; --mutate=NAME exit 1
python3 join2_krawczyk.py --certify --state=Z.json --K=620 --KF=620 --r=1e-200 --bits=1700 --digits=210 --iters=1 --csv=join2_krawczyk.csv
python3 join2_krawczyk.py --scan --state=Z.json --ksJ=220,180,140,100 --exps=30,40,60,80,100,120,140       # TH tails
python3 join2_krawczyk.py --majorant --state=Z.json      # the plain induction's radius, float64
python3 join2_krawczyk.py --thcheck --state=Z.json       # evidence for TH
```

### 13.8 A radius in the weighted ℓ¹ space, and an interval of D (#89)

**Verdict.** No uniqueness radius is certified, and Δ has no enclosure beyond 13.4's. What was reached is the tails'
part of Z₁: T's Lipschitz factor on the orders > K0 is λ = 0.930 (horizon) and 0.956 (centre), both below 1
(*certified*, computer-assisted, at the stored point). Z₁ < 1 also needs ‖C‖, the tail's response to the finite orders,
below 1.5 there and below 138 at the larger cut-offs of 13.8.3, and ‖C‖ was not computed. Neither the finite-order block
of the approximate inverse nor Z₂ was formed, so the radii polynomial of 13.8.1 has no radius. What decides r is the
finite-order Green function G of the horizon recurrence (*numerical evidence*, 13.8.4). Its largest column norm is
3.0·10¹³ at the weight 0.51 (order 19; all 3849 columns; centre: 21 from samples). At the weight ρ_h = 0.54 of the
argument that column is 2.1·10¹⁴, and through Y it moves the 10 join unknowns by 1.3·10¹⁵. So ‖A‖ is at least 1.3·10¹⁵,
and with Z₂ ≤ ‖A‖ ‖D²T‖ the radius is at most 0.04/(1.3·10¹⁵ C₂), C₂ the norm of D²T (not computed): 10⁻³⁰ is not
excluded, 10⁻¹⁵ not reached. The Jacobian moves slowly, ‖Y(J(z̄ + h) − J(z̄))‖/‖h‖ = 62 to 6.7·10³ over 30 directions,
so a test with the exact J would pass to about 10⁻⁴ (*numerical evidence*). The join map has a pole at D* = 50.2759 (det
L₂₇ = 0). **What it does not say.** This is the M = 3 truncated system of 13.1; nothing here says anything about the
full equations.

### 13.8.1 The argument and its source

Norm ‖a‖_ρ = Σ|a_k|ρ^k, a Banach algebra. X = ℝ¹⁰ × (ℓ¹_{ρ_h})¹² × (ℓ¹_{ρ_c})¹² (4 fields × 3 samples per series), max
norm, ζ the scaled unknowns of 13.4, ρ_h ≥ t_l, ρ_c ≥ x_l. H(ζ, y) = (F, y_h − T_h(y_h; ζ), y_c − T_c(y_c; ζ)), F the 10
unscaled join rows, linear in y with norm ≤ 1 per series and ≤ (R/ρ)^{K0+1} on the orders > K0. A zero of H solves 13.1.

**Theorem** (Newton–Kantorovich, radii-polynomial form). Let A: X → X be linear, bounded, injective; Y₀ ≥ ‖A H(x̄)‖, Z₁
≥ ‖I − A DH(x̄)‖, Z₂(r) ≥ sup_{B_r(x̄)} ‖A(DH(x) − DH(x̄))‖/r, nondecreasing. If P(r) = Y₀ + (Z₁ − 1) r + Z₂(r) r² < 0
for some r, H has exactly one zero in the closed ball B_r(x̄). *Proof.* g = x − A H has H's zeros as fixed points. On
B_r, g(x₁) − g(x₂) = ∫₀¹ (I − A DH(x₂ + s(x₁ − x₂)))(x₁ − x₂) ds gives ‖g(x₁) − g(x₂)‖ ≤ (Z₁ + Z₂ r)‖x₁ − x₂‖, and ‖g(x)
− x̄‖ ≤ (Z₁ + Z₂ r) r + Y₀ < r; Banach's theorem gives one zero, unique in B_r. ∎ A zero of F in the z-box has its y*(z)
in B_r by the same theorem at fixed ζ (the slaved displacement is ‖S‖ r, ‖S‖ = 0.15 to 0.49), so a ball is right.

**Source.** Day–Lessard–Mischaikow, SIAM J. Numer. Anal. 45 (2007) 1398–1424 (checked against the publisher's record);
Hungria–Lessard–Mireles James, Math. Comp. 85 (2016), the analytic weighted ℓ¹ setting (pages *(unverified)*).
Krawczyk's test is the finite-dimensional case. LIT_REVIEW.md has neither.

**A, Y₀, Z₁ from point data.** On (ζ, y_{≤K0}) take the exact inverse Â of the finite block [[∂F/∂ζ, ∂F/∂y], [−∂_ζT, I −
∂_yT]]. I − ∂_yT is unit lower triangular (T is strictly causal). With G its inverse (the Green function of 13.8.4), Y =
J_s(z̄)⁻¹ and S = G ∂_ζT the tangent series,

```
Â = [[Y,   −Y ∂F/∂y G        ],
     [S Y,  G − S Y ∂F/∂y G  ]]
```

The tail's equations also move with the finite orders. Call that derivative C, and let N be the tail's own part of ∂_yT,
‖N‖ ≤ λ_ρ. A must undo C: A = [[Â, 0], [C Â, I]]. Then I − A DH = [[0, −Â B], [0, N − C Â B]] with B the tail's part of
the join rows, ‖Â B‖ ≤ κ = ‖Â_rows‖ Σ (R/ρ)^{K0+1} over the two series. ‖Â_rows‖ = 7.86·10⁵ is the norm of Â's columns
for the 10 unscaled join rows: Y is made for rows scaled by √n and n, so its columns carry those factors (‖Y‖ alone is
1.126·10⁵). So **Z₁ ≤ max(κ, λ_ρ + ‖C‖ κ)**. With A = I on the tail alone, C stays in Z₁ and Z₁ ≥ ‖C‖. At ρ = R, κ is of
order 10⁶; ρ > R makes it small. Y₀ = max(‖Y F_s‖, ‖S Y F_s‖, ‖T(ŷ)_{>K0}‖_ρ + ‖C‖ ‖Y F_s‖ max(1, ‖S‖)). Z₂ ≤ ‖A‖ ‖D²T‖,
D²T from the algebra's rules (‖ab‖ ≤ ‖a‖‖b‖; ‖1/a‖ ≤ 1/(|a₀| − ‖a − a₀‖), D²(1/a) = 2(1/a)³(Da)² − (1/a)²D²a; M_k⁻¹ per
order from arb inverses; shifts ×ρ, ÷ρ; ∫ ×ρ/(s+1)) carried as the triple (sup‖q‖, sup‖Dq‖, sup‖D²q‖). *Derived, not
implemented.*

### 13.8.2 Forecast and score (`forecast.md`, written before the numbers)

| quantity | forecast | measured | |
|---|---|---|---|
| λ < 1, both tails | ρ_h ≤ 0.55, ρ_c ≤ 0.73 | λ 0.930 (ρ_h 0.54), 0.956 (ρ_c 0.72) | met |
| finite block of A | β C₂ ~ 10⁴ to 10⁸, r ~ 10⁻¹⁰ to 10⁻¹⁴ | ‖A‖ ≥ 1.3·10¹⁵ (horizon, order 19); centre's columns ≈ 21 (samples) | wrong by 10⁷ or more |

### 13.8.3 Computed at the point (`--gate`, arb 1700 bits, ks 320, K 620, floors 10⁻¹²⁰ h, 10⁻¹⁰⁰ c)

λ: Lipschitz factor of T on the orders > K0 (image of an error of 10⁻⁴⁰, over 10⁻⁴⁰). μ: the excess over λ r at the
largest radius that closes, over r² (the tail's Z₂). Coupling: the series' part of κ, 7.86·10⁵ (R/ρ)^{K0+1}. The tail's
Y₀ is the floor.

| series, ρ | λ | μ | coupling | tail-only radius |
|---|---|---|---|---|
| h, 0.51 (= t_l) | 0.8112 | 1.74 | 7.9·10⁵ | 10⁻² |
| h, 0.53 | 0.8882 | 1.93 | 3.4 | 10⁻² |
| h, 0.54 | 0.9301 | 2.04 | 8.5·10⁻³ | 10⁻² |
| c, 0.70 (= x_l) | 0.6058 | 24.0 | 7.9·10⁵ | 10⁻² |
| c, 0.72 | 0.9563 | 48.4 | 2.0·10⁻² | 10⁻⁶ |

At ρ_h 0.54, ρ_c 0.72, κ = 0.028 and Z₁ < 1 needs ‖C‖ < (1 − λ)/κ = 1.5. ‖Y‖∞ = 1.126·10⁵, ‖Y F_s(z̄)‖∞ = 1.0·10⁻²⁹⁹
(finite series). Second K0 (ks 400, K 720, 2000 bits): λ_h 0.663 (ρ 0.54), 0.694 (0.55), coupling 8.7·10⁻⁵, 5.6·10⁻⁸;
λ_c 0.8235 (ρ 0.72), coupling 1.2·10⁻³. At 0.54 and 0.72 κ = 1.3·10⁻³, so ‖C‖ < 138 would do. λ falls as 1/K0, the
tail's Y₀ stays at its floor, ‖Y F_s‖ is 8.3·10⁻²¹⁸ there.

### 13.8.4 Numerical evidence for what was not formed

*Green function* (`--resolvent`): the recurrences of `horizon` and `centre` with a unit impulse in one field at one
order, the response read at weight R over R^order. Largest column per impulse order:

| order | 0 | 4 | 8 | 12 | 16 | 19 | 20 | 24 | 28 | 32 | 40 | 64 | 128 | 320 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| horizon | 17 | 1.7·10⁵ | 1.9·10⁹ | 6.2·10¹¹ | 1.5·10¹³ | **3.0·10¹³** | 2.7·10¹³ | 2.6·10¹² | 1.0·10⁸ | 1.4·10⁵ | 732 | 20 | 6.0 | 1.5 |

Centre (K 520, orders 2 to 512): 20.6 at order 2, 1.8 to 3.1 from order 24 on. The horizon's peak is the divisor window
k = 20 to 30 of 13.2 (σ_min(L_k) = 0.06 at k = 27). All 3849 horizon columns are done (1000 bits; 8 runs): the largest
is 2.985·10¹³ (X, sample 0, order 19), the orders ≥ 100 stay below 8.0; in the max norm G's norm is at most 12 times the
largest column. The plain majorant of `--majorant` gives 5·10¹⁵ (h) and 10¹²⁸ (c). 13.4's 4.6 per order is ball
arithmetic's own majorant, not the sensitivity: past order 60 the impulse response grows 1.7 falling to 1.27.

*What the finite inverse does with it* (`--green`, `join2_radii_green.csv`). Â also carries −Y ∂F/∂y G (13.8.1). The
impulse is put into the values of the recurrence, the whole join is formed again, and the difference is divided by the
impulse. This second route shares the recurrence and Y with `--resolvent`, not its tangents, and gives the same column
norms at 0.51 to four digits for the eight impulses tried.

| impulse (field, sample, order) | X, 0, 4 | X, 0, 12 | X, 0, 18 | X, 0, 19 | X, 0, 20 | Q, 0, 19 | Q, 1, 24 | Q, 0, 123 |
|---|---|---|---|---|---|---|---|---|
| column of G at 0.51 | 1.6·10⁵ | 6.2·10¹¹ | 2.8·10¹³ | 3.0·10¹³ | 2.7·10¹³ | 2.5·10¹³ | 2.6·10¹² | 6.3 |
| column of G at 0.54 | 2.7·10⁶ | 6.6·10¹² | 2.1·10¹⁴ | 2.1·10¹⁴ | 1.8·10¹⁴ | 1.8·10¹⁴ | 1.4·10¹³ | 7.1 |
| move of the join unknowns, at 0.54 | 1.8·10⁷ | 4.3·10¹³ | 1.3·10¹⁵ | **1.3·10¹⁵** | 1.1·10¹⁵ | 1.1·10¹⁵ | 8.9·10¹³ | 470 |

*Jacobian* (`--fd`: J_s at z̄ + C h r, h of max-norm 1; 20 random and 10 coordinate directions, ks 320, K 520): ‖Y ΔJ‖/r
= 62 to 6.7·10³ (random: 7.6·10² to 6.7·10³, 6 of them at r = 10⁻⁶ to 10⁻² and constant to 3 digits); ‖I − Y J‖ = 0.25
to 0.67 at r = 10⁻⁴, 2.5 to 6.7 at 10⁻³. A test with the exact J would pass to r = 1.5·10⁻⁴ at best.

### 13.8.5 An interval of D

`--ddiv` (arb; n a ball on each interval of width 0.02; z in a 10⁻⁷ tube round the cubic through 18 polished solutions,
ks 100): every L_k, k = 0 to 40, is invertible for D from 49 to 51 except D ∈ (50.24, 50.32), where det L₂₇ changes sign
at D* = 50.2759 (det 0.0031 at 50.275, −0.0003 at 50.276). Newton converges at 50.27 and 50.28 (F_s 10⁻²³⁸) and not at
50.2759 (4·10⁻⁴ after 14 steps): F has a pole there, the zeros do not (the scaled step is 1.252·10⁻³ per 0.01 of D on
both sides). Elsewhere σ_min ≥ 0.0144, the real part is positive from k > 30.01, |X₀| ≤ 0.0047. What holds for every
real n > 1, N an integer or not: the centre's divisor (k − 1)(k − 1 + n) ≠ 0; Re ⟨v, M₀ v⟩ = −Σ(n − 1 + q₀,i) v_i² < 0;
Re ⟨v, L_k v⟩ = Σ(k α_i − β_i) v_i² for k > β_max/α_min; the divisors k + 1, 2(k + 1). Nothing happens at k = N: the
divisor of order k is L_k, and det L_k = 0 is a set that D crosses once in [49, 51]. Half-width: the scaled predictor z̄
+ z₁ (D − 50) errs by |z₂| δ²/2, |z₁| = 0.127, |z₂| = 5.4·10⁻³, so δ(r) = (2r/|z₂|)^{1/2}. With r = 1.5·10⁻⁴ (the true
radius): δ = 0.24, 5 intervals for 2 units of D, none containing (50.24, 50.32), which needs another argument (rows
times det L₂₇). With r = 10⁻¹⁸: δ = 2·10⁻⁸.

### 13.8.6 Checks, controls, not done

`--assemble` forms P(r) = Y₀ + (Z₁ − 1) r + Z₂ r² with Z₁ = λ + κ (‖C‖ taken as 1, not computed) and Z₂ = μ + Z₂fin, and
checks Z₂fin against every FD row. Z₂fin = 5·10⁴ is **hypothesis H2** (‖Y D²F‖ on the box for the 10 join unknowns, 7.4
× the largest FD value; not proved). P < 0 for r ∈ (3.6·10⁻⁹⁹, 3.1·10⁻⁷) (`join2_radii.csv`). **That is not a radius of
13.8.1, and no forecast of one:** this Z₂ is the 10 unknowns' curvature with the series slaved to them, and it leaves
out ‖Â‖ (13.8.4). It tests the assembly and its controls only. Controls, each exit 1: `--gate --mutate=tsign` (T(series)
differs from the series by 10¹⁹³ times its radius); `--assemble --mutate=notail` (A's tail part dropped: Z₁ = 1);
`--mutate=z2div` (Z₂fin/10⁶: the FD check reads 6.7·10³ > 5·10⁻²); `--gate --mutate=box`, then
`--assemble --gate_mutate=box` (start 10⁻³ away: ‖Y F_s‖ = 2.4·10⁻³, discriminant −476); `--green --mutate=shift` (the
impulse one order later: the column norm is 1.4·10¹³, not 3.0·10¹³). **Not done.** (1) Â as a bound: the horizon's
columns of G are numbers at the point, and its columns through Y are known for eight impulses only; the centre has
samples only (7440 columns, about 20 hours of arb). (2) The calculus for D²T, and ‖C‖. (3) Any radius, any D-cover.
Trusted code: 13.7's, and join2_radii.py's copies of `horizon`, `centre` with 4 lines added. Commands
(`solver/factored_s/`, Z = 13.7's state; R.csv = `I89-sprite/radii/hall_*.csv` of the raw data, joined; the others are
in the docstring):
```
python3 join2_radii.py --gate --state=Z.json --ks=320 --K=620 --bits=1700 --rho_h=0.54 --rho_c=0.72 --digits_c=100 --csv=G.csv
python3 join2_radii.py --green --state=Z.json --ks=320 --K=520 --impulses=X:0:18,X:0:19,X:0:20 --rho_h=0.54 --rescsv=R.csv --csv=join2_radii_green.csv
python3 join2_radii.py --assemble --gatecsv=G.csv --fdcsv=fd.csv --rho_h=0.54 --rho_c=0.72 --z2fin=5e4 --csv=join2_radii.csv
```

### 13.9 Bordering the horizon series at order 27 (#89)

**Verdict.** Bordering does not remove the large number: ‖A‖ stays at least 1.3·10¹⁵ at ρ_h = 0.54, above the bar of
10¹², so the idea fails (*numerical evidence*; D 50, M = 3, ks 320, 1700 bits, 13.7's zero). It does what it was built
for. The finite Green function G falls by 200 (border {27}) and by 2.4·10⁴ ({24 to 30}), to 1.0·10¹² and 9.0·10⁹ at
0.54, and Newton converges at D* = 50.2759, where the unbordered one does not. But the join's response to an order-19
impulse (Y ∂F G) does not move: 1.30·10¹⁵ at 0.54 and 3.84·10¹⁵ at 0.51 with no border, {27} and {24 to 30}, equal to 4
digits. The large number moves from G into Y_b: ‖Y_b‖ = 1.1·10⁵, 4.7·10⁹, 3.4·10¹². The weight does not rescue it
(below). **What it does not say.** The columns are orders 12 to 27, four fields, component 0: each number bounds ‖A‖
from below.

**The system** (`join2_border.py`). At order k, L_k P_k + r_k = 0 with L_k = ωD_o + diag(kα_i − β_i). For k in B take
fixed bases [v | W], [u | U₂] of ℝ³ (v, u the singular pair of σ_min(L_k) at the start, as floats). Write P_k = s_k v +
W y_k. The new unknown is s_k. The rows U₂ᵀ(L_k P_k + r_k) = 0 give y_k = −B₂⁻¹(U₂ᵀ r_k + s_k U₂ᵀ L_k v), B₂ = U₂ᵀ L_k W
(|B₂⁻¹| = 0.33 at D 50.28, against 1/σ_min = 1138). The row R_k = uᵀ(L_k P_k + r_k) is added to the join (R_k scaled by
ρ^k, s_k by ρ^−k). The three rows together say L_k P_k + r_k = 0, so the series, F and R_k = 0 are 13.1's; conversely a
zero of 13.1's has s_k = e₁ᵀ[v | W]⁻¹ P_k. The zeros correspond one to one, at D* too: L_27 is singular there, the
series still obeys the recurrence and B₂ is invertible, so F_b is analytic where F has a pole. A wrong (u, v) keeps the
zero and the small σ in B₂. The Schur complement of J_b over the new rows is 13.1's J, so the z rows of the inverse do
not change: this explains the equal join responses (it does not prove their digits).

**Checks** (`--check`, D 50.28, ks 100, K 160, 1000 bits, exit 0; `--mutate=row`, `--mutate=vec`, `--mutate=shift` exit
1): empty border equals 13.1's F and J to 1.0·10⁻²²²; series at its own s equals the stored one to 2.6·10⁻²²⁷ (|R₂₇|
1.2·10⁻²⁷¹); Schur complement equals J to 1.2·10⁻²³⁴; Newton from 10⁻³ away ends at the stored zero to 1.5·10⁻²³⁴;
|B₂⁻¹| 0.331. `row` (border rows dropped): z off by 4.4·10⁻¹³. `vec` (largest pair): same zero to 9.7·10⁻²³⁵, |B₂⁻¹| =
1138.47 fails. `shift` (`--measure`, impulse one order later): column 1.4·10¹³, not 3.0·10¹³. Border none matches 13.8's
CSV.

**Columns** (`join2_border_measure.csv`; ‖G e‖ at ρ_h = 0.54 / move of the 10 unknowns, max over fields):

| border | order 12 | order 19 | order 27 | ‖Y_b‖ |
|---|---|---|---|---|
| none | 6.6·10¹² / 4.3·10¹³ | 2.1·10¹⁴ / 1.3·10¹⁵ | 4.1·10¹⁰ / 2.0·10¹¹ | 1.1·10⁵ |
| {27} | 5.2·10⁹ / 4.3·10¹³ | 1.0·10¹² / 1.3·10¹⁵ | 6.8·10⁸ / 2.0·10¹¹ | 4.7·10⁹ |
| {24 to 30} | 1.8·10⁷ / 4.3·10¹³ | 9.0·10⁹ / 1.3·10¹⁵ | 1.7·10⁷ / 2.0·10¹¹ | 3.4·10¹² |

**Newton** (`join2_border_newton.csv`; start 10⁻³ off, seed 1, tolerance 10⁻¹⁵⁰; the stored state at 50.2759 has F_s
2.5·10⁻⁴, it is not a zero; both borders agree):

| D | unbordered | bordered |
|---|---|---|
| 50.27 | F_s 5.1·10⁻³ after 12 steps | 10⁻²⁴⁶ in 8 steps, 7·10⁻²³⁵ from the stored zero |
| 50.2759 | F_s 7.7·10⁻⁴ after 12 steps | 10⁻²⁴¹ in 9 steps, 5.5·10⁻⁶ from the stored state; 13.1's F_s there 7·10⁻²³⁶ |
| 50.28 | 10⁻²⁴⁰ in 10 steps | 10⁻²⁴⁷ in 8 steps, 1.5·10⁻²³⁴ from the stored zero |

13.8.5 reports convergence at 50.27 (its start is not repeated here); this start did not converge.

**Where the growth sits** (one measurement per hypothesis). *Product of inverses:* ruled out; Π‖L_q⁻¹‖₂ from order 12 is
at most 1.6·10⁻⁸ (7·10⁻⁹ at 27; `join2_border_diag.csv`). *Non-normal L_q:* ruled out; κ(L_q) is 1.0 to 1.6 for q ≤ 19,
87 at 27, and the best diagonal scaling lowers ‖L_27⁻¹‖ from 16.8 to 9.6 (the product by 8.5). *Weight:* a weighted unit
impulse moves the join by the unweighted move (1.07·10¹⁰ at order 19) over ρ^19, which falls with ρ while ‖G e‖ rises
(`join2_border_rho.csv`). The larger of the two at order 19 is least on the scan at 0.54 for none (1.3·10¹⁵) and at 0.64
for {24 to 30} (5.1·10¹³). *What carries it:* the response to an order-12 impulse grows per order by 2.2 at q = 22, 159
at 26, 3.9 at 34, 2.0 at 48, 1.3 at 100 (`join2_border_profile_none.csv`), near 1 + n/q with n = 48; the weighted
response peaks at q = 53, near nρ/(1 − ρ) = 56. Bordering {24 to 30} removes the step at 26 to 28 and leaves the ratios
from 34 on (3.9, 3.0, 2.4, 2.0 at 34, 38, 42, 48 either way). The growth is the series' own, for large n.

**Score** (`forecast.md`): G at 0.51, {27}, forecast 3·10¹², measured 1.5·10¹¹; {24 to 30} 10¹² and 1.2·10⁹; ‖Y_b‖ 10⁶
and 10⁷, measured 4.7·10⁹ and 3.4·10¹²; the join move 10¹⁴, measured 1.3·10¹⁵. Only "‖A‖ stays above 10¹²" (95%) held.
The error: a divisor acts on every later order, so one border cut G by 200, not 17; the zero's response is coordinate
free.

**Not done.** Orders below 12, the {27} border off ρ = 0.54, components 1 and 2, the centre, any radius. Trusted code:
13.7's and `join2_border.py`'s copy of `horizon`. Commands (`solver/factored_s/`; each takes `--csv`):
```
python3 join2_border.py --check --state=Z.json --ks=100 --K=160 --bits=1000 --border=27
python3 join2_border.py --measure --state=Z.json --ks=320 --bits=1700 --border=24:30 --orders=12,19 --csv=m.csv
python3 join2_border.py --newton --state=z_50.2759.json --D=50.2759 --ks=100 --K=160 --bits=1000 --border=27 --csv=n.csv

### 13.10 A binomial weight for the horizon series (#89)

**Verdict.** A weight changes the answer (*numerical evidence*; D 50, M = 3, ks 320, 13.7's zero). With w_q = C(s+q−1,
q) ν^q (s = 1 is 13.8's geometric weight, the "s = 0" baseline) the lower bound of ‖A‖ falls from 1.3·10¹⁵ (s = 1, ν
0.54) to 1.1·10¹⁰ (s = 9, ν 0.51), and the curvature term ‖Â D²T‖ from 2.5·10¹⁶ to 2.6·10¹⁰. A radius estimate (1 −
Z₁)/Z₂ goes from 3·10⁻¹⁸ to 5·10⁻¹² (largest pair) or 4·10⁻¹³ (sum over the 16 component classes), with the centre
carried to order 1000. A log-concave weight found by search (ratios 1.7 to order 8, then falling to 0.54) gives Z₂ =
1.4·10⁹, ‖A‖ ≥ 5.9·10⁸ and 5·10⁻¹¹ (largest pair) or 3·10⁻¹² (classes). These radii are optimistic: every norm in them
is a lower bound (columns, a sample of pairs), so they only say that a radius of 10⁻¹² is no longer ruled out, where
13.9 had ruled it out for the geometric weight. **What is missing.** ‖C‖ of Z₁ is not computed, the centre's own
curvature is not scanned, and no certificate was made. One certificate covers D to ±(2r/|z₂|)^{1/2} = ±1·10⁻⁵ to
±4·10⁻⁵, so the 1.24 units of D before D* = 50.2759 need about 10⁴ of them.

**1. Constants.** F is linear in y, so D²H = (0, −D²T); A = [[Â, 0], [CÂ, I]] with Â the exact inverse of the finite block, hence Z₀ = 0
and Y₀ = 10⁻²⁹⁹ (finite orders; the tails' floor 10⁻¹²⁰ is weight-free). Z₁ = max(κ, λ_w + ‖C‖κ), κ = ‖Â_rows‖_w (sup_{q>K0} t_l^q/w_q + (x_l/ρ_c)^{K+1}),
Â_rows = (Y, S Y) (A4). λ_w ≤ λ(ν_eff) of 13.8.3 with ν_eff the largest ratio w_{q+1}/w_q on q > K0 (the tail kernel is a nonnegative
majorant), so the last ratio must lie in [t_l = 0.51, 0.54]: below t_l the join's evaluation Σ t_l^q y_q is unbounded. Z₂ ≈ ‖Â D²T_fin‖ + μ_tail
(2 horizon, 48 centre), not ‖A‖ ‖D²T‖: Â acts on the finite outputs only. The weight enters through: the domain; products
(‖ab‖_w ≤ ‖a‖_w‖b‖_w, below); the shift t· (norm w₁ = sν) and 1/(1−t) ((1−ν)^{−s}); the evaluation at t_l (≤ 1 when ratios ≥ t_l).
Derivatives need no gap: the factor k of dU_k is the one L_k divides by, as in 13.8.

**2. Proof of admissibility.** a_q = C(s+q−1, q) has a_0 = 1 and a_q/a_{q−1} = 1 + (s−1)/q, nonincreasing iff s ≥ 1. Then a_{p+q}/a_p = Π_{j≤q} a_{p+j}/a_{p+j−1}
≤ Π_{j≤q} a_j/a_{j−1} = a_q, so a_{p+q} ≤ a_p a_q, and ‖ab‖_w ≤ Σ|a_p||b_q| w_{p+q} ≤ ‖a‖_w‖b‖_w: a Banach algebra with unit norm 1. For s = 1/2
a_2 = 3/8 > a_1² = 1/4. `--check`: a_{p+q} ≤ a_p a_q certain in ball arithmetic (200 bits) for s = 1, 3/2, 2, 7, 13/2, 24, 48, 58 and p + q ≤ 300; s = 1/2 fails at (1, 1).

**3. Measured** (`join2_weight_grid_kc1000.csv`; A1 join move, A2 corrected horizon output Rm − S dz, A3 centre output, A4 rows' columns S Y; Z2r = ‖Â D²T‖ over
157 directions × 585 columns; radius = (1 − Z₁)/(Z2r + 50), Z₁ = max(λ, κ)):

| (s, ν) | A1 | A2 | A4 | ‖A‖ ≥ | Z2r | radius | binds |
|---|---|---|---|---|---|---|---|
| (1, 0.54) = 13.9 | 1.30·10¹⁵ | 8.7·10¹³ | 1.5·10⁵ | 1.30·10¹⁵ | 2.5·10¹⁶ | 3·10⁻¹⁸ | A1 |
| (4, 0.52) | 1.9·10¹² | 1.6·10¹¹ | 2.2·10⁵ | 1.9·10¹² | 2.2·10¹³ | 6·10⁻¹⁵ | A1 |
| (9, 0.51) | 2.7·10⁹ | 5.4·10⁹ | 1.1·10¹⁰ | 1.1·10¹⁰ | 2.6·10¹⁰ | 5·10⁻¹² | A4 |
| (24, 0.51) | 1.0·10⁵ | 4.8·10²⁰ | 9.9·10²⁰ | 9.9·10²⁰ | 2.3·10²¹ | none | A4 |
| (48, 0.51) | 7.0·10⁴ | 4.3·10³³ | 9.1·10³³ | 9.1·10³³ | 2.1·10³⁴ | none | A4 |
| search weight | 1.2·10⁸ | 3.0·10⁸ | 5.9·10⁸ | 5.9·10⁸ | 1.4·10⁹ | 5·10⁻¹¹ | A4 |

The gain is real at low order (A1 ∝ 1/w₁₉) and so is the price, in S Y: the tangent series (growth near C(n+q, q), 13.9) enters the norm with the same weight (×10 per unit of s). The optimum
over all log-concave weights of the A pieces alone is 9.2·10⁷ (`join2_weight_convex.csv`, inadmissible: κ = 2.2). The corrected output is what matters: ‖G e‖_w alone is 5·10¹⁶ at (9, 0.51), and Rm − S dz is 3·10⁸ (arb and float64 agree to 1.5·10⁻⁷).

**4. Not done.** ‖C‖; Z₂ over all pairs (the scan samples b: orders 5, 11, 16, 23 give less than the scan's largest, 1.4·10¹⁰ against 2.6·10¹⁰ at (9, 0.51)); the centre's curvature and its columns; any
bound by ball arithmetic. A certificate needs the finite Green function (3849 columns) and D²T as enclosures, a binomial-weight version of `th_tail`, and the centre to order 1000 (κ = 15 at the stored 620).
**Commands** (`solver/factored_s/`, docstring of `join2_weight.py`): `--point`, `--resp`, `--check` (exit 0; `--mutate=scale|weight|S` exit 1), `--d2`, `--d2check`, `--arbcheck`, `--grid`, `--convex`, `--opt`.

## 14. Where the n⁻³ of the join comes from (#1128)

**Verdict.** The n⁻³ is not derived. The structure of the M = 3 join's small block is found; it differs from §12.8's
reading (numerical evidence unless marked).

- **The small block is a 4 × 4 Schur complement** S on fixed harmonic test vectors: σ_i(S)/σ_i(J) = 1.00 to 1.18 at 82
  solutions (D 30 to 1000), J_ll in [1.30, 3.75]. Its p + m rows are a pole ρ/sin(πk₀) + regular, k₀ the real zero of
  det L_k: §12.8's oscillation is k₀'s place among the integers.
- **The n⁻³ is the band block's.** The band's own U block has three singular values: b₁ is the pole (its left vector is
  L_{k₀}'s null vector, overlap ≥ 0.995 at D 50 to 300); b₂ and b₃ fall as n^(−2.9 to −3.0). Why −3 is not derived.
- **The phase.** κ is not fixed by the windows (it trades against the frequency); ν = π − κ/n_mid is. κ = 2 Im k₊ is
  inside the spread in all three windows; 2πk₀'s frequency is outside in all three. The 2 and the mechanism are read.
- **Powers.** Phase row −½ (derived up to a constant), −3/2 (read); det S ≈ 1.0·10⁶ n⁻¹¹/|sin πk₀|. The assembled S
  misses σ_min by 22% and 21% at D 300 and 500 (**step 4's test failed**).
- **M = 5:** the homotopy from the embedded M = 3 solution does not reach s = 1 at D 50 or D 120 (14.5): D 120 has
  turning points of s at 0.032 and −0.457, D 50 reaches s = 0.9969 with ds ≈ 5·10⁻⁴; no converged point (§12.5 stands).

### 14.1 The ten unknowns and rows (step 1)

`join2_mp.py`, hp's `scale_s`: J_s = R J C, so a raw J_ij reaches the scaled one as n^(r_i + c_j) (`--selftest` 2 reads
the exponents back). Fields hold M = 3 samples: odd p₁, m_h (cos θ, sin θ, cos 3θ), even c₀ (1, cos 2θ, sin 2θ).
Unknowns (3 + 3 + 3 + 1) are √n p₁ (c = −½), n (c₀ − 1) (−1), √n m_h (−½) and Δ (0). Rows (3 + 3 + 3 + 1) are √n (p, m)
at x_l (r = ½), n c (1) and the phase row Σ sin θ_i p₁,i (0).

### 14.2 The small block (step 2)

Rows (p, m) go to U = (p + m)/√2, W = (p − m)/√2; all go to the grid's orthonormal harmonics (`to_harmonic`,
orthogonal). Small vectors, fixed: rows U (cos θ, sin θ, cos 3θ) and phase; columns c₀ and Δ. S = J_ss − J_sl J_ll⁻¹
J_ls, J_ll = (W, c rows) × (p₁, m_h columns). `join2_power.csv` (kind `S`) has S at the 82 stored solutions of §12 at
x_l = 1/√2 (E = 1): σ(J_ll) ∈ [1.295, 3.749], |det J/(det J_ll det S) − 1| ≤ 3.6·10⁻⁴⁶ (`--selftest` 1 plants S and
reads it back).

**Phase row** (kind `pfit_phase`; ln|S| = g + p ln n + b/n by `la.lstsq`, D ≥ 300, spread over D ≥ 120, 200, 300 in
brackets): p = −1.5017 [−1.5050] (c₀ 1), −1.5007 [−1.5018] (cos 2θ), −0.5003 [−0.5012] (sin 2θ), −1.4973 [−1.4897] (Δ).

**U rows** are not n^p(a + b cos φ + c sin φ): entries change sign every ΔD = 2 and spike where k₀ nears an integer. The
residue is smooth (kind `pole_test`, D 88 to 98.5, 22 points, max/min over the points, the Δ and c₀ cos 2θ entries of
the three U rows): |S| n^4.5 spreads 5.9 to 6.5, |S sin πk₀| n^4.5 spreads 1.03 to 1.12. Its local exponent (`pole_exp`,
D 80 to 300, a spread over anchor pairs) is −3.9 to −4.8 in the Δ column, −4.4 to −7.5 in c₀ cos 2θ; the other two
columns have a regular part as large.

**Band block.** B_U = the band's part Jb of J (hp-scaled, harmonic basis), rows U by columns (m_h, Δ): 3 × 4 (kind
`bandU`). b₂ n³ = 11.0 to 17.2 and b₃ n³ = 6.3 to 10.5 over D 50 to 1000 (an oscillation, no trend); ln-fits: p = −2.87,
−2.98 (D ≥ 50), −2.96, −2.97 (D ≥ 120), −4.01, −2.39 (D ≥ 300, ≈ 10 points).

**The four small values** (kind `sv_scaling`): σ₄ is the phase row, σ₃ the pole's rank-1 part.

| D | 50 | 120 | 300 | 700 | 1000 |
|---|---|---|---|---|---|
| σ₄ n^½ | 0.516 | 0.449 | 0.423 | 0.413 | 0.411 |
| σ₃ n^4.5 \|sin πk₀\| | 3.8·10⁵ | 5.8·10⁵ | 6.0·10⁵ | 3.6·10⁵ | 2.9·10⁵ |
| \|det S\| n¹¹ \|sin πk₀\| | 1.03·10⁶ | 1.13·10⁶ | 0.97·10⁶ | 0.91·10⁶ | 0.93·10⁶ |

σ₁σ₂ n⁶ = det S/(σ₃σ₄) n⁶: 3.8 to 4.5 at D 80 to 500 (5.3 at D 50, 6.1 at 700, 7.8 at 1000, where σ₃ leaves the pole).

### 14.3 The phase (step 3)

With f free, the fit of ln σ_min n³ (a + b/n + two harmonics of f n − κ ln n) cannot tell f from κ: at D 50 to 56 (f, κ)
= (3.40, 19.75) has rms 0.00218, (π, 6.50) 0.00251. Only ν = f − κ/n_mid is fixed. The spread is the union over three
fit choices (harmonics 1, 2 with and without b/n; 1, 2, 3) of the ν with rms ≤ 1.5 times the least: not a confidence
interval. Im k₊ = 3.102, 3.107, 3.062 in the windows (the complex zero of det L_k, `zero` rows).

| window | n_mid | ν fit [spread] | κ at f = π [spread] | κ = 2 Im k₊: ν | 2π dk₀/dn | b₂, b₃: ν of their own |
|---|---|---|---|---|---|---|
| D 50 to 56 | 51.0 | 3.0135 [2.9975, 3.0290] | 6.53 [5.74, 7.35] | 6.20: 3.0200 inside | 3.2028 outside | 3.022, 3.022 |
| D 80 to 108 | 95.1 | 3.0790 [3.0745, 3.0840] | 5.95 [5.48, 6.38] | 6.21: 3.0763 inside | 3.1719 outside | 3.077, 3.079 |
| D 200 to 204 | 199.5 | 3.1160 [3.1000, 3.1320] | 5.10 [1.91, 8.30] | 6.12: 3.1109 inside | 3.1510 outside | - |

- **The test of step 3 passes** with κ = 2 Im k₊: 6.20 against 6.53 and 6.21 against 5.95, each inside its spread. The
  pole's own phase 2πk₀ fails in all three. b₂, b₃ oscillate at the same ν (last column, to 0.003).
- **Not derived:** the 2 (κ = Im k₊ gives ν = 3.0808 at D 50 to 56, outside), the drift (the best κ falls 6.53, 5.95,
  5.10; the derived stays 6.2, 6.2, 6.1) and the mechanism. ν = 3π − 4π dk₀/dn is also inside (3.0191, 3.0809, 3.1227);
  I do not read it.

### 14.4 The powers (step 4)

| entry or product | power of n | status |
|---|---|---|
| scaled J_ij | r_i + c_j (14.1) | derived (hp's code; `--selftest` 2) |
| zeros of det L_k: constant α, β; the solution's α_i, β_i; U rows ∝ 1/sin πk₀ | (β, β ± iω)/α; k₀, k₊ | checked symbolically (`sym`: det(x + ωD_o) = x(x² + ω²)); numerical evidence (14.2) |
| phase row, sin 2θ column | −½: −√(3/2) n^(−½) (J_ll⁻¹ J_lb)_(p₁ sin θ) | derived up to an O(1) factor that σ(J_ll) bounds; fit −0.5003 |
| phase row, other columns; U residues (Δ) | −3/2; −4.5 | read from the table (U: spread −3.9 to −4.8) |
| σ₄, σ₃, det S, σ₁σ₂; b₂, b₃ | −½, −4.5, −11, −6; −3 | σ₄ follows the phase row; the rest read |
| σ₁, σ₂, σ_min | −3 | **not derived**: σ₁/b₃ = 0.11 to 0.15, σ₂/b₂ = 0.26 to 0.47 (D 50 to 1000), a map I did not derive |

- **Tests.** The derived power agrees with its fit to 3·10⁻⁴ (bar 0.05). The held-out assembled S (U entries ρ
  n^a/sin(πk₀) + τ n^b, phase row g n^p, fitted on D 50 to 204, k₀ from the solutions) has σ_min at 0.782, 1.206, 0.882
  of the measured at D 300, 500, 1000 (bar 20%: failed at the first two; fitted on D 80 to 1000: 0.50, 0.31, 0.44). A
  fit, not a derivation.
- **An error term would need** σ₁, σ₂ ≥ c n⁻³ of the band block once the rank-1 pole is projected out, uniformly in k₀'s
  phase.

### 14.5 M = 5 (step 5)

Newton homotopy F(z) = (1 − s) F(z₀) from the M = 3 solution embedded at M = 5 (x_l = 0.7, ks = 3.4 N, K = 300, 126
digits; max |R F(z₀)| = 0.600 at D 50, 0.637 at D 120), pseudo-arclength in hp's scaled unknowns, |H| ≤ 10⁻¹⁵ at every
point, one J per step (chord corrector; Newton corrector from s = 0.977 and 0.957). `homotopy` logs each turning point
of s with σ_min(R J C).

- **D 120** (41 steps): turning points of s at 0.03195 (σ_min(R J C) 3.5·10⁻⁷ at the first point past) and −0.4573
  (1.4·10⁻⁶); then s rises to 0.9994. The first null vector is c₀ (samples 0 to 4: −0.73, −0.50, −0.13, −0.21, −0.21)
  with p₁ (0.17, 0.15, 0.05, −0.12, −0.04), m_h (−0.14, −0.10, −0.06, 0.10, 0.05), Δ −2·10⁻⁵: §11.5's weak direction.
- **D 50** (41 steps): no turning point; s = 0.9969 at the end. ds falls from 0.0138 (s = 0.981) to 5.3·10⁻⁴ (0.9964),
  then stays near 5·10⁻⁴ to 0.9969: s gains 5·10⁻⁴ per unit of arclength, so s = 1 is far. Newton on F stalls at max |F|
  1.9·10⁻⁴ from s = 0.981 (12 steps) and from 0.9951 (3 steps; `join2_power.py newton`): §12.5's creep.
- **No converged M = 5 point** (max |F| ≤ 10⁻⁶⁰; the paths end at max |R F| 1.8·10⁻³, 3.6·10⁻⁴ at D 50, 120). So no
  continuation in D and no σ_min n³ at M = 5; §12.5 stands.

### 14.6 Checks, forecast, not done, commands

- **Checks** (`join2_power.py`). `--selftest` exits 0 (planted Schur block, scaling, n⁻³, pole, phase πn − 6.2 ln n, and
  a toy map with turning points at s = 0.203822 and −6.165605, found at 0.203816 and −6.165604); `--mutate=` rows,
  scale_power, planted_power (n⁻²), pole_sign, kappa_sign, fold each exit 1. `sym` 0, `--mutate=sym_wrong` 1. `fit` 0,
  `--mutate=pole_shift` 1. `phase` 0, `--mutate=kappa_sign` 1. `band` 0, `--mutate=band_vec|kappa_sign` 1.
- **Forecast** (`forecast.md`, before the runs). The dump of 82 Jacobians: 40 min, took 18 (wrong); max|F| 10⁻⁷⁰ to
  10⁻⁸¹ met from D 50, not at D 30 to 44 (1.9·10⁻³² to 7.9·10⁻⁵⁸: the series tail at E = 1). The M = 5 homotopy: s
  reaches 1 within 150 steps at D 50 (60%), else a turning point (30%): s was 0.9969 at step 41 and ds had stopped
  falling, when I stopped (not scored); J at M = 5, D 50: 40 s forecast, 45 s measured.
- **Not done.** D above 1000, x_l ≠ 1/√2; the n⁻³; the 2 of κ and its mechanism; the map from b₂, b₃ to σ₁, σ₂.
- **Notes that read differently.** §12.8's κ = 6.50, 5.90 are one point each of a family (f, κ) of equal ν; its two
  harmonics describe σ_min, not S's entries (poles).
- **Commands** (`solver/factored_s/`; JAC the dump's folder, in `I1128-power-sprite/` of the raw-data repository; FILES
  the 82 `*_M3_*.json` of §12's sweep and fine scan):

```
python3 join2_power.py dump --out=JAC --procs=4 FILES                       # J, Jb at x_l = 1/√2 python3 join2_power.py
schur --jac=JAC --csv=join2_power.csv                # then zeros, band (--jac), fit, phase (--csv) python3
join2_power.py sym; python3 join2_power.py --selftest python3 join2_power.py homotopy --M=5 --from=m3a_D50_M3_xl0.7.json
--out=PREFIX
```

## 15. A converged M = 5 join (#1128)

**Verdict.** The M = 5 join converges: max |F| ≤ 10⁻⁷⁵ at 26 D from 50 to 500, and at each a start moved by 10⁻⁶ returns
(numerical evidence). Its smallest singular value does not keep M = 3's n⁻³ on these D. σ_min/E falls like n^(−3.6) on
average (E = (0.51/0.49)^(n/2)), and the fitted power drops as D rises. Whether it reaches 3 is open.

| D | 50 | 63.246 | 80 | 120 | 200 | 500 |
|---|---|---|---|---|---|---|
| Δ, M = 5 | 1.695516 | 1.659463 | 1.631803 | 1.598360 | 1.572938 | 1.551259 |
| Δ, M = 3 | 1.777352 | 1.727810 | 1.690648 | 1.646201 | 1.612427 | 1.583410 |
| σ_min n³/E, M = 5 | 3.15·10⁻⁵ | 2.36·10⁻⁵ | 1.89·10⁻⁵ | 1.38·10⁻⁵ | 1.04·10⁻⁵ | 6.80·10⁻⁶ |
| σ_min n³/E, M = 3 | 0.850 | 1.313 | 1.145 | 0.930 | 0.961 | 0.716 |

- **The power.** A log fit of σ_min/E against n gives p = 3.89 on D 50 to 120, 3.50 on 120 to 500 and 3.45 on 200 to
  500 (fit windows, not error bars). The power between neighbouring points is 3.1 to 4.3 (`p_local` in the CSV).
- **Δ is not converged in M.** M = 5 minus M = 3 is −0.082 at D 50, −0.048 at D 120 and −0.032 at D 500.

**How.** At a point, v is the unit residual. `solve` follows H(a, 1) + μv = 0 in harmonic coefficients a from μ = −|r|
to μ = 0, halving the step when Newton fails, then runs Newton on the join at 420 bits. A step in D starts from the
scaled unknowns, extrapolated in 1/n (`ladder`). x_l = 0.7, K = 300, ks as in §12.

- **First point (D 120).** M = 3 → `couple` (coupling e from 0 to 1) → `couple --border` → `solve`. The path alone ends
  in a flat valley with e − 1 = 3.5·10⁻⁸. From the start moved by 10⁻⁶, Newton's max |F| goes 1.4·10⁻⁷, 3.9·10⁻¹²,
  3.6·10⁻¹², 2.6·10⁻¹⁹, 2.3·10⁻²⁶, 1.2·10⁻⁴⁷, 1.3·10⁻⁸².
- **Not a truncation.** At D 50, 120, 320 and 500 the point also joins at x_l = 0.65 and 0.75 with both series 1.5 times
  longer: max |F| ≤ 1.3·10⁻⁶⁴ (`joins`). At D 500 the point needs one more Newton step first (`--polish`): at 2.6·10⁻⁸¹
  it gives 1.1·10⁻⁵¹ at x_l = 0.65, and polished it gives 9.4·10⁻⁹⁵. `--mutate=delta` (Δ + 10⁻³⁰) exits 1.

**What did not work.**

- **Large D from the release state** (`hold`, D 300, Δ held, then freed): max |F| stops at 7.9·10⁻⁸ and 1.8·10⁻⁸. The
  M = 3 control converges.
- **The coupling alone** (`couple`): at D 30 e turns back at 0.0019 (Δ = 1.9834). At D 50 and 120 the paths reach e
  near 1, then run along a flat valley (`join2_m5_valley.csv`) without a zero. At D 120 walking μ finds it.
- **The series tail is not the floor.** At stalled points at D 120 and 200, series 1.5 times longer change F by 6·10⁻⁹
  and 2·10⁻¹⁰ of max |F| (`tail`).
- **Weak directions** (`weak`): at the stalled D 200 point, 0.999 of |F| lies in the 6 smallest singular directions.
  At the stalled D 120 point only 0.49 does, so this is not the whole explanation there.

**The limit at D = ∞** (`join2_m5.py limit`, `join2_m5_limit.csv`). Both joins do follow a series in 1/n. Its limit is not
the inner zero of Theorem A(M).

| M | Δ at n = ∞ | slope in 1/n | A at n = ∞ | inner zero: Δ | slope | A |
|---|---|---|---|---|---|---|
| 3 | 1.56485 | 9.11 | 2.7851 | 1.61864 | 9.886 | 2.7265 |
| 5 | 1.53752 | 6.72 | 2.7559 | 1.64516 | 10.402 | 2.7186 |

- The limits are polynomials in 1/n through the 3 to 5 points of largest D. They agree to 6·10⁻⁶ in Δ at M = 3 and 2·10⁻⁵ at
  M = 5, a spread over fit choices. `--mutate=point` (one Δ moved by 10⁻³) exits 1.
- A is |harmonic 1 of p₁| √n. It is near the known solution's 2.72, not near the second echoing solution's 3.67
  ([SECOND_SOLUTION.md](SECOND_SOLUTION.md)), so the join follows the known one.
- The two models differ: the join has M samples in θ and aliased products, and Theorem A(M) keeps the odd harmonics up to M and
  projects every product (`proof/A_lemmas_M.md` section 1). That this moves the limit is a conjecture, not tested here.
- So a D-uniform estimate cannot take Theorem A(M)'s zero as this join's limit.

**Not shown.** Uniqueness: a walk from another stalled D 120 point ran toward Δ = 1.587 with σ_min ≈ 0.021 |μ|, the two
falling together, and Newton on the join stops there at 7.5·10⁻¹⁰: not a solution. M = 2 and M = 4 did not converge
from the starts tried. Not done: D above 500, M = 7, the reason for the power.

**Checks and commands.** `solve` and `ladder` on M = 3 give the stored D 120 Δ to 10⁻⁴⁰ (exit 0). `solve` with one coupling
sign flipped (`--mutate=coupling`) exits 1, at M = 3 and M = 5. The points are in `join2_m5.csv`; its commands are in
the docstring of `join2_m5.py`, and the runs' records are outside the repository.

## 16. A join with Theorem A(M)'s truncation (#1128)

With Theorem A(M)'s truncation the join tends to Theorem A(M)'s zero at M = 3 and at M = 5 (numerical evidence). Every
fit from D ≥ 120 has its limit within 1.8·10⁻⁵ of 2π/ω*(M) and its slope within 0.2%. The §12 join's other limit at M =
3 comes mostly from aliasing, and in a smaller part from its two missing harmonics.

**The two truncations.** The join of §12 to §15 takes M samples on the half period and multiplies there. Theorem A(M)
([proof/A_lemmas_M.md](../proof/A_lemmas_M.md) §1) keeps the odd harmonics |μ| ≤ M and the even |ν| ≤ M + 1, and
projects every product. The two differ twice:

- **Harmonics.** M samples hold no sin Mθ and no even harmonic M + 1: 3M + 1 unknowns against 3M + 5.
- **Products.** On M samples the harmonics above the set alias into it.

The §12 join is exactly the grid's harmonics with every product formed on the M points. Its stored D 50 point at M = 3
solves `join2_proj.py` set up that way to max |F| 7.6·10⁻⁸¹, and with exact products it leaves 6.5·10⁻³ (`grid`).

**The products.** `join2_proj.py` writes form S with [·], the projection onto the result's harmonics. With y = p − m,
s = p + m, and in the inner variables x = √n ξ, s = σ/√n, b = 1 + η/n of [FIRST_ORDER.md](FIRST_ORDER.md) §1:

| Form S, both series | Projected as | Limit |
|---|---|---|
| p² + m² in q | [p p] + [m m] | [y y]/2 + [σ σ]/(2n): E and part of Ψ |
| c (p² − m²)/x in q | [y [c s]]/x | [y [c σ]]/(ξ n) |
| q B in B's equation | [q B] | η = E + (E + Ψ)/n |
| W = 1/B − 1 | [B (1 + W)] = 1 | b = 1 + η/n |
| c W | G = (n−1) [c W] | [c E] + [c Ψ]/n |
| G y | [G y] | [(c E + c Ψ/n) y] |
| G s | (n−1) [c [W s]] | [c [E σ]]/n |
| c p, c m, c s, c p_x, c m_x | [c ·] | [c y], [c σ], [c ξ y′] |

The grouping of the two cubic terms matters. The y equation is ξ² y′ + ωξ ∂θ y = [c σ] + O(1/n), so [y [c σ]]/ξ is
[y ξ y′] + ω [y ∂θ y]. The second part is ω ∂θ E and cancels in B's equation, and the first is the rest of Ψ.

`limit` puts a random point of the inner model into the projected form S and compares term by term at n = 10⁶, 10⁸
and 10¹⁰, in 90 digits, at M = 3 and 5. The y, σ and c equations and G differ by O(n⁻²), and q is an identity. Leaving
one product unprojected (`--mutate=q`, `W`, `As` or `G`) fails.

**The points.** Δ at M = 3 in the three joins:

| D | §12 grid join | Grid harmonics, exact products | Theorem A(3)'s truncation |
|---|---|---|---|
| 50 | 1.777352 | 1.890402 | 1.808403 |
| 80 | 1.690648 | 1.774998 | 1.738845 |
| 120 | 1.646201 | 1.717759 | 1.699455 |
| 200 | 1.612427 | 1.674936 | 1.667484 |
| 300 | 1.596139 | 1.654429 | 1.651327 |
| 500 | 1.583410 | 1.638436 | 1.638314 |

The projected join is solved at D 30 to 1000 at M = 3 and D 50 to 1000 at M = 5.

**The limit.** Δ and A = |harmonic 1 of p1| √n are fitted as polynomials in 1/n over the points from a given D. L and s
are the first two coefficients of Δ. L₀ = 2π/ω*, s₀ and A* are Theorem A(M)'s zero: 1.618637988, 9.886251 and 2.726476
at M = 3, and 1.645163153, 10.402390 and 2.718579 at M = 5. The bar is |L − L₀| < 10⁻⁴ and |s/s₀ − 1| < 1% on every
fit from D ≥ 200.

| M | D from | Highest power | Points | L − L₀ | s/s₀ − 1 | A − A* |
|---|---|---|---|---|---|---|
| 3 | 50 | 2 | 12 | 1.3·10⁻⁴ | −0.85% | 1.4·10⁻⁴ |
| 3 | 50 | 4 | 12 | 5.7·10⁻⁷ | −0.0067% | 5.9·10⁻⁷ |
| 3 | 200 | 2 | 6 | 6.4·10⁻⁶ | −0.090% | 6.6·10⁻⁶ |
| 3 | 200 | 4 | 6 | 3.0·10⁻⁹ | −0.000078% | −1.1·10⁻⁸ |
| 5 | 50 | 2 | 12 | 1.3·10⁻⁴ | −0.76% | 1.8·10⁻⁴ |
| 5 | 50 | 4 | 12 | 5.6·10⁻⁷ | −0.0062% | 6.6·10⁻⁷ |
| 5 | 200 | 2 | 7 | 6.3·10⁻⁶ | −0.082% | 8.3·10⁻⁶ |
| 5 | 200 | 4 | 7 | 4.5·10⁻⁹ | −0.00010% | −5.4·10⁻⁹ |

Both pass. The two-term fit from D ≥ 50 misses the bar on L: that window needs more terms. The differences above are
spreads over fit choices, not error bounds.

With the grid's harmonics and exact products at M = 3 (D 50 to 500), the fits give L − L₀ from −0.0031 to −0.0036, a
slope 14% to 16% above s₀ and A 0.054 above A*. The §12 join's own fit from D ≥ 300 (4 points) has L = 1.56484, that is
L − L₀ = −0.054, and s = 9.13. So removing the aliasing moves L from 1.565 to 1.615, and adding the two harmonics moves
it to 1.6186.

**σ_min.** The power p of σ_min/E = a n⁻ᵖ, fitted over each window of D, for the scaled Jacobian of each join:

| D | M = 3, this join | M = 3, grid join | M = 5, this join | M = 5, grid join |
|---|---|---|---|---|
| 50 to 120 | 4.061 | 2.967 | 5.932 | 3.891 |
| 120 to 500 | 3.591 | 3.142 | 4.311 | 3.496 |
| 200 to 1000 | 3.446 | 3.259 (to 700) | 3.856 | 3.453 (to 500) |

No power has settled. This join's falls as D grows: between neighboring points it goes from 4.47 (D 30 to 50) to 3.32 (D
700 to 1000) at M = 3, and from 6.57 (D 50 to 63) to 3.54 (D 700 to 1000) at M = 5. The §12 join's window powers rise at
M = 3, where its σ_min jumps from point to point (powers between neighbors from −4.8 to 6.8), and fall at M = 5. The two
joins give 5.9 and 3.9 on the same window at M = 5, so the §12 join's 3.89 to 3.45 is not a property of the solution
alone (numerical evidence). These data do not fix a limiting power.

**How.** Products are formed on (3M+3)//2 + 1 points, which is exact, then projected. Plain Newton from the §12 point
stalls (max |F| 5.7·10⁻⁸ at D 120, 7.0·10⁻⁶ at D 30). The scaled Jacobian has two pairs of singular values far below the
rest (about 3·10⁻⁶ and 10⁻⁹ against 4·10⁻² at D 120), and the zero sits along a curved valley. `solve` therefore takes
three plain steps and then runs Newton on the weak directions alone: the other rows are solved by chord steps at each
trial, and the step is taken on the Schur complement, damped by Deuflhard's natural monotonicity test. A cap of 0.3 on
the step was added after the M = 3 points to D 300. Plain Newton at 420 bits finishes. Upward in D, `ladder` starts from
a polynomial in 1/(D − 2) through converged points. x_l = 0.7, K = 300, ks as in §12, lowered to 1.4 D to 1.5 D at the
largest D. D 700 and 1000 at M = 5 were solved by plain Newton from the predictor alone (`--plain=1`): there the reduced
solve, run at 220 bits, does not end.

**What did not work.** The residual walk of §15 from the stalled D 120 point moved about 0.01 in μ a minute and was
stopped at μ = 0.24. From the §12 points at D 500 and up, M = 3 drifted to Δ near 1.456 or did not move. At M = 5 the
reduced solve from the M = 3 point stopped at max |F| 8·10⁻¹¹ at D 63.246 with Δ 1.8014, and the converged value is
1.8031: along the valley a small residual is not a solution. A predictor through converged points cured both.

**Perturbed points.** Each converged point is moved by 10⁻⁶ in the scaled variables and solved again. All 13 points at
M = 3 come back. At M = 5 those at D 50, 80, 92 and 200 come back. At D 63.246, 120 and 250 the second solve stops
short, with max |F| still above 10⁻¹², and from 10⁻¹⁰ all three return. D 320 and up at M = 5 and the grid set's D 500
were not perturbed.

**Checks and commands.** They are in the docstring of `join2_proj.py`. `series` puts the recurrences' series back into
the projected equations (≤ 10⁻⁶⁸, M = 3 and 5) and fails with a product unprojected, `--mutate=alias`, `centre` or
`horizon`. `jac` compares the exact Jacobian with central differences (10⁻⁷⁶) and `--mutate=jac` fails. `full` puts a
stored 33-sample state into the projected join at M = 9, 13 and 17 and finds the unprojected F to under 0.06 of the
dropped harmonics, and `--mutate=alias` fails. `grid` fails with `--mutate=exact`. The points are in `join2_proj.csv`,
and the runs' records are in the raw-data repository, `I1128-proj-mm5/`.
`python3 join2_proj.py fit --csv=join2_proj.csv --grid=join2_band.csv,join2_m5.csv` gives the fits and powers above and
fails with `--mutate=target`. With `--set=grid` it fits the grid's harmonics and fails, their limit not being
Theorem A(3)'s.

## 17. The projected join's weak block against Theorem A(M)'s Jacobian (#1128)

The question is whether the weak block of §16's join, divided by its known dependence on n, tends to Theorem A(M)'s
Jacobian Dg(p*). That would give one solution of the join near the theorem's zero for every large n.

**Verdict.** It does not hold in the form asked. A weaker form holds in part (numerical evidence).

- As asked it fails. No constant change of basis on S's rows gives DJ, the Jacobian of the jumps J_ν that are
  Theorem A(M)'s g: the slower pair's row is at sine 0.94 to 0.99 to DJ's from D 30 to 500.
- The powers are the predicted ones. det(S/E) falls like n^−Σ(Re λ + 1) at M = 3 and M = 5.
- With an n-independent outer factor W on the rows, the rows of S at M = 3 for the slower pair of exponents tend to
  those of the derivative of the Stokes constants. W is not one of §14.1's scalings and is not computed.
- That derivative is M(ξ₁)⁻¹DJ. It has the same zeros as the jumps and, unlike DJ, does not depend on ξ₁.
- Not shown: the second pair's rows at M = 3, any row at M = 5, and W invertible. So no contraction constants are given.

The form tested is

```math
S(n) = E\,n^{-1}\; W\, n^{-G}\; D_k\, C \,(1 + o(1)), \qquad D_k = M(\xi_1)^{-1} DJ .
```

S is the Schur complement of the join's scaled Jacobian on the rows U = (p + m)/√2 and the columns (√n p1 without the
phase harmonic, Δ), and E = ((1 − x_l²)/x_l²)^(n/2). G is the fast mode's exponent matrix and DJ the Jacobian of the
jumps J_ν at ξ₁ = 0.2. M(ξ₁) holds the linearized fast solutions there, so D_k is the derivative of the Stokes constants
at the zero. C is the change from the theorem's unknowns to the columns. W carries the fast mode from the inner region
to x_l and is not computed.

**Exponents.** In z = x²/n the fast mode behaves like e^(−1/(2z)) z^G, with G = [F² ·] − 3/2 − ω ∂θ on the odd harmonics
up to M. Its eigenvalues λ at Theorem A(M)'s zeros:

| M | λ |
|---|---|
| 1 | 1.731258 ± 2.491850 i |
| 3 | 2.217642 ± 3.887561 i, 2.237009 ± 11.278647 i |
| 5 | 2.206729 ± 3.819348 i, 2.196877 ± 11.463498 i, 2.216231 ± 18.730978 i |

Each is also measured on an integrated fast mode, which agrees to 1.9·10⁻⁶ at M = 1, 5.9·10⁻⁵ at M = 3 and 4.1·10⁻⁴
at M = 5. At M = 1 the value is 6.5·10⁻⁵ from the four decimals of `B_chain`. On the outer side,
`solver/proof/b8m3_lc.py check --M=3` matches eig(Q) − ½ to the eigenvalues of its inner matrix within 6.3·10⁻⁵, and
eig(Q) = λ + 1. So the outer exponent is (n − 1)/2 + eig(Q) = n/2 + G + ½, whose diagonal is FIRST_ORDER's Λ_μ.
The two sides are not added: they are one G seen from two ends. The powers of the join see it once, and the n/2 part is
in E. The outer side was checked at M = 3 only.

**The weak block.** J's smallest M + 1 singular values split from the rest on every projected point up to D 500, by
factors of 150 to 6300. So there are M + 1 weak directions. The factor is 9.8 and 5.5 at D 700 and 1000 at M = 3, and
9.0 and 4.2 at M = 5. Points with a factor under 10 are not counted in the determinant or the row test; the table of
powers shows them too. σ_i(S)/σ_i(J) lies between 1.04 and
3.74 on the 21 counted points. The left weak vectors have at least 0.937 of their weight on the U rows. Of the right weak
vectors, one is mostly Δ (0.94 to 0.95 at D 200) and the other M are mostly the unknowns c0 (0.76 to 0.87), with about
0.1 on p1 and under 0.08 on m_h. J_ll, the block that is eliminated, has its smallest singular value falling from 0.085
at D 30 to 0.014 at D 500.

**Powers.** Before any S was formed the forecast was M + 1 weak directions, each σ_j(S/E) falling like n^−(Re λ_j + 1):
3.218 and 3.237 at M = 3, and 3.197, 3.207 and 3.216 at M = 5. The local power of the smallest singular value over E, of
J (§16) and of S:

| D | M = 3, J | M = 3, S | D | M = 5, J | M = 5, S |
|---|---|---|---|---|---|
| 120 → 200 | 3.718 | 3.459 | 120 → 200 | 4.777 | 4.372 |
| 200 → 300 | 3.586 | 3.438 | 200 → 250 | 4.346 | 4.014 |
| 300 → 400 | 3.485 | 3.362 | 320 → 400 | 3.950 | 3.716 |
| 400 → 500 | 3.445 | 3.320 | 400 → 500 | 3.813 | 3.615 |
| 500 → 700 | 3.389 | 3.329 | 500 → 700 | 3.673 | 3.519 |
| 700 → 1000 | 3.320 | 3.285 | 700 → 1000 | 3.543 | 3.430 |
| predicted | 3.237 | 3.237 | predicted | 3.216 | 3.216 |

At M = 3, S's power is 0.08 above the predicted one at the largest counted D, and J's and S's are 0.08 and 0.05 above
it at D 700 → 1000. At M = 5 they are 0.33 and 0.21 above at D 700 → 1000. There J's excess times n is 182, 239, 261,
266, 269 and 273 at D 50 → 63, 120 → 200, 320 → 400, 400 → 500, 500 → 700 and 700 → 1000, so it approaches like 1/n with
a large coefficient. S's excess times n is 28 to 54
at M = 3 and, at M = 5, 177 to 179 from D 120 → 200 to D 700 → 1000. So σ_min passes the forecast's test at both M:
within 0.1 at the largest D, or approaching like 1/n. The determinant does not depend on W or D_k. A fit of ln |det(S/E)| with −P ln n and corrections in
ln n/n, 1/n and their squares gives P = 12.8846 at M = 3 (predicted 12.9093) and 19.2063 at M = 5 (predicted 19.2397).
Other choices of points and terms give 12.90 to 13.06 and 19.17 to 19.22. That spread is a range over fit choices, not
an error bound. The log-periodic part was not measured separately.

**The rows, with W.** With Y = nS/E, W cancels: Y(n1)⁻¹Y(n2) = (D_k C)⁻¹ (n1/n2)^G D_k C. So the eigenvalues give the
exponents, and each left eigenvector should be the mode's row of V⁻¹D_k C. No constant is fitted. At M = 3, for the pair with Im λ = 3.888:

| D | sine of the angle between the rows | sine × n | measured λ |
|---|---|---|---|
| 120 → 200 | 0.0583 | 8.9 | 2.365 + 3.468 i |
| 200 → 300 | 0.0358 | 8.7 | 2.342 + 3.606 i |
| 300 → 400 | 0.0248 | 8.5 | 2.342 + 3.675 i |
| 400 → 500 | 0.0184 | 8.2 | 2.332 + 3.719 i |
| 500 → 700, not counted | 0.0144 | 8.5 | 2.315 + 3.760 i |
| 700 → 1000, not counted | 0.0366 | 31 | 2.480 + 3.823 i |

The sine times n stays between 7.0 and 9.4 from D 50 → 63 to D 400 → 500, so the row error falls like 1/n. The phase is
slower. In the five pairs from D 50 to 120 the imaginary part comes out between 1.8 and 10.4 in size instead of 3.888.
It is defined only modulo 2π/|ln(n1/n2)|, and no branch is close. This is not explained.

The pair with Im λ = 11.279 is not shown to converge. Its row sine is 0.91 to 0.99 up to D 300, then 0.42, 0.35, 0.50
and 0.32, while its λ reaches 2.337 + 11.060 i at D 400 → 500. At M = 5 the rows of D_k at ξ₁ = 0.2 and 0.18 differ in
direction by 1.0, so double precision does not give them and there is no row test.

**The matrix, as asked.** The asked law is that R(n) = V n^G V⁻¹ B (nS/E) C⁻¹ tends to a multiple of Dg = DJ, with
G = V diag(λ) V⁻¹ and B a constant change of basis on S's rows. The row test cancels every constant factor on the left,
B included, so the law needs its rows to be those of V⁻¹DJ C. For the pair with Im λ = 3.888 they are not: the sine is
0.94 to 0.99 on every counted window (`compare --mutate=jumps`). So no entry ratio is tabulated and nothing is
extrapolated.

**Extrapolation.** Linearly in 1/n from two neighboring pairs of points, the slow mode's row is at sine 2.7·10⁻²,
2.2·10⁻² and 4.3·10⁻³ to D_k's row on D 120 to 300, 200 to 400 and 300 to 500. The raw pair D 400 → 500 is at
1.8·10⁻². Only the last window improves much on it, so the extrapolation is not steady, and it is not claimed as a test.

**Planted truth.** `compare --planted` puts a made-up S of the law's form, with seeded random Q and correction
R, at the same D through the same code. It was run after the real data, not before. The determinant's power comes
back as 12.9088 for 12.9093 at M = 3 and as 19.2397 for 19.2397 at M = 5. The slow row's sine times n is 2.8 to 3.6
on every counted window but D 200 → 300, where it is 6.1. There the phases of two modes differ by 0.08 rad mod 2π,
so the two-point transfer cannot separate them. The extrapolated row misses the bar set in the code, 10⁻³: it is
at 1.2·10⁻³ on D 300 to 500 and at 5·10⁻² to 6·10⁻² on the windows that hold D 200 → 300. The row test also
rejects this truth, for the same window. So the run exits 1. On the real data that window is not out of line.

**How good the target is.** D_k does not depend on ξ₁, so a change with ξ₁ is the error of double precision. The slow
mode's row at ξ₁ = 0.19 and 0.21 is at sine 6.0·10⁻⁴ and 2.1·10⁻⁴ to the row at 0.2, at 0.18 and 0.22 at 7.4·10⁻³ and
3.3·10⁻³, and at 0.24 at 0.83. So the window in ξ₁ is narrow, and no agreement below about 10⁻³ is claimed. The fast
pair's row does not move at any of these radii, down to the angle's resolution of about 10⁻⁸. Its failure to converge is
not the target's error.

**Controls.** Each must fail, and each does (exit 1).

| mutation | what is changed | what fires |
|---|---|---|
| `compare --mutate=second` | DJ at the second zero, (3.7706, 1.1286) at M = 3 | the row test |
| `compare --mutate=jumps` | the rows of DJ, without M⁻¹ | the row test, the exponents |
| `compare --mutate=lambda` | one eigenvalue's real part up by 0.5 | the determinant at M = 3 and 5, the exponents |
| `compare --planted --mutate=lambda` | the same, on the planted S | the determinant at M = 3 and 5, the exponents |
| `compare --mutate=grid` | the grid join's S | it has 3 weak directions at M = 3, not 4 |
| `block --mutate=rows` | the W rows as the small ones | the block's own checks |
| `exponents --mutate=coupling` | one coupling sign | the integrated fast mode, off by 7.1 |

The grid control fails on the count alone, so it says nothing about that join's powers.

**What a uniform statement still needs.** A contraction argument for every n ≥ n₁ needs the limit matrix, so first W:
computed from the linearized outer problem, and shown invertible. It also needs the rows of the second pair at M = 3 and
of every pair at M = 5, which takes D_k in multiprecision. Only then do the constants make sense: the norm of the
inverse limit, the size of the 1/n term on the points, and the second derivative. No n₁ is given.

**Checks and commands.** From `solver/factored_s/`, with the raw-data folder `I1128-proj-mm5/`:

    python3 join2_weak.py exponents
    python3 join2_weak.py block --records=I1128-proj-mm5 --out=DIR --procs=6
    python3 join2_weak.py compare --blocks=DIR --csv=join2_weak.csv
    python3 join2_weak.py compare --blocks=DIR --planted
    python3 join2_weak.py radii

and `python3 solver/proof/b8m3_lc.py check --M=3` from the root for the outer side. `join2_weak.csv` has one row per
point, made on arm64 macOS. A rerun of `compare` on x86-64 Linux gives the same verdicts and the same digits but in the
slow row's two sine columns, which move by up to 0.2% (double precision). The blocks and the logs are in raw
`I1128-weak-mm5/`.

## 18. The Stokes derivative in multiprecision, and the rows at M = 5 (#1128)

**Verdict.** The law of §17 is not established at either M (numerical evidence).

- D_k is now known at both M: its rows agree between radii to 1.4·10⁻³¹ at M = 3 and 1.3·10⁻²³ at M = 5.
- A planted S of §17's form, with a constant W, comes back within 2.5·10⁻⁴ at both M.
- On the join's S the pass criterion fails for every pair at both M.
- At M = 3 the slow pair's two-point rows still approach D_k's like 1/n, as §17 found. Against the second zero's D_k
  they stay near sine 0.22. A fit over all points does not approach D_k's row.
- At M = 5 nothing is shown. The slow pair's sine falls from 0.45 to 0.08 at D 400 → 500, not like 1/n. On eight of the
  nine windows it is smaller against the second zero's D_k, so D ≤ 400 does not tell the two zeros apart.
- The faster pairs' own rows do not approach D_k's. So W was not computed, and no uniform statement follows.

**D_k.** `stokes_mp.py` takes DJ from the variational equations along the certificate's path and M(ξ₁) from the same
Taylor integrator on the real axis, at 256 bits with a local tolerance of 10⁻³⁶. The zero is the certificate's, refined
by one Newton step. The fast solutions start at ξ = 0.075 from their asymptotic series. With y = y* + δ, D = ξP, S = zQ,
z = ξ², and s = iμw, a fast solution is (ξ u_P, z u_Q, u_C) e^(−1/(2z)), u = z^λ Σ c_j z^j, and

```math
2z^2u_P'+u_P=z\,d\Phi,\qquad 2z^2u_C'+u_C=z^2\,dCE,\qquad 2z^2u_Q'+u_Q=d[C\Phi]+z\,\big(d[CE\,P]-(2+s)u_Q\big),
```

with Φ = [C Q] − (1 + s)P, E = [P P]/2 and CE = [C E]. (λ, c_Q0) is an eigenpair of G. At ξ = 0.075 the series solves
the integrator's linearized equations to 4.3·10⁻³² at M = 3 and 3.6·10⁻²⁸ at M = 5, relative. Nothing is taken from
`join2_weak.py`'s linear algebra. The rows at ξ₁ = 0.2, 0.25 and 0.3 are compared as directions. `stokes_mp.csv` holds
them.

The start point matters at M = 5. The background is integrated forward from the series of y* at the start, and its error
grows like the fast solutions. From ξ = 0.063 the slow row at ξ₁ = 0.2 and 0.3 differed by 2.5·10⁻⁷, over the bar of
10⁻¹⁰.

Against `join2_weak.py`'s double precision at ξ₁ = 0.2 (M = 3), the slow rows are at sine 2.1·10⁻⁴ and the second
pair's at 4.1·10⁻⁹. So §17's target was right to the accuracy it claimed.

**Planted truth.** S = E n⁻¹ Q n^−G (1 + R/n) D_k, with seeded random Q and R, goes through the code that reads the real
blocks, at their D. Two estimators of a row are used, and neither reads D_k to form it.

- Two points: the left eigenvectors of the transfer between them, as in §17. The window for an upper D takes the nearest
  lower D at which every (Im λ_i − Im λ_j) ln(n2/n1) stays 0.5 rad or more from 0 mod 2π. The phases alone choose it.
  Every pair has windows up to D 500, so no D was added. Its error is of order 1/n, so it cannot reach 10⁻³ here.
- All points (D ≥ 80): the p for which n^λ p (nS/E) is closest to a + c/n + d/n². The row is a.

The second estimator was chosen before the planted and the real runs. With (1 + R/n) its form is exact, so the test
with terms in 1/n² and 1/n³ is the one that can fail:

| pair | M = 3, sine | M = 5, sine |
|---|---|---|
| slow | 1.5·10⁻⁴ | 1.6·10⁻⁴ |
| second | 1.4·10⁻⁴ | 1.8·10⁻⁴ |
| third | | 2.5·10⁻⁴ |

The bar of 10⁻³ is met at both M. §17's planted row missed it because its windows held D 200 → 300, where two modes'
phases nearly coincide.

This truth is kinder than the data. With a correction W (1 + L/n) of the outer factor, L random, the all-point fit
misses at 6.4·10⁻² at M = 3 and 0.20 at M = 5 (`--left=1 --second=1`). §17 allows such a term.

**The comparison.** The slow pair, sine of the two-point row to D_k's:

| M = 3 window | sine | sine × n | M = 5 window | sine | sine × n |
|---|---|---|---|---|---|
| 30 → 50 | 0.507 | 18.6 | | | |
| 50 → 63 | 0.153 | 8.3 | 50 → 63 | 0.447 | 24 |
| 63 → 80 | 0.136 | 9.4 | 63 → 80 | 0.679 | 47 |
| 80 → 93 | 0.083 | 7.0 | 80 → 92 | 0.379 | 32 |
| 93 → 108 | 0.076 | 7.5 | 63 → 120 | 0.522 | 44 |
| 108 → 120 | 0.068 | 7.6 | 120 → 200 | 0.362 | 55 |
| 120 → 200 | 0.058 | 8.9 | 200 → 250 | 0.323 | 72 |
| 120 → 300 | 0.213 | 40 | 250 → 320 | 0.177 | 50 |
| 300 → 400 | 0.025 | 8.5 | 320 → 400 | 0.241 | 86 |
| 400 → 500 | 0.018 | 8.2 | 400 → 500 | 0.082 | 36 |

At M = 3 the window D 120 → 300 has a phase separation of 0.56 rad, barely over the rule. Without it sine × n stays
between 7.0 and 9.4 from D 50 → 63 to D 400 → 500. The last two windows, taken linearly in 1/n, give 4.3·10⁻³.

The all-point fit (D ≥ 80, three terms) is at sine 0.16 to D_k's row at M = 3, with a relative residual of 0.11, against
2·10⁻⁵ on the planted S. At M = 5 it is at 3.9·10⁻², residual 2.5·10⁻². Other choices of D and terms give 2.3·10⁻² to
0.19 at M = 3 and 3.9·10⁻² to 0.12 at M = 5, a range over fit choices. A fit of all modes at once, with general
matrices, does not do better on the slow row at M = 3 (6.8·10⁻² to 0.41). None of the planted forms reproduces both of
M = 3's results. So the data hold a term that the model of these fits does not.

**The faster pairs.** Their own rows stay far from D_k's: 0.35 at the best window at M = 3, 0.98 or more at M = 5. A 1/n
term of W would put the slow mode, the largest part of nS/E, on top of a faster one. So the parts of the rows orthogonal
to the slower pairs' rows were compared too. This measure was chosen after seeing the data.

- M = 3, second pair: 0.073, 0.056, 0.052, 0.027 and 0.0047 on the windows from D 63 to 200, 0.019 at 200 → 400 and
  0.0024 at 400 → 500. The window D 120 → 300 gives 0.98. It is not a clean 1/n.
- M = 5: the second pair's is 0.08 to 0.76 from D 63, with 0.71 at the last window. The third's is 0.71 to 0.92.

At M = 5 the slow pair's sine × n is 36 at the last window, against 8 at M = 3. §17's powers at M = 5 approach
their limit with a coefficient several times M = 3's too. So D ≤ 500 may be before the asymptotic range there. That
is not tested.

**Controls.** Each must fail (exit 1).

| command | what is changed | what fires |
|---|---|---|
| `rows 3 --mutate=coupling` | one coupling's sign | max \|J\| = 36 at ξ₁ = 0.2: p is not a zero |
| `rows 3 --mutate=second` | DJ at the second zero, (3.7706, 1.1286) | the rows change with ξ₁, by up to 0.15 |
| `rows 3 --mutate=series` | one coefficient of each fast solution, by 10⁻⁶ | the residual, 1.7·10⁻⁸ against 10⁻²⁵ |
| `double --mutate=second` | each row against its pair's other mode | the slow rows' sine, 0.88 |
| `compare 3 --planted --mutate=lambda` | the slow pair's Re λ up by 0.5 | the fit, 5.4·10⁻³ (7.9·10⁻³ at M = 5) |
| `compare 3 --planted --mutate=second` | D_k of the second zero | the fit, 0.25 (0.17 at M = 5) |

With `--mutate=series` the rows still agree between radii to 1.4·10⁻³¹, while the slow row's norm is off by 0.12%. So
the agreement between radii does not test the fast solutions' start values. Only the residual does.

On the join's S the pass criterion already fails, so a control's exit code says nothing there. The values do.

- M = 3, D_k of the second zero: the slow pair's two-point sine stays between 0.20 and 0.25 from D 50 to 500, against
  0.018 at D 400 → 500 with the right D_k. The second pair's row modulo the slow one ends at 5.7·10⁻² instead of
  2.4·10⁻³.
- M = 5, D_k of the second zero: the slow pair's two-point sine is smaller than with the right D_k on every window but
  the last, where it is 0.17 against 0.08. The all-point fit prefers the right one, 3.9·10⁻² against 0.15, but misses
  its bar with both.
- λ moved (`--mutate=lambda`): the two-point rows do not use λ, and the all-point fit at M = 5 barely changes, from
  3.9·10⁻² to 3.6·10⁻². So that fit does not test λ on the real data.

**Two runs that hung.** `rows 5` at the second zero and `rows 3 5 --mutate=coupling` ran for five hours without
returning and were stopped. They had no time limit, and the integrator has no step limit. The coupling control went on
past ξ₁ = 0.2, where p is already not a zero; it now stops there. The second zero was started at ξ₁ = 0.2 from its
stored 9 digits, and its Newton now starts at ξ₁ = 0.12. That a path blew up in each is inferred: the runs kept no log of
their steps. Run the controls and the second zero under `gtimeout`.

**Not done.** The outer factor W (step 5 of the task), since the comparison does not pass at either M.

**Checks and commands.** From `solver/factored_s/`, with DIR for the output and BLOCKS the `--out` folder of §17's
`join2_weak.py block`:

    python3 stokes_mp.py rows 3 5 --csv --json=DIR
    python3 stokes_mp.py rows 3 5 --at=second --json=DIR
    python3 stokes_mp.py double --json=DIR
    python3 stokes_mp.py compare 3 --blocks=BLOCKS --json=DIR
    python3 stokes_mp.py compare 3 --blocks=BLOCKS --json=DIR --planted --second=1
    python3 stokes_mp.py compare 3 --blocks=BLOCKS --json=DIR --mutate=second

and the same for `compare 5`. `compare` on the join's S exits 1, and the planted one exits 0. The blocks are stored in the
raw folder `I1128-weak-mm5/s/`, the runs' output in `I1128-stokes-mm5/`.
