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

**Verdict.** Not yet written: the forecast below was committed before any solve of the M-truncated system.

**What is solved.** The unknowns are p₁, c₀, m_h (each M samples on the half period at θ_i = iπ/M) and Δ, 3M + 1 numbers.
The rows are the join at x_l = 0.7 in p, m and c between one centre series F₀ (order 220, form S's regular series) and the
horizon element A₀ (a = 1, order 170), and hp's phase row Σ sin(θ_i) p₁,i. No harmonic is pinned and no node is interior.
`solver/factored_s/join2_mp.py` forms both series in 126 digits (gmpy2 mpfr) with forward-mode tangents, so the Jacobian is
exact.

**Forecast** (`~/out1128j/forecast.md`, written before the first solve). From the −1.03 per harmonic of section 5's
neighbour note and the e^{−4.2k} fall of the selection directions (SLAVING_REVIEW.md section 5), not from a solve:

| M | highest odd harmonic held | Δ_M − Δ at D 1000 | scaled σ_min |
|---|---|---|---|
| 3 | 3 (the grid's Nyquist, cos only) | 1e-2 (1e-3 to 1e-1) | 1e-5 (1e-7 to 1e-3) |
| 5 | 5 (Nyquist) | 2e-4 (1e-5 to 1e-2) | 1e-9 (1e-11 to 1e-7) |
| 8 | 7 | 1e-6 (1e-8 to 1e-4) | 1e-14 (1e-17 to 1e-11) |

σ_min at M 8 stays above 1e-40, so the stop rule's first arm does not fire.
