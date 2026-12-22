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
