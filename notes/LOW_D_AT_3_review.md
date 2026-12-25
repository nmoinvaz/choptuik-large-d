# LOW_D_AT_3_review: a second derivation of the equations at D = 3 and a test of the note's verdict

Issues #1195 and #1328, 2026-12-25. Reviews [LOW_D_AT_3.md](LOW_D_AT_3.md). Script: `solver/rt/rt_d3_review.py`.

**Verdict.**
- **The equations hold.** The W row at eps = 0 is linear and homogeneous in W, and every row and the cone equal the
  note's, term by term (checked symbolically from EEG's Eq. (5); the one shared input is named in section 1).
- **The centre argument holds as a statement about regular roots, and it holds for more than the note says.** At
  eps = 0 the W row integrates to $`\xi W = A(t)\,e^{\int (s_2 - s_3)/2\mu}`$, so any W with $`W = o(1/\xi)`$ at the
  centre is zero, with no analyticity (section 2, proved by hand; its identities are checked in the script).
- **The sentence "no root with W not zero at eps = 0 that continues the branch" does not follow.** The branch has
  W(1) ≥ 0.17 at every row, so its limit is not a regular root, which is all the argument says. A limit with a
  layer at the centre and a singular outer solution $`W \sim a/\xi`$ is homogeneous at eps = 0 and is not excluded
  (section 4). The plain D = 3 system (W = 0, c = 0) is not excluded either: no root of it was found (section 3).
- **The turning-point sentence fails.** Nine newer solves reach eps 0.002559. Delta is 2.3175 there and still rising
  with a growing slope. All 12 windows of the square-root fit that were tried are refuted (section 5).

| link of the note | verdict |
|---|---|
| the W row is homogeneous in W at eps = 0 | holds |
| a regular centre gives W = 0 on the whole half line | holds with a change: state the hypotheses (section 2) |
| the light cone then needs c = 0 | holds |
| c ≤ −0.034 along the walk, and falling | holds with a change: c_max is not monotone (section 5) |
| so no root with W not zero continues the branch | fails as worded: it excludes only a regular, bounded limit |
| the branch turns at eps ≈ 0.003 | fails: refuted by the newer solves |

## 1. Derivation (`derive`, exit 0)

`rh.Omegas` (EEG's Eq. (5), which `rt_eqs_check.py` checks against the covariant equations) is shared with the note's
check; nothing else is. The script writes $`\omega_i^\pm = (s_i \pm d_i)/2`$, $`\omega_1 = w`$, solves
$`\Omega_i^\pm = 0`$ for the xi-derivatives itself (the W row is $`\Omega_1^+ + \Omega_1^-`$, where $`w_t`$ cancels),
sets $`D = 3 + \varepsilon^2`$, $`w = W/\varepsilon`$, and compares with the note's rows.

- **Differences from the note: none.** The derived $`R_1^t`$ equals the note's polynomial to the last term, and so do
  $`T_2`$, $`T_3`$, $`T_4`$ (with the eps terms of the old rows), with no pole in eps. The identity
  $`d_{ix} = s_i + \xi s_{ix} + s_{it}/\mu`$ holds for i = 2, 3, 4.
- **At eps = 0:** $`R_1^t = 4W(s_3 - s_2)`$, with no term without W and none quadratic in W.
  $`R_2 = W^2 - s_2^2 + d_2^2`$; $`T_3`$ has W only through $`R_3 = -W^2/2 - (s_4^2 - d_4^2)/2`$; $`T_4`$ has no W.
- **The cone:** $`4\,\Omega_2^-(\xi{=}1) = W^2 + 2\varepsilon h W + c`$, $`h = 2\mu - s_2(1)`$, c as in the note (needs
  $`\omega_2^+`$ to be $`C^1`$ at ξ = 1, where $`D^- = -\partial_t`$). At eps = 0: $`W^2 + 4(\mu m - p_t - pm) = 0`$.
- **Controls (each exits 1):** `--mutate=wsign` ($`s_3 \to -s_3`$ in $`\Omega_1`$; fails the $`R_1^t`$ match,
  homogeneity, G, the balance), `w2` (the $`(D-3)w^2`$ term of $`\Omega_2`$ dropped; fails $`T_2`$, $`R_2`$, the cone),
  `hcone` (the $`2\varepsilon hW`$ term dropped; fails the cone), `hdef` ($`H = \mu + Q\xi`$; fails the identity of
  section 2), `sing` (amplitude 4 mu² for 8 mu²; fails the balance).

## 2. The centre (proved by hand; the identities are checked in `derive`)

From the definitions of EEG's Eq. (4), $`s_2 - s_3 = 2\mu\,H_\xi/H`$ with $`H = \mu + Q\xi^2`$ (sympy, any ζ and Q), and
$`\omega_1 = 2\xi Q + s_2`$. At eps = 0, $`(\xi W)' = -\xi W (s_3 - s_2)/2\mu`$, so $`(\xi W/H)' = 0`$. At eps ≠ 0,
exactly,

```math
(\xi W/H)' = \varepsilon\, G / H,\quad G = -\varepsilon W\left(1 - \tfrac{\xi s_2}{2\mu}\right) - \tfrac{\xi}{8\mu}\left(2W^2 + 2\varepsilon^2 d_2^2 + 4 d_3 d_2 - 2(s_4^2 + d_4^2)\right).
```

**Statement.** At eps = 0 let μ ≠ 0 be a constant, $`s_2, s_3`$ continuous on (0, 1] with $`s_2 - s_3`$ integrable at 0
(a regular centre has both $`O(\xi)`$), and $`W = o(1/\xi)`$ at 0. Then $`W \equiv 0`$ on (0, 1], at each t separately.
- **Proof.** The row is a linear ODE in ξ at fixed t, so $`\xi W = A(t)\,E(\xi)`$ with E positive and bounded near 0,
  and $`\xi W \to 0`$ gives A = 0. Not used: a series, analyticity, boundedness of W, the other rows, the cone.
- **Singular W.** $`W = a/\xi`$ is the homogeneous solution (A ≠ 0). The W row does not exclude it. The condition that
  does is the regularity of the other fields, $`s_2 - s_3 = O(\xi)`$ (equivalently $`H(0) = \mu`$, the sphere radius
  $`r = \xi e^{-\zeta}/H \approx \xi e^{-\zeta}/\mu`$), or $`W = O(\xi)`$ ($`\omega_1`$ odd and smooth). A W that is
  bounded and not zero at 0 needs $`s_2 - s_3 \approx 2\mu/\xi`$ (section 4, a = 0): also a singular centre.
- **Does the centre growth of d₃ (eps^−0.38) open a way round?** Yes, for a limit, not for a regular root: the statement
  needs a regular centre, and a layer at the centre breaks that (section 4).

## 3. The cone and the plain D = 3 system

At D = 3 the field w decouples: with W = 0 the rows of $`s_i, d_i`$ are the plain rows at D = 3, and w solves its own
linear equation with those fields as sources. "W ≠ 0" is the scaling $`w \sim 1/\varepsilon`$, a different limit. With
$`W \equiv 0`$ the cone gives c = 0, that is $`p_t = m(\mu - p)`$ at ξ = 1. What remains is the plain D = 3 system for
$`s_i, d_i, \mu`$ with this condition. **A root of it is not excluded; none was found.** The note's Newton starts at eps
= 0 ended in a non-finite pivot (its section 4), which is a failure of a start, not a proof. "No root" covers, by the
note's argument: every solution with $`W = o(1/\xi)`$ and a regular centre has W = 0 (so the roots with W ≠ 0 and a
regular centre do not exist). It does not cover: singular centres, layered limits, or roots of the plain system.

## 4. Other scalings (what section 1 of the note does and does not exclude)

| scaling as eps → 0 | excluded by the W row and the centre argument? |
|---|---|
| W = O(1), all fields bounded, regular centre | **yes** (section 2): W = 0, then c = 0, against W(1) ≥ 0.17 |
| W → 0 with w = W/eps = O(1): the plain D = 3 system | no; no root found. The branch does not approach it: c_max ≤ −0.034 |
| eps ≪ W ≪ 1 (w → ∞, W → 0) | no; the cone needs c = −W² − 2 eps h W → 0, which the walk does not show |
| W = O(1) outside a centre layer of width δ(eps) → 0, fields large inside | **no**: the centre is not regular in the limit |
| W → ∞ like eps^−q, 0 < q < 1 | no; c ≈ −W² makes the fields unbounded; W1_max rises 0.30 → 0.62 on the walk |
| Δ → ∞ through μ → ∞ or through the mean of d₃(t, 0) | no; the argument needs μ finite. On the walk Δ − 4πμ is 0.489 to 0.558, and μ rises 0.1131 → 0.1376 |
| μ → 0 | no; at μ = 0 the centre has H(0) = 0 and a bounded $`W = AH/\xi`$ is allowed. Not approached |

**The layered limit.** Take the outer fields bounded and W = O(1) for ξ ≫ δ. Then $`\xi W = A\,H`$ holds in the outer
region at eps = 0, with the outer H, and the centre condition is replaced by matching. The leading balance of all four
$`\xi`$-rows at eps = 0 with $`W = a/\xi`$, $`s_i = b_i/\xi`$, $`d_i`$ of lower order and $`t`$-independent coefficients
is (sympy, `derive` 5):

```math
a^2 - b_2^2 + 2\mu b_2 = 0,\quad a^2 + 4\mu b_3 + b_4^2 = 0,\quad b_2 b_4 = 0,\quad a(b_2 - b_3) = 0.
```

For a ≠ 0 the only solutions are $`a = \pm 2\sqrt2\,\mu`$, $`s_2 = s_3 = -2\mu/\xi`$, $`s_4 = o(1/\xi)`$ (conjecture
that it extends to a solution: only the leading order is checked, nothing about the horizon or the matching). With a = 0
(W regular): $`b_2 = 0`$ and $`b_3 = -b_4^2/4\mu`$, or $`b_2 = 2\mu`$ and $`b_3 = b_4 = 0`$.
- **Required growth.** From the identity of section 2 at ξ = 1, $`\int_0^1 (s_2 - s_3)\,d\xi = 2\mu\ln(H_1/\mu)`$ with
  $`H_1 = \mu + (W_1/\varepsilon - s_2(1))/2`$. With $`W_1`$ fixed this grows like $`2\mu\ln(1/\varepsilon)`$: no limit
  with $`s_2 - s_3`$ bounded in $`L^1`$ and W(1) ≠ 0 exists. From the profile table (H₁ ≈ W₁/2eps + μ, a few percent) it
  is 0.6 to 0.7 at eps 0.059 and 1.5 to 1.9 at eps 0.0026 (numerical evidence; the states are not in the repository, so
  the integral itself was not computed). The growth is carried by a layer.
- **The data do not show the outer 1/ξ form.** The largest |W| over t at ξ = 0.02, over ξ, is 0.32 to 0.35 (rows with
  eps ≤ 0.005): the regular form $`W_1\xi`$, against $`2\sqrt2\mu/\xi^2`$ = 970. W is 0.55 at ξ = 0.2 and 2.1 at 0.3
  (eps 0.0026), so any outer region starts beyond ξ ≈ 0.3 (numerical evidence).

## 5. Numbers (`numbers`, exit 0; every ± is a spread over rows or windows, not a bound)

**c along the walk** (31 rows of `rt_d3_profile.csv`, one in three of the states):
- c_max (the largest over t, the one that must reach 0) is at most −0.03405 (eps 0.00262, a row the note calls
  unresolved). On the 24 rows with eps ≥ 0.003 it lies in [−0.0459, −0.0349] and W(1) ≥ 0.1716.
- It is not monotone: −0.0395 at eps 0.059, −0.0349 at 0.0252, −0.0459 at 0.00347, then −0.0341 at 0.00262 (slope −14.5
  per unit eps over the last 11 rows, local, not a law). c_min falls monotonically from eps 0.04 (−0.1117) to −0.3933.
- **Change for the note:** "falling" holds for c_min and for c_max down to eps 0.0035. Neither the fall nor the last
  rise points at 0 or away from it; the rise rests on rows the note calls unresolved.

**The newer solves** (9 rows, D − 3 from 6.55e-6 to 9.75e-6, eps 0.002559 to 0.003122):
- They lie on the walk: at 4 matching D (eps 0.00312 to 0.00262) the 192-point solves differ from the walk's M = 128
  rows by 5e-12, 1.1e-10, 2.5e-10 and 2.7e-10. So Δ at M = 128 below eps 0.003 is good to about 3e-10 there (a spread
  between two M), though the note calls those rows unresolved by their constraint.
- Delta rises as eps falls through all nine, to 2.317508 at eps 0.0025593. dΔ/deps between neighbours:
  −182 (eps 0.00290), −343, −387, −428, −465, −484, −505, −536 (0.00257); the note has −140 at 0.00302.

**Windows of the note's fit** $`\Delta = a + b\sqrt{\varepsilon - e_s} + c(\varepsilon - e_s)`$ (the note's code, same
law). Criterion, fixed before the run: refuted if $`e_s`$ is at least the lowest new eps, or if the fit misses a new Δ
by more than max(10 rms, 1e-5).

| window of eps (rows) | best e_s | refuted by |
|---|---|---|
| 0.0047–0.0097 (13; the note's) | 0.00294 | e_s above 0.00256 |
| 0.0030–0.0097, –0.0060, –0.0040, –0.0130; 0.0035–0.0070; 0.0040–0.0080; 0.0047–0.0120 | 0.00272 to 0.00318 | e_s above 0.00256 |
| 0.0060–0.0130 (12) | 0.00223 | miss 0.12 |
| 0.0026–0.0040, 0.0026–0.0035, 0.0026–0.0030 (rows below 0.003) | 0.00247 to 0.00254 | miss 1.0e-3 to 1.1e-2 |

- **All 12 windows are refuted** (the last three use the unresolved rows, rms 1.5e-5 to 3.4e-4). **The μ windows** (9
  tried) give e_s 0.00266 to 0.00307 in 8, refuted by the branch's existence at eps 0.002559, and 0.00219 in one (no new
  μ to test).
- The control of the criterion (the law fitted to the nine new rows is not refuted by them) passes; `--mutate=win` and
  `shift` exit 1. That fit is not quoted as a result, and Δ(3) is not estimated.

**The sentence the note may keep.** "Δ rises to 2.3175 at eps 0.002559 (D − 3 = 6.55 × 10⁻⁶) with dΔ/deps growing in
size from −140 at eps 0.00302 to −536 at 0.00257 and no turning point reached; square-root fits of the resolved rows
(e_s 0.0027 to 0.0032) are refuted by it, so the behavior of Δ as eps → 0 is not decided."

**Not done.** The .rts states of the walk are not in the repository, so the identity of section 2 and H₁ were not tested
on fields (it needs the constraint, which the states meet only to its residual). No layered limit or D = 3 root was
solved.
