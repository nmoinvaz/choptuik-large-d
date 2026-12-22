# Review of P5 step 1: the S₁ zero across ω (`entire_cert_omega.py`, [P5_cert.md](P5_cert.md))

Independent review for issue #353, of branch `wip/i353-homega` at ebad9121. Written 2026-11-28 by Claude (Anthropic),
an independent reviewer subagent of t5, under Nathan Moinvaziri's direction. The reviewer had not seen the first agent's
reasoning, only its code, note, logs and issue comments. Python 3.14.7, python-flint 0.9.0, FLINT 3.6.0, mpmath 1.3.0.

```
cd solver/proof && python3 entire_cert_omega_check.py real      # exit 0; --mutate=box|tail|homega|coef|stated|round
cd solver/proof && python3 entire_cert_omega_check.py planted   # exit 0, about 20 s; --mutate=box|tail|homega|coef|hermite
cd solver/proof && python3 entire_cert_omega_probe.py           # exit 0
```

Logs: `solver/proof/logs/entire_cert_omega_check_{real,planted}.log` (each stage and every control, with its exit code)
and `solver/proof/logs/entire_cert_omega_probe.log`.

## Verdict

**The claim holds with corrections.** Nothing found changes the box, the enclosure or the margins. A second
implementation that shares no code with the first certifies the same box at h = 10⁻⁴ and 10⁻⁵ (section 3). The
corrections are to what the note states:
- one hypothesis the result uses is not named (finding 1);
- the held-out test of (H_T) is weaker than the note implies (finding 2);
- several smaller points of rigor and wording (findings 3–9).

The status word stays *conditional*. With finding 1 applied, the hypotheses are (H₀), (H_σ), (H_T) at the three nodes
and (H_ω).

## 1. Reruns

| run | result |
|---|---|
| `entire_cert_omega.py real`, `planted` | exit 0 each. The real log's 44 lines equal the committed log's, and both JSON files are unchanged. |
| the 16 mutation runs (8 per stage) | exit 0 each, and each named check fires |
| `entire_cert_rig.py planted` and its 4 mutations | exit 0 each, with "PASS (expected ...)" |

## 2. Findings

Severity: **blocking** (the claim is wrong as stated), **should fix**, **minor**.

1. **Should fix. An unnamed hypothesis (H₀): the series is S₁.** P5_cert.md:26, :50, :72.
   - The code builds G only from Σ σ_k xᵏ (`Model`, entire_cert_omega.py:409–442). The theorem is about S₁.
   - The step from one to the other needs a hypothesis (H₀). At each node, S₁(·, ωᵢ)/S₁⁽¹⁾(ωᵢ) is analytic on a
     connected set that contains 0 and the disc |x − x_c| ≤ 0.05. Its Taylor coefficients at 0 are the σ_m that (H_σ)
     is about. On the polydisc of (H_ω), G is the continuation in ω of e^{−κ̄x}S₁/S₁⁽¹⁾.
   - With (H_T), the series then equals G(·, tᵢ) on the box.
   - P5_scope.md §1's (H_T) contains "S₁(·, ω) is entire of exponential type". P5_cert.md:72 keeps only the coefficient
     bound.
   - S₁⁽¹⁾ = −i/(Γ(a)Γ(b)) (line 50) is an assumed fact of the amplitude construction and should cite its derivation.
     Its non-vanishing holds for any such form, since Re a = ½ and Re b = 1 at real ω and 1/Γ vanishes only at
     a = 0, −1, −2, ….

2. **Should fix. T1 and T1b do not test (H_T) at the accuracy that (H_σ) claims.** entire_cert_omega.py:319–330;
   P5_cert.md:116, :181.
   - `ht_test` uses the midpoints only. g_k comes from heavy cancellation, since |g₂₃| ≈ 2.6×10⁻²⁹ against |σ₂₃| =
     6.0×10⁻²¹. So the (H_σ) radii of σ₁₆–σ₁₉, about 10⁻¹² relative, dominate its uncertainty.
   - The probe (Q4) sums the rule's radii, with 10 × (fit step + J spread) for σ₂₃ and σ₂₄. At ω∞ the uncertainty of g_k
     is then ±0.034, ±0.21, ±1.2 and ±6.6 of the (H_T) bound at k = 21, 22, 23 and 24.
   - T1's 0.044–0.089 therefore leaves room, under the hypotheses, for |g₂₃| up to about 1.2 and |g₂₄| up to about 6.7
     times the bound. T1 cannot falsify (H_T) below those levels.
   - What T1 does show: the two J agree to 0.010 of the bound at k = 23 and 0.003 at k = 24 (T1's own numbers). This is
     evidence at the J-spread level.
   - The `holdT` control moves g₂₃ by 10.2 times the bound, so it is a coarse control.
   - Fix: print (|g_k| + δg_k)/bound beside the midpoint ratio. State T1 in P5_cert.md §3 and §5.1, and in the proposed
     PROOF_QUEUE text of §6, as evidence at the J-spread level.

3. **Minor. No check verifies that the enclosures contain the true values.** entire_cert_omega.py:545–553, 647–659.
   - P1 and P4 check only that the planted zero lies in K(X). A bound that is too small by less than the margin would
     pass every check.
   - The probes ran that test on the first code, and it passes:
     - Q1: `hermite()` against the exact remainder of e^{x−x_c}/(15 − t) gives |true|/bound of 0.0799 for E and dE/dt,
       and 0.00382 for dE/dx. The control (bounds / 30) fires.
     - Q2: `Model` with the P4 constants contains the exact G, dG/dA and dG/dw at 27 values. The control (σ₁₁ × (1 +
       10⁻⁹)) fires.
   - Recommend moving Q1 and Q2 into the planted stage.

4. **Minor. The (H_σ) text omits one case of the rule.** P5_cert.md:69.
   - For m = 22 at w = 0.99 and 1.01 there is no J 1500 file. The J spread is the relative spread at ω∞ times |s₂₂|.
   - The docstring says so (entire_cert_omega.py:14–15), but the note does not.

5. **Minor. (H_σ) has no precision term, and the J spread is noisy at some orders.** P5_cert.md:66–71, §5.3.
   - At ω∞ and J 1250, going from 960 to 1280 bits moves σ₁₆ by 0.050 and σ₁₉ by **1.53** of the rule's radius (probe
     Q3). That change is 7.70×10⁻¹² of |σ₁₉|. The 960-bit file's own stored fit error is 7.35×10⁻¹² relative, so it does
     not quite cover the change.
   - Nothing compares 1280 bits with a higher precision, so (H_σ)'s margin against precision is not measured.
   - At wf 0.99, k = 15 and at wf 1.00, k = 16, the J 1250 → 1500 change exceeds the J 1000 → 1250 change. There the
     two-point spread measures fit noise, not a trend in J.
   - Over k = 5–19 the J spread is at most 0.050 of the radius, so the fit step sets the radii.
   - C1 tolerates the radii × 128, so this does not threaten C1. It belongs in §5.3 of the note.

6. **Minor. RHO_X is a binary double.** entire_cert_omega.py:94, :391.
   - `arb(RHO_X)` is 0.05 + 2.8×10⁻¹⁸, so the Cauchy circle of dE/dx can reach 2.8×10⁻¹⁸ outside the polydisc of the
     stated (H_ω).
   - Use `arb("0.05")`, or state (H_ω) on the double. This is harmless numerically.
   - The double h = 10⁻⁴ is also slightly larger than the decimal, but that errs in the safe direction: uniqueness holds
     on a superset of the stated box.

7. **Minor. The tail cache can return a bound computed for a smaller radius.** entire_cert_omega.py:338.
   - `tail()` keys its cache on `R.str(30)`. Two radii that agree to 30 digits share an entry. If the smaller one is
     cached first, the bound for the larger one is too small, by less than about 10⁻²⁹ relative.
   - In these runs the radii either coincide or differ at 10⁻⁴, so no result is affected. Key on the exact value
     instead.

8. **Minor. "Simple" is not defined.** P5_cert.md:33, :50.
   - It should say: the real 2×2 Jacobian of (Re S₁, Im S₁) in (A, ω) is nonsingular at the zero. This follows because
     K(X) ⊂ int X makes every matrix in J(X) nonsingular (Krawczyk 1969; Neumaier, as checked in notes/REF_CHECK.md).
   - It also follows that the zero of G is a simple zero of S₁. At a zero, the Jacobians of G and S₁ differ by
     multiplication by the nonzero complex number e^{κ̄x}S₁⁽¹⁾.

9. **Minor. The pre-registration statement needs one more clause.** P5_cert.md:63–64.
   - The rules were committed in 78d01761, 79 s before the real stage (eff727bb). The progress comment of 16:22 UTC
     says the K = 19 and K = 22 node data had been explored in scratch before that.
   - So the constants (MU_σ = 10, MU_T = 2, MU_W = 4, RHO_T = 10, h = 10⁻⁴) were chosen with the data in view. The note
     should say so.
   - The post-hoc sensitivity shows that no constant sits at an edge: ρ_t ≥ 6 passes, and so do C × 32 and the radii
     × 128.

10. **No change needed. Exit codes.** entire_cert_omega.py:64, :749, :754–756; P5_cert.md:13–15.
    - The unmutated run exits 1 when any check fails.
    - A mutation run exits 0 when its named check fires. This is stated in the docstring and the note, and it is
      entire_cert_rig.py's convention (exit 0 when `ok == want`, lines 130–134).
    - In a control run, "the check fails" means the control did not fire. So the convention meets AGENTS.md.
    - Optionally, print "FIRED" instead of "FAIL" for the targeted check, to avoid confusion.

## 3. The eight questions

1. **Hypotheses.**
   - Needed: (H₀) (finding 1), and (H_σ) at the three nodes for m ≤ 22.
   - (H_T) at the three nodes for every k > 22, with κ̄ 1.05123 + 0.320662i, C 46.8, r 0.89 and b 4.79.
   - (H_ω): G is analytic on a neighbourhood of {|x − x_c| ≤ 0.05} × {|t| ≤ 10} with |G| ≤ 0.107.
   - Assumed facts:
     - Hermite's remainder formula (Trefethen, ch. 11);
     - Cauchy's estimate;
     - Krawczyk's theorem;
     - S₁⁽¹⁾ ≠ 0.
   - The ω-coordinate is exact: amp_flint.py:47 forms ω = mpf(wf)·2π/mpf("1.64389375") from the binary wf, so
     tᵢ = (wfᵢ − 1)·100 are the true nodes.

2. **Krawczyk.**
   - The operator is correct:
     - Y is an exact float inverse of mid J(X), and any Y is allowed.
     - J(X) encloses (2A G_x, 100 G_t) over X, with Hermite's ∂E and Cauchy's ∂_xE.
     - The test `|K − y| < h` is certain-less in arb, which means K(X) ⊂ int X.
     - The centre y is a ball of radius about 10⁻⁹⁰, and the argument holds for every point of it.
   - For a real C¹ map on a box, K(X) ⊂ int X gives existence (Brouwer) and uniqueness. Uniqueness uses the mean-value
     form over the convex interval matrix J(X).

3. **(H_σ).**
   - The rule is applied as written (finding 4 aside). The second code recomputes the radii from fit_info and the
     strings and matches the first code's to 2.0×10⁻¹⁶ relative (R1).
   - Its scale is examined in finding 5.

4. **(H_T).**
   - The tail Σ_{k>22} C(rR)ᵏ/Γ(k + b) and its x-derivative are the sums needed. They converge for every rR, so r < 1
     is not needed.
   - The geometric remainder past N = 322 uses the correct ratio rR/(N + b), times (N + 1)/N for the derivative. The
     same correction to entire_cert_rig.py:45 is right.
   - The calibration is a hypothesis, stated as one. The rule's r, b and C are recomputed by the second code (R2, R3).
     The Prony points are not.
   - The held-out test is weak (finding 2).

5. **(H_ω).**
   - The bounds are correct:
     - |E| ≤ Mρ|ω(t)|/(min|ω(z)| (ρ − |t|));
     - |∂_tE| ≤ Mρ/min|ω| · (|ω′(t)|/(ρ − |t|) + |ω(t)|/(ρ − |t|)²);
     - |∂_xE| ≤ |E|/(ρ_x − |x − x_c|).
   - The minimum of |ω(z)| on |z| = ρ is bounded below by Π(ρ − |tᵢ|).
   - M is a valid bound under the hypothesis, since it is the hypothesis. By the maximum principle, a bound on the torus
     is a bound on the polydisc.
   - The radius 0.62 and M are evidence only, as the note says.
   - Q1 confirms all three bounds on an exact case.

6. **Ball arithmetic.**
   - No power of a ball that contains 0 appears. The powers are of q₀, r, −κ̄, x and ρ − |t|.
   - Floats enter only where any value is allowed: the rules' constants, Y and the centre.
   - Findings 6 and 7 are the only gaps found, both below 10⁻¹⁷.

7. **Controls.**
   - All 16 controls and both planted stages behave as stated.
   - The exit codes follow the documented convention (finding 10).
   - The controls cannot detect a bound that is too small (finding 3).

8. **Second implementation.** Done; see section 4.

## 4. The second implementation (`entire_cert_omega_check.py`)

mpmath intervals (`mpmath.iv`, 320 bits), with complex numbers as rectangles. It imports nothing from `solver/proof`
or `solver/inner_amp`, and no python-flint (the script asserts this).

**What it shares with the first code:**
- the input files;
- the stated constants κ̄, C, r, b, M, ρ_x, ρ_t, the centre and h;
- the mathematics: Hermite, Cauchy and Krawczyk;
- the (H_σ) rule, rewritten from the docstring.

R1 reads the first code's JSON only to compare radii. The reviewer read the first code before writing this one.

**What it does differently:**
- The tail is its first term over 1 − rR/(23 + b), with Γ bounded below by DLMF 5.6.1, Γ(y) > √(2π) y^{y−½} e^{−y}
  for y > 0. No Γ is evaluated.
- x enters as u = (A − A_c)(A + A_c).
- Each node polynomial and each δ weight x^m E_{22−m}(κ̄x) is re-expanded at x_c before it is evaluated.

| quantity | first code | second code |
|---|---|---|
| C1 at h = 10⁻⁴, margins (A, w) | 6.82×10⁻⁵, 8.08×10⁻⁵ | 6.83×10⁻⁵, 8.08×10⁻⁵ |
| K(X), A | [2.71917357062, 2.71923708004] | [2.71917359800, 2.71923705266] |
| K(X), w | [0.99998079451, 1.00001919054] | [0.99998081067, 1.00001917438] |
| h = 10⁻⁵, A | [2.719201396188, 2.719209254465] | [2.71920138873, 2.71920926192] |
| h = 10⁻⁵, w | [0.999997601690, 1.000002383362] | [0.99999759715, 1.00000238791] |
| tail at x_c | 7.44×10⁻⁸ | 7.48×10⁻⁸ |
| \|G(y)\| | 1.48×10⁻⁷ | 1.49×10⁻⁷ |

The second code's h = 10⁻⁵ enclosure is slightly wider, from its cruder tail. Both enclosures are rounded outward.

The rules recomputed in floats (not rigorous) give the stated constants:
- R1: the radii;
- R2: r 0.89 and b 4.79 from its own least-squares ratio fits;
- R3: C 46.8;
- R4: the Newton centre (2.7192053253267, 0.999999992526002);
- R5: M = 4 × 0.026513 = 0.107.

Controls, each of which fires:
- real stage: `box`, `tail`, `homega` and `coef` make C1 fail. `stated` moves each stated constant by one unit in its
  last digit and the radii by 1%, and makes R1–R5 fail.
- planted stage: the same four, plus `hermite`, which makes D1 fail.

The planted stage runs the first code's planted function with κ̄ = 1.01 + 0.625i and exact constants (C 79.7141,
r 0.516838, b 1). Its M = 16.73 is a rigorous arc bound computed here.
- D1: the Hermite bounds dominate the exact remainder, at ratios up to 0.0799.
- D2 and D3: the node and box enclosures contain the exact values.
- C1 passes, and P1 puts the planted zero inside K(X).

### 4.1 The strings' rounding (#687)

The (H_σ) radii of both codes include the rounding of the node files' 20-digit strings. Each code derives its own
bound, and the second code's derivation was written before its author read the first code's.

**How a part is written.** `amp_flint_par.py` writes `sigma_str` from `[to_mp(z) for z in sig]` by mpmath's
`nstr(·, 20)`.
- `to_mp` (`amp_flint.py`, at 60 digits) rounds the ball's midpoint to 203 bits, to nearest, so the value T it writes
  is within 2⁻²⁰³|T| of the midpoint x.
- `nstr` calls `to_str(T, 20)`, which takes 23 digits from `to_digits_exp`. That floors |T| twice, in `to_fixed` and
  `bin_to_radix`, at 86 bits, so the decimal V it rounds satisfies V ≤ |T| < V + 10⁻ᵈ + 2⁻ᶠ, with f = 86 − exp − bc.
- `to_str` rounds up when the 21st digit is 5 to 9 and truncates otherwise. A carry only raises the exponent. Fixed
  notation is used for exponents −5 to 19, `d.ddde±N` otherwise, and trailing zeros are dropped (`1.0` is kept).

**The bound** (*proved* by hand): with E the string's exponent and u = 10^(E−19), each part is within
(½ + 2⁻¹⁸) u of the midpoint, and `0.0` is exact. Truncation can exceed u/2 by up to 2⁻ᶠ < 2.6×10⁻⁶ u when T lies
just above a half point, so half a unit alone is not a bound. It holds for exponents below 3500 bits in size, and the
data's are below 400 decimals. mpmath 1.1.0–1.3.0 have the same `to_str`, `to_digits_exp` and `to_fixed`; 1.4's
rounding stays within the bound.

**The two codes.**
- First code: `half_units`, (½ + 10⁻³) u per part, the parts summed; T0 on 73 planted values, two of them just above
  half points (mutations `nohalf`, `half`).
- Second code: `round_bound` / `round_rad`, (½ + 2⁻¹⁸) u per part, combined in quadrature; W1 runs the writer's path
  on 4234 midpoints, ties, carries and values above half points among them, and compares in exact fractions (largest
  |x − s| 0.5000018 u; mutation `round`, exactly ½ u, fails it).
- Their δ from the rounding differs by the factor 0.78–0.81, from the constant and the quadrature alone. Both read the
  exponent with `Decimal.adjusted()` and make their test strings with the installed mpmath, so neither can detect a
  writer that behaved differently from mpmath 1.3.0's source.

## 5. Proposed text (not applied)

For P5_cert.md §2, before (H_σ):

> - **(H₀), the series is S₁.** At each node, S₁(·, ωᵢ)/S₁⁽¹⁾(ωᵢ) is analytic on a connected set containing 0 and
>   |x − x_c| ≤ 0.05, with Taylor coefficients σ_m(ωᵢ) at 0. On the polydisc of (H_ω), G is the continuation in ω of
>   e^{−κ̄x}S₁/S₁⁽¹⁾.

For P5_cert.md §3, row T1, the result column:

> 0.044–0.089 of the bound from the midpoints; under the (H_σ) radii, g₂₃ and g₂₄ are uncertain by 1.2 and 6.6 times
> the bound, so T1 is evidence at the J-spread level (J 1250 and J 1500 agree to 0.010 and 0.003 of the bound)

Independent review: this note. The reviewer recommends that the coordinator merge `wip/i353-homega` after findings 1
and 2 are applied to the note.

A log cited here as `logs/<name>.log` that is not in `solver/proof/logs/` is in the raw-data repository
(choptuik-large-d-raw) as `I1318-moved/solver/proof/logs/<name>.log`.
