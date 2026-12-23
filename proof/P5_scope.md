# P5 scoping note: the type bound, and a conditional Theorem A(∞)

Queue item P5 of [notes/PROOF_QUEUE.md](../notes/PROOF_QUEUE.md): turn the amplitude series of the harmonic-1
multiplier into a certified zero, with the exponential type of S₁ as the named hypothesis. This note fixes the
statement, the tools, what is computable now and the cost, before any long computation. Written 2026-10-28 by Claude
(Anthropic) under Nathan Moinvaziri's direction; not reviewed. Everything numerical here is *numerical evidence*
from `solver/proof/entire_cert.py` on the seventeen-order scans (`solver/inner_amp/scan35J1000`, σ₀…σ₁₇ at
ω/ω∞ = 0.99, 1.00, 1.01); nothing in it is a bound. [D_entire.md](D_entire.md) is the background (written at twelve
orders; its sections 4, 5 and 7 are the starting point).

## 1. The statement needed

S₁/S₁⁽¹⁾ = Σ σ_k(ω) xᵏ, x = A², is the harmonic-1 multiplier of the tuned family (every S_ν, |ν| ≥ 3, tuned to zero
order by order in the amplitude). Theorem A(∞) is Theorem A of [PROOF.md](../PROOF.md) for that family, the harmonic
tail included, and in this route it is conditional on three named hypotheses:

- **(H_σ) The computed coefficients.** σ_k(ω) for k ≤ K at the scanned ω, each within a stated error. Rigorous today
  for σ₁ only (D_entire.md §6, `exact_sigma.py`); for σ₂…σ_K the fit errors (10⁻¹² relative at k = 17) are the
  hypothesis until the order-by-order enclosures exist.
- **(H_T) The type bound.** S₁(·, ω) is entire of exponential type, and for every k > K and every ω in the box the
  coefficients of G = e^{−κ̄x} S₁ obey |g_k(ω)| ≤ C_G rᵏ/Γ(k + b) with explicit C_G, r, b. By Pólya's theorem this
  is a statement about the Borel transform B(t) = Σ k! σ_k t^{−k−1}: its singularities lie in a stated convex set
  (the hull of the arc of D_entire.md §7.1), with a bound on B on a contour around it; r is the distance from κ̄ to the
  farthest point of that set and b the endpoint exponent of the density. The hypothesis is *explicit*, so that each new
  order tests it (section 2).
- **(H_ω) Uniformity in ω.** σ_k(ω) analytic in a stated strip around [ω₋, ω₊] with a stated bound, so that the
  scanned nodes control the whole box (interpolation with a remainder), or enclosures of ∂σ_k/∂ω.

**Conclusion.** In an explicit box B = [A₋, A₊] × [ω₋, ω₊], S₁(A, ω) has exactly one zero and it is simple. The proof is
a Rouché test in x at fixed ω (|G − G_K| < min |G_K| on a circle around x₀) or a Krawczyk test for (Re G, Im G) in
(A, ω/ω∞), in ball arithmetic, with the tail of (H_T) and the errors of (H_σ) and (H_ω) as the enclosure error. The
status word is *conditional*, with (H_σ), (H_T), (H_ω) named; dropping (H_σ) is the rigorous-coefficient project of
D_entire.md §4 item 1, dropping (H_T) is the new mathematics.

What it serves. Layer A with no truncation in harmonics: the zero whose existence Theorem B assumes, at the
untruncated profile. The truncated route (Theorem A(M), M = 1, 3 certified, M = 5 is P3) needs gap (b), uniformity in
M (P6); this route trades that for the type bound, in which the harmonic tail becomes a tail in the amplitude.

## 2. What the seventeen-order data say

`cd solver/proof && python3 entire_cert.py 17 --scan ../inner_amp/scan35J1000` (seconds; the default,
`entire_cert.py 12`, reproduces D_entire.md's twelve-order numbers unchanged).

| quantity (ω = ω∞) | K = 12 (D_entire.md) | K = 17 |
|---|---|---|
| ratio-law fit κ⋆ (far end of the arc), type ∣κ⋆∣, β | 1.279 + 1.081i, 1.675, 4.16 − 1.60i | 1.317 + 1.085i, 1.706, 4.38 − 1.79i |
| constant C = max_k ∣σ_k∣ Γ(k + Re β)/∣κ⋆∣ᵏ, k = 4…K | 27.3 (falling to 25.0 at k = 12) | 39.7 (falling to 35.6 at k = 17) |
| Rouché minimum of ∣G_K∣ on ∣x − x₀∣ = 10⁻³ | 5.7×10⁻⁵ | 3.7×10⁻⁵ |
| enclosure error of G allowed by a box of radius 10⁻⁴ (Krawczyk) | 2.6×10⁻⁵ | 1.7×10⁻⁵ |
| tail beyond K at x₀, S₁ form | 400 | 35 |
| tail beyond K at x₀, G form with rᵏ/k! | 3.5×10⁻³ | 6.1×10⁻⁵ |
| tail beyond K at x₀, G form with rᵏ/Γ(k + Re β) | 1.8×10⁻⁴ | 2.3×10⁻⁶ |

Three findings.

1. **The ratio law is not a constant-increment law.** The increments of σ_k/σ_{k+1} drift, 0.469 − 0.386i at k = 9
   to 0.437 − 0.337i at k = 16, so the fitted far end κ⋆ moves with the window (type 1.675 at twelve orders, 1.706 at
   seventeen) and the constant C with it. A per-coefficient bound fixed at one order therefore has a margin that
   shrinks: the bound calibrated on k ≤ 12 (C = 27.3, a = 1.6746, b = 4.16) holds at k = 13…17 with
   |σ_k|/bound = 0.912, 0.910, 0.911, 0.915, 0.923, and the one calibrated on k ≤ 14 at k = 15…17 with 0.904,
   0.907, 0.914. The hypothesis must carry an explicit margin (a factor in C, or r above the fitted far end), and it
   is falsifiable at every new order.
2. **Only the G form is usable, and only with the endpoint exponent.** The plain tail is 35 at seventeen orders (the
   terms at x₀ peak near 240 and cancel). With κ̄ chosen as in D_entire.md §2 and r = max |t − κ̄| over the arc,
   the rᵏ/k! tail is 6.1×10⁻⁵ (a box of radius 10⁻³, not 10⁻⁴); with rᵏ/Γ(k + Re β), which is what the density's
   vanishing at the far end gives, it is 2.3×10⁻⁶, sixteen times inside the Rouché margin at radius 10⁻³ in x and
   seven times inside the Krawczyk need at radius 10⁻⁴ in (A, ω/ω∞). The calibrated C_G′ = 11.4 is set by the last
   coefficient (κ̄ zeroes g_{K−1}, so g_K carries what is left); the earlier ones give 3–5.
3. **The σ₁₈, σ₁₉ and σ₂₀ tests passed; σ₂₁ is next.** The K = 17 calibration predicts |σ₁₈| ≤ 3.63×10⁻¹⁵ and |σ₁₉| ≤
   2.77×10⁻¹⁶. The committed σ₁₈ scans (`solver/inner_amp/scan37J1000`, T87, 2026-10-28) give |σ₁₈| = 3.28×10⁻¹⁵ at
   ω∞, 0.90 of the bound, the same margin as the orders before (3.35×10⁻¹⁵ and 3.20×10⁻¹⁵ at the nodes, 0.92 and 0.88
   of the ω∞ bound). Under the bound calibrated on k ≤ 12 the ratio |σ_k|/bound is 0.912, 0.910, 0.911, 0.915, 0.923,
   0.934 for k = 13…18 (`solver/proof/logs/entire_cert_K18.log`), still inside but rising by about 0.01 per order
   over the last three, which is the quantity to watch: a hypothesis with a fixed C must hold for every k, and the
   margin it needs is set by where that ratio levels off. Recalibrated at K = 18 (a = 1.7167, b = 4.46, C = 45.6)
   the bound predicts |σ₁₉| ≤ 2.79×10⁻¹⁶ (2.77×10⁻¹⁶ from K = 17). **σ₁₉ at ω∞ passed it** (T88's pilot (a),
   `solver/inner_amp/scan39J1000/sigF_w1.0000_K39_J1000_p960.json`, 2026-10-28 16:42 UTC): |σ₁₉| = 2.52×10⁻¹⁶,
   0.90 of the bound, the third order running at that margin, with |σ₁₈|/|σ₁₉| = 13.0 and the argument advancing
   by 0.76 (0.77 at the order before). Its fit error is 1.1×10⁻¹¹ of |σ₁₉| (2.0×10⁻¹² at σ₁₈), still three orders
   below what (H_σ) needs; the J 1250 pilot differs from it by 1.3×10⁻¹¹ of |σ₁₉|, 1.21 times that fit error, the
   first order where the cross-check exceeds the fit's own estimate (the J truncation and the precision each move
   σ₁₉ by two thirds of that fit error, PLANTED_SELECTION.md §11.0's amendment of 2026-10-29; the bound test is
   unaffected). With all three nodes in (`solver/proof/logs/entire_cert_K19.log`,
   2026-10-28 23:40 UTC; the per-node lines are new in `entire_cert.py`, and the K = 18 log gained the same four
   lines and nothing else): **σ₁₉ at wf 0.99 and 1.01 is 0.906 and 0.896 of the K = 18 bound calibrated on each
   node's own series** (0.901 at ω∞), the same 0.90 at all three. The k ≤ 12 calibration's ratio at k = 19 is
   0.965, 0.950, 0.935 at wf 0.99, 1.00, 1.01 (0.947, 0.934, 0.921 at k = 18), rising 0.014–0.018 per order, so a
   constant fixed at k ≤ 12 reaches 1 at the 0.99 node in about two orders: (H_T)'s constant has to be calibrated
   on the latest orders, where the margin holds at 0.90. Recalibrated at K = 19 (a = 1.7276, b = 4.54, C = 52.9)
   the bound predicts |σ₂₀| ≤ 2.06×10⁻¹⁷ (2.05×10⁻¹⁷ from K = 18). **σ₂₀ passed it** (T89, K 41, J 1250, 1280 bits,
   `solver/inner_amp/scan41J1250`; the ω∞ run landed 2026-10-30 03:03 UTC and the nodes 2026-10-31 03:58 UTC;
   `solver/proof/logs/entire_cert_K20.log`): |σ₂₀| = 1.86×10⁻¹⁷ at ω∞, 0.901 of the K = 19 bound, and at wf 0.99 and
   1.01 it is 0.905 and 0.896 of each node's own K = 19 bound, the fourth order running at 0.90. The k ≤ 12
   calibration's ratio at k = 20 is 0.988, 0.971, 0.953 at wf 0.99, 1.00, 1.01, up 0.018–0.023 from k = 19, so it
   reaches 1 at the 0.99 node at the next order, as predicted; the bound calibrated on the latest orders keeps its
   0.90. Recalibrated at K = 20 (a = 1.7386, b = 4.63, C = 62.0) the bound predicts |σ₂₁| ≤ 1.47×10⁻¹⁸. σ₂₀'s fit
   error at ω∞ is 7.2×10⁻¹³ of |σ₂₀| and the J 1500 pilot differs from it by 0.011 of that (PLANTED_SELECTION.md
   §12.0). **σ₂₁ at ω∞ passed it** (T94 pilot (a), K 43, J 1250, 1280 bits, `solver/inner_amp/scan43J1250`, landed
   2026-11-02 02:18 UTC): |σ₂₁| = 1.32×10⁻¹⁸, 0.899 of the K = 20 bound, the fifth order at 0.90; its fit error at ω∞
   is 1.02×10⁻¹² of |σ₂₁| (PLANTED_SELECTION.md §13.0). The nodes landed 2026-11-02 03:41 UTC (win2's T94-win2;
   `solver/proof/logs/entire_cert_K21.log`): at wf 0.99 and 1.01 σ₂₁ is 0.901 and 0.896 of each node's own K = 20 bound.
   The k ≤ 12 calibration's ratio at k = 21 is 1.016, 0.996, 0.975 at wf 0.99, 1.00, 1.01: the constant fixed at k ≤ 12
   is exceeded at the 0.99 node, as predicted two orders earlier; the bound calibrated on the latest orders keeps its
   0.90. Recalibrated at K = 21 (a = 1.7497, b = 4.72, C = 73.1) the bound predicts |σ₂₂| ≤ 1.01×10⁻¹⁹.
   **σ₂₂ passed it** (T99's stage 1 on win2, K 45, J 1250, 1280 bits, `solver/inner_amp/scan45J1250`, landed
   2026-11-03 13:00 UTC; `solver/proof/logs/entire_cert_K22.log`): |σ₂₂| = 9.08×10⁻²⁰ at ω∞, 0.896 of the K = 21 bound,
   the sixth order at 0.90, and 0.898 and 0.894 of each node's own K = 21 bound at wf 0.99 and 1.01; its fit error at
   ω∞ is 1.43×10⁻¹² of |σ₂₂| (PLANTED_SELECTION.md §14.0). The k ≤ 12 calibration's ratio at k = 22 is
   1.050, 1.027, 1.003 at wf 0.99, 1.00, 1.01: the constant fixed at k ≤ 12 is now exceeded at all three nodes, by
   0.3–5%, while the bound calibrated on the latest orders keeps its 0.90.
   Recalibrated at K = 22 (a = 1.7609, b = 4.81, C = 86.8) the bound predicts |σ₂₃| ≤ 6.74×10⁻²¹.

So, numerically: at K = 17, a conditional certificate at radius about 10⁻⁴ in ω/ω∞ is within reach of (H_T) in its
sharpened form, and the coefficient errors of (H_σ) (fit errors ~10⁻¹² of each σ_k, 10⁻²⁵ absolute at k = 17) are
far below the budget. (H_ω) is the open part: three nodes 0.01 apart do not control a box to 10⁻⁵ in G by
interpolation alone (section 4, item 2).

**The certificate at fixed ω, done** (2026-10-28, `solver/proof/entire_cert_rig.py`; logs
`solver/proof/logs/entire_cert_rig_planted.log`, `entire_cert_rig_K17.log`, `entire_cert_rig_K18.log`). Ball
arithmetic throughout: the σ_k as
acb balls with their fit errors as radii, the g_k from them, Rouché on |x − x₀| = ρ against the exact midpoint
polynomial P (whose roots `acb_poly.roots()` isolates), with |G − P| ≤ δ + tail, δ the coefficient radii summed with
Rᵏ and the tail (H_T)'s sum bounded in arb. A planted function e^{κ₁x} + c e^{κ₂x} of known type with its zero placed
at x = 7.4 is certified, and the four mutations (disc moved to no zero, ρ = 7 with three zeros, the tail constant
×10⁵, the last coefficient unknown) each fail. On `scan35J1000` with K = 17, κ̄ from `entire_cert.best_kbar`,
C_G′ = 11.4 × 2 (margin), r = 0.749, b = 4.38:

```
cd solver/proof && python3 entire_cert_rig.py real ../inner_amp/scan35J1000 17 11.4 0.749 4.38 --rho=1e-3
```

certifies exactly one zero of S₁(·, ω) in |x − x₀(ω)| < 10⁻³ at each of ω/ω∞ = 0.99, 1.00, 1.01, with
(δ + tail)/min |P| = 0.125, 0.130, 0.137 (δ ≈ 3×10⁻⁸, tail ≈ 4–5×10⁻⁶). *Conditional* on (H_σ) and (H_T); it says
nothing across ω, so the real zero (A*, ω*) is not certified by it. That is the (H_ω) step.

Rerun at K = 18 on the σ₁₈ scans (2026-10-28, `logs/entire_cert_K18.log` for the constants, κ̄ = 1.033 + 0.372i,
r = 0.774, C_G′ = 12.0 × 2, b = 4.46; `logs/entire_cert_rig_K18.log`):

```
cd solver/proof && python3 entire_cert_rig.py real ../inner_amp/scan37J1000 18 12.0 0.774 4.46 --rho=1e-3
```

certifies one zero in the same discs at each node with (δ + tail)/min |P| = 0.105, 0.107, 0.112 (δ ≈ 7–9×10⁻⁸, tail
≈ 1.5–1.9×10⁻⁶ against a minimum of 1.5–1.7×10⁻⁵). One order more lowers the tail by 2.7 and the circle minimum by
1.8, so the margin improves slowly with K; the (H_ω) step, not K, is what the certificate now waits on.

**The step across ω, done** (2026-11-28, #353, `solver/proof/entire_cert_omega.py`, [P5_cert.md](P5_cert.md)). At
K = 22, a Krawczyk test in (A, ω/ω∞) certifies exactly one zero of S₁, simple, in the box of half-width 10⁻⁴ around
A 2.719205325, ω/ω∞ 0.99999999. It is *conditional* on three hypotheses:
- (H_σ);
- (H_T) at the three nodes, with r 0.890 and b 4.79;
- (H_ω), stated on G itself: G is analytic on |ω/ω∞ − 1| ≤ 0.1 with |G| ≤ 0.107.

Held-out orders and nodes test the hypotheses. P5_cert.md has the numbers, the checks and what remains open.

## 3. The closest published tools

- **Entire functions of exponential type.** Pólya's theorem (Borel transform, conjugate indicator diagram) and the
  Paley–Wiener–Pólya coefficient bounds: Boas, *Entire Functions* (Academic Press, 1954) *(unverified)*; Levin,
  *Lectures on Entire Functions* (AMS, 1996) *(unverified)*. This is the standard form of (H_T).
- **The endpoint exponent.** Darboux's method and Watson's lemma for the late orders of a Laplace integral with an
  algebraic endpoint (Dingle 1973, verified in notes/REF_CHECK.md; already used for Proposition 4). Gives the
  Γ(k + β) in (H_T).
- **The certificate.** Rouché with interval evaluation on a circle; the Krawczyk operator (Krawczyk 1969 and
  Neumaier, checked for the mathematics paper, REF_CHECK.md's 2026-10-21 addendum; the code is
  `solver/proof/krawczyk.py`), in python-flint's acb balls.
- **Rigorous Stokes constants, order by order.** Baldomá, Capiński, Guardia and Seara (J. Nonlinear Sci. 33, 2023,
  verified) for the pattern: a validated lateral integration of a linear problem with an irregular singular point,
  which each σ_k is (D_entire.md §4 item 1); Costin (Duke 1998, verified) for the transseries setting.
- **The origin of the type.** No published result applies directly; D_entire.md §7.3 test 2 (the k-fold Borel
  convolution of the order-1 and order-2 transforms over a simplex, bounded kernel → Mᵏ/(k − 1)!) is the candidate
  mechanism. Nothing in notes/LIT_REVIEW.md covers an exponential-type bound for a tuned amplitude expansion of
  Stokes constants; a literature pass on "Borel transform of a Stokes multiplier as a function of a parameter" is part
  of item 4 below.

## 4. What is computable now, with the cost

1. **The conditional certificate at K = 17 (then 18).** A ball-arithmetic version of `entire_cert.py` sections 3–6:
   σ_k as acb balls with their fit errors, the G coefficients and the tail of (H_T) as balls, the Rouché test on a
   circle in x at each node, the Krawczyk test in (A, ω/ω∞) with (H_ω) as an explicit interpolation remainder, a
   mutation for each check (a scaled σ_k, a tail constant halved, a node dropped) and a planted run on a function of
   known type first (an explicit Laplace integral over an arc, whose coefficients the same code must certify). Output:
   the explicit box and the explicit constants (C_G, r, b, margin) of (H_T). Cost: 2–4 days of coordinator or cloud
   work; runs in seconds. This is D_entire.md §5's "feasible now, modulo engineering", with (H_σ) as a hypothesis in
   place of rigorous coefficients.
2. **(H_ω) by more nodes, measured first.** The Mac computes σ₀…σ₁₇ at ω/ω∞ = 0.995 and 1.005 (T86's recipe at two more
   nodes, about 4 h each with 2 processes; a task for after T88 if the author prefers it to σ₂₀). The planted check:
   predict σ_k(1.00) from the four other nodes and compare with the computed value; the miss, over k, is the
   interpolation error that (H_ω) must cover, and it says how many nodes a box of radius 10⁻⁴ needs. Alternative,
   cheaper in computer time and dearer in work: ∂σ_k/∂ω from the amplitude recursion with ω as a jet (the recursion is
   polynomial in ω), enclosed by the same late-order fit; not started. **Procedure for the measurement, fixed 2026-10-31
   10:25 UTC, before T93's files were read.** T93 computed σ₀…σ₁₉ at ω/ω∞ = 0.995 and 1.005 (K 39, J 1250, 960 bits);
   with the J 1250 files at 0.99 and 1.01 (`scan41J1250`, 1280 bits) and 1.00 (`scan39J1250p960`, 960 bits) that is five
   nodes 0.005 apart, all at J 1250 (the precision mix enters at the plateau-error level, 10⁻¹¹ of σ₁₉ at most, far
   below anything measured here). `solver/proof/homega_interp.py real` reports, for each k ≤ 19, in t = (ω/ω∞ − 1)/0.01:
   the relative miss of the cubic through the four outer nodes at the centre (m3, the four-node interpolation error),
   the misses of the quadratic through 0.99, 1.00, 1.01 at 0.995 and 1.005 (m2∓, how wrong the three-node interpolation
   every estimator uses is halfway between its nodes), the radius of analyticity R = |a₃/a₄| from the degree-4
   interpolant (exact for a simple pole: the aliasing cancels in that ratio on these symmetric nodes; √|a₂/a₄| beside
   it, against what a pure pole at R aliases to, as the consistency check of the single-pole picture at 30%), and the
   number of nodes a box of radius 10⁻⁴ in ω/ω∞ needs for a relative interpolation error below 10⁻⁶ under the
   single-pole picture (the single-pole function through the five node values, Chebyshev interpolation on n + 1 nodes,
   the smallest count whose error on the box is below 10⁻⁶; given only when the consistency check passes). No threshold
   is set on the real data: the deliverable is the table, read at k = 19 (the worst order) for the node count, and the
   m2 column as the measured (H_ω) error of the present three-node setup. The planted stage (`homega_interp.py planted`:
   a simple pole at t = 3 and at t = 1.5 on the real σ_k(1.00) scale) ran first and passed: R recovered exactly, the
   node count equal to the brute-force minimum at every k for both poles, and the control (σ_k(0.995) scaled by 1 +
   10⁻⁶) moving m2− by 10⁻⁶; the real run repeats the control with `--mutate` and reports the shift. Two design changes
   were made on the planted data before any real file was read: a closed-form node-count formula (gain 1/R per node)
   overestimated the count by five nodes and was replaced by the brute-force count on the single-pole function; and
   √|a₂/a₄| as a second radius estimate aliases by a third for a pole at t = 1.5 and became a consistency check against
   its own aliasing instead. Output: `solver/proof/logs/homega_interp.json`. **Result (2026-10-31 11:24 UTC; T93-mac
   05b9c87, raw_check passed, the two files copied into `scan39J1250p960/`).** The three-node interpolation error
   halfway between the nodes rises from 9.2×10⁻⁸ of σ₁ to 1.52×10⁻⁵ and 1.55×10⁻⁵ of σ₁₉ (at 0.995 and 1.005),
   above 10⁻⁶ from k = 5 on: the three nodes 0.01 apart fix σ_k(ω) between them to 10⁻⁵, not better, which is the (H_ω)
   error of the present setup. The four-node error at the centre is 5.5×10⁻¹⁰ of σ₁ and 1.66×10⁻⁷ of σ₁₉. The radius of
   analyticity |a₃/a₄| is 62–71 node spacings for k = 11…19 (61.8 at k = 19, settling near 62: |ω/ω∞ − 1| ≈ 0.62, a
   common nearest singularity of the late coefficients; 93–170 at k = 5…10), and √|a₂/a₄| agrees with the single-pole
   picture (54.3 against 61.8 at k = 19; inconsistent only at k = 0, where σ₀ is constant, and
   at k = 3, 4). Under that picture a box of radius 10⁻⁴ in ω/ω∞ needs **3 nodes** at every k ≤ 19 for a 10⁻⁶ relative
   interpolation error: the nodes the project already has, because the error there scales with the product of the
   distances to the nodes (0.01 of the spacing), not with the midpoint error. So (H_ω) for the Krawczyk box is not a
   question of more nodes but of bounding the third ω-derivative of σ_k, for which the measured radius 0.6 is the
   evidence and not a proof. **Amendment of the control (2026-10-31 11:24 UTC, after the real data).** The control as
   first written (the modulus of the miss at 0.995 shifting by at least 5×10⁻⁷ when σ_k(0.995) is scaled by 1 + 10⁻⁶)
   fired on the real data: the shift was 3.9×10⁻⁷ at one order, because the modulus of a complex miss moves by the
   perturbation's projection on it. The control now reads the complex miss itself, which the quadratic does not use that
   node for, so it must move by exactly the perturbation; it does, to 10⁻⁹, in the planted and in the real run
   (`logs/homega_interp_mutate.json`). The measured table is unchanged by this; the cause was in the control's
   definition, not in the data, and it is recorded here as a change made after the real data was read.
3. **Rigorous σ₂…σ_K, (H_σ) dropped.** D_entire.md §6.6's scheme (Darboux telescoping, polygamma sums, log-convexity
   bounds) by induction on the order, or validated lateral integration order by order. Mechanical and heavy: weeks of
   agent work for σ₂…σ₆, a project (months) to k = 17. Not before item 4 says whether (H_T) is provable, because
   with (H_T) unproved the theorem stays conditional either way.
4. **The proof of (H_T): a scoping computation, not a proof attempt.** A cloud agent derives the order-3 and order-5
   Borel structure of the amplitude recursion (test 2 of D_entire.md §7.3): whether the order-(2k+1) multiplier is a
   k-fold convolution over a simplex of kernels bounded uniformly in k, which would give |σ_k| ≤ Mᵏ/(k − 1)! with
   explicit M, and whether the exponent's values on the simplex fill the arc. Report only, with the formulas and a
   numerical check of the predicted M against |κ⋆| ≈ 1.7. Cost: 1–2 weeks of an agent, open-ended; the first
   milestone (the order-3 structure, where σ₁ is already exact) is a few days and decides whether to continue.

## 5. Order of work and the decision points

| step | item | who | cost | decides |
|---|---|---|---|---|
| 1 | the conditional certificate (4.1) at K = 17, rerun at K = 18 | coordinator | 2–4 days; the fixed-ω part done at K = 17 and 18 on 2026-10-28 (section 2), the (A, ω) Krawczyk with (H_ω) done at K = 22 on 2026-11-28 ([P5_cert.md](P5_cert.md)) | the box radius the route gives, with (H_T)'s constants fixed and falsifiable |
| 2 | the σ₁₈, σ₁₉ tests of (H_T) (section 2, item 3) | the Mac (T87, T88) | σ₁₈ and σ₁₉ passed at 0.90 of the bound at all three nodes (2026-10-28); the k ≤ 12 constant is at 0.965 at wf 0.99 and rising; σ₂₀ (T89, J raised) next | whether the calibrated bound keeps its margin |
| 3 | the (H_ω) measurement (4.2) | the Mac, after T88 | 8 h | the number of nodes a radius-10⁻⁴ box needs; done 2026-10-31 (T93): 3 nodes, with the three-node midpoint error 1.5×10⁻⁵ of σ₁₉ and the radius of analyticity 0.62 in ω/ω∞ |
| 4 | the order-3 and order-5 Borel structure (4.4) | cloud agent | days, then 1–2 weeks | whether (H_T) is a theorem in reach or stays a hypothesis |
| 5 | rigorous σ₂…σ_K (4.3) | cloud agent | months | only if step 4 says (H_T) is provable |

Step 1 produces the deliverable of P5 as queued (the zero certified assuming an explicit type bound); steps 4 and 5
are what would make it unconditional, and P6's uniformity question becomes moot on this route if they succeed.

## 6. Item 4, the order-3 structure (#363)

The first milestone of section 4, item 4: a scoping computation, not a proof. Started 2026-12-18 under
[#363](https://github.com/nmoinvaz/choptuik-large-d/issues/363). Status words follow AGENTS.md: an identity is *checked
symbolically* or checked numerically to the digits stated, the kernel bound and the comparison with σ₁…σ₂₄ are
*numerical evidence*, and nothing here is *proved*. The script is `solver/proof/order3_borel.py`.

### 6.1 The question, and the pass criterion fixed before M was computed

Test 2 of D_entire.md 7.3 asks whether the order-(2k+1) multiplier is a k-fold convolution, over a simplex, of
kernels bounded uniformly in k, which would give |σ_k| ≤ Mᵏ/(k − 1)!, and whether the exponent's values on the
simplex fill the arc of D_entire.md 7.1. At order 3 the amplitude enters only through the order-2 lapse (6.2), so the
candidate kernel is the lapse's Borel transform in z = 2ξ², channel by channel,

```math
\lambda_\nu(\tau)=\sum_{m\ge1}g^{[\nu]}_m\,\frac{\tau^{m-1}}{(m-1)!},\qquad \nu=0,\,2,
```

with $`g^{[\nu]}_m`$ the order-2 lapse coefficients of D_entire.md 6.1 (ν = 0 the θ-average, ν = 2 the second
harmonic). The lapse enters the equation as $`C=e^{\Lambda}`$, and the k-th power of Λ is the k-fold convolution
$`\lambda^{*k}`$, which a bound $`|\lambda|\le M`$ on [0, 1] bounds by $`M^k\tau^{k-1}/(k-1)!`$. So

```math
M=\sup_{0\le\tau\le1}\bigl(|\lambda_0(\tau)|+|\lambda_2(\tau)|\bigr)
```

is the M this structure predicts. **Criterion, fixed 2026-12-18 09:43 UTC (commit b48f56ca), before M or any
comparison was computed:**

- **P1, consistency.** $`M^k/(k-1)!\ge|\sigma_k|`$ for k = 1…24 at ω∞
  (`solver/inner_amp/scan49J1500/sigF_w1.0000_K49_J1500_p1280.json`) and for k = 1…22 at wf 0.99 and 1.01
  (`solver/inner_amp/scan45J1250`), each node with its own M. One failure falsifies the bound for this kernel.
- **P2, the type.** M predicts the type if 1.6 ≤ M ≤ 2.7: from |κ⋆| = 1.675 (D_entire.md 7.1) to the far end points
  that #703's plants allow (|t| ≈ 2.5–2.7, D_entire.md 7.4); the last ratio-law estimate is |κ_est(23)| = 1.97 at ω∞.
  M > 2.7 is a valid but loose bound that does not predict the type, and M < 1.6 cannot carry it.
- **P3, a bounded kernel.** The order-3 multiplier must be an absolutely convergent integral of the kernel over the
  closed simplex. If it needs a regularization at a vertex, the structure as stated fails at order 3 whatever P1 and
  P2 give. D_entire.md 6.2 already implies the outcome (the O(1/j) cancellation); 6.2 below re-derives it in the
  Borel plane.

### 6.2 The order-3 structure

**The equation in generating functions.** With the scaled coefficients $`\tilde X_j=X_j/2^j`$ of `amp_flint.py`,
z = 2ξ², $`Y=\sum_j\tilde d_jz^j`$, s = ω∂_θ and D = d/dz, the amplitude recursion is

```math
4\,(CY)'=(2zD+2+s)\,C^{-1}(2zD+1+s)\,Y,\qquad C=e^{\Lambda},\qquad \Lambda=\frac18\int_0^z Y^2\,dz' .
```

C is the lapse. At order 3, with $`\Sigma_1=(2zD+1+s)Y_1`$ and the order-2 lapse
$`\Lambda_\nu=\sum_{m\ge1}g^{[\nu]}_mz^m`$ in the channels ν = 0 and 2,

```math
4Y_3'-(2zD+2+s)(2zD+1+s)\,Y_3=-(2zD+2+s)(\Lambda\Sigma_1)-4(\Lambda Y_1)' .
```

So the amplitude enters order 3 only through Λ, the initial value and the tuning. Check C1 compares this forcing with
the recursion; the full nonlinear form is derived, and checked only at order 3.

**The lapse kernel.** In the j!-convention $`\hat f(\tau)=\sum_jf_j\tau^j/j!`$ the order-1 solutions are
$`d_0^{\pm}F^{\pm}`$, with $`F^{\pm}(\tau)={}_2F_1(a^{\pm},b^{\pm};1;\tau)`$, a = (1 + iω)/2 and b = (2 + iω)/2 for
harmonic +1, and their conjugates for −1. The lapse's transform, shifted so that its value at 0 is g₁, is an average
over the 1-simplex of two order-1 transforms:

```math
\lambda_0(\tau)=\frac14\int_0^1F^+(\tau s)\,F^-(\tau(1-s))\,ds,\qquad
\lambda_2(\tau)=-\frac18\int_0^1F^+(\tau s)\,F^+(\tau(1-s))\,ds .
```

It follows from $`\int_0^1s^l(1-s)^k\,ds=l!\,k!/(l+k+1)!`$ (check C2). λ₀ is real. At the vertex τ = 0,
$`\lambda_0(0)=g^{[0]}_1=1/4`$, the exponent shift of the ψ normalisation, and $`\lambda_2(0)=-1/8`$, at every ω.

**σ₁ as a pairing with the lapse.** Write the order-3 recursion as $`\tilde d^{(3)}_{j+1}=a_j\tilde d^{(3)}_j-b_j`$,
with $`a_j=(j+a)(j+b)/(j+1)`$. Darboux's formula (D_entire.md 6.1) sums $`b_i/T_{i+1}`$. Exchanging that sum with the
lapse's sum over m is exact at every finite J (check C5) and gives

```math
\sigma_1=V_++V_-+B_0+B_2,\qquad B_\nu=-\frac1{d_0}\sum_{m\ge2}g^{[\nu]}_mL^{(\mu)}_m,\qquad
L^{(\mu)}_m=d_0^{\mu}\sum_{n\ge0}\frac{T^{\mu}_n}{T^{+}_{n+m}}\Bigl(\frac{n+a^{\mu}}{n+m+a}+1\Bigr),
```

with (ν, μ) = (0, +1) and (2, −1). The m = 1 terms diverge like log J:

- In the +1 family the summand is 2/n at large n, so with g₁ = 1/4 the coefficient of log J is −1/2. The ψ
  normalisation removes it and leaves the vertex constant V₊ = (ψ(a) + 1)/2. Check C6a does the partial fractions in
  sympy, and C6b checks the finite part at J = 4000.
- In the −1 family the de-mixing removes it and leaves
  $`V_-=-\frac18\bigl[\rho_0/(i\omega)+\sum_{n\ge0}\rho_n\bigl(R(n)+\phi(n)/(i\omega)\bigr)\bigr]`$, with
  $`\rho_n=T^-_n/T^+_n`$, $`R(n)=2(n+1)^2/((n+a)(n+b)(n+1+a))`$ and
  $`\phi(n)=(n+\bar a)(n+\bar b)/((n+a)(n+b))-1`$.

These are the two O(1/j) cancellations of D_entire.md 6.2, seen from the lapse.

**The bulk in the Borel plane.** Beta integrals for $`1/(n+a)_m`$ and $`1/(n+b)_m`$, and
$`\sum_n(n+1)_mx^n=m!/(1-x)^{m+1}`$, turn the n-sum into a double integral (check C4):

```math
\frac{L^{(+)}_m}{d_0}=\frac{m}{(m-1)!}\int_0^1\!\!\int_0^1u^{a-1}(1+u)\,v^{b-1}\,\frac{r^{m-1}}{(1-uv)^2}\,du\,dv,
\qquad r=\frac{(1-u)(1-v)}{1-uv} .
```

The sum over m then rebuilds the lapse kernel at r, and a change of variables from u to r leaves one integral:

```math
B_0=-\int_0^1\kappa(r)\,\bigl((r\lambda_0)'(r)-\lambda_0(0)\bigr)\,dr,\qquad
\kappa(r)=\int_0^{1-r}\frac{v^{b-1}\,u^{a-1}(1+u)}{(1-v)^2}\,dv,\qquad u=\frac{1-v-r}{1-v-rv} .
```

The response κ has a pole at the vertex, rκ(r) → 2. The pole comes from the corner u, v → 1, where $`(uv)^n`$
weights large n: the log J of the m = 1 terms is λ₀(0) times the integral of κ. The subtracted kernel
$`(r\lambda_0)'-\lambda_0(0)`$ vanishes at r = 0, so the bulk pairing converges.

B₂ has a double integral of the same kind, but the −1 channel's $`(\bar a)_n/(a)_{n+m}`$ brings m!/Γ(m + iω)² where
the +1 channel has m/(m − 1)!, since a − ā = iω. So its m-sum is a shifted transform of the lapse, not λ₂ itself.
B₂ is computed by its m-sum only, and its Borel form is not checked.

The adjoint weight of the order-1 operator in this plane is also derived and checked (C3):

```math
\frac1{T_{i+1}}=\frac{i+1}{i!}\int_0^1\tau^i\,w(\tau)\,d\tau,\qquad
w(\tau)=B(a,b)\,(1-\tau)^{a+b-1}\,{}_2F_1(a,b;a+b;1-\tau) .
```

The B₀ formula above uses the Beta form instead, so w is not needed for the split.

### 6.3 The checks

`python3 solver/proof/order3_borel.py check` runs C1–C7 at ω∞ in about 100 s and exits 1 if one fails.
`controls` runs check once under each `--mutate=NAME`, and each must fail. All eight do: seven in one `controls` run
of 2026-12-18 and pfrac, added after it, by `check --mutate=pfrac` (exit 1). Floating point (mpmath, 30 digits), so
nothing here is an enclosure.

| check | what is compared | result | mutation that must fail it |
|---|---|---|---|
| C1 | the order-3 forcing of 6.2 against the recursion (`exact_sigma.sequences`), b_j for j < 15 | 4.6×10⁻³⁰ relative | gen |
| C2 | λ_ν as a simplex average against its series, at τ = 0.3 and 0.6 | 6.3×10⁻³² | lapse |
| C3a | w(τ) in closed form against its defining integral, at τ = 0.2, 0.6, 0.9 | 2.4×10⁻¹⁸ | adjoint |
| C3b | the moments of w against i!/T_{i+1}, i = 0, 1, 5, 12 | 2.6×10⁻³¹ relative | adjoint |
| C4 | the Beta form of L_m^(+) against its n-sum, m = 2, 3 | 1.1×10⁻¹² relative | beta, bracket |
| C5 | the exchange of sums, exactly at J = 40 | 3.5×10⁻³¹ relative | bracket, gen |
| C6a | partial fractions of the m = 1 summands; the log J coefficient (sympy) | checked symbolically | pfrac |
| C6b | the +1 vertex's finite part at J = 4000, less its (s − 1/2)/J term, against −4V₊ | 4.7×10⁻⁷ (bar 3.1×10⁻⁶) | vertex |
| C7 | V₊ + V₋ + B₀ + B₂ against the stored σ₁ | 1.5×10⁻¹⁰ (bar 10⁻⁹) | vertex, drop2, bracket |

The tails of B₀ and B₂ are extrapolated. Their terms fall like 1/m² with a factor m^(−2iω), so the partial sums to
m = 800 are fitted by least squares (mpmath QR at 30 digits) in 1/M, …, 1/M⁴ and $`M^{-2i\omega}/M^p`$, p ≤ 3. The fit
over M ≥ 400 and the fit over M ≥ 200 with one more term each differ by 1.6×10⁻¹⁰. That is a spread over fit
choices, not a bound, and it is the size of C7's difference.

### 6.4 σ₁ split, and where the pairing localises

| term | value at ω∞ | what it is |
|---|---|---|
| V₊ | 0.817793893391 + 0.785388585165i | the +1 vertex's finite part, (ψ(a) + 1)/2 |
| V₋ | 0.009335626666 + 0.011354731246i | the −1 vertex's finite part, after de-mixing |
| B₀ | −0.027287584505 − 0.304963400522i | the ν = 0 bulk pairing |
| B₂ | −0.056257355732 + 0.032694936764i | the ν = 2 bulk pairing |
| sum | 0.743584579820 + 0.524474852652i | |
| stored σ₁ | 0.743584579922 + 0.524474852760i | `scan49J1500`, J 1500 |

The sum lies inside the rigorous enclosure of D_entire.md 6.5 (J 1600, half-width 3.5×10⁻⁵). |V₊| = 1.13 is larger
than |σ₁| = 0.91: the vertex constant dominates, and the bulk, |B₀ + B₂| = 0.28, partly cancels it. V₊'s value is
tied to the normalisation: subtracting ½ log J in place of ¼(ψ(a + J) + ψ(b + J)) would move it by a constant.

Test 1 of D_entire.md 7.3 asks where the order-3 pairing localises in the Borel variable of z.
`order3_borel.py density` integrates B₀'s density over r by quarters:

| r in | [0, ¼] | [¼, ½] | [½, ¾] | [¾, 1] |
|---|---|---|---|---|
| part of B₀ | 0.1579 − 0.3920i | −0.1941 + 0.0486i | 0.0224 + 0.0247i | −0.0135 + 0.0137i |

The four parts sum to B₀ of the m-sum to 10⁻¹⁰. That is a second computation of B₀ by another route: hypergeometric
functions and nested quadrature, against lapse coefficients and n-sums. The two share only a, b and the formulas of
6.2. The density is largest at the
vertex, 3.13 − 0.08i at r = 0.001, where κ's pole meets the linear zero of the subtracted kernel. It is bounded at
r → 1, where $`(r\lambda_0)'`$ grows like $`(1-r)^{-1/2}`$ and κ falls like $`(1-r)^{1/2}`$. So the order-3 pairing
localises at the vertex, both in V₊ and in the bulk.

### 6.5 The kernel, M and the verdict

`order3_borel.py kernel` evaluates λ₀ and λ₂ on 401 points of [0, 1]. At all three nodes the sum |λ₀| + |λ₂|
decreases from the vertex:

| ω/ω∞ | M, at τ = 0 | largest interior local maximum | value at τ = 1 |
|---|---|---|---|
| 0.99 | 0.375 | 0.0663 at τ = 0.5625 | 0.0098 |
| 1.00 | 0.375 | 0.0661 at τ = 0.5575 | 0.0102 |
| 1.01 | 0.375 | 0.0659 at τ = 0.55 | 0.0107 |

The vertex value 1/4 + 1/8 = 3/8 is exact and the same at every ω. That it is the supremum is read from the grid
(numerical evidence): the sum falls from 3/8 to 0.03 by τ = 0.35 and stays below 0.07 after.
`order3_borel.py compare` gives the verdicts against 6.1:

- **P1: FAIL** at all three nodes, at every stored order from k = 1. |σ₁| = 0.907, 0.910 and 0.913 exceed M = 0.375,
  and at k = 24 (ω∞) |σ₂₄| = 3.9×10⁻²² against M²⁴/23! = 2.3×10⁻³³.
- **P2: FAIL.** M = 0.375 < 1.6. The smallest M the stored orders allow, max over k of $`(|\sigma_k|(k-1)!)^{1/k}`$,
  is 1.07, 1.10 and 1.07 at wf 0.99, 1.00 and 1.01. It is reached at the last stored order and still rising, since it
  tends to the type only slowly through the Γ(k + b) shift (b ≈ 4.16, D_entire.md 7.1).
- **P3: FAIL.** The pairing is not absolutely convergent at the vertex: the log J of 6.2, which `compare` shows on the
  unnormalised sum S(J). S(J) falls by about ½ log 2 per doubling of J (−1.539, −1.888, −2.260 and −2.630 in its real
  part at J = 100, 200, 400 and 800), and S(J) + ½ log J stays within 0.033 of σ₁, the size 1/(8ω) of the −1 vertex's
  oscillation.

The structure fails at order 3 on all three counts.

### 6.6 Does the exponent fill the arc?

No. At order 3 the lapse enters linearly, $`C=e^{\Lambda}`$ to first order, so there is no exponent function on the
simplex: the bulk is a linear pairing of λ with κ. The pairing has one singular point, the vertex. There the exponent's
value is λ₀(0) = 1/4, and it multiplies log j. The unnormalised sum is σ₁ − ½ log J at order x (6.5), the order-x
term of $`J^{-x/2}e^{x\sigma_1}`$. In the Borel variable t of x, the vertex sits at t = −½ log J: on the real axis,
and unbounded as J grows. The arc is bounded and lies at Re t > 0.7 (D_entire.md 7.1); in ξ = e^t it is the bounded
curve from about 2.1 + 0.3i to 1.7 + 3.2i of D_entire.md 7.3. The power ξ^x of D_entire.md 7.3 is this normalisation
power, and the order-3 structure puts its base at large j, not on a bounded curve. The lapse taken along the
characteristics is the transport-exponent map, which D_entire.md 7.3 already tested and rejected. A single vertex
constant also gives one point, not a cut, as D_entire.md 7.3 says of a single exponential factor.

### 6.7 Decision: stop test 2 as stated

Test 2 of D_entire.md 7.3 stops at order 3. Order 5 is not started. The reasons:

1. All three parts of the pre-set criterion fail at order 3 (6.5).
2. The failure is in the structure, not in a constant. The kernel's supremum sits at the vertex, and the vertex is where
   the response κ is not integrable. σ₁'s largest part, V₊, is the finite part of that divergence, set by the
   normalisation. No bound on the kernel controls it: it is what makes σ₁ exceed M at k = 1.
3. The defect grows with the order. At order 2k+1 the vertex enters k times, and D_entire.md 6.6 records it in the
   regularised increments: they carry log j at σ₂ and log² j at σ₃. A k-fold convolution of kernels bounded uniformly
   in k on the closed simplex is false at k = 1, and the vertex logs compound with k. That the vertex terms at order
   2k+1 are the k-th powers of the order-3 vertex is a *conjecture*, consistent with the J^(−x/2) form of 6.6; it is
   not derived here.

So the order-5 plan is not needed. A reformulation, as a proposal only, not tested:

- Take the vertex out before bounding. In ℓ = log j the vertex becomes the far end of a half-line, and the
  normalisation subtracts the part linear in ℓ. A Grönwall bound on the normalised quantity along ℓ, with x
  entering the coefficients linearly, is the second option of D_entire.md §4 item 2. It needs the normalised solution
  to exist at complex amplitude, which is the nonlinear existence question D_entire.md §4 already names.
- Or bound S₁ on one circle |x| = R and use Cauchy estimates, the first option of D_entire.md §4 item 2. It needs no
  kernel and has the same existence question.

A by-product: the split of 6.4 has closed vertex constants and a bulk whose terms fall like 1/m². It could tighten the
rigorous σ₁ of D_entire.md 6.5, if item 3 of section 4 is ever done.

Section 3 gives item 4 a literature pass on the Borel transform of a Stokes multiplier as a function of a parameter.
It was not done in this milestone, and the stop decision rests on no published result.

**Discrepancies.** None with D_entire.md or with the stored σ_k:

- The vertex coefficients agree with D_entire.md 6.2: −1/(4j) from each of the two m = 1 terms, against +1/(2j) from
  the ψ normalisation.
- The split reproduces the stored σ₁ to 1.5×10⁻¹⁰, inside D_entire.md 6.5's enclosure.

Two in this section itself:

- The criterion's time was first written as 09:45 UTC; its commit is 09:43. Both are now 09:43.
- The 09:58 progress line says the split matched σ₁ to 10⁻¹¹. That was a fit residual, not the agreement with σ₁, which
  is 1.5×10⁻¹⁰ (C7).

### 6.8 Progress

- 2026-12-18 09:43 UTC: section opened; criterion P1–P3 fixed before M or the comparison was computed.
- 2026-12-18 09:58 UTC: exploratory runs (scratch, not yet in the script): σ₁ splits into the two vertex terms and
  the two bulk channels to 1e-11; the lapse kernel peaks at its vertex value 3/8. Writing `order3_borel.py`.
- 2026-12-18 10:13 UTC: `order3_borel.py` written; check passes (C1–C7, 101 s); compare, kernel and density run.
  M = 3/8 at all three nodes; P1, P2 and P3 fail; decision: stop test 2 at order 3 (6.7). Controls running.
- 2026-12-18 10:20 UTC: controls pass: each of the eight mutations fails its checks. check_la_sites 0 left,
  check_numbers 3190 of 3190. No raw output: every number here is reproduced by `order3_borel.py` in minutes.
  Milestone done; handed back.

## 7. Does S₁ exist on a circle of complex amplitude? (#363, option 1 of D_entire.md §4 item 2)

Written 2026-12-22 by Claude (Anthropic) under Nathan Moinvaziri's direction; reviewed once, by a second reading with
the tables rebuilt on another machine. *Numerical evidence* only: no certificate, no proof. M = 3 and 5 are Galerkin
truncations of the inner problem; the stored σ_k are for all harmonics.

### 7.0 Verdict

**On the circles |x| = 2 and 5 (x = A²) the tuned solution exists, S₁ is single-valued, and nothing shows a singularity
inside. The Cauchy route needs a circle of R ≥ 12, with K = 22. No such circle has been closed: R = 12 was run in
sectors (7.9) and stopped where Newton's solve of the tuning does not converge, and the late-order read of S₁ is not
resolved on most of the circle. Nothing seen so far rules a circle out.**

- **Closes: R = 2 and R = 5, full loops of 128 grid points** (132 and 139 records, none failed). After the loop S₁
  returns to its start value to 4×10⁻¹⁰ (R = 2) and 5×10⁻¹⁰ (R = 5), and the tuned F_{±3} to 4×10⁻¹² and 7×10⁻¹⁴
  (relative). The winding number of S₁ about 0 is 0 on both, as it must be with its first zero at x₀ = 7.397. At M = 3,
  sup\|S₁\| = 6.286 (R = 2) and 127.3 (R = 5), against 6.290 and 129.6 forecast from the 22 stored σ_k (7.3), at the arc
  where the forecast put it (arg x = −0.74 and −0.83 rad against −0.72 and −0.82).
- **No pole inside.** The Cauchy coefficients c_{−k}, k = 1 to 32, which a singularity inside the circle would fill, are
  at most 2×10⁻⁶ (R = 2) and 9×10⁻⁵ (R = 5) of sup\|S₁\|, below the fit spread of S₁ on either circle.
- **The coefficients on the circle are the stored σ_k up to M = 3's truncation.** The 128-point discrete Cauchy
  integral of S₁ gives σ₀…σ₃ to 3×10⁻⁶, 2×10⁻⁶, 2×10⁻⁵ and 5×10⁻⁵ (R = 2), and its deviations from σ_k at k ≥ 5 are the
  same on R = 2 and R = 5 to two digits (7.4): they are the truncation, not noise.
- **Where it stopped.** At R = 10 the real axis was followed to x = 10 and the circle to arg x = 0.196 (3 % of it); at
  R = 15 the real axis to x = 11.25. Both runs were ended by their time cap (about 25 minutes each), not by a wall. At
  the points sampled up to there (every second) the error the tuning leaves in S₁ is at most 2.4×10⁻³ (κρ, 7.5), so
  double precision had not run out. The difficulty is the step: near x = 10, steps in x of 0.25 to 0.6 often fail to
  converge or land on another root of the tuning equations, and those accepted were 0.12 to 0.28 (7.5). The R = 12
  sectors (7.9) followed the real axis to x = 12 with a guard on S₁, central differences in the Jacobian and a quadratic
  predictor (13 minutes), and stalled elsewhere (7.9.3): those stops were not time caps.
- **Is the bound small enough?** Only a circle with R > x₀ gives a tail bound. With K = 22 the form G = e^{−κ̄x}S₁ needs
  sup\|G\| ≤ 68 at R = 12 and ≤ 481 at R = 13; the 22-term series gives 18 and 26, and is converged there (7.3). At
  R = 11 it needs 7.8 against 12, so the route opens between R = 11 and 12. K = 12 does not close at any R tried.
- **What a proof would need.** See 7.6. The first step is the R = 12 or 13 circle as numerics (7.9: not closed, and what
  stands in the way).

### 7.1 What was run

`solver/inner_stokes/complex_amp.py` solves the inner problem of `inner_np.py` at complex A, holomorphically: F = A sin
θ + Σ F_ν e^{iνθ} with F_{±1} = ±A/(2i) and every F_ν, F_{−ν} (|ν| ≥ 3) an independent unknown. No conjugate or absolute
value enters. Three places in `inner_np.py` had one: the lower lateral sum (conj of the upper one at real F, here
integrated on its own ray, arg ξ = −3π/8, from its own series data), ⟨F²⟩ (Σ|F_μ|² there, Σ F_μ F_{−μ} here) and the
real part of the de-mixing phase Π. Tuning is S_ν = 0 for ν = ±3, …, ±M. M = 3 has unknowns F_{±3} (one 2 × 2 complex
Newton, full Jacobian); M = 5 adds F_{±5}, solved inside every level-3 evaluation. All runs are at ω = ω∞ (the node of
the stored σ_k), ξ₁ = 0.2 (pushed out to 0.35 where Re x is large, since the jump is ~ ξ₁^{Re x} e^{−1/(2ξ₁²)} S).

Two facts about S₁ that the reading depends on:

1. **r₁ at a finite ξ₁ is not S₁/S₁⁽¹⁾.** At ξ₁ = 0.2 the jump is S₁ times the fast mode's own ξ₁-series, and the
   amplitude series normalizes by Γ(a + j − ⟨F²⟩/2)Γ(b + j − ⟨F²⟩/2) (`amp_flint.py`, late orders), which r₁ does not.
   Divided by its linear part, r₁ is 1.27 times Σσ_k x^k at x = 1 and 3.9 + 1.7i times it at x = 4.7 + 1.7i. The zero
   set is the same, the values are not. So S₁ is read from the late orders of the formal series of each tuned point
   (`complex_amp_late.py`, J = 1500 coefficients, fits of R_j = S(1 + a₁/j + …) + j^{−2iω}(b₀ + b₁/j + …); the median
   over six fits, its spread is the quoted ± and is a fit-choice spread, not a bound). Check 3 below shows it reproduces
   the stored series.
2. **S₁(x̄) is not conj S₁(x).** The σ_k are complex, so the real axis carries complex values. The real-analytic partner
   is the harmonic −1: S₋₁(x) = conj S₁(x̄). The half circle |x| = R, 0 ≤ arg x ≤ π gives the lower half through that
   relation, and a loop closes if and only if the two real points satisfy S₁ = conj S₋₁ and F₋₃/A = conj(F₃/A).

### 7.2 Checks, with the mutation that must fail each

`python3 complex_amp.py --M=3 check` (exit 0, about a minute), reruns with `--mutate=NAME` (each exit 1):

| check | result | bar | mutation, and what it gives |
|---|---|---|---|
| 1 real A = `nested.py` (r₁, F₃, F₋₃ = conj F₃ at A = 2, ω∞) | 9.3×10⁻¹¹ | 10⁻⁹ | `norm` (drops ξ^{−2⟨F²⟩}): 1.0, FAIL |
| 2 Cauchy–Riemann at x = 1.6 + 0.9i (central quotients along real and imaginary x, h = 0.01) | 6.3×10⁻⁵ | 10⁻³ | `conj` (y⁻ = conj y⁺₋μ): of order 1, FAIL; `abs` (⟨F²⟩ = Σ\|F_μ\|²): 1.7, FAIL |
| 3 S₁ (late-order read) against Σσ_k x^k at x = 1, i, −1, e^{iπ/3} | 4.2×10⁻⁵ | 10⁻³ | `hshift` (h = 0.9⟨F²⟩/2 in the late-order normalization): 0.52, FAIL; `conj`: above 10, FAIL |

`conj` passes check 1 (it is exact at real F) and fails 2 and 3, as it must. `norm` passes 2 and 3: a factor in the
normalization stays holomorphic and does not move the zeros. The 4.2×10⁻⁵ of check 3 is M = 3's truncation plus the fit
spread; the M = 3 truncation is read off the circles in 7.4.

### 7.3 The forecast, and what the circles allow

Committed before any complex-amplitude solve (patch 0001 in the raw folder of 7.8), apart from the rows R = 11, 12 and
13, which the same script added at the review (`complex_amp_forecast.py`, `data/complex_amp_forecast.csv`): sup\|S₁\| on
\|x\| = R from the 22 stored σ_k (σ₀…σ₂₂ at ω∞, `scan45J1250`, the file `entire_cert.py` reads for K = 22), and the same
for G = e^{−κ̄x}S₁, κ̄ = 0.893 + 0.550i (D_entire.md §2).

| R | forecast sup\|S₁\| (22-term sum; with the ratio law past k = 22) | at arg x | measured (M = 3, late order) | at arg x | sup\|G\| forecast | allowed sup\|G\|, K = 12, 22 (ε = 2.6×10⁻³) |
|---|---|---|---|---|---|---|
| 2 | 6.290 (6.290) | −0.716 | 6.2856 | −0.736 | 1.32 | no tail (R < x₀) |
| 5 | 129.6 (129.6) | −0.817 | 127.34 | −0.834 | 2.26 | no tail (R < x₀) |
| 10 | 6.3×10⁴ (6.4×10⁴) | −0.79 | not reached | | 8.9 | 0.034, 0.70 |
| 11 | 2.4×10⁵ (2.6×10⁵) | −0.79 | not reached | | 12.4 | 0.15, 7.8 |
| 12 | 9.2×10⁵ (1.06×10⁶) | −0.78 | not closed (7.9): 2.2×10⁵ on the arcs reached | −0.39 | 17.6 | 0.54, 68 |
| 13 | 3.5×10⁶ (4.5×10⁶) | −0.78 | not reached | | 26.1 | 1.7, 481 |
| 15 | 4.4×10⁷ (9.1×10⁷), not converged | −0.77 | not reached | | 73, not converged | 13, 1.5×10⁴ |
| 20 | 1.2×10¹⁰ (2.4×10¹¹), not converged | −0.76 | not reached | | 7×10³, not converged | 680, 1.4×10⁷ |

The measured/forecast ratios are 0.9993 (R = 2) and 0.983 (R = 5): M = 3's truncation at \|x\| = 5 is 1.7 % (7.4). The
forecast's G column is a sum of 22 terms. Its last term is 0.026 at R = 12 and 0.15 at R = 13, so the sum is converged
there; at R = 15 it is 3.6 of 73, and at R = 20 the sum means nothing. Its ratio-law extension blows up (10¹⁰ at R = 15)
because the extended σ_k enter G with e^{−κ̄x} and cancel badly, so it is not used.

"Allowed" is M(x₀/R)^{K+1}/(1 − x₀/R) ≤ 2.6×10⁻³ (a box of radius 0.01 in D_entire.md §3; ten times less for radius
10⁻³) solved for M. With K = 22 the forecast is below it from R = 12 on, with a margin of 3.9 at R = 12 and 18 at R =
13; at radius 10⁻³ the margin is 1.8 at R = 13. With K = 12 the forecast is above the allowed value at every R in the
table.

### 7.4 The two circles that closed

`data/complex_amp_circles.csv` (written by `complex_amp_circles.py`), M = 3, ω∞. Each ± below is a fit-choice spread of
the late-order read (median over six fits), not a bound.

| | R = 2 | R = 5 |
|---|---|---|
| records (128 on the grid, the rest halved steps) | 132 | 139 |
| S₁(2π) against S₁(0), relative | 3.7×10⁻¹⁰ | 5.3×10⁻¹⁰ |
| S₁ = conj S₋₁ at x = R and at x = −R, relative | 5×10⁻¹³, 9×10⁻¹² | 1×10⁻¹¹, 3×10⁻⁴ (fit spread 3×10⁻²) |
| F₋₃/A = conj(F₃/A) at x = R and at x = −R, relative | 4×10⁻¹⁵, 1×10⁻¹¹ | 1×10⁻¹⁵, 2×10⁻⁶ |
| S₁(x̄) against conj S₋₁(x), the two independent halves, worst of 63 | 2.9×10⁻³ | 2.5×10⁻² |
| sup\|S₁\| on 128 points / on every other one / trigonometric interpolation ×8 | 6.2856 / 6.2828 / 6.2881 | 127.34 / 127.26 / 127.56 |
| median fit spread of S₁ / fits replaced by their neighbours' mean | 5×10⁻⁴ / 2 | 3×10⁻² / 34 |
| aliasing of the 12th Cauchy coefficient, N = 64 against 128 | 2.6×10⁻¹⁰ | 8×10⁻¹³ |

The S₁ closure is the continuation's own: both ends are tuned solves and the 128 steps between them go once around. The
two end-point relations (S₁ = conj S₋₁, F₋₃/A = conj(F₃/A)) are the real-analytic symmetry at the two real points; they
hold for a solution that is single-valued on the loop, and they are not implied by the closure at x = R alone.

**Cauchy coefficients against the stored σ_k** (relative \|c_k − σ_k\|/\|σ_k\|, c_k the 128-point discrete Cauchy
integral of S₁):

| k | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| R = 2 | 2.5e-6 | 2.2e-6 | 1.7e-5 | 4.6e-5 | 9.9e-4 | 4.5e-3 | 1.1e-2 | 2.2e-2 | 3.6e-2 | 5.3e-2 | 7.4e-2 | 9.0e-2 | 0.10 |
| R = 5 | 1.2e-2 | 2.6e-3 | 1.1e-3 | 5.6e-4 | 4.9e-4 | 4.7e-3 | 1.2e-2 | 2.2e-2 | 3.6e-2 | 5.4e-2 | 7.5e-2 | 0.10 | 0.13 |

For k ≥ 5 the two circles, 2.5 times apart in R and with fit spreads 60 times apart, give the same deviation to two
digits. A measurement noise would scale like R^{−k}; this does not. It is the model: M = 3 has a different S₁ from the
full one, from x⁴ on. At R = 5 the first five entries are limited by the fit spread (3 % of \|S₁\|), not by the model.

**M-dependence at \|x\| = 1** (a direct run, `complex_amp_late.py` on tuned M = 3 and M = 5 solves;
the same solves as `complex_amp.py --M=5 check5`, see 7.7). S₁ against Σσ_k x^k at x = 1 and x = i, relative: M = 3:
3.4×10⁻⁵ and 2.8×10⁻⁵; M = 5: 3.8×10⁻⁶ and 4.8×10⁻⁶. \|S₁(M = 3) − S₁(M = 5)\|/\|S₁(M = 5)\| = 3.1×10⁻⁵ and 3.2×10⁻⁵. M
= 3 leaves out F_ν for \|ν\| ≥ 5 and the projections onto them, M = 5 those for \|ν\| ≥ 7. Going from M = 3 to 5 moves
S₁ by about the deviation of M = 3 from the series, so the series is the M → ∞ end of these, as it should be.

### 7.5 Where it stops

Every circle was entered from x = 1: along the real axis (steps in x of ratio 1.4 up to 5, 1.12 beyond) and then around.
A step is halved when the tuning does not converge (relative residual ρ ≥ 10⁻⁶ after at most ten Newton steps) or moves
F_ν from its extrapolation by more than 3×10⁻³; more than 8 halvings in a row stops the run (a failure to continue).

- **Real axis.** Tuned to ρ ≈ 10⁻¹⁰ to 10⁻¹² up to x = 11.25 (the R = 15 run) at M = 3. κ is 9×10³ at x = 3.8, 3×10⁴ at
  x = 5 and 1×10⁶ at x = 7.6 to 10.6 (`data/complex_amp_arcs.csv`, column `kappa`; κ is a difference quotient of the
  late-order S₁ for F_{±3} → F_{±3}(1 + 10⁻⁸)).
- **Digits.** S₁ is good to κρ. Over the sampled points κρ is at most 6×10⁻⁸ on R = 2, 9×10⁻⁴ on R = 5, 2.4×10⁻³ on the
  arc of R = 10 and 1.5×10⁻³ on the real axis to x = 11.25 (`data/complex_amp_arcs.csv`, column `kappa_rho`). The
  largest κ is 3.4×10⁶, at x = 9.8 + 2.0i.
- **The step.** The Newton solve has to start near the root, and the steps that were accepted past x ≈ 10 are 0.12 to
  0.28 in \|x\|. The continuation was first run with a diagonal Jacobian and a floor rule, which stalled at ρ = 3×10⁻⁷
  (κρ ≈ 1) on the arc 0.3 ≤ arg x ≤ 0.55 of R = 10. A full 2 × 2 Jacobian removes that stall (one point re-solved from ρ
  = 3×10⁻⁷ to 9×10⁻¹³), so that wall was the solver's, not the problem's. Runs made before it, and the runs that were
  stopped, are in the raw folder noted in 7.8; none of their numbers is quoted here.
- **Another root.** T (the finite-ξ₁ jump) jumped by 10³ to 10⁴ in one step, with ρ at its usual size, at x = 11.9 (R =
  15, twice, with and without the 3×10⁻³ guard on F_ν) and at arg x = 0.2 (R = 10, before the guard). That is another
  root of S₃ = S₋₃ = 0, not a continuation. The guard rejects the larger moves of F₃ and not this one, which moves F₃ by
  less than 3×10⁻³: with κ ≈ 10⁶ a relative move of 10⁻³ in F₃ is enough. A guard on S₁ itself (late-order read, 0.5 s)
  would catch it; it is in `complex_amp_rays.py` (7.9). The values of T beyond x = 11.25 on the real axis are
  therefore not to be used.
- R = 10: 33 records, the real axis to x = 10 and the circle to arg x = 0.196 (ρ 2×10⁻¹¹ to 8×10⁻¹⁰, 19 halvings in all,
  37 residuals at the worst point, 52 s); T (the finite-ξ₁ jump) has a smooth minimum of 110 at arg x = 0.147, from 2310
  at x = 10, and is 879 at 0.196. R = 15: 30 records, the real axis to x = 11.25 (ρ ≤ 10⁻⁹), then the unresolved point
  at 11.89 above. Neither run reached the stop rule; both were stopped at the time cap (about 25 minutes each).

None of these stops shows a fold of the tuning (Newton converged on every accepted point; the singular values of the
full Jacobian were not recorded) or a branch point (both circles closed). A singularity of the inner solution crossing
the path was not tested for here; it is what stops the ray at arg −π/4 on the way to |x| = 12 (7.10).

### 7.6 What a proof would need

1. **The circle at R = 12 or 13 (K = 22) first, as numerics.** 7.9 tried it. A K = 16 sector that does not stall takes
   25 to 35 minutes (a point 8 to 20 s on a ray, 13 s on an arc), so 16 of them are two hours on 4 processes, and two
   such sectors were finished and agree at x = 12. The others stalled (7.9.3), and S₁ cannot be read to 30 % on most of
   the circle by the late-order fit (7.9.4). Double precision was enough for the part reached (κρ at most 1.8×10⁻³), not
   shown to be enough for the rest. What is needed first is a tuning that passes |S₁| ≳ 10⁵ at arg x = −π/4 and a read
   of S₁ that works where it is small.
2. **Then the proof.** A validated version of this computation: the tuned family F_{±3}(x) (and the higher F_ν, for M =
   ∞ an infinite system, so the harmonic tail of PROOF.md gap (b) comes back in another form) certified along |x| = R,
   with S₁ and hence G bounded on the circle. By D_entire.md §4 and AGENTS.md ("certify Taylor discs at points"), a disc
   of radius r around each point is a validated lateral integration over a complex 2-dimensional parameter set (F₃, F₋₃)
   × x, with the inner ODE integrated on both rays; the discs must overlap, so about 2πR/r of them. At r ≈ 0.1 (the step
   the Newton basin allows near x = 10), R = 13 needs about 800 discs, each at ≥ 100 bits. That is a guess from widths,
   not a measured cost.
3. **Whether it is worth it.** The margin at R = 12 to 13 is 4 to 18 on the forecast, for K = 22, and it grows with R
   (about 200 at R = 15, from a sum that is not converged). A measured sup\|G\| on \|x\| = 13 decides it.

### 7.7 What was not done

- `complex_amp.py --M=5 check5` (M = 5 against `hier.py`'s A = 2.72 result, F₃/F₁ = 0.054859 + 0.005407i) did not finish
  in 25 minutes: the M = 5 nested solve is slow at a cold start (57 residuals at x = 1, 179 at x = i). It was stopped.
  The only M = 5 numbers are the four at \|x\| = 1 in 7.4.
- No M = 5 circle, no ω ≠ ω∞, no R = 15 or 20 circle, no tuned F₃-sensitivity beyond the arcs listed in the arcs CSV.
- "S₁ agrees with Σσ_k x^k to the truncation of M" holds for the late-order S₁ (7.1), not for r₁ at ξ₁ = 0.2, which is
  the quantity `full_M.py`, `nested.py` and `hier.py` print as r_1 and which differs from it by 27 % at x = 1.
- `inner_np.residual_demixed` and `hier.demixed_multi` use Σ|F_μ|², `.real` and conj(y⁺₋μ); they are right at real F and
  must not be used at complex amplitude. (Not edited.)
- D_entire.md §4 item 2 says R ≈ 15 to 20 with K = 12 gives a tail of about 2×10⁻³ for G. By 7.3 that needs sup\|G\| ≤
  13 at R = 15 and 680 at R = 20, against 73 and 7×10³ from the 22-term sums, so K = 12 does not reach it and K = 22
  does.

### 7.8 Reproduce

From `solver/inner_stokes/`, all `nice -n 10`, at most 4 processes:

```
python3 complex_amp.py --M=3 check                                   # about 1 min; exit 0
python3 complex_amp.py --M=3 --mutate=conj check                     # each of conj, abs, norm, hshift: exit 1
python3 complex_amp_forecast.py                                      # data/complex_amp_forecast.csv, seconds
python3 complex_amp.py --M=3 circle 2 128 --out=DIR/circle_M3_R2_N128.jsonl     # 10 min; R = 5: 25 min
python3 complex_amp_circles.py M=3 R=2,5 --procs=1 DIR               # data/complex_amp_circles.csv, 10 min
python3 complex_amp_sens.py DIR                                      # data/complex_amp_arcs.csv
```

The sector runs of 7.9 (folder `I363-r12-sprite/` of the same repository; each `run` is one process, at most 4 at a
time):

```
python3 complex_amp_rays.py run 5 4 J DIR --dx=0.25                    # J = 0..3, 7 min each
python3 complex_amp_rays.py join 5 4 DIR                               # exit 0; --mutate=swap, --mutate=xshift: exit 1
python3 complex_amp_rays.py run 12 16 J DIR --dx=0.15 --rdx=0.25       # J = 0, 15: 25 to 35 min; --resume continues a killed run
python3 complex_amp_rays.py wedge 12 16 DIR 15                         # sector 15's arc end against sector 0's ray end: exit 0
python3 complex_amp_rays.py cover 12 4 DIR_K4                          # what the sectors reached against the forecast
python3 complex_amp_rays.py sens 12 4 DIR_K4 --sectors=0,1,2,3        # kappa rho and the fit spread, every 8th record
python3 complex_amp_rays.py compare 5 DIR_A 4 3 DIR_B 4 3              # the same sector at two steps (--ray: the rays)
python3 complex_amp_rays.py join 12 4 DIR_K4                           # exit 1: sector 0 has 38 of its 128 arc points
```

DIR is the folder `I363-sprite/circle/` of the raw-data repository (choptuik-large-d-raw). It holds the records of this
run (`circle_M3_R*_N*.jsonl`), the logs and the discarded earlier runs. Times are for one process of an 8-core cloud
machine.

### 7.9 The circle |x| = 12 by sectors (#363, 2026-12-22)

*Numerical evidence* only, at M = 3 and ω∞; no
certificate, no proof, and no bound on σ_k is proved. Code `solver/inner_stokes/complex_amp_rays.py`, numbers in
`solver/inner_stokes/data/complex_amp_rays*.csv`, raw records in `I363-r12-sprite/` of the raw-data repository.

**Verdict. The circle |x| = 12 was not closed, so the route to a bound on σ_k is neither closed nor refuted.** Two
things stand in the way. Two of the three stalls are explained in 7.10, and neither is a branch point of the tuned
family; the third is open.

- **The continuation stalls on parts of the circle.** Of the 16 (K = 16) or 4 (K = 4) sectors, K = 16 sectors 0 and 15
  were finished (arc −0.39 to 0 to 0.39 and the real ray to x = 12), and the two meet at x = 12 to F_{±3} 9×10⁻¹⁰ and S₁
  2×10⁻³, by two different paths. The other sectors stopped or crawled where Newton's solve of the tuning stops
  converging: the ray at arg x = −π/4 at x = 7.54 − 7.54i (|x| = 10.7, |S₁| = 1.2×10⁵), the arc of sector 2 at arg x =
  −2.10, and the two imaginary rays, which advance 0.02 to 0.05 in |x| a point beyond 10.7i. The cause of those stalls
  was not found here (7.9.3; 7.10 finds it for the ray at −π/4). Central differences in the Jacobian removed the stall
  beyond 9.3i; a fixed matching radius, a quadratic predictor, a Jacobian made at every point and steps of 0.03 did not
  remove these.
- **S₁ cannot be read on most of the circle.** The late-order fit has a spread above 30 % of |S₁| on the arcs reached
  from arg x = 0.11 to 0.47 and from −3.0 to −2.1, and on the +i ray beyond 5i (7.9.4). The forecast puts sup|G| = 17.6
  at arg x = 2.0 to 2.6, which was not reached and lies on the same side as the +i ray. A closed circle would
  probably not have given sup|G| there with this read.
- **What was measured agrees with the forecast.** Where the 22-term forecast is good (|G₂₂| > 0.5) and the fit spread is
  under 30 %, |S₁| is 1.000 of it (median; 0.76 to 1.15 over 136 records of the K = 16 runs, 27 of them past |x| = 9).
  The exception is the negative real axis past −9 (K = 4, sector 2): the measured |G| is 3.2 against 0.7 from the
  forecast, a factor 5 with a fit spread of 0.16, from M = 3's truncation or from the forecast; the two were not
  separated. Over the points whose fit spread is under 30 %, sup|G| is 2.3 (K = 16) and 4.1 (K = 4, at x = −10.8i); the
  allowed value is 68. That is a part of the circle, not the circle.

#### 7.9.1 The control: R = 5 with K = 4

Four sectors (dx 0.25, 32 arc points each, 128 on the circle), 7 minutes each on 4 processes (`join 5 4`, exit 0):

| junction | 0 | 1 | 2 | 3 |
|---|---|---|---|---|
| F_{±3}, bar 10⁻⁶ | 2.1×10⁻¹⁰ | 3.3×10⁻¹² | 2.7×10⁻¹⁰ | 3.2×10⁻¹¹ |
| S₁, bar 10⁻² | 1.3×10⁻⁶ | 4.7×10⁻¹⁰ | 3.9×10⁻⁷ | 1.7×10⁻⁷ |

sup\|S₁\| = 127.339 at arg x = −0.834, with a fit spread of 2.5×10⁻³ there (±0.3), against 127.34 in 7.4. The winding
number of S₁ is 0, the Cauchy coefficients c_{−k}, k = 1 to 31, are at most 6.7×10⁻⁶ of sup\|S₁\|, ρ is at most 9×10⁻¹⁰.
The controls: `join --mutate=swap` (F_3 and F_{−3} exchanged at the end of sector 0) exit 1, `--mutate=xshift` (end
point moved by 10⁻³ R) exit 1, `wedge --mutate=swap` exit 1.

**Half the step.** Sector 3 of R = 5 again at dx 0.125 (`compare`): at the 32 arc points the two share, F_{±3} differ by
7×10⁻¹¹ (median) and 7×10⁻¹⁰ (largest), S₁ by 4×10⁻⁷ and 1.1×10⁻⁵, against a fit spread of 2×10⁻³: the same root.

#### 7.9.2 R = 12: what was run, and what it cost

K = 16, N = 32 per sector (K·N = 512, spacing 0.147 in |x|), rays at steps of at most 0.25, then K = 4, N = 128 (the
same grid). A tuned point costs (median, one process):

| path | \|x\| 0 to 5 | 5 to 9 | 9 to 13 |
|---|---|---|---|
| ray, K = 16 sectors 0 and 15 | 8.0 s | 9.7 s | 18.4 s |
| arc, K = 16 sectors 0 and 15 | | | 13.5 s |
| ray, K = 4 sectors 0 to 3 | 7.1 s | 9.9 s | 20.7 s |

A K = 16 sector that does not stall (0, 15) takes 25 to 35 minutes, and the circle would be 16 of them, two hours on 4
processes. The forecast said 20 to 25 minutes a sector and 3 hours for the lot. K = 4 was started because a ray costs
the same whatever K is and the pilot showed 45 minutes for the sectors that stalled; it did not finish either.

| run | reached |
|---|---|
| K = 16, sector 15 | ray to x = 11.09 − 4.59i, all 32 arc points to x = 12 (arg 0); ρ ≤ 1×10⁻⁹ |
| K = 16, sector 0 | real ray to 12, all 32 arc points to arg 0.393 (x = 11.09 + 4.59i); ρ ≤ 5×10⁻⁹ |
| K = 16, sector 14 | ray at arg −π/4 to 7.54 − 7.54i (\|S₁\| = 1.2×10⁵); stalled |
| K = 4, sector 0 | real ray to 12; 38 of 128 arc pieces to arg 0.466 (x = 10.72 + 5.40i), ρ 10⁻⁶ from arg 0.448; stopped by hand |
| K = 16, sector 1 | ray at arg 0.393 to 12, 7 of 32 arc pieces to arg 0.471 (x = 10.69 + 5.44i), the same stall; stopped by hand |
| K = 4, sector 1 | ray to 10.72i, at 0.02 to 0.05 in \|x\| a point; stopped by hand |
| K = 4, sector 2 | negative real ray to −12; 85 of 128 arc pieces (arg −2.10, x = −6.09 − 10.34i); stalled |
| K = 4, sector 3 | ray to −10.82i, same slow pace; stopped by hand |

`join 12 4` exits 1: "sector 0 has 38 of its 128 arc points".

**The junction that exists.** `wedge 12 16 DIR 15`: sector 15's arc end against sector 0's ray end, both at x = 12:
|dx|/R 2×10⁻¹⁶, F_{±3} 9.1×10⁻¹⁰ (bar 10⁻⁶), S₁ 2.3×10⁻³ (bar 10⁻², fit spread 2.9×10⁻²), agree. The two paths (the real
axis; the ray at arg x = −0.393 and the arc) enclose the wedge between them, and nothing in it shows a branch point.

**Half the step at R = 12.** The arcs of sectors 15 and 0 were run again at half the step (64 pieces, spacing 0.074; the
ray was shared, since a ray at half the step costs 50 minutes) and compared at the 32 points the two runs share
(`compare`):

| sector | F_{±3}, median / largest | S₁, median / largest | median fit spread of S₁ |
|---|---|---|---|
| 15 (arg −0.39 to 0) | 1.1×10⁻¹⁰ / 9.5×10⁻¹⁰ | 3.6×10⁻⁵ / 2.4×10⁻³ | 2.6×10⁻² |
| 0 (arg 0 to 0.39) | 8.1×10⁻¹¹ / 4.3×10⁻¹⁰ | 1.1×10⁻⁴ / 4.2×10⁻³ | 3.3 (unresolved past arg 0.1) |

The same root, and S₁ to the fit spread. The junction 15|0 at half step: F_{±3} 2.0×10⁻¹⁰, S₁ 7.5×10⁻⁴. The ray at arg
−π/4 (sector 14) at steps 0.25 and 0.125 with r₁ held at 0.2354, to |x| = 10.7: F_{±3} agree to 1.1×10⁻⁸ (median
3.6×10⁻⁹ past |x| = 10) and S₁ to 7.5×10⁻⁷, against a fit spread of 1.8×10⁻² (`compare --ray`).

#### 7.9.3 Why the sectors stall

The tuned family is smooth where it stalls: F_3/A moves by |du/dx| = 2.8×10⁻³ (flat) along the ray at arg −π/4 from |x|
= 7 to 10.7, and du/dx does not grow toward the stall (the records give no sign of a branch point; item 4). Five things
were found, in the order the runs met them.

1. **Forward differences in the Jacobian (fixed).** On the +i ray ρ is 10⁻¹⁰ up to x = 9i, 4×10⁻⁸ at 9.1 to 9.3i and
   8×10⁻⁷ at 9.3 to 9.6i, and the steps shrink to 0.01. At 9.508i the 2 × 2 Jacobian is [[1.76, 214], [521, 6.45×10⁴]]
   (singular values 6.5×10⁴ and 3.3×10⁻² per unit of F_3) and is curved over 10⁻⁵ of F_3: one Newton step from the same
   start cuts |F| by 0.75 with the tuner's forward difference at 10⁻⁶ of F_3, by 0.09 at 10⁻⁷, 0.01 at 10⁻⁸, and by
   5×10⁻⁴ with a central difference at 3×10⁻⁸. `complex_amp_rays.py` now uses central differences at 10⁻⁷ (`C.FD_H`,
   `C.FD_CENTRAL`; the defaults of `complex_amp.py` are unchanged and its `check` still exits 0). Both imaginary rays
   then pass 10i (ρ 6×10⁻¹⁰ at 9.63i, 7×10⁻¹¹ at −10.0i). The Jacobian's condition number rises like e^{1.2 Im x}:
   8.8×10³ (6i), 1.7×10⁵ (8i), 7.9×10⁵ (9i), 1.9×10⁶ (9.5i), 2.9×10⁶ (9.75i), with the weak singular value falling only
   from 1.5×10⁻² to 3.7×10⁻³ (per relative change of F_3).
2. **What remains after that.** The ray at arg −π/4 stops at 7.54 − 7.54i: from the converged point the quadratic
   prediction for 7.72 − 7.72i leaves |F| = 2×10⁶ with the matching radius r₁ following `r1_of` (0.2354 to 0.2372) and
   2×10⁴ with r₁ held at 0.2354; the largest singular value of the Jacobian is 10⁸; plain Newton with central
   differences diverges from either (|F| grows from 2×10⁴ to 5×10⁶ in the first step at fixed r₁). The same stall occurs
   with r₁ fixed along the whole path (`--r1=0.2354`, coarse and half step, ρ 0.27 at 7.60 − 7.60i), so the moving r₁ is
   not the cause. The residual is not noise-limited there: at |S₁| = 10⁵ the residual changes by 1.7×10⁻⁶ when the
   integration tolerance goes from 10⁻¹² to 10⁻¹³, which is 5×10⁻⁹ of the weak singular value (2×10⁻¹¹ at |S₁| = 10³).
   The arc of sector 2 stops at x = −6.09 − 10.34i after 84 good pieces (the 85th did not converge at 0.002 in |x|, ρ
   6×10⁻⁵ to 2×10⁻³; points made before the Jacobian fix, ρ ≥ 10⁻⁷, were discarded and the arc retried from the last
   good one).
3. **The matching radius moves the root** (explained in 7.10: the arc moves with r₁ and crosses a singularity). From the
   converged F_3 at 7.54 − 7.54i and r₁ = 0.2354, a tune at r₁ = 0.2355 does not converge (ρ 5×10⁻² after 10 steps), and
   at 0.2364 and 0.2454 neither (ρ 8×10⁻⁵, 0.26; the iterates end 1 % and 4 % from the start). With the arc moved in to
   0.6 to 0.9 of r₁ the root no longer depends on where the arc is (7.10). The effect of r₁ on S₁ itself was not
   isolated (the r₁ = 0.3 run stalled early and was stopped).
4. **The stalls are places, with a sharp onset.** K = 4 sector 0 (the real ray, then the arc) and K = 16 sector 1 (the
   ray at arg 0.393, then the arc) are different paths, and both stop at arg x = 0.47 of the circle: ρ is 5×10⁻¹¹ at arg
   0.442 and 7×10⁻⁷ at 0.448, and stays at 10⁻⁶ after it, while |du/dx| of F_{±3}/A moves by 1 % over those points. At
   arg 0.448 the residual at the accepted F is 36, against 2×10⁻³ at arg 0.442 and a noise of 10⁻⁵ (integration
   tolerance 10⁻¹² → 10⁻¹³; margin 12 → 16); the series length and start radius (r₀ = 0.0507, 200 terms) are the same as
   before it (`diag/switch_exp.log`). A Jacobian made at every point (`--fresh`) does not help at this point, at −6.09 −
   10.34i or at 7.7 − 7.7i (ρ at the first attempt 2×10⁻⁴, 4×10⁻², 0.45; after halving 8×10⁻⁴ and 3×10⁻²). A restart of
   the −π/4 ray with steps of 0.03 in |x| (`--rdx=0.03`) fails at the first attempt as well (ρ 0.23). Two paths
   stop at this point. Decided in 7.10: it is the basin, not a singular point (the exact Jacobian with a Hermite
   predictor passes it, and a loop of radius 0.32 around it closes to 4×10⁻¹²). The stall of the ray at arg −π/4 (items
   2, 3) is another thing: a singularity of the lower lateral sum crossing the integration arc (7.10).
5. **Rate.** Past the stall points a ray advances 0.02 to 0.05 in |x| a point at 20 to 50 s (K = 4 sectors 1, 3 beyond
   10i).

#### 7.9.4 The reading of S₁ and what it leaves for sup|G|

The two errors in S₁ are the tuning's, κρ (κ the response of the late-order S₁ to a relative change of F_{±3}, as in
7.5), and the fit spread (median over six fits of the late orders, a fit-choice spread and not a bound). Every 8th point
(`sens`, `data/complex_amp_rays_sens_*.csv`):

| where | κρ, largest | fit spread / \|S₁\| |
|---|---|---|
| K = 16, arc −0.39 to 0.39 and real ray (sectors 15, 0), 26 points | 1.8×10⁻³ | 3×10⁻² to arg 0.04, then 0.28 (arg 0.11), 3.7 (0.21), 12 (0.30) |
| K = 4, negative real axis −2.25 to −11.9 | 6×10⁻⁹ | 8×10⁻⁴ to 0.16 |
| K = 4, −i axis −1.5i to −10.8i | 1×10⁻² (ρ 4×10⁻⁷ to 9×10⁻⁷, before the fix); 4×10⁻⁶ after | 3×10⁻⁴ to 0.17 |
| K = 4, +i axis 1.5i, 3.5i, 5.5i, 7.5i and beyond | 3×10⁻¹ at ρ 9×10⁻⁷ (9.5i); 6×10⁻⁵ after | 2×10⁻⁴, 4×10⁻³, 0.34, 18 to 23 |
| K = 4, arc arg π to −2.10 | 2×10⁻⁶ | 0.33, 2.7, then 6 to 17 |

On the circle itself (|x| = 12), the arcs reached and the share of their points with a fit spread under 30 %:

| arg x | points | resolved | max \|G\| among the resolved |
|---|---|---|---|
| −3.14 to −2.36 | 69 | 6 | 3.2 |
| −2.36 to −2.10 | 29 | 0 | |
| −0.39 to 0 | 33 | 33 | 0.88 |
| 0 to 0.47 | 112 | 37 | 0.07 |

Not reached: arg −2.10 to −0.39 (the arc through arg −0.78, where the forecast puts sup|S₁| = 9.2×10⁵), 0.47 to π (the
upper half circle, where it puts sup|G| = 17.6). So:

- **sup|G| is not known on the circle.** Where S₁ was read to 30 % (arg x = −0.39 to 0.1, and the end of the negative
  real axis) |G| ≤ 3.2 at |x| = 12, and 4.1 on the −i ray at 10.8i. On every point with |G| > 68 (84 of 457 in the K = 4
  records) the fit spread exceeds 30 % of |S₁|, up to 23 times; there the read is not a measurement.
- **The late-order read breaks down there, it does not just get noisy.** At 10.72i the fit's residual is 0.05 to 0.34
  with two terms in each family and the fitted S₁ runs over 10⁻¹ to 10⁴ as the terms and the start order change (J =
  1500; J = 3000 overflows; `diag/fit_exp_final.log` in the raw folder). The model R_j = S(…) + j^{−2iω}(b₀ + …) does
  not describe R_j there.
- **The error of G from the fit is the relative spread times |G|.** At the largest resolved |G| it is 0.05 (K = 16) and
  0.69 (K = 4); the tuning's contribution, κρ times |G|, is under 10⁻⁴ there.

#### 7.9.5 Scoring the forecast

A K = 16 sector that did not stall took 25 to 35 minutes (forecast 20 to 25). The sup|S₁|
(forecast 9.2×10⁵ at arg −0.78) was not reached; the largest measured is 2.2×10⁵ at arg −0.39. The winding number, the
junctions other than 15|0, the Cauchy coefficients and c_{−k} do not exist for R = 12. The M = 3 truncation at the
reached points: |S₁|/forecast = 1.000 median where the forecast is good, against 0.983 at |x| = 5 (7.4); the K = 16
points differ by up to 15 %, the K = 4 ones by up to a factor 5 on the negative real axis (7.9 verdict).

#### 7.9.6 What is missing

For the circle: a tuning that passes |S₁| ≳ 10⁵ on the diagonal rays and the ±10.8i rays (the Jacobian's curvature is
the next thing to measure: a Newton step in the weak direction first, or the same solve in double-double through the
`hp` solver), and a read of S₁ that works where the fit spread is above 30 % (an exponentially small S₁ next to the
other family; the late orders at higher precision, or the −1 family subtracted exactly). For a proof: the truncation M =
3 (S₁ differs from the all-harmonic series by 1.7 % at |x| = 5, more beyond), the points between samples (not measured
at R = 12), and an enclosure of each S₁ (7.6). None of this is measured at R = 12.

### 7.10 What stops the tuning on |x| = 12 (#363, 2026-12-22)

*Numerical evidence* only, at M = 3 and ω∞. Code `solver/inner_stokes/complex_amp_jac.py` (and `complex_amp_mp.py`),
numbers in `solver/inner_stokes/data/complex_amp_jac_*.csv` and `complex_amp_mp.csv`, raw records in
`I363-stall-sprite/` of the raw-data repository.

**Verdict: not decided for the circle, decided for two of the three stalls, and neither of those is a branch point.**

- **Ray at arg −π/4, |x| = 10.7 (7.54 − 7.54i): a singularity of the lower lateral sum crosses the integration arc.** It
  is not a singular point of F_{±3}(x) and not the Newton basin. From the last converged point the residual at the
  predicted point jumps from 1.5×10⁻⁵ to 2.5 to 4.4×10⁵ at h = 0, 0.002, 0.03 along the ray with the arc at |ξ| = r₁,
  and is 2×10⁻⁶, 2.5, 4.9×10² with the arc at 0.9 r₁ and below (`complex_amp_jac_contour.csv`: the same for 0.8 and
  0.6). The arc of radius f r₁ is followed by a leg out the real axis to r₁. With f = 0.8 the exact-Jacobian Newton
  passes: the ray went on to |x| = 11.90, |S₁| = 6.3×10⁵, ρ ≤ 1.8×10⁻⁹ (`data/complex_amp_jac_walks.csv`). A loop of
  radius 0.35 around x = 7.61 − 7.61i (f = 0.8, 16 steps) returns to its start to 2.5×10⁻¹⁴: no branch point of odd
  order inside. The "root moves by 7 for 1×10⁻⁴ of r₁" of 7.9.3 item 3 is this crossing (`rho` command, column
  `dz_per_dr1_1e-4`).
- **Past that stall the root does not depend on the arc's radius.** At |x| = 10.70, 11.61 and 11.90 on the ray, the
  Newton step from the recorded root is at most 1.3×10⁻⁹ of it for f = 0.6, 0.7, 0.8 and 0.9, and 3 to 5 % for f = 1
  (`arcs` command, `complex_amp_jac_arcs.csv`; asking f = 1 to agree too exits 1). So the singularity lies between 0.9
  r₁ and r₁, and no other one lies between 0.6 and 0.9.
- **Arc at arg 0.47 (10.72 + 5.40i): the basin, passed.** The arc's residual does not depend on f (identical at 1.0 to
  0.6). The exact Jacobian and a Hermite predictor (du/dx from the exact ∂F/∂x) pass arg 0.466 and go on to 10.12 +
  6.45i (arg 0.565, |S₁| = 1.9×10⁵, ρ ≤ 4.5×10⁻⁹), at 0.01 to 0.25 in |x| a point and then at 0.01 to 0.06 (1.5 to 3
  minutes a point). A loop of radius 0.32 around 10.81 + 5.22i closes to 4.0×10⁻¹² with 16 steps (`--N=16`, 3 halved)
  and to 1.6×10⁻¹¹ with the default 24 (2 halved).
- **Arc at arg −2.10 (−6.09 − 10.34i): not decided.** The residual of the contour f = 1 does not agree with that of f ≤
  0.97 once |S₁| > 2: it steps at f = 0.95 to 0.96 (|S₁| = 5.1), 0.97 to 0.98 (20) and 0.99 to 1.0 (28.6, the stall), so
  a singularity of the lower sum moves out to the arc as |S₁| grows (`complex_amp_jac_fraction.csv`). Arcs at 1.1 and
  1.25 r₁ are not at a root at the stall record (Newton step 0.16 and 0.34), and the f = 0.8 arc from |S₁| = 0.94 crawls
  from |S₁| = 2.5. The loop was stopped at 2.7 of 6.28 rad (steps of 10⁻⁴ rad).
- **The control for the loops.** The same `loop_run` on F = F₀ + c √(x − x_p) returns to the other root with x_p inside
  (0.47 away from the start after one turn, 10⁻¹⁵ after two) and to the same root with x_p outside (1×10⁻¹¹); the
  verdict with the geometry inverted exits 1. The loop around the regular point x = 5 (radius 0.25) closes to 9.7×10⁻¹².
- **The sectors were not joined.** K = 16 sector 14 (the ray, then 4.7 of arc) needs about two hours at the pace past
  10.7; sector 15 and 0 are in 7.9.

#### 7.10.1 The Jacobian without differences

`jac_eval` carries two (three with ∂/∂A) complex tangents through the formal series (`series_jvp`), both lateral rays,
both arcs and the demixing; r₀, the series length and its truncation are those of the base point.
`complex_amp_jac.py check` against central differences at relative steps 10⁻⁶ and 10⁻⁷ (x = 1, 5 and 8.99i, the nearest
record to 9i; an entry passes within 3 times the two differences' disagreement plus 10⁻⁶ of its row maximum): the
diagonal entries agree to 1.2×10⁻⁸, 1.3×10⁻⁸ and 2.3×10⁻⁶, exit 0 (`complex_amp_jac_check.csv`). Each dropped term fails
with exit 1: `dC` (dC·S in dD′), `dgrav` (the variation of E, cE), `demix`, `norm`, `series`; the worst ratio to the
tolerance is 2.6×10³, 1.8×10⁴, 33, 2.3 and 1.4×10⁵. The tolerance is a difference quotient's, not a bound on the exact
Jacobian.

#### 7.10.2 The stall points (`complex_amp_jac_rho.csv`, last record with ρ < 10⁻⁸)

| path | σ strong, σ weak (per relative change of F_{±3}) | cond | basin estimate σ_weak / (change of J per unit step) |
|---|---|---|---|
| ray −π/4, 7.54 − 7.54i | 3.7×10⁸, 3.5×10² | 1.1×10⁶ | 3.9×10⁻⁶ |
| arc, 10.85 + 5.13i | 6.6×10⁹, 1.0×10⁵ | 6.6×10⁴ | 2.4×10⁻⁵ |
| arc, −6.09 − 10.34i | 4.4×10⁻², 1.9×10⁻⁶ | 2.4×10⁴ | 6.1×10⁻⁵ |

ρ (the tuner's measure) is 7×10⁻¹⁰, 5×10⁻¹¹ and 2×10⁻¹⁰ there, and the full Newton step 1.2×10⁻⁸, 1.3×10⁻¹⁰ and
4.8×10⁻⁹. The basin estimate is the size of a step in F_{±3} over which the Jacobian changes by its weak singular value:
it is not a bound. Residual noise is not the limit: changing the integration tolerance from 10⁻¹² to 10⁻¹¹ or 10⁻¹³
moves the root by at most 5×10⁻¹² of itself (`complex_amp_jac_noise.csv`). Double precision is not the limit either:
`complex_amp_mp.py compare` (30 digits, Taylor order 30, 438 s) at the first stall record gives the same Newton step
from the double root, 1.2328×10⁻⁸ relative (mp) against 1.2328×10⁻⁸ (double), so a root exists there to the double's own
convergence; the residuals differ by 0.9 % and 0.5 %, in the part the step does not use (`complex_amp_mp.csv`).

#### 7.10.3 Scoring the forecast, and what is left

`forecast.md` gave 25 % that any of the three passes at the old r₁ rule: the arc at arg 0.47 did, and the ray passed
only with the arc moved in, which the forecast did not have; its r₁-contamination hypothesis for the ray was not
supported (the contour moves the root, not r₁). |S₁| on the ray at |x| = 11.9 is 0.68 of the 22-term forecast (7.9: 0.76
to 1.15 where it was read); not separated into M = 3's truncation and the forecast. Left: the third path (singularities
of the lateral sum on both sides of r₁), the ray to 12 and the 32 arc points of sector 14 (K = 16), and the other 13
sectors. A proof needs the contour to be certified free of singularities: nothing here does that.

### 7.11 Singularities of the lateral sums and a contour past the third stall (#363, 2026-12-22)

*Numerical evidence* only, at M = 3 and ω∞. Code `solver/inner_stokes/complex_amp_sing.py`, numbers in
`solver/inner_stokes/data/complex_amp_sing_*.csv`, raw records in `I363-contour-sprite/` of the raw-data repository. ξ
is the integration variable, r₁ = 0.2 the matching radius, angles are in radians and clearances in units of r₁.

**Verdict: the third stall is one pole of the lower sum reaching the arc at arg x = −2.103. It is not a pinch, and the
tuned family shows no sign of a branch point there. A contour with a bulge has the same root and passes it, and the
family runs on from the stall record to arg x = −1.67 at |x| = 12 (45 points, ρ ≤ 3×10⁻¹⁰, 1 halving, two outer
radii). For arg x in [−2.3, −1.9] a contour with clearance ≥ 0.02 exists at each row below. No pinch was seen. The ray
at −π/4 reaches |x| = 12.**

- **The singularity.** From ξ²D′ ∼ cS, ξ²S′ ∼ cξD′ + cED, ξc′ = cE the leading balance of a movable singularity is D ∼
  t^(−1/2), S ∼ t^(−1), c ∼ t^(−1/2) (t = ξ − ξ_p): a square-root branch point of D and a simple pole of Q = Σ_k D_k
  D_(−k). At 11 of them (3 records) the log-slopes are D −0.4975 to −0.5015, S −1.0005 to −0.9994, c −0.4911 to
  −0.5063, Q −1.0031 to −0.9965 (`_poles.csv`). Newton on 1/Q finds the position. The planted y′ = y³ + a y is found
  to 1×10⁻¹⁴ from three starts.
- **The poles.** The upper sum has none near its contour (arcs 0.65 to 1.3 r₁ agree at every record sampled). The
  lower sum has a string of them at 0.9 to 1.5 r₁ (at arg x = −2.487: 0.947 e^(0.0003i), 1.115 e^(−0.063i), 1.271
  e^(−0.18i), 1.473 e^(−0.30i)) that drifts in and crosses the real axis. The arc radii that give one value at r₁
  (`_sheets.csv`) are [0.55, 1.3] to arg x = −2.49, then [0.55, 0.95] and [0.975, 1.3] at −2.467, and [0.6, 0.925],
  [0.95, 0.975], [1.0, 1.3] at −2.103.
- **Each contour.** The straight one (arc at 0.7 r₁, out the real axis) does not pass −2.4864 (10 failed steps, then
  the time cap): the pole at 0.947 r₁ is 3×10⁻⁴ off the leg and crosses it. A leg at angle −0.1 gives the same root to
  1×10⁻¹¹ and runs to −2.1842 (22 points, ρ ≤ 7×10⁻⁹), where a pole (0.9875 e^(−0.099i), 5×10⁻⁴ from the leg) crosses
  it; the pole finder missed that one, a scan along the contour found it. The sector run's arc at r₁ has the leg's
  root from −2.467 to −2.184 (5 records, to 2×10⁻¹¹) and another at −2.135 (Newton step 3.2); legs at ≤ −0.15 keep it.
- **The stall.** At the last sector record the arc at r₁ passes 2×10⁻⁴ from a pole, 0.9999 e^(−0.118i). Its neighbors
  on that sheet are 0.9764 e^(−0.004i) and 0.9321 e^(−0.035i) inside, 1.073 e^(−0.39i) and 1.225 e^(−0.16i) outside.
  The contour *ray, arc at 0.7 r₁ to angle −0.25, out to 1.08 r₁, arc to −0.06, in to r₁, arc to 0* has the root of
  the f = 1 arc there (Newton step 4.8×10⁻⁹; with the outer arc at 1.15 it does not: a pole lies in 1.10 to 1.15). Its
  clearance is 0.0236 (to 0.9764 e^(−0.004i)), and 0.058 from the pole of the stall.
- **Past the stall.** Tuning from the stall record: 35 points on that contour to arg x = −1.7593, where a pole at 1.06
  r₁ e^(−0.22i) reaches the outer arc (0.005); the outer arc at 1.13 or 1.20 gives the same root there (1.05 or less
  does not), and 10 points with it go on to −1.675. Median 33 s a point, predictor error ≤ 5×10⁻⁵. The table gives the
  contour (angle of leg 1, outer radius, angle of leg 2) and whether moving any piece by 0.02 to 0.03 (the arc at 0.7
  r₁, the legs, the outer arc, the end arc) changes the root (bar 1×10⁻⁷; a pole inside the move changes it by O(1)).

| arg x | contour | pieces whose move changes the root | moved by (clearance ≥) |
|---|---|---|---|
| −2.301 | −0.1, 1.04, −0.034 | none | ≥ 0.03 |
| −2.252 | −0.16, 1.04, −0.034 | none | ≥ 0.02 |
| −2.197 | −0.2, 1.04, −0.034 | none | ≥ 0.03 |
| −2.148 | −0.25, 1.04, −0.06 | none | ≥ 0.02 |
| −2.103 | −0.25, 1.08, −0.06 | none | ≥ 0.02 |
| −2.056 | −0.25, 1.08, −0.06 | none | ≥ 0.02 |
| −2.006 | −0.25, 1.08, −0.06 | none | ≥ 0.02 |
| −1.956 | −0.25, 1.08, −0.06 | none | ≥ 0.02 |
| −1.906 | −0.25, 1.08, −0.06 | none | ≥ 0.02 |

- **Ray at −π/4.** `complex_amp_jac.py walk 0 … --arcfrac=0.8 --xend=12` from 11.90 reaches |x| = 12.000: \|S₁\| =
  7.17×10⁵ (fit spread 0.088 of it; 0.78 of the 22-term forecast 9.2×10⁵), ρ = 2×10⁻¹². Arcs 0.6 to 0.9 r₁ agree
  there, so 0.75 is ≥ 0.15 from the arcs that change the value.
- **Cost of the circle.** A moved contour is needed on the lower-sum arc from −2.49 to at least −1.67 (K = 16 sectors
  9, 10, 11) and on the ray at −π/4 past 10.7 (sector 14). It is not needed on the arc 0 to 0.44, the negative real
  axis or the ±i rays (arcs 0.65 to 1.3 r₁ agree; those stalls are the Jacobian's, 7.9.3). The arcs −1.67 to −0.79 and
  0.47 to π (9 sectors) were not mapped: 4 to 13 of 16 sectors. A point on the moved contour took 33 s (with the scan
  along it, 4 processes busy) against 13.5 s on a plain arc (7.9.2), so a moved sector is about 45 min and a plain one
  25 to 35: 2.3 to 2.8 hours on 4 processes, against 2 hours plain. The contour was chosen by hand per row, as the
  finder misses a pole when a scan line passes it between samples.
- **Not done.** `ploop` (no pinch), an automatic choice of contour, S₁ here (7.9.4), the upper half circle, M = 5.

```
python3 complex_amp_sing.py planted      # in solver/inner_stokes/, RAW = the raw-data clone; 1 s, exit 0; --mutate=exp: exit 1
python3 complex_amp_sing.py map RAW/I363-stall-sprite/walk_arc08_path2b.jsonl 5 -1 --fa=0.7   # 25 s, exit 0; --mutate=expo: 1
python3 complex_amp_sing.py shift RAW/I363-r12-sprite/R12K4/sector_R12_K4_2.jsonl OUT.csv t 0.02 156   # 1 min, exit 0
python3 complex_amp_sing.py walkc RAW/I363-r12-sprite/R12K4/sector_R12_K4_2.jsonl 156 OUT.jsonl -1.85 --spec=-0.25,1.08,-0.06   # 13 min
```

| check | result | control, exit 1 |
|---|---|---|
| planted pole | found to 1×10⁻¹⁴, exit 0 | `--mutate=exp` (Q ∼ t⁻² assumed) |
| exponents (`map`) | 4 of 4 within 0.05, exit 0 | `--mutate=expo` (D ∼ t^(−1/3) expected) |
| same root, two contours (`compare`) | 6×10⁻¹² at −2.486; 1×10⁻¹¹, 2×10⁻¹¹ at −2.372, −2.272; exit 0 | `--mutate=cross`: leg across the pole, roots differ by 6 |
| moved-contour clearance (`shift`) | 9 rows, exit 0 | outer arc through the pole of the stall (`--spec=-0.25,1.0,-0.06`) |
| 7.10's `check` and `arcs`, rerun | exit 0, exit 0 | its own mutations, not rerun |

Forecast (`forecast.md`): exponents 85 % (yes); poles on both sides of r₁ at −2.10 70 % (yes); clearance ≥ 0.03 at
every row 50 % (no: 0.02 to 0.03); a pinch 30 % (none); the planted pole to 10⁻⁸ 60 % (10⁻¹⁴); the ray in 30 to 60 min
(about 35); 6 to 10 sectors moved (4 to 13).

### 7.12 The contour chosen by cells, and the circle |x| = 12 by sectors (#363, 2026-12-23)

*Numerical evidence* only, at M = 3 and ω∞; no certificate. Code `solver/inner_stokes/complex_amp_cells.py` (the rule)
and `complex_amp_sector.py` (the sectors); numbers in `data/complex_amp_cells_poles.csv`,
`data/complex_amp_sector_*.csv`, `data/complex_amp_twocont.csv`; raw records in `I363-circle2-sprite/` of the raw-data
repository. Angles in radians, clearances in units of r₁.

**Verdict. The contour is now chosen by code and the rule finds both poles that stopped the leg walk. The circle |x| =
12 was not closed: 5 of 16 sectors have records (8, 9, 15 whole; 10 to arg −2.010; 14, run backwards, to −0.538) and 11
to 13 were not run.** Sector 10 stopped at −2.0043 when the choice failed (24 best-ranked contours, none with a clear
band; the same on a finer grid), though 7.11's hand-picked contour has a clear band and the same root at −2.0104, so no
wall is shown; sector 14 stops at −0.54, where Newton stops at a step of 10⁻³. The largest |S₁| read to 10 % is 4.8×10⁵
at arg −0.538, not the circle's maximum.

- **The rule.** The lateral sum is carried once round the boundary of each cell of a polar grid (0.5 to 1.5 r₁, arg −1.2
  to 0.3), with L = ∮Q′/Q dξ. A cell is *clear* only when the state returns to 10⁻⁶ (no branch point: a pole has D ∼
  t^(−1/2)) and W = Im L/2π is an integer ≤ 0 to 0.05 (resolved); *occupied* when the state does not return; else
  *unresolved*. Non-clear cells are halved to 0.05 and their poles found by Newton on 1/Q. A pole cannot fall between
  scan lines, since a cell is clear only after its whole boundary is integrated. A band of half-width 0.015 round a
  contour is tiled with small cells (one loop round a long band does not return: the state grows along an arc). A map
  costs 77 to 200 s, a band 1 s. A contour of a family (arc at p₀ to b₁, leg out to R_b, arc to b₂, leg in, arc to 0) is
  taken when its band is clear and its tuning's Newton step from the accepted root is under 10⁻⁷ (a pole between two
  contours moves it by O(1)).
- **Test.** `test` (exit 0; `--mutate=tol` exit 1) at arg −2.4737 finds the near-axis pole the finder had lost, 0.9494
  e^(−0.0042i) (7.11 tracked 0.9506 e^(−0.0063i) at −2.4674), and 10 more, all 11 confirmed by 7.11's Newton and
  exponents. At −2.1842 it finds 0.9927 e^(−0.0996i), 4.3×10⁻⁴ from the leg at −0.1 (7.11 read 0.9875 off a scan), and
  7.11's other three to 4×10⁻⁵; 12 of 13 confirmed. `planted` (square round the pole of y′ = y³ + ay: mismatch 2, W = 1;
  away from it 5×10⁻¹⁵) and `bandtest` (7.11's stall record: its contour clear at half-width 0.005, occupied at 0.03;
  the contour through the pole not clear): exit 0, `tol` exit 1. Rerun of 7.11: `planted`, `map` (4 of 4) and a `shift`
  row exit 0.

| sector (arg x) | how | reached | contour |
|---|---|---|---|
| 8 (π to −2.749), 9 (to −2.356) | plain, ray and arc, 886 s, 786 s | whole arc | arc at r₁ |
| 10 (−2.356 to −1.963) | arc from the end of 9 | −2.0104 | switched at −2.260 to (0.6, −0.6, 1.04, 0); root moved 5×10⁻¹⁵ |
| 14 (−0.785 to −0.393) | arc backwards from 15's ray end | −0.538 | arc at r₁ |
| 15 (−0.393 to 0) | plain, resumed twice (38 min) | whole arc | arc at r₁ |

  The rays of 10 to 13 stall at |x| = 10.7 to 11.5 with the plain contour, so 10 and 14 start from a neighbour's arc end
  (those junctions hold by construction). On the −3π/4 ray at |x| = 10.7 a pole sits 10⁻³ from ξ = r₁, the end of every
  contour. At −2.0043 on sector 10 the band is occupied for the 24 best of 18 480 contours (poles at 1.021 e^(−0.075i),
  1.026 e^(−0.127i), 0.954 e^(−0.065i)), but 7.11's (0.7, −0.25, 1.08, −0.06), off the grid of that run (legs in steps
  of 0.1 rad, outer arcs 0.04), has a clear band at 0.015 at −2.0104 with the same root (step 9×10⁻¹⁴); a grid of 0.05
  and 0.02 stops at the same point, so the ranking by cell clearance (conservative; 24 tried) misses it. A detour in x
  (out by 0.5, 0.08 rad along, back) was then tried; its return stopped at |x| = 12.4. Sector 14 fails at −0.5401,
  −0.5422, −0.5463. `go --mutate=band` on sector 10 from −2.273 fails at −2.0895, the stall of 7.11 (2 halvings of 243
  s); the run with the rule passed it.
- **Checks.** Junction 8|9: F±₃ 6.5×10⁻¹², S₁ 6.2×10⁻⁹ (bars 10⁻⁶, 10⁻²; `--mutate=swap` exit 1). Junction 15|0 (arc end
  at 2π against 7.9's ray end): F±₃ 5.3×10⁻¹⁰, S₁ 7.9×10⁻⁴. The middle (10 to 14) is missing, so the winding of the
  whole circle is not closed or refuted and no branch point can be named; at x = −12, F₋₃/A = conj(F₃/A) to 2.5×10⁻¹⁴.
  Two contours of different clearance at one point of each of 8, 9, 10, 14, 15 (clearances 0.054 and 0.040; −0.000 and
  −0.031; −0.021 and −0.011; 0.024 and 0.042; 0.129 and 0.140) give the root to 1.9×10⁻¹³, 5.3×10⁻¹³, 1.6×10⁻¹⁴,
  8.1×10⁻¹², 6.4×10⁻¹³. For sector 10 that point is off the circle, on the detour (|x| = 12.5, arg −1.962). On the
  circle at −2.0104 the second contour is 7.11's (step 9×10⁻¹⁴), while the nearest contour of the family with a clear
  band, (0.6, −0.6, 1.14, −0.02), gives another root (step 8×10⁻², `twocont` exit 1): a pole lies between them. So a
  clear band alone does not make two contours equal, and the Newton step decides. Known points: x = −12 F 7.5×10⁻¹¹, S₁
  1.7×10⁻¹⁰; x = 12 F 1.2×10⁻⁹, S₁ 3.1×10⁻³ (fit spread 3×10⁻²); 12e^(−0.393i) identical to the bit (a deterministic
  rerun, not independent); 12e^(−iπ/4) not reached. Mirror: at 3 points of sector 8 the mirrored guess (F₃, F₋₃ → conj
  F₋₃, conj F₃ at conj x) is a root to 2×10⁻¹⁶ and S₁(conj x) = conj S₋₁(x) to 6×10⁻¹³ (`--mutate=noswap` exit 1), so
  the equations give the upper half; it was applied to the points read only.
- **The number.** 143 lower-half points at |x| = 12 (286 with the mirror), 48 (55) resolved to 10 %: sup |S₁| = 4.8×10⁵
  at −0.538 (forecast 9.2×10⁵ at −0.78, not reached); sup |G| = 1.65 over the resolved, against 68 allowed (K = 22,
  7.3). The Cauchy bound sup |S₁|/12^k on σ_k, with that sup (not a bound: the circle is incomplete), against the
  measured σ_k: 1.9 and 6.2×10⁻³ at k = 5; 7.8×10⁻⁶ and 4.6×10⁻⁷ at 10; 8.7×10⁻¹⁹ and 9.1×10⁻²⁰ at 22. On the resolved
  points |G| is 1.25 of the 22-term series (median; 0.89 to 2.8 from the 10th to the 90th percentile).
- **S₁'s accuracy.** Resolved to 10 %: 0 of 33 on 8, 0 of 33 on 9, 0 of 28 on 10, 14 of 14 on 14, 34 of 35 on 15.
  Between −3.14 and −2.0 the late-order read is 10 to 20 times its spread (|S₁| ∼ 10⁻⁵ to 30); its |G| up to 318 is not
  a measurement (median 50 times the series). Double precision overflows at J = 2200 and fits with P > 3 are unstable.
  What would resolve it: late orders in multiprecision beyond J = 1500, and S₋₁'s amplitude fitted jointly to fix the
  j^(−2iω) family.
- **Forecast** (`forecast.md`): sup |S₁| 7.3×10⁵ at −0.78 (not reached); 4 of 8 lower sectors need a moved contour (one
  switched, one detour tried, 3 not run); 1.8 h for the lower half (not met: 5 sectors in 2.5 h); upper half by symmetry
  (yes); both poles (yes); mutations fail (yes); the winding closes (its ends do, the middle was not run).
- **Resume**, from `solver/inner_stokes/`, RAW the raw clone: `python3 complex_amp_sector.py go 12 16 10
  RAW/I363-circle2-sprite/R12K16/sector_R12_K16_10.jsonl` (goes 0.15 rad further out first), likewise 14 with `--rev`;
  11 from 10's end with `--seed=RAW/…/sector_R12_K16_10.jsonl`, 12 from 11, 13 from 14 (`--rev --seed`); then `join 12
  16 RAW/I363-circle2-sprite/R12K16 --sectors=8,…,15 --wrap=RAW/I363-r12-sprite/R12K16/sector_R12_K16_0.jsonl
  --mirror=4`.

### 7.13 The contour tried by band, the predictor, and the circle |x| = 12 to arg −1.55 and from −0.54 (#363, 2026-12-23)

*Numerical evidence* only, at M = 3 and ω∞; no certificate. Code `solver/inner_stokes/complex_amp_sector.py` (no change
to `complex_amp_cells.py`); numbers in `data/complex_amp_sector_*.csv`, `complex_amp_r1test.csv`,
`complex_amp_stall.csv`, `complex_amp_twocont.csv`; raw records in `I363-circle3-sprite/` of the raw-data repository.
Angles in radians, clearances in units of r₁.

**Verdict. The circle |x| = 12 was not closed: sectors 8 to 11, 14 and 15 are whole, 12 reaches −1.5463 (of −1.178) and
13 was not run.** The stop of 7.12 at −2.0043 was the choice, not a wall: the new rule takes 7.11's contour there and
sector 10 finishes. The stop of sector 14 at −0.54 was the predictor, not noise and not a branch point. Sector 12's end
at −1.5515 was the step length, not a wall: with short steps it goes on to −1.5463, and no further yet. Resolved to 10
%: 90 of 282 lower-half points; over those sup |S₁| = 7.08×10⁵ at arg −0.691 and sup |G| = 2.74, against 68 allowed.
That is not sup over the circle.
Walked further since, and still open (7.14, 7.15).

- **The rule** (`choose`). Order: the contour in use, small moves of it (each of p₀, b₁, R_b, b₂ by one and two grid
  steps), 7.11's contour, then the family nearest first; the family is limited to cell clearance ≥ 0, and when none has
  it, to ≥ −0.04 best first. Each candidate is tested by its band (1 s), within 400 s, and by the Newton step from the
  accepted root (< 10⁻⁷). At −2.0104: 135 s of cells, 7.11's contour is the 14th candidate (46 s), clear at 0.025, root
  moved 3.2×10⁻¹¹; sector 10 ends at −1.9635 (391 s, 1 switch). `go --mutate=oldrule` (24 best by clearance, 7.12's
  rule) stops at −2.0020 with "no contour of the family qualifies", all 24 occupied, exit 1.
- **Sector 11** (from 10, 41 records, 3 switches). At −1.7561 no contour of the family has clearance ≥ 0 (45 occupied
  cells); the wider search finds (0.7, −0.25, 1.2, 0) as the 123rd of 66 167 (360 s), then one move to (0.7, −0.3, 1.2,
  0). A point costs 24 to 249 s up to arg −1.77 and 71 to 413 s after it (605 s with the wider search). It ends at −π/2.
- **Sector 14 at −0.54** (`stall`, `complex_amp_stall.csv`). From the last record the 7.12 run predicted by the tangent
  at its last point only (the stored du/dx of the other records was not used). Hermite from the stored du: Newton
  converges in 1 iteration, first step 4.9×10⁻⁶, exit 0. The tangent (`--mutate=tangent`): first step 6.2×10⁻⁴, it stops
  at 2.7×10⁻⁴, exit 1. Not noise (F at rtol 10⁻¹² against 10⁻¹³ is a step of 7.5×10⁻¹⁵), not the condition (7.3×10⁴
  against 5.0×10⁵ where it converges); the lower band is occupied at the iterate (mismatch 2.1) and clear at the root: a
  trial 6×10⁻⁴ away is across a pole. S₁ moves by 9×10⁻² of itself from the step not taken (fit spread 1.2), so that
  stop is unread, not wrong.
- **A second stop, −0.5497**, with the Hermite predictor, steps 0.04: start step 7.7×10⁻⁴, trial 0.24, 820 s lost. The
  predicted point's lower band is occupied; choosing there (`go`, after a failed attempt) took (0.9, 0, 1, 0), and the
  matching radius 0.9 r₁ was set at the same time, so the two are not separated. At −0.5463 the cells give a pole at
  0.034 r₁ from ξ = r₁, the end of the contour (`s14_poles.csv`). The sector then ran to −π/4 in about 1 h of 46 to 65 s
  a point, step 0.012 to 0.04 (the predictor's error rose to 10⁻³ near −0.76): 104 records, 4 failed steps.
- **Sector 12 at −1.5515** (`complex_amp_restart.py`, raw `I363-s12-mac/`). The walk had two failed steps there, to
  −1.5505 and −1.5484, both begun at earlier points; it then reached −1.5515, where its log ends after an accepted
  point, with no reason recorded; the next run changed the matching radius. At both failed targets the predicted point
  puts the last leg of the lower contour across an occupied band, with the nearest pole found 0.006 and 0.003 r₁ from
  it. Arc steps of 0.0125 reach the same two targets on the same contour and matching radius, with the bands clear:

  | target | first Newton step, old guess | old guess's error | first Newton step, short step |
  |---|---|---|---|
  | −1.5505 | 4.4 | 9.2×10⁻⁶ | 5.0×10⁻⁶ |
  | −1.5484 | 0.51 | 3.2×10⁻⁶ | 3.8×10⁻⁷ |

  So a guess wrong by 3×10⁻⁶ already puts the lower band near a pole here (no pole was tracked across the contour),
  while the walk aims at 2×10⁻⁵ (`GOAL`): the rest of the sector needs short steps. From −1.5463 a step of 0.03 still
  passes (first Newton step 1.6×10⁻⁴), 0.05 does not (6.7×10⁻³) and 0.1 puts the lower band on an occupied cell (6.4).
  Five more points were accepted, to −1.5463 (condition 6×10⁷, no sign of a fold up to there). The fit spread of S₁ is
  2.4 times |S₁| at each of them, so they add nothing to the bound. The tangent alone (`--mutate=tangent`) fails from
  the old end −1.5515 at an arc step of 0.02 (first Newton step 0.55, exit 1), where Hermite passes (6.0×10⁻⁵).
- **The matching radius** (`r1test`, `complex_amp_r1test.csv`; 0.9 r₁, same contour, bands clear): F_{±3} move by
  7.6×10⁻⁷ (sector 15, 7.75 e^(−0.39i); S₁ by 3×10⁻⁴, fit spread 5×10⁻³) and 1.7×10⁻⁶ (|x| = 12, arg −0.31; 1×10⁻³,
  3×10⁻²), but by 9.7×10⁻⁴ (sector 8, x = −10.5; 1×10⁻², 7×10⁻²) and 5.8×10⁻³ (sector 9, arg −2.75; 0.31, fit spread 6).
  So r₁ is a free choice only where Re x > 7 (1.7×10⁻⁶ is above the bar 10⁻⁶ of the junctions); `--mutate=other` exit 1.
  Used on sector 14 only. On sector 12 (arg −1.5515, Re x ≈ 0.2) the record is not a root at 0.9 r₁ (step 5.7×10⁻²): not
  usable there.
- **Checks.** Junctions 8|9 6.5×10⁻¹² (S₁ 6.2×10⁻⁹) and 15|0 5.3×10⁻¹⁰ (7.9×10⁻⁴) are independent; 9|10, 10|11, 11|12,
  14|15 hold by construction; 12|13 and 13|14 were not made, so the winding is not closed or refuted. At x = −12 F₋₃/A =
  conj(F₃/A) to 2.5×10⁻¹⁴. Second contour (`twocont`, root to its Newton step): 10: 1.1×10⁻¹³ (clearances 0.001,
  −0.021); 11: 2.1×10⁻¹⁰ (−0.012, −0.031); 14: 3.9×10⁻⁹ (0.073, 0.023); 12: not run. `twocont` on sector 10's record −8
  (a detour record, |x| = 12.1) finds no B of the same root: its nearer B has a clear band and a root 8×10⁻² away, a
  pole between the two; the record of the old checks is −1 (7.12). `meet --mutate=swap` exit 1.
- **S₁.** Resolved to 10 %: 0 of 33, 33, 33, 34, 10 on sectors 8 to 12; 56 of 104 on 14; 34 of 35 on 15. The read stays
  unresolved from −3.14 to −1.55, where the forecast puts sup |G| = 17.6 by the mirror: that is the open part. |G| is
  0.74, 0.89 and 1.76 times the 22-term series (10th, 50th, 90th percentile, 97 resolved with the mirror). The Cauchy
  bound from the lower half's sup |S₁| = 7.3×10⁵ (not a bound: the circle is incomplete): 2.9 and 6.2×10⁻³ (measured) at
  k = 5; 1.2×10⁻⁵ and 4.6×10⁻⁷ at 10; 1.3×10⁻¹⁸ and 9.1×10⁻²⁰ at 22.
- **Forecast** (`forecast.md`): the rule passes −2.0043 and the old one stops (yes); r₁ → 0.9 r₁ fails on the left
  (yes); sector 14 passes −0.54 (yes, the cause was the predictor, not the 60 % noise or condition); sectors 11 (yes),
  12, 13 (no); max |S₁| 7.2×10⁵ at −0.78 (7.3×10⁵ at −0.750, fit spread 0.13: not resolved; 7.08×10⁵ at −0.691 is).

### 7.14 The circle |x| = 12 walked from both sides to a gap of 0.10 rad (#363, 2026-12-23)

*Numerical evidence* only, at M = 3 and ω∞. Raw records in `I363-close12-sprite/`; the tables are those of 7.13, now
with 510 lower-half points. The gap is tried again from both sides in 7.15.

**Verdict. The circle is still open.** Sector 12 reaches arg x = −1.41704. Sector 13, run
backwards from sector 14, reaches −1.31709. The junction 12|13 was not run, so the winding of F_{±3}/A round the circle
is not measured. At sector 12's last pace the gap is about 8.5 h of walking, if that pace holds.

| walk | new points | failed steps | arg x, from and to | cost at the end |
|---|---|---|---|---|
| sector 12, forward | 115 | 35 | −1.54632, −1.41704 | 85 h per radian, steps of 0.006 to 0.015 |
| sector 13, backward | 162 | 35 | −0.78540, −1.31709 | 11 h per radian, 6 between obstructions |

- **What the points say.** 100 of the 510 are resolved to 10 %. Over them sup |S₁| is unchanged, 7.08×10⁵ at arg −0.691,
  and sup |G| rises from 2.74 to 5.30, against 68 allowed. The gap and the unresolved points are not covered.
- **The winding, read across the gap.** With the smallest phase step over the gap, F₃/A and F₋₃/A each turn once, not
  the forecast 0. This is no result: the step of F₋₃/A over the gap, 0.64 rad, is above the bar of 0.5 in
  `complex_amp_winding.py`, and the two ends use different matching radii. A planted turn is found, and a wider gap or a
  mirror without its swap fails.
- **The matching radius must be constant along a walk** (`go --r1const`). r1_of(x) is a staircase in Re x. Each step
  moves F₋₃ by about 4×10⁻⁴, which the stored du/dx does not carry, so the Hermite guess is off by 10⁻³ and steps over
  0.009 fail. With one radius, 0.22041, the guess is good to 10⁻⁷ at a step of 0.05.
- **Two speedups.** Newton's step along the weak direction wanders: with its cap at 10⁻⁵ instead of 0.3 (`--cap`) it
  finds the same root to 7×10⁻¹¹ in 5 iterations instead of 14. The two lateral sums on two processes (`--par2`) take 39
  to 44% less time, bit for bit.
- **Where sector 13 is blocked.** At arg −1.1692, −1.2765 and −1.3171 no contour of the family has a clear band. The
  first two took a detour of 40 to 60 min each, the first out to |x| = 12.39.
- **Reproducibility.** The lower half of the tables comes back bit for bit. The mirrored half is refitted, and with one
  BLAS thread it changes by up to 2×10⁻¹¹ of itself.

### 7.15 The gap of |x| = 12 tried from both sides: not bridged (#363, 2026-12-23)

*Numerical evidence* only, at M = 3 and ω∞. Code `solver/inner_stokes/complex_amp_bridge.py`, raw records
`I363-bridge-sprite/`.

**Verdict. The gap, arg x from −1.41704 to −1.31709, was not bridged.** No point inside it was accepted, so the junction
12|13 and the winding of F_{±3}/A are still not measured.

- **The two sides cannot share a matching radius.** Sector 12 is tied to r₁ = 0.2: a ramp away from it does not converge
  at any step tried. Sector 13 ramps down from 0.22041 and stops at 0.2163, 0.2141 and 0.2129 (records 167, 155 and
  159), where no contour of the family keeps the root with a clear band.
- **Interpolation works on known stretches and fails on this one.** With 10 records on each side, a rational
  interpolant (AAA) bridges a hidden stretch of 0.10 rad to a median error of 2×10⁻⁶. A Hermite polynomial through 5
  records on each side bridges 0.03 rad to 10⁻⁷. The same test with F₋₃ turned by 0.01 fails (`hidden --mutate=rot`).
  In the real gap the errors are 6×10⁻⁵ at 0.005 rad and 2×10⁻³ at 0.02 rad, and at the middle the two interpolants
  differ by 100% in F₋₃.
- **Both fronts are walls.** From sector 12 steps of 0.003 fail, because a pole crosses the contour. From sector 13 no
  contour has a clear band and the same root 0.0015 further on.
- **The winding read through an interpolant is +1** for both F₃/A and F₋₃/A, against the forecast 0. That is a reading
  of the interpolant and no measurement. If it were right, each function would have one zero inside the disc.
