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

Written 2026-12-22 by Claude (Anthropic) under Nathan Moinvaziri's direction; not reviewed. *Numerical evidence* only:
no certificate, no proof. M = 3 and 5 are Galerkin truncations of the inner problem; the stored σ_k are for all
harmonics.

### 7.0 Verdict

**S₁ exists, is single-valued and is a holomorphic function of x = A² on |x| ≤ 5. It is not shown at |x| ≥ 10, and the
Cauchy route needs |x| ≥ 15. Nothing was seen that closes the route, and the computation does not reach where it is
needed.**

- **Closes: R = 2 and R = 5, full loops of 128 grid points** (132 and 139 records, none failed). After the loop S₁
  returns to its start value to 4×10⁻¹⁰ (R = 2) and 5×10⁻¹⁰ (R = 5), and the tuned F_{±3} to 4×10⁻¹² and 7×10⁻¹⁴
  (relative). The winding number of S₁ about 0 is 0 on both, as it must be with its first zero at x₀ = 7.397. At M = 3,
  sup\|S₁\| = 6.286 (R = 2) and 127.3 (R = 5), against 6.290 and 129.6 forecast from the 22 stored σ_k (7.3), at the arc
  where the forecast put it (arg x = −0.74 and −0.83 rad against −0.72 and −0.82).
- **The Cauchy coefficients on the circle are the stored σ_k up to M = 3's truncation.** The 128-point discrete Cauchy
  integral of S₁ gives σ₀…σ₃ to 3×10⁻⁶, 2×10⁻⁶, 2×10⁻⁵ and 5×10⁻⁵ (R = 2), and its deviations from σ_k at k ≥ 5 are the
  same on R = 2 and R = 5 to two digits (7.4): they are the truncation, not noise.
- **Where it stops: the tuning, in double precision, at \|x\| ≈ 8 to 10.** The tuned F₃ is a root of S₃ = 0 whose
  leverage on S₁ is κ = \|d ln S₁/d ln F₃\| = 9×10³ at x = 3.8, 3×10⁴ at x = 5 and 1×10⁶ at x = 7.6 to 10.6 on the real
  axis (7.5). A Newton solve then has to start within roughly 1/κ of the root; the largest step in x it tolerates falls
  from 0.25 at R = 5 to about 0.1 at x ≈ 10, and a step that moves F₃ by more than 3×10⁻³ from its extrapolation has
  landed on another root (seen twice, 7.5). At R = 10 the real axis was tuned to x = 10 (ρ ≈ 10⁻¹⁰) and the circle only
  to arg x = 0.196 (3 % of it) in the time given; at R = 15 the real axis was tuned to x = 11.25 (ρ ≤ 10⁻⁹), and the
  next point, x = 11.89, came out at ρ = 3×10⁻⁷ with T and the late-order S₁ about 10³ times larger than at 11.25 (the
  fit spread of S₁ there exceeds its value): another root, not used. The stop rule (more than 8 halvings in a row) did
  not fire in either run; both were stopped at the time cap. No pole of the inner solution, no fold of the tuning and no
  branch point appeared on any path that was followed. That is no evidence for the route past R = 5 either.
- **Is the bound small enough?** Only a circle with R > x₀ gives a tail bound, and for the G form the allowed sup\|G\|
  is tiny at R = 10 and ample at R = 15 (7.3). K = 22 at R = 10 allows sup\|G\| ≤ 0.70 for the budget of D_entire.md §3
  at radius 0.01, and the 22-term series says 8.9. At R = 15 it allows 1.5×10⁴ (K = 22) or 13 (K = 12), the 22-term
  series says 73 (unconverged). So the route has numerical margin at R ≥ 15 with K = 22, and none at R = 10. That circle
  was not reached.
- **What a proof would need.** See 7.6. The first thing is the circle at R = 15, with the tuning carried in
  double-double or better (κρ ≲ 10⁻³ with κ ≈ 10⁸ needs ρ ≲ 10⁻¹¹, at or below what the double-precision lateral
  integration delivered, 10⁻¹¹ to 10⁻⁹).

### 7.1 What was run

`solver/inner_stokes/complex_amp.py` solves the inner problem of `inner_np.py` at complex A, holomorphically: F = A sin
θ + Σ F_ν e^{iνθ} with F_{±1} = ±A/(2i) and every F_ν, F_{−ν} (|ν| ≥ 3) an independent unknown. No conjugate or absolute
value enters. Three places in `inner_np.py` had one: the lower lateral sum (conj of the upper one at real F, here
integrated on its own ray, arg ξ = −3π/8, from its own series data), ⟨F²⟩ (Σ|F_μ|² there, Σ F_μ F_{−μ} here) and the
real part of the de-mixing phase Π. Tuning is S_ν = 0 for ν = ±3, …, ±M. M = 3 has unknowns F_{±3} (one 2 × 2 complex
Newton, full Jacobian); M = 5 adds F_{±5}, solved inside every level-3 evaluation. All runs are at ω = ω∞ (the node of
the stored σ_k), ξ₁ = 0.2 (pushed out to 0.35 where Re x is large, since the jump is ~ ξ₁^{Re x} e^{−1/(2ξ₁²)} S).

Two facts the task did not have, both found on the way:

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

`python3 complex_amp.py --M=3 check` (exit 0, about 2 min), reruns with `--mutate=NAME` (each exit 1):

| check | result | bar | mutation, and what it gives |
|---|---|---|---|
| 1 real A = `nested.py` (r₁, F₃, F₋₃ = conj F₃ at A = 2, ω∞) | 9.3×10⁻¹¹ | 10⁻⁹ | `norm` (drops ξ^{−2⟨F²⟩}): 1.0, FAIL |
| 2 Cauchy–Riemann at x = 1.6 + 0.9i (central quotients along real and imaginary x, h = 0.01) | 6.3×10⁻⁵ | 10⁻³ | `conj` (y⁻ = conj y⁺₋μ): 0.82, FAIL; `abs` (⟨F²⟩ = Σ\|F_μ\|²): 1.7, FAIL |
| 3 S₁ (late-order read) against Σσ_k x^k at x = 1, i, −1, e^{iπ/3} | 4.2×10⁻⁵ | 10⁻³ | `hshift` (h = 0.9⟨F²⟩/2 in the late-order normalization): 0.52, FAIL; `conj`: 26, FAIL |

`conj` passes check 1 (it is exact at real F) and fails 2 and 3, as it must. `norm` passes 2 and 3: a factor in the
normalization stays holomorphic and does not move the zeros. The 4.2×10⁻⁵ of check 3 is M = 3's truncation plus the fit
spread; the M = 3 truncation is read off the circles in 7.4.

### 7.3 The forecast, and what the circles allow

Committed before any complex-amplitude solve (commit 906bc820, `complex_amp_forecast.py`,
`data/complex_amp_forecast.csv`): sup\|S₁\| on \|x\| = R from the 22 stored σ_k (σ₀…σ₂₂ at ω∞, `scan45J1250`, the file
`entire_cert.py` reads for K = 22), and the same for G = e^{−κ̄x}S₁, κ̄ = 0.893 + 0.550i (D_entire.md §2).

| R | forecast sup\|S₁\| (22-term sum; with the ratio law past k = 22) | at arg x | measured (M = 3, late order) | at arg x | sup\|G\| forecast | allowed sup\|G\|, K = 12, 22 (ε = 2.6×10⁻³) |
|---|---|---|---|---|---|---|
| 2 | 6.290 (6.290) | −0.716 | 6.2856 | −0.736 | 1.32 | no tail (R < x₀) |
| 5 | 129.6 (129.6) | −0.817 | 127.34 | −0.834 | 2.26 | no tail (R < x₀) |
| 10 | 6.3×10⁴ (6.4×10⁴) | −0.79 | not reached | | 8.9 | 0.034, 0.70 |
| 15 | 4.4×10⁷ (9.1×10⁷), not converged | −0.77 | not reached | | 73, not converged | 13, 1.5×10⁴ |
| 20 | 1.2×10¹⁰ (2.4×10¹¹), not converged | −0.76 | not reached | | 7×10³, not converged | 680, 1.4×10⁷ |

The measured/forecast ratios are 0.9993 (R = 2) and 0.983 (R = 5): M = 3's truncation at \|x\| = 5 is 1.7 % (7.4). The
forecast's G column at R ≥ 10 is a sum of 22 terms that has not converged at R ≥ 15; its ratio-law extension blows up
(10¹⁰ at R = 15) because the extended σ_k enter G with e^{−κ̄x} and cancel badly, so it is not used. "Allowed" is
M(x₀/R)^{K+1}/(1 − x₀/R) ≤ 2.6×10⁻³ (a box of radius 0.01 in D_entire.md §3; ten times less for radius 10⁻³) solved for
M. So the circle must have R ≥ 13 or so for K = 22 and R ≥ 20 for K = 12, and its sup\|G\| must lie below the allowed
value.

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
`complex_amp.py --M=5 check5` was not completed, see 7.7). S₁ against Σσ_k x^k at x = 1 and x = i, relative: M = 3:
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
- **Digits.** S₁ is good to κρ. With ρ ≳ 10⁻¹⁰ in double precision, κρ reaches 10⁻⁴ at x = 10 and 1 at κ ≈ 10¹⁰, and the
  Newton solve has to start within roughly 1/κ of the root. Beyond about x = 10 the continuation was first run with a
  diagonal Jacobian and a floor rule, which stalled at ρ = 3×10⁻⁷ (κρ ≈ 1) on the arc 0.3 ≤ arg x ≤ 0.55 of R = 10. A
  full 2 × 2 Jacobian removes that stall (one point re-solved from ρ = 3×10⁻⁷ to 9×10⁻¹³), so that wall was the
  solver's, not the problem's. Runs made before it, and the runs that were stopped, are in the raw folder noted in 7.8;
  none of their numbers is quoted here.
- **Another root.** T (the finite-ξ₁ jump) jumped by 10³ to 10⁴ in one step, with ρ at its usual size, at x = 11.9 (R =
  15, twice, with and without the 3×10⁻³ guard on F_ν) and at arg x = 0.2 (R = 10, before the guard). That is another
  root of S₃ = S₋₃ = 0, not a continuation. The guard rejects the larger moves of F₃ and not this one, which moves F₃ by
  less than 3×10⁻³: with κ ≈ 10⁶ a relative move of 10⁻³ in F₃ is enough. A guard on S₁ itself (late-order read, 0.5 s)
  would catch it and was not added. The values of T beyond x = 11.25 on the real axis are therefore not to be used.
- R = 10: 33 records, the real axis to x = 10 and the circle to arg x = 0.196 (ρ 2×10⁻¹¹ to 8×10⁻¹⁰, 19 halvings in all,
  37 residuals at the worst point, 52 s); T (the finite-ξ₁ jump) has a smooth minimum of 110 at arg x = 0.147, from 2310
  at x = 10, and is 879 at 0.196. R = 15: 30 records, the real axis to x = 11.25 (ρ ≤ 10⁻⁹), then the unresolved point
  at 11.89 above. Neither run reached the stop rule; both were stopped at the time cap (about 25 minutes each).

Nothing here is a pole of the inner solution crossing the path, a fold of the tuning (Newton converged on every accepted
point; the singular values of the full Jacobian were not recorded) or a branch point (both circles closed). "Lost
digits" is the only mechanism that was seen, at \|x\| ≈ 10. It is a statement about double precision, and about the
Newton basin, not about S₁.

### 7.6 What a proof would need

1. **The circle at R ≥ 15 (K = 22) first, as numerics.** Carry the tuning in double-double (`hp/`'s kernel is for
   another problem; the lateral integrator here is `inner_np.py`'s DOP853, which has no multi-precision version except
   `inner_mp.py`, much slower) or in python-flint with a Taylor integrator, so that ρ ≈ 10⁻¹⁵ and κρ stays small. κ was
   about 10⁶ over x = 7.6 to 10.6 on the real axis; its size at 15 is not measured, and 10⁸ to 10⁹ is a guess. Then step
   in x by 0.05 to 0.1, about 1000 to 2000 tuned points for R = 15, and read sup\|G\|.
2. **Then the proof.** A validated version of this computation: the tuned family F_{±3}(x) (and the higher F_ν, for M =
   ∞ an infinite system, so the harmonic tail of PROOF.md gap (b) comes back in another form) certified along |x| = R,
   with S₁ and hence G bounded on the circle. By D_entire.md §4 and AGENTS.md ("certify Taylor discs at points"), a disc
   of radius r around each point is a validated lateral integration over a complex 2-dimensional parameter set (F₃, F₋₃)
   × x, with the inner ODE integrated on both rays; the discs must overlap, so about 2πR/r of them. At r ≈ 0.1 (the step
   the Newton basin allows near x = 10), R = 15 needs about 10³ discs, each at ≥ 100 bits. That is a guess from widths,
   not a measured cost.
3. **Whether it is worth it.** For K = 22 and R = 15 the margin is 200 (allowed 1.5×10⁴ against 73 forecast); for
   K = 12 it is 0.2. The first place to look is therefore sup\|G\| on \|x\| = 15, and that needs item 1.

### 7.7 What was not done, and what the notes got wrong

- `complex_amp.py --M=5 check5` (M = 5 against `hier.py`'s A = 2.72 result, F₃/F₁ = 0.054859 + 0.005407i) did not finish
  in 25 minutes: the M = 5 nested solve is slow at a cold start (57 residuals at x = 1, 179 at x = i). It was stopped.
  The only M = 5 numbers are the four at \|x\| = 1 in 7.4.
- No M = 5 circle, no ω ≠ ω∞, no R = 15 or 20 circle, no tuned F₃-sensitivity beyond the arcs listed in the arcs CSV.
- **Correction to the task's premise.** "S₁ agrees with Σσ_k x^k to the truncation of M" holds for the late-order S₁
  (7.1), not for r₁ at ξ₁ = 0.2, which is the quantity `full_M.py`, `nested.py` and `hier.py` print as r_1 and which
  differs from it by 27 % at x = 1.
- **Correction to the plan.** S₁(x̄) ≠ conj S₁(x): the σ_k are complex. A half circle plus reflection does not give the
  lower half; the partner S₋₁ does, and complex_amp_circles.py uses it.
- `inner_np.residual_demixed` and `hier.demixed_multi` use Σ|F_μ|², `.real` and conj(y⁺₋μ); they are right at real F and
  must not be used at complex amplitude. (Not edited.)
- D_entire.md §4 item 2 says R ≈ 15 to 20 with K = 12 gives a tail of about 2×10⁻³ for G. With the allowed-M column of
  7.3 that needs sup\|G\| ≤ 13 at R = 15 and 680 at R = 20; the 22-term forecast gives 73 and 7×10³, so K = 12 does not
  reach it and K = 22 does. (A reading of the note, not an error in it.)

### 7.8 Reproduce

From `solver/inner_stokes/`, all `nice -n 10`, at most 4 processes:

```
python3 complex_amp.py --M=3 check                                   # about 2 min; exit 0
python3 complex_amp.py --M=3 --mutate=conj check                     # each of conj, abs, norm, hshift: exit 1
python3 complex_amp_forecast.py                                      # data/complex_amp_forecast.csv, seconds
python3 complex_amp.py --M=3 circle 2 128 --out=DIR/circle_M3_R2_N128.jsonl     # 10 min; R = 5: 25 min
python3 complex_amp_circles.py M=3 R=2,5 --procs=1 DIR               # data/complex_amp_circles.csv, 10 min
python3 complex_amp_sens.py arcs DIR ../../data/complex_amp_arcs.csv 4          # data/complex_amp_arcs.csv
```

DIR is a folder of the raw-data repository (`choptuik-large-d-raw`, one task folder); the records of this run
(`circle_M3_R*_N*.jsonl`, the logs and the discarded earlier runs) are in `~/out363c/raw/` on the sprite that ran them
and have to be copied there. Times are for one process of the sprite (8 cores, shared).

A log cited here as `logs/<name>.log` that is not in `solver/proof/logs/` is in the raw-data repository
(choptuik-large-d-raw) as `I1318-moved/solver/proof/logs/<name>.log`.
