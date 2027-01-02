# Does what a reversal leaves behind fix the center's course? The rest as an initial value problem (#1326)

Notation of [REST_GAIN_REVIEW.md](REST_GAIN_REVIEW.md): n = D − 2, s = √(D − 1), σ = √2 |φ|, T the proper time left at
the center, τ = −ln T, F = dσ/dτ there, z = ln(r/T), w± = r(Π ± Φ), h half a period. ω = dσ/dT, and **l = (dω/dT)^(−1/2)
at a reversal,** the core's own unit. The *share* is the time since the last reversal over h. All numbers are computed,
D 4 unless said. **Verdict:**

1. **Yes, by the equations.** The ingoing wave on one light ray at the share 0.15 gives F until 0.6 within 2×10⁻⁴.
2. **No, as a cause that could be known.** A small change of that wave grows by 150, 2×10³, 3×10⁴ and 7×10⁵ until 0.6 in
   solutions 3 to 6.
3. **The edge relation F′ = (w₊ − W)/W₁ with a linear wave outside fails,** 3 % off at 0.17 to 0.27.
4. **In units of l all solutions leave the reversal on nearly one course.** F differs because it contains the time left,
   which the rest that follows sets.
5. **Kol's reversal and the arriving course do not give that course.** A black hole forms at the shell instead. The loop
   is not closed.

![Top left: F of solution 4 from one light ray. Top right: growth of a small change. Bottom: the centers of solutions 3 to 6 in the core's own units](../solver/newmath/center_initial.svg)

## 1. The data and the edge (*by hand*)

- **One function.** On an outgoing light ray w₊ is free, from the center to the light cone. The outgoing wave follows,
  since the center is regular.
- **Edge relation.** For a change e^(λτ) of F, w₊ at the depth z changes by W_F + W₁λ + W₂λ² + … The first order is the
  relation. W and W₁ agree with CENTER_BALANCE.md (branch wip/i1326-center-balance) at r = 1.8 T. There, at F = 2, W₁ =
  −0.027 and W₂ = −0.020, so it is good only for courses slower than 1.3 per unit of τ. It depends on the place: W₁ is
  zero near r = 2.7 T, so the relation holds only inside.
- **The last reversal is no mirror.** Seen from the rest after it, its line σ = (d + ln r)/s, d = nh/2, runs outward at
  √(D−1) times the speed of light. Nothing that leaves the center can reach it.

## 2. Where the ingoing wave comes from

Of w₊ − 1 at r = 1.8 T the part that comes straight from the surface at 0.15 is −0.66, −0.49, −0.20, −0.04 and 0.02 at
the shares 0.2, 0.25, 0.3, 0.35 and 0.4 in solution 4. In solution 6 it is −0.80, −0.10, 0.06, 0.04 and 0.01. So after
0.35 more than 95 % of the incoming wave is the core's own, thrown back by the static field everywhere between core and
cone. The tail of the last reversal is 1.5×10⁻⁵ at the core at 0.15 (CENTER_BALANCE.md) and falls.

## 3. F from one ray

Share at which F is 3 % off, start at 0.15. The pair gives the same within 0.002 with 40 and 28 points.

| D, solution | whole equations, largest miss until 0.6 | straight line in artanh(1/F), largest miss | no free wave: core of rate F, 1/β | linear wave, edge at 1.35 T, 1.8 T | whole equations outside the edge |
|---|---|---|---|---|---|
| 4, 3 | 2×10⁻⁶ | 8.9 % | 0.162, 0.195 | 0.170, 0.165 | 0.277, 0.168 |
| 4, 4 | 2×10⁻⁵ | 10.1 % | 0.169, 0.218 | 0.182, 0.249 | 0.230, 0.215 |
| 4, 5 | 4×10⁻⁵ | 2.7 % | 0.166, 0.248 | 0.177, 0.199 | 0.230, 0.234 |
| 4, 6 | 2×10⁻⁴ | 1.3 % | 0.161, 0.194 | 0.167, 0.176 | 0.210, 0.198 |
| 5, 5 | 2×10⁻⁶ | 7.3 % | 0.167, 0.199 | 0.271, 0.263 | 0.235, 0.243 |
| 5, 6 | 8×10⁻⁶ | 1.7 % | 0.173, 0.201 | 0.258, 0.238 | 0.223, 0.219 |

- **What the pass means.** `center_exact.py` made the rays from the center's whole course, so the table tests the
  programs. From the stored states of solutions 3 and 4, which do not use the course, F comes out within 10⁻⁸ and 6×10⁻⁸
  at 0.6 (run once, no command here).
- **Where the pair fails.** First at the relation: at 0.15 in solution 3 it gives F′ = −0.55 and −0.28 at the two edges,
  solved −1.20, since W₂F″ is as large as W₁F′. Then the miss grows as in section 4.

## 4. Why small changes decide

Nearly one shape grows: the largest singular value from w₊ to F is 5 to 200 times the next. Its rate is 2.4 to 2.7 per
unit of τ at the share 0.55. The tail of the next reversal grows at 2sF − 2, 3.2 to 3.4 there, and at 2(s − 1) = 1.46 on
the light cone. So it is not the small part that grows on the cone. The edge of the core's spectrum, n/2 + √((2n −
n²/4)(F² − 1)), is 2.9 to 3.1. Which formula gives the rate is open.

## 5. One course in the core's own units

| solution | ω·l at 1 l after the reversal | 2 l | 3 l | 4 l | 5 l | T at the reversal | mass of the core at the reversal | 2 l after |
|---|---|---|---|---|---|---|---|---|
| 3 | 0.781 | 0.848 | 0.881 | 1.069 | 1.686 | 6.194 l | 0.720 l | 0.538 l |
| 4 | 0.784 | 0.853 | 0.884 | 1.056 | 1.537 | 6.601 l | 0.720 l | 0.548 l |
| 5 | 0.789 | 0.862 | 0.899 | 1.083 | 1.570 | 6.771 l | 0.713 l | 0.542 l |
| 6 | 0.793 | 0.870 | 0.915 | 1.118 | 1.644 | 6.836 l | 0.706 l | 0.532 l |

- **Mass** is that inside the radius where 2m/r reaches 1/2. At the reversal the light cone holds 15, 49, 153 and 472 l.
- **The first peak of F** is 15 % higher in solution 6 than in 3. T at the reversal makes 10 % of that.
- **Where they part:** slowly from the start, and solution 3 breaks away at 4.5 to 5 l, a quarter of its rest.
- **The field around the center** agrees too, out to the light cone: at the reversal 2m/r within 0.008 and the rate
  along the ray within 0.014. At 3.75 l before it, 0.45 in τ for solution 4, the spreads are 0.004 and 0.019. They are
  largest at 2.5 to 3 l, where the shell crosses the core, which is 4 l in size. In units of T the rate differs by up to
  0.044. What differs by much is the place of the light cone, ln(r/l) = 4.10, 5.27, 6.42 and 7.54.
- **The small difference lies outside.** With solution 3 on the part of a ray whose light arrives before the reversal
  and 6 beyond it, the center leaves like 6: ω·l = 0.868 at 1.5 l (3: 0.846, 6: 0.863). The rests before and after are
  equally long here, so it cannot be given to either of them.

![2m/r, field and its rate on one light ray, 3.75 l before the center's reversal and at it, solutions 3 to 6](../solver/newmath/center_initial_rays.svg)

## 6. Without the solution: Kol's reversal and the core as it arrives

Start at 0.15 to 0.7 of the rest before. Light that arrives before the reversal is that of the solution. Beyond it stand
a steady core's tail and Kol's reversal, which leaves out 0.003 to 0.03 of the rate (rms). In all eight runs of
solutions 3 and 4 a horizon forms, 0.7 to 1.3 in τ before the center is due to reverse. The solved rays reverse within
0.007 of the right time. Later the shell lies within the core.

## 7. Open

- **When the next reversal comes** is decided by the size of the one growing shape. What sets it is open.
- **The limit of T at the reversal.** The program cannot carry the common course to its end, since rounding grows to
  order one before. If the core of solution 6 kept the rate at which it shrinks at 4.5 to 5.8 l, it would end at 7.1 to
  7.2 l. So 6.88 l, from the law L − a·e^(−h/2), is not the end of a core of constant F, or the law is not
  final.
- **Why e^(−h/2)** is open. A shift of the end grows like e^τ in every D and would be of order one at mid-rest. But then
  F at a fixed time after the reversal should converge by 0.40 per solution. It does by 0.48 at τ = 0.2, 0.77 at 1 and
  0.9 at 2.

## 8. Forecasts (commit ee62d572c, before any run)

Held: F from one ray; no free wave fails before 0.45; so does the pair; the core's mass is the same within 2 %.
**Failed:** the straight line should miss by 3 % or more (1.3 and 2.7 % in solutions 6 and 5); in units of T the rays
should agree within 1 % out to 0.8 T (4 % at 0.2 T). Off: growth in solution 4, forecast 10⁴; straight from the start 20
and 4 % at 0.3 and 0.45, forecast 10 and 2 to 3 %.

`python3 solver/newmath/center_initial.py CMD --from=DIR`, CMD = `rays`, `evolve`, `grow`, `pair`, `join` or `plot`; DIR
holds `center_exact.py` and its courses (branch wip/i1326-center-exact). `pair` and `join` exit 1, as told, and so does
`evolve` with `--mutate=wave` or `dimension`.
