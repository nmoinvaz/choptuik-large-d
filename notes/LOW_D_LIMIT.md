# LOW_D_LIMIT: the limit D → 3 in Reiterer and Trubowitz's variables

Issues #1195 and #1328, 2026-12-25. Code: [`solver/rt/rt_limit.py`](../solver/rt/rt_limit.py). Data:
`solver/rt/data/rt_limit_*.csv`. Figure: [`solver/rt/rt_limit.svg`](../solver/rt/rt_limit.svg). States: 18 files of the
walk to D 3.003 (`rt_shoot.py` reads them), 96 points in t.

**Verdict.**

- **Δ has a minimum near D 3.00115, 1.91702, and rises below it** (numerical evidence, section 5.1). At D 3.001 it is
  1.917424356177449, the same at 128 and 192 points to 26 decimals. A second walk in other variables gives the same
  curve down to D 3.00085 and goes on to D 3.0000097, where Δ is 2.1857 at 192 points and still rises. No power law
  goes to zero there. A third walk goes on to D 3.0000055852696, where Δ is 2.9658, and shows no sign of a turn up to Δ
  2.688 ([RT_LOW_END.md](RT_LOW_END.md)). Whether the curve turns back below that D is open.
- **Whether Δ has a limit at D = 3 is open** (section 5.2), for both solutions. No law tried follows the first solution
  down to D 3.0000097: a growth without bound and a branch that turns back are not excluded. The first estimate, 1.94
  (1.89–1.99), is withdrawn. The second solution's Δ falls to 6.9987 at D 3.0000498, and its laws' limits no longer
  settle.
- **The solution does not go over into a solution of the D = 3 system.** ω₁ grows as (D − 3)^(−1/2) at ξ = 1 and about
  as (D − 3)^(−0.5 to −0.6) at ξ = 0.3–0.5, so n3 ω₁² stays of order 1 and enters four of the six other equations (those
  of s₂, d₂, s₃, d₃) at leading order. The D = 3 horizon condition fails by 0.11 in the limit. With ω₁ = W/√n3 the
  system is regular at n3 = 0 (checked symbolically), with W² as a source (numerical evidence that W has a limit at the
  horizon: 0.2215 at D 3.003 and 3.005 and 0.2234 at 3.01). Inside, near ξ 0.4, W's peak still grows (section 5.1).
- **F454's exponents do not go on.** B at the horizon runs as (D − 3)^0.81 at D 3.04–3.05 and as (D − 3)^0.95 at D
  3.003–3.005; B/(D − 3) at the horizon is 3.7, finite, up 8% from D 3.005 to 3.003, so B = (D − 3) β has a finite β
  there. The minimum of B runs as (D − 3)^1.4, and B/(D − 3) there falls.
- **Not decided:** the law of Δ near D = 3 and its limit (section 5.2). What decides is in section 7.
- **At D = 3 itself** no root was found: with a regular center the leading-order equations force W = 0
  ([LOW_D_AT_3.md](LOW_D_AT_3.md); a center layer is not excluded). [LOW_D_LAYER.md](LOW_D_LAYER.md) measures how the
  fields grow near the center.

## 1. Forecast and score

`~/out1195lim/forecast.md` was written before any state was opened.

| forecast | outcome |
|---|---|
| Δ(3) finite, about 1.89 ± 0.03 | wrong: Δ turns at D 3.00115 and is 2.0192 at D 3.0000787 (sections 5.1, 5.2) |
| μ and the six (s, d) fields bounded | bounded; their sup changes by 10% (median) to 37% (largest, at ξ = 0.05) from D 3.01 to 3.003; μ by −4% |
| ω₁ bounded for ξ ≤ 0.8, grows at ξ = 1 | wrong inside: sup 65 at ξ = 0.4. At ξ = 1 it grows as n3^(−0.5) |
| harmonic decay worsens slowly | right: β of d₂ at ξ = 0 falls 0.81 → 0.62 between D 3.03 and 3.003 |
| layer near the horizon | wrong place: at ξ = 1 the scaling is clean; the layer is at the centre (section 4) |
| F454's exponents go on to within a few % | wrong (section 3) |

## 2. The system at D = 3

Unknowns as in `rt_shoot_eqs_check.py`: w = ω₁, s_i = ω_i⁺ + ω_i⁻, d_i = ω_i⁺ − ω_i⁻, i = 2, 3, 4; n2 = D − 2, n3 = D −
3. Put n3 = 0, n2 = 1 (`rt_limit.py eqs`, 40 checks, exit 0; each of seven `--mutate` options makes it exit 1):

```
R1 = 4 w (s3 − s2) + 4 d3 d2 − 2 (s4² + d4²)        R2 = d2² − s2² = −4 ω2⁺ ω2⁻
R3 = (d4² − s4²)/2 = −2 ω4⁺ ω4⁻                      R4 = s4 s2 − d4 d2 = 2 (ω4⁺ ω2⁻ + ω4⁻ ω2⁺)
T2 = 2 s2 + ξ R2/(2μ)    T3 = ξ R3/(2μ)    T4 = s4 − ξ R4/(2μ)
ds_i/dξ = (ξ² (s_i + s_i,t/μ) + ξ (d_i + d_i,t/μ) − T_i) / (ξ (1 − ξ²)),    dd_i/dξ = s_i + ξ ds_i/dξ + s_i,t/μ
dw/dξ = −w/ξ − R1/(8μ)         constraint  w_t − ξ R1/8 + (d3 w + s3 d2 − w d2 − s4 d4)/2 = 0
```

- **Terms that go.** Every n3 term: n3 (w² − 2 w s2) in R2, n3 (s2 w − w²/2 − d2²/2) in R3, 2 n3 w in T2, −n3 n2 w in
  T3, 2 n3 (w² + d2²) in R1, and the μ (1 − n2) w of the constraint.
- **It splits.** The six (s, d) equations contain no w (checked: ∂(ds_i/dξ)/∂w = 0 for all six; the control, general D,
  is not zero). Then w follows from the linear ODE above and the constraint. The order is a triangle: (ω2⁺, ω2⁻) closed;
  ω4 linear given ω2; ω3 by a quadrature of ω4⁺ ω4⁻; w linear.
- **There is an exact solution of the geometric part.** Ω2⁺⁻ at D = 3 equals −ξ (D⁺D⁻R + μ D⁻R)/R with ω2^± = μ/ξ −
  D^±R/R (R the area radius), and D⁺D⁻R + μ D⁻R = −4μ² e^(−2μt) ∂_{u⁺}∂_{u⁻}R for u^± = −(1 ± ξ) e^(−μt) (checked
  symbolically, with a control that fails). So R = F(u⁺) + G(u⁻). With the centre at u⁺ = u⁻, R = F(u⁺) − F(u⁻).
  Discrete self-similarity gives F(λu) = λ^α F(u) with α = Δ/(4πμ), 1.3616 at D 3.003. That is a hand derivation, not
  code. If it holds, F is smooth at the light cone only when P(ln u) is constant and α is an integer, which fails here.
  It is consistent with the older result that no periodic solution of the free 2+1 wave equation is regular at both the
  centre and the light cone (notes/LOW_D.md section 6).
- **Constraint and horizon.** At ξ = 1, Ω2⁻ has no ξ-derivative, and at D = 3 it reads p_t = m (μ − p), p = ω2⁺, m = ω2⁻
  (checked). For D > 3 it is a quadratic for w(1) with the factor 1/n3, so a bounded w(1) needs c = 4(μ m − p_t) + n2 (p
  − m)² − (p + m)² = O(n3). On the states max over t of |c| is 0.112, 0.1137, 0.1212 at D 3.003, 3.004, 3.0075: it does
  not go to 0.
- **Three dimensions.** Vacuum gravity has no wave there, so the only field that carries one is the scalar (ω4, linear
  on the background R) and the metric is slaved to it. Without Λ, 2+1 gravity has no black hole, which excludes a limit
  with a trapped region (B < 0). On the states B > 0, with B_min = 2.5e-4 at D 3.003, and B_min/(D − 3) falls (0.082 at
  D 3.003, 0.32 at 3.05): B at its minimum goes to 0 faster than D − 3. Whether the limit has B = 0 somewhere is not
  decided (hand reading, not code).

## 3. The data

Largest value over t at each node (`rt_limit.py summary`, D 3.003; ξ = 0, 0.05, 0.2 … 0.7, 0.9, 1; W = √n3 ω₁; the law
column is the best of four laws fitted to D 3.004–3.02 and tested on 3.003 and 3.0035, c + a n3^p):

| field | max over t and ξ | at ξ | at t | ξ = 0 | ξ = 1 | best law p, misses at 3.0035 and 3.003 |
|---|---|---|---|---|---|---|
| ω₁ | 65.47 | 0.4 | 3.21 | 0 | 5.483 | −0.605: −3.4e-3, −1.6e-3 |
| W | 3.586 | 0.4 | 3.21 | 0 | 0.3003 | 0.06: −4.8e-3, −2.4e-3 |
| s₂ | 2.807 | 0.4 | 2.81 | 0 | 0.4367 | 0.115: +1.1e-3, +7.9e-4 |
| d₂ | 3.56 | 0 | 5.76 | 3.56 | 0.3074 | −0.14: +6.6e-4, +4.1e-4 |
| s₃ | 5.119 | 0.2 | 0.13 | 0 | not stored | 0.025: −2.3e-3, −1.3e-3 |
| d₃ | 3.56 | 0 | 5.76 | 3.56 | not stored | −0.14: +6.6e-4, +4.1e-4 |
| s₄ | 3.987 | 0.2 | 0.13 | 0 | not stored | 0.1: −2.1e-3, −1.1e-3 |
| d₄ | 5.951 | 0 | 0.79 | 5.951 | not stored | −0.02: +5.9e-4, +9.2e-4 |

- **Which have a limit.** The six (s, d) fields and μ: the sup changes by under 37% (median 10%) over D 3.003–3.01 and
  the best laws have
  |p| ≲ 0.15, close to a constant plus slow drift. d₂(t, 0) = d₃(t, 0) to ten digits at every D (the centre's
  regularity; a check on the reading of the states). The laws do not tell n3 from √n3 corrections for these.
- **Which grow.** ω₁ only. At ξ = 1 its mean over t goes as n3^p with local p = −0.50, −0.49, −0.48, −0.48, −0.49, −0.51
  over D 3.003–3.005, 3.005–3.01, 3.01–3.02, 3.02–3.03, 3.03–3.04, 3.04–3.05 (`summary`). A pure power misses the two
  held-out D by 0.5–0.9%; c + a n3^p with p = −0.52 by 0.1–0.2%; a polynomial in √n3 or n3 by 3–10%. Inside, at ξ =
  0.3–0.5, p is −0.52 to −0.60 and the misses are 0.3–0.6%. W = √n3 ω₁ at ξ = 1 is 0.2215, 0.2215, 0.2234, 0.2269,
  0.2286 at D 3.003, 3.005, 3.01, 3.02, 3.03.
- **Where.** ω₁ sits in ξ = 0.3–0.5, in t on a ray: t of the sup is 0.9, 1.6, 3.2, 4.1, 4.6, 5.0, 6.0 at ξ = 0.2 … 0.9.
  It is wide in t (the mean over t is 0.5–0.7 of the sup), not a pulse. ω₁ is 0 at ξ = 0 and rises as ξ² to ξ³ from ξ =
  0.05 to 0.3.
- **Harmonics.** Every field decays as e^(−βk) in t. β at ξ = 0 of d₂ is 0.615, 0.653, 0.709, 0.770, 0.809 at D 3.003,
  3.005, 3.01, 3.02, 3.03, and extrapolates to 0.47–0.50 at D = 3 (quadratic in √n3 over five D, linear over three). The
  other fields decay faster (β 1.1–1.4 at D 3.003). So far nothing approaches the real t axis: RT's t does not show the
  pulse that narrows in our τ.
- **Physical metric.** B = |∇R|² = (μ − ξ ω2⁺)(μ − ξ ω2⁻)/(μ + ξ (ω₁ − s₂)/2)² (derived from ω2^± = μ/ξ − D^±R/R and ω₁
  = 2ξQ + s₂; 1/a² of notes/RT_FORMULATION.md). `rt_limit.py ident` checks it against Δ = 4πμ/(1 − (D − 3)⟨a_h² − 1⟩):
  the relative difference is 3.3e-5 at D 3.003 and 1.5e-3 at 3.05 (the mean there is over t, not τ). a and B are given;
  c is not (it needs the τ map, which these states do not hold).

| D range | B at the horizon | min of B over nodes and t | ω₁ at the horizon | exponent of n3/B at the horizon |
|---|---|---|---|---|
| 3.003–3.005 | 0.947 | 1.401 | −0.501 | 0.053 |
| 3.005–3.01 | 0.928 | 1.406 | −0.487 | 0.072 |
| 3.01–3.02 | 0.896 | 1.475 | −0.478 | 0.104 |
| 3.02–3.03 | 0.861 | 1.560 | −0.481 | 0.139 |
| 3.03–3.04 | 0.832 | 1.599 | −0.493 | 0.168 |
| 3.04–3.05 | 0.807 | 1.615 | −0.509 | 0.193 |

  F454 (D ≥ 3.04): 0.7 and 1.4. The horizon's exponent rises toward 1 and B/(D − 3) there is 3.725, 3.626, 3.449, 3.209,
  3.032, 2.767 at D 3.003, 3.005, 3.01, 3.02, 3.03, 3.05. The minimum is at the node ξ = 0.3 at every D (a node, so an
  upper bound on the minimum); its exponent is 1.40 below D 3.01. F454's (D − 3) max q_S is not defined in these notes
  and was not tested.

## 4. The leading-order problem

- **Rescaled system.** With D = 3 + ε², w = W/ε, every right side of the six (s, d) equations, ε dw/dξ and ε·constraint
  is a polynomial in ε with no negative power (checked, control w = W/ε² fails). At ε = 0:

```
R2 = W² + d2² − s2²      R3 = −W²/2 + (d4² − s4²)/2      (R4, T's as at D = 3)
dW/dξ = −W (1/ξ + (s3 − s2)/(2μ))        W_t = W (ξ (s3 − s2)/2 − (d3 − d2)/2)
```

  So the limit keeps the D = 3 system and adds the source W². W obeys two linear equations; they need the six fields to
  satisfy one compatibility condition, not tested.
- **Horizon.** c = −n3 w² − 2 n3 w h with h = 2μ − (p + m): c → −W². So p_t = m (μ − p) + W²/4 at D = 3 in the limit.
- **Test on the states.** The constraint holds to 4×10⁻¹¹ (worst node, the eight lowest D) of its largest term: the
  reading of the fields and my equations agree. The O(1/ε) part of it, W_t = W (…), has a residual of 1.26 ε at ξ = 0.2,
  0.43 ε at 0.3, 0.24 ε at 0.5 (ratios constant to 10% over D 3.003, 3.004, 3.0075; the residuals have two digits). So
  the next order is bounded there.
- **The layer.** At ξ = 0.05 that residual is 0.88–0.91 and does not fall with D: the centre region is not in the
  scaling. B is 0.65 (mean over t) there at D 3.003 and 0.73 at 3.01. The nodes (0.05, 0.2) cannot say how thick it is
  or whether it shrinks. **Not decided.**
- **Extrapolation.** Polynomials of order 1–5 in √n3 or n3 through the lowest 2–6 states give, at D = 3, a leading-order
  constraint residual at ξ = 0.2 of 0.048, 0.13, 0.22, 0.31, 0.37 in √n3 (it rises with order) and 0.041, 0.036, 0.035,
  0.041, 0.044 in n3 (flat). The residual does not fall as the order rises, so this test does not show a limit solution.
  The trapezoid test of the six ξ-equations between nodes 0.1 apart has a floor of 0.2–0.4 on solved states (its own
  error), too coarse to tell the limit system from the full one; the D = 3 system without W misses by 0.96–1.0 in every
  case (the whole change over the step).

## 5. Δ near 3

`rt_limit.py delta`: 18 rows, D 3.003–3.03 (rt_values.csv at its highest M, and the states' own Δ for 3.003, 3.0035,
3.004, 3.00484375). Nineteen families, each by least squares: polynomials of degree 2–6 in n3 and in √n3, a polynomial
plus n3^p or n3 ln n3, and c n3^p (1 + b n3 + …) (limit 0, Ecker's form). The two lowest D are held out. A fit is kept
when its larger held-out miss is within 10 times the best one's (3 in the first run, which kept two fits; changed after
seeing that their spread, 0.03, was smaller than the gap to the n3-polynomials).

- **Planted first** (same D, noise 1e-9, exit 0): analytic in n3, analytic in √n3, a logarithm, and Ecker's power law
  each come back to 1.2e-4 or better, with the right family best. Two truths outside the families (degree 8 in √n3; a
  n3^(1/4) term) are missed by 2.4 and 2.8 half-ranges of the kept fits. `--mutate=shift` exits 1.
- **Real values.** Kept: n3 degree 6 (held-out miss 7.1e-4; Δ(3) = 1.887), √n3 degrees 4, 5, 6 (8.1e-4, 2.7e-4, 9.8e-5;
  1.920, 1.957, 1.988). Their Δ(3.002) is 1.9223–1.9242 and Δ(3.001) 1.904–1.914. Fits to all 18 rows give the values
  above.
- **What the spread is.** The best miss, 1e-4, is 1000 times the rows' own error (≤ 1e-7): no family tried reproduces
  them. The √n3 coefficients drift with degree (−1.8, −3.8, −5.7 for degrees 4–6; 0.09 at degree 3), so the
  higher-degree values are not trusted; the lower ones are not either, since n3 polynomials miss by 1e-3.
- **Slope.** dΔ/dD between neighbouring rows is 18.25 at D 3.00325, 18.61 at 3.00375, 18.67 at 3.00442, 18.59 at
  3.00488, then 17.64 at 3.0069, 12.94 at 3.0175: largest near 3.0044 and falling toward 3 below it.
- **Local exponent** (D − 3) Δ′/Δ (`rt_limit_delta_L.csv`): 0.030 at D 3.00325, 0.042 at 3.0044, 0.071 at 3.00875, 0.088
  at 3.0125, 0.113 at 3.021, 0.128 at 3.029.

### 5.1 The minimum near D 3.00115

Added after the fits above, from the walk's lower points (`rt_values.csv`, `rt_limit.py turn`; `--mutate=above`, which
leaves out the points below D 3.0012, exits 1):

| D | Δ | points in t |
|---|---|---|
| 3.0025 | 1.932365689119356 | 96 |
| 3.002 | 1.924570993493748 | 128 |
| 3.00175 | 1.921294705781237 | 128 |
| 3.0015 | 1.918710097293813 | 128 |
| 3.00125 | 1.917195197981170 | 128 |
| 3.001 | 1.917424356177449 | 192 |
| 3.00085 | 1.918907148610056 | 128 |
| 3.000448264 | 1.933800225526796 | 128 |
| 3.000224168 | 1.962226417083007 | 128 |
| 3.000078717 | 2.019185244551932 | 192 |
| 3.000032744 | 2.073696148873031 | 192 |
| 3.000009748 | 2.185696769346651 | 192 |

- **Place.** Polynomials through the lowest 3 to 8 points, in D − 3 and in √(D − 3), have one minimum each, at D
  3.001146 to 3.001158 with Δ 1.917023 to 1.917077 (a spread over the interpolations). The higher degrees agree on D
  3.001146 and Δ 1.91702.
- **Resolution.** From 96 to 128 points Δ moves by 3.4e-22 at D 3.002, 8.1e-21 at 3.0015, 3.7e-20 at 3.00125 and 1.7e-19
  at 3.001. The constraint, which the solver does not impose, falls from 4.1e-7 to 7.3e-11 and, at 192 points, to
  5.7e-18 at 3.001. The rise from 3.00125 to 3.001 is 2.3e-4. A false root keeps its constraint as the points grow (0.23
  at D 3.43 with 64, 96 and 128).
- **The points from D 3.00079 down** come from a separate walk in W = √(D − 3) ω₁ and √(D − 3), at 128 points. At D
  3.0000787 the constraint, in ω₁'s units, is 3.7e-6 there. Solved again at 192 points it is 4.5e-12, and Δ moves by
  4.6e-19. At D 3.0000327 it goes from 2.7e-4 to 3.8e-9 and at 3.0000097 from 3.0e-2 to 4.4e-6, and Δ moves by 5e-16 and
  5e-12. The other stored points down to D 3.0002 were solved again at 192 points too, and Δ moves by at most 5.4e-22
  there. So the rise is not an effect of the number of points. The other walk's own point at D 3.0006, 1.925384092570,
  lies in the range that the laws of section 5.2 forecast from the points above D 3.00084.
- **By another program** ([RT_SHOOT_REVIEW.md](RT_SHOOT_REVIEW.md)). Six states at D 3.0015 to 3.0000787 were tested by
  a program that shares no code with the solver, in 40 digits. They meet its equations to the size of the harmonics left
  out, and no constraint stands out, while the false root of the second solution breaks them by order 0.1. That the
  period comes out the same from the center's data and from the light cone's is no test of a solution: it holds at the
  false root too.
- **The peak of ω₁** inside the light cone (`rt_peak.py`, `rt_peak.csv`; near ξ 0.4, t 0.41) grows faster than
  (D − 3)^(−1/2). The peak of W rises from 4.01 at D 3.002 to 6.12 at 3.0000787, its width in ξ falls from 0.152 to
  0.110, and its area in ξ rises from 0.479 to 0.527. No bound of W shows in these data, and no fixed power fits.

![Delta of both solutions against D - 3](../solver/rt/rt_near3.svg)

- **The fits.** Their Δ(3.002), 1.923 ± 0.001, is low by 0.0016, and their Δ(3.001), 1.909 ± 0.005, by 0.0084. Both
  misses are inside the bars widened by the planted factor 3. The three fits in √(D − 3) have a minimum too, but lower,
  at D 3.0004 to 3.0009. The one in D − 3 has none.
- **Below 3.001.** The same polynomials, extrapolated, give Δ(3.0005) 1.9266 to 1.9303 in √(D − 3) and 1.9231 to 1.9289
  in D − 3, for 3 to 8 points (a forecast). At D = 3 they do not settle: 2.00 to 2.15 in √(D − 3) and 1.94 to 1.98 in
  D − 3, rising with the number of points. Section 5.2 gives the reason.

### 5.2 Which law near 3

`rt_near3.py fit` (`solver/rt/data/rt_near3.csv`). A law is a list of functions of s = √(D − 3). Its first n functions
go through n solved points and must predict the lowest point, which they do not contain. Then the law through the lowest
n points gives Δ at s = 0. The table has the misses and the limits at n = 7, 8 and 9, with the points to D 3.0000097 of
the first solution and to D 3.0000498 of the second.

| law | first solution: miss | limits | second solution: miss | limits |
|---|---|---|---|---|
| powers of D − 3 | 1×10⁻² to 1×10⁻² | 2.52, 2.58, 2.63 | 3×10⁻⁵ to 7×10⁻⁶ | 6.83, 6.82, 6.82 |
| powers of s | 7×10⁻³ to 5×10⁻³ | 4.88, 6.22, 8.02 | 2×10⁻⁶ to 3×10⁻⁷ | 6.74, 6.76, 6.78 |
| s^k and s^k ln s | 5×10⁻³ to 3×10⁻³ | 20.37, 40.71, 86.52 | 7×10⁻⁷ to 1×10⁻⁷ | 6.92, 7.13, 7.46 |
| s^k (ln s)^j, j ≤ k | 5×10⁻³ to 2×10⁻³ | 28.00, 65.94, 294 | 5×10⁻⁷ to 1×10⁻⁷ | 7.05, 7.35, 7.10 |
| powers of s^0.5 | 5×10⁻³ to 3×10⁻³ | 49.31, 112, 247 | 5×10⁻⁷ to 1×10⁻⁷ | 7.29, 7.84, 8.66 |

- **First solution: no law follows it.** The best miss is 2×10⁻³, and the limits move up at each added point, without
  bound for most laws. So the solved points do not say whether Δ(3) is finite. With the points above D 3.0000787 alone
  (`fit --above=1:3.0000787`) the same laws missed by 10⁻⁷ and ended between 2.3 and 4.9.
- **Second solution: its limits no longer settle.** With the points to D 3.0004 they ended at 6.56 to 6.69. With the
  points to D 3.0000498 every law through 7 to 9 points ends above that range, at 6.74 to 8.66, though the solved Δ
  still falls. The first solution's limits had settled too, at 2.25 to 2.46, before its points below D 3.0008 were in.
- **The laws as a forecast** (`rt_near3.py held`). The laws that follow the points above a cut forecast the points below
  it. The middle of their range stays below the solved values, and by more at each lower point, in both solutions: from
  0.9 to 13.2 half-widths for the first (`--above=1:3.00084`, 21 of 28 within the 3 set beforehand) and from −0.1 to 1.8
  for the second (`--above=2:3.0004`, 25 of 25). No cause is known.
- **Planted first** (exit 0): for a function analytic in s, one with s^k ln s terms and one in powers of s^0.62, at the
  same D, the code finds the right class, and the kept range, widened three times, holds the known limit.
  `planted --mutate=shift`, `fit --mutate=noise` and `held --above=1:3.00084 --mutate=shift` exit 1.

### 5.3 A free end D_c above 3: the lingering law

`rt_near3.py linger` (`solver/rt/data/rt_linger.csv`, 2847 rows, 3 minutes). In the self-gravitating sigma model the
period of an echoing solution grows as c − a ln(η − η_c), because the solution lingers at one with a single growing mode
of rate λ and a = 2/λ (Lechner et al. 2002; [LIT_REVIEW.md](LIT_REVIEW.md), addendum of 2026-12-28, statement 2). Here η
is D, so the test is Δ = c − a ln(D − D_c) with D_c ≥ 3 and a > 0. Section 5.2 tried laws in √(D − 3) that all end at
D = 3.

- **The test.** A window is n = 3, 4 or 5 neighbouring points of one solution. Three points fix c, a and D_c exactly
  (one root of an interpolation condition); more are fitted by least squares. The window predicts the two nearest
  points below it and above it. Each point has the error of its grid change (the change of Δ from its M to the next
  finer M, in `rt_values.csv`), and D is the D of the solve (`D_solved`, 30 digits), not the table's 12. The ± are
  first order: each point is moved by its error, the window is fitted again, and the changes are added in quadrature.
  That is an estimate from grid changes, not an enclosure, and a finer grid is probably better than its change. A
  prediction "misses" in units of the quadrature of that ± and the predicted point's own error.
- **Which points.** Solution 1: 169 points with a grid change, D − 3 from 5.585×10⁻⁶. Solution 2: 14, from 4.0×10⁻⁴;
  its 37 lower points have one grid only and no error. Solution 3: 16, from 1.7×10⁻³. A second run gives the
  single-grid points an assumed error, the largest grid change of their solution at D − 3 < 0.01 (2.8×10⁻¹¹ and
  6.1×10⁻⁸): that is an assumption, not a measurement.
- **Rule, set before the first run.** A window is *low* when its highest point has D − 3 at most 10 times the lowest
  graded point's. The law *fits* if at least 5 predictions exist, 80% of the low windows have a root with a > 0, none
  has stored points below its D_c, every prediction misses by at most 5 σ, and the D_c of the windows agree to 5 σ. It
  is *undecided* with fewer than 5 predictions, and *excluded* otherwise.
- **Planted first** (same D, the points' errors as noise, exit 0): a law with an end (D_c − 3 half the lowest point's,
  a = 0.5) gives D_c back within 5 σ in every low window and the verdict "fits", for every solution and error set
  run. A polynomial in √(D − 3) is refused ("excluded") in all of them. `--mutate=dc`, which moves the truth
  that D_c is compared with, and `--mutate=poly`, which makes the second from a law with an end, each exit 1.

| solution (errors) | low windows, with a > 0 | D_c − 3 of those | a of those | windows with stored points below D_c | misses | smallest miss in σ |
|---|---|---|---|---|---|---|
| 1 (grid change) | 24, 22 | 4.69×10⁻⁶ to 6.88×10⁻⁶ | 0.051 to 0.378 | 16 | 9×10⁻⁸ to 0.32; σ 10⁻¹⁷ to 6×10⁻¹¹ | 1.1×10⁹ |
| 2 (grid change) | 7, 0 | none | none | 0 | 1×10⁻⁴ to 1.4×10⁻²; σ 3×10⁻¹⁷ to 8×10⁻¹¹ | 1.8×10⁷ |
| 2 (assumed 2.8×10⁻¹¹ for 37 more) | 24, 0 | none | none | 0 | 7×10⁻⁷ to 1×10⁻³; σ 6×10⁻¹¹ to 5×10⁻⁹ | 7.0×10³ |
| 3 (grid change) | 9, 0 | none | none | 0 | 5×10⁻⁵ to 1×10⁻²; σ 4×10⁻¹¹ to 2×10⁻⁷ | 3.3×10³ |
| 3 (assumed 6.1×10⁻⁸ for 1 more) | 10, 0 | none | none | 0 | 4×10⁻⁵ to 1×10⁻²; σ 4×10⁻¹¹ to 2×10⁻⁶ | 2.5×10² |

Windows of 4 and 5 points give the same picture (CSV). The local slope dΔ/d ln(D − 3) of solution 2 is 0.108 at
D − 3 = 5×10⁻⁵, 0.17 at 4×10⁻⁴ and 0.29 at 3×10⁻³, positive and falling toward D = 3, as in the first look.

**Verdict.**

- **Solution 1: excluded** as a law with these three constants and nothing more through neighbouring points. In 16 of 24
  low windows the fitted D_c lies above the lowest solved point (D − 3 = 5.585×10⁻⁶), so solved points lie below it. In
  the others (D_c − 3 from 4.7×10⁻⁶) every prediction misses by 10⁹ σ or more. The three constants do not settle either:
  D_c − 3 drifts from 4.7×10⁻⁶ to 6.9×10⁻⁶ and a from 0.05 to 0.38 (λ = 2/a from 5 to 40) along the points. The windows
  at the lowest points give 5.64×10⁻⁶ to 5.67×10⁻⁶, the first look's 5.66×10⁻⁶, and solved points lie below all of them.
  What this does not exclude is a log law with a correction that no three points can see; the points do not say.
- **Solution 2: excluded, no growth.** No window has a root with a > 0: Δ falls toward D = 3 as far as the points go (D
  − 3 = 5×10⁻⁵), so no lingering end shows there. An end between D = 3 and D − 3 = 5×10⁻⁵ is not tested, and the slope
  falling toward 0.1 does not say what lies there.
- **Solution 3: excluded in the range of its points** (D − 3 ≥ 1.7×10⁻³), by the same reading. Undecided closer to 3:
  its 16 points do not go there, and its misses, 5×10⁻⁵ or more against errors of 10⁻¹¹ to 6×10⁻⁸, would not bar a law
  with corrections.
- **What the errors are.** Grid changes of 7×10⁻²⁰ to 10⁻¹³ for solution 1's points in the low windows, 4×10⁻¹⁸ to
  3×10⁻¹¹ for solution 2's and 10⁻¹¹ to 6×10⁻⁸ for solution 3's. The smallest miss is 9×10⁻⁸ (solution 1), far above
  all of them. So the exclusion does not depend on a close reading of the errors; a miss would have to fall by 10⁷ to
  pass.
- **Forecast, written first** (`~/outlowlaw/forecast.md`): solution 1 excluded, right; D_c − 3 between 3×10⁻⁶ and
  5.6×10⁻⁶ and a between 0.3 and 0.7, partly wrong (4.7 to 6.9×10⁻⁶; 0.05 to 0.38); solution 2 with no a > 0, right;
  solution 3 "undecided, five graded points", wrong: it has 16, and no window gives a > 0.

## 6. The readings in print

- **Ecker et al.: Δ ≈ 3.88 (D − 3)^0.15, 0.15 or more.** On D 3.003–3.03 the local exponent is below 0.13 everywhere and
  is 0.030 at the lowest point; a power law of 0.15 holds it at 0.15. The family c n3^p (1 + b n3 + d n3²) misses the
  held-out rows by 7×10⁻³ at best (degree 2), about 75 times the best fit, and drives p to the grid's lower edge, 0.02.
  So this window does not support Δ → 0, and Δ rises below D 3.00115 (numerical evidence; section 5.1). Their data are
  at D ≥ 3.046; nothing here says their fit fails there.
- **Bland's D 3.02 point, Δ = 2.083 ± 0.024.** RT's equations give Δ(3.02) = 2.2033045 (M = 64, constraint 3.6e-8),
  README's 2.2033 (M = 320, not yet resolved). The curve is smooth through 3.02 (local exponent 0.11–0.12), so nothing
  here moves the point toward his. The gap, 0.12, stands (numerical evidence; not decided what it is).
- **Their scaling argument** (Δ ~ ε^(δ−β), exponent about 0.3): not tested; the measured exponents here are ω₁ ~
  n3^(−1/2) and B_h ~ n3^0.95 at the horizon.

- **Their rescaling is another one** (arXiv:2602.10185v2, section 6.2, read 2026-12-25): x ~ ε^δ and e^ω ~ 1/ε with
  ε = D − 3, f ~ ε^β and the period Δ ~ ε^(δ − β); their fit of the ten lowest D (3.05 to 3.056) gives δ ≈ 0.6 and
  β ≈ 0.3. No field is rescaled by √ε, and that paper does not solve in Reiterer and Trubowitz's variables.
- **Ecker, Ecker and Grumiller** (arXiv:2611.07007v1) solve in Reiterer and Trubowitz's variables from D = 4 up. They
  name the question as open: "it would be interesting to revisit the corresponding low-dimensional conjecture, namely ∆
  → 0 as D → 3+", which "will require substantially higher spectral resolution, in particular considerably more Fourier
  modes". Neither paper has W = √n3 ω₁. Ecker, Ecker, Grumiller and Jechtl also fit Δ ≈ 3.88 (D − 3)^0.15 to their
  values from D ≈ 3.05, write that "the strict limit D→3 does not exist" (Sec. 8.2), and allow fields to be rescaled by
  powers of D − 3 (Sec. 6). A search found no Δ below D 3.02 in print and no minimum of Δ
  ([LIT_REVIEW.md](LIT_REVIEW.md), addendum on D → 3).

## 7. What would decide, and what is not done

- **Δ below D 3.0000055852696**: whether the rise goes on, levels off, grows without bound or turns back. The walk ends
  there ([RT_LOW_END.md](RT_LOW_END.md)). Its points below D 3.0000097 are not in the laws of section 5.2.
- **States with nodes at ξ = 0.01, 0.02, 0.1, 0.15** (or the series at the centre): the layer's thickness.
- **A solve of the limit system** (with W² and W's two equations) at D = 3: it needs values of Δ
  closer to 3 to be set against, and a new multishoot equation set, not done.
- **Not done:** the metric function c; the first correction in D − 3 (the six fields' laws do not tell n3 from √n3);
  F454's q_S; a second implementation of the fits (the rows are shared by every fit here, so the fits are not
  independent of each other). The states at D ≤ 3.01 are M = 96 solves; those at 3.015–3.04 are regrids of M = 64 solves
  (low harmonics equal to 5×10⁻¹⁶). rt_values.csv gives constraints 7×10⁻¹¹ to 4×10⁻¹⁰ for its rows at D 3.0049–3.0075
  and has none for D 3.003–3.004. No check at another M was made.
- **Checks that can fail** (`--mutate=`): `eqs` r1, r2, split, wave, cone, constraint, scale; `laws` and `delta` shift;
  `turn` above; `extrap` dropW, constraint; `ident` sign. Each exits 1.
