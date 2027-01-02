# Does a pulse from the center move the reversal that ends a rest (#1326)

Notation as in [REST_PARTS.md](REST_PARTS.md): g = √2 dφ/d ln r on the past light cone, τ = −ln r there, h half a
period, s = √(D − 1). A *reversal* is a zero of g and the *rest* is the time from one to the next. D = 4. Everything
here is *numerical evidence* from one program, [rest_kick.py](../solver/matter/rest_kick.py). Graph:
[rest_kick.svg](../solver/matter/data/rest_kick.svg), drawn by [plot_rest_kick.py](../solver/matter/plot_rest_kick.py).

**Verdict.**

1. **A small pulse moves the next reversal,** in proportion to its size and with its sign.
2. **Early in the rest a pulse near the center moves it most.** At a quarter of the rest it counts 13 times more than
   the same pulse half way to the light cone and 120 times more than one just inside the cone (solution 2, equal height
   in φ). Late in the rest the advantage is small: 1.5 and 1.2 at φ₀ = 0.85.
3. **The effect does not travel from the center to the cone.** It is on the cone at once, long before the pulse's light
   has reached the center, and then grows. For the center pulse the rate is 2.78 in solution 2 and 3.04 in solution 3,
   near the fastest growing mode of each (2.877 and 3.093) and far from the rate 2(s − 1) = 1.464 of the part that ends
   a rest. So such a pulse mostly excites the solution's own growing modes, and the center is where it does so best.
4. **The sensitivity has no peak at 0.3 of the rest.** It is largest at the start and falls to the end by 10⁵
   (solution 2) and 5×10⁶ (solution 3).
5. **So the experiment does not show that the small part is sent by the center.** It shows that the next reversal is
   most sensitive to what is done near the center early in the rest.

## How

A stored DSS solution is given on an outgoing cone from the center to the past light cone of the singularity. A run of
[aim_tune_d4.py](../solver/matter/aim_tune_d4.py)'s flow that starts with its edge there has that light cone as its
edge, so g is read on it with no cut and no search. Solution 2 reverses at τ = 0.396 and 4.244, apart 3.848154 on
J = 160 against a half period of 3.848154. Solution 3: 0.582 and 6.244, apart 5.662461 on J = 320 against 5.662486.

A *pulse* is amp·exp(−((x − x0)/0.05)²), x = r over the radius of the cone, added to φ on the cone u = const that meets
the light cone at τ0. φ₀ = (τ0 − z1)/(z2 − z1) is its place between the two reversals. The *shift* is the change of z2.
The slope d shift/d amp is from an imaginary amplitude; finite pulses of size amp, 2 amp, 4 amp and −amp check it.

## 1. Sensitivity against the place of the pulse

d shift/d amp. A positive value moves the reversal later on the cone (deeper).

| φ₀ | solution 2: x0 = 0.1 | 0.5 | 0.9 | solution 3: x0 = 0.1 | 0.5 | 0.9 |
|---|---|---|---|---|---|---|
| 0.05 | +1.94×10⁴ | +507 | +33.6 | −6.04×10⁶ | +1.09×10⁴ | +368 |
| 0.15 | −5760 | +167 | +15.9 | +1.65×10⁵ | +2900 | +152 |
| 0.25 | −952 | +72.2 | +7.9 | +4.07×10⁴ | +1050 | +68.6 |
| 0.35 | −414 | +32 | +3.62 | +6680 | +371 | +29.9 |
| 0.45 | −146 | +13.9 | +1.31 | +400 | +124 | +12.2 |
| 0.55 | −37.1 | +5.67 | +0.119 | −167 | +38 | +4.24 |
| 0.65 | −7.62 | +2.09 | −0.374 | −54.6 | +10.4 | +0.885 |
| 0.75 | −1.34 | +0.687 | −0.424 | −3.34 | +2.38 | −0.297 |
| 0.85 | −0.297 | +0.195 | −0.254 | +2.65 | +0.467 | −0.38 |
| 0.95 | +0.226 | −0.0167 | −0.0722 | +1.26 | +0.00213 | −0.109 |

The size falls through the rest, and the sign changes along it. The part that one pulse
adds, if all of the shift is read as a part of relative size e, is e = −1.464 × (d shift/d amp) × amp
([rest_kick_numbers.csv](../solver/matter/data/rest_kick_numbers.csv)).

## 2. Three plain reasons for the center's advantage

Solution 2 at φ₀ = 0.25 (τ0 = 1.358), center over the other place
([rest_kick_ratios.csv](../solver/matter/data/rest_kick_ratios.csv)):

| the same pulse means | center : half way | center : cone |
|---|---|---|
| equal height and width (in r or in r/r_cone: at one time they are one pulse) | 13 | 120 |
| equal mass of its own | 215 | 4700 |
| expected from a spherical wave alone, equal height (it carries r φ) | 0.2 | 0.11 |

- **(1) The size of the pulse does not explain it.** A spherical wave counts like r at its start, which favors the
  farther places. Over that expectation the center counts about 66 times more than half way and 1100 times more than the
  cone, in either normalization. The mass of the pulse grows faster with x0 than r0² (its square root is 16 and 39
  times the center's), so equal mass makes the raw ratios larger.
- **Width fixed in r across times** changes the ratios by up to a factor 4.5: at φ₀ = 0.05 center : half way is 38 with
  the width fixed in r/r_cone and 108 with it fixed in r.
- **(2) Arrival cannot be matched between the three places.** The light of the half-way and cone pulses reaches the
  center only after τ = 6, after the reversal at 4.24, yet they move it. Among places that do reach it in time, x0 = 0.1
  put at φ₀ = 0.25 and x0 = 0.2 put at φ₀ = 0.05 both arrive at τ = 3.30 and differ by 9.6 in shift per amp·x0
  ([rest_kick_places.csv](../solver/matter/data/rest_kick_places.csv)). The clock that orders the shifts is the time the
  pulse is put in, not the time its light arrives.
- **(3) Direction is not measured.** On an outgoing cone φ has one free function, the ingoing wave. A pulse at rest or
  an outgoing one cannot be put in independently in this program.

## 3. The change of g along the cone

Pulse at φ₀ = 0.25, change of g per unit amp ([rest_kick_growth.csv](../solver/matter/data/rest_kick_growth.csv)):

| solution, x0 | at once | one unit before the reversal | growth rate between | its light reaches the center at τ |
|---|---|---|---|---|
| 2, 0.1 | −0.40 | −79 | 2.78 | 3.30 |
| 2, 0.5 | +0.11 | +4.6 | 1.99 | 6.9 |
| 2, 0.9 | +0.46 | −1.7 | 0.68 | 9.6 |
| 3, 0.1 | −0.24 | +4.7×10³ | 3.04 | not before the run leaves |
| 3, 0.5 | +0.13 | −27 | 1.65 | not before the run leaves |
| 3, 0.9 | +0.50 | −26 | 1.22 | not before the run leaves |

The put-in times are τ = 1.36 (solution 2) and 2.00 (solution 3). Solution 2's two late arrivals are after its run has
left the solution (about τ = 6), so read them only as "not in time". Only the center pulse grows at the fastest mode's
rate: farther out, several modes are mixed.

Taking a growth out of the shift of the center pulse shows which one it follows. Shift × e^(−rate (z2 − τ0)) varies
over the ten times by a factor 9 (solution 2) and 20 (solution 3) with the fastest mode's rate (2.877 and 3.093), and
by 700 and 5000 with 1.464. The mode's rate is the much better description and not an exact one.

## Bars and controls

`check` judges the tables and exits 1 on one missed bar, the second grid of solution 3. Each of `--mutate=sign`,
`linear`, `grid`, `plant`, `late` and `push` adds a second miss. A finite pulse is judged if it moves the reversal by
0.01 at most and by more than the noise (10⁻⁹ in solution 2, 10⁻⁶ in solution 3). Both limits were set **after** the
first results.

| bar | result |
|---|---|
| linear within 5 % over a factor 4 | 384 of 384 sets, worst 3.6 % |
| the opposite pulse gives the opposite shift within 5 % | 136 of 136, worst 2.4 % |
| imaginary amplitude against finite pulse, 5 % | 260 of 260, worst 2.2 % |
| two grids within 5 % | solution 2, J 120 and 160: all 30 within 0.08 %. Solution 3, J 240 and 320: **29 of 30, one missed** (0.0015 against 0.0021 next to a sign change, half way at φ₀ = 0.95) |
| planted: the state a moment later moves the reversal by a known amount | 40 of 40 within 2.6×10⁻⁴ |
| a pulse put just before the reversal | at most 0.06 % of that pulse's largest shift |

- **Two pulses destroyed the reversal:** amp 2×10⁻⁵ and 4×10⁻⁵ at solution 3, φ₀ = 0.25, x0 = 0.1.
- **Larger pulses are not linear.** At φ₀ = 0.05 the center pulse of amp 10⁻⁶ moves solution 2's reversal by 0.019 in τ,
  and 4 amp misses 4 times that by 7 %.
- **The late control is weak.** A pulse put after the reversal cannot move it. One put 0.05 in τ before it does move it,
  by 0.55 per unit amp at the center: data on a cone act on the cone at once. That is more than the center pulse's 0.23
  at φ₀ = 0.95 and small only beside the early ones.
- **Another cone.** An edge 10⁻⁶ off the light cone moves the reversal by 7×10⁻⁶, so the shifts above are not the edge
  missing the new cone.

## Not done

- No pulse at rest and no outgoing pulse.
- No separation of the modes: that the pulse acts through the fastest mode rests on the growth rate and the fit above.
- The rest's own growing part is not isolated from the modes. A test that does (a perturbation with no overlap with
  the growing modes) is the next step.
- One program, one D, solutions 2 and 3, pulses of one shape.

## Reproduce

SOL is `sol/` of `I1326-flow-low-mm5` in choptuik-large-d-raw. The runs and their command files are in
`I1326-kick-surface` of choptuik-large-d-raw3. From the repository's root (a few minutes each, J = 320 longer):

```sh
S=solver/matter/rest_kick.py
S3="--sol=3 --J=240 --step=1"
for J in 80 120 160; do python3 $S run --in=SOL --out=DIR --J=$J; done
for J in 80 120 160; do python3 $S run --in=SOL --out=SMALL --J=$J --amp=1e-7 --t0=0:2; done
python3 $S places --in=SOL --out=DIR --J=120
python3 $S run --in=SOL --out=DIR $S3 --amp=1e-8 --amps=1,4,-1
python3 $S run --in=SOL --out=SMALL $S3 --amp=1e-10 --t0=0:3
python3 $S run --in=SOL --out=LARGE $S3 --amp=1e-5 --t0=2:10
python3 $S run --in=SOL --out=DIR --sol=3 --J=320 --step=1 --amps=none
for f in SMALL/kick_*; do cp $f DIR/kick_small_${f##*/kick_}; done
for f in LARGE/kick_*; do cp $f DIR/kick_large_${f##*/kick_}; done
python3 $S table --dir=DIR
python3 $S push --in=SOL
python3 $S check
python3 solver/matter/plot_rest_kick.py --check
```

## Forecast

Written on 2027-01-02 at 06:41 UTC, after runs without a pulse and before any run with one. Seen by then: on the past
light cone solution 2 reverses at τ = −ln r = 0.40 and 4.25 on J = 80, 120 and 160, and solution 3 at 0.58 and 6.24 on
J = 240.

A *pulse* is amp·exp(−((x − x0)/0.05)²) in φ on one outgoing cone, x = r over the radius of the past light cone, with
x0 = 0.1, 0.5 or 0.9. Its place in time, φ₀, is the part of the way from the reversal before to the reversal after. The
*shift* is how far the next reversal moves in τ.

| # | forecast | chance |
|---|---|---|
| 1 | the shift is linear within 5 % over a factor 4 in amp | 95 % |
| 2 | the opposite pulse gives the opposite shift within 5 % | 95 % |
| 3 | J = 120 and 160 agree within 5 % on every shift above a tenth of the largest | 80 % |
| 4 | the planted shift comes back within 10⁻⁵ of itself | 90 % |
| 5 | a pulse put 0.05 in τ before the reversal shifts it by less than 5 % of the largest shift of that pulse | 60 % |
| 6 | the sensitivity is largest at the first two φ₀, not near 0.3: a part put in earlier grows longer | 60 % |
| 7 | the largest sensitivity is at φ₀ between 0.25 and 0.35 | 15 % |
| 8 | the same pulse at x0 = 0.1 moves the reversal less than at 0.5 | 65 % |
| 9 | the largest \|d shift / d amp\| of the three places is between 0.1 and 100 | 80 % |
| 10 | solution 3 shows the same order of the three places as solution 2 | 70 % |

### Expected ratios between the places, before the center gets any credit

Added at 06:44 UTC. Seen by then: one place in time (φ₀ = 0.25, J = 80), where the shift per unit amp was −919 at
x0 = 0.1, +71 at 0.5 and +8.0 at 0.9, and where the ingoing light ray from those places reached the center at
τ = 3.31, 5.95 and 6.88. So the sizes are 13 and 115 times smaller away from the center. Three plain reasons, each
alone, as the ratio center : half way and center : cone:

| reason | ratio to half way | ratio to cone | why |
|---|---|---|---|
| (1) equal height in φ | 0.2 | 0.11 | a spherical wave carries r φ, so it counts like r at its start |
| (1) equal mass-energy | 1 | 1 | the energy goes like (r0 amp)², the same power |
| (1) equal width in r or in r / r_cone | 1 | 1 | at one time the two are the same pulse |
| (2) equal arrival | 48 | 186 | a part that reaches the cone Δτ earlier grows by e^(1.464 Δτ) more |
| (3) direction | 1 | 1 | data on one outgoing cone is ingoing, at all three places |

So with equal height the expected ratios are 9.6 and 21, and with equal mass-energy 48 and 186. What was seen is 13 and
115 at equal height. The forecast of what is left over, which could be the center's own:

| # | forecast | chance |
|---|---|---|
| 11 | the half-way and cone pulses reach the center after the next reversal, so they move it only directly, and rule (2) does not apply to them as written | 80 % |
| 12 | among pulses that reach the center in time (x0 = 0.1 to 0.3), shift / (amp x0) at one arrival time is the same within a factor 2 | 55 % |
| 13 | shift × e^(1.464 τ_arrival) at x0 = 0.1 varies by less than a factor 2 over t₀: the center has no moment of its own | 35 % |

**About (3).** On an outgoing cone φ has one free function, and it is the ingoing wave. A pulse at rest or an outgoing
one cannot be posed independently here: what leaves the center at a time is the ingoing data that reached it then. So
(3) is not measured by this program, and no number is claimed for it.

### Outcome

| # | outcome |
|---|---|
| 1, 2 | held for shifts up to 0.01; missed by the larger pulses (7 % and 5.2 %) |
| 3 | held for solution 2 (0.08 %); missed once in solution 3, next to a sign change |
| 4 | missed: 1.6×10⁻⁵ (solution 2) and 2.6×10⁻⁴ (solution 3) |
| 5 | held, and the bar was weak |
| 6 | held |
| 7 | did not happen |
| 8 | missed: the center pulse moves it most |
| 9 | missed: 2×10⁴ in solution 2, 6×10⁶ in solution 3 |
| 10 | held at nine of the ten times, not at φ₀ = 0.85 |
| 11 | held |
| 12 | missed: 9.6 |
| 13 | missed: a factor 3300 |

The forecast of equal mass-energy ratios (1, 1) was wrong too: the mass grows faster than r0².

### One long push (forecast written at 07:02 UTC, before the run)

The curve of section 1 at x0 = 0.1 is what an oscillator's designer calls its impulse sensitivity function (Hajimiri and
Lee 1998). So the shift by one long weak push at the center should be its integral. The push: the center pulse's shape
added at every step, 10⁻⁵ in all, spread as sin² from τ = 1.5 to 3.5. The integral of the short pulses' curve gives a
shift of **−7.616×10⁻⁴** (cubic in ln|d|; two other interpolations give −7.58 and −7.43). The run must meet it within
10 %: chance 90 %.

What passing would mean is limited: a linear response has to add up, so this tests the ten points' interpolation and
that the push is weak. It does not show that the curve belongs to the solution and not to the pulse's shape.

**The run** (`push`, [rest_kick_push.csv](../solver/matter/data/rest_kick_push.csv)) moves the reversal by −7.614×10⁻⁴,
0.02 % from the forecast. So the curve does not depend on how long a push lasts: short pulses and a push of two units of
time are one response. It does depend on **where** the push goes. With no new runs, the shift at x0 = 0.15 over that at
0.1 runs from −1.3 to +3.3 over the ten times, and at 0.5 from +0.03 to −0.65. So the curve is the solution's own for
one place and shape of push. Another place gives another curve, not a scaled one.

