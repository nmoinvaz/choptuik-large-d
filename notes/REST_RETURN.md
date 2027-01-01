# The return factor of a rest: its size is one number per D, and it is not a second relation (#1326)

Notation as in [REST_WAVE.md](REST_WAVE.md) and [PERIOD_CLOSURE.md](PERIOD_CLOSURE.md): $`n = D - 2`$,
$`w_0 = 2\,\mathrm{arcoth}\sqrt{D-1}`$, h is half the period, $`\mu = nh/(2w_0)`$, $`m^2 = 2 - n/4`$, and b is the
core's distance from O at a reversal. A *rest* is the time between two reversals.

**Idea tested.** The wave that one reversal sends out runs through the rest and arrives at the next as
$`s_\mathrm{in} = T\,s_\mathrm{out}`$, with T in closed form. The next reversal is the mirror of the first, so
$`s_\mathrm{in} = R(s_\mathrm{out})`$ with R of one isolated reversal. Size and phase would give two equations for h and
b.

**Verdict.**

1. **T is the light cone's smoothness in other words** (*by hand*). A wave of a repeating solution that is smooth at the
   light cone has, in mode q, $`e^{-\lambda\eta}J_{-\lambda}(m\rho)`$ with $`\lambda = \mu + i\nu_q`$,
   $`\nu_q = 2\pi(q+\frac12)/w_0`$. Split as
   $`J_{-\lambda} = \frac12(e^{i\pi\lambda}H^{(1)}_\lambda + e^{-i\pi\lambda}H^{(2)}_\lambda)`$, the ratio of the two
   parts at the core is $`T_q = e^{i\pi\lambda}H^{(1)}_\lambda(mb)\big/\big(e^{-i\pi\lambda}H^{(2)}_\lambda(mb)\big)`$.
   It holds for every smooth wave at every h, so it is no equation for h. Its size is near $`e^{-\pi\nu_q}`$: $`|T_0|`$
   is $`e^{-8.8}`$ to $`e^{-9.0}`$ at D 4, and $`|T_1|`$ is $`e^{-26}`$ (`ratio`).
2. **Phase and size of $`T_0`$ are one number per D for the solutions** (*numerical evidence*). For solutions 2 to 4 at
   D 4 and 3 to 4 at D 5, arg $`T_0`$ differs by 0.0065 and 0.0069 of a turn and $`\ln|T_0|`$ by 0.19, while b moves by
   70 % and 24 %. At D 3.5 the phase differs by 0.028 of a turn, above the bar of 0.02 set beforehand. The phase is the
   relation of PERIOD_CLOSURE.md again. The size is flat by a cancellation, not because it is insensitive: at D 4
   $`\partial\ln|T_0|/\partial\ln b`$ is +1.3 to +1.6 and $`\partial\ln|T_0|/\partial\mu`$ is −0.47 to −0.28, and the
   solutions move in the direction where they cancel.
3. **The level curve of $`|T_0|`$ gives the next solution as well as the constant rate did** (*numerical evidence*).
   Take $`\ln|T_0|`$ of solution 3, one number read from its state, follow that level curve in the (h, b) plane, and go
   two turns of arg $`T_0`$ along it. It puts solution 4 at h −3.4 %, −3.0 % and −2.7 % off at D 3.5, 4 and 5 (b +1.8 %,
   +1.8 %, +3.1 %), and solution 2 at D 4 at +5.5 %, above the bar of 5 % set beforehand. The level curve is nearly the
   ray b ∝ h (the control `--mutate=ray` gives the same misses), so this is the constant mean rate of PERIOD_CLOSURE.md
   section 1, with no new content.
4. **The wave is not small near the core, and R was not computed.** Carried from the ring 0.35 to 0.6 b the wave
   follows the leftover at correlation 0.986 to 0.999 in the ring, but 0.18 to 0.84 between 0.6 and 0.85 b (`split`).
   The isolated reversal is a bounce and the solved core is left standing (CENTER_FLIP.md verdicts 1 and 3), so its
   answer to an incoming wave is not a small linear response about the bounce.
5. **So the amplitude is not a second relation as posed.** It is one number per D and leaves the solved solutions
   where the phase and the constant rate left them. Whether $`C(D) = \ln|T_0|`$ could come from R is open.

## 1. The ratio

`ratio` takes the solved states and gives $`|T_q|`$ and arg $`T_q`$ for q = 0 to 3 at the solution's own μ and b.

| state | h | b | ln\|T_0\| | −π ν_0 | arg T_0 (turn) |
|---|---|---|---|---|---|
| solution 2, D 4 | 3.8482 | 8.530 | −8.827 | −7.494 | −0.426 |
| solution 3, D 4 | 5.6625 | 11.617 | −8.947 | −7.494 | −0.433 |
| solution 4, D 4 | 7.5058 | 14.717 | −9.021 | −7.494 | −0.429 |
| solution 3, D 3.5 | 6.6498 | 12.322 | −7.519 | −6.619 | +0.488 |
| solution 4, D 3.5 | 8.8915 | 15.654 | −7.569 | −6.619 | +0.460 |
| solution 3, D 5 | 4.2707 | 10.526 | −11.892 | −8.984 | −0.248 |
| solution 4, D 5 | 5.5848 | 13.079 | −12.078 | −8.984 | −0.241 |

For q = 1 at D 4, $`\ln|T_1|`$ is −26.25, −26.69 and −26.95 for solutions 2 to 4, that is 3.8 to 4.5 below
$`-\pi\nu_1`$, and arg $`T_1`$ is −0.111, +0.051 and +0.157 of a turn. The higher modes therefore differ between the
solutions of a D, and only q = 0 is one number. Solution 4 at D 5.5 (−13.743, −0.173), solution 3 at D 5.4 (−13.143,
−0.187) and solution 5 at D 6 (−15.881, −0.126) are in `rest_return.csv` and in the `ratio` log.

Control `--mutate=index` (μ taken 10 % too large) raises the phase spread at D 4 and 5 to 0.170 and 0.136 of a turn, and
it exits 1 with all three D failing the bar. The real run also exits 1, for D 3.5 alone.

## 2. What `split` shows

The ring 0.35 to 0.6 b is fitted by the 16 modes of `rest_wave.py`. The misfit is 0.021 to 0.147 and the correlation in
the ring 0.986 to 0.999 at ten states. The bar set beforehand, correlation above 0.9 in the middle and the last third of
the rest, is missed at solution 3, D 4 (0.932, 0.872). Controls: `--mutate=mass` raises the misfit to 0.073 to 0.202
and the correlation in the last third of solution 3 at D 4 to 0.777. A period 3 % too long hardly changes the fit, so
the ring cannot tell the period: `--mutate=period` is not a control that fires.

## 3. Not done

- **R of the isolated reversal** (stage 3), and with it the equations of stage 4 without a fitted number. The reasons
  are under verdict 4.
- **Solutions 5 and 6 at other D.** `rest_wave.py` lists one state of solution 5, at D 6, and none of solution 6.
- **Controls of the task that are not run:** the static solution of the wrong sign, and a state of another D. The
  controls run are the three `--mutate=` of `level`, `index` of `ratio` and `mass` of `split`.
- **Relations** ([RELATIONS.md](../RELATIONS.md)): the phase of $`T_0`$ bears on R098, and the wave's split on R099 and
  R100; the flat size has no row. R203, R208 and R087 are the reason that R was not computed.

## 4. Reproduce

The states are the raw folders `I1326-quiet-mm5`, `I1326-low4-mm5`, `I1326-low5-mm5`, `I1326-lowd-mm5` and
`I1326-s4low-win2` of choptuik-large-d-raw2, unpacked into one directory as in
[PERIOD_CLOSURE.md](PERIOD_CLOSURE.md) section 5, here `../core-states`.

```sh
for c in split ratio level; do python3 solver/newmath/rest_return.py $c ../core-states; done
```

The three commands exit 1: `split` misses its bar at solution 3, D 4 (last third 0.872), `ratio` at D 3.5 and `level` at
solution 2, D 4 (+5.5 %). Each `--mutate=` exits 1: `split --mutate=mass`, `ratio --mutate=index`,
`level --mutate=fixed_b`, `level --mutate=turns` and `level --mutate=ray`. The last misses the bar only at solution 2, D
4 (+5.0 %), as the real run does, and is no control: it shows that the level curve is a ray. `split --mutate=period` (h
taken 3 % too long) also exits 1, but only for the solution 3 row that the real run misses, so it does not fire.
