# The push behind the reversals, and the tilt left during a rest (#1326)

On the past light cone let $`g = \sqrt2\,d\phi/d\ln r`$, $`\tau = -\ln r`$, $`n = D - 2`$, $`s = \sqrt{D-1}`$. One
exact reversal obeys $`g' = (1-g^2)(s+g)`$ ([REVERSAL_FORMULA.md](REVERSAL_FORMULA.md)). For any solution define the
**push**

```math
P = \frac{g'}{1-g^2} - g ,
```

which is s in one exact reversal and −s in the next. In the terms of [REVERSAL_SWITCH.md](REVERSAL_SWITCH.md) it is the
field that switches the magnet.

![The tilt through one rest of solution 4 at D 4.8: solved, the two tails, their sum, and with the wave](../solver/newmath/reversal_push.svg)

**Verdict.**

1. **The push turns gradually, and two exact tails give most of why** (*derived for long rests; numerical evidence
   otherwise*). During a rest the last reversal still dies away while the next one grows. With nothing fitted their sum
   gives the tilt 1 − |g| through the rest within 21 % and 18 % on average for solutions 3 and 4, over up to two
   decades. For solution 5 they miss by 52 %.
2. **What is left is a small wave.** One number per state, the strength of the linear wave of
   [PERIOD_CLOSURE.md](PERIOD_CLOSURE.md), brings this to 13 % and 11 %. The bar set before, 5 %, is met by
   10 of 85 states. For solution 5 it stays at 29 %.
3. **The push is a square wave without its fast parts** (*numerical evidence*). Its first harmonic is that of a square
   wave of height s within 5 % for solutions 1 to 4 at D = 4.
4. **One harmonic is enough for solution 1** (*numerical evidence*). From D 4 to 60 it gives g on the light cone within
   5.2 % of its height. The harmonic is read from the solution, not derived.

## 1. The push at D = 4

| Solution | Δ/2 | turn from 0.8 s to −0.8 s, in ln r | in half periods | largest \|P\|/s | 1st harmonic | 3rd | 5th |
|---|---|---|---|---|---|---|---|
| 1 | 1.723 | 0.651 | 0.378 | 1.231 | 1.023 | 0.172 | 0.051 |
| 2 | 3.848 | 0.986 | 0.256 | 1.044 | 0.953 | 0.713 | 0.541 |
| 3 | 5.662 | 0.454 | 0.080 | 1.063 | 1.003 | 1.008 | 0.900 |
| 4 | 7.506 | 0.587 | 0.078 | 1.036 | 0.988 | 0.870 | 0.757 |

The harmonics are divided by 4/(πk), those of a square wave of height 1. A square wave with only its first harmonic
left has the height 4/π = 1.27. That is why solution 1 reaches 1.23: no larger push is at work.

The turn takes 0.45 to 0.99 of ln r in all four, while the half period grows from 1.7 to 7.5. So only the long periods
come close to a push that jumps.

## 2. The two tails

Near a rest at g = −1 let ε = 1 + g. The exact reversals before and after it leave

```math
\varepsilon = A\,e^{-2(s+1)\tau} + B\,e^{2(s-1)\tau},\qquad P = \frac{\varepsilon'}{2\varepsilon} + 1 = s\tanh 2s(\tau-\tau_0) .
```

This is *checked symbolically*. A and B follow from the exact reversal and the places of the two reversals, half a
period apart, so nothing is free. For two tails alone the turn of section 1 would take $`1.0986/\sqrt{D-1}`$ in ln r.
That forecast, within 15 %, missed: at D 4 the turn takes 1.55, 0.72 and 0.93 of it for solutions 2, 3 and 4.

The wave $`\delta y = e^{n\tau/2}v^{-\mu}`$, with v linear in τ and $`\mu = n\Delta/(4w_0)`$, adds to ε through
$`\delta y' = n(\delta y + 2\varepsilon)`$. Its strength C is fitted per state:

| D | solution | least ε, solved | two tails | rms miss | C | rms miss with the wave |
|---|---|---|---|---|---|---|
| 3.5 | 3 | 3.3×10⁻³ | 2.3×10⁻³ | 22 % | −2.3×10⁻³ | 19 % |
| 4.55 | 3 | 4.2×10⁻³ | 2.7×10⁻³ | 21 % | −6.1×10⁻³ | 4 % |
| 6 | 3 | 5.6×10⁻³ | 5.9×10⁻³ | 19 % | +2.0×10⁻³ | 18 % |
| 4 | 4 | 3.8×10⁻⁴ | 2.7×10⁻⁴ | 14 % | −5.0×10⁻⁴ | 11 % |
| 4.4 | 4 | 3.3×10⁻⁴ | 3.1×10⁻⁴ | 7 % | +1.2×10⁻⁴ | 6 % |
| 4.8 | 4 | 6.4×10⁻⁴ | 4.0×10⁻⁴ | 17 % | −1.3×10⁻³ | 4 % |
| 5.3 | 4 | 1.0×10⁻³ | 6.0×10⁻⁴ | 23 % | −1.9×10⁻³ | 15 % |
| 7 | 4 | 2.2×10⁻³ | 2.2×10⁻³ | 16 % | −7.1×10⁻⁴ | 15 % |
| 6 | 5 | 1.5×10⁻⁴ | 2.0×10⁻⁴ | 38 % | +5.5×10⁻⁴ | 32 % |
| 7 | 5 | 3.5×10⁻⁴ | 5.5×10⁻⁴ | 29 % | +1.0×10⁻³ | 21 % |

The miss is over the part of the rest with ε below 0.02. C changes sign several times as D falls. That is what swings
the time of the turn. What sets C is open.

## 3. Solution 1 from D 4 to 60

| D | 1st harmonic, share | its height | largest rate, solved | worst miss of the rebuilt g | loss per unit of frequency |
|---|---|---|---|---|---|
| 4 | 1.023 | 2.26 | 0.817 | 2.9 % | 0.466 |
| 8.25 | 0.751 | 2.57 | 0.793 | 5.2 % | 0.331 |
| 10 | 0.675 | 2.58 | 0.765 | 4.2 % | 0.342 |
| 16.76 | 0.485 | 2.45 | 0.675 | 2.2 % | 0.375 |
| 26.08 | 0.350 | 2.23 | 0.588 | 2.2 % | 0.369 |
| 39 | 0.254 | 1.99 | 0.509 | 3.1 % | 0.335 |
| 60 | 0.175 | 1.71 | 0.429 | 4.0 % | 0.336 |

- **Rebuilt:** the periodic solution of $`g' = (1-g^2)(P+g)`$ with P its first harmonic alone. A forecast of 2 % for the
  miss failed.
- **The height of the push hardly moves,** 1.7 to 2.6, while s grows from 1.7 to 7.7. So the share falls, more slowly
  than exponentially in D.
- **The higher harmonics fall exponentially with their frequency** πk/(Δ/2), as those of any analytic function do. The
  rate stays between 0.32 and 0.47 from D 4 to 60.
- With the third harmonic in place of the first the bar of 6 % fails at every D.

## 4. Tried and refuted

- **The outgoing wave as the source.** On the cone $`q = \sqrt2\,r\phi_v/r_v`$ turns before the push does. But it
  follows from g by an equation solved inward along the cone, so it cannot be the cause.
- **Light from the center's own reversal** reaches the light cone only after the push has turned.
- **One filter for all solutions.** The shares left at one frequency differ from solution to solution (section 1).

The first two were looked at without a script in this repository, so no numbers are given.

## 5. Reproducing

With `../core-states` as in [REVERSAL_CORE.md](REVERSAL_CORE.md) section 6, and I1326-low5-mm5 and I1326-third96-mm5
beside it:

```sh
python3 solver/newmath/reversal_push.py exact
for c in push high tilt; do python3 solver/newmath/reversal_push.py $c ../core-states; done
python3 solver/newmath/reversal_push.py plot --check
```

Planted faults that exit 1: `exact --mutate=rate`, `push --mutate=sqrt_n`, `high --mutate=third`, `tilt --mutate=sqrt_n`
and `swap`. The bar of `tilt`, 25 %, was set after the numbers were seen.
