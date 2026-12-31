# How many pairs of light rings a solution has, and where each pair ends (#1335)

Written by Claude under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). Rays
and their return map over a half period are those of [LIGHT_RAYS_HIGHER.md](LIGHT_RAYS_HIGHER.md) (gauge of Reiterer and
Trubowitz); the pairs and their ends are those of [RING_MAP.md](RING_MAP.md) and [RING_END.md](RING_END.md). Code
[ring_resonance.py](../solver/newmath/ring_resonance.py), figures
[ring_resonance_count.svg](../solver/newmath/ring_resonance_count.svg) and
[ring_resonance_ends.svg](../solver/newmath/ring_resonance_ends.svg)
([plot_ring_resonance.py](../solver/newmath/plot_ring_resonance.py) `--check`), tables
`solver/newmath/ring_resonance_*.csv`. Raw logs are in the folder `I1335-ringswing-win2` of the second raw-data
repository.

**Verdict (*numerical evidence*).** A further pair of light rings is a resonance, and the missing component is the push
of one harmonic of the pulsing at the ring's own frequency. Call n the number of small oscillations (librations) that
light makes about the stable ring in a half period, in the background averaged over the half period. A further pair m
belongs to the whole number m. It does not end at n = m, but above it, because the m-th harmonic of the pulsing drives
the oscillation: the two periodic rays exist while

```math
n - m > \delta \simeq 3\left(\frac{\kappa F^{2}}{4}\right)^{1/3},
```

with κ the fall of the ring's frequency with its amplitude and F the strength of harmonic m, both read from the averaged
ring. The last pair (m = 0) is not a resonance: the pulsing moves its end at second order only.

* In the full, pulsing metric the rotation number of each pair's rings goes to exactly m at its end (six pairs).
* Turning the pulsing on with strength s, a further pair's end moves like s^(0.66), the last pair's like s², and each
  line runs into the end of the averaged background at s = 0.
* At full strength the leading formula overshoots n − m by +25 %, +32 % and +21 %, so its predicted ends are low by
  0.036 to 0.048 in D. It is exact as s → 0 (+1 % at s = 0.001).
* Its next orders land on the full equations at small s. At full strength they do not converge: the best reaches
  0.006 and 0.022 in D for two of the three ends and helps the third not at all.
* Averaging the pulsing away at higher order, which was the first candidate, does not give the whole numbers: no order
  up to four brings the three ends within 0.33 of them.
* The extra pairs just above D = 3 are resonances too, with the whole numbers 2 (solution 2) and 3 (solution 3).
  Solution 1, Choptuik's, has one as well, with the whole number 1, below D = 3.0296. There the count n of the averaged
  ring is not enough; the rotation number of that ring under the full pulsing decides.
* Solution 4's three further pairs, forecast to end at D 3.64, 3.41 and 3.22 before their rings were looked for, end at
  3.650, 3.387 and 3.203.

## 1. The count is a resonance

The rotation number of a closed ray is the angle that a tangent vector of the linearized flow turns over a half period,
divided by 2π and followed without losing whole turns (`ring_resonance.py count`). For the unstable ring it is exactly a
whole number; for the stable ring it falls towards that number at the end.

| pair | end D | rotation number at the end | above it at end − 3×10⁻⁶ | power of the distance | above it at the last stored D |
|---|---|---|---|---|---|
| solution 1, last | 3.462656 | 0 | 0.032 | 0.252 | 0.179 (D 3.45986) |
| solution 2, second | 3.338275 | 1 | 0.026 | 0.255 | 0.167 (D 3.33438) |
| solution 2, last | 3.741222 | 0 | 0.043 | 0.253 | 0.370 (D 3.73125) |
| solution 3, third | 3.253769 | 2 | 0.023 | 0.258 | 0.346 (D 3.22) |
| solution 3, second | 3.505212 | 1 | 0.040 | 0.253 | 0.274 (D 3.5) |
| solution 3, last | 3.870494 | 0 | 0.063 | 0.258 | no stable ring at a stored D |

The limits are within 2.2×10⁻⁴ of the whole numbers. The test set beforehand asked for a value within 0.05 at the last
stored D and for a square-root approach. Both **fail** as written. The approach is a fourth root: the trace of the
return map leaves 2 like √(D_end − D), and the rotation number leaves the whole number like the square root of that. The
last stored D are too far from the ends for a fourth root to be small.

From D = 3.05 up the three solutions have six pairs in all (section 9 has those below): three with the whole number 0,
two with 1 and one with 2.

## 2. The ends move from the averaged background as the resonance predicts

Take the metric function of the rays as its average plus s times its pulsing part, and follow each end from s = 1 down
(`ring_resonance.py ends`; the figure *ring_resonance_ends.svg*). Here the average is that of the rays' Hamiltonian,
which section 4 explains.

| pair | end at s = 0 (averaged) | end at s = 1 | power of s, 0.001 to 0.01 | n = m at s = 0 |
|---|---|---|---|---|
| solution 1, last | 3.46044 | 3.46266 | 2.000 | 0 |
| solution 2, second | 3.49963 | 3.33828 | 0.662 | 1 |
| solution 2, last | 3.73761 | 3.74122 | 2.000 | 0 |
| solution 3, third | 3.35625 | 3.25377 | 0.660 | 2 |
| solution 3, second | 3.71964 | 3.50521 | 0.662 | 1 |
| solution 3, last | 3.89840 | 3.87049 | 2.001 | 0 |

A resonance gives the power 2/3, averaging at second order gives 2. With the mean of ρ or of ρ⁻² as the average the
further pairs give 0.64 to 0.66 as well. With s held at 0 the true ends do not come out (`--mutate=s0`, exit 1).

## 3. The driven oscillator, from the averaged ring alone

Near its ring the averaged Hamiltonian is n I − κ I²/2 in the action I. In the frame turning with harmonic m the pulsing
adds s F (w + w̄), and two periodic solutions meet at n − m = 3(κ s² F²/4)^(1/3), at the distance |w| = (s F/2κ)^(1/3)
from the averaged ring (`ring_resonance.py drive`, `resonant`; `derive` checks the two formulas with sympy). Nothing is
fitted.

| pair | κ | F | δ | n − m at the true end | δ above it | end predicted | true end |
|---|---|---|---|---|---|---|---|
| solution 2, second | 0.953 | 0.127 | 0.471 | 0.376 | +25 % | 3.290 | 3.338 |
| solution 3, third | 1.078 | 0.121 | 0.473 | 0.359 | +32 % | 3.218 | 3.254 |
| solution 3, second | 1.523 | 0.172 | 0.673 | 0.558 | +21 % | 3.461 | 3.505 |

The bar set for this candidate was a power within 0.05 of 2/3 and δ within 20 % at two of the three ends. The power
**passes**. The size **fails**: no end is within 20 % (the closest is 21 %). The excess is a matter of order: it falls
roughly like s^(1/3) as the pulsing is weakened.

| s | 0.001 | 0.01 | 0.1 | 0.3 | 1 |
|---|---|---|---|---|---|
| δ above n − m, solution 2 second | +1.1 % | +2.3 % | +5.7 % | +10 % | +25 % |
| δ above n − m, solution 3 third | +1.2 % | +3.0 % | +9.2 % | +17 % | +32 % |
| δ above n − m, solution 3 second | +0.8 % | +1.4 % | +2.6 % | +5.4 % | +21 % |

The distance of the merged ring from the averaged one agrees as well at small s (0.0321 against 0.0320, 0.0337 against
0.0336, 0.0304 against 0.0304 at s = 0.001) and is 20 % to 100 % too large at s = 1.

### The next orders of the driven oscillator

`ring_resonance.py normal` carries the resonant normal form further, counting |w| as ε, s as ε³ and n − m as ε². Order
4 is the formula above. Order 5 adds the push of harmonic 2m on w². Order 6 adds the change of κ and of the push with
the amplitude, and the push of harmonic 3m on w³. The end on the normal form minus the end on the full equations, in D:

| pair | s | order 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|
| solution 2, second | 0.01 | −1.9×10⁻⁴ | −7.0×10⁻⁶ | −1.9×10⁻⁶ | −2.5×10⁻⁶ | +1.9×10⁻⁷ |
| solution 3, third | 0.01 | −1.7×10⁻⁴ | −2.6×10⁻⁵ | −2.1×10⁻⁵ | +2.8×10⁻⁶ | +6.9×10⁻⁷ |
| solution 3, second | 0.01 | −1.7×10⁻⁴ | +5.8×10⁻⁵ | −1.0×10⁻⁶ | −7.7×10⁻⁶ | +6.7×10⁻⁷ |
| solution 2, second | 0.3 | −0.0083 | −0.0036 | −0.0018 | −0.0020 | −0.0003 |
| solution 3, third | 0.3 | −0.0090 | −0.0046 | −0.0046 | +0.0030 | +0.0018 |
| solution 3, second | 0.3 | −0.0059 | −0.0040 | −0.0027 | −0.0082 | −0.0034 |
| solution 2, second | 1 | −0.048 | −0.041 | −0.015 | −0.006 | lost |
| solution 3, third | 1 | −0.036 | −0.022 | −0.024 | +0.025 | +0.039 |
| solution 3, second | 1 | −0.044 | lost | lost | +0.080 | lost |

At small s the series lands on the full equations (order 8 within 10⁻⁶ in D at s = 0.01), so the resonance and its terms
are all of the shift. At full strength it does not converge: the merged ring sits at |w| ≈ 0.4, and past order 5 or 7
the terms stop helping. Folds are lost on the way up in s: solution 3's second pair above s = 0.85 at order 5, 0.68 at
order 6 and 0.32 at order 8, solution 2's second pair above 0.64 at order 8. The order 7 value of solution 3's second
pair at s = 1 was found by a fresh start and may be another fold. Without the push of harmonic 2m the higher orders do
not move from order 4 (`--mutate=pump`, exit 1).

## 4. The average is that of the rays' Hamiltonian

A ray moves by the Hamiltonian ξπ + √(π² + ρ²/(μξ)²), so the first-order average is the mean of that square root, which
is no single mean of ρ. Different means of ρ give different n at the same end (`ring_resonance.py means`):

| average | n at 3.33829 (solution 2) | n at 3.25372 (solution 3) | n at 3.50520 (solution 3) |
|---|---|---|---|
| mean of the Hamiltonian | 1.376 | 2.359 | 1.558 |
| mean of ρ | 1.362 | 2.328 | 1.539 |
| mean of ln ρ | 1.337 | 2.263 | 1.506 |
| mean of 1/ρ | 1.315 | 2.210 | 1.476 |
| mean of ρ⁻² | 1.294 | 2.169 | 1.451 |

The values 1.29, 2.17 and 1.45 that set the question are those of the mean of ρ⁻². That average moves linearly in s, not
at second order, so it is not a consistent starting point. The proper one misses the whole numbers by more: 0.38, 0.36
and 0.56.

## 5. Averaging at higher order

The averaged Hamiltonian was built order by order in 1/frequency with Lie transforms
([Deprit, Celest. Mech. 1, 12](https://link.springer.com/doi/10.1007/BF01230629); `ring_resonance.py average`). Its
second-order term is −Σ {a_k, b_k}/(2k) for the pulsing Σ (a_k cos kθ + b_k sin kθ) (`derive`, sympy), and the code's
series reproduces the exact rotation number of a solvable pair order by order (`planted`).

| order | solution 2 second (1) | solution 3 third (2) | solution 3 second (1) |
|---|---|---|---|
| 1 | 1.376 | 2.359 | 1.558 |
| 2 | 1.392 | 2.383 | 1.585 |
| 3 | 1.339 | 2.361 | 1.477 |
| 4 | 1.408 | 2.575 | 1.625 |

The test asked that second order bring all three within 0.05 of the whole number. It **fails**, and no order up to four
does. The exact second order in the pulsing, computed from rotation numbers at small s (`second`), is carried by the
harmonic of the pair's own whole number:

| pair | from harmonic 1 | from harmonic 2 | from all | n at s = 0 (mean of ρ) |
|---|---|---|---|---|
| solution 2, second | −0.192 s² | −0.016 s² | −0.205 s² | 1.362 |
| solution 3, third | −0.048 s² | −0.270 s² | −0.345 s² | 2.328 |
| solution 3, second | −0.272 s² | −0.079 s² | −0.392 s² | 1.539 |

That is the small denominator of a near resonance. Averaging in the frame that turns with harmonic m, which keeps the
resonance whole (`resonant`), follows the full equations to 10⁻⁵ in D at s = 0.001. At s = 1 its second order gives the
ends 3.159 (solution 2, true 3.338), 3.253 (solution 3 third, true 3.254) and 3.369 (solution 3 second, true 3.505), and
its third order loses the fold at s between 0.07 and 0.21. The series does not converge at full strength.

The last pairs have no resonance, and there the static end plus second order is close:

| pair | true end | averaged (s = 0) | second order |
|---|---|---|---|
| solution 1, last | 3.46268 | 3.4604 | 3.4625 |
| solution 2, last | 3.7412 | 3.7376 | 3.7437 |
| solution 3, last | 3.8704 | 3.8984 | 3.9142 |

## 6. Solution 4, predicted before its rings were looked for

The prediction, pushed to the raw folder before any search below D = 5: at D 3.9 solution 4 has one pair (n = 0.955 is
below 1), and its last pair ends at D 4.04 (second order; 4.02 from the averaged background).
[LIGHT_RAYS_HIGHER.md](LIGHT_RAYS_HIGHER.md) had already found no ring from D = 5 up.

* `light_rays_higher.py rings` found **no** ring at D 3.8, 3.9, 4.0, 4.1, 4.2 and 4.3.
* Following the fold of the averaged background up to full strength (`ring_resonance.py blind`) gives a pair that ends
  at **D 3.9275**. At D 3.9 its two rings have traces +54.8 and −35.1. The other program's integrator closes the first
  from a local grid (distance 6×10⁻⁹). The start grid of `rings` misses both.
* So the count at D 3.9 is right as far as it was tested (one pair; that the grid finds no other is not a proof), and
  the end is **0.11 below the prediction**. For solution 4 second order is far from enough even at small s: the s² term
  of this end is −0.11 s², second order gives +0.019 s², and orders 5 and 6 give −0.109 s².

**Further pairs of solution 4, predicted below D = 3.9.** States at D 3.4 to 3.7 came later, and states at D 3.2 to
3.35 later still. Before any search below D = 3.8 the prediction was pushed to the raw folder: the pairs m = 1 and 2 end
at D 3.64 and 3.41 (the leading formula, 3.597 and 3.37, plus the 0.043 by which it came out low on solutions 2 and 3),
and m = 3 at 3.22. On the full equations (`further`):

| pair | predicted | found | rotation number there | miss |
|---|---|---|---|---|
| m = 1 | 3.64 | 3.6496 | 1.00000 | +0.010 |
| m = 2 | 3.41 | 3.3869 | 2.00000 | −0.023 |
| m = 3 | 3.22 | 3.2028 | 3.00000 | −0.017 |

The end of m = 3 is 0.0028 above the state at D 3.2, and it stays at 3.202814 with the state at 3.225, 3.25 or 3.3 left
out. Just below an end, `further` asks for the pair's own two rings: one with rotation number m and trace above 2, one
with rotation number in (m, m + 1/2]. Keeping any two rings there instead (`--mutate=partner`, exit 1) takes the
period-doubled ring of m = 2 (rotation number 2.5) for a ring of m = 3.

The further pairs at the stored states (`census`, `ring_resonance_s4_pairs.csv`). The forecast counted 3 pairs at D 3.3
and 4 at 3.2, the last pair included.

| D | n of the averaged ring | further pairs on the full equations |
|---|---|---|
| 3.3 | 2.92 | 1, 2 |
| 3.25 | 3.15 | 1, 2 |
| 3.225 | 3.27 | 1, 2 |
| 3.2 | 3.40 | 1, 2, 3 |

At D 3.25 and 3.225 n is above 3 and there is no third pair, since n − 3 has to exceed δ. The last pair is left out of
the census: its unstable ray has trace 10⁵ at D 3.3 and was not followed below.

A second program agrees on which states have the pair. The net of `ring_map.py pairs` finds both rings of m = 3 at
D 3.2 without being given them, and no ray with rotation number 3 at D 3.225, 3.25 and 3.3
(`ring_resonance_s4_search.csv`). `ring_closed_check.py` (its own integrator, on the D 3.2 state with no interpolation
in D) closes both at x = 0.080032 and 0.083436 with traces +1.3353 and +2.4423, and gives the same on that state solved
on other nodes. Neither gives an end of its own, since only one stored state lies below it.

## 7. More pairs come from the faster oscillation

In the averaged background (mean of the Hamiltonian; `ring_resonance.py periods`), with T the half period, ω the ring's
frequency and n = ωT/2π:

| D | solution | T | ω | n |
|---|---|---|---|---|
| 3.2 | 1 | 1.005 | 5.16 | 0.825 |
| 3.2 | 2 | 1.568 | 7.09 | 1.769 |
| 3.2 | 3 | 1.635 | 9.89 | 2.574 |
| 3.3 | 1 | 1.042 | 3.84 | 0.637 |
| 3.3 | 2 | 1.535 | 6.04 | 1.475 |
| 3.3 | 3 | 1.583 | 8.69 | 2.190 |
| 3.5 | 1 | 1.070 | no ring | no ring |
| 3.5 | 2 | 1.466 | 4.28 | 0.999 |
| 3.5 | 3 | 1.490 | 6.63 | 1.572 |

From solution 1 to 2 the half period and the frequency grow about equally (+56 % and +37 % at D 3.2, +47 % and +57 % at
3.3). From solution 2 to 3 the half period hardly grows (+4 %, +3 %, +2 %) and the frequency does (+40 %, +44 %, +55 %).

## 8. Prior work

[LIT_REVIEW.md](LIT_REVIEW.md) has the addendum for this issue. The closest work read, on massive particles in
time-periodic spacetimes, has the resonance of a driven orbit. No counting of light rings by resonances was found in
that search.

## 9. The extra pairs just above D = 3

[RING_MAP.md](RING_MAP.md) section 6 has one more pair near the center for solutions 2 and 3, and for solution 1 finds
only two rings at D 3.0475. `ring_resonance.py low` takes the ring of the averaged background at each stored state,
follows it to full pulsing, and finds the ends.

The counts on the stored states (all of them in `ring_resonance_low.csv`):

| solution | D | n | n with the mean of ρ⁻² | rotation number, full pulsing |
|---|---|---|---|---|
| 1 | 3.00085 | 2.021 | 1.583 | 1.769 |
| 1 | 3.01 | 1.559 | 1.357 | 1.404 |
| 1 | 3.028 | 1.358 | 1.229 | 1.136 |
| 1 | 3.0475 | 1.244 | 1.148 | ring lost at s = 0.68 |
| 2 | 3.01 | 2.937 | 2.116 | 2.500 |
| 2 | 3.02 | 2.743 | 2.108 | 2.440 |
| 2 | 3.05 | 2.444 | 2.013 | ring lost at s = 0.98 |
| 3 | 3.0026 | 4.321 | 2.627 | ring lost at s = 0.10 |
| 3 | 3.0065 | 4.044 | 3.006 | 3.193 |
| 3 | 3.01 | 3.922 | 3.086 | 3.264 |
| 3 | 3.0145 | 3.813 | 3.102 | 3.230 |
| 3 | 3.05 | 3.394 | 2.975 | ring lost at s = 0.73 |

Near D = 3 solution 2 has states here only at D 3.01, 3.02 and 3.05, and solution 1 none at D 3.04375.

| pair | whole number | ends at D | rotation number there | n − m there | δ there | end by the leading formula |
|---|---|---|---|---|---|---|
| solution 1 | 1 | 3.029643 | 1.00000 | 0.346 | 0.368 | 3.0248 (−0.0049) |
| solution 2 | 2 | 3.048226 | 2.00000 | 0.457 | 0.397 | 3.0594 (+0.0111) |
| solution 3, upper | 3 | 3.018843 | 3.00000 | 0.734 | 0.490 | 3.0489 (+0.0301) |
| solution 3, lower | 3 | 3.005974 | 3.00000 | 1.068 | 0.536 | none |

* The stable ray of each extra pair **is** the ring of the averaged background, followed to full pulsing. The pulsing
  lowers its rotation number well below n: at D 3.01 from 1.56 to 1.40, from 2.94 to 2.50 and from 3.92 to 3.26 for
  solutions 1 to 3. The pair exists while the full number is above m.
* Outside that window the ring is lost before the pulsing is full, with its rotation number near a whole one.
* Solution 3's full number falls back to 3 at D 3.0060, where its pair ends downward. n does not: it rises to 4.32 at D
  3.0026. The count with the mean of ρ⁻² does pass 3 there (3.006 at D 3.0065, 2.89 at D 3.005), but it passes 3 again
  only between D 3.043 and 3.05, not at 3.0188.
* **Solution 1's second pair.** The prediction, pushed before any search: whole number 1, an upper end between D 3.015
  and 3.030, present at D 3.005 and 3.01. The net of `ring_map.py pairs`, down to x = 0.005, finds both rays at every
  state from D 3.00175 to 3.028 and neither at D 3.0475 (`ring_resonance_low_search.csv`). The unstable one has rotation
  number 1 from D 3.007 up; below that it passes inside x = 0.02, where the rotation numbers' integrator has no
  background. At D 3.00085 and below the net finds the stable ray only, so the lower end of this pair is not known.
* A second integrator (`ring_closed_check.py`: scipy's DOP853 on a spline of ρ; it shares the state reader and the
  Hamiltonian) closes both rays at D 3.01 and 3.028 with the same x, y and trace to 7, 5 and 4 digits. At D 3.0475 a
  start near the lost pair does not close.
* n is above 1 for solution 1 at D 3.0475 (1.24) without a second pair there. "n above the whole number" is not the
  rule; n − m above δ comes within 0.012 in D of the ends for solutions 1 and 2, and only 0.030 for solution 3.
* The drive is large here: δ is 0.37, 0.40 and 0.49 at the upper ends, which is 0.053, 0.053 and 0.030 in D at the local
  slope of n.

## 10. What is not settled

* The size of δ at full strength: the series of section 3 does not converge there.
* Why the last end of solution 3, and more so of solution 4, is so far from second-order averaging at full strength.
* Solution 4's last pair below D = 3.3, where its unstable ray was not followed.
* The lower end of solution 1's second pair, and whether a pair of whole number 2 exists for it near D = 3.
* The rotation numbers and ends rest on one interpolation of the stored states in D (the largest miss with a state left
  out is 2.5×10⁻⁴ in ρ/μ for ξ < 0.6; `loo`). No second program computes the rotation numbers.

## 11. Commands

From the repository root, with `S` = `solver/newmath/ring_resonance.py`, `STATES` the states of solutions 1 to 3
(raw-data folder `I1335-lightpage/states`), `STATES4` those of solution 4 (`I1326-low4-mm5` and `I1326-s4modes-mm5`),
and `BG`, `BG4` two empty directories. `STATESLOW` are the states near D = 3: solution 1 from `I1328-rt-low-grids` and
`I1335-hidring-macm3`, solution 2 from `I1335-hidring-macm3` and `I1335-lightpage`, solution 3 from
`I1326-lowd-mm5/rt/rtwalk` of the first raw-data repository, named `sK_D.rts`. `STATES4LOW` adds the states of
`I1326-s4low-win2/walk` to `STATES4`, one for each D: at 3.2, 3.25 and 3.3 those on 192 harmonics, at 3.5 and 3.6 on
128, at 3.225, 3.35, 3.4, 3.45 and 3.7 on 160. The tables named are those in `solver/newmath/`. Every command exits 0,
or prints a FAIL line and exits 1. `drive`, `resonant`, `predict`, `periods` and `curve` only write their tables and
have no test of their own. Float64 only; the fits are in double-double (`requirements-dd.txt`).

| Command | Table | Exit and decisive line |
|---|---|---|
| `python3 $S sample STATES/*.rts --bg=BG` | | 0; a corrupt state file 1 |
| `python3 $S loo --bg=BG --out=ring_resonance_loo.csv` | ring_resonance_loo.csv | 0; with `--mutate=period` 1 |
| `python3 $S planted` | | 0; `--mutate=period`, `bracket`, `harmonic`, `kappa` each 1 |
| `python3 $S derive` | | 0; `--mutate=generator`, `bracket`, `fold` each 1 |
| `python3 $S count --bg=BG --out=ring_resonance_count.csv` | ring_resonance_count.csv | 1: the two tests of section 1 fail, the rest pass; `--mutate=period`, `end` fail other tests |
| `python3 $S ends --bg=BG --out=ring_resonance_ends.csv` | ring_resonance_ends.csv | 0; `--mutate=s0`, `harmonic`, `join` each 1 |
| `python3 $S drive --bg=BG --out=ring_resonance_drive.csv` | ring_resonance_drive.csv | 0 |
| `python3 $S resonant --bg=BG --ends=solver/newmath/ring_resonance_ends.csv --out=ring_resonance_turning.csv` | ring_resonance_turning.csv | 0 |
| `python3 $S normal --bg=BG --ends=solver/newmath/ring_resonance_ends.csv --out=ring_resonance_normal.csv` | ring_resonance_normal.csv | 0; with `--mutate=pump` 1 |
| `python3 $S means --bg=BG --out=ring_resonance_means.csv` | ring_resonance_means.csv | 0; `--mutate=swap` 1 |
| `python3 $S average --bg=BG --order=3 --out=ring_resonance_average.csv` | ring_resonance_average.csv | 0; `--mutate=harmonic`, `bracket` each 1 |
| `python3 $S second --bg=BG --out=ring_resonance_second.csv` | ring_resonance_second.csv | 0; `--mutate=family` 1 |
| `python3 $S periods --bg=BG --out=ring_resonance_periods.csv` | ring_resonance_periods.csv | 0 |
| `python3 $S curve --bg=BG --out=ring_resonance_curve.csv` | ring_resonance_curve.csv | 0 |
| `python3 $S sample STATES4/*.rts --bg=BG4` | | 0 |
| `python3 $S predict --k=4 --D=3.9,3.8,4.1,4.3,4.5 --bg=BG4 --out=ring_resonance_predict.csv` | ring_resonance_predict.csv | 0 |
| `python3 $S blind --k=4 --bg=BG4 --out=ring_resonance_blind.csv` | ring_resonance_blind.csv | 0; `--mutate=period`, `guess`, `rings` each 1 |
| `python3 $S sample STATESLOW/*.rts --bg=BGLOW` | | 0 |
| `python3 solver/newmath/ring_map.py pairs BGLOW/s1_*.npz --solution=1 --xmin=0.005 --nx=56 --csv=ring_resonance_low_search.csv` | ring_resonance_low_search.csv | 0 |
| `python3 $S low --bg=BGLOW --search=solver/newmath/ring_resonance_low_search.csv --out=ring_resonance_low.csv --ends_out=ring_resonance_low_ends.csv` | ring_resonance_low.csv, ring_resonance_low_ends.csv | 0; `--mutate=whole` 1 |
| `python3 $S sample STATES4LOW/*.rts --bg=BG4LOW` | | 0 |
| `python3 $S further --k=4 --m=1 --start=3.87 --D=3.6 --bg=BG4LOW --out=ring_resonance_further.csv` | ring_resonance_further.csv | 0; `--mutate=whole` 1 |
| `python3 $S further --k=4 --m=2 --start=3.56 --D=3.38 --bg=BG4LOW --out=ring_resonance_further_m2.csv` | ring_resonance_further_m2.csv | 0 |
| `python3 $S further --k=4 --m=3 --start=3.28 --D=3.2 --bg=BG4LOW --out=ring_resonance_further_m3.csv` | ring_resonance_further_m3.csv | 0; `--mutate=whole`, `partner` each 1 |
| `python3 solver/newmath/ring_map.py pairs BG4LOW/s4_3.2_*.npz BG4LOW/s4_3.225_*.npz BG4LOW/s4_3.25_*.npz BG4LOW/s4_3.3_*.npz --solution=4 --xmin=0.005 --nx=56 --csv=ring_resonance_s4_search.csv` | ring_resonance_s4_search.csv | 0 |
| `python3 $S census --k=4 --m=3 --D=3.3,3.25,3.225,3.2 --end=solver/newmath/ring_resonance_further_m3.csv --search=solver/newmath/ring_resonance_s4_search.csv --bg=BG4LOW --out=ring_resonance_s4_pairs.csv` | ring_resonance_s4_pairs.csv | 0; `--mutate=end` 1 |
| `python3 solver/newmath/ring_closed_check.py STATES4LOW/s4_3.2.rts 0.08003 -0.6123 0.08344 -0.9320` | | 0 |
| `python3 solver/newmath/plot_ring_resonance.py --check` | the two figures | 0; `--mutate=drop` 1 |
