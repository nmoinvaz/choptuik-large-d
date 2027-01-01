# AIM_TUNE_D4: strength tuned and end point refitted, starting near solution 2 at D = 4 (#1331)

## Forecast

Written at 2027-01-01 10:26 UTC, before any run on a border at D = 4. What had been run: the D = 12 borders of
[AIM_TUNE.md](AIM_TUNE.md), and nothing at D = 4. Earlier runs at D = 4, with the end point held or tuned outside the
run, never showed solution 1 after solution 2 ([CASCADE.md](CASCADE.md), [CASCADE_DD.md](CASCADE_DD.md)).

**Claim.** With the strength tuned and the end point refitted at every central zero, a start next to solution 2 at D = 4
goes over to solution 1. On it:

| quantity | forecast |
| :-- | :-- |
| zeros of the central d phi/du, spaced in ln(T − u) by | 1.7227262 (gap ratio 0.17858) |
| largest 2m/r in a half period | 0.53 |
| the two ends of the border separate by, per half period | 100.2 |

**How much double-double can show.** It holds about 32 digits and each half period costs 2. The grid's operators lose
about 5 digits. So 12 zeros shared by both ends, and 10 to 14 would not surprise me. Of these, 0 or 1 are near solution
2, whose fastest mode grows by 65,000 per half period. The approach to solution 1 takes a few more, since its slowest
decaying mode falls by 0.21 per half period. That leaves 8 to 10 zeros on solution 1.

**What would refute it.** All of the following on a border that both ends share for 8 zeros or more, on two grids, with
the known case (a start on solution 1) holding solution 1 through the same code:

- no stretch of 3 or more half periods with gap ratio within 0.01 of 0.1786 and profile within 0.1 of solution 1; or
- such a stretch, but the two ends separate on it by a factor that is not 100.2 within 2 %.

A run that shares fewer zeros, or a known case that fails, decides nothing.

## Result

Numerical evidence. A collapse started next to solution 2 at D = 4 goes over to solution 1 once its strength is tuned
and the scale is refit at every central zero. This holds for one sign of the perturbation. With the other sign, no
strength gives a run with zeros past the second.

## Method

`solver/matter/aim_tune_d4.py` is `aim_tune.py` with the constants of D = 4. D = 4 needed four changes. Each was found
by a run that failed without it.

| change | why |
| :-- | :-- |
| the domain at a zero is 20/√\|∂_u ∂_r φ\| at the center; between zeros it is at most 24/Q | the gaps shrink 5.6 times per half period in solution 1 and 47 times in solution 2, so no fixed multiple of the last gap fits both |
| a zero counts down to 0.002 of the last gap (D = 12: 0.08) | solution 2's ratio is 0.021: at 0.08 its second zero was dropped, and with it every later one |
| only a horizon counts as collapse | a run whose edge reaches the center with 2m/r between 0.01 and 0.8 is not yet decided |
| a held-end run ends at T − u = 10⁻¹¹ T (D = 12: 10⁻⁶ T) | at 10⁻⁶ T it stops at the sixth zero |

The references are states at a zero in that frame. Solution 1's is a fixed point of the half-period map. Solution 2's
is read from the stored data and is not iterated. At J = 240 they give:

| | Δ | stored | growth rates | stored |
| :-- | :-- | :-- | :-- | :-- |
| solution 1 | 3.4454623 | 3.4454524 | 2.67407 | 2.6741 |
| solution 2 | 7.6963078 | 7.6963085 | 2.87745, 1.76141, 1.11300 | 2.8774, 1.7614, 1.1130 |

A start is solution 2's state plus ε times one of its growing modes, ε relative to the largest φ. The strength 1 + p
multiplies it. Mode 2 grows by 878 per half period and mode 3 by 72.

Two rules apply only to the controls, which hold the end time fixed. Such a run ends at T − u = 10⁻¹¹ T, and one
whose field blows up before that counts as a collapse.

D = 12 keeps its limit of 0.08. At 0.002 there, 43 of the 50 run ends give the same zeros bit for bit. Of the other
seven, one differs after the zeros its two ends share. Six are held-end controls, which still show no stretch on
solution 1.

## The other sign

With +ε the border p still exists, but its runs have two to four zeros and none near solution 1. The edge reaches the
center with 2m/r between 0.01 and 0.8, and a strength 10⁻⁹ higher forms a horizon. Wider domains give the same. So a
start next to solution 2 has one side on which the border is solution 1 and one on which this code finds no echoing
border. What the second side collapses to was not identified.

## Controls

The start ε = −10⁻³ of mode 2 on J = 160, its strength tuned with the end time held at T instead of refit:

| end time held at | zeros the two ends share | what they show |
| :-- | :-- | :-- |
| the refit runs' T | 11 | solution 1 at zeros 5 to 10, then lost |
| 0.1 % later | 5 | no three zeros in a row on solution 1 |
| 0.1 % earlier | 2 | no zeros on solution 1 |

Held at the right T, the run leaves solution 1 where T − u reaches 7 × 10⁻⁹. That is the difference between the end
times of the two frames, which cut the grid differently.

With the horizon test's sign turned there is no border. The check also fails, as it must, with solution 2's profile in
place of solution 1's, with the growth rate 5 % high, and with the known case's strength moved by 10⁻⁴.

## Second program

`solver/matter/aim_tune_d4_referee.py` takes the state at one zero and evolves it to the next with
`family_referee.py`'s own program: another field variable, another gauge and another grid. It does this for ten zeros
of the run n_m2e3_J160. At its finest grid the time to the next zero agrees to 1.3 × 10⁻⁵ and the profile to
1.2 × 10⁻⁴, and both improve with resolution. With the source term raised by 0.1 % all ten steps fail.

This checks the field equations along the run. It does not tune a border of its own.
