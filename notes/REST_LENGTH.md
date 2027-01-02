# What sets the length of a rest (#1326): forecasts

Written 2027-01-02 03:34 UTC, before any computation of this task. Notation of [PERIOD_CLOSURE.md](PERIOD_CLOSURE.md):
$`n = D - 2`$, $`s = \sqrt{D-1}`$, $`w_0 = 2\,\mathrm{arcoth}\,s`$, h half the period, d = nh/2, f the rate that one solution
adds at the center, $`X_c`$ the core's size over the light cone's at the center's reversal, G the growing part on the light
cone when the rest begins.

**Known to me before writing:** all notes named in the task, REST_RETURN.md, the tables quoted in them, round 99 with the
powers 1.49 (D 3.5), 2.28 (4), 3.26 (4.5), 4.47 (5), 6.8 to 7.1 (6), 16 to 47 (7), the slopes of the push 2.3e-2 and
1.4e-3 for solutions 2 and 3, and the turns added by solutions 5 to 7 with the real index. Formula A1 was checked by hand
against the first five powers before it was written down, so it is no forecast there.

**Kept unused until the end:** D 4.5 (solutions 4 to 6), D 5.6, 6.5 and 7.5, and the size of solution 7 at D 5, 6.

## A. What the center sends back (the author's idea)

- **A1, geometry.** On the chain of reversals the core at its reversal is smaller than the cone by
  $`\ln X_c = -h (f-1)(s+1)/4`$ plus a constant. With $`G \propto e^{-2(s-1)h}`$ the power of G in $`X_c`$ is
  $`8(s-1)/((s+1)(f-1))`$: no property of a wave, only f. Forecast: within 4 % at D 4.5 and at the other D up to 6, off by
  more than 20 % at D 7, where the core fills the cone.
- **A2, cause.** A disturbance added at the center's reversal moves the next one. Forecast: it changes h in proportion to
  its size over G, with one factor for solutions 2, 3 and 4 within 30 %, and a disturbance of q_v at the place X counts like
  $`X^{n/2}`$ inside half the cone's radius, within a factor 1.5. Then the center's word does weaken from solution to
  solution, by $`X_c^{n/2}`$, but G falls much faster.
- Fails if the factor differs by more than 30 %, or if the core counts as much as the middle.

## B. A pair of waves of equal size

The growing tails of all later reversals, each smooth, add up to a part $`|v|^{\lambda}`$ that is not smooth on the cone, with
a coefficient in closed form. The core's wave must cancel it. Equal exponents give f = 3/s for D below 10 (by hand).

- Forecast: as a second relation for the solved solutions it fails: the ratio of the two sizes should be one number at one
  D within 0.3 in its logarithm, and by hand it rises by about 0.45 per solution.
- As a limit: every solved f lies above 3/s up to D 8.5, and f - 3/s falls with k. One f below 3/s refutes it.

## C. The one known relation holds for every period

- **C1.** On the fields that a push holds at any h (CENTER_FLIP.md section 5, from solution 3) the phase stays at 3 + c
  within 0.025 of a turn. Then the relation does not know which h is a solution, and the second relation is the vanishing
  of the push. Fails if the phase moves by more than 0.05 at h = 7.5.
- **C2.** With the index $`\mu + i\pi/w_0`$ of a wave that changes sign at each reversal the turns added by solutions 5, 6
  at D 4 are 1 within 0.005 (0.017 short with the real index), and within 0.01 at D 4.5 to 7.
- **C3** (asked by the coordinator). The phase of the core's own steady tail at mid-rest drifts from solution to solution
  by as much as c does, 0.33 to 0.28 at D 4. Fails if the drift is below a third of that or has the other sign.
