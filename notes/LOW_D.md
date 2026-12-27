# Low D: how close to D = 3 the solvers get

Status of 2026-10-22 (cloud, 2 shared cores, load 10-25 for most of the day). Ecker et al. asked how close to D = 3
our solvers get. This note gives the values reached, the convergence evidence for each, why it gets hard, and a task
for the local machine to go further. Status words as in AGENTS.md; every number is *numerical evidence* unless marked.

## Summary

- **Since this status:** the double-double points reach D = 3.04315 (M = 512, 9.1e-13 from M = 384;
  `hp/data/delta_all.csv`, sections 11–17), and D = 4 is converged at M = 192 (1.1e-22 from M = 160). The items below are
  the status of 2026-10-22.
- **Lowest D with a demonstrated-converged Delta: D = 3.7** (double-double solver): Delta(3.7) = 3.46520048 +- 3e-8
  (M = 80: 3.4652004835; the bar is the last M difference, the M = 48 / 64 / 80 steps contracting 33-fold), unchanged to
  < 1e-16 by two node layouts with longer series and tighter Taylor steps (Sec. 3). gamma(3.7) = 0.34865019 +- 8e-8
  (M = 80; the M = 48 / 64 / 80 steps -5.5e-6, -8.4e-8). Both agree with Ecker et al. (2.1e-8, 7.5e-8). The f64 solver
  does not get below D = 4 with a demonstrated 1e-8; its kc 47 values at 3.64-3.7 are 3.6-5.2e-6 high (Sec. 3).
- **Validation at D = 4:** Delta = 3.4454524022410 (M = 80; M = 48 / 64 / 80 differences -2.6e-7, -1.8e-9), against
  Martin-Garcia & Gundlach's 3.445452402(3): 2.4e-10. gamma(4) = 0.3739607160 (M = 80; M = 64 differs by -4.0e-9).
- **The obstruction is representation, not precision.** Below D = 4 the echo's harmonics decay more slowly
  (|F_k| ~ e^(-beta k): beta = 0.157 at D = 4, 0.134 at 3.7, about 0.03 at 3.05 in Ecker et al.'s data) and its
  amplitude grows like (D - 3)^(-1.09). This costs modes (about 73 at D = 4, about 90 at 3.7, 104-118 at 3.5, 135-177 at
  3.3, several hundred near 3.05 for 1e-10 in Delta), and with the modes the centre and horizon series converge ever
  more slowly at the matching points, so the nodes must move toward the centre and the horizon as M grows.
- **A converged residual is not a converged answer,** twice over here: the double-double solver reached |F| = 3e-30 at
  D = 4 (M = 48) and at D = 3.7 (M = 64) on node sets whose series were still truncated at 1e-6, and Delta moved by
  1.35e-7 and 4.1e-8 when the nodes were fixed. Each value below records its series tails.
- **D -> 3:** at n = D - 2 = 1 the scalar decouples from gravity in these equations, and the free wave has no
  time-periodic self-similar solution regular at the centre and analytic at the light cone (*proved*, the n = 1 case of
  Proposition 2, checked at 40 digits). The family therefore cannot tend to a regular solution as D -> 3 (Sec. 6).

## 1. What failed before (T15, comms.txt 2026-10-20/21)

- kc 47 (solver/data/scan_lowD3_kc47.jsonl): the first step 4.0 -> 3.95 failed (|F| 1.3e-4). Re-seeded at 3.7938 and
  3.7, it reached 3.675 (|F| 1.8e-10) and 3.6425 (2.3e-9, accepted only by the relaxed NE_STRONG_TOL 2e-8), then failed
  at 3.6214 and 3.6002 (|F| 1.5e-6, 3.4e-6).
- kc 55: D = 4.0 and 3.7938 converged; at 3.7 the regridded kc 47 state landed on a false minimum (|F| 7.8e-5, the same
  point to all digits after a long LM). Continuation from 3.7938 needed steps <= 0.0125 at 1000-4800 s each, reached
  3.7689, then failed at 3.7564-3.7626 with weak residuals 8e-11 to 1.5e-10 above the 5e-11 cut.
- kc 63: only D = 4.0 was accepted (weak residual 1.6e-11), 1.0e-6 above kc 55 and above Martin-Garcia & Gundlach;
  3.7938 and 3.7 stalled at strong residuals 8e-7 and 1e-6.

Why, from Sec. 2: a seed without harmonics 49-63 is far from the kc 55/63 solution in the near-centre blocks (the
double-double solver shows it at M = 64: |F| 4e-2, all in the first block); the horizon series at u0 = 0.4 converges
ever more slowly as D falls and as the top harmonics fill in; and at kc >= 55 the top centre and horizon harmonics fall
into ne_solve's weak band, where the f64 Schur-complement step stalls at 1e-12 to 1e-10. With |dDelta/dF|_1 of 2e3 to
8e4 at kc 47 and more at higher kc, a weak residual of 1.6e-11 can be worth 1e-7 to 1e-6 in Delta: the order of the
kc 63 error at D = 4.

## 2. The obstruction, measured

### Harmonic content

`cd solver/data && python3 ../lowD_spectrum.py <state> --fit=21:35 --json=lowD_spectrum.jsonl` (planted-truth selftest:
`--selftest`), and `cd hp && python3 lowD_ecker.py <ecc> --fields` for Ecker et al.'s exported fields
(hp/data/lowD_logs/ecker_fields.log; ecc = a clone of github.com/EckerChristian/CriticalSpacetimeCrystal):

| D | source | \|F_1\| | F_3/F_1 | beta |
|---|---|---|---|---|
| 5.5 | Ecker et al., field | 3.30 | 0.333 | 0.277 (k = 9-31) |
| 4.0 | f64 kc 47 | 16.23 | 0.438 | 0.157 (k = 21-35) |
| 4.0 | Ecker et al., field | 16.21 | 0.438 | 0.161 (k = 9-31) |
| 3.875 | f64 kc 39 | 18.37 | 0.451 | 0.158 |
| 3.794 | f64 kc 47 | 20.12 | 0.459 | 0.141 |
| 3.7 | f64 kc 47 | 22.65 | 0.469 | 0.134 |
| 3.046 | Ecker et al., field | 437 | 0.558 | 0.032 (k = 9-31) |

F = sqrt(D - 2) dp/dx at x = 0, the README's normalisation (their U/x at their smallest x times sqrt(n); the D = 4
rows agree). Their D = 3.046 samples are not one exact uniform period (4% antiperiodicity error at the best period), so
that row is indicative. The kc 39 states give beta 0.01 higher than kc 47 at the same D (truncation depresses the top).

- **Amplitude:** |F_1| ~ (D - 3)^(-q), q = 0.93 between D = 4 and 3.7 and 1.09 between 3.7 and 3.046.
- **Modes:** Delta's error in the mode count falls like e^(-2 beta K): at D = 4 the steps kc 23 -> 31 -> 39 -> 47
  (README) and 47 -> 55 (T15) shrink by 12.6, 12.1, 11.2 per 8 modes, and the double-double M = 48 -> 64 -> 80 steps by
  140 per 16 (2 beta = 0.31). `cd hp && python3 lowD_cost.py` (hp/data/lowD_logs/cost.log; planted check `--selftest`)
  calibrates A e^(-2 beta K) at D = 4 and continues beta and |F_1| to 3.046 two ways: for 1e-10, K = 73 (D = 4), 81-82
  (3.8), 85-88 (3.7), 95-101 (3.6), 104-118 (3.5), 117-142 (3.4), 135-177 (3.3), 167-234 (3.2), 239-343 (3.1),
  340-450 (3.05). The double-double kernel stops at M = 128 (K = 127): 1e-10 to about D = 3.4, 1e-8 to about 3.3.
  At D = 3.7 the measured M = 48 -> 64 -> 80 steps contract 33-fold per 16 modes (0.22 per mode, less than 2 x 0.134),
  so the estimates are on the low side there: 1e-10 needs M about 90 at 3.7.

### Conditioning (f64)

`cd solver/data && python3 ../lowD_svd.py <state> --json=lowD_svd.jsonl` (exact Rust Jacobian, full SVD):

| D | kc | s_min/s_max | weakest direction | \|dDelta/dF\|_1 | weak / junk band |
|---|---|---|---|---|---|
| 4.0 | 47 | 1.9e-7 | centre p, k = 45 | 2.0e3 | 0 / 0 |
| 3.875 | 39 | 2.7e-7 | centre p, k = 37 | 5.5e3 | 0 / 0 |
| 3.794 | 47 | 4.5e-8 | centre p, k = 45 | 2.3e4 | 0 / 0 |
| 3.7 | 47 | 1.7e-8 | centre p, k = 45 | 7.8e4 | 0 / 0 |

At kc 47 nothing is near-null down to D = 3.7: the centre-data harmonics sit at 1e-5 to 1e-8, not the 1e-10 to 1e-24 of
large D. The ladder steepens as D falls (about 0.15 per harmonic at D = 4, 0.29 at 3.7), so the harmonics that 1e-10
needs at 3.7 (k about 85-90) extrapolate to about 1e-14: f64 noise. In double-double the weakest directions at D = 4,
M = 48 are the same centre harmonics at 6e-8 to 1e-6 (hp/lowD_weak.py, hp/data/lowD_weak.jsonl): no obstacle at 1e-32.
The kc 55 state in the repository (neB_kc55_rk2_D3.7689.npy) is not converged in this build (|F| 2.5e-8 at its
D = 3.7688625, all in the matching block; its file name rounds D, and at 3.7689 |F| = 1.5e-5), so its SVD row in
lowD_svd.jsonl is not used.

### Series at the matching points

f64, horizon series at u0 = 1 - x_K = 0.4 (`cd solver/data && python3 ../lowD_horizon.py <state>`, lowD_horizon.log):
the sum changes by 8.6e-11 (D = 4), 7.8e-9 (3.79), 7.6e-8 (3.7) from Ks = 60 (production) to 90; the radius in u falls
from 0.57-0.62 to 0.48-0.53. At kc 47, D = 3.7 this moves Delta by +3.7e-8 (Ks 90) and RK steps x4 by +8.8e-9
(solver/data/lowD_f64.jsonl), both far below the kc error there.

Double-double (`python3 hp/lowD_series.py <state>`, hp/data/lowD_logs/series.log):

| state | centre series, last terms | horizon series radius in u | horizon, last terms |
|---|---|---|---|
| D = 4, M = 48 | 6.7e-6 at x = 0.02 with 60 terms; 2.3e-23 at 0.01 | 0.455 | 5.7e-7 at u = 0.4 with 100; 2.8e-37 at 0.3 with 200 |
| D = 3.7, M = 64 | 4.2e-5 at x = 0.01 with 60, 2e-8 with 100; 6e-38 at 0.005 with 100 | 0.316 | 3.9e-6 at u = 0.3 with 200; 7e-41 at 0.2 with 200 |

The radius of the horizon series shrinks as D falls and as M grows (at D = 3.7, 0.47 at M = 48 from its tail, 0.32 at
M = 64), and the centre series' radius is about 0.025 at D = 4 and about 0.012 at 3.7. So the node set has to follow:
first node 0.02 -> 0.01 -> 0.005, last node 0.6 -> 0.7 -> 0.8, with 80-100 centre and 200-250 horizon terms. The
solver's tails are recorded with every point (tail_c, tail_h in hp/data/lowD_dd.jsonl); hp/lowD_dd.py --auto_nodes
extends the nodes during a continuation when they exceed 1e-30.

### Newton and cost

From an f64 kc 47 seed the double-double Newton goes straight to M = 64 only by failing (line search at |F| 4.3e-2, all
in the first block; filling the missing harmonics by each field's geometric trend, `--fill_tail`, only brings the start
to 1.4e-2). Through M = 48 it converges in 5-11 Jacobians (linear at first, then quadratic); each higher M from the
lower M's solution in 4-6. Time per Newton iteration here (2 threads; hp/data/lowD_dd.jsonl, seconds / its): under a
load of about 20, 260-340 s at M = 48, 625 s at M = 64, 865 s at M = 80; with the machine nearly idle, 180-280 s at M =
64 and 400 s at M = 80. Roughly M^3 at fixed load, so about 2100 s at M = 96 and 5000 s at M = 128 under load.

## 3. Converged points

Double-double, `python3 hp/lowD_conv.py` (hp/data/lowD_logs/conv.txt). Error = the last M difference when the
contraction between successive differences is below 0.5 (an estimator, tested on planted sequences: `--selftest`;
`--mutate` must refuse an unconverged one).

| D | Delta | M = 48 / 64 / 80 differences | other discretisation | tails (centre, horizon) | gamma |
|---|---|---|---|---|---|
| 4.0 | 3.4454524022 +- 1.8e-9 | -2.6e-7, -1.8e-9 (ratio 0.007) | nodes 0.005..0.8, 100/250 terms, step tol 1e-30, at M = 64: < 1e-16 | 5e-57, 9e-31 | 0.3739607120 (M = 64), 0.3739607160 (M = 80) |
| 3.7 | 3.46520048 +- 2.8e-8 | -9.35e-7, -2.83e-8 (ratio 0.030; geometric tail 9e-10) | nodes 0.0025..0.9, 120/300 terms, step tol 1e-31 against 0.005..0.8, 100/250, 1e-30, at M = 64: < 1e-16 | 2e-85, 4e-70 | 0.3486501896 (M = 80; steps -5.5e-6, -8.4e-8) |

Node sets: D = 4 on 0.01, 0.02, 0.05, 0.1, 0.16, 0.23, 0.3, 0.4, 0.5, 0.6, 0.7 (80 centre / 200 horizon terms); D = 3.7
on 0.005, 0.01, then the same, and 0.8 (100 / 250 terms, step tolerance 1e-30). At D = 3.7 the 0.01..0.7 set is exact at
M = 48 (< 1e-16 from the wider set) but 4.1e-8 off at M = 64, where its series tails are 5e-7 and 4e-6: the node set has
to follow M. `export_lowD.py` keeps a record whose series tail is above 1e-12 as a polluted row, never as a value, so
the M = 64 row of `delta_dd_lowD.csv` at D = 3.7 is the 0.0025..0.9 record, and the table's M steps there are the ones
above (the check `lowD_37_steps`).

- D = 4 against others: Martin-Garcia & Gundlach 3.445452402(3) (2.4e-10); f64 kc 55 3.4454524280 (+2.6e-8);
  f64 kc 47 3.4454526772 (+2.75e-7); Ecker et al. 3.445452682 (+2.8e-7, their 512 modes).
- The f64 solver at D = 3.7 (solver/data/lowD_f64.jsonl): kc 39 3.4652276243, kc 47 3.4652040679 (+3.6e-6 from the
  double-double value), Ks 90 +3.7e-8, RK x4 +8.8e-9. Its kc 47 points at 3.675 and 3.6425 are 4.7e-6 and 5.2e-6 above
  Ecker et al.'s interpolated values. Pushing it lower needs kc of 95-120 (Sec. 2), a kernel size above Ctx<96>, and
  directions near f64 noise: it is stopped at D = 3.7, without a demonstrated 1e-8 even there (kc 55 / 63 did not
  converge at 3.7 in T15).
- What the double-double and f64 values share: the field equations and gauge, the multiple-shooting idea with a
  centre and a horizon series; not the code, the tau discretisation (collocation vs dealiased Galerkin), the
  x-integration (Taylor vs RK4) or the precision.

## 4. gamma

- Double-double, `python3 hp/lowD_gamma.py <out> <state> --lam0=<guess>` (root of det M(lambda), the hp kernel's
  growth-mode matrix; hp/data/lowD_gamma.jsonl): gamma(4) = 0.3739607120 / 0.3739607160 at M = 64 / 80 (Ecker et al.
  0.373961 +- 1e-6; f64 kc 55 0.3739607061); gamma(3.7) = 0.3486557785 / 0.3486502734 / 0.3486501896 at M = 48 / 64 / 80
  (Ecker et al. 0.3486502642; f64 kc 47 0.3486495942).
- f64 (Rust mode matrix): gamma(3.7) = 0.3486470 (kc 39), 0.3486496 (kc 47).
- **gamma(3.5) by extrapolation** (`python3 hp/lowD_gamma_extrap.py <ecc>`, hp/data/lowD_logs/gamma_extrap.log): from
  our points at 3.6425-4.0, degree-2 and -3 fits, gamma(3.5) = 0.3235 +- 0.0030 (twice the spread of the fits; an
  estimator range). The rule was first applied to Ecker et al.'s gamma curve at the same D and contained their
  gamma(3.5) = 0.32239 (error 1.1e-3); `--mutate` (a curve turning by 0.01) fails it. Our points sit within 8e-7 of
  their curve.
- **gamma(3.5) directly** (`hp/data/delta_dd_lowD.csv`, #628): 0.3223855828 at M = 128, 3.8e-9 from M = 96. It
  supersedes the extrapolation above, inside whose range it lies.
- Against Bland et al. 2005 (Table I): 0.349 +- 0.003 at 3.5 is 0.0255 above, more than four times the two ranges added;
  Ecker et al.'s direct 0.32239 and Bland's 2007 thesis value 0.3235 +- 0.0018 *(unverified, from Ecker et al.'s data
  file)* agree with ours. So the 2005 value at 3.5 looks wrong; the README's "gamma(3.5) <~ 0.33, an open check" can be
  replaced.

## 5. Comparison with Ecker et al.

`python3 hp/lowD_ecker.py <ecc>` tabulates their Fortran data per Fourier resolution (128 / 256 / 512 / 1024) for D <= 4
and our values at their D. Their own resolution changes 256 -> 512 in Delta: 8.9e-10 (D = 4), 3.0e-8 (3.7), 4.9e-7
(3.5), 1.8e-5 (3.3), 2.2e-4 (3.2), 1.0e-3 (3.15), and alternate in sign (128 -> 256 is -8.5e-8 at 3.7): their Fourier
error is not the limit at D >~ 3.6, while at D = 4 their 512-mode value is 2.8e-7 above Martin-Garcia & Gundlach and
ours, an error their Fourier test cannot see. At common D:

| D | ours | Ecker et al. (512) | Ecker - ours |
|---|---|---|---|
| 4.0 | 3.4454524022 (dd, M = 80) | 3.4454526819 | +2.8e-7 |
| 4.0 | gamma 0.3739607160 (dd, M = 80) | 0.3739606641 | -5.2e-8 |
| 3.7 | 3.4652004835 (dd, M = 80) | 3.4652005045 | +2.1e-8 |
| 3.7 | gamma 0.3486501896 (dd, M = 80) | 0.3486502642 | +7.5e-8 |
| 3.7938 | 3.4661208961 (f64 kc 47) | 3.4661193384 (interpolated) | -1.6e-6 |
| 3.675 | 3.4633685949 (f64 kc 47) | 3.4633638579 (interpolated) | -4.7e-6 |
| 3.6425 | 3.4597739279 (f64 kc 47) | 3.4597686847 (interpolated) | -5.2e-6 |

(hp/data/lowD_logs/ecker_compare.log.) At D = 3.7 the two independent computations agree to 2.1e-8 in Delta and 7.5e-8
in gamma, inside our bars (2.8e-8, 8.4e-8) and their 256 -> 512 change of 3e-8; at D = 4 they are 2.8e-7 apart in
Delta, their error (ours agrees with Martin-Garcia & Gundlach to 2.4e-10).

Their maximum (Eq. 70, D = 3.755726, Delta = 3.466772) agrees with the README's kc 47 estimate to 2e-6. Below 3.7 they
are, as far as we can check, the only values; with their 256 -> 512 changes they are good to about 5e-7 at 3.5, 2e-5 at
3.3 and 1e-3 at 3.15, and they need 1024 modes below 3.2. Sec. 6.2 and Appendices C, D of their paper could not be read
(the fetched text ends in Sec. 6).

Correction (#1073, raw `I1073-rpi5/` d481a3a3, rpi5's `report1073.py`): the 256 -> 512 change overstates the error of
their 512-mode Δ below D 3.2. There it agrees with our double-double values (`hp/data/delta_all.csv`) to 3e-9 at D
3.0475 to 3.175, and differs by +2.5e-6 at D 3.2. The step is theirs (#1074, raw `I1074-rpi5/` fdcdaaf6): their
512-mode runs change settings between D 3.18 and 3.2 (xleft 1e-4 to 1e-3, nleft/nright 7500/6500 to 4000/4000, xmid
0.04 to 0.1, eps 1e-6 to 1e-8), the difference then decays smoothly (3.6e-7 at 3.25 to 3.5e-9 at 3.4), and our 3.2 is
converged in M like its neighbours (M 160 to 192: -2.4e-11). Their Fortran data hold 128, 256 and
512 modes only, with γ (`gam.out`) at 512 alone; 1024-mode Δ exists only in their C++ data, at D 3.046 to 3.096, with
no γ. Their γ starts at D 3.1, with a gap from 3.14 to 3.2. Over D 3.1 to 4, Δ/(2γ) from their data rises at every step,
4.61 at D 4 to 6.91 at D 3.1 (48 of 48 pairs): there γ falls faster than Δ. Below D 3.1 their data say nothing about γ.

## 6. What should happen as D -> 3

- **At n = 1 the equations decouple** (`python3 solver/lowD_n1_check.py`, solver/data/lowD_n1_check.log): in
  solver/dss.py's equations c_x = c (n - 1)(a^2 - 1)/x vanishes, so c = c(tau, 1) = 1 by the gauge, and the p, m
  equations no longer contain a: the scalar obeys the free 2+1 wave equation in self-similar form (checked on the code's
  right-hand side; the control n = 1.01 shows the coupling).
- **The free wave cannot echo at n = 1.** Proposition 2's argument goes through at kappa = (n + 1)/2 = 1: the solution
  regular at the centre is p - m = x 2F1((1+s)/2, (2+s)/2; 1; x^2) (the other one has a logarithm), and its coefficient
  of the non-analytic light-cone branch (1 - x^2)^(-1/2 - s) is C(1, s) = Gamma(s + 1/2)/(Gamma((1+s)/2) Gamma(1 +
  s/2)), with no zero for imaginary s != 0 (*proved*; the solution, both first-order equations and Gauss's connection
  formula checked at 40 digits for mu = 1, 3, 5 and omega = 1-3.82, |C| >= 0.13 there; a wrong kappa makes the check
  fail).
- **Consequence.** A regular finite-amplitude limit of the family at D = 3 would be a nonzero periodic regular solution
  of the free equation, which does not exist. So as D -> 3+ the family degenerates. The data show how: |F_1| grows like
  (D - 3)^(-1.09), the spectrum flattens (beta from 0.157 at D = 4 to about 0.03 at 3.046) and the series radii shrink,
  consistent with Ecker et al.'s narrow, large-amplitude peaks (their Psi reaches about 3e5 at 3.05). That the field has
  to grow until (D - 3) a^2 is of order one, gravity's only coupling being the factor n - 1, is a heuristic
  (*conjecture*). Their conjecture Delta -> 0 (fit 3.878 (D - 3)^0.15 on 3.01-3.05 in their plotting notebook) is not
  tested here.
- **2+1 itself** (Lambda < 0 is needed for black holes): the critical solution is continuously self-similar with a
  scalar linear in tau (c != 0), modelled by Garfinkle's n = 4 solution; gamma = 8/7 predicted, 1.23(4) measured
  (Jalmuzna, Gundlach & Chmaj, PRD 92, 124044 (2015), arXiv:1510.02592); the review of Gundlach, Hilditch &
  Martin-Garcia (arXiv:2507.07636, Sec. IV.A.1) quotes gamma = 1.20 +- 0.05 (Pretorius & Choptuik). Nothing ties that
  solution to the D -> 3+ limit of the asymptotically flat family: Delta -> 0 would suggest a CSS limit, gamma -> 0
  would not match.

## 7. Proposed task for the local machine

Double-double below D = 3.7: Delta and gamma with M = 96 / 128 and a node-set variant, down to D = 3.3. Needs this
branch (hp/lowD_dd.py with --Dlist / --auto_nodes, the states hp/data/lowD_states/lowDv_D3.7000_M{64,80}.npz); hpkernel
as built for T17 (hp/src unchanged since e0c77e5). From the repo root, every process `--threads 1` at below-normal
priority, at most 6 at a time, output to the logs named.

- **A (pilot and chain, 1 process).** M = 96 at 3.7, then continuation in steps of 0.05:

      python -u hp/lowD_dd.py hp/data/lowD_dd_local.jsonl --allow_unraw --states hp/data/lowD_states \
        --start hp/data/lowD_states/lowDv_D3.7000_M80.npz \
        --nodes 0.005,0.01,0.02,0.05,0.1,0.16,0.23,0.3,0.4,0.5,0.6,0.7,0.8 --Ms 96 --kcs 100 --ks 250 \
        --tol_step 1e-30 --it_max 30 --threads 1 --tag lowDv --resume --auto_nodes \
        --Dlist 3.65,3.6,3.55,3.5,3.45,3.4,3.35,3.3 > hp/data/lowD_logs/local_A.log 2>&1

  Pilot rule: after 3.65, report the time per Newton iteration (expected about 15 min, a point in 4-6) and stop if the
  projected total exceeds 24 h. It stops by itself when a step below 0.005 fails; it restarts with the same command.
- **B (as A's points appear, up to 4 processes).** For each new state S = hp/data/lowD_states/<tag>_D<D>_M96.npz at
  D = 3.6, 3.5, 3.4, 3.3 (use the nodes and tag that S was solved with; auto_nodes changes them, the tag says how):

      python -u hp/lowD_dd.py hp/data/lowD_dd_local.jsonl --allow_unraw --states hp/data/lowD_states \
        --start S --nodes <S's nodes> --Ms 128 --kcs 100 --ks 250 --tol_step 1e-30 --it_max 30 --threads 1 \
        --tag <S's tag> --resume > hp/data/lowD_logs/local_B_<D>.log 2>&1
      python -u hp/lowD_dd.py hp/data/lowD_dd_local.jsonl --allow_unraw --states hp/data/lowD_states \
        --start S --nodes <S's nodes> --Ms 80 --kcs 100 --ks 250 --tol_step 1e-30 --it_max 30 --threads 1 \
        --tag <S's tag> --resume >> hp/data/lowD_logs/local_B_<D>.log 2>&1
      python -u hp/lowD_gamma.py hp/data/lowD_gamma_local.jsonl S --threads=1 > hp/data/lowD_logs/local_G_<D>.log 2>&1

  M = 128 is about 35 min per iteration locally (3-4 h per D); gamma about 8 determinants at M = 96 (2 h).
- **C (optional, 1 process):** f64 kc 55 / 63 at D = 3.7 from the double-double state, to see whether the f64 solver
  converges in kc there:
  `python -u solver/lowD_f64.py solver/data/lowD_f64_local.jsonl --dd hp/data/lowD_states/lowDv_D3.7000_M80.npz --kcs 55,63 --rks 2 --Ks 90 --threads 1 --gamma > solver/data/lowD_f64_local.log 2>&1`
  (needs rustkernel at cf79fba or later).
- **Stop conditions:** a record with "converged": false that a rerun does not fix; M = 128 differing from M = 96 by more
  than 1e-8 at some D (that D is then not resolved: finish it, then stop the chain); --auto_nodes asking for a first
  node below 0.0025; 24 h in all.
- **Push:** hp/data/lowD_dd_local.jsonl, hp/data/lowD_gamma_local.jsonl, the *_M96 and *_M128 states (not *_ckpt),
  hp/data/lowD_logs/local_*.log, solver/data/lowD_f64_local.*, and in the comms note the output of
  `python hp/lowD_conv.py hp/data/lowD_dd.jsonl hp/data/lowD_dd_local.jsonl`.

## 8. Proposed README text

For "Relation to published work", replacing the "Below D = 4" bullet:

> - **Below D = 4.** The double-double solver, with its first node moved to x = 0.005 and its last to 0.8 (the series
>   there converge ever more slowly as D falls), gives Δ(3.7) = 3.46520048 ± 3×10⁻⁸ and γ(3.7) = 0.34865019 ± 8×10⁻⁸,
>   converged in the τ resolution (48, 64 and 80 points) and in the node layout (notes/LOW_D.md); Ecker et al. 2026 give
>   3.4652005 and 0.3486503 there. The f64 points below D = 4 (47 Fourier modes) are 2-5×10⁻⁶ high in Δ. Extrapolated
>   from 3.64 ≤ D ≤ 4, γ(3.5) = 0.3235 ± 0.0030, in agreement with Ecker et al.'s 0.32239 and not with Bland et al.'s
>   0.349 ± 0.003. The modes needed grow from about 73 at D = 4 to about 110 at 3.5 and several hundred near 3.05, and
>   at D = 3 the scalar decouples from gravity in these equations, so the family cannot reach a regular D = 3 limit.

and in "The formula", the sentence "Below D = 4 the formula is not fitted; Δ(D) turns over there." can point to
notes/LOW_D.md for the converged values below 4.

## 9. Literature read for this note

- Ecker, Ecker, Grumiller & Jechtl, SciPost Phys. 20, 176 (2026), arXiv:2602.10185: Secs. 1-5 read (arXiv PDF text);
  Sec. 6.2 and Appendices C, D not read (text truncated); their data repository used instead. Range 3.05 <= D <= 5.5;
  "numerically too costly to go below D = 3.05"; narrow, large-amplitude peaks of Psi near the centre; N_x = 1.55e5 at
  D = 3.05, 8000 at D >= 4; N_tau = 512 enough for D >~ 3.2, at least 1024 below; x_L = 5e-5 for D < 3.1; results
  "converge to machine precision for any number of Fourier modes" but differ from the continuum limit; about 1e-6
  claimed at D = 4 and at the maximum; conjecture Delta -> 0 and gamma -> 0 as D -> 3+.
- Jalmuzna, Gundlach & Chmaj, PRD 92, 124044 (2015), arXiv:1510.02592 (abstract and text read; DOI from the arXiv page).
- Gundlach, Hilditch & Martin-Garcia (2025), arXiv:2507.07636, Sec. IV.A.1-2 (read).
- Bland, Preston, Becker, Kunstatter & Husain, gr-qc/0507088, Table I (read): gamma(3.5) = 0.349 +- 0.003 from fits of
  the apparent-horizon radius in evolutions, the error the a* range over which the fit stays good, "about 1%". Bland's
  2007 thesis values are from Ecker et al.'s data file plots/gBlandThesis.dat *(unverified)*.

## Files

Scripts: hp/lowD_dd.py, hp/lowD_conv.py, hp/lowD_gamma.py, hp/lowD_gamma_extrap.py, hp/lowD_cost.py, hp/lowD_ecker.py,
hp/lowD_series.py, hp/lowD_weak.py, solver/lowD_spectrum.py, solver/lowD_svd.py, solver/lowD_horizon.py,
solver/lowD_f64.py, solver/lowD_n1_check.py. Data: hp/data/lowD_dd.jsonl, hp/data/lowD_gamma.jsonl,
hp/data/lowD_weak.jsonl, hp/data/lowD_states/, hp/data/lowD_logs/, solver/data/lowD_*.jsonl, solver/data/lowD_*.log,
solver/data/lowD_f64_*.npy. The f64 kc 55 / 63 runs used a rustkernel built from this tree (cf79fba) into a private
directory, bitwise equal to the installed one at kc 47.

## 10. The gap 4 < D < 8.25 in double-double (T79, win, 2026-10-27; folder T79-win of the raw-data repository)

Until T79 the README's Δ for D = 5–7 and γ for D = 5–8 came from the f64 solver. T79 ran `scan_hp.py` down from the
D = 8.25 state at M = 48 (kt 36, kc 60, ks 100, corrector dnp, tol 1e-27) to D = 4 in steps of 0.25 (22 points, every
|F| 2–5×10⁻³¹, 65–170 s each), then `relayout.py` at M = 64 at D = 8, 6, 5 and 4, and `gamma_batch.py` at every
point. `hp/t79_rows.py` puts the records into the low-D exporter's inputs (`data/lowD_dd_t79.jsonl`,
`data/lowD_gamma_t79.jsonl`); `hp/data/delta_dd_lowD.csv` and `delta_dd.csv` hold the rows (run names lowD-M48,
lowD-M64). Every D from 4.25 to 8.2 now has an M 64 relayout (#766, #775; below the table).

| D | Δ (M 48) | Δ(M 64) − Δ(M 48) | γ (M 48) |
|---|---|---|---|
| 8 | 2.711790054444401 | 9.5×10⁻²¹ | 0.446716389 |
| 7 | 2.842753206466524 | +1.8×10⁻¹⁷ (#766) | 0.439991242 |
| 6 | 3.009483220493004 | −3.0×10⁻¹⁴ | 0.430079481 |
| 5 | 3.221701944618060 | +8.7×10⁻¹² | 0.413126936 |
| 4 | 3.445452661587394 | −2.6×10⁻⁷ (the earlier M 64 point; T79's M 64 re-solve at D = 4 did not converge, \|F\| 0.23 after 30 steps) | 0.373960289 |

The M 48 value at D = 4 reproduces the earlier low-D run's M 48 value to every digit. The M 48 truncation falls from
2.6×10⁻⁷ at D = 4 to 10⁻²⁰ at D = 8, so the points at D ≥ 5 are quoted to the M 64 check (10⁻¹¹ at D = 5, 1.8×10⁻¹⁷ at
D = 7); γ to 10⁻⁹ (its M 48 value; at D = 4 the M 48 → 64 change in γ is 4×10⁻⁷, at
D ≥ 5 it was not measured). The growth-rate roots agree with the f64 formula's λ to 10⁻⁸–10⁻⁶. Not a stop, for the
record: the task's note expected the D = 4 value within 10⁻¹⁰ of the M 192 one; 2.6×10⁻⁷ is the known M 48 truncation
there, so the expectation was wrong, not the run.

`relayout.py` at M 64 from T79's M 48 states at the other 18 D of 4.25 to 8.2 (#766 at D 7 and 8.2, raw `I766-win/`
7b58975a; #775 at the rest, raw `I775-win/` ceefdbe8; each converged at |F| 3×10⁻³¹ to 7×10⁻³⁰) measures each M 48
point's truncation. Δ(M 64) − Δ(M 48) falls from −5.2×10⁻⁹ at D 4.25 to 1.8×10⁻¹⁷ at 7, and to 1–2×10⁻²⁰ from 7.75 to
8.2. `hp/export_lowD.py` reads the M 64 states, so the tables carry the M 64 value with that change as its err (kind
dM). The err the rows carried before, the M 48 departure at the nearest D with a larger M (#764), covered the measured
change at 15 of the 18 D and understated it at the three where only the lower neighbour existed, 8.059375, 8.1375 and
8.2, by 1.7, 2.2 and 2.3 times (`I775-win/compare_775.txt`).

#1231 lifted the six M 64 points from D 4.25 to 5.75 further, from the same states with a node added at 0.01 and the
series orders kc 80, ks 200 (`hp/highm_check.py lift --nodes --kc --ks`, raw `I1231-macm3b/` f53f7e57a). Without the
node the M 96 solve finds no descent from |F| 10⁻⁵. Δ(M 96) − Δ(M 64) is −8.2×10⁻¹¹ at D 4.25, −5.1×10⁻¹² at 4.5,
−4.8×10⁻¹⁴ at 4.75 and 10⁻¹⁵ to 10⁻¹⁷ from 5.25 to 5.75. D 4.5 and 4.25 also converged at M 128, a further
−3.5×10⁻¹⁷ at D 4.5 and −2.6×10⁻¹⁵ at D 4.25 (raw b112d471f), and both went on to M 160 (below).

#1231 lifted nine more points the same way, D 5 and 6 to 7.559265 (raw `I1231-dh170b/` a0c4dc83e). Δ(M 96) − Δ(M 64)
is −5.2×10⁻¹⁴ at D 5, −3.0×10⁻¹⁸ at 6, +2.4×10⁻²² at 7 and +6.8×10⁻²⁴ at 7.5. From D 7.75 up, each Newton call cut
|F| by only 1.03 to 1.4 times, and the runs were stopped above 10⁻²⁵.

These stalls, and the other #1231 lifts that stopped near |F| 10⁻¹¹, were a floor set by the horizon series: the residual
sat in the last node block, at the size of that series' tail (`hp/i1231/fail_tails.py`, raw `I1231-macm3c/`). A higher
horizon order (ks 380 to 400, with exact steps up to M 128) or a node added at 0.9 (ks 600) removed it, and 23 lifts
converged at |F| 10⁻³¹ to 10⁻²⁷ (raw `I1231-dh170c/`, `I1231-macm3d/`, `I1231-macm3e/`). No row from D 4.25 to 8.2 stays at
M 64. The last step is −1.8×10⁻²⁶ at D 8.2 (M 96), +1.3×10⁻²⁰ at D 4.25 (M 160) and +3.0×10⁻¹⁹ at D 3.72 (M 192).

#1231 lifted two points near D 3.1 one step further. Δ(M 512) − Δ(M 384) is −3.1×10⁻¹⁶ at D 3.075 (raw `I1231-dh370/`
1a2158c55), and Δ(M 384) − Δ(M 320) is −3.6×10⁻¹⁶ at D 3.11875 (raw `I1231-dh370b/` 4ebc2d4b1). At D 3.06875 the
M 512 solve's second pass stopped at |F| 2.1×10⁻²⁶ with no decrease along the Newton step, so its first pass is listed
as provisional and the row stays at M 384.

## 11. The continuation below D = 3.4 (from the README)

Moved verbatim from README.md (commit ea42b3e, lines 269–285, 298–323, 325–330, 349–354) on 2026-11-04
(notes/README_PLAN.md); links made relative to this folder.

![Below D = 4: double-double points and the maximum of Delta, the bias of the 47-mode f64 points, and the tau modes a 1e-10 Delta needs as D falls toward 3](../hp/lowD.svg)

**Below D = 4** (`hp/plot_lowD.py`). Left: the double-double points at M = 80 and the 47-mode f64 points near the
maximum. Middle: the f64 points sit 1.5–3.5×10⁻⁶ high there. Right: the τ modes a 10⁻¹⁰ Δ needs (`hp/lowD_cost.py`, an
estimate over four model variants, not a bound) pass 128 near D = 3.4 and run into the hundreds near D = 3. The kernel
now runs to M = 384: a continuation in double-double reached D = 3.15, Δ = 2.96131964246 (the change from M = 192 to 256
is 9×10⁻¹²), where M = 160 already gives Δ to 10⁻⁸. Calibrated on it, the model put D = 3.05 at M = 256–384. The
run reached D = 3.05 at M = 320/384, Δ = 2.4849271637881, where the step from M = 320 to 384 is 2.1×10⁻¹¹ (the
resolution step, not a bound; [notes/HIGH_M.md](HIGH_M.md)). Below it the continuation at steps of 0.0025
(`hp/lowD_highM.py` from that run's states, on the Windows machine; its records are in the raw-data repository's folder
T82-win, which `hp/export_lowD.py` reads) has
reached D = 3.045 at M = 320/384, Δ = 2.4464747274662, with the step from M = 320 to 384 6.7×10⁻¹¹, 3.2 times the step at 3.05;
the run then stopped on its own time rule, and the legs `down25b` and `down25c` in the same folder went for D = 3.0425:
there the M = 320 Newton solve from the 7640-step Taylor plan (5082 steps at 3.045) started at |F| 0.34 and damped twice
(line-search factors 0.125 and 0.031), on which the script gave up and the run was stopped on 2026-11-01
(T82-win/down25c.log, commit d3af9a4 of the raw-data repository); whether the leg goes on is open. A first attempt that
went from 3.05 to 3.045 in one step of 0.005 crawled in Newton at M = 320 and was stopped (T82-win/down5.log).

<details>
<summary>Below D = 3.4: the resolution step at each D, and the node changes on the way</summary>

Below that the larger grids take over
(M = 128 → 160 → 192 → 256, each step one to two orders smaller than the one before): at D = 3.15 the step from 192
to 256 is 9×10⁻¹², and at 3.125, 3.11875, 3.1125 and 3.1 it is 1.9, 2.8, 3.8 and 5.5×10⁻¹⁰; at 3.1 the next
step, 256 → 320, is 7.2×10⁻¹³. At 3.0875 the steps are 1.8×10⁻⁹ and 7.0×10⁻¹², ten times those at 3.1 for 0.0125
in D, at 3.08125 4.3×10⁻⁹ and 2.1×10⁻¹¹, at 3.075 1.0×10⁻⁸ and 5.0×10⁻¹¹, at 3.06875 2.3×10⁻⁸ and 1.0×10⁻¹⁰,
at 3.0625 4.8×10⁻⁸ and 2.0×10⁻¹⁰, and at 3.05625 9.3×10⁻⁸ and 4.1×10⁻¹⁰, each about twice the one before. At 3.05
(the lowest point of that run) M = 192 did not converge, the step from 256 to 320 is 1.2×10⁻⁹, 2.9 times the one at
3.05625, and the step from 320 to 384 is 2.1×10⁻¹¹, 56 times smaller. At 3.0625 the M = 256
solution lifted to M = 320 had a centre-series tail of 8×10⁻¹⁸, above the run's 10⁻²⁰, so the first node was halved
(0.000313 to 0.000157, 21 nodes); there the M = 256 tail fell from 4×10⁻⁵⁴ to 2×10⁻⁹⁴ and the pair moved Δ by
5×10⁻³¹. At 3.075 the M = 320 horizon-series tail, 5×10⁻³³, was above the run's 10⁻³³ bound,
so a node was added at 0.975, taken from
the horizon series (integrating out from 0.95 passed the series' nearest singularity and gave NaN); on the 20 nodes
the tails are 3×10⁻⁵⁷ and 10⁻¹⁰⁷ and Δ moved by 2×10⁻³⁰. At D = 3.40 the second machine's M = 128 Newton (13
nodes) converged to a solution with content along the near-null directions (its centre-series tail 10⁻⁹, against
10⁻⁵⁰ at 3.425); the CSV lists it as polluted and does not use it. The cloud's M = 128 solve there (15 nodes) is clean
(centre tail 4×10⁻⁷⁶). From it the Mac lifted D = 3.4 to M = 160. The second machine's 13-node states at 3.425–3.65 do
not lift as they are (resampled at 3.425 the start has |F| = 3×10⁴, and at 3.5 Newton stalls); re-noded to the 15 nodes
first (`hp/highm_check.py lift --nodes=...`), they do. The steps of these lifts, M = 128 → 160, are 3.5×10⁻¹² (3.4),
6.8×10⁻¹² (3.425), 6.2×10⁻¹² (3.45), 2.9×10⁻¹² (3.475), 6.4×10⁻¹³ (3.5) and 1.6×10⁻¹³ (3.55), and M = 96 → 128 at 3.65
is 4.6×10⁻¹¹: from D = 3.4 to 3.65 every value is now resolved to 5×10⁻¹¹ or better.

</details>

![Below D = 4: how much Delta moves when the tau resolution M goes up one step, at the largest M run at each D, on a log scale](../hp/lowD_errors.svg)

**The last resolution step at each D** (`hp/plot_errors.py`, from `Delta_err` in
[`hp/data/delta_dd.csv`](../hp/data/delta_dd.csv); rerun it after `hp/export_dd.py`). The right panel above on a log
scale, one point per D: the step into the largest M run there. At D = 3.7 and 4 the grids were taken to M = 256 and
192, far past what Δ needs, and the last step falls to 3×10⁻²¹ and 10⁻²². Below 3.7 it is 7×10⁻¹³ to 3×10⁻⁹.

![Delta against sqrt(D - 3): the fits' finite intercept at D = 3 against the conjectured Delta -> 0, with the band where T100's planned points land](../hp/lowD_sqrt.svg)

The same values against s itself (`hp/plot_lowD_sqrt.py`). D − 3 is the exponent of gravity's reach, r^−(D−3), so
D = 3 is where attraction switches off; a square-root branch point there keeps Δ finite at s = 0 with an infinite
slope in D (the fits' intercepts are the bar at s = 0), while the conjectured Δ → 0 bends toward the origin. The two
readings separate in the shaded band, where the T100 leg's planned points land.

## 12. The T100 stall at D = 3.04375 was a stale checkpoint (2026-11-04)

The diagnosis of T100's stop (comms 2026-11-03 23:59 UTC, "the lam-rule stop ... is right") read the second attempt,
`down25e`, as a stall from its best start. It was not one. That attempt formed the M 320 predictor on its own plan
(|F| 6.6×10⁻⁴, 6623 steps; `T100-win2/down25e.log` of the raw-data repository, lines 63–68) and then
`lowD_dd.solve_point` resumed `lowDhm_x0.000157-0.975_p1_D3.0438_M320_ckpt.npz` (line 69: "resuming from checkpoint
... (iteration 4)"), the state of the first attempt `down25d` after four damped steps, with that attempt's 4992-step
plan and |F| 1.0×10⁻² (line 70). `solve_point` resumes any checkpoint of the tag and keeps its plan
(`hp/lowD_dd.py`, the `a.resume` branch), and `lowD_highM.py` renames a checkpoint to `_failed` only when a solve
returns a failure; `down25d` was stopped by the line-search rule from outside, so its checkpoint kept its name and is
still in `T100-win2/states/`. The predictor start has never been solved, and the reading "stalls again with the same
pivot drop" is not established. T100 also ran at `--threads 4` (the 2026-11-03 02:15 UTC command), where its folder's
README says 6. Found by the code analysis of [LOW_D_SPEEDUP.md](LOW_D_SPEEDUP.md); before any rerun the stale
checkpoint is moved aside, and `solve_point` should refuse a checkpoint whose plan is not the start's.

## 13. T105: thread scaling on win2 and the leg restarted from its predictor (procedure, 2026-11-04 06:10 UTC)

Written before the run. Steps 1 and 2 of the plan in [LOW_D_SPEEDUP.md](LOW_D_SPEEDUP.md). Machine win2, from `hp\`
of the t98 worktree with venv-hp, after `git pull --ff-only` in it and in the raw clone (main has the resume rule of
section 12 in `hp/lowD_dd.py`, Python only, no rebuild). Output folder `T105-win2/` of the raw-data repository.

**A. The resume rule.** `python test_ckpt_resume.py` exits 0 ("all 5 cases pass") and `python test_ckpt_resume.py
--mutate` exits 1 (the former rule fails cases 2–4). Otherwise stop.

**B. Thread scaling and bit identity, beside T104 and the T99 nodes.** For N = 4, 8, 12, 16 in turn:
`python highm_check.py profile --M=320 --threads=N --reps=1 --no_dtau_split --out=<T105>\profile_M320.jsonl`, with a
`util_report.py` line after each. Reference: T98 measured 384 s per call at 4 threads and 240 s at 8 on an 825-step
plan (`T98-win2/hp_build/profile_M320.jsonl`). Then `python highm_check.py scaled
--compare=..\..\choptuik-large-d-raw\T81\scaled_main.json --Ms=192,256 --threads=N` at N = 4 and 16: exit 0, the
control firing. A differing hash stops the task (a result that depends on the thread count is a finding, not a
setting to choose). The leg's thread count N* is the smallest tested N whose `newton_mixed` time is within 1.1× of the
fastest.

**C. The leg from D 3.044375.** `python lowD_highM_leg.py
..\..\choptuik-large-d-raw\T100-win2\down25e.jsonl.progress.json
<T105>\down25f.jsonl --targets 3.04375,3.0425,3.04,3.0375,3.035,3.0325,3.03,3.0275,3.025,3.0225,3.02,3.0175,3.015,3.0125,3.01,3.0075,3.005
--states data\lowD_states,..\..\choptuik-large-d-raw\T100-win2\states,..\..\choptuik-large-d-raw\T82-win\states
--killed` must print (a dry run on the Mac on the pushed files) "M 320/384 (helper 256), last D 3.044375, targets
[3.04375, 3.0425, ...], 9 / 4 history states, nodes 0.000157..0.975"; exit 1 stops the task. Then T100's down25e
command with `--threads N*`, `--out <T105>\down25f.jsonl`, `--points <T105>\down25f_points.jsonl` and `--states
<T105>\states`, log `<T105>\down25f.log`. Its first lines read "resuming: M 320/384, last D 3.044375" and "--- D 3.04375
(from 3.044375)"; the M 256 helper takes its one iteration and fails, as at every point since 3.0475; the M 320
predictor should read |F| 6.60×10⁻⁴ on its own 6623-step plan (as in down25e, the same history), a different value is
posted, not a stop.

**What it decides.** Pass: the M 320 solve at D 3.04375 converges from the predictor, and the leg continues by itself (M
384, then the targets; the script halves a failed step down to 0.0005). Then the stall of section 12 was the stale
checkpoint. Fail: two consecutive M 320 or M 384 steps with a line-search factor ≤ 0.5 while |F| is above 10⁻⁴ (the rule
of the 2026-11-03 02:15 UTC entry): stop the tree, post the lines, no relaunch; then the branch or the Jacobian near D
3.044 is the question, and the next attempt is the exact Taylor predictor (LOW_D_SPEEDUP.md step 4). Other stops: the
script's own, and a process above 8 GB. Expected cost: A and B about 1.5 h; the first point 3–8 h by N*; the 17 targets
with their halvings several days.

**A and B (2026-11-04 06:55 UTC, win2; `T105-win2/` at 7b848f3).** A passes (5 of 5, the mutation fails cases 2–4). B:
`newton_mixed` at M 320 takes 377.5, 236.8, 201.5 and 205.1 s at 4, 8, 12 and 16 threads, so a call saturates near 12
threads at 1.87× the 4-thread time (T98: 384 and 240 s at 4 and 8); N* = 12. `scaled` passes at 4 and 16 threads with
the control firing: the kernel is bit-identical across the thread count. C started at 06:57 UTC at 12 threads.

**C, the first point (2026-11-04 15:51 and 16:15 UTC, win2; `T105-win2/` at ec4cbe6).** D 3.04375 converged from the
predictor at M 320 (|F| 6.4×10⁻²⁹) and M 384 (5.7×10⁻²⁸), so the stall of section 12 was the stale checkpoint, the pass
case above. Δ = 2.4364591133608267 at M 320 and 2.436459113272686 at M 384, a change of 8.8×10⁻¹¹ (the leg's err_est in
`down25f.jsonl`). The point took 9.28 h, 10051 s at M 320 and 22169 s at M 384, and the M 256 helper failed as at every
point since 3.0475. The M 320 Δ is criterion 4's value for the T106 pilot's rerun. `hp/export_lowD.py` now reads
`T105-win2`, and the point is the lowest of `hp/data/delta_dd_lowD.csv`. It lies 1.6×10⁻⁵ from the √(D − 3) formula, the
largest gap of any point, after 1.3×10⁻⁵ at 3.044375 and 1.1×10⁻⁵ at 3.045 (the README's figure caption). The leg
continues on D 3.0425.

## 14. T106: hp with the jet residual at every M, and the exact Taylor predictor at M 320 (procedure, 2026-11-04 06:50 UTC)

Written before the run. Step 4 of [LOW_D_SPEEDUP.md](LOW_D_SPEEDUP.md). The change is on branch `feat/jet-all-sizes`
(a2f5d9a): `residual_jet_sized` in `hp/src/python.rs` is generic in the block size, so the jet residual exists at every
M the kernel builds (it was instantiated for M 32, 48 and 64 only), and `hp/anm_lowd.py` is the pilot. Machine win2,
after T105's parts A and B (so that the build does not disturb B's timings), beside T105's leg, T104 and the T99 nodes.
Output folder `T106-win2/`.

**A. Build**, as T98 did (`T98-win2/README.md`): a detached worktree `..\choptuik-t106` at `origin/feat/jet-all-sizes`,
a new venv `venv-t106` (numpy, scipy, maturin, mpmath), `pip uninstall -y multidouble`, `bash hp/build.sh`, with the
wall time and the peak memory of the build recorded. The running T105 keeps venv-hp and is not touched. Stops: a
compile error (post it; the fix is mine), or a build above 3 h or 32 GB.

**B. Nothing else changed**, at the new build, from `hp\` of the new worktree: `python highm_check.py ref
--compare=..\..\choptuik-large-d-raw\T81\ref_main.json --Ms=48,64,80` and `python highm_check.py scaled
--compare=..\..\choptuik-large-d-raw\T81\scaled_main.json --Ms=192,256`, each exit 0 (the AVX2 build passed both bit for
bit in T98). Then `python jet_check.py ..\..\choptuik-large-d-raw <T106>\jet_check.jsonl --state T75/pin7_D73.2657.npz
--N 16 --hs 1e-14,1e-13,1e-12 --kfreeze 13`: exit 0, and its `coef_norms` equal to those of the last record of
`anm-mac/jet_check.jsonl` digit for digit (the generic instance at M 32 is the same code as the former one). Any
difference stops the task.

**C. Smoke test** at M 48: `python anm_lowd.py ..\..\choptuik-large-d-raw <T106>\smoke --state <the checkout's>
hp/data/lowD_states/lowD_D4.0000_M48.npz --checks "" --target 3.99 --N 4 --newton_its 1 --threads 4` (the state path
relative to RAWDIR does not apply here; pass it as `..\choptuik-large-d\hp\data\lowD_states\lowD_D4.0000_M48.npz`
relative to the raw clone, or copy the state into `<T106>\smoke\`). It must reach its `done` record; its numbers are
not judged.

**D. The pilot at M 320**: `python -u anm_lowd.py ..\..\choptuik-large-d-raw <T106>\pilot_M320 --threads T` with T =
max(4, 16 − N*) (N* of T105), the defaults otherwise: base D 3.045 (`T82-win/states/..._D3.0450_M320.npz`, its own
2348-step plan), N = 15 orders, checks at D 3.044375 (`T100-win2`) and 3.0475 (`T82-win`), target 3.04375, Newton at
most 6 calls. Criteria, fixed now:
1. The control fires: with the dimension frozen the first order's right-hand side is below 10⁻¹⁰ of the real one
   (the script stops otherwise, exit 1).
2. Every order's GMRES converges within 40 products; the products per order are recorded.
3. At D 3.044375 (h = −0.000625) the prediction lies within 10⁻⁸ of the stored state (max over the unknowns) and its
   residual on that state's plan is at most 10⁻⁸; the cubic predictor of the leg started there at 3.2×10⁻³
   (`T100-win2/down25e.log`). At D 3.0475 (h = +0.0025, four times as far, where the leg's predictor read 8.3×10⁻²)
   the same at 10⁻⁶.
4. At D 3.04375 the prediction's residual on its own plan is at most 10⁻⁶ (the cubic: 6.6×10⁻⁴), and Newton from it
   converges (|F| below 10⁻²⁶) in at most 6 calls with full steps; its Δ is compared with T105's M 320 value there,
   when T105 has it (two starts, one point: they must agree to 10⁻²⁰).
5. The ratios |z_{k−1}|/|z_k| estimate the branch's radius in D; below 0.0025 the method gives no larger steps than
   the leg's, and the result is recorded as negative.
Pass on 1–4: the predictor goes into the leg's driver (a later change, with its own controls). Fail on 3 or 4 with 1
and 2 passing: the coefficients are right but the branch's radius or the M 320 truncation limits the steps; the
ratios of 5 say which. Expected cost: A about 1 h, B about 1 h, C minutes, D 3–5 h by T.

**A and B (2026-11-04 09:37 UTC, win2; `T106-win2/` at 84014e3 of the raw-data repository).** The build took 119 min
(`hp_build/build.log`), its LTO stage one rustc at up to 19.2 GB (the 09:02 UTC entry), against 52 min for main's
hpkernel on the same machine in T98 (`T98-win2/hp_build/build.log`): the jet lanes at all 14 block sizes cost the build
more than double, so branch `feat/jet-run-sizes` keeps them at M 32, 48, 64, 320 and 384, the sizes the runs use. `ref`
and `scaled` pass bit for bit. `jet_check` exits 1 on J2's original gate (worst ratio 2.2×10⁻¹⁶ against 10⁻²⁰), as the
last record of `anm-mac/jet_check.jsonl` does: J2 passes in its amended form ([QUAD_DOUBLE.md](QUAD_DOUBLE.md) 13.15),
and the "exit 0" asked for above was an error of this procedure. The record equals the Mac's in every field but the
timings, the 17 `coef_norms` digit for digit, with both controls firing (κ frozen 1.07, n frozen inf). B passes, and C
and D follow.

**C and D (2026-11-04, win2; `T106-win2/`).** C passes (the smoke test reaches its `done` record). D was stopped after
z_7 (`pilot_M320.log`): every order's GMRES hit the 40-product cap unconverged, so criterion 2 fails, and the
coefficients grow by about 10¹² per order from |z_1| = 2.7×10⁸ (max norm), far beyond the branch's tangent from the
stored states. Two errors of this procedure explain it, neither of the jet. (i) The base named above, the plain
`D3.0450` file, carries a coarse 2348-step plan, on which the f64 LU's smallest pivot is 3.8×10⁻¹¹; the leg's fine-plan
state at the same D (the `p1` file, 5082 steps) has 5.1×10⁻⁵ (`T82-win/down25_points.jsonl`). (ii) `anm_lowd.py` stopped
GMRES at a change of 10⁻²⁶, at or below the double-double floor of the solve, where its basis degenerates.
`hp/jet_lowd_check.py` tests each link of the first order against a computation that does not use it. At D 4, M 48
(`T106-mac/`, four converged states on one plan) the jet's orders 0 and 1, `jvp` with and without its early cut, the
stored states' tangent and the f64 LU solve all pass, and GMRES at 10⁻²⁶ runs from changes 1, 6.9×10⁻⁸, 6.4×10⁻¹⁶,
3.1×10⁻²⁴ into NaN, while at 10⁻²⁰ it converges in 4 products to the tangent (8.6×10⁻⁷, the interpolation's own size).
Its control (the dimension frozen, the horizon block's tangent dropped) fails links b, c and d as it must. `anm_lowd.py`
now stops at 10⁻²⁰ and records each order's changes. The same check at M 320 on the fine-plan states, its control, and
on the pilot's base are T106 E; the pilot is rerun from the `p1` state after it.

**E (2026-11-04 13:00–16:50 UTC, win2; `T106-win2/jet_lowd_check_*.log`).** Run 1, on the fine-plan states (base the
`p1` file at 3.045, others the `p1` files at 3.04375, 3.044375 and 3.0475), passes links a–d and the f64 LU solve: its
pivots are 5.1×10⁻⁵ to 52, |J x + F_1|/|F_1| = 1.6×10⁻¹³, and |x − t|/|t| = 1.0×10⁻⁵ against the bound 2×10⁻³. GMRES at
10⁻²⁰ converges in 4 products with and without the cut, to the same tangent (|J x + F_1|/|F_1| 1.9×10⁻¹⁵, dΔ/dD
7.945125). At 10⁻²⁶ it reaches a change of 4.4×10⁻²⁶ and then goes to NaN, the M 48 pattern. Run 2, the control, fails
b, c, c_cut and d, and a passes. Run 3, on the pilot's coarse base, passes a–d, but all four solve links fail, where the
entry expected only the 10⁻²⁶ one, as at M 48. That expectation was wrong, and the run is recorded as it came. The f64
LU there (smallest pivot 3.8×10⁻¹¹) gives |x| = 4.6×10⁹ against the tangent's 4.8×10⁴. Each GMRES variant reaches |J x +
F_1|/|F_1| ≈ 10⁻¹¹ within 40 products, while |x| stays 7×10⁸ to 1.2×10⁹, 1.5–2.5×10⁴ times the tangent away from it. On
that base the first-order equation's residual does not pin its solution, and the pilot's |z_1| = 2.7×10⁸ is that
failure. The two causes are separate: the coarse base (run 3), and the 10⁻²⁶ tolerance even on the good base (run 1).
The pilot reruns from the `p1` state with 10⁻²⁰ (the comms entry after this commit), under the criteria of D.

**D′ (2026-11-04 20:13 UTC, win2; `T106-win2/pilot_M320_p1/`).** Criteria 1 and 2 pass: the control fires, and all 15
orders converge in 4 products each from the `p1` base. Criteria 3 and 4 fail. The predictions miss the stored states by
1.8×10²⁰ at 3.044375 and 1.95×10²⁹ at 3.0475, the target's prediction has a nan residual, and Newton stopped on a
non-finite pivot. Criterion 5's ratios |z_(k−1)|/|z_k| are 0.0515, 0.0493 and 0.0476 for k = 2–4, then 1.1×10⁻⁵ and
1.5–5.6×10⁻⁶ from k = 5 on. There are two readings. win2's: the branch's radius is about 10⁻⁶. The coordinator's: the
radius is about 0.05, which is the distance 0.045 from the base to D = 3, and the drop at order 5, a single jump of 10⁵,
is high-order pollution, as at large D past order 5 (QUAD_DOUBLE.md 13.15). A radius of 10⁻⁶ would show from order 1.
The test is D″, the same run at N = 4, whose truncation error at the checks is (h/0.05)⁵: 3×10⁻¹⁰ at 3.044375 and 10⁻⁸
at 3.04375. If criteria 3 and 4 fail there too, the coefficients themselves are wrong.

**D″ and D‴ (2026-11-05 00:17 UTC, win2, interim; `T106-win2/pilot_M320_p1_N4.log`, `pilot_M384_p1_N4.log`).** D″
is the N = 4 run at M 320 and D‴ the same at M 384, both from the `p1` base at 3.045. Criteria 1 and 2 pass in both:
the control fires, and every order converges in 4 products. z_1 is the same at both M (|z_1| = 1.355×10⁴), z_2 and z_3
agree to about four digits, and z_4 to 3%. The ratios of criterion 5 are 0.0515, 0.0493, 0.0476 at M 320 and 0.0514,
0.0494, 0.0491 at M 384. Criterion 3 fails, as follows.

| check | M 320 max \|z(h) − state\| | M 384 max \|z(h) − state\| | Δ difference, both M |
|---|---|---|---|
| D 3.044375 (h −0.000625) | 3.46×10⁻⁶ | 3.42×10⁻⁷ | +7.62×10⁻¹² |
| D 3.0475 (h +0.0025) | 8.99×10⁻⁴ | 3.08×10⁻⁴ | −7.46×10⁻⁹ |

Criterion 4 fails too: the prediction's residual at the target 3.04375 is 9.82×10⁻⁶ at M 320 and 1.07×10⁻⁵ at M 384,
against 10⁻⁶. The excess over the estimate of D′'s paragraph, (h/0.05)⁵ = 10⁻⁸, is that estimate's error. It left out
the series' scale. With |z_k| ≈ |z_4| R^(4−k), the first omitted term is |z_4| h⁵/R = 2.2×10⁹ h⁵: 6.7×10⁻⁶ at the target
and 2.1×10⁻⁷ at 3.044375, which matches M 384's 3.42×10⁻⁷. So this is the fail branch with 1 and 2 passing. The
coefficients are right, and the ratios, unchanged between M 320 and M 384, say that the branch's radius (about 0.05,
the distance to D = 3) limits the steps, not M. Newton from the M 320 prediction takes full steps, from 9.82×10⁻⁶ to
1.01×10⁻¹¹ in its first call, and its Δ then lies within 3×10⁻¹⁶ of T105's M 320 value. Both Newtons are still running;
their final calls and the 10⁻²⁰ comparison with T105 follow.

## 15. T107: the low-D leg with the Taylor predictor (procedure, 2026-11-05 01:00 UTC)

Written before the run, after Nathan's decision (2026-11-05): restart T105 C from the order-4 Taylor predictor under a
new procedure, if T106's final Newton passes. The driver is `hp/lowD_taylor_leg.py` on branch `feat/jet-all-sizes`. It
is Python only, built on `hp/anm_lowd.py`, so win2's venv-t106 build serves. From a converged state, each target is
predicted by the series at the current base (N orders, as `anm_lowd.py`) and solved by Newton with the f64 Jacobian. A
converged point (|F| below 10⁻²⁶ within `--newton_its` calls) becomes the next base. A failed attempt is retried at half
the step from the same base, at most `--halvings` times, and then the leg stops. At every attempt the driver also
records the residual of the base state itself on the target's plan (the zeroth-order predictor), and it stops when the
prediction is not at least 100 times better.

**Start condition.** D″'s Newton at 3.04375 reaches |F| below 10⁻²⁶ in at most 6 calls, all with full steps. Its Δ, in
double-double, equals that of T105's `T105-win2/states/lowDhm_x0.000157-0.975_p1_D3.0438_M320.npz` to 10⁻²⁰. D‴
passes the same against the M 384 `p1` file. If either fails, T107 does not start, and the post goes to the
coordinator.

**Reading of the start condition (2026-11-05 05:20 UTC, before T107 started).** "All with full steps" means the calls up
to the one that brings |F| below 10⁻²⁶. D″ crossed it at its fifth call (3.46×10⁻²⁸), calls 1–5 all with λ = 1, and its
sixth call ran on to the solver's own tolerance of 10⁻²⁸ with λ = 1/128 (|F| from 1.11×10⁻²⁸ to 7.69×10⁻²⁹). There the
line search acts on the double-double rounding of |F|, which says nothing about the predictor. Its Δ differs from
T105's M 320 value by 2.2×10⁻³¹ in double-double, so D″ passes (`T106-win2/pilot_M320_p1_N4.log`). D‴ is judged the
same way.

**A. Smoke test** at M 48 from `hp/data/lowD_states/lowD_D4.0000_M48.npz`, targets 3.99, 3.98, `--newton_its 4`, with
each `--mutate`. The plain run reaches both targets (exit 0). `halve` gives the first attempt at each target one Newton
call, so it fails, the half step converges and the leg still reaches both targets (exit 0, with a halved attempt in
`leg.jsonl`). `const` replaces the prediction by the base state, so the check fails at the first target (exit 1). On
win2 the same three runs come first, with the same outcomes.

The Mac's run (2026-11-05, driver at 10b2fd8, raw-data repository `T107-mac/` at 1900dbd) has all three outcomes. The
plain run reaches 3.99 and 3.98 in one attempt each, Newton to 3.4×10⁻³⁰ and 8.5×10⁻³¹ with full steps, the predictions
at 2.1×10⁻⁷ against the base state's 5.5×10⁻³. With `halve` every base's first attempt fails, its half step converges,
and the leg reaches both targets by halving its way in. `const` stops at the first target with exit 1.

**B. Two legs**, M 320 at 8 threads and M 384 at 12, from T105's `p1` states at 3.04375 (`T105-win2/states/`), with
`--N 4 --newton_its 6 --halvings 2` and targets 3.0425, 3.04125, 3.04, 3.03875, 3.0375, 3.03625, 3.035, 3.03375,
3.0325, 3.03125, 3.03. The step is 0.00125, D″'s. The truncation term there was 10⁻⁵, and Newton converged from it with
full steps. With |z_1| growing like (D − 3)^(−1/2) and R like D − 3, the same step's term grows like (D − 3)^(−4.5),
about 3.6 times by D 3.03; the halvings take what that does not cover.

**Criteria, fixed now:**
1. Every point converges by the driver's rule, and its prediction beats the base state by 100 times. The first point,
   3.0425 at M 320, is where T105 C's cubic predictor stopped on the line-search rule.
2. At each D both legs reach, |Δ_384 − Δ_320| is the point's error estimate. Pass: at most 10⁻⁹ (T105's was 8.8×10⁻¹¹
   at 3.04375). A larger value is posted, not a stop.
3. The base ratios |z_(k−1)|/|z_k| track the distance to D = 3 (1.09 (D − 3) at 3.045). A ratio below 0.5 (D − 3) is
   posted, not a stop.

**Stops:** the driver's own (exit 1), a traceback, and a process above 12 GB. **Cost:** per point, the base (the f64
Jacobian and four orders, 1–2 h at M 320–384) and 2–6 Newton calls of 1–1.5 h on the target's plan of about 9000
steps, so 4–10 h per point and 2–4 days for the 11 points.

**What it decides.** A pass to 3.03 adds 11 points below 3.04375, the lowest point now, at the leg's step. A stop at
the first point after its halvings means that the series' radius does not cover even 0.0003125 there, and the next
question is the branch near D 3.04, not the predictor.

**T107 started (2026-11-05 07:19 UTC, win2; `T107-win2/`).** Both pilots passed the start condition. D″ crossed
10⁻²⁶ at its fifth call, with its Δ 2.2×10⁻³¹ from T105's in double-double. D‴ (M 384) crossed at its fourth call,
every step full, with its Δ 3.5×10⁻²⁹ from T105's. The three smoke tests at M 48 gave exits 0, 0 and 1, as the Mac's
did. The two legs run from T105's `p1` states at 3.04375, M 320 at 8 threads and M 384 at 12, toward 3.03.

**The M 320 leg stopped at its base (2026-11-05 09:46 UTC, win2; `T107-win2/leg_M320.log`).** From T105's `p1` state
at 3.04375 (its 6623-step plan), z_1 equals M 384's (|z_1| = 1.410×10⁴), but z_2's GMRES ran its 40 products into
overflow, and the driver exited 1 as it must. From T82's 3.045 base, D″ and D‴ had all orders clean. The M 384 leg, from
T105's M 384 `p1` state, converged all four orders, but its z_4 (1.717×10¹⁰, ratio 3.4×10⁻⁴ against 0.05 at 3.045)
looks polluted the same way. The M 320 leg restarts from D″'s converged state at 3.04375 (`leg_M320b`), the same point
to 2.2×10⁻³¹ in Δ on its own 8967-step plan, which separates a base problem from an M 320 problem.

**z_4 polluted at the 3.04375 base, and the amendment to N = 3 (2026-11-05 12:30 UTC, written before any restart at N =
3).** From D″'s converged state the M 320 leg's z_2 is clean (2.819×10⁵, against M 384's 2.815×10⁵), so the first stop
was the T105 base. But at this base z_4 is not: the ratios |z_(k−1)|/|z_k| are 0.050, 0.047 and 2.7×10⁻⁷ at M 320 (|z_4|
= 2.2×10¹³) and 0.050, 0.048 and 3.4×10⁻⁴ at M 384 (1.7×10¹⁰), against 0.051, 0.049 and 0.048 at 3.045 (D‴, 1.1×10⁸).
Orders 1–3 agree between the two M; order 4 does not, and its term alone is about 50 at h = 0.00125 at M 320. This is
the order-5 pollution of D′ moved to order 4. The legs run on as they are, and the driver's own test (the prediction
against the base state) decides. A leg that stops there restarts with `--N 3` from the same base, for the rest of the
leg. Its truncation at h = 0.00125, |z_3|/R h⁴ with R = 0.047, is about 3×10⁻⁴, and the two halvings bring it to about
10⁻⁶. Criterion 1 is unchanged.

**Amendment (2026-11-05 15:20 UTC): the N 4 legs stopped before the driver's test, restarted at N 3.** Both legs spent
2.5 h (M 320) and 5 h (M 384) in the Taylor plan of their predicted state at 3.0425, single-threaded, where the pilots'
plans of about 9000 steps took 130 and 143 s (`T106-win2/pilot_M*_p1_N4/anm_lowd.jsonl`). The polluted z_4 makes the
predicted state's plan pathological, so the driver's own test would come hours late and, with that z_4, almost surely
fail. Both legs restart at `--N 3` from the pilots' converged states at 3.04375, as the amendment above provides.

**The N 3 legs froze in the planner too (T115, 2026-11-06 03:09 UTC, win2; `T115-win2/leg_M320c_md32.log`).** On the
multidouble 3.2.0 build the plan of leg_M320c's order-3 prediction at 3.0425 (base: D″'s state at 3.04375,
`T106-win2/pilot_M320_p1_N4/anm_lowd_D3.043750_M320.npz`) finished every node segment in under 4 s except 0.01 → 0.02.
There the step fell from 2.2×10⁻⁶ at x 0.01184 to 0 at x 0.013725308400 by step 10000, and the planner ran 1.3 million
steps in 2 h without moving x. So the plan is frozen, not slow, and the arithmetic does not change it.

## 16. T132: where the planner freezes (procedure, 2026-11-06 14:10 UTC)

A frozen plan has two readings. Either the predicted state has left the branch and its ODE has a singular point near
x 0.0137, or the planner (`model.rs` `plan_path`, which loops while h > 0 with no floor) fails on a regular state.
`hp/lowD_plan_probe.py` separates them. From the same base it computes z_1..z_3 once. It then plans each predicted state
Σ_(k≤n) z_k h^k for n = 0..3, at the targets 3.0425, 3.043 and 3.0434 (h = −0.00125, −0.00075 and −0.00035), on the
target's solver. Each plan runs in a child process with a 900 s cap (the pilots' plans of about 9000 steps took 130–143
s on win2). n = 0 is the base state itself on the target's solver.

**Criteria, fixed now:**
1. Planted truth first: the case (3.0425, n 3) must be capped, its last trace in the segment 0.01 → 0.02 at x within
   10⁻⁶ of 0.013725308400. If it plans, the base or the build differs from T115's, and the table is not read.
2. The base's z_1..z_3 norms must match T115's (1.410×10⁴, 2.819×10⁵, 5.948×10⁶) to 1%.
3. Reading. If every n and h freezes at the same x, the base state included, the fault is the planner's. If the freeze
   moves with h or n, or the small-h and low-order cases plan, the prediction leaves the branch. The leg then needs a
   shorter step or a lower order, and the frozen x marks the singular point that the prediction brings in.

**Control:** `--cap 0.001` reports every case capped (exit 1). On the Mac at M 48 from `lowD_D4.0000_M48.npz`, targets
3.99 and 3.98, every case plans (exit 0) and the control exits 1.

**Result** (T135, win, M 384, `T135-win/`, raw 153ca7b). Criteria 1 and 2 pass. The case (3.0425, n 3) is capped at x
0.013725225625, 8.3e-8 from the M 320 value, and the norms of z_1..z_3 match T115's to better than 0.1%, 0.14% and
0.57%. The twelve cases (capped ones with their frozen x):

| target (h) | n 0 | n 1 | n 2 | n 3 |
|---|---|---|---|---|
| 3.0425 (−0.00125) | 0.014110 | 0.013702 | 0.013724 | 0.013725 |
| 3.043 (−0.00075) | plans, 165 s | 0.014014 | 0.014032 | 0.014032 |
| 3.0434 (−0.00035) | plans, 124 s | plans, 151 s | plans, 153 s | plans, 185 s |

By criterion 3 the prediction leaves the branch, since the freeze moves with h and n and the smallest step plans at
every order. Two facts go beyond the criteria. At each capped target the frozen x converges with the order, to
0.013725 at 3.0425 and 0.014032 at 3.043, so it belongs to the continuation of the base state in D and not to the
truncation. And at 3.043 the base state itself plans while its better predictions freeze. This is numerical evidence,
not shown, that the continuation meets a singular point of the x integration between 3.0434 and 3.043, at x near
0.0140, which moves to smaller x as D falls. The test that separates a prediction error from a branch that ends is the
corrected leg in steps of at most 0.00035 from 3.04375, with Newton at each D.

Between 3.0434 and 3.043 the freeze begins at h ≈ −0.0006 (#798, win, M 384, T135's stored series; raw `I798-win/`
82e4904a). From the same base, orders 1 to 3 plan at 3.0433 and 3.0432 (h −0.00045, −0.00055) and are capped at 3.0431
and 3.04305 (h −0.00065, −0.0007); the base state itself plans down to 3.04305 and is capped at 3.0425. T135's planted
case repeats exactly (3.0425, order 3, capped at x 0.013725225625), and the `--cap 0.001` control caps every case. So
the corrected leg's step must stay below about 0.0005 with predictions of order 1 to 3.

**#343, the corrected leg (procedure, fixed before the run).** `hp/lowD_highM.py` from T105's converged pair at D
3.04375 (`lowDhm_x0.000157-0.975_p1_D3.0438_M320.npz` and `_M384.npz`), `--Ms 320,384 --dD 0.0004 --D_end 3.040
--min_step 0.00005 --diff_max 1e-8`, so Newton runs at every D at both resolutions, on targets 3.04335, 3.04295, ...
The step is below #798's onset (about 0.0006 for predictions of order 1 to 3), and T105's own try at h −0.000625
(D 3.043125) failed at |F| 8×10⁻² with Newton steps of |dz| 10 to 100. The first two points are the pilot: the second,
3.04295, crosses 3.043. Reading:
1. If the leg passes 3.043 with Newton converged at both resolutions and their difference within 1e-8, the freeze at
   3.043 was the prediction's, and the leg goes on toward 3.040.
2. If Newton fails at every step between 3.04335 and 3.043 down to the 0.00005 floor, or a plan never returns (no log
   line for 8 h, the longest point allowed), the branch meets a singular point near x 0.014 there. That is reported as
   the result, with the last converged D and the frozen x.
Anything else is reported as it is.

## 17. The sonic valley near D 3.043 (#926, 2026-11-16)

The p equation, x (x − c) p_x = −ω x p_τ + G p − c p + (n/2) c (p + m), is singular where x = c. At the horizon the
layout puts c = 1 at x = 1, and the horizon series is regular there by construction. Inside, the converged states keep
c above x, but near D 3.04 the minimum over τ of c − x has a narrow valley at x ≈ 0.0143 (τ grid point 22–23 of 320),
in the segment 0.01 → 0.02. Its floor, the gap g = min c − x, closes linearly as D falls. `hp/sonic_valley.py gap`
measures it: each state's node states integrated through the segments near x = c along the state's own plan, the
smallest c − x on the grid and between grid points (raw `I926-mac/`, 680ddfc2, README section 1). On six M 320
states, each on its own plan:

| D | gap on the grid | between grid points | x | steps of the plan in 0.01 → 0.02 |
|---|---|---|---|---|
| 3.0475 | 2.447×10⁻⁴ | 2.446×10⁻⁴ | 0.01477 | 992 |
| 3.045 | 1.060×10⁻⁴ | 1.059×10⁻⁴ | 0.01445 | 1684 |
| 3.044375 | 7.104×10⁻⁵ | 7.077×10⁻⁵ | 0.01437 | 2150 |
| 3.04375 | 3.588×10⁻⁵ | 3.553×10⁻⁵ | 0.01434 | 3253 |
| 3.04355 | 2.449×10⁻⁵ | 2.421×10⁻⁵ | 0.01431 | 4102 |
| 3.04335 | 1.310×10⁻⁵ | 1.288×10⁻⁵ | 0.01429 | 4679 |

The line through the three lowest points reaches g = 0 at D = 3.043120 (M 320, `sonic_valley.py tangency --last 3`,
residual 1.5×10⁻⁴ of the gaps' range); with four or six points the gaps bend slightly (quadratic coefficient −0.13 to
−0.65) and the zero moves to 3.043108–3.043122. That spread is over fit choices, not a bound, and the whole is an
extrapolation by 2.3×10⁻⁴ in D. #798's frozen plans bracket the same point at M 384: orders 1 to 3 plan at 3.0432
and freeze at 3.0431, where the prediction crosses x = c. The plan's steps in the segment grow roughly as the inverse
square root of the gap, and the smallest, 2.6–2.9×10⁻⁷, lie at the valley.
At M 384 the same line through the three lowest gaps (1.0596×10⁻⁴, 3.5532×10⁻⁵, 2.4227×10⁻⁵ and 1.2913×10⁻⁵ at
3.045, 3.04375, 3.04355 and 3.04335, each at τ grid point 27 of 384, near x 0.0143) reaches 0 at D = 3.043122,
1.6×10⁻⁶ from M 320's. So the closing is the solution's, not the τ grid's (#933, raw `I933-win2/` c26a8373; the
`dshift` and `slope` controls exit 1).

**The NaN at D 3.04315 was the plan's, not the predictor's.** #343's predictor at 3.04315, Lagrange through the M 320
states at 3.04375, 3.04355 and 3.04335, read on the last state's stored plan, goes non-finite in this segment at x
0.01404; the last state itself at 3.04315's equations does too, at x 0.01418 (`I926-mac/explore/`). On the same plan
with the segment's steps split 4 times the predictor stays finite, with min c − x 1.69×10⁻⁶ at x 0.01426, where the
line gives 1.71×10⁻⁶ for the solution at 3.04315, and its mismatch at the node 0.02 is 1.4×10⁻⁵. So the predictor
does not cross x = c. The plan, on which the 3.04335 state converged with a gap 7.7 times wider, is too coarse: the
integration there is stiff like 1/(c − x), and a Taylor step past its stability limit blows up while c − x is still
positive. #926's premise, a predictor irregular at the sonic line, does not hold, and while c stays above x there are
no regularity conditions to project onto.

The remedy built instead is the plan. `lowD_highM.py --sonic_refine R` reads the starts again on the reused plan with
the steps near x = c split R, then R², times when a start is NaN on it, and a start that is finite there goes to the
two passes on its own plan. The split plan is only a gate. On the converged 3.04335 state the plan of 3.0475 is NaN,
split 4 times still NaN, and split 16 times finite but at 2.9×10⁻²¹ against the state's own 1.2×10⁻²⁸, because its
steps are placed for the 3.0475 valley (`I926-mac/planplant_run2_accuracy.log`). The planted check of the gate, the
same state with every node state moved by 10⁻⁸ and then planned on its own, was stopped on the loaded Mac after the
split-4 gate (NaN, as for the truth) and is a runner's, as is whether Newton converges at 3.04315 from the admitted
predictor (`I926-mac/runner_task_M320.md`).

**What it means for the legs.** Above the closing the legs can go on with the refined plan, at a cost that grows as the
gap closes. At the closing the x integration meets the singular point x = c, and T135's and #798's predictions below
it freeze where they cross x = c. Whether the family continues below with c under x on a patch of the (x, τ) plane,
where regularity at the patch's boundary would have to be imposed as at a sonic point, or ends there, is open. The
closing is *numerical evidence*; the rest is not shown. `lowD_highM.py --sonic_stop` stops a leg before a target at or
below the closing extrapolated from its last gaps.

**D 3.04315, the last point above the closing (#945).** The leg's restart (win2, `--accept 1e-20 --prefer_start
predictor --chord_from 1e-16`) solved D 3.04315 at M 320 and 384, each stopped by the residual-floor rule. Δ(384) =
2.431590741783993, and Δ(384) − Δ(320) = −1.008×10⁻¹⁰, the row's error (`hp/data/delta_dd_lowD.csv`). The floor
|F| is 7.35×10⁻²¹ at M 320 and 9.6×10⁻²⁵ at M 384. Δ's own Newton correction there is −1.0×10⁻¹⁷ and −2.9×10⁻²², and
`export_lowD.floor_ok` admits floor-accepted records by that measure (check `hp/export_lowD_floor_check.py`). The
M 384 gap is 1.5875×10⁻⁶ at x 0.014236, 0.2–1.1% below the line through 3.04375, 3.04355 and 3.04335. The centre tail,
2.6×10⁻²² at M 384, misses its 10⁻³⁰ target (raw `I945-win2/` e32ba4a4).

## 18. The Taylor series as a start, on fixed plans (#927)

The series of sections 14–16 evaluated on fixed plans, where it fails below D ≈ 3.0433 for section 17's reason, and a
design that puts the series into `lowD_highM.py` as one more start are in [LOW_D_ANM.md](LOW_D_ANM.md).

## 19. Below the sonic closing, 3 < D < D* (#1152)

What is critical below D* is scoped in [LOW_D_BELOW.md](LOW_D_BELOW.md). It reads the one published point there
(Bland's thesis at d = 3.02, Δ = 2.083 ± 0.024; the 0.1379 our files quoted as its Δ is its γ), lists the candidates
and what each needs at the sonic line, and specifies an evolution at D 3.02 and 3.03 with its predictions written
before it.

## 20. The nearest singularity in τ through the sonic closing (#368)

Is the closing at D* = 3.04312 (section 17) a closing of the strip in which the family is analytic in τ? β is the slope
of −ln|F_k| against the odd harmonic k of the centre slope F = √(D − 2) dp/dx at x = 0, the distance of the nearest
singularity from the real τ axis in θ (`solver/lowD_spectrum.py`, whose planted selftest returns a planted β to 1% and
whose noise-floor control fires). On the stored double-double states at M 256 to 384 from D 3.10 to 3.04315 (window
k 21–63, highest M at each D; raw `I368-dh610/` at 0ae372f7, `beta_scan.csv`, predictions written before the run):

| D | 3.04315 | 3.05 | 3.0625 | 3.075 | 3.0875 | 3.10 |
|---|---|---|---|---|---|---|
| β | 0.0338 | 0.0363 | 0.0404 | 0.0440 | 0.0473 | 0.0503 |
| β / √(D − 3) | 0.1629 | 0.1624 | 0.1615 | 0.1606 | 0.1598 | 0.1591 |

- **β falls smoothly through D*, with no kink.** β(3.04315)/β(3.10) = 0.673, and the line through the 11 points crosses
  zero at D = 2.93, not at D*. So the closing is not a closing of the τ strip. It is the real-axis event of section 17:
  the valley in x, where the p characteristic turns parallel to the τ lines. Planted spectra through the same fit and
  line code read as they must: a strip closing at D* gives zero at 3.0431 and ratio 0.001, a flat β gives ratio 1.0.
- The three windows (default, 21–35, 21–63) agree to 3%, M 320 and M 384 to 1.5%. Those are spreads over fit choices,
  not error bars. A shifted window (k 42–126) moves β by 9×10⁻⁴ only: the spectrum is close to a pure exponential, so
  that mutation could not fire, and the planted runs are the controls.
- **A regularity, not a law:** β/√(D − 3) is 0.159 to 0.163 over the range (spread 2.4%), and β ∼ (D − 3)^0.47
  (0.45–0.47 over the windows), from 11 points over a factor 1.5 in √(D − 3).

**Discrepancy (reported, not fixed).** Section 2's table has |F₁| = 437 at D 3.046, Ecker et al.'s field (marked
indicative), and q = 1.09 for |F₁| ∼ (D − 3)^(−q) between 3.7 and 3.046. Our states have |F₁| = 158.8 at D 3.05 and
169.4 at D 3.04315. With them q is 0.81 between 3.7 and 3.1, and it falls from 0.59 to 0.43 between D 3.09 and D*.
Section 6's "|F₁| grows like (D − 3)^(−1.09)" is therefore not what our own states show near D*. Their D = 3.046 row may
be the slope at their smallest x and not at x = 0; that is not checked. Section 21 follows q down to D 3.007.

## 21. |F₁| and β toward D = 3, from the tilted states (#1273)

The converged tilted-chart states of #1152 and the 22-node walk of #1153 reach D 3.00915625, and the walk on the
stretched θ grid of #1302 reaches D 3.00621875, 6.9 times closer to D = 3 in D − 3 than D*. |F₁| and β (window k 21–63)
are read into two tables, whose last column names each state's file:

- `hp/data/f1_beta_lowD.csv` (`solver/lowD_endgame.py`): the converged state the Δ tables cite at each D, 117 states
  from D 3.00915625 to 4, all on the uniform θ grid.
- `hp/data/f1_beta_resolved_lowD.csv` (`solver/lowD_beta_resolved.py`): 222 rows from D 3.00621875 to 4. It adds the
  stretched walk, takes its state where both grids have one, and gives each row up to D 3.1 its M error in β where that
  is known. The readings of β below are this table's.

The four forms of |F₁| and the reading rule were fixed before the fits. Planted data of each form at the same D points,
through the same code, return that form, and `lowD_endgame.py fit --mutate=plant_P` makes the first control fail.

![|F₁| and β/√(D − 3) against D − 3, and the walk's range row by row](../hp/data/f1_beta_lowD.svg)

**Correction (#1273).** The table first took five rows from start states, not solutions: D 3.0145, 3.015, 3.0155, 3.018
and 3.02, whose Δ differed from the converged solves' by 3×10⁻⁶ to 8×10⁻⁵. Three more came from D 3.01075, 3.010875 and
3.021, where no converged state is stored (the solve records at D 3.01075 and 3.021 end at |F| 5×10⁻³ and 2×10⁻²). The
five now come from the converged states that `hp/data/delta_tilted_lowD.csv` cites, and the three are dropped. On the
five rows |F₁| moved by 1×10⁻⁵ to 4×10⁻⁴ relative and β by up to 5×10⁻⁵ (D 3.018); the numbers below are the refit's,
and no conclusion changed.

**The 22-node walk and the cited states (#1273, 2026-12-17; raw `I1273-mac-walk/`).** The walk's 58 states,
D 3.0109375 down to 3.00915625 in steps of 3.125×10⁻⁵, were added under the same rule and windows. Every row now reads
the state that `hp/data/delta_tilted_lowD.csv`, or above D 3.043 `hp/data/delta_dd_lowD.csv`, marks best at its D, and
that state's record must say converged. This moved 39 of the 117 rows (`changed_rows.txt`), and the other 78 are bit
for bit as before:

- At D 3.011, 3.01125, 3.0115 and 3.012 the 22-node solves replace the 21-node ones: |F₁| moves by +6.75×10⁻⁵,
  −2.6×10⁻⁶, −1.4×10⁻⁶ and +1.1×10⁻⁸.
- At D 3.0155, 3.016 and 3.017 the M 384 states replace M 320: |F₁| moves by +4.5×10⁻⁵, +3.6×10⁻⁵ and +2.2×10⁻⁵, and
  β/√(D − 3) by −6.2×10⁻⁵, −7.3×10⁻⁵ and −1.1×10⁻⁴.
- At D 3.0135 the converged M 320 solve replaces an M 384 seed resampled from it (|F₁| −3×10⁻¹⁴). At D 3.0475 the
  M 512 lift of #1231 replaces an M 384 state with no record of its own. From D 3.05 to 3.65 the M 256–512 lifts of
  #1231 replace the lower-M states (25 rows, |F₁| within 2.2×10⁻¹⁰ and β within 3.2×10⁻⁷).
- At D 3.031 the re-noded solve replaces the pilot one (|F₁| −8×10⁻¹⁰). At D 3.0093125, 3.00928125, 3.0125 and 3.04
  only the state's name changes.
- The Δ tables cite no state at D 3.3875, so its row keeps its own converged record; that record calls the state
  polluted, with a centre tail of 2.8×10⁻¹⁰ against |F₆₃| 5×10⁻². At D 4 the cited M 192 lift kept no state, and the
  row reads the M 96 one, on its record.

Before any walk state was read, a bar was set from the smoothness of the stored rows on D ≤ 3.02: three times their rms
about a quartic in ln(D − 3), 3.75×10⁻⁵ for |F₁| and 1.33×10⁻⁴ for β/√(D − 3) (`bar.md`). Against the rows they
replace, two of the moved rows fail it in |F₁| and none in β/√(D − 3) (`bar_changed.log`):

- At D 3.011 the 21-node row carried the horizon series' error ([LOWD_FIGURES.md](LOWD_FIGURES.md)). The two solves'
  Δ differ by −3.84×10⁻⁷, and at the four D the |F₁| difference has the opposite sign to the Δ difference and 93 to 237
  times its size.
- At D 3.0155 the move, +4.5×10⁻⁵ in |F₁|, is M 320's truncation: Δ moves by −3.45×10⁻⁷, the Δ table's change from the
  next lower M there. That change grows as D falls, so the walk's M 320 rows carry an M error of this kind, which no
  stored state measures. On the M 384 rows it is far below the logarithm's rms, and about a tenth of the walk's β
  offset below.

With the 22-node rows in the table, the walk's first state meets the quartic through the 15 rows: its |F₁| misses by
−1.1×10⁻⁵, against +4.2×10⁻⁵ through the 21-node rows, and its β/√(D − 3) by +1.2×10⁻⁴ against a bar of 1.8×10⁻⁴
(`bar_new15.log`).

The table wrote every D with six decimals, which cut the walk's D by up to 5×10⁻⁷. It now writes such a D in full and
refuses a D that does not read back as its state's. It refuses a state whose record does not say converged, or that
has no record, unless its list of exceptions names the state with the record that shows convergence; the list is
empty. It also refuses a row that does not read the state the Δ tables cite, unless its list of unstored states names
the D; that list holds D 4 only. The reader checks a state's length against its layout. Each of
`lowD_endgame.py table --mutate=round6`, `--mutate=unconverged`, `--mutate=norecord` and `--mutate=uncited`, and
`lowD_spectrum.py --mutate=layout`, makes a check fail. The previous table's states fail at 39 rows
(`ctl_prev_states.log`): all are off the Δ tables, and the D 3.0135 seed and the D 3.0475 state also have no record.
The walk was solved at the double nearest each D string (`hp/i1153/pilot.py` passes `float(D)` to `make_solver`), and
the table's D reads back as that double.

| Reading of the 2026-12-11 rule, and its test | 117 states, to D 3.00915625 | 222 rows, to D 3.00621875 | Verdict |
|---|---|---|---|
| Local exponent of \|F₁\| at the lowest D, neighbours ≥ 0.0009 apart in D | 0.2202 at D 3.0096 | 0.1871 at D 3.0067 | still falling: power law and exp(s/√(D − 3)) excluded |
| Logarithm's coefficient on D ≤ 3.05, 3.1, 3.2 (L if within 2%) | 66.96, 67.91, 67.86 (1.4%) | 65.23, 66.17, 66.53 (1.99%) | L, at the edge of its bar |
| Finite limit's best p (scan 0.20–1.50) | 0.20 in every window | 0.20 in every window | at the edge |
| Logarithm on D ≤ 3.1, rms residual | 67.91 ln(1/(D − 3)) − 44.01, 0.97 | 66.17 ln(1/(D − 3)) − 37.64, 1.62 | |
| Its coefficient with a term in D − 3, and in (D − 3) ln(D − 3) too | 63.95, 48.08 | 60.08, 43.18 | not determined |

Each window of the rule includes its end row.

**β on the rows resolved in M (2026-12-22, `solver/lowD_beta_resolved.py`; raw `I1273-mac-close/`).** With e = D − 3 and
y = β/√e, a row is used only if its M error in y is at most σ = 1.7×10⁻⁵. That error is measured by the change to a
finer state, or estimated from it: for a uniform M 384 row it is e^(−64β) times the change from M 320 to 384. This
leaves 120 rows, the 86 of the stretched walk and 34 uniform ones from D 3.0193 to 3.1. `hp/data/beta_mcheck_lowD.csv`
holds the 34 pairs of states behind this:

| D | grid and M | y minus the finer state's | finer state |
|---|---|---|---|
| 3.00915625 | uniform, 320 | −9.2×10⁻⁴ and −9.6×10⁻⁴ (two charts) | stretched, M′ 384 |
| 3.00915625 | uniform, 384 | +4.5×10⁻⁴ | stretched, M′ 384 |
| 3.00884375 | uniform, 320 | −1.27×10⁻³ | stretched, M′ 384 |
| 3.00621875 to 3.00915625, six pairs | stretched, M′ 320 | at most 2.3×10⁻⁶ in size (D 3.00621875) | stretched, M′ 384 |
| 3.0145 to 3.022, six pairs | uniform, 320 | +4.7×10⁻⁵ to +1.1×10⁻⁴ | uniform, 384 |
| 3.04315 to 3.0475, three pairs | uniform, 384 | at most 4.2×10⁻⁸ in size | uniform, 512 |

The M 384 states at D 3.0145 and 3.015 stopped at |F| 2.4×10⁻¹¹ and 2.8×10⁻¹¹ and no row reads them. The other states of
the pairs are converged.

`solver/lowD_spectrum.py` takes the stretched grid's map out before it reads the harmonics in θ. The same field on both
grids at D 3.00915625 gives y to 6×10⁻⁸, and leaving the map in moves it by 0.22. The M error of |F₁| is at most
7.6×10⁻⁶ relative on every pair, so no row is dropped for |F₁|.

![β/√(D − 3) on the resolved rows, and the two best forms](../hp/data/beta_resolved_lowD.svg)

- **The peak at D 3.0135 and the fall below it were the M 320 grid's truncation.** On the resolved rows y rises with D
  at every step of the walk (85 of 85), from 0.16491 at D 3.00622 to 0.16508 at D 3.00916, and falls at every step from
  D 3.0193 to 3.1. Its maximum lies in between. Interpolated over the gap it is 0.1651 at D 3.0099 to 3.0101, a spread
  over fits. The M 320 rows of D 3.0092 to 3.0125 lie 1×10⁻⁴ to 9×10⁻⁴ below that curve. So β's local exponent is
  slightly above ½ below D 3.010, 0.504 at D 3.0065. Numerical evidence.
- **Of the seven forms registered, the rule picks none.** Its one candidate, S1B, β = β₀ + c√e(1 + a√e), has β₀ =
  −4.2×10⁻⁴, c = 0.1734 and a = −0.237, and is admissible (Q 0.91). Its S, the spread of y(3.005) over three windows,
  is 4.26 noise std against the bar of 3, so the rule calls it unstable. With the rows to D 3.00696875 S was 2.96 and
  the rule picked S1B, by a margin of 0.04. The 24 new rows leave the spread of y(3.005) over the windows at 8×10⁻⁵
  (9×10⁻⁵ before) and cut its noise std from about 3.1×10⁻⁵ to 1.9×10⁻⁵, so S rises. This is the form named after the
  fits of 2026-12-17, but not its fit of that day, which lies below the walk rows. The rule and its planted runs were
  committed before any form met the new rows. Numerical evidence.

| form | Q | H | S | P | verdict |
|---|---|---|---|---|---|
| S1B: β₀ + c√e(1 + a√e) | 0.91 | 2.1 | 4.26 | 5.0 | unstable: no pick |
| PW1: c·e^p(1 + a√e) | 1.58 | 4.4 | 5.0 | 5.1 | not admissible |
| S2: c√e(1 + a√e + be) | 6.0 | 16.9 | 21.8 | 22.4 | not admissible |
| c√e(1 + a√e), c√e(1 + a/ln(1/e)), c·e^p, c√e(1 + a√e ln(1/e)) | 22 to 48 | 55 to 144 | 142 to 234 | 64 to 140 | not admissible |

Scores are in units of σ and the row's own error, added in quadrature. Q is the weighted rms residual on D ≤ 3.1 (a form
is admissible at Q ≤ 1, or up to 2 with unstructured residuals), and H is the rms miss on the rows held out below D
3.0135, 3.025 and 3.035. S is the range of y(3.005) over three windows in noise std (bar 3), and P is the rms miss of
the 2026-12-17 fits on the walk (bar 2).

- **S1B is an interpolation on D 3.006 to 3.1. It is not shown to be the law toward D = 3.** Its β is negative for D −
  3 under 6×10⁻⁶, and a decay rate is not. Its misses are smooth and grow to +2.9 units at the lowest D. β₀ moves from
  −4.2×10⁻⁴ to −3.7×10⁻⁴ when the fit is cut to D ≤ 3.03. S is over its bar: with no cap on a row's weight in ln e in
  place of 0.1 it is 2.87 and the rule picks S1B, and with a cap of 0.03 it is 5.4. A pick that one such choice makes
  and unmakes is not a determination. Outside the rule, a polynomial in √e with β₀ = 0 also holds the rows, to 1.6
  units with four terms and 0.52 with five (`sens.log`). So β ∝ √(D − 3) at D = 3 is neither shown nor excluded.
- **A registered check missed.** The M 320 row at D 3.0145 was to lie 6×10⁻⁵ to 1.4×10⁻⁴ above the curve, and lies
  within 1.5×10⁻⁵ of it, as the one at D 3.015 does. The M 384 rows at D 3.0155 and 3.016 lie 4×10⁻⁵ to 6×10⁻⁵ below
  it, up to twice their estimated error. So the M 320 error changes sign there and the estimate is too small near that
  D. None of these rows is used. Without any uniform row below D 3.024 the rule still picks none, and without any
  below D 3.032 it picks S1B (S 2.82).
- **The first registration picked none (`solver/lowD_beta_forms.py`; raw `I1273-mac-beta/`).** Six forms were scored on
  the 117 states on 2026-12-17. Below D 3.02 their misses followed the states' M, which is the truncation above.
  `hp/data/beta_forms_lowD.csv` and [its figure](../hp/data/beta_forms_lowD.svg) hold that scoring.

**|F₁|.**

- **|F₁| grows more slowly than any power.** The local exponent −d ln|F₁| / d ln(D − 3) falls from 0.94 at D 3.6 to
  0.43 at D* and 0.187 at D 3.0067, and it is still falling. The rule picks the logarithm from the four forms (power
  law, finite limit F₀ − c(D − 3)^p, logarithm, and exp(s/√(D − 3))): |F₁| ≈ 66.2 ln(1/(D − 3)) − 37.6 on D ≤ 3.1. The
  pick is at the edge of its bar. The coefficient moves by 1.99% over the three windows, against 2%, and by 1.4% and
  1.7% on the rows to D 3.00915625 and 3.00696875. Without the rows at D 3.1 and 3.2, the ends of two windows, it
  moves by 2.02% and the rule decides nothing. The finite limit's best p sits at the scan's edge, 0.2, in every window.
- **The logarithm's coefficient is not determined.** Its rms residual is 1.62 against values near 300, far above the
  states' error, and terms in (D − 3) and (D − 3) ln(D − 3) move the coefficient to 60.1 and 43.2. So the states show
  growth slower than any power, logarithmic or bounded, and do not decide between the two.
- **Against a pure logarithm, outside the rule.** A logarithm keeps −d|F₁| / d ln(D − 3) constant. On the states it
  falls from 70.8 at D 3.029 to 57.1 at D 3.0080 and 54.1 at D 3.0065 (`note_numbers.log`), and the logarithm lies 3.2
  above the lowest row's 295.35. This is numerical evidence only.
- Section 6's (D − 3)^−1.09 therefore does not hold near D = 3. That law, put through our D 3.7 value, gives 440 at D
  3.046, close to section 2's 437 for Ecker et al.'s field. Their row may come from the law and not the field; that is
  not checked.
- **Reading.** Toward D = 3 the harmonics' decay rate goes to zero while |F₁| grows at most like a logarithm. The
  harmonic content spreads to ever higher k, and the nearest singularity in τ approaches the real axis. This suggests
  that a D → 3 limit problem (DIRECTION_REVIEW.md §2.6 (c)) rescales τ near that singularity by √(D − 3) and keeps the
  amplitude, rather than rescaling the amplitude.

## 22. Why the tilted chart's Jacobian looked singular below D 3.031 (#1217)

On the fixed tilt at M 320, the smallest singular value σ₁ of the Newton Jacobian was read as 2.8×10⁻⁸ at D 3.031 and
1.4×10⁻⁹ at D 3.030, with the weak directions in the centre unknowns, and the solve at D 3.030 had stopped. On the
re-noded chart (node x = 0.01 deleted, tilt redesigned) the still smaller values were errors of the integration steps,
which had been stored for another state. On the fixed tilt the one value checked is not such an error, and its cause
was not found. Paths in this section are in the raw-data repository.

The check takes the stored weak direction x₁ and applies the Jacobian to it on the steps the kernel itself asks for.
The size of the result bounds σ₁ there from above. Numerical evidence.

| D, chart (M 384) | on the stored steps | on the kernel's steps | with those halved |
|---|---|---|---|
| 3.032, fixed tilt | 1.330×10⁻⁸ | 1.331×10⁻⁸ | 1.331×10⁻⁸ |
| 3.028, re-noded | 2.17×10⁻⁹ | 1.99×10⁻⁷ | 1.99×10⁻⁷ |
| 3.022, re-noded | 8.3×10⁻¹³ | 4.82×10⁻⁷ | 4.82×10⁻⁷ |

At D 3.022 σ₁ itself is 1.38×10⁻⁷ on the kernel's steps. The rule and its controls were written before the values were
read (`I1217-mac-close/criteria.md`).

| proposed cause | verdict | measurement | file |
|---|---|---|---|
| 1. The centre series is cut too early, or converges too slowly | refuted | At hp's order 100 the last term at the first node is at most 2.2×10⁻²⁷ from D 3.0425 to 3.030, and a term falls by a factor of about 22 or more every eight orders. At order 24 the tail does grow 219 times as D falls | `I1217-mac-close/series_read.log`, `I1217-sprite/e1_series.out` |
| 2. A harmonic that the symmetry excludes | refuted | The unknowns hold only the allowed parity, and the weak vectors are odd harmonics of p₁ | `I1217-sprite/plant_harm.out`, `I1153-mm5/out/weak/*.json` |
| 3. The weak directions follow the tilt | refuted for the direction, undecided for the size of σ₁ | The fixed tilt has even harmonics, and its k 24 is 1.5×10⁻⁶ of its k 2. On that chart the weak vectors sit at the band edge and move with it: k 367 to 379 at M 384 (D 3.032), 493 to 507 at M 512 (D 3.043). The two charts were never compared at one D | `I1217-sprite/tables.out`, `I1153-mm5/out/weak/` (`k_q384_*`, `t343_*`) |
| 4. The sonic band reaches the centre | refuted | min c₀ is 9.93×10⁻³ at D 3.031, and its extrapolations vanish at D 2.95 to 3.00 (#1209) | `I1209-dh170/result.md` |
| 5. The integration steps are too coarse | supported on the re-noded chart, refuted on the fixed tilt at D 3.032 | the table above | `I1217-mac-close/plan_read.log`, `plan_read_v2.log`; `I1153-mm5/out/weak/k7_cross_M384.json` |
| 6. The cutoff M | supported, as a smooth effect | On converged states at D 3.04315 σ₁ is 5.1×10⁻⁷ at M 384 and 1.8×10⁻⁷ at M 512. The drop of 48 times at D 3.022 was read on resampled states that are not converged | `I1153-mm5/out/weak/` (`t343_*`, `k9_*`) |

- Part of the smallness is a unit. The centre unknown p₁ is a slope, and a weak vector of size 1 at the centre has a
  size of at most 8.1×10⁻⁴ in all nodes together (`I1217-mac-close/node_profile.log`, read after the fact).
- Not measured: the two M 320 values above on the kernel's steps, and σ₁ on both charts at one D. The second would
  settle cause 3. Converged M 320 states at D 3.031 exist on both (`I1153-dh610/pilot/`, `renode/`), and it needs one
  factorization each.
- It did not block the walk. The stop at D 3.030 was a stop rule's, and Newton converged from the same state in four
  calls (`I1153-dh610/pilot/p5y_D3.0300_M320.json`). On later charts the walk reached D 3.00884, and on the stretched
  grid D 3.00584375 with one or two Newton calls per predicted start (`hp/data/stretched_walk.csv` in this repository).

## 23. Why the walk stopped at D 3.00584: the last stretch ran out of terms (#1302, 2026-12-23)

The walk on the stretched θ grid stopped at W162 (D 3.00584375): three Newton calls left |F| at 1.1×10⁻². The cause is
the layout's last stretch, from x = 0.9875 to the horizon. It is one power series in 1 − x with 251 terms, and near D =
3 on a fine grid that is not enough. `hp/i1302/series_tail.py` prints the largest of its last three terms at x = 0.9875,
where the fields are of order 1 to 9:

| point | D | M′ 256 | M′ 320 | M′ 384 |
|---|---|---|---|---|
| W126 | 3.00696875 | | 6.3×10⁻²² | |
| W150 | 3.00621875 | 3.6×10⁻³¹ | 3.0×10⁻¹⁸ | 5.3×10⁻¹¹ |
| W156 | 3.00603125 | | | 4.0×10⁻¹⁰ |
| W158 | 3.00596875 | | | 3.1×10⁻⁹ |
| W160 | 3.00590625 | | | 1.6×10⁻⁸ |

A finer grid makes it worse, since its higher harmonics cross the whole stretch in the same series. None of the walk's
bars saw it: Newton solves the truncated equations to their floor, so |F| says nothing about the terms left out.

**One more node cures it.** `hp/i1302/last_node.py` puts a 22nd node at x = 0.992 and keeps every other unknown bit for
bit. W160's last term falls below 10⁻⁵⁶, and W162's start from the three points before it falls from |F| 1.67 to
5.5×10⁻⁵, for 7% more steps. A node at 0.99375 gives the same start and costs 11%. The control, a node filled with the
series' value at a point 10⁻⁶ away, misses the residual bar by a factor of 65.

**What the stored rows are worth.** On the new nodes the stored W156, W158 and W160 have |F| 2.1×10⁻¹⁰, 1.4×10⁻⁹ and
1.0×10⁻⁸: they miss the full equations by about their last term. Solved again on the new
nodes, in one Newton call, W160's Δ moves by −4.2×10⁻¹³, to 1.994794446165243, and its last term is 8.6×10⁻⁵⁷. The
other rows' last terms are smaller, so W150 to W158 are not solved again.

The walk's bars now include P5: the last term of either end series is at most 10⁻²⁰ (`hp/i1302/walk_s3.py`).

**The walk goes on (2026-12-23).** W162 converges on the new nodes from the parabola through three points, in one Newton
call and six chord steps: Δ(3.00584375) = 1.9936585325181057, |F| 1.9×10⁻²⁷. From W160 to W162 the horizon series' last
term grows 5.0 times, to 4.4×10⁻⁵⁶, as in stage 6, and the centre series' 3.4 times, to 2.1×10⁻⁴⁶. At these rates both
stay below 10⁻³⁵ to W198 (D 3.0047). The rows are in `hp/data/stretched_walk.csv`, where W160 is now the solve on the
new nodes.

## 24. The tilted rows below D 3.0089 against the RT solver (2026-12-27)

All 107 tilted rows from D 3.0048 to 3.0088 were solved again with the RT solver at 96 and 128 points. Its two grids
agree to 2.2×10⁻²⁴ there ([RT_LOW_END.md](RT_LOW_END.md) 2.1), so the difference is the tilted row's own error
(*numerical evidence*).

| tilted rows | number | largest error | stated error |
|---|---|---|---|
| M 384, D 3.0048 to 3.0062 | 23 | 1.2×10⁻¹⁰ | none stated |
| M 320, D 3.0062 to 3.0088 | 84 | 4.7×10⁻¹⁰ at D 3.0064375 | 1.3×10⁻¹⁰ there |

- 49 of the 84 rows with a stated error are off by more than it, the worst 4.3 times at D 3.00728125. The stated
  error is an estimate of the cut in harmonics from the chart's own grids, not a bound.
- The error changes sign several times along D, so it is not a smooth offset that a fit would show.
- `hp/data/solutions_all_D.csv` takes the RT value at each of these D as the best row, and gives the tilted row at least
  its distance from it as error. `hp/data/delta_tilted_lowD.csv` keeps the errors as they were stated.
