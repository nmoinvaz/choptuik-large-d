# (a) Why loss 1 happens: a reading of the equations, before code (2026-12-24 23:30 UTC)

Status: argument and forecast, not a proof. Section (b) of the same day tests it.

1. **The mode.** Take harmonic m of omega_4 on a frozen background (w = 0, s2 = 0). The two first-order equations
   for s4, d4 become Bessel's equation in z = m xi / mu, with the center's regular solution z^-nu J_nu(z),
   nu = (D - 3)/2. The first zero slope is near z = nu. For z < nu the solution is flat. For z > nu it falls like
   z^-(D-2)/2: an ingoing wave is focused into the center.
2. **The loss.** The first block's unknown is the wave's value at the center, its row is the mismatch at the first
   nodes, where the same wave is smaller by the focusing factor G(m, D). So a residual r in harmonic m moves the center by
   r G. The smallest singular value is 1/G at the worst harmonic.
3. **It is not monotone in D.** z has a largest value, z_max = (M/2) xi/mu, and mu tends to 0.13. The flat G at the top
   harmonic (scratch/flat.py, log10): M 32: 1.5 at D 4, 4.5 at D 10, 9.6 at D 30, 11.5 at D 60, 9.9 at D 100, 3.8 at
   D 200. It peaks where nu is near z_max / 2 and vanishes for nu > z_max. The background blueshifts the wave, which
   raises the measured digits by about 1.7 to 2 over the flat ones at D 4 to 10.
4. **It lives in the top harmonics only.** The flat G at harmonic 5.5 never passes 1e4. At D 100 it is 8.
5. **The same factor feeds on aliasing.** The solver is plain collocation: the product of harmonics k1 and k2 with
   k1 + k2 > M/2 comes back at M - k1 - k2. At D 10 (M 32) the true harmonic 15 is near 1e-22 outside, the aliases near 1e-19.
   Aliases times G are a wrong tail at the center: the mapped starts carry 1e-9 at D 40 and 1e-6 at D 100 there. If
   G x alias is above about 1, the discrete system has no solution near the true one. Then more digits do not help. M 16
   stalling at D 20, 30 and 40 is this case (hypothesis).

**Cure this suggests.** Keep the products on M points but solve for harmonics up to H < M/2 only, in unknowns and rows
(Galerkin with de-aliasing; Orszag's 2/3 rule is H = M/3). The weak directions of H..M/2 leave the system, sigma_min
becomes 1/G(H), and the neglected harmonics enter at their true size.

**Forecast for (b), log10 sigma_min at M 32 (all harmonics), 2 x flat, +-3:** D 20: -15, D 30: -19, D 40: -21, D 60: -23,
D 100: -20, D 200: -8. Falsified if sigma keeps falling at 1.1 digits per unit D past D 40.
**With H = 10 of M 32:** no worse than 1e-15 at any D, and 1e-7 or better at D 100.
