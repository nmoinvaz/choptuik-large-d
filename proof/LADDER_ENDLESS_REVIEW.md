# Independent review of proof/LADDER_ENDLESS.md (#1326)

Reviewer's code: `solver/inner_conv/ladder_endless_review.py` (shares no code with `ladder_endless.py`). Run from
`solver/inner_conv`; every command exits 1 when a check fails, and `--mutate=NAME` breaks its input (table at the end).

**Verdict.** I found nothing wrong. The proof is a sound argument for what it proves, with three gaps in what the
theorem says.

1. **The count is a sum of signed indices, not a number of solutions.** Step 5 gives infinitely many zeros of D (a zero
   above every omega_1). It does not give "at least 0.051 Omega^2 solutions": zeros of a map R^2 -> C have index +1 or
   -1 (D is not holomorphic in (xi, omega)), so a large index sum allows few zeros or cancelling pairs. The theorem
   already says "counted by index"; the verdict line and the summary must not drop that. For omega <= 6 the five zeros I
   found all have index +1, so no cancellation shows there.
2. **"Smooth" means analytic at S = 0, nothing more.** S = 0 is the light cone and everything inside it at D = infinity.
   The note never shows that the analytic solution continues over 0 < S < infinity. At the first zero it does, to S = 60
   (`cont`); with omega 0.05 away from the zero it blows up at S = 2.7.
3. **The A3 proof is a sketch** (paths with "Re psi falling slowly", constants B(h) not tracked). Every number it
   implies that I tested holds (below), so this is a gap of rigor, not of truth.

What I recomputed agrees with the note: (1.1), (1.2), (4.1); the zero of matter/CSS.md; A1; the size and argument of D
at xi = 2.1 (ln|D| = w^2 Re Q_- + pi w + O(ln w) to 0.006 on w in [4.5, 8]); the bound V at three complex xi and seven
loop pictures; C1, C2, C4, C5, C6.

## A. The note, step by step (holds / gap / wrong)

| part | verdict | reason |
|---|---|---|
| 1 equations (1.1), (1.2) | holds | sympy (`derive`): the three PDE residuals are 0 with (1.1); (1.2) follows from (1.1) by hand |
| (4.1) | holds | sympy: residuals of u_tau, nu_tau, gamma_tau, (r0)_tau are 0, with the slow flow N0' = -2 N0/C0, C0' = 2 N0 |
| normalization | wording | CSS.md has c_s = 2\|F_t\|^2/c. The note's c_s = \|Phi_l\|^2 c is the same with Phi = sqrt(2) F, so x = 2A^2 and xi = 2\|f(0)\|^2 |
| A0 (a) | holds | D, D* from the same limit; my D agrees with the closed form of A1 and is the same by two methods (below) |
| A0 (b) | holds | D = D* = 0 gives y_- = y_+, a bounded single valued solution, hence analytic. Numerically \|D\| at (xi, w) = (0.50382367, 3.97896951), the CSS.md zero, is 1.6e-15 of its size 0.01 away (Newton moves the zero by 3e-11) |
| A0 (c) | holds | D* + conj(D) = 0 at real xi (relative 0 at (4, 0.7)) |
| A0, range of S | gap | analyticity at S = 0 only; S > 0 not treated (finding 2). For real xi, C' = 2 xi \|a\|^2 >= 0, so C >= 1. Off the zero the continuation does blow up at finite S: with omega moved by 0.05 the Taylor steps collapse at S = 2.7 (`cont --mutate=off`). So global existence is a real condition; it holds at the first zero (to S = 60, `cont`), and the note neither proves it nor says it |
| lemma 5, damped path | wording | "Re psi falls at rate >= kappa \|d psi\|, kappa > 0" fails at both ends of a half circle \|S\| = rho (tangent imaginary). The real axis pieces are damped; leave the axis at an angle |
| 3 symmetries | holds | omega is free; xi = \|lambda\|^2 and omega are invariant under t-scaling and phase; conjugation sends omega to -omega; real xi gives f* = xi conj(f) by uniqueness. (xi, omega) and (xi', omega') are different solutions |
| 4 step 1 | holds, source unverified | compactness in L^1_loc and limsup u_j(z_j) <= v(z): Hormander, Notions of Convexity, Thm 3.2.12 (not read by me; a search found no text). Both sets are connected and V is harmonic on them, with one condition: U_Q must lie in Im xi < 0 (see wording 2) |
| 5 step 2 | holds | Re g/w^2 -> Re h in L^1 and harmonic, so with all derivatives; the zero potentials have L^1 norm n/w^2 -> 0; a segment turns each factor by < pi |
| 6 step 3, lemma 1 | holds | Cauchy-Riemann sign checked (path runs r2 -> r1); tent has integral 1, \|rho'\| = 25; the two halves of the strip lie in the discs, the farthest corner (0.313, 0.4) is 0.41006 from the centre against radius 0.411; delta(r) falls in r, delta(0.30) = 0.0076 <= 0.0077 and the discs start at r = 0.309 |
| 7 step 4 | holds | Jensen centred at w = 0 with radius 3 eta: n ln 3 <= mean ln\|G\| - ln\|G(0)\|; the circle reaches Im xi = 2 eta where V = Re Q_+ and Re(Q_+ - Q_-) = pi Im xi <= 2 pi eta |
| 8 step 5 | gap | finding 1. Orientation checked on a toy zero: kappa runs below the zero and Phi_kappa - Phi_0 = 2 pi M. Curves of zeros are handled (infinitely many zeros in the rectangle suffice). The index of an isolated zero is finite and signed |
| 9 lemmas 2-4, level sets | holds | polar flood fill of the loops of Re psi for seven e (below): V = -L* equals the claim at each |
| 10 lemma 5, 6, B | holds (numbers) | ln\|D(xi, w)\| - V w^2 stays below 4 w and does not grow from w = 5 to 8; near xi = 0, ln\|D\|/w = 1.67-1.71 at xi = 0.02-0.02i and 1.73-1.89 at 0.05-0.1i for w = 4..10 (1.66 at xi = 0): B does not grow as xi -> 0 |
| 11 A2 at xi = 2.1 | holds | see B2 |

## B. Numbers

**Method.** The reduced system (1.2) is solved in ball arithmetic. D by two methods that share only the equations:
`dval` (Taylor steps from S = -rho round S = 0 above and below, the difference at S = +rho divided by exp(w^2 psi) with
the slow-flow phase psi computed apart) and `dlarge` (D from the large order growth of the formal series, 2J+2 terms of
the Gamma-ratio expansion fitted on k in [K/2, K]; spread J against J-1 below 1e-5). They agree: D(4, 0.7) is 260.54 -
448.29i by dlarge and 258.36 - 450.02i by dval (rho 0.015 and 0.01, extrapolated in rho), relative difference 5.4e-3.

1. **C1 to C6** (mpmath, grids, not balls). C1: max of -q/q' 1.627 (note <= 1.6493), 0.7306 where q >= 1/1.67 (<=
   0.8291), min Re N -0.37251 (>= -0.3731). C4: max Re H on the edge -0.0489 (<= -0.045). C5: 0.0215 and 0.1644 (>
   0.0134, > 0.15). C6: slope -0.282 (<= -0.280), min Im H at b(y) 0.4718 (>= 0.468), integral of w0 on the discs
   0.00072, loss 0.1359 (<= 0.147), c >= 0.0535 (>= 0.0511). C2: Re psi(-s) - Re psi(T0) on the cut at xi = 2.1 has
   minimum 0.125 over s in [0.02, 1.95], and Re psi(T0) = -0.158625 against -Re Q_- = -0.158613 from the closed form. C3
   not recomputed.
2. **A2 and A3.** The quantities below are fitted on w in [4.5, 8], not asymptotic, and the o(1) is O(1/w).

   | xi | what | measured | note |
   |---|---|---|---|
   | 2.1 | ln\|D\| - w^2 Re Q_- - pi w | = 2.73 ln w - 1.72, residual 0.006 | Re Q_-(2.1) = 0.15877; O(ln w) |
   | 2.1 | arg D - w^2 pi R/2 - w ln\|S_T\| | = 0.26 ln w + const, residual 0.02 rad; moves 0.44 rad from w = 3 to 8 | arg D = w^2 pi R/2 + O(w) |
   | 2.1 | min \|D\| on w in [3, 8] | 1.8e5 | no zero |
   | 2.1 | out of sample, w = 10 | ln\|D\| = 51.832 (model 51.86), arg 2.115 mod 2 pi (model 2.168) | |
   | 2.1 - 0.05i | ln\|D\| - w^2 Re Q_- - w (pi - Im ln S_T) = c ln w + d, Re Q_- = 0.23685 | residual 0.005; u_w - Re Q_- = 0.609 at w = 6, 0.452 at 8 | u_w -> Re Q_-, error about pi/w |
   | e = 1 + 0.6i (U_P) | (ln\|D\| - V w^2)/w, w = 3..8 | 2.02 down to 1.66 | V = Re P = 0.0238 |
   | e = 0.2 + 0.6i (U_Q) | same | 2.57 up to 2.84; with b = pi - Im ln(e^xi E1/2) fixed, c ln w + d fits to 0.10 | V = Re Q_- = 0.2051 |
   | e = 0.5 + 0.6i (strip) | same | 2.47, 2.59, 2.52 | V <= max(Re P, Re Q_-) + 0.0077 |

   Level sets (`levels`, flood fill of {Re psi < l} in Delta on a 200 x 220 polar grid, so V to about 0.001; the loops
   reach infinity first in U_P):

   | e | region | V from loops | claim |
   |---|---|---|---|
   | 1 + 0.6i | U_P | 0.0238 | Re P 0.0238 |
   | 2 + 0.3i | U_P | 0.0097 | Re P 0.0097 |
   | 0.2 + 0.6i | U_Q | 0.2062 | Re Q_- 0.2051 |
   | 0.15 + 0.45i | U_Q | 0.2930 | Re Q_- 0.2920 |
   | 0.5 + 0.6i | strip | 0.0460 | Re P 0.0460 |
   | 0.3905 + 0.6i | strip, Re H = 0 | 0.0572 | max 0.0554, tips add 0.0018 <= delta |
   | 0.350 + 0.45i | strip, Re H = 0 | 0.0593 | max 0.0587, tips add 0.0006 |
3. **Zeros with w <= 6** (`count`: the winding of D on the rectangle 0 <= xi <= 2.1, 1.5 <= w <= 6, counterclockwise,
   from adaptive tracing that never lets a segment turn by more than about 1.5 rad). Winding **5**: bottom +5.375, right
   +104.80, top -67.28, left -11.48 rad. The right edge matches A2 (103.46) to 1.3 rad, so no turn is lost. Newton from
   the zero of CSS.md finds five zeros, each of index +1 (sign of the Jacobian of (Re D, Im D) in (xi, w)):

   | k | xi | w | gap in w |
   |---|---|---|---|
   | 1 | 0.50382367 | 3.97896951 | (CSS.md) |
   | 2 | 0.70494004 | 4.51248101 | 0.533 |
   | 3 | 0.82251151 | 4.95756855 | 0.445 |
   | 4 | 0.90262344 | 5.34657661 | 0.389 |
   | 5 | 0.96196129 | 5.69628041 | 0.350 |

   The rectangles [1.5, 3.9] and [3.9, 4.3] have winding 0 and 1. The sum of the indices (5) is the winding. Phi_0(6),
   the change of arg D along xi in [0, 2.1] at w = 6, is 67.3 rad, below the bound w^2 (pi R/2 - 2 pi c) = 107 of Step 4
   (c = 0.0511). The note's lower bound 0.051 Omega^2 is 1.8 at Omega = 6; the measured index sum is 5. Only the first
   zero is in the note. An earlier run, whose bisection could accept a segment turning by whole circles, gave winding 6
   and -2 for [1.5, 3.9]: the sum of indices cannot be -2 here, which exposed it; `--mutate=coarse` restores that
   tracing.

## Findings, ranked

**Wrong.** None.

**Gap.**
1. Theorem 1 and the verdict line: counts by index. Proposed diff to the Verdict and Theorem 1:
   ```diff
   -infinitely many smooth solutions with one rotating phase, with frequencies above any bound (Theorem 1)
   +infinitely many smooth solutions with one rotating phase, with frequencies above any bound; the sum of the indices of the zeros of D with
   +omega <= Omega grows at least like 0.051 Omega^2 (Theorem 1). This is not a count of solutions: an index is +1 or -1 at a simple zero.
   ```
2. "Smooth" in Theorem 1 and the table row A0: add "analytic at S = 0 (the center and light cone of the D = infinity
   problem); the continuation to S > 0 is not treated". Or prove it: for real xi, (f/c, a/c) solve a linear system in C,
   and C' = 2 xi |a|^2.
3. A3's proof: state the constants' dependence on h, and that the paths are damped with kappa -> 0 as h -> 0.

**Wording.**
1. Lemma 5 and A3: a half circle is not damped at its ends (above).
2. A4 item 2 and Step 1: U_Q must lie in Im xi < 0. At real xi, V = max(Re Q_-, Re Q_+) has a kink, so it is not
   harmonic across the axis; "0 <= y" in item 2 is the closure.
3. A2: arg D = w^2 pi R/2 + w ln\|S_T\| + O(ln w) (measured), a sharper form of "+ O(w)".
4. Hormander's theorem number is unchecked (the note says so).
5. Lemma 1: the disc corners are 0.0009 inside the radius; say so.

## Commands, exit codes, mutations

| command | what | exit | mutation (exit) |
|---|---|---|---|
| `derive` | sympy residuals | 0 | `--mutate=eq` (1) |
| `dtest` | zero, D versus dlarge, conjugation, A1 | 0 | `--mutate=sign` (1) |
| `consts` | C1, C2, C4, C5, C6 | 0 | `--mutate=c1`, `c2`, `c4`, `c5`, `c6` (1) |
| `levels` | loops of Re psi against V | 0 | `--mutate=levels` (1) |
| `a2 CSV [--reuse] [--w10]` | A2 | 0 | `--mutate=q` (1) |
| `a3 CSV` | A3 and near xi = 0 | 0 | `--mutate=v` (1) |
| `cont` | S up to 60 at the first zero | 0 | `--mutate=off` (1) |
| `count CSV` | winding and zeros | 0 | `--mutate=edge` (1), `--mutate=coarse` (1) |

# Part 2: the author's changes, dcc8d20fc

I read the note after b96de202f (Theorem 1 bounds the sum of the indices), 97c8e37f7 (Lemma 11) and the rewritten A3,
and checked the numbers with new commands of `ladder_endless_review.py`: `lemma11`, `a2range`, `sheet`, `stokes`,
`index`, `far`, `consts c2 c3`, `a3`. **No error found.** The three points of part 1: the count is now stated for the
sum of the indices (the Remark on the index is right); "smooth" is proved to S = 28 for large omega and the note says
so; A3 is rewritten with its constants, still a sketch, and Lemma 11 uses a by-product of its proof that its statement
does not give.

| item | verdict | how checked |
|---|---|---|
| 1 Lemma 11: the 28 | holds | 28 = 1/(4(0.0088 + 1e-4)) = 28.09, from ln 2/(8 pi^2) = 0.00878 < 0.0088 by hand ((3.1) at y = 0); not in `geometry`. `lemma11`: Re H(e) = 0.0088 at xi = 1.5688; at and below it the bound is 28.09 or more, with the exact slow flow 125 or more; above it Re H exceeds the tip height by 0.0031 or more |
| 1 step 3 | gap (not written out) | "T0 lowest, C3, C2, Lemma 3 are all that A2 uses" is asserted for every xi in [1.569, 2.1]; Lemmas 7 to 10 are stated for xi near R. `a2range` and `consts c2`: A2's form and the cut margin hold at xi = 1.6 to 2.1 |
| 1 why finite to S = 28 | holds, wording | the bound is Lemma 5 along the damped detour from S = 0^- (Re psi falls from +infinity to psi(S)); the real axis is undamped outward. A3's statement does not give this, its proof does |
| 1 five zeros, one above 10 | holds | analytic solution to S = 60 at omega 3.98, 4.51, 4.96, 5.35, 5.70; at zero 30 of the note's list (omega 10.727) to S = 30 (`lemma11 --big`), C = 3.7627 against e^xi = 3.7380 |
| 2 Lemma 10, ln S_T | holds | ln\|D\| - w^2 Re Q_- - pi w = c ln w + d to 0.005, and arg D - w^2 Im Q_- - w ln\|S_T\| to 0.02 rad, at xi = 1.6, 1.7, 1.8, 1.9, 2.0, 2.1 on w in [4.5, 8]; pi w and w ln\|S_T\| are the real and imaginary parts of i w ln S_T |
| 2 \|D_-^*\| <= B/w \|D_-\| | consistent, not testable | at real xi D^* = -conj(D). At xi = 2.1 - 0.05i the ratio \|D^*/D\| is 0.0955, 0.0045, 1e-4 at w = 4, 6, 8: it is \|D_+\|/\|D_-\|, falling like e^(-0.16 w^2). The author's w\|p\| = 0.0856 is p on Lambda, not the end ratio |
| 3 Lemma 7, the sheet | holds | `sheet` at xi = 2.1: arg(psi - psi_-) at arg t = 0, -pi/2, -pi is 0, -3.15, -5.74 (rho 0.01) against 0, -pi, -2 pi, the rest being log corrections (0.55 rad, falling like 1/ln(1/rho)); at xi = R - 0.05i the loops of Re psi leave Delta first at T0 (V 0.2342, Re Q_- 0.2368); `consts c2`: cut margin 0.036, 0.063, 0.125 at xi = 1.57, 1.8, 2.1 |
| 3 commit 6b908c16f | holds | it concerns r >= 3.8, not Lemma 7. `far`: \|1 - n\| e^(Re t) <= 0.5868 (note 0.7); 0.35 e^(-1.9)(1 + pi/2) = 0.1346 < 0.14 |
| 4 Lemma 9 | holds | `stokes`: (5.1) from the limit problem, sympy residual 0; the recursion; c_k >= (4k-3) c_(k-1) > 0 to k = 400; c_k/(Gamma(k+b) 4^k) = 0.2342 with b = 1.2530, a nonzero Stokes constant. The new step (one function on -2 pi <= arg tau <= 0, the same ray at 0 and -2 pi) is sound given Lemma 8's uniqueness |
| 5 Theorem 1 and the Remark | holds | `index`: at zero 1, in the disc of radius 0.05, 0 zeros below the axis at w - 0.02 and 1 at w + 0.02: index +1 = after - before; D_xi = 4e3, m = 1. "Index <= m" is right: the loop of lower semicircles and vertical sides bounds a map without zeros. c >= 0.0535 (C6); five zeros of index +1 up to omega 5.70 |
| 6 A3 near xi = 0, h | holds | `a3`: ln\|D\|/w = 1.63 to 1.89 at xi = 0.02 - 0.02i, 0.05 - 0.1i, 0.02 + 0.02i, 0.002 - 0.001i, w = 4 to 10 (D(0, w): 1.66): no growth as xi -> 0; the h of S0 = 3/(8h) does not show in the numbers |
| 7 C3 | holds on a grid | `consts c3`: Re psi(inf) - Re psi(corner) < max(0, Re H) on 14 x 11 points, 0.03 <= r <= 1, 0.001 <= y <= 1.19; smallest margin 0.0107 (r = 0.10, y = 0.001, lower corner) |

## Details

**1. Lemma 11.** Step 1: psi(inf) - psi(S) = int C0 dS/(4S^2) >= 1/(4S) is right, as N0 falls and C0 = e^(xi - N0) >= 1
(the true value is about e^xi/(4S)). Step 2 needs V - Re P <= max(0, Re H, delta) at real xi with delta <= ln 2/(8
pi^2). I computed the tip heights Re H(e - 2 pi i) at real e: 0.00678 at xi = 1.5, at most 0.00746 up to 2.1. The
author's formal remark in section 7 (zeros gather at xi = 1.567, height 0.0069, S = 174) agrees: Re H = delta_1 there
and e^1.567/(4 * 0.0069) = 174. Step 3: Re H >= 0.0088 puts xi in [1.569, 2.1], a compact set, and Re H - delta_1 >=
0.0031 there, so h0 of Lemma 7 stays positive. A numerical test at omega above 10 is hard for a reason that is not in
the lemma. From S = 0.05 the fast mode grows by e^(omega^2 (psi(S) - psi(0.05))), about e^1000 by S = 30. The series at
S = 0 loses 1.5 to 2 bits per order (ball radii), and so does a Taylor step. So the start used 2400 bits and the steps
2300. My first runs, with fewer bits and with a float that underflowed when choosing the order of truncation, blew up
      near S = 0.06 to 1.3. The zero's digits were not the cause: the last run uses the note's 12 digits and reaches S =
      30. Those runs also made my first D at zero 30 (2e-9) worthless; the later runs have the accuracy check in
      `dauto`. At omega 3.98 to 5.70 350 and 900 bits give the same state at S = 60 to every digit printed.

**2. Lemma 10.** The test above is what the lemma gives: its size and phase. The part |D_-^*| <= (B/w)|D_-| enters A2
only through D = D_- (1 + O(1/w)) at real xi; the numbers say the correction is much smaller, and cannot say more.

**3. Lemma 7.** "Which sheet": the one reached from the pole side (arg t = 0) round T0 clockwise through arg t = -pi/2
to the cut (arg t = -pi), that is, seen from below. On it arg tau runs 0, -pi, -2 pi, as the note says. The note should
say in the lemma that the sheet is the one seen from below; "from psi_- and from psi_+" does not say which way round T0.

**5. Theorem 1.** (a) is the zero above every omega; the step to "infinitely many solutions" needs distinct (xi, omega)
to be distinct solutions, which part 1 checked (omega and xi are invariant). (b): c = 0.0511 from the certified C6 and
0.0535 from my grid, so 0.051 stands. The Remark is a theorem about each zero: index <= m. It does not give the number
of solutions unless m = 1 is shown, as the note says.

**6. A3.** In the new statement V may be discontinuous. Step 1 needs v <= V at every point: it follows, since for each
xi0 and h the bound u_w <= V(xi0) + h holds on a disc, so v <= V(xi0) + h a.e. there and, v being subharmonic, at xi0.

## Findings of part 2, ranked

**Wrong.** None.

**Gap.**
1. Lemma 11, step 3: extend Lemmas 7 to 10 from "xi near R" to "xi in [1.569, 2.1]" in their statements (a sentence
   each), or say that the compact set is covered by the argument. The numbers (A2's form, C2) hold on the set.
2. A3 or Lemma 11: state the by-product used, "y_- and y_+ are finite and slow at every real S with psi(S) <= L* - h".
3. omega_0 of Lemma 11 is not explicit. The numbers do not need it: the solutions are regular at omega 3.98 already.

**Wording.**
1. Lemma 7: the sheet is the one seen from below.
2. Section 6 says the 30 zeros come from a second program; my D agrees at zeros 1 to 5, and zero 30 is a zero (regular
   to S = 30).
3. 28 is not the limit: the exact slow flow gives S* >= 125, and 174 near xi = 1.567. State which is meant.

## Commands of part 2 (from `solver/inner_conv`; each exits 0, and each control exits 1)

| command | what | control |
|---|---|---|
| `lemma11 [--big]` | the 28; tips; zeros 1 to 5 to S = 60; with `--big` zero 30 to S = 30 (about 13 minutes) | `--mutate=l11`, `--mutate=off` |
| `a2range CSV [--xis=1.6,1.7]` | A2's form at real xi in 1.6 to 2.0 | `--mutate=q` |
| `sheet` | the sheet of Lemma 7, the loops at xi = R - 0.05i | `--mutate=sheet` |
| `stokes` | (5.1), the recursion, the growth of c_k | `--mutate=rec` |
| `index` | the Remark on the index at zero 1 | `--mutate=index` |
| `far` | the far-loop constants | `--mutate=far` |
| `consts c2 c3` | the cut margin at xi = 1.57, 1.8, 2.1; the corners | `--mutate=c2`, `--mutate=c3` |
| `a3 CSV` | now also ln\|D\|/w at four points near xi = 0 | `--mutate=v` |

`dauto` stops when the ball radii of the series leave fewer than 60 accurate bits and raises the precision; `cont_at`
makes the series at S = 0 with more bits than the Taylor steps.
