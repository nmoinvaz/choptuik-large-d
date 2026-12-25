# New mathematics from our own equations and data: a running notebook (#1326, #361)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). Scripts:
`solver/newmath/`. No sentence here claims that a result is new; the closest known results are named for a later check.

## Verdicts

- **Theorem 1 (proved by hand, algebra checked by `no_echo_proof.py`): smooth solutions without an echo exist, infinitely many, at every real D with 3 < D < 6.** Read by the
  coordinator session, which found one gap (step 3), now closed.
- **Theorem 2: infinitely many at each integer D from 4 to 34**, D = 6 included. Computer-assisted (ball arithmetic for the first 300 coefficients at each D, `no_echo_every_D.py`), read by the
  coordinator session, nobody outside. It redid the proof by hand and, with code of its own, the band and the signs at D 5, 6, 12 and 34.
- **At D = ∞ (2026-12-25 05:36 UTC) the problem is a recursion of one line, that of connected chord diagrams with one number changed**, and 24 smooth members exist there: computer-assisted,
  given Braaksma's theorem. `no_echo_chords.py`. The list itself is Clark and Pimentel's fluid list at w = 1 (below), known before by numerics.
- The rest is numerical evidence or conjecture, and is marked so where it stands.

## Theorem: infinitely many smooth solutions without an echo

Let n = D − 2 > 1 and φ = r ln(−t) + f(x), Ric = dφ dφ, a continuously self-similar solution regular at the center. Put Q = r²/n, 0 < Q < 1, and
N = n/(2(1 − Q)), which runs over (n/2, ∞). At the light cone the general solution behaves like |distance|^(N−1), so it is not smooth there.

**Theorem.** (a) For every Q in (0, 1) the solution regular at the center reaches its light cone, with the scalar's derivatives finite there. (b) At
D = 4, for every integer k ≥ 2 there is an r with k < N < k + 1 whose solution is analytic at the center and at the light cone. The same holds at
D = 5 for k ≥ 3, and at every real D with 3 < D < 6 for k > max(1, (D − 2)/2, 2/(6 − D)). So there are infinitely many, and they pile up at r² = D − 2. (c) At
D = 6, 7, 8, 10, 12, 16, 22, 30, 42 it holds for the k listed by the script (exact rational signs, 22 or 23 of the first 23).

At D = 4, k = 2 gives r²/2 in (1/2, 2/3): this is the solution found numerically by Brady, Choptuik, Gundlach and Neilsen at 0.577.

*Proof.* With y = c/x, w = y − 1 (w = ∞ at the center, 0 at the cone), ψ = w p/b, b = r/√(2n) and κ = 2N/n − 1, the field equations are the plane system (S1, S3)

  (w(w + 2) + κ(w + ψ)²) dψ/dw = 2N((1 + w)ψ − w).

1. *Reaching the cone.* For each r there is one solution analytic at the center (its series in x; n may be any real number > 1). There y → ∞ and
   χ = 1 − ψ = (n/(n + 1))/y + O(y^−3), so 0 < χ < 1/y at the start. The bracket is positive for w > 0. Moving inward χ grows, and it cannot meet
   1/y, because there dχ/dy = 0 > −1/y². So the solution exists down to w = 0. Also x q′ = (n − 1 + q)(p² + m² − q) (S2), so q > 0, which
   says ψ² < 2w(1 − ψ) (S4). So ψ → 0 as w → 0: the solution ends in the point (0, 0). Also 1 − q > 0, and 1 − q → 1 − Q there (S4), so x is
   finite at the cone and is an analytic coordinate along any curve that is analytic in w.
2. *The end point is a node* of the field w′ = bracket, ψ′ = 2N((1 + w)ψ − w), with rates 2 and 2N, N > 1. All curves but two enter it along the
   slow direction. The exceptional ones are w = κψ²/(4N − 2) + … (S5), and they break ψ² < 2w. For N not an integer there are analytic coordinates
   (ξ, η) in which the field is linear (Poincaré's theorem: both rates have one sign and no monomial is resonant). The slow curves are
   η = C ξ^N, and only C = 0 is analytic. So the center's solution has a finite C(N), and it is smooth at the cone exactly where C(N) = 0. C is
   continuous between integers: at a fixed small w the center's solution depends continuously on N, and so do the coordinates.
3. *Near an integer k ≥ 2 keep one more term.* The field's monomials ξ^i η^j have the divisors 2i + 2Nj − 2 in the first equation and 2i + 2Nj − 2N in
   the second. For N in a small interval around k all of them stay away from 0 and grow like i + j, except 2k − 2N, that of ξ^k in the
   second. By the theorem of Poincaré and Dulac with a parameter, there are coordinates, analytic in N on that whole interval, with
   ξ′ = 2ξ and η′ = 2Nη + ρ(N)ξ^k. With ξ = w + …, η = ψ − (terms in w) + …, the recursion (S7) gives ρ(k) = −R_k. The analytic curve is
   η = ρ ξ^k/(2(k − N)), and the general one adds C ξ^N. The center's curve crosses a fixed ξ_0 > 0 at a bounded η_0(N), so
   C(N) = ξ_0^(−N) η_0 − ρ ξ_0^(k − N)/(2(k − N)) = −R_k/(2(N − k)) + O(1). If R_k and R_(k+1) have the same sign, C has opposite signs at the two ends
   of (k, k + 1), and it vanishes in between.
4. *The signs at n < 4.* Let t = 1 + a_1 = (2N − 1)/(N − 1). By S6, κt² ≥ 2N − 1 when N ≥ 2/(4 − n). Then by induction all a_j ≥ 0 for j < N, since
   R_j ≥ ((j − 1)κt² − (2N + 1 − j)) a_(j−1) ≥ 2N(j − 2) a_(j−1), and R_k > 0 for every integer k > max(1, 2/(4 − n)). ∎

*What it does not say:* that there is only one per interval (seen numerically: N = 1.5, 2.359, 3.299, 4.266, 5.245, 6.231, 7.221 at D 4), or the count of modes.
*Read by the coordinator session (t5):* steps 1, 2 and 4 hold as written; step 3 had a gap, closed above as it proposed; its own code finds the same
r at D 4, 5 and 7. Nobody outside this project has read it. *Prior tools:* Poincaré's and Dulac's normal forms at a node.

### Theorem 2: each integer D from 4 to 34

**Theorem.** Let D be an integer, 4 ≤ D ≤ 34. For every large integer k there is a smooth solution without an echo with k < N < k + 1.
*Proof.* By step 3 it is enough that R_k has one sign σ for all large k. Put ε = 1/N, q = 1/n, T = w + ψ. The cone's series ψ = Σ a_j w^j obeys
(1 − jε) a_j = (ε(j − 1)/2 − 1) a_(j−1) + (q − ε/2) [T²ψ′]_j, and R_k is 2N times the right side at j = N = k.
1. *The limit ε = 0* is a_1 = 1, a_j = (4qj − 1) a_(j−1) + q·rest_j. In rest_j every product a_p a_s a_u, p + s + u = j + 1, has all its indices ≤ j − 2.
2. *The band.* Suppose 2qi ≤ a_i/a_(i−1) ≤ 6qi for I_0 < i < j, and |a_i| ≤ K(6q)^i i! for i < j (with 2 in place of a_1). Then |rest_j/a_(j−1)| ≤ 12q²K²(j − 2)T_j, where
   T_j = Σ_l 3^l (Σ_(p+s=l) p! s!)(j + 1 − l)!/(j − 1)!, 3 ≤ l ≤ 2(j + 1)/3. The first two terms are 167.4/(j − 1) and 5.1/(j − 1), the others lie between their end values and add up to
   less than 41/(j − 1), for j ≥ 300. So T_j < 240/(j − 1), and if 1 + 2880q³K² < 2qJ and J ≥ max(300, 3I_0 + 3) the band holds for all j > J. The script checks the start in ball arithmetic.
3. *Small ε.* Up to J everything is continuous in ε. Beyond J put ρ_i = (1 − iε)a_i/a_(i−1), and let K(ε) be the maximum over i ≤ J of |a_i|/((6q)^i i!) times (1 − 2ε)(1 − 3ε)...(1 − iε). J is fixed, so
   K(ε) → K. In the bound of rest_j the two smaller indices p, s bring (p − 1) + (s − 1) = l − 2 factors 1/(1 − iε), each with i ≥ 2. The largest index m brings the l − 2 factors 1 − iε with
   m < i ≤ j − 1, and each of these i is larger than each of those, so the product is at most 1. The factors with i = 1, from a_1 = 1/(1 − ε) and t_1 = 1 + a_1, are not in this pairing. There are at most
   three of them and each is 1 + O(ε). So the bound of step 2 holds with a factor 1 + O(ε). The coefficient of a_(j−1) changes by ε(j − 1)/2 − 2εj + O(εj). That is not small by itself when j is near
   N, but it is small against 4qj, and only this is used. The inequality of step 2 is strict with room that grows like j, so ρ_j stays in the band for all j ≤ N once N is large. All a_j then keep the
   sign σ of a_J, up to j = N = k. ∎
4. *D = 6 is special.* There the limit is ψ = w exactly, since ψ = a_1 w solves the equation when N = 2/(4 − n). To first order in ε, a_j = εb_j with b_2 = −1/2, b_j = (j − 1)b_(j−1), which is in the band.

*Where it could fail:* the late sign of the limit flips at n = 4, 6.109774, 8.167782, 10.205442, 12.232506, ... (`--zeros`), so only D = 6 among the integers in the range. At D 42, 52 and 62 the bound does not close with J = 300; 35 to 41 were not tried.
*Checks:* the exact R_k have the predicted sign from some k ≤ 25 to k = 60 at all 31 values of D. A K forty times too large fails, and so does the sign of the next D at D = 5.
*From outside:* the signs of R_k switch between k = 16 and 17 at D 12 and D 14, so the gap (16, 17) must hold an even number of members. Direct integration finds two there (N = 16.0053, 16.9979
and 16.0070, 16.9981) and one in every other gap up to 17 and 18. At D 24 and 34 that root finder failed, so there is no such check.

### D = ∞: a recursion of chord diagrams

With r²/(2n) = s, z = t/√(2s), k = √(2s)φ_t/c, A = zc and ′ = (1/c)d/dz the solutions φ = r ln t + f(z) obey **k′ = r − Ak, A′ = 1 − k²** (checked symbolically). These are Halldórsson's curves that
expand and boost (arXiv:1212.0276, Theorem 9.1 and Section 9, read), with his two saddles. With x = r², k² = xζ, Ak = r(1 + g), the solution that is regular on the cone side is g = Σ g_j ζ^j:

  **g_1 = 1, g_2 = 1 − x, g_j = (j − 1) Σ_i g_i g_(j−i) for j ≥ 3.**

- At x = 0 these are 1, 1, 4, 27, 248, 2830, ..., the numbers of connected chord diagrams (Stein's recursion; Courtiel and Yeats, arXiv:1603.08596, Proposition 5, read). At x = 1 all vanish: the flat cosmology.
- For x < 1 all g_j > 0 and g_j ≥ 2(j − 1)g_(j−1), so the series diverges: **no smooth member with 0 < r < 1.** One line, proved.
- *Members.* At x = 2, 3, 5, 7, ..., 47 the late sign alternates (the band argument again, with ratios in [j, 3j]). The late constant S(x) is, up to a factor, the jump of the Borel sum, entire in x (Braaksma's
  theorem), and where it is 0 the series converges. So there is a member in each of the 23 gaps, and with r = 1 there are 24. That they are infinitely many is **not proved** at D = ∞.
- *A guess that failed:* one member in each 2m < r² < 2m + 2. It holds up to m = 7; r_8² = 16.0189 and r_9² = 17.9894 share the next gap, since r_j² − 2j falls toward −1/2.
- **Conjecture:** as polynomials in x all g_j have only real zeros, all ≥ 1. FLINT isolates them: true for j = 6, 10, 16, 24, 40, 60, 90, 140. Then all members are real and S has no other zeros. I have no proof.

### Prior work on solutions without an echo

| text | how read | contains | not found in it |
|---|---|---|---|
| Christodoulou, Annals 140, 607 (1994) | **not read**; its system and expansions as restated in Singh, arXiv:2210.11325, App. A | D 4: the plane system (his k² = Q), the exponent k²/(1 − k²) = N − 1, the rough part not zero for 0 < k² < 1/3 | (in Singh) k² ≥ 1/3, smooth members, other D |
| Brady, gr-qc/9409035 | full text searched, App. B and C read | D 4: every κ, the same exponent, "a one parameter family of curves" through the cone's point for 4πκ² < 1 | which members are smooth there |
| Zhao, arXiv:1503.00666 | Secs. 2.1, 2.2 read, rest searched | **the family at every D**: plane system (2.11) to (2.14), fixed points, phase diagrams at D 5 and 6, classes k² ≥ D − 2 and k² < D − 2 (our r²) | any question of smoothness at the cone: he asks regularity at the center only, γ(0) = 0 (2.16) |
| Brady, Choptuik, Gundlach, Neilsen, gr-qc/0207096 | full text | D 4: smooth members expected at "isolated values" of κ; found 4πκ² = 1/3 (Christodoulou's) and 0.577 by shooting, with 0 and 1 growing modes | a proof, a third member, other D |
| Harada, Maeda, gr-qc/0311014 | Secs. II B, V | D 4: the same two; kinks grow on both when 4πκ² > 1/2 | a third member, other D |
| Clark, Pimentel, arXiv:2612.11914, 2612.11918, 2612.11898 | recursion, App. C in part, summary, Table 1; the rest by SELECTION_PRIOR.md | **D = ∞, fluid p = wρ, 0 < w < 1: smoothness at the sonic point selects a discrete list, first the flat cosmology; γ = 1/2; "Each successive higher central density branch examined beyond GRHA has one additional physical growing mode"** | w = 1, a proof, higher members at finite D |
| Carr, Coley, gr-qc/9806048 (review) | by search | D 4 fluids p = αμ: bands of solutions with "just one solution per band being analytic at the sonic point", numbered by oscillations; credited to Bogoyavlenskii 1985 and Ori, Piran 1990 (neither read) | the scalar beyond a list of names |
| Sandine, arXiv:2310.18870 | abstract, Theorem 1.1, outline | Newtonian isothermal gas with gravity: "infinitely many radial self-similar implosion profiles", **proved**, analytic. The nearest theorem in kind; its method is another (gluing near the static solution) | relativity, scalar field |
| Merle, Raphaël, Rodnianski, Szeftel, Annals 196, 567 (2022); Guo, Hadžić, Jang, arXiv:2112.10826 | abstracts in part | smooth self-similar fluids: a sequence without gravity; one with gravity at small pressure | the scalar field |

The sweep for works citing Brady 1995 and Zhao was 8 web searches, no citation index; it found no later work on the scalar's smooth members.

**So the family at every D, the list at D = ∞, the pattern "one more growing mode each" and the exponent 1/2 there are not ours.** Not found in the texts above: the sign
argument, infinitely many smooth members at 3 < D < 6, the scalar's list at finite D past the second member, and the count j at finite D.

## Checks

Run from the root of the repository. Each exits 1 when it fails, and each control must fail.

| script | what it checks | controls |
|---|---|---|
| `no_echo_proof.py` | Theorem 1: identities S1 to S7, exact signs of R_k | `--mutate=eq`, `sign`, `obstruct` |
| `no_echo_every_D.py` | Theorem 2: band, K and tail in ball arithmetic; exact signs of R_k to k = 60; `--zeros=17` | `--D=5 --mutate=tail`, `--D=5 --mutate=sign` |
| `no_echo_chords.py` | D = ∞: the reduction, the late signs, `--roots=60` | `--mutate=reduction`, `band`; `--even` |
| `no_echo.py`, `no_echo_plane.py` | the list r_j by two routes, finite D and D = ∞ | `--mutate=cone`, `kappa` |
| `fluid_limit.py` | the D = ∞ list against the fluid recursion of Clark and Pimentel at w = 1 | `--mutate=recursion` |
| `no_echo_modes.py`, `no_echo_colloc.py` | growing modes by winding number and by collocation | `--mutate=shift`, `lapse` |
| `no_echo_beyond.py` | apparent horizons beyond the cone (prints only, no pass rule) | none |

## Diary: guesses, forecasts and outcomes

This section is the working record, failures included. Nothing above rests on it.

### Ideas and where they stand

| # | idea | state |
|---|---|---|
| 1 | at D = ∞ the equations are the flow of a spacelike curve by its curvature in the plane dX² − dT²; the scalar is the tangent's rapidity, r²/(2n) the time | checked symbolically (`curve_flow_check.py`); an echo is a curve that repeats at the scale e^(−Δ), checked on solutions 1 to 5 (`curve_repeat.py`) |
| 2 | exact rates 0, 1, 2 are moves of the plane, scale and time; maximum of the scalar at the center | rates checked; maximum not done |
| 3 | no solution without an echo | **false**; it led to the theorem above |
| 4 | growing modes of echoing solution n: 2n − 1 at D = ∞ | open; solutions 4 and 5 are the blind test |
| 10 | late harmonics have a size fixed by a complexified big bang | holds, below |
| 5 to 9 | weighted length, short waves, other matter, identities at finite D, crossings | not started |

### Predictions, written before the data

- **2026-12-25 04:22 UTC, growing modes at D = ∞ (idea 4), the convention added at 04:22.** Count the modes with
  Re λ > −0.1. Two of them, λ = 0 and λ = 1, are shifts of the echo's phase and of time and are not counted as growing.
  The prediction is 2n − 1 growing modes, 2n + 1 in all: **solution 4 has 7 growing (9 in all), solution 5 has 9 growing (11
  in all)**, each the exact rate 2 and n − 1 complex pairs.
  - *Solutions 1 to 3 are not blind.* Solutions 1 and 2 have 1 and 3 by reviewed counts. For solution 3 I had read
    `solver/inner_conv/data/modes_by_solution.csv` at 04:19 UTC, before writing this: 0, 1, 2, 2.167 ± 1.150i and
    2.758 ± 2.280i, so 5 growing. A recount is under way, because the walk that found them could miss turns.
  - *Evidence against, at finite D.* A preliminary count of solution 3 at D 58 gives 7 growing modes (told by t5; I have
    not read the report). If it holds, 2n − 1 is false there, or a pair crosses Re λ = 0 between D = ∞ and 58. Solution 2
    has 3 at D 8, 55, 65 and ∞. So the claim is for D = ∞ only, and an index would have to change along D for solution 3.
  - *Where the new pairs should lie*, a guess from the pairs of solutions 2 and 3 (2.207 ± 1.187i; 2.167 ± 1.150i and
    2.758 ± 2.280i): the k-th pair near 2 + (0.15 to 0.17)k² ± (1.13 to 1.15)ki for solution 4, so near 2.15 ± 1.13i,
    2.65 ± 2.27i and 3.4 ± 3.4i, the last to about 0.2.
- **2026-12-25 04:28 UTC, late harmonics at the center, every D (idea 10, came out of the curve picture).** At D = ∞ I have looked at the
  data already: the harmonics a_ν of dφ/dθ at the center, φ normalized by Ric = dφ dφ, satisfy |a_ν| q^(−ν/2) → 2 for all
  five solutions (2.00008 at ν = 47), with q the limit of |a_(ν+2)/a_ν|. Reading: φ has logarithms ±1·ln(t − t_*) at complex times.
  - *The forecast for finite D, from no finite-D data:* the point t_* is a complexified big bang. Near it the solution is
    the flat, homogeneous cosmology filled by the scalar, so φ = ±√((D−2)/(D−1)) ln T, T the proper time at the center.
  - (a) With the echo's phase measured in **proper time at the center**, |a_ν| q^(−ν/2) → 2√((D−2)/(D−1)): 1.6330 at D 4, 1.8257 at
    D 7, 1.8856 at D 10, 1.9899 at D 100.
  - (b) With the solver's own time (c = 1 at the light cone), the limit is √((D−1)/(D−2)): 1.2247 at D 4, 1.0954 at D 7, 1.0607 at D 10. At
    large D it is reached only for harmonics ν well above √D, after a stretch near 2.
  - It should hold for the second solution too, and for no other constant.
  - **First check, 04:29 UTC, D 4 at 96 points** (`late_harmonics.py`, state `d4hm_D4.0000_M96`): in the solver's time the size is 1.22418 at
    ν 31, 1.22450 at ν 37 and 1.22480 at ν 43, against the forecast 1.224745. In proper time it falls through 1.6651 (ν 19) and
    1.6624 (ν 25) toward 1.6330 before the grid ends it. A law that says 2 misses by 18% and 39%.
  - *Prior here:* at D = ∞ the weight 1 was already found and derived in #397 (EEG_PROFILE.md section 10, the residue ω/√2 of
    the first solution's profile). What this notebook adds is the finite-D law, its reason, and solutions 2 to 5.
- **2026-12-25 04:30 UTC, the next term of the late harmonics.** Written after seeing the D 4 table above, before fitting any exponent and
  before any other D. Reason: the next term near the big bang is the curvature of space, whose mode has a double root and so a
  logarithm. For a cosmology with curvature K (exact solution) the center's φ is ½√((D−1)/(D−2)) ln tanh(K-scale × u) with u regular in the solver's
  time, which has no first-order term.
  - In the solver's time the correction to the size falls as **ν^(−2)** (up to ln ν), with no 1/ν term, at every D.
  - In proper time it falls as **ν^(−2(D−2)/(D−1))** (up to ln ν): 4/3 at D 4, 16/9 at D 10.
- **2026-12-25 04:45 UTC, solutions without an echo.** The conjecture "at D = ∞ only r = 0 and r = ±1 are regular" is **dead**: the late coefficients also vanish at
  r = 1.622522, 2.105483, 2.511055, 2.866293, ... *Forecast for finite D, before any such solve:* a discrete list at each D that tends to these like 1/D.
  - **Outcome, 04:55 UTC: holds.** r_1 = 1.0734356 (D 4), 1.1890134 (D 5), 1.3158980 (D 7), 1.4445802 (D 12), 1.5255524 (D 22), 1.5717164 (D 42). A second route (Runge-Kutta from
    the center and from the cone, matched) gives the same r to 1e-9 at D 4, 5, 12. At D 4, r_1²/2 = 0.57613 is Brady et al.'s 0.577: a check from outside.
- **2026-12-25 04:56 UTC, their growing modes, before computing any.** Guess: r_j has j + 1 at D = ∞ besides the shifts, all real.
  - **Outcome, 05:00 UTC: wrong by one, it is j** (`no_echo_modes.py`). The shift of s, put back in the gauge c = 1 at s = 0, has amplitude r(r² − 1), so at r = 1 it is only gauge.
  - Rate of r_1's mode: 1.064 (D 4; the paper gives 1.065 and 1.055), 1.25161 (D 5), 1.46467 (D 7), 1.68644 (D 12), 2 (D = ∞). So the exponent falls from 0.94 to 1/2, while the
    echoing solution's rises from 0.374 to 1/2.
- **2026-12-25 05:19 UTC, forecast against Clark and Pimentel, arXiv:2612.11914, written before their recursion (2.23) was opened.** A stiff fluid
  p = ρ is a scalar field with a timelike gradient. At the center ρt² = r²/2 in units 8πG = 1, at every D. So the roots η_00 of their D = ∞ polynomial a_n(w, η_00) = 0
  at w = 1 should go to r_j²/2 = 0.500000, 1.316289, 2.216529, 3.152698, 4.107818, 5.074258, 6.048050. Seen before writing: their first root 2/(1 + w)² and their spacing 2/(w(1 + w)), which at w = 1 are 1/2 and 1 and agree already.
  They leave w = 1 out. Fails if a root of theirs in this range is missing here, or the reverse, or the values differ by more than their convergence with n.
  - **Outcome, 05:20 UTC: holds** (`fluid_limit.py`, `fluid_limit.csv`). At w = 1 the zeros of a_40 and a_60 between 0.3 and 5.5 are these six numbers, to 1e-12, and no
    others. Controls: w = 1/5 gives the published 50/9; a wrong factor in the recursion fails. So **the D = ∞ list is the w = 1 end of their fluid family**, by code that shares
    nothing with `no_echo.py`. It confirms the numbers and takes the D = ∞ list off our side.
- **2026-12-25 05:22 UTC, the count over more cases (numerical evidence; replaces an entry of 05:17 that said too much).** In 27 cases r_j has exactly j growing modes, all real:
  - *Winding number*, 17 cases, `no_echo_modes.csv`: D = ∞ (j 0 to 5), D 12 (0 to 3), D 7 (0 to 2), D 22 (1, 2), D 5 (0, 1). The box is −0.487 < Re λ < min(6, D − 3.02),
    |Im λ| < 8, so it cannot see a mode with Re λ above D − 3.
  - *Collocation*, 11 cases, one of them shared, `no_echo_colloc.csv`: D 4 and 6 (0 to 3), D 5 (1 to 3). It lists the eigenvalues that settle with M and do not move with the grid's outer edge.
    It proves nothing complete. Growing rates at D 4: r_1 1.063957, r_2 1.242050 and 0.669398, r_3 1.339082, 0.813936 and 0.495294.
  - *Runs that failed and are not in the count:* winding at D 4 (three; the constraint's pole D − 3 = 1 sits on the rate 1) and D 5 j = 2 (a wrong r from the low-order sign method);
    collocation at D 5 and 7 j = 0 (Newton did not converge) and D 7 j = 1, 3 (rates not settled). The first collocation version, before the edge test, printed a false rate
    3.0064 for D 6 j = 0: it is the band D − 3 + q(x), and it moves with the edge. A rate −1.3333 quoted for r_0 at D 4 had not converged and is withdrawn.
  - *Horizon* (`no_echo_beyond.py`): at D 4, 5, 7, 12, 16 every member tried, the flat cosmology included, meets an apparent horizon beyond the cone. So, as Brady et al. say
    for D 4, they are not at the scalar's threshold.
  - *Echo and no echo:* r is an amplitude, not a rate, so these are not zeros of the echo's selection rule at imaginary ω. An echo with drift, φ = rτ + periodic, could branch
    off only where a complex pair crosses Re λ = 0. No complex mode was seen in the boxes above.
- **2026-12-25 05:01 UTC, late harmonics at large D: the crossover from 2 to 1.** Seen first in the first solution at D 4000 and 1000; the formula has no free number.
  - *Reason:* near the big bang the center's φ is ln T. The solver's clock is set at the light cone, and the translating solution
    c = T/√(T² − 2s), read at s = t²/(2n), turns the clock into t = √(T² − t*²/n). So φ = ½ ln(t² + t*²/n): the one point of strength 1 splits
    into two of strength ½, at t*(1 ± i/√n). In the echo's phase they lie ω/√n above and below it.
  - *Law:* |a_ν| = 2 cosh(νω/√n) q^(ν/2) in the solver's clock against 2 q^(ν/2) in the center's proper time. The solver's q is larger by e^(2ω/√n).
  - *Already seen:* D 4000, ν 13 and 17: 1.5436 and 1.3922 against 1.542 and 1.391. D 1000, ν 17: 1.0726 against 1.0740.
  - *Forecast, no state of these read yet for this purpose:* the same formula holds for the second solution and for the third and fourth at large D,
    with each one's own ω, with an error of relative order 1/√n.
  - **Outcome, 2026-12-25 05:02 UTC:** holds for all four (`crossover.py`; the check reads cosh(νω/√n) directly as the ratio of the two clocks' harmonics). The
    measured shift over the forecast one, at the last clean ν: 0.875 (D 250), 0.932 (D 1000), 0.958 (D 4000) for the first solution, and at
    D 1291 0.931, 0.929 and 0.897 for the second to the fourth (ν 13, 13, 7: those states keep fewer harmonics). The gap closes like 2/√n.
- **Outcome of the 04:30 forecast on the next term, same time.** Proper time: **holds**. The exponent between ν 41 and 51 at D 4 is 1.296 and rising
  (forecast 4/3); at D 5.5 1.52 (forecast 1.556); at D 8 1.68 (forecast 1.714). Solver's time: **failed**. There is a 1/ν term, 0.03 + 0.46i at D 4 and
  about 0.08i at D 8, that is, a term (t − t*) ln(t − t*).
- **2026-12-25 05:02 UTC, off the center at D = ∞, before looking.** The local solution is φ = ½ ln((t − t*)² − 2s): away from the center the point of strength 1
  splits into two of strength ½, now along the real direction of the echo's phase.
  - *Forecast:* with u = 2s/t², the harmonic ν of φ at u is the center's times ½[(1 + √u)^(iνω) + (1 − √u)^(iνω)], for small √u and large ν. So it
    beats and nearly vanishes where νω√u = π/2, 3π/2, ... Test: solution 1 and 2, √u from 0.02 to 0.3, ν 9 to 31. Control: ω of the other solution.
  - **Outcome, 05:03 UTC (`off_center.py`): holds near the center.** Solution 1: √u 0.02, ν 13: +0.5466 against +0.5454; √u 0.05, ν 13: −0.774 against −0.791; √u 0.1, ν 17: 0.900 against
    0.921. The error grows with √u, to 0.1 to 0.4 at 0.15. Solutions 2 and 4 behave alike. Control with ω = 4.2 for solution 1: off by 0.05 to 0.97.
- **2026-12-25 05:40 UTC, the finite part at the complex big bang, before any number is looked at (idea 11).** Near the point t* put φ = σ(ln T + φ_0 + c_1 T + ...), T the time from it. At D = ∞ the
  term c_1 T forces a series in s/T² whose coefficients grow like factorials (sympy, to order 9: 2, −25/3, −43, −225.25, −1683.5, ...). An analytic solution should not have it, so c_1 = 0. This is a
  reason, not a proof.
  - *Forecast:* in the echo's phase, dφ/dθ = σ[1/(θ − θ*) − 1/(2ω) + o(1)]: **the finite part at the pole is −σ/(2ω)**, real, for every solution at D = ∞, each with its own ω. Without the rule it
    would be a complex number of the solution's own. At finite D the same in proper time, times √((D − 2)/(D − 1)).
  - *Fails if* the finite part of any of the five solutions differs from this by more than the error of the tail of its sum.
  - **Outcome, 05:41 UTC (`finite_part.py`): holds at D = ∞ for all five.** Distance from −1/(2ω), |F| near 0.1: 3.0e-7, 1.7e-7, 9.3e-7, 6.5e-7 for solutions 1 to 4, 4.7e-4 for the fifth (few harmonics).
    Controls fail: a_1 changed by 1 percent moves F by 0.02, the next solution's ω misses by 0.006 to 0.03. *Disclosed:* the first run, with one fixed cut at ν 47, missed at solution 4, since the
    cut lay in the noise. The cut is now the one whose fitted C is nearest to ±2i, a rule that does not use F.
  - *Finite D* (`finite_part_D.csv`): off by 0.6 percent at D 7 and 0.7 percent at D 8, inside the spread of the fits. At D 4 and 5.5 (off by 6 and 1.5 percent) the spread is too wide for a verdict, and
    the states at D 250 and above keep too few harmonics.
- **2026-12-25 05:52 UTC, how the D = ∞ list goes on, from a hand calculation, before more members are computed.** With ε = 1/r² the equation is a slow curve with one saddle, and the obstruction is
  |d| sin(πr²/2 − 3π/4 + O(1/r)). *Forecast:* **r_j² = 2j − 5/2 + b/√j + ...**, so r_j² − 2j tends to −2.5 exactly. (Known when writing: 13 members, r_13² = 23.9229; a guess by eye gave −2.55.)
  - By the same reason the sign of Theorem 2's limit should flip at n = 2m + 1/2 + O(1/√n), never at an integer once n is large. (Known: flips up to 16.2697.)
  - *Fails if* extrapolation of more members misses −2.5 by more than its own spread.
  - **Outcome, 05:53 UTC: holds.** Ten members, j = 16 to 128 (r_128² = 253.6214), extrapolated in powers of 1/r: −2.4999998, and −2.4999998, −2.5000008, −2.5000039 with the first ones left out.
- **2026-12-25 05:55 UTC, one rule for every D, from the same calculation, before any member is computed at D above 14 or any flip above 16.27.** With u = (1 + w)² and T = (u − F)/√u the plane system is
  [(1 − Q)u(u − 1) + Q(u − F)²](2uF_u − F) = n u²(F − 1), and at D = ∞ (u/Q for u) (F² − u)(2uF_u − F) = r²u²(F − 1). The large parameter is r² = nQ in both. *Forecast:* the smooth members are at
  **N = (D − 2)/2 + m + 3/4 + b(Q)/r + O(1/r²)**, m whole, b linear in Q with the D = ∞ value at Q = 0; and the flips of Theorem 2's limit are at n = 2m + 1/2 − 2b(1)/√n.
  Hence R_k keeps one sign, and there are infinitely many members, at every large integer D. *Fails if* members at n = 40 and 100 leave the rule by more than about 2/r².
