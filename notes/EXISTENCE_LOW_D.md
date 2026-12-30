# EXISTENCE_LOW_D: can a Newton-Kantorovich existence proof close at D = 4 and below? (#1335)

Issue [#1335](https://github.com/nmoinvaz/choptuik-large-d/issues/1335). Run on dh610 (Fedora, 20 cores) on 2026-12-30,
branch `wip/i1335-exact4`. Everything here is a numerical test in float64 or ordinary precision, with the norm of each
quantity stated. **None of it is a proof and none of it is a rigorous enclosure**: a quantity called measured is a
sample or a lower estimate of a supremum, and every extrapolation is a fit choice. Status word of the whole note:
*numerical evidence*, except where a line says *checked symbolically*.

Raw output (logs, states, CSVs of every run) is in folder `I1335-exact4-dh610/` of the raw-data repository: `r1/` cone
orbits and closing logs, `r2/` RT states, `r4/` and `r5/` RT block runs. `r3/` is void (a first block ladder with an
artefact in the Nyquist columns of the K ladder, replaced by `r4/`).

Two sources were read as data, not instructions: M. Hernanz, technical report of 22 December 2026 (Hernanz), and the
Zenodo record 25547669 (Gonçalves). Both are computer-assisted at D = 4 only. None of their programs was run; the
scripts `solver/rt/cone_*.py` here are our own implementation of the objects his text defines.

## Answer

| D | Cone route (Hernanz), our measured S, K₂ | Fourier × Chebyshev (RT) route, whole-space Z < 1 |
|---|---|---|
| 4 | closes in the measured sense at degree 87; 99–100 for a lift residual of 1e-10 | does not close on any grid that fits |
| 3.8 | degree 95–96; 1e-10 at 106 | not run |
| 3.5 | degree 119–122; 1e-10 at 124–127 | does not close; Z 1.05–1.4 times that of D 4 at equal block |
| 3.46 | degree 121–124; 1e-10 at 125–127 | not run |

- **Cone route.** The measured closing condition 4 S² K₂ ε ≤ 1 is reached at degree 87 (D 4) rising to 122 (D 3.46),
  +40%. These S and K₂ are measured values, 250× and 3×10⁸× below Hernanz's majorants (§3); a proof needs majorants,
  with which his degree at D 4 is 352. His majorants for real D are not derived here.
- **RT route.** Z stays at 3.5–5.5 on every grid that fits in 24 GB with a Chebyshev tail of N = 81 or more (K 8–10,
  Nb 60–140). Estimated size for Z < 1: a dense complex matrix of 2×10⁴–4×10⁴ unknowns, 39–142 GB and 1–8 CPU hours per
  block (§5). That is an extrapolation of two measured points and a reading of the tail, not a run, and the tests do
  not show where Z would stop.
- **Real D.** The equations stay semilinear with bounded operators for 3 < D < 4 (*checked symbolically*, §2). The
  bounds worsen as D → 3.

## 1. The closing condition and the norms (planted check)

For F(x) = 0, x₀ the stored solution, X an approximate inverse of DF(x₀), the map T(x) = x − X F(x) sends the ball
|x − x₀| ≤ r into itself when Y + Z r + C r² ≤ r, with

| Quantity | What it is | Norm |
|---|---|---|
| Y | \|X F(x₀)\| | in the unknown space; **not** \|F\| (rows) |
| Z | \|I − X DF(x₀)\| | weighted ℓ¹ operator norm on the whole space: largest weighted column sum |
| C | sup \|X B(a, b)\| / (\|a\| \|b\|), D²F = 2B | same weights; a sample, so a lower bound of the sup |

A root then lies within r₋ = ((1 − Z) − √((1 − Z)² − 4 C Y)) / (2 C) of x₀ when (1 − Z)² ≥ 4 C Y. Hernanz's form
(his Prop. 17) is 4 ‖S‖² K₂ ε ≤ 1, with S his inverse, K₂ the bound of D²F and ε the residual.

`solver/rt/rt_nk_test.py planted` runs this on a quadratic problem with a known root, DF singular values 1 to 1e-3,
and x₀ at distance 3e-4 from the root. Run from `solver/rt`:

| Command | Exit | Decisive line |
|---|---|---|
| `planted` | 0 | Y 2.995e-4, \|F\| 1.37e-5, Z 0.367, C 25.1, r₋ 4.82e-4, true distance 3.0e-4: PASS |
| `planted --mutate=normF` (Y = \|F\|) | 1 | r₋ 2.17e-5 < distance 3.0e-4: FAIL |
| `planted --mutate=quad` (quadratic term × 1.01) | 1 | Y 6.29e-2, r₋ none: FAIL |
| `planted --dist=0 --ytol=1e-9` | 0 | Y 0: PASS |
| `planted --dist=0 --ytol=1e-9 --mutate=move` (one coefficient moved by 1e-6) | 1 | Y 1.09e-6 above 1e-9: FAIL |

A correct Newton-Kantorovich test does not fail when x₀ moves inside the ball: Y grows by the distance and r₋ still
covers the root. So `--mutate=move` fires only with x₀ on the root (`--dist=0`) and a tolerance on Y. At the default
distance it passes; that is reported, not fixed.

On real data (24x41 D 4, `nk --blocks 6:35`, logs `r4/mut_*.log`) the unmutated run already fails through Z = 14.2 (Y
2.06e-2). With the mutations: `coef` (Ω₃ coefficient × 1.01) changes Y to 1.16e-1 and exits 1; `move` (1e-6) leaves Y at
2.06e-2 and exits 1 for the same Z; `small` (block K 1, Nb 3) exits 1 with Z = 530. **The 1e-6 control does not fire
through Y on real data**, because Y is the truncation of the stored solution beyond the block, far above 1e-6; and since
every real run fails through Z first, no real-data mutation could flip a verdict.

## 2. The equations at real D

With k = D − 2 the sphere dimension, g = −Ω² du dV + r² dω_k and Ric = 2 dφ dφ, `solver/rt/cone_realD_check.py`:

- checks the warped-product Ricci formulas against the explicit metric at k = 2 and k = 3 and takes the field equations
  for real k from them (*checked symbolically*);
- writes the cone functions in the similarity variables and checks, modulo the field equations, the Riccati form of ρ″,
  the β, Z and mass equations with the averaging operators A_p f = s^(−p−1) ∫₀ˢ t^p f dt, p = k − 2, k/2 − 1, k, the
  evolution of W and q, and the scale equation: exact reduction, then random rational jets in 40-digit arithmetic,
  largest residual 4e-40 (*checked symbolically* and numerically at random jets); and
- repeats the check at k = 2 with Hernanz's Eqs. (11)–(12) literally. Exit 0; each
  `--mutate=raych|beta|zeq|mass|nw|nq|scale` changes one coefficient and must exit 1.

Each operator has norm 1/(p + 1) on the Chebyshev ℓ¹ space of the ellipse while p > −1; the fastest to degrade is
p = k − 2, with norm 1/(D − 3). The coefficient of the c term of the β equation is k/(k − 1).

| D | k | p = k − 2 | ‖A_{k−2}‖ = 1/(D − 3) | coefficient k/(k − 1) |
|---|---|---|---|---|
| 4 | 2 | 0 | 1 | 2 |
| 3.9 | 1.9 | −0.1 | 1.11 | 2.11 |
| 3.8 | 1.8 | −0.2 | 1.25 | 2.25 |
| 3.6 | 1.6 | −0.4 | 1.67 | 2.67 |
| 3.5 | 1.5 | −0.5 | 2 | 3 |
| 3.46 | 1.46 | −0.54 | 2.17 | 3.17 |
| 3.1 | 1.1 | −0.9 | 10 | 11 |

(`solver/rt/data/rt_nk_cone_operators.csv`, all columns.) The system stays semilinear in the cone variables with bounded
operators for 3 < D < 4; beyond these operators and coefficients no real power or quotient appears. As D → 3 both
the operator norm and the coefficient diverge: the route does not reach D = 3.

## 3. Hernanz's closing quantities at D 4 and ours at D 4 to 3.46

His Prop. 22 at D 4: degrees (352, 54), k₁ = 300, Z₁ ≤ 3.11e-2, ‖S‖ ≤ 7.84e5, ‖F‖ ≤ 1.9e-28, K₂ ≤ 2.5e9, so 4 S² K₂ ε =
1.2e-6. These are rigorous majorants made for an interval proof. **Ours do not come out as his, and cannot:** they are
measured values of the same objects at degree 80 (weights cosh(m η*), η* = 0.215, G = 35 windows, float64). This is a
discrepancy of kind (a majorant against a measurement), reported as such.

| Quantity (D 4) | Hernanz (majorant) | Here (measured, n = 80) |
|---|---|---|
| ‖S‖ | 7.84e5 | 3.16e3 |
| K₂ | 2.5e9 | 7.5 (a lower estimate of the Lipschitz ratio over probes) |
| Z₁ | 3.11e-2 at k₁ = 300 | 4.8e-2 at k₁ = 40, 2.3e-2 at 45, 4.0e-3 at 60 (float64 cannot resolve columns above 55; the file says how they are bounded) |
| half period T | 1.0575045656374633 | 1.057504565631854 (Richardson limit over three step sizes, `cone_T_h.py`; a fit choice) |

Checks of the cone solver: `cone_orbit.py` restart exits 0 (max\|R\| 4.2e-14); `--mutate=nojump` (identity for the jump
J) exits 1 with a FAIL line. `cone_T_h.py` PASS (T* − ref = −5.6e-12, tolerance 2e-11); `--mutate=power` (order 2) exits
1 (−8.0e-11). `cone_delta.py` agrees with the stored Δ of `hp/data/delta_all.csv` to ≤ 3e-10 at D 4, 3.8, 3.6, 3.5, and
at D 4 is compared with his enclosure of Δ; `--mutate=sign|twice|centre` each exit 1.

| D | μ₁ of the half-period monodromy | ‖S‖ | K₂ | orbit decay rate q / W | Z₁(k₁ = 40) | Z₁(k₁ = 50) | Z₁(k₁ = 60) |
|---|---|---|---|---|---|---|---|
| 4 | 100.2 | 3.16e3 | 7.5 | 0.491 / 0.509 | 4.8e-2 | 1.2e-2 | 4.0e-3 |
| 3.9 | 111.5 | 3.30e3 | 9.3 | 0.480 / 0.505 | 7.0e-2 | 1.1e-2 | 3.6e-3 |
| 3.8 | 125.7 | 3.50e3 | 11.9 | 0.480 / 0.495 | 1.2e-1 | 1.0e-2 | 3.3e-3 |
| 3.6 | 168.2 | 4.20e3 | 22.7 | 0.462 / 0.476 | 3.7e-1 | 2.1e-2 | 2.8e-3 |
| 3.5 | 202.1 | 4.87e3 | 34.7 | 0.444 / 0.467 | 6.6e-1 | 5.2e-2 | 4.4e-3 |
| 3.46 | 219.7 | 5.26e3 | 42.0 | 0.445 / 0.460 | 1.01 | 6.9e-2 | 6.9e-3 |

(Source `r1/close_n80.csv` of the raw folder, made by `solver/rt/cone_closing.py`; one row per k₁, with Z₁ at the
listed k₁ in the norm of degrees ≤ n.) The decay rates of the orbit coefficients stay far above η* = 0.215 at every D:
**the orbit stays analytic on Hernanz's ellipse from D 4 to 3.46** (*numerical evidence*; rates of float64 coefficients
down to 1e-13). No new term appears for D ≠ 4 beyond §2. Z₁ at fixed k₁ worsens as D falls (k₁ = 40: 4.8e-2 → 1.01), so
the k₁ needed grows: at D 3.46 Z₁ = 0.25 at k₁ = 45 and 0.069 at 50.

## 4. Degree for the closing level (cone route)

Y_η(n) is the η*-weighted ℓ¹ norm of the residual of the degree-n orbit lifted to degree 130 and flowed one window.
`solver/rt/cone_extrap.py` fits ln Y_η against n for n ≥ 40 through the last two and the last three points and solves
for the n of a target. The two n in each cell are **two fit choices, not an error bar**: the rate still rises with n, so
the last-two fit is the faster. ε_close = 1/(4 S² K₂) with the measured S and K₂. `--selftest` plants Y = A e^(−r n) and
recovers its n; `--mutate=rate` (half the rate) exits 1.

| D | ε_close | n(ε_close) | n(1e-10) | n(1e-20) |
|---|---|---|---|---|
| 4 | 3.3e-9 | 86.7–87.4 | 99.1–100.2 | 180.6–183.9 |
| 3.8 | 1.7e-9 | 94.8–95.5 | 105.6–106.5 | 192.7–195.3 |
| 3.5 | 3.0e-10 | 119.5–121.9 | 124.5–127.1 | 228.9–235.8 |
| 3.46 | 2.2e-10 | 121.5–123.6 | 124.9–127.2 | 228.4–234.2 |

(`solver/rt/data/rt_nk_cone_extrap.csv`.) The float64 floor of the orbit residual is about 1e-13 (8e-14 to 4.3e-13), so
levels below about 1e-9 need a multiprecision flow; the n for 1e-10 and 1e-20 are extrapolations beyond the measured
degrees (n ≤ 60).

**Cost.** The multiple-shooting matrix has 2 (n + 1) G + 1 unknowns: 5671 at n = 80, 8821 at n = 125. Timed:
python-flint 0.9.0, 256 bits, one thread, a 162×162 block (n = 80): product 6–7 ms, inverse 0.20–0.27 s, 35 inverses
7–9 s (`cone_arb_cost.py`; it times two operations and checks nothing). In float64 the full S takes about 40 s and one
window's flow about 20 s. **Not timed or built:** the interval flow of the windows and of the variational equation
(Lohner-type; one tangent flow per column makes it of order 2 (n + 1) times one flow, an estimate of about 15 hours
single core at n = 80, not measured), a rigorous K₂ (Hernanz bounds it analytically, which is what makes his K₂ 3×10⁸
times ours), the orbit's tail beyond degree n in the ellipse norm, and the distance of the stored orbit to a true one.

## 5. The RT route: Fourier × Chebyshev

Unknowns z = [w₁ on ξ > 0, w₂, w₃, w₄ (antiperiodic), μ] in `solver/rt/rt_model.py`, exact quadratic residual and exact
Jacobian. Coefficients a_{k,n} of e^{ikt} T_n(ξ); weights W = exp(κ₁ |k| + κ₂ n), κ = (0.2, 0.2) unless stated; an
operator's norm is its largest weighted column sum. The principal part has diagonal i k + μ (n + 1), upper triangular in
n. The block B = {|k| ≤ K, n ≤ Nb} ∪ {μ} plus the Nyquist columns; X is the inverse of [[J_BB, J_Bc], [0, P_cc]].
Z is reported whole; "leak" is the largest column sum over columns in B, "block rows" and "tail rows" the parts of the
columns off B that fall in B and off B. The space is the grid's coefficient space: nothing beyond it is measured.

**Decay** (`solver/rt/data/rt_nk_decay.csv`, minimum over the four fields, 24x41):

| D | rate in k | rate in n |
|---|---|---|
| 4 | 1.109 | 0.447 |
| 3.9 | 1.046 | 0.438 |
| 3.8 | 1.004 | 0.427 |
| 3.7 | 0.963 | 0.415 |
| 3.6 | 0.925 | 0.398 |
| 3.5 | 0.781 | 0.384 |
| 3.4 | 0.733 | 0.359 |

w₁ decays faster in n than the others (0.78–0.94). The weights allowed are limited by Y, the truncation of the stored
solution (float64 noise beyond n ≈ 80). The κ scan at D 4, K 8, Nb 60 (24x81, `r4/nk_kappa_4.0000.csv`):

| κ₁, κ₂ | Z | Y | C |
|---|---|---|---|
| 0, 0 | 8.1e3 | 2.9e-5 | 4.1e3 |
| 0.05, 0.05 | 4.6e2 | 7.2e-5 | 2.0e2 |
| 0.1, 0.1 | 35 | 2.0e-4 | 1.9e2 |
| 0.2, 0.2 | 5.3 | 2.6e-3 | 3.3e2 |
| 0.2, 0.3 | 4.3 | 4.8e-2 | 8.5e2 |
| 0.2, 0.4 | 1.6e2 | 11.8 | 9.0e3 |
| 0.5, 0.2 | 6.2 | 4.9e-2 | 5.6e2 |
| 0.5, 0.3 | 7.4 | 0.75 | 1.9e3 |
| 0.5, 0.4 | 1.5e3 | 100 | 3.2e4 |

Larger weights lower Z until Y blows up; (0.2, 0.2) is the choice used.

**Z against the block** (`solver/rt/data/rt_nk_blocks.csv`, picture `solver/rt/data/rt_nk_z.svg` from
`solver/rt/plot_rt_nk_z.py`), 24x81, L = 6889, K = 6:

| D | Nb | Z | leak | block rows | tail rows | Y |
|---|---|---|---|---|---|---|
| 4 | 10 | 2670 | 894 | 2660 | 10.5 | 25 |
| 4 | 30 | 22.0 | 14.4 | 19.2 | 5.05 | 3.2e-2 |
| 4 | 50 | 6.44 | 5.67 | 3.97 | 4.17 | 1.7e-2 |
| 4 | 70 | 4.51 | 2.95 | 1.81 | 4.07 | 1.7e-2 |
| 3.5 | 10 | 131 | 131 | 117 | 13.4 | 7.0 |
| 3.5 | 30 | 19.3 | 15.8 | 14.5 | 6.18 | 0.28 |
| 3.5 | 50 | 6.76 | 6.76 | 3.35 | 4.90 | 0.12 |
| 3.5 | 70 | 5.35 | 3.55 | 2.50 | 4.75 | 0.115 |

Along K at Nb 60 (D 4): Z = 11.5, 5.85, 4.56, 5.30, 5.45 for K = 2, 4, 6, 8, 10, with tail rows 7.1, 5.2, 4.1, 3.3, 2.9
(D 3.5: Z 40.3, 6.89, 5.35, 5.67, 5.85). r₋ is undefined (Z ≥ 1) in every row. Other grids, D 4:

| Grid | L | K | Nb | Z | block rows | tail rows | Y |
|---|---|---|---|---|---|---|---|
| 48x41 | 7.1k | 6 | 40 | 3.60 | | 3.19 | |
| 48x41 | 7.1k | 12 / 16 / 20 | 40 | 1.284 each | 1.15 | 1.17 / 0.82 / 0.62 | 1e-4 / 5.8e-5 / 5.7e-5 |
| 48x81 | 12.8k | 16 | 60 | 5.46 | 3.52 | 2.94 | 2.3e-5 |
| 20x161 | 11.3k | 8 | 100 / 120 / 140 | 3.509 / 3.509 / 3.514 | 2.14 | 1.87 | 0.35–0.37 |

What this shows, and what it does not:

- **In n.** Off-block column sums at 24x81, K 8, Nb 40 (`solver/rt/data/rt_nk_profile.csv`) are 1.3–3 for n ≤ 40, jump
  to 9.4 at n = 42 and fall about as 1/n² to 3.3 at n = 70. A reading of the principal part: the remainder R = DF − P
  has weighted column sum 15–40 that does not decay, so Z < 1 in n would need n + 1 > ‖R‖/μ, i.e. Nb about 90–240 (μ =
  0.168). **This was not confirmed:** on 20x161 at K 8, Z is 3.509 for Nb 100 and 120 and 3.514 at 140, set by the k
  direction, not by Nb. An earlier reading from K 6, Nb 50–70 ("Z < 1 near Nb 120") is not supported.
- **In k.** At 48x41 the tail rows fall 3.19, 1.17, 0.82, 0.62 for K = 6, 12, 16, 20, about 12–14/K.
- **The 1.284 floor at 48x41** is the same for K 12, 16, 20. The profile (`rt_nk_profile.csv`, rows 48x41) shows
  off-block column sums of 1.1–1.3 at low k and in the n = 0 column and again at the top Fourier modes, about 1.2 at |k|
  near 23. The cause is not established. It may be an edge term of the grid; testing that needs a dealiased Jacobian,
  not done. The N = 41 grid also stops the Chebyshev direction at n = 40, so 1.284 is not a whole-space number at N =
  81.

**Cost, measured at L up to 1.3×10⁴.**

| Grid | L | K, Nb | Wall per block | Peak memory |
|---|---|---|---|---|
| 24x81 | 6.9k | 6, 60 | 107 s | not recorded |
| 48x41 | 7.1k | 12 / 16 / 20, 40 | 182 / 169 / 238 s | not recorded |
| 20x161 | 11.3k | 8, 100–140 | 19.5 min for the three blocks | 9.7 GB |
| 48x81 | 12.8k | 16, 60 | 751 s | 13.2 GB |

Time ∝ L³ (L 6.9k → 12.8k: 107 s → 751 s, +602%, for +540% in L³), memory ∝ L². With L ≈ 3.4 Nt N, a grid of
Nt 48 and N 129–251 (K ≈ 20, Nb ≈ 90–240) has L = 22k–42k, which by those two scalings is 39–142 GB and 1.1–8.3 CPU
hours per block. **Neither number is measured; it does not fit in 24 GB.** D 3.5 is 1.05–1.4 times D 4 in Z at equal
block, so the same size within 40%.

## 6. What stops each route, and what an arb certificate needs

- **Cone route.** In the measured quantities, nothing: degree 90–125 with a multiprecision flow. The obstacles are the
  rigorous ones: interval enclosures of S, K₂ and the lift residual at degree ≥ 90 (not built), majorants for the real-D
  operators (§2 gives operator norms, not a bound on K₂ below D 4), and the distance of the stored orbit to a true one.
- **RT route.** The remainder R does not decay in n or k (weighted column sum 15–40), so Z falls only like 1/n and 1/K
  while the grid's top edge adds a floor that a larger block did not remove. The size above is out of reach here.
- **An arb certificate** on either route needs: Y as an enclosure of the residual of the stored solution; Z of the whole
  space with an analytic bound for the columns beyond the grid; C as a supremum and not a sample; every assumed fact
  named (the analyticity region of the orbit; Braaksma's theorem where used); and a bound of the stored-to-true distance
  in the norm used.

## 7. A radius of 4e-11 in a norm with three x-derivatives (light-ring certificate)

`proof/RING_END_PROOF.md` (branch wip/i1335-ringpf) certifies in arb, at 256 bits, statements about a stored field in a
Krawczyk box of radius 2e-10 (the stored field's noise is 1e-11) and states that no rigorous enclosure of solution 1
exists near D 3.46. For a norm with three x-derivatives of Chebyshev data, T_n‴ grows like n⁶, and the weight e^{κ₂ n}
caps it: max over n of n⁶ e^(−κ₂ n) = (6/κ₂)⁶ e⁻⁶, which is 1.8×10⁶ at κ₂ = 0.2. A radius of 4e-11 in that norm is then
about 2×10⁻¹⁷ in the weighted norm used here. The cone orbit's coefficients decay at 0.44–0.51 per degree, well above
any such weight, so the decay leaves room. **This cannot be settled by numbers here:** no closing test passes, so there
is no radius to measure. *Conditional*: it holds only if the cone route's quantities are certified; *numerical evidence*
that the decay leaves room.

## 8. Reproduce

From `solver/rt`, with the venv of requirements.txt:

```
python3 rt_nk_test.py planted --mutate=normF            # FAIL, exit 1
python3 rt_nk_test.py nk STATE.npz --blocks 6:60 --csv data/rt_nk_blocks.csv
python3 plot_rt_nk_z.py --check                         # rt_nk_z.svg is current
python3 cone_realD_check.py --csv=data/rt_nk_cone_operators.csv
python3 cone_extrap.py --lift LIFT.csv --close CLOSE.csv --out data/rt_nk_cone_extrap.csv
```

The state files and logs are in the raw folder `I1335-exact4-dh610/` (clone the raw-data repository beside this one);
the Z, Y and C of each row are in `data/rt_nk_blocks.csv`.
