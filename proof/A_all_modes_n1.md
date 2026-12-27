# A_all_modes_n1: how large is "every large D" in the count of growing modes (#361)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. No independent review yet. The count at D = ∞ is
*certified* ([A_all_modes.md](A_all_modes.md)), but the pieces used here come from a test center, so nothing here is.
Code: `solver/inner_conv/mode_n1.py`. Numbers: [mode_n1.csv](../solver/inner_conv/data/mode_n1.csv). Status words as in
[AGENTS.md](../AGENTS.md). Notation of A_all.md, e = 1/n.

## 1. Verdict

*Since done:* the direct route below made the boxes of [A_all_modes_box.md](A_all_modes_box.md), which count the growing
modes for every real D ≥ 10026/13 = 771.23… and at D = ∞. This note's N₁ is not needed.

**Perturbation from D = ∞ does not give a useful N₁.** The program gives an explicit value and it is 2.6×10¹² on the
five pieces made so far (*conditional* on the count at D = ∞ and on the drift of the center; the pieces are *numerical
evidence*, see section 4). Three facts say why, and why no argument by norms can do much better:

- The worst piece, at λ = −0.1 + iω, has |X′A| = 1.1×10⁷, and the program's bound of the change of K is 6×10⁴ e (the
  actual change is 1.1×10³ e).
- The inverse of 1 − K₀ has 10⁷ to 10⁸ column sums on the contour. The exact product |F₀⁻¹(K_e − K₀)| is 2.4×10⁹ e
  (float64, section 5), so any bound that multiplies norms needs e below 0.4/(2.4×10⁹): N₁ ≥ 6×10⁹.
- The reason is the conditioning of the zeros 0 and 1, about 10⁶ in this norm, not the size of K_e − K₀. The zeros
  themselves are known exactly at every n, and the zero at 2 moves by 3.03 e. That is a statement about the
  eigenvalues. A proof would have to carry it through the pieces with exact left and right vectors, which the records
  do not hold.

**The direct route reaches n = 2000.** At n = 2000, 10⁴, 10⁵ and D = ∞ the float64 contour has the same winding (3 and
0), the same 65 arcs and a bordered inverse of 11.6 to 11.7. A polynomial of degree 4 in e serves the whole box [0,
1/2000] to the float64 floor, so one piece takes the whole box. Estimated cost: 5 to 6 times the D = ∞ run, 30 to 100
hours of one machine (section 6). The route by perturbation is not worth continuing.

**The first-order shift of the physical mode agrees with the fit.** λ′(0) = 3.0324521615 by ⟨ℓ, K₁h⟩/⟨ℓ, K_λh⟩, a₁ =
3.0324521676 (relative 2×10⁻⁹, section 7). The planted faults all break it.

## 2. The operator at e = 1/n

For e > 0 a perturbation e^{λτ}h of the solution (Y_e, ω_e) is a mode exactly when h = K_e(λ)h, with e₁ = e/(1 − e),
I f = ½∫₀^u f and u = ξ²:

```math
K_e h = A\,(G\,Id + c\,\delta Z),\quad \delta Z = B(W\,Id + c\,h),\quad d = H(Y_1h + Z_1\,\delta Z + R_1d),
```

```math
A = \frac{1+e(2j+1)}{2j+1+\lambda+i\mu\omega},\quad B:\ u^{j+1}\mapsto\frac{2(j+1)}{2j+2+\lambda+i\mu\omega}u^j,\quad
H = \frac{1}{1+e_1(2j+2)},
```

with Y₁ = (1 + e₁uE)Y, Z₁ = eu(1 + e₁uE)Z, R₁ = e₁u(P − 2E), W = cY, G = cZ. This is the operator of the docstring of
`mode_pilot.py`. `mode_n1.py form` derives it again. It perturbs the three evolution equations and the gauge equation
of A_all.md 1, in the divergence form of `form_check.py`, by ε e^{λτ}h with ∂_τ → ω∂_θ + λ on the perturbation. It
differentiates in ε at 0 with symbolic e and λ and compares each linearized equation with the differential form of the
docstring. The four residuals and the multipliers of A, B and H on u^j e^{iμθ} are 0 (*checked symbolically*). The
controls leave λ out of the second equation, double the weight of S, put 3 for 2 in the E equation, or double the gauge
equation: each exits 1.

Two points of the setting. At e > 0, A tends to e for large j, not to 0, so K_e − K₀ is not compact there: the high
powers and harmonics are bounded directly at e (section 3, items 3 and 4), as A_all.md 6 does. The gauge mode of this
formulation is λ = 1 at every n. The full solver's gauge rate is 1 + ⟨c₁⟩, which pins the cone and is 0.97 at D = 245
([MODE_COUNT.md](../notes/MODE_COUNT.md)). The two are different gauges, not a discrepancy.

## 3. The perturbation argument

Let Γ be the contour of A_all_modes.md 2 and, on each piece p, X′_p the matrix of the program with

```math
\theta_p = \max(\text{near}_p,\ \text{high}_p,\ \text{wide}_p) < 1,\qquad \text{XA}_p = \text{the largest column sum of } X'_pA_\lambda .
```

**Proposition P** (*conditional* on the count at D = ∞ and on the two drift bounds of item 1). Let 0 < e₁ ≤ 1/2000. If
for every piece the four inequalities below hold, then every column of 1 − X′_p(1 − K_e(λ)) on Γ is below 1 for all
0 ≤ e ≤ e₁. Lemma 1 of A_all_modes.md 2 then gives, for every e in [0, e₁], the winding of det(1 − PK_eP), so the same
count as at D = ∞, and Theorem M of A_all_spacetime_review.md gives exactly one growing physical mode for every real n ≥
max(1/e₁, 2000).

1. **The drift.** |Y_e − Y₀| ≤ y₁e and |ω_e − ω₀| ≤ w₁e on [0, e₁], with y₁ = 100 and w₁ = 24.2. The ω bound is
   from the certified polynomial of the box [0, 1/2000] (`nk_box1.json`, A_all.md 7), which gives 24.123, and so holds
   within the box's radius 6.1×10⁻¹³. For Y the polynomial of the box is not in the repository. The program fits
   Chebyshev polynomials through ten float64 states with the same center in the box and bounds
   Σ‖Y_k‖|T_k(s) − T_k(−1)|/e by 99.80 (`mode_n1.py drift`). So this bound is *numerical evidence*, not *certified*.
   The constant of Proposition L of the review is not evaluated: its X′ is that of the D = ∞ certificate, which is not
   stored. Replacing y₁ by the box's own polynomial makes this item *certified* without changing any other line.
2. **Near columns.** near_p + XA_p(ε_J S_n + ΔS) + A_out S_n + (A_m + e₁)ΔS < 1, where S_n bounds |S_e| and ΔS bounds
   |S_e − S₀| for S = G·Id + c·δZ, K = A·S, and ε_J = κ_A δω(1 + e₁(2J+1)) + e₁(2J+1) bounds |A_e − A₀|/|A₀| on the rows
   j ≤ J.
3. **High powers.** high_p·Op_e/Op₀ + e₁Op_e < 1.
4. **High harmonics.** wide_p·Op_e/Op₀ + e₁Op_e < 1. Here Op_e = c²/ρ + d₀(cW + ρG)/2 at the largest fields of the
   box of e. A_e is the size of A₀ plus at most e, which is the e₁Op_e term.
5. **To the right.** |K_e(λ)| < 0.99 for Re λ ≥ b_e with b_e from the formula of A_all_modes.md 2 with d₀ for ‖Y‖
   and e₁Op_e added. b = 73 for e ≤ 10⁻⁶, 77 at 10⁻⁴ and 94 at 5×10⁻⁴ (ρ = 41/1024). A contour that reaches b_e
   serves every e below.

*Proof of the bounds in 2.* The fields at e have norms bounded by `grow` of `nk_point.py`, which is the majorant of
nk_box. The changes are by telescoping, per unit ‖h‖ in the norm of the weights ρ^j:

- |I(H − 1)f| ≤ ρe₁|f|, since (H − 1)_{j−1}/(2j) ≤ e₁. This is why H, which is not near 1 for large j, costs only
  ρe₁. With it, |I(E_e − E₀)| ≤ ρe₁(‖P_e‖ + …) + (ρ/2)(‖P_e − P₀‖ + …), and ‖P_e − P₀‖ ≤ δY(2‖Y‖ + δY)/2 + e₁ρ‖Z_e‖²/2.
- δc = ‖c‖(exp|I(E_e − E₀)| − 1), δW = δc‖Y_e‖ + ‖c‖δY, δZ = (β/ρ)(δW + κ_Bδω k‖W‖), δG = δc‖Z_e‖ + ‖c‖δZ, with
  k = 1/(1 − δω/ω) and β = max(1, 2/(2 + σ)).
- |I(d_e − Y₀h)| ≤ ρe₁‖Y₁h + Z₁δZ + R₁d‖ + (ρ/2)(δY + e₁ρ‖E‖‖Y‖ + ‖Z₁‖‖δZ‖ + ‖R₁‖d₀).
- ΔS = δG·(ρ/2)d₀ + ‖G‖·|I(d_e − d₀)| + δc‖δZ_e‖ + ‖c‖‖δZ_e − δZ₀‖, with ‖δZ_e − δZ₀‖ ≤ κ_Bδω k(β/ρ)(‖W‖(ρ/2)d₀ + ‖c‖)
  + (β/ρ)(δW(ρ/2)d₀ + ‖W‖|I(d_e − d₀)| + δc).

X′_p acts on rows j ≤ J and |μ| ≤ M only, through its columns of X′A, so the part of ΔK in those rows costs XA_p times
the relative change of A and of S. The rows outside cost A_out and A_m + e₁ times the same, without X′. ∎

The check of the constants (`bound --states`): the bound of |K_e − K₀| in the norm of the block, 28.05 at n = 2000 and
5.24 at n = 10⁴, is 41 to 45 times the actual change on 31 points of the contour (0.629 and 0.126). A planted extra
term in K_e (A times 1 + 10⁵e, `--mutate=extra`) puts the actual change at 1797 and 359, above the bound: exit 1.

## 4. The constants and the pieces

Fields of the D = ∞ center, in the norm of weights (u/ρ)^j, ρ = 41/1024, center (60, 31) from `nk_point.py`:

| quantity | value |
|---|---|
| ‖Y‖, ‖c‖, ‖W‖, ‖Z‖, ‖G‖, ‖E‖ | 12.895, 1.5367, 13.232, 90.314, 94.327, 55.607 |
| Op₀ | 214.4 |
| ω | 3.822135905 |
| y₁, w₁ (drift per e) | 100 (99.80 measured), 24.2 (24.123 from the polynomial) |
| ‖S_e − S₀‖ | 4.0×10⁴ e |
| ‖K_e − K₀‖ bound, actual | 28.05 and 0.629 at n = 2000; 5.24 and 0.126 at n = 10⁴ |

The pieces (`mode_cert.py run`, test center of radius 10⁻¹³, which is not the certified center, so these records are
*numerical evidence*; J 60, M 31 is the size of the D = ∞ run, J 48, M 25 is what the 4 GB of the sprite allowed):

| piece | J, M | near | high | wide | ‖X′A‖ | e₁ | N₁ = 1/e₁ |
|---|---|---|---|---|---|---|---|
| −0.1 + iω to 0 + iω | 48, 25 | 0.709 | 0.660 | 0.819 | 1.11×10⁷ | 3.85×10⁻¹³ | 2.6×10¹² |
| −0.1 to −0.1 + 0.1i | 60, 31 | 0.526 | 0.540 | 0.714 | 3.27×10⁶ | 1.92×10⁻¹² | 5.2×10¹¹ |
| −0.1 + 0.1i to −0.1 + 0.26i | 60, 31 | 0.526 | 0.549 | 0.716 | 1.87×10⁶ | 3.28×10⁻¹² | 3.0×10¹¹ |
| −0.1 + 0.26i to −0.1 + 0.3i | 60, 31 | 0.525 | 0.532 | 0.712 | 9.80×10⁵ | 6.52×10⁻¹² | 1.5×10¹¹ |
| 4 to 4 + 0.1i | 48, 25 | 0.630 | 0.602 | 0.745 | 50.8 | 1.19×10⁻⁷ | 8.4×10⁶ |

N₁ for the contour is the largest N₁ over all its pieces. The pieces here are five of about 100, chosen at the places
where the inverse of F₀ is largest and at one easy place. At Re λ = 4 the program gives 8×10⁶ although |X′A| is 51:
the changes of the fields alone cost 4×10⁴ e per unit of near. The full contour would only raise the maximum, so
**N₁ ≥ 2.6×10¹² by this argument**, and the true value of the argument is the maximum over the pieces near the corner
λ = −0.1 + iω and the top edge for Re λ between 0 and 2, which have not been made.

Right of the contour (item 5, `bound`): b = 73, 77 and 94 at e₁ ≤ 10⁻⁶, 10⁻⁴ and 5×10⁻⁴, against 73 at e = 0.

**Controls.** With e₁ = 3.8×10⁻¹³ the program accepts (exit 0), with 3.9×10⁻¹² it refuses (exit 1), and
`--control=1` requires e₁,max accepted and 10 e₁,max refused. A planted fault in K_e is the `verify` control above.

## 5. Why norms cannot do much better

The float64 pilot on the block 30, 17 (ρ = 0.045) at n = 2000, 10⁴ and 10⁵, at 31 points of the contour. All columns
are column sums, multiplied by n so that the number is per unit e:

| n | n‖ΔK‖ | n‖F₀⁻¹ΔK‖ | n‖TΔK‖ | n‖s⁻¹D‖ |
|---|---|---|---|---|
| 2000 | 1143 | 2.36×10⁹ | 240 | 5.0×10⁸ |
| 10⁴ | 1148 | 2.36×10⁹ | 240 | 5.0×10⁸ |
| 10⁵ | 1149 | 2.36×10⁹ | 240 | 5.1×10⁸ |

with T the inverse of F₀ without its 6 smallest singular directions and s⁻¹D the border's block times U*ΔKV. The
largest values are at λ = −0.1 + iω (and the border at −0.1 + iω too). Everything is linear in e to 1%. Three readings:

- The exact |F₀⁻¹ΔK| is 2.4×10⁹ e, so the Neumann series for F_e = F₀(1 − F₀⁻¹ΔK) needs e < 0.4/(2.4×10⁹), and N₁ ≥
  6×10⁹ for any proof that bounds F₀⁻¹ΔK by a norm. The program's 2.6×10¹² is 400 times that: the field changes cost
  most (4×10⁴ e against the actual 10³ e).
- With the border the large part is s⁻¹D, 5×10⁸ e, so 1×10⁹ at best. The moderate part TΔK is 240 e and costs nothing:
  a proof by a bordered matrix needs e < 1/500 for it.
- The border's number is large because the entries of U*ΔKV, 10 e, are of the size of ‖ΔK‖ while the smallest singular
  value is 10⁻⁷ to 10⁻⁸. The zeros 0 and 1 do not move, and the zero at 2 moves by 3.03 e, so the true entries are much
  smaller, ℓΔKh/(ℓK′h) = 0, 0 and 3.03 e. A first test of the exact right vectors, h = Y_θ and (2T + 1 + ω∂_θ)Y
  transported to e by a similarity R_e with R_eh₀ = h_e (`mode_n1.py transport`), gives a gain of 1.0 at all five points
  tried: n‖F₀⁻¹ΔF‖ is 3.88×10⁸ at λ = −0.1 and 2.36×10⁹ at the corner, with and without it. The left vectors are the
  missing half, and they are not known in closed form. So a bound of the size of 10³ e needs the left singular vectors
  at every e.

The determinant of the block is not a usable Rouché ratio: det F_e/det F₀ is a product over the 558 diagonal entries,
which all move with e, while the winding stays 3 and 0 at n = 200 (`pilot --only=winding`, section 6).

## 6. The direct route

The same operator at e > 0 along the contour, with states of `conv.py` (17 harmonics, 46 powers), box 30, 17, ρ = 0.045,
Re λ from −0.1 to 16 (|K| < 1 by norms alone from Re λ = 112 at this ρ):

| n | winding same, other | largest \|F⁻¹\| | arcs (k = 6) | bordered inverse |
|---|---|---|---|---|
| ∞ | 3, 0 | 8.2×10⁷ | 65 | 11.56 |
| 10⁵ | 3, 0 | 8.2×10⁷ | 65 | 11.56 |
| 10⁴ | 3, 0 | 8.4×10⁷ | 65 | 11.58 |
| 2000 | 3, 0 | 9.4×10⁷ | 65 | 11.66 |
| 500 | 3, 0 | 1.4×10⁸ | 66 | 11.96 |
| 200 | 3, 0 | 3.7×10⁸ | 64 | 12.53 |

An arc is a stretch on which one inverse serves, by the pilot's rule |G⁻¹ΔG| = 1/2. So the arcs and the bordered inverse
at n = 2000 equal those at D = ∞ to 1%, and the number of arcs does not grow with 1/n down to n = 200 (the inverse does:
3.7×10⁸ there).

**How wide a box in e one piece takes.** F_e(λ) on the block at the 10 Chebyshev nodes of [0, 1/2000], and the
polynomial of degree d through them, tested at six other e of the box at 8 points of the contour. The error of the
border's block, |s⁻¹U*δF V|, which must be below ½:

| degree d | 1 | 2 | 3 | 4 | 5 to 9 |
|---|---|---|---|---|---|
| \|δF\| | 1.0×10⁻³ | 4.1×10⁻⁶ | 1.2×10⁻⁸ | 5.0×10⁻¹¹ | 7×10⁻¹² |
| border | 16 | 2.4×10⁻² | 2.7×10⁻⁵ | 2.0×10⁻⁷ | 2.0×10⁻⁷ |

From degree 4 on the float64 floor of the states, 2×10⁻⁷ in the border, is reached. So the whole box [0, 1/2000] is one
box in e for every piece, with 5 orders in e. Exact fields are not float64: a certificate needs more nodes or orders
for the remainder, as nk_box.py takes 12.

**Cost.** I did not run a piece at e > 0. The D = ∞ pieces took 360 s (J 60, M 31, three processes on the sprite) and
150 to 175 s (J 48, M 25), with 4.5 GB and 2.5 GB. The contour has between 65 (the arcs) and 150 pieces (my estimate),
so the D = ∞ run is 6 to 15 hours, as the review's forecast. With 5 orders in e per piece the direct run is about 5 to 6
times that, 30 to 100 hours of one machine of 8 threads, for all n ≥ 2000 at once. It needs the center polynomials of
the box (`poly.json` of nk_box, which are not in the repository). The route by perturbation costs the same pieces once
and does not reach n = 2000 (section 1). **So the direct route is the one that reaches n = 2000.**

## 7. Where the physical mode goes

With F = 1 − K_e(λ), F h = 0 and ℓF = 0 at λ = 2, e = 0 (right and left singular vectors of the block 36, 17 for the
smallest singular value, 4×10⁻¹⁷):

```math
\frac{d\lambda}{de} = -\frac{\langle \ell, K_1 h\rangle}{\langle \ell, K_\lambda h\rangle},\qquad K_1 = \frac{d}{de}K_e(\lambda)\Big|_{\text{along the zeros }(Y_e,\omega_e)} .
```

K₁ is (8D(e) − 6D(2e) + D(4e))/3 with D(e) = (K_e − K₀)/e from the states at n = 10⁵, 5×10⁴ and 2.5×10⁴, which removes
the terms in e and e². K_λ is the Cauchy sum of K₀ on a circle of radius 0.05 with 16 points. The result is
3.0324521615, and a₁ of `hp/data/gamma_form_s_fit.csv` is 3.0324521676 (the difference is 6×10⁻⁹, relative 2×10⁻⁹; the
eight fits of the CSV agree to all 13 digits of a₁). The zeros of the states, found independently by the secant search
of `mode_pilot.py`, give (λ − 2)n = 3.032108401, 3.031764753 and 3.031077755 at n = 10⁵, 5×10⁴ and 2.5×10⁴, against
3.032108407, 3.031764750 and 3.031077756 from the fit through a₃ (within 6×10⁻⁹ n). Controls: `--mutate=factor` (1 + 2ej
for 1 + e(2j+1)) gives 8.14, `dropd` (E left out of d) 2.64 and `omega` (ω of the center series at e = 0 in the
denominators) 23.1: each exits 1.

## 8. Commands and exits

From `solver/inner_conv/`, Python 3.14 with sympy, numpy, scipy, mpmath and python-flint. The states:
`conv.py zero first 46 0.05 3,7,13,17 --out=inf17.npz`; `conv.py go inf17.npz 17:46:0.05:D,… --out=st` for D = 502 to
100002 and the 16 D of the nodes and tests. The center (uncertified):
`nk_point.py inf17.npz inf 30 15 --Jc=60 --Mc=31 --centre=1 --save=inf_c60.json --rho=41/1024`.

| command | exit |
|---|---|
| `mode_n1.py form` | 0 |
| `mode_n1.py form --mutate=`lam, weight, slope, metric | 1 each |
| `mode_n1.py first STATES --csv=…` | 0 |
| `mode_n1.py first STATES --mutate=`factor, dropd, omega | 1 each |
| `mode_n1.py drift STATES` | 0 |
| `mode_n1.py pilot STATES --ns=inf,2000,10000,100000 --csv=…`; `--ns=200,500 --only=winding` | 0 each |
| `mode_n1.py boxdeg STATES` | 0 |
| `mode_n1.py transport STATES` | 0 |
| `mode_n1.py bound inf_c60.json RECORDS… --radius=1e-13 --Jc=60 --Mc=31 --rho=41/1024 --states=STATES --csv=…` | 0 |
| the same with `--mutate=extra` | 1 |
| the same with `--e1=3.8e-13`; with `--e1=3.9e-12` | 0; 1 |
| the same with `--control=1` | 0 |

`data/mode_n1.csv` is the concatenation of the `--csv` outputs of `first`, `drift`, `pilot`, `boxdeg` and `bound`. The
records:
`mode_cert.py run inf_c60.json 60 31 --radius=1e-13 --Jc=60 --Mc=31 --from=-0.1,0 --to=-0.1,0.3 --out=full.jsonl`,
`… 48 25 … --from=4,0 --to=4,0.5 --out=re4.jsonl` and
`… 48 25 … --from=-0.1,3.822135904958050 --to=0.4,3.822135904958050 --out=corner.jsonl`.

## 9. What is not done

- The pieces of the whole contour: five pieces are made, near the largest inverse and at one easy place. The value of N₁
  of section 1 is a lower bound of the program's value for the contour.
- The records use a test center, not the certified one. The program takes the center's radius from `--radius`.
- A piece in a box J 30, M 15 cannot be made: at λ = −0.1 the bounds high and wide are above 1 (1.09 and 1.18) and the
  border's bound is 6×10⁴ because the box leaves out too much. The smallest box that closes the first piece is J 48, M
  25 (near 0.63, high 0.60, wide 0.74 at Re λ = 4); J 60, M 31 at λ = −0.1.
- A certified drift of Y. The polynomial of the box is not in the repository.
- A proof at the level of the eigenvalues (section 5), and a piece run at e > 0.
