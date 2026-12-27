# A second look at the finite-D inner problem with every harmonic: the method, the center and what does not close (#361)

This note is one agent's independent attempt at a computer-assisted existence and uniqueness statement for the inner
problem at D = 1000 with every power of $`u`$ and every harmonic, written without the first attempt's code or notes.
**It does not close.** (The second program of [A_all_box_second.md](A_all_box_second.md) closes for every real D ≥ 200,
D = 1000 included, as [A_finite_D.md](A_finite_D.md) 1 records; this note is the attempt before it.) Nothing here is a
certificate: the equations are checked symbolically, the center is computed in float64, and the Newton–Kantorovich
quantities are measured in float64 (*numerical evidence*). Section 5 says by how much each part fails. The scripts are
in `solver/inner_conv/` and their logs are in the raw-data repository, folder `I361-sprite/` (first raw-data repository;
the commands and their exit codes are in section 7).

Contents

- [1. The equations are the field equations](#1-the-equations-are-the-field-equations)
- [2. The method](#2-the-method)
- [3. The lemmas a closing certificate needs](#3-the-lemmas-a-closing-certificate-needs)
- [4. What was computed](#4-what-was-computed)
- [5. What does not close, and by how much](#5-what-does-not-close-and-by-how-much)
- [6. Controls](#6-controls)
- [7. Commands](#7-commands)
- [8. Notes on the hints](#8-notes-on-the-hints)

## 1. The equations are the field equations

With $`n = D-2`$, $`e = 1/n`$, $`e_1 = e/(1-e) = 1/(n-1)`$, $`T = u\,d/du`$, $`u = \xi^2 = x^2/n`$, put

```math
p - m = \xi\,Y,\qquad p + m = \xi^2 Z/\sqrt n,\qquad a^2 - 1 = e_1\,u\,E,\qquad c = c(u,\theta) .
```

Here p, m, a, c are the fields of `solver/dss.py` and `hp/src/model.rs`, with
$`\partial_\tau = \omega\,\partial_\theta`$. `solver/inner_conv/nk_finite_second_eqs.py` checks with sympy, for
arbitrary functions $`Y, Z, E, c`$ of $`(u,\theta)`$, that the four field equations are identically

```math
x c_x - (n-1)c(a^2-1) = 2Tc - uEc, \qquad a\cdot\big(2x a_x - a[\,\cdot\,]\big) = u\,\big[(1 + e_1(2T+2))E - P - e_1 uE(P-E)\big],
```

```math
M_3 - M_4 = \xi\,\big[(2T+1+\omega\partial_\theta)Y - (1 + e(2T+1))(cZ)\big], \qquad
M_3 + M_4 = \sqrt e\,\big[u(2T+2+\omega\partial_\theta)Z - 2T(cY)\big],
```

with $`P = (Y^2 + e\,uZ^2)/2`$, so the task's system is exactly the field equations. The identity $`(n-1)e_1 = 1`$ turns
the $`c`$ equation into $`c = \exp(\tfrac12\int_0^u E\,du)`$. The normalization $`c(0,\theta) = 1`$ is the gauge in
which the time coordinate is the proper time of the center. A change of time coordinate that is a function of $`\tau`$
with period Δ keeps Δ, so Δ is the same as in the gauge $`c(\tau,1) = 1`$ of the solver. The check exits 0, and the two
mutations (`--mutate=e1`: $`e_1 \to e`$ in $`a^2`$; `--mutate=c`: the coupling $`n c(p+m)/2x`$ doubled) exit 1.

## 2. The method

**Unknowns.** To make the map polynomial of degree 2, keep $`P`$, $`E`$ and $`g = c - 1`$ as unknowns beside $`Y, Z`$
and $`\omega`$. Coefficients: $`Y, Z`$ have odd $`\mu`$, $`P, E, g`$ even $`\mu`$, all with $`j \ge 0`$
($`g_{0,\mu}=0`$). The equations, at each $`(j,\mu)`$:

```math
\begin{aligned}
R_1 &= (2j+1+i\mu\omega)Y_{j\mu} - (1+e(2j+1))\,(Z + gZ)_{j\mu},\\
R_2 &= (2j+2+i\mu\omega)Z_{j\mu} - 2(j+1)\,(Y + gY)_{j+1,\mu},\\
R_3 &= P_{j\mu} - \tfrac12 (YY)_{j\mu} - \tfrac12 e\,(ZZ)_{j-1,\mu},\\
R_4 &= (1+e_1(2j+2))E_{j\mu} - P_{j\mu} - e_1\,(E(P-E))_{j-1,\mu},\\
R_5 &= 2j\,g_{j\mu} - (E + Eg)_{j-1,\mu}, \qquad R_6 = Y_{0,1} + Y_{0,-1}.
\end{aligned}
```

The products are Cauchy products in $`(j,\mu)`$. The map is square (one equation per unknown) and quadratic, so its
third derivative is zero and $`D^2F`$ is a constant bilinear form. A solution with $`Y = 0`$ exists for every ω, so
"exactly one solution" means exactly one in a ball around a center with $`|Y_{0,1}| \approx 2.72`$.

**Norm.** For a radius ρ, $`|f| = \sum |f_{j\mu}|\rho^j`$, and on the unknown space
$`\|X\| = \sum_f w_f |X_f| + w_\omega|\omega|`$ with a weight $`w_f > 0`$ per field. Work with the scaled coefficients
$`\hat f_{j\mu} = f_{j\mu}\rho^j`$ (the code does), so the norm is a weighted sum of moduli and an operator's norm is
the largest weighted column sum. The unknowns are complex, the conjugation symmetry is not imposed, so a solution found
in a ball is unique among complex ones. Reality then follows: the conjugate of a solution (with
$`Y_{j,-\mu} = \bar Y_{j\mu}`$) is a solution in the same ball, because the center is conjugation symmetric, so it
equals it.

**Radii polynomial.** With a center $`X_0`$ and a map $`A`$ that is injective, set $`Y_0 \ge \|AF(X_0)\|`$,
$`Z_1 \ge \|I - A\,DF(X_0)\|`$, $`Z_2 \ge \|A\,D^2F(h,k)\|/(\|h\|\|k\|)`$. Then $`T(X) = X - AF(X)`$ satisfies
$`\|T(X_0+h) - X_0\| \le Y_0 + Z_1 r + \tfrac12 Z_2 r^2`$ and $`\|DT(X_0+h)\| \le Z_1 + Z_2 r`$ on $`\|h\| \le r`$,
because $`F(X_0+h) = F(X_0) + DF(X_0)h + \tfrac12 D^2F(h,h)`$ exactly. If $`Y_0 + (Z_1-1)r + \tfrac12 Z_2 r^2 \le 0`$
and $`Z_1 + Z_2 r' < 1`$ with $`r \le r'`$, there is exactly one zero of $`F`$ in $`B(X_0, r')`$, and it lies in
$`B(X_0, r)`$.

## 3. The lemmas a closing certificate needs

**Lemma 1 (algebra).** $`|fg| \le |f||g|`$, $`|uf| = \rho|f|`$, and a shift in $`j`$ by $`+1`$ multiplies the norm by ρ.
*Proof.* $`|fg| = \sum_{j,\mu}\rho^j|\sum f_{ab}g_{cd}| \le \sum |f_{ab}|\rho^a\,|g_{cd}|\rho^c`$ over the pairs with
$`a+c = j`$. $`\square`$

**Lemma 2 (the second derivative).** $`D^2F(h,k)`$ has the nine bilinear terms
$`-(1+e(2j+1))(h_gk_Z + k_gh_Z)`$ in $`R_1`$, $`-2(j+1)(h_gk_Y + k_gh_Y)_{j+1}`$ in $`R_2`$,
$`-(h_Yk_Y)`$ and $`-e\,u(h_Zk_Z)`$ in $`R_3`$, $`-e_1u\,(h_E(k_P - 2k_E) + k_E(h_P-2h_E))`$-type terms in $`R_4`$,
$`-u(h_Ek_g + k_Eh_g)`$ in $`R_5`$ and $`i\mu(h_\omega k_Y + k_\omega h_Y)`$, $`i\mu(h_\omega k_Z + k_\omega h_Z)`$ in
$`R_1, R_2`$. By Lemma 1 each is bounded by the product of the two field norms, times the row multiplier: for the rows
of $`R_1`$ the multiplier $`(1+e(2j+1))|A e_r|`$, which is bounded because $`|Ae_r| \lesssim 1/(2j+1)`$ in the tail, and
$`|\mu|\,|Ae_r|\le 1/\omega`$. *Bilinear form, not the norm of a quadratic:* the bound is for two different directions
$`h \ne k`$. *Proof:* expand $`F(X+h+k) - F(X+h) - F(X+k) + F(X)`$. $`\square`$

**Lemma 3 (the leading operator and its exact inverse).** Let $`L`$ be the part of $`DF`$ that does not contain the
center (set $`Y_0 = \dots = 0`$): it is diagonal on $`P, E, g`$ with entries $`1`$, $`1+e_1(2j+2)`$, $`2j`$, lower
triangular in $`j`$ through $`-P`$ in $`R_4`$ and $`-u(E)`$ in $`R_5`$, and upper bidiagonal on each chain
$`Y_0, Z_0, Y_1, Z_1,\dots`$ at fixed μ: $`R_1`$ couples $`Y_j`$ to $`Z_j`$ with $`-(1+e(2j+1))`$ and $`R_2`$ couples
$`Z_j`$ to $`Y_{j+1}`$ with $`-2(j+1)`$. On rows $`j \ge J`$ its inverse is the back substitution
$`Z_j = (r^{(2)}_j + 2(j+1)Y_{j+1})/D_{2,j}`$, $`Y_j = (r^{(1)}_j + (1+e(2j+1))Z_j)/D_{1,j}`$, with
$`D_{1,j} = 2j+1+i\mu\omega`$, $`D_{2,j} = 2j+2+i\mu\omega`$. It is finite on finite vectors, and the factor per step of
the chain is $`\kappa_j = (1+e(2j+1))\,2(j+1)/(|D_{1,j}||D_{2,j}|) \le (1+e(2j+1))/(2j+1)`$, which tends to $`e`$ (it
does not tend to 0: the multiplier of $`Y`$ tends to $`e`$, as the task says). In the weights $`w_Z = \rho q\,w_Y`$ the
two couplings of the chain are $`q\cdot 2(j+1)/|D_{2,j}|`$ and $`\kappa_j/(\rho q)\cdot|D_{2,j}|/(2(j+1))`$, whose
product is $`\kappa_j/\rho`$. At $`\rho = 0.05`$, $`j \ge 56`$ it is at most $`0.2`$. *Proof:* substitute. $`\square`$

**Lemma 4 (paths that leave the block and return).** Let the block be $`j < J`$, $`|\mu| \le M`$, and let the center be
supported on $`j < J_0`$, $`|\mu|\le M_0`$. The convolutions with the center move a column $`(f',j',\mu')`$ to rows
$`j \ge j'`$ (every product shifts $`j`$ up) except for the three terms with $`Y_{0}`$ or $`g`$ at order 0 in $`R_2`$:
the column $`Y_{j'}`$ reaches row $`Z_{j'-1}`$ (term $`-2j'`$ of $`L`$) and the column $`g_{j'}`$ reaches rows
$`Z_{j'-1}`$ through $`Y_{0,\mu}`$ (coefficient $`-2j' Y_{0,\mu}/\rho`$ in scaled variables). So a column with
$`j' \ge J+1`$ has no image in the block, a column with $`j' = J`$ reaches only the row $`Z_{J-1}`$ ($`2M+1`$ harmonics
at the most for $`|\mu'|\le M+M_0`$), and a column $`j' < J`$ with $`M < |\mu'| \le M + M_0`$ has an image in the block.
These columns, $`j' \le J`$, $`|\mu'| \le M+M_0`$, form a finite list; every other column has its image outside the
block and is treated by the tail inverse alone. *Proof:* read off the nine blocks of $`DF`$. $`\square`$

**Lemma 5 (defect).** $`F(X_0)`$ is a finite array (support $`j \le 2J_0`$, $`|\mu| \le 2M_0`$), computed in ball
arithmetic; $`AF(X_0)`$ is a matrix–vector product on the block and the back substitution of Lemma 3 beyond it.

**Lemma 6 (what the tail inverse cannot be).** The diagonal of $`DF`$ is not a tail inverse. The column of $`g_{j'}`$
has in the row $`Z_{j'-1+k}`$ the entry $`-2(j'+k)\,Y_{0,k,m}/\rho`$ against the diagonal $`2(j'+k)+i\mu\omega`$: the
ratio tends to $`|Y_{0,k,m}|/\rho`$ as $`j' \to \infty`$ and its sum over $`k, m`$ is $`|Y_0|/\rho`$, not small. Section
4 measures it (359 at ρ = 0.05, columns j = 18 to 22, row-diagonal normalised). The same holds for the column of
$`Y_{j'}`$ in the rows of $`P`$ ($`|Y_0|`$) and $`Z`$ ($`|Y_0|/\rho`$ through $`g`$). The coupling does not decay in
$`j`$ because the center's coefficients enter through a convolution that is invariant under $`j \to j+1`$: for large
$`j`$ the linearization is a Toeplitz operator in $`j`$ whose symbol is the center as a function of $`u`$. *Proof:* read
off the column. $`\square`$

Lemma 6 is why the "block plus diagonal tail" design fails. A closing certificate needs a tail operator that is the
exact inverse of $`DF`$ on the rows beyond the block, and this is explicit only if the block contains the whole support
of the center, $`J \ge J_0`$, so that beyond it $`DF = L`$ and Lemma 3 applies. With a ρ below the radius of
convergence this forces $`J_0`$ large: the truncation of the center at $`J_0`$ leaves a defect of relative size
$`(\rho/\rho_c)^{J_0}`$ times the multiplier $`2(J_0+1)/\rho`$ times $`\|A\|`$, with $`\rho_c \approx 0.07`$.

## 4. What was computed

All numbers are float64 unless said, from the logs of section 7.

**The center.** For ω = 2π/Δ(1000) (`hp/data/delta_all.csv`, row D = 1000, 26 digits) the series from $`Y_0`$ upward is
the formal recursion; it grows like $`35^j`$ unless $`Y_0`$ is right to a precision that grows with $`j`$. A ladder at
256 bits (python-flint, `nk_finite_second_hp.py`, `start`) solves $`Y_{J,\mu} = 0`$ for the harmonics 3 to M at
$`a_1 = |Y_{0,1}| = 2.72`$ for $`J = 6, 8, \dots, 18`$; the series it gives, cut at j = 14, is a start whose residual in
the full system at ρ = 0.06, J = 24, M = 15 is 33 and which Newton (analytic Jacobian, line search) takes to residual
$`8\times10^{-14}`$ in 4 steps. Then a ladder in $`(M, J)`$ (ω free, one Newton solve each, 2 to 11 seconds):

| M | J | residual | Δ − Δ(csv) | $`\lvert Y_{0,1}\rvert`$ |
|---|---|---|---|---|
| 15 | 36 | 5.1e-13 | −2.05e-11 | 2.721696771608 |
| 15 | 56 | 2.2e-13 | −2.06e-11 | 2.721696771608 |
| 21 | 40 | 7.2e-13 | +1.4e-14 | 2.721696771567 |
| 25 | 40 | 1.7e-13 | +6.7e-14 | 2.721696771567 |

The error of Δ is a spread over the truncation (M = 15 to 21 changes it by $`2\times10^{-11}`$, J = 40 to 56 at M = 15
by $`10^{-14}`$); it is not an enclosure. The scaled coefficients at ρ = 0.03 fall by 0.43 per order, so the radius of
convergence in $`u`$ is about $`0.03/0.43 = 0.07`$, as the task's hint says. $`|Y_{0,1}| = 2.7217`$ is the task's
$`A \approx 2.72`$.

**The Newton–Kantorovich quantities, measured.** For a block $`(J, M)`$ in a larger layout $`(J_b, M_b)`$ (the center
embedded, zero beyond $`J = 40`$), with $`A_b = (DF_{bb})^{-1}`$ computed by `numpy.linalg.inv` and the exact inverse of
the truncated tail $`DF_{tt}`$ standing for $`A_t`$ (no rigorous version of it exists here), the script measures in the
weights $`w_f`$ that minimize $`\max(\text{return},\text{leakage})`$ the two parts of $`Z_1`$ that the block's own
residual $`I - A_bJ_b`$ (about $`10^{-7}`$) does not contain: the return $`\|A_bDF_{bt}\|`$ (a tail column's image
inside the block, pulled back) and the leakage $`\|A_tDF_{tb}\|`$ (a block column's image beyond it).

| ρ | block J | block M | return | leakage | $`\|A_b\|`$ (weighted) |
|---|---|---|---|---|---|
| 0.05 | 32 | 15 | 4.95 | 4.81 | 2.2e7 |
| 0.05 | 40 | 15 | 1.223 | 1.223 | 2.1e7 |
| 0.05 | 48 | 15 | 1.147 | 1.147 | 1.1e7 |
| 0.05 | 56 | 15 | 1.062 | 1.089 | 7.0e6 |
| 0.05 | 40 | 21 | 1.152 | 1.152 | 2.1e7 |
| 0.05 | 56 | 21 | 1.030 | 1.030 | 8.8e5 |
| 0.05 | 64 | 25 | 0.862 | 0.862 | 1.6e7 |
| 0.04 | 40 | 15 | 2.94 | 2.94 | 1.5e9 |
| 0.06 | 40 | 15 | 3.20 | 3.20 | 1.1e8 |

These are the rows of `est_table.log` and `est_64_25.log`. The layout beyond the block is $`J_b = J + 12`$ ($`J + 8`$ in
the last row), $`M_b = 29`$, and the plain $`\|A_b\|`$ is $`7.6\times10^{5}`$ (ρ = 0.05), $`7.0\times10^{6}`$ (0.04),
$`7.2\times10^{5}`$ (0.06).

Without weights the same numbers are 100 to 800 (return 169, leakage 214 at ρ = 0.05, J = 56, M = 21). The field-level
coupling matrix of the tail columns (Lemma 6; rows $`Y,Z,P,E,g`$ over their diagonals, columns j = 18 to 22, ρ = 0.05)
has the entries $`Y \to Z`$ 37.3, $`Y \to P`$ 18.3, $`g \to Y`$ 3.7, $`g \to Z`$ 358.7, $`P \to E`$ 0.97 and the rest
below 0.2; its spectral radius is 1.47, which no choice of weights lowers, so a diagonal tail inverse cannot contract.

## 5. What does not close, and by how much

1. **The tail inverse.** The field-level coupling matrix of the tail has spectral radius 1.47 (ρ = 0.05), so the
   diagonal of $`DF`$ is not a tail inverse in any weights. The exact inverse of the truncated tail, which is not a
   proof object, gives the table above.
2. **With the exact tail inverse of the truncated tail and the best weights, $`Z_1`$ falls below 1 only at the hinted
   block.** It is 1.22, 1.15, 1.06 at J = 40, 48, 56 for M = 15, 1.15 and 1.03 at J = 40 and 56 for M = 21, and 0.862 at
   J = 64, M = 25 (ρ = 0.05; ρ = 0.04 gives 2.9 and ρ = 0.06 gives 3.2 at J = 40, M = 15). The spectral radius of the
   tail coupling matrix falls from 1.47 (block J = 40) to 1.19 (J = 64). The 0.862 is an estimate, not a bound: the tail
   inverse is that of the layout cut at $`J_b = 72`$, so the images of block columns that would land beyond row 72 are
   dropped (their share is about $`0.71^{9}`$ of the center's coefficients), and the tail columns within 8 rows of the
   cut are left out.
3. **The center's own defect is far too large.** For the center with $`J_0 = 40`$, $`M_0 = 25`$ and the block J = 64, M
   = 25 the weighted defect $`\|AF(X_0)\|`$ is $`3.4\times10^{-3}`$ on the block and $`8.7\times10^{-2}`$ in total
   (`est_64_25.log`); the rows beyond the center's support carry its truncation, which at ρ = 0.05 falls by 0.71 per
   order. A center with $`J_0 = 56`$, $`M_0 = 15`$ has the block part $`7.6\times10^{-7}`$ and the total 21 (the missing
   harmonics 17 to 29: `est_64_15_J56.log`). The weighted $`\|A_b\|`$ is $`1.6\times10^{7}`$, and $`Z_2`$ is of the
   order of $`\|A_b\|`$ times the coefficients of the bilinear terms (not computed); the radii polynomial needs
   $`Y_0 \le (1-Z_1)^2/(2Z_2)`$, which with $`1 - Z_1 = 0.14`$ and $`Z_2 \sim 10^{9}`$ (a guess, not a measurement)
   means $`Y_0 \lesssim 10^{-11}`$. That needs the truncation $`0.087 \times 0.71^{J_0 - 40} \lesssim 10^{-11}`$, that
   is $`J_0 \approx 105`$ to 110, and a block that contains it (Lemma 6): about 14000 unknowns at M = 25, which does not
   fit the 9 GB of this machine in a dense complex inverse.
4. **No ball-arithmetic code exists**: no $`Y_0`$, no rigorous $`A_b`$ (a float inverse with a bound for the rounding of
   $`A_bJ_b`$ is straightforward and was not written), no $`Z_2`$ (Lemma 2 gives its form), no tail lemmas with numbers.
   The controls of the task that need them (the zero tail bound with a planted column, the probe of the derivative on
   random columns) were not made.

The verdict is therefore: **not closed.** The estimates say that a closing certificate is plausible at ρ near 0.05 with
a block of about 70 powers and 30 harmonics that contains the center's whole support, an exact tail inverse for the
center-free part (Lemma 3), weights that differ by four orders of magnitude between fields, and a weighted $`\|A_b\|`$
of $`10^{6}`$ to $`10^{7}`$, whence $`Y_0 \approx 10^{7}\|F(X_0)\|`$ and an enclosure of Δ of about $`10^{-9}`$ to
$`10^{-6}`$ for a double-double center. That is a forecast, not a result.

## 6. Controls

| control | command | exit |
|---|---|---|
| wrong coupling in the field-equation check | `nk_finite_second_eqs.py --mutate=c` | 1 |
| $`e_1 \to e`$ in $`a^2`$ | `nk_finite_second_eqs.py --mutate=e1` | 1 |
| wrong exponent in $`c`$ ($`2j \to 2j+1`$ in $`R_5`$) | `nk_finite_second.py ladder ... --mutate=c_exp` | 1 (Δ off by 0.27) |
| $`e_1 \to 1.001\,e_1`$ in the equation of $`E`$ only | `nk_finite_second.py ladder ... --mutate=e_E` | 1 (Δ off by 5.7e-6) |
| baseline of the estimate's controls | `nk_finite_second.py estimate ... --integrity` | 0 (rounding of $`I - A_bJ_b`$ 1.2e-7, center residual 8e-14) |
| a wrong block inverse (×1.001) | `... --integrity --mutate=inverse` | 1 (rounding 1.0e-3) |
| the center's ω moved by 1e-6 | `... --integrity --mutate=omega` | 1 (center residual 1.1e-5) |

The ladder's `--mutate=omega` is not a control: Newton repairs ω, and a run that ends at M = 15 exits 1 for the
truncation of the harmonics (error 2e-11), not for the mutation. Not made: the planted large column in a zero tail bound
and the probe of the exact derivative on random columns against the bound used (there is no bound yet).

## 7. Commands

Run from `solver/inner_conv/` (exit codes and logs in the folder named at the top).

```
python3 nk_finite_second_eqs.py                                      # exit 0
python3 nk_finite_second.py start start_J24_M15.npy                  # exit 0, Delta 1.654253072 at J 24, M 15
python3 nk_finite_second.py ladder start_J24_M15.npy 15 24 lad 15,36 15,48 15,56 21,40 25,40   # exit 0
python3 nk_finite_second.py estimate lad_M25_J40.npy 25 40 68 29 0.05 56 21     # exit 1 (the estimate does not close)
```

## 8. Notes on the hints

- The radius of convergence 0.07 and $`A \approx 2.72`$ agree with the center above.
- The inverse's norm: the extended system's block inverse has the plain operator norm $`7\times10^{5}`$ at ρ = 0.05 to
  0.06 and $`7\times10^{6}`$ at 0.04 (J 40, M 15), against the hint's $`10^5`$ and $`3\times10^6`$ for their
  formulation. The two are not the same operator (unknowns $`P, E, g`$ and $`Z`$ here), so this is not a discrepancy.
- A float64 formal series loses digits at once: at j = 8 it differs from the 200-bit series by $`2\times10^{-8}`$
  relative, so no float64 shooting gives a center (several attempts here converged to Y = 0 or to other roots).

## 9. After the first attempt was read (D = ∞ and finite D)

Read after the estimate above had printed its verdict: `proof/A_all.md` and the header, the state class and the table of
`nk_point.py`/`nk_cert.py` on `origin/wip/i361-convergent` (headers and the E enclosure only, no line-by-line review).

- *Shared with this note:* the equations (their section 1 is the same system; both are checked symbolically by separate
  scripts), the algebra of Lemma 1 with the weight $`\rho^j`$, a start from a Newton ladder, float64 products with a
  stated rounding bound, and the sizes: ρ = 37/1024 to 46/1024 (0.036 to 0.045), blocks J = 50 to 80, M = 27 to 45,
  centers $`J_c`$ = 90, $`M_c`$ = 51. Their numbers at D = ∞ (Z = 0.38 to 0.74) and this note's measured 0.86 at J = 64,
  M = 25 are of the same size.
- *Different:* they eliminate $`E`$ and $`c`$ (unknowns $`Y`$ and ω only, $`F = Y - A_e(cB(cY))`$), so a column
  $`e_{j,\mu}`$ of $`Y`$ has $`Ke`$ of norm at most $`\|c\|^2/(\rho(2J+3))`$ for $`j \ge J+2`$ and the tail inverse is
  the identity. This note keeps $`P, E, g`$ as unknowns; their unit columns have the non-decaying couplings of Lemma 6,
  which the elimination removes (the slaved fields are never unit columns). They also use a reflection (only
  $`\mu > 0`$), harmonic weights $`e^{\sigma|\mu|}`$ and a majorant series for the second derivative.
- *Enclosures:* none to compare; this note has none. Their finite-D file has the same structure as their D = ∞ one (the
  line 47 contraction of the map for $`E`$, $`q < 0.9`$, with the enclosure $`\varepsilon = d/(1-q)`$ of the fixed
  point). No bound of `nk_point.py` was found wrong here, and none was checked past that.

The lesson for a second certificate is that the elimination of $`E`$ and $`c`$ is what makes the tail trivial, so a
closing second implementation should keep $`Y`$ and ω as the only unknowns and bound the slaved fields through their
contraction, as they do.
