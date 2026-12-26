# The named hypotheses of Theorem B(3): H9, H10, H7, H4, H8 (#364)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction; not checked by a mathematician. Status words as in
[AGENTS.md](../AGENTS.md). Code `solver/proof/b3_hyps_check.py` (`sym`, `sigma`, `s1`, `ell`, `delta`; python-flint
0.9.0, FLINT 3.6.0, mpmath, numpy; no 80-bit longdouble). Rows of [B3_chain.md](B3_chain.md) §1.

## Verdict

| row | statement as the chain uses it | status | left |
|---|---|---|---|
| H9 | $`k_{-\nu}=-\overline{k_\nu}`$, $`L_{u_*}(\Psi_{\rm out})_{-\nu}=-\overline{L_{u_*}(\Psi_{\rm out})_\nu}`$, and the same for the exact tail map, real p | *proved* (§1) | the outer $`Y^-=\sigma Y^+`$ is a definition; its σ-invariant class is B3_scope 17.6 |
| H10 | the degree step with $`(1-\mu)\sigma_{\min}`$ | *proved* (§2); σ in balls by a second program | the three inputs of §2 |
| H7 | (S1): $`\ln n_1=71.8,\,127.4,\,185.1`$ (rounded up; only $`n_1<\infty`$ is used); (N) | (S1) *certified* (balls), (N) *proved* (§3) given LC(3)'s uniqueness at every n ([LC3_uniq.md](LC3_uniq.md): *certified* to e²⁰¹, *proved* beyond) | $`n_1\le e^{100}`$ fails for stages 2, 3: (M) needs (N) |
| H4 | A2: factor 1.04, not $`10^6`$; A4: δ(M = 3) ≤ δ_ref | *proved* (§4) | none |
| H8 | the rest of ℓ̃ | *proved* (§5) from Lemma L's formulas | the sups of lemma L (certified inputs) |

**ln n₀ goes from 102.5 to 101.2 (degree test), 101.54 with the old ℓ̃.** The pieces: exact constant, 0.8131 (balls);
slow-start term 6.3×10⁻⁴; the tail μ = 0.2335; ℓ̃ with the tail 4.49×10⁻⁶ against b7_M3's 6.55×10⁻⁶ (§6). No row is
false.

## 1. H9: the reflection (`b3_hyps_check.py sym`, exit 0; `--mutate=noreflect|sign|entry`: 1, 1, 1)

**The symmetry.** For a state with harmonic index sets 𝒪 = {±1, ±3} (P, Φ), ℰ = {0, ±2, ±4} (C, ϑ) put
$`(\sigma Y)_\mu=\overline{Y_{-\mu}}`$ and $`(\mathcal RY)(z)=\sigma(Y(\bar z))`$. The model is built from the projected
product $`[ab]_\mu=\sum_{\alpha+\beta=\mu}a_\alpha b_\beta`$, the diagonal $`D=1+i\mu\omega`$, real scalars and
$`\partial_z`$. $`\sigma[ab]=[\sigma a\,\sigma b]`$ (substitute α → −α), $`\sigma D=D\sigma`$ for real ω, and
$`\partial_z`$ commutes with $`\mathcal R`$. So $`f(\sigma Y,\bar z)=\sigma f(Y,z)`$ for $`f_\varepsilon,f_0`$ (S1:
2×10⁻⁴⁷ at 50 digits at random complex states, M = 3). The equations do not fix the sign:
$`Y\mapsto(-P,-\Phi,C,\vartheta)`$ (θ → θ + π) is a second symmetry. The formal series fixes it:
$`F=A\sin\theta+\sum(B_\nu\sin\nu\theta+C_\nu\cos\nu\theta)`$ is real, so $`\sigma P(0)=P(0)`$, and the formal solution
is unique, so $`\sigma\tilde Y=\tilde Y`$ (S3: 14 terms, 6×10⁻⁶⁵ of scale 3×10¹⁵; with −σ on the odd fields 1.1×10¹⁶,
caught). Hence $`Y^-:=\mathcal RY^+`$ is the lower lateral sum (A_certify 11.1).

**A1.** Real p, real z: $`\psi=Y^+-\sigma Y^+`$, $`\sigma\psi=-\psi`$. $`\mathcal G=[F^2\cdot]-\tfrac32-s`$ has
$`\sigma\mathcal G=\mathcal G\sigma`$ (S4a: exact; spectrum in conjugate pairs, 3.6×10⁻¹⁵), so $`z^{-\mathcal G}`$
commutes with σ and $`L_z(\psi)`$ is antisymmetric for every z; its limit $`k(p)`$ too. $`\blacksquare`$

**The secant map, flow and tail.** $`\psi'=A(z)\psi`$, $`A=\int_0^1Df_0(Y^-+s\psi)\,ds`$. Since
$`\sigma(Y^-+s\psi)=Y^-+(1-s)\psi`$, $`A\sigma=\sigma A`$ (S2: 1.5×10⁻⁴² with the segment, 12-point rule). The fast-type
solution with label k is the unique solution of the Volterra system of B_chain 2.3 in
$`b=e^{1/2z}z^{-\mathcal G}\psi_\Phi`$, $`b(0)=k`$, whose operator commutes with σ. By uniqueness
$`\Psi(z)(\sigma k)=\sigma\Psi(z)k`$, so the exact $`I+M(z)=I+V\tilde R(z)V^{-1}`$ and the exact tail factor satisfy
$`M[-a,-b]=\overline{M[a,b]}`$ on $`(0,z_s]`$ as on $`[z_s,u_*]`$. The stored flow matrix has it to 2×10⁻¹⁴ (S4c;
`raw_mid` is the frame-free $`V(I+\tilde R)V^{-1}`$; row sums of |M_f|: 0.2956, 0.7586). **A2.** $`L_{u_*}`$ is a
function of $`\psi_\Phi`$ alone, so $`\sigma L=L\sigma`$ and $`\Psi_{\rm out}=Y^+_{\rm out}-\sigma Y^+_{\rm out}`$ is
antisymmetric the same way. $`\blacksquare`$ The class of the light-cone-gauge solution is σ-invariant (B3_scope 17.6,
`b8m3_sigma.py check` 0, `--mutate=conjF` 1), so $`Y^-_{\rm out}`$ is also the continuation through the lower half
plane.

## 2. H10: the degree step (`sigma`, exit 0; `--mutate=entry|tail`: 1, 1)

**Statement.** Coordinates $`p=\hat p+TH\xi`$, ξ ∈ B = [−1, 1]⁴; $`g_t:=[(I+tM_f)(I+tM_T)k+tV\tilde E]_+`$ with
$`k=k(p)`$, $`M_f=V\tilde R_fV^{-1}`$ the flow from $`z_s`$ (stored, ball entries), $`M_T=V\tilde TV^{-1}`$ the exact
tail factor, $`\|M_T\|\le\mu=\|V\|\varepsilon_L\|V^{-1}\|`$, $`|\tilde E|_\infty\le E_n=C_E/n`$. Then g₁ = [L(Ψ_out)]₊
because $`I+\tilde R=(I+\tilde R_f)(I+\tilde T)`$ and $`V^{-1}L(\Psi_{\rm out})=(I+\tilde R)\tilde S+\tilde E`$.

**Claim.** If $`(1-\mu)\sigma_{\min}\,\dfrac{m_\partial}{L\|V^{-1}\|}>\|V_+\|E_n`$ then g₁ has a zero in B, hence
$`L(\Psi_{\rm out})=0`$ there. Here $`m_\partial=\min_{\partial B}|J_D|_\infty`$, $`L=\max_\nu\|\tilde\ell_\nu\|_1`$,
$`\sigma_t=\inf_{x\ne0}|L_tx|_\infty/|x|_\infty`$ for the real-linear map $`L_t:k_+\mapsto[(I+tM_f)k]_+`$ on
antisymmetric k, $`\sigma_{\min}=\min_{[0,1]}\sigma_t`$.

*Proof.* (i) t = 0: $`g_0=k_+`$. $`k_+=0\Rightarrow k=0`$ (A1) $`\Rightarrow J_D=\tilde\ell V^{-1}k=0`$, so p = p\*
(A(3): one simple zero in X(3)); $`DJ_D=\tilde\ell\,D\tilde S`$ there, so $`Dk_+`$ is invertible and $`\deg(g_0)=\pm1`$
(the converse, $`J_D=0\Rightarrow k=0`$, is lemma 6a). (ii) On ∂B and t ∈ [0, 1] put $`k'=(I+tM_T)k`$: antisymmetric
(§1) and $`|k'_+|\ge|k_+|-t\mu|k|_\infty=(1-t\mu)|k_+|`$ since $`|k|_\infty=|k_+|_\infty`$ (A1). Then
$`|[(I+tM_f)k']_+|\ge\sigma_t|k'_+|`$, $`|[V\tilde E]_+|\le\|V_+\|E_n`$, so
$`|g_t|\ge(1-\mu)\sigma_{\min}|k_+|-\|V_+\|E_n`$. (iii)
$`|J_\nu|\le\|\tilde\ell_\nu\|_1|\tilde S|_\infty\le L\|V^{-1}\||k_+|_\infty`$ gives
$`|k_+|\ge m_\partial/(L\|V^{-1}\|)`$. Homotopy invariance. $`\blacksquare`$

**The constant.** Write $`L_tx=Ax+B\bar x`$, $`x\in\mathbb C^2`$. The map $`(x,\bar x)\mapsto(L_tx,\overline{L_tx})`$ is
the 4×4 complex matrix $`[[A,B],[\bar B,\bar A]]`$; its inverse is $`[[A',B'],[\bar B',\bar A']]`$. For $`|y_j|\le1`$
the supremum of $`|x_i|`$, $`x_i=\sum_jA'_{ij}y_j+B'_{ij}\bar y_j`$, is
$`\max_\theta\sum_j|A'_{ij}+e^{2i\theta}\overline{B'_{ij}}|`$ (support function of a sum of ellipses), at most
$`\sum_j(|A'_{ij}|+|B'_{ij}|)`$ with equality only when the major axes are parallel. **B7_M3_review.md 1 (iii′) states
the semi-axis sum as the norm; it is only an upper bound of $`\|L_t^{-1}\|`$.** The direction needed (σ from below) is
safe.

| quantity | value | what |
|---|---|---|
| σ_min, balls, 200 intervals of t (arb inverse, t an interval) | 0.81309 | semi-axis sum; the review has 0.806 |
| σ_min, true norm, float64, 401 t | 0.81412 | θ-maximum; a direct search agrees to 5 digits at t = 0, ¼, ½, ¾, 1 |
| μ, ‖V‖, ‖V⁻¹‖ | 0.23352, 1.399113933, 1.660151922 | my own eigenframe; the records' 1.399113936, 1.660151935 are box bounds above them |
| slow-start term | 6.3×10⁻⁴ (d_start = 1.34×10⁻⁴ × Σ(1+ε_L)‖V‖‖V⁻¹‖) | in $`I+\tilde R`$ and in no matrix; subtracted from $`(1-\mu)\sigma_{\min}`$: 0.62322 |

ln n₀ (degree) = 101.541 with b7_M3's ℓ̃ (review: 101.55 with σ = 0.806, 101.65 with ℓ̃'s tail); b7_M3.py's test would
give 102.488. **Planted** (P1): the θ-maximum norm equals a brute-force minimum of $`|Lx|/|x|`$ on four random matrices
(≤10⁻¹⁶) and the semi-axis sum is below it by up to 1.5×10⁻². **Not shared with b7_M3.py or the review's program:** the
inverse (4×4 complex, not 4×4 real), t as an interval (no Lipschitz step), the norm. **Shared:** python-flint, the
record `j1_close_M3_flow_0.00855.json` (raw_mid, raw_rad). Inputs not rederived: $`\varepsilon_L=0.100534`$,
$`m_\partial=1.869\times10^{-11}`$ (A(3)'s record), the slow-start bound (J1_flow_M3_review 4).

## 3. H7: (S1)'s n₁ and (N) (`s1`, exit 0; `--mutate=stiff|ball`: 1, 1; 18 s, and 5.5 min with `--planted=0`)

**(S1).** B1_ustar_M.md 3 step 1 at M = 3, with b1_ustar_M_rev.py's weighted crude Groenwall ($`w_P=c_P\rho`$,
$`w_C=c_C\rho`$, $`w_\Phi=1`$; $`c_P=0.03`$, $`c_C=0.003`$) on lemma S(3)'s cells ($`r_p=0.110`$, box 10⁻⁹, tube ×5781;
cells of `b5_bounds`, ball radii $`(0.2,2,0.01,0.2)`$), the chain at ln n = 100 (pad 10⁻¹², anchor Z = 0.0026,
$`s_0=0.002484`$). 576 cells per stage; $`|C-1|_1+\text{radius}<\tfrac12`$ on all, R_out in D (largest $`g/\text{edge}`$
0.5737, 0.8345, 0.9993), the b-mode row inside its half ball at $`n_1`$.

| stage target t (c) | G | its stiff part $`\tfrac12\cos\theta(1/s_0-1/g)`$ | ln(bound/ball) at e¹⁰⁰ | ln n₁ |
|---|---|---|---|---|
| 0.0033 (0.01) | 56.50 | 49.78 | −28.28 | **71.8** |
| 0.0048 (0.01) | 112.11 | 97.13 | +27.33 | **127.4** |
| 0.00855 (0.2339) | 169.81 | 142.82 | +85.03 | **185.1** |

(S1) holds for n ≥ n₁ at each stage: *certified* (balls; the crude bound is the review's, written for M = 1; the table
is `s1 --nth=96 --nr=6`, the default 48 × 3 gives 71.8, 127.6, 186.1). The descent below needs n₁ < ∞ and nothing else
of its value. **n₁ below e¹⁰⁰ does not follow** for stages 2 and 3: the stiff term of the Φ row alone is 97 and 143 (a
fast mode of W grows by that much along the real ray), and the planted linear flow along θ = 0 gains $`e^{145.15}`$
against $`e^{169.81}`$ (`s1_planted.log`; `--mutate=stiff` gives G = 20, caught). So stage 1 is (M) by steps 0, 1, 5 at
n ≥ e¹⁰⁰; stages 2 and 3 need steps 2 to 4 of B1_ustar_M.md (boundary bounds, maximum principle, descent in n from n₁):
the boundary bounds hold for every n ≥ e¹⁰⁰ (`region`), and the descent needs (N).

**(N).** *Statement.* For the gauge $`c(0)=c^K(0)+d(n,p)`$, d continuous, the centre-regular solution $`Y^+(x;n,p)`$ of
B8's ODE $`x u'=F(x,u;n,p)`$ is continuous in (x, n, p) on $`\{x\in\mathcal D_n\}`$ (arc mode: $`|x|\le n^{0.3}`$, i.e.
$`|z|\le n^{-0.4}`$), for n in a compact interval $`[n_a,n_b]\subset[e^{15},\infty)`$ and p in the real box. The data
$`W_{\rm arc}(\theta;n,p)`$ on $`|z|=s_0`$ is then continuous because it is the flow of the outer ODE along the ray from
$`|z|=n^{-0.4}`$ (Lemma C′ gives it for every n ≥ e⁶⁶): $`Y^+(\sqrt{nz})`$ itself does not reach $`|z|=s_0`$. *Proof.*
(a) (B8_constants 4, 10: taken) F is rational in (x, u, n) and analytic in p where C and $`D=x^2-C^2`$ are invertible.
At x = 0 its linearization has eigenvalues 0 (on V, c) and $`-(n-1)`$ (on S, β), so $`2k+n-1\ne0`$ in the recursion; by
Briot–Bouquet there is exactly one analytic solution with $`S(0)=\beta(0)=0`$, $`V(0)=[c(0)2F]`$, its coefficients
rational in n and analytic in (p, d), on a disc whose radius $`r_c(n,p)`$ is bounded below on compacta (the majorant
series of the recursion depends continuously on the parameters). (b) By B8(3) (B3_scope 15; every n ≥ e¹⁵) it continues
analytically to all of $`\mathcal D_n`$ with C, D invertible; the solution lies in the open set where F is analytic, in
a compact $`\Gamma_n`$. (c) Fix $`(n_*,p_*)`$ and a path γ from $`|x|=r_c/2`$ to the point; for (n, p) near
$`(n_*,p_*)`$ the paths $`\gamma_n`$ (the same path rescaled in $`\xi=x/\sqrt n`$, a continuous family) stay in the
analytic set, and the initial value at $`|x|=r_c/2`$ is continuous in (n, p) by (a). Continuous dependence of ODE
solutions on parameters and data gives the claim. The caveat of B1_ustar_M_review 2.1 (the disc of (a) shrinks like
$`n^{-1/2}`$ in ξ) is why the interval is compact. For the LC(3) gauge: d(n, p) is continuous in n, since $`Z=Z^K+U`$ is
bounded in the class $`\mathcal K_h`$ uniformly on $`[n_a,n_b]`$, a limit $`n_k\to n`$ is a solution in the closed class
(locally uniform convergence on compacta of $`\mathcal D_n\cup L`$; the class bounds $`|U|\le hw`$,
$`|xU'|\le h_{Sp}nw`$ are closed, and the derivative bound gives the equicontinuity at x = 1 that carries $`R_c(1)=0`$),
and uniqueness (LC3_uniq.md: certified for ln n in [15, 201], proved by hand beyond) identifies it.
$`\blacksquare`$ (N) is by hand: no program, one reader (me).

## 4. H4: A2 and A4 (`delta`, exit 0; `--mutate=dphi|kphi`: 1, 1)

**A2, stated.** (H8)(ii) at M = 3 (`b8m3_h8.py`) adds $`n|\eta_f|/m_f`$ to the bound on the arc $`|z|\le n^{-0.4}`$,
with $`\eta`$ lemma S(3)'s remainder in (p, v, c) = (P, V, C): $`|\eta_j|\le(\rho_S/w_j)|z|^{k_j}`$,
$`\rho_S=2.628\times10^{35}`$, $`k=20`$ (c: 21), weights ≥ 1.5001 (`lemma6_sector_M3_rp0.1_1e-6.json`). The code takes
$`B=(\rho_S/w_{\min})|z|^{20}`$ times $`10^6`$ for every one of (P, Φ, C, ϑ). *Derivation.* $`\eta_P=\eta_p`$,
$`\eta_C=\eta_c`$, $`\eta_\vartheta=0`$ (ϑ ≡ 0 on the inner solution). $`\Phi=V+[(C-1)Q]`$, $`V=Q-(1+s)P`$, so
$`\eta_\Phi=\eta_v+[\eta_cQ_N]+[(C_N-1)\eta_Q]+[\eta_c\eta_Q]`$ with $`\eta_Q=\eta_v+(1+s)\eta_p`$: algebra, no
derivative of η. With $`|Q_N|=11.8`$, $`|C_N-1|_1=0.028`$, $`|1+s|=11.69`$ at $`|z|\le e^{-6}`$ (ln n ≥ 15):
$`|\eta_{P,C}|\le0.032\,B`$, $`|\eta_\Phi|\le1.039\,B`$. *So the factor is 1.04, not 10⁶*; A2 is closed with room 10⁶.
(η contributes 10⁻¹⁴⁶ at ln n = 65 in any case.)

**A4, stated.** B5(1)(3) builds its super-solution x from $`b=F+\delta`$ with $`\delta_{\rm ref}=(1,200,10,20)`$, and
$`b+Lx<x`$ is checked (`start`). Wording at M = 3, as B5_inner §7: on $`|x|=n^\gamma`$, every harmonic of
$`W=Y^+_{\rm out}-Z^+_{\rm in}`$ has $`|W_P|\le\delta_P/n`$, $`|W_\Phi|\le\delta_\Phi n^{-2+2\gamma}`$,
$`|W_C|\le\delta_C/n`$, $`|W_\vartheta|\le\delta_\vartheta/n`$ ($`m_\Phi=|z|`$); `b8m3_h8.py` proves it with δ = (<10⁻⁸,
181.4 to 198.8, 3.727, 7.455): the leading terms are $`T_\Phi=\max|\phi_1|=181.395`$, $`\max|[F^2]|=3.727`$, twice that.
*Proof of A4:* L ≥ 0 and $`(I-L)^{-1}\ge0`$, so $`x(\delta)`$ is monotone, and $`x(\delta_{\rm ref})`$ is a
super-solution for every δ ≤ δ_ref. The records give $`\delta_\Phi=198.82,189.23,185.69,182.11,181.41`$ at ln n = 66,
70, 73, 82, 100 (decreasing: R and η fall with n, B3_scope 15.5), $`\delta_C,\delta_\vartheta`$ constant,
$`\delta_P<10^{-8}`$. All ≤ δ_ref from ln n = 66. M = 1's origin of δ_ref is immaterial. ln n = 65 gives 202.68 and
would fail. $`\blacksquare`$

## 5. H8: the rest of ℓ̃ (`ell`, exit 0; `--mutate=rho`: 1)

**Derivation.** $`J_\nu=\chi_D\psi_D+\chi_S\psi_S+\chi_C\psi_C`$ at $`u_*`$ (lemma P's record, (D, S, C) variables).
$`\psi_D=\xi\psi_P`$, $`\psi_S=u_*\psi_Q`$ and, from $`\Phi=[CQ]-DP`$ with mid values (exact:
$`a^+b^+-a^-b^-=\bar a\,\delta b+\delta a\,\bar b`$; Q2: 5×10⁻¹⁵ on random jumps),
$`\psi_Q=\mathcal C^{-1}(\psi_\Phi+D\psi_P-[\psi_CQ])`$. So
$`J_\nu=\tilde\ell_0(I+\tilde R)\tilde S+\rho_P\psi_P+\rho_C\psi_C`$,
$`\tilde\ell_0=u_*e^{-1/2u_*}\chi_S\mathcal C^{-1}Vu_*^\Lambda`$, $`\rho_P=\xi\chi_D+u_*\chi_S\mathcal C^{-1}D`$,
$`\rho_C=\chi_C-u_*(\chi_S\mathcal C^{-1})[Q\cdot]`$ (the big D and S parts cancel in $`\rho_P`$; without ξ the rest is
16 to 23× larger: caught). Lemma L's integral formulas (B_chain 2.3, for the fast-type solution, from 0):
$`\psi_P=V\tilde p`$, $`|\tilde p_j(z)|\le Ae^{-1/2z}z^{{\rm Re}\lambda_j+1}`$ from
$`\int_0^ze^{-1/2t}t^{q}dt\le2z^{q+2}e^{-1/2z}`$ (for q + 2 ≥ 0; here q = Re λ_j − 1 = 1.22 and the 1/2 of dt/2t cancels
the 2); $`\psi_C=\int U_CK_P\psi_P`$, $`|\psi_C|\le2e^{\kappa_Cz}\kappa_PAz^{\mu_-+3}e^{-1/2z}`$;
$`A=\sup|\tilde a|\le|\tilde S|e^{\int_0^zg}`$. With the sups of `j1_close_M3_seg_0.00855.json`
($`\int_0^{u_*}g=1.5418`$, A ≤ 4.673):
|ψ_P| ≤ 5.7×10⁻³², |ψ_C| ≤ 2.1×10⁻³⁵ per unit label. Then $`\|\tilde\ell_\nu\|_1\le\|\tilde\ell_0\|_1(1+\|\tilde R\|)+\|\rho_P\|_1|\psi_P|+\|\rho_C\|_1|\psi_C|`$:

| ν | ‖ℓ̃₀‖₁ | rest, here | rest, bridge (b7_M3.py) | ℓ̃, flow only | ℓ̃ with the tail ($`\|\tilde R\|=0.7366`$) | stored (flow, tail) |
|---|---|---|---|---|---|---|
| 1 | 8.30×10⁻⁷ | 2.40×10⁻⁷ | 1.26×10⁻⁶ | 1.55×10⁻⁶ | 1.68×10⁻⁶ | 2.57×10⁻⁶, 2.70×10⁻⁶ |
| 3 | 2.26×10⁻⁶ | 5.71×10⁻⁷ | 2.99×10⁻⁶ | 4.13×10⁻⁶ | 4.49×10⁻⁶ | 6.55×10⁻⁶, 6.91×10⁻⁶ |

Inputs: χ's balls over the polydisc 10 × X(3) (midpoints are 1.7 to 1.9 times smaller, B7_M3_review 3), C(u\*), Q(u\*)
of lemma S(3), the sups of lemma L (`seg`), V, Λ (my eigenframe). The bridge's bound is 5× looser, not wrong. χ itself
(Lemma P) is not derived here.

## 6. What ln n₀ becomes

Degree test, $`\ln n_0=\ln C_E+\ln\|V\|+\ln L+\ln\|V^{-1}\|-\ln((1-\mu)\sigma_{\min}-\Delta)-\ln m_\partial`$,
$`\ln C_E=87.457`$, $`m_\partial=1.869\times10^{-11}`$:

| | L | ln n₀ |
|---|---|---|
| b7_M3.py (row sum, flow only) | 6.55×10⁻⁶ | 102.488 |
| exact σ (balls), tail, slow start | 6.55×10⁻⁶ (flow only; with the tail 6.91×10⁻⁶: 101.595) | 101.541 |
| the same with §5's ℓ̃ (tail included) | 4.49×10⁻⁶ | **101.163** |

Krawczyk's threshold falls with L: 100.59 → 100.18 (RV3 scan with the new ℓ̃ and the tail), 100.7 → 100.35 (B7's row-sum
test); B3_hyps_review.md §7.

## 7. Controls, found, not done

Exit 1 = caught: `sym --mutate=noreflect` (σ without μ → −μ: S1, S2 fail), `sign` (−σ on the odd fields: S3), `entry`
(one flow entry × 1.001: S4c); `sigma --mutate=entry` (M[3,2] sign: σ_min 0.788 < 0.806), `tail` (ε_L = 0: ln n₀ 101.27
below the tail-inclusive value); `s1 --mutate=stiff|ball`; `ell --mutate=rho`; `delta --mutate=dphi|kphi`.
- **Found:** B7_M3_review.md 1 (iii′) calls the semi-axis sum the norm (§2); its slow-start term 3×10⁻⁴ is 6.3×10⁻⁴ with
  Σ(1 + ε_L). B3_chain §3's "nobody" for A4 was a wording and a monotonicity step (§4).
- **Not done:** the J1 chain's n₁ (target 0.0058); a second reader of (N); a ball θ-maximum for σ; `b7` at new L; H1.
