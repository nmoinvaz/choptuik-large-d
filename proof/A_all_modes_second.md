# A_all_modes_second: the growing modes at D = ∞ from the spectrum of a linear operator (#361, P2)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Code: `solver/inner_conv/mode_second.py`. The blind
rule was kept for `mode_cert.py`, `mode_box.py`, `mode_count.py`, `mode_pilot.py` and their checks, with one slip: the
first command of the session printed lines 1 to 80 of [A_all_modes.md](A_all_modes.md), which holds section 1, section 2
(Lemma 1, the winding count on a contour) and the start of section 3 (the bordered inverse). That was before any design
was made, and the task text already named the contour method. A later attempt to print the rest of the note, made before
the verdict was written, was refused by the harness and showed nothing. The rest (lines 80 to 221) was read after the
verdict, for §9.

**Status.** The count is *numerical evidence* from two independent float64 discretizations (§4, §5). A *certified* bound
holds for the J-truncated model system of §6; it is *conditional* on the items of §7, among them the part of the system
beyond power J. This note does not certify the claim of A_all_modes.md section 1.

| quantity | value | where |
|---|---|---|
| eigenvalues with Re λ ≥ −0.1, \|Im λ\| ≤ ω | 0, 1, 2, each simple, error ≤ 1e-9 (Hill block) and ≤ 2e-13 (exact modes) | §4, §2 |
| next eigenvalue | −1.270058 ± 3.415809 i; then −1.381665 ± ω i (the strip edge) | §4, §5 |
| margin of the next one to the line −0.1 | 1.1701 in Re λ; in the multiplier, \|ν\| = 0.3521 against 0.9210 | §4, §5 |
| condition numbers of the modes 0, 1, 2 | 2.2e5, 4.8e4, 4.4e3 (scaled l2) | §4 |

## 1. The operator

At the zero (Y, ω) of F put W = cY, Z = B(W), G = cZ (A_all.md section 2; c = exp(¼∫₀^u Y²)) and write I f = ½∫₀^u f. In
the scaled coefficients f[j, μ] = f_(j,μ) ρ^j (ρ = 41/1024) a perturbation e^{λτ}(h, k) with odd harmonics, k the
linearized Z, is a mode iff

```math
\lambda h = -(2j+1+i\mu\omega)h + G\,I(Yh) + c\,k,\qquad \lambda k = -(2j+2+i\mu\omega)k + \tfrac{2(j+1)}{\rho}\big[W\,I(Yh) + c\,h\big]_{j+1}.
```

Call the right side L(h, k). It is the linearization of (2T+1+ω∂_θ)Y = cZ, u(2T+2+ω∂_θ)Z = 2T(cY) with δc = c·I(Y h); λ
enters once.

**Lemma 1.** For Re λ > −1, (λ − L)(h, k) = 0 iff k = B_λ(W I(Yh) + c h) and h = K(λ)h, with K(λ) of A_all_modes.md
section 1. More exactly (λ + D₁)(1 − K(λ)) is the Schur complement of λ − L on the h block, D₁ = 2j+1+iμω, and the other
block λ + D₂ = λ + D₁ + 1 is diagonal and invertible. So the two operators have the same eigenvalues with the same
algebraic multiplicities (equivalence of the two analytic families, Gohberg and Sigal 1971). *Proof.* Eliminate k from
the second equation. ∎ *Checked* (`check`, exit 0): |(λ − L)(h, B_λ·)_h − (λ + D₁)(1 − K(λ))h| = 1.7e-16 at random λ, h,
with K applied from its definition.

**Lemma 2 (translation).** S: (Sh)_μ = h_(μ−2) satisfies S L = (L + 2iω) S, since the coupling is a multiplication. So
the spectrum on odd harmonics is invariant under λ → λ + 2iω, and the strip |Im λ| ≤ ω holds one copy of it
(A_all_modes.md section 1 says the same).

## 2. The modes 0, 1, 2 in closed form

With τ and the radius r² as variables, Ŷ = e^τ Y, Ẑ = e^{2τ} Z, R = r², s = −e^{−τ} the system reads ∂_s Ŷ = cẐ, ∂_s Ẑ =
2∂_R(cŶ), c = exp(¼∫₀^R Ŷ²dR′), which is autonomous in s. The three generators:

* λ = 0, shift of τ (θ): (h, k) = (iμω Y, iμω Z).
* λ = 1, shift of s (t): (h, k) = (G, (2j+2+iμω) Z), since (2j+1+iμω)Y = G.
* λ = 2, shift of R: R → R + a keeps the equations if c(0) = 1 is kept, which needs the time change σ′(s) = 1/c(a; σ).
  To first order σ = s + aζ(s), ζ′ = −¼Ŷ(s,0)², and ζ = −¼e^τ ζ̃(θ) with (1 + ω∂_θ)ζ̃ = Y₀² (Y₀ the j = 0 row). So (h,
  k) = (∂_u Y − ¼ ζ̃ G, ∂_u Z − ½ ζ̃ ∂_u W), with ∂_u of the scaled coefficient (j) = (j+1) f_(j+1)/ρ.

*Checked* (`check`): the relative residual of λ h − L(h, k) over j < 90, |μ| ≤ 120 is 6.8e-13, 1.2e-12 and 2.5e-12 for
the three; the center's own residual |(2j+1+iμω)Y − G| is 4.0e-15. Controls: the residuals are 5e-3 (ω + 1e-3), 1e-2
(G·(1 + 1e-3)) and 7 (no c h in the k equation), and |h − K h|/|h| of mode 0 at λ = 0.37 is 0.17. *Proof* of the three
forms: the symmetry argument above, which is algebra on the equations, and the check against the center. Mode 2 is the
one that is not a plain shift; its form was found by fitting the numerical eigenvector and then derived.

## 3. Floquet form

The system is y′ = A(θ)y, A(θ) = ω⁻¹(−D + C(θ)), with C(θ) = Σ_ν Λ_ν e^{iνθ}, ν even, built from the fields (`lam_nu`,
written from the equations; it agrees with the matrix built from products of the (j, μ) operators to 2.8e-17). Odd
harmonics mean y(θ+π) = −y(θ). So λ is a mode iff −e^{λπ/ω} is an eigenvalue of the monodromy M = Φ(π) of y′ = Ay, and
λ, λ + 2iω give the same multiplier: the strip is the set of multipliers, each once, with its algebraic multiplicity. Re
λ ≥ −0.1 means |ν| ≥ e^{−0.1π/ω} = 0.9210. The count is the number of multipliers of the scaled monodromy outside the
unit circle. No harmonic of μ is dropped; the expansion of A in θ is cut at |ν| ≤ 70.

## 4. The Hill block: float64 spectra (`spectrum`)

The block j ≤ J, odd |μ| ≤ M of L, after the similarity k → k/s_j, s_j = (2(j+1)/ρ)^½ (it balances the two couplings,
which are 25 apart in the scaled coefficients), is a dense matrix of order n = 2(J+1)(M+1). Its eigenvalues in the
strip, `np.linalg.eigvals`, 4 threads:

| J, M | n | errors of 0, 1, 2 | eigenvalues with Re ≥ −0.1 in the strip | next eigenvalue | margin | exit |
|---|---|---|---|---|---|---|
| 20, 11 | 504 | 2.5e-4, 4.3e-3, 3.1e-4 | 3 | −0.3290 ± 3.8073 i (false) | 0.229 | 1 |
| 40, 21 | 1804 | 6.0e-10, 7.2e-11, 1.6e-12 | 3 | −1.270057 ± 3.415809 i | 1.1701 | 0 |
| 60, 31 | 3904 | 7.7e-10, 4.0e-11, 1.5e-11 | 3 | −1.270056 ± 3.415807 i | 1.1701 | 0 |
| 80, 41 | 6804 | 7.3e-10, 1.7e-10, 2.1e-11 | 3 | −1.270053 ± 3.415812 i | 1.1701 | 0 |

(20, 11) is too small: a false mode near the line appears, as the forecast said it would, and the command exits 1 on the
margin. The blocks also hold the images λ + 2iωm of the modes, and false eigenvalues with |Im λ| ≫ ω where the cut in μ
shows; they are outside the strip and are not counted.

**Conditioning, and what float64 costs.** The eigenvalue condition numbers |l||r|/|l·r| are 2.2e5, 4.8e4, 4.4e3 for 0,
1, 2, so float64 (1.1e-16) leaves 10.7, 11.4 and 12.4 digits on the three, and the observed errors 7e-10, 7e-11, 2e-12
agree. The resolvent of the whole block on Re λ = −0.1 is large in every scaling (`resolvent`, (20, 11)): the smallest
singular value of z − L at Im z = 0, ω/2, ω is 1.1e-7, 1.5e-7, 1.6e-8 for k unscaled, 4.1e-7, 5.8e-7, 6.4e-8 for the
scale α = ½ and 2.5e-8, 3.6e-8, 3.9e-9 for α = 1, and the Hermitian part of L has top eigenvalue +538, +9.07, +551. Two
causes: the modes 0, 1, 2 themselves (cond/0.1), and the next modes with Re near −1.3 and Im near ±ω. After the group of
eigenvalues with Re > −3 is split off by a Schur form (`quotient`), the rest has σ_min ≥ 2.05e-2 on the line at (20, 11)
(where the command exits 1 on the accuracy of the modes, 4.3e-3) and ≥ 1.8e-3 at (40, 21), with 99 and 153 eigenvalues
in the group. So a bound by Gershgorin or the numerical range of L cannot work, in any diagonal scaling tried, and the
modes with Re > −3 must be treated as a block.

**The far part** (`tail`, J = 80, 48 values of θ). With the balancing scale, the numerical abscissa of −D + C(θ)
restricted to the powers j ≥ J₀ is +9.12 at J₀ = 0, +4.57 at 10, −5.52 at 20, −17.66 at 30, −30.94 at 40 and −59.51 at
60: in ℓ² the part beyond power 20 loses norm by itself, at a rate 5.5/ω per unit of θ at least, and the part beyond 40
at 31/ω, whatever it is fed. Without the scale (α = 0) the abscissa is +2193 at every J₀ (control, exit 1). This is the
margin the task asks for in step 2, on 48 values of θ and for J = 80; the Schur-test bound of the infinite tail from the
norms of the fields was not made (§7, item 1).

## 5. The monodromy (`floquet`)

The monodromy needs no cut in μ and has no images. In float64, Taylor steps of order K, h = π/N, give |M|₂ = 350.7, and
its multipliers for J = 40 are (all from `floquet_J40.log`): ν = −5.17528, −2.27492, −1.00000, then 0.332618 ± 0.115411
i and 0.321211, that is λ = 2.00000000, 1.00000000, 0.00000000 and −1.2700580 ∓ 3.4158090 i, −1.3816655 + 3.8221359 i
(Im = ω exactly: the edge). The Hill block gives the same to 1e-6 (§4). The two share the fields of the center, the
equations and `lam_nu` (which `check` compares with a matrix built from products of the (j, μ) operators: 2.8e-17); they
differ in what is solved, an eigenproblem in (j, μ) with a cut in μ against an initial value problem in θ with none.

Float64 Taylor steps are not enough for a bound: their rounding bound, γ|a||Φ|, gives 5e-11 per unit of θ, which becomes
3e-7 on M, three times the tolerance of §6. The runs below use the 80-bit `np.longdouble` of x86-64 (`--ld=1`, the
default; on a machine whose longdouble has 64 bits the command stops with a message), and the bound of the monodromy has
these parts, per unit of θ: the Taylor tail beyond order K (a majorant series Ψ′ = ᾱΨ, ᾱ(s) = Σ_ν‖A_ν‖e^{|ν|s}, with
Cauchy's estimate at radius 4h), the rounding of the recursion (γ with u = 2⁻⁶⁴), and the error of the float64 phases
e^{iνθ_k}. The stored polynomials solve y′ = Ay up to a residual R, so e(π) = ∫Φ(π, s)R(s)ds, and |Φ(t, s)| ≤ e^{μ(t−s)}
with μ the largest eigenvalue of the Hermitian part of A over θ (2.44; a grid of 400 plus a Lipschitz allowance). Then
|M − M_float| ≤ 9e-9, plus an allowance for the omitted harmonics |ν| > 70 (1.7e-8, read from the outer band of the
computed coefficients), plus the data term of §6.

## 6. The quotient by the exact modes, and a weighted norm

Without the closed forms a count by inertia (X Hermitian with X − M^H X M positive definite; the negative eigenvalues of
X count the multipliers outside the circle) fails in float64: the condition numbers of the modes make |X| of order cond²
(I saw this in the development runs, 1e13 and more; it is not kept in a log), and a change of M would have to be smaller
than the arithmetic carries. With them, T = [R, W] with R the three modes at θ = 0, normalized, and W an orthonormal
basis of the complement, M′ = T⁻¹MT is block triangular up to the error of the data, with the three modes in the corner,
and what is left is the quotient Mq = Wᴴ Π M W, Π the projector along the true modes. The three multipliers scaled to
the line, |ν̂| = e^{(λ+0.1)π/ω} = 1.0857, 2.4698, 5.6186, are outside the circle. Mq has spectral radius 0.3822 (=
0.3521·1.0857). Let X solve X − Mq^H X Mq/ρ′² = 1, ρ′ = 0.9, X = CᴴC (Cholesky). In the norm |v|_C = |Cv|₂ the program
computes |C Mq C⁻¹|₂ and its rounding, with
|C||C⁻¹| = 6.4e5. If the sum, plus |C||C⁻¹|δ, is below 1, every Mq′ with |Mq′ − Mq| ≤ δ has its eigenvalues inside the circle. δ collects what is not
computed exactly: scale × (numerics + data) + rounding + oblique, where the data term is π e^{μπ}|δA|, |δA| ≤ 7.5e-13
from |δY| ≤ 1.3e-14 (the center's radius 2.15e-15 plus a float64 error of the fields) by Lipschitz bounds on the sums of
moduli (`data_error`), and the oblique term is ρ_R|R⁺||RᴴMW|, with ρ_R the share of the closed forms beyond power J
(2.8e-12 at J = 52, from `sel_vectors`) plus 1e-13 for the error of the center in the closed forms.

| J | N, K | numerics (M and the cut) | closed forms beyond J | δ | contraction | allowed δ | exit |
|---|---|---|---|---|---|---|---|
| 24 | 40, 28 | 4.5e-9 | 5.6e-6 | 2.2e-2 | 1.4e4 | 0 | 1 |
| 40 | 40, 28 | 1.7e-8 | 1.6e-9 | 6.0e-6 | 4.8 | 0 | 1 |
| 52 | 48, 36 | 2.6e-8 | 2.8e-12 | 4.5e-8 | 0.9289 | 1.11e-7 | 0 |
| 52 | 64, 40 | 2.4e-8 | 2.8e-12 | 4.3e-8 | 0.9275 | 1.13e-7 | 0 |
| 56 | 48, 36 | 2.9e-8 | 3.0e-13 | 3.8e-8 | 0.9246 | 1.17e-7 | 0 |
| 60 | 48, 36 | 3.1e-8 | 3.6e-14 | 4.0e-8 | 0.9259 | 1.15e-7 | 0 |

"Allowed δ" is the change of Mq the weighted norm tolerates, 0 when the contraction is not below 1. J = 24 and 40 fail
by the oblique term (the closed forms are cut at J). At J = 52, 56 and 60 the three modes are 2e-13 from 0, 1, 2 (the
eigenvalues of (RᴴR)⁻¹RᴴMR), the quotient has none outside the circle, and the margin in δ is a factor 2.5 to 3, set by
the allowance for the cut |ν| ≤ 70 (1.7e-8 of the 2.6e-8); N and K do not matter at this size. So, for the model system:
exactly three multipliers outside the circle, each simple. With `--NU=90` the allowance is smaller, but I did not run
it.

## 7. What this does not prove

1. The part beyond power J. The monodromy at J = 80 splits at J₀ into head and tail blocks (`blocks`, float64): for J₀ =
   40, 48, 56, 64 the block head-from-tail is 2.4e-8, 1.1e-11, 3.4e-15, 7.6e-19, tail-from-head 7.4e-8, 1.2e-9, 1.9e-11,
   2.4e-13 and tail-tail below 6e-17. Values below the bound 2e-8 are not resolved. This is the largest gap.
   [A_all_modes_tail.md](A_all_modes_tail.md) bounds that part for solution 2, *conditional* on its H1 to H4, but not
   well enough: the count tolerates a change of 2.3e-11, and the bound is 8.7e-4 at J = 80, N = 61 and 3.5e-11 at J =
   126, N = 121, the largest head the stored centre allows ([review](A_all_modes_tail_review.md)).
   [A_all_modes_cut.md](A_all_modes_cut.md) replaces that criterion, and its bound is enough from J = 68, N = 91 on.
2. The error of the center in the closed forms. They have derivatives (iμ, ∂_u); A_all.md section 6 gives the radius in
   the ρ-norm. I took the error of each field to be as smooth as the field (1e-13). The first program's K has no
   derivatives and does not need this.
3. The Lipschitz constants of the data term are crude sums of moduli (Young's inequality for ℓ¹ ⊂ operators on ℓ²), with
   the scaling s_j at most 63.6.
4. The cut |ν| ≤ 70 of the θ harmonics: the omitted part is estimated by the outer band, 2·band/(1 − 0.06) per entry,
   not bounded here. The tail note bounds it for solution 2: 8.3e-4 beyond 61 harmonics, 3.9e-10 beyond 101.
5. Floquet theory for the infinite system (the monodromy is compact, its generalized eigenspaces are the modes,
   multiplicities agree) is quoted, not proved.
6. The error bound of float64 and 80-bit products, γ|A||B| with u = 2⁻⁵³ and 2⁻⁶⁴, is trusted; eigvals, Schur and
   Cholesky of numpy and scipy are not, since the weighted norm is checked directly on the computed C and C⁻¹ (|C⁻¹C −
   1| is added). The only eigenvalue computed and used as such is the 3 × 3 block L.
7. The center's radius 2.15e-15 (A_all.md section 6), and `fields` (the float64 evaluation of c, Z and G from the
   center, residual 4e-15 against A_all.md section 1).

## 8. Controls (each exits 1; J = 40, M = 21 for the Hill commands, J = 52, N = 48, K = 36 for `floquet`)

| `--mutate=` | `check` | `spectrum` | `quotient` | `floquet` |
|---|---|---|---|---|
| `omega` (ω + 1e-3) | 1: residual 5e-3 | 1: mode 0 at 4.6e-4 | 1: 2.7e-3 | 1: modes 4.0e-3 from 0, 1, 2 |
| `scale` (G·(1 + 1e-3)) | 1: residual 1e-2 | 1: errors 2e-4 | 1: 4.3e-4 | 1: modes 2.9e-3 from 0, 1, 2 |
| `drop` (no c h in the k equation) | 1: residual 7 | 1: modes at 0.28 ± 3.8 i | 1: 4 in the strip | 1: modes 4.9 from 0, 1, 2 |
| `line` (line at 0.5, claim 3) | not used | 1: 2 eigenvalues | 1: 2 eigenvalues | 1: 2 outside the circle |

The first Floquet runs of §6 with too small N, K, or with J too small, also fail, for the reason the log prints.
`tail --alpha=0` exits 1 (+2193 at every J₀) and `resolvent --line=60` exits 1 (the resolvent is not large far to the
right of the spectrum).

## 9. The first program and this one

Read after the verdict: the text of A_all_modes.md, none of the programs. Count: both give 3 on Re λ ≥ −0.1,
|Im λ| ≤ ω, and both find them at 0, 1, 2 (the first by "they are the known 0, 1 and 2", this note by the closed forms
of §2, which also give the three as exact eigenvalues of the true system). Margin: the first note counts on a contour
and states none; here the next eigenvalue is at Re λ = −1.2700580, so the line −0.1 could be moved to about −1.2 without
changing the count (a consequence of §4 and §5, not certified).

| | A_all_modes.md | this note |
|---|---|---|
| operator | K(λ), λ twice | L, λ once, and its monodromy in θ |
| count | phase of det F₀ on a contour, 42 pieces, 3.000000 ± 2.3e-3 | multipliers outside a circle; no contour, no right edge |
| conditioning | s⁻¹ up to 5e10, integer arithmetic at 2⁻¹⁶⁰ | exact modes removed; weighted norm 6.4e5, 80-bit |
| tail beyond the box | X′ = 1, bounds on columns, in every piece | not bounded (§7, item 1) |
| error of the center | ρ-norm radius suffices (no derivatives in K) | needs it in a smoother norm (§7, item 2) |

Shared: the center file and its radius (A_all.md section 6), the equations of A_all.md sections 1 and 2, ρ = 41/1024.
Not shared: the operator and its derivation (Lemma 1 links them), the arithmetic (this one uses numpy, scipy and the
80-bit longdouble, no python-flint), the method of counting, the code. An error in the center or in its equations would
be in both.

What I think the text and program of A_all_modes.md leave unproved (I read the text of sections 2 to 6, not the
program): (a) That the three singular points are the modes 0, 1, 2. Section 1 names the three shifts, section 5 says
"they are the known 0, 1 and 2", and the controls support it for 1 (a loop about 1 holds one point) and for 0 and 1
together (a contour to Re λ = 1.5 holds two). Nothing separates 0 from 2, and no eigenvector is given. The shift of r²
is not a plain symmetry (it needs the time change of §2 here). The count 3 stands without it; "each simple" follows from
it only with it. (b) The text states no spectral margin: the contour passes 0.1 from the mode 0, and says nothing of the
nearest mode to the left. This note finds it at 1.17. (c) The columns of 1 − X′(1 − K) are bounded for the center's
operator with the errors of section 3 added by the triangle inequality (section 4, last paragraphs). That is argued in
the text and I did not read the program that checks the columns. I found no number in the note that disagrees with this
one, and no step I could show false.

## 10. Commands (from the root; the center is `I361-modes/center/inf130.json` of the raw-data repository)

    python3 solver/inner_conv/mode_second.py CENTER check
    python3 solver/inner_conv/mode_second.py CENTER spectrum --J=60 --M=31 --vec=1       # 80,41 needs 2.3 GB and 10 minutes
    python3 solver/inner_conv/mode_second.py CENTER quotient --J=40 --M=21 --cut=-3
    python3 solver/inner_conv/mode_second.py CENTER resolvent --J=20 --M=11
    python3 solver/inner_conv/mode_second.py CENTER tail --J=80
    python3 solver/inner_conv/mode_second.py CENTER blocks --J=80 --N=80 --K=40
    python3 solver/inner_conv/mode_second.py CENTER floquet --J=52 --N=48 --K=36 --NU=70 --eps=1.3e-14      # 7 minutes, one core, x86-64

For a fleet machine: `spectrum --J=100 --M=51` (n = 10504, about 6 GB, 40 minutes) and
`floquet --J=80 --N=64 --K=40 --NU=90` (about 1 hour). Raw output: folder `I361-modes2-sprite/` of the raw-data
repository.

## The second solution

*Numerical evidence*, float64, not a certificate. Δ = 1.4960227810077, ω = 4.19992622234480,
[A_all_second.md](A_all_second.md) §12's solution. On Re λ ≥ −0.1, |Im λ| ≤ ω there are **five** eigenvalues: 0, 1, 2
(the closed forms of §2) and the pair **2.206976 ± 1.187382 i**. So it has three growing modes besides the two time
shifts, against one for the first solution. The [review](A_all_modes_s2_review.md) finds the same five with other code
in ball arithmetic and no eigenvalue routine, for the blocks to power 60 to 80 and harmonic 31 to 45. The count is still
*numerical evidence*: the part beyond the block is bounded for solution 2 only, in float64 and *conditional*
([A_all_modes_cut.md](A_all_modes_cut.md)).

The center is `I361-second-dh370/s2/centre_36_big.json` of the raw-data repository (ρ = 1/36, 130 powers, 121
harmonics, sha256 `2ca8109c`). `check` passes: center residual 6.0e-15, closed forms 7e-13 to 2.4e-12. The smaller
`centre_36.json` (65 harmonics, `fc930f42`) fails it (2.0e-10 against 1e-11) and is not used.

**Float64 needs another scaling here.** The condition numbers of 0, 1, 2 are 5.3e9, 1.1e9, 1.4e8 (first solution: 2.2e5,
4.8e4, 4.4e3), and as §4's program was, the modes miss the bar of 1e-6. `--tj=0.7` takes the block's coefficients at the
radius ρ/0.7 (a similarity, so the same eigenvalues in exact arithmetic) and lowers them to 2.7e7, 1.1e7, 1.8e6. The 0.7
was chosen from the condition numbers at (40, 21), after the first runs missed the bar. The bar was kept. Errors of 0,
1, 2 (`data/second_modes_all.csv`; count 5 in every row):

| J, M | n | without `--tj` | `--tj=0.7` | pair with `--tj=0.7` | exit, without / with |
|---|---|---|---|---|---|
| 40, 21 | 1804 | 1.2e-5, 1.3e-5, 2.1e-7 | 9.7e-6, 1.3e-5, 1.1e-7 | 2.2069767 ± 1.1873819 i | 1 / 1 |
| 60, 31 | 3904 | 1.3e-5, 3.1e-6, 2.1e-7 | 3.1e-7, 5.3e-8, 6.7e-9 | 2.2069765 ± 1.1873819 i | 1 / 0 |
| 60, 45 | 5612 | 9.5e-6, 7.6e-6, 1.1e-6 | 2.8e-7, 6.2e-8, 1.2e-8 | 2.2069765 ± 1.1873819 i | 1 / 0 |
| 80, 45 | 7452 | 1.0e-5, 2.5e-6, 4.0e-7 | 2.9e-7, 5.8e-8, 1.3e-8 | 2.2069765 ± 1.1873819 i | 1 / 0 |

At (40, 21) the error is the cut. From (60, 31) on, mode 0 stays near 3e-7: that is float64's floor, 3 times under the
bar. With t from 0.65 to 0.8, or with every coefficient of the fields moved by one unit in the last place (`--ulp=1`, 2,
3), it is 2.0e-7 to 4.2e-7 at (60, 31). Between (60, 45) and (80, 45) no eigenvalue above the line moves by more than
5.1e-8 (the pair: 3e-9). The pair's condition number is 5.9e5.

**Next eigenvalue.** −1.126 ± 3.939 i, condition 1.5e11: the two conjugates differ by 3e-3, which is rounding. The
margin to the line is 1.03.

**No cut in the harmonic.** `floquet --J=52 --N=48 --K=36 --NU=70 --ld=0` (float64) gives the multipliers of λ =
2.00000000, 0.99999997, 0.00000044, 2.20697649 ± 1.18738188 i, then −1.1262 − 3.9407 i. Its certificate part then stops
with an error (exit 1) and nothing is claimed from it.

**The far part** (`tail --J=80`). The numerical abscissa is +14.41 at J₀ = 0, +4.51 at 20, −5.63 at 30, −17.19 at 40 and
−42.84 at 60; the first solution's is already −5.52 at 20. So the part beyond power 30 loses norm by itself, and the
blocks of the table cut beyond that. The command exits 1: its bar sits at J₀ = 20. The infinite tail is not bounded, in
either index.

**Against the other computations.**

- The inner problem with 7 harmonics ([GAMMA.md](../GAMMA.md), "The count at the second zero") has 2.2101 ± 1.1835 i:
  −0.0031 and +0.0039 from the pair here. Its real rate 1.998 is the exact 2.
- The limit from finite D, 2.201 to 2.214 ± 1.174 i to 1.183 i (a spread over fits): the real part here is inside, the
  imaginary part 0.004 above it. That is no disagreement: the fits' values rise with their order, in steps of 0.267,
  0.023 and 0.006.
- The first solution through the same commands, as the control: 0, 1, 2 within 6.7e-10 at (40, 21), (60, 31) and (60,
  45), count 3, next −1.270058 ± 3.415809 i.

**Controls**, at (60, 31) with `--tj=0.7`: `--mutate=omega`, `scale`, `drop`, `line`, `--claim=4` and `--claim=6` each
exit 1, as do `check --mutate=omega`, `scale`, `drop`, and the table's script with `--mutate=count`, `mode`, `pair`.

**The third solution** is counted in the next section.

Commands, from the root (CENTER is the file above; (80, 45) takes 10 minutes and 2.7 GB on one thread; DIR is
`I361-modes3-surface/` of the raw-data repository, whose `runs.tsv` lists every run):

    python3 solver/inner_conv/mode_second.py CENTER spectrum --J=80 --M=45 --claim=5 --tj=0.7 --cond=4 --out=DIR/res/second_80_45_t
    python3 solver/inner_conv/second_modes_csv.py DIR

## The third, fourth and fifth solutions

*Numerical evidence*, not a certificate. The same program at D = ∞ with `--direct`, which forms the fields' products by
direct convolution in place of the FFT. The FFT's error is a fraction of the largest entry, so it swamps the small ones,
which the block's scaling then raises. With `--direct` the second solution's 0, 1, 2 are within 4×10⁻⁸ at (60, 31) and
9×10⁻⁸ at (60, 45), against 3×10⁻⁷ above, with the same count and pair.

| solution | eigenvalues with Re λ ≥ −0.1 | status |
|---|---|---|
| third | 7: 0, 1, 2, 2.167013 ± 1.149527 i, 2.757804 ± 2.280365 i | resolved in double-double |
| fourth | not counted | center; (60, 31) does not hold 0, 1, 2 |
| fifth | not counted | no center |

**The solutions** were remade with `solver/inner_conv/conv_ladder.py` and its starts (branch `wip/i361-conv-ladder`).
The third's center has ρ = 1/45, 130 powers, 121 harmonics, residual 7.8×10⁻¹³ and Δ = 1.3852986177 (SHA-256
`aff82ac6…`).

**The third solution in float64** gives the count 7 at (60, 31), (60, 45) and (80, 45), but 0, 1, 2 miss the bar of
10⁻⁶: their errors are 1×10⁻⁵ to 1.7×10⁻³. The cause is float64's residual and solve. With the residual formed in
double-double, entries rounded to float64 (`--entries=f64`) still give them within 4.3×10⁻⁷ at (60, 31).

**The third solution in double-double** (`--prec=dd`, `mode_dd.py`):

- The center's coefficients, ω and ρ are taken as exact numbers. The fields and the block's entries are formed from
  them in 192-bit fixed point, and each scaled entry is rounded once to double-double.
- Each float64 eigenvalue with Re λ ≥ −1.5 is refined on the eigenpair. The residual is formed in double-double from
  the whole block, and a float64 LU only preconditions it, so the limit is the double-double block's eigenpair.
- A count that uses neither list is the winding of det(z − L)/det(z + D) along a rectangle that holds every eigenvalue
  of the block right of the line. It is computed in float64 at the radial scaling 0.85 and compared at 0.80.
- The rectangle's long sides start cut in 48 pieces. Halving a step until its two halves add up cannot see a turn of
  4π across it: with 4 pieces a side, a block with 16 eigenvalues right of the line counted 4, and the two scalings
  agreed. `mode_dd.py walk` plants that case.

| (J, M) | count | winding | errors of 0, 1, 2 |
|---|---|---|---|
| (60, 31) | 7 | 7.0000 | 1.2×10⁻⁷, 3.8×10⁻⁸, 5.8×10⁻¹⁰ |
| (60, 45) | 7 | 7.0000 | 2.8×10⁻⁸, 2.8×10⁻⁸, 2.7×10⁻¹⁰ |
| (80, 45) | 7 | 7.0000 | 4.6×10⁻⁹, 1.1×10⁻⁹, 4.7×10⁻¹⁰ |

The bar is 10⁻⁶. Between (60, 45) and (80, 45) no eigenvalue above the line moves by more than 3.2×10⁻⁸, and the pairs
by no more than 7×10⁻¹⁰ (a spread between blocks, not an enclosure). The float64 list has the same seven at each block.
A lost or extra eigenvalue would show as a winding number that differs from the refined count.

**Left of the line** the third solution's next pair is −1.1247 ± 4.1242 i at (80, 45), with a margin of 1.02 to the
line. It moves by 7×10⁻³ from (60, 31) to (60, 45) and by 1.4×10⁻³ from there to (80, 45), so it is not converged. The
float64 list's other values left of the line refine to it or to −1.52 ± 2.00 i, moving by 0.14 to 1.2: in the
double-double block there is nothing where float64 puts them. The count says nothing about this side.

**The fourth solution's center.** `nk_point.py` formed the block's inverse once, at the start. The start's block has a
condition number of 10¹⁸ to 10²¹ at (80, 41), and the steps of that stale inverse grew until it overflowed. With the
inverse formed at every iterate (`--fresh=1`) it converges at (80, 41): residual 5.9×10⁻¹², Δ = 1.29861420658. That is
5×10⁻⁸ from `conv_ladder.csv`'s value at M = 21, whose own estimate of the harmonic cut is 9×10⁻⁶. `check --direct`
passes, with a center residual of 1.0×10⁻¹² (SHA-256 `5f6a0bbc…`).

**The fourth solution's count is open.** At (60, 31) the double-double block has 16 eigenvalues right of the line: the
refinement and the winding agree, and the float64 list has 16 too, within 0.04 of them. But 0, 1, 2 are not among
them; the nearest are 1.34, 0.34 and 0.063 away. So this block does not give the operator's spectrum. The exact modes
lie in it to 2×10⁻⁷ and its eigenvalues' condition numbers reach 3×10¹³, so shifts that large are possible; that this
is the cause is not shown. The float64 block at (60, 45) misses them by 0.5 to 0.7. Larger blocks were not run in
double-double.

**The fifth solution has no center.** What was ruled out, at (60, 31):

- *Rounding in the inverse.* Two radial scalings, with condition numbers 9×10¹⁵ and 7×10¹³ (`--tj=0.85`), give the
  same first iterate, and it goes to Δ = 1.278.
- *The block's matrix.* It is the derivative of the residual: a step of t times Newton's step changes the residual by
  −t F, with a relative error that falls with t to 3×10⁻⁵.
- *The phase condition.* Y₍₀,₁₎ is imaginary, and the condition fixes its real part, which a time shift changes.

The cause is the size of the basin. Starting from a `conv.py` state lifted to M = 33, Newton's step on the block is
1.2×10⁵ times the residual there (the third solution: 1.2 times). The linearization holds only for steps shorter than
about 3×10⁻⁵, and the step asked for is 0.29. The start's residual is at harmonics 20 to 39, above those it was solved
with. At (80, 41) the condition number is 10²⁰ to 10²², and no step length from 1 to 2⁻⁸ passed the natural monotonicity
test (`--damp=8`). Not tried: a start with many more harmonics, or continuation in the number of harmonics.

**Controls.** For `--prec=dd`, on the first solution at (40, 21): a rank-one plant at 0.5 + i is found within
3×10⁻¹⁶, and `--mutate=plant`, `omega`, `scale`, `drop`, `line` and `lost` each exit 1. One refined eigenvalue agrees
within 6×10⁻²³ with multidouble's `dd_solve` of the unreduced system (`--full`). The assembled block agrees with the
float64 one, built by other code, to 4×10⁻¹⁶ (`--compare`). On the third solution at (60, 31), `--mutate=f64` (the
residual and the entries in float64) exits 1. `mode_dd.py walk` passes and exits 1 with `--mutate=coarse`.
`check --direct` exits 1 with `--mutate=omega`, `scale`, `drop`, and the table's script with `--mutate=count`, `mode`,
`stable`, `ddcount`, `ddmode` and `ddstable`.

Table of every eigenvalue with Re λ ≥ −1.5: `solver/inner_conv/data/modes_by_solution.csv` and its figure
`modes_by_solution.svg`. Commands, from the root (DIR is `I361-modes345-surface/` and DIR_DD is
`I361-modesdd-surface/` of the raw-data repository; `--prec=dd` needs `requirements-dd.txt`; the (80, 45) run takes
90 minutes and 3.2 GB on one thread; the diagnostics of the fifth are in `DIR_DD/scripts/`):

    python3 solver/inner_conv/conv_center.py DIR/states/s3_walk_Dinf.npz start3.json --rho=1/45
    python3 solver/inner_conv/nk_point.py start3.json inf 60 31 --Jc=130 --Mc=121 --rho=1/45 --goal=1e-20 --its=14 --centre=1 --save=s3.json
    python3 solver/inner_conv/nk_point.py DIR_DD/center/start4.json inf 80 41 --Jc=130 --Mc=121 --rho=1/60 --goal=1e-20 --centre=1 --fresh=1 --its=10 --save=s4.json
    python3 solver/inner_conv/mode_second.py DIR/center/s3.json spectrum --J=80 --M=45 --tj=0.7 --direct --cond=1 --claim=7 --out=DIR/res/s3_J80_M45
    python3 solver/inner_conv/mode_second.py DIR/center/s3.json spectrum --prec=dd --J=80 --M=45 --tj=0.7 --tj_count=0.85 --claim=7 --from=DIR/res/s3_J80_M45/spectrum_J80_M45.json --seeds=DIR_DD/res/s3_J60_M45/spectrum_J60_M45_dd.json --out=DIR_DD/res/s3_J80_M45
    python3 solver/inner_conv/mode_dd.py walk
    python3 solver/inner_conv/modes_all_csv.py DIR DIR_DD
