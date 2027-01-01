# Review of the appendix "Test fields at infinite dimension" (#1335), paper/math/main.tex at 9df0c88b9

Machine dh170-fedora, 2027-01-01 07:24 to 07:50 UTC. Branch `wip/i1335-apprev`, worktree `apprev`. No change to the
paper.

## Verdict

Every displayed equation of the appendix follows from Eqs. (6) to (9) at D = ∞, factors included, and the proofs of
Propositions shift and tensor hold as printed in substance. The exceptions 1, 1+iω and 2+iω are each needed and each
used, and none is missing. No error of mathematics was found. The text has 9 findings of wording: the heaviest is that
"analytic at the center" is not defined for the objects the proofs use, and that Proposition shift says "modes" for
solutions that the paper's own definition of a mode excludes.

## Findings, heaviest first

Lines are those of `paper/math/main.tex` at 9df0c88b9.

1. **"Analytic at the center" has no definition that reaches Theorem modes** (lines 240–244, 295–297, 442–443, 830,
   833; item 5). Line 830 defines it only for the pair (χ, Q) as "analytic at u = 0". That is pointwise in θ.
   `A_all_modes_disc.md` Theorem 1 needs h ∈ 𝒜(r) for some r > 0, that is coefficients h_{j,μ} with
   Σ|h_{j,μ}| r^j finite, and its section 1.3 gives the sufficient bound |h_{j,μ}| ≤ C(1+|μ|)^p r′^{-j} for every
   r′ < r. Analytic in u for each θ does not give it. Also Proposition shift speaks of "spherical modes ... that are
   analytic at the center" for every λ outside the exceptions. By line 240 a mode has a finite norm and is analytic up
   to ρ, and the disc note gives that only for Re λ > −0.1. The objects of the proposition for Re λ ≤ −0.1 are not
   modes. Corrected text, after line 244:

   > (`\cite{repo}` is a placeholder for however the paper cites the note.) > We call a function $h(u,\theta)$
   \emph{analytic at the center} if $h=\sum_j h_j(\theta)u^j$ with smooth $h_j$ and, > for some $r>0$, every $r'<r$ and
   every $k$, $\sup_\theta|\partial_\theta^kh_j|\le C_{k,r'}\,r'^{-j}$. Then $h$ is in > the space $\mathcal A(r')$ of
   Ref.~\cite{repo}, \file{A_all_modes_disc.md}. Such an $h$ with $\operatorname{Re} > \lambda>-0.1$ that solves the
   linearized equations is a mode, and is analytic up to $\rho$.

   Line 295: "The spherical *solutions* of rate λ ... that are analytic at the center". Line 833: "a spherical
   *solution* of real part ... that is analytic at the center. Its real part is above $-0.1$, so it has a finite norm
   and is a mode (...)". Line 830: "We call a mode analytic at the center if χ and Q are analytic at the center in this
   sense."

2. **Proposition shift does not say that the spherical side has odd harmonics** (line 295–297; item 3). Only the test
   field is said to have odd harmonics. The fields of the proof are y odd, f odd, a even, p odd, η even. An even
   spherical mode of rate λ is the odd one of rate λ − iω, and for it the exceptions are 1+iω, 1 and 2, not 2+iω.
   Read literally the statement is false at λ = 2 with even harmonics, and at λ = 2 + iω. Corrected text:
   "The spherical modes of rate λ with odd harmonics of a solution ... correspond one to one to the modes of rate λ−2
   of a test field on it that have odd harmonics and are analytic at the center."

3. **The abstract does not state the scope** (lines 50–51; item 5, and B.4 of `A_all_modes_vector_review.md`). "Decay
   there" has no stated place. The result is for D = ∞, fixed ℓ ≥ 2, the limit equations, and it is a bound on rates.
   Scalar type is not treated (Limits says so, the abstract does not). Corrected sentence:
   "From this we show that at infinite dimension, for every angular number $\ell\ge2$, the modes of tensor and vector
   type that are analytic at the center have real parts of the rate at most $-\ell$ and $1-\ell$, so they decay toward
   the singularity. We do not treat modes of scalar type, the region far outside the light cone, or the approach of
   generic data to the solution."

4. **The formula for ds omits the power** (line 796; item 1). On $(-t)^{-\nu}F(w,\theta)$ the derivative is
   $\ds=(ct)^{-1}(-\nu-\omega\dth-2w\partial_w)$ (script part F, F1; the printed form differs, F2). Every exception
   comes from the term ν: on the harmonic μ at w = 0 the operator is −(ν + iμω)/(ct). The printed formula is right only
   for ν = 0. Corrected text: "Since $\ds=(ct)^{-1}(-\nu-\omega\dth-2w\partial_w)$ on $(-t)^{-\nu}$ times a function of
   $w$ and $\theta$, and $c$ has no zero, $\ds$ keeps analyticity and adds $1$ to the power. At $w=0$ it acts on the
   harmonic $\mu$ as $-(\nu+i\mu\omega)/(ct)$: this is where the exceptions come from."

5. **The rate moves the other way** (line 833; item 3). $e^{i\theta}=(-t)^{-i\omega}$, so
   $(-t)^{-\lambda}h=(-t)^{-(\lambda-i\omega)}e^{i\theta}h$: the same function with odd harmonics has the rate λ − iω
   (script F3, F3b). The real part and the list of exceptions (symmetric mod 2iω) do not change. Also a mode need not
   have one parity: the equations keep the harmonics of each parity apart, so split it first. Corrected text: "Its even
   and odd harmonics do not mix, so each part is a mode of the same rate. Multiplying an even part by
   $e^{i\theta}=(-t)^{-i\omega}$ gives a mode with odd harmonics of the rate $\lambda-i\omega$, with the same real
   part." Line 245 says "changes" and needs no fix.

6. **Sources and status of Proposition tensor** (line 302, Checks table lines 479–481; item 5). The tag "certified"
   is earned by Theorem modes. The rest is proved by hand (shift, disc, the map of vector type), *checked symbolically*
   (the reduction of the two wave equations to the pair; repeated here, part C, at symbolic n and ℓ) and cited (the
   equations of Kodama and Ishibashi, brute force only for n = 3, ℓ = 2 in the tensor note; the vector equation
   M[Ω] is taken from `A_all_modes_vector.md` and was not re-derived here). The text and the table say none of this.
   After the statement, add: "The equations of tensor and vector type are those of Ref.~\cite{KodamaIshibashi2003},
   and their reduction to Eqs.~\eqref{eq:pair1}--\eqref{eq:pair2} is checked symbolically. The count is that of
   Theorem~\ref{th:modes}." The table row "Proposition tensor, tensor" has "none" as the second check; it can name
   `apprev_check.py` part C of the raw folder `I1335-apprev-dh170`, which shares no code with `mode_tensor.py` but
   takes the two wave operators from the notes. The citation key and the equation labels in the suggested sentence
   are placeholders; use the paper's own.

7. **One letter for two things** (lines 289 and 828–833; item 5). ε is the shift of s in Sec. II D and the 0 or 1 of
   the pair. Corrected text for line 288–289: "A shift $s\to s+s_0$ changes $u$ by $s_0/t^2=s_0\,(-t)^{-2}$". Also η and
   Q are used in the Chebyshev bound (lines 634–639) with other meanings; the scopes do not overlap, so no change is
   needed. The change of s to half of its Sec. II D value is stated, and it is right (script A6: c_s = ½y²c).

8. **"p = δy = 0" in the proof of one to one** (line 813). With p = η = 0 the variation δy = ds p − ηy is 0 too, and
   Eq. (onto) needs both p and δy. Write: "Equation~\eqref{eq:onto} below with $p=\eta=0$, so $\delta y=0$, then gives".

9. **The proof of "a test field gives a mode" gives a stronger reason than it needs** (line 811). The field a has
   even harmonics, so its equation at s = 0 is solvable when λ − 1 is no multiple of 2iω. The stronger condition "no
   multiple of iω" may be what the next paragraphs use; the proof should say which. Write: "because $\lambda-1$ is no
   multiple of $2i\omega$ (a has even harmonics); say where the stronger condition is used".

## Item by item

| item | result |
|---|---|
| 1 derive each equation | no finding on the equations; finding 4 on the printed ds |
| 2 exceptions | no finding; details below |
| 3 odd and even | findings 2 and 5; Theorem modes applies (below) |
| 4 vector type | no finding; details below |
| 5 words | findings 1, 3, 6, 7 |
| 6 numbers | no finding; details below |

**Item 1.** Script parts A, B, C, D (44 checks, exit 0). Derived from Eqs. (6) to (9) at e = 0 with y = dsΦ, ds = c⁻¹∂_t
at fixed r, s = r²/(2n):
- Y = (2T + ω∂θ)Φ/c and Z = 2Φ_u (A1, A2), y = Y/|t| (A3). The factor ½ comes from ∂_s|_t = (2/t²)∂_u.
- Φ_s − ds²Φ = −[Eq. (6) residual]/(ct²) (A4), so Eq. (6) is the first of Eq. (curve) and Eq. (7) is an identity for
  Z = 2Φ_u (A5).
- c_s = ½y²c from c_u = ¼Y²c (A6, A8), and [∂_s, ds] = −½y²ds (A7).
- Eq. (lin): p_s = ds δy − η ds y and η_s = yδy for p = ds f + ya, η = ds a + ½yf with a from the gauge equation (B1,
  B2, as polynomials in the jets of y, f, a up to order 7). So the gauge factor ½ is right (mutation `half` fails).
- δ₁, δ₂: ∂_sδ₁ = −½y²δ₁ − (ds y)δ₂ and ∂_sδ₂ = −½y²δ₂ − ½(ds y)δ₁ (B4, B5; mutation `sign` fails), f_s and a_s with
  zero errors (B6, B7), p = η = 0 gives f_s = −a ds y and a_s = −½f ds y (B8, B9), and ∂_s(ds v − f) = −½y²(ds v − f)
  (B10).
- Tensor and vector: the wave operator for ψ = r^ℓ(−t)^{−λ−ℓ}χ, at symbolic n and ℓ, with c_u = ½cE, b = 1 + e₁uE,
  equals −1/(cb) times the pair with the finite-e right side (C1, C1b). The vector operator of the note with Ω =
  r^{n+ℓ}(−t)^{−λ−ℓ}χ and K = 1 + e₁ − ℓ²ee₁ does the same (C3, C3b). At e → 0 the right sides are 2cχ_u and 2cχ_u + cEχ
  (C2, C4). Mutation `coef` fails.

**Item 2.** The classes at s = 0: y odd, f odd, a even, p odd, η even (ds keeps the class, c is even). The homogeneous
pair ds f = −ya, ds a = −½yf is solved by f = α e^{Φ/√2} + β e^{−Φ/√2}, a = −(α e^{+} − β e^{−})/√2 (B11). Then
sinh(Φ/√2) has odd harmonics and cosh even (F4).
- 1: a (even harmonics) at s = 0 has the resonance ν ≡ 0 mod 2iω, so λ−1 ∈ 2iωZ. It is the shift of t, and the mode is
  not the image of any test field. Used in "gives a mode".
- 1+iω: f odd with power ≡ iω mod 2iω is cosh(Φ/√2) times e^{iθ}-type power, a = −sinh/√2, a nonzero solution of the
  homogeneous pair. Used in "one to one" and "onto".
- 2+iω: the constant v has harmonic 0, so in the odd class its rate is iω mod 2iω, so λ − 2 ≡ iω. It is the kernel of
  v ↦ f, and the integral of f (ds v = f at s = 0) is solvable only if λ − 2 ≢ iω. Used in the last paragraph.
- None missing: the three operators met are the harmonics of ds on a (even), on (f, a) (the pair above) and on v (odd),
  and they give exactly these three classes. Rate 2 is not excepted: the field Φ itself is a test field of rate 0 with
  odd harmonics, and it is the image of the third mode. Rate 1 is excepted and rate 0 is not.

**Item 3.** Theorem modes applies. The spherical mode from Proposition shift for Re λ + ℓ + 2 > 2 has odd harmonics
(p odd, η even; the h of Theorem modes is the Y part), is analytic at the center, and has Re > −0.1, so by Theorem 1 of
the disc note it is in 𝒜(ρ) and is a mode. Theorem modes has rates 0, 1 and 2 only, modulo 2iω, and each with real part
at most 2. So none has real part above 2, and the exceptions (real parts ≤ 2) never arise. The conclusion
Re λ ≤ −ℓ is all the proof gives. Findings 2 and 5 are the wording.

**Item 4.** The map (χ, Q) → (Q, 2χ_u), λ → λ + 1 (D1, D2): the first vector equation is the second tensor equation, and
the second is 2∂_u of the first (uses ∂_uT = (T+1)∂_u and c_u = ½cE). The converse (D3): with χ = χ₀ + ½∫Q′du and G =
(λ+ℓ+ω∂θ+2T)χ − cχ′, ∂_uG = ½ × the second vector equation, and G(0) = 0 since c(0) = 1 and Tχ = 0 at u = 0. It needs λ
+ ℓ ∉ iωZ, which Re(λ + ℓ) > 0 gives. The kernel of the map is Q = 0, χ_u = 0, that is χ = e^{iμθ} at λ = −ℓ − iμω,
found by hand (D4 is not a machine check). It has Re λ = −ℓ and is not met by the converse, so the text need not say
anything about it. "1 − ℓ occurs": at λ + ℓ = 0 Eqs. (6) and (7) say that (Φ, Y) is a tensor pair, and its image (Y,
2Φ_u) = (Y, Z) is a nonzero vector pair at λ = 1 − ℓ, since Φ is not constant (by hand; the stored vector rows have rate
1−ℓ, table below).

**Item 6.** `solver/inner_conv/data/mode_tensor.csv` and `mode_vector.csv`, first solution, D = ∞, rightmost real part
(numerical evidence; the column change_M, the change of the rate when the truncation M grows, is at most 8.4e-9 in
these rows, and change_J at most 3.4e-11):

| ℓ | tensor, rightmost Re λ | statement −ℓ | vector, rightmost Re λ | statement 1−ℓ |
|---|---|---|---|---|
| 2 | −2.000000000 | −2 | −1.000000000 | −1 |
| 3 | −3.000000000 | −3 | −2.000000000 | −2 |
| 4 | −4.000000000 | −4 | −3.000000000 | −3 |
| 6 | −6.000000000 | −6 | −5.000000000 | −5 |
| 10 | −10.000000000 | −10 | −9.000000000 | −9 |

Both agree to the 9 digits stored (check tolerance 1e-8; mutation `rate` fails). The rightmost rows have Im 0 and Im ±ω
(ω = 3.822135905): tensor in the even class, vector in the even class (±ω) and the odd class (0). The second solution is
not part of the proposition: tensor −1.793 at ℓ = 2.

## What is not done

- The equations of Kodama and Ishibashi for tensor and vector type are not re-derived. The script starts from the wave
  operators as the notes print them (`A_all_modes_tensor.md` section 1, `A_all_modes_vector.md`).
- Analyticity in θ of the solutions of the ODEs in w (the uniform disc) is taken as the proof has it; finding 1 is about
  saying so.
- `mode_shift_check.py` and the table of the shift note were not rerun.
- No check of finite D.

## Commands

All from `/home/nathan/Source/out-apprev` with `nice -n 10`, the venv of `/home/nathan/Source/venv-1326s5`, one thread.
Output in the raw folder `I1335-apprev-dh170/r1`.

| command | exit | decisive line |
|---|---|---|
| `apprev_check.py all` | 0 | 44 ok, `FAILED: none` |
| `apprev_check.py all --mutate=half` | 1 | B1, B2, B4, B5 fail |
| `apprev_check.py all --mutate=sign` | 1 | B4 fails |
| `apprev_check.py all --mutate=coef` | 1 | C1, C1b, C3, C3b fail |
| `apprev_check.py all --mutate=rate` | 1 | E rows fail |
| `apprev_check.py all --mutate=nu` | 1 | F2 fails |
| `apprev_check.py all --mutate=plus` | 1 | F3b fails |

Run time about 1 minute in all (07:37 to 07:38 UTC, r1/start.txt and end.txt). No run took over 10 minutes, so there is
no forecast. The script needs no long double.

## Wrong things in the notes

- None found in the three notes (I did not read `A_all_modes_shift.md` for the sign of finding 5). `relations.csv`
  R039 is wrong in the exceptions, below.

## Relations

| id | verdict | reason |
|---|---|---|
| R039 | sharpened | "for λ other than 1 and 2" should be "other than 1, 1+iω, 2+iω modulo 2iω, with odd harmonics on both sides, analytic at the center". The rate 2 is not excepted. |
| R054 | confirmed | tensor rate = spherical rate − (2+ℓ); the stored first-solution rates meet it (table above) |
| R055 | confirmed | vector rate = spherical rate − (1+ℓ); same |
| new | none | |

## Proposed findings row

friction: the appendix of #1335 says modes and analytic at the center for objects that Theorem modes does not cover, and
leaves out odd harmonics on the spherical side. Nine wording findings, no error of mathematics; the equations,
exceptions and ℓ = 2 to 10 rates check (numerical evidence for the rates, checked symbolically for the equations).

## Proposed issue comment

Independent review of the appendix "Test fields at infinite dimension" (paper/math/main.tex at 9df0c88b9). Every
displayed equation follows from Eqs. (6) to (9) at D = ∞ (sympy, 44 checks, raw folder I1335-apprev-dh170, six mutations
fail). The exceptions 1, 1+iω, 2+iω are each needed and used. The tensor and vector rates at ℓ = 2, 3, 4, 6, 10 are −ℓ
and 1−ℓ for solution 1. Nine wording findings: (1) define "analytic at the center" so that it reaches Theorem modes, and
call the objects of Proposition shift solutions when Re λ ≤ −0.1; (2) say odd harmonics on the spherical side; (3) the
scope of the abstract; (4) ds on a field with power ν has the term −ν; (5) multiplying by e^{iθ} lowers the rate by iω;
(6) name the sources of Proposition tensor; (7) ε twice; (8) and (9) two small wordings.

## Commits

Branch `wip/i1335-apprev`: `REPORT_apprev.md` only, in the last commit. Raw folder: `I1335-apprev-dh170` in
choptuik-large-d-raw2 (script, logs, README).
