# Review of A_every_M.md: the zero at M = 9, and what still separates it from closing #360

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, an independent reading of
[A_every_M.md](A_every_M.md) at 3fa9736fb by an agent that did not write it. Status words as in
[AGENTS.md](../AGENTS.md). Code: `solver/inner_conv/every_m_second_look.py` (python-flint and mpmath; imports none of
the programs) and `every_m_review_faults.py` (planted faults). Data: `solver/inner_conv/data/every_m_review_*.csv`; raw
output in `I360-everyrev-sprite/`. No reviewed file was edited. None of my jumps is an enclosure.

## Verdict

**The chain stands, conditional as the note says; the mathematics has no error I could find.** Two statements of fact
are wrong (A_every_M:129, :51), one claim is stronger than shown (S as Theorem A's jump at M = 9), and one condition is
named and not used (Levinson). **The missing radius is a missing quantity, not a missing step**: the series of every
datum near a\* but a\* itself diverges, and DS(a\*) is nonsingular with an equilibrated condition number of 2×10¹⁹
(step 5). **#360 can close under "or the obstruction named", not under "a certified simple zero at M = 9"** (step 6).

| step | verdict | where |
|---|---|---|
| 1 chain | stands; Levinson not needed; u₁ below 1/(16K) and real data used, not listed | A_every_M:36–47 |
| 2 J_D | **gap**: S = 𝔐·J_D with 𝔐 invertible is lemma 6a's content, which M = 9 does not have | A_every_M:29–32 |
| 2 phase, charts | stands: one slice C₁ = 0; Y₍₀,±ν₎ = C_ν ∓ iB_ν both sides; three sign faults caught | A_every_M:31 |
| 3 code | stands; **wrong** `box --mutate=transcribe` exits 0; wording: `--require_inner`, `m9` bar, "both programs" | :18, :129 |
| 4 own M = 9 | stands: equations hold to 1.4×10⁻³⁷; S(a\*) = 2×10⁻⁴⁹; S at moved points 10⁻¹² to 10⁻⁷ | below |
| 5 radius | none from the certificate; three routes end at named inequalities | below |
| 6 issue | not closable as certified at M = 9; closable as obstruction named | below |

## 1. The chain, written before reading "The conditions"

C1 the program closes: x\* = (Y, c, ω) solves F = 0 in ℓ¹ at ρ = 5/128 with ‖I − A†DF‖ < 1. C2 Lemma M: its system is
Theorem A's model and a\* are the formal series' data. C3 H1 gives Z^±. C4 Watson: the series converges, so Z⁺ = Z⁻ =
y\*, **S(a\*) = 0**. C5 B4.P (Z^± holomorphic in a, uniform on a ray) and H1 for the doubled system: ∂ₐZ^± = W^± (Lemma
U). C6 DS(a\*)a′ = 0 gives g = W⁺ − W⁻ with f(u₁) = 0, so g ≡ 0 (Lemma C, u₁ ≤ 1/(16K)). C7 Ŵ converges (Theorem 2,
doubled); h is analytic in |u| < ρ. C8 k = (δY, δc, ω′) is in ker DF(x\*) with finite norm at ρ′ < ρ; Lemma R (injective
at ρ′ near ρ) gives k = 0, so a′ = 0. C9 DS(a\*) is nonsingular; S analytic, so a\* is isolated. Every one of mine is
among the note's six conditions or *proved* in its notes, except that **item 5 (Levinson, A_every_M:43) is not needed**
(it serves the D3 reading, as :43 says), and **u₁ below 1/(16K) and ρ (A_simple_zero:121) and real data, so that
Z⁻ = σZ⁺ (A_simple_zero:50), are used and not listed**. Stands.

## 2. Circular, or stronger than shown?

**Gap (A_every_M:29–32, A_simple_zero:59–61).** "S = 𝔐(a)·J_D with 𝔐 invertible" means 𝔐 = Π_D·Φ(ξ₁ ← u₁)·(𝒳; I) is
nonsingular: Φ the flow of the linear equation along y\*, 𝒳 the slaving of the slow part (Lemma C), Π_D the D-rows. That
is injectivity of g ↦ J_D(g)(ξ₁) on the real solutions, the "Simplicity" paragraph of lemma 6a (A_lemmas_M:708), proved
for M ≤ 7 over the box. At M = 9 there is no lemma 6a, and y⁺ is not shown to continue along the real axis to ξ₁ = 0.15
(the sector radius is not explicit). The theorem about S needs none of this; the sentence that S is Theorem A's jump
does. My check at u₁ = 0.008 (ξ = 0.089): the P-rows of DS, which are J_D, have σ_min/σ_max = 9×10⁻²³ against 8×10⁻²³
for all rows: nonsingular, not a proof.

```diff
-[A_simple_zero.md] §1 takes S(a) = f(u₁; a), the fast part of the jump at one small u₁, which is
-𝔐(a)·J_D for an invertible 𝔐(a): the same zero set, and the same Jacobian rank at a zero.
+[A_simple_zero.md] §1 takes S(a) = f(u₁; a), the fast part of the jump at one small u₁. For M ≤ 7 it is 𝔐(a)·J_D with 𝔐
+invertible (lemma 6a). For M = 9 that is not shown, and nothing here is said of J_D at a point ξ₁.
```

**Circularity: none.** §3 to §5 use y\* (certified), Watson and H1; the closing inequality enters once (at ρ′).
**Phase:** series row F_ω = Y₍₀,₁₎ + Y₍₀,₋₁₎ and S on ℝ^(M+1) are one slice, transversal as A = 2.72. **Charts:**
A_cut_second §2 gives A = −Im Y₍₀,₁₎, B_ν = −Im Y₍₀,ν₎, C_ν = Re Y₍₀,ν₎; A_lemmas_M §1 gives F_(±ν) = ∓iB_ν/2 + C_ν/2,
D₍₀,μ₎ = 2F_μ: the same numbers. My residual check (step 4) fixes the labels s = iμω; faults F6 to F8 (A, B, C with the
other sign) fail `old`. ω∞ = 2π/1.64389375 exactly (A_certify:858).

## 3. The comparison code (`every_m_compare.py`)

Reruns on `fine/` and `cut2/` of I360-everyM-dh610: **`old`, `box`, `m9`, `programs` (both forms) write CSVs byte for
byte equal to the stored ones; `every_m_fine.py` at M = 9 gives the stored row, program hash included** (44 s here, 93 s
there; `box` at the stored setting gives 4.8×10⁸, 2×10¹⁵ and 893, as quoted). The author's mutations
exit as claimed (`old` and `box` shift, sign, swap; `old` transcribe; `m9` plant, m7, shift, sign; `programs` shift: 1)
**except `box --mutate=transcribe`, exit 0**: the fault exists in `old` only (line 102). Ball arithmetic is sound:
`inside` uses certain comparisons, radii go through `.upper()`, CSV radii round up (`radius_zero`) or down
(`radius_unique`). A pass proves: ball ⊂ A(M)'s printed enclosure (`old`), ⊂ X_c (`box`).

My 19 faults (`every_m_review_faults.py`: exit 0 when every outcome is as predicted; `--mutate=baseline` exit 1):

| caught (exit ≠ 0) | blind (exit 0) |
|---|---|
| A, B or C with the other sign (F6–F8); Δ of another M (F10); radii /1000 (F11); ω moved 10⁻¹⁶ (F18); C₃ moved 10⁻⁹ (F16); `m9` fine bar (F12) | ball radius dropped (F1); ω radius ×W∞, fine setting (F2); r_min ×10¹⁵ without `--require_inner` (F3); chart tilt, Γ dropped (F4, F4b); typed inner width ×10¹⁰ (F5); ω moved 10⁻²⁴ (F19) |

**Blind spots.** (a) `box` enforces the inner inclusion at M ≤ 3 only (line 171); M = 5, 7 need `--require_inner`, which
no command in the note gives, and "all four balls inside" holds only with it. (b) The chart's tilt and Γ change nothing:
the centre equals p̂ to 7×10⁻⁴³ (M = 5) and 3×10⁻⁴⁹ (M = 7), so `box` is |data − p̂| < width. p̂ is a lateral zero, so
that is lateral and series zero agreeing to 43 and 49 digits; at M = 9 the stored selection agrees to 2.7×10⁻²⁴ only (a
Newton iterate, A_every_M:106). (c) The typed widths of `UNIQUE` are checked against no text. (d) `m9` pairs the fine
centre with the stored r_min (6.7×10⁻¹⁸), a loose gate. (e) "both programs" (A_every_M:18): only the second's ball is
tested against X_c; the first's ω alone.

```diff
-| planted truth M = 1, 3 | ... `box` and `old` `--mutate=shift, sign, swap, transcribe` | 0; 1 each |
+| planted truth M = 1, 3 | ... `old`: shift, sign, swap, transcribe; `box --require_inner`: shift, sign, swap | 0; 1 each |
-A zero of F in the series-norm ball of radius r_max (7.5×10⁻¹⁰ to 3.3×10⁻¹⁰) is unique.
+A zero of F in the series-norm ball of radius r_max (3.3×10⁻¹⁰ to 1.1×10⁻⁹, the table) is unique.
```

## 4. A second look at M = 9, own code

`sum`: the centre's series at five points inside its circle (|u| 0.01 to 0.039, three complex; radius 0.085, cut at
j = 130), every harmonic of P, V, C: **the z-form equations of A_lemmas_M §1 hold to 1.4×10⁻³⁷** (relative 10⁻⁴⁰ to the
terms, 10³ to 2×10⁴). Six faults (two other cut orders, ω×(1 + 10⁻¹²), a coefficient + 10⁻¹², tail cut at 60, c swapped)
give 4.6×10⁻¹⁶ to 77, exit 1. `recur`: my recursion of the (Y, Z, c) system from the ten data equals the stored Y_j to
6×10⁻⁴³ (j = 5), 1×10⁻³⁸ (10), 1×10⁻³¹ (20), 5×10⁻²⁸ (25): the j!2^j growth of a 10⁻⁴⁰ data error.

`jac`: Z⁺ from the truncated formal series (N = 125) at |u| = 0.004 on arg u = 1.67 (just past π/2), out to 0.008, then
the arc to the real axis; Δ = Z⁺ − σZ⁺ at u₁ = 0.008 (ξ = 0.089), 31 reals. Midpoints only, 400 bits: python-flint's
ball radii grow without bound along the path. Same J to 6 digits under other rs, K and step; linear to 5×10⁻⁷.

| quantity | value |
|---|---|
| \|S\| at the centre (the stored series' own error) | 2.1×10⁻⁴⁹ |
| \|S\| at A, ω, B₃ + 10⁻⁶ | 1.6×10⁻¹², 3.7×10⁻¹², 3.4×10⁻¹¹ |
| \|S\| at three random moves of norm 10⁻⁶ | 3.4×10⁻⁷, 1.0×10⁻⁷, 2.0×10⁻⁷ (10³⁷ to 10⁴² times S(a\*)) |
| \|S − DS·d\|/\|S\| | 5×10⁻⁶ to 2×10⁻⁵ at 10⁻⁶; 2×10⁻³ at relative move 10⁻⁴; 0.36 at 10⁻² |
| singular values of DS, rows and columns equilibrated | 2.46, 1.99, 2.2e-4, 2.0e-4, 2.1e-8, 1.9e-8, 1.7e-12, 5.9e-14, 1.8e-18, 1.1e-19 |

**S vanishes at a\* and at none of these points; DS(a\*) has rank 10.** The last four singular values are checked by
probes of size t = 10⁻¹⁶ along their singular vectors: the linear part of S(±t) equals σ to 1.5×10⁻⁹, with columns from
steps 10⁻²⁰ (40 digits) and 10⁻¹⁶ (80 digits) and with other integrator parameters. Controls, each exit 1: `jac
--mutate=dupcol` (Newton step singular), `floor`, `--only_s --mutate=shift` (S(centre) 3.7×10⁻¹² against 1.0×10⁻⁷),
`sign` (5.08). Errors: integration 10⁻⁴⁹; truncation of the central differences below 10⁻²⁵; the floor 10⁻²¹ of the
criterion was set after I saw the values. A third route to the same point: `hier.py`'s zero, 2.7×10⁻²⁴ away.

## 5. The missing radius

1. **Majorant of a ↦ Ŷ(a).** Fails at its first line: Ŷ(a) is not in ℓ¹_ρ for any a ≠ a\* near a\*, else a would be a
   zero of S. `recur` at B₃ + 10⁻⁶: Σ|ΔY_j|ρ^j is 3.2×10⁻³ (j = 10), 71 (20), 1.6×10⁶ (30), 1.7×10¹¹ (40), 4×10³⁰ (70),
   1.7×10⁵⁵ (100), 7×10⁷³ (120); at 10⁻¹² the same numbers over 10⁶. The map is linear in δ and Gevrey in j; it has a
   modulus on S⁻¹(0) only. A zero of S has a convergent series (Theorem 2) with no bound on its radius, so nothing puts
   it in the ball of 7.5×10⁻¹⁰ (A_every_M:51–55 says so).
2. **Bootstrap in the scale r** (‖Ŷ(a) − Y\*‖_r → |a − a\*| as r → 0, then NK at small r). It needs ‖DF_r(x\*)⁻¹‖
   bounded for r in (0, ρ]. The certificate gives r = ρ and, by Lemma R, ρ′ near ρ. I did not compute the inverse at
   small r; the divergence in 1 suggests it grows as r → 0.
3. **Newton–Kantorovich for S.** It needs σ ≤ σ_min(DS(a\*)) and L ≥ sup‖D²S‖ on a ball. The note has no size for σ
   (A_simple_zero:176, "no size") and L needs Z⁺ over a complex a-polydisc (B4.P, constants not explicit). Numerically
   (not enclosures; L from two points along each direction): σ̃ = 1.1×10⁻¹⁹, 1.8×10⁻¹⁸, 5.9×10⁻¹⁴, 1.7×10⁻¹², L̃ =
   2.5×10³, 4.3×10³, 2.8×10³, 8.6×10³, so the quadratic model's zero-free radius 2σ̃/L̃ is 9×10⁻²³, 8×10⁻²², 4×10⁻¹⁷,
   4×10⁻¹⁶ in response units, which are **3×10⁻¹⁹ (mostly B₉, B₇), 4×10⁻¹⁷ (ω), 1×10⁻¹² (C₉, C₇, ω), 4×10⁻¹¹ (A, B₃)
   in the data.** Theorem A(7)'s own inner half-widths are 10⁻³⁰ to 10⁻³³: the same anisotropy, and why a certified
   integration needs S to a relative 10⁻²⁰ at M = 9.

No short argument exists from what is certified. **What would give one:** explicit constants in H1 (a sector radius at
least ρ and a bound of Z^± on a complex a-ball), or a validated jump over a box of the data at the resolution above.

## 6. #360

The issue is done on "a certified simple zero at M = 7 (then 9) with the M = 5 run's controls and an independent review;
or the obstruction named". M = 7: Theorem A(7), certified, reviewed. M = 9: **certified** is the existence of a
convergent-series solution (two programs, the second reviewed, its §12 and §13 not; my residual check agrees); **simple
zero is conditional** on H1, H1 for the doubled system and B4.P, and has **no box**. Close under the second clause. The
closing comment must say: (1) at M = 9 a\* is isolated with no radius, and nothing excludes another zero of S; (2) H1,
H1 doubled and B4.P with parameters are used, not proved; (3) S is the fast part at one u₁, not Theorem A's J_D (step
2); (4) the identification with `hier.py`'s zero is numerical, 2.7×10⁻²⁴; (5) DS(a\*) is nonsingular to a relative
5×10⁻²⁰ in the equilibrated coordinates; (6) 44 odd M below 135 have no run.
