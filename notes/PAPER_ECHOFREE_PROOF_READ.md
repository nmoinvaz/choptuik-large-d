# Two steps of the echo-free proof, derived a second time

The text read is `paper/echofree/main.tex` at commit f86af7fc8. The seven sentences asked for below and the constant 1/6
of entry 6 are in the paper since commit 9ef876e9b.

Scope: Lemma 15 (`lem:inner`) with its remainder, at D = ∞; R_K in Appendix E with its bound and every use of it in the
proof of Theorem 5; Theorem 2's use of either; the case q = 1. Line numbers are those of `main.tex` at f86af7fc8. Read
as a referee who looks for an error: every inequality below was written out again from the printed equations.

## Verdict

- **Lemma 15 at D = ∞ (q = 1): correct.** So is the lemma for every 0 < q ≤ 1, with constants that do not depend on q.
- **R_K: definition, bound and all four uses are correct.** The constants depend on K and q₀ only, as the text says.
- **One printed constant is wrong, without consequence:** |ω| ≥ η²/5 does not hold on the pieces of length |ω|/4; 1/6
  does (entry 6).
- **Theorem 2 uses neither.** Appendix D stands before both and does not refer to them. Theorem 5 uses Theorem 2, not
  the reverse.
- **q = 1: correct**, with one sentence missing in Remark 13 (entry 22).
- Seven places need a sentence, because a step is used and not said (entries 6, 9, 10, 12, 18, 20, 22). None changes a
  statement.

Independence: I had read the two earlier reviews before starting. The derivations here are from the printed text and the
programs are new; they share python-flint and sympy with the earlier ones.

## A. Step 2 of Appendix E: R_K

1. **(E1) and (E2), l. 770-778. Correct.** (E1) follows from Eq. (7) with 1+f = (1+w)(1−ψ), for every κ and n (sympy,
   difference 0). Solving (E1) for the derivative gives f_ζ = (1+f)/(2ζz) + λz f/(2ζW), and its derivative in f is μ as
   printed (sympy, difference 0), because W − f W_f = c − ζ²f².

2. **Definition of R_K, l. 820-821. Correct.** Put f̂_K into (E1). The right side gives the powers λ^0 to λ^(1−K). On
   the left the coefficient of λ^(−m) contains only f_1 to f_m, so for m ≤ K−1 it is the same as for the full series,
   and it equals z²f_(m+1) by the recursion. So λ^0 to λ^(1−K) cancel.

3. **What is left, l. 822-826. Correct.** Only the left side has powers λ^(−l) with l ≥ K. It is cubic in f, so l ≤ 3K.
   Each f_l is a multiple of c, so f̂_K is, so W is, so the whole left side is c times something. Each f_l has at z = 0
   a pole of order at most 2l and no other pole, and zf_ζ does not raise it, so the coefficient of λ^(−l) is c Q_l(z)
   z^(−2l) with a polynomial Q_l. Checked exactly with q as a symbol for K = 1 to 4: the powers left are l = K to 3K and
   nothing else.

4. **|R_K| ≤ C|c|(λ|z|²)^(−K), l. 826. Correct.** Needs |z| bounded and λ|z|² ≥ 1. The first holds on the path for q ≥
   q₀ (|z| ≤ C/q). The second holds for large r, since λ|z|² ≥ |ω|/C and |ω| ≥ η²/6. The coefficients of Q_l are
   polynomials in q, bounded on [q₀, 1]. C depends on K and q₀.

5. **... ≤ C|c||ω|^(−K), l. 826. Correct.** Uses |ω| ≤ Cλ|z|², which is the other half of the two-sided bound of l. 818.

6. **The bounds of l. 815-818. One wrong constant, and a word is needed.**
   - "ω(ζ₀) = −η²/4 + i O(η³/r)" leaves out the real correction (1+q+q²)η⁴/(8r²). It is O(r^(4β−2)) and harmless.
   - "|ω| ≥ η²/5. This also holds on the pieces of length ¼|ω|" is **false on the first pieces**: from ω = −η²/4 a piece
     of length ¼|ω| to the right ends at |ω| = 3η²/16 = 0.1875η² < 0.2η². With 1/6 it is true everywhere. Nothing else
     uses the number.
   - "a bounded set on which ζ is continuous in κ too" is true, but κ → 0 needs a reason, because the two singular
     points ζ = 0 and ζ = −κ merge there. Reason: ω/L = [(1+κ) ln((ζ+κ)/(1+κ)) − ln ζ]/κ tends to ∞ when ζ → ∞, 0 or −κ,
     uniformly for 0 ≤ κ ≤ 1/q₀. (For ζ = κs with s bounded, |ln(1+1/s)|/κ exceeds every |ln κ|; for s → ∞ and ζ → 0 it
     is 1/ζ + ln ζ.) So a bounded ω/L keeps ζ and c away from 0 and ∞.
   - Replace l. 815 by "$\omega(\zeta_0)=-\frac{\eta^2}4+O(\eta^4/r^2)+\iu\,O(\eta^3/r)$", l. 818
     "$|\omega|\ge\frac15\eta^2$" by "$|\omega|\ge\frac16\eta^2$", and add after "too.": "Indeed $\omega/L\to\infty$
     when $\zeta\to\infty$, $0$ or $-\kappa$, uniformly for $0\le\kappa\le\frac1{q_0}$, also as $\kappa\to0$, where the
     last two points merge."

7. **f̂_K solves the equation in ω up to O(|ω|^(−K−1)), l. 827-828. Correct.** With R_K on the right of (E1) one gets
   f_ω = cf/W + c(1+f)/(λz²) + cR_K/(λz²W). Then |cR_K/(λz²W)| ≤ |c/W| · C|c||ω|^(−K)/(λ|z|²). At f̂_K, W/c = 1 + 2ζf̂_K
   + ζ²f̂_K²/c = 1 + O(1/|ω|), since f̂_K is a multiple of c.

8. **Weight of the far end, l. 829-830. Correct.** On the piece Re ω grows by at least |ω|/(4√2) = 0.177|ω|, and the
   term O(1/|s|) integrates to O(1) over a length ¼|ω|. So the weight is at most Ce^(−0.177|ω|) ≤ e^(−|ω|/8) for large
   |ω|. The path stays in Ω_1 (for f_1) or Ω_c (for f_c), and Re ω stays negative.

9. **g_ω = (1 + O(1/|ω|))g + O(|ω|^(−K−1)), l. 829. Correct but needs a word.** The coefficient is the mean of ∂(f_ω)/∂f
   = c(c − ζ²f²)/W² + c/(λz²) between f̂_K and f_c. It is 1 + O(1/|ω|) only if f_c itself is O(1/|ω|) and |c| is bounded
   below. The text says only that g is bounded. It is true: f = ph with |h| ≤ 3/2 and |p| ≤ 4/d by Lemma 11, and |ω| ≤
   CL ≤ CN on the path, so d ≥ |ω|/C. Add after "The same holds for $f_1$.": "Here $f_c$ and $f_1$ are $O(1/|\omega|)$
   on the pieces, because $f=ph$ with $|h|\le\frac32$ and $|p|\le4/d$ by Lemma~\ref{lem:koebe}, and $|\omega|\le CL\le
   CN$ there."

10. **First use: the rate of δ, l. 832. Correct but needs a word.** μ was defined for a small difference "to first
    order". δ is a finite difference, so its rate is the mean of μ over the segment from f_1 to f_c. That mean differs
    from μ(f̂_K) by O(|ω|^(−K−1)) per unit of ω, since ∂(μ/ω_ζ)/∂f = O(1) for |c| ≥ 1/C. Expanding μ(f̂_K) and cutting
    after l = K costs the same order, because the term l is O((λ|z|²)^(−l)) per unit of ω. The integral of |ω|^(−K−1) is
    O(η^(−2K)) along the axis and at most (πL)^(−K) on the upright part. For K = 0 it would fail; K ≥ 1 is understood.
    Replace "So the rate $\mu$ of $\delta=f_c-f_1$ is" by "The rate of $\delta=f_c-f_1$ is the mean of $\mu$ over the
    segment from $f_1$ to $f_c$. As $\partial\mu/\partial f=O(|\omega_\zeta|)$, it is".

11. **The integral and T_l, l. 833-837. Correct.** G_l z^(1−2l) has the powers z^(1−2l) to z^(−1). The last gives ρ_l ln
    z, the others z^(2−2l) to z^(−1). l = 1 gives 2 ln z only (G_1 = 2, checked). T_l is real on the real axis, so it
    contributes nothing at ω_t.

12. **Second use: (E4), l. 838-844. Correct but needs a word.** Signs and fractions recomputed: Im ω(ω_t) = πL; ½
    ln(z/ζ) gives −π/4 + ½ arg ζ₀; ρ ln z gives πρ/2. Sum: π((L+E)/2 − ¼) + B. The sum in the text has ρ cut at l = K,
    while E is the full sum. The rest is O(λ^(−K)), because E − L = 1 + (√(1+8q/λ) − 1)λ/(4q) is analytic in q/λ near 0,
    uniformly for q ≤ 1. That is below η^(−2K). Add after "$L+\frac\rho2=\frac{L+E}2$": ", where cutting $\rho$ after
    $l=K$ costs $O(\lambda^{-K})$".

13. **(E5), l. 845-849. Correct.** ω contributes r^(−i)η^(i+2), arg ζ₀ contributes r^(−i)η^i, and T_l contributes
    r^(−i)η^(i−2l+2), all with i odd, i ≥ 1. The pole order 2l − 1 of Lemma 14 is what excludes r^(+1). The remainder
    O(r^(−J)η^(J+2)) is uniform in q ≤ 1.

## B. Step 3 of Appendix E: Lemma 15

14. **The equation and f^ε, l. 851-863. Correct.** ω_v = v/(2ζc) and Ψ_f/ω_v = c/v² + c(c − ζ²f²)/W² = 1 + O(|f| +
    |v|^(−2)). For ε < 0 the conjugate of f_c at z = εv̄ solves (E6) at (v, ε). Every ω in question with |ω| ≥ 4M lies
    in Ω_1 (or its mirror image). |f^ε| ≤ 6/|ω| from Lemma 11 with d = |ω|, valid as |ω| ≤ 7r^(2β) is far below πλ/4.

15. **Item 1, sizes, l. 874-877. Correct.** Ψ = (1/v)[(1+f)/(2ζ) + v²f/(2ζW)] is 1/v times an analytic function of τ =
    εv, f and v²f. So the coefficient of ε^j is O(|v|^(j−1)), a polynomial in q of degree ≤ j, since q enters only as
    qτ. A derivative in f costs at most |v|². The term of S_i with j and φ_(i₁)…φ_(i_l), j + Σi_k = i, is O(|v|^(j−1+2l)
    · |v|^(i−j−2l)) = O(|v|^(i−1)). Per unit of ω (divide by |v|/2): O(|v|^(i−2)).

16. **Item 1, the integral, l. 877-881. Correct.** |ds| ≤ √2 dx and |s| ≥ M on the path, so the weight is at most exp(−x
    + √2Cx/M) ≤ e^(−x/2) once M ≥ 2√2C, where C is absolute because the rate contains φ_0 only. |s/ω| and |ω/s| are at
    most 1 + √2x/M. So the integral is O(|v|^(i−2)) for i − 2 of either sign. Uniqueness: a homogeneous solution grows
    like e^ω times a power along v > 0. Reality and the degree in q follow as stated.

17. **Item 2, F solves (E6) to order J, l. 882-884. Correct.** With b_i = |v|^(2−i)φ_i bounded, |v|Ψ at F is analytic
    and bounded in |τ| ≤ τ₀(J), with τ₀ independent of v and q. F_v equals the Taylor polynomial of Ψ below τ^J by the
    definition of the φ_i. Cauchy's estimate gives a remainder C|τ|^J in |v|Ψ, so C|ε|^J|v|^(J−1) in f_v and
    C|ε|^J|v|^(J−2) per unit of ω.

18. **Item 2, the integration of g, l. 884-890. Correct but needs a word.** Checked: |s| ≤ r^(2β) + 3r^(2β) + O(M), so
    |v| ≤ 4r^β(1+o(1)) ≤ 5r^β; |εv| ≤ 5r^(β−1) → 0; ω − v²/4 = O(r^(3β−1)) → 0 as β < 1/3; the end weight is at most
    e^(−3r^(2β)/2). The bound to be proved is not smaller than a fixed power of ε, so the end value is negligible. What
    is not said: the O(1/|ω|) in the rate contains the bound of F, whose constant depends on J, while v₀ and M were
    fixed before J. No harm is done: |F| ≤ (C₀ + Σ_(i≥1) C_i|τ|^i)|v|^(−2), and |τ| ≤ 5r^(β−1), so for r ≥ r(J) the
    constant is 2C₀, which does not depend on J. Add at the end of item 2: "For $r$ large against $J$ one has $|F|\le
    C|v|^{-2}$ with $C$ independent of $J$, so $M$ and $v_0$ do not depend on $J$."

19. **Uniformity.** The constants depend on J only. q enters through qεv and the polynomials of item 1, so every bound
    holds for 0 ≤ q ≤ 1, q = 1 included, as l. 768 says. K does not enter. At q = 1 one has c = ζ and nothing in the
    proof changes.

## C. The uses after Lemma 15

20. **Third use of R_K: joining, l. 914-919. Correct but needs a word.** That the φ̂_i solve the equations of the φ_i up
    to O(|v|^(i−2K−2)) is stated without a reason. It is R_K again: in v the error of f̂_K is cΣ_(l≥K) Q_l(εv)v^(−2l) ·
    c/(v²W) per unit of ω, and its coefficient of ε^i is O(|v|^(i−2K−2)). For i = 0 the equation of the difference is
    nonlinear; with the mean derivative it is linear with rate 1 + O(1/|ω|), and the same integral applies. The
    induction gains |v|^(−2K) in every term of S_i. μ_i: O(|v|^(j+1)) · |v|^(i−j−2K−2) = O(|v|^(i−2K−1)). (α_i+b_i)' =
    O(η^(i−2K−1)) is integrable to ∞ because i < 2K with i odd. Add after "per unit of $\omega$": ", since
    $R_K=c\sum_{l\ge K}Q_l(\varepsilon v)v^{-2l}$".

21. **Fourth use: choice of K and (E9), l. 921-927. Correct.** Order of choice: J, then β = 1/(2J+4) < 1/3, then K with
    2βK ≥ J+1, then r. No circle. η^(−2K) ≤ r^(−J−1), r^(−J)η^(J+2) = r^(½−J). One error is not listed: replacing α_i +
    b_i by γ_i costs r^(−i)η^(i−2K) ≤ η^(−2K), which needs J ≤ 2K and is covered. With J+1 for J there is at most one
    new term, γ_J r^(−J), which is itself O(r^(−J)). Step 5: doubling (E9) gives L+E+½ = 2j′ or 2j′+2 plus the sum, so
    "for either sign" is right; L+E+½ = 2m+4+o(1) gives j = m+2, and (13) follows.

   (E7), (E8) and the parity, l. 894-912, rest on Lemma 15 only. Checked: f_c(iεη) is the conjugate of f^(−ε)(iη). An
   error e in f changes μ_v by O(|v|e), so O(|ε|^J|v|^(J−1)); expanding Ψ_f itself leaves O(|ε|^J|v|^(J+1)), the larger
   one, which is what is printed. conj μ_i = −(−1)^i μ_i. All correct.

## D. The case q = 1

22. **Remark 13 and Theorem 5 at D = ∞. Correct but needs a word.**
    - (D2) holds at κ = 0 with a_3 = a_2 (sympy, difference 0). p = ζ/(2Lz²) → 0 as ζ → 0, as Step 3 needs.
    - Lemma 11 at κ = 0: there is no bottom line and N = ∞. For Re ω ≤ 0 it holds with d = |ω|: the disc misses the
      slit, and it misses the image of the slit in the top line because that image is farther away. So entry 9 holds.
    - A small half disc around ζ = 0 maps into Ω_c: ω ≈ L/ζ, with the sides ζ > 0 on the lower side of the slit and ζ <
      0 on the top line, x ≤ −X. Reflection makes f_c single-valued and bounded around ζ = 0, so analytic. "Real at ω_t"
      is therefore the right condition.
    - The solution bounded as ζ → 0+ is unique, because a difference grows like e^(λ/(2ζ)).
    - Step 7 is said to hold "with the same constants", but its bound |ζ+κ| ≥ κ/C is empty at κ = 0. It is not needed
      there: κ′ = κ = 0, ω′ = (L′/L)ω and a_i′ = (L/L′)a_i exactly. Add to the remark after "The rest holds with the
      same constants": "(in Step 7 now $\kappa'=\kappa=0$, $\omega'=\frac{L'}L\omega$ and $a_i'=\frac L{L'}a_i$, so its
      bound of $|\zeta+\kappa|$ is not needed)".
    - The bounds of Step 2 are continuous at q = 1: |ζ| and |c| on the path and pieces stay between 0.38 and 1.10 at r =
      20 for q = 0.99, 0.999 and 1.

## E. Numerical checks

New code, python-flint at 260 to 420 bits, integration in the stable direction (Re ω decreasing), a few minutes in all,
one process. These are numerical evidence, not bounds. The scripts are in the folder `I1326-echofree-proofread/` of
choptuik-large-d-raw2 (run `alg.py` first; it writes the file the others read).

| What | Case | Result |
|---|---|---|
| (E1), (E2), (D2), powers of R_K, degrees of P_l and G_l, ρ_l against E − L (`alg.py`, `d2.py`) | q symbolic, l and K to 4 | exact |
| Lemma 15: \|f^ε − Σ_(i<J) ε^i φ_i\| · \|ε\|^(−J)\|v\|^(2−J) (`lem15.py`) | q = 1 and 1/2, both signs of ε, 1/\|ε\| = 60, 120, 240, \|v\| = 8, 12, 16, arg v = 0, π/4, π/2, J = 1 to 5 | at most 1.43 at q = 1; changes by less than 5% between \|ε\| = 1/120 and 1/240 (values above 0.05) and does not grow with \|v\| |
| Control: φ_2 wrong by 0.1%, J = 5 (`angle_hi.py`) | q = 1, v = 8 on the real axis | the quotient grows: 0.48, 1.16, 14.6 |
| R_K: \|R_K\|\|ω\|^K/\|c\|, largest on the path (`outer.py`, `outer2.py`) | q = 1, r = 10, 20, 40 | 1.8, 5.7 to 6.0, 25 to 27, 138 to 150 for K = 1 to 4; no growth with r |
| \|f_c − f̂_K\|\|ω\|^(K+1) and the same for f_1, largest on the path to ω_t | q = 1, r = 20 and 40 | 0.54 to 0.57, 1.8 to 2.0, 8.8 to 10.2, 53 to 65 for K = 1 to 4 |
| (E4): exact angle minus the right side, times η^(2K) (`e4.py`) | q = 1, r = 40, η = 8 and 12 | 2.8 and 3.7; 29 and 34; 514 and 509; 1.1×10⁴ and 8.8×10³ for K = 1 to 4 |
| the same | q = 1/2, r = 40, η = 12 | 3.0, 28, 447, 8.8×10³ |
| (E8): remainder times r^J η^(−J−2) (`angle_hi.py`) | q = 1 and 1/2, r = 60 to 240, η = 8 to 12, J = 1, 3, 5, 7 | constant in r to 5%, at most 0.45. An even power of 1/r would show as growth |
| Joining: (α_i + b_i − γ_i) η^(2K−i), with γ_i from the printed g_1 and g_3 | q = 1 and 1/2, i = 1 and 3, K = 2, 3, 4, η = 8 to 16 | settles to a constant in every case, for example −159, −135, −126, −121, −119 (q = 1, i = 1, K = 2) |

Two faults were mine and are repaired: a wrap of the argument by 2π, and a wrong turn in the path of the first version
of `e4.py`, which gave nonsense. At r = 10, η = 8 the test of (E4) levels off near 0.03 to 0.04 for K ≥ 2; there η/r =
0.8 and the path comes within |ω| ≈ 7 of the tip, outside the range r^β ≤ η ≤ 2r^β with small η/r that the proof uses.

## F. Not verified

- Theorem 2 and Appendix D for κ > 0 are taken as given (Lemma 11, Steps 1 to 7). At κ = 0 I checked the changes listed
  in entry 22, not Appendix D as a whole.
- Lemma 14, item 3 (Briot and Bouquet) was read, not derived again. Its result (E3) was checked for the first four
  orders.
- Lemma 12 was read and its recursion rechecked; it is used at η₀ and is outside this scope.
- No constant C was bounded. The proof does not need it, and the theorem claims none.
- Step 6 (degree of g_i) was read only as far as Lemma 15 enters it.

## G. Text for Computations and checks

With the seven sentences in place, l. 452-455 of the paper can read: "The proof was read at $D=\infty$ and for every
$q$. The bounds of $R_K$ and of the remainder in Lemma~\ref{lem:inner} were derived a second time, and both were
compared with numerical solutions at $D=\infty$ and at $q=\frac12$." The sentence that these steps "were only outlined
when read" is then no longer true and goes.
