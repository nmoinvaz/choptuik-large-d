# Smooth solutions without an echo at every large D

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). Work in
progress of 2026-12-25; the notation is that of [NEW_MATH.md](NEW_MATH.md).

## The problem at the critical point

Near U = 0 put U = X/√n and let n → ∞. The limit equation is F²(2XF′ − F) = X²(F − 1). With ω = X²/4 and F = 1 + f:

  (T)  f_ω = f/(1 + f)² + (1 + f)/(4ω).

**Lemma 1.** For R large there is a solution f₊ of (T) on Ω₊ = {Im ω ≥ R} ∪ {Im ω ≥ 0, Re ω ≥ R} ∪ {Re ω − Im ω ≤ −2R}, the
last part continued through the negative axis, with |f₊| ≤ 1/(2|ω|); it is real for ω > R. It is the only solution on
ω > R that tends to 0. On the negative axis, ω ≤ −2R, its imaginary part is never 0.

*Proof.*
1. *Existence.* Write f = h/(4ω), h = −1 + e. Then e_ω = e + b(ω, e) with |b| ≤ C/|ω| and Lipschitz constant C/|ω| for |e|
   ≤ 1/2, C a number. Solve e(ω) = −∫ e^(ω − s) b(s, e(s)) ds from ω to +∞, along the horizontal line, after a piece in the
   direction 1 + i where Im ω < R. This path stays in Ω₊, |s| ≥ R on it, Re s grows, and |ds| ≤ √2 dRe s. So the right
   side is a contraction for R large, with |e| ≤ C′/R. It is real for real ω > R, where the path is real.
2. *Uniqueness.* The difference δ of two solutions that tend to 0 obeys δ_ω = (1 + o(1))δ, so it grows unless it is 0.
3. *Reflection.* (T) has real coefficients, so f₋(ω) = conj f₊(conj ω) is a solution on the mirror image Ω₋, real on the
   lower side of the cut ω > 0. Both exist on the negative axis ω ≤ −2R, and there f₋ − f₊ = −2i Im f₊. **So the
   difference of the two solutions is purely imaginary there. This fixes φ₀.**
4. *The formal series.* With x = −1/(4ω) = −1/X², (T) is F = 1 + xF²(F + 4xF_x). So F = Σ c_k x^k, c_0 = 1, c_k = Σ c_i c_j (4l
   + 1)c_l over i + j + l = k − 1. All c_k are positive and c_k ≥ (4k − 3)c_(k−1). So the series diverges for every x ≠ 0.
5. *The difference is not 0.* Let Im f₊ vanish at one point ω ≤ −2R. There f₋ = f₊, so f₋ = f₊ on the whole overlap, by
   uniqueness for (T). The two then form one analytic function for |ω| > 3R: on the cut both have the same real values.
   It tends to 0 at infinity, so it has a convergent series in 1/ω, which solves (T). That is the series of step 4,
   which diverges. ∎

*Numbers.* c_k ~ (s₀/π) 4^(k+5/4) Γ(k + 5/4) with s₀ = 0.132812924627520 (`no_echo_late.py`, Richardson's rule, not an
enclosure), and f₋ − f₊ = −2i s₀ Y^(5/2) e^(−Y²/4)(1 + O(1/Y²)) at X = iY.

## Test: the sign of S(n) at the integers

Forecast, written to `no_echo_late_forecast.csv` at 15:50 UTC before any S(n) was computed at these n: + for n = 0, 3 mod 4,
− for n = 1, 2 mod 4, from S(n) = −(2s₀/π) sin(πn/2 − π/4)(1 + O(n^(−1/2))) in the units of `no_echo_late.py`.
**Outcome 15:53: all 181 signs, n = 20 to 200, are as forecast** (`no_echo_late.csv`), and S(n)/forecast − 1 is between
−1.44/√n and 1.65/√n. *A first run failed at the largest n:* its extrapolation in j was of too low an order (two orders
disagreed). With order 40 instead of 24 they agree to 1e-14 at n = 200. The controls `--mutate=phase`, `sign` fail.
