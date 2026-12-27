# L6, the first test: the level-k remainder of the nonlinear system (#361)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, 2026-12-27. Not reviewed. Status words as in
[AGENTS.md](../AGENTS.md). Code `solver/inner_conv/quadratic_remainder.py`. Notation of
[A_all_modes_energy.md](../proof/A_all_modes_energy.md) 1 to 4. Test of row L6 in
[THRESHOLD_THEOREM.md](THRESHOLD_THEOREM.md) 2. No claim that anything here is new; the loss of a derivative of
quasilinear hyperbolic flows is the usual one and its literature was not looked up.

## Verdict

1. **The test as worded fails in its letter.** The level-k remainder of the exact difference system has terms with k + 1
   derivatives of the perturbation for every k ≤ 4, in degrees 2 and 3. All have one form: c_b (e^γ − 1) times the
   principal operator, with γ = I δE the perturbation of log c. Nothing else carries k + 1 derivatives.
2. **It holds in its purpose.** Both equations carry the same multiplier, so the principal part is symmetric with the
   full c = c_b e^γ. The energy identity of energy 3 holds for the nonlinear solution w itself, and the integrals I and
   H are not the bad term (section 1). So boundedness of the flow on F_k near the orbit should follow as in energy 5
   with c for c_b (the multiplier bounds are open, section 5).
3. **It does not give C¹ on F_k.** The same term is not symmetric in the equation of z = w − w_lin, and at a base not in
   F_(k+1) it is γ_h P_(k+1)Ψ₀, which no estimate in F_k bounds (section 3). L6 as "C¹ on F_k with no loss" is not
   supported. What is: boundedness near the orbit; C¹ from F_(k+1) to F_k is the expected form (not shown here), the
   loss of [A_all_modes_shifts.md](../proof/A_all_modes_shifts.md) 3.
4. Every k: by the induction of section 4 (*proved* by hand from Lemma 1; *checked symbolically* for k ≤ 4).

## 1. What is tested

Π = Y, Ψ = e x Z, d = d/dx, d* = −(d/dx + n/x), P_k the alternating product of k factors, d first on type S, d* first on
type V. Π_τ + (x∂_x + 1)Π = −d*(cΨ), Ψ_τ + (x∂_x + 1)Ψ = d(cΠ), P = ½(Π² + Ψ²), E = H G, G = P + e₁uE(P − E), c = exp(I
E), I f = e∫₀^x y f dy, H f = (n − 1)∫₀¹ tⁿ f(tx) dt. Let (h, q) perturb (Π, Ψ) about (Π_b, Ψ_b), δE = E − E_b, γ = I
δE, c = c_b e^γ. The level-k equation of the perturbation has the right side F^Π_k = P^S_k(−d*(cΨ) + d*(c_bΨ_b)) and
F^Ψ_k = P^V_k(d(cΠ) − d(c_bΠ_b)). Its degree-1 part in (h, q, δE, γ) is the linearization, degrees 2 and 3 are the
remainder.

**The two integrals.** γ' = e x δE, so P_l γ = P_(l−1)(e x δE), l ≥ 1 (type S, exact on polynomials, l ≤ 5): I gains a
derivative, and γ has no derivative of the perturbation. H keeps the level, P_k H f = (n − 1)∫₀¹ t^(n+k)(P_k f)(tx) dt
(exact, k ≤ 5), so P_j δE = H_j P_j G has level j. The script gives H no gain: δE and γ enter as free jets e_j and g₀,
tied to (h, q) only by these rules. G is algebraic in the values, so P_j G holds jets of order at most j, with R₁ =
e₁u(P − 2E) of the full solution on the top jet of δE and (1 + e₁uE)Π on that of h (`E level`, j ≤ 5). An integral of a
product is a multiplier times a level-j quantity, never a level j + 1 one.

**Method.** Exact rational jets at x₀ = 11/10, n = 23/3 (sympy, QQ), degree 3, background jets that solve nothing;
F^Π_k, F^Ψ_k from the definitions for k = 0 to 4.

## 2. What holds for k ≤ 4

| check | result |
|---|---|
| F_k holds no jet of δE above order k, none of h or q above k + 1, no h in F^Π_k, no q in F^Ψ_k | all k ≤ 4 |
| the terms with q_(k+1) in F^Π_k (h_(k+1) in F^Ψ_k) | g₀^m times the jet, one in each degree 1, 2, 3 (F_k has 28, 54, 88, 134, 190 terms, k = 0 to 4) |
| F^Π_k + c P^V_(k+1) q − (−1)^k (k+1) c_x P^V_k q has no jet of q of order k or k + 1 (F^Ψ_k: h) | all k ≤ 4 |

The third row is the closure formula of energy 3 with the full c, to degree 3, so the coefficient (−1)^k (k+1) c_x on
the other field is exact for the nonlinear c. **The terms with k + 1 derivatives are exactly** −c_b(e^γ − 1)P^V_(k+1)q
in F^Π_k and +c_b(e^γ − 1)P^S_(k+1)h in F^Ψ_k. **Absorbed:** all of them, in the equation of w: with c_b they form the
symmetric pair c P^V_(k+1)q, c P^S_(k+1)h of energy 3, at the cost ∫(c_b e^γ)_x Π_kΨ_k, and (c_b e^γ)_x = c e x E is
bounded by sup E (Lemma P). **Not absorbed:** none there. The rest are multipliers a_(k+1,i)[c] (δE^(l), l ≤ k − i)
times P_i q, i ≤ k − 1, and e_k terms: bounded multipliers of level-k quantities, as in energy 4, with sup bounds from
Lemma P at k ≥ k₁.

Run from `solver/inner_conv`: `quadratic_remainder.py`, 3 s, 33 checks, exit 0, exact rationals. Controls, each exits 1:
`--mutate=asym` (the Ψ equation with c_b e^(2γ), a non-symmetric top-order term; 5 checks fail), `igain` (γ' = e x δE',
I without its gain; 5), `Ilevel` (P_l(If) = P_l(e x f); 1), `Rone` (R₁ = e₁u(P − E); 6).

## 3. What the test does not give

The test is about the equation of w. C¹ needs the equation of the remainder.

- **Along the linear flow.** Let w_lin solve the linear equation and z = w − w_lin. The equation of z holds F_lin(z) and
  Q(w), and Q(w) holds −c_b(e^γ − 1)P_(k+1)q with q = q_z + q_lin. The q_z part is the symmetric one. The q_lin part is
  γ(w) times P_(k+1)q_lin, with q_lin ∈ F_k only: not in L², so ‖z‖_(k) is not bounded by ‖Q(w)‖. The energy method
  gives ‖z‖_(k−1) ≲ ‖w‖²_(k).
- **At another base.** For a base w₀ and a perturbation h, with a free jet B of order k + 1 of Ψ₀ (`--base=rough`, exit
  0: one monomial of F^Π_k in each degree 1, 2, 3 carries B, always as g₀^m B), the degree-1 term is c_b γ_h P_(k+1)Ψ₀
  in DN(w₀)h. γ_h is smoother than h by one derivative, and P_(k+1)Ψ₀ ∉ L² for w₀ ∈ F_k ∖ F_(k+1). Integrating by parts
  moves the derivative to Π_k, that is to P_(k+1)h. So DN(w₀) is not bounded on F_k. This is the term, not a proof that
  the flow fails to be C¹.

## 4. Every k

**Claim** (*proved* by hand, from Lemma 1 and the two identities). F^Π_k = −c P^V_(k+1)q + (−1)^k (k+1) c_x P^V_k q +
Σ_(i≤k−1) a_i P_i q + Σ_(l≤k) b_l P_l δE, with a_i, b_l multipliers of the background and of (c, E, γ); F^Ψ_k the same
with h. *Argument.* (a) cΨ − c_bΨ_b = c q + (c − c_b)Ψ_b. By Lemma 1, P_k(−d*(cq)) = −c P_(k+1)q + (−1)^k (k+1) c_x P_k
q + Σ_(i<k) a_(k+1,i)[c] P_i q, with a_(k+1,i)[c] linear in c', …, c^(k+1−i) (the recursion is linear in the
multiplier). (b) c' = e x E c, so c^(m) is a polynomial in c and E^(l), l ≤ m − 1: the coefficient of P_i q holds
δE^(l), l ≤ k − i. (c) P_(k+1)((c − c_b)Ψ_b) = Σ (multiplier from Ψ_b) P_i(c − c_b), i ≤ k + 1, and P_(k+1)γ = P_k(e x
δE) holds P_l δE, l ≤ k. (d) P_l δE = H_l P_l G with P_l G = (1 + e₁uE)(Π P_l h + Ψ P_l q) + R₁ P_l δE + lower, by Lemma
1 for every l. ∎

## 5. What a proof of L6 would still need

1. **Restate L6.** Bounded on F_k near the orbit, and (to be shown) C¹ from F_(k+1) to F_k. L7 is then built
   with two norms (contraction in F_k, smoothness in F_(k+1)), as the shifts (S2) already need, and what comes out is
   not a Lipschitz graph over F_k.
2. The quantitative closure: the multipliers bounded by ‖w‖_(k) (Lemma P, k ≥ k₁), the flux condition sup c_b e^γ ≤ X
   (true for small ‖w‖), and 1 − H_kR₁ invertible with the full R₁ (energy 7, O3).
3. Whether the flow is C¹ F_k → F_k at the orbit is open here; the energy method gives F_k → F_(k−1). The estimates are
   on [0, X] and the shift family lands on [0, X₀] ([review](../proof/A_all_modes_shifts_review.md), finding 2).
**Proposed text for row L6 of THRESHOLD_THEOREM.md 2** (not edited here). Status: "plan, with a loss: the exact
difference system has the symmetric principal part c = c_b exp(γ), so the flow should be bounded on F_k near the orbit
(L6_REMAINDER.md 2); the remainder along the linear flow carries γ P_(k+1)q, so C¹ on F_k is not
supported; C¹ from F_(k+1) to F_k is to be shown". Smallest test: "done for k ≤ 4, `quadratic_remainder.py`".
