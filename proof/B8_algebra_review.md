# B8 bound algebra review (#364): `b8_alg`, `evaluate`, `lipschitz`, `build_dq`, read line by line

Claude (Anthropic) for Nathan Moinvaziri, 2026-12-24. Status words as in [AGENTS.md](../AGENTS.md).

## Verdict
(written last)

## 1. What each routine must guarantee (written from B_chain.md 13, 14 and B8_constants.md 1, 2, 3, 4, before the code was opened)

Setting. A region r has a box: X in [X_lo, X_hi] (X = 1 + |x| >= 1), theta = |x|/X in [th_lo, th_hi], on F also
rho = X^2/n <= rho_max(n_0). A bound is a finite sum B(X, theta, n) = sum_i c_i X^{a_i} theta^{b_i} n^{e_i} with
c_i >= 0. "Bounds f on r" means: for every n >= n_0 and every x in r, |f(x; n)| <= B(X(x), theta(x), n). The
routine names are those of the task text; the semantics are from the notes (B8_constants.md 3, "The bound algebra").

| routine | input | output | must satisfy |
|---|---|---|---|
| sum | B_f, B_g bounding f, g on r | B_f + B_g, terms with equal (b, e) merged into the larger X power a', the other coefficient times X_lo^{-(a'-a)} | B bounds f + g, and every merged term is >= the two it replaces on the box (needs X_lo >= 1 and a' >= a) |
| product | B_f, B_g | termwise product, exponents added | B bounds fg on r (needs c_i >= 0 on both sides) |
| `scale_lo` / `inv_lo` | a bound B and a lower bound L > 0 of a positive quantity | B/L, or 1/L | B/L bounds f/g when |f| <= B and g >= L on r for all n >= n_0 |
| `lower_one_minus` | upper bound U of |E| on r | 1 - U (a lower bound of 1 - \|E\|) | 1 - U <= 1 - \|E\| <= \|1 + E\| for every n >= n_0; sign checked > 0 before it is used |
| `qinv` | upper bound of \|E\| | 1/(1 - U) | \|(I + E)^{-1}\| <= 1/(1 - U) when U < 1 (B8_constants.md 3) |
| `_theta_far` (lower=True) | region F | lower end of theta on F | th_lo <= theta(x) for every x in F; on F theta is replaced by its bound at once, so th_hi = 1 for upper bounds and th_lo = x_F/(1 + x_F) = 0.952 for lower bounds |
| `lo_mono` | a lower bound of a quantity at n_0, in terms of the n-dependent terms | a lower bound valid for every n >= n_0 | L(n_0) <= true(x, n) for every n >= n_0: each term with e <= 0 may be replaced by its n = n_0 value only if it enters the lower bound with the sign that makes the replacement smaller |
| `term_sup` | one term c X^a theta^b n^e on r | sup over the box and over n >= n_0 | >= c X^a theta^b n^e at every point; X^a <= X_hi^a (a > 0), X_lo^a (a < 0); theta^b likewise; n^e <= n_0^e only if e <= 0. A term with e > 0 stops the run. On F with e < 0 the combination X^{a+2e} rho^{-e} with rho <= rho_max is used, and only if a + 2e is not growing without a bound |
| `from_desc` | a descriptor of a known quantity (Lemma W: p = sum p_{jm} eps^j x^m, m >= m_0, m - 2j <= w) | the bound theta^{m_0} X^w sum_j (sum_m \|p_{jm}\|) rho^j | \|p(x)\| <= bound for every x, n (Lemma W); each coefficient is the upper end of an arb ball of the modulus |
| `evaluate` | U = (R_V, R_S, R_beta, R_c) with constants h per band (and h_Sp) | P(h): the bound of T(U) per component and band, and the derivative bounds D_0(h) | for every U in K_h: sup \|T(U)\| <= P(h) (value) and sup \|x T(U)'\| <= D_0 (derivative); P(h) < h gives T(K_h) in K_h. It follows the formulas of B_chain.md 13.2, 13.3 and Lemma R (I1) to (I4) line for line |
| `lipschitz` | the same algebra with a perturbed input h + eta e_j | M_ij = (P_i(h + eta e_j) - P_i(h)) / eta, floored at 1e-50 | M_ij >= d P_i / d h_j on all of K_h, i.e. N(T(U) - T(U~)) <= M N(U - U~) for U, U~ in K_h. Needs: P_i convex in each h_j (a polynomial in h_j with non-negative coefficients), so secant at eta >= slope at 0; and every entry present (no dependence dropped). Floor: raising an entry is always safe |
| `build_dq` (with `b8_gain`) | the nodes of the algebra | forward-differentiated coefficients ell_{G,j}, ell_{g,j}, ell_{Fc,j} with the inverses' lower bounds held fixed | \|delta G(x)\| <= sum_j ell_{G,j}(x) \|v_j(x)\| for every pair of points of K_h at x in (1, x_*] and every x; the same for delta g_hat and delta F_c; holding the inverse lower bound fixed is safe because the lower bound is a constant of the region (B_chain.md 14, "Coefficients") |

What would be a fault, in one sentence each: a bound below a true value at some point of the region for some n >= n_0
(sum, product, quotient, sup); a lower bound above the true lower value (inverse, `lower_one_minus`, `lo_mono`); a
region box that does not contain the region (X_hi, th_lo); a secant that is below the slope (non-convexity, wrong
direction of eta); an entry of the Lipschitz matrix or of ell dropped.

Not yet checked at this point: the names and exact signatures in the code, and whether the code is what this table says.
