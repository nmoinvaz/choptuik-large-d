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
(Committed before `b8_alg.py` was opened. Rows are not edited afterwards; section 2 reports where the code differs.)

## 2. `b8_alg.py` read whole (227 lines), one row a function

Reading facts used below. `up(x)` and `lo(x)` are `arb(arb(x).upper())` and `.lower()`: exact numbers (radius 0, tested) on the
rounded side. A bound is a dict region -> {(b, e): (a, c)}, the term c X^a theta^b n^e, c >= 0. Nothing in the module subtracts,
so there is no cancellation between terms or regions. The only subtraction is `1 - s` in `lower_one_minus`, with s an upper bound.
`b8m_lc.py` line 66 replaces `E.up`, `E.lo` by `arb(x)` while `BALL[0]` is set (the Lipschitz secants), so there the routines
compute the exact formula with balls, not an upper bound; the entries are made upper bounds at the end (`.upper()`).

| function | guarantees | does it | on which assumption |
|---|---|---|---|
| `up`, `lo` | upper (lower) end, exact | yes (radius 0, tested at 53 and 256 bits) | none; replaced in ball mode, see above |
| `configure` | stores the boxes and n_0 | n/a | the box contains its region: X >= Xlo >= 1, X <= Xhi, theta in [thlo, thhi], rho = X^2/n <= rho for every n >= n_0, and n_0 <= every n. Not checked here. Read in `Geo` and `GeoLC`: the nine boxes are right (N0, Na, N1, L, Ac, Nb, Ra, Rb, F; Xlo, thlo rounded down, Xhi, thhi, rho rounded up; theta = r/(1 + r) increasing; F has thhi = 1, rho_max decreasing, Lemma D) |
| `_merge` | key (b, e) holds one term whose X-power is the larger of the two; the other coefficient times Xlo^(a0 - a) | yes: for a >= a0, c0 X^a0 = c0 X^a X^(a0 - a) <= c0 Xlo^(a0 - a) X^a, as X >= Xlo and the exponent is negative | Xlo >= 1 (all boxes) is needed only for the merge to be tighter, not for validity: the inequality holds for any Xlo > 0 with the true lower end. `Xlo` may be a ball containing the true lower end: its power is a ball whose upper end is still above the true value |
| `_theta_far` | upper (lower=False) or lower (True) value of theta^eT on F | yes: eT > 0: thhi^eT (upper), thlo^eT (lower); eT < 0: thlo^eT (upper), thhi^eT (lower); eT = 0: 1 | thlo is a lower end, thhi >= theta. `lower=True` with eT < 0 returns thhi^eT = 1: valid, loose |
| `B.mono` | the term c X^eX theta^eT rho^eR n^eN as one term per region | yes: a = eX + 2 eR, e = eN - eR (rho = X^2/n); on F theta^eT is folded into c by `_theta_far`, the key's b is 0 | c is taken as |c| (upper end); an eR != 0 on F makes e = eN - eR, which `term_sup` may refuse |
| `B.__add__` | termwise sum, merging equal keys | yes | as `_merge` |
| `B.__mul__` | product of two bounds, or a bound times |scalar| | yes: keys add, X-powers add, coefficients multiply, all >= 0 | none. A scalar of either sign is made |s| |
| `lo_mono` | a one-term lower bound c X^eX theta^eT n^eN: the lower end of c, theta folded on F with the lower value | yes, as a lower bound of the same monomial | the caller's inequality g >= c X^a theta^b n^e holds as a function on the region. c is not checked to be positive: `lo(c)` may be <= 0 and nothing refuses it (see `inv_lo`) |
| `term_sup` | sup over the box and n >= n_0 of one term, or None | yes. Near region: theta^b <= thhi^b (b >= 0) or thlo^b (b < 0 and thlo > 0, else None); X^a <= Xhi^a (a > 0) or Xlo^a; n^e <= n_0^e only for e <= 0 (e > 0: None). F: X^a n^e <= Xlo^a n_0^e if a, e <= 0, and <= Xlo^(a+2e) rho^(-e) if a + 2e <= 0 and e <= 0 (X^a n^e = X^(a+2e) rho^(-e)); both valid, the smaller is taken | the refusals: e > 0 anywhere; b < 0 with thlo = 0 (N0, R, Ra); a > 0 on F unless a + 2e <= 0; Xhi = None with a > 0 (a TypeError, not a refusal: it stops too). Tested: the e > 0 refusal is exercised by 4000 draws (section 3) |
| `bsup_r`, `bsup` | sum of the term sups; max over regions | yes; raises ValueError on a refusal | the sup of a sum is at most the sum of the sups (valid). `bsup` uses Python `max` on exact numbers (not in ball mode: there two overlapping balls may be returned in either order, both valid to 1e-69) |
| `inv_lo` | an upper bound of 1/g from a one-term lower bound of g: c -> up(1/c), exponents negated | yes if c > 0 | **no check that c > 0.** c <= 0 gives a negative or NaN coefficient; NaN fails closed (every later comparison is false), a negative c would pass `P < h`. All callers pass 1, 1/ell, a positive `lower_one_minus` or `lo_mono` of 1: audited at the certificate's constants (section 4, `b8_lc_probe.py audit`) |
| `scale_lo` | product of two one-term lower bounds, `lo(c1 c2)` | yes if c1, c2 >= 0 | same as `inv_lo` (a product of two lower bounds is a lower bound only if both are >= 0) |
| `Q.__add__` | v, d, d2 of f + g; the derivative parts are None if either is None | yes | the lower bound `lo` is dropped (a sum has none) |
| `Q.__mul__` | v, d = d_f v_g + v_f d_g, d2 = d2_f v_g + 2 d_f d_g + v_f d2_g for x d/dx | yes (derived by hand: x(fg)' = (xf')g + f(xg'); x(x ...)' once more) | a Q times a bare B or number multiplies d, d2 by it: right for a number, but a B that depends on x would lose its derivative. Audited: no Q is multiplied by a B in `evaluate` (section 4) |
| `const` | Q(c, 0, 0) | yes | none |
| `qinv` | v = 1/lo, d = d_g/lo^2, d2 = d2_g/lo^2 + 2 d_g^2/lo^3 for 1/g | yes: x(1/g)' = -(xg')/g^2, then x d/dx again | `g.lo` is a lower bound of |g| on the region for every n >= n_0 |
| `lower_one_minus` | per region the constant 1 - sup |E| | yes; raises if not positive | the bound bounds |E| for every n >= n_0 on the region |
| `from_desc` | theta^m0 X^w sum_j (sum_m c_jm theta_hi^(m - m0) Xlo^(m - 2j - w) rho^(j - jmin)) rho^jmin, with Lemma W's region discounts | yes: for m >= m0, theta^(m - m0) <= thhi^(m - m0); for m - 2j <= w, X^(m - 2j - w) <= Xlo^(...); for j >= jmin, rho^(j - jmin) <= rho_hi^(...). Needs rho <= rho_hi on every region (all nine boxes have it) | the table's c_jm are moduli (no `abs` here: `b8m_atoms.desc_table` takes `abs(cf).upper()`), m0 = min m, w = max(m - 2j) over the table (it does). For the x d/dx and (x d/dx)^2 tables: same support, factors m, m^2, so the same m0 and w are valid |

Cancellation between terms of different regions: none exists. Every region's dict is built and used on its own, and the bound
of a sum is the sum of the bounds.

Discrepancies and staleness found in reading (none changes a bound):
- `b8m_bounds.py` line 135 comment says ||diag(i mu omega)|| = |omega| for M = 1. At M = 3 `absw` is M|omega|
  (`b8_gain.atoms_M`): the code is right, the comment is for M = 1.
- `b8_alg.py` docstring says "thlo^b (b >= 0) or thhi^b" for lower bounds on F: the code does that too.

## 3. Planted truth for `b8_alg` (`solver/proof/b8_alg_check.py`, shares no line with `b8_alg.py`)

Random sums of c X^a theta^b rho^g n^e (own seeds; boxes drawn at random: two near regions, one far region with
R(n) = (k n/ln n)^(1/2), rho <= its value at n_0, ln n_0 in [20, 90]). The true value of each expression is computed in
mpmath at 60 digits at 18 radii per region (both ends, a geometric and a random set) for n = n_0, n_0^1.5, n_0^3, 10^6 n_0;
for the derivative bounds with complex x and 3-jet arithmetic (own class, itself checked against `mp.diff`). Two
checks per draw: the bound evaluated from its terms at each point is at least the true value (a lower bound: at most), and
`bsup_r` is at least the largest true value. `b8_alg_check.py --draws=2800 --procs=3`, then `--prec=256 --draws=900`
(logs `alg_check_53.log`, `alg_check_256.log`; ball precision 53 bits so that a wrong rounding direction shows).

| operation (what is built) | draws | refused | below truth | smallest bound/true - 1 at 53 bits |
|---|---|---|---|---|
| mono (one term, sup) | 2799 | 55 | 0 | -3.1e-61 (a tie to the truth's 60 digits) |
| sum (merge of keys, 2 to 6 terms) | 2799 | 188 | 0 | -2.3e-61 (tie) |
| product, scalar | 2799 | 127 | 0 | 9.8e-17 |
| quotient: `lo_mono`, `inv_lo`, `scale_lo` | 2799 | 798 | 0 | 3.7e-5 |
| `lower_one_minus`, `qinv` (value) | 2799 | 145 | 0 | 1.3e-16 |
| `from_desc` (value, x f', x (x f')') | 2799 | 0 | 0 | 5.9e-17 |
| Q sum, product, `qinv` with derivatives (aligned phases in half the draws, where the bound is attained) | 2799 | 642 | 0 | 6.3e-17 |
| must refuse: n^e, e > 0, on a near region | 2799 | n/a | 0 not refused | n/a |

The valid draws (draws less refusals) are at least 2001 for every operation. A ratio of 1 + 1e-16 is a tie: the bound is
attained, so the test has power (a rounding in the wrong direction fails it; control `uplo`). At 256 bits: 0 below truth in
900 draws an operation, the smallest ratios 1 - 5e-61 or better. Refusals are cases the algebra cannot bound (e > 0, a > 0 on F
with a + 2e > 0, theta^b with b < 0 and theta_lo = 0, 1 - s <= 0), as the note says.

**Controls (each exits 1, 300 draws; logs `alg_ctl_*.log`):**

| `--mutate=` | what it does | exit |
|---|---|---|
| `exp1` | `mono`'s X exponent one too low | 1 |
| `expn` | `mono`'s n exponent one too low | 1 |
| `uplo` | every `up` is a `lo` | 1 |
| `dropkey` | a sum drops its second operand | 1 |
| `norefuse` | the refusal of n^e, e > 0, switched off | 1 |
| `thlo` | `_theta_far` ignores `lower=True` | 1 |
| `badmerge` | merges into the smaller exponent | 1 |
| `invlo` | `inv_lo` rounds down | 1 |
| `qinvd` | `qinv`'s d2 without the factor 2 | 1 |

The first draft of the test failed to catch two of them (`exp1` raised the exponent, which is a valid, looser bound; `qinvd`, because
the draws were too small for the second-order term to show). Both controls were then made to bite (`exp1` is now the lower
exponent; Q draws are calibrated to sup|p| between 0.05 and 0.6 with aligned phases) and the clean run repeated. The first run at 256 bits
showed violations of 1e-39: the test's own n_0 was rounded to nearest at 40 digits, not down. Fixed in the test (n_0 is the integer
part).

**What is not tested here:** the boxes themselves (that X, theta, rho of `GeoLC` contain their region: read in section 2, and the
nine `ell` constants, which are inputs to everything below), and `b8m_atoms`' tables.

