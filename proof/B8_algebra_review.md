# B8 bound algebra review (#364): `b8_alg`, `evaluate`, `lipschitz`, `build_dq`, read line by line

Claude (Anthropic) for Nathan Moinvaziri, 2026-12-24. Status words as in [AGENTS.md](../AGENTS.md).

## Verdict
Nothing wrong was found in the routines. The tests are *numerical evidence* and the reading is not a proof; no
certificate changes its status. Each routine, with what was done:

| routine | verdict | basis |
|---|---|---|
| `b8_alg.py`: sums, merge, product, `mono`, `term_sup`, `bsup`, `from_desc`, `Q`, `qinv` | **holds** | read whole (section 2); 2799 draws an operation at 53 bits, 900 at 256, 0 below the true value; the smallest bound/true is 1 to 1e-60 (a tie) for single terms and sums and 1 + 6e-17 or more for the rest (attained); 9 of 9 controls exit 1 |
| `b8_alg.py`: `inv_lo`, `scale_lo` | **holds if** every lower bound given to them is positive | not checked in the code (a non-positive coefficient would give a negative or NaN bound). Audited: 40 and 2 calls in `evaluate` and `build_dq`, M = 1 and M = 3, all positive |
| `b8_alg.py`: `lo_mono`, `_theta_far(lower=True)`, `lower_one_minus` | **holds** | tested; `lower_one_minus` refuses 1 - s <= 0 |
| `b8m_lc.evaluate` | **holds** | every closure line equals Lemma R / B_chain 13 (section 4); a second implementation gives the certificate's S candidate, b candidate and G on L to 6 digits with the certificate's Lemma W discounts as input, and at most them with exact sums, M = 1 and M = 3 (section 5) |
| `b8m_lc.lipschitz`, `contraction_check` | **holds if** the majorant is convex in each h_j | the argument is in the code's docstring and B_chain 13.4; tested: the secants at eta = 1e-9, 1e-6, 1e-3 do not decrease with eta and agree to 9e-5 on the 98 entries above 1e-8; finite decreases of the inputs by up to 30% stay below the saved matrix in 3200 of 3200 rows; the floor and the weights are on the safe side |
| `b8m_lcj.build_dq`, `DQ` | **holds** | rules re-derived, body equal to `evaluate`'s; node secants equal their coefficients to 1e-6 at 715 points; a halved coefficient fails |
| M = 3 counts | **holds** | `absf` and `absw` come from `atoms_M`; no other literal is a harmonic count (section 6) |

A fault in any of them would have moved all three certificates (lemma LC at M = 1 and 3, (H8), J-arc). None is moved.

Findings that are not faults (reported, not repaired):
1. At the certified h the remainder-dependent terms of G1 (dD D^-1 (...), dA0 S, dB0 V) are 1e-26 to 1e-32 of the sum;
   rho2 is all of it (`--shares`). The closure numbers, which reviewers compared, therefore cannot see an error in those
   terms. They matter for the Lipschitz matrix, and there they are small or at the floor. A slip in them cannot move a
   quoted number by more than the share. I checked them by reading and at scaled h.
2. `inv_lo`, `scale_lo` do not check positivity. All current callers pass positive values.
3. The dummy `ell["L"] = 1e6` and `D.lo` on L are never used: `evaluate`'s 41 outputs are bit for bit the same at 1e6
   and 1e15 (h as certified and scaled by 1e20, 1e25, 1e30).
4. The b candidate on L has no phi_delta term (a radial path, not B8's Q_x with its arc); valid because the integrals
   are path independent, but B_chain.md 13.2 does not say it.
5. My forecast for the second implementation (0.15 to 1.0) was missed at Na (0.08 to 0.13): Lemma W's discounts, shown
   by `--lw` giving 1.0000000.
6. `b8m_bounds.py` 135 comment ("= |omega| for M = 1") is stale for M = 3, where `absw = M |omega|` is used.

## 1. What each routine must guarantee (written from B_chain.md 13, 14 and B8_constants.md 1, 2, 3, 4, before the code was opened)

Setting. A region r has a box: X in [X_lo, X_hi] (X = 1 + |x| >= 1), theta = |x|/X in [th_lo, th_hi], on F also
rho = X^2/n <= rho_max(n_0). A bound is a finite sum B(X, theta, n) = sum_i c_i X^{a_i} theta^{b_i} n^{e_i} with
c_i >= 0. "Bounds f on r" means: for every n >= n_0 and every x in r, |f(x; n)| <= B(X(x), theta(x), n). The
routine names are those of the task text; the semantics are from the notes (B8_constants.md 3, "The bound algebra").

| routine | input | output | must satisfy |
|---|---|---|---|
| sum | B_f, B_g bounding f, g on r | B_f + B_g, terms with equal (b, e) merged into the larger X power a', the other coefficient times X_lo^{-(a'-a)} | B bounds f + g, and every merged term is >= the two it replaces on the box (needs X_lo >= 1 and a' >= a) |
| product | B_f, B_g | termwise product, exponents added | B bounds fg on r (needs c_i >= 0 on both sides) |
| `scale_lo` / `inv_lo` | a bound B and a lower bound L > 0 of a positive quantity | B/L, or 1/L | B/L bounds f/g when \|f\| <= B and g >= L on r for all n >= n_0 |
| `lower_one_minus` | upper bound U of \|E\| on r | 1 - U (a lower bound of 1 - \|E\|) | 1 - U <= 1 - \|E\| <= \|1 + E\| for every n >= n_0; sign checked > 0 before it is used |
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

Reading facts used below. `up(x)` and `lo(x)` are `arb(arb(x).upper())` and `.lower()`: exact numbers (radius 0, tested)
on the rounded side. A bound is a dict region -> {(b, e): (a, c)}, the term c X^a theta^b n^e, c >= 0. Nothing in the
module subtracts, so there is no cancellation between terms or regions. The only subtraction is `1 - s` in
`lower_one_minus`, with s an upper bound. `b8m_lc.py` line 66 replaces `E.up`, `E.lo` by `arb(x)` while `BALL[0]` is set
(the Lipschitz secants), so there the routines compute the exact formula with balls, not an upper bound; the entries are
made upper bounds at the end (`.upper()`).

| function | guarantees | does it | on which assumption |
|---|---|---|---|
| `up`, `lo` | upper (lower) end, exact | yes (radius 0, tested at 53 and 256 bits) | none; replaced in ball mode, see above |
| `configure` | stores the boxes and n_0 | n/a | the box contains its region: X >= Xlo >= 1, X <= Xhi, theta in [thlo, thhi], rho = X^2/n <= rho for every n >= n_0, and n_0 <= every n. Not checked here. Read in `Geo` and `GeoLC`: the nine boxes are right (N0, Na, N1, L, Ac, Nb, Ra, Rb, F; Xlo, thlo rounded down, Xhi, thhi, rho rounded up; theta = r/(1 + r) increasing; F has thhi = 1, rho_max decreasing, Lemma D) |
| `_merge` | key (b, e) holds one term whose X-power is the larger of the two; the other coefficient times Xlo^(a0 - a) | yes: for a >= a0, c0 X^a0 = c0 X^a X^(a0 - a) <= c0 Xlo^(a0 - a) X^a, as X >= Xlo and the exponent is negative | Xlo >= 1 (all boxes) is needed only for the merge to be tighter, not for validity: the inequality holds for any Xlo > 0 with the true lower end. `Xlo` may be a ball containing the true lower end: its power is a ball whose upper end is still above the true value |
| `_theta_far` | upper (lower=False) or lower (True) value of theta^eT on F | yes: eT > 0: thhi^eT (upper), thlo^eT (lower); eT < 0: thlo^eT (upper), thhi^eT (lower); eT = 0: 1 | thlo is a lower end, thhi >= theta. `lower=True` with eT < 0 returns thhi^eT = 1: valid, loose |
| `B.mono` | the term c X^eX theta^eT rho^eR n^eN as one term per region | yes: a = eX + 2 eR, e = eN - eR (rho = X^2/n); on F theta^eT is folded into c by `_theta_far`, the key's b is 0 | c is taken as \|c\| (upper end); an eR != 0 on F makes e = eN - eR, which `term_sup` may refuse |
| `B.__add__` | termwise sum, merging equal keys | yes | as `_merge` |
| `B.__mul__` | product of two bounds, or a bound times \|scalar\| | yes: keys add, X-powers add, coefficients multiply, all >= 0 | none. A scalar of either sign is made \|s\| |
| `lo_mono` | a one-term lower bound c X^eX theta^eT n^eN: the lower end of c, theta folded on F with the lower value | yes, as a lower bound of the same monomial | the caller's inequality g >= c X^a theta^b n^e holds as a function on the region. c is not checked to be positive: `lo(c)` may be <= 0 and nothing refuses it (see `inv_lo`) |
| `term_sup` | sup over the box and n >= n_0 of one term, or None | yes. Near region: theta^b <= thhi^b (b >= 0) or thlo^b (b < 0 and thlo > 0, else None); X^a <= Xhi^a (a > 0) or Xlo^a; n^e <= n_0^e only for e <= 0 (e > 0: None). F: X^a n^e <= Xlo^a n_0^e if a, e <= 0, and <= Xlo^(a+2e) rho^(-e) if a + 2e <= 0 and e <= 0 (X^a n^e = X^(a+2e) rho^(-e)); both valid, the smaller is taken | the refusals: e > 0 anywhere; b < 0 with thlo = 0 (N0, R, Ra); a > 0 on F unless a + 2e <= 0; Xhi = None with a > 0 (a TypeError, not a refusal: it stops too). Tested: the e > 0 refusal is exercised by 2799 draws (section 3) |
| `bsup_r`, `bsup` | sum of the term sups; max over regions | yes; raises ValueError on a refusal | the sup of a sum is at most the sum of the sups (valid). `bsup` uses Python `max` on exact numbers (not in ball mode: there two overlapping balls may be returned in either order, both valid to 1e-69) |
| `inv_lo` | an upper bound of 1/g from a one-term lower bound of g: c -> up(1/c), exponents negated | yes if c > 0 | **no check that c > 0.** c <= 0 gives a negative or NaN coefficient; NaN fails closed (every later comparison is false), a negative c would pass `P < h`. All callers pass 1, 1/ell, a positive `lower_one_minus` or `lo_mono` of 1: audited at the certificate's constants (section 4, `b8_lc_probe.py audit`) |
| `scale_lo` | product of two one-term lower bounds, `lo(c1 c2)` | yes if c1, c2 >= 0 | same as `inv_lo` (a product of two lower bounds is a lower bound only if both are >= 0) |
| `Q.__add__` | v, d, d2 of f + g; the derivative parts are None if either is None | yes | the lower bound `lo` is dropped (a sum has none) |
| `Q.__mul__` | v, d = d_f v_g + v_f d_g, d2 = d2_f v_g + 2 d_f d_g + v_f d2_g for x d/dx | yes (derived by hand: x(fg)' = (xf')g + f(xg'); x(x ...)' once more) | a Q times a bare B or number multiplies d, d2 by it: right for a number, but a B that depends on x would lose its derivative. Audited: no Q is multiplied by a B in `evaluate` (section 4) |
| `const` | Q(c, 0, 0) | yes | none |
| `qinv` | v = 1/lo, d = d_g/lo^2, d2 = d2_g/lo^2 + 2 d_g^2/lo^3 for 1/g | yes: x(1/g)' = -(xg')/g^2, then x d/dx again | `g.lo` is a lower bound of \|g\| on the region for every n >= n_0 |
| `lower_one_minus` | per region the constant 1 - sup \|E\| | yes; raises if not positive | the bound bounds \|E\| for every n >= n_0 on the region |
| `from_desc` | theta^m0 X^w sum_j (sum_m c_jm theta_hi^(m - m0) Xlo^(m - 2j - w) rho^(j - jmin)) rho^jmin, with Lemma W's region discounts | yes: for m >= m0, theta^(m - m0) <= thhi^(m - m0); for m - 2j <= w, X^(m - 2j - w) <= Xlo^(...); for j >= jmin, rho^(j - jmin) <= rho_hi^(...). Needs rho <= rho_hi on every region (all nine boxes have it) | the table's c_jm are moduli (no `abs` here: `b8m_atoms.desc_table` takes `abs(cf).upper()`), m0 = min m, w = max(m - 2j) over the table (it does). For the x d/dx and (x d/dx)^2 tables: same support, factors m, m^2, so the same m0 and w are valid |

Cancellation between terms of different regions: none exists. Every region's dict is built and used on its own, and the
bound of a sum is the sum of the bounds.

Discrepancies and staleness found in reading (none changes a bound):
- `b8m_bounds.py` line 135 comment says ||diag(i mu omega)|| = |omega| for M = 1. At M = 3 `absw` is M|omega|
  (`b8_gain.atoms_M`): the code is right, the comment is for M = 1.
- `b8_alg.py` docstring says "thlo^b (b >= 0) or thhi^b" for lower bounds on F: the code does that too.

## 3. Planted truth for `b8_alg` (`solver/proof/b8_alg_check.py`, shares no line with `b8_alg.py`)

Random sums of c X^a theta^b rho^g n^e (own seeds; boxes drawn at random: two near regions, one far region with R(n) =
(k n/ln n)^(1/2), rho <= its value at n_0, ln n_0 in [20, 90]). The true value of each expression is computed in mpmath
at 60 digits at 18 radii per region (both ends, a geometric and a random set) for n = n_0, n_0^1.5, n_0^3, 10^6 n_0; for
the derivative bounds with complex x and 3-jet arithmetic (own class, itself checked against `mp.diff`). Two checks per
draw: the bound evaluated from its terms at each point is at least the true value (a lower bound: at most), and `bsup_r`
is at least the largest true value. `b8_alg_check.py --draws=2800 --procs=3`, then `--prec=256 --draws=900` (logs
`alg_check_53.log`, `alg_check_256.log`; ball precision 53 bits so that a wrong rounding direction shows).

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
attained, so the test has power (a rounding in the wrong direction fails it; control `uplo`). At 256 bits: 0 below truth
in 900 draws an operation, the smallest ratios 1 - 5e-61 or better. Refusals are cases the algebra cannot bound (e > 0,
a > 0 on F with a + 2e > 0, theta^b with b < 0 and theta_lo = 0, 1 - s <= 0), as the note says.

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

The first draft of the test failed to catch two of them (`exp1` raised the exponent, which is a valid, looser bound;
`qinvd`, because the draws were too small for the second-order term to show). Both controls were then made to bite
(`exp1` is now the lower exponent; Q draws are calibrated to sup|p| between 0.05 and 0.6 with aligned phases) and the
clean run repeated. The first run at 256 bits showed violations of 1e-39: the test's own n_0 was rounded to nearest at
40 digits, not down. Fixed in the test (n_0 is the integer part).

**What is not tested here:** the boxes themselves (that X, theta, rho of `GeoLC` contain their region: read in section
2, and the nine `ell` constants, which are inputs to everything below), and `b8m_atoms`' tables.

## 4. `evaluate`, `lipschitz`, `build_dq` read against B_chain.md 13 and Lemma R

Rows are the lines of the closure. "Equal" means the formula of the note, with every term, is the line of the code,
checked term by term (the differences dA, dB, dD by hand from A = (n-1)C^2 + C B - x^2 Omega - x^2 B, B = I - BC^-1 + C
Omega C^-1; the others against the note's text). The files are `b8m_lc.py` (lines 330 to 620) and `b8m_lcj.py` (lines
124 to 215).

| closure line (note) | code | result |
|---|---|---|
| bound of delta D = C^K R_C + R_C C^K + R_C^2 (13.3) | `dD = (cK*two + Rc)*Rc` | equal |
| lower bound of c, of D: 1/\|c\| <= 1/(\|c^K\|_lo - sup R_c); D_lo = D^K_lo (1 - sup dD/D^K_lo) | `c.lo`, `D.lo` (L: dummy, see below) | equal; the second is D^K_lo - sup dD |
| \|x D'\| <= 2\|x\|^2 + 2\|c\|\|x c'\| | `D.d` | equal |
| dB = (c R_b + R_c b^K) C^-1 + M^K C^-1 dC C^K-1 + dC Omega C^-1 + C^K Omega C^-1 dC C^K-1 | `AB`, `dB` | equal (C^-1 - C^K-1 = -C^-1 dC C^K-1) |
| dA = (n-1) dD + dC M^K + C(C R_b + R_c b^K) + x^2 dB | `AB`, `dA` | equal |
| G1 = (A^K)^-1 [dA0 S + dD D^-1 (A0 S + x^2 B0 V) + x^2 (dB0 V + B^K R_V) + rho2] | `G1` | equal (B0 V - B^K V^K = dB0 V + B^K R_V) |
| W2 = (xD)^-1 (C M_h S + x^2 M_h C^-1 Y), M_h = c R_beta^ | `W2` | equal |
| x g_S = Lambda G1 + x W2 | `xgS = iDK*AK*G1 + x*W2` | equal |
| g^ = [R_b(2 b^K + R_b)] + eps R_b H + b^K g3 + x q' R_S + q (Lambda G1 + x W2) + rho3 | `gbeta` | equal (g3 with delta Delta as in the note) |
| pass 1: derivative bounds D0 of the class from the equations (S: Lambda(R_S + G1) + x W2; b: g^ + (n-1) R_b; c: F_c; V: Omega R_S) | `RS_d`, `D0` | equal |
| S, off L: R_S = -G1 + int E (G1' + W2) ds, gain gamma of Lemma K 3 (`loc + gam*bsup(integ)`) | `cand[("S", r)]` | equal; the regions of P_x: (N0), (Ra, Na), (Ra, Rb, Nb), (Ra, Rb, F) |
| b: R_b = G/(n-1) - integral by parts: g(x)/(n-1) + (1/(n_0-1) + phi_delta) sup \|x g'\|/(n-1), on Q_x | `cand[("b", r)]`, `fac` | equal off L. On L `fac` has no phi_delta: the path is the straight ray from 0 at angle arg x, in the closed sector, with regions (N0, Na, L). The integrals do not depend on the path, so this is valid; B_chain.md 13.2 does not say it |
| c, V: d0 + sl sup(F_c/w), sl = 1/(2K+2) + phi_delta (1/(2K+2) on L, radial) | `cand[("c"/"V", r)]` | equal; integral of (1+s)^(2K+1) ds <= (1+r)^(2K+2)/(2K+2) against w1 |
| d0 = int_0^1 \|F_c\| ds/s + rho4 exactly | `d0`, `r4` | equal: pieces N0, Na, L with ((1+b)^K2 - (1+a)^K2)/K2; rho4's table gives n^(K+1-j)/m, valid because j >= K+1 (Lemma F; `atoms` removes the rest, not checked in `evaluate`) |
| 13.3 on L: dD/(x-1) <= (2\|c^K\| + \|R_c\|) sup \|R_c'\|; D~ lower bound (2-d/2)(1-gm) - sup; G2 = (A^K)^-1 D~^K D~^-1 (...) | `build_L` | equal; the value of rcp is sup_L F_c / (1 - d/2) |
| S on L: -G + E u(x') + int E G', \|E\| <= (\|x-1\|/\|s-1\|)^N_L; derivative \|Lambda u\| | `cand[("S","L")]`, `candSp` | equal |

**Dummy L entries.** `GeoLC.ell["L"] = 1e6` and `D.lo` on L are placeholders: |x^2 - 1| >= X^2/10^6 is false at x = 1.
The L-entries of the objects D^-1 and (D^K)^-1 are replaced by the L forms (`mixL`, `RS_d.t["L"]`).
`b8_lc_probe.py dummy` changes `ell["L"]` from 1e6 to 1e15 and compares the 41 outputs of `evaluate` bit for bit: 0
differ (h as certified; h x 1e20, 1e25, 1e30, where the remainder terms count: 0 differ). Control `--mutate=leak` (ell
of Na doubled in the second run) differs in 9: exit 1.

**`Q` times a number or a B, positivity.** `b8_lc_probe.py audit` wraps `inv_lo`, `scale_lo` and `Q.__mul__` while
`evaluate` and `build_dq` run at the certified constants: M = 1 (ln n 73.89) and M = 3 (arc, ln n 82, box `uniq`): 40
`inv_lo` and 2 `scale_lo` calls, every coefficient > 0; no Q is multiplied by a bare B.

### 4.1 `lipschitz`

- **That a secant of two ball runs bounds the slope over the set.** Each candidate is a sum of term sups of nonnegative
  power series in h_j, and inverses 1/(l0 - s(h_j)) with s increasing; so it is convex and nondecreasing in h_j and in
  every h, the partial derivative is largest at the corner h, and the secant over [h, h(1 + eta)] is at least the slope
  at h. In ball mode (`up`, `lo` are `arb(x)`) the two runs compute the exact formula, so their difference is the exact
  secant, not one with outward rounding noise. Where a `min` of two valid sups is taken (`term_sup` on F) the choice
  depends on exponents only, not on h, so the term stays linear in c. **Tested:** `b8_lc_probe.py conv` runs `lipschitz`
  at the certified h with eta = 1e-3 and 1e-9 (no floor); with the certified matrix (eta = 1e-6, floor 1e-50): of the 98
  entries above 1e-8, the secants never decrease as eta grows (0 violations in 1600 x 2 comparisons, allowing 1e-6
  relative and 1e-55 absolute), and the three agree to 9.2e-5 relative, so the certified eta is not far from the slope.
  Raw `conv_1e-3.json`, `conv_1e-9.json`.
- **Finite steps against the saved matrix.** `b8_lc_probe.py lipfd` lowers every input (40 values and derivative bounds)
  by a random relative amount u_j, up to 0.3, in 80 trials (seeds 1 and 2; dense and sparse), runs `evaluate` (SUMHYP,
  D0 fixed) and checks in each of the 40 rows that P_i(h) - P_i(h - u h) <= sum_j M_ij u_j for the certified matrix
  `b8m_lc_lip.json`: 0 of 3200 rows violate it (the largest ratio is 1.0000: linear entries are attained). With the
  matrix halved (`--mutate=halfM`): 186 of 400 rows violate it, exit 1.
- **The perturbed input.** Value columns raise h[comp][band] by 1 + eta, with `SUMHYP`: the ray band Ra carries h_N0 +
  h_Na, Rb carries h_Nb and the arc Ac carries h_Na, so that each target band is perturbed on its own and the sum bounds
  the max. Derivative columns add eta h' m on `CONTAINS[band]` (N0: N0, Ra; Na: Na, Ra, Ac; L: L; Nb: Nb, Rb; F: F).
  Both are right: the max of two nonnegative perturbations is at most their sum.
- **Rows with the own output.** The derivative of T(U) is A (own value output) + rest (x T_S' = Lambda T_S + Lambda G +
  x W, x T_b' = -(n-1) T_b + g^, x T_c' = F_c, x T_V' = Omega R_S), so its slope is A (slope of the value output) +
  slope of the rest. That is what `slopes` does (`A * sv + max(dr, 0)`); A carries the weight ratio w/m.
- **No entry left out.** 4 components x 5 bands x (value, derivative) = 40 rows and columns. The sets of inputs of each
  output are all present: every `evaluate` quantity that reads h or D0 is read through `wB`, `hyp_regions` or `Dinp`.
  The only dependence left out is the second-derivative class bound on L (B_chain 13.4 states it; the 41 x 41 matrix of
  P2b has the same Perron root). The kernel constants, d0 (computed inside `evaluate`, so in the slopes) and the lower
  bounds are inside or independent of h.
- **Floor.** Entries below 1e-50 are raised to 1e-50: raising an entry is always safe. The notes' remaining claim (no
  entry lowered, the entries above the floor equal to their unfloored values) is checked by `b8m_lc_liprep.py` (#894),
  not here.
- **`contraction_check`** finds the weights in float64 and recomputes theta in arb from the upper ends: safe whatever
  the float solve did. A non-positive weight vector falls back to ones.

### 4.2 `build_dq` and `DQ` (B_chain.md 14)

- `DQ` rules. Sum: v adds, g_j adds. Product: v_f v_g, g_j = g_f,j v_g + v_f g_g,j. Inverse: v = 1/lo, g_j = g_j / lo^2,
  the lower bound held fixed. These bound |f~ g~ - f g| <= |df| |g~| + |f| |dg| and |1/g~ - 1/g| <= |dg| / (|g| |g~|),
  with both points in K_h so that the same v and lo hold at both. Equal to B_chain.md 14 "Coefficients".
- The body repeats `evaluate.build` (`dD`, `AB`, `G1`, `G2`, `Fc`, `gb`) with `DQ` in place of `Q`: compared line by
  line, the same formula. The L forms: ddL = DQ(ddv, {cp: 2\|c^K\| + 2\|R_c\|}): delta(dD/(x-1)) = (dR_c/(x-1)) (2 c^K +
  R_c + R~_c) with \|dR_c/(x-1)\| <= sup_[1,x] \|v_c'\|: equal.
- `mixL` gives the L entries of v and of every g_j from the L forms, zero where the L form has no such dependence
  (right: on L the std form's entry is not the truth).
- **Tested:** `b8_lc_probe.py dq` perturbs h_j (j = S, V, b, c) by 1 + 1e-9 and compares v's secant with g_j h_j w at
  715 points of the bands N0, Na, Nb, F (to X = 1e12), L, for G, g^ and F_c at 110 digits: the coefficient is never more
  than 1% below the secant (0 of 715); halving g_S of G fails it (3 of 715 points, exit 1). Above X = 1e12 on F the
  secant of v is up to 1e24 times the coefficient. This is not a fault: summing merges terms of equal (b, e) into the
  larger X-power, which lifts a small b-dependent term by (X/21)^(a' - a) at large X in v, while g is built from the
  derivative terms alone. Node by node (`b8_lc_probe.py dqnodes`) every node's secant equals its coefficient to 1e-6,
  apart from the merged sums G (1.6e-5), qxgS (2.3e-6) and gb (1e24). v and g are each valid on their own: each
  satisfies its own inequality (|f| <= v, |df| <= sum g_j |v_j|), and a merge only enlarges either.

## 5. A second implementation of three closure lines (`solver/proof/b8_lc_second.py`)

Written from B8_constants.md 4 (Lemma R), 5 (Lemma K 3) and B_chain.md 13.2 to 13.4, with `evaluate` closed. It shares
with the certificate only inputs: the descriptor tables of the known series (`b8m_atoms.atoms`, `b8_gain.atoms_M`), the
constants h of the closing record, the kernel gains gamma_r and the ratio ell_r of each band (`kernel_lc`, `GeoLC`).
Every quantity is a float triple (|f|, |x f'|,
|x (x f')'|) at one point (|x|, n_0), mpmath at 40 digits, with its own sum, product and inverse rules; each region's supremum is the
maximum over about 60 radii. No line of `b8_alg`. The three lines, the ones with most terms: **(1)** G1 and the S
candidate loc + gamma integ (dA0, dD D^-1, dB0, B^K R_V, rho2; then W2 and x g_S for the derivative); **(2)** g^ and the
b candidate (g3, H, x q' R_S, q (Lambda G1 + x W2), rho3, and the derivative of all of it); **(3)** G = G1 + G2 on L
(13.3). 17 numbers per record.

**Forecast, written before the first run:** every number between 0.15 and 1.0 of the certificate's (the decoupling of X
and theta and Lemma W's discounts cost a factor 2 to 6, on the bands N0 and Na); F within 0.5 to 1.

**Result, exact sums |coef| n^-j |x|^m (record `second_M1.log`, `second_M3.log`; every number at most the certificate's:
0 above):**

| quantity | M = 1, ln n 73.89, cert | mine | ratio | M = 3, ln n 82 (arc, box uniq), cert | mine | ratio |
|---|---|---|---|---|---|---|
| S candidate, N0 | 3801.99 | 2576.45 | 0.678 | 25618.4 | 17368.0 | 0.678 |
| S candidate, Na | 50995.9 | 4234.47 | **0.083** | 505956 | 49495.2 | **0.098** |
| S candidate, Nb | 168038 | 114796 | 0.683 | 1.8467e6 | 1.1211e6 | 0.607 |
| S candidate, F | 3.9978e7 | 3.7422e7 | 0.936 | 1.8247e6 | 1.7240e6 | 0.945 |
| b candidate, N0 / Na / Nb / F | 21.48 / 37074 / 194604 / 4.080e6 | 15.07 / 4731 / 135119 / 3.878e6 | 0.702 / **0.128** / 0.694 / 0.950 | 46.80 / 255092 / 1.3365e6 / 1.4625e6 | 34.85 / 33271 / 898379 / 1.3845e6 | 0.745 / **0.130** / 0.672 / 0.947 |
| G on L, sup \|G\|/w | 2038.33 | 1911.81 | 0.938 | 23683.9 | 22292.7 | 0.941 |

Forecast scored: 14 of 17 inside it at each M; three (S, b, loc at Na) below it, at 0.08 to 0.13. The cause was found,
not assumed: the certificate's bound as a *function* of the point is Lemma W's, with the discounts X^(m - 2j - w) <=
Xlo^(m - 2j - w) per band, which are loose by (X/Xlo)^k at the top of the band Na (X from 1.05 to 2.5), and the closure
takes that function's supremum. `--lw` replaces my exact sums by Lemma W's band discounts (the certificate's own inputs)
and everything else stays mine:

| `--lw` (Lemma W discounts), ratio mine / certificate | M = 1 | M = 3 |
|---|---|---|
| all 12 numbers of N0, Na, Nb, and G on L | 1.0000000 (to the 12 digits printed, 0 differ by 1e-6) | 1.0000000 |
| the 4 numbers of F | 0.9367, 0.9512, 0.9503, 1.0000 | 0.9524, 0.9524, 0.9524, 1.0000 |

The F ratio 0.952381 = 20/21 = theta_lo of F: the certificate replaces theta by its lower end where it divides, I use
theta(x). So with the certificate's own function as input, my formulas for G1, W2, x g_S, g^ and G on L give the
certificate's sup to 6 digits in every band at both M. A missing or a wrong term of the size of the sum would show; only
a term below 1e-6 of its sum would not.

**How big the terms are, and what the numbers cannot see.** At the certified h the remainder-dependent terms of G1 are
tiny: dD D^-1 (...) is 3.7e-26 of G1 on Na, 1.3e-28 on Nb, 1.2e-28 on N0; rho2 is all the rest
(`b8_lc_second.py 1 73.89 --shares`; mutation `rho2` drops it: 14 of 17 values move, exit 1, M = 1 and M = 3). So the
closure at n_0 is a check of rho2, A^K, D^K and the kernel gains; the nonlinear terms enter only the Lipschitz matrix,
where their entries are the 1204 floored ones or small. To test them the run scales h by a factor (`--hscale`, every
band but F). At h x 1e20, with the remainder terms at 4e-6 of the sum, the 17 numbers still agree to 1e-5 (0 flagged);
at h x 1e25 mine is at most 1 + 1e-9 of the certificate's and at least 0.91; at 1e30 at least 0.19 (the certificate's
sup decouples X and theta in the remainder terms, a factor 5 on Na at 1e30). **Controls:** `--mutate=rho2` exit 1;
`--mutate=dD` (drop dD D^-1) and `--mutate=Gdrop` (drop G2 on L) at `--hscale=1e30`: 3 and 1 of 17 values move by more
than 1e-6, exit 1. G2 on L stays at 6e-5 of G even at h x 1e30, so the number cannot test it; it rests on the reading of
section 4.

The second implementation and `evaluate` share the descriptor tables and the gains (inputs), the constants h, and `ell`.
They do not share `b8_alg`, `known`, `build`, `build_L` or `gbeta`.

## 6. M-dependence

Which counts in these routines are harmonic counts written for M = 1, and what is right at M = 3 (odd harmonics O = {mu
odd, |mu| <= M}, M + 1 of them: 2 and 4; even harmonics E = {nu even, |nu| <= M + 1}, M + 2 of them: 3 and 5; operators
are |O| x |O|).

| count | where | M = 1 | right at M = 3 | the code |
|---|---|---|---|---|
| 4 absf d0 in R_V = [d 2F] + ... | `b8m_lc.py` 549, `b8m_bounds.py` 356 | \|2F\|_1 = 4 max\|F\| (F_{+1} = F_{-1}) | \|2F\|_1 = 2 sum_mu \|F_mu\| (4 terms) | right: `atoms_M` sets `absf = sum\|F\|/2`, so 4 absf = \|2F\|_1 (docstring of `b8_gain.atoms_M`; M = 3 closure reads it) |
| \|\|Omega\|\| = absw | `Om` in `known`, V candidate, Gamma_{V,S} = 2 absw n/(n-1) in `b8m_lcj.py` 357, `b8m3_lcj.py` 209 | \|omega\| | M \|omega\| (largest \|mu\|) | right: `atoms_M` `absw = M \|omega\|`. The comment at `b8m_bounds.py` 135 still says \|omega\|: stale, harmless |
| the 2 in 2\|c^K\| + \|R_c\|, `cK*2`, `rcp*4`, `rcpp*2`, `x2*2` | `evaluate`, `build_L`, `build_dq` | from (C^K R_C + R_C C^K + R_C^2) and the Leibniz rule | the same | not harmonic counts: operator-norm products \|\|[a f]\|\| <= \|a\|_1 \|f\|_1, valid for any M |
| the 1/2 in N_L = (n_0 - 1)(1 - c1 d/2)/2 - eta_L | `kernel_lc` | from x + 1 = 2 at x = 1 | the same | geometry. The resonance condition on the exponents at x = 1, which at M = 3 is a condition on four exponents, is checked by `b8m3_lc.py exponents` (not here) |
| 2 sqrt 2, ell, lN, 10^6 | `GeoLC` | geometry of the bands | the same | no harmonics. 10^6 is the dummy for L (section 4) |
| the sizes of A^K, D^K, Gamma, det, adj | `atoms_M` (`mult_op`, `det_adj`, `mat_mul`) | 2 x 2 | 4 x 4 | generic over `MF.harm(M)`, no literal. `Neta` = t1 + t2 + t3 + t4 is eta~ det; by hand: (n-1)Gamma + C B/x^2 - Omega - I + B C^-1 - C Omega C^-1 times det, with C^-1 det = adj and Omega C adj = det Omega: t3 + t4 = -det(Omega + I) - C Omega adj + B adj. Equal. (Written for any M) |
| the induced l1 norm of an operator as the largest column sum | `b8m_atoms.mdesc` | 2 columns | 4 columns | `desc_max` takes the termwise maximum over columns: at least the maximum of the column sums, so valid (loose) |

No literal count in `b8_alg.py`, `evaluate`, `lipschitz`, `build_dq` is wrong at M = 3. Three places count on the atoms:
`absf`, `absw`, and the shape of the tables. The closure at M = 3 (`b8m3_lc.py scan 82 --M=3 --box=uniq --outer=arc`, 18
s) closes with ratios 0.990, and the second implementation (section 5) agrees at M = 3 as at M = 1.

## 7. Not done

- The boxes themselves are read, not re-derived: that each box contains its band (section 2). The ratio ell = sup
  X^2/|x^2 - 1| of each band, which every divisor uses, is sampled in float64 (`b8_ell_check.py`, numerical evidence,
  exit 0, control `--mutate=ell` exit 1): N0 1.10526 (certificate 1.10526), Na 80.992 (83.051), Ac 81.000 (83.051), Nb 5
  (5), F 1.10526 (1.10526), ray 2.485 (2.828).
- `b8m_atoms` and `b8_gain.atoms_M` as a whole (read: `desc_table`, `mdesc`, `struct_vec`, `Neta`). The tables are
  inputs.
- The second implementation covers G1, W2, x g_S, g^ and G on L as values. Not covered: S on L (J, supGd, N_L, the
  derivative |x R_S'|), the c and V candidates, d0, `kernel_lc`'s gains (inputs), the second derivative bounds of c on
  L.
- The remainder-dependent terms (dD D^-1, dA0, dB0, G2) are below 1e-26 of the sums at n_0 (section 5), so no compared
  number tests them; the evidence for them is the reading (section 4), the scaled runs (h x 1e20 to 1e30) and the
  mutation controls.
- `lipschitz` at M = 3 was not rerun with other eta (M = 1 only).
- Lemma R itself (the identities) is checked elsewhere (`b8m_identities.py`).

## 8. Reproduce (from `solver/proof`; times from this machine, 8 cores, nice 10)

```
python3 b8_alg_check.py --draws=2800 --procs=3                  # 7 min, exit 0
python3 b8_alg_check.py --draws=900 --procs=3 --prec=256        # 3 min, exit 0
python3 b8_alg_check.py --draws=300 --mutate=NAME               # NAME in exp1 expn uplo dropkey norefuse thlo badmerge invlo qinvd: each exit 1
python3 b8_lc_second.py 1 73.89                                 # 25 s, exit 0; --mutate=rho2: exit 1; --hscale=1e20: exit 0
python3 b8_lc_second.py 1 73.89 --hscale=1e30 --mutate=dD       # exit 1 (and --mutate=Gdrop)
python3 b8m3_lc.py scan 82 --M=3 --box=uniq --outer=arc --out=lc3_82.jsonl      # 18 s
python3 b8_lc_second.py 3 82 --rec=lc3_82.jsonl --box=uniq      # exit 0
python3 b8_ell_check.py                                         # exit 0; --mutate=ell: exit 1
python3 b8_lc_probe.py audit b8m_lc_K4.log                      # exit 0; audit lc3_82.jsonl --M=3 --L0=82: exit 0
python3 b8_lc_probe.py dummy b8m_lc_K4.log [--hscale=1e30]      # exit 0; --mutate=leak: exit 1
python3 b8_lc_probe.py dq b8m_lc_K4.log                         # exit 0; --mutate=halfg: exit 1
python3 b8_lc_probe.py dqnodes b8m_lc_K4.log                    # exit 0
python3 b8_lc_probe.py conv b8m_lc_K4.log OUT.json --eta=1e-3   # 3 min each; compare with b8m_lc_lip.json (eta = 1e-6)
python3 b8_lc_probe.py lipfd b8m_lc_K4.log b8m_lc_lip.json --trials=40 --seed=1    # 3 min, exit 0; --mutate=halfM: exit 1
```
