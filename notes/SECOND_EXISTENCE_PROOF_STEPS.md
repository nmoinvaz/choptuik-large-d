# SECOND_EXISTENCE_PROOF_STEPS: the steps of an existence proof for solution 2 at D = 4, one by one (#1326)

Branch wip/i1326-exgaps, made from main at ace521497. It follows [SECOND_EXISTENCE_D4.md](SECOND_EXISTENCE_D4.md) (the
note) and [SECOND_EXISTENCE_D4_review.md](SECOND_EXISTENCE_D4_review.md) (the review). The method is Hernanz's
(technical report, 22 December 2026, not refereed, not in this repository); its equations are read here through
[proof/EXISTENCE_CONE.md](../proof/EXISTENCE_CONE.md), which has them for solution 1. Times are UTC. The large matrix
step (n_c = 500) is another task (branch wip/i1326-exmat) and is not repeated here.

Each step is given as statement, hypotheses, proof, what the computer must supply and status. The status words are those
of AGENTS.md. A step that fails is marked **fails**, with the reason.

## 1. Verdict

| step | statement | status | what is missing |
|---|---|---|---|
| 1 | a fixed point of the flow with its period is a smooth DSS spacetime with a regular center, past cone included | *proved* (by hand, identities *checked symbolically*), *conditional* on H1 (and the named H2 to H4, which are proved or automatic) | H1 holds on the stored orbit, c₁ ≥ 0.5648, ball arithmetic (3.7); for the fixed point it needs a Lipschitz constant of ĉ from step 6 |
| 2 | the flow exists and is analytic, the periodic extension is smooth | *proved* (Picard in a scale of spaces) | none |
| 5 | Lemma 3 (comparison flow) and B̄ = DN | Lemma 3 *proved*; B̄ = DN *checked symbolically* | the run of `cone_tail.py` is float64 with a proved margin; `Shells.bound` has a margin *proved* from library guarantees (section 9), and is not interval arithmetic |
| 6 | bounds along true trajectories near the stored one | *conditional* (argument complete, its run is not rigorous) | rigorous run; L on E_η_m; L is 10⁴ times that of solution 1 at 35 groups |
| 7 | matrix of the linearized flow, entrywise error bounds | **fails** as coded: one term of the composition bound is dropped (`cone_linear.py`) | recursion of section 6 (*checked* on planted data), time interpolation of B, float64 entries |
| 8 | inverse of the shooting operator | *proved* for given Z₁, S, ε, K₂; these are *numerical evidence* | Z₁ above k₁ and S not supplied |
| K₂ | change-of-T part of K₂ | formula *proved*; b and x̄_tt enclosed (7.1, *conditional* on the ray reading of Lemma 2 and 3); L on E_η_m not; with the enclosed b the closing test **fails** (23 at 140 groups, 2.71 at 280) | a tighter b (≤ 4.8×10³ at 140 groups, ≤ 7.4×10⁴ at 280): the chain u2 of 7.2 gives 1.54×10⁴, which passes at 280 groups (by 3.6) and not at 140; L on E_η_m |
| rounding | directed rounding for `cone_tail.py` | *proved* margin 3.84×10⁻¹¹ against 10⁻⁹ for B̄; *proved* for the float lines of `Shells.bound` of `cone_defect.py` given the library guarantees stated (section 9) | a ball-arithmetic version of `Shells.bound`, if the guarantees are not accepted |

The long list is the same as the review's: no claim of existence is made. What is new is where each gap is, what closes
it, and three findings: step 7's code drops a term; with an estimated b the closing test survives the change-of-T part
of K₂ at 140 groups by a factor of 1.66 only; and with the enclosed b (7.1) it fails, by a factor of 23 at 140 groups
and 2.71 at 280.

Programs of this branch (each has a `--mutate=` control that exits 1):

| program | checks | mutations |
|---|---|---|
| `solver/rt/exgaps_step1.py` | step 1: constraint propagation, center series, cone dictionary | mass, flow, dict, ric, e5, e4 |
| `solver/rt/exgaps_bbar.py` | step 5: `cone_tail.terms` is DN, B̄ its absolute value | sign, drop, skap, table, bar, ref, cd |
| `solver/rt/exgaps_round.py` | rounding: margin of `cone_tail.py` | up, cumsum, exact32, const, lowprec |
| `solver/rt/exgaps_tpart.py` | K₂: change-of-T part | sign, nox, dist, bern |
| `solver/rt/exgaps_compose.py` | step 7: composition bound on planted data; the gauge identity of Lemma 3 | first, swap, drift, gauge |
| `solver/rt/exrig_h1.py` | 3.7: enclosure of c₁ = 1 + sĉ from below on the stored orbit | noone, shift, err, coarse |
| `solver/rt/exrig_shells.py` | 9: margin of the float lines of `Shells.bound` on planted data | f32, nog, nolip |
| `solver/rt/exrig_tpart.py` | 7.1: enclosures of b and x̄_tt, the K₂ table with them | coef, nocosh, notau |
| `solver/rt/exb_split.py` | 7.2: B̄ link by link (certified, float), the true norms, the chain u2 | rec, sign, ubad, feas |
| `solver/rt/exb_identity.py` | 7.2: the identity of the chain u2, symbolically | source, sign |
| `solver/rt/exb_close.py` | 7.2: the closing table for both chains, true-norm checks | chain, low |
| `solver/rt/exb_round.py` | 7.2: `exgaps_round.py` with the chain u2 | up, cumsum, exact32, const, lowprec |
| `solver/rt/exrig_pivots.py`, `exrig_e5.py` | 3.4: the stages and the parity of the center series at all orders | e1, e2, e3; e3, e5, swap |
| `solver/rt/exrig_interp.py` | 6.1: the interpolation lemma on planted data, and the float64 orbit | noexp, nodes |

## 2. Conventions

The flow is x_σ = ∂_s((1−s)x) + N(x) for x = (q, W), s ∈ [0, 1], s = 0 the center and s = 1 the past cone of the
accumulation point. The echo is x(σ+T) = J x(σ), J = diag(−1, +1), T = 1.3044723718…. The field is called w = εφ_u here.
It is the function Z of the cone functions, and it is not the W of the flow (W = 2E, E = c_s, c = ln Ω).

Light-ray fields are scale-free: with ε = e^(−σ), u = −ε and v = u(1−s), Ψ = εφ_v, R = r/ε, A = R_s, E = c_s, M = m/ε, N
= 1 − 2M/R. The field equations, in ds² = −Ω² du dv + r² dΩ₂ and R_ab = 2 ∂_aφ ∂_bφ:

| id | equation |
|---|---|
| E1 | r φ_uv + r_u φ_v + r_v φ_u = 0 |
| E2 | r r_uv + r_u r_v + Ω²/4 = 0 |
| E3 | r_vv − 2 c_v r_v + r φ_v² = 0 |
| E4 | r_uu − 2 c_u r_u + r φ_u² = 0 |
| E5 | c_uv = −r_uv/r − φ_u φ_v |

Along an ingoing ray (σ fixed) E3, E5, E1 and the definition of the mass are the ordinary equations

```math
R_s = A,\quad A_s = 2EA - R\Psi^2,\quad \Omega_s = E\Omega,\quad M_s = \frac{R^2 N \Psi^2}{2A},\quad B = -\frac{\Omega^2 N}{4A},\quad (Rw)_s = -B\Psi ,
```

with B = r_u. The center data are R(0) = 0, A(0) = Ω_c/2, M(0) = 0, w(0) = Ψ(0), B(0) = −A(0), where Ω_c(σ) = Ω(σ, 0).
The flow is

```math
\Psi_\sigma = -\Psi + (1-s)\Psi_s + w_s,\qquad E_\sigma = -E + (1-s)E_s - B_s/R - w\Psi .
```

The cone functions of the note (proof/EXISTENCE_CONE.md §2 at k = 2, with W = 2E) are ĉ, χ = exp ∫k for k = W − 2ĉ, β,
Z, M̂. The exponent k = W − 2ĉ of χ is not the physical κ = εc_u of section 3.

## 3. Step 1: a fixed point of the flow is a spacetime

**Statement.** Let x = (q, W) be defined for σ ∈ ℝ, with x(σ+T) = J x(σ), and let it solve the flow. Let Ω_c(σ) > 0
solve d ln Ω_c/dσ = W(σ, 0). Then the fields φ, r, Ω that section 3.2 builds from x are smooth on {u ≤ v ≤ 0, u < 0} (u
= −e^(−σ), v = u(1−s)), solve E1 to E5, have a regular center at v = u, extend smoothly (indeed analytically in v) past
the cone v = 0 for u < 0, and obey the homothety (u, v) → (e^(−T) u, e^(−T) v), φ → −φ, up to a constant factor of the
metric that 3.5 computes. The period in proper time of the center is Δ = 2T − 2 ∫₀ᵀ W(σ, 0) dσ.

**Hypotheses**, all named:

| id | hypothesis | who supplies it |
|---|---|---|
| H1 | for each σ the functions q, W are analytic on a neighborhood of an ellipse E that contains [0, 1] (step 2 gives E_η_a for the fixed point), their cone functions exist, and c₁ = 1 + sĉ > 0 on [0, 1] | the computer: c₁ > 0 is not printed by any program yet; it is A > 0, that is r_v > 0 along every ray |
| H2 | x is smooth in σ with values in analytic functions on E | proved in step 2 |
| H3 | the flow N of the note is the ray system above | proved in 3.1, checked symbolically |
| H4 | Ω_c > 0 real, a₀ = exp ∫ĉ > 0, χ > 0 on [0, 1] | automatic for exponentials of real integrals; Ω_c is a choice of the constant |

### 3.1 Proof, part 1: the cone functions are the ray fields

Define from the cone functions the ray quantities R = (Ω_c/2) s a₀ with a₀ = exp ∫ĉ, A = R_s, Ω = Ω_c a₀ √χ, w = Z, M =
2R³M̂/(Ω_c² a₀²), B = −Ω²N/(4A). Then the following identities hold, each *checked symbolically* by `exgaps_step1.py`
part D as an identity of jets on the ray system (so it is an equivalence: each is linear with a nonzero coefficient in
the derivative it defines):

| id | identity | reads as |
|---|---|---|
| D1 | (s²ĉ)′ = s [W + s (Wĉ − Ψ² − ĉ²)] with ĉ = A/R − 1/s | the Riccati form of A_s = 2EA − RΨ² |
| D2, D3 | a₀′/a₀ = ĉ; χ′ = (W − 2ĉ) χ with χ = Ω²/(Ω_c a₀)² | Ω_s = EΩ |
| D4 | (sβ)′ = χ − 2cβ with β = −2B/(Ω_c a₀) | B = −Ω²N/(4A) |
| D5 | (sZ)′ = βΨ − cZ with Z = w | (Rw)_s = −BΨ |
| D6 | (s³M̂)′ = s²(Ψ²β/χ − cM̂) | M_s |
| D7 | N_W = −2ZΨ + 2χM̂ = 2(−B_s/R − wΨ) | the E flow |
| D8 to D11 | c′, β′ = χ̂ − β̂ − 2ĉβ, F = w_s = G/s, N_q = −Ψ_s + 2F + sF_s | the Ψ flow |



Conversely the cone functions are the unique solutions, regular at s = 0, of first-order linear equations (for β, Z, M̂;
χ, a₀ are exponentials; ĉ is the regular solution of a Riccati equation, unique in the analytic class by Lemma 1(b)). So
the ray quantities built above satisfy the ray ODEs, and β computed from them by β = −2B/(Ω_c a₀) solves D4 and is
therefore the cone β. Hence N of the note at x is the right side of the ray flow, which is H3.

### 3.2 Proof, part 2: the fields

φ exists because φ_σ = (1−s)Ψ + w is integrable exactly when the Ψ flow holds. Its value at the center is fixed by
φ_σ(σ, 0) = 2Ψ(0). The function c = ln Ω has c_s = E and c(σ, 0) = ln Ω_c. Its time derivative is c_σ = (1−s)E + κ with
κ_s = −B_s/R − wΨ and κ(σ, 0) = E(σ, 0). That c_σ is consistent with c_s = E is the E flow: (c_σ)_s = −E + (1−s)E_s +
κ_s = E_σ. At s = 0 it reads d ln Ω_c/dσ = 2E(0) = W(σ, 0), the assumed law. R = ∫₀ˢ A ds, scaled by Ω_c. This gives the
fields on 0 ≤ s ≤ 1. E1 is the w ODE, E3 the A ODE, E5 the E flow (ε² c_uv = κ_s).

### 3.3 Proof, part 3: the equations that are not ODEs of the ray

**E2 and the relation r_u = B.** From M_s and B = −Ω²N/(4A), dB/ds = −Ω²M/(2R²) (A1 of `exgaps_step1.py`), and E2 in the
form R B_s + BA + Ω²/4 = 0 follows (A2). Let C = R_σ − B − R − (1−s)A be the defect of r_u = B. Then C(σ, 0) = 0, and
C_s = Γ = A_σ − B_s − (1−s)A_s with Γ(0) = Ω_c E(0) − 0 − Ω_c E(0) = 0, using A_σ(σ, 0) = Ω_c′/2 = Ω_c E(0), B_s(0) = 0
(M = O(s³)) and A_s(0) = 2E(0)A(0). The Ψ and E flows give C_ss = 2E C_s − Ψ² C (A3, symbolic), a linear ODE regular at
s = 0 with zero data, so C ≡ 0. So r_u = B, and E2 holds.

**E4.** Let K = r_uu − 2c_u r_u + rφ_u². With E1, E2, E5, (rK)_v = 0 (B1, symbolic), so rK = g(u). K is bounded at the
center, where r = 0, so g = 0 and K = 0 for r ≠ 0. E4 holds. So at the center E4 is automatic, and the only condition
there is the definition of c in 3.2.

### 3.4 Proof, part 4: the center is regular

Write t = (u+v)/2, δ = (v−u)/2. The fields continue analytically to s < 0 (x is analytic in s on a neighborhood of the
ellipse, which contains a neighborhood of 0), that is to δ < 0, and every equation holds there by analytic continuation.
The formal series r = Σ r_k(t) δ^k, φ = Σ φ_k δ^k, c = Σ c_k δ^k of E1 to E5 (through δ³ of each, E2 through δ⁴;
`exgaps_step1.py` part C) are solved by stages:

- r₁ = e^(c₀), the branch with r_v > 0, from E2 at order 0;
- at stage j, φ_(j+1) from E1 at order j, and the pair (c_(j+1), r_(j+2)) from the 2 × 2 system {E2 at order j+1, E3 at
  order j}, whose determinants are nonzero in every stage computed: −(j+1)(j+2) e^(c₀)/4 for φ and −(j+1)(j+2)²
  e^(2c₀)/8 for the pair, j = 0 to 3.

It leaves φ₀(t), c₀(t) free, and gives φ₁ = c₁ = r₂ = c₃ = r₄ = 0 (parity), φ₂ = (c₀′φ₀′/3 + φ₀″/6), c₂ = c₀″/2 +
φ₀′²/3, r₃ = (3c₀′² + 3c₀″ + φ₀′²) e^(c₀)/18, with no residual of E1 to E5.

**The stages at every order** (`exrig_pivots.py`, `exrig_e5.py`). In (t, δ), ∂_u = (∂_t − ∂_δ)/2 and ∂_v = (∂_t +
∂_δ)/2, so φ_uv = (φ_tt − φ_δδ)/4 and r_uφ_v + r_vφ_u = (r_tφ_t − r_δφ_δ)/2. Put r = Σ_(k≥1) r_k δ^k with r₁ = e^(c₀)
(from E2 at order 0), φ = Σ φ_k δ^k, c = Σ c_k δ^k, the r_k, φ_k, c_k functions of t. At stage j ≥ 0:

1. E1 at δ^j. The unknown φ_(j+1) enters through −r φ_δδ/4 and −r_δφ_δ/2 only, each with r = r₁δ + … and r_δ = r₁ + …,
   so its coefficient is −r₁ j(j+1)/4 − r₁(j+1)/2 = −(j+1)(j+2) e^(c₀)/4, never zero, and φ_(j+1) is not differentiated
   in t (φ_tt and φ_t come with r_k δ^k, k ≥ 1, so they see φ_m with m ≤ j−1). The rest has φ_m, m ≤ j, and r_k, k ≤ j+1
   (from r_δφ_δ with φ₁), and no c.
2. E2 = r r_uv + r_u r_v + e^(2c)/4 at δ^(j+1), and E3 = r_vv − 2c_v r_v + rφ_v² at δ^j. The unknowns c_(j+1) and
   r_(j+2) enter linearly with the matrix

   ```math
   \begin{pmatrix} e^{2c_0}/2 & -e^{c_0}(j+2)(j+3)/4 \\ -e^{c_0}(j+1)/2 & (j+1)(j+2)/4 \end{pmatrix}
   ```

   (rows E2, E3; columns c_(j+1), r_(j+2)): c_(j+1) through e^(2c)/4 and through −c_δ r_δ/2, r_(j+2) through −(r r_δδ +
   r_δ²)/4 (−(j+1)(j+2)/4 − (j+2)/2 times e^(c₀)) and through r_δδ/4. The determinant is −(j+1)(j+2)² e^(2c₀)/8 ≠ 0. The
   rest has φ_m, m ≤ j, c_m, m ≤ j and r_k, k ≤ j+1, and neither new unknown is differentiated in t (r_tt and c_t come
   with a factor δ^k, k ≥ 1 of the other factor).
3. So stage j gives φ_(j+1), c_(j+1), r_(j+2) from the lower stages by algebra, with φ₀, c₀ free: the formal series
   exists and is unique given (φ₀, c₀). `exrig_pivots.py` checks items 1 and 2 with generic functions r_k, φ_k, c_k for
   j ≤ J: the coefficient, the 2 × 2 matrix and its determinant, the absence of every later unknown and of derivatives
   of the new ones. The all-j statement is the order count above: each entry is a fixed polynomial in j, from ∂_δ^m δ^k.
4. E5 and E4 are consequences. The identity (r E3)_u + 2 r_v E5 = 0 modulo E1 and E2 (A of `exrig_e5.py`, symbolic in
   the jets) gives E5 from E1 to E3 wherever r_v ≠ 0 (r_v = e^(c₀)/2 at δ = 0). By (rK)_v = 0 of 3.3 (B1), rK is a
   function of u alone; at δ = 0 it is 0 (r = 0 there and K is a series), so rK = 0 and E4 holds.
5. Parity. The swap (r, φ, c)(u, v) → (−r, φ, c)(v, u) maps E1 to −E1, E2 to E2, E3 to −E4, E4 to −E3 and E5 to −E5 as
   expressions (B1 to B5 of `exrig_e5.py`), so the swapped series solves the same system with the same r₁ = e^(c₀) and
   the same φ₀, c₀ (it sends δ to −δ and r to −r, so r₁δ is unchanged). By the uniqueness of item 3 it is the series:
   r is odd in δ, φ and c are even, at every order.

**Status of the all-orders statement.** *Proved* (the order count, and the identities A and B of `exrig_e5.py`, *checked
symbolically*); the table of the generic coefficients is *checked symbolically* for j ≤ 6. Runs:
`exrig_pivots.py --J 2`, `--J 3`, `--J 4` (25 s) and `--J 6` (329 s) exit 0; `--J 7` was stopped after 17 minutes and is
not claimed; mutations e1, e2, e3 exit 1; `exrig_e5.py` exit 0, its mutations e3, e5, swap exit 1.

The series converges, because the fields are analytic in δ near 0, so the parity r(u, v) = −r(v, u), φ(u, v) = φ(v, u),
c(u, v) = c(v, u) holds for the functions. Smooth even functions of δ are smooth functions of δ² (Whitney), so φ, c are
smooth functions of the spacetime near the center, and r = δ·(smooth of δ²). Elementary flatness is N = 1 at the center
(M = O(s³)).

### 3.5 Proof, part 5: the cone and the DSS

The fields are analytic in s on E ∋ 1 in its interior, so they continue past s = 1, that is across v = 0 into v > 0 at
fixed u < 0, and the equations continue with them; this is the smooth extension across the past cone of the accumulation
point (r > 0 there since R > 0 for s > 0 by A > 0, H1). x(σ+T) = Jx(σ) gives c(σ+T, s) = c(σ, s) + ∫₀ᵀ W(σ′, 0) dσ′ with
the flow's own center law and φ(σ+T, s) = −φ(σ, s) + const. The map (u, v) → (e^(−T)u, e^(−T)v) multiplies du dv by
e^(−2T), so the metric is mapped to itself up to a constant factor exactly when Ω² e^(−2T) picks up e^(2∫W), and then
the map is a homothety by e^(−(T − ∫W)). The echoing period in proper time of the center is Δ/2 = T − ∫₀ᵀ W(σ, 0) dσ per
half echo, Δ = 2T − 2∫W (step 9 of the note; statement 1 of the note gives 7.69630852251415843787699027 for the orbit).

### 3.6 Step 2 inside step 1

N involves only the integral operators A_p of q and W (Ψ = A₁q), each bounded on a single space of analytic functions
A(E_η) with norm 1/(p+1) (B1 of EXISTENCE_CONE.md, proved). The transport S(t)f(s) = e^(−t) f(1 − e^(−t)(1−s)) maps
A(E_η) into A(E_η′) for a larger ellipse η′ = η(t) with ‖S(t−t′)f‖_(E_η(t)) ≤ e^(−(t−t′)) ‖f‖_(E_η(t′)) (Lemma 2: the
characteristics run toward s = 1, so the solution at s depends on data nearer s = 1, and the ellipse is enlarged at the
rate υ). The mild form x(t) = S(t)x₀ + ∫ S(t−t′)N(x(t′)) dt′ is contracted by Picard's map in C([0, τ]; X_η(t)) with
norm sup e^(−λt)‖x(t)‖_(η(t)), λ above the Lipschitz constant of N on the ball. There is no derivative loss because N
has no derivative of x beyond the transport term. So the solution exists, is unique and analytic in s; x_σ is given by
the equation, so it is smooth in σ with values in analytic functions (H2). No boundary condition at the center is
needed: the characteristics leave the domain at s = 0.

The periodic extension. The flow commutes with J (N_q is odd in q and N_W is even in q, and J acts as −1, +1). If x(T) =
Jx(0), then Jx(σ−T) solves the flow on [T, 2T] with the data x(T), so it is the continuation of x. The derivative x_σ =
Lx + N(x) is the same function of x on both sides of a junction, so x is C¹ there, and by induction C^∞. Going to σ → −∞
is done by the same identity, x(σ) = J^k x(σ + kT), which solves the flow by the symmetry. The ellipse: x(T) lives on
the larger ellipse E_η_a and x(0) = J⁻¹x(T), so x(0) is analytic on E_η_a, and the same argument enlarges the domain of
every x(σ) to E_η_a.

**What the computer must supply.** H1: that for the true fixed point the cone functions exist on E (Lemma 1(b) with x̄
as the approximation and the tube of step 6) and c₁ > 0 on [0, 1]. Section 3.7 gives c₁ > 0 for the stored orbit. The
move to the true fixed point is the perturbation bound of 3.7 and depends on step 6.

**Status.** *Proved* (by hand) from H1 to H4; the identities A1 to A4, B1, C1, C2, D1 to D11 are *checked symbolically*
(`exgaps_step1.py`, exit 0, 8 s; `--mutate=mass` 7 failures, `flow` 2, `dict` 7, `ric` 2, `e5` 3, `e4` 3, all exit 1).
Parity and the pivots are checked through δ³. The claim that this is a *smooth* spacetime across the center uses
Whitney; it is standard, and not checked.

### 3.7 H1 on the stored orbit: an enclosure of c₁ (item 1)

**Statement.** Let x̄ be the stored orbit of solution 2 (`solver/rt/data/exist2_orbit.json`, 140 windows of the half
echo, degree (K, N) in the window time u ∈ [0, 1] and in s) and ĉ its cone function, c₁ = 1 + sĉ. Then for every window,
every u ∈ [0, 1] and every s ∈ [0, 1],

```math
c_1(u, s) \ge 0.5648 > 0,
```

and c₁ ≤ 5.37 (upper bound, for information). The least lower bound is 0.5648031 in window 96. The bound is for the
stored orbit x̄ and not for the fixed point.

**Proof.** `exrig_h1.py` takes each window through `cone_defect.check_window` (the run of `verify`, with its shells),
which proves that the candidate polynomial ĉ_w (degree (K + 12, N + 120) in (u, s)) is within the error radius r of the
cone function on the closed ellipse E ⊃ [0, 1] × (the times of the window). The error radius r is at most 4.4×10⁻³⁶ in
the run (the largest of the 140 windows; it is tabulated per window). The polynomial 1 + sĉ_w is then evaluated in ball
arithmetic (348 bits, that is P + 92 with P = 256) at a grid of 1000 points in s and 100 in u. Between grid points the
polynomial moves by at most L_s Δs + L_u Δu, with L_s = Σ|c_kn| n²/h and L_u = Σ k|c_kn| (on −1 ≤ t ≤ 1, |T_n| ≤ 1 and
the derivative of T_n at most n² in size: Markov). The lower bound of c₁ on the rectangle is the least grid value minus
that move minus r, each rounded outward. The move is at most 1.9×10⁻². Nothing here is float64: the values, the sums of
L_s, L_u, and the subtractions are balls or `cd.up`.

The perturbation to the fixed point, not done. If x is the fixed point with ‖x − x̄‖ ≤ ρ in the tube, then c₁(x) ≥
0.5648 − C_c ρ, with C_c a Lipschitz constant of x ↦ ĉ(x) over the tube. C_c is not supplied: it would come with the run
of step 6. With ρ = 5.6×10⁻⁷ (`exist2_ball.csv`, float64) the margin 0.56 allows C_c up to 10⁶. So H1 for the true fixed
point is *conditional* on step 6.

**Run.** 4 processes (`--share r/4`), 35 windows each, 5.2×10³ s wall each (10:53 to 12:21 UTC on 2027-01-01, dh370).
The lower bound falls from 0.979 (window 1) to 0.565 (least, window 96) and rises to 0.974 (window 140): see
`I1326-exrig-dh370/h1_windows.csv` in the raw repository (per window: lower, upper, Lipschitz move, error radius).
The largest error radius is 4.4×10⁻³⁶, the largest Lipschitz move 1.88×10⁻².

**Controls (each exits 1 on window 1; `h1_mut_exit.txt`).** `noone` (c in place of 1 + c: it is 0 at s = 0) gives lower
bound −0.0209; `shift` (1 taken from the polynomial: the same polynomial, so the same −0.0209); `err` (the error radius
times 10⁵⁰) −1.6×10¹¹; `coarse` (a 3 × 2 grid: the Lipschitz move is 3.8) −2.65. So the check fires when the polynomial,
the constant, the radius or the grid is wrong.

**Status.** For the stored orbit: *certified* (the code that proves the bound on ĉ is `cone_defect.check_window`,
trusted; the evaluation is in ball arithmetic). For the fixed point: *conditional* on the perturbation bound above. H1
is no longer a gap of the stored orbit.

## 4. Step 5: Lemma 3 and the comparison flow

**Statement (Lemma 3, Hernanz 20).** Let v′ = ∂_s((1−s)v) + B(t)v on a step of length τ, where B(t) = DN(x̄(t)) (or any
operator whose coefficient functions and operators A_k are bounded in profile by those of B̄ for every t of the step).
Let B̄ be DN with every coefficient function replaced by a bound of its profile, every A_k by the operator of Lemma 2
and every sign by +. (𝖳P)(ξ) = P(d_τ(ξ)), where 1 − d_t(ξ) = (1−ξ)(1 − (1 − e^(−t)) g₁) is the gauge of Lemma 2. If P ≥
p_v(0) and Q ≥ 𝖳P + τ𝖳B̄Q with P, Q nondecreasing, then p_v(t) ≤ Q for 0 ≤ t ≤ τ, and p_v(τ) ≤ e^(−τ) 𝖳P + τ 𝖳B̄𝖳P + ½
τ² 𝖳B̄𝖳B̄Q.

**Hypotheses.** (L1) The ellipses E_η(t) grow no faster than the transport: c_(t−t′) maps E_η(t) into E_η(t′) for t′ ≤ t
(Lemma 2, rate υ; `cone_tail.schedule` checks the rate in balls). (L2) B̄ is positive: a monotone map of nondecreasing
functions to nondecreasing functions. (L3) Every coefficient of B(t) has profile at most that of B̄'s input, and each
A_k a profile at most the Lemma 2 operator.

**Proof.** The Duhamel form is v(t) = S(t)v₀ + ∫₀ᵗ S(t−t′)B(t′)v(t′) dt′, and it is the Picard limit of 3.6 (B(t) is a
finite sum of products of bounded coefficient functions and operators A_k, bounded on each A(E_η)), so it is the
solution. Taking profiles:

1. By Lemma 2 and the product rule p_(fg) ≤ p_f p_g, p_(f+g) ≤ p_f + p_g, p_(A_k f) ≤ the operator of Lemma 2, the
   profile of B(t′)v(t′) at ξ is at most (B̄ p_v(t′))(ξ), since B̄ has the same terms with + signs and bounds of the
   coefficients (L3, L2).
2. The transport gives p_(S(a)g)(ξ) ≤ e^(−a) p_g(d_a(ξ)) (Lemma 2, L1). The gauge d_a(ξ) is nondecreasing in a, because
   1 − d_a falls with a. So for 0 ≤ a ≤ τ and a nondecreasing function g, g(d_a(ξ)) ≤ g(d_τ(ξ)) = (𝖳g)(ξ), and e^(−a) ≤
   1.
3. Hence p_v(t) ≤ 𝖳P + ∫₀ᵗ 𝖳B̄ p_v(t′) dt′ (first term with e^(−t) ≤ 1). Picard's iterates start at 0 and satisfy p ≤ Q:
   if p^(n) ≤ Q for all t, then p^(n+1)(t) ≤ 𝖳P + τ𝖳B̄Q ≤ Q by monotonicity of 𝖳 and B̄. The iterates converge to v in
   the sup norm on each ellipse, so p_v ≤ Q.
4. Insert p_v(t′) ≤ 𝖳P + t′ 𝖳B̄Q (step 3 with Q) once more, and use e^(−(τ−t′)) ≤ 1 for the second term, with the first
   term's factor e^(−τ) kept at the end of the step: p_v(τ) ≤ e^(−τ)𝖳P + ∫₀^τ 𝖳B̄(𝖳P + t′𝖳B̄Q) dt′. The integral is
   τ𝖳B̄𝖳P + ½τ²𝖳B̄𝖳B̄Q. Here B̄ is applied to a function of the intermediate gauge d_(t′), which is below d_τ, so it is
   bounded by the function of d_τ, and B̄(𝖳P) is the function (B̄𝖳P), nondecreasing, read at d_τ(ξ). No composition of
   gauges is needed. ∎

A remark on the gauges. For the same g, d_a ∘ d_b = d_(a+b) + (1−ξ) g (1−g)(1−e^(−a))(1−e^(−b)) ≥ d_(a+b)
(`exgaps_compose.py`, sympy; `--mutate=gauge` exits 1). A proof that treated 𝖳 as a semigroup, 𝖳_a𝖳_b = 𝖳_(a+b), would
be wrong by a third-order term in the step. The proof above uses only the monotonicity of d_a in a, so it is not
affected.

### 4.1 B̄ = DN, term by term

The code formula of `cone_tail.terms` must be DN with the true signs, and B̄ the same with absolute values.
`exgaps_bbar.py` checks it in three parts, independent of `cone_core.py`:

- **A.** The definitions of the cone functions at k = 2 (written in the program from EXISTENCE_CONE.md §2) are varied
  symbolically. Each implicit or averaged function u = A_p[F(…)] gives du = A_p[f + g du] with (f, g) the partial
  derivatives of F. `terms(sg = −1)` is run with recording operators, and the argument of each operator call and the two
  outputs are compared with the reference after the 23 coefficient functions of PROFILE are replaced by their
  definitions.
- **B.** `terms(sg = +1)` against `terms(sg = −1)`, with the coefficients and operator results as independent symbols:
  every monomial of each argument and output has the absolute value of its coefficient in the other.
- **C.** The lines of `cone_defect.check_window` that build N_q, N_W and the list of profiled functions are run on
  symbolic stand-ins and compared with the reference and with the table of definitions.

Result: exit 0. The seven mutations sign, drop, skap, table, bar, ref, cd all exit 1 (`I1326-exgaps-dh370/bbar_*.log` of
the raw-data repository). The reference N_q is the same text as the one `exgaps_step1.py` part D checks against the ray
equations, so the chain is: ray equations →(D)→ cone N →(A)→ `terms` →(B)→ B̄.

**What the computer must supply.** The profile bounds of the coefficients of DN(x̄) on the sets ξE, from
`cone_defect.py verify --profiles`: certified, with the caveat of section 8 on `Shells.bound`.

**Status.** Lemma 3: *proved* (section 4). B̄ = DN: *checked symbolically*. The run `cone_tail.py` (statement 2 of the
note): *certified* up to the float64 margin of section 8 and the caveat on `Shells.bound`.

## 5. Step 6: bounds along true trajectories near the stored one

**Statement (Hernanz 21).** Let x̄_i be the stored state at the start of group i (length τ_i), and z a state with ‖z −
x̄_i‖_(ℓ¹_η*) ≤ ρ, possibly complex. Then the flow from z exists on the group and stays analytic on E_η(t); the flow map
Φ_i is holomorphic in the ball; the derivative D_xΦ_i is bounded from ℓ¹_η* to sup norms on E_η(t) by L; and K₂ is given
by Schwarz: ‖DΦ_i(z) − DΦ_i(x̄)‖ ≤ (2L/ρ)‖z − x̄‖.

**Hypotheses.** (T0) The profile bounds of x̄'s coefficients on the sets ξE (statement 1). (T1) The tube condition: the
cone functions of x̄ + θy, θ ∈ [0, 1], exist for every y with profile ≤ 2·rec, and their coefficient profiles are at
most those of x̄ raised by 2·rec (Volterra difference bounds B4(c), the inflation of 1/χ: 2 rec δχ sup|1/χ| < 1/2, and
the bound |a₀| ≥ exp(−s̄(sup|ĉ_x̄| + 2 rec δĉ))). (T2) The comparison flow, run with the raised coefficients from data
of size ρ, ends below 2·rec at every time and every ξ, strictly.

**Proof.** The difference y = x − x̄_i solves y_σ = ∂_s((1−s)y) + B(t)y + r(t), with r the residual of x̄ (statement 1)
and B(t) = ∫₀¹ DN(x̄ + θy) dθ, whose coefficients are those of the cone functions of x̄ + θy. Let rec(t, ξ) be the
profile of the comparison flow (the flow of Lemma 3 with B̄ from x̄'s profiles), started at ρ, and r₂(t, ξ) that of the
comparison flow with the raised coefficients. Suppose (T2): r₂ < 2·rec everywhere. Let t* = sup{t : p_y(t′) ≤ 2·rec for
all t′ ≤ t}. It is positive since p_y(0) ≤ ρ < 2·rec(0). On [0, t*) the cone functions of x̄ + θy satisfy (T1), so B(t)
has coefficients bounded by the raised ones, and Lemma 3 gives p_y ≤ r₂ < 2·rec. (The residual r enters as a forcing
term, at most 10⁻²⁶ by statement 1 against ρ ≥ 5.6×10⁻⁹; `cone_ball` omits it, and a proof adds it to the right side of
Lemma 3's inequality.) By continuity in t of the profile of an analytic function, t* is not an interior point, so t* =
τ. The same holds for the derivative in a direction h: it solves the linearized equation around x̄ + y, the same
comparison flow applies, so ‖D_xΦ h‖ ≤ L ‖h‖ with L = max r₂/ρ. Analyticity in z of the flow map in the complex ball
comes from Picard's iterates (3.6), which are polynomial in z. Schwarz's lemma for the holomorphic map DΦ gives K₂. ∎

`cone_ball.py` computes (T1) and (T2) in this order: `differences()` builds the intermediate values of B̄ (profiles of
cone-function differences), `raise_by` raises the coefficient profiles, `flow()` is an RK2 integration of the comparison
flow with the transport on a fixed grid, `passes()` runs it, records rec, reruns with the coefficients raised by 2·rec,
and requires r₂ < 2 rec (1 + 10⁻¹²) and 2·rec["chi"] < 0.5. It returns L. Its mutation `--mutate=once` exits 1.

**What the computer must supply.**

- A run of the comparison flow with every operation rounded outward (or a proved margin as for `cone_tail`, section 8):
  `cone_ball` is float64.
- L on E_η_m, where η_m = η* + the growth of the ellipse over the group. `cone_ball` measures L on E_η* (no growth).
  K₂'s T-part needs it (section 7).
- The profiles of x̄ on the group, as bounds and not as the majorant of `cone_majorant.py`.
- The ball radius, from `data/exist2_ball.csv`: ρ = 5.6×10⁻⁷ with L = 3.8×10⁴ at 140 groups, ρ = 3.2×10⁻⁶ with L =
  6.6×10³ at 280 groups. At 35 groups ρ = 5.6×10⁻⁹ and L = 7.9×10⁶ for solution 2, against ρ = 10⁻⁴ and L = 590 for
  solution 1.

**Status.** *Conditional*: the argument is complete, and Hernanz proves it for k = 2. What fails to be rigorous is the
run. L for solution 2 is 10⁴ times that of solution 1 at 35 groups, which is why the ball is small, and a run that
bounds with the majorant of EXISTENCE_CONE.md §6.3 (40 to 1000 times looser than Hernanz's) would give a larger L than
the float64 one. Not closed.

## 6. Step 7: the matrix of the linearized flow over half an echo

**Statement.** Let V_a be the exact linearized flow of window a on the coefficient space ℓ¹_η*, and V(n, b) = V_(n−1) ⋯
V_b. Let P(a+1, b) be stored matrices (degree ≤ n_c) with P(b, b) = I and H(a, b) ≥ |V_a P(a, b) − P(a+1, b)| entrywise,
with the part of V_a P(a, b) above degree n_c included in H by the comparison flow ("outside"). Then, entrywise,

```math
\lvert V(n,b) - P(n,b)\rvert \le \Delta(n,b),\qquad \Delta(n,b) = \sum_{a=b}^{n-1} \bigl(|P(n,a+1)| + \Delta(n,a+1)\bigr) H(a,b),\quad \Delta(n,n) = 0 .
```

**Proof.** V(n, b) − P(n, b) = Σ_(a=b)^(n−1) V(n, a+1) [V_a P(a, b) − P(a+1, b)]: the terms telescope from V(n, b) P(b,
b) to V(n, n) P(n, b) and hold for any stored P with P(b, b) = I. Take absolute values, entry by entry. The entry V(n,
a+1) is at most P(n, a+1) in size plus the error V(n, a+1) − P(n, a+1), and that error is at most Δ(n, a+1): this is the
claim itself for a later index, so the recursion is well founded, with Δ(n, n) = 0, and is evaluated for b = n−1, …, 0.
∎

**The finding (step 7 fails as coded).** `cone_linear.py` bounds the rounding error with D = Σ_a |P(n, a+1)| E_a |P(a,
0)|, E_a = 8γ |V_a| ratio |F|. It uses |P(n, a+1)|
in place of |V(n, a+1)|. The telescoping is exact, so the code is the recursion without Δ inside the sum, a first-order
bound. It is not a bound in general: the neglected term is a relative correction of size Δ/|P| in entries where the
entries of P cancel. It is not small entrywise there. Its cost is one more matrix product per pair (a, b), the same as
D; the recursion runs on the matrices P, not on a further flow.

`exgaps_compose.py` checks the algebra on planted data: m = 6, n = 7, random step matrices with singular values in [1,
4], stored P perturbed by 20% per entry, H the exact local defect. The recursion bounds |V − P| in every entry for every
n and b (exit 0). The mutations exit 1: `first` (Δ dropped in the sum: a miss at n = 2, b = 0), `swap` (H multiplied
from the wrong side: 6 misses), `drift` (H without the local defect of the last step: 2 misses), and `gauge` for the
sympy identity of section 4. With 5% perturbations `first` missed once; the test uses 20%, where it misses 4 times.

Also in `cone_linear.py`: (i) the time interpolation of B inside a window is estimated, not bounded (step 6 and the
Taylor order 36 do not bound it; 6.1 has the lemma and what it needs); (ii) entries P are float64, with the rounding
bound above and nothing for the errors of the Taylor recurrence beyond it; (iii) the bound `outside` is carried by the
comparison flow, which is the looser majorant of EXISTENCE_CONE.md §6.3.

**What the computer must supply.** The matrices P(a+1, b), the local defects H(a, b) of each window (Taylor remainder,
rounding with the absolute-value recurrence, the time interpolation of B as a bound, the outside part), and the
recursion of the proof to get Δ(G, b). No run of this is available here; the certificate data of the orbit (the profile
.npz files) is not on this machine.

**Status.** The composition bound: *proved* and *checked* on planted data. Step 7 as coded: **fails** (one term dropped;
the fix is named and cheap). The entries: *numerical evidence* (float64, a rounding bound that is first order, a time
interpolation that is not bounded).

### 6.1 The time interpolation of B inside a window (item 5)

**Statement.** Let A(t) = L + B(t) on [0, τ], with L the transport part and B(t) = DN(x̄(t)), and let Ã be any other
operator function with V, Ṽ the propagators of U′ = AU and U′ = ÃU. Let δ = sup‖A − Ã‖, and suppose ‖V(τ, s)‖ ≤
e^(β(τ−s)) and ‖Ṽ(s, 0)‖ ≤ e^(βs) for 0 ≤ s ≤ τ. Then

```math
\lVert V(\tau) - \tilde V(\tau)\rVert \le \delta\,\tau\,e^{\beta\tau}.
```

If Ã is the piecewise linear interpolation of B at m + 1 equal nodes, then δ ≤ (τ/m)² M_B / 8 with M_B = sup‖B″‖ over
the window (the error of linear interpolation of a C² function with values in a Banach space).

**Proof.** V(τ) − Ṽ(τ) = ∫₀^τ V(τ, s)(A(s) − Ã(s))Ṽ(s, 0) ds (Duhamel: differentiate s ↦ V(τ, s)Ṽ(s, 0) and integrate).
Take norms. The interpolation error is the classical one, applied to B componentwise in a norm. ∎

**What this gives and what is missing.** The lemma turns the estimate of `cone_linear.py` into a bound once two numbers
exist. (a) β, a bound of the growth of V and Ṽ over the window: in finite dimension β = sup max(‖A‖, ‖Ã‖), which is
useless here (|L| + |B| gives βτ = 31 for a window of the 35-group orbit); for the real unbounded L it is the comparison
flow of Lemma 3, β = b of item 3 (ln L/τ_g is not a bound, and b is not an enclosure until the run of 7.1 is accepted).
(b) M_B, a bound of B″ = D²N(x̄)(x̄_t, x̄_t) + DN(x̄) x̄_tt over the window. x̄ is a polynomial of degree K in u, so B
is analytic in t, but the profiles bound DN on real t only. M_B needs either a bound of D²N on E_η_m or profiles at
complex times (a Cauchy estimate in t). Neither is computed. So the time interpolation is *conditional* on (a) and (b).

`Tangent.window` does not interpolate: it takes Lawson-RK4 steps with B at t, t + dt/2 and t + dt from the exact flow.
The lemma applies to the scheme only through a local-error bound for RK4, which needs derivatives of B to order 4 (the
same missing item (b), four orders up). What the code does is checked by refinement, numerically (below).

**Planted check (every run, 13 s).** `exrig_interp.py` takes U′ = A(t)U in 3 dimensions, A = L + B₀ + B₁ cos(9t), with
the piecewise linear Ã at m = 1, 2, 4, 8, 16, propagators by DOP853 at relative tolerance 10⁻¹³, and checks ‖V − Ṽ‖₂ ≤ δ
τ e^(ατ) (α the supremum of the norms). It passes at all five m (exit 0); the bound is 1.6×10³ to 2.5×10³ times the
actual difference. The mutations exit 1: `noexp` (no exponential: 5 misses) and `nodes` (δ measured at the nodes only,
where the interpolation error is zero: 5 misses).

**The float64 orbit (numerical evidence, not a bound).** Group 4 of the 35-group orbit `s2_n100_h2.npz`, τ = 0.03727,
n_c = 40. The largest column sum of B − B̃ over 8m + 1 times:

| m | largest column sum of B − B̃ | column sum of B | column sum of L |
|---|---|---|---|
| 1 | 1.399 | 472.8 | 352 |
| 2 | 0.3667 | 472.8 | 352 |
| 4 | 0.0923 | 472.8 | 352 |

It falls by 4 per doubling, as O(h²). The window matrix of `Tangent.window` at 2, 4, 8 and 16 steps differs (largest
relative entry, degrees below 16) by 5.46×10⁻⁶ (2 against 4), 3.59×10⁻⁷ (4 against 8) and 2.30×10⁻⁸ (8 against 16): a
factor of about 15 per doubling, the order 4 of RK4. The refinement error of the code's window matrix is estimated, not
bounded, and a sampled supremum is not a bound.

**Status.** The lemma: *proved*. The planted check: passes, with its controls failing. The orbit numbers: *numerical
evidence*. A bound for the interpolation of B in a window: *conditional* on β and M_B, which are not supplied.

## 7. K₂ and the change-of-T part

The last group's equation is F₀(x, T) = JΦ_τ(x) − x₀ with τ = τ̄ + (T − T̄). The note's K₂ of 1.4×10¹¹ (140 groups) and
4.2×10⁹ (280) has 2L/ρ only. With the unknown T there are two more terms of DF₀(z) − DF₀(z̄), each at most c_T L |δT|
‖h‖:

- δT · D_xΦ_t(x̄) h, through Df(Φ) D_xΦ h, where f(y) = ∂_s((1−s)y) + N(y);
- δT′ · [f(Φ(x)) − f(Φ(x̄))] → Df(Φ) D_xΦ δx;

and a third term δT δT′ x̄_tt, of higher order, not computed. So K₂ = 2L/ρ + 2 c_T L + (third term), with

c_T = c_D + b c_conv, c_D = ‖D₁T₀‖ + 2Σ_(n≥1) e^(−η_m n)‖D₁T_n‖_η*, c_conv = 1 + 2[1/(e^(η_m−η*) − 1) + 1/(e^(η_m+η*) −
1)],

where D₁ f = ∂_s((1−s)f) is evaluated on T_n, b bounds |DN| on E_η_m, and η_m is η* plus the growth of the ellipse over
a group. `exgaps_tpart.py` computes the numbers (`I1326-exgaps-dh370/tpart2_plain.log`, exit 0, 93 s):

| groups | growth of η | c_D | c_conv | b | c_T | 2L/ρ | 2c_T L | K₂ total | K₂ allowed | ε allowed | ε stored |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 140 | 1.327×10⁻³ | 5.114×10⁶ | 1.510×10³ | 1.133×10³ | 6.824×10⁶ | 1.36×10¹¹ | 5.22×10¹¹ | 6.58×10¹¹ | 1.09×10¹² | 5.62×10⁻²⁴ | 3.4×10⁻²⁴ |
| 280 | 6.637×10⁻⁴ | 2.075×10⁷ | 3.017×10³ | 1.887×10³ | 2.645×10⁷ | 4.16×10⁹ | 3.47×10¹¹ | 3.52×10¹¹ | 3.20×10¹² | 2.73×10⁻²⁴ | 3.0×10⁻²⁵ |

"K₂ allowed" is the largest K₂ with 4S²K₂ε ≤ 1 for the stored ε and S from the note. The closing test passes with the
T-part by a factor of 1.66 at 140 groups and 9.1 at 280. The T-part is 79% of K₂ at 140 groups and 99% at 280: the
unknown period, and not the tube, sets K₂. The checks (each can fail): the coefficients of D₁T_n against finite
differences; c_D against random functions analytic on E_η_m; the distance d₁ = h sinh η*(η_m − η*) of the ellipses on
sampled pairs; the closed-form majorant of the tails of the sums. Mutations sign, nox, dist, bern exit 1
(`I1326-exgaps-dh370/out-exgaps-tpart-*.log`; `bern` at `tpart2_bern.log`: the T_n-alone Bernstein check).

**Why there is no rigorous number.** (i) L on E_η_m is not computed: `cone_ball` measures it on E_η*. (ii) b, the sup of
DN on E_η_m, was estimated as ln L/τ_g (the growth rate per unit time of the majorant), which is not an enclosure: 7.1
encloses it, and the enclosure is 187 times larger and fails the closing test. (iii) x̄_tt, for the third term, is
enclosed along the stored orbit in 7.1 and does not matter (10⁻⁹ of K₂). (iv) `cone_ball` is float64. (i) and (iv) are
what the rigorous run of step 6 has to add to its output: the profile of the solution on E_η_m gives L.

**Status.** Formula *proved*; constants *numerical evidence*; b and x̄_tt enclosed in 7.1, L not. With the enclosed b
the closing test fails (23 at 140 groups, 2.71 at 280), so the ×1.66 margin computed above with an estimated b does not
stand.

### 7.1 Enclosures of b and x̄_tt, and the table with them (item 3)

**Statement.** (b) Let B̄(P) be the bound that `cone_tail.Bbar` gives for |DN(x̄(t)) v| on the sets xE (0 < x ≤ 1) when
v is bounded by P(x) there, with the certified profiles of `cone_defect.py verify --profiles` of the 140 windows, 4
parts each. With P ≡ 1, the value of B̄ at x = 1 is at most

```math
b_{\mathrm{enc}} = 2.121469\times 10^{5}
```

in every part (largest: part 531, window 133; smallest 3.459×10⁴). (x̄_tt) For every window and u ∈ [0, 1], ‖x̄_tt‖_(ℓ¹,
η*) ≤ X₂ = 2.2918×10⁴ (q and W summed). Here ℓ¹_η* is the norm Σ cosh(nη*)|c_n| of the Chebyshev coefficients.

**Proof.** (b) is the run of `cone_tail.Bbar` (upward rounding, proved margin of section 9) on the grid of
`cone_tail.run` (1823 cells, profiles inflated by 10⁻⁶), the largest value over the 560 parts, at the last cell. It
bounds sup|DN v| on ξE for every v of size at most 1 on ξE, for every ξ ≤ 1. The ellipse E_η_m (η_m = η* + the growth
over a group, at most 0.2164) is inside E (η = 0.22) and convex with 0 inside, so the rays from 0 to its points stay in
it, and the bound holds for the operator from sup on E_η_m to sup on E_η_m. This last step reads the derivation of Lemma
2 and 3 as pointwise along rays, which is *conditional* on that reading and is not separately checked. (x̄_tt) On a
window x̄ is a polynomial of degree K in u and N in s with integer coefficients F_kn/2^P (`cd.walk`), and u = (t −
t₀)/τ_w with τ_w = T/(2^P N_w) in the units of the run. So x̄_tt = τ_w⁻² Σ k(k − 1) F_kn u^(k−2) T_n(s), |u| ≤ 1, |T_n|
≤ cosh(nη*) on E_η*, and X₂ = τ_w⁻² Σ_n cosh(nη*) Σ_k k(k − 1)|F_kn|/2^P over q and W, with the largest over the
windows, times 1 + 10⁻⁹ (a sum of non-negative terms). It is the value along the stored orbit, not over the tube. The
residual of `verify` (at most 1.1×10⁻²² in the run of 3.7) separates x̄_tt from d/dt f(Φ_t(x̄)).

**Controls.** (b) `--mutate=coef` (profiles times 10⁻³): b falls to 1.2×10⁻², below the float lower bound, exit 1. The
float lower bound of the same operator norm is 577.06, from random polynomials v on the stored times of the 35-group
float64 orbit (a lower bound, of a different orbit): so 577 ≤ sup norm and b_enc / 577 = 368. (x̄_tt) Second central
differences of the window polynomials in u at 3000 random points of the boundary of E_η* give at least 1.1449×10⁴ (below
X₂ = 2.2918×10⁴, as it must be: sup norm at a point against ℓ¹ norm). `--mutate=nocosh` (weight 1 in place of cosh(nη*))
and `--mutate=notau` (1/τ_w in place of 1/τ_w²) put X₂ below that sample and exit 1 (values in the logs of the raw
folder). A first control, k in place of k(k − 1), raised X₂ (the k = 1 row counts) and exited 0: it was not a control
and was dropped.

**The table with b_enc and X₂** (`exrig_tpart.py`, `tpart_plain2.log`, exit 0, about 50 min on one thread; the constants
c_D, c_conv, L, ρ, S, ε are those of `exgaps_tpart.py` and `exist2_ball.csv`: float64, see the status):

| groups | b | c_T | 2L/ρ | 2c_T L | X₂ | K₂ total | K₂ allowed | total / allowed | largest b allowed |
|---|---|---|---|---|---|---|---|---|---|
| 140 | 2.1215×10⁵ | 3.2553×10⁸ | 1.36×10¹¹ | 2.49×10¹³ | 2.29×10⁴ | 2.51×10¹³ | 1.09×10¹² | 23 | 4.845×10³ |
| 280 | 2.1215×10⁵ | 6.6080×10⁸ | 4.16×10⁹ | 8.68×10¹² | 2.29×10⁴ | 8.69×10¹² | 3.20×10¹² | 2.71 | 7.385×10⁴ |

("Largest b allowed" solves K₂ total = K₂ allowed for b.) X₂ is 10⁻⁹ of K₂: the third term does not matter.

**The closing test fails with the enclosed b.** 4S²K₂ε is 23 at 140 groups and 2.71 at 280, with the stored S and ε of
the note. The estimate b = ln L/τ_g = 1.13×10³ used in section 7 gave 0.60 at 140 groups, and is 187 times below b_enc.
Both are consistent with the float lower bound of 577 (b_enc is an upper bound by an absolute-value majorant, the
estimate is not a bound). The test would pass at 140 groups only for b ≤ 4.8×10³ and at 280 groups for b ≤ 7.4×10⁴: a
tighter enclosure by a factor of 44 or 2.9. Two ways to get it, neither done: a bound of DN that keeps signs inside each
block instead of the absolute-value majorant; or more groups than 280 (the T part is 2c_T L, and L fell from 3.83×10⁴ to
6.57×10³ from 140 to 280 groups while b is the same; S and ε at the larger split are not known here).

**Status.** b_enc and X₂: *certified* for the stored orbit given the profiles, with the reading of Lemma 2 and 3 above
(*conditional*); the comparison with the float lower bound is *numerical evidence* that the enclosure is not below the
truth. The table: *numerical evidence* (c_D, c_conv float64 with a closed-form tail; L, ρ from float64 `cone_ball`, S
and ε from the note). The closing test **fails** at 140 and 280 groups with b_enc. The section 7 estimate of "×1.66"
rests on a b that is not a bound.

### 7.2 Where b = 2.12×10⁵ comes from, the true b, and a chain that keeps a cancellation (task exb)

**Question.** Is b really that large, or is B̄ loose? Three values of the same quantity are compared, each at x = 1 with
P ≡ 1, link by link (`exb_split.py bbar`): the **certified** B̄ (the profiles of the proof), the **float** B̄ (profiles
of the float64 orbit at the start, center and end of each part, the largest; same grid), and the **true** operator
norm sup_E |link(v)| over |v_q|, |v_W| ≤ 1 on E, for the matrices of cone_core.py on polynomials of degree at most 100
with the true signs (`exb_split.py true`; a convex program with 400 boundary points, Clarabel; an upper bound is the
program's value and a lower bound the solution rescaled by its supremum on 4000 points: *numerical evidence*, float64
orbit, not double-double).

**Finding 1: the profiles are not the cause.** b falls from 2.1215×10⁵ (certified, part 531) to 1.5381×10⁵ (float, part
534), −27.5%. The profiles are loose by 1 to 1.5 for most of the 23 functions and by more for a few that matter little
(`exb_split.py` prints each ratio; the largest are bPcZ 105, q2P 73, sM 18.5, c 15.9).

**Finding 2: the true b is about 5.8×10² (numerical evidence).** At the 140 window centers the largest lower bound of
the norm of nq is 573.67 (program value 579.92, at t/T = 0.1464) and of nw 94.67, over all 140 centers, at the output
angles 0 and π (at t/T = 0.1464 sixteen angles give the same maximum, at 0; the degree-80 orbit gives 575.6 and 341.69
at t/T = 0.1464 and 0.949 against 573.65 and 341.24 at degree 100). Lower bound and program value agree within 1.1% (nq)
and 10⁻⁶ (nw) at part 531. The certified b is therefore 366 times the largest program value.

**Finding 3: the cause is the absolute value of the chain.** At part 531, link by link (`exb_close.py`):

| link | B̄ old, certified | B̄ old, float | B̄ u2, certified | B̄ u2, float | true norm (lower bound) |
|---|---|---|---|---|---|
| dPsi | 0.5 | 0.5 | 0.5 | 0.5 | 0.5 |
| dch | 12.5 | 11.8 | 12.5 | 11.8 | 7.08 |
| dchi | 279 | 267 | 279 | 267 | 159 |
| db | 357 | 329 | 46.6 | 43.8 | 19.3 |
| y | 2.24×10³ | 1.91×10³ | 328 | 286 | 78.3 |
| dZ | 471 | 408 | 144 | 129 | 14.5 |
| dF | 2.96×10⁴ | 2.11×10⁴ | 491 | 355 | 2.63 |
| dM | 3.96×10³ | 2.88×10³ | 76.5 | 58.1 | 1.04 |
| dchih | 478 | 452 | 478 | 452 | 149 |
| dbh | 370 | 331 | 151 | 140 | 18.1 |
| dbp | 3.57×10³ | 3.13×10³ | 1.05×10³ | 968 | 39.1 |
| dcp | 130 | 121 | 130 | 121 | 7.96 |
| nq | 5.03×10⁴ | 4.01×10⁴ | 1.48×10⁴ | 1.22×10⁴ | 341 |
| nw | 2.12×10⁵ | 1.54×10⁵ | 9.97×10³ | 7.55×10³ | 72.8 |

The old chain has dF = 2(Ψβ/χ) δΨ + (Ψ²/χ) δβ − (Ψ²β/χ²) δχ: with the true signs δβ and δχ nearly cancel in it, and with
all signs positive they add. dF is 2.96×10⁴ against a true norm of 2.6, and dM, which integrates it, 3.96×10³ against
1.04, so that nw = 2.12×10⁵ (nw is the larger of the two at this part). The loss is the lost cancellation, not growth.

**The chain u2 (*checked symbolically* by `exb_identity.py`).** With c = sĉ, κ = W − 2ĉ, (sβ)′ = χ − 2cβ, χ′ = κχ
and u := δβ − (β/χ) δχ, the variation satisfies

```math
(s u)' = -2c\,u - s\beta\,\delta W .
```

The δĉ terms and the δχ terms cancel. So δβ = u + β·Ib with Ib = δχ/χ = I(W − 2δch) (`dch` of the chain), and
δF = 2(Ψβ/χ) δΨ + (Ψ²/χ) u. The chain `u2` of `exb_split.py` uses u = V(0, sβ̄ W̄, 2c̄) in dF and
δb̄ = u + β̄ Ib in the rest; every operation is a sum, product or Volterra solve of nonnegative numbers, as in
`cone_tail.terms`, from the profiles that the proof already has (sbeta, c, PboX, P2oX, beta): no new profile. The true
chain of u2 equals DN on smooth v (3.2×10⁻¹³ at n = 100:
`exb_split.py --selftest ../../../choptuik-large-d-raw2/I1326-exist2/s2_n100_h2.npz --chain u2`,
from `solver/rt`; the orbit is in folder `I1326-exist2` of choptuik-large-d-raw2, commit 45307c86, cloned beside
the checkout with
`git clone https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2`).

**Result.** The certified b of the chain u2 is

```math
b_{u2} = 1.5356\times 10^{4}
```

(part 506; old chain 2.1215×10⁵, −92.8%; 203 s on one process, `exb_split.py bbar`). The float value is 1.356×10⁴
(−11.7% against certified) and the true b about 5.8×10²: the chain u2 is still 26.5 times the largest program value;
what is left is mostly nq (links dbp 1.05×10³, y, dZ), where signs are lost that the identity does not reach (dbp is the
difference of a function and its average).

**Rounding.** `exb_round.py` runs `exgaps_round.py` (section 9) with `cone_tail.terms` replaced by the chain u2: part A
bounds the relative error of one evaluation by 3.04×10⁻¹¹, against 10⁻⁹ allowed (exit 0; `--mutate=up` and `exact32`
exit 1). The chain has no subtraction of tracked values.

**The closing test with b_u2** (`exb_close.py`, same constants as 7):

| groups | chain | b | K₂ total | K₂ allowed | allowed / total | largest b allowed |
|---|---|---|---|---|---|---|
| 140 | old | 2.1215×10⁵ | 2.51×10¹³ | 1.09×10¹² | 0.04 | 4.845×10³ |
| 140 | u2 | 1.5356×10⁴ | 2.30×10¹² | 1.09×10¹² | 0.47 | 4.845×10³ |
| 280 | old | 2.1215×10⁵ | 8.69×10¹² | 3.20×10¹² | 0.37 | 7.385×10⁴ |
| 280 | u2 | 1.5356×10⁴ | 8.85×10¹¹ | 3.20×10¹² | 3.62 | 7.385×10⁴ |

At 140 groups u2 still fails, by 2.1. At 280 groups it passes by 3.6 (b may be 4.8 times larger), that is 4S²K₂ε = 0.28
with the S = 4.56×10⁵ of section 7. With S = 5.20×10⁵ of the matrix step
([SECOND_EXISTENCE_D4_matrix.md](SECOND_EXISTENCE_D4_matrix.md)) it is 0.36. The largest b the test allows grows as
G^3.93 between the two computed counts (two points: an estimate). By that law the test needs about 366 groups with the
old b (an extrapolation beyond the computed counts; L, c_D and S, ε are not computed there) and about 188 with u2.

**Cost.** The matrix step of the exmat run (`wip/i1326-exmat`, notes/SECOND_EXISTENCE_D4_matrix.md 1) at 280 groups took
39.8 CPU h for the propagators (10 processes, about 4 h wall), 1066 s for the sweep and 2463 s for Δ and Z₁ on 10
threads: about 50 CPU h in all. The propagators depend on the windows, not on the groups; the assembly scales as G². At
366 groups that is about 50 CPU h times a factor between 1 and 1.7: the same order. At 5 threads the 280-group run takes
about 10 h of wall time. The closing test is not limited by machine time, but by the analytic constants: with the chain
u2 the 280-group run that exists serves.

**Independent review** ([SECOND_EXISTENCE_U2_review.md](SECOND_EXISTENCE_U2_review.md), `u2_review.py`). A second
program in ball arithmetic puts all 560 parts of b_u2 at or above the exact value of the chain. Two sentences belong
here. The ray reading follows from the chain: each link is a product at z or an integral along the segment from 0 to z,
and contains no derivative, so |DN v(z)| ≤ b for |v| ≤ 1 on that segment. And b is the bound at the stored orbit. The
closing test needs it on the ball around the orbit, of radius 2Sε ≈ 4×10⁻¹⁹. There every profile rises by at most
1.4×10⁻¹³ of its value, and b is computed on profiles raised by 10⁻⁶
([SECOND_EXISTENCE_K2_review.md](SECOND_EXISTENCE_K2_review.md), section 3; float64, no rounding bounds). The same
review finds no term of the second derivative missing in K₂. What is not enclosed: S, and L on the larger ellipse E_η_m,
where it extrapolates to 7 % more (closing value 0.385 at 280 groups).

**Status.** The chain u2: its identity *checked symbolically*; b_u2 *certified* in the sense of 7.1, that is
*conditional* on the ray reading of Lemma 2 and 3 and with the rounding margin of section 9 rerun for this chain
(above), not re-derived by hand. The true b: *numerical evidence*. L on E_η_m is still not computed (float64
`cone_ball`), so the closing test at 280 groups passes with an L that is not an enclosure. No sentence here says the
existence is proved.

**Controls.** `exb_identity.py --mutate=source|sign`: exit 1.
`exb_split.py --selftest ../../../choptuik-large-d-raw2/I1326-exist2/s2_n100_h2.npz --mutate=rec` (old chain),
`--chain u2 --mutate=ubad`, `--chain u2 --mutate=sign`: exit 1; `true --mutate=feas`: exit 1.
`exb_close.py --mutate=chain|low`: exit 1. `exb_round.py --mutate=up|exact32`: exit 1.

## 8. Step 8: the inverse of the shooting operator

**Statement.** Let F: X^G × ℝ → X^G be the shooting map of EXISTENCE_CONE.md §4, ℳ = [[J U(G,0) − I, v],[ψ, 0]] its
derivative on the orbit, Aℳ with A = A_fin ⊕ (−I) an approximate inverse (A_fin the inverse of the finite block of
degree ≤ k₁). If Z₁ = ‖I − Aℳ‖ < 1, then ℳ is invertible with ‖ℳ⁻¹‖ ≤ ‖A‖/(1 − Z₁). With ‖𝒮‖ the norm of the inverse
from Hernanz (45) to (47) (low and high degrees apart), residual ε and Lipschitz constant K₂ of DF on the ball of radius
ρ, if 4‖𝒮‖²K₂ε ≤ 1 and 2‖𝒮‖ε ≤ r ≤ 1/(2‖𝒮‖K₂) (r ≤ ρ), then F has a unique zero in the ball of radius r.

**Proof.** Newton–Kantorovich for a map with Lipschitz derivative (standard); Neumann series for ℳ⁻¹. The split of the
norm into the finite part (degrees ≤ k₁, inverted exactly by A_fin) and the tail (degrees > k₁: columns of JU(G,0)
bounded by the comparison flow, `cone_tail.py`, statement 2 of the note) gives Z₁ = max(rounding + outside + rows above
k₁, tail). ‖𝒮‖ ≤ max_c(Λ^lo_c + Λ^hi_c)/(1 − ε^hi) is (45) to (47).

**What the computer must supply.** The blocks U(c, b) for all node pairs (step 7, rigorous), the inverse A_fin, and from
the comparison flow the tail columns and the rows above k₁. With the conversion |f_m| ≤ 2e^(−mη) ‖f‖_∞ (Trefethen
Theorem 8.1, to be read) on E_η_a, C*_a ≤ 2/(1 − e^(−(η_a−η*))).

**Numbers in hand.** The note's S = 2.6×10⁵ (140 groups) and 5.1×10⁵ (280), with ε = 3.4×10⁻²⁴ and 3.0×10⁻²⁵ and K₂ =
1.4×10¹¹ and 4.2×10⁹ without the T-part. They were made by the code of step 7 and carry its gap.
`data/exist2_closing.csv` holds the closing rows of solution 1 (D = 4, 35 groups, n_c = 80), not of solution 2.

**Status.** Newton–Kantorovich and the Neumann series: *proved* (standard). The inputs: the finite part is *numerical
evidence* (step 7 fails as coded); the tail above k₁ is *certified* at degree 400 for the orbit, and Z₁'s part above k₁
and S are not supplied rigorously. The hand claim of the note, that the approximate inverse adds 5×10⁻³ to Z₁, rests on
statement 2 only.

## 9. Directed rounding for `cone_tail.py`

**Claim of the program.** Each stored float is at least the exact value of its formula from the stored operands. It
follows if every formula is a chain of nonnegative operations, monotone in its operands, and the relative error of the
unscaled result is below UP − 1 = 10⁻⁹ (UP = 1 + 10⁻⁹ applied at each stored value). `exgaps_round.py` shows it in five
parts (A to E, docstring):

1. One evaluation of B̄ (`Bbar.__call__`, the real code on the real grid) on a class `Tr` that carries a relative error
   bound per value with the rules for nonnegative operands (u = 2⁻⁵³: product e₁ + e₂ + e₁e₂ + u, quotient, sum, prefix
   sums of i terms: γ_i, 1 − ab with ab < 1/2). It refuses subtraction of two tracked values. Required: largest e of the
   outputs + 2u < 0.99 (UP − 1). Result: margin 3.84×10⁻¹¹ proved (in the scale of the 10⁻⁹ allowed).
2. The same code in exact rational arithmetic on a small grid against float64 and float32: float64 below its tracked
   bound, float32 not below (the comparison can fail).
3. The scalars of `run` (h, s̄, g₁, ε, fac, em) against mpmath at 60 digits: each on the side that makes the bound
   larger (smallest margin 9.8×10⁻¹⁵).
4. The cell weights and powers of `Bbar.grid` against exact values on the grids of the first steps.
5. The library functions of `run` and `edge` (exp, expm1, log1p, cosh, log, sqrt) on 3000 arguments against mpmath
   (largest relative error 1.11×10⁻¹⁶), and the T_n of `cone_defect.Shells` against the closed form in balls
   (1.2×10⁻⁵⁵).

**The schedule and the edge, by hand.**

- `schedule`. η(t) is a piecewise linear path from η₀ = 0.091165 at t = 0 to η_a = 0.22 at t = T. Its check is an arb
  computation of `rate_below`, a lower bound of υ over 3000 angle balls of radius (0.5/n)(1 + 10⁻¹²) per interval; the
  comparison against the path's need multiplies by (1 + 10⁻¹²). The margin of the check is +0.002731 (rate against
  need). The angular balls cover [0, π]: the largest gap of the grid is (0.5/n)π, inside the radius. So the rate is a
  true lower bound, *certified* in ball arithmetic.
- `edge`. The bound on |T_k|/cosh(kη*) over the sets x E_η₀ uses the largest of (|t−1| + |t+1|)/2 over 30000 sample
  angles (midpoints of n equal cells of [0, π]), plus the Lipschitz margin ρ = x cosh(η₀) π/(2n): every angle is within
  π/(2n) of a sample, and |dt/dθ| = x |sinh(η₀ + iθ)| ≤ x cosh(η₀), so the function moves by at most that. The program
  works in float64 with factors (1 + 10⁻¹²) on both c and the log. The floating error of the sample is about 10⁻¹⁵,
  three orders below the factor. *Proved* by this argument; not run in ball arithmetic.
- T_used = float(T)(1 + 10⁻¹⁵) is at least the true T (T_true − float(T) is below 10⁻¹⁶ relative; the note gives T to 25
  digits).
- The profiles are multiplied by (1 + infl) with infl = 10⁻⁶: this absorbs the rounding of the profile inputs (statement
  2 of the note holds for coefficient functions up to 10⁻⁶ above those of x̄).

**`Shells.bound` of `cone_defect.py`: a proved margin** (`exrig_shells.py`). The profile bounds on the sets ξE are
computed in float64 by three lines (u = 2⁻⁵³, N the Chebyshev degree, K the degree in the part variable):
`C = float(mid)`, `c = tensordot(C, u**arange)`, `V = hypot(c @ re.T, c @ im.T)`, and `err = (g · sumA + R) @ ab.T` with
g = 4(N + K + 8) 2⁻⁵³, sumA the sum of |C|, R the sum of the ball radii and `sl` = 1 + 10⁻⁹. Let m_kn be the exact
midpoints of the stored balls and p the part midpoint u₀. The exact value is f(u₀, s) = Σ_kn m_kn u₀^k T_n(t) (ball part
aside), t = (s − s_c)/h on the boundary of ξE.

*Statement.* At each angle point t_b, part i, function and shell, |V − |Σ m_kn u₀^k T_n(t_b)|| ≤ g/2 · Σ |m_kn| u₀^k
× |T_n(t_b)|, where V is the float value before the slack. With `sl`, the radii R (which are upper bounds of the ball
radii, so they cover the difference of the ball midpoints and m_kn, in exact arithmetic) and the Lipschitz terms,
`bound` is then at least the exact supremum of |f| over the part and the shell.

*Proof.* Every quantity is a finite sum of nonnegative terms or the modulus of a complex number, and the errors add in
the standard way (Higham, Accuracy and Stability of Numerical Algorithms, 2nd ed., sections 3.1 and 3.5, 4.2, and the
hypot bound).

1. Converting the 200-bit midpoint to float64 gives C_kn = m_kn(1 + ε), |ε| ≤ u.
2. The powers u₀^k of `u ** arange` (u₀ = (i + 1/2)/parts, a float): `numpy` calls the C library's `pow`, which is
   within 1 ulp in glibc, so at most 2u relative error is allowed for every k ≤ K (u₀ itself is computed once, error u).
3. The table T_n(t_b) stored as `re`, `im` carry at most 2u |T_n| absolute, measured 1.0×10⁻¹⁶ (check 2 below), the
   recurrence of `Shells.__init__` being stable for |t| on the ellipse is not proved: the table is compared with
   cos(n arccos t) in balls (check 2), not bounded by a theorem.
4. The dot product over k (length K + 1) and then over n (length N + 1): by the standard bound |fl(Σ x_i y_i) −
   Σ x_i y_i| ≤ γ_(n) Σ |x_i y_i|, γ_n = nu/(1 − nu). Composed, |c@re − Σ m u^k Re T_n| ≤ (γ_(N+K+2) + 3u + 2u)(1 + …)
   Σ |m| u₀^k |Re T_n|, and the same for im.
5. hypot(a, b) is within 1 ulp of the exact Euclidean norm (so ≤ u relative) and its input errors combine as √2 times
   the larger: total ≤ (√2 γ_(N+K+6) + 3u)(1 + 3u) Σ |m| u₀^k |T_n| ≤ 2(N + K + 8) u Σ |m| u₀^k |T_n|, which is g/2.
   (γ_(N+K+6) at N + K = 450 is below 5×10⁻¹⁴; the product 2(N+K+8)u is 1.0×10⁻¹³, g/2 is 1.2×10⁻¹³; the inequality √2 γ
   + 3u ≤ 2(N+K+8)u holds because √2 γ_n ≤ 1.5 n u for n·u ≤ 10⁻¹³.)
6. `g * sumA` in `err` is evaluated with `sumA` raised by `sl` = 1 + 10⁻⁹, and the nonnegative sums behind it (`A.sum`,
   `@ ab.T`) carry a relative error of at most γ_(N+1) ≤ 5×10⁻¹⁴ < 10⁻⁹, so the float `err` is at least g times the
   exact Σ |m| u₀^k ab_n, with ab_n the table's upper bound of |T_n| at the angle (it is at least |T_n| up to the table
   error of item 3, which `sl` covers). That is twice the error of item 5.
7. The radii R and r are used as upper bounds (`cd.up`), raised by `sl` the same way; the Lipschitz terms come from a
   proof that was not changed: the hull ρ of |T_n| over a cell of the angle grid and the derivative bound D of the
   Chebyshev series, each raised by `sl`.

So the float64 value plus `err` at the angle points is at least the exact modulus there, and the margin is a factor 2 on
the float error alone (g is twice the bound of item 5), with a further 10⁻⁹ relative from `sl`.

*What is checked.* `exrig_shells.py` replicates the three float lines (`replica`), and on planted Enc with 100-bit
midpoints and radii (kinds `decay` and `cancel`, the latter the Chebyshev series of a polynomial with real roots, so
that the sum cancels by 10³ or more):

| check | what | result |
|---|---|---|
| 1 | `replica` equals `Shells.bound` bit for bit | true |
| 2 | stored T_n(t_b) against cos(n arccos t_b) in balls, relative, at N = 40 and N = 460 | 1.00×10⁻¹⁶ and 8.28×10⁻¹⁷, allowed 2.2×10⁻¹⁶ |
| 3 | the float value against the exact modulus at every angle, part, function and shell, in units of g Σ \|m\| u₀^k \|T_n\| | largest ratio 1.622×10⁻², must be below 1/2 |
| 4 | `bound` against the exact modulus at 1200 random boundary points | 0 of 4800 above the bound |

Mutations (each exit 1): `f32` (float32 arrays: check 3), `nog` (g = 0: check 3), `nolip` (no Lipschitz term and 6
angles: check 4). Plain run exit 0, 4 s; `--bign 460` exit 0.

**Status.** *Proved* (a Higham-type margin, by hand) for the three float lines of `Shells.bound`; the constants are
*numerical evidence* to the extent that the powers' 2 u and the table's 2 u are read from library guarantees and tests,
not proved; the claim is not a rewrite in ball arithmetic. What stays *not proved*: the library `power` and the
recurrence table are tested (check 2, largest error 5 times below 2u), not bounded by a theorem.

**Status.** Margin *proved* for B̄ and the scalars, *proved* by hand for `edge`, *certified* (ball arithmetic) for
`schedule`; a margin argument, *proved* given the library guarantees stated, for `Shells.bound` (above).

## 10. What the gaps come to

| gap | where | closes by | size |
|---|---|---|---|
| c₁ > 0 on [0, 1] along the stored orbit (H1): done, 3.7 | step 1 | Lipschitz constant of ĉ over the tube, for the fixed point | from step 6 |
| `Shells.bound` float64: margin proved from library guarantees (section 9) | rounding | interval sums, or the `Tr` method, to drop the guarantees | days |
| `cone_ball` float64, L on E_η*, and the growth b | steps 6, K₂ | rigorous run on E_η_m | days; the cost of the run of step 6 |
| step 7: Δ inside the entries of V, time interpolation of B, float64 entries | step 7 | recursion of section 6, a bound for the interpolation, interval P | the same cost as the matrix pass itself: 90 to 500 h |
| Z₁ above k₁, S | step 8 | from step 7's matrices | as step 7 |
| b below 4.8×10³ for 140 groups (7.2 gives 1.5×10⁴), L on E_η_m | K₂ | more of the chain's cancellations kept, or 280 groups; the run of step 6 for L | days |

Where a step fails: **step 7**, as coded (it drops Δ); and the **K₂** closing test, which fails with the enclosed b
(7.1) and, with the chain u2 (7.2), at 140 groups; at 280 groups it passes with u2 (by 3.6). Step 6's argument is
complete, and its run is not rigorous. The remaining steps are proved.

## 11. Reproduce

```
python3 solver/rt/exgaps_step1.py               # exit 0; --mutate=mass|flow|dict|ric|e5|e4 exit 1
python3 solver/rt/exgaps_bbar.py                # exit 0; --mutate=sign|drop|skap|table|bar|ref|cd exit 1
python3 solver/rt/exgaps_compose.py             # exit 0; --mutate=first|swap|drift|gauge exit 1
python3 solver/rt/exgaps_tpart.py               # exit 0, 93 s; --mutate=sign|nox|dist|bern exit 1
python3 solver/rt/exgaps_round.py               # exit 0, python-flint needed; --mutate=up|cumsum|exact32|const|lowprec exit 1
python3 solver/rt/exrig_pivots.py --J 4         # exit 0, 25 s (--J 6: 329 s); --mutate=e1|e2|e3 exit 1
python3 solver/rt/exrig_e5.py                   # exit 0; --mutate=e3|e5|swap exit 1
python3 solver/rt/exrig_shells.py               # exit 0, 4 s; --mutate=f32|nog|nolip exit 1
python3 solver/rt/exrig_interp.py               # exit 0, 13 s (--orbit ORBIT.npz adds the float64 part); --mutate=noexp|nodes exit 1
python3 solver/rt/exrig_h1.py --share R/4 --csv h1_R.csv   # R = 0..3, 87 min each; --first 0 --last 1 --mutate=noone|shift|err|coarse exit 1
python3 solver/rt/exb_identity.py               # exit 0; --mutate=source|sign exit 1
python3 solver/rt/exb_split.py --selftest s2_n100_h2.npz --chain u2      # exit 0; --mutate=ubad|sign exit 1 (old chain: --mutate=rec)
python3 solver/rt/exb_split.py bbar prof_a.npz,...,prof_e.npz --float s2_n100_h2.npz --procs 3 [--chain u2] --csv bbar.csv   # 90 s, u2 203 s
python3 solver/rt/exb_split.py true s2_n100_h2.npz --times 0.949 --csv true.csv   # the dual norms; --mutate=feas exit 1
python3 solver/rt/exb_split.py true s2_n100_h2.npz --times 0.00357,0.01071,...,0.99643 --names nq,nw --csv scan_R.csv   # 140 centers (j + 0.5) / 140, split in 3 processes; about 1.7 h
python3 solver/rt/exb_close.py bbar_old.csv bbar_u2.csv --true true.csv --scan scan_0.csv,scan_1.csv,scan_2.csv   # exit 0 (about 3 min); --mutate=chain|low exit 1
python3 solver/rt/exb_round.py                  # exit 0, python-flint needed; --mutate=up|exact32 exit 1
python3 solver/rt/exrig_tpart.py prof_a.npz,...,prof_e.npz --float s2_n100_h2.npz   # exit 0, 50 min; --every 28 --mutate=coef|nocosh|notau exit 1
```

`prof_a.npz` to `prof_e.npz` and `s2_n100_h2.npz` are in the folder `I1326-exist2` of the raw-data repository
(`git clone https://github.com/nmoinvaz/choptuik-large-d-raw2`), and the logs of this branch's runs in `I1326-exrig-dh370`. The
commands run from the repository root with the venv of SETUP.md and python-flint.
