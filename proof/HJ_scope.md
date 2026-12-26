# (H-J) below ln n₀ = 73.89: scope (#366)

Theorem B(1)'s chain ([B_chain.md](B_chain.md) §15) uses Lemma J (§14), whose hypothesis (H-J) needs the
light-cone-gauge solution on the Stokes segment (1, x*], x* = (n u*)^{1/2}, u* = 0.0081. Lemma J is certified only from
the full-mode record of Lemma LC at ln n₀ = 73.89. Below that, Lemma LC runs in arc mode, which stops at |x| = n^0.3
([B8_arc_review.md](B8_arc_review.md) §10). This note says what Lemma J reads on the segment, lists the routes to (H-J)
for ln n₀ from 45 to 73.89, and gives the numbers of a probe. It is a scoping note, not a proof. Written by Claude
(Anthropic) under Nathan Moinvaziri's direction and not checked by a mathematician. Status words as in
[AGENTS.md](../AGENTS.md). Scripts: `solver/proof/hj_probe.py` and `b8m_lc.py`, `b8m_lcj.py`, `b8m_lc_numcheck.py`,
which since #366 take the outer radius as an option (`--kappa1=`, `--zb=`; §3.6, §3.7).

## Verdict

- **Lemma J needs Lemma LC's class 𝒦_h on every band of (1, x*], and the far band F is the only one that reaches past
  |x| = 20.** In arc mode F ends at n^0.3, where ρ = (1 + x)²/n is n^{−0.4} (e^{−18} at ln n₀ = 45). x* has ρ = 0.0081.
  *Proved* (by reading `b8m_lcj.py`, §1).
- **Route 2 (full-mode Lemma LC with the outer radius held at Z_B = 0.00849981, Lemma D′ of B_chain.md §1) gives (H-J)
  at ln n₀ = 73.89, 50, 45, 40, 30 and 20 (§3.7), and every n ≥ n₀.** The closure and the Lipschitz matrix pass (ratios
  at most 0.990; θ = 0.7355 at 73.89 to 30, 0.7365 at 20) and Lemma J's θ is 0.17593 at 73.89 to 30 and 0.17617 at 20
  (θ₀ at most 2.3×10⁻³). The run at 73.89 reproduces the stored record, Lipschitz file and Lemma J file bit for bit
  apart from the radius fields and times; the run without the option does too. Lemma D′ for Lemma LC and Lemma J is
  written (§3.6). The status is *certified* (computer-assisted; trusted code `b8m_lc.py`, `b8m_lcj.py`, the lemma of
  §3.6). It was reviewed in [P2_review.md](P2_review.md) at 73.89, and below 73.89 and for the option in
  [HJ_review.md](HJ_review.md). The probe's numbers at 14 and 16 (§3.3) were not rerun with the option and stay
  *numerical evidence*.
- **The route stops at u* near 0.01, not at n₀.** At ln n₀ = 45 full-mode Lemma LC closes at ρ_max = Z_B =
  0.0085, 0.0090 and 0.0095 and fails on "c lower bound" at 0.0101 and above (§3.3). The levers of P7_scope.md 4.4
  (u* = 0.04) need a route that does not use the F band of B8: Route 1.
- **Nothing in (H-J) binds the chain between 45 and 73.89. Two other links do.** The command `b5_bounds.py` certifies
  B5(1)'s super-solution only for `--n0exp` at least 54, because of an a priori radius ρ_W = 10¹² that the script pads
  by max(ε₀, τ₀). With ρ_W = 10⁶ it is certified at 50 and 45 with the same Perron norm (0.9664) (§3.4). B7's margin
  sets 89.75 with the present constants (B_chain.md §8.3, not rerun). Both are *numerical evidence* and not in the
  notes.
- **Decision:** Route 2 is done for (H-J) at ln n₀ ≥ 20 (§3.7, §4). What binds the chain below 89.75 is B5(2) and B7,
  not (H-J). (B_chain.md §16 has since moved u* and taken the exact flow in B5(2): 84.60, still set by B7.)

## 1. What Lemma J uses on (1, x*]

All line numbers are `solver/proof/b8m_lcj.py` as of the commit that added the radius option (#366).

**The class.** `rec["hyp"]` holds Lemma LC's constants h per band and component (V, S, b = R̂_β, c) for the bands N0,
Na, L, Nb, F. Line 52: `SEG = ("L", "Na", "Nb", "F")`, the bands that contain (1, x*]. `build_dq` (line 116) rebuilds
the nodes G (= G₁ + G₂, with the L form of B_chain.md §13.3 on L), ĝ, F_c and [xc′P] of the remainder equations, with
each remainder R_j replaced by its class bound h_{j,r}w (`LC.wB`), and forward-differentiates them. A node `DQ.g[j]` is
the coefficient ℓ_j of |v_j| in the secant bound |δnode| ≤ Σ_j ℓ_j|v_j|, v = Ψ_out = R⁺ − R⁻. The inverses' lower bounds
are held fixed. So the class enters only as the size at which the secant coefficients are bounded.

**What is read from it**, quantity by quantity:

| quantity | where | value at 73.89 (`b8m_lcj.log`) | bands | depends on h |
|---|---|---|---|---|
| ℓ_{G,j}, ℓ_{F_c,j}, ℓ_{ĝ,j}, j ∈ {V, S, b, c}, times the shape s_j | `supseg` (265), rows of Γ (313–321) | Γ_{S,S} 0.046, Γ_{S,c} 0.024, Γ_{S,V} 1.4×10⁻³, Γ_{c,S} 0.109, Γ_{b,c} 34.3 | sup over L, Na, Nb, F | yes |
| the pseudo-component sup_{[1,x]}\|v_c′\| (cp) | `cpL` (293) | enters Γ_{S,j} and Γ_{c,j} on L | L | yes |
| hH = sup‖H′‖ ≤ ‖η‖/((n − 1)(1 − ‖Γ‖)), and kb = (1 + hH)/(1/2 − hH) | 286–288 | 0.1080, 2.827 | sup over SEG | no (series data) |
| ‖Λ⁻¹(x*)‖ = ‖(A^K)⁻¹D^K‖ | 299 | 9.533×10⁻³ | F | no |
| \|Φ⁻(x*)\|, with \|xR_S′\| from the derivative bound D0["S"] of `LC.evaluate` | 300–301 | 2.000 | F | yes (through D0, S, c, β) |
| endpoint coefficients e_j at x* | 307–311 | enter Γ_{S,j} | F | yes |
| Γ₀ (the a priori norm on (1, 1 + δ/2]) | 333–342 | θ₀ = 5.8×10⁻⁵ | L | yes |
| u* ≤ Z_B = R_out(n₀)²/n₀ | 236 | 0.0081 ≤ 0.0085 | geometry | no |

The Perron root of Γ is θ = 0.1759 (weights b 1, V 0.0215, c 1.3×10⁻³, S 6.4×10⁻⁴). The largest loops are S → V → S
(5.94 × 1.4×10⁻³) and the self-coupling of S (0.046). As far as I read, n₀ enters Lemma J through nf = n₀/(n₀ − 1),
through `GeoLC` (the bands' boxes) and through h.

**Not used.** No constant of B5(1) or B5(2) is read by `b8m_lcj.py`. B5's variables enter only through the definition of
the label (Φ = C⁻¹(xY′ − [xc′P]), line 301). Lemma J is therefore a statement about Lemma LC's class on (1, x*].

**Why an arc record cannot serve** (*proved*). In arc mode the band F is {20 ≤ |x| ≤ n^γ₀}, γ₀ = 0.3, with ρ_max = (1 +
n^γ₀)²/n. The segment leaves it at |x| = n^0.3, where x*/n^0.3 = u*^{1/2}n^{0.2} (table below). The endpoint terms
(Linv, Φ⁻, e_j) are read at x*, which is outside. `b8m_lcj.py` refuses an arc record (line 225) for this reason.

| ln n₀ | n^0.3 | x* | x*/n^0.3 | ρ at n^0.3 | ρ at x* |
|---|---|---|---|---|---|
| 45 | 7.29×10⁵ | 5.32×10⁸ | 7.29×10² | 1.5×10⁻⁸ | 0.0081 |
| 50 | 3.27×10⁶ | 6.48×10⁹ | 1.98×10³ | 2.1×10⁻⁹ | 0.0081 |
| 73.89 | 4.24×10⁹ | 9.98×10¹⁴ | 2.36×10⁵ | 1.5×10⁻¹³ | 0.0081 |

(`hj_probe.py segment`; the ρ column is (1 + n^0.3)²/n, about n^{−0.4}.) The F-band constants differ by a lot between
the two modes: at ln n₀ = 50 in arc mode h_{S,F} = 1.89×10⁵ and h_{β,F} = 2.22×10⁵, against 4.12×10⁷ and 4.12×10⁶ in the
full-mode record (raw `I366-mac/followups/F3_lc_arc_L50.log`, `b8m_lc_K4.log`). The arc record therefore says nothing
about the part of F between n^0.3 and x*.

## 2. Routes to (H-J) on (n^0.3, x*]

Statuses are of the statement "this route gives (H-J) for ln n₀ in [45, 73.89]".

### Route 1. B5(1)'s state bound, with a new flat estimate for the jump on the real segment

*Idea.* B5(1) gives |W_j| ≤ x_j m_j/n for W = Y_out − Z_in on 𝒲⁺_n, which contains the real segment z ∈ [n^{−0.4}, Z cos
κ = 0.00812], that is x ∈ [n^0.3, 0.0901 n^{1/2}], which contains (n^0.3, x*]. So both Y⁺ and Y⁻ lie within O(1/n) of
the inner lateral sums there, and the secant coefficients of Ψ_out are those of the inner variational equation (B5's
Jacobian blocks) plus O(1/n). The contraction of T₀ then has to be proved in B5's variables on the real segment, with
the fast kernel e^{−(1/(2z) − 1/(2u))} integrated backward from u*, and glued at |x| = n^0.3 to the arc-mode certificate
on (1, n^0.3].

- **Certified:** B5(1) for ln n ≥ 73.89 (B5_inner.md §5.2); lemma L for the inner jump (B_chain.md §2); Lemma J's
  structure on (1, n^0.3] only after `b8m_lcj.py` is changed to accept an arc record for that part.
- **Missing:** (a) the outer analogue of lemma 6a's flat estimate (B_chain.md §7, "Route") in (P, Φ, C, ϑ): Γ matrix of
  the secant blocks of `b5_formulas.jac_blocks` on cells of [r_n, u*], with the real-axis kernel; (b) the interface at
  |x| = n^0.3, the change of variables (V, S, β, c) ↔ (P, Φ, C, ϑ) (B8_constants.md §8.2) with the weights of Lemma J's
  norm on one side and B5's m_j on the other; (c) B5(1) itself below 73.89: the a priori radius of `b5_bounds.py`
  lowered from 10¹² to 10⁶ (§3.4); (d) an `--outer=arc` mode of `b8m_lcj.py` for (1, n^0.3]; (e) review and, ideally, a
  second implementation of (a) and (b).
- **Cost:** about 400 new lines (a new script of the `b5_jump.py` family and the interface), a rerun of `b5_bounds.py`
  (about 1 s per row) with the lower radius (§3.4), and a review of the glued norm. Weeks of agent work. Runs
  are minutes.
- **Why it could be worth it:** it does not use the F band of B8. B5's kernel on the real axis decays at rate 1/2 per
  unit of 1/z, against sin κ/2 = 0.148 on the sector where its Perron norm is 0.966 (B5_inner.md §5.2), so the loops
  through the fast row should have about 3 times more room on the real segment (*conjecture*, by hand, not computed). It
  would serve u* above 0.01 (the levers of P7_scope.md 4.4, u* = 0.04).
- **Status:** *conjecture*.

### Route 2. Full-mode Lemma LC at lower ln n₀ with the outer radius held fixed

*Idea.* `GeoLC` takes the full-mode outer radius R_out = (κ₁ n₀/(cos κ ln n₀))^{1/2}, so that ρ_max = (1 + R_out)²/n₀
grows as ln n₀ falls (κ₁ = 0.6 fixed). Lemma D′ (B_chain.md §1) fixes R_out(n₀)² = Z_B n₀ with Z_B = 0.0085 instead:
κ₁ = 0.6 ln n₀/73.89. Then ρ_max(n) = (1 + (Z_B n)^{1/2})²/n decreases in n and every constant proved at n₀ holds for
n ≥ n₀. Lemma LC and Lemma J are rerun unchanged at the lower ln n₀.

- **Certified:** Lemma LC (θ = 0.7355) and Lemma J (θ = 0.1759) at ln n₀ = 73.89, where κ₁ = 0.6 is this choice.
- **Run in the probe (§3.3):** the unchanged closure, Lipschitz matrix and Lemma J, with `GeoLC`'s `kappa1` set by a
  patch of the module attribute (since replaced by the option, §3.7). Closure at 14, 16, 20, 30, 40, 45, 50.
- **Done in #366 (§3.6, §3.7):** (a) the option `--kappa1=A/B` (or `--zb=Z`) in `b8m_lc.py`, `b8m_lcj.py` and
  `b8m_lc_numcheck.py`, with κ₁ and Z_B in the records and a refusal of a record with another radius; (b) Lemma D′
  stated and read against every use of n₀, nf, ln n and R_out; (c) the closure with `--lip` and Lemma J at 73.89, 50,
  45, 40, 30 and 20; (e) `b8m_lc_numcheck.py` at 45.
- **Missing:** the independent review of (b) and of the radius check (d); the closure below 20 with `--lip`; the chain's
  other links (§4).
- **Cost:** about an hour of code and text, as forecast. Runs per ln n₀, one process: closure with `--lip` 260 s with
  four jobs at once, Lemma J 5 s.
- **Limit:** u* ≤ Z_B, and Z_B itself is limited by Lemma LC's closure (§3.3).
- **Status:** *certified* (computer-assisted; trusted code `b8m_lc.py`, `b8m_lcj.py`, `b8_alg.py`, and the lemma of
  §3.6) for ln n₀ = 73.89, 50, 45, 40, 30, 20; it was reviewed in [P2_review.md](P2_review.md) at 73.89 only. **Not
  reviewed** for the option and §3.6. Below 20 it is *numerical evidence*.

### Route 3. A separate continuation from n^0.3 to x*

Two readings; neither is worth doing before Route 2.

- **3a. A new band F₂ = {n^0.3 ≤ |x| ≤ x*} bootstrapped from the arc record's data on |x| = n^0.3.** The fast components
  cannot be continued forward along the real axis (they grow), so B8's paths from 0 along the ray arg x = α and then
  along the arc of radius |x| are needed, and those paths cross every smaller radius. A bootstrap on F₂ alone is
  therefore Route 2's F band with the other bands copied from the arc record. It saves a minute of closure and costs a
  splice of two records. *Not recommended.*
- **3b. Transport the jump along (n^0.3, x*] by its own linear equation** and show its fast part at x* cannot vanish
  unless Ψ_out(n^0.3) = 0. This is queue item 5, the transport of the jump with error control (B_chain.md §7, last
  paragraph), which Theorem B(1) was restated to avoid. Missing: everything. *Conjecture* that it is possible.

## 3. The probe

`solver/proof/hj_probe.py`. Numerical evidence, not a certificate. Forecast first
(`I366-hj/forecast.md`, written before the runs and scored there), results after.

```
python3 hj_probe.py segment            # §1's table
python3 hj_probe.py report             # §3.1, §3.2
python3 hj_probe.py route2 L0 [--lip|--nolip] [--noj] [--jonly] [--zb=Z] [--jmut=NAME] [--dir=DIR]   # §3.3
python3 hj_probe.py check [--mutate=ustar|scale|coef|member]                                      # §3.5
```

### 3.1 The quantity Lemma J needs, from the series alone (independent of the bound algebra)

At x*, with Z^K = Z⁴ (b8m_formal's series at the centre of the parameter box), evaluated in mpmath at 80 digits. Norms
are the induced ℓ¹ norms of the harmonic vectors. The bound algebra's values are those of `b8m_lcj.json`, which are
bounds over the parameter box and over the band.

| quantity | series state at x* (ln n₀ = 45, 50, 73.89 alike) | certified bound (73.89) | ratio |
|---|---|---|---|
| ‖Λ⁻¹(x*)‖ | 7.955×10⁻³ | 9.533×10⁻³ | 0.83 |
| \|Φ⁻(x*)\| | 0.694 | 2.000 | 0.35 |
| sup‖H′‖ at x* | 0.0905 | 0.1080 | 0.84 |

The three numbers agree at ln n = 45 and 73.89 to 10⁻⁹ relative (check C1b): at fixed u = x²/n the series state depends
on n only through ε = 1/n, which is 10⁻²⁰ at ln n = 45. So nothing in the series data of Lemma J changes with n₀ in this
range. The certified bounds exceed the values by factors of 1.2 to 2.9.

### 3.2 What each route gives on the segment

Points: 8 geometric points on (n^0.3, x*], ending at x*. R is the remainder proxy Z⁸ − Z⁴ (series orders 5 to 8), which
is the first four omitted orders of the formal solution. It is not the true remainder: it leaves out the exponentially
small fast content. Ratios are |R_j|₁/(h_{j,F}w), w = θρ⁵ (V and c: ρ⁵), against the F-band constants of the record.

| ln n₀ | route | what it supplies | numbers |
|---|---|---|---|
| 45, 50, 73.89 | 𝒦_h of the full-mode record (73.89 certified; Route 2 at 45, 50) | membership of the true solution in the class Lemma J reads | max over the segment: V 1.54×10⁻³, S 4.29×10⁻³, b 4.04×10⁻², c 5.09×10⁻³ (h identical to 7 digits in the three records) |
| 45, 50 | arc record | nothing on (n^0.3, x*] | h_{S,F}, h_{b,F} smaller by 218 and 19 than the full record, valid only up to n^0.3 |
| 45, 50, 73.89 | B5(1), `b5_bounds_k0.3_Z0.0085.log`, leading data of B5_inner.md §5.2 (x = 169.9, 3.98×10⁴, 8.24, 15.5) | W = Y_out − Z_in, B5's variables | max over the segment of \|W_j\|/(x_j m_j/n): P 1.9×10⁻³, Φ 2.1×10⁻³, C 0.413, ϑ 0.417 |

The first row is the evidence that Lemma J's hypothesis, R^± ∈ 𝒦_h on F up to x*, is not tight: the first omitted orders
use at most 4% of h (b, the tightest) at every point of the segment, and the ratio varies by under 4% along the segment
because R and w both scale like ρ⁵. The third row shows B5(1)'s bound is 500 times above the actual W_Φ (W_Φ ≈ 76.56 εz,
the leading datum φ₁ of B8_constants.md §8.2) and only 2.4 times above W_C and W_ϑ (3.2313 ε and 6.4625 ε).

### 3.3 Route 2: the run

All with `--rA=2e-6 --rW=2e-6`, K = 4, the unchanged `b8m_lc.py` and `b8m_lcj.py`. Raw files:
folder `I366-hj/` of the raw-data repository.

| ln n₀ | Z_B | closure | Lemma LC: d₀, Lipschitz θ | Lemma J θ (θ₀) | time (closure, with `--lip`) |
|---|---|---|---|---|---|
| 73.89 | 0.0085 (κ₁ 0.6) | closes, ratios ≤ 0.990 | 3.586×10⁶, 0.7355 | 0.17593 (5.8×10⁻⁵) | 221 s |
| 50 | 0.0085 | closes | 3.586×10⁶, 0.7355 | 0.17593 (5.8×10⁻⁵) | 184 s |
| 45 | 0.0085 | closes | 3.586×10⁶, 0.7355 | 0.17593 (5.8×10⁻⁵) | 185 s |
| 40 | 0.0085 | closes | 3.586×10⁶, not run | 0.17593 | 85 s (closure only) |
| 30 | 0.0085 | closes | 3.586×10⁶, not run | 0.17593 | 85 s |
| 20 | 0.0085 | closes | 3.587×10⁶, not run | 0.17617 | 85 s |
| 16 | 0.0085 | closes | 3.600×10⁶, not run | 0.17774 | |
| 14 | 0.0085 | closes | 3.727×10⁶, not run | 0.18093 | |

Controls:
- The patched runner at 73.89 reproduces the certified record (`hyp`, `ratio`, `lip`, kernel) and `b8m_lcj.json` exactly
  apart from `time` (θ = 0.17592968265407846 in both).
- At ln n₀ = 45 the pushed radius fails, as it must: Z_B = 0.04 fails in `kernel_lc` ("ray decay margin s_* not
  positive"), and Z_B = 0.011, 0.0105 and 0.0101 each fail on "c lower bound on F" in the closure. Z_B = 0.0090 and
  0.0095 close at 45, so the limit of Lemma LC's closure lies in (0.0095, 0.0101).
- `b8m_lcj.py --mutate=kernel`, `--mutate=Om` and `--mutate=ustar` at 45 on the Route 2 record: θ = 3.5×10¹⁷ and 283
  (caught, exit 0 as the script defines it) and exit 1 (u* = 0.009 above Z_B = 0.0084998).

What this does not show: the Lipschitz matrix below 45 (Lemma LC's own contraction there), the numeric check of the form
of the bounds (`b8m_lc_numcheck.py`) at the new parameter, and any n₀ above 73.89.

### 3.4 B5(1) below 73.89 (a side result; the route is not B5(1))

`b5_bounds.py --kappa=0.3 --Z=0.0085 --n0exp=E` (`--n0exp` is the exponent the run assumes: ε₀ = e^{−E}, τ₀ =
e^{−0.6E}). One run per row, about 1 s each.

| E | a priori radius ρ_W | Perron norm Λ | super-solution |
|---|---|---|---|
| 73.89 (stored log) | 10¹² | 0.9664 | certified |
| 55 | 10¹² | 0.9855 | certified |
| 54 | 10¹² | 1.0017 | certified |
| 53 | 10¹² | 1.0322 | not certified |
| 50 | 10¹² | 1.4838 | not certified (R_Φ 1398, largest L entry 1.09×10³) |
| 45 | 10¹² | | crashes: `ZeroDivisionError: singular matrix in solve()` in `jac_blocks` |
| 50 | 10⁶ | 0.96636 | certified |
| 45 | 10⁶ | 0.96637 | certified |

The loss is the padding. `run` (line 461) widens every state cell by ρ_W·max(ε₀, τ₀), the a priori size of W, and τ₀ =
n^{−0.6} > ε₀. With ρ_W = 10¹² the pad is 5×10⁻⁸ at E = 73.89 and 8.5×10⁻³ at E = 54. The script checks that every
component of the super-solution is at most ρ_W (line 523), and the largest, x_Φ, is about 10⁵, so ρ_W = 10⁶ is
admissible. The last two rows call `b5_bounds.run(..., rhoW=arb("1e6"))` in-process, since the command line has no
option for ρ_W (`I366-hj/b5_rhoW_test.py`). The ε-part ℓ_j stays at most 5×10⁻⁷ in all rows. *Numerical evidence* (one
run per row, not reviewed; the other conditions of B5_inner.md §5.3 and the data of B8's (H8)(ii) at 45 were not
rechecked).

### 3.5 The checks and their controls

`python3 hj_probe.py check` (exit 0) runs, at 80 digits:

| check | what it tests | known answer |
|---|---|---|
| C0 | u* ≤ Z_B = 0.6/(cos 0.3 · 73.89) | 0.0081 ≤ 0.0085 |
| C1 | series data at x* below the certified Linv, Φ⁻, hH of `b8m_lcj.json`, and within a factor 2 for Linv, hH | the certificate |
| C1b | the same data at 45 and 73.89 equal to 10⁻⁹ | n-independence at fixed u |
| C2 | `b8m_formal.check_model_residual` at K = 8: residual exponents 9 and 8 | the model |
| C3 | W_Φ/(εz) = 76.560, W_C/ε = 3.2313, W_ϑ/ε = 6.4625 at the smallest segment point, to 10⁻⁴ | B8_constants.md §8.2 (T), computed by `b5_data.py` |
| C4, C4b | the proxy R sits inside 𝒦_h (max ratio 0.0404); scaled by 1/max it reaches ratio 1 | the planted scale |

Mutations (each must exit non-zero):

| command | result |
|---|---|
| `check --mutate=ustar` (u* = 0.009) | exit 1, C0 fails |
| `check --mutate=scale` (‖Λ⁻¹‖ × 100) | exit 1, C1 and C1b fail |
| `check --mutate=coef` (b8m_formal's Ω Δ term × 1.001) | exit 1, C2 and C3 fail (Φ 76.618 against 76.560) |
| `check --mutate=member` (R × 10⁶) | exit 1, C4 and C4b fail (max ratio 4.04×10⁴) |

### 3.6 Lemma D′ for Lemma LC and Lemma J

*Statement.* Let κ = 0.3 and Z_B := 0.6/(cos κ · 73.89) = 0.00849981 (B_chain.md §1's Z_B = 0.0085, rounded up). Let L₀
= ln n₀ be one of the values of §3.7, for which `b8m_lc.py 4 L₀ --kappa1=0.6/73.89 --lip` closes (κ₁ = 0.6 L₀/73.89, so
R_out(n₀)² = Z_B n₀). Then, for every n ≥ n₀:
1. Lemma LC (B_chain.md §13.1, parts 1 to 3, the double sector included) holds with the constants h, h_Sp, d₀ and the
   Lipschitz bound θ of that record, on the sector with |x|² ≤ Z_B n;
2. Lemma J (§14) holds with the θ and θ₀ of `b8m_lcj.py --kappa1=0.6/73.89` at L₀, at every u* ≤ Z_B with u* n₀ > x_F²
   (u* = 0.0081, x_F = 20).

*Proof.* Read from `b8m_lc.py`, `b8m_lcj.py`, `b8_alg.py` and `b8m_bounds.known` (every use of `n0`, `nf`, `la.log(n)`,
`Rout` and `rho_max` in them; `b8m_atoms.atoms(K, rA, rW)` takes no n).

(a) *The radius.* R_out is read at `b8m_lc.py` 153 (full mode; `la.log(n)` there is ln n₀ = L₀, which cancels κ₁'s
factor L₀), 157 and 158 (arc mode, which the option refuses) and 161 (ρ_max = (1 + R_out)²/n₀). ρ_max is the ρ of the F
box (183). That box's ρ enters `b8_alg.from_desc` as ρ^{j−j_min} (j ≥ j_min) and the second option of `term_sup` on F,
and `kernel_lc` at 264 (N_F) and 267 (g_F). `b8m_lcj.py` reads R_out once, at 236 (u* ≤ Z_B). Nothing else reads it.

(b) *ρ ≤ ρ_max on F for every n ≥ n₀.* For |x|² ≤ Z_B n, ρ = (1 + |x|)²/n ≤ (n^{−1/2} + Z_B^{1/2})², which falls in n,
and its value at n₀ is ρ_max. This is where R_out(n₀)² = Z_B n₀ is used. Any κ₁ gives a Z_B := R_out(n₀)²/n₀ and the
same argument; κ₁ ∝ L₀ makes Z_B the same for every L₀, so that u* ≤ Z_B holds and ρ_max stays at 0.0085. Nothing needs
more than ρ ≤ ρ_max on F: the other boxes have X ≤ X_hi, so ρ = X²/n ≤ X_hi²/n₀.

(c) *Every other n.* The bound algebra keeps terms c X^a θ^b n^e and evaluates a sup only for e ≤ 0 (`term_sup` returns
None, hence "unbounded", otherwise): n^e ≤ n₀^e, and on F, X^a n^e = X^{a+2e}ρ^{−e} ≤ X_lo^{a+2e}ρ_max^{−e} (a + 2e ≤
0). So the n of the bound algebra is monotone by construction. The n that is outside it:

| where | n enters as | for n ≥ n₀ |
|---|---|---|
| `b8m_lc.py` 255, 336; `b8m_lcj.py` 253 (nf, used at 258, 523, 286, 315, 329, 330, 340) | n₀/(n₀ − 1) | 1/(n − 1) ≤ nf/n and n/(n − 1) ≤ nf |
| 264 N_F, 267 g_F | (1 − 1/n₀), ρ_max, nf | lower bound of (n − 1)r²/Q_r for r ≥ x_F with ρ ≤ ρ_max, and \|D_r\| ≤ nρ_max q_F^{1/2}; (b) |
| 280 | Σ c n₀^{−j} r^m for Neta, det − 1, Γ | c ≥ 0 and j ≥ 0 in all 306 terms (`hj_probe.py monotone`) |
| 294, 305 | N_p = (n₀ − 1)r²/Q, K_r, g | H_p falls, N_p and s_* rise with n, so K_r and g fall |
| 318 N_L, 518 h_Sp | (n₀ − 1)(1 − c₁δ/2)/2 − η_L | N_L rises, η_L falls |
| 523 | nf/n₀ = 1/(n₀ − 1) | ∫₀ʳ(t/r)^{n−1}dt/t = 1/(n − 1) |
| 539 (d₀) | Σ \|c\| n₀^{K+1−j}/m for ρ₄ | j ≥ K + 1 = 5 in all 26 terms (`hj_probe.py monotone`) |
| `lipschitz` | the same terms, perturbed | the entries are slopes of sums of terms with nonnegative coefficients, each no larger at n |
| `b8m_lcj.py` Γ, Γ₀ | nf, h_H = ‖η‖nf/(n(1 − ‖Γ‖)) | every entry is no larger at n; so is θ at the fixed Perron weights |
| `b8m_lcj.py` 236 | u* ≤ Z_B | x*(n) = (nu*)^{1/2} ≤ (Z_B n)^{1/2} = R_out(n), so the segment stays in the sector |
| `b8m_lcj.py` 240 (new) | u* n₀ > x_F² | x*(n) ≥ x*(n₀) > x_F, so the endpoint terms are read in F; the check is new |
| `b8m_lc_numcheck.py` | n = 1000, explicit | not part of the certificate; the radius only picks the record |

(d) *Conclusion.* The closure P(h) < h, the Lipschitz matrix and Lemma J's Γ are computed with upper bounds at n₀ of
quantities that are monotone in n as in (c), on a domain that (b) puts inside the F box. So they hold for every n ≥ n₀,
and the class K_h(n) is mapped into itself by T with Lipschitz constant θ < 1. ∎

*No constant fails to be monotone.* The record's constants themselves differ by n₀ (h_Sp is 6.0×10⁻⁷, 0.092, 1.12 at ln
n₀ = 73.89, 50, 45, and 3×10⁵ at 20), but each is an upper bound valid from its own n₀ on, and it is the larger at the
lower n₀ because N_L(n₀) is smaller.

*Numerical cross-check* (`mono_check.py` in the raw folder of §3.7, not a proof): the closure map P evaluated with the h
of the ln n₀ = 45 record at ln n₀′ = 50, 73.89, 100 and 200 (same Z_B) is nowhere above its value at 45, and the kernel
constants (g_F, K_F, H_F, g_Na, g_Nb, η_L) are nowhere above and s_* is nowhere below theirs. At ln n₀′ = 40 and 30, the
control, 21 entries of P at 30 and 9 at 40 exceed it (by up to 1.8×10³ and 12) and the kernel constants move the wrong
way.

*What the lemma does not cover.*
- Other links of the chain. B5(1) below ln n₀ = 54 needs ρ_W lowered (§3.4); B5(2) and B7 set 89.75 (B_chain.md §8.3).
  B_chain.md §13 and §14 state the lemmas for n₀ = e^{73.89}; this section is where they are extended, and those
  sections were not edited.
- u* above Z_B. The closure fails at Z_B = 0.0101 at ln n₀ = 45 (§3.7).
- The script's own arithmetic: the decimals "0.6" and "73.89" are balls that contain them, ρ_max takes the upper end of
  the ball of R_out, so the sector of the lemma contains {|x|² ≤ Z_B n} for the exact Z_B; Lemma J's check is on the
  ball (`u* <= Z_B` is true only if u* is below its lower end).
- Review. [HJ_review.md](HJ_review.md) reads each row of (c) against the code and checks the bounds at ln n₀ = 45 by a
  second computation; the Lipschitz matrix was not recomputed independently.
- ln n₀ below 20 (14 and 16 are in §3.3 as numerical evidence only), above 73.89 (monotone by (c), not run), and the
  Lipschitz floor (B_chain.md §13.4), which is unchanged.

### 3.7 The runs of #366 (`--kappa1=0.6/73.89`)

Clock: runs started 2026-12-22 02:19 UTC and ended 02:28 (four at a time, one process each, `nice -n 10`). Commands,
from `solver/proof`, with `RAD=--kappa1=0.6/73.89`:

```
python3 b8m_lc.py 4 L0 --rA=2e-6 --rW=2e-6 --lip --log=L.log --lipout=L_lip.json $RAD
python3 b8m_lcj.py --log=L.log --L0=L0 --json=L_lcj.json $RAD
python3 b8m_lc_numcheck.py 1000 --log=L45.log --L0=45 $RAD
```

| ln n₀ | closure | d₀ | Lipschitz θ | Lemma J θ (θ₀), h_H | closure + `--lip` (s) |
|---|---|---|---|---|---|
| 73.89, no option | closes, ratios ≤ 0.9901 | 3.5863×10⁶ | 0.73547 | 0.1759297 (5.84×10⁻⁵), 0.10801 | 271 |
| 73.89 | same | 3.5863×10⁶ | 0.73547 | 0.1759297 (5.84×10⁻⁵), 0.10801 | 271 |
| 50 | same | 3.5863×10⁶ | 0.73547 | 0.1759297 (5.84×10⁻⁵), 0.10801 | 270 |
| 45 | same | 3.5863×10⁶ | 0.73547 | 0.1759297 (5.84×10⁻⁵), 0.10801 | 271 |
| 40 | same | 3.5863×10⁶ | 0.73547 | 0.1759297 (5.84×10⁻⁵), 0.10801 | 257 |
| 30 | same | 3.5863×10⁶ | 0.73547 | 0.1759313 (2.33×10⁻³), 0.10801 | 257 |
| 20 | same | 3.5866×10⁶ | 0.73648 | 0.1761729 (4.46×10⁻⁴), 0.10813 | 257 |

(The times are with four jobs on 8 cores; Lemma J takes 5 s, not 60. θ₀ is not monotone in ln n₀ (4.46×10⁻⁴ at 20,
2.33×10⁻³ at 30): each row is its own certificate, valid from its own n₀. h_Sp grows from 6.0×10⁻⁷ at 73.89 to 3×10⁵ at
20.) Raw files: folder `I366-kappa1/` of the raw-data repository.

Controls:
- *The default is unchanged.* Without the option at 73.89 the record equals `b8m_lc_K4.log`'s, `b8m_lc_lip.json` and
  `b8m_lcj.json` equal the stored files, and `b8m_lcj.log` and the closure's printed lines equal the stored ones, in
  every field but `time` (the stored text files end in a line `exit 0` that the scripts do not print). With
  `--kappa1=0.6/73.89` at 73.89 the same holds, plus the fields `kappa1_spec`, `kappa1`, `Z_B` and one printed line of
  Lemma J. (`b8m_lc_numcheck.py 1000` without the option prints the stored log's lines except "jump of the two
  continuations at 1 + eta: 1.40e-20", which the unchanged `origin/main` code also prints as 1.20e-20 here: the stored
  log differs from a rerun on this machine, not from this change.)
- *The radius check refuses.* On the 45 record `b8m_lcj.py` without the option (Z_B 0.01396), with `--zb=0.0090` and
  with `--mutate=radius` (κ₁ and Z_B × 1.001) each exit 1 with "record refused"; the same for `b8m_lc_numcheck.py`
  (default and `--mutate=radius`). Crossed at 73.89 (a default record read with `--kappa1=0.6/73.89` and the reverse) is
  accepted, exit 0, since the radius is the same.
- *Z_B = 0.0101 at ln n₀ = 45* (`b8m_lc.py 4 45 --zb=0.0101`) fails, exit 1, `ValueError: c lower bound on F`; no
  record.
- *Lemma J's other checks.* `--mutate=kernel` and `--mutate=Om` at 45 are caught (exit 0 as defined), `--mutate=ustar`
  exits 1 (u* = 0.009 > Z_B = 0.00849981), and the new `--mutate=xF` (u* = 10⁻³⁰) exits 1.
- *`b8m_lc_numcheck.py 1000` at 45 passes all three checks*: |R_c(1)| = 4.94×10⁻⁸|d|, |d|n⁵ = 1.212×10⁵ ≤ d₀ =
  3.586×10⁶, and
  |R|/bound at most 0.425 (b on L); `--mutate=d0` and `--mutate=weight` are caught.
- *`hj_probe.py monotone`* exits 0; with `--mutate=jneg` it exits 1.

### 3.8 B5(1) below ln n₀ = 54, and what the other links give (#366)

Clock: runs of 2026-12-22, 03:35 to 04:10 UTC. Commands from `solver/proof`; the logs `b5_bounds_rhoW.log`,
`hj_chain_L45.log`, `hj_review_check.log` and `hj_review_mono.log` and the records of the 45 runs are in
`I366-review/` of the raw-data repository. The review of §3.6 is [HJ_review.md](HJ_review.md).

**The option.** `b5_bounds.py --rhoW=R` sets the a priori radius ρ_W of the state cells (default 10¹², which reproduces
the stored `b5_bounds_k0.3_Z0.0085.log` and `.json` and the other runs of `b5_bounds.py` as they were, apart from times:
nine argument sets compared with the unchanged script, all the same). Every state cell is widened by ρ_W max(ε₀, τ₀),
and the run checks that every component of the super-solution is at most ρ_W. That check is the condition of B5_inner.md
§4's bootstrap: the points the proof compares with x_jεm_j lie in the padded ball only if x_j ≤ ρ_W. It fires: with
`--rhoW=1e3` at ln n₀ = 45 four of the six super-solutions fail, among them the one for δ_ref that decides, and the line
says "largest component 9.196e+04 exceeds rhoW = 1000", exit 1. A cell with a singular matrix (ρ_W = 10¹² at 45, where
the pad is 1.9) is now a verdict, `ok = False` with a reason and exit 1, not a `ZeroDivisionError`.

*Forecast (written before the runs, `forecast.md` of the raw folder, after I had read the table of §3.4):* 1e6 certified
at 53, 50, 47 and 45 with Λ about 0.966; the lowest ρ_W near 9×10⁴ to 10⁵, since x_Φ is the largest component. Scored:
all four certified; the lowest that passes is 9.197×10⁴ (9.196×10⁴ fails), the largest component x_Φ itself.

| ln n₀ | ρ_W | Λ | super-solution for δ_ref | largest x | exit |
|---|---|---|---|---|---|
| 54 | 10¹² | 1.0017 | certified | 6.9×10⁵ | 0 |
| 53 | 10¹² | 1.0322 | not certified | | 1 |
| 45 | 10¹² | | no bound: the padded cell is singular | | 1 |
| 53, 50, 47 | 10⁶ | 0.9664 | certified | 9.2×10⁴ | 0 |
| 45 | 10⁶ | 0.9664 | certified | 9.2×10⁴ | 0 |
| 45 | 9.197×10⁴ | 0.9664 | certified | 9.196×10⁴ | 0 |
| 45 | 9.196×10⁴ | 0.9664 | the ρ_W check fires | 9.196×10⁴ | 1 |
| 45 | 10³ | 0.9664 | the ρ_W check fires (four of six) | | 1 |
| 35 | 9.3×10⁴ | 0.9667 | certified | 9.3×10⁴ | 0 |
| 30 | 9.3×10⁴ | 0.9730 | the ρ_W check fires (x 1.13×10⁵) | | 1 |
| 20 | 9.3×10⁴ | | the padded cell is singular | | 1 |

At ρ_W ≤ 10⁶ the pad is below 10⁻⁵ at 45, and x does not depend on ρ_W beyond the fourth digit. Below 35 the pad
grows (τ₀ = e^{−0.6 E}) and B5(1) is lost whatever ρ_W is, but B8's (H8)(ii) already stops at 45 (below). *Certified*
by `b5_bounds.py` for the row's data; the other conditions of B5(1) are in the next table.

**B5(1)'s other conditions at ln n₀ = 45** (B5_inner.md §5.3; B_chain.md §4):

| condition | at ln n = 45 | status, by what |
|---|---|---|
| 1. Z_n/cos κ ≤ Z (domain) | holds when the matching edge is held at Z_B cos κ = 0.6/73.89 for every n (B_chain.md §1, Lemma D′) | not run: `b5_bounds.py` reads κ₁ only for a printed line, "domain condition gives ln n₀ ≥ κ₁/(Z cos κ)", which says 73.89 at any `--n0exp` unless `--kappa1=0.6·E/73.89` is given. On the B8 side it is §3.6 and HJ_review.md |
| 2. ε ≤ ε₀, ε/\|z\| ≤ τ₀ | the run assumes ε₀ = e^{−45}, τ₀ = e^{−27} | certified: the run, monotone in n |
| 3. r_n ≤ Z_n | e^{−18} = 1.5×10⁻⁸ ≤ 0.0081 | elementary |
| 4. max x ≤ ρ_W | 9.2×10⁴ ≤ 10⁶ | certified: the run with `--rhoW` |
| 5. B8 and (H8)(ii), d₀ = 10⁷ | B8 in arc mode closes at 45 (P/h ≤ 0.910); δ = (8.28×10⁻⁵, 180.1, 3.231, 6.463) ≤ δ_ref = (1, 200, 10, 20): proved. At 44 δ_Φ = 203.1 > 200: not proved | certified by `b8m_scan.py 4 45 --outer=arc --d0=1e7` and `b8m_h8.py 4 45 --outer=arc --d0=1e7` (`hj_chain_L45.log`; the stored folders `I366-mac/lc_chain/`, `lc_40_45/` of B_chain.md §13.4 agree; the repository holds no (H8) log at 45, so my rerun shares the code with theirs and is not independent) |
| the gauge of (H-G), d₀ = 10⁷ n⁻⁵ | Lemma LC gives \|d\| ≤ 3.59×10⁶ n⁻⁵ at 45 (my run, §3.7) | certified, with §3.6 and HJ_review.md |

So B5(1) with its (H8) data is certified at ln n₀ = 45 with ρ_W = 10⁶ (or anything from 9.2×10⁴ to 10⁶ and above,
until the pad matters), and not below 45 because of (H8)(ii).

**What each link gives today** (ln n₀ from which the link holds, as the files stand; `u*` = 0.0081):

| link | ln n₀ | by | note |
|---|---|---|---|
| (H-J): Lemma LC and Lemma J with Z_B fixed | 45; §3.7 has 40, 30 and 20 | §3.6, §3.7, HJ_review.md | reviewed at 45 only; they need nothing from B5(1) |
| B8 and (H8)(ii), arc mode, d₀ = 10⁷ | 45 | `hj_chain_L45.log` | 44 fails on δ_Φ; B8's bootstrap still closes there |
| B5(1), stored ρ_W = 10¹² | 54 | §3.4, `b5_bounds_rhoW.log` | |
| B5(1), ρ_W = 10⁶ | 45 (35 with ρ_W = 9.3×10⁴) | `b5_bounds_rhoW.log` | needs (H8) |
| B5(2) | no threshold of its own; C_E = e^{76.975} with the (H8) data of 45 (δ_Φ = 180.1), e^{76.942} with those of 73.89, B5(1) at 45 and ρ_W = 10⁶ | `b5_jump.py` on a copy of the folder with the new B5(1) file, `hj_chain_L45.log` | e^{76.9417} stored; B5(2) was not changed or rerun in place |
| B7 | 89.75, first of its grid of 0.25 where Krawczyk and the degree test pass; the continuous degree crossing is 89.665 (89.632 with the stored C_E); Krawczyk's 88.898 | `b7_ift.py --jump=…` and `n0_levers.py` on the same copy | C₇ = e^{67.873} (e^{67.84} stored) |
| Theorem B(1) | **89.75** | max of the rows above | |

*How far 89.75 moves.* Not at all on B7's grid. With B5(1)'s constants at ln n₀ = 45 and ρ_W = 10⁶ and the (H8) data of
45, ln C_E rises by 0.033 (76.942 to 76.975), because δ_Φ rises from 122.3 to 180.1 (x_Φ's two harmonics 40 884 and 39
848 become 42 262 and 41 193), and the continuous crossing of B7's degree test rises by the same 0.033, from 89.632 to
89.665, with 0.085 left before the next grid point, 90.00. With the data of 73.89 and B5(1) at 45, C_E = e^{76.942}
again (40 894 and 39 858, 2×10⁻⁴ more, from the pad) and B7 gives 89.75 and C₇ = e^{67.840}. The competition that sets
89.75 is B5(2)'s e^{1/(2u*)} = e^{61.73} against 1/n: B5(1)'s ln n₀ enters it only through the data δ and the 10⁻⁴ of
the pad. To move 89.75, u* has to move (P7_scope.md 4.4; `n0_levers.py --mutate=ustar`), and with u* the constants that
pin it: Z_B and the radius at which Lemma LC closes (§3.3: it fails at Z_B = 0.0101).

*Not done.* B5(2) and B7 were run on a copy with the new inputs, not changed, and the stored JSON files still carry
73.89. `b5_bounds.py`'s "domain condition" line is unchanged. The `n0_levers.py` check prints FAIL on the copy (it
checks the certified 89.75 and e^{76.9417}), which is the point. B5(1) below ln n₀ = 45 needs (H8)(ii) there, which
fails at 44 with the present constants.

## 4. Decision

**Route 2 is the route.** It used the same certified code and one parameter. The plumbed command at the lowest ln n₀
the chain will use (45, where B8's (H8)(ii) first holds) closed:

```
b8m_lc.py 4 45 --rA=2e-6 --rW=2e-6 --kappa1=0.6/73.89 --lip     (271 s, one process of four)
b8m_lcj.py --L0=45 --kappa1=0.6/73.89                            (5 s)
```

with κ₁ = 0.6·45/73.89 = 0.365408. The control at 73.89 reproduces `b8m_lc_K4.log`, `b8m_lc_lip.json` and `b8m_lcj.json`
(§3.7). The reading of Lemma D′ found no use of the outer radius other than through ρ_max, and no constant that is not
monotone in n (§3.6). What is left is the review, and a run below 20 if the chain needs one.

**Do not spend Route 1 effort for (H-J) alone.** It is needed only if u* has to exceed Z_B (§3.3: Lemma LC's closure
fails at 0.0101), that is, with the levers of P7_scope.md 4.4. Its first step, B5(1) at the lower ln n, is the
lower radius ρ_W of §3.4.

**Order for the chain between 45 and 73.89:** (H-J) by Route 2 (§3.6, §3.7), B8 and (H8)(ii) in arc mode from 45, B5(1)
from 45 once its radius ρ_W is lowered (§3.4). With the present constants B5(2) and B7 set ln n₀ = 89.75 (B_chain.md
§8.3), so no ln n₀ below 89.75 holds for the whole chain until their constants (the lever of u*) change. That was not
checked here.

## 5. Discrepancies (reported, not fixed)

1. [B8_constants.md](B8_constants.md) §7.1 and §7.3 give "B8(1)'s own threshold lies between 58 and 62", and
   [P7_scope.md](../notes/P7_scope.md) 4.2 says B8's γ_F binds once B5(1)'s threshold falls below e^{62}. Both are for
   κ₁ = 0.6, where ρ_max grows as ln n₀ falls. At the fixed radius of Lemma D′ Lemma LC closes at ln n₀ = 14 (§3.3). The
   58 to 62 threshold is a property of that parametrization. (This is for Lemma LC's closure; B8's own scan at the fixed
   radius was not rerun here below 90.)
2. [B8_arc_review.md](B8_arc_review.md) §10 and P7_scope.md §7 item 6 say (H-J) below 73.89 "needs another proof, for
   example on (n^0.3, x*] from B5(1)'s bounds". Route 2 is shorter and was not named.
3. B_chain.md §14 states Lemma J for n ≥ e^{73.89}, and §15 states Theorem B(1) for n ≥ e^{89.75}. The first is a lemma
   about the class, the second adds B7. Not an error; a reader of "(H-J) holds from 73.89" should know the chain starts
   at 89.75.
4. [B5_inner.md](B5_inner.md) §5.3 condition 2 calls the ε-conditions "monotone in n". The constants are computed at the
   assumed ε₀, τ₀, and the command `b5_bounds.py` loses its super-solution below `--n0exp` 54 (§3.4) because of ρ_W =
   10¹². B5(1) as certified is therefore not available to ln n₀ = 45 without a new run with a lower radius.
5. `b5_bounds.py` at `--n0exp=45` ends in a Python exception rather than a verdict.

6. HJ_scope.md's earlier text called the pinned radius Z_B = 0.0085. The run pins κ₁ = 0.6 L₀/73.89, which gives Z_B =
   0.00849981; 0.0085 is its rounding up (B_chain.md §1 also writes 0.0085). A script with `--zb=0.0085` has a different
   radius from the certified one at 73.89.
7. The stored `b8m_lc_numcheck_n1e3.log` says "jump of the two continuations at 1 + eta: 1.40e-20"; `origin/main`'s code
   and this branch's both print 1.20e-20 here (rounding of the integration on another machine; the checks pass in both).
8. `b8m_lcj.py` had no check that x*(n₀) is inside the band F (|x| ≥ x_F). It holds at every ln n₀ ≥ 14 by hand
   (x*(n₀) = 98.7 at 14); a check now stops a record where it fails (§3.6).

## 6. Reproduce

From `solver/proof`, with `~/venv/bin/python` (python-flint 0.9.0, FLINT 3.6.0, mpmath 1.3.0):

```
python3 hj_probe.py segment
python3 hj_probe.py check                                   # exit 0
python3 hj_probe.py check --mutate=ustar                    # exit 1 (also scale, coef, member)
python3 hj_probe.py report
python3 hj_probe.py monotone                                # exit 0; --mutate=jneg exit 1
python3 hj_probe.py route2 45 --dir=OUT                     # closure, --lip, Lemma J; about 5 min
python3 hj_probe.py route2 73.89 --dir=OUT                  # the record equals b8m_lc_K4.log's but for time and the radius fields
python3 hj_probe.py route2 45 --nolip --noj --zb=0.0101 --dir=OUT   # exit 1: "c lower bound on F"
python3 b8m_lc.py 4 45 --rA=2e-6 --rW=2e-6 --lip --log=L45.log --lipout=L45_lip.json --kappa1=0.6/73.89
python3 b8m_lcj.py --log=L45.log --L0=45 --kappa1=0.6/73.89            # (H-J): PROVED for these data
python3 b8m_lcj.py --log=L45.log --L0=45                               # exit 1: record refused (other radius)
python3 b8m_lcj.py --log=L45.log --L0=45 --kappa1=0.6/73.89 --mutate=radius   # exit 1 (also xF, ustar)
python3 b8m_lc_numcheck.py 1000 --log=L45.log --L0=45 --kappa1=0.6/73.89      # ALL CHECKS OK; --mutate=radius exit 1
python3 b5_bounds.py --kappa=0.3 --Z=0.0085 --n0exp=54     # certified; 53 not
```

Raw output: folders `I366-hj/` (the probe) and `I366-kappa1/` (§3.7) of the raw-data repository.
